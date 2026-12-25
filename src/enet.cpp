// src/enet.cpp
//
// Elastic-net penalised logistic regression with a cross-validated lambda.
//
// Algorithm (Friedman, Hastie & Tibshirani 2010, JSS 33(1), sections 2-3):
//   * predictors centred by their weighted mean and scaled by their weighted
//     standard deviation (divisor sum of weights); observation weights are
//     normalised to sum to one, so the loss is the weighted mean binomial
//     negative log-likelihood and the penalty is
//     lambda * ((1 - alpha) / 2 * ||b||_2^2 + alpha * ||b||_1) on the
//     standardised coefficients;
//   * lambda_max is the smallest lambda with every coefficient zero; the
//     sequence runs log-linearly down to lambda_max * ratio, with warm starts;
//   * for each lambda an outer Newton (IRLS) loop forms the quadratic
//     approximation and an inner coordinate-descent loop solves the penalised
//     weighted least-squares problem, iterating on the active set between
//     full cycles;
//   * the sequential strong rule and KKT checks of Tibshirani et al. (2012,
//     JRSS-B 74(2), section 8, "combined strategy") restrict each solve to the
//     ever-active set.
//
// Gaussian family (fam = 1): the same engine on the squared-error loss
//   (1/2) sum wn (y - b0 - z'b)^2 + lambda (alpha ||b||_1 + (1-alpha)/(2 s_y) ||b||^2)
// with s_y the weighted standard deviation of y (glmnet's scaling: it fits
// y / s_y and reports lambda * s_y; y itself is not standardised). The loss is exactly quadratic, so
// one coordinate-descent solve per lambda replaces the Newton loop. The
// full-data path is fitted first; the K training-fold paths then run on that
// path's lambdas (as cv.glmnet(lambda = fit$lambda)), so the CV curve needs no
// interpolation. The weights never change, so with up to kCovMax predictors
// (and no fewer rows) the predictors' cross products are formed once and the
// whole path is solved on them, without going back to the rows (the
// "covariance updates" of section 2.2 of the paper). Every gaussian branch
// sits behind `fam == kGaussian`.
//
// Those cross products are sums over rows, so the K + 1 gaussian paths share
// them: each fold's are formed once, on data centred near the full-data means,
// and a path adds up the folds it trains on, then centres and scales the sums
// (FoldSums). Where that would lose digits the path goes back to its rows. The
// held-out squared error of a fold at each lambda is a quadratic form in the
// coefficients on that fold's own sums, with the same way back to the rows.
//
// Cross-validation: the full-data path and the K training-fold paths are
// independent tasks run over RcppParallel. Each training fold uses its own
// lambda sequence (or the user's); its coefficients are interpolated linearly
// in lambda at the full-data lambdas and scored on the held-out rows. Every
// task writes only its own slot and the CV curve is reduced in fold order, so
// results do not depend on the number of threads. No R API is touched inside
// a parallel region; inputs are read to raw pointers first and every failure
// is returned as a status code for the R side to report.

#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>
#include <RcppParallel.h>
#include "rr_fpenv.h"
#include "rr_simd.h"
// [[Rcpp::depends(RcppParallel)]]

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>

namespace {

const double kPmin = 1e-9;       // fitted probabilities within this of 0/1 are snapped
const double kCvPmin = 1e-5;     // probability clamp of the held-out deviance
const double kFdev = 1e-5;       // stop: change in deviance ratio below this
const double kDevmax = 0.999;    // stop: deviance ratio above this
const int kMnlam = 5;            // stopping rules apply from this many lambdas on
const double kAlphaFloor = 1e-3; // alpha used for lambda_max when alpha is smaller
const int kBinomial = 0;         // family codes
const int kGaussian = 1;
const int kCovMax = 256;         // gaussian: most predictors solved on their cross products
const double kCancel = 64.0;     // gaussian: largest mean square / variance taken from the sums
const double kCancelSse = 1024.0;  // gaussian: largest squared terms / held-out squared error, same
const double kFsml = 1e-5;       // gaussian stop: relative change in R^2 below this

// Every working array is 64-byte aligned. Vectorised loops then take the
// same path through their scalar remainders on every call and every thread,
// whatever malloc returns, which keeps results bit-for-bit reproducible.
template <class T>
struct Aligned64 {
  typedef T value_type;
  Aligned64() noexcept {}
  template <class U>
  Aligned64(const Aligned64<U>&) noexcept {}
  T* allocate(std::size_t n) {
    return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(64)));
  }
  void deallocate(T* p, std::size_t) noexcept {
    ::operator delete(p, std::align_val_t(64));
  }
};
template <class T, class U>
bool operator==(const Aligned64<T>&, const Aligned64<U>&) { return true; }
template <class T, class U>
bool operator!=(const Aligned64<T>&, const Aligned64<U>&) { return false; }
typedef std::vector<double, Aligned64<double>> dvec;

// An aligned array that is not filled at first (a dvec writes zeros).
struct FreeBuffer {
  void operator()(double* p) const { ::operator delete(p, std::align_val_t(64)); }
};
inline double* new_buffer(std::size_t n) {
  return static_cast<double*>(::operator new(n * sizeof(double), std::align_val_t(64)));
}

// Status codes returned per path.
const int kOk = 0;
const int kMaxit = 1;      // pass budget exhausted; path truncated
const int kOneClass = 2;   // the rows hold a single class
const int kNoColumn = 3;   // every column is constant on the rows
const int kFailed = 9;     // unexpected failure (allocation)

// Gaussian family: weighted cross products of the rows of each fold. The
// columns are the p predictors, y and a column of ones, so one matrix holds
// X'WX, X'Wy, y'Wy, the weighted sums and the sum of the weights.
struct FoldSums {
  int n = 0, q = 0;                      // rows of the design, columns (p + 2)
  const int* foldid = nullptr;           // 1-based
  dvec centre;                           // subtracted from the predictors and y
  std::vector<dvec> cross;               // per fold: q x q, entries j <= k by rows
  std::vector<std::vector<double>> first;  // per fold: the first row's predictors and y
  std::vector<std::vector<char>> same;   // per fold: every row equals the first
};

// What one path fit needs: a row subset of the full design.
struct PathSpec {
  const double* x = nullptr;  // full design, column-major, ldx rows
  int ldx = 0, p = 0;
  const double* y = nullptr;  // full-length 0/1 response
  const double* w = nullptr;  // full-length positive weights
  std::vector<int> rows;      // 0-based rows of this fit
  double alpha = 0.5;
  bool standardize = true, intercept = true;
  double thresh = 1e-7;
  double maxit = 1e5;
  const double* ulam = nullptr;  // user lambda, decreasing (nullptr: generate)
  int nulam = 0;
  int nlambda = 100;
  int fam = kBinomial;
  const FoldSums* sums = nullptr;  // gaussian: shared sums; `rows` is then empty
  int out = -1;                    // with sums: the fold left out (-1: none)
};

// One fitted path, coefficients on the original scale.
struct PathOut {
  dvec lambda, a0, beta, devratio;  // beta: p x L, column-major
  double nulldev = 0.0;  // null deviance, sum of weights times the mean
  double a0null = 0.0;   // intercept of the null model
  int L = 0;
  int status = kOk;
  int status_at = 0;     // 1-based lambda index where the pass budget ran out
  double npasses = 0.0;
};

class PathFitter {
 public:
  explicit PathFitter(const PathSpec& s) : s_(s), gauss_(s.fam == kGaussian) {}

  void run(PathOut& o) {
    if (!(s_.sums != nullptr && setup_sums(o)) && !setup(o)) return;
    if (gauss_) path_gauss(o);
    else path(o);
  }

 private:
  const PathSpec& s_;
  const bool gauss_;
  const rr_simd::Kernels& kn_ = rr_simd::kernels();
  int n_ = 0, pc_ = 0;
  std::vector<int> cols_;            // compact column -> original column
  std::unique_ptr<double, FreeBuffer> xs_;  // n x pc standardised design
  dvec center_, scale_;
  dvec y_, wn_;                      // response, weights summing to one
  double nulldev_ = 0.0;             // null deviance, weighted mean scale
  double thr_ = 0.0;                 // convergence threshold
  double b0_ = 0.0;
  dvec beta_, bold_, v_, g_;
  dvec eta_, w_, q_;
  std::vector<char> inE_, strong_;
  std::vector<int> E_, active_;
  double v0_ = 0.0;
  dvec pr_;                          // fitted probabilities
  bool cov_ = false;                 // gaussian: solve on the cross products
  dvec gram_, xy_;                   // pc x pc and pc: weighted cross products, with y - b0
  std::vector<double> C_;            // 16 per block of E_: cross products
  std::vector<int> csize_;           // columns of the block when C_ was formed
  std::vector<unsigned char> mask_;  // per block of E_: members being cycled
  std::vector<int> viol_;
  bool newton_ok_ = false;           // w_ and q_ belong to the current eta
  double npasses_ = 0.0;

  // setup() for the gaussian family from the folds' shared cross products.
  // Returns false, with nothing set, when the path has to be set up from its
  // rows: the cross products do not serve it (fewer rows than columns), there
  // is nothing to fit, or the mean of a column on these rows is so far from
  // the common centre that its variance would lose digits.
  bool setup_sums(PathOut& o) {
    const FoldSums& f = *s_.sums;
    const int p = s_.p, nf = static_cast<int>(f.cross.size());
    const std::size_t q = f.q;
    dvec a(q * q, 0.0);
    std::vector<char> same(p + 1, 1);
    int ref = -1;  // the first fold of the training set
    for (int k = 0; k < nf; ++k) {
      if (k == s_.out) continue;
      if (ref < 0) ref = k;
      const double* c = f.cross[k].data();
      for (std::size_t i = 0; i < q * q; ++i) a[i] += c[i];
      for (int j = 0; j <= p; ++j)
        if (!f.same[k][j] || f.first[k][j] != f.first[ref][j]) same[j] = 0;
    }
    int n = f.n;
    if (s_.out >= 0)
      for (int i = 0; i < f.n; ++i) n -= f.foldid[i] == s_.out + 1;

    const double wsum = a[q * q - 1];
    for (double& v : a) v /= wsum;
    // From here on a holds weighted means of products; the last column, the
    // means themselves. Without an intercept the centres are zero.
    dvec mean(p + 1);
    for (int j = 0; j <= p; ++j) mean[j] = a[j * q + p + 1];
    const double yy = a[p * q + p];
    const double nulldev = s_.intercept ? yy - mean[p] * mean[p] : yy;
    if ((s_.intercept && same[p]) || !(nulldev > 0.0) || !(yy <= kCancel * nulldev))
      return false;
    std::vector<int> cols;
    dvec center, scale;
    for (int j = 0; j < p; ++j) {
      if (same[j]) continue;
      const double xx = a[j * q + j], var = xx - mean[j] * mean[j];
      if (!(var > 0.0) || !(xx <= kCancel * var)) return false;
      cols.push_back(j);
      center.push_back(s_.intercept ? f.centre[j] + mean[j] : 0.0);
      scale.push_back(s_.standardize ? std::sqrt(var) : 1.0);
    }
    const std::size_t pc = cols.size();
    if (pc == 0 || static_cast<std::size_t>(n) < pc) return false;

    n_ = n;
    pc_ = static_cast<int>(pc);
    cols_.swap(cols);
    center_.swap(center);
    scale_.swap(scale);
    b0_ = s_.intercept ? f.centre[p] + mean[p] : 0.0;
    nulldev_ = nulldev;
    o.nulldev = nulldev_ * wsum;
    o.a0null = b0_;
    thr_ = s_.thresh * nulldev_;
    beta_.assign(pc, 0.0);
    inE_.assign(pc, 0);
    v_.resize(pc);
    xy_.resize(pc);
    gram_.resize(pc * pc);
    for (std::size_t j = 0; j < pc; ++j) {
      const std::size_t cj = cols_[j];
      const double mj = s_.intercept ? mean[cj] : 0.0;
      for (std::size_t k = j; k < pc; ++k) {
        const std::size_t ck = cols_[k];
        const double g = (a[cj * q + ck] - mj * mean[ck]) / (scale_[j] * scale_[k]);
        gram_[j * pc + k] = g;
        gram_[k * pc + j] = g;
      }
      v_[j] = gram_[j * pc + j];
      xy_[j] = (a[cj * q + p] - mj * mean[p]) / scale_[j];
    }
    g_ = xy_;
    cov_ = true;
    return true;
  }

  bool setup(PathOut& o) {
    std::vector<int> own;  // with shared sums the rows are not listed in advance
    if (s_.sums != nullptr) {
      for (int i = 0; i < s_.sums->n; ++i)
        if (s_.sums->foldid[i] != s_.out + 1) own.push_back(i);
    }
    const std::vector<int>& train = s_.sums != nullptr ? own : s_.rows;
    n_ = static_cast<int>(train.size());
    const int p = s_.p;
    const int* rows = train.data();
    y_.resize(n_);
    wn_.resize(n_);
    double wsum = 0.0, ones = 0.0;
    for (int i = 0; i < n_; ++i) {
      y_[i] = s_.y[rows[i]];
      wn_[i] = s_.w[rows[i]];
      wsum += wn_[i];
      ones += y_[i];
    }
    if (!gauss_ && (ones == 0.0 || ones == static_cast<double>(n_))) {
      o.status = kOneClass;
      return false;
    }
    for (int i = 0; i < n_; ++i) wn_[i] /= wsum;
    double ybar = 0.0;
    for (int i = 0; i < n_; ++i) ybar += wn_[i] * y_[i];

    double p0 = 0.5;
    if (gauss_) {
      // Null model: the weighted mean (intercept) or zero. The null "deviance"
      // is the weighted mean squared deviation of y from it; a constant y
      // leaves nothing to fit.
      bool yconst = true;
      for (int i = 1; i < n_; ++i) if (y_[i] != y_[0]) { yconst = false; break; }
      b0_ = s_.intercept ? ybar : 0.0;
      double ss = 0.0;
      for (int i = 0; i < n_; ++i) {
        const double d = y_[i] - b0_;
        ss += wn_[i] * d * d;
      }
      nulldev_ = ss;
      o.nulldev = nulldev_ * wsum;
      o.a0null = b0_;
      if ((s_.intercept && yconst) || !(nulldev_ > 0.0)) {
        o.status = kOneClass;
        return false;
      }
    } else {
      // Null model: intercept log-odds of the weighted mean, or eta = 0.
      p0 = s_.intercept ? ybar : 0.5;
      b0_ = s_.intercept ? std::log(ybar / (1.0 - ybar)) : 0.0;
      nulldev_ = -2.0 * (ybar * std::log(p0) + (1.0 - ybar) * std::log(1.0 - p0));
      o.nulldev = nulldev_ * wsum;
      o.a0null = b0_;
    }

    // Standardise. A column whose values on these rows are all equal gets a
    // zero coefficient throughout (it is left out of the fit).
    cols_.clear();
    xs_.reset(new_buffer(static_cast<std::size_t>(n_) * p));
    for (int j = 0; j < p; ++j) {
      const double* xj = s_.x + static_cast<std::size_t>(j) * s_.ldx;
      double* col = xs_.get() + cols_.size() * static_cast<std::size_t>(n_);
      bool constant = true;
      const double first = xj[rows[0]];
      for (int i = 0; i < n_; ++i) {
        col[i] = xj[rows[i]];
        if (col[i] != first) constant = false;
      }
      if (constant) continue;
      double m, var;
      kn_.moments(col, wn_.data(), n_, m, var);
      const double sd = std::sqrt(var);
      if (!(sd > 0.0)) continue;
      const double c = s_.intercept ? m : 0.0;
      const double sc = s_.standardize ? sd : 1.0;
      kn_.center_scale(col, n_, c, sc);
      cols_.push_back(j);
      center_.push_back(c);
      scale_.push_back(sc);
    }
    pc_ = static_cast<int>(cols_.size());
    if (pc_ == 0) {
      o.status = kNoColumn;
      return false;
    }
    thr_ = s_.thresh * nulldev_;
    beta_.assign(pc_, 0.0);
    bold_.assign(pc_, 0.0);
    v_.assign(pc_, 0.0);
    g_.assign(pc_, 0.0);
    inE_.assign(pc_, 0);
    strong_.assign(pc_, 0);
    eta_.assign(n_, b0_);
    w_.assign(n_, 0.0);
    q_.assign(n_, 0.0);
    pr_.assign(n_, 0.0);
    // Gradient at the null model.
    if (gauss_) {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - b0_);
      for (int i = 0; i < n_; ++i) w_[i] = wn_[i];
      v0_ = 1.0;
    } else {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - p0);
    }
    std::vector<int> all(pc_);
    for (int jj = 0; jj < pc_; ++jj) all[jj] = jj;
    correlate(all);
    cov_ = gauss_ && pc_ <= kCovMax && n_ >= pc_;
    if (cov_) form_gram();
    return true;
  }

  // The weighted cross products of the standardised columns, and theirs with
  // the null model's residual (the gradient at the null model).
  void form_gram() {
    const std::size_t pc = pc_;
    gram_.assign(pc * pc, 0.0);
    xy_ = g_;
    const int tile = 512;
    dvec t(3 * tile);
    for (int off = 0; off < n_; off += tile)
      kn_.gram(xs_.get() + off, n_, pc_, wn_.data() + off, nullptr, std::min(tile, n_ - off), t.data(),
               gram_.data(), nullptr);
    for (std::size_t j = 0; j < pc; ++j)
      for (std::size_t k = j + 1; k < pc; ++k) gram_[k * pc + j] = gram_[j * pc + k];
    for (std::size_t j = 0; j < pc; ++j) v_[j] = gram_[j * pc + j];
  }

  const double* col_ptr(int jj) const {
    return xs_.get() + static_cast<std::size_t>(jj) * n_;
  }

  void add_to_E(int jj) {
    inE_[jj] = 1;
    E_.push_back(jj);
  }

  // g_[jj] = x_jj . q for the columns in `list`, four at a time.
  void correlate(const std::vector<int>& list) {
    const int m = static_cast<int>(list.size());
    for (int k = 0; k < m; k += 4) {
      const int nd = std::min(4, m - k);
      const double* xn[4];
      double g[4];
      for (int t = 0; t < nd; ++t) xn[t] = col_ptr(list[k + t]);
      kn_.cd_sweep(q_.data(), w_.data(), 0, nullptr, nullptr, 0.0, nd, xn, n_, g,
                   nullptr, false);
      for (int t = 0; t < nd; ++t) g_[list[k + t]] = g[t];
    }
  }

  // Changes of q that have been decided but not yet applied: q still has to
  // lose w * (d0 + sum_k d[k] x[k]).
  struct Pending {
    int nu = 0;
    const double* x[4];
    double d[4];
    double d0 = 0.0;
  };

  // One cycle of coordinate descent over the members of E_ marked in mask_,
  // then the intercept. E_ is worked through in blocks of four consecutive
  // columns. One pass over the rows applies the changes of the block before
  // to q and correlates the columns of this block with the result; the
  // coordinates of the block are then updated one after the other, each
  // gradient corrected for the changes made earlier in the block through the
  // weighted cross products C_ of its columns. These are the iterates of
  // one-at-a-time coordinate descent, with a quarter of the passes over q.
  // The cross products (and v_, their diagonal) are formed the first time a
  // block is visited after the weights or the block have changed. Changes
  // still outstanding at the end of the cycle stay in `pend`.
  void cycle(double l1, double l2, double& dlx, Pending& pend) {
    double* q = q_.data();
    const double* w = w_.data();
    const int nb = static_cast<int>(mask_.size());
    const int m = static_cast<int>(E_.size());
    for (int b = 0; b < nb; ++b) {
      if (!mask_[b]) continue;
      const int size = std::min(4, m - 4 * b);
      const bool fresh = csize_[b] != size;
      int at[4], id[4], nd = 0;
      const double* xn[4];
      for (int t = 0; t < size; ++t) {
        if (!fresh && !(mask_[b] >> t & 1)) continue;
        at[nd] = t;
        id[nd] = E_[4 * b + t];
        xn[nd] = col_ptr(id[nd]);
        ++nd;
      }
      double* C = C_.data() + static_cast<std::size_t>(b) * 16;
      double g[4];
      kn_.cd_sweep(q, w, pend.nu, pend.x, pend.d, pend.d0, nd, xn, n_, g,
                   fresh ? C : nullptr, false);
      pend.nu = 0;
      pend.d0 = 0.0;
      if (fresh) {
        csize_[b] = size;
        for (int t = 0; t < size; ++t) v_[id[t]] = C[5 * t];
      }
      for (int k = 0; k < nd; ++k) {
        if (!(mask_[b] >> at[k] & 1)) continue;
        const int jj = id[k];
        const double vj = v_[jj], bj = beta_[jj];
        const double u = g[k] + vj * bj;
        const double au = std::fabs(u) - l1;
        const double bnew = au > 0.0 ? std::copysign(au, u) / (vj + l2) : 0.0;
        if (bnew == bj) continue;
        const double d = bnew - bj;
        beta_[jj] = bnew;
        dlx = std::max(dlx, vj * d * d);
        for (int h = k + 1; h < nd; ++h) g[h] -= d * C[4 * at[k] + at[h]];
        pend.x[pend.nu] = xn[k];
        pend.d[pend.nu] = d;
        ++pend.nu;
      }
    }
    if (!s_.intercept) return;
    const double s = kn_.cd_sweep(q, w, pend.nu, pend.x, pend.d, pend.d0, 0,
                                  nullptr, n_, nullptr, nullptr, true);
    pend.nu = 0;
    pend.d0 = s / v0_;
    dlx = std::max(dlx, v0_ * pend.d0 * pend.d0);
    b0_ += pend.d0;
  }

  // Coordinate descent on E for the current quadratic approximation: a full
  // cycle over E, then cycles over the nonzero coefficients until they
  // settle, then another full cycle, until a full cycle changes nothing. The
  // caller recomputes q afterwards, so changes still pending are dropped.
  bool cd(double l1, double l2) {
    const int m = static_cast<int>(E_.size());
    const int nb = (m + 3) / 4;
    C_.resize(static_cast<std::size_t>(nb) * 16);
    csize_.resize(nb, 0);
    // The weights of the squared-error loss never change; the Newton weights
    // are new at every call.
    if (!gauss_) std::fill(csize_.begin(), csize_.end(), 0);
    Pending pend;
    for (;;) {
      mask_.assign(nb, 0);
      for (int k = 0; k < m; ++k) mask_[k / 4] |= 1 << (k % 4);
      double dlx = 0.0;
      cycle(l1, l2, dlx, pend);
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) return true;
      mask_.assign(nb, 0);
      for (int k = 0; k < m; ++k)
        if (beta_[E_[k]] != 0.0) mask_[k / 4] |= 1 << (k % 4);
      for (;;) {
        double dlx2 = 0.0;
        cycle(l1, l2, dlx2, pend);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
  }

  // eta = b0 + X b over the nonzero coefficients.
  void recompute_eta() {
    std::vector<const double*> x;
    std::vector<double> b;
    for (int jj : E_) {
      if (beta_[jj] == 0.0) continue;
      x.push_back(col_ptr(jj));
      b.push_back(beta_[jj]);
    }
    kn_.lincomb_ptr(x.data(), b.data(), static_cast<int>(x.size()), b0_, n_,
                    eta_.data());
  }

  // Newton (IRLS) loop on E. Converged when the Newton step moves no
  // coefficient by more than the threshold, measured as v_j * change^2.
  bool irls(double l1, double l2) {
    for (;;) {
      // (w_ and q_ at this eta may be there already, from the KKT check of
      // the lambda before)
      if (!newton_ok_) residual();
      newton_ok_ = false;  // cd() changes q_
      v0_ = kn_.sum(w_.data(), n_);
      const double b0old = b0_;
      for (int jj : E_) bold_[jj] = beta_[jj];
      if (!cd(l1, l2)) return false;
      recompute_eta();
      double dlx = s_.intercept ? v0_ * (b0_ - b0old) * (b0_ - b0old) : 0.0;
      for (int jj : E_) {
        const double d = beta_[jj] - bold_[jj];
        dlx = std::max(dlx, v_[jj] * d * d);
      }
      if (dlx < thr_) return true;
    }
  }

  // Fitted probabilities at the current eta, the residual wn * (y - p) into
  // q_ and the Newton weights wn * p * (1 - p) into w_, guarded as in the
  // paper: within kPmin of 0 or 1 a probability counts as 0 or 1 and its
  // weight as kPmin.
  void residual() {
    kn_.sigmoid(eta_.data(), n_, pr_.data());
    kn_.newton(y_.data(), pr_.data(), wn_.data(), n_, kPmin, w_.data(), q_.data());
    newton_ok_ = true;
  }

  // Weighted mean binomial deviance at the eta of the last residual()
  // (probabilities clamped to [kPmin, 1 - kPmin]).
  double deviance() const {
    return -2.0 * kn_.loglik(y_.data(), pr_.data(), wn_.data(), n_, kPmin);
  }

  // The KKT conditions at the current q, on the strong set first, then on
  // every other predictor. Violators join E; true when there are any.
  bool kkt_violated(double l1) {
    for (int pass = 0; pass < 2; ++pass) {
      viol_.clear();
      for (int jj = 0; jj < pc_; ++jj)
        if (!inE_[jj] && (strong_[jj] != 0) == (pass == 0)) viol_.push_back(jj);
      correlate(viol_);
      bool viol = false;
      for (int jj : viol_) {
        if (!(std::fabs(g_[jj]) > l1)) continue;
        add_to_E(jj);
        strong_[jj] = 1;
        viol = true;
      }
      if (viol) return true;
    }
    return false;
  }

  // Solve at one lambda: Tibshirani et al. (2012) combined strategy. Solve
  // on the ever-active set E, check the KKT conditions on the strong set,
  // then on every other predictor; add violators to E and solve again.
  bool solve(double lam, double lam_prev) {
    const double l1 = s_.alpha * lam, l2 = (1.0 - s_.alpha) * lam;
    const double cut = s_.alpha * (2.0 * lam - lam_prev);
    for (int jj = 0; jj < pc_; ++jj)
      strong_[jj] = inE_[jj] || std::fabs(g_[jj]) >= cut;
    for (;;) {
      if (!irls(l1, l2)) return false;
      residual();
      if (!kkt_violated(l1)) return true;
    }
  }

  // One cycle of coordinate descent on the cross products over the members
  // of E_, keeping the gradient g_ of every predictor up to date. The columns
  // are centred when there is an intercept, so it stays at the mean of y.
  double cycle_cov(double l1, double l2) {
    double dlx = 0.0;
    double* g = g_.data();
    for (int jj : E_) {
      const double bj = beta_[jj];
      const double vj = v_[jj], u = g[jj] + vj * bj;
      const double au = std::fabs(u) - l1;
      const double bnew = au > 0.0 ? std::copysign(au, u) / (vj + l2) : 0.0;
      if (bnew == bj) continue;
      const double d = bnew - bj;
      beta_[jj] = bnew;
      dlx = std::max(dlx, vj * d * d);
      const double* c = gram_.data() + static_cast<std::size_t>(jj) * pc_;
      for (int k = 0; k < pc_; ++k) g[k] -= d * c[k];
    }
    return dlx;
  }

  // cd() on the cross products.
  bool cd_cov(double l1, double l2) {
    for (;;) {
      const double dlx = cycle_cov(l1, l2);
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) return true;
      // the members that are nonzero now; one that reaches zero stays in
      // until these cycles have settled, as in cd()
      active_.clear();
      for (int jj : E_) if (beta_[jj] != 0.0) active_.push_back(jj);
      E_.swap(active_);
      bool ok = true;
      for (;;) {
        const double dlx2 = cycle_cov(l1, l2);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) { ok = false; break; }
        if (dlx2 < thr_) break;
      }
      E_.swap(active_);
      if (!ok) return false;
    }
  }

  // The gradient recomputed from the coefficients, free of the rounding
  // errors the updates leave; returns the weighted mean squared error.
  double refresh_cov() {
    double* g = g_.data();
    for (int k = 0; k < pc_; ++k) g[k] = xy_[k];
    for (int jj : E_) {
      const double b = beta_[jj];
      if (b == 0.0) continue;
      const double* c = gram_.data() + static_cast<std::size_t>(jj) * pc_;
      for (int k = 0; k < pc_; ++k) g[k] -= b * c[k];
    }
    double fit = 0.0;
    for (int jj : E_) fit += beta_[jj] * (xy_[jj] + g[jj]);
    return std::max(0.0, nulldev_ - fit);
  }

  // kkt_violated() on the gradient that is already there: every violator
  // joins E at once.
  bool kkt_violated_cov(double l1) {
    bool viol = false;
    for (int jj = 0; jj < pc_; ++jj) {
      if (inE_[jj] || !(std::fabs(g_[jj]) > l1)) continue;
      add_to_E(jj);
      viol = true;
    }
    return viol;
  }

  // Squared-error residual wn * (y - eta) into q_, recomputed exactly from the
  // coefficients; returns the weighted mean squared error.
  double residual_gauss() {
    double mse = 0.0;
    for (int i = 0; i < n_; ++i) {
      const double r = y_[i] - eta_[i];
      q_[i] = wn_[i] * r;
      mse += q_[i] * r;
    }
    return mse;
  }

  // Gaussian solve at one lambda: one coordinate-descent solve on E (the loss
  // is quadratic), then the combined-strategy KKT checks as above.
  bool solve_gauss(double lam, double lam_prev, double& mse) {
    // glmnet fits y / s_y and reports lambda * s_y, so on the scale of y the
    // l1 penalty is alpha * lambda and the ridge penalty (1 - alpha) * lambda
    // / s_y, with s_y = sqrt(nulldev_) the weighted standard deviation of y.
    const double l1 = s_.alpha * lam, l2 = (1.0 - s_.alpha) * lam / std::sqrt(nulldev_);
    if (cov_) {
      for (;;) {
        if (!cd_cov(l1, l2)) return false;
        mse = refresh_cov();
        if (!kkt_violated_cov(l1)) return true;
      }
    }
    const double cut = s_.alpha * (2.0 * lam - lam_prev);
    for (int jj = 0; jj < pc_; ++jj)
      strong_[jj] = inE_[jj] || std::fabs(g_[jj]) >= cut;
    for (;;) {
      if (!cd(l1, l2)) return false;
      recompute_eta();
      mse = residual_gauss();
      if (!kkt_violated(l1)) return true;
    }
  }

  void path_gauss(PathOut& o) {
    double gmax = 0.0;
    for (int jj = 0; jj < pc_; ++jj) gmax = std::max(gmax, std::fabs(g_[jj]));
    const double lmax = gmax / std::max(s_.alpha, kAlphaFloor);
    const bool user = s_.ulam != nullptr;
    const int nlam = user ? s_.nulam : s_.nlambda;
    dvec lam(nlam);
    if (user) {
      for (int k = 0; k < nlam; ++k) lam[k] = s_.ulam[k];
    } else {
      const double ratio = (n_ < s_.p) ? 1e-2 : 1e-4;
      lam[0] = lmax;
      for (int k = 1; k < nlam; ++k)
        lam[k] = lmax * std::pow(ratio, static_cast<double>(k) / (nlam - 1));
    }
    // Ridge keeps every column in the solve; the strong rule never prunes it.
    if (s_.alpha <= 0.0)
      for (int jj = 0; jj < pc_; ++jj) if (!inE_[jj]) add_to_E(jj);
    double lam_prev = lmax, dr_prev = 0.0;
    for (int k = 0; k < nlam; ++k) {
      if (!user && k == 0 && s_.alpha >= kAlphaFloor) {
        // lambda_max: the null model, recorded without solving. (For alpha
        // below the floor the first solution is not null and is solved.)
        record(o, lam[0], 0.0);
        lam_prev = lam[0];
        continue;
      }
      double mse = 0.0;
      if (!solve_gauss(lam[k], lam_prev, mse)) {
        o.status = kMaxit;
        o.status_at = k + 1;
        break;
      }
      const double dr = 1.0 - mse / nulldev_;
      record(o, lam[k], dr);
      if (!user && k + 1 >= kMnlam && (dr - dr_prev < kFsml * dr || dr > kDevmax)) break;
      lam_prev = lam[k];
      dr_prev = dr;
    }
    o.npasses = npasses_;
  }

  void record(PathOut& o, double lam, double dr) {
    const int p = s_.p;
    o.lambda.push_back(lam);
    o.devratio.push_back(dr);
    const std::size_t off = o.beta.size();
    o.beta.resize(off + p, 0.0);
    double a0 = b0_;
    for (int jj = 0; jj < pc_; ++jj) {
      if (beta_[jj] == 0.0) continue;
      const double b = beta_[jj] / scale_[jj];
      o.beta[off + cols_[jj]] = b;
      a0 -= center_[jj] * b;
    }
    o.a0.push_back(a0);
    o.L += 1;
  }

  void path(PathOut& o) {
    double gmax = 0.0;
    for (int jj = 0; jj < pc_; ++jj) gmax = std::max(gmax, std::fabs(g_[jj]));
    const double lmax = gmax / std::max(s_.alpha, kAlphaFloor);
    const bool user = s_.ulam != nullptr;
    const int nlam = user ? s_.nulam : s_.nlambda;
    dvec lam(nlam);
    if (user) {
      for (int k = 0; k < nlam; ++k) lam[k] = s_.ulam[k];
    } else {
      const double ratio = (n_ < s_.p) ? 1e-2 : 1e-4;
      lam[0] = lmax;
      for (int k = 1; k < nlam; ++k)
        lam[k] = lmax * std::pow(ratio, static_cast<double>(k) / (nlam - 1));
    }
    double lam_prev = lmax, dr_prev = 0.0;
    for (int k = 0; k < nlam; ++k) {
      if (!user && k == 0) {
        // The first generated lambda is lambda_max: the null model (also
        // reported, by convention, when alpha < kAlphaFloor).
        record(o, lam[0], 0.0);
        lam_prev = lam[0];
        continue;
      }
      if (!solve(lam[k], lam_prev)) {
        o.status = kMaxit;
        o.status_at = k + 1;
        break;
      }
      const double dr = 1.0 - deviance() / nulldev_;
      record(o, lam[k], dr);
      if (!user && k + 1 >= kMnlam && (dr - dr_prev < kFdev || dr > kDevmax)) break;
      lam_prev = lam[k];
      dr_prev = dr;
    }
    o.npasses = npasses_;
  }
};

// Forms the cross products of FoldSums, one fold per task.
struct FoldSumsWorker : public RcppParallel::Worker {
  rr::FpEnv fp;
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; const double* y; const double* w;
  const std::vector<std::vector<int>>& test;  // the rows of each fold
  FoldSums& f;
  std::vector<int>& failed;
  FoldSumsWorker(const double* x_, const double* y_, const double* w_,
                 const std::vector<std::vector<int>>& te, FoldSums& f_, std::vector<int>& fl)
    : x(x_), y(y_), w(w_), test(te), f(f_), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        form(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  void form(std::size_t k) {
    const std::vector<int>& te = test[k];
    const int nt = static_cast<int>(te.size()), q = f.q, tile = 512;
    // Copied tile by tile. The columns of a tile lie a cache line more than
    // `tile` apart, so that they do not all start in the same cache set.
    const std::size_t ld = tile + 8;
    std::unique_ptr<double, FreeBuffer> buf(new_buffer(ld * q));
    dvec wt(tile), t(3 * tile);
    dvec& cross = f.cross[k];
    cross.assign(static_cast<std::size_t>(q) * q, 0.0);
    std::fill(buf.get() + ld * (q - 1), buf.get() + ld * q, 1.0);
    for (int off = 0; off < nt; off += tile) {
      const int m = std::min(tile, nt - off);
      const int* rows = te.data() + off;
      for (int j = 0; j < q - 1; ++j) {
        const double* src = j < q - 2 ? x + static_cast<std::size_t>(j) * f.n : y;
        double* dst = buf.get() + ld * j;
        if (off == 0) f.first[k][j] = src[rows[0]];
        if (f.same[k][j]) {
          const double first = f.first[k][j];
          for (int i = 0; i < m; ++i)
            if (src[rows[i]] != first) { f.same[k][j] = 0; break; }
        }
        const double c = f.centre[j];
        for (int i = 0; i < m; ++i) dst[i] = src[rows[i]] - c;
      }
      for (int i = 0; i < m; ++i) wt[i] = w[rows[i]];
      kn.gram(buf.get(), ld, q, wt.data(), nullptr, m, t.data(), cross.data(), nullptr);
    }
  }
};

struct PathWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const std::vector<PathSpec>& specs;
  std::vector<PathOut>& outs;
  PathWorker(const std::vector<PathSpec>& s, std::vector<PathOut>& o) : specs(s), outs(o) {}
  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t t = begin; t < end; ++t) {
      try {
        PathFitter f(specs[t]);
        f.run(outs[t]);
      } catch (...) {
        outs[t].status = kFailed;
      }
    }
  }
};

// Held-out deviance of one fold at the full-data lambdas: the fold's path is
// interpolated linearly in lambda (constant beyond its ends), as glmnet's
// predict does for a lambda between two fitted values.
struct FoldScore : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; int ldx, p;
  const double* y; const double* w;
  const std::vector<std::vector<int>>& test;
  const std::vector<PathOut>& outs;  // outs[k + 1] is fold k
  const dvec& lam;            // full-data lambdas
  std::vector<dvec>& dev;     // per fold: sum of w * deviance, per lambda
  dvec& wfold;                // per fold: sum of weights
  std::vector<int>& failed;   // per fold: 1 if scoring threw
  FoldScore(const double* x_, int ldx_, int p_, const double* y_, const double* w_,
            const std::vector<std::vector<int>>& te, const std::vector<PathOut>& o,
            const dvec& l, std::vector<dvec>& d, dvec& wf, std::vector<int>& fl)
    : x(x_), ldx(ldx_), p(p_), y(y_), w(w_), test(te), outs(o), lam(l), dev(d),
      wfold(wf), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        score(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  void score(std::size_t k) {
    const std::vector<int>& te = test[k];
    const PathOut& f = outs[k + 1];
    const int nt = static_cast<int>(te.size());
    const int L = static_cast<int>(lam.size());
    dvec& out = dev[k];
    out.assign(L, 0.0);
    double ws = 0.0;
    for (int i = 0; i < nt; ++i) ws += w[te[i]];
    wfold[k] = ws;
    // Held-out rows of the columns the fold's path ever uses, contiguous.
    std::vector<int> used;
    for (int c = 0; c < p; ++c) {
      for (int l = 0; l < f.L; ++l)
        if (f.beta[static_cast<std::size_t>(l) * p + c] != 0.0) { used.push_back(c); break; }
    }
    const int nu = static_cast<int>(used.size());
    dvec xt(static_cast<std::size_t>(nt) * nu);
    for (int u = 0; u < nu; ++u) {
      const double* xc = x + static_cast<std::size_t>(used[u]) * ldx;
      double* dst = xt.data() + static_cast<std::size_t>(u) * nt;
      for (int i = 0; i < nt; ++i) dst[i] = xc[te[i]];
    }
    dvec b(p), eta(nt), pr(nt), yt(nt), wt(nt);
    for (int i = 0; i < nt; ++i) {
      yt[i] = y[te[i]];
      wt[i] = w[te[i]];
    }
    std::vector<const double*> xu;
    std::vector<double> bu;
    int j = 0;  // fold path index: lam_f[j] >= s > lam_f[j + 1]
    for (int l = 0; l < L; ++l) {
      double a0;
      if (f.L == 0) {
        a0 = f.a0null;
        std::fill(b.begin(), b.end(), 0.0);
      } else {
        const double s = lam[l];
        int lo = 0;
        double fr = 0.0;
        if (f.L == 1 || s >= f.lambda[0]) {
          lo = 0;
        } else if (s <= f.lambda[f.L - 1]) {
          lo = f.L - 1;
        } else {
          while (!(f.lambda[j] >= s && s > f.lambda[j + 1])) ++j;
          lo = j;
          fr = (f.lambda[j] - s) / (f.lambda[j] - f.lambda[j + 1]);
        }
        const double* b1 = f.beta.data() + static_cast<std::size_t>(lo) * p;
        if (fr == 0.0) {
          a0 = f.a0[lo];
          for (int c = 0; c < p; ++c) b[c] = b1[c];
        } else {
          const double* b2 = b1 + p;
          a0 = (1.0 - fr) * f.a0[lo] + fr * f.a0[lo + 1];
          for (int c = 0; c < p; ++c) b[c] = (1.0 - fr) * b1[c] + fr * b2[c];
        }
      }
      xu.clear();
      bu.clear();
      for (int u = 0; u < nu; ++u) {
        if (b[used[u]] == 0.0) continue;
        xu.push_back(xt.data() + static_cast<std::size_t>(u) * nt);
        bu.push_back(b[used[u]]);
      }
      kn.lincomb_ptr(xu.data(), bu.data(), static_cast<int>(xu.size()), a0, nt,
                     eta.data());
      kn.sigmoid(eta.data(), nt, pr.data());
      out[l] = -2.0 * kn.loglik(yt.data(), pr.data(), wt.data(), nt, kCvPmin);
    }
  }
};

// Gaussian held-out loss of one fold at the full-data lambdas: the fold path was
// fitted on exactly those lambdas, so its k-th solution scores the k-th value
// (the last solution is carried over if the pass budget cut the path short).
struct FoldScoreGauss : public RcppParallel::Worker {
  rr::FpEnv fp;
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; int ldx, p;
  const double* y; const double* w;
  const std::vector<std::vector<int>>& test;
  const std::vector<PathOut>& outs;  // outs[k + 1] is fold k
  const FoldSums* sums;       // the folds' cross products (nullptr: score by rows)
  int L;
  std::vector<dvec>& dev;     // per fold: sum of w * squared error, per lambda
  dvec& wfold;
  std::vector<int>& failed;
  FoldScoreGauss(const double* x_, int ldx_, int p_, const double* y_, const double* w_,
                 const std::vector<std::vector<int>>& te, const std::vector<PathOut>& o,
                 const FoldSums* f, int L_, std::vector<dvec>& d, dvec& wf, std::vector<int>& fl)
    : x(x_), ldx(ldx_), p(p_), y(y_), w(w_), test(te), outs(o), sums(f), L(L_),
      dev(d), wfold(wf), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        score(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  // The held-out squared error of fold k for the coefficients b (nullptr: all
  // zero) and a0, from the fold's cross products C. On the common centre the
  // residual is a combination of the columns of C, with coefficients v = (-b,
  // 1, -d), so the error is v'Cv. Returns a negative value when the rows have
  // to be used: the terms of the sum are so much larger than the sum that it
  // would lose digits, or a sum is not finite.
  double from_sums(std::size_t k, const double* b, double a0, dvec& v, dvec& cv) const {
    const std::size_t q = sums->q;
    const double* C = sums->cross[k].data();
    const dvec& centre = sums->centre;
    double d = a0 - centre[p];
    v.assign(q, 0.0);
    if (b != nullptr) {
      for (int c = 0; c < p; ++c) {
        if (b[c] == 0.0) continue;
        v[c] = -b[c];
        d += centre[c] * b[c];
      }
    }
    v[p] = 1.0;
    v[p + 1] = -d;
    // cv[j] is the sum over i < j of v[i] C[i, j]; only i <= j is stored.
    cv.assign(q, 0.0);
    double sse = 0.0, size = 0.0;
    for (std::size_t j = 0; j < q; ++j) {
      const double vj = v[j];
      if (vj == 0.0) continue;
      const double* cj = C + j * q;
      sse += vj * (2.0 * cv[j] + vj * cj[j]);
      size += std::fabs(vj) * std::sqrt(cj[j]);  // bounds every term, by Cauchy-Schwarz
      for (std::size_t i = j + 1; i < q; ++i) cv[i] += vj * cj[i];
    }
    if (!std::isfinite(size * size) || !(sse > 0.0)) return -1.0;
    return size * size <= kCancelSse * sse ? sse : -1.0;
  }

  void score(std::size_t k) {
    const std::vector<int>& te = test[k];
    const PathOut& f = outs[k + 1];
    const int nt = static_cast<int>(te.size());
    dvec& out = dev[k];
    out.assign(L, 0.0);
    double ws = 0.0;
    for (int i = 0; i < nt; ++i) ws += w[te[i]];
    wfold[k] = ws;
    std::vector<int> todo;  // the lambdas to score by rows
    if (sums != nullptr) {
      dvec v, cv;
      for (int l = 0; l < L; ++l) {
        const int lo = std::min(l, f.L - 1);
        out[l] = f.L == 0 ? from_sums(k, nullptr, f.a0null, v, cv)
                          : from_sums(k, f.beta.data() + static_cast<std::size_t>(lo) * p,
                                      f.a0[lo], v, cv);
        if (!(out[l] >= 0.0)) todo.push_back(l);
      }
      if (todo.empty()) return;
    } else {
      for (int l = 0; l < L; ++l) todo.push_back(l);
    }
    std::vector<int> used;
    for (int c = 0; c < p; ++c) {
      for (int l = 0; l < f.L; ++l)
        if (f.beta[static_cast<std::size_t>(l) * p + c] != 0.0) { used.push_back(c); break; }
    }
    const int nu = static_cast<int>(used.size());
    dvec xt(static_cast<std::size_t>(nt) * nu);
    for (int u = 0; u < nu; ++u) {
      const double* xc = x + static_cast<std::size_t>(used[u]) * ldx;
      double* dst = xt.data() + static_cast<std::size_t>(u) * nt;
      for (int i = 0; i < nt; ++i) dst[i] = xc[te[i]];
    }
    dvec eta(nt), yt(nt), wt(nt);
    for (int i = 0; i < nt; ++i) {
      yt[i] = y[te[i]];
      wt[i] = w[te[i]];
    }
    std::vector<const double*> xu;
    std::vector<double> bu;
    for (int l : todo) {
      double a0;
      const double* b = nullptr;
      if (f.L == 0) {
        a0 = f.a0null;
      } else {
        const int lo = std::min(l, f.L - 1);
        a0 = f.a0[lo];
        b = f.beta.data() + static_cast<std::size_t>(lo) * p;
      }
      xu.clear();
      bu.clear();
      for (int u = 0; u < nu; ++u) {
        if (b == nullptr || b[used[u]] == 0.0) continue;
        xu.push_back(xt.data() + static_cast<std::size_t>(u) * nt);
        bu.push_back(b[used[u]]);
      }
      kn.lincomb_ptr(xu.data(), bu.data(), static_cast<int>(xu.size()), a0, nt, eta.data());
      double d = 0.0;
      for (int i = 0; i < nt; ++i) {
        const double r = yt[i] - eta[i];
        d += wt[i] * r * r;
      }
      out[l] = d;
    }
  }
};

// Counter-based generator (SplitMix64) for the fold assignment.
inline std::uint64_t splitmix64(std::uint64_t& state) {
  std::uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// Uniform integer in [0, bound) by rejection, free of modulo bias.
inline std::uint64_t below(std::uint64_t& state, std::uint64_t bound) {
  const std::uint64_t lim = (~std::uint64_t(0)) - ((~std::uint64_t(0)) % bound);
  for (;;) {
    const std::uint64_t r = splitmix64(state);
    if (r < lim) return r % bound;
  }
}

}  // namespace

// Random balanced fold ids: a uniform permutation of rep(1:nfolds, length = n).
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector enet_folds_cpp(int n, int nfolds, double seed) {
  Rcpp::IntegerVector out(n);
  std::vector<int> f(n);
  for (int i = 0; i < n; ++i) f[i] = i % nfolds + 1;
  std::uint64_t state = static_cast<std::uint64_t>(static_cast<std::int64_t>(seed));
  for (int i = n - 1; i > 0; --i) {
    const int j = static_cast<int>(below(state, static_cast<std::uint64_t>(i) + 1));
    std::swap(f[i], f[j]);
  }
  for (int i = 0; i < n; ++i) out[i] = f[i];
  return out;
}

// Full-data path plus K training-fold paths, and the CV curve.
// [[Rcpp::export(rng = false)]]
Rcpp::List enet_cv_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector y,
                       Rcpp::NumericVector w, Rcpp::IntegerVector foldid, int nfolds,
                       double alpha, Rcpp::NumericVector lambda, int nlambda,
                       bool standardize, bool intercept, double thresh, double maxit,
                       int nthreads, int fam) {
  const bool gauss = fam == kGaussian;
  const int n = x.nrow(), p = x.ncol();
  const double* xp = x.begin();
  const double* yp = y.begin();
  const double* wp = w.begin();
  const int K = nfolds;

  // Gaussian: form each fold's cross products once and share them between the
  // paths, unless they would take more memory than the design itself.
  FoldSums sums;
  bool shared = gauss && p <= kCovMax && static_cast<double>(K) * (p + 2) <= n;
  if (shared) {
    // The centres are the unweighted means: any value near a column's mean
    // serves. A sum that is finite also shows that the column is.
    const rr_simd::Kernels& kn = rr_simd::kernels();
    sums.n = n;
    sums.q = p + 2;
    sums.foldid = foldid.begin();
    sums.centre.assign(p + 1, 0.0);
    for (int j = 0; j <= p; ++j) {
      const double s = kn.sum(j < p ? xp + static_cast<std::size_t>(j) * n : yp, n);
      if (!std::isfinite(s)) shared = false;
      if (intercept) sums.centre[j] = s / n;
    }
  }
  if (!shared)
    for (R_xlen_t i = 0; i < x.size(); ++i)
      if (!std::isfinite(xp[i]))
        Rcpp::stop("enet: x contains NaN or +/-Inf values; aborting fit.");

  std::vector<std::vector<int>> test(K);
  std::vector<PathSpec> specs(K + 1);
  for (int t = 0; t <= K; ++t) {
    PathSpec& s = specs[t];
    s.x = xp; s.ldx = n; s.p = p; s.y = yp; s.w = wp;
    s.alpha = alpha; s.standardize = standardize; s.intercept = intercept;
    s.thresh = thresh; s.maxit = maxit; s.nlambda = nlambda; s.fam = fam;
    if (lambda.size() > 0) { s.ulam = lambda.begin(); s.nulam = lambda.size(); }
    if (shared) { s.sums = &sums; s.out = t - 1; }
  }
  for (int i = 0; i < n; ++i) {
    const int k = foldid[i] - 1;
    test[k].push_back(i);
    if (shared) continue;
    specs[0].rows.push_back(i);
    for (int t = 0; t < K; ++t) if (t != k) specs[t + 1].rows.push_back(i);
  }

  std::vector<PathOut> outs(K + 1);
  int workers = std::max(1, std::min(nthreads, K + 1));
  PathWorker pw(specs, outs);
  dvec lamfull;  // gaussian: the full-data lambdas the fold paths run on
  if (gauss) {
    if (shared) {
      sums.cross.resize(K);
      sums.first.assign(K, std::vector<double>(p + 1, 0.0));
      sums.same.assign(K, std::vector<char>(p + 1, 1));
      std::vector<int> sfailed(K, 0);
      FoldSumsWorker sw(xp, yp, wp, test, sums, sfailed);
      const int sworkers = std::max(1, std::min(nthreads, K));
      if (sworkers == 1) sw(0, K);
      else RcppParallel::parallelFor(0, K, sw, 1, sworkers);
      for (int k = 0; k < K; ++k)
        if (sfailed[k]) outs[0].status = kFailed;
    }
    // Stage 1: the full-data path, on the calling thread.
    if (outs[0].status == kOk) pw(0, 1);
    const PathOut& m0 = outs[0];
    if ((m0.status == kOk || m0.status == kMaxit) && m0.L > 0) {
      lamfull = m0.lambda;
      for (int t = 1; t <= K; ++t) {
        specs[t].ulam = lamfull.data();
        specs[t].nulam = static_cast<int>(lamfull.size());
      }
      // Stage 2: the K training-fold paths.
      if (workers == 1) pw(1, K + 1);
      else RcppParallel::parallelFor(1, K + 1, pw, 1, workers);
    }
  } else {
    if (workers == 1) pw(0, K + 1);
    else RcppParallel::parallelFor(0, K + 1, pw, 1, workers);
  }

  const PathOut& m = outs[0];
  Rcpp::IntegerVector fstatus(K), fat(K);
  for (int k = 0; k < K; ++k) { fstatus[k] = outs[k + 1].status; fat[k] = outs[k + 1].status_at; }
  bool fold_bad = false;
  for (int k = 0; k < K; ++k)
    if (outs[k + 1].status == kOneClass || outs[k + 1].status == kFailed) fold_bad = true;
  if ((m.status != kOk && m.status != kMaxit) || m.L == 0 || fold_bad)
    return Rcpp::List::create(
      Rcpp::Named("status") = m.status, Rcpp::Named("status_at") = m.status_at,
      Rcpp::Named("fold_status") = fstatus, Rcpp::Named("fold_status_at") = fat);

  const int L = m.L;
  std::vector<dvec> dev(K);
  dvec wfold(K, 0.0);
  std::vector<int> failed(K, 0);
  workers = std::max(1, std::min(nthreads, K));
  if (gauss) {
    FoldScoreGauss fg(xp, n, p, yp, wp, test, outs, shared ? &sums : nullptr, L, dev,
                      wfold, failed);
    if (workers == 1) fg(0, K);
    else RcppParallel::parallelFor(0, K, fg, 1, workers);
  } else {
    FoldScore fs(xp, n, p, yp, wp, test, outs, m.lambda, dev, wfold, failed);
    if (workers == 1) fs(0, K);
    else RcppParallel::parallelFor(0, K, fs, 1, workers);
  }
  for (int k = 0; k < K; ++k) {
    if (failed[k]) {
      fstatus[k] = kFailed;
      return Rcpp::List::create(
        Rcpp::Named("status") = m.status, Rcpp::Named("status_at") = m.status_at,
        Rcpp::Named("fold_status") = fstatus, Rcpp::Named("fold_status_at") = fat);
    }
  }

  // Reduce in fold order: cvm is the weighted mean of the fold deviances,
  // cvsd its standard error over the folds.
  double wtot = 0.0;
  for (int k = 0; k < K; ++k) wtot += wfold[k];
  Rcpp::NumericVector cvm(L), cvsd(L);
  for (int l = 0; l < L; ++l) {
    double a = 0.0;
    for (int k = 0; k < K; ++k) a += dev[k][l];
    const double mu = a / wtot;
    double ss = 0.0;
    for (int k = 0; k < K; ++k) {
      const double e = dev[k][l] / wfold[k] - mu;
      ss += wfold[k] * e * e;
    }
    cvm[l] = mu;
    cvsd[l] = std::sqrt(ss / wtot / (K - 1));
  }

  Rcpp::NumericMatrix beta(p, L);
  std::copy(m.beta.begin(), m.beta.end(), beta.begin());
  return Rcpp::List::create(
    Rcpp::Named("status") = m.status, Rcpp::Named("status_at") = m.status_at,
    Rcpp::Named("fold_status") = fstatus, Rcpp::Named("fold_status_at") = fat,
    Rcpp::Named("lambda") = Rcpp::NumericVector(m.lambda.begin(), m.lambda.end()),
    Rcpp::Named("a0") = Rcpp::NumericVector(m.a0.begin(), m.a0.end()),
    Rcpp::Named("beta") = beta,
    Rcpp::Named("dev.ratio") = Rcpp::NumericVector(m.devratio.begin(), m.devratio.end()),
    Rcpp::Named("nulldev") = m.nulldev, Rcpp::Named("npasses") = m.npasses,
    Rcpp::Named("cvm") = cvm, Rcpp::Named("cvsd") = cvsd,
    Rcpp::Named("nthreads_used") = std::max(1, std::min(nthreads, K + 1)));
}

// Linear predictors a0[l] + x %*% beta[, l] for each column l, by plain loops
// (no BLAS, so the result does not depend on the BLAS build or its threads).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix enet_link_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector a0,
                                  Rcpp::NumericMatrix beta) {
  const int n = x.nrow(), p = x.ncol(), m = beta.ncol();
  if (beta.nrow() != p) Rcpp::stop("enet: newdata has the wrong number of columns.");
  Rcpp::NumericMatrix out(n, m);
  dvec o(n), xc(n);
  const double* xp = x.begin();
  for (int l = 0; l < m; ++l) {
    std::fill(o.begin(), o.end(), a0[l]);
    for (int c = 0; c < p; ++c) {
      const double b = beta(c, l);
      if (b == 0.0) continue;
      std::copy(xp + static_cast<std::size_t>(c) * n, xp + static_cast<std::size_t>(c + 1) * n,
                xc.begin());
      for (int i = 0; i < n; ++i) o[i] += b * xc[i];
    }
    std::copy(o.begin(), o.end(), out.begin() + static_cast<std::size_t>(l) * n);
  }
  return out;
}
