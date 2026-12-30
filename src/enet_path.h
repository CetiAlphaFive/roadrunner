// src/enet_path.h
//
// The path fitter of the elastic net for models with one linear predictor:
// every lambda of one row subset, by coordinate descent. Included by enet.cpp
// (which describes the algorithm) and enet_multi.h. Include "fpcontract.h"
// first.
//
// The families differ in their quadratic approximation only (enet_loss.h). The
// squared-error loss needs one coordinate-descent solve per lambda, the others
// a Newton loop around it; for every family but the plain logistic model a
// Newton step that raises the objective is halved until it does not. A sparse
// design is never centred in memory: the centres enter through sums.
//
// Relaxed fits: after the path every active set is refitted without penalty,
// by a Cholesky solve (squared error) or Newton steps solved exactly, or by
// coordinate descent when coefficients have limits.
#ifndef ROADRUNNER_ENET_PATH_H
#define ROADRUNNER_ENET_PATH_H

#include <Rcpp.h>

#include "enet_loss.h"
#include "hal_bits.h"
#include "hal_cols.h"
#include "hal_eta.h"
#include "hal_inner.h"
#include "hal_paths.h"
#include "hal_scan.h"
#include "rr_simd.h"

namespace {

const double kPmin = 1e-9;       // fitted probabilities within this of 0/1 are snapped
const double kCvPmin = 1e-5;     // probability clamp of the held-out deviance
const double kFdev = 1e-5;       // stop: change in deviance ratio below this
const double kDevmax = 0.999;    // stop: deviance ratio above this
const int kMnlam = 5;            // stopping rules apply from this many lambdas on
const double kAlphaFloor = 1e-3; // alpha used for lambda_max when alpha is smaller
const int kBinomial = 0;         // family codes
const int kGaussian = 1;
const int kPoisson = 2;
const int kCox = 3;
const int kGlm = 4;              // any other link and variance (enet_loss.h)
const int kCovMax = 256;         // gaussian: most predictors solved on their cross products
const int kCovSparse = 1024;     // the same for a sparse design with at least
const double kCovCells = 0.125;  // this many nonzero cells per column and predictor
const double kCancel = 64.0;     // gaussian: largest mean square / variance taken from the sums
const double kCancelSse = 1024.0;  // gaussian: largest squared terms / held-out squared error, same
const double kCrossCost = 150.0;   // hal(): solve on cross products when X'q costs at most this
                                   // many passes over a column,
const int kCrossCols = 4;          // and there are at most this many columns per row
const double kCrossBits = 800.0;   // or, against HalBits, columns^2 / rows is at most this
const int kRebuild = 10;           // hal(): cd()'s residual is rebuilt at every tenth lambda
const double kFsml = 1e-5;       // gaussian stop: relative change in R^2 below this

// Status codes returned per path.
const int kOk = 0;
const int kMaxit = 1;      // pass budget exhausted; path truncated
const int kOneClass = 2;   // the rows hold a single class
const int kNoColumn = 3;   // every column is constant on the rows, or excluded
const int kPmax = 4;       // more than pmax variables have entered; path truncated
const int kBadStart = 5;   // the null model cannot be evaluated (invalid mean)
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

// Coefficient vectors of a path, compressed: only the nonzero entries.
struct Coefs {
  std::vector<std::size_t> start{0};
  std::vector<int> idx;
  std::vector<double> val;
  void push(int j, double b) { idx.push_back(j); val.push_back(b); }
  void end_column() { start.push_back(idx.size()); }
  int nnz(int l) const { return static_cast<int>(start[l + 1] - start[l]); }
  // b (length p, all zero) += f * column l
  void add_to(int l, double f, double* b) const {
    for (std::size_t k = start[l]; k < start[l + 1]; ++k) b[idx[k]] += f * val[k];
  }
  void clear_from(int l, double* b) const {
    for (std::size_t k = start[l]; k < start[l + 1]; ++k) b[idx[k]] = 0.0;
  }
};

// What one path fit needs: a row subset of the full design.
struct PathSpec {
  Design x;                   // full design
  int p = 0;
  const double* y = nullptr;  // full-length response
  const double* w = nullptr;  // full-length positive weights
  const double* off = nullptr;  // full-length offset (nullptr: none; gaussian: taken out of y)
  const double* pf = nullptr;   // penalty factors, length p (infinite: excluded)
  const double* lo = nullptr;   // coefficient limits on the scale of x, length p
  const double* hi = nullptr;
  bool limits = false;          // whether any limit is finite
  double ratio = -1.0;          // smallest generated lambda / largest (negative: default)
  int dfmax = -1, pmax = -1;    // most nonzero / most ever nonzero (negative: no limit)
  bool relax = false;           // refit every active set without penalty
  int maxp = 0;                 // largest active set that is refitted
  const CoxData* cox = nullptr;
  const GlmFamily* glm = nullptr;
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
  const ScanCols* scan = nullptr;  // hal(), gaussian: the nonzero cells of x (hal_scan.h)
  HalGrid* grid = nullptr;         // hal(): the paths run side by side (hal_paths.h),
  bool leads = false;              // and this one, the full-data path, gives the lambdas
};

// One fitted path, coefficients on the original scale.
struct PathOut {
  dvec lambda, a0, devratio;
  Coefs beta;
  dvec a0r, devratior;   // relaxed fits (empty unless asked for)
  Coefs betar;
  double nulldev = 0.0;  // null deviance, sum of weights times the mean
  double a0null = 0.0;   // intercept of the null model
  int L = 0;
  int status = kOk;
  int status_at = 0;     // 1-based lambda index where the path was cut
  bool relax_short = false;  // the pass budget ran out in a relaxed fit
  double npasses = 0.0;
  // Position of `s` on the path: between `lo` and `lo + 1`, a fraction `fr`
  // of the way; constant beyond the ends. `j` is where the search starts.
  void locate(double s, int& j, int& lo, double& fr) const {
    fr = 0.0;
    if (L == 1 || s >= lambda[0]) { lo = 0; return; }
    if (s <= lambda[L - 1]) { lo = L - 1; return; }
    while (!(lambda[j] >= s && s > lambda[j + 1])) ++j;
    lo = j;
    fr = (lambda[j] - s) / (lambda[j] - lambda[j + 1]);
  }
  // The path as it is when no more than `kept` lambdas are asked for (hal();
  // no relaxed fits).
  void cut(int kept) {
    if (L < kept) return;
    status = kOk;
    status_at = 0;
    L = kept;
    lambda.resize(kept);
    a0.resize(kept);
    devratio.resize(kept);
    beta.start.resize(kept + 1);
    beta.idx.resize(beta.start[kept]);
    beta.val.resize(beta.start[kept]);
  }
};

class PathFitter {
  friend class MultiFitter;  // enet_multi.h builds on the solver of one lambda

 public:
  explicit PathFitter(const PathSpec& s) : s_(s), gauss_(s.fam == kGaussian) {
    for (int j = 0; j < s.p; ++j) if (s.pf[j] == 0.0) unpen_ = true;
    guard_ = s.fam >= kPoisson || (s.fam == kBinomial && (unpen_ || s.off != nullptr));
  }

  void run(PathOut& o) {
    if (!(s_.sums != nullptr && setup_sums(o)) && !setup(o)) return;
    path(o);
    if (s_.relax && o.L > 0) relax(o);
  }

 private:
  const PathSpec& s_;
  const bool gauss_;
  const rr_simd::Kernels& kn_ = rr_simd::kernels();
  int n_ = 0, pc_ = 0;
  std::vector<int> cols_;            // compact column -> original column
  std::shared_ptr<double> xs_;  // n x pc standardised design
  dvec center_, scale_;
  dvec y_, wn_;                      // response, weights summing to one
  dvec off_;                         // offset on these rows (empty: none)
  dvec pf_, lo_, hi_;                // penalty factors and limits of the compact columns
  bool unpen_ = false;               // some predictor has penalty factor zero
  bool guard_ = false;               // Newton steps that raise the objective are halved
  std::shared_ptr<SparseCols> sx_;                    // sparse design: the rows of this fit
  dvec xw_;                          // sparse: sum of w x per column (raw x)
  double wtot_ = 0.0;                // sparse: sum of w_
  double sat_ = 0.0;                 // log-likelihood of the saturated model
  double dev_ = 0.0;                 // deviance at the eta of the last residual()
  CoxRisk cox_;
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
  std::vector<char> vdone_;          // sparse: v_ belongs to the current weights
  bool newton_ok_ = false;           // w_ and q_ belong to the current eta
  double npasses_ = 0.0;
  HalScan scan_;                     // hal(): estimates of the gradient, and per column
  bool lazy_ = false;                // hal(): the columns are made when needed, in
  HalCols made_;                     // here instead of xs_
  dvec gerr_;                        // how far g_ may be from correlate()'s value
  bool cross_ = false;               // hal(): solve on the cross products of E_
  bool scanned_ = false;             // scan_ holds the current q_
  HalEta sets_;                      // hal(): X b by coordinate sets
  HalBits bits_;                     // hal(), indicators: the members of E_
  HalScan row_;                      // the cross products of one member
  std::shared_ptr<double> cp_;       // they, cpm_ members so far, cpld_ apart
  std::size_t cpm_ = 0, cpld_ = 0;
  dvec grad_, ones_;                 // per member of E_: gradient, one
  std::vector<int> at_;              // the members being cycled, by place in E_
  HalInner inner_;                   // hal(): products of the nonzero members (hal_inner.h),
  std::vector<int> rank_;            // and the place of a column among them, or -1
  int solves_ = 0;                   // hal(): lambdas solved so far, and
  bool keep_ = false;                // whether cd() leaves its residual in q_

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
      if (same[j] || excluded(j)) continue;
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
    column_settings();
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

  bool excluded(int j) const { return !(s_.pf[j] < HUGE_VAL); }

  void column_settings() {
    const std::size_t pc = cols_.size();
    pf_.resize(pc);
    lo_.resize(pc);
    hi_.resize(pc);
    for (std::size_t jj = 0; jj < pc; ++jj) {
      pf_[jj] = s_.pf[cols_[jj]];
      lo_[jj] = s_.lo[cols_[jj]] * scale_[jj];
      hi_[jj] = s_.hi[cols_[jj]] * scale_[jj];
    }
  }

  // The minimiser over one coefficient, u = gradient + v * old value: soft
  // threshold, shrink, and clip to the limits.
  double update(int jj, double u, double vj, double l1, double l2) const {
    const double au = std::fabs(u) - l1 * pf_[jj];
    if (!(au > 0.0)) return 0.0;
    const double b = std::copysign(au, u) / (vj + l2 * pf_[jj]);
    return b > hi_[jj] ? hi_[jj] : (b < lo_[jj] ? lo_[jj] : b);
  }

  // The design on the rows of this fit (n_ rows with weights wn_). False when
  // no column is left.
  bool build_design(const int* rows) {
    // Standardise. A column whose values on these rows are all equal gets a
    // zero coefficient throughout (it is left out of the fit).
    const int p = s_.p;
    cols_.clear();
    const bool centred = s_.intercept || s_.fam == kCox;
    if (s_.x.sparse()) {
      setup_sparse(rows, centred);
      pc_ = static_cast<int>(cols_.size());
      return pc_ > 0;
    }
    // hal() needs few of the columns themselves (made_ takes them): here only
    // the centre and the scale of each, by way of one column of scratch that is
    // filled from the nonzero cells.
    lazy_ = s_.scan != nullptr && gauss_ && !unpen_;
    dvec scratch;
    std::vector<int> place;  // of the rows of the design in scratch; its last
                             // cell takes those that are not in this fit
    if (lazy_) {
      scratch.resize(static_cast<std::size_t>(n_) + 1);
      place.assign(s_.x.n, n_);
      for (int i = 0; i < n_; ++i) place[rows[i]] = i;
    } else {
      xs_.reset(new_buffer(static_cast<std::size_t>(n_) * p), FreeBuffer());
    }
    for (int j = 0; j < p; ++j) {
      if (excluded(j)) continue;
      const double* xj = s_.x.dense + static_cast<std::size_t>(j) * s_.x.n;
      double* col = lazy_ ? scratch.data() : xs_.get() + cols_.size() * static_cast<std::size_t>(n_);
      bool constant = true;
      if (lazy_) {
        std::fill(scratch.begin(), scratch.end(), 0.0);
        s_.scan->scatter(j, place.data(), col);
        for (int i = 1; i < n_ && constant; ++i) constant = col[i] == col[0];
      } else {
        const double first = xj[rows[0]];
        for (int i = 0; i < n_; ++i) {
          col[i] = xj[rows[i]];
          if (col[i] != first) constant = false;
        }
      }
      if (constant) continue;
      double m, var;
      kn_.moments(col, wn_.data(), n_, m, var);
      const double sd = std::sqrt(var);
      if (!(sd > 0.0)) continue;
      const double c = centred ? m : 0.0;
      const double sc = s_.standardize ? sd : 1.0;
      if (!lazy_) kn_.center_scale(col, n_, c, sc);
      cols_.push_back(j);
      center_.push_back(c);
      scale_.push_back(sc);
    }
    pc_ = static_cast<int>(cols_.size());
    if (lazy_ && pc_ <= kCovMax && n_ >= pc_) {
      // setup() is going to form all the cross products from xs_
      lazy_ = false;
      xs_.reset(new_buffer(static_cast<std::size_t>(n_) * pc_), FreeBuffer());
      for (int jj = 0; jj < pc_; ++jj) fill(jj, xs_.get() + static_cast<std::size_t>(jj) * n_);
    }
    if (lazy_) made_.setup(n_, pc_);
    return pc_ > 0;
  }

  // Column jj of the design on the rows of this fit, centred and scaled.
  void fill(int jj, double* col) const {
    const double* xj = s_.x.dense + static_cast<std::size_t>(cols_[jj]) * s_.x.n;
    for (int i = 0; i < n_; ++i) col[i] = xj[s_.rows[i]];
    kn_.center_scale(col, n_, center_[jj], scale_[jj]);
  }

  // hal(): makes column jj unless it is there. Nothing to do for the others.
  void need(int jj) {
    if (lazy_ && made_.get(jj) == nullptr) fill(jj, made_.make(jj));
  }

  bool setup(PathOut& o) {
    std::vector<int> own;  // with shared sums the rows are not listed in advance
    if (s_.sums != nullptr) {
      for (int i = 0; i < s_.sums->n; ++i)
        if (s_.sums->foldid[i] != s_.out + 1) own.push_back(i);
    }
    const std::vector<int>& train = s_.sums != nullptr ? own : s_.rows;
    n_ = static_cast<int>(train.size());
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
    if (s_.fam == kBinomial && (ones == 0.0 || ones == static_cast<double>(n_))) {
      o.status = kOneClass;
      return false;
    }
    for (int i = 0; i < n_; ++i) wn_[i] /= wsum;
    double ybar = 0.0;
    for (int i = 0; i < n_; ++i) ybar += wn_[i] * y_[i];

    if (s_.off != nullptr && !gauss_) {
      off_.resize(n_);
      for (int i = 0; i < n_; ++i) off_[i] = s_.off[rows[i]];
    }
    double p0 = 0.5;
    if (s_.fam == kCox) {
      b0_ = 0.0;
      cox_.setup(*s_.cox, train, wn_);
      if (!cox_.any_event()) {
        o.status = kOneClass;
        return false;
      }
    } else if (s_.fam == kPoisson || s_.fam == kGlm) {
      b0_ = 0.0;
      if (s_.fam == kPoisson) {
        if (!(ybar > 0.0)) {
          o.status = kOneClass;
          return false;
        }
        if (s_.intercept) b0_ = std::log(ybar);
        for (int i = 0; i < n_; ++i)
          if (y_[i] > 0.0) sat_ += wn_[i] * y_[i] * (std::log(y_[i]) - 1.0);
      } else if (s_.intercept) {
        b0_ = s_.glm->start(ybar);
      }
      if (s_.intercept && !off_.empty()) {
        double m = 0.0;
        for (int i = 0; i < n_; ++i) m += wn_[i] * off_[i];
        b0_ -= m;
      }
    } else if (gauss_) {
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
      // a response strictly between 0 and 1 (a proportion) has a saturated
      // log-likelihood below zero
      for (int i = 0; i < n_; ++i)
        if (y_[i] > 0.0 && y_[i] < 1.0)
          sat_ += wn_[i] * (y_[i] * std::log(y_[i]) + (1.0 - y_[i]) * std::log(1.0 - y_[i]));
      nulldev_ += 2.0 * sat_;
      o.nulldev = nulldev_ * wsum;
      o.a0null = b0_;
    }

    if (!build_design(rows)) {
      o.status = kNoColumn;
      return false;
    }
    column_settings();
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
    if (sp()) xw_.assign(pc_, 0.0);
    if (s_.fam != kGaussian && (s_.fam != kBinomial || !off_.empty())) {
      if (!null_model(o, wsum)) return false;
    } else if (gauss_) {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - b0_);
      for (int i = 0; i < n_; ++i) w_[i] = wn_[i];
      v0_ = 1.0;
    } else {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - p0);
    }
    std::vector<int> all(pc_);
    for (int jj = 0; jj < pc_; ++jj) all[jj] = jj;
    thr_ = s_.thresh * nulldev_;
    if (lazy_) null_gradient();
    else correlate(all);
    // An update costs pc operations on the cross products and two passes over a
    // column's nonzero cells without them.
    cov_ = gauss_ && n_ >= pc_ &&
      (pc_ <= kCovMax || (sp() && pc_ <= kCovSparse &&
        static_cast<double>(sx_->row.size()) >= kCovCells * pc_ * pc_));
    if (cov_) form_gram();
    // The cross products of a member of E cost one X'q, and an update on them
    // is over the members instead of the rows: worth it when X'q is cheap and
    // the members will not be many more than the rows. (alpha = 1: hal()'s.)
    const bool bits = lazy_ && s_.scan->val == nullptr && exact_zeros_free() &&
      std::equal(wn_.begin() + 1, wn_.end(), wn_.begin());
    const double pc = pc_;
    cross_ = s_.scan != nullptr && gauss_ && !cov_ && s_.alpha == 1.0 &&
      (bits ? pc * pc <= kCrossBits * n_ : pc <= static_cast<double>(kCrossCols) * n_) &&
      s_.scan->cost() <= kCrossCost * n_;
    if (bits && !cross_)
      bits_.setup(*s_.scan, s_.rows, wn_[0]);
    return true;
  }

  // hal(): the gradient at the null model, estimated (hal_scan.h). The columns
  // that can have the largest one, which gives lambda_max, are correlated.
  void null_gradient() {
    gerr_.assign(pc_, 0.0);
    scan_.load(*s_.scan, q_.data(), s_.rows);
    scanned_ = true;
    double least = 0.0;
    for (int jj = 0; jj < pc_; ++jj) {
      g_[jj] = scan_.estimate(cols_[jj], center_[jj], scale_[jj], gerr_[jj]);
      least = std::max(least, (std::fabs(g_[jj]) - gerr_[jj]) / pf_[jj]);
    }
    viol_.clear();
    for (int jj = 0; jj < pc_; ++jj)
      if (!((std::fabs(g_[jj]) + gerr_[jj]) / pf_[jj] < least)) viol_.push_back(jj);
    correlate(viol_);
    for (int jj : viol_) gerr_[jj] = 0.0;
  }

  // hal(): whether rounding may move the solution. A relaxed fit, dfmax and pmax
  // can hang on whether a coefficient is zero to the last bit.
  bool exact_zeros_free() const {
    return s_.scan != nullptr && !s_.relax && s_.dfmax < 0 && s_.pmax < 0;
  }

  bool sp() const { return s_.x.sparse(); }

  // The rows of this fit of a sparse design. The columns stay as they are;
  // centring and scaling are applied in the formulas that use them.
  void setup_sparse(const int* rows, bool centred) {
    sx_ = std::make_shared<SparseCols>();
    std::vector<int> pos(s_.x.n, -1);
    for (int i = 0; i < n_; ++i) pos[rows[i]] = i;
    for (int j = 0; j < s_.p; ++j) {
      if (excluded(j)) continue;
      const std::size_t from = sx_->row.size();
      double m = 0.0, first = 0.0;
      bool constant = true;
      for (int k = s_.x.ptr[j]; k < s_.x.ptr[j + 1]; ++k) {
        const int i = pos[s_.x.row[k]];
        const double v = s_.x.val[k];
        if (i < 0 || v == 0.0) continue;
        if (sx_->row.size() == from) first = v;
        else if (v != first) constant = false;
        sx_->row.push_back(i);
        sx_->val.push_back(v);
        m += wn_[i] * v;
      }
      const std::size_t nz = sx_->row.size() - from;
      double var = 0.0, wz = 1.0;
      for (std::size_t k = from; k < from + nz; ++k) {
        const double d = sx_->val[k] - m, wi = wn_[sx_->row[k]];
        var += wi * d * d;
        wz -= wi;
      }
      if (nz < static_cast<std::size_t>(n_)) var += std::max(0.0, wz) * m * m;
      const double sd = std::sqrt(var);
      if (nz == 0 || (constant && nz == static_cast<std::size_t>(n_)) || !(sd > 0.0)) {
        sx_->row.resize(from);
        sx_->val.resize(from);
        continue;
      }
      sx_->ptr.push_back(sx_->row.size());
      cols_.push_back(j);
      center_.push_back(centred ? m : 0.0);
      scale_.push_back(s_.standardize ? sd : 1.0);
    }
  }

  // The model without predictors: the intercept (if any) next to the offset,
  // by Newton steps from b0_. Leaves w_ and q_ at that model.
  bool null_model(PathOut& o, double wsum) {
    nulldev_ = 0.0;
    recompute_eta();
    residual();
    for (int tries = 0; !std::isfinite(deviance()); ++tries) {
      // a mean outside the family's range (an offset can do that): try larger
      // and smaller intercepts
      if (!s_.intercept || tries >= 60) {
        o.status = kBadStart;
        return false;
      }
      b0_ += (tries % 2 ? 1.0 : -1.0) * (tries + 1);
      recompute_eta();
      residual();
    }
    nulldev_ = deviance();
    thr_ = 1e-16 * nulldev_;
    if (nulldev_ > 0.0 && s_.intercept && !irls(0.0, 0.0)) {
      o.status = kBadStart;
      return false;
    }
    if (!newton_ok_) residual();
    npasses_ = 0.0;
    nulldev_ = deviance();
    o.nulldev = nulldev_ * wsum;
    o.a0null = b0_;
    if (!(nulldev_ > 0.0)) {
      o.status = kOneClass;
      return false;
    }
    return true;
  }

  // The weighted cross products of the standardised columns, and theirs with
  // the null model's residual (the gradient at the null model).
  void form_gram() {
    const std::size_t pc = pc_;
    gram_.assign(pc * pc, 0.0);
    xy_ = g_;
    if (sp()) {
      // sum w (x_j - c_j)(x_k - c_k) = sum w x_j x_k - c_j m_k - c_k m_j + c_j c_k
      // The products are added row by row, over the pairs of nonzero cells of
      // a row: sum_i nnz_i^2 / 2 of them, where going column by column takes
      // pc / 2 for every nonzero cell. An entry still takes its rows in the
      // order the columns list them.
      dvec m(pc, 0.0);
      std::vector<std::size_t> at(static_cast<std::size_t>(n_) + 1, 0);
      for (int r : sx_->row) ++at[r + 1];
      for (int i = 0; i < n_; ++i) at[i + 1] += at[i];
      std::vector<int> col(sx_->row.size());
      dvec val(sx_->row.size());
      {
        std::vector<std::size_t> next(at.begin(), at.end() - 1);
        for (std::size_t j = 0; j < pc; ++j)
          for (std::size_t t = sx_->ptr[j]; t < sx_->ptr[j + 1]; ++t) {
            const int r = sx_->row[t];
            m[j] += wn_[r] * sx_->val[t];
            col[next[r]] = static_cast<int>(j);
            val[next[r]++] = sx_->val[t];
          }
      }
      for (int i = 0; i < n_; ++i)
        for (std::size_t t = at[i]; t < at[i + 1]; ++t) {
          const double z = wn_[i] * val[t];
          double* to = gram_.data() + col[t] * pc;
          for (std::size_t u = t; u < at[i + 1]; ++u) to[col[u]] += z * val[u];
        }
      for (std::size_t j = 0; j < pc; ++j)
        for (std::size_t k = j; k < pc; ++k) {
          double& a = gram_[j * pc + k];
          a -= center_[j] * m[k] + center_[k] * m[j] - center_[j] * center_[k];
          a /= scale_[j] * scale_[k];
        }
    }
    const int tile = 512;
    dvec t(3 * tile);
    for (int off = 0; off < n_ && !sp(); off += tile)
      kn_.gram(xs_.get() + off, n_, pc_, wn_.data() + off, nullptr, std::min(tile, n_ - off), t.data(),
               gram_.data(), nullptr);
    for (std::size_t j = 0; j < pc; ++j)
      for (std::size_t k = j + 1; k < pc; ++k) gram_[k * pc + j] = gram_[j * pc + k];
    for (std::size_t j = 0; j < pc; ++j) v_[j] = gram_[j * pc + j];
  }

  const double* col_ptr(int jj) const {
    if (lazy_) return made_.get(jj);  // a member of E_, or correlated before
    return xs_.get() + static_cast<std::size_t>(jj) * n_;
  }

  void add_to_E(int jj) {
    inE_[jj] = 1;
    if (bits_.on()) bits_.add(cols_[jj], center_[jj], scale_[jj]);
    else need(jj);
    E_.push_back(jj);
  }

  // g_[jj] = x_jj . q for the columns in `list`, four at a time.
  void correlate(const std::vector<int>& list) {
    const int m = static_cast<int>(list.size());
    if (sp()) {
      const double sq = kn_.sum(q_.data(), n_);
      for (int jj : list) g_[jj] = (sx_->dot(jj, q_.data()) - center_[jj] * sq) / scale_[jj];
      return;
    }
    for (int k = 0; k < m; k += 4) {
      const int nd = std::min(4, m - k);
      const double* xn[4];
      double g[4];
      for (int t = 0; t < nd; ++t) {
        need(list[k + t]);
        xn[t] = col_ptr(list[k + t]);
      }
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
    int at[4];  // their places in E_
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
      int at[4], id[4], in[4], nd = 0;
      const double* xn[4];
      for (int t = 0; t < size; ++t) {
        if (!fresh && !(mask_[b] >> t & 1)) continue;
        at[nd] = t;
        in[nd] = 4 * b + t;
        id[nd] = E_[4 * b + t];
        xn[nd] = col_ptr(id[nd]);
        ++nd;
      }
      double* C = C_.data() + static_cast<std::size_t>(b) * 16;
      double g[4];
      if (bits_.on()) {
        bits_.sweep(kn_, q, pend.nu, pend.at, pend.d, pend.d0, nd, in, g);
        if (fresh) bits_.cross(b, C);
      } else {
        kn_.cd_sweep(q, w, pend.nu, pend.x, pend.d, pend.d0, nd, xn, n_, g,
                     fresh ? C : nullptr, false);
      }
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
        const double bnew = vj > 0.0 ? update(jj, g[k] + vj * bj, vj, l1, l2) : bj;
        if (bnew == bj) continue;
        const double d = bnew - bj;
        beta_[jj] = bnew;
        dlx = std::max(dlx, vj * d * d);
        for (int h = k + 1; h < nd; ++h) g[h] -= d * C[4 * at[k] + at[h]];
        pend.x[pend.nu] = xn[k];
        pend.at[pend.nu] = in[k];
        pend.d[pend.nu] = d;
        ++pend.nu;
      }
    }
    if (!s_.intercept) return;
    const double s = bits_.on()
      ? bits_.sweep(kn_, q, pend.nu, pend.at, pend.d, pend.d0, 0, nullptr, nullptr)
      : kn_.cd_sweep(q, w, pend.nu, pend.x, pend.d, pend.d0, 0,
                                  nullptr, n_, nullptr, nullptr, true);
    pend.nu = 0;
    pend.d0 = s / v0_;
    dlx = std::max(dlx, v0_ * pend.d0 * pend.d0);
    b0_ += pend.d0;
  }

  // hal(): the rest of the inner cycles of cd() over the members active_, on
  // their cross products (hal_inner.h). Leaves the changes of q_ to `pend`.
  bool cd_inner(double l1, double l2, Pending& pend) {
    auto apply = [&]() {
      kn_.cd_sweep(q_.data(), w_.data(), pend.nu, pend.x, pend.d, pend.d0, 0, nullptr, n_, nullptr,
                   nullptr, false);
      pend.nu = 0;
      pend.d0 = 0.0;
    };
    apply();
    const std::size_t m = active_.size();
    if (m > cpld_) {
      cp_.reset();
      cpld_ = std::min<std::size_t>(pc_, m + m / 8 + 8);
      cp_.reset(new_buffer(cpld_ * cpld_), FreeBuffer());
    }
    inner_.form(kn_, active_, w_.data(), n_, [&](int jj) { return col_ptr(jj); }, cp_.get(), cpld_);
    ones_.assign(m, 1.0);
    correlate(active_);
    grad_.resize(m);
    rank_.assign(pc_, -1);
    for (std::size_t k = 0; k < m; ++k) {
      grad_[k] = g_[active_[k]];
      bold_[active_[k]] = beta_[active_[k]];
      rank_[active_[k]] = static_cast<int>(k);
    }
    at_.clear();  // in the order of E_, as on the columns
    for (int jj : E_) if (rank_[jj] >= 0) at_.push_back(rank_[jj]);
    E_.swap(active_);
    double dlx;
    do {
      dlx = cycle_cross(l1, l2);
      npasses_ += 1.0;
    } while (npasses_ <= s_.maxit && !(dlx < thr_));
    E_.swap(active_);
    for (int jj : active_) {
      if (beta_[jj] == bold_[jj]) continue;
      if (pend.nu == 4) apply();
      pend.x[pend.nu] = col_ptr(jj);
      pend.d[pend.nu++] = beta_[jj] - bold_[jj];
    }
    return npasses_ <= s_.maxit;
  }

  // Coordinate descent on E for the current quadratic approximation: a full
  // cycle over E, then cycles over the nonzero coefficients until they
  // settle, then another full cycle, until a full cycle changes nothing. The
  // caller recomputes q afterwards, so changes still pending are dropped,
  // unless keep_ is set.
  bool cd(double l1, double l2) {
    if (sp()) return cd_sparse(l1, l2);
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
      if (dlx < thr_) {
        if (keep_ && bits_.on())
          bits_.sweep(kn_, q_.data(), pend.nu, pend.at, pend.d, pend.d0, 0, nullptr, nullptr);
        else if (keep_)
          kn_.cd_sweep(q_.data(), w_.data(), pend.nu, pend.x, pend.d, pend.d0, 0, nullptr, n_,
                       nullptr, nullptr, false);
        return true;
      }
      mask_.assign(nb, 0);
      for (int k = 0; k < m; ++k)
        if (beta_[E_[k]] != 0.0) mask_[k / 4] |= 1 << (k % 4);
      const bool products = lazy_ && exact_zeros_free() && !bits_.on();
      double wait = HalInner::kFirst;
      for (int done = 0;; ++done) {
        if (products && done == HalInner::kFirst) {
          active_.clear();
          for (int k = 0; k < m; ++k) if (mask_[k / 4] >> (k % 4) & 1) active_.push_back(E_[k]);
          wait = inner_.wait(active_, pc_);
        }
        if (products && done >= wait) {
          if (!cd_inner(l1, l2, pend)) return false;
          break;
        }
        double dlx2 = 0.0;
        cycle(l1, l2, dlx2, pend);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
  }

  const double* cross_row(std::size_t k) const { return cp_.get() + k * cpld_; }

  // extend_cross() from member k on, up to four members per pass over the
  // coordinate sets `used`, all of order 1. Returns the first member not done.
  std::size_t cross_by_four(std::size_t k, const std::vector<char>& used) {
    const std::size_t m = E_.size();
    const ScanCols& x = *s_.scan;
    std::size_t size = 0;
    for (std::size_t t = 0; t < used.size(); ++t)
      if (used[t]) size = std::max(size, x.sets[t].work4());
    std::vector<double> q(4 * static_cast<std::size_t>(x.n), 0.0), out(4 * x.set_of.size()),
      work(size);
    while (m - k > 1) {
      const int r = static_cast<int>(std::min<std::size_t>(4, m - k));
      const double* col[4];
      double sum[4] = {0.0, 0.0, 0.0, 0.0};
      for (int e = 0; e < 4; ++e) col[e] = col_ptr(E_[k + std::min(e, r - 1)]);
      for (int i = 0; i < n_; ++i) {
        double* z = q.data() + 4 * static_cast<std::size_t>(s_.rows[i]);
        for (int e = 0; e < 4; ++e) {
          z[e] = wn_[i] * col[e][i];
          sum[e] += z[e];
        }
      }
      for (std::size_t t = 0; t < used.size(); ++t)
        if (used[t])
          kn_.ramp_sums4(x.sets[t].grid(), r, q.data(), work.data(),
                         out.data() + 4 * static_cast<std::size_t>(x.sets[t].first));
      for (int e = 0; e < r; ++e, ++k) {
        double* c = cp_.get() + k * cpld_;
        for (std::size_t t = 0; t <= k; ++t) {
          const int jj = E_[t];
          c[t] = (out[4 * static_cast<std::size_t>(cols_[jj]) + e] - center_[jj] * sum[e]) /
            scale_[jj];
        }
        v_[E_[k]] = c[k];
      }
    }
    return k;
  }

  // hal(): the weighted cross products of the members that joined E_ since the
  // last call with every member. A member's are X'q for q = its weighted
  // column, which hal_scan.h gives for whole coordinate sets at once.
  void extend_cross() {
    const std::size_t m = E_.size(), old = cpm_;
    if (m == old) return;
    if (m > cpld_) {
      const std::size_t ld = std::min<std::size_t>(pc_, std::max<std::size_t>(2 * cpld_, m + 64));
      std::shared_ptr<double> to(new_buffer(ld * ld), FreeBuffer());
      for (std::size_t k = 0; k < old; ++k) std::copy_n(cross_row(k), old, to.get() + k * ld);
      cp_ = to;
      cpld_ = ld;
    }
    std::vector<char> used(s_.scan->sets.size(), 0);
    bool four = true;
    for (int jj : E_) {
      const int t = s_.scan->set_of[cols_[jj]];
      if (t < 0 || !s_.scan->sets[t].ramp()) four = false;
      else used[t] = 1;
    }
    dvec q(n_);
    for (std::size_t k = four ? cross_by_four(old, used) : old; k < m; ++k) {
      const double* x = col_ptr(E_[k]);
      for (int i = 0; i < n_; ++i) q[i] = wn_[i] * x[i];
      row_.load(*s_.scan, q.data(), s_.rows);
      double* c = cp_.get() + k * cpld_;
      double bound;
      for (std::size_t t = 0; t <= k; ++t) {
        const int jj = E_[t];
        c[t] = row_.estimate(cols_[jj], center_[jj], scale_[jj], bound);
      }
      v_[E_[k]] = c[k];
    }
    for (std::size_t t = 0; t < m; ++t) {
      double* c = cp_.get() + t * cpld_;
      for (std::size_t k = std::max(old, t + 1); k < m; ++k) c[k] = cross_row(k)[t];
    }
    cpm_ = m;
    ones_.assign(m, 1.0);
  }

  // One cycle of coordinate descent on the cross products over the members
  // at_. grad_ is brought up to date after every fourth change; in between, a
  // member's gradient is corrected for the changes still outstanding.
  double cycle_cross(double l1, double l2) {
    const int m = static_cast<int>(E_.size());
    double dlx = 0.0, d[4];
    const double* c[4];
    int nu = 0;
    auto apply = [&]() {
      kn_.cd_sweep(grad_.data(), ones_.data(), nu, c, d, 0.0, 0, nullptr, m, nullptr, nullptr, false);
      nu = 0;
    };
    for (int k : at_) {
      const int jj = E_[k];
      const double vj = v_[jj], bj = beta_[jj];
      if (!(vj > 0.0)) continue;
      double g = grad_[k];
      for (int t = 0; t < nu; ++t) g -= d[t] * c[t][k];
      const double bnew = update(jj, g + vj * bj, vj, l1, l2);
      if (bnew == bj) continue;
      beta_[jj] = bnew;
      d[nu] = bnew - bj;
      dlx = std::max(dlx, vj * d[nu] * d[nu]);
      c[nu++] = cross_row(k);
      if (nu == 4) apply();
    }
    if (nu > 0) apply();
    return dlx;
  }

  // cd() on the cross products of E_. q_ is the residual at the coefficients
  // on entry and is left alone: the caller recomputes it. With an intercept
  // the columns are centred, so it stays at the mean of y.
  bool cd_cross(double l1, double l2) {
    const int m = static_cast<int>(E_.size());
    extend_cross();
    // the gradient from q_, free of the rounding errors of earlier updates
    if (!scanned_) scan_.load(*s_.scan, q_.data(), s_.rows);
    scanned_ = true;
    grad_.resize(m);
    double bound;
    for (int k = 0; k < m; ++k) {
      const int jj = E_[k];
      grad_[k] = scan_.estimate(cols_[jj], center_[jj], scale_[jj], bound);
    }
    for (;;) {
      at_.resize(m);
      for (int k = 0; k < m; ++k) at_[k] = k;
      const double dlx = cycle_cross(l1, l2);
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) return true;
      at_.clear();
      for (int k = 0; k < m; ++k) if (beta_[E_[k]] != 0.0) at_.push_back(k);
      for (;;) {
        const double dlx2 = cycle_cross(l1, l2);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
  }

  // One cycle over the members of `list` for a sparse design, then the
  // intercept. The working residual is q_ + shift * w_, so that centring a
  // column costs nothing per row; sq is its sum.
  double cycle_sparse(const std::vector<int>& list, double l1, double l2, double& shift,
                      double& sq) {
    double* q = q_.data();
    const double* w = w_.data();
    double dlx = 0.0;
    for (int jj : list) {
      const double vj = v_[jj], bj = beta_[jj], c = center_[jj], sc = scale_[jj];
      if (!(vj > 0.0)) continue;
      const double g = (sx_->dot(jj, q) + shift * xw_[jj] - c * sq) / sc;
      const double bnew = update(jj, g + vj * bj, vj, l1, l2);
      if (bnew == bj) continue;
      const double d = bnew - bj, ds = d / sc;
      beta_[jj] = bnew;
      dlx = std::max(dlx, vj * d * d);
      for (std::size_t t = sx_->ptr[jj]; t < sx_->ptr[jj + 1]; ++t)
        q[sx_->row[t]] -= ds * w[sx_->row[t]] * sx_->val[t];
      shift += ds * c;
      sq -= ds * (xw_[jj] - c * wtot_);
    }
    if (s_.intercept) {
      const double d0 = sq / wtot_;
      dlx = std::max(dlx, wtot_ * d0 * d0);
      b0_ += d0;
      shift -= d0;
      sq = 0.0;
    }
    return dlx;
  }

  bool cd_sparse(double l1, double l2) {
    // Second moments of the members under the current weights (kept while the
    // weights stay, as they do for the squared-error loss).
    if (!gauss_ || wtot_ == 0.0) {
      wtot_ = kn_.sum(w_.data(), n_);
      vdone_.assign(pc_, 0);
    }
    for (int jj : E_) {
      if (vdone_[jj]) continue;
      double a = 0.0, b = 0.0;
      for (std::size_t t = sx_->ptr[jj]; t < sx_->ptr[jj + 1]; ++t) {
        const double x = sx_->val[t], wx = w_[sx_->row[t]] * x;
        a += wx;
        b += wx * x;
      }
      const double c = center_[jj];
      xw_[jj] = a;
      v_[jj] = std::max(0.0, b - 2.0 * c * a + c * c * wtot_) / (scale_[jj] * scale_[jj]);
      vdone_[jj] = 1;
    }
    double shift = 0.0, sq = kn_.sum(q_.data(), n_);
    for (;;) {
      const double dlx = cycle_sparse(E_, l1, l2, shift, sq);
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) return true;
      active_.clear();
      for (int jj : E_) if (beta_[jj] != 0.0) active_.push_back(jj);
      for (;;) {
        const double dlx2 = cycle_sparse(active_, l1, l2, shift, sq);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
  }

  // eta = b0 + X b over the nonzero coefficients (+ the offset).
  void recompute_eta() {
    linear_predictor();
    if (!off_.empty())
      for (int i = 0; i < n_; ++i) eta_[i] += off_[i];
  }

  void linear_predictor() {
    if (sp()) {
      double a0 = b0_;
      for (int jj : E_) if (beta_[jj] != 0.0) a0 -= center_[jj] * beta_[jj] / scale_[jj];
      std::fill(eta_.begin(), eta_.end(), a0);
      for (int jj : E_)
        if (beta_[jj] != 0.0) sx_->axpy(jj, beta_[jj] / scale_[jj], eta_.data());
      return;
    }
    std::vector<const double*> x;
    std::vector<double> b;
    double a0 = b0_;
    const bool by_set = exact_zeros_free();
    if (by_set) {
      sets_.start(*s_.scan);
      for (int jj : E_) if (beta_[jj] != 0.0) sets_.count(cols_[jj]);
    }
    int place = -1;
    for (int jj : E_) {
      ++place;
      if (beta_[jj] == 0.0) continue;
      const double bx = beta_[jj] / scale_[jj];
      if (by_set && sets_.take(cols_[jj], bx)) {
        a0 -= center_[jj] * bx;
        continue;
      }
      if (bits_.on()) {
        a0 -= center_[jj] * bx;
        bits_.take(place, bx);
        continue;
      }
      x.push_back(col_ptr(jj));
      b.push_back(beta_[jj]);
    }
    kn_.lincomb_ptr(x.data(), b.data(), static_cast<int>(x.size()), a0, n_,
                    eta_.data());
    if (by_set) sets_.add(s_.rows, eta_.data());
    if (bits_.on()) bits_.add_to(kn_, eta_.data());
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
      const double before = guard_ ? objective(l1, l2) : 0.0;
      if (!cd(l1, l2)) return false;
      recompute_eta();
      if (guard_) halve(before, b0old, l1, l2);
      double dlx = s_.intercept ? v0_ * (b0_ - b0old) * (b0_ - b0old) : 0.0;
      for (int jj : E_) {
        const double d = beta_[jj] - bold_[jj];
        dlx = std::max(dlx, v_[jj] * d * d);
      }
      if (dlx < thr_) return true;
    }
  }

  // Half the deviance plus the penalty, at the eta of the last residual().
  double objective(double l1, double l2) const {
    double pen = 0.0;
    for (int jj : E_) {
      const double b = beta_[jj];
      pen += pf_[jj] * (l1 * std::fabs(b) + 0.5 * l2 * b * b);
    }
    return 0.5 * (s_.fam == kBinomial ? deviance() : dev_) + pen;
  }

  // Newton's method can overshoot. If the step from (b0old, bold_) raised the
  // objective above `before`, go back half way until it no longer does.
  void halve(double before, double b0old, double l1, double l2) {
    const double slack = 1e-14 * (std::fabs(before) + nulldev_);
    for (int t = 0;; ++t) {
      residual();
      const double now = objective(l1, l2);
      if (std::isfinite(now) && now <= before + slack) return;
      if (!std::isfinite(before) && std::isfinite(now)) return;
      const bool stop = t >= 40;
      b0_ = stop ? b0old : 0.5 * (b0_ + b0old);
      for (int jj : E_) beta_[jj] = stop ? bold_[jj] : 0.5 * (beta_[jj] + bold_[jj]);
      recompute_eta();
      if (stop) {
        residual();
        return;
      }
    }
  }

  // Fitted probabilities at the current eta, the residual wn * (y - p) into
  // q_ and the Newton weights wn * p * (1 - p) into w_, guarded as in the
  // paper: within kPmin of 0 or 1 a probability counts as 0 or 1 and its
  // weight as kPmin.
  // For the other families: the working weights, the gradient and the
  // deviance (into dev_), see enet_loss.h.
  void residual() {
    if (s_.fam != kBinomial) {
      if (s_.fam == kPoisson) dev_ = poisson_step(eta_.data(), y_.data(), wn_.data(), n_, sat_, w_.data(), q_.data());
      else if (s_.fam == kCox) dev_ = cox_.step(eta_.data(), w_.data(), q_.data());
      else dev_ = s_.glm->step(eta_.data(), y_.data(), wn_.data(), n_, w_.data(), q_.data());
      newton_ok_ = true;
      return;
    }
    kn_.sigmoid(eta_.data(), n_, pr_.data());
    kn_.newton(y_.data(), pr_.data(), wn_.data(), n_, kPmin, w_.data(), q_.data());
    newton_ok_ = true;
  }

  // Weighted mean binomial deviance at the eta of the last residual()
  // (probabilities clamped to [kPmin, 1 - kPmin]).
  double deviance() const {
    if (s_.fam != kBinomial) return dev_;
    if (sat_ != 0.0) {  // proportions; the kernel takes 0 and 1 only
      double ll = 0.0;
      for (int i = 0; i < n_; ++i) {
        const double p = std::min(std::max(pr_[i], kPmin), 1.0 - kPmin);
        ll += wn_[i] * (y_[i] * std::log(p) + (1.0 - y_[i]) * std::log(1.0 - p));
      }
      return std::max(0.0, 2.0 * (sat_ - ll));
    }
    return -2.0 * kn_.loglik(y_.data(), pr_.data(), wn_.data(), n_, kPmin);
  }

  // hal(): kkt_violated() on estimates of the gradient (hal_scan.h). Only the
  // columns that are not certain to satisfy their condition are correlated.
  bool kkt_violated_scan(double l1) {
    if (gerr_.empty()) gerr_.assign(pc_, 0.0);
    scan_.load(*s_.scan, q_.data(), s_.rows);
    scanned_ = true;
    for (int pass = 0; pass < 2; ++pass) {
      viol_.clear();
      for (int jj = 0; jj < pc_; ++jj) {
        if (inE_[jj] || (strong_[jj] != 0) != (pass == 0)) continue;
        g_[jj] = scan_.estimate(cols_[jj], center_[jj], scale_[jj], gerr_[jj]);
        if (!(std::fabs(g_[jj]) + gerr_[jj] < l1 * pf_[jj])) viol_.push_back(jj);
      }
      if (join_violators(l1)) return true;
    }
    return false;
  }

  // hal(): whether |g_[jj]| >= cut, from the estimate where that is certain. q_
  // is still the residual the estimate was made from.
  bool reaches(int jj, double cut) {
    if (gerr_.empty() || gerr_[jj] == 0.0) return std::fabs(g_[jj]) >= cut;
    if (std::fabs(g_[jj]) - gerr_[jj] > cut) return true;
    if (std::fabs(g_[jj]) + gerr_[jj] < cut) return false;
    correlate(std::vector<int>(1, jj));
    gerr_[jj] = 0.0;
    return std::fabs(g_[jj]) >= cut;
  }

  // Correlates the columns of viol_ and adds the violators to E.
  bool join_violators(double l1) {
    if (bits_.on()) {  // (no dense column for a certain violator)
      std::vector<int> unsure;
      for (int jj : viol_)
        if (!(std::fabs(g_[jj]) - gerr_[jj] > l1 * pf_[jj])) unsure.push_back(jj);
      correlate(unsure);
    } else {
      correlate(viol_);
    }
    bool viol = false;
    for (int jj : viol_) {
      if (s_.scan != nullptr) gerr_[jj] = 0.0;
      if (!(std::fabs(g_[jj]) > l1 * pf_[jj])) continue;
      add_to_E(jj);
      strong_[jj] = 1;
      viol = true;
    }
    return viol;
  }

  // The KKT conditions at the current q, on the strong set first, then on
  // every other predictor. Violators join E; true when there are any.
  bool kkt_violated(double l1) {
    for (int pass = 0; pass < 2; ++pass) {
      viol_.clear();
      for (int jj = 0; jj < pc_; ++jj)
        if (!inE_[jj] && (strong_[jj] != 0) == (pass == 0)) viol_.push_back(jj);
      if (join_violators(l1)) return true;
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
      strong_[jj] = inE_[jj] || std::fabs(g_[jj]) >= cut * pf_[jj];
    for (;;) {
      if (!irls(l1, l2)) return false;
      if (!newton_ok_) residual();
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
      const double vj = v_[jj];
      const double bnew = update(jj, g[jj] + vj * bj, vj, l1, l2);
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
      if (inE_[jj] || !(std::fabs(g_[jj]) > l1 * pf_[jj])) continue;
      add_to_E(jj);
      viol = true;
    }
    return viol;
  }

  // Squared-error residual wn * (y - eta) into q_, recomputed exactly from the
  // coefficients; returns the weighted mean squared error.
  double residual_gauss() {
    scanned_ = false;
    double mse = 0.0;
    for (int i = 0; i < n_; ++i) {
      const double r = y_[i] - eta_[i];
      q_[i] = wn_[i] * r;
      mse += q_[i] * r;
    }
    return mse;
  }

  // hal(): the same from the residual cd() left in q_.
  double residual_kept() {
    scanned_ = false;
    double mse = 0.0;
    for (int i = 0; i < n_; ++i)
      if (wn_[i] > 0.0) mse += q_[i] * q_[i] / wn_[i];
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
      strong_[jj] = inE_[jj] || reaches(jj, cut * pf_[jj]);
    keep_ = lazy_ && exact_zeros_free() && !cross_ && ++solves_ % kRebuild != 0;
    for (;;) {
      if (!(cross_ ? cd_cross(l1, l2) : cd(l1, l2))) return false;
      // (the null model is rebuilt: the stopping rule reads the sign of its R^2)
      if (keep_ && std::any_of(E_.begin(), E_.end(), [&](int jj) { return beta_[jj] != 0.0; })) {
        mse = residual_kept();
      } else {
        recompute_eta();
        mse = residual_gauss();
      }
      if (!(s_.scan != nullptr ? kkt_violated_scan(l1) : kkt_violated(l1))) return true;
    }
  }

  // The coefficients on the original scale, appended to `out`.
  void store(Coefs& out, dvec& a0s) const {
    double a0 = b0_;
    for (int jj = 0; jj < pc_; ++jj) {
      if (beta_[jj] == 0.0) continue;
      const double b = beta_[jj] / scale_[jj];
      out.push(cols_[jj], b);
      a0 -= center_[jj] * b;
    }
    out.end_column();
    a0s.push_back(s_.fam == kCox ? 0.0 : a0);
  }

  void record(PathOut& o, double lam, double dr) {
    o.lambda.push_back(lam);
    o.devratio.push_back(dr);
    store(o.beta, o.a0);
    o.L += 1;
  }

  // The solution at `lam`; dr gets the fraction of deviance explained.
  bool solve_at(double lam, double lam_prev, double& dr) {
    if (gauss_) {
      double mse = 0.0;
      if (!solve_gauss(lam, lam_prev, mse)) return false;
      dr = 1.0 - mse / nulldev_;
      return true;
    }
    if (!solve(lam, lam_prev)) return false;
    dr = 1.0 - deviance() / nulldev_;
    return true;
  }

  // The model with only the unpenalised predictors, and the gradient there.
  bool solve_unpenalised(double& dr) {
    for (int jj = 0; jj < pc_; ++jj) if (pf_[jj] == 0.0) add_to_E(jj);
    if (E_.empty()) return true;
    std::vector<int> all(pc_);
    for (int jj = 0; jj < pc_; ++jj) all[jj] = jj;
    if (gauss_) {
      double mse;
      if (cov_) {
        if (!cd_cov(0.0, 0.0)) return false;
        mse = refresh_cov();
      } else {
        if (!cd(0.0, 0.0)) return false;
        recompute_eta();
        mse = residual_gauss();
        correlate(all);
      }
      dr = 1.0 - mse / nulldev_;
      return true;
    }
    if (!irls(0.0, 0.0)) return false;
    if (!newton_ok_) residual();
    correlate(all);
    dr = 1.0 - deviance() / nulldev_;
    return true;
  }

  void path(PathOut& o) {
    double dr_prev = 0.0;
    if (unpen_ && !solve_unpenalised(dr_prev)) {
      o.status = kMaxit;
      o.status_at = 1;
      return;
    }
    double gmax = 0.0;
    for (int jj = 0; jj < pc_; ++jj)
      if (pf_[jj] > 0.0) gmax = std::max(gmax, std::fabs(g_[jj]) / pf_[jj]);
    const double lmax = gmax / std::max(s_.alpha, kAlphaFloor);
    const bool follows = s_.grid != nullptr && !s_.leads;
    const bool user = s_.ulam != nullptr || follows;
    dvec lam;
    if (follows) {
      const std::vector<double>& given = s_.grid->lambdas();
      lam.assign(given.begin(), given.end());
    } else if (user) {
      lam.assign(s_.ulam, s_.ulam + s_.nulam);
    } else {
      lam.resize(s_.nlambda);
      const double ratio = s_.ratio > 0.0 ? s_.ratio : ((n_ < s_.p) ? 1e-2 : 1e-4);
      lam[0] = lmax;
      for (int k = 1; k < s_.nlambda; ++k)
        lam[k] = lmax * std::pow(ratio, static_cast<double>(k) / (s_.nlambda - 1));
    }
    const int nlam = static_cast<int>(lam.size());
    if (s_.leads) s_.grid->publish(std::vector<double>(lam.begin(), lam.end()));
    // Ridge keeps every column in the solve; the strong rule never prunes it.
    if (gauss_ && s_.alpha <= 0.0)
      for (int jj = 0; jj < pc_; ++jj) if (!inE_[jj]) add_to_E(jj);
    std::vector<char> ever(pc_, 0);
    int n_ever = 0;
    double lam_prev = lmax;
    bool ending = false;  // a fold that follows meets the stopping rule
    for (int k = 0; k < nlam; ++k) {
      if (follows && s_.grid->past(k, ending)) break;
      if (s_.leads) s_.grid->reach(k);
      if (!user && k == 0 && (!gauss_ || s_.alpha >= kAlphaFloor)) {
        // lambda_max: the null model (with the unpenalised predictors),
        // recorded without solving. For alpha below the floor the first
        // solution is not null: least squares solves it, the other families
        // report the null model by convention.
        record(o, lam[0], dr_prev);
        lam_prev = lam[0];
        continue;
      }
      double dr = 0.0;
      if (!solve_at(lam[k], lam_prev, dr)) {
        o.status = kMaxit;
        o.status_at = k + 1;
        break;
      }
      int nz = 0;
      if (s_.pmax >= 0 || s_.dfmax >= 0)
        for (int jj = 0; jj < pc_; ++jj) {
          if (beta_[jj] == 0.0) continue;
          ++nz;
          if (!ever[jj]) { ever[jj] = 1; ++n_ever; }
        }
      if (s_.pmax >= 0 && n_ever > s_.pmax) {
        o.status = kPmax;
        o.status_at = k + 1;
        break;
      }
      record(o, lam[k], dr);
      ending = false;
      if ((!user || (follows && s_.ulam == nullptr)) && k + 1 >= kMnlam) {
        // (each family by glmnet's rule; counts and survival look back over four steps)
        const bool flat = gauss_ ? dr - dr_prev < kFsml * dr
          : s_.fam == kPoisson ? dr - o.devratio[k - (kMnlam - 1)] < 10.0 * kFdev * dr
          : s_.fam == kCox ? dr - o.devratio[k - (kMnlam - 1)] < 100.0 * kFdev * dr
                               : dr - dr_prev < kFdev;
        ending = flat || dr > kDevmax || (s_.dfmax >= 0 && nz > s_.dfmax);
        if (ending && !user) break;
      }
      lam_prev = lam[k];
      dr_prev = dr;
    }
    o.npasses = npasses_;
  }

  // ---- Relaxed fits ------------------------------------------------------------

  // Copies the standardised column jj (n_ values) to dst.
  void dense_col(int jj, double* dst) const {
    if (!sp()) {
      std::copy(col_ptr(jj), col_ptr(jj) + n_, dst);
      return;
    }
    std::fill(dst, dst + n_, -center_[jj] / scale_[jj]);
    sx_->axpy(jj, 1.0 / scale_[jj], dst);
  }

  // Solves A d = b for a symmetric nonnegative definite A (m x m, by rows,
  // destroyed) by Cholesky factorisation. A column that depends linearly on
  // the ones before it gets a zero.
  static void solve_spd(std::vector<double>& A, std::vector<double>& b, int m) {
    std::vector<char> skip(m, 0);
    for (int j = 0; j < m; ++j) {
      double* aj = A.data() + static_cast<std::size_t>(j) * m;
      const double diag = aj[j];
      for (int k = 0; k < j; ++k) {
        const double* ak = A.data() + static_cast<std::size_t>(k) * m;
        if (skip[k]) { aj[k] = 0.0; continue; }
        double t = aj[k];
        for (int h = 0; h < k; ++h) t -= aj[h] * ak[h];
        aj[k] = t / ak[k];
      }
      double t = diag;
      for (int h = 0; h < j; ++h) t -= aj[h] * aj[h];
      if (!(t > 1e-11 * diag) || !(diag > 0.0)) skip[j] = 1;
      else aj[j] = std::sqrt(t);
    }
    for (int j = 0; j < m; ++j) {
      const double* aj = A.data() + static_cast<std::size_t>(j) * m;
      if (skip[j]) { b[j] = 0.0; continue; }
      for (int h = 0; h < j; ++h) b[j] -= aj[h] * b[h];
      b[j] /= aj[j];
    }
    for (int j = m - 1; j >= 0; --j) {
      if (skip[j]) { b[j] = 0.0; continue; }
      const double* aj = A.data() + static_cast<std::size_t>(j) * m;
      b[j] /= aj[j];
      for (int h = 0; h < j; ++h) b[h] -= aj[h] * b[j];
    }
  }

  // Newton steps on E_ without penalty, each solved exactly. X holds the
  // columns of E_ (dense, n_ rows apart) and one spare column.
  void newton_free(const dvec& X) {
    const int m = static_cast<int>(E_.size());
    const int q = m + (s_.intercept ? 1 : 0);
    const int tile = 512;
    dvec t(3 * tile), G;
    dvec Xt(static_cast<std::size_t>(tile + 8) * q);
    std::vector<double> A, b;
    const int steps = s_.fam == kCox ? 500 : 50;
    recompute_eta();
    residual();
    for (int it = 0; it < steps; ++it) {
      if (it > 0 && !newton_ok_) residual();
      G.assign(static_cast<std::size_t>(q) * q, 0.0);
      const std::size_t ld = tile + 8;
      for (int off = 0; off < n_; off += tile) {
        const int r = std::min(tile, n_ - off);
        for (int k = 0; k < m; ++k) {
          const double* src = X.data() + static_cast<std::size_t>(k) * n_ + off;
          std::copy(src, src + r, Xt.data() + ld * k);
        }
        if (q > m) std::fill(Xt.data() + ld * m, Xt.data() + ld * m + r, 1.0);
        kn_.gram(Xt.data(), ld, q, w_.data() + off, nullptr, r, t.data(), G.data(), nullptr);
      }
      correlate(E_);
      b.assign(q, 0.0);
      for (int k = 0; k < m; ++k) b[k] = g_[E_[k]];
      if (q > m) b[m] = kn_.sum(q_.data(), n_);
      A.assign(G.begin(), G.end());
      for (int j = 0; j < q; ++j)
        for (int k = j + 1; k < q; ++k) A[static_cast<std::size_t>(k) * q + j] = A[static_cast<std::size_t>(j) * q + k];
      solve_spd(A, b, q);
      const double before = objective(0.0, 0.0), b0old = b0_;
      for (int k = 0; k < m; ++k) {
        bold_[E_[k]] = beta_[E_[k]];
        beta_[E_[k]] += b[k];
      }
      if (q > m) b0_ += b[m];
      recompute_eta();
      halve(before, b0old, 0.0, 0.0);
      double dlx = q > m ? G[static_cast<std::size_t>(q) * q - 1] * (b0_ - b0old) * (b0_ - b0old) : 0.0;
      for (int k = 0; k < m; ++k) {
        const double d = beta_[E_[k]] - bold_[E_[k]];
        dlx = std::max(dlx, G[static_cast<std::size_t>(k) * q + k] * d * d);
      }
      newton_ok_ = true;  // halve() leaves the working response at this eta
      npasses_ += 1.0;
      if (dlx < thr_ || deviance() < 1e-6 * nulldev_) break;
    }
  }

  // Refits every distinct active set of the path without penalty (within the
  // coefficient limits). Active sets beyond maxp keep the fit before them.
  void relax(PathOut& o) {
    std::vector<int> comp(s_.p, -1);
    for (int jj = 0; jj < pc_; ++jj) comp[cols_[jj]] = jj;
    if (!gauss_) guard_ = true;
    int widest = 0;
    std::vector<int> uni;  // gaussian: every column any refitted set needs
    std::vector<int> place(pc_, -1);
    for (int l = 0; l < o.L; ++l) {
      if (o.beta.nnz(l) > s_.maxp) continue;
      widest = std::max(widest, o.beta.nnz(l));
      for (std::size_t t = o.beta.start[l]; t < o.beta.start[l + 1]; ++t) {
        const int jj = comp[o.beta.idx[t]];
        if (place[jj] < 0) { place[jj] = static_cast<int>(uni.size()); uni.push_back(jj); }
      }
    }
    // Exact solves need the columns side by side; a very large sparse problem
    // goes by coordinate descent instead.
    const std::size_t nu = uni.size();
    const bool exact = !s_.limits && widest <= 2000 &&
      (!sp() || cov_ || static_cast<double>(n_) * (gauss_ ? nu : widest) <= 5e7);
    dvec G, xy, X;
    if (gauss_ && exact) {
      if (cov_) {
        G.resize(nu * nu);
        xy.resize(nu);
        for (std::size_t a = 0; a < nu; ++a) {
          xy[a] = xy_[uni[a]];
          for (std::size_t b = 0; b < nu; ++b)
            G[a * nu + b] = gram_[static_cast<std::size_t>(uni[a]) * pc_ + uni[b]];
        }
      } else {
        X.resize(static_cast<std::size_t>(n_) * nu);
        for (std::size_t a = 0; a < nu; ++a) dense_col(uni[a], X.data() + a * n_);
        G.assign(nu * nu, 0.0);
        const int tile = 512;
        dvec t(3 * tile);
        for (int off = 0; off < n_ && nu > 0; off += tile)
          kn_.gram(X.data() + off, n_, static_cast<int>(nu), wn_.data() + off, nullptr,
                   std::min(tile, n_ - off), t.data(), G.data(), nullptr);
        for (std::size_t a = 0; a < nu; ++a)
          for (std::size_t b = a + 1; b < nu; ++b) G[b * nu + a] = G[a * nu + b];
        for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - b0_);
        correlate(uni);
        xy.resize(nu);
        for (std::size_t a = 0; a < nu; ++a) xy[a] = g_[uni[a]];
      }
    }
    int have = -1;  // the lambda whose active set the current solution has
    double dr = 0.0;
    for (int l = 0; l < o.L; ++l) {
      const int m = o.beta.nnz(l);
      const bool same = have >= 0 && m == o.beta.nnz(have) &&
        std::equal(o.beta.idx.begin() + o.beta.start[l], o.beta.idx.begin() + o.beta.start[l + 1],
                   o.beta.idx.begin() + o.beta.start[have]);
      if (m > s_.maxp && have < 0) {
        // nothing refitted yet: the penalised fit stands in
        for (std::size_t t = o.beta.start[l]; t < o.beta.start[l + 1]; ++t)
          o.betar.push(o.beta.idx[t], o.beta.val[t]);
        o.betar.end_column();
        o.a0r.push_back(o.a0[l]);
        o.devratior.push_back(o.devratio[l]);
        continue;
      }
      if (!same && m <= s_.maxp) {
        have = l;
        std::vector<double> warm(m);
        E_.clear();
        for (int t = 0; t < m; ++t) {
          const int jj = comp[o.beta.idx[o.beta.start[l] + t]];
          E_.push_back(jj);
          // from the relaxed fit before where that has the variable
          warm[t] = beta_[jj] != 0.0 && l > 0 ? beta_[jj]
                                              : o.beta.val[o.beta.start[l] + t] * scale_[jj];
        }
        std::fill(beta_.begin(), beta_.end(), 0.0);
        for (int t = 0; t < m; ++t) beta_[E_[t]] = warm[t];
        npasses_ = 0.0;
        if (gauss_ && exact) {
          std::vector<double> A(static_cast<std::size_t>(m) * m), b(m);
          for (int a = 0; a < m; ++a) {
            b[a] = xy[place[E_[a]]];
            for (int c = 0; c < m; ++c)
              A[static_cast<std::size_t>(a) * m + c] = G[static_cast<std::size_t>(place[E_[a]]) * nu + place[E_[c]]];
          }
          solve_spd(A, b, m);
          double fit = 0.0;
          for (int a = 0; a < m; ++a) {
            beta_[E_[a]] = b[a];
            fit += b[a] * xy[place[E_[a]]];
          }
          dr = fit / nulldev_;
        } else if (gauss_) {
          double mse = nulldev_;
          if (cov_) {
            refresh_cov();
            if (!cd_cov(0.0, 0.0)) o.relax_short = true;
            mse = refresh_cov();
          } else {
            csize_.assign(csize_.size(), 0);
            recompute_eta();
            residual_gauss();
            if (!cd(0.0, 0.0)) o.relax_short = true;
            recompute_eta();
            mse = residual_gauss();
          }
          dr = 1.0 - mse / nulldev_;
        } else if (m == 0) {
          b0_ = o.a0null;
          recompute_eta();
          residual();
          dr = 1.0 - deviance() / nulldev_;
        } else {
          if (exact) {
            X.resize(static_cast<std::size_t>(n_) * m);
            for (int t = 0; t < m; ++t) dense_col(E_[t], X.data() + static_cast<std::size_t>(t) * n_);
            newton_free(X);
          } else {
            recompute_eta();
            newton_ok_ = false;
            if (!irls(0.0, 0.0)) o.relax_short = true;
            recompute_eta();
            residual();
          }
          dr = 1.0 - deviance() / nulldev_;
        }
      }
      store(o.betar, o.a0r);
      o.devratior.push_back(dr);
    }
  }
};

}  // namespace

#endif
