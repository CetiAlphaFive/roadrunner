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
// interpolation. Every gaussian branch sits behind `fam == kGaussian`.
//
// Cross-validation: the full-data path and the K training-fold paths are
// independent tasks run over RcppParallel. Each training fold uses its own
// lambda sequence (or the user's); its coefficients are interpolated linearly
// in lambda at the full-data lambdas and scored on the held-out rows. Every
// task writes only its own slot and the CV curve is reduced in fold order, so
// results do not depend on the number of threads. No R API is touched inside
// a parallel region; inputs are read to raw pointers first and every failure
// is returned as a status code for the R side to report.

#include <Rcpp.h>
#include <RcppParallel.h>
#include "rr_fpenv.h"
// [[Rcpp::depends(RcppParallel)]]

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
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

// Status codes returned per path.
const int kOk = 0;
const int kMaxit = 1;      // pass budget exhausted; path truncated
const int kOneClass = 2;   // the rows hold a single class
const int kNoColumn = 3;   // every column is constant on the rows
const int kFailed = 9;     // unexpected failure (allocation)

// Reductions with sixteen partial sums in vector registers, combined in a
// fixed order: the result depends only on the data, never on the thread that
// computes it, and the loops run at vector speed. GCC and Clang lower the
// vector type to whatever the target offers; vectors never cross a function
// boundary, so the build is the same with or without AVX.
#if defined(__GNUC__)
typedef double v4d __attribute__((vector_size(32)));
#define ENET_LD4(v, ptr) std::memcpy(&(v), (ptr), sizeof(v4d))

inline double dot(const double* a, const double* b, int n) {
  v4d s0 = {0.0, 0.0, 0.0, 0.0}, s1 = s0, s2 = s0, s3 = s0;
  v4d a0, a1, a2, a3, b0, b1, b2, b3;
  int i = 0;
  for (; i + 15 < n; i += 16) {
    ENET_LD4(a0, a + i); ENET_LD4(a1, a + i + 4); ENET_LD4(a2, a + i + 8); ENET_LD4(a3, a + i + 12);
    ENET_LD4(b0, b + i); ENET_LD4(b1, b + i + 4); ENET_LD4(b2, b + i + 8); ENET_LD4(b3, b + i + 12);
    s0 += a0 * b0;
    s1 += a1 * b1;
    s2 += a2 * b2;
    s3 += a3 * b3;
  }
  const v4d s = (s0 + s1) + (s2 + s3);
  double t = (s[0] + s[1]) + (s[2] + s[3]);
  for (; i < n; ++i) t += a[i] * b[i];
  return t;
}

// sum_i x_i * q_i, and sum_i w_i * x_i^2 into vx, in one sweep.
inline double dot_wsq(const double* x, const double* q, const double* w, int n,
                      double& vx) {
  v4d g0 = {0.0, 0.0, 0.0, 0.0}, g1 = g0, v0 = g0, v1 = g0;
  v4d x0, x1, q0, q1, w0, w1;
  int i = 0;
  for (; i + 7 < n; i += 8) {
    ENET_LD4(x0, x + i); ENET_LD4(x1, x + i + 4);
    ENET_LD4(q0, q + i); ENET_LD4(q1, q + i + 4);
    ENET_LD4(w0, w + i); ENET_LD4(w1, w + i + 4);
    g0 += x0 * q0;
    g1 += x1 * q1;
    v0 += w0 * x0 * x0;
    v1 += w1 * x1 * x1;
  }
  const v4d gs = g0 + g1, vs = v0 + v1;
  double g = (gs[0] + gs[1]) + (gs[2] + gs[3]);
  double v = (vs[0] + vs[1]) + (vs[2] + vs[3]);
  for (; i < n; ++i) {
    g += x[i] * q[i];
    v += w[i] * x[i] * x[i];
  }
  vx = v;
  return g;
}

inline double sum(const double* a, int n) {
  v4d s0 = {0.0, 0.0, 0.0, 0.0}, s1 = s0, s2 = s0, s3 = s0;
  v4d a0, a1, a2, a3;
  int i = 0;
  for (; i + 15 < n; i += 16) {
    ENET_LD4(a0, a + i); ENET_LD4(a1, a + i + 4); ENET_LD4(a2, a + i + 8); ENET_LD4(a3, a + i + 12);
    s0 += a0;
    s1 += a1;
    s2 += a2;
    s3 += a3;
  }
  const v4d s = (s0 + s1) + (s2 + s3);
  double t = (s[0] + s[1]) + (s[2] + s[3]);
  for (; i < n; ++i) t += a[i];
  return t;
}

// Coordinate update q -= d * w * x fused with the sweep the next coordinate
// needs on the updated q: dot(xn, q), dot_wsq(xn, q, w) or sum(q). Each
// computes exactly what the update loop followed by the plain reduction
// computes (same per-element arithmetic, same partial sums, same order); it
// only saves a second pass over q.
inline double upd_dot(double* q, const double* w, const double* x, double d,
                      const double* xn, int n) {
  const v4d dv = {d, d, d, d};
  v4d s0 = {0.0, 0.0, 0.0, 0.0}, s1 = s0, s2 = s0, s3 = s0;
  v4d qa, wa, xa, na;
  int i = 0;
  for (; i + 15 < n; i += 16) {
    ENET_LD4(qa, q + i); ENET_LD4(wa, w + i); ENET_LD4(xa, x + i); ENET_LD4(na, xn + i);
    qa = qa - dv * wa * xa; std::memcpy(q + i, &qa, sizeof qa); s0 += na * qa;
    ENET_LD4(qa, q + i + 4); ENET_LD4(wa, w + i + 4); ENET_LD4(xa, x + i + 4); ENET_LD4(na, xn + i + 4);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 4, &qa, sizeof qa); s1 += na * qa;
    ENET_LD4(qa, q + i + 8); ENET_LD4(wa, w + i + 8); ENET_LD4(xa, x + i + 8); ENET_LD4(na, xn + i + 8);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 8, &qa, sizeof qa); s2 += na * qa;
    ENET_LD4(qa, q + i + 12); ENET_LD4(wa, w + i + 12); ENET_LD4(xa, x + i + 12); ENET_LD4(na, xn + i + 12);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 12, &qa, sizeof qa); s3 += na * qa;
  }
  const int tail = i;
  for (; i < n; ++i) q[i] -= d * w[i] * x[i];
  const v4d s = (s0 + s1) + (s2 + s3);
  double t = (s[0] + s[1]) + (s[2] + s[3]);
  for (i = tail; i < n; ++i) t += xn[i] * q[i];
  return t;
}

inline double upd_dot_wsq(double* q, const double* w, const double* x, double d,
                          const double* xn, int n, double& vx) {
  const v4d dv = {d, d, d, d};
  v4d g0 = {0.0, 0.0, 0.0, 0.0}, g1 = g0, v0 = g0, v1 = g0;
  v4d qa, wa, xa, na;
  int i = 0;
  for (; i + 7 < n; i += 8) {
    ENET_LD4(qa, q + i); ENET_LD4(wa, w + i); ENET_LD4(xa, x + i); ENET_LD4(na, xn + i);
    qa = qa - dv * wa * xa; std::memcpy(q + i, &qa, sizeof qa);
    g0 += na * qa;
    v0 += wa * na * na;
    ENET_LD4(qa, q + i + 4); ENET_LD4(wa, w + i + 4); ENET_LD4(xa, x + i + 4); ENET_LD4(na, xn + i + 4);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 4, &qa, sizeof qa);
    g1 += na * qa;
    v1 += wa * na * na;
  }
  const int tail = i;
  for (; i < n; ++i) q[i] -= d * w[i] * x[i];
  const v4d gs = g0 + g1, vs = v0 + v1;
  double g = (gs[0] + gs[1]) + (gs[2] + gs[3]);
  double v = (vs[0] + vs[1]) + (vs[2] + vs[3]);
  for (i = tail; i < n; ++i) {
    g += xn[i] * q[i];
    v += w[i] * xn[i] * xn[i];
  }
  vx = v;
  return g;
}

inline double upd_sum(double* q, const double* w, const double* x, double d, int n) {
  const v4d dv = {d, d, d, d};
  v4d s0 = {0.0, 0.0, 0.0, 0.0}, s1 = s0, s2 = s0, s3 = s0;
  v4d qa, wa, xa;
  int i = 0;
  for (; i + 15 < n; i += 16) {
    ENET_LD4(qa, q + i); ENET_LD4(wa, w + i); ENET_LD4(xa, x + i);
    qa = qa - dv * wa * xa; std::memcpy(q + i, &qa, sizeof qa); s0 += qa;
    ENET_LD4(qa, q + i + 4); ENET_LD4(wa, w + i + 4); ENET_LD4(xa, x + i + 4);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 4, &qa, sizeof qa); s1 += qa;
    ENET_LD4(qa, q + i + 8); ENET_LD4(wa, w + i + 8); ENET_LD4(xa, x + i + 8);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 8, &qa, sizeof qa); s2 += qa;
    ENET_LD4(qa, q + i + 12); ENET_LD4(wa, w + i + 12); ENET_LD4(xa, x + i + 12);
    qa = qa - dv * wa * xa; std::memcpy(q + i + 12, &qa, sizeof qa); s3 += qa;
  }
  const int tail = i;
  for (; i < n; ++i) q[i] -= d * w[i] * x[i];
  const v4d s = (s0 + s1) + (s2 + s3);
  double t = (s[0] + s[1]) + (s[2] + s[3]);
  for (i = tail; i < n; ++i) t += q[i];
  return t;
}
#undef ENET_LD4
#else
inline double dot(const double* a, const double* b, int n) {
  double s[4] = {0.0, 0.0, 0.0, 0.0};
  int i = 0;
  for (; i + 3 < n; i += 4)
    for (int k = 0; k < 4; ++k) s[k] += a[i + k] * b[i + k];
  double t = (s[0] + s[1]) + (s[2] + s[3]);
  for (; i < n; ++i) t += a[i] * b[i];
  return t;
}
inline double dot_wsq(const double* x, const double* q, const double* w, int n,
                      double& vx) {
  double g = 0.0, v = 0.0;
  for (int i = 0; i < n; ++i) {
    g += x[i] * q[i];
    v += w[i] * x[i] * x[i];
  }
  vx = v;
  return g;
}
inline double sum(const double* a, int n) {
  double t = 0.0;
  for (int i = 0; i < n; ++i) t += a[i];
  return t;
}
inline double upd_dot(double* q, const double* w, const double* x, double d,
                      const double* xn, int n) {
  for (int i = 0; i < n; ++i) q[i] -= d * w[i] * x[i];
  return dot(xn, q, n);
}
inline double upd_dot_wsq(double* q, const double* w, const double* x, double d,
                          const double* xn, int n, double& vx) {
  for (int i = 0; i < n; ++i) q[i] -= d * w[i] * x[i];
  return dot_wsq(xn, q, w, n, vx);
}
inline double upd_sum(double* q, const double* w, const double* x, double d, int n) {
  for (int i = 0; i < n; ++i) q[i] -= d * w[i] * x[i];
  return sum(q, n);
}
#endif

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
    if (!setup(o)) return;
    if (gauss_) path_gauss(o);
    else path(o);
  }

 private:
  const PathSpec& s_;
  const bool gauss_;
  int n_ = 0, pc_ = 0;
  std::vector<int> cols_;            // compact column -> original column
  dvec xs_;                          // n x pc standardised design
  dvec center_, scale_;
  dvec y_, wn_;                      // response, weights summing to one
  double nulldev_ = 0.0;             // null deviance, weighted mean scale
  double thr_ = 0.0;                 // convergence threshold
  double b0_ = 0.0;
  dvec beta_, bold_, v_, g_;
  dvec eta_, w_, q_;
  std::vector<char> inE_, strong_;
  std::vector<int> E_, nz_;
  double v0_ = 0.0;
  dvec ps_, wt_, pc_raw_;            // guarded probabilities, Newton weights,
                                     // probabilities clamped for the deviance
  bool probs_ok_ = false;            // ps_ / wt_ belong to the current eta
  double npasses_ = 0.0;

  bool setup(PathOut& o) {
    n_ = static_cast<int>(s_.rows.size());
    const int p = s_.p;
    const int* rows = s_.rows.data();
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
    dvec col(n_);
    cols_.clear();
    xs_.clear();
    xs_.reserve(static_cast<std::size_t>(n_) * p);
    for (int j = 0; j < p; ++j) {
      const double* xj = s_.x + static_cast<std::size_t>(j) * s_.ldx;
      bool constant = true;
      const double first = xj[rows[0]];
      for (int i = 0; i < n_; ++i) {
        col[i] = xj[rows[i]];
        if (col[i] != first) constant = false;
      }
      if (constant) continue;
      double m = 0.0;
      for (int i = 0; i < n_; ++i) m += wn_[i] * col[i];
      double var = 0.0;
      for (int i = 0; i < n_; ++i) {
        const double d = col[i] - m;
        var += wn_[i] * d * d;
      }
      const double sd = std::sqrt(var);
      if (!(sd > 0.0)) continue;
      const double c = s_.intercept ? m : 0.0;
      const double sc = s_.standardize ? sd : 1.0;
      const std::size_t off = xs_.size();
      xs_.resize(off + n_);
      double* dst = xs_.data() + off;
      for (int i = 0; i < n_; ++i) dst[i] = (col[i] - c) / sc;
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
    ps_.assign(n_, 0.0);
    wt_.assign(n_, 0.0);
    pc_raw_.assign(n_, 0.0);
    // Gradient at the null model.
    if (gauss_) {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - b0_);
      for (int i = 0; i < n_; ++i) w_[i] = wn_[i];
      v0_ = 1.0;
    } else {
      for (int i = 0; i < n_; ++i) q_[i] = wn_[i] * (y_[i] - p0);
    }
    for (int jj = 0; jj < pc_; ++jj) g_[jj] = dot(col_ptr(jj), q_.data(), n_);
    return true;
  }

  const double* col_ptr(int jj) const {
    return xs_.data() + static_cast<std::size_t>(jj) * n_;
  }

  // Fitted probability with the guard of the paper: within kPmin of 0 or 1
  // it is set to 0 or 1 and its Newton weight to kPmin.
  static inline double prob(double eta, double& wt) {
    const double pr = 1.0 / (1.0 + std::exp(-eta));
    if (pr < kPmin) { wt = kPmin; return 0.0; }
    if (pr > 1.0 - kPmin) { wt = kPmin; return 1.0; }
    wt = pr * (1.0 - pr);
    return pr;
  }


  void add_to_E(int jj) {
    inE_[jj] = 1;
    E_.push_back(jj);
  }

  // One cycle of coordinate descent over `list`, then the intercept. Each
  // coordinate's gradient sweep on q is fused with the previous coordinate's
  // q-update (and the intercept's sum with the last one); the arithmetic is
  // that of separate update and gradient loops. With `fresh`, v_j (the
  // weighted sum of squares under the current Newton weights) is computed in
  // the same sweep as the gradient.
  void cycle(const std::vector<int>& list, double l1, double l2, double& dlx,
             bool fresh) {
    double* q = q_.data();
    const double* w = w_.data();
    const int m = static_cast<int>(list.size());
    double g = 0.0;
    if (m > 0) {
      const int j0 = list[0];
      g = fresh ? dot_wsq(col_ptr(j0), q, w, n_, v_[j0]) : dot(col_ptr(j0), q, n_);
    }
    bool have_sum = false;
    double qsum = 0.0;
    for (int k = 0; k < m; ++k) {
      const int jj = list[k];
      const double* xj = col_ptr(jj);
      const double vj = v_[jj];
      const double bj = beta_[jj];
      const double u = g + vj * bj;
      const double au = std::fabs(u) - l1;
      const double bnew = au > 0.0 ? std::copysign(au, u) / (vj + l2) : 0.0;
      const bool last = k + 1 == m;
      const int jn = last ? -1 : list[k + 1];
      if (bnew == bj) {
        if (!last)
          g = fresh ? dot_wsq(col_ptr(jn), q, w, n_, v_[jn]) : dot(col_ptr(jn), q, n_);
        continue;
      }
      const double d = bnew - bj;
      beta_[jj] = bnew;
      dlx = std::max(dlx, vj * d * d);
      if (!last) {
        g = fresh ? upd_dot_wsq(q, w, xj, d, col_ptr(jn), n_, v_[jn])
                  : upd_dot(q, w, xj, d, col_ptr(jn), n_);
      } else if (s_.intercept) {
        qsum = upd_sum(q, w, xj, d, n_);
        have_sum = true;
      } else {
        for (int i = 0; i < n_; ++i) q[i] -= d * w[i] * xj[i];
      }
    }
    if (!s_.intercept) return;
    const double d0 = (have_sum ? qsum : sum(q, n_)) / v0_;
    if (d0 == 0.0) return;
    b0_ += d0;
    for (int i = 0; i < n_; ++i) q[i] -= d0 * w[i];
    dlx = std::max(dlx, v0_ * d0 * d0);
  }

  // Coordinate descent on E for the current quadratic approximation: a full
  // cycle over E, then cycles over the nonzero coefficients until they
  // settle, then another full cycle, until a full cycle changes nothing.
  bool cd(double l1, double l2) {
    bool fresh = true;  // first cycle of a Newton step: compute v_j as we go
    for (;;) {
      double dlx = 0.0;
      cycle(E_, l1, l2, dlx, fresh);
      fresh = false;
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) return true;
      nz_.clear();
      for (int jj : E_) if (beta_[jj] != 0.0) nz_.push_back(jj);
      for (;;) {
        double dlx2 = 0.0;
        cycle(nz_, l1, l2, dlx2, false);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
  }

  // eta = b0 + X b over the nonzero coefficients, four columns per sweep.
  void recompute_eta() {
    double* eta = eta_.data();
    nz_.clear();
    for (int jj : E_) if (beta_[jj] != 0.0) nz_.push_back(jj);
    const int m = static_cast<int>(nz_.size());
    int k = 0;
    for (; k + 3 < m; k += 4) {
      const double* x0 = col_ptr(nz_[k]);
      const double* x1 = col_ptr(nz_[k + 1]);
      const double* x2 = col_ptr(nz_[k + 2]);
      const double* x3 = col_ptr(nz_[k + 3]);
      const double b0 = beta_[nz_[k]], b1 = beta_[nz_[k + 1]];
      const double b2 = beta_[nz_[k + 2]], b3 = beta_[nz_[k + 3]];
      if (k == 0) {
        for (int i = 0; i < n_; ++i)
          eta[i] = b0_ + ((b0 * x0[i] + b1 * x1[i]) + (b2 * x2[i] + b3 * x3[i]));
      } else {
        for (int i = 0; i < n_; ++i)
          eta[i] += (b0 * x0[i] + b1 * x1[i]) + (b2 * x2[i] + b3 * x3[i]);
      }
    }
    if (k == 0) for (int i = 0; i < n_; ++i) eta[i] = b0_;
    for (; k < m; ++k) {
      const double* xj = col_ptr(nz_[k]);
      const double b = beta_[nz_[k]];
      for (int i = 0; i < n_; ++i) eta[i] += b * xj[i];
    }
  }

  // Newton (IRLS) loop on E. Converged when the Newton step moves no
  // coefficient by more than the threshold, measured as v_j * change^2.
  bool irls(double l1, double l2) {
    for (;;) {
      if (probs_ok_) {
        // probabilities at this eta were computed by residual(): reuse them
        for (int i = 0; i < n_; ++i) {
          w_[i] = wn_[i] * wt_[i];
          q_[i] = wn_[i] * (y_[i] - ps_[i]);
        }
      } else {
        for (int i = 0; i < n_; ++i) {
          double wt;
          const double pr = prob(eta_[i], wt);
          w_[i] = wn_[i] * wt;
          q_[i] = wn_[i] * (y_[i] - pr);
        }
      }
      v0_ = sum(w_.data(), n_);
      const double b0old = b0_;
      for (int jj : E_) bold_[jj] = beta_[jj];
      if (!cd(l1, l2)) return false;
      recompute_eta();
      probs_ok_ = false;
      double dlx = s_.intercept ? v0_ * (b0_ - b0old) * (b0_ - b0old) : 0.0;
      for (int jj : E_) {
        const double d = beta_[jj] - bold_[jj];
        dlx = std::max(dlx, v_[jj] * d * d);
      }
      if (dlx < thr_) return true;
    }
  }

  // Residual wn * (y - p) at the current fit, into q_. The guarded
  // probabilities and Newton weights are kept for the next Newton step at
  // this eta, and the clamped probabilities for the deviance.
  void residual() {
    for (int i = 0; i < n_; ++i) {
      const double pr = 1.0 / (1.0 + std::exp(-eta_[i]));
      double ps, wt;
      if (pr < kPmin) { ps = 0.0; wt = kPmin; }
      else if (pr > 1.0 - kPmin) { ps = 1.0; wt = kPmin; }
      else { ps = pr; wt = pr * (1.0 - pr); }
      ps_[i] = ps;
      wt_[i] = wt;
      pc_raw_[i] = std::min(std::max(pr, kPmin), 1.0 - kPmin);
      q_[i] = wn_[i] * (y_[i] - ps);
    }
    probs_ok_ = true;
  }

  // Weighted mean binomial deviance at the eta of the last residual()
  // (probabilities clamped to [kPmin, 1 - kPmin]).
  double deviance() const {
    double d = 0.0;
    for (int i = 0; i < n_; ++i) {
      const double pc = pc_raw_[i];
      d += wn_[i] * (y_[i] > 0.5 ? std::log(pc) : std::log(1.0 - pc));
    }
    return -2.0 * d;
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
      bool viol = false;
      for (int jj = 0; jj < pc_; ++jj) {
        if (inE_[jj] || !strong_[jj]) continue;
        g_[jj] = dot(col_ptr(jj), q_.data(), n_);
        if (std::fabs(g_[jj]) > l1) { add_to_E(jj); viol = true; }
      }
      if (viol) continue;
      for (int jj = 0; jj < pc_; ++jj) {
        if (inE_[jj] || strong_[jj]) continue;
        g_[jj] = dot(col_ptr(jj), q_.data(), n_);
        if (std::fabs(g_[jj]) > l1) { add_to_E(jj); strong_[jj] = 1; viol = true; }
      }
      if (!viol) return true;
    }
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
    const double cut = s_.alpha * (2.0 * lam - lam_prev);
    for (int jj = 0; jj < pc_; ++jj)
      strong_[jj] = inE_[jj] || std::fabs(g_[jj]) >= cut;
    for (;;) {
      if (!cd(l1, l2)) return false;
      recompute_eta();
      mse = residual_gauss();
      bool viol = false;
      for (int jj = 0; jj < pc_; ++jj) {
        if (inE_[jj] || !strong_[jj]) continue;
        g_[jj] = dot(col_ptr(jj), q_.data(), n_);
        if (std::fabs(g_[jj]) > l1) { add_to_E(jj); viol = true; }
      }
      if (viol) continue;
      for (int jj = 0; jj < pc_; ++jj) {
        if (inE_[jj] || strong_[jj]) continue;
        g_[jj] = dot(col_ptr(jj), q_.data(), n_);
        if (std::fabs(g_[jj]) > l1) { add_to_E(jj); strong_[jj] = 1; viol = true; }
      }
      if (!viol) return true;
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
    dvec b(p), eta(nt);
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
      for (int i = 0; i < nt; ++i) eta[i] = a0;
      for (int u = 0; u < nu; ++u) {
        const double bc = b[used[u]];
        if (bc == 0.0) continue;
        const double* xc = xt.data() + static_cast<std::size_t>(u) * nt;
        for (int i = 0; i < nt; ++i) eta[i] += bc * xc[i];
      }
      double d = 0.0;
      for (int i = 0; i < nt; ++i) {
        double pr = 1.0 / (1.0 + std::exp(-eta[i]));
        pr = std::min(std::max(pr, kCvPmin), 1.0 - kCvPmin);
        const int r = te[i];
        d += w[r] * (y[r] > 0.5 ? std::log(pr) : std::log(1.0 - pr));
      }
      out[l] = -2.0 * d;
    }
  }
};

// Gaussian held-out loss of one fold at the full-data lambdas: the fold path was
// fitted on exactly those lambdas, so its k-th solution scores the k-th value
// (the last solution is carried over if the pass budget cut the path short).
struct FoldScoreGauss : public RcppParallel::Worker {
  rr::FpEnv fp;
  const double* x; int ldx, p;
  const double* y; const double* w;
  const std::vector<std::vector<int>>& test;
  const std::vector<PathOut>& outs;  // outs[k + 1] is fold k
  int L;
  std::vector<dvec>& dev;     // per fold: sum of w * squared error, per lambda
  dvec& wfold;
  std::vector<int>& failed;
  FoldScoreGauss(const double* x_, int ldx_, int p_, const double* y_, const double* w_,
                 const std::vector<std::vector<int>>& te, const std::vector<PathOut>& o,
                 int L_, std::vector<dvec>& d, dvec& wf, std::vector<int>& fl)
    : x(x_), ldx(ldx_), p(p_), y(y_), w(w_), test(te), outs(o), L(L_), dev(d),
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
    dvec& out = dev[k];
    out.assign(L, 0.0);
    double ws = 0.0;
    for (int i = 0; i < nt; ++i) ws += w[te[i]];
    wfold[k] = ws;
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
    dvec eta(nt);
    for (int l = 0; l < L; ++l) {
      double a0;
      const double* b = nullptr;
      if (f.L == 0) {
        a0 = f.a0null;
      } else {
        const int lo = std::min(l, f.L - 1);
        a0 = f.a0[lo];
        b = f.beta.data() + static_cast<std::size_t>(lo) * p;
      }
      for (int i = 0; i < nt; ++i) eta[i] = a0;
      if (b != nullptr) {
        for (int u = 0; u < nu; ++u) {
          const double bc = b[used[u]];
          if (bc == 0.0) continue;
          const double* xc = xt.data() + static_cast<std::size_t>(u) * nt;
          for (int i = 0; i < nt; ++i) eta[i] += bc * xc[i];
        }
      }
      double d = 0.0;
      for (int i = 0; i < nt; ++i) {
        const double r = y[te[i]] - eta[i];
        d += w[te[i]] * r * r;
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
  for (R_xlen_t i = 0; i < x.size(); ++i)
    if (!std::isfinite(xp[i]))
      Rcpp::stop("enet: x contains NaN or +/-Inf values; aborting fit.");
  const double* yp = y.begin();
  const double* wp = w.begin();
  const int K = nfolds;

  std::vector<std::vector<int>> test(K);
  std::vector<PathSpec> specs(K + 1);
  for (int t = 0; t <= K; ++t) {
    PathSpec& s = specs[t];
    s.x = xp; s.ldx = n; s.p = p; s.y = yp; s.w = wp;
    s.alpha = alpha; s.standardize = standardize; s.intercept = intercept;
    s.thresh = thresh; s.maxit = maxit; s.nlambda = nlambda; s.fam = fam;
    if (lambda.size() > 0) { s.ulam = lambda.begin(); s.nulam = lambda.size(); }
  }
  for (int i = 0; i < n; ++i) {
    specs[0].rows.push_back(i);
    const int k = foldid[i] - 1;
    test[k].push_back(i);
    for (int t = 0; t < K; ++t) if (t != k) specs[t + 1].rows.push_back(i);
  }

  std::vector<PathOut> outs(K + 1);
  int workers = std::max(1, std::min(nthreads, K + 1));
  PathWorker pw(specs, outs);
  dvec lamfull;  // gaussian: the full-data lambdas the fold paths run on
  if (gauss) {
    // Stage 1: the full-data path, on the calling thread.
    pw(0, 1);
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
    FoldScoreGauss fg(xp, n, p, yp, wp, test, outs, L, dev, wfold, failed);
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
