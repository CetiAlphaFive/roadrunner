// roadrunner -- src/bgam.cpp
//
// Component-wise P-spline gradient boosting engine for bgam().
//
// Exports:
//   bgam_bspline_basis_cpp  -- B-spline design matrix (one predictor).
//   bgam_diff_penalty_cpp   -- difference penalty matrix P = D'D.
//   bgam_knot_penalty_cpp   -- the same for clamped or uneven knots.
//   bgam_gram_cpp           -- B_j'B_j or B_j'WB_j.
//   bgam_pencil_cpp         -- joint spectrum of B_j'B_j (B_j'WB_j with
//                              weights) and P_j (calibration of lambda_j).
//   bgam_prefactor_cpp      -- Cholesky of A_j = B_j'WB_j + lambda_j P_j
//                              (stored with the fit, used for standard errors).
//   bgam_boost_cpp          -- one boosting run.
//   bgam_cv_cpp             -- k-fold cross-validation of the number of steps.
//   bgam_predict_cpp        -- prediction on new data (link scale).
//
// The boosting loop works on the banded form of each design matrix (a row of
// a B-spline basis has degree + 1 adjacent nonzero entries); see BgamBasis.
//
// Determinism invariant:
//   The scan over predictors resolves ties by the LOWEST predictor index, in
//   the serial scan and when partial results of a threaded scan are joined,
//   and the fit of one base-learner does not depend on the thread that
//   computes it. The selection path is therefore identical for every
//   nthreads value. Cross-validation folds are independent serial runs.
//
// No RNG in C++ code. All random operations (CV fold assignment, bagging)
// are performed in R with set.seed().

// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
// [[Rcpp::plugins(cpp17)]]

// No fused multiply-add: with contraction on, a vectorised loop and the scalar
// loop that finishes it can round a*b + c differently, and which elements go
// through which depends on how the buffer happens to be aligned. Results
// would then differ from run to run on builds with FMA enabled. This header
// must come before every other include.
#include "fpcontract.h"

#define ARMA_NO_DEBUG

#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

using namespace Rcpp;
using namespace RcppParallel;

// ============================================================================
// Utility: stable sigmoid
// ============================================================================

static inline double bgam_sigmoid(double x) {
  if (x >= 0.0)
    return 1.0 / (1.0 + std::exp(-x));
  double e = std::exp(x);
  return e / (1.0 + e);
}

// ============================================================================
// bgam_bspline_basis_cpp
//
// Builds an n x K B-spline design matrix for a single predictor using the
// Cox-de Boor recursive algorithm with the given knot sequence.
//
// Arguments:
//   x      -- n training values for one predictor
//   knots  -- full knot sequence (clamped: each boundary repeated degree+1
//             times), length nknots + 2*(degree+1)
//   degree -- B-spline degree (1..5)
//
// Outside [knots.front(), knots.back()] every basis function continues along
// its tangent at the nearest boundary, so a fitted component is continuous
// and goes on as a straight line there, as in mboost and mgcv. CV, bagging
// and meep cross-fitting evaluate such points routinely.
//
// A point lies in one knot span, and only the degree + 1 basis functions
// that overlap that span are nonzero there, so the recursion is run on those
// entries only. The same entries are returned in banded form for the
// boosting engine (see BgamBasis).
//
// dense = false leaves the n x K matrix out (a 0 x 0 matrix is returned in
// its place); the banded form is enough for fitting and prediction.
//
// Returns a List with:
//   $B   -- n x K matrix (K = length(knots) - degree - 1)
//   $K   -- integer, number of B-spline columns
//   $off -- integer n-vector: 0-based first column of the stored entries
//   $val -- W x n matrix (W = min(degree + 1, K)): entry (k, i) is
//           B(i, off[i] + k)
// ============================================================================

// [[Rcpp::export]]
Rcpp::List bgam_bspline_basis_cpp(
    const arma::vec& x,
    const arma::vec& knots,
    int degree,
    bool dense = true
) {
  int n  = (int)x.n_elem;
  int nk = (int)knots.n_elem;
  int K  = nk - degree - 1;

  if (K < 1)
    Rcpp::stop("bgam_bspline_basis_cpp: not enough knots for given degree.");
  if (degree < 0)
    Rcpp::stop("bgam_bspline_basis_cpp: degree must be >= 0.");

  Rcpp::NumericMatrix B(dense ? n : 0, dense ? K : 0);   // zero-filled
  const int W = std::min(degree + 1, K);
  Rcpp::IntegerVector off(n);
  Rcpp::NumericMatrix val(W, n);

  double knot_lo = knots[0];
  double knot_hi = knots[nk - 1];
  const double* kb = knots.memptr();

  // Last non-degenerate span (knots[j] < knots[j+1]); -1 if all knots equal.
  int last_span = -1;
  for (int j = nk - 2; j >= 0; --j) {
    if (knots[j] < knots[j + 1]) { last_span = j; break; }
  }

  // Workspace: B-spline values of the current degree. Entries outside the
  // window of the current row are zero, and the window is cleared again
  // after the row.
  std::vector<double> bval(nk, 0.0);

  for (int i = 0; i < n; ++i) {
    // An out-of-range point is evaluated at the boundary; `over`, its signed
    // distance from there, brings in the slope below. (An infinite value
    // stays at the boundary.)
    double xi = x[i];
    double over = 0.0;
    if (xi < knot_lo) {
      if (std::isfinite(xi)) over = xi - knot_lo;
      xi = knot_lo;
    } else if (xi > knot_hi) {
      if (std::isfinite(xi)) over = xi - knot_hi;
      xi = knot_hi;
    }

    // Span of the (now in-range) point: knots[s] <= xi < knots[s+1]. For a
    // clamped knot vector the trailing spans [knot_hi, knot_hi] are
    // degenerate, so xi == knot_hi goes to the LAST NON-DEGENERATE span.
    int s;
    if (xi >= knot_hi) {
      s = last_span;
    } else {
      s = (int)(std::upper_bound(kb, kb + nk, xi) - kb) - 1;
    }
    // A NaN point, or a knot vector with all knots equal, has no span: the
    // row stays zero.
    if (s < 0 || s > nk - 2 || !(xi >= kb[s])) {
      off[i] = 0;
      continue;
    }
    bval[s] = 1.0;

    // Recurse up to degree d (de Boor recursion). The value at index j of
    // degree d depends on indices j and j + 1 of degree d - 1, so the
    // ascending update can be done in place; the nonzero indices of degree d
    // are s - d .. s.
    for (int d = 1; d <= degree; ++d) {
      const int new_sz = nk - 1 - d;
      const int j_lo = std::max(0, s - d);
      const int j_hi = std::min(s, new_sz - 1);
      for (int j = j_lo; j <= j_hi; ++j) {
        double left_span  = knots[j + d]     - knots[j];
        double right_span = knots[j + d + 1] - knots[j + 1];
        double t1 = 0.0, t2 = 0.0;
        if (left_span  > 0.0) t1 = (xi - knots[j])          / left_span  * bval[j];
        if (right_span > 0.0) t2 = (knots[j + d + 1] - xi)  / right_span * bval[j + 1];
        bval[j] = t1 + t2;
      }
      // Indices past the end of degree d (possible only for a knot vector
      // that is not clamped) are dropped.
      for (int j = j_hi + 1; j <= s; ++j) bval[j] = 0.0;
    }

    // With a clamped knot vector only the two outermost basis functions have
    // a slope at the boundary: +-degree / (their knot distance).
    if (over < 0.0) {
      const double span = knots[degree + 1] - knots[1];
      const double h = degree * over / span;
      if (span > 0.0) { bval[0] -= h; bval[1] += h; }
    } else if (over > 0.0) {
      const double span = knots[nk - 2] - knots[nk - 2 - degree];
      const double h = degree * over / span;
      if (span > 0.0) { bval[K - 2] -= h; bval[K - 1] += h; }
    }

    const int w_lo = std::max(0, s - degree);
    const int w_hi = std::min(s, K - 1);
    if (dense)
      for (int j = w_lo; j <= w_hi; ++j)
        B(i, j) = bval[j];
    const int o = std::min(w_lo, K - W);
    off[i] = o;
    for (int k = 0; k < W; ++k)
      val(k, i) = bval[o + k];

    for (int j = w_lo; j <= s; ++j) bval[j] = 0.0;
  }

  return Rcpp::List::create(
    Rcpp::Named("B")   = B,
    Rcpp::Named("K")   = K,
    Rcpp::Named("off") = off,
    Rcpp::Named("val") = val
  );
}

// ============================================================================
// bgam_diff_penalty_cpp
//
// Builds the dpen-th order difference penalty matrix P = D'D of size K x K.
// First-order difference matrix D_1: D[i,i]=-1, D[i,i+1]=1, size (K-1) x K.
// Higher orders: D_dpen = D_1 * D_{dpen-1} (recursive composition).
//
// Returns: K x K symmetric matrix P = D'D.
// ============================================================================

// [[Rcpp::export]]
arma::mat bgam_diff_penalty_cpp(int K, int dpen) {
  if (dpen < 1)
    Rcpp::stop("bgam_diff_penalty_cpp: dpen must be >= 1.");
  if (K <= dpen)
    Rcpp::stop("bgam_diff_penalty_cpp: K must be > dpen.");

  int rows = K - 1;
  arma::mat D(rows, K, arma::fill::zeros);
  for (int i = 0; i < rows; ++i) {
    D(i, i)     = -1.0;
    D(i, i + 1) =  1.0;
  }

  for (int d = 2; d <= dpen; ++d) {
    int new_rows = (int)D.n_rows - 1;
    if (new_rows < 1)
      Rcpp::stop("bgam_diff_penalty_cpp: K too small for requested dpen.");
    arma::mat D1(new_rows, (int)D.n_rows, arma::fill::zeros);
    for (int i = 0; i < new_rows; ++i) {
      D1(i, i)     = -1.0;
      D1(i, i + 1) =  1.0;
    }
    D = D1 * D;
  }

  return D.t() * D;
}

// ============================================================================
// bgam_knot_penalty_cpp
//
// Difference penalty P = D'D for a basis on any knot vector, with each
// difference divided by the knot distance it spans. The coefficients of the
// dpen-th derivative of sum(b_i B_i) are then D b, so P leaves polynomials of
// degree dpen - 1 in x unpenalised. The plain difference penalty above leaves
// sequences linear in the *index* alone, which is the same thing only when all
// knots, the boundary ones included, are evenly spaced: with repeated boundary
// knots it shrinks a straight line.
//
// Knots are first rescaled so that the average spacing is 1. For evenly spaced
// interior knots the inner rows are the plain differences, and the result does
// not depend on the units of x. Requires 1 <= dpen <= degree.
// ============================================================================

// [[Rcpp::export]]
arma::mat bgam_knot_penalty_cpp(const arma::vec& knots, int degree, int dpen) {
  const int K = (int)knots.n_elem - degree - 1;
  if (dpen < 1 || dpen > degree)
    Rcpp::stop("bgam_knot_penalty_cpp: dpen must be between 1 and degree.");
  if (K <= dpen)
    Rcpp::stop("bgam_knot_penalty_cpp: not enough knots for dpen.");
  const double lo = knots.front(), range = knots.back() - lo;
  if (!(range > 0.0))
    Rcpp::stop("bgam_knot_penalty_cpp: knots must span a positive range.");
  const arma::vec t = (knots - lo) / range * double(K - degree);

  arma::mat D = arma::eye<arma::mat>(K, K);
  for (int l = 1; l <= dpen; ++l) {
    const int q = degree - l + 1;            // degree before this derivative
    const int rows = (int)D.n_rows - 1;
    arma::mat Dn(rows, K);
    for (int i = 0; i < rows; ++i) {
      const double span = (t[i + l + q] - t[i + l]) / q;
      if (!(span > 0.0))
        Rcpp::stop("bgam_knot_penalty_cpp: too many tied knots.");
      Dn.row(i) = (D.row(i + 1) - D.row(i)) / span;
    }
    D = Dn;
  }
  return D.t() * D;
}


// ============================================================================
// bgam_chol_with_jitter
//
// Wrap arma::chol with adaptive ridge retry. Some LAPACK builds (notably
// macOS Accelerate) are stricter on near-singular matrices than Linux/Windows.
// Retry up to 6 times with geometrically growing jitter on the diagonal.
// Returns false only if all retries fail.
// ============================================================================
static inline bool bgam_chol_with_jitter(arma::mat& L, const arma::mat& A) {
  if (arma::chol(L, A, "lower")) return true;
  const arma::uword n = A.n_rows;
  const double base = std::max(1e-12, arma::trace(A) / static_cast<double>(std::max<arma::uword>(1, n)));
  double jitter = base * 1e-8;
  arma::mat I = arma::eye<arma::mat>(n, n);
  for (int k = 0; k < 6; ++k) {
    if (arma::chol(L, A + jitter * I, "lower")) return true;
    jitter *= 100.0;
  }
  return false;
}
// ============================================================================
// bgam_prefactor_cpp
//
// Cholesky factorisation of A_j = G_j + lambda * P_j, where G_j is B_j'B_j
// or, with prior weights, B_j'WB_j (see bgam_gram_cpp). The factor is stored
// with the fit and used for standard errors.
//
// Returns a List with:
//   $chol  -- K x K lower Cholesky factor L_j of A_j
// ============================================================================

// [[Rcpp::export]]
Rcpp::List bgam_prefactor_cpp(
    const arma::mat& BtB,
    const arma::mat& DtD,
    double lambda
) {
  arma::mat A = BtB + lambda * DtD;

  arma::mat L;
  bool ok = bgam_chol_with_jitter(L, A);
  if (!ok)
    Rcpp::stop("bgam_prefactor_cpp: Cholesky failed (A_j not positive "
               "definite). Check that lambda > 0 and B_j has full column "
               "rank.");

  return Rcpp::List::create(
    Rcpp::Named("chol") = L
  );
}

// ============================================================================
// Banded basis.
//
// A B-spline design matrix of degree d has at most d + 1 nonzero entries in
// each row, and they are adjacent. BgamBasis keeps, for every row, the first
// stored column and W adjacent values, where W is the widest run of nonzero
// entries in any row of the matrix. B'v, B beta and B'WB then cost n * W or
// n * W^2 operations instead of n * K or n * K^2. A matrix without this
// structure (one dense column, say) is handled the same way with W = K.
// ============================================================================

struct BgamBasis {
  int n = 0;                 // rows
  int K = 0;                 // columns of the design matrix
  int W = 1;                 // stored entries per row
  std::vector<int>    off;   // first stored column of each row (n)
  std::vector<double> val;   // n x W, row-major

  // Rows `rows` of this basis, in that order.
  BgamBasis subset(const std::vector<int>& rows) const {
    BgamBasis s;
    s.n = (int)rows.size();
    s.K = K;
    s.W = W;
    s.off.resize(s.n);
    s.val.resize((std::size_t)s.n * W);
    for (int i = 0; i < s.n; ++i) {
      const int r = rows[i];
      s.off[i] = off[r];
      std::copy(val.begin() + (std::size_t)r * W,
                val.begin() + (std::size_t)(r + 1) * W,
                s.val.begin() + (std::size_t)i * W);
    }
    return s;
  }
};

// Banded form of a dense column-major n x K matrix.
static BgamBasis bgam_basis_from_dense(const double* B, int n, int K) {
  BgamBasis b;
  b.n = n;
  b.K = K;
  std::vector<int> first(n, K), last(n, -1);
  for (int k = 0; k < K; ++k) {
    const double* col = B + (std::size_t)k * n;
    for (int i = 0; i < n; ++i) {
      if (col[i] != 0.0) {
        if (k < first[i]) first[i] = k;
        last[i] = k;
      }
    }
  }
  int W = 1;
  for (int i = 0; i < n; ++i)
    if (last[i] >= 0) W = std::max(W, last[i] - first[i] + 1);
  b.W = W;
  b.off.resize(n);
  for (int i = 0; i < n; ++i)
    b.off[i] = (last[i] < 0) ? 0 : std::min(first[i], K - W);
  b.val.assign((std::size_t)n * W, 0.0);
  for (int k = 0; k < K; ++k) {
    const double* col = B + (std::size_t)k * n;
    for (int i = 0; i < n; ++i) {
      const int d = k - b.off[i];
      if (d >= 0 && d < W) b.val[(std::size_t)i * W + d] = col[i];
    }
  }
  return b;
}

// The three passes over the rows are written once with the row width as a
// template argument, so the inner loops have a fixed trip count for the
// usual widths (1 for a linear base-learner, degree + 1 for a spline).

// r += B'g
template <int W>
static inline void bgam_btg_w(const int* off, const double* val,
                              const double* g, int n, double* r) {
  for (int i = 0; i < n; ++i) {
    const double gi = g[i];
    double* rr = r + off[i];
    const double* v = val + (std::size_t)i * W;
    for (int k = 0; k < W; ++k) rr[k] += gi * v[k];
  }
}

static inline void bgam_btg_any(const int* off, const double* val,
                                const double* g, int n, int W, double* r) {
  for (int i = 0; i < n; ++i) {
    const double gi = g[i];
    double* rr = r + off[i];
    const double* v = val + (std::size_t)i * W;
    for (int k = 0; k < W; ++k) rr[k] += gi * v[k];
  }
}

static void bgam_btg(const BgamBasis& b, const double* g, double* r) {
  const int* off = b.off.data();
  const double* val = b.val.data();
  switch (b.W) {
    case 1: bgam_btg_w<1>(off, val, g, b.n, r); break;
    case 2: bgam_btg_w<2>(off, val, g, b.n, r); break;
    case 3: bgam_btg_w<3>(off, val, g, b.n, r); break;
    case 4: bgam_btg_w<4>(off, val, g, b.n, r); break;
    case 5: bgam_btg_w<5>(off, val, g, b.n, r); break;
    case 6: bgam_btg_w<6>(off, val, g, b.n, r); break;
    default: bgam_btg_any(off, val, g, b.n, b.W, r);
  }
}

// G += B'WB (upper band: G[a * W + d] holds entry (a, a + d)) and, when g is
// given, r += B'g. w may be null for unit weights.
template <int W>
static inline void bgam_gram_w(const int* off, const double* val,
                               const double* w, const double* g, int n,
                               double* G, double* r) {
  for (int i = 0; i < n; ++i) {
    const double* v = val + (std::size_t)i * W;
    const double wi = w ? w[i] : 1.0;
    double* Gi = G + (std::size_t)off[i] * W;
    for (int a = 0; a < W; ++a) {
      const double wa = wi * v[a];
      double* Ga = Gi + (std::size_t)a * W;
      for (int c = a; c < W; ++c) Ga[c - a] += wa * v[c];
    }
    if (g) {
      const double gi = g[i];
      double* rr = r + off[i];
      for (int k = 0; k < W; ++k) rr[k] += gi * v[k];
    }
  }
}

static inline void bgam_gram_any(const int* off, const double* val,
                                 const double* w, const double* g, int n,
                                 int W, double* G, double* r) {
  for (int i = 0; i < n; ++i) {
    const double* v = val + (std::size_t)i * W;
    const double wi = w ? w[i] : 1.0;
    double* Gi = G + (std::size_t)off[i] * W;
    for (int a = 0; a < W; ++a) {
      const double wa = wi * v[a];
      double* Ga = Gi + (std::size_t)a * W;
      for (int c = a; c < W; ++c) Ga[c - a] += wa * v[c];
    }
    if (g) {
      const double gi = g[i];
      double* rr = r + off[i];
      for (int k = 0; k < W; ++k) rr[k] += gi * v[k];
    }
  }
}

static void bgam_gram(const BgamBasis& b, const double* w, const double* g,
                      double* G, double* r) {
  const int* off = b.off.data();
  const double* val = b.val.data();
  switch (b.W) {
    case 1: bgam_gram_w<1>(off, val, w, g, b.n, G, r); break;
    case 2: bgam_gram_w<2>(off, val, w, g, b.n, G, r); break;
    case 3: bgam_gram_w<3>(off, val, w, g, b.n, G, r); break;
    case 4: bgam_gram_w<4>(off, val, w, g, b.n, G, r); break;
    case 5: bgam_gram_w<5>(off, val, w, g, b.n, G, r); break;
    case 6: bgam_gram_w<6>(off, val, w, g, b.n, G, r); break;
    default: bgam_gram_any(off, val, w, g, b.n, b.W, G, r);
  }
}

// F += c * (B beta)
template <int W>
static inline void bgam_addfit_w(const int* off, const double* val,
                                 const double* beta, int n, double c,
                                 double* F) {
  for (int i = 0; i < n; ++i) {
    const double* v = val + (std::size_t)i * W;
    const double* bb = beta + off[i];
    double s = 0.0;
    for (int k = 0; k < W; ++k) s += v[k] * bb[k];
    F[i] += c * s;
  }
}

static inline void bgam_addfit_any(const int* off, const double* val,
                                   const double* beta, int n, int W, double c,
                                   double* F) {
  for (int i = 0; i < n; ++i) {
    const double* v = val + (std::size_t)i * W;
    const double* bb = beta + off[i];
    double s = 0.0;
    for (int k = 0; k < W; ++k) s += v[k] * bb[k];
    F[i] += c * s;
  }
}

static void bgam_addfit(const BgamBasis& b, const double* beta, double c,
                        double* F) {
  const int* off = b.off.data();
  const double* val = b.val.data();
  switch (b.W) {
    case 1: bgam_addfit_w<1>(off, val, beta, b.n, c, F); break;
    case 2: bgam_addfit_w<2>(off, val, beta, b.n, c, F); break;
    case 3: bgam_addfit_w<3>(off, val, beta, b.n, c, F); break;
    case 4: bgam_addfit_w<4>(off, val, beta, b.n, c, F); break;
    case 5: bgam_addfit_w<5>(off, val, beta, b.n, c, F); break;
    case 6: bgam_addfit_w<6>(off, val, beta, b.n, c, F); break;
    default: bgam_addfit_any(off, val, beta, b.n, b.W, c, F);
  }
}

// ============================================================================
// Small dense helpers for the K x K systems (row-major storage).
// ============================================================================

// A = G + lambda * P, with G in upper-band form and P dense (symmetric).
static void bgam_fill_A(const double* G, int K, int W, const double* P,
                        double lambda, double* A) {
  for (int a = 0; a < K * K; ++a) A[a] = lambda * P[a];
  for (int a = 0; a < K; ++a) {
    A[a * K + a] += G[(std::size_t)a * W];
    for (int d = 1; d < W && a + d < K; ++d) {
      const double gv = G[(std::size_t)a * W + d];
      A[a * K + a + d]   += gv;
      A[(a + d) * K + a] += gv;
    }
  }
}

// beta' G beta, with G in upper-band form.
static double bgam_quad(const double* G, int K, int W, const double* beta) {
  double q = 0.0;
  for (int a = 0; a < K; ++a) {
    double s = 0.5 * G[(std::size_t)a * W] * beta[a];
    for (int d = 1; d < W && a + d < K; ++d)
      s += G[(std::size_t)a * W + d] * beta[a + d];
    q += beta[a] * s;
  }
  return 2.0 * q;
}

// Lower Cholesky factor in place (the strict upper triangle is not read
// afterwards). False if a pivot is not positive and finite.
static bool bgam_chol_inplace(double* A, int K) {
  for (int j = 0; j < K; ++j) {
    double* Aj = A + (std::size_t)j * K;
    double d = Aj[j];
    for (int k = 0; k < j; ++k) d -= Aj[k] * Aj[k];
    if (!(d > 0.0) || !std::isfinite(d)) return false;
    d = std::sqrt(d);
    Aj[j] = d;
    for (int i = j + 1; i < K; ++i) {
      double* Ai = A + (std::size_t)i * K;
      double s = Ai[j];
      for (int k = 0; k < j; ++k) s -= Ai[k] * Aj[k];
      Ai[j] = s / d;
    }
  }
  return true;
}

// L = chol(A), retrying with a growing ridge on the diagonal exactly as
// bgam_chol_with_jitter does. A is left unchanged.
static bool bgam_chol_jitter(const double* A, double* L, int K) {
  std::copy(A, A + (std::size_t)K * K, L);
  if (bgam_chol_inplace(L, K)) return true;
  double tr = 0.0;
  for (int a = 0; a < K; ++a) tr += A[(std::size_t)a * K + a];
  const double base = std::max(1e-12, tr / (double)std::max(1, K));
  double jitter = base * 1e-8;
  for (int k = 0; k < 6; ++k) {
    std::copy(A, A + (std::size_t)K * K, L);
    for (int a = 0; a < K; ++a) L[(std::size_t)a * K + a] += jitter;
    if (bgam_chol_inplace(L, K)) return true;
    jitter *= 100.0;
  }
  return false;
}

// Solve L L' x = b; x may alias b.
static void bgam_chol_solve_inplace(const double* L, int K, const double* b,
                                    double* x) {
  for (int i = 0; i < K; ++i) {
    const double* Li = L + (std::size_t)i * K;
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= Li[k] * x[k];
    x[i] = s / Li[i];
  }
  for (int i = K - 1; i >= 0; --i) {
    double s = x[i];
    for (int k = i + 1; k < K; ++k) s -= L[(std::size_t)k * K + i] * x[k];
    x[i] = s / L[(std::size_t)i * K + i];
  }
}

// ============================================================================
// One boosting run.
//
// BgamProblem describes the data of a run and BgamRun holds its result.
// bgam_boost_core() does not call the R API, so cross-validation folds can
// run it on worker threads; warnings and errors are returned in BgamRun and
// raised by the caller on the main thread.
//
// Each step fits every base-learner to the current pseudo-residuals u by
// penalised weighted least squares, beta_j = (B_j'WB_j + lambda_j P_j)^{-1}
// B_j'Wu, and keeps the one with the smallest weighted residual sum of
// squares. That sum is u'Wu - (2 beta_j'r_j - beta_j'G_j beta_j) with
// r_j = B_j'Wu and G_j = B_j'WB_j, so the scan compares the bracketed gain
// and never forms the fitted values of the base-learners it does not keep.
// W holds the prior weights alone.
//
// For the binomial family u = 4 (y - mu). The second derivative of the
// log-likelihood, mu (1 - mu), is at most 1/4, so this is a Newton step with
// that bound in place of the curvature: a step with nu <= 1 cannot increase
// the deviance, and G_j stays fixed, as in the gaussian case. (mboost fits
// the same gradient, on half the logit scale.) Weighting the residuals by
// mu (1 - mu) as well, as the engine once did, solves other equations than
// maximum likelihood and learns about four times slower.
//
// Determinism: the gain of a base-learner is computed the same way on one
// thread or many, and a tie goes to the lowest predictor index both in the
// ascending scan and when two partial results are joined. The selection path
// and every number derived from it are identical for any thread count.
// ============================================================================

struct BgamProblem {
  int n = 0;
  int p = 0;
  const std::vector<BgamBasis>* B = nullptr;   // p training bases
  const double* y  = nullptr;                  // n
  const double* F0 = nullptr;                  // n starting values (link scale)
  const double* wp = nullptr;                  // n prior weights, or null
  const std::vector<const double*>* P = nullptr;  // p penalties, K_j x K_j
  const double* lambda = nullptr;              // p
  double nu = 0.1;
  int mstop = 0;
  int family = 0;                              // 0 gaussian, 1 binomial
  int nthreads = 1;                            // threads for the scan
  int gram = -1;       // gaussian right-hand sides by cross-product updates:
                       // 1 always, 0 never, -1 when it is the cheaper way
  // Optional held-out rows, scored after the steps listed in `grid`.
  const std::vector<BgamBasis>* Bte = nullptr;
  const double* yte = nullptr;
  const double* wte = nullptr;                 // weights of the held-out rows, or null
  int nte = 0;
  double F0te = 0.0;
  const std::vector<int>* grid = nullptr;      // ascending step counts
};

struct BgamRun {
  std::vector<int> sel;                     // 0-based selected predictor
  std::vector<std::vector<double>> beta;    // accumulated coefficients
  std::vector<double> F;                    // fitted link values
  std::vector<double> loss;                 // training loss per step
  std::vector<double> test_loss;            // held-out loss per grid point
  int fail_step = 0;                        // step at which no fit was possible
  bool prefactor_failed = false;
};

// State shared by the scan over predictors in one step (read-only there).
struct BgamScanState {
  const BgamProblem* pb = nullptr;
  const double* g = nullptr;     // W u (weighted pseudo-residuals)
  // Fixed per predictor, computed before the first step.
  const std::vector<std::vector<double>>* G = nullptr;   // K x W band
  const std::vector<std::vector<double>>* L = nullptr;   // K x K factor
  // Gaussian with cross-product updates: r_j = B_j'Wu, kept up to date by
  // the caller (null when the scan computes r_j from g).
  const std::vector<std::vector<double>>* r = nullptr;
  int Kmax = 1;
};

struct BgamScan : public RcppParallel::Worker {
  const BgamScanState& st;
  std::vector<double> r, beta, best_beta;
  double best_gain;
  int    best_j;

  void alloc() {
    const std::size_t K = (std::size_t)st.Kmax;
    r.resize(K);
    beta.resize(K);
    best_beta.resize(K);
    reset();
  }

  void reset() {
    best_gain = -std::numeric_limits<double>::infinity();
    best_j = -1;
  }

  explicit BgamScan(const BgamScanState& st_) : st(st_) { alloc(); }
  BgamScan(const BgamScan& other, RcppParallel::Split) : st(other.st) {
    alloc();
  }

  // Keep the larger gain; on equal gains the lower predictor index.
  void consider(double gain, int j, const double* b, int K) {
    if (gain > best_gain || (gain == best_gain && best_j >= 0 && j < best_j)) {
      best_gain = gain;
      best_j = j;
      std::copy(b, b + K, best_beta.begin());
    }
  }

  void operator()(std::size_t begin, std::size_t end) {
    const BgamProblem& pb = *st.pb;
    for (std::size_t j = begin; j < end; ++j) {
      const BgamBasis& b = (*pb.B)[j];
      const int K = b.K;
      const double* Gj = (*st.G)[j].data();
      const double* rj = r.data();
      if (st.r) {
        rj = (*st.r)[j].data();
      } else {
        std::fill(r.begin(), r.begin() + K, 0.0);
        bgam_btg(b, st.g, r.data());
      }
      bgam_chol_solve_inplace((*st.L)[j].data(), K, rj, beta.data());
      double br = 0.0;
      for (int k = 0; k < K; ++k) br += beta[k] * rj[k];
      const double gain = 2.0 * br - bgam_quad(Gj, K, b.W, beta.data());
      if (std::isfinite(gain)) consider(gain, (int)j, beta.data(), K);
    }
  }

  void join(const BgamScan& other) {
    if (other.best_j >= 0)
      consider(other.best_gain, other.best_j, other.best_beta.data(),
               (*st.pb->B)[other.best_j].K);
  }
};

// C = B_k'WB_j (K_k x K_j, row-major), for two bases over the same rows.
// w may be null for unit weights.
//
// Each term is w_i * (B_k[i,a] * B_j[i,c]), the weight last: the product of
// the two basis values does not depend on their order, so entry (a, c) of
// block (k, j) and entry (c, a) of block (j, k) are the same number to the
// last bit. bgam_cross_update() reads a block stored for k >= j in both
// directions, and two identical predictors must get identical right-hand
// sides whichever direction serves them: their gains are then equal and the
// tie goes to the lower index, as on the route without cross-products. (With
// (w_i * B_k[i,a]) * B_j[i,c] the two directions round differently under
// weights and the higher index could win the tie.)
static void bgam_cross(const BgamBasis& bk, const BgamBasis& bj,
                       const double* w, double* C) {
  const int n = bk.n, Wk = bk.W, Wj = bj.W, Kj = bj.K;
  std::fill(C, C + (std::size_t)bk.K * Kj, 0.0);
  for (int i = 0; i < n; ++i) {
    const double* vk = bk.val.data() + (std::size_t)i * Wk;
    const double* vj = bj.val.data() + (std::size_t)i * Wj;
    double* Ci = C + (std::size_t)bk.off[i] * Kj + bj.off[i];
    if (w) {
      const double wi = w[i];
      for (int a = 0; a < Wk; ++a) {
        const double va = vk[a];
        double* Ca = Ci + (std::size_t)a * Kj;
        for (int c = 0; c < Wj; ++c) Ca[c] += wi * (va * vj[c]);
      }
    } else {
      for (int a = 0; a < Wk; ++a) {
        const double va = vk[a];
        double* Ca = Ci + (std::size_t)a * Kj;
        for (int c = 0; c < Wj; ++c) Ca[c] += va * vj[c];
      }
    }
  }
}

// The blocks C_kj = B_k'WB_j for all pairs of base-learners, stored for
// k >= j; block (j, k) is the transpose of block (k, j).
struct BgamCross {
  int p = 0;
  std::vector<std::vector<double>> blk;   // index k * (k + 1) / 2 + j, j <= k

  const std::vector<double>& lower(int k, int j) const {
    return blk[(std::size_t)k * (k + 1) / 2 + j];
  }
};

struct BgamCrossWorker : public RcppParallel::Worker {
  const BgamProblem& pb;
  BgamCross& cr;
  BgamCrossWorker(const BgamProblem& pb_, BgamCross& cr_) : pb(pb_), cr(cr_) {}

  // One task per k: the blocks (k, 0..k).
  void operator()(std::size_t begin, std::size_t end) {
    const std::vector<BgamBasis>& B = *pb.B;
    for (std::size_t k = begin; k < end; ++k) {
      for (std::size_t j = 0; j <= k; ++j) {
        std::vector<double>& C = cr.blk[k * (k + 1) / 2 + j];
        C.resize((std::size_t)B[k].K * B[j].K);
        bgam_cross(B[k], B[j], pb.wp, C.data());
      }
    }
  }
};

// r_k -= c * C_kj beta for every k, after base-learner j moved by c * beta.
static void bgam_cross_update(const BgamCross& cr,
                              const std::vector<BgamBasis>& B, int j,
                              const double* beta, double c,
                              std::vector<std::vector<double>>& r) {
  const int Kj = B[j].K;
  for (int k = 0; k < cr.p; ++k) {
    const int Kk = B[k].K;
    double* rk = r[k].data();
    if (k >= j) {
      const double* C = cr.lower(k, j).data();       // K_k x K_j
      for (int a = 0; a < Kk; ++a) {
        const double* Ca = C + (std::size_t)a * Kj;
        double sum = 0.0;
        for (int b = 0; b < Kj; ++b) sum += Ca[b] * beta[b];
        rk[a] -= c * sum;
      }
    } else {
      const double* C = cr.lower(j, k).data();       // K_j x K_k
      for (int a = 0; a < Kk; ++a) {
        double sum = 0.0;
        for (int b = 0; b < Kj; ++b) sum += C[(std::size_t)b * Kk + a] * beta[b];
        rk[a] -= c * sum;
      }
    }
  }
}

// With cross-product updates the right-hand sides are recomputed from the
// residuals after this many steps, so rounding in the updates cannot build
// up over a long run.
static const int BGAM_GRAM_REFRESH = 50;

// Largest total size of the cross-product blocks, in bytes.
static const double BGAM_GRAM_MAX_BYTES = 256.0 * 1024.0 * 1024.0;

// Row operations in one scan below which the scan stays on one thread: the
// cost of handing a step to the thread pool is larger than the scan itself.
static const double BGAM_PAR_MIN_WORK = 4.0e5;

static void bgam_boost_core(const BgamProblem& pb, BgamRun& out) {
  const int n = pb.n;
  const int p = pb.p;
  const std::vector<BgamBasis>& B = *pb.B;

  int Kmax = 1, Wmax = 1;
  double work = 0.0;
  for (int j = 0; j < p; ++j) {
    Kmax = std::max(Kmax, B[j].K);
    Wmax = std::max(Wmax, B[j].W);
    work += (double)n * B[j].W;
  }

  out.sel.assign(pb.mstop, -1);
  out.loss.assign(pb.mstop, 0.0);
  out.beta.resize(p);
  for (int j = 0; j < p; ++j) out.beta[j].assign(B[j].K, 0.0);
  out.F.assign(pb.F0, pb.F0 + n);
  std::vector<double>& F = out.F;

  const int ng = pb.grid ? (int)pb.grid->size() : 0;
  out.test_loss.assign(ng, NA_REAL);
  std::vector<double> Fte(pb.nte, pb.F0te);
  int next_grid = 0;

  // Pseudo-residuals u and, with prior weights, g = W u.
  std::vector<double> u(n), gbuf;
  const bool weighted = (pb.wp != nullptr);
  if (weighted) gbuf.resize(n);
  for (int i = 0; i < n; ++i)
    u[i] = pb.family == 0 ? pb.y[i] - F[i]
                          : 4.0 * (pb.y[i] - bgam_sigmoid(F[i]));
  if (weighted)
    for (int i = 0; i < n; ++i) gbuf[i] = pb.wp[i] * u[i];

  // The training loss of a step is the weighted mean the steps minimise:
  // sum(w * loss_i) / sum(w). Without weights it is the plain mean.
  double sum_w = (double)n;
  if (weighted) {
    sum_w = 0.0;
    for (int i = 0; i < n; ++i) sum_w += pb.wp[i];
  }

  // G_j and the factor of G_j + lambda_j P_j do not change.
  std::vector<std::vector<double>> Gfix(p), Lfix(p);
  {
    std::vector<double> A((std::size_t)Kmax * Kmax);
    for (int j = 0; j < p; ++j) {
      const int K = B[j].K;
      Gfix[j].assign((std::size_t)K * B[j].W, 0.0);
      bgam_gram(B[j], pb.wp, nullptr, Gfix[j].data(), nullptr);
      bgam_fill_A(Gfix[j].data(), K, B[j].W, (*pb.P)[j], pb.lambda[j],
                  A.data());
      Lfix[j].resize((std::size_t)K * K);
      if (!bgam_chol_jitter(A.data(), Lfix[j].data(), K)) {
        out.prefactor_failed = true;
        return;
      }
    }
  }

  // Gaussian: when a step moves base-learner j by nu * beta, u changes by
  // -nu * B_j beta and so r_k = B_k'Wu changes by -nu * (B_k'WB_j) beta. With
  // the blocks B_k'WB_j stored, a step costs K^2 per base-learner instead of
  // a pass over the rows. Used when the blocks cost less to compute than the
  // passes they save, and fit in memory.
  bool use_gram = false;
  BgamCross cross;
  std::vector<std::vector<double>> rfix;
  if (pb.family == 0 && pb.gram != 0) {
    double sumK = 0.0, sumW = 0.0;
    for (int j = 0; j < p; ++j) {
      sumK += B[j].K;
      sumW += B[j].W;
    }
    const bool fits = 8.0 * sumK * sumK <= BGAM_GRAM_MAX_BYTES;
    use_gram = (pb.gram > 0) || (fits && sumW <= (double)pb.mstop);
  }
  const double* g0 = weighted ? gbuf.data() : u.data();
  if (use_gram) {
    cross.p = p;
    cross.blk.resize((std::size_t)p * (p + 1) / 2);
    BgamCrossWorker cw(pb, cross);
    // Threads only when the blocks are a few milliseconds of work or more.
    if (pb.nthreads != 1 && p > 1 &&
        (double)n * Wmax * Wmax * p * p >= 50.0 * BGAM_PAR_MIN_WORK)
      RcppParallel::parallelFor(0, (std::size_t)p, cw, /*grainSize=*/1,
                                pb.nthreads);
    else
      cw(0, (std::size_t)p);
    rfix.resize(p);
    for (int j = 0; j < p; ++j) {
      rfix[j].assign(B[j].K, 0.0);
      bgam_btg(B[j], g0, rfix[j].data());
    }
    // The scan is now K^2 work per base-learner.
    work = 0.0;
    for (int j = 0; j < p; ++j) work += 3.0 * B[j].K * B[j].K;
  }

  BgamScanState st;
  st.pb = &pb;
  st.r = use_gram ? &rfix : nullptr;
  st.g = g0;
  st.G = &Gfix;
  st.L = &Lfix;
  st.Kmax = Kmax;

  const bool par = (pb.nthreads != 1) && p > 1 && work >= BGAM_PAR_MIN_WORK;
  BgamScan serial(st);

  std::vector<double> bstar(Kmax);

  for (int m = 0; m < pb.mstop; ++m) {
    int jstar;
    if (par) {
      BgamScan threaded(st);
      RcppParallel::parallelReduce(0, (std::size_t)p, threaded,
                                   /*grainSize=*/1, pb.nthreads);
      jstar = threaded.best_j;
      bstar = threaded.best_beta;
    } else {
      serial.reset();
      serial(0, (std::size_t)p);
      jstar = serial.best_j;
      bstar = serial.best_beta;
    }
    const double* beta_star = bstar.data();

    if (jstar < 0) {
      out.fail_step = m + 1;
      return;
    }

    // ---- Update ----------------------------------------------------------
    out.sel[m] = jstar;
    std::vector<double>& acc = out.beta[jstar];
    for (int k = 0; k < B[jstar].K; ++k) acc[k] += pb.nu * beta_star[k];
    bgam_addfit(B[jstar], beta_star, pb.nu, F.data());
    if (pb.nte > 0)
      bgam_addfit((*pb.Bte)[jstar], beta_star, pb.nu, Fte.data());

    if (pb.family == 0) {
      double ss = 0.0;
      if (weighted) {
        for (int i = 0; i < n; ++i) {
          const double ui = pb.y[i] - F[i];
          u[i] = ui;
          ss += pb.wp[i] * (ui * ui);
        }
      } else {
        for (int i = 0; i < n; ++i) {
          const double ui = pb.y[i] - F[i];
          u[i] = ui;
          ss += ui * ui;
        }
      }
      out.loss[m] = ss / sum_w;
      if (use_gram) {
        if ((m + 1) % BGAM_GRAM_REFRESH == 0) {
          if (weighted)
            for (int i = 0; i < n; ++i) gbuf[i] = pb.wp[i] * u[i];
          for (int j = 0; j < p; ++j) {
            std::fill(rfix[j].begin(), rfix[j].end(), 0.0);
            bgam_btg(B[j], g0, rfix[j].data());
          }
        } else {
          bgam_cross_update(cross, B, jstar, beta_star, pb.nu, rfix);
        }
      } else if (weighted) {
        for (int i = 0; i < n; ++i) gbuf[i] = pb.wp[i] * u[i];
      }
    } else {
      double dev = 0.0;
      for (int i = 0; i < n; ++i) {
        const double mu_i = bgam_sigmoid(F[i]);
        u[i] = 4.0 * (pb.y[i] - mu_i);
        if (weighted) gbuf[i] = pb.wp[i] * u[i];
        const double mu_d = std::max(1e-10, std::min(1.0 - 1e-10, mu_i));
        const double d_i = 2.0 * (pb.y[i] > 0.5 ? std::log(mu_d) : std::log(1.0 - mu_d));
        dev -= weighted ? pb.wp[i] * d_i : d_i;
      }
      out.loss[m] = dev / sum_w;
    }

    // ---- Held-out loss at the grid points ---------------------------------
    if (next_grid < ng && (*pb.grid)[next_grid] == m + 1) {
      // Mean over the held-out rows, weighted by their prior weights.
      double s = 0.0, sw = 0.0;
      if (pb.family == 0) {
        for (int i = 0; i < pb.nte; ++i) {
          const double wi = pb.wte ? pb.wte[i] : 1.0;
          const double d = pb.yte[i] - Fte[i];
          s += wi * d * d;
          sw += wi;
        }
        out.test_loss[next_grid] = s / sw;
      } else {
        for (int i = 0; i < pb.nte; ++i) {
          const double wi = pb.wte ? pb.wte[i] : 1.0;
          double mu = 1.0 / (1.0 + std::exp(-Fte[i]));
          mu = std::max(1e-10, std::min(1.0 - 1e-10, mu));
          s += wi * (pb.yte[i] * std::log(mu) +
                     (1.0 - pb.yte[i]) * std::log(1.0 - mu));
          sw += wi;
        }
        out.test_loss[next_grid] = -2.0 * s / sw;
      }
      ++next_grid;
    }
  }
}

// ----------------------------------------------------------------------------
// Reading the R arguments (main thread only).
// ----------------------------------------------------------------------------

static const double* bgam_mat_ptr(SEXP x, int& nrow, int& ncol,
                                  const char* what, int j) {
  if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x))
    Rcpp::stop("bgam: %s element %d is not a numeric matrix.", what, j + 1);
  nrow = Rf_nrows(x);
  ncol = Rf_ncols(x);
  return REAL(x);
}

// One design matrix from R: either a dense numeric matrix, or the banded
// form list(off =, val =, K =) that bgam_bspline_basis_cpp returns (see
// there). n < 0 accepts any number of rows.
static BgamBasis bgam_read_basis(SEXP el, int n, const char* what, int j) {
  if (TYPEOF(el) == REALSXP && Rf_isMatrix(el)) {
    int nr, nc;
    const double* mem = bgam_mat_ptr(el, nr, nc, what, j);
    if ((n >= 0 && nr != n) || nc < 1)
      Rcpp::stop("bgam: %s element %d has the wrong number of rows or no "
                 "column.", what, j + 1);
    return bgam_basis_from_dense(mem, nr, nc);
  }
  if (TYPEOF(el) != VECSXP)
    Rcpp::stop("bgam: %s element %d is not a matrix or a banded basis.",
               what, j + 1);
  Rcpp::List l(el);
  if (!l.containsElementNamed("off") || !l.containsElementNamed("val") ||
      !l.containsElementNamed("K"))
    Rcpp::stop("bgam: %s element %d is not a banded basis.", what, j + 1);
  SEXP off = l["off"], val = l["val"];
  const int K = Rcpp::as<int>(l["K"]);
  if (TYPEOF(off) != INTSXP || TYPEOF(val) != REALSXP || !Rf_isMatrix(val))
    Rcpp::stop("bgam: %s element %d is not a banded basis.", what, j + 1);
  const int W = Rf_nrows(val), nr = Rf_ncols(val);
  if (K < 1 || W < 1 || W > K || Rf_xlength(off) != nr ||
      (n >= 0 && nr != n))
    Rcpp::stop("bgam: %s element %d has inconsistent dimensions.", what,
               j + 1);
  BgamBasis b;
  b.n = nr;
  b.K = K;
  b.W = W;
  const int* po = INTEGER(off);
  for (int i = 0; i < nr; ++i)
    if (po[i] < 0 || po[i] > K - W)
      Rcpp::stop("bgam: %s element %d has an offset out of range.", what,
                 j + 1);
  b.off.assign(po, po + nr);
  b.val.assign(REAL(val), REAL(val) + (std::size_t)nr * W);
  return b;
}

static std::vector<BgamBasis> bgam_read_bases(const Rcpp::List& B_list, int n) {
  std::vector<BgamBasis> B(B_list.size());
  for (R_xlen_t j = 0; j < B_list.size(); ++j)
    B[j] = bgam_read_basis(B_list[j], n, "B_list", (int)j);
  return B;
}

static std::vector<const double*> bgam_read_penalties(
    const Rcpp::List& DtD_list, const std::vector<BgamBasis>& B) {
  if (DtD_list.size() != (R_xlen_t)B.size())
    Rcpp::stop("bgam: DtD_list must have one element per base-learner.");
  std::vector<const double*> P(B.size());
  for (std::size_t j = 0; j < B.size(); ++j) {
    int nr, nc;
    P[j] = bgam_mat_ptr(DtD_list[j], nr, nc, "DtD_list", (int)j);
    if (nr != B[j].K || nc != B[j].K)
      Rcpp::stop("bgam: DtD_list element %d must be %d x %d.", (int)j + 1,
                 B[j].K, B[j].K);
  }
  return P;
}

// Raise what a run recorded: skipped base-learners as warnings, a failed run
// as an error.
static void bgam_raise(const BgamRun& run) {
  if (run.prefactor_failed)
    Rcpp::stop("bgam_prefactor_cpp: Cholesky failed (A_j not positive "
               "definite). Check that lambda > 0 and B_j has full column "
               "rank.");
  if (run.fail_step > 0)
    Rcpp::stop("bgam_boost_cpp: no base-learner had a finite fit at "
               "iteration %d; cannot proceed.", run.fail_step);
}

// ============================================================================
// bgam_gram_cpp
//
// G = B'B, or B'WB when weights w are given, for one design matrix (dense,
// or in the banded form of bgam_bspline_basis_cpp). Computed from the banded
// form, so the cost is n * W^2 instead of n * K^2.
//
// Returns: K x K symmetric matrix.
// ============================================================================

// [[Rcpp::export]]
Rcpp::NumericMatrix bgam_gram_cpp(
    SEXP B,
    Rcpp::Nullable<Rcpp::NumericVector> w = R_NilValue
) {
  const BgamBasis b = bgam_read_basis(B, -1, "B", 0);
  const int n = b.n, K = b.K;

  Rcpp::NumericVector wv;
  if (w.isNotNull()) {
    wv = Rcpp::NumericVector(w.get());
    if (wv.size() != n) Rcpp::stop("bgam_gram_cpp: w has the wrong length.");
  }

  std::vector<double> G((std::size_t)K * b.W, 0.0);
  bgam_gram(b, w.isNotNull() ? wv.begin() : nullptr, nullptr, G.data(),
            nullptr);

  Rcpp::NumericMatrix out(K, K);
  for (int a = 0; a < K; ++a) {
    for (int d = 0; d < b.W && a + d < K; ++d) {
      const double gv = G[(std::size_t)a * b.W + d];
      out(a, a + d) = gv;
      out(a + d, a) = gv;
    }
  }
  return out;
}

// ============================================================================
// bgam_pencil_cpp
//
// Joint spectrum of G = B'B (B'WB for a weighted fit) and the penalty P, for
// the calibration of lambda from the target degrees of freedom. With S = G + P = L L' and mu the
// eigenvalues of L^{-1} G L^{-T} (all in [0, 1]),
//
//   tr((G + lambda P)^{-1} G) = sum_i mu_i / (mu_i + lambda (1 - mu_i)),
//
// so one decomposition serves every lambda the root search tries.
//
// The Cholesky factor, the triangular solves and the eigenvalues (cyclic
// Jacobi rotations) are computed here and not by LAPACK, so the result does
// not depend on the BLAS library or on memory alignment.
//
// Returns: the K values mu, or a zero-length vector when G + P is not
// positive definite or the iteration does not converge.
// ============================================================================

// [[Rcpp::export]]
Rcpp::NumericVector bgam_pencil_cpp(
    const Rcpp::NumericMatrix& BtB,
    const Rcpp::NumericMatrix& P
) {
  const int K = BtB.nrow();
  if (K < 1 || BtB.ncol() != K || P.nrow() != K || P.ncol() != K)
    Rcpp::stop("bgam_pencil_cpp: BtB and P must be square and of equal size.");
  const std::size_t KK = (std::size_t)K * K;

  // L = chol(G + P), row-major lower.
  std::vector<double> L(KK), X(KK), M(KK), col(K);
  for (int a = 0; a < K; ++a)
    for (int b = 0; b < K; ++b)
      L[(std::size_t)a * K + b] = BtB(a, b) + P(a, b);
  if (!bgam_chol_inplace(L.data(), K)) return Rcpp::NumericVector(0);

  // X = L^{-1} G (column by column), then M = L^{-1} X' = L^{-1} G L^{-T}.
  for (int c = 0; c < K; ++c) {
    for (int i = 0; i < K; ++i) {
      double sum = BtB(i, c);
      for (int k = 0; k < i; ++k) sum -= L[(std::size_t)i * K + k] * col[k];
      col[i] = sum / L[(std::size_t)i * K + i];
    }
    for (int i = 0; i < K; ++i) X[(std::size_t)i * K + c] = col[i];
  }
  for (int c = 0; c < K; ++c) {
    for (int i = 0; i < K; ++i) {
      double sum = X[(std::size_t)c * K + i];
      for (int k = 0; k < i; ++k) sum -= L[(std::size_t)i * K + k] * col[k];
      col[i] = sum / L[(std::size_t)i * K + i];
    }
    for (int i = 0; i < K; ++i) M[(std::size_t)i * K + c] = col[i];
  }
  for (int a = 0; a < K; ++a) {
    for (int b = a + 1; b < K; ++b) {
      const double m = 0.5 * (M[(std::size_t)a * K + b] + M[(std::size_t)b * K + a]);
      M[(std::size_t)a * K + b] = m;
      M[(std::size_t)b * K + a] = m;
    }
  }

  // Eigenvalues by cyclic Jacobi rotations.
  bool converged = false;
  for (int sweep = 0; sweep < 60 && !converged; ++sweep) {
    double off = 0.0, diag = 0.0;
    for (int a = 0; a < K; ++a) {
      diag += M[(std::size_t)a * K + a] * M[(std::size_t)a * K + a];
      for (int b = a + 1; b < K; ++b)
        off += M[(std::size_t)a * K + b] * M[(std::size_t)a * K + b];
    }
    if (!std::isfinite(off) || !std::isfinite(diag))
      return Rcpp::NumericVector(0);
    if (off <= 1e-28 * diag) {
      converged = true;
      break;
    }
    for (int a = 0; a < K - 1; ++a) {
      for (int b = a + 1; b < K; ++b) {
        const double mab = M[(std::size_t)a * K + b];
        if (mab == 0.0) continue;
        const double theta =
          (M[(std::size_t)b * K + b] - M[(std::size_t)a * K + a]) / (2.0 * mab);
        const double t = (theta >= 0.0 ? 1.0 : -1.0) /
          (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0);
        const double sn = t * c;
        for (int k = 0; k < K; ++k) {
          const double ka = M[(std::size_t)k * K + a];
          const double kb = M[(std::size_t)k * K + b];
          M[(std::size_t)k * K + a] = c * ka - sn * kb;
          M[(std::size_t)k * K + b] = sn * ka + c * kb;
        }
        for (int k = 0; k < K; ++k) {
          const double ak = M[(std::size_t)a * K + k];
          const double bk = M[(std::size_t)b * K + k];
          M[(std::size_t)a * K + k] = c * ak - sn * bk;
          M[(std::size_t)b * K + k] = sn * ak + c * bk;
        }
      }
    }
  }
  if (!converged) return Rcpp::NumericVector(0);

  Rcpp::NumericVector mu(K);
  for (int a = 0; a < K; ++a) mu[a] = M[(std::size_t)a * K + a];
  return mu;
}

// ============================================================================
// bgam_boost_cpp
//
// Main component-wise gradient boosting loop.
// family: 0 = gaussian, 1 = binomial.
// nthreads: threads for the scan over predictors (0 or -1 = TBB default;
// 1 = serial). A scan too small to gain from threads runs on one.
// gram: gaussian only. 1 = update the right-hand sides B_j'Wu through the
// stored cross-products B_k'WB_j, 0 = recompute them from the residuals in
// every step, -1 = whichever is cheaper for this problem. The two give the
// same fit up to rounding, and identical predictors get identical gains on
// both (see bgam_cross).
//
// Returns a List with:
//   $selection_path  -- integer vector of length mstop (0-based j* per step)
//   $fitted          -- n-vector F after mstop steps
//   $beta_list       -- list of p accumulated (nu-scaled) beta vectors
//   $loss_path       -- numeric vector (length mstop): the mean squared error
//                       or mean deviance of the training rows after each step,
//                       weighted by w_prior when it is given
// ============================================================================

// [[Rcpp::export]]
Rcpp::List bgam_boost_cpp(
    const arma::vec& y,
    const arma::vec& F0,
    const Rcpp::List& B_list,
    const Rcpp::List& DtD_list,
    const arma::vec& lambda_vec,
    double nu,
    int mstop,
    int family,
    int nthreads,
    Rcpp::Nullable<Rcpp::NumericVector> w_prior = R_NilValue,
    int gram = -1
) {
  const int n = (int)y.n_elem;
  const int p = (int)B_list.size();

  if (p < 1)     Rcpp::stop("bgam_boost_cpp: B_list must have >= 1 element.");
  if (mstop < 1) Rcpp::stop("bgam_boost_cpp: mstop must be >= 1.");
  if ((int)F0.n_elem != n || (int)lambda_vec.n_elem != p)
    Rcpp::stop("bgam_boost_cpp: F0 or lambda_vec has the wrong length.");

  const std::vector<BgamBasis> B = bgam_read_bases(B_list, n);
  const std::vector<const double*> P = bgam_read_penalties(DtD_list, B);

  Rcpp::NumericVector wv;
  if (w_prior.isNotNull()) {
    wv = Rcpp::NumericVector(w_prior.get());
    if (wv.size() != n)
      Rcpp::stop("bgam_boost_cpp: w_prior has the wrong length.");
  }

  BgamProblem pb;
  pb.n = n;
  pb.p = p;
  pb.B = &B;
  pb.y = y.memptr();
  pb.F0 = F0.memptr();
  pb.wp = w_prior.isNotNull() ? wv.begin() : nullptr;
  pb.P = &P;
  pb.lambda = lambda_vec.memptr();
  pb.nu = nu;
  pb.mstop = mstop;
  pb.family = family;
  pb.nthreads = nthreads;
  pb.gram = gram;

  BgamRun run;
  bgam_boost_core(pb, run);
  bgam_raise(run);

  Rcpp::List beta_list_out(p);
  for (int j = 0; j < p; ++j)
    beta_list_out[j] = Rcpp::wrap(arma::vec(run.beta[j]));

  return Rcpp::List::create(
    Rcpp::Named("selection_path") = Rcpp::wrap(run.sel),
    Rcpp::Named("fitted")         = Rcpp::wrap(arma::vec(run.F)),
    Rcpp::Named("beta_list")      = beta_list_out,
    Rcpp::Named("loss_path")      = Rcpp::wrap(run.loss)
  );
}

// ============================================================================
// bgam_cv_cpp
//
// K-fold cross-validation of the number of steps. For each fold the model is
// boosted for max(grid) steps on the other folds, and the loss on the
// held-out rows is recorded after each step count in `grid` (mean squared
// error, or the mean binomial deviance). With prior weights the fold models
// are fitted with them and the held-out mean is weighted by them.
//
// fold_id: fold of each row, 1..nfold, or 0 for a row that is never held out.
// A fold with fewer than 5 training
// rows or no held-out row is skipped (its row of the result is NA).
// nthreads: folds run in parallel on that many threads (0 or -1 = TBB
// default; 1 = serial). Each fold is a serial run, so the result does not
// depend on the thread count.
//
// Returns an nfold x length(grid) matrix of held-out losses.
// ============================================================================

struct BgamFoldWorker : public RcppParallel::Worker {
  const BgamProblem& base;                    // full-data problem
  const std::vector<std::vector<int>>& tr;    // training rows per fold
  const std::vector<std::vector<int>>& te;    // held-out rows per fold
  std::vector<BgamRun>& runs;

  BgamFoldWorker(const BgamProblem& base_,
                 const std::vector<std::vector<int>>& tr_,
                 const std::vector<std::vector<int>>& te_,
                 std::vector<BgamRun>& runs_)
    : base(base_), tr(tr_), te(te_), runs(runs_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t k = begin; k < end; ++k) {
      const std::vector<int>& rtr = tr[k];
      const std::vector<int>& rte = te[k];
      if (rtr.size() < 5 || rte.empty()) continue;
      const int ntr = (int)rtr.size(), nte = (int)rte.size();

      std::vector<BgamBasis> Btr(base.p), Bte(base.p);
      for (int j = 0; j < base.p; ++j) {
        Btr[j] = (*base.B)[j].subset(rtr);
        Bte[j] = (*base.B)[j].subset(rte);
      }
      std::vector<double> ytr(ntr), F0tr(ntr), wtr, yte(nte), wte;
      for (int i = 0; i < ntr; ++i) {
        ytr[i]  = base.y[rtr[i]];
        F0tr[i] = base.F0[rtr[i]];
      }
      if (base.wp) {
        wtr.resize(ntr);
        for (int i = 0; i < ntr; ++i) wtr[i] = base.wp[rtr[i]];
        wte.resize(nte);
        for (int i = 0; i < nte; ++i) wte[i] = base.wp[rte[i]];
      }
      for (int i = 0; i < nte; ++i) yte[i] = base.y[rte[i]];

      BgamProblem pb = base;
      pb.n = ntr;
      pb.B = &Btr;
      pb.y = ytr.data();
      pb.F0 = F0tr.data();
      pb.wp = base.wp ? wtr.data() : nullptr;
      pb.nthreads = 1;
      pb.Bte = &Bte;
      pb.yte = yte.data();
      pb.wte = base.wp ? wte.data() : nullptr;
      pb.nte = nte;
      bgam_boost_core(pb, runs[k]);
    }
  }
};

// [[Rcpp::export]]
Rcpp::NumericMatrix bgam_cv_cpp(
    const arma::vec& y,
    double F0_scalar,
    const Rcpp::List& B_list,
    const Rcpp::List& DtD_list,
    const arma::vec& lambda_vec,
    double nu,
    int family,
    const Rcpp::IntegerVector& fold_id,
    int nfold,
    const Rcpp::IntegerVector& grid,
    int nthreads,
    Rcpp::Nullable<Rcpp::NumericVector> w_prior = R_NilValue
) {
  const int n = (int)y.n_elem;
  const int p = (int)B_list.size();
  const int ng = (int)grid.size();

  if (p < 1)  Rcpp::stop("bgam_cv_cpp: B_list must have >= 1 element.");
  if (ng < 1) Rcpp::stop("bgam_cv_cpp: grid must have >= 1 element.");
  if (nfold < 1 || fold_id.size() != n || (int)lambda_vec.n_elem != p)
    Rcpp::stop("bgam_cv_cpp: fold_id or lambda_vec has the wrong length.");
  for (int g = 0; g < ng; ++g)
    if (grid[g] < 1 || (g > 0 && grid[g] <= grid[g - 1]))
      Rcpp::stop("bgam_cv_cpp: grid must be increasing and >= 1.");

  const std::vector<BgamBasis> B = bgam_read_bases(B_list, n);
  const std::vector<const double*> P = bgam_read_penalties(DtD_list, B);

  Rcpp::NumericVector wv;
  if (w_prior.isNotNull()) {
    wv = Rcpp::NumericVector(w_prior.get());
    if (wv.size() != n)
      Rcpp::stop("bgam_cv_cpp: w_prior has the wrong length.");
  }

  std::vector<std::vector<int>> tr(nfold), te(nfold);
  for (int i = 0; i < n; ++i) {
    const int f = fold_id[i];
    if (f < 0 || f > nfold)
      Rcpp::stop("bgam_cv_cpp: fold_id must be in 0..nfold.");
    for (int k = 0; k < nfold; ++k)
      (k == f - 1 ? te[k] : tr[k]).push_back(i);
  }

  const std::vector<double> F0(n, F0_scalar);
  const std::vector<int> grid_v(grid.begin(), grid.end());

  BgamProblem base;
  base.n = n;
  base.p = p;
  base.B = &B;
  base.y = y.memptr();
  base.F0 = F0.data();
  base.wp = w_prior.isNotNull() ? wv.begin() : nullptr;
  base.P = &P;
  base.lambda = lambda_vec.memptr();
  base.nu = nu;
  base.mstop = grid_v.back();
  base.family = family;
  base.F0te = F0_scalar;
  base.grid = &grid_v;

  std::vector<BgamRun> runs(nfold);
  BgamFoldWorker worker(base, tr, te, runs);
  if (nthreads == 1 || nfold == 1)
    worker(0, (std::size_t)nfold);
  else
    RcppParallel::parallelFor(0, (std::size_t)nfold, worker,
                              /*grainSize=*/1, nthreads);

  Rcpp::NumericMatrix loss(nfold, ng);
  std::fill(loss.begin(), loss.end(), NA_REAL);
  for (int k = 0; k < nfold; ++k) {
    bgam_raise(runs[k]);
    if (runs[k].test_loss.empty()) continue;   // fold skipped
    for (int g = 0; g < ng; ++g) loss(k, g) = runs[k].test_loss[g];
  }
  return loss;
}

// ============================================================================
// bgam_predict_cpp
//
// Computes link-scale predictions on new data.
//
// Arguments:
//   B_new_list   -- p design matrices for the new data (m_new x K_j), dense
//                   or in the banded form of bgam_bspline_basis_cpp
//   beta_list    -- p accumulated (nu-scaled) beta vectors
//   F0_scalar    -- scalar initialisation (mean(y) or logit(mean(y)))
//
// Returns: m_new-vector of fitted values on the link scale.
// F_new = F0_scalar + sum_{j: any(beta_j != 0)} B_new_j * beta_j
// ============================================================================

// [[Rcpp::export]]
arma::vec bgam_predict_cpp(
    const Rcpp::List& B_new_list,
    const Rcpp::List& beta_list,
    double F0_scalar
) {
  int p = (int)B_new_list.size();
  if (p < 1)
    Rcpp::stop("bgam_predict_cpp: B_new_list must not be empty.");
  if (beta_list.size() != p)
    Rcpp::stop("bgam_predict_cpp: beta_list must have one element per "
               "base-learner.");

  // Number of rows, from the first design matrix.
  int m_new;
  {
    SEXP b0 = B_new_list[0];
    if (TYPEOF(b0) == REALSXP && Rf_isMatrix(b0)) {
      m_new = Rf_nrows(b0);
    } else if (TYPEOF(b0) == VECSXP &&
               Rcpp::List(b0).containsElementNamed("off")) {
      SEXP off0 = Rcpp::List(b0)["off"];
      m_new = (int)Rf_xlength(off0);
    } else {
      Rcpp::stop("bgam_predict_cpp: B_new_list element 1 is not a matrix or "
                 "a banded basis.");
    }
  }

  arma::vec F(m_new, arma::fill::value(F0_scalar));

  for (int j = 0; j < p; ++j) {
    const Rcpp::NumericVector beta_j(beta_list[j]);
    bool any_nonzero = false;
    for (R_xlen_t k = 0; k < beta_j.size(); ++k)
      if (beta_j[k] != 0.0) { any_nonzero = true; break; }
    if (!any_nonzero) continue;
    const BgamBasis b = bgam_read_basis(B_new_list[j], m_new, "B_new_list", j);
    if (beta_j.size() != b.K)
      Rcpp::stop("bgam_predict_cpp: beta_list element %d has the wrong "
                 "length.", j + 1);
    bgam_addfit(b, beta_j.begin(), 1.0, F.memptr());
  }

  return F;
}
