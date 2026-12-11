// roadrunner -- src/ols.cpp
//
// Ordinary / weighted least squares engine.
//
// Exports:
//   ols_fit_cpp  -- weighted least-squares solve. Returns coefficients,
//                   fitted values, residuals, sigma2, residual df,
//                   (X'WX)^-1, hat-diagonal, and the numerical rank.
//                   Errors clearly on a rank-deficient design matrix.
//   ols_vcov_cpp -- classical and HC0/HC1/HC2/HC3 sandwich
//                   variance-covariance matrices.
//
// Method (ols_fit_cpp):
//   1. One pass over the rows forms G = X'WX and c = X'Wy; G = L L'.
//   2. beta0 solves the normal equations. A second pass computes the
//      residuals r0 = y - X beta0 and g = X'W r0, and beta = beta0 + delta
//      with L L' delta = g (one step of iterative refinement, which removes
//      the error the normal equations add for a well-conditioned design).
//   3. A third pass computes fitted values, residuals and the hat diagonal
//      h_i = w_i |L^-1 x_i|^2.
//   The normal equations square the condition number of X, so this route is
//   taken only when it is safe: with the columns scaled to unit length, no
//   Cholesky pivot may fall below 0.01, and the refinement step must be
//   smaller than 1e-10 of the solution (the size of the error beta0
//   carried). Otherwise the fit is done by Householder QR (ols_fit_qr),
//   which also decides whether the design is rank deficient.
//
// Conventions:
//   - The weighted problem is that of Xw = sqrt(w) .* X (rowwise),
//     yw = sqrt(w) .* y. With w == 1 this reduces to ordinary least squares.
//   - Determinism: the rows are cut into chunks whose boundaries depend only
//     on the size of the problem, each chunk is summed on its own, and the
//     chunk sums are added in order. The result is therefore the same for
//     every thread count, and the normal-equations route uses no BLAS.

// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]

// No fused multiply-add: with contraction on, a vectorised loop and the scalar
// loop that finishes it can round a*b + c differently, and which elements go
// through which depends on how the buffer happens to be aligned. Results
// would then differ from run to run on builds with FMA enabled. This header
// must come before every other include.
#include "fpcontract.h"
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// ----------------------------------------------------------------------------
// Row chunks and kernels for the normal-equations route.
// ----------------------------------------------------------------------------

namespace {

// Dot product with four partial sums (the order of the additions is fixed).
inline double ols_dot(const double* a, const double* b, int n) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    s0 += a[i]     * b[i];
    s1 += a[i + 1] * b[i + 1];
    s2 += a[i + 2] * b[i + 2];
    s3 += a[i + 3] * b[i + 3];
  }
  for (; i < n; ++i) s0 += a[i] * b[i];
  return (s0 + s1) + (s2 + s3);
}

// The data of one fit, and the cut of its rows into chunks.
struct OlsData {
  const double* X;    // n x p, column-major
  const double* y;    // n
  const double* w;    // n, or null for unit weights
  int n, p;
  int nchunk;         // chunks of rows (fixed by n and p)
  int block;          // rows worked on at a time inside a chunk

  int chunk_begin(int c) const {
    return (int)((double)n * c / nchunk);
  }
  const double* col(int j) const { return X + (std::size_t)j * n; }
};

// Runs f(chunk) for every chunk, on one thread or many.
template <typename F>
struct OlsChunkWorker : public RcppParallel::Worker {
  F& f;
  explicit OlsChunkWorker(F& f_) : f(f_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t c = begin; c < end; ++c) f((int)c);
  }
};

template <typename F>
void ols_for_chunks(const OlsData& d, int nthreads, F f) {
  if (nthreads == 1 || d.nchunk == 1) {
    for (int c = 0; c < d.nchunk; ++c) f(c);
  } else {
    OlsChunkWorker<F> worker(f);
    RcppParallel::parallelFor(0, (std::size_t)d.nchunk, worker,
                              /*grainSize=*/1, nthreads);
  }
}

// G (p x p row-major, entries j <= k) += X'WX and c += X'Wy over the rows
// [r0, r1). `v` weights the rows in place of w when given.
void ols_gram_rows(const OlsData& d, const double* v, int r0, int r1,
                   double* G, double* c) {
  const int p = d.p;
  std::vector<double> t(d.block);
  for (int b0 = r0; b0 < r1; b0 += d.block) {
    const int m = std::min(d.block, r1 - b0);
    for (int j = 0; j < p; ++j) {
      const double* xj = d.col(j) + b0;
      const double* tj = xj;
      if (v) {
        for (int i = 0; i < m; ++i) t[i] = v[b0 + i] * xj[i];
        tj = t.data();
      }
      double* Gj = G + (std::size_t)j * p;
      for (int k = j; k < p; ++k) Gj[k] += ols_dot(tj, d.col(k) + b0, m);
      if (c) c[j] += ols_dot(tj, d.y + b0, m);
    }
  }
}

// Lower Cholesky factor in place (row-major; the upper triangle is not read
// afterwards). False if a pivot is not positive and finite.
bool ols_chol(double* A, int p) {
  for (int j = 0; j < p; ++j) {
    double* Aj = A + (std::size_t)j * p;
    double dj = Aj[j] - ols_dot(Aj, Aj, j);
    if (!(dj > 0.0) || !std::isfinite(dj)) return false;
    dj = std::sqrt(dj);
    Aj[j] = dj;
    for (int i = j + 1; i < p; ++i) {
      double* Ai = A + (std::size_t)i * p;
      Ai[j] = (Ai[j] - ols_dot(Ai, Aj, j)) / dj;
    }
  }
  return true;
}

// Solve L L' x = b in place.
void ols_chol_solve(const double* L, int p, double* x) {
  for (int i = 0; i < p; ++i) {
    const double* Li = L + (std::size_t)i * p;
    x[i] = (x[i] - ols_dot(Li, x, i)) / Li[i];
  }
  for (int i = p - 1; i >= 0; --i) {
    double sum = x[i];
    for (int k = i + 1; k < p; ++k) sum -= L[(std::size_t)k * p + i] * x[k];
    x[i] = sum / L[(std::size_t)i * p + i];
  }
}

// |L'x|: the size of X x in the weighted norm.
double ols_fit_norm(const double* L, int p, const double* x) {
  double ss = 0.0;
  for (int k = 0; k < p; ++k) {
    double sum = 0.0;
    for (int i = k; i < p; ++i) sum += L[(std::size_t)i * p + k] * x[i];
    ss += sum * sum;
  }
  return std::sqrt(ss);
}

OlsData ols_data(const arma::mat& X, const arma::vec& y, const arma::vec& w) {
  OlsData d;
  d.X = X.memptr();
  d.y = y.memptr();
  d.w = w.n_elem ? w.memptr() : nullptr;
  d.n = (int)X.n_rows;
  d.p = (int)X.n_cols;
  // At least 4096 rows in a chunk, at most 64 chunks, and no more than
  // 256 MB for the per-chunk copies of G.
  const double mem_cap = 256.0 * 1024.0 * 1024.0 / (8.0 * d.p * d.p);
  int nchunk = std::min(64, d.n / 4096);
  if ((double)nchunk > mem_cap) nchunk = (int)mem_cap;
  d.nchunk = std::max(1, nchunk);
  // Rows at a time: the block of all columns should stay in the cache.
  d.block = std::max(32, std::min(512, 16000 / std::max(1, d.p)));
  return d;
}

}  // namespace

// Weighted economy-QR least-squares fit: the engine for designs the normal
// equations cannot be trusted with (see ols_fit_cpp), and the one that
// decides rank deficiency.
//
// X  -- n x p design matrix (intercept column included by the caller).
// y  -- length-n response.
// w  -- length-n strictly positive weights (pass a vector of ones for OLS).
//
// Forms Xw = diag(sqrt(w)) X, yw = diag(sqrt(w)) y; takes the economy QR
// Xw = Q R; solves coef = R^-1 Q' yw. Rank deficiency is detected from the
// magnitude of the smallest |diag(R)| relative to the largest; a deficient
// design is a hard error -- the caller is told to drop collinear columns.
//
static Rcpp::List ols_fit_qr(const arma::mat& X, const arma::vec& y,
                             const arma::vec& w) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (y.n_elem != n)
    Rcpp::stop("ols_fit_cpp: length(y) must equal nrow(X).");
  if (w.n_elem != n)
    Rcpp::stop("ols_fit_cpp: length(w) must equal nrow(X).");
  if (n <= p)
    Rcpp::stop("ols_fit_cpp: need more rows than columns "
               "(n = %u, p = %u).", n, p);

  const arma::vec sw = arma::sqrt(w);
  arma::mat Xw = X;
  Xw.each_col() %= sw;                  // rowwise sqrt(w) scaling.
  const arma::vec yw = y % sw;

  arma::mat Q, R;
  if (!arma::qr_econ(Q, R, Xw))
    Rcpp::stop("ols_fit_cpp: QR factorisation failed.");

  // Rank detection from the diagonal of R. |R_jj| is the length of column j
  // after the columns before it have been projected out; when that is a
  // negligible fraction of the column's own length, column j is (almost) a
  // linear combination of the earlier ones.
  // The threshold is the one base::qr / lm / glm.fit use (LINPACK tol =
  // 1e-7), and like theirs it is relative to each column's own length, so
  // it does not depend on the units of the columns: a design whose columns
  // differ in scale by many orders of magnitude is not mistaken for a
  // deficient one, and an exactly dependent column, which leaves a pivot
  // near 1e-13 of its length, is caught on every BLAS.
  const arma::vec rdiag = arma::abs(R.diag());
  arma::uword rank = 0;
  for (arma::uword j = 0; j < p; ++j)
    if (rdiag(j) > 1e-7 * arma::norm(Xw.col(j), 2)) ++rank;
  if (rank < p)
    Rcpp::stop("ols_fit_cpp: rank-deficient model matrix "
               "(rank %u < %u columns); drop collinear columns.",
               rank, p);

  // coef = R^-1 (Q' yw). R is upper-triangular -> a triangular solve.
  const arma::vec Qty = Q.t() * yw;
  const arma::vec coef = arma::solve(arma::trimatu(R), Qty);

  // Fitted values / residuals on the ORIGINAL scale.
  const arma::vec fitted = X * coef;
  const arma::vec resid  = y - fitted;

  // sigma2 = sum(w .* resid^2) / (n - p).
  const arma::uword df = n - p;
  const double rss = arma::dot(w, arma::square(resid));
  const double sigma2 = rss / static_cast<double>(df);

  // (X'WX)^-1 = R^-1 R^-T. Rinv is upper-triangular.
  const arma::mat Rinv = arma::inv(arma::trimatu(R));
  const arma::mat XtXinv = Rinv * Rinv.t();

  // Hat diagonal of the WEIGHTED problem: h_ii = rowSums(Q^2).
  const arma::vec hatdiag = arma::sum(arma::square(Q), 1);

  return Rcpp::List::create(
    Rcpp::Named("coefficients") = coef,
    Rcpp::Named("fitted")       = fitted,
    Rcpp::Named("residuals")    = resid,
    Rcpp::Named("sigma2")       = sigma2,
    Rcpp::Named("rss")          = rss,
    Rcpp::Named("df")           = static_cast<int>(df),
    Rcpp::Named("XtXinv")       = XtXinv,
    Rcpp::Named("hatdiag")      = hatdiag,
    Rcpp::Named("rank")         = static_cast<int>(rank));
}

// Weighted least-squares fit.
//
// X  -- n x p design matrix (intercept column included by the caller).
// y  -- length-n response.
// w  -- length-n strictly positive weights, or length 0 for unit weights.
// nthreads -- threads for the passes over the rows (0 or -1 = all, 1 =
//             serial). The result does not depend on it.
//
// See the top of the file for the method. A rank-deficient design is a hard
// error -- the caller is told to drop collinear columns.
//
// [[Rcpp::export]]
Rcpp::List ols_fit_cpp(const arma::mat& X, const arma::vec& y,
                       const arma::vec& w, int nthreads = 1) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (y.n_elem != n)
    Rcpp::stop("ols_fit_cpp: length(y) must equal nrow(X).");
  if (w.n_elem != n && w.n_elem != 0)
    Rcpp::stop("ols_fit_cpp: length(w) must equal nrow(X).");
  if (n <= p)
    Rcpp::stop("ols_fit_cpp: need more rows than columns "
               "(n = %u, p = %u).", n, p);

  const OlsData d = ols_data(X, y, w);
  const int P = d.p, N = d.n;
  const std::size_t PP = (std::size_t)P * P;

  // ---- Pass 1: G = X'WX, c = X'Wy -------------------------------------
  std::vector<double> Gc((std::size_t)d.nchunk * PP, 0.0);
  std::vector<double> cc((std::size_t)d.nchunk * P, 0.0);
  ols_for_chunks(d, nthreads, [&](int c) {
    ols_gram_rows(d, d.w, d.chunk_begin(c), d.chunk_begin(c + 1),
                  Gc.data() + (std::size_t)c * PP,
                  cc.data() + (std::size_t)c * P);
  });
  std::vector<double> L(PP, 0.0), beta(P, 0.0), delta(P, 0.0);
  for (int c = 0; c < d.nchunk; ++c) {
    const double* Gk = Gc.data() + (std::size_t)c * PP;
    for (std::size_t a = 0; a < PP; ++a) L[a] += Gk[a];
    for (int j = 0; j < P; ++j) beta[j] += cc[(std::size_t)c * P + j];
  }
  // Mirror the upper triangle (the Cholesky reads the lower one).
  for (int j = 0; j < P; ++j)
    for (int k = j + 1; k < P; ++k)
      L[(std::size_t)k * P + j] = L[(std::size_t)j * P + k];

  // ---- Cholesky, and whether to trust it --------------------------------
  // The columns are scaled to unit length first (G_s = D G D with
  // D = diag(G)^-1/2), which is the scaling Cholesky is most accurate in;
  // L = D^-1 L_s is the factor of G itself.
  std::vector<double> sc(P);
  bool ok = true;
  for (int j = 0; j < P; ++j) {
    const double gjj = L[(std::size_t)j * P + j];
    if (!(gjj > 0.0) || !std::isfinite(gjj)) ok = false;
    sc[j] = ok ? std::sqrt(gjj) : 1.0;
  }
  if (ok) {
    for (int j = 0; j < P; ++j)
      for (int k = 0; k < P; ++k)
        L[(std::size_t)j * P + k] /= sc[j] * sc[k];
    ok = ols_chol(L.data(), P);
  }
  if (ok) {
    // A pivot of L_s is the fraction of a column's length that is left
    // after the columns before it are projected out (the quantity the rank
    // test of ols_fit_qr looks at). Below 0.01 the condition number of G_s
    // is near 1e4 or above, where (X'WX)^-1 and the hat diagonal would lose
    // more than a few digits against QR; such a design is left to QR, which
    // also decides whether it is rank deficient.
    double smin = L[0];
    for (int j = 0; j < P; ++j)
      smin = std::min(smin, L[(std::size_t)j * P + j]);
    ok = smin > 1e-2;
  }
  if (ok)
    for (int j = 0; j < P; ++j)
      for (int k = 0; k <= j; ++k) L[(std::size_t)j * P + k] *= sc[j];

  arma::vec fitted(n), resid(n), hatdiag(n);
  if (ok) {
    ols_chol_solve(L.data(), P, beta.data());        // beta0

    // ---- Pass 2: r0 = y - X beta0, g = X'W r0 ---------------------------
    std::vector<double> gc((std::size_t)d.nchunk * P, 0.0);
    ols_for_chunks(d, nthreads, [&](int c) {
      std::vector<double> f(d.block), r(d.block);
      double* g = gc.data() + (std::size_t)c * P;
      const int r1 = d.chunk_begin(c + 1);
      for (int b0 = d.chunk_begin(c); b0 < r1; b0 += d.block) {
        const int m = std::min(d.block, r1 - b0);
        std::fill(f.begin(), f.begin() + m, 0.0);
        for (int j = 0; j < P; ++j) {
          const double bj = beta[j];
          const double* xj = d.col(j) + b0;
          for (int i = 0; i < m; ++i) f[i] += bj * xj[i];
        }
        for (int i = 0; i < m; ++i) {
          const double ri = d.y[b0 + i] - f[i];
          r[i] = d.w ? d.w[b0 + i] * ri : ri;
        }
        for (int j = 0; j < P; ++j)
          g[j] += ols_dot(r.data(), d.col(j) + b0, m);
      }
    });
    for (int c = 0; c < d.nchunk; ++c)
      for (int j = 0; j < P; ++j) delta[j] += gc[(std::size_t)c * P + j];
    ols_chol_solve(L.data(), P, delta.data());

    // The step is the error of beta0, about cond(X)^2 * eps relative. A
    // larger one means the design is too ill-conditioned for this route.
    const double nb = ols_fit_norm(L.data(), P, beta.data());
    const double nd = ols_fit_norm(L.data(), P, delta.data());
    ok = std::isfinite(nd) && std::isfinite(nb) && nd <= 1e-10 * nb;
    if (ok)
      for (int j = 0; j < P; ++j) beta[j] += delta[j];
  }

  if (!ok) {
    arma::vec wv = w;
    if (wv.n_elem == 0) wv.ones(n);
    return ols_fit_qr(X, y, wv);
  }

  // ---- Pass 3: fitted values, residuals, hat diagonal --------------------
  std::vector<double> rssc(d.nchunk, 0.0);
  ols_for_chunks(d, nthreads, [&](int c) {
    std::vector<double> f(d.block), h(d.block);
    std::vector<double> Z((std::size_t)d.block * P);
    const int r1 = d.chunk_begin(c + 1);
    double rss = 0.0;
    for (int b0 = d.chunk_begin(c); b0 < r1; b0 += d.block) {
      const int m = std::min(d.block, r1 - b0);
      std::fill(f.begin(), f.begin() + m, 0.0);
      std::fill(h.begin(), h.begin() + m, 0.0);
      // Column j of Z = L^-1 x (forward substitution, a column at a time).
      for (int j = 0; j < P; ++j) {
        const double bj = beta[j];
        const double* xj = d.col(j) + b0;
        double* zj = Z.data() + (std::size_t)j * d.block;
        const double* Lj = L.data() + (std::size_t)j * P;
        for (int i = 0; i < m; ++i) {
          f[i] += bj * xj[i];
          zj[i] = xj[i];
        }
        for (int k = 0; k < j; ++k) {
          const double ljk = Lj[k];
          const double* zk = Z.data() + (std::size_t)k * d.block;
          for (int i = 0; i < m; ++i) zj[i] -= ljk * zk[i];
        }
        const double ljj = Lj[j];
        for (int i = 0; i < m; ++i) {
          zj[i] /= ljj;
          h[i] += zj[i] * zj[i];
        }
      }
      for (int i = 0; i < m; ++i) {
        const double wi = d.w ? d.w[b0 + i] : 1.0;
        const double ri = d.y[b0 + i] - f[i];
        fitted[b0 + i]  = f[i];
        resid[b0 + i]   = ri;
        hatdiag[b0 + i] = wi * h[i];
        rss += wi * ri * ri;
      }
    }
    rssc[c] = rss;
  });
  double rss = 0.0;
  for (int c = 0; c < d.nchunk; ++c) rss += rssc[c];

  const arma::uword df = n - p;
  const double sigma2 = rss / static_cast<double>(df);

  // (X'WX)^-1 = L^-T L^-1.
  std::vector<double> Linv(PP, 0.0);
  for (int c = 0; c < P; ++c) {
    for (int i = c; i < P; ++i) {
      const double* Li = L.data() + (std::size_t)i * P;
      double sum = (i == c) ? 1.0 : 0.0;
      for (int k = c; k < i; ++k) sum -= Li[k] * Linv[(std::size_t)k * P + c];
      Linv[(std::size_t)i * P + c] = sum / Li[i];
    }
  }
  arma::mat XtXinv(p, p);
  for (int a = 0; a < P; ++a) {
    for (int b = a; b < P; ++b) {
      double sum = 0.0;
      for (int k = b; k < P; ++k)
        sum += Linv[(std::size_t)k * P + a] * Linv[(std::size_t)k * P + b];
      XtXinv(a, b) = sum;
      XtXinv(b, a) = sum;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("coefficients") = arma::vec(beta),
    Rcpp::Named("fitted")       = fitted,
    Rcpp::Named("residuals")    = resid,
    Rcpp::Named("sigma2")       = sigma2,
    Rcpp::Named("rss")          = rss,
    Rcpp::Named("df")           = static_cast<int>(df),
    Rcpp::Named("XtXinv")       = XtXinv,
    Rcpp::Named("hatdiag")      = hatdiag,
    Rcpp::Named("rank")         = static_cast<int>(p));
}

// Variance-covariance matrix for a weighted-least-squares fit.
//
// X       -- n x p design matrix.
// w       -- length-n weights.
// resid   -- length-n residuals on the ORIGINAL scale (y - X coef).
// XtXinv  -- (X'WX)^-1 (the bread; from ols_fit_cpp).
// hatdiag -- hat diagonal of the weighted problem (from ols_fit_cpp).
// sigma2  -- residual variance (from ols_fit_cpp).
// type    -- 0 classical, 1 HC0, 2 HC1, 3 HC2, 4 HC3.
//
// Classical: sigma2 * (X'WX)^-1.
// Sandwich:  B * M * B with bread B = (X'WX)^-1 and meat
//   M = sum_i (Xw_i Xw_i') ew_i^2 c_i,
// where Xw_i = sqrt(w_i) X_i, ew_i = sqrt(w_i) resid_i is the residual of
// the transformed problem, and the leverage correction c_i is
//   HC0: 1                HC1: n/(n-p)
//   HC2: 1/(1-h_ii)       HC3: 1/(1-h_ii)^2.
//
// [[Rcpp::export]]
arma::mat ols_vcov_cpp(const arma::mat& X, const arma::vec& w,
                       const arma::vec& resid, const arma::mat& XtXinv,
                       const arma::vec& hatdiag, double sigma2,
                       int type) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (type == 0)
    return sigma2 * XtXinv;

  // The sandwich is built on the sqrt(w)-weighted problem, so the HC
  // corrections match sandwich::vcovHC on a weighted lm: with
  // Xw_i = sqrt(w_i) X_i and ew_i = sqrt(w_i) resid_i, the meat
  // Xw' diag(ew^2 c) Xw is sum_i v_i X_i X_i' with v_i = w_i^2 resid_i^2 c_i.
  arma::vec cfac(n, arma::fill::ones);
  if (type == 2) {                          // HC1
    cfac.fill(static_cast<double>(n) /
              static_cast<double>(n - p));
  } else if (type == 3) {                   // HC2
    cfac = 1.0 / (1.0 - hatdiag);
  } else if (type == 4) {                   // HC3
    cfac = 1.0 / arma::square(1.0 - hatdiag);
  } else if (type != 1) {                   // HC0 leaves cfac == 1
    Rcpp::stop("ols_vcov_cpp: unknown type code %d.", type);
  }
  const arma::vec v = arma::square(w % resid) % cfac;

  // One pass over the rows, chunk sums added in order (see ols_fit_cpp).
  const OlsData d = ols_data(X, resid, w);
  const int P = d.p;
  const std::size_t PP = (std::size_t)P * P;
  std::vector<double> G(PP, 0.0), Gk(PP);
  for (int c = 0; c < d.nchunk; ++c) {
    std::fill(Gk.begin(), Gk.end(), 0.0);
    ols_gram_rows(d, v.memptr(), d.chunk_begin(c), d.chunk_begin(c + 1),
                  Gk.data(), nullptr);
    for (std::size_t a = 0; a < PP; ++a) G[a] += Gk[a];
  }
  arma::mat meat(p, p);
  for (int j = 0; j < P; ++j) {
    for (int k = j; k < P; ++k) {
      meat(j, k) = G[(std::size_t)j * P + k];
      meat(k, j) = G[(std::size_t)j * P + k];
    }
  }

  return XtXinv * meat * XtXinv;
}
