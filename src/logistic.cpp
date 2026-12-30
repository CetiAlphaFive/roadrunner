// roadrunner -- src/logistic.cpp
//
// Binary logistic regression engine (iteratively reweighted least squares).
//
// Exports:
//   logreg_fit_cpp  -- IRLS / Fisher scoring solve. Returns coefficients,
//                      fitted probabilities, linear predictor, IRLS working
//                      weights, deviance, null deviance, iteration count,
//                      a convergence flag, (X'WX)^-1, the hat-diagonal, and
//                      a separation code (see logreg_separation).
//                      Non-convergence (e.g. perfect separation) is NOT an
//                      error -- it returns converged = false and the R side
//                      warns.
//   logreg_vcov_cpp -- classical and HC0/HC1/HC2/HC3 sandwich
//                      variance-covariance matrices.
//
// Method (logreg_fit_cpp). Fisher scoring in its Newton form: with working
// weights W = w .* mu (1 - mu),
//
//   beta <- beta + (X'WX)^-1 X'(w .* (y - mu)),
//
// which is the IRLS step on the working response
// z = eta + (y - mu) / (mu (1 - mu)) written as an increment. One pass over
// the rows forms X'WX and the score, a second the new linear predictor,
// probabilities and deviance. X'WX is factored by Cholesky with its columns
// scaled to unit length. The normal equations square the condition number,
// but the increment form corrects itself: the error of a step is
// proportional to the step, which goes to zero. When a scaled Cholesky pivot
// falls below 0.01 (collinear columns, or weights collapsing under
// separation) the whole fit is done by QR instead (logreg_fit_qr), which
// also decides whether the design is rank deficient.
//
// Conventions:
//   - Fitted probabilities mu are clamped to [eps, 1 - eps] so the
//     working weights and the deviance stay finite under separation.
//   - Determinism: the rows are cut into chunks whose boundaries depend only
//     on the size of the problem, each chunk is summed on its own, and the
//     chunk sums are added in order (see rr_rows.h). The result is the same
//     for every thread count, and the scoring route uses no BLAS.

// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]

// No fused multiply-add (see the header); must come before every other
// include.
#include "fpcontract.h"

#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <vector>

#include "rr_rows.h"
using namespace Rcpp;
using namespace rr_rows;

namespace {

// Numerically safe logistic CDF: mu = 1 / (1 + exp(-eta)), evaluated in a
// branchy form that avoids overflow for large |eta|.
inline double plogis_one(double eta) {
  if (eta >= 0.0) {
    const double z = std::exp(-eta);
    return 1.0 / (1.0 + z);
  }
  const double z = std::exp(eta);
  return z / (1.0 + z);
}

// Binomial deviance contribution clamped against log(0): the caller passes
// mu already clamped to [eps, 1 - eps], so each log is finite.
inline double dev_resid_sq(double yi, double mui, double wi) {
  double term = 0.0;
  if (yi > 0.0)        term += yi * std::log(yi / mui);
  if (yi < 1.0)        term += (1.0 - yi) * std::log((1.0 - yi) / (1.0 - mui));
  return 2.0 * wi * term;
}

// Is the returned point of a fit a sign of separation? eta and mu are the
// linear predictor and the probabilities at the returned coefficients, A the
// inverse information there. 0 = no, 1 = complete, 2 = quasi-complete
// suspected. The rules are those of dev/lean/core/RR/Logreg/Separation.lean.
//
// 1: every row has (2 y - 1) * eta > 0, that is, the returned coefficients
//    are themselves a completely separating direction. Then no
//    maximum-likelihood estimate exists (not_isMLE_of_completeSep), so this
//    cannot hold for data that have one.
// 2: with d = A X'(w .* (y - mu)) the next scoring step from the returned
//    point and m = (2 y - 1) .* (X d): max(m) >= 0.5 and
//    min(m) >= -1e-6 * max(m) (SepRule). The step is still large and moves no
//    row towards the wrong class. With 0 in place of 1e-6 this would be the
//    definition of quasi-complete separation, but rounding leaves the rows on
//    the separating hyperplane with tiny margins of either sign, so a
//    tolerance is needed and the rule is a heuristic
//    (sepRule_not_certificate). At an estimate the step is zero and the rule
//    cannot hold (not_sepRule_newton_of_isMLE).
//
// The scoring route gets the step from its last factorisation and the
// margins from the pass that forms the hat diagonal (logreg_fit_cpp); the QR
// route calls logreg_separation. A row's margin is a sum over the columns in
// order and the extremes do not depend on the order of the rows, so the code
// is the same for every thread count.
inline int logreg_sep_code(bool complete, double lo, double hi) {
  if (complete) return 1;
  return (std::isfinite(hi) && hi >= 0.5 && lo >= -1e-6 * hi) ? 2 : 0;
}

int logreg_separation(const arma::mat& X, const arma::vec& y,
                      const arma::vec& w, const arma::vec& eta,
                      const arma::vec& mu, const arma::mat& A) {
  const arma::uword n = X.n_rows, p = X.n_cols;
  bool complete = true;
  for (arma::uword i = 0; i < n && complete; ++i)
    complete = (2.0 * y[i] - 1.0) * eta[i] > 0.0;
  if (complete) return 1;

  arma::vec r(n), f(n, arma::fill::zeros);
  for (arma::uword i = 0; i < n; ++i) r[i] = w[i] * (y[i] - mu[i]);
  std::vector<double> g(p), d(p, 0.0);
  for (arma::uword j = 0; j < p; ++j) {
    const double* xj = X.colptr(j);
    double sum = 0.0;
    for (arma::uword i = 0; i < n; ++i) sum += xj[i] * r[i];
    g[j] = sum;
  }
  for (arma::uword j = 0; j < p; ++j)
    for (arma::uword k = 0; k < p; ++k) d[j] += A(j, k) * g[k];
  for (arma::uword j = 0; j < p; ++j) {
    const double* xj = X.colptr(j);
    const double dj = d[j];
    for (arma::uword i = 0; i < n; ++i) f[i] += dj * xj[i];
  }
  double lo = arma::datum::inf, hi = -arma::datum::inf;
  for (arma::uword i = 0; i < n; ++i) {
    const double m = (2.0 * y[i] - 1.0) * f[i];
    if (!(m >= lo)) lo = m;      // a NaN ends up in lo
    if (m > hi) hi = m;
  }
  return logreg_sep_code(false, lo, hi);
}

}  // namespace

// Binary logistic regression via iteratively reweighted least squares.
//
// X     -- n x p design matrix (intercept column included by the caller).
// y     -- length-n response, each element in {0, 1}.
// w     -- length-n strictly positive prior weights (ones for the
//          unweighted fit).
// maxit -- maximum number of IRLS iterations.
// tol   -- convergence tolerance on the relative change in deviance.
//
// Fisher scoring: at each step form eta = X beta, mu = plogis(eta) clamped
// to [eps, 1 - eps], working weights W = w .* mu (1 - mu) and working
// response z = eta + (y - mu) / (mu (1 - mu)); update beta by a weighted
// economy-QR least-squares solve of diag(sqrt(W)) X against
// diag(sqrt(W)) z. Iterate until |dev - dev_old| / (|dev| + 0.1) < tol or
// maxit is reached. Non-convergence is reported via converged = false.
//
// The whole fit by IRLS with an economy QR of diag(sqrt(W)) X in every step:
// the route for designs the scoring route cannot be trusted with.
static Rcpp::List logreg_fit_qr(const arma::mat& X, const arma::vec& y,
                                const arma::vec& w, int maxit, double tol,
                                bool has_intercept) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (y.n_elem != n)
    Rcpp::stop("logreg_fit_cpp: length(y) must equal nrow(X).");
  if (w.n_elem != n)
    Rcpp::stop("logreg_fit_cpp: length(w) must equal nrow(X).");
  if (n <= p)
    Rcpp::stop("logreg_fit_cpp: need more rows than columns "
               "(n = %u, p = %u).", n, p);
  if (maxit < 1)
    Rcpp::stop("logreg_fit_cpp: maxit must be at least 1.");

  const double eps = 1e-10;          // probability clamp.
  const double wsum = arma::accu(w);

  // Null deviance baseline: the canonical "intercept-only" model under
  // the link is eta = const. With an intercept column in X, the best
  // constant is the weighted mean of y; without an intercept (e.g.
  // y ~ 0 + x), the null model has eta = 0 -> mu = 0.5 (BUG-020 fix,
  // v0.0.0.9055). Without the has_intercept switch this used to use
  // mean(y) always, which disagrees with stats::glm() and is internally
  // inconsistent with the df.null adjustment on the R side.
  double mu0;
  if (has_intercept) {
    mu0 = arma::dot(w, y) / wsum;
  } else {
    mu0 = 0.5;
  }
  mu0 = std::min(std::max(mu0, eps), 1.0 - eps);
  double null_deviance = 0.0;
  for (arma::uword i = 0; i < n; ++i)
    null_deviance += dev_resid_sq(y(i), mu0, w(i));

  // IRLS state. beta starts at zero -> eta == 0, mu == 0.5 everywhere.
  arma::vec beta(p, arma::fill::zeros);
  arma::vec eta(n, arma::fill::zeros);
  arma::vec mu(n);
  mu.fill(0.5);
  arma::vec Wirls(n);                // working weights w .* mu (1 - mu).

  double deviance = arma::datum::inf;
  bool converged = false;
  int iter = 0;
  arma::mat R;                       // last accepted QR R factor (p x p).
  arma::mat Q;                       // last accepted QR Q factor (n x p).

  for (iter = 1; iter <= maxit; ++iter) {
    // Working weights and working response at the current iterate.
    const arma::vec varmu = mu % (1.0 - mu);
    Wirls = w % varmu;
    const arma::vec z = eta + (y - mu) / varmu;

    // Weighted economy-QR solve: diag(sqrt(W)) X beta = diag(sqrt(W)) z.
    const arma::vec sw = arma::sqrt(Wirls);
    arma::mat Xw = X;
    Xw.each_col() %= sw;
    const arma::vec zw = z % sw;

    arma::mat Qi, Ri;
    if (!arma::qr_econ(Qi, Ri, Xw))
      Rcpp::stop("logreg_fit_cpp: QR factorisation failed at iteration %d.",
                 iter);

    // Rank check on the working design. |R_jj| is the length of column j
    // after the columns before it are projected out; the test is relative
    // to the column's own length, as in glm.fit (tolerance 1e-7), so it does
    // not depend on the units of the columns. A hard error.
    const arma::vec rdiag = arma::abs(Ri.diag());
    for (arma::uword j = 0; j < p; ++j)
      if (rdiag(j) <= 1e-7 * arma::norm(Xw.col(j), 2))
        Rcpp::stop("logreg_fit_cpp: rank-deficient model matrix; "
                   "drop collinear columns or set singular.ok = TRUE.");

    beta = arma::solve(arma::trimatu(Ri), Qi.t() * zw);
    Q = Qi;
    R = Ri;

    // Refresh eta / mu / deviance at the new beta.
    eta = X * beta;
    for (arma::uword i = 0; i < n; ++i)
      mu(i) = std::min(std::max(plogis_one(eta(i)), eps), 1.0 - eps);
    double dev_new = 0.0;
    for (arma::uword i = 0; i < n; ++i)
      dev_new += dev_resid_sq(y(i), mu(i), w(i));

    if (std::abs(dev_new - deviance) / (std::abs(dev_new) + 0.1) < tol) {
      deviance = dev_new;
      converged = true;
      break;
    }
    deviance = dev_new;
  }
  if (iter > maxit) iter = maxit;

  // Final Fisher information at the converged iterate. R and Q above come
  // from the QR of the working design BEFORE the last beta update; the
  // observed covariance and hat values must use the working weights at
  // the converged mu, so re-factor diag(sqrt(W_final)) X. This matches
  // the (X'WX)^-1 that glm() reports from its last iteration.
  {
    const arma::vec varmu = mu % (1.0 - mu);
    const arma::vec sw = arma::sqrt(w % varmu);
    arma::mat Xw = X;
    Xw.each_col() %= sw;
    arma::mat Qf, Rf;
    if (!arma::qr_econ(Qf, Rf, Xw))
      Rcpp::stop("logreg_fit_cpp: final QR factorisation failed.");
    Q = Qf;
    R = Rf;
  }

  // (X'WX)^-1 from the final QR: R^-1 R^-T. R is upper-triangular.
  const arma::mat Rinv = arma::inv(arma::trimatu(R));
  const arma::mat XtWXinv = Rinv * Rinv.t();

  // Hat diagonal of the final weighted problem: h_ii = rowSums(Q^2).
  const arma::vec hatdiag = arma::sum(arma::square(Q), 1);

  return Rcpp::List::create(
    Rcpp::Named("coefficients")  = beta,
    Rcpp::Named("fitted")        = mu,
    Rcpp::Named("eta")           = eta,
    Rcpp::Named("working")       = Wirls,
    Rcpp::Named("deviance")      = deviance,
    Rcpp::Named("null.deviance") = null_deviance,
    Rcpp::Named("iter")          = iter,
    Rcpp::Named("converged")     = converged,
    Rcpp::Named("XtWXinv")       = XtWXinv,
    Rcpp::Named("hatdiag")       = hatdiag);
}

namespace {

// What the scoring iterations leave behind.
struct LogregFit {
  std::vector<double> beta;   // coefficients
  std::vector<double> L;      // Cholesky factor of X'WX at the final fit
  std::vector<double> step;   // the next scoring step from the final fit
  arma::vec eta, mu;          // linear predictor and probabilities
  arma::vec Wirls;            // working weights of the last iteration
  arma::vec Wfin;             // working weights at the final probabilities
  double deviance = 0.0, null_deviance = 0.0;
  int iter = 0;
  bool converged = false;
};

// Fisher scoring on the normal equations. Returns false when the design is
// too ill-conditioned for this route (the caller then uses QR).
bool logreg_scoring(const arma::mat& X, const arma::vec& y, const arma::vec& w,
                    int maxit, double tol, bool has_intercept, int nthreads,
                    LogregFit& F) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  const double eps = 1e-10;          // probability clamp.
  const int N = (int)n, P = (int)p;
  const std::size_t PP = (std::size_t)P * P;

  // Working residual r = (y - mu) / (mu (1 - mu)) and weights W: the kernel
  // of rr_rows.h then gives X'WX and X'W r = X'(w .* (y - mu)).
  arma::vec& Wirls = F.Wirls;
  arma::vec& Wfin = F.Wfin;
  Wirls.set_size(n);
  Wfin.set_size(n);
  arma::vec rwork(n);
  RowData d = rr_row_data(X, rwork, Wirls);
  const int nchunk = d.nchunk;

  // Null deviance: intercept-only model (mu = weighted mean of y), or
  // mu = 0.5 without an intercept.
  double wsum = 0.0, wy = 0.0;
  for (int i = 0; i < N; ++i) {
    wsum += w[i];
    wy += w[i] * y[i];
  }
  double mu0 = has_intercept ? wy / wsum : 0.5;
  mu0 = std::min(std::max(mu0, eps), 1.0 - eps);
  double& null_deviance = F.null_deviance;
  null_deviance = 0.0;
  for (int i = 0; i < N; ++i) null_deviance += dev_resid_sq(y[i], mu0, w[i]);

  std::vector<double>& beta = F.beta;
  beta.assign(P, 0.0);
  std::vector<double> delta(P), sc(P);
  arma::vec& eta = F.eta;
  arma::vec& mu = F.mu;
  eta.zeros(n);
  mu.set_size(n);
  mu.fill(0.5);
  std::vector<double> Gc((std::size_t)nchunk * PP), gc((std::size_t)nchunk * P);
  std::vector<double>& L = F.L;
  L.assign(PP, 0.0);
  std::vector<double> devc(nchunk);

  // X'VX (v = w .* mu (1 - mu), stored in `wv`) with its columns scaled to
  // unit length, factored in place: L = D^-1 L_s. Also the score in `delta`
  // when `score` is set. False when the factorisation cannot be trusted.
  auto factor = [&](arma::vec& wv, bool score) -> bool {
    std::fill(Gc.begin(), Gc.end(), 0.0);
    std::fill(gc.begin(), gc.end(), 0.0);
    rr_for_chunks(d, nthreads, [&](int c) {
      const int r0 = d.chunk_begin(c), r1 = d.chunk_begin(c + 1);
      for (int i = r0; i < r1; ++i) {
        const double varmu = mu[i] * (1.0 - mu[i]);
        wv[i] = w[i] * varmu;
        rwork[i] = (y[i] - mu[i]) / varmu;
      }
      rr_gram_rows(d, wv.memptr(), r0, r1, Gc.data() + (std::size_t)c * PP,
                   score ? gc.data() + (std::size_t)c * P : nullptr);
    });
    std::fill(L.begin(), L.end(), 0.0);
    std::fill(delta.begin(), delta.end(), 0.0);
    for (int c = 0; c < nchunk; ++c) {
      const double* Gk = Gc.data() + (std::size_t)c * PP;
      for (std::size_t a = 0; a < PP; ++a) L[a] += Gk[a];
      if (score)
        for (int j = 0; j < P; ++j) delta[j] += gc[(std::size_t)c * P + j];
    }
    for (int j = 0; j < P; ++j)
      for (int k = j + 1; k < P; ++k)
        L[(std::size_t)k * P + j] = L[(std::size_t)j * P + k];
    for (int j = 0; j < P; ++j) {
      const double gjj = L[(std::size_t)j * P + j];
      if (!(gjj > 0.0) || !std::isfinite(gjj)) return false;
      sc[j] = std::sqrt(gjj);
    }
    for (int j = 0; j < P; ++j)
      for (int k = 0; k < P; ++k)
        L[(std::size_t)j * P + k] /= sc[j] * sc[k];
    if (!rr_chol(L.data(), P)) return false;
    // A scaled pivot is the fraction of a column's length left after the
    // columns before it are projected out; below 0.01 the design is left
    // to QR (see the top of the file).
    for (int j = 0; j < P; ++j)
      if (!(L[(std::size_t)j * P + j] > 1e-2)) return false;
    for (int j = 0; j < P; ++j)
      for (int k = 0; k <= j; ++k) L[(std::size_t)j * P + k] *= sc[j];
    return true;
  };

  double& deviance = F.deviance;
  deviance = arma::datum::inf;
  bool& converged = F.converged;
  converged = false;
  bool ok = true;
  int& iter = F.iter;
  iter = 0;

  for (iter = 1; iter <= maxit; ++iter) {
    if (!factor(Wirls, true)) {
      ok = false;
      break;
    }
    rr_chol_solve(L.data(), P, delta.data());
    for (int j = 0; j < P; ++j) beta[j] += delta[j];
    if (!std::isfinite(rr_fit_norm(L.data(), P, beta.data()))) {
      ok = false;
      break;
    }

    // New linear predictor, probabilities and deviance.
    rr_for_chunks(d, nthreads, [&](int c) {
      std::vector<double> f(d.block);
      const int r1 = d.chunk_begin(c + 1);
      double dev = 0.0;
      for (int b0 = d.chunk_begin(c); b0 < r1; b0 += d.block) {
        const int m = std::min(d.block, r1 - b0);
        std::fill(f.begin(), f.begin() + m, 0.0);
        for (int j = 0; j < P; ++j) {
          const double bj = beta[j];
          const double* xj = d.col(j) + b0;
          for (int i = 0; i < m; ++i) f[i] += bj * xj[i];
        }
        for (int i = 0; i < m; ++i) {
          eta[b0 + i] = f[i];
          const double mi = std::min(std::max(plogis_one(f[i]), eps), 1.0 - eps);
          mu[b0 + i] = mi;
          dev += dev_resid_sq(y[b0 + i], mi, w[b0 + i]);
        }
      }
      devc[c] = dev;
    });
    double dev_new = 0.0;
    for (int c = 0; c < nchunk; ++c) dev_new += devc[c];

    if (std::abs(dev_new - deviance) / (std::abs(dev_new) + 0.1) < tol) {
      deviance = dev_new;
      converged = true;
      break;
    }
    deviance = dev_new;
  }
  if (iter > maxit) iter = maxit;

  // X'WX at the final probabilities, for (X'WX)^-1 and the hat diagonal,
  // and the score there, for the step the separation rule looks at.
  if (ok) ok = factor(Wfin, true);
  if (ok) {
    rr_chol_solve(L.data(), P, delta.data());
    F.step = delta;
  }
  return ok;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List logreg_fit_cpp(const arma::mat& X, const arma::vec& y,
                          const arma::vec& w, int maxit, double tol,
                          bool has_intercept = true, int nthreads = 1) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (y.n_elem != n)
    Rcpp::stop("logreg_fit_cpp: length(y) must equal nrow(X).");
  if (w.n_elem != n)
    Rcpp::stop("logreg_fit_cpp: length(w) must equal nrow(X).");
  if (n <= p)
    Rcpp::stop("logreg_fit_cpp: need more rows than columns "
               "(n = %u, p = %u).", n, p);
  if (maxit < 1)
    Rcpp::stop("logreg_fit_cpp: maxit must be at least 1.");

  const int P = (int)p;
  const std::size_t PP = (std::size_t)P * P;
  LogregFit F;
  if (!logreg_scoring(X, y, w, maxit, tol, has_intercept, nthreads, F)) {
    Rcpp::List f = logreg_fit_qr(X, y, w, maxit, tol, has_intercept);
    f["separation"] = logreg_separation(
      X, y, w, Rcpp::as<arma::vec>(f["eta"]), Rcpp::as<arma::vec>(f["fitted"]),
      Rcpp::as<arma::mat>(f["XtWXinv"]));
    return f;
  }
  const std::vector<double>& beta = F.beta;
  const std::vector<double>& L = F.L;
  const arma::vec& eta = F.eta;
  const arma::vec& mu = F.mu;
  const arma::vec& Wirls = F.Wirls;
  const arma::vec& Wfin = F.Wfin;
  const double deviance = F.deviance, null_deviance = F.null_deviance;
  const int iter = F.iter;
  const bool converged = F.converged;
  const RowData d = rr_row_data(X, Wfin, Wfin);

  // Hat diagonal h_i = W_i |L^-1 x_i|^2 (forward substitution, a column at
  // a time, over blocks of rows). The same pass gives what the separation
  // rules need (see logreg_separation): whether every row is on its own side
  // at the fit, and the extremes of the margins along the next step.
  arma::vec hatdiag(n);
  const std::vector<double>& step = F.step;
  std::vector<double> sep_lo(d.nchunk, arma::datum::inf),
    sep_hi(d.nchunk, -arma::datum::inf);
  std::vector<unsigned char> sep_all(d.nchunk, 1);
  rr_for_chunks(d, nthreads, [&](int c) {
    std::vector<double> h(d.block), Z((std::size_t)d.block * P), fs(d.block);
    const int r1 = d.chunk_begin(c + 1);
    double lo = arma::datum::inf, hi = -arma::datum::inf;
    bool all = true;
    for (int b0 = d.chunk_begin(c); b0 < r1; b0 += d.block) {
      const int m = std::min(d.block, r1 - b0);
      std::fill(h.begin(), h.begin() + m, 0.0);
      std::fill(fs.begin(), fs.begin() + m, 0.0);
      for (int j = 0; j < P; ++j) {
        const double* xj = d.col(j) + b0;
        double* zj = Z.data() + (std::size_t)j * d.block;
        const double* Lj = L.data() + (std::size_t)j * P;
        const double sj = step[j];
        for (int i = 0; i < m; ++i) fs[i] += sj * xj[i];
        for (int i = 0; i < m; ++i) zj[i] = xj[i];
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
      for (int i = 0; i < m; ++i) hatdiag[b0 + i] = Wfin[b0 + i] * h[i];
      for (int i = 0; i < m; ++i) {
        const double sgn = 2.0 * y[b0 + i] - 1.0;
        const double mi = sgn * fs[i];
        if (!(mi >= lo)) lo = mi;      // a NaN ends up in lo
        if (mi > hi) hi = mi;
        if (!(sgn * eta[b0 + i] > 0.0)) all = false;
      }
    }
    sep_lo[c] = lo;
    sep_hi[c] = hi;
    sep_all[c] = all;
  });
  double sep_min = arma::datum::inf, sep_max = -arma::datum::inf;
  bool sep_complete = true;
  for (int c = 0; c < d.nchunk; ++c) {
    if (!(sep_lo[c] >= sep_min)) sep_min = sep_lo[c];
    if (sep_hi[c] > sep_max) sep_max = sep_hi[c];
    if (!sep_all[c]) sep_complete = false;
  }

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
  arma::mat XtWXinv(p, p);
  for (int a = 0; a < P; ++a) {
    for (int b = a; b < P; ++b) {
      double sum = 0.0;
      for (int k = b; k < P; ++k)
        sum += Linv[(std::size_t)k * P + a] * Linv[(std::size_t)k * P + b];
      XtWXinv(a, b) = sum;
      XtWXinv(b, a) = sum;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("coefficients")  = arma::vec(beta),
    Rcpp::Named("fitted")        = mu,
    Rcpp::Named("eta")           = eta,
    Rcpp::Named("working")       = Wirls,
    Rcpp::Named("deviance")      = deviance,
    Rcpp::Named("null.deviance") = null_deviance,
    Rcpp::Named("iter")          = iter,
    Rcpp::Named("converged")     = converged,
    Rcpp::Named("XtWXinv")       = XtWXinv,
    Rcpp::Named("hatdiag")       = hatdiag,
    Rcpp::Named("separation")    =
      logreg_sep_code(sep_complete, sep_min, sep_max));
}

// ---------------------------------------------------------------------------
// Bootstrap replicates.
//
// idx holds nb resamples of the n row indices (1-based), one after the
// other. Replicate b weights row i by (times i was drawn) * w_i and is fitted
// on the rows of positive weight, exactly as a call of logreg_fit_cpp on
// those rows would be. The replicates run side by side, each writing its own
// column; one that needs the QR route is refitted
// afterwards on the calling thread. A replicate that cannot be fitted (one
// class only, or a rank-deficient resample) is a column of NA.
// ---------------------------------------------------------------------------

namespace {

struct LogregBootWorker : public RcppParallel::Worker {
  const arma::mat& X;
  const arma::vec& y;
  const arma::vec& w;
  const int* idx;
  int maxit;
  double tol;
  bool has_intercept;
  double* coef;                        // p x nb
  std::vector<unsigned char>& state;   // 0 fitted, 1 needs QR, 2 not fitted
  int inner;                           // threads inside one replicate
  rr::FpEnv fp;   // the calling thread's floating-point settings

  LogregBootWorker(const arma::mat& X_, const arma::vec& y_,
                   const arma::vec& w_, const int* idx_, int maxit_,
                   double tol_, bool has_intercept_, double* coef_,
                   std::vector<unsigned char>& st_, int inner_)
    : X(X_), y(y_), w(w_), idx(idx_), maxit(maxit_), tol(tol_),
      has_intercept(has_intercept_), coef(coef_), state(st_), inner(inner_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    const arma::uword n = X.n_rows, p = X.n_cols;
    BootRows rows;
    LogregFit F;
    for (std::size_t b = begin; b < end; ++b) {
      const arma::uword m = rows.gather(X, y, w, idx + b * n);
      bool two = false;
      for (arma::uword i = 1; i < m && !two; ++i) two = (rows.y[i] != rows.y[0]);
      if (m <= p || !two) {
        state[b] = 2;
        continue;
      }
      if (logreg_scoring(rows.X, rows.y, rows.w, maxit, tol, has_intercept, inner, F)) {
        std::copy(F.beta.begin(), F.beta.end(), coef + b * p);
        state[b] = 0;
      } else {
        state[b] = 1;
      }
    }
  }
};

}  // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix logreg_boot_cpp(const arma::mat& X, const arma::vec& y,
                                    const arma::vec& w,
                                    const Rcpp::IntegerVector& idx, int nb,
                                    int maxit, double tol,
                                    bool has_intercept = true,
                                    int nthreads = 1) {
  const arma::uword n = X.n_rows, p = X.n_cols;
  if (y.n_elem != n) Rcpp::stop("logreg_boot_cpp: length(y) must equal nrow(X).");
  if (w.n_elem != n) Rcpp::stop("logreg_boot_cpp: length(w) must equal nrow(X).");
  if (maxit < 1) Rcpp::stop("logreg_boot_cpp: maxit must be at least 1.");
  if (nb < 0 || (double)idx.size() != (double)n * nb)
    Rcpp::stop("logreg_boot_cpp: nb resamples of the n rows are needed.");
  for (R_xlen_t k = 0; k < idx.size(); ++k)
    if (idx[k] < 1 || (arma::uword)idx[k] > n)
      Rcpp::stop("logreg_boot_cpp: a row index is out of range.");

  Rcpp::NumericMatrix out(p, nb);
  std::fill(out.begin(), out.end(), NA_REAL);
  if (nb == 0) return out;
  std::vector<unsigned char> state(nb, 0);
  // Replicates side by side: as many as there are threads and as about 2 GB
  // of gathered rows allow; the threads left over work inside a replicate.
  // Neither number changes a result.
  const int total = std::max(1, nthreads);
  const int outer = rr_boot_workers(total, nb, n, p);
  LogregBootWorker worker(X, y, w, idx.begin(), maxit, tol, has_intercept,
                          out.begin(), state, std::max(1, total / outer));
  if (outer == 1)
    worker(0, (std::size_t)nb);
  else
    RcppParallel::parallelFor(0, (std::size_t)nb, worker, /*grainSize=*/1,
                              outer);

  // The replicates left to QR, which also decides rank deficiency.
  BootRows rows;
  for (int b = 0; b < nb; ++b) {
    if (state[b] != 1) continue;
    rows.gather(X, y, w, idx.begin() + (std::size_t)b * n);
    try {
      Rcpp::List f = logreg_fit_qr(rows.X, rows.y, rows.w, maxit, tol, has_intercept);
      const arma::vec cf = Rcpp::as<arma::vec>(f["coefficients"]);
      std::copy(cf.begin(), cf.end(), out.begin() + (std::size_t)b * p);
    } catch (Rcpp::exception&) {
      // Not fittable: the column stays NA.
    }
  }
  return out;
}

// Variance-covariance matrix for a logistic-regression fit.
//
// X       -- n x p design matrix.
// w       -- length-n prior weights.
// y       -- length-n response in {0, 1}.
// mu      -- length-n fitted probabilities (from logreg_fit_cpp).
// XtWXinv -- (X'WX)^-1 (the bread; from logreg_fit_cpp).
// hatdiag -- hat diagonal of the final IRLS problem (from logreg_fit_cpp).
// type    -- 0 classical, 1 HC0, 2 HC1, 3 HC2, 4 HC3.
//
// Classical: (X'WX)^-1, where W = w .* mu (1 - mu) is the Fisher
// information weight; this is the maximum-likelihood asymptotic covariance.
// Sandwich:  B * M * B with bread B = (X'WX)^-1 and meat
//   M = sum_i (X_i X_i') s_i^2 c_i,
// where s_i = w_i (y_i - mu_i) is the score residual and the leverage
// correction c_i is
//   HC0: 1                HC1: n/(n-p)
//   HC2: 1/(1-h_ii)       HC3: 1/(1-h_ii)^2.
//
// [[Rcpp::export]]
arma::mat logreg_vcov_cpp(const arma::mat& X, const arma::vec& w,
                          const arma::vec& y, const arma::vec& mu,
                          const arma::mat& XtWXinv, const arma::vec& hatdiag,
                          int type) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (type == 0)
    return XtWXinv;

  // Score residuals s_i = w_i (y_i - mu_i). The meat is built directly on
  // the (unweighted-design) score contributions so HC corrections match
  // sandwich::vcovHC on a glm fit.
  const arma::vec score = w % (y - mu);

  arma::vec cfac(n, arma::fill::ones);
  if (type == 2) {                          // HC1
    cfac.fill(static_cast<double>(n) /
              static_cast<double>(n - p));
  } else if (type == 3) {                   // HC2
    cfac = 1.0 / (1.0 - hatdiag);
  } else if (type == 4) {                   // HC3
    cfac = 1.0 / arma::square(1.0 - hatdiag);
  } else if (type != 1) {                   // HC0 leaves cfac == 1
    Rcpp::stop("logreg_vcov_cpp: unknown type code %d.", type);
  }

  // Diagonal meat weights: omega_i = s_i^2 * c_i. The meat is then
  // X' diag(omega) X.
  const arma::vec omega = arma::square(score) % cfac;

  // meat = sum_i omega_i X_i X_i', one pass over the rows with the chunk
  // sums added in order (see rr_rows.h).
  const RowData d = rr_row_data(X, y, omega);
  const int P = d.p;
  const std::size_t PP = (std::size_t)P * P;
  std::vector<double> G(PP, 0.0), Gk(PP);
  for (int c = 0; c < d.nchunk; ++c) {
    std::fill(Gk.begin(), Gk.end(), 0.0);
    rr_gram_rows(d, omega.memptr(), d.chunk_begin(c), d.chunk_begin(c + 1),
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

  return XtWXinv * meat * XtWXinv;
}
