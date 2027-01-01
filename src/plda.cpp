// src/plda.cpp
//
// Penalised linear discriminant analysis (Witten and Tibshirani 2011).
//
// A fit standardises the predictors (global mean, within-class standard
// deviation), forms the G x p matrix B of weighted class means, and finds
// each discriminant vector by a minorise-maximise iteration on
// beta' B' P B beta - d * penalty(beta). Everything the iteration needs is a
// product with B or its transpose, so nothing of size p x p is formed, and
// the part that does not depend on the penalty (the standardisation and B) is
// computed once and shared by all penalty values.
//
// The sums are plain loops in a fixed order (no BLAS or LAPACK), and every
// parallel task writes its own slots, so a result does not depend on the
// number of threads or on the linear algebra library.
#include "fpcontract.h"
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "rr_fpenv.h"
// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
using namespace Rcpp;

// Within-class standard deviation per feature, divisor n. C++-internal (returns arma::vec).
static arma::vec wcsd_impl(const arma::mat& x, const arma::ivec& y, int G) {
  const arma::uword n = x.n_rows, p = x.n_cols;
  arma::vec ss(p, arma::fill::zeros);
  for (int g = 1; g <= G; ++g) {
    arma::uvec idx = arma::find(y == g);
    if (idx.n_elem == 0) continue;
    arma::mat xg = x.rows(idx);
    arma::rowvec mg = arma::mean(xg, 0);
    xg.each_row() -= mg;
    ss += arma::sum(arma::square(xg), 0).t();
  }
  return arma::sqrt(ss / (double) n);
}

// [[Rcpp::export]]
Rcpp::NumericVector plda_wcsd_cpp(const arma::mat& x, const arma::ivec& y, int G) {
  arma::vec v = wcsd_impl(x, y, G);
  return Rcpp::NumericVector(v.begin(), v.end());
}

// Element-wise soft-threshold: sign(u) * max(|u| - lam, 0).
static inline arma::vec soft_threshold(const arma::vec& u, double lam) {
  return arma::sign(u) % arma::clamp(arma::abs(u) - lam, 0.0, arma::datum::inf);
}

// [[Rcpp::export]]
Rcpp::NumericVector plda_softthresh_cpp(const arma::vec& u, double lam) {
  arma::vec v = soft_threshold(u, lam);
  return Rcpp::NumericVector(v.begin(), v.end());
}

// Condat (2013) direct 1-D total-variation denoising:
// minimize 0.5 * sum (b_j - u_j)^2 + lam * sum |b_{j+1} - b_j|.
// Reference: L. Condat, "A direct algorithm for 1-D total variation denoising,"
// IEEE Signal Processing Letters, 2013.
static arma::vec tv1d(const arma::vec& u, double lam) {
  const int N = (int) u.n_elem;
  arma::vec x(N);
  if (N == 0) return x;
  if (lam <= 0.0) { x = u; return x; } // lam=0: no fusion penalty, the prox is the identity.
  int k = 0, k0 = 0, kplus = 0, kminus = 0;
  double vmin = u[0] - lam, vmax = u[0] + lam;
  double umin = lam, umax = -lam;
  // Algorithm state invariants (Condat's notation):
  //   [k0, k]  - current unresolved segment; x[k0..k] not yet written.
  //   vmin/vmax - current lower/upper bound on the pending output level.
  //   umin = sum_{j=k0..k}(u[j] - vmin) + lam   (cumulative min-side slack)
  //   umax = sum_{j=k0..k}(u[j] - vmax) - lam   (cumulative max-side slack)
  //   kminus = last k at which vmin was adjusted upward (umin clamped to lam).
  //   kplus  = last k at which vmax was adjusted downward (umax clamped to -lam).
  // Two terminal checks: one at the top of the loop (reset-to-last-element) and
  // one at the bottom (end-of-segment after ++k).
  while (true) {
    if (k == N - 1) {
      x[k] = vmin + umin;
      break;
    }
    if (u[k + 1] + umin < vmin - lam) {
      for (int i = k0; i <= kminus; ++i) x[i] = vmin;
      k = k0 = kminus = kplus = kminus + 1;
      vmin = u[k]; vmax = u[k] + 2 * lam;
      umin = lam; umax = -lam;
    } else if (u[k + 1] + umax > vmax + lam) {
      for (int i = k0; i <= kplus; ++i) x[i] = vmax;
      k = k0 = kminus = kplus = kplus + 1;
      vmin = u[k] - 2 * lam; vmax = u[k];
      umin = lam; umax = -lam;
    } else {
      ++k;
      umin += u[k] - vmin;
      umax += u[k] - vmax;
      if (umin >= lam) { vmin += (umin - lam) / (k - k0 + 1); umin = lam; kminus = k; }
      if (umax <= -lam) { vmax += (umax + lam) / (k - k0 + 1); umax = -lam; kplus = k; }
    }
    if (k == N - 1) {
      if (umin < 0.0) {
        for (int i = k0; i <= kminus; ++i) x[i] = vmin;
        k = k0 = kminus = kminus + 1;
        vmin = u[k]; umin = lam; umax = u[k] + lam - vmax;
      } else if (umax > 0.0) {
        for (int i = k0; i <= kplus; ++i) x[i] = vmax;
        k = k0 = kplus = kplus + 1;
        vmax = u[k]; umax = -lam; umin = u[k] - lam - vmin;
      } else {
        for (int i = k0; i <= N - 1; ++i) x[i] = vmin + umin / (k - k0 + 1);
        break;
      }
    }
  }
  return x;
}

// [[Rcpp::export]]
Rcpp::NumericVector plda_tv1d_cpp(const arma::vec& u, double lam) {
  arma::vec v = tv1d(u, lam);
  return Rcpp::NumericVector(v.begin(), v.end());
}

// ---------------------------------------------------------------------------
// The part of a fit that does not depend on the penalty.
// ---------------------------------------------------------------------------

struct PldaPrep {
  int G = 0;
  arma::uword p = 0;
  std::vector<double> mu;    // p: mean of each predictor
  std::vector<double> sdw;   // p: within-class sd (see plda_prep_cols for constants)
  std::vector<double> M;     // G x p by rows: class means of the standardised data
  std::vector<double> B;     // G x p by rows: M with row g times sqrt(n_g / n)
  int present = 0;           // number of classes with at least one row
  double round2 = 0.0;       // squared size of the rounding error of B (plda_prepare)

  void init(int G_, arma::uword p_) {
    G = G_;
    p = p_;
    present = 0;
    round2 = 0.0;
    mu.assign(p, 0.0);
    sdw.assign(p, 1.0);
    M.assign((std::size_t)G * p, 0.0);
    B.assign((std::size_t)G * p, 0.0);
  }
};

// The rows a fit uses: their indices, the class (0 .. G - 1) of each, and the
// class sizes.
struct PldaRows {
  std::vector<arma::uword> idx;
  std::vector<int> cls;
  std::vector<double> cnt;   // G

  void add(arma::uword i, int g) {
    idx.push_back(i);
    cls.push_back(g);
    cnt[g] += 1.0;
  }
};

// Statistics of predictors j0 .. j1 - 1 over the rows of `R`, and (when xs_te
// is given) the standardised values of the rows `te` of those predictors.
static void plda_prep_cols(const arma::mat& x, const PldaRows& R,
                           arma::uword j0, arma::uword j1, PldaPrep& out,
                           const std::vector<arma::uword>* te, double* xs_te) {
  const int G = out.G;
  const arma::uword p = out.p;
  const arma::uword nr = R.idx.size();
  const arma::uword* idx = R.idx.data();
  const int* cls = R.cls.data();
  std::vector<double> sum(G), mean(G);
  for (arma::uword j = j0; j < j1; ++j) {
    const double* col = x.colptr(j);
    std::fill(sum.begin(), sum.end(), 0.0);
    for (arma::uword i = 0; i < nr; ++i) sum[cls[i]] += col[idx[i]];
    double tot = 0.0;
    for (int g = 0; g < G; ++g) {
      tot += sum[g];
      mean[g] = (R.cnt[g] > 0.0) ? sum[g] / R.cnt[g] : 0.0;
    }
    const double mu = tot / (double)nr;
    double ss = 0.0;
    for (arma::uword i = 0; i < nr; ++i) {
      const double dv = col[idx[i]] - mean[cls[i]];
      ss += dv * dv;
    }
    double sd = std::sqrt(ss / (double)nr);
    // A predictor that is constant within every class has no within-class sd.
    // A thirtieth of its overall sd stands in: in proportion to its units (with
    // a fixed 1 the fit and the penalty grid depended on them), and small, since
    // it separates classes without error. 1 if it is constant overall.
    double between = 0.0;
    for (int g = 0; g < G; ++g) between += R.cnt[g] * (mean[g] - mu) * (mean[g] - mu);
    const double sd_all = std::sqrt((ss + between) / (double)nr);
    const double rounding = 1e-15 * (double)nr * std::fabs(mu);
    if (!(sd > 1e-7 * sd_all + rounding)) sd = (sd_all > rounding) ? sd_all / 30.0 : 1.0;
    out.mu[j] = mu;
    out.sdw[j] = sd;
    for (int g = 0; g < G; ++g) {
      // An empty class has mean zero and weight zero.
      const double m = (R.cnt[g] > 0.0) ? (mean[g] - mu) / sd : 0.0;
      out.M[(std::size_t)g * p + j] = m;
      out.B[(std::size_t)g * p + j] = m * std::sqrt(R.cnt[g] / (double)nr);
    }
    if (te != nullptr) {
      const arma::uword nte = te->size();
      double* dst = xs_te + (std::size_t)j * nte;
      const arma::uword* ti = te->data();
      for (arma::uword i = 0; i < nte; ++i) dst[i] = (col[ti[i]] - mu) / sd;
    }
  }
}

struct PldaPrepWorker : public RcppParallel::Worker {
  const arma::mat& x;
  const PldaRows& R;
  PldaPrep& out;
  const std::vector<arma::uword>* te;
  double* xs_te;
  rr::FpEnv fp;   // the calling thread's floating-point settings

  PldaPrepWorker(const arma::mat& x_, const PldaRows& R_, PldaPrep& out_,
                 const std::vector<arma::uword>* te_, double* xs_te_)
    : x(x_), R(R_), out(out_), te(te_), xs_te(xs_te_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    plda_prep_cols(x, R, begin, end, out, te, xs_te);
  }
};

// Every predictor is computed on its own, so the threads do not change the
// result.
static void plda_prepare(const arma::mat& x, const PldaRows& R, int G,
                         PldaPrep& out, const std::vector<arma::uword>* te,
                         double* xs_te, int nthreads) {
  out.init(G, x.n_cols);
  PldaPrepWorker worker(x, R, out, te, xs_te);
  if (nthreads <= 1 || x.n_cols < 2) {
    worker(0, x.n_cols);
  } else {
    RcppParallel::parallelFor(0, x.n_cols, worker, /*grainSize=*/8, nthreads);
  }
  for (int g = 0; g < G; ++g)
    if (R.cnt[g] > 0.0) ++out.present;
  // Centring a predictor at its mean loses about 1e-15 * n * |mean| (the same
  // allowance as in plda_prep_cols), that is 1e-15 * n * |mean| / sd in an
  // entry of M. The sum of the squares over the predictors bounds what this
  // can add to an eigenvalue of B' B that is zero in exact arithmetic.
  const double nr = (double)R.idx.size();
  double r2 = 0.0;
  for (arma::uword j = 0; j < out.p; ++j) {
    const double e = 1e-15 * nr * std::fabs(out.mu[j]) / out.sdw[j];
    r2 += e * e;
  }
  out.round2 = r2;
}

// ---------------------------------------------------------------------------
// Small dense helpers.
// ---------------------------------------------------------------------------

// Makes the k columns (length m, stored one after the other in a) mutually
// orthogonal by plane rotations (one-sided Jacobi). On return column c is a
// left singular vector of the input times its singular value.
static void plda_orthogonalise(std::vector<double>& a, std::size_t m, int k) {
  for (int sweep = 0; sweep < 60; ++sweep) {
    bool rotated = false;
    for (int c1 = 0; c1 + 1 < k; ++c1) {
      for (int c2 = c1 + 1; c2 < k; ++c2) {
        double* u = a.data() + (std::size_t)c1 * m;
        double* v = a.data() + (std::size_t)c2 * m;
        double alpha = 0.0, beta = 0.0, gamma = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
          alpha += u[i] * u[i];
          beta += v[i] * v[i];
          gamma += u[i] * v[i];
        }
        if (alpha == 0.0 || beta == 0.0) continue;
        if (std::fabs(gamma) <= 1e-15 * std::sqrt(alpha * beta)) continue;
        rotated = true;
        const double zeta = (beta - alpha) / (2.0 * gamma);
        const double t = ((zeta >= 0.0) ? 1.0 : -1.0) /
                         (std::fabs(zeta) + std::sqrt(1.0 + zeta * zeta));
        const double cs = 1.0 / std::sqrt(1.0 + t * t);
        const double sn = cs * t;
        for (std::size_t i = 0; i < m; ++i) {
          const double ui = u[i], vi = v[i];
          u[i] = cs * ui - sn * vi;
          v[i] = sn * ui + cs * vi;
        }
      }
    }
    if (!rotated) break;
  }
}

// z = B beta (length G).
static inline void plda_Bx(const PldaPrep& S, const arma::vec& beta,
                           std::vector<double>& z) {
  const arma::uword p = S.p;
  const double* b = beta.memptr();
  for (int g = 0; g < S.G; ++g) {
    const double* row = S.B.data() + (std::size_t)g * p;
    double acc = 0.0;
    for (arma::uword j = 0; j < p; ++j) acc += row[j] * b[j];
    z[g] = acc;
  }
}

// One penalised discriminant vector by minorise-maximise, following the inner
// loop of penalizedLDA's PenalizedPCA. Pmat (G x G, by columns) projects out
// the directions already found (the identity for the first vector).
// penalty: 0 = L1 (soft threshold); 1 = fused (total variation, then soft
// threshold). `ok` is set to false, and the loop left, if the criterion ever
// decreases: a numerical breakdown, which the caller reports (never from
// inside a worker thread).
// d_out receives d, the largest eigenvalue of B' P B. When d is at most
// d_floor the vector is zero: the caller passes 0 for the first vector and,
// for a later one, the level below which d is rounding error (plda_solve).
static arma::vec plda_discriminant(const PldaPrep& S,
                                   const std::vector<double>& Pmat,
                                   double lambda, double lambda2, int penalty,
                                   int maxit, double tol, bool& ok,
                                   double d_floor, double& d_out) {
  const int G = S.G;
  const arma::uword p = S.p;
  // The starting direction and d: the leading left singular vector of
  // B' P (p x G) and its squared singular value.
  std::vector<double> a((std::size_t)G * p, 0.0);
  for (int c = 0; c < G; ++c) {
    double* col = a.data() + (std::size_t)c * p;
    for (int h = 0; h < G; ++h) {
      const double ph = Pmat[(std::size_t)c * G + h];
      if (ph == 0.0) continue;
      const double* row = S.B.data() + (std::size_t)h * p;
      for (arma::uword j = 0; j < p; ++j) col[j] += row[j] * ph;
    }
  }
  plda_orthogonalise(a, p, G);
  int lead = 0;
  double d = -1.0;
  for (int c = 0; c < G; ++c) {
    const double* col = a.data() + (std::size_t)c * p;
    double nn = 0.0;
    for (arma::uword j = 0; j < p; ++j) nn += col[j] * col[j];
    if (nn > d) {
      d = nn;
      lead = c;
    }
  }
  arma::vec beta(p, arma::fill::zeros);
  d_out = d;
  if (!(d > d_floor)) return beta;   // no between-class variation left
  {
    // Sign: the entry largest in size is positive (the first of them when
    // several are equal).
    const double* col = a.data() + (std::size_t)lead * p;
    const double len = std::sqrt(d);
    arma::uword big = 0;
    for (arma::uword j = 1; j < p; ++j)
      if (std::fabs(col[j]) > std::fabs(col[big])) big = j;
    const double sgn = (col[big] < 0.0) ? -1.0 : 1.0;
    for (arma::uword j = 0; j < p; ++j) beta[j] = sgn * col[j] / len;
  }

  std::vector<double> z(G), pz(G);
  // beta' B' P B beta - d * penalty(beta), with z = B beta.
  auto crit = [&]() {
    plda_Bx(S, beta, z);
    double quad = 0.0;
    for (int g = 0; g < G; ++g) {
      double acc = 0.0;
      for (int h = 0; h < G; ++h) acc += Pmat[(std::size_t)h * G + g] * z[h];
      pz[g] = acc;
      quad += z[g] * acc;
    }
    double pen = 0.0;
    for (arma::uword j = 0; j < p; ++j) pen += std::fabs(beta[j]);
    pen *= lambda;
    if (penalty != 0) {
      double tv = 0.0;
      for (arma::uword j = 1; j < p; ++j) tv += std::fabs(beta[j] - beta[j - 1]);
      pen += lambda2 * tv;
    }
    return quad - d * pen;
  };

  std::vector<double> crits;
  crits.push_back(crit());
  arma::vec tmp(p);
  for (int iter = 0; iter < maxit; ++iter) {
    // The relative-change test needs four values (as in penalizedLDA).
    const bool converged = (crits.size() >= 4) &&
      (std::fabs(crits.back() - crits[crits.size() - 2]) /
         std::max(0.001, crits.back()) <= tol);
    if (converged) break;
    bool zero = true;
    for (arma::uword j = 0; j < p && zero; ++j) zero = (beta[j] == 0.0);
    if (zero) break;
    // tmp = B' P B beta; pz = P B beta is left by the last call of crit().
    tmp.zeros();
    for (int g = 0; g < G; ++g) {
      const double c = pz[g];
      if (c == 0.0) continue;
      const double* row = S.B.data() + (std::size_t)g * p;
      double* t = tmp.memptr();
      for (arma::uword j = 0; j < p; ++j) t[j] += row[j] * c;
    }
    // penalizedLDA scales the thresholds by d / 2.
    arma::vec prox;
    if (penalty == 0) prox = soft_threshold(tmp, d * lambda / 2.0);
    else              prox = soft_threshold(tv1d(tmp, d * lambda2 / 2.0),
                                            d * lambda / 2.0);
    double nn = 0.0;
    for (arma::uword j = 0; j < p; ++j) nn += prox[j] * prox[j];
    nn = std::sqrt(nn);
    if (nn > 0.0) {
      for (arma::uword j = 0; j < p; ++j) beta[j] = prox[j] / nn;
    } else {
      beta = prox;
    }
    beta.replace(arma::datum::nan, 0.0);
    crits.push_back(crit());
    if (crits.back() < crits[crits.size() - 2] - 1e-6) {
      ok = false;
      return beta;
    }
  }
  return beta;
}

// A later vector is zero when its d is at most this times the d of the first
// vector (see plda_solve).
static const double PLDA_RANK_TOL = 1e-20;

// The K discriminant vectors (p x K) for one penalty value.
static arma::mat plda_solve(const PldaPrep& S, int K, double lambda,
                            double lambda2, int penalty, int maxit, double tol,
                            bool& ok) {
  const int G = S.G;
  const arma::uword p = S.p;
  arma::mat discrim(p, K, arma::fill::zeros);
  // For lambda >= 2 every vector is zero: the threshold d * lambda / 2 is at
  // least d, and no entry of B' P B beta (or of its fused version) exceeds d
  // for beta of unit length. Where an entry equals d (one predictor, or one
  // predictor alone separating the classes) the comparison would be decided
  // by rounding, so the case is settled here. (With maxit = 0 no pass is
  // made and the starting directions are returned, as before.)
  if (lambda >= 2.0 && maxit >= 1) return discrim;
  // B has rank at most min(p, number of classes present - 1): its rows,
  // weighted by sqrt(n_g / n), add up to zero. Each vector found takes one
  // dimension away, so vectors beyond the rank are zero. Below the rank, the
  // class means can still lie in fewer dimensions (a constant or repeated
  // predictor, classes with the same means); then d, zero in exact
  // arithmetic, comes out as rounding error: of the order (1e-16)^2 times the
  // d of the first vector, plus what the centring of the predictors loses
  // (S.round2). A d up to PLDA_RANK_TOL times the first d plus S.round2 is
  // treated as zero.
  int rank_max = std::max(S.present - 1, 0);
  if ((arma::uword)rank_max > p) rank_max = (int)p;
  double d_first = 0.0;
  std::vector<double> Pmat((std::size_t)G * G);
  std::vector<double> z(G);
  for (int k = 0; k < K; ++k) {
    if (k >= rank_max) break;
    std::fill(Pmat.begin(), Pmat.end(), 0.0);
    for (int g = 0; g < G; ++g) Pmat[(std::size_t)g * G + g] = 1.0;
    if (k > 0) {
      // Project out, in the space of the classes, the directions
      // B beta_1 .. B beta_k found so far.
      std::vector<double> proj((std::size_t)G * k);
      for (int c = 0; c < k; ++c) {
        plda_Bx(S, discrim.col(c), z);
        for (int g = 0; g < G; ++g) proj[(std::size_t)c * G + g] = z[g];
      }
      plda_orthogonalise(proj, G, k);
      for (int c = 0; c < k; ++c) {
        const double* u = proj.data() + (std::size_t)c * G;
        double nn = 0.0;
        for (int g = 0; g < G; ++g) nn += u[g] * u[g];
        if (!(std::sqrt(nn) > 1e-10)) continue;
        for (int h = 0; h < G; ++h)
          for (int g = 0; g < G; ++g)
            Pmat[(std::size_t)h * G + g] -= u[g] * u[h] / nn;
      }
    }
    double d = 0.0;
    discrim.col(k) = plda_discriminant(S, Pmat, lambda, lambda2, penalty,
                                       maxit, tol, ok,
                                       (k == 0) ? 0.0
                                                : PLDA_RANK_TOL * d_first + S.round2,
                                       d);
    if (k == 0) d_first = d;
  }
  return discrim;
}

// All rows of the data, with their classes (y is 1 .. G).
static PldaRows plda_all_rows(const arma::ivec& y, int G) {
  PldaRows R;
  R.cnt.assign(G, 0.0);
  R.idx.reserve(y.n_elem);
  R.cls.reserve(y.n_elem);
  for (arma::uword i = 0; i < y.n_elem; ++i) R.add(i, (int)y[i] - 1);
  return R;
}

static void plda_check_y(const arma::mat& x, const arma::ivec& y, int G) {
  if (y.n_elem != x.n_rows) Rcpp::stop("plda: length(y) must equal nrow(x).");
  for (arma::uword i = 0; i < y.n_elem; ++i)
    if (y[i] < 1 || y[i] > G) Rcpp::stop("plda: class codes must be 1 .. G.");
}

// Means, within-class standard deviations and standardised class means.
// [[Rcpp::export]]
List plda_prep_cpp(const arma::mat& x, const arma::ivec& y, int G,
                   int nthreads = 1) {
  plda_check_y(x, y, G);
  const PldaRows R = plda_all_rows(y, G);
  PldaPrep S;
  plda_prepare(x, R, G, S, nullptr, nullptr, nthreads);
  const arma::uword p = S.p;
  arma::mat cmeans(G, p);
  for (int g = 0; g < G; ++g)
    for (arma::uword j = 0; j < p; ++j) cmeans(g, j) = S.M[(std::size_t)g * p + j];
  return List::create(_["mu"] = arma::rowvec(S.mu), _["sdw"] = arma::vec(S.sdw),
                      _["cmeans"] = cmeans);
}

// [[Rcpp::export]]
List plda_fit_cpp(const arma::mat& x, const arma::ivec& y, int G, int K,
                  double lambda, double lambda2, int penalty,
                  int maxit, double tol, int nthreads = 1) {
  if (K > G - 1) Rcpp::stop("plda_fit_cpp: K must be <= G-1 (G = %d)", G);
  if (K < 1) Rcpp::stop("plda_fit_cpp: K must be >= 1");
  plda_check_y(x, y, G);
  const PldaRows R = plda_all_rows(y, G);
  PldaPrep S;
  plda_prepare(x, R, G, S, nullptr, nullptr, nthreads);
  bool ok = true;
  arma::mat discrim = plda_solve(S, K, lambda, lambda2, penalty, maxit, tol, ok);
  if (!ok)
    Rcpp::stop("plda: minorize-maximize criterion decreased — numerical breakdown.");
  const arma::uword p = S.p;
  arma::mat cmeans(G, p);
  for (int g = 0; g < G; ++g)
    for (arma::uword j = 0; j < p; ++j) cmeans(g, j) = S.M[(std::size_t)g * p + j];
  return List::create(_["discrim"] = discrim, _["mu"] = arma::rowvec(S.mu),
                      _["sdw"] = arma::vec(S.sdw), _["cmeans"] = cmeans);
}

// Project new data onto stored discriminant vectors after standardizing
// with the training mu/sdw. Returns an m x K score matrix.
// [[Rcpp::export]]
arma::mat plda_project_cpp(const arma::mat& xnew, const arma::rowvec& mu,
                           const arma::vec& sdw, const arma::mat& discrim) {
  if (xnew.n_rows == 0) return arma::mat(0, discrim.n_cols);
  arma::mat xs = xnew;
  xs.each_row() -= mu;
  xs.each_row() /= sdw.t();
  return xs * discrim;
}

// ---------------------------------------------------------------------------
// k-fold cross-validation over the penalty grid.
//
// The folds are assigned in R and passed in (1-based). For each fold the
// penalty-free part is computed once, on the threads, predictor by predictor;
// then the penalty values run side by side, each writing its own row of the
// fold's error counts. The counts are added over the folds in order, so the
// result is the same for every thread count.
//
// Classification follows predict.plda: for the first k discriminants,
// -0.5 * squared distance to the class mean + log prior, the lowest class
// index winning ties.
// ---------------------------------------------------------------------------

struct PldaLambdaWorker : public RcppParallel::Worker {
  const PldaPrep& S;
  const std::vector<double>& xs_te;   // nte x p by columns, standardised
  const std::vector<int>& y_te;       // classes 0 .. G - 1
  const std::vector<double>& logprior;
  int K;
  const arma::vec& lambda_grid;
  double lambda2;
  int penalty, maxit;
  double tol;
  arma::mat& err;                     // nlam x K: row li belongs to task li
  std::vector<unsigned char>& ok;     // nlam
  rr::FpEnv fp;   // the calling thread's floating-point settings

  PldaLambdaWorker(const PldaPrep& S_, const std::vector<double>& xs_te_,
                   const std::vector<int>& y_te_,
                   const std::vector<double>& logprior_, int K_,
                   const arma::vec& lg_, double lambda2_, int penalty_,
                   int maxit_, double tol_, arma::mat& err_,
                   std::vector<unsigned char>& ok_)
    : S(S_), xs_te(xs_te_), y_te(y_te_), logprior(logprior_), K(K_),
      lambda_grid(lg_), lambda2(lambda2_), penalty(penalty_), maxit(maxit_),
      tol(tol_), err(err_), ok(ok_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    const int G = S.G;
    const arma::uword p = S.p;
    const std::size_t nte = y_te.size();
    std::vector<double> sc(nte * K), csc((std::size_t)G * K);
    for (std::size_t li = begin; li < end; ++li) {
      bool good = true;
      const arma::mat discrim = plda_solve(S, K, lambda_grid[li], lambda2,
                                           penalty, maxit, tol, good);
      if (!good) ok[li] = 0;
      // Scores of the test rows and of the class means.
      std::fill(sc.begin(), sc.end(), 0.0);
      std::fill(csc.begin(), csc.end(), 0.0);
      for (int k = 0; k < K; ++k) {
        const double* b = discrim.colptr(k);
        double* sck = sc.data() + (std::size_t)k * nte;
        for (arma::uword j = 0; j < p; ++j) {
          const double bj = b[j];
          if (bj == 0.0) continue;
          const double* xc = xs_te.data() + (std::size_t)j * nte;
          for (std::size_t i = 0; i < nte; ++i) sck[i] += xc[i] * bj;
          for (int g = 0; g < G; ++g)
            csc[(std::size_t)k * G + g] += S.M[(std::size_t)g * p + j] * bj;
        }
      }
      for (int k = 1; k <= K; ++k) {
        double miscls = 0.0;
        for (std::size_t i = 0; i < nte; ++i) {
          double best = -arma::datum::inf;
          int bestg = 0;
          for (int g = 0; g < G; ++g) {
            double d2 = 0.0;
            for (int kk = 0; kk < k; ++kk) {
              const double diff = sc[(std::size_t)kk * nte + i] -
                                  csc[(std::size_t)kk * G + g];
              d2 += diff * diff;
            }
            const double score = -0.5 * d2 + logprior[g];
            if (score > best) { best = score; bestg = g; }
          }
          if (bestg != y_te[i]) miscls += 1.0;
        }
        err(li, k - 1) = miscls;
      }
    }
  }
};

// [[Rcpp::export]]
Rcpp::List plda_cv_inner_cpp(const arma::mat& x, const arma::ivec& y,
                             const arma::ivec& folds, int nfold,
                             int G, int K, const arma::vec& lambda_grid,
                             double lambda2, int penalty,
                             int maxit, double tol, int nthreads) {
  plda_check_y(x, y, G);
  if (folds.n_elem != x.n_rows)
    Rcpp::stop("plda: one fold label per row is needed.");
  const arma::uword nlam = lambda_grid.n_elem;
  const arma::uword n = x.n_rows, p = x.n_cols;
  const int n_workers = std::max(1, nthreads);

  arma::mat err(nlam, K, arma::fill::zeros);
  bool all_ok = true;
  for (int f = 1; f <= nfold; ++f) {
    PldaRows R;
    R.cnt.assign(G, 0.0);
    std::vector<arma::uword> te;
    std::vector<int> y_te;
    for (arma::uword i = 0; i < n; ++i) {
      if (folds[i] == f) {
        te.push_back(i);
        y_te.push_back((int)y[i] - 1);
      } else {
        R.add(i, (int)y[i] - 1);
      }
    }
    if (R.idx.empty()) continue;
    // Log priors of the classes in the training part of the fold.
    std::vector<double> logprior(G);
    for (int g = 0; g < G; ++g)
      logprior[g] = std::log(R.cnt[g] / (double)R.idx.size());

    PldaPrep S;
    std::vector<double> xs_te((std::size_t)te.size() * p);
    plda_prepare(x, R, G, S, &te, xs_te.data(), n_workers);

    arma::mat err_f(nlam, K, arma::fill::zeros);
    std::vector<unsigned char> ok_f(nlam, 1);
    PldaLambdaWorker worker(S, xs_te, y_te, logprior, K, lambda_grid, lambda2,
                            penalty, maxit, tol, err_f, ok_f);
    if (n_workers == 1 || nlam < 2) {
      worker(0, nlam);
    } else {
      RcppParallel::parallelFor(0, nlam, worker, /*grainSize=*/1, n_workers);
    }
    err += err_f;
    for (arma::uword li = 0; li < nlam; ++li)
      if (!ok_f[li]) all_ok = false;
    Rcpp::checkUserInterrupt();
  }

  return Rcpp::List::create(
    Rcpp::Named("err")           = Rcpp::NumericMatrix(Rcpp::wrap(err)),
    Rcpp::Named("ok")            = all_ok,
    Rcpp::Named("nthreads_used") = n_workers
  );
}
