// roadrunner -- src/krls.cpp
//
// Kernel Regularized Least Squares (Hainmueller & Hazlett 2014) engine.
// Mirrors the algorithm of KRLS::krls (KRLS 1.1.0) so fits agree to
// numerical precision when sigma + lambda are matched.
//
// Exports:
//   krls_kernel_cpp        -- TBB-parallel Gaussian kernel build (n x n).
//   krls_kernel_pred_cpp   -- TBB-parallel test-vs-train kernel (m x n).
//   krls_eig_cpp           -- LAPACK-backed symmetric eigendecomposition,
//                             returned in DESCENDING order to match
//                             base::eigen() conventions used by KRLS.
//   krls_solve_cpp         -- closed-form coefs / LOOe / diag(G^-1)
//                             from precomputed (V, Vsq, V'y, d).
//   krls_loo_loss_cpp      -- LOOe only (fast inner objective for the
//                             golden-section lambda search).
//   krls_deriv_cpp         -- vectorised pointwise marginal effects.
//   krls_avg_deriv_var_cpp -- variance of average marginal effects,
//                             avoiding the explicit n x n L matrix.
//
// Conventions:
//   - X is assumed already standardised (column-centred, unit sd) before
//     calling these functions.
//   - sigma is the bandwidth parameter such that K_ij =
//     exp(-||x_i - x_j||^2 / sigma).  Default sigma = ncol(X) (KRLS).
//   - All routines are single-precision-free; the linear algebra is
//     dispatched through Armadillo (LAPACK/BLAS) for the cubic-cost
//     pieces (eigendecomposition, V'y, V * alpha).

// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
// [[Rcpp::plugins(cpp17)]]

#define ARMA_NO_DEBUG

#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "rr_fpenv.h"
#include "rr_dense.h"
#include "rr_lapack.h"

// RAII guard: pin BLAS (MKL/OpenBLAS via the OpenMP runtime) to a single
// thread for the lifetime of the scope, restoring the prior count on exit.
// Prevents nested-threading OVERSUBSCRIPTION when a TBB parallelFor runs
// many workers that each call multithreaded BLAS (TBB_workers x BLAS_threads
// >> cores). Portable: a no-op when compiled without OpenMP. The Nystrom
// autotune inner does small svd/gemm/eig per sigma where single-threaded
// BLAS is faster anyway, so per-sigma cost drops AND the TBB fan-out across
// sigmas is no longer throttled.
struct BlasThreadGuard {
#ifdef _OPENMP
  int prev_;
  bool active_;
  explicit BlasThreadGuard(bool enable) : prev_(1), active_(false) {
    if (enable) { prev_ = omp_get_max_threads(); omp_set_num_threads(1); active_ = true; }
  }
  ~BlasThreadGuard() { if (active_) omp_set_num_threads(prev_); }
#else
  explicit BlasThreadGuard(bool) {}
#endif
};

using namespace Rcpp;
using namespace RcppParallel;

// -------------------------------------------------------------------
// Kernel-type code (Phase Q2, v0.0.0.9049):
//   0 = Gaussian (default; back-compat path).
//   1 = Linear: K_ij = x_i' x_j.
//   2..5 = Polynomial degree 1..4: K_ij = (x_i' x_j + c)^d.
//
// The Gaussian path is preserved byte-for-byte (the existing
// constant-sigma fast loop and the ARD per-feature-divide loop both
// execute when kernel_type == 0).
// -------------------------------------------------------------------

// Compute (x_i . x_j) for the linear/poly kernels.
static inline double krls_dot_ij(const RMatrix<double>& X,
                                 std::size_t i, std::size_t j,
                                 std::size_t p) {
  double s = 0.0;
  for (std::size_t k = 0; k < p; ++k) {
    s += X(i, k) * X(j, k);
  }
  return s;
}
static inline double krls_dot_ij_xy(const RMatrix<double>& Xa,
                                    const RMatrix<double>& Xb,
                                    std::size_t i, std::size_t j,
                                    std::size_t p) {
  double s = 0.0;
  for (std::size_t k = 0; k < p; ++k) {
    s += Xa(i, k) * Xb(j, k);
  }
  return s;
}

// -------------------------------------------------------------------
// Gaussian-kernel build (train-train, n x n symmetric).
//
// Phase 2a (v0.0.0.9045): accepts a length-p `sigma_vec` of per-feature
// lengthscales. K_ij = exp(-sum_k (x_ik - x_jk)^2 / sigma_k).
//
// FP-determinism back-compat: when `sigma_vec` is bit-exact constant
// (every element == sigma_vec[0]), the worker dispatches to the
// EXACT v0.0.0.9044 inner loop (accumulate sum of squared d, then
// exp(-s * inv_sigma)) so the scalar-sigma path is byte-identical to
// pre-9045 fits. Non-constant sigma_vec uses per-element divides.
//
// Phase Q2 (v0.0.0.9049): polymorphic dispatch on kernel_type. When
// kernel_type == 0 (Gaussian) the existing fast loops are unchanged.
// kernel_type 1 = Linear; 2..5 = Poly1..4 with constant `kernel_c`.
// -------------------------------------------------------------------
struct KrlsKernelWorker : public Worker {
  const RMatrix<double> X;
  RMatrix<double> K;
  const std::vector<double> inv_sig;   // 1 / sigma_vec[k]
  const bool sigma_constant;
  const double inv_sigma_scalar;       // valid only when sigma_constant
  const int kernel_type;
  const double kernel_c;

  KrlsKernelWorker(const NumericMatrix& X_, NumericMatrix& K_,
                   const std::vector<double>& inv_sig_,
                   bool sigma_constant_, double inv_sigma_scalar_,
                   int kernel_type_, double kernel_c_)
    : X(X_), K(K_), inv_sig(inv_sig_),
      sigma_constant(sigma_constant_),
      inv_sigma_scalar(inv_sigma_scalar_),
      kernel_type(kernel_type_), kernel_c(kernel_c_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t n = X.nrow();
    const std::size_t p = X.ncol();
    if (kernel_type == 0) {
      if (sigma_constant) {
        // EXACT v0.0.0.9044 hot loop -- preserves FP byte-identity.
        const double inv_sigma = inv_sigma_scalar;
        for (std::size_t i = begin; i < end; ++i) {
          K(i, i) = 1.0;
          for (std::size_t j = i + 1; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < p; ++k) {
              const double d = X(i, k) - X(j, k);
              s += d * d;
            }
            const double v = std::exp(-s * inv_sigma);
            K(i, j) = v;
            K(j, i) = v;
          }
        }
      } else {
        // ARD path -- per-feature divide.
        for (std::size_t i = begin; i < end; ++i) {
          K(i, i) = 1.0;
          for (std::size_t j = i + 1; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < p; ++k) {
              const double d = X(i, k) - X(j, k);
              s += d * d * inv_sig[k];
            }
            const double v = std::exp(-s);
            K(i, j) = v;
            K(j, i) = v;
          }
        }
      }
    } else if (kernel_type == 1) {
      // Linear: K_ij = x_i . x_j (symmetric).
      for (std::size_t i = begin; i < end; ++i) {
        // diag: K_ii = x_i . x_i
        double si = 0.0;
        for (std::size_t k = 0; k < p; ++k) si += X(i, k) * X(i, k);
        K(i, i) = si;
        for (std::size_t j = i + 1; j < n; ++j) {
          const double v = krls_dot_ij(X, i, j, p);
          K(i, j) = v;
          K(j, i) = v;
        }
      }
    } else {
      // Polynomial 1..4: K_ij = (x_i . x_j + c)^d  with d = kernel_type - 1.
      const int deg = kernel_type - 1;
      for (std::size_t i = begin; i < end; ++i) {
        double si = 0.0;
        for (std::size_t k = 0; k < p; ++k) si += X(i, k) * X(i, k);
        double base_ii = si + kernel_c;
        double v_ii = 1.0;
        for (int e = 0; e < deg; ++e) v_ii *= base_ii;
        K(i, i) = v_ii;
        for (std::size_t j = i + 1; j < n; ++j) {
          const double base = krls_dot_ij(X, i, j, p) + kernel_c;
          double v = 1.0;
          for (int e = 0; e < deg; ++e) v *= base;
          K(i, j) = v;
          K(j, i) = v;
        }
      }
    }
  }
};

// [[Rcpp::export]]
NumericMatrix krls_kernel_cpp(const NumericMatrix& X,
                              const NumericVector& sigma_vec,
                              int kernel_type = 0,
                              double kernel_c = 1.0) {
  const int n = X.nrow();
  const int p = X.ncol();
  if (kernel_type == 0 && sigma_vec.size() != p) {
    Rcpp::stop("krls_kernel_cpp: length(sigma_vec) (%d) must equal ncol(X) (%d)",
               sigma_vec.size(), p);
  }
  if (kernel_type < 0 || kernel_type > 5) {
    Rcpp::stop("krls_kernel_cpp: kernel_type must be in 0..5 (got %d)",
               kernel_type);
  }
  // Detect bit-exact constant sigma_vec (broadcast from scalar).
  // Only meaningful for Gaussian; harmless to compute for others.
  bool sigma_constant = true;
  double s0 = (sigma_vec.size() > 0) ? sigma_vec[0] : 1.0;
  for (int k = 1; k < sigma_vec.size(); ++k) {
    if (sigma_vec[k] != s0) { sigma_constant = false; break; }
  }
  std::vector<double> inv_sig(sigma_vec.size());
  for (int k = 0; k < sigma_vec.size(); ++k)
    inv_sig[k] = 1.0 / sigma_vec[k];
  const double inv_sigma_scalar = (sigma_vec.size() > 0) ? (1.0 / s0) : 0.0;

  NumericMatrix K(n, n);
  KrlsKernelWorker w(X, K, inv_sig, sigma_constant, inv_sigma_scalar,
                     kernel_type, kernel_c);
  parallelFor(0, n, w);
  return K;
}

// -------------------------------------------------------------------
// Test-vs-train Gaussian kernel (m_new x n_train).
//
// Same FP-determinism back-compat strategy as the train-train worker:
// constant-vector fast path mirrors v0.0.0.9044 byte-for-byte.
// -------------------------------------------------------------------
struct KrlsKernelPredWorker : public Worker {
  const RMatrix<double> Xnew;
  const RMatrix<double> Xtr;
  RMatrix<double> K;
  const std::vector<double> inv_sig;
  const bool sigma_constant;
  const double inv_sigma_scalar;
  const int kernel_type;
  const double kernel_c;

  KrlsKernelPredWorker(const NumericMatrix& Xnew_, const NumericMatrix& Xtr_,
                       NumericMatrix& K_,
                       const std::vector<double>& inv_sig_,
                       bool sigma_constant_, double inv_sigma_scalar_,
                       int kernel_type_, double kernel_c_)
    : Xnew(Xnew_), Xtr(Xtr_), K(K_), inv_sig(inv_sig_),
      sigma_constant(sigma_constant_),
      inv_sigma_scalar(inv_sigma_scalar_),
      kernel_type(kernel_type_), kernel_c(kernel_c_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t n = Xtr.nrow();
    const std::size_t p = Xtr.ncol();
    if (kernel_type == 0) {
      if (sigma_constant) {
        const double inv_sigma = inv_sigma_scalar;
        for (std::size_t i = begin; i < end; ++i) {
          for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < p; ++k) {
              const double d = Xnew(i, k) - Xtr(j, k);
              s += d * d;
            }
            K(i, j) = std::exp(-s * inv_sigma);
          }
        }
      } else {
        for (std::size_t i = begin; i < end; ++i) {
          for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < p; ++k) {
              const double d = Xnew(i, k) - Xtr(j, k);
              s += d * d * inv_sig[k];
            }
            K(i, j) = std::exp(-s);
          }
        }
      }
    } else if (kernel_type == 1) {
      for (std::size_t i = begin; i < end; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
          K(i, j) = krls_dot_ij_xy(Xnew, Xtr, i, j, p);
        }
      }
    } else {
      const int deg = kernel_type - 1;
      for (std::size_t i = begin; i < end; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
          const double base = krls_dot_ij_xy(Xnew, Xtr, i, j, p) + kernel_c;
          double v = 1.0;
          for (int e = 0; e < deg; ++e) v *= base;
          K(i, j) = v;
        }
      }
    }
  }
};

// [[Rcpp::export]]
NumericMatrix krls_kernel_pred_cpp(const NumericMatrix& Xnew,
                                   const NumericMatrix& Xtrain,
                                   const NumericVector& sigma_vec,
                                   int kernel_type = 0,
                                   double kernel_c = 1.0) {
  const int m = Xnew.nrow();
  const int n = Xtrain.nrow();
  const int p = Xtrain.ncol();
  if (kernel_type == 0 && sigma_vec.size() != p) {
    Rcpp::stop("krls_kernel_pred_cpp: length(sigma_vec) (%d) must equal ncol(Xtrain) (%d)",
               sigma_vec.size(), p);
  }
  if (kernel_type < 0 || kernel_type > 5) {
    Rcpp::stop("krls_kernel_pred_cpp: kernel_type must be in 0..5 (got %d)",
               kernel_type);
  }
  bool sigma_constant = true;
  double s0 = (sigma_vec.size() > 0) ? sigma_vec[0] : 1.0;
  for (int k = 1; k < sigma_vec.size(); ++k) {
    if (sigma_vec[k] != s0) { sigma_constant = false; break; }
  }
  std::vector<double> inv_sig(sigma_vec.size());
  for (int k = 0; k < sigma_vec.size(); ++k)
    inv_sig[k] = 1.0 / sigma_vec[k];
  const double inv_sigma_scalar = (sigma_vec.size() > 0) ? (1.0 / s0) : 0.0;

  NumericMatrix K(m, n);
  KrlsKernelPredWorker w(Xnew, Xtrain, K, inv_sig, sigma_constant,
                         inv_sigma_scalar, kernel_type, kernel_c);
  parallelFor(0, m, w);
  return K;
}

// -------------------------------------------------------------------
// Symmetric eigendecomposition, descending order (matches base::eigen).
// -------------------------------------------------------------------
//
// The reduction to tridiagonal form and the tridiagonal problem are LAPACK's
// (divide and conquer); the back-transformation of the eigenvectors, most of
// the time of LAPACK's own driver, runs on threads (rr::sym_eig). nthreads
// <= 0 uses the thread count RcppParallel is set to.
// [[Rcpp::export]]
List krls_eig_cpp(const arma::mat& K, int nthreads = 0) {
  const int n = (int)K.n_rows;
  if (K.n_cols != K.n_rows) Rcpp::stop("krls_eig_cpp: K must be square");
  // Descending order, to match KRLS (base::eigen returns descending
  // eigenvalues). The results are written straight into R's memory.
  Rcpp::NumericMatrix vals_r(n, 1), vecs_r(n, n);
  bool ok = false;
  {
    arma::mat A = K;  // overwritten by the reduction
    ok = rr::sym_eig(A.memptr(), n, REAL(vals_r), REAL(vecs_r), true,
                     nthreads <= 0 ? -1 : nthreads);
  }
  if (!ok) {  // LAPACK's driver, on its own
    arma::vec vals;
    arma::mat vecs;
    if (!arma::eig_sym(vals, vecs, K, "dc"))
      Rcpp::stop("krls_eig_cpp: eig_sym failed to converge");
    vals = arma::flipud(vals);
    vecs = arma::fliplr(vecs);
    return List::create(_["values"]  = vals,
                        _["vectors"] = vecs);
  }
  return List::create(_["values"]  = vals_r,
                      _["vectors"] = vecs_r);
}

// The eigenvalues alone, in descending order: for a caller that needs the
// spectrum but not the eigenvectors (the bracket of the logistic penalty
// search needs only the largest).
// [[Rcpp::export]]
Rcpp::NumericVector krls_eigvals_cpp(const arma::mat& K, int nthreads = 0) {
  const int n = (int)K.n_rows;
  if (K.n_cols != K.n_rows) Rcpp::stop("krls_eigvals_cpp: K must be square");
  Rcpp::NumericVector vals(n);
  arma::mat A = K;  // overwritten by the reduction
  if (!rr::sym_eigvals(A.memptr(), n, REAL(vals), nthreads <= 0 ? -1 : nthreads)) {
    arma::vec v;
    if (!arma::eig_sym(v, K)) Rcpp::stop("krls_eigvals_cpp: eig_sym failed to converge");
    std::copy(v.begin(), v.end(), vals.begin());
  }
  std::reverse(vals.begin(), vals.end());
  return vals;
}

// V diag(w) V' on threads, for the two n x n variance matrices of a fit.
// [[Rcpp::export]]
arma::mat krls_vdvt_cpp(const arma::mat& V, const arma::vec& w, int nthreads = 0) {
  if (w.n_elem != V.n_cols) Rcpp::stop("krls_vdvt_cpp: w must have one entry per column of V");
  const int n = (int)V.n_rows;
  arma::mat C(n, n);
  rr::vdvt(V.memptr(), n, (int)V.n_cols, w.memptr(), C.memptr(),
           nthreads <= 0 ? -1 : nthreads);
  return C;
}

// -------------------------------------------------------------------
// Closed-form ridge solve given a precomputed eigendecomposition.
//
// Inputs (all already in standardised space):
//   d    : eigenvalues, length n.
//   V    : eigenvectors, n x n  (col i = eigenvector for d_i).
//   Vsq  : V .* V (n x n) -- precompute once outside the lambda loop.
//   Vty  : V' y, length n.
//   y2   : ||y||^2 (only used when caller wants it; unused here).
//   lambda : ridge penalty.
//
// Returns coeffs c = G^{-1} y where G = K + lambda I, the diagonal of
// G^{-1}, and the KRLS LOO error sum.
//
//   c     = V diag(1/(d+lambda)) V' y
//   diagG = sum_k V_{ik}^2 / (d_k + lambda)
//   Le    = sum_i (c_i / diagG_i)^2
// -------------------------------------------------------------------
// [[Rcpp::export]]
List krls_solve_cpp(const arma::vec& d, const arma::mat& V,
                    const arma::mat& Vsq, const arma::vec& Vty,
                    double lambda) {
  arma::vec inv = 1.0 / (d + lambda);
  arma::vec a   = Vty % inv;
  arma::vec c(V.n_rows), g(V.n_rows);
  // V a and (V o V) inv in one threaded pass over V (Vsq is not read)
  rr::matvec_sq(V.memptr(), (int)V.n_rows, (int)V.n_cols, a.memptr(),
                inv.memptr(), c.memptr(), g.memptr(), -1);
  arma::vec r   = c / g;
  return List::create(_["coeffs"]   = c,
                      _["Le"]       = arma::dot(r, r),
                      _["diagGinv"] = g);
}

// LOO loss only (avoids list allocation on the hot path).
// [[Rcpp::export]]
double krls_loo_loss_cpp(const arma::vec& d, const arma::mat& V,
                         const arma::mat& Vsq, const arma::vec& Vty,
                         double lambda) {
  arma::vec inv = 1.0 / (d + lambda);
  arma::vec a   = Vty % inv;
  arma::vec c(V.n_rows), g(V.n_rows);
  rr::matvec_sq(V.memptr(), (int)V.n_rows, (int)V.n_cols, a.memptr(),
                inv.memptr(), c.memptr(), g.memptr(), -1);
  arma::vec r   = c / g;
  return arma::dot(r, r);
}

// GCV loss (Craven & Wahba 1979) on the SAME eigenbasis used by LOO.
//
//   trH(lam)   = sum d / (d + lam)
//   num_kept   = sum( (lam / (d + lam))^2 * Vty^2 )
//   resid_drop = yty - sum(Vty^2)
//   GCV        = (num_kept + resid_drop) / n /
//                pow( max(1.0 - trH/n, DEN_FLOOR), 2 )
//
// DEN_FLOOR clamps the denominator away from 0 in the interpolation
// limit (lam -> 0). Picked as 1e-8.
// [[Rcpp::export]]
double krls_gcv_loss_cpp(const arma::vec& d, const arma::vec& Vty,
                         double yty, int n_y, double lambda) {
  const arma::vec invshrink = lambda / (d + lambda);
  const double trH   = arma::sum(d / (d + lambda));
  const double num_k = arma::dot(arma::square(invshrink), arma::square(Vty));
  const double resid_drop = std::max(0.0, yty - arma::dot(Vty, Vty));
  const double n     = static_cast<double>(n_y);
  const double denom = std::max(1.0 - trH / n, 1.0e-8);
  return (num_k + resid_drop) / n / (denom * denom);
}

// -------------------------------------------------------------------
// Pointwise marginal effects.
//
//   derivmat[i, k] = (-2 / sigma_k) * sum_j (X_ik - X_jk) * K_ij * c_j
//                  = (-2 / sigma_k) * ( X_ik * (K c)_i - (K diag(c) X)_ik )
//
// Phase 2a (v0.0.0.9045): per-feature scale via `sigma_vec`. When
// `sigma_vec` is bit-exact constant (broadcast from scalar), the
// previous scalar BLAS-1 multiply `(-2.0 / sigma) * (...)` is used so
// the scalar path is byte-identical to v0.0.0.9044.
//
// All operations are matrix-multiplies dispatched to BLAS; no explicit
// per-variable n x n L matrix is constructed.
// -------------------------------------------------------------------
// [[Rcpp::export]]
arma::mat krls_deriv_cpp(const arma::mat& X, const arma::mat& K,
                         const arma::vec& c, const arma::vec& sigma_vec,
                         int kernel_type = 0, double kernel_c = 1.0) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (kernel_type == 0) {
    if (sigma_vec.n_elem != p) {
      Rcpp::stop("krls_deriv_cpp: length(sigma_vec) must equal ncol(X)");
    }
    const arma::vec s1 = K * c;                  // n x 1, equals yhat_std.
    arma::mat Xc       = X;                      // n x p, will be scaled.
    Xc.each_col() %= c;                          // row j scaled by c_j.
    const arma::mat s2 = K * Xc;                 // n x p.
    arma::mat Xs1      = X;
    Xs1.each_col() %= s1;                        // row i scaled by s1_i.
    arma::mat D = Xs1 - s2;
    // Constant-vector fast path: preserves FP byte-identity vs v9044.
    bool sigma_constant = true;
    const double s0 = sigma_vec(0);
    for (arma::uword k = 1; k < p; ++k) {
      if (sigma_vec(k) != s0) { sigma_constant = false; break; }
    }
    if (sigma_constant) {
      return (-2.0 / s0) * D;
    }
    arma::rowvec scl = (-2.0 / sigma_vec).t();
    D.each_row() %= scl;
    return D;
  }
  if (kernel_type == 1) {
    // Linear: D[i, k] = sum_j x_{j,k} c_j = (X' c)_k. Constant per col.
    arma::rowvec colvec = (X.t() * c).t();        // 1 x p
    arma::mat D(n, p);
    for (arma::uword k = 0; k < p; ++k) D.col(k).fill(colvec(k));
    return D;
  }
  // Polynomial degree d = kernel_type - 1.
  // K_ij = (g_ij + c)^d  =>  H_ij = (g_ij + c)^(d-1)  with g_ij = x_i . x_j
  // dK_ij/dx_ik = d * H_ij * x_{j,k}
  // D[i, k] = sum_j d * H_ij * x_{j,k} * c_j = d * (H @ diag(c) @ X)[i, k].
  const int deg = kernel_type - 1;
  if (deg <= 0) {
    Rcpp::stop("krls_deriv_cpp: polynomial degree must be >= 1");
  }
  // Build H = (G + c)^(d-1) where G = X X'.
  arma::mat H;
  if (deg == 1) {
    // (d-1) = 0  =>  H is all ones; D[i, k] = sum_j x_{j,k} c_j (== linear case).
    arma::rowvec colvec = (X.t() * c).t();
    arma::mat D(n, p);
    for (arma::uword k = 0; k < p; ++k) D.col(k).fill(colvec(k));
    return D;
  }
  arma::mat G = X * X.t();
  arma::mat base = G + kernel_c;
  H = base;
  for (int e = 1; e < deg - 1; ++e) {
    H = H % base;   // elementwise power
  }
  // Two dgemm-style products: Xc (row j scaled by c_j), then H @ Xc.
  arma::mat Xc = X;
  Xc.each_col() %= c;
  arma::mat D = H * Xc;
  return static_cast<double>(deg) * D;
}

// -------------------------------------------------------------------
// Variance of the AVERAGE marginal effect, per variable.
//
// KRLS computes
//   var_avg_k = (1 / n^2) * (4 / sigma^2) * sum( t(L_k) %*% V_c %*% L_k )
// with L_k = distk_k * K  (n x n) and V_c the coefficient covariance
//   V_c = sigma2 * V diag((d + lambda)^-2) V'.
//
// Because sum(t(A) M A) = 1' t(A) M A 1 = (A 1)' M (A 1), only the row
// sum u_k = L_k * 1 is needed.  In closed form
//   u_{ik} = X_ik * (K * 1)_i - (K * X)_{ik}.
// Then
//   var_avg_k = (4 / sigma^2 / n^2) * u_k' V_c u_k
//             = (4 / sigma^2 / n^2) * sum_i w_i * (V' u_k)_{i}^2,
// where w = sigma2 * (d + lambda)^-2.
// -------------------------------------------------------------------
// [[Rcpp::export]]
arma::vec krls_avg_deriv_var_cpp(const arma::mat& X, const arma::mat& K,
                                 const arma::mat& V, const arma::vec& d,
                                 const arma::vec& sigma_vec, double lambda,
                                 double sigma2,
                                 int kernel_type = 0,
                                 double kernel_c = 1.0) {
  const arma::uword n = X.n_rows;
  const arma::uword p = X.n_cols;
  if (kernel_type != 0) {
    // Phase Q2: derivation of avg-deriv variance under non-Gaussian
    // kernels is deferred to Q6. Return all-NA so the R-side caller can
    // emit a one-shot warning + leave var.avgderivatives = NA.
    arma::vec out(p);
    out.fill(NA_REAL);
    return out;
  }
  if (sigma_vec.n_elem != p) {
    Rcpp::stop("krls_avg_deriv_var_cpp: length(sigma_vec) must equal ncol(X)");
  }
  const arma::vec Krow = K * arma::ones<arma::vec>(n);   // n x 1.
  const arma::mat KX   = K * X;                          // n x p.
  arma::mat U          = X;                              // n x p (column scratch).
  U.each_col() %= Krow;                                  // X_ik * Krow_i.
  U -= KX;                                               // u_{ik}.
  const arma::mat VtU  = V.t() * U;                      // n x p.
  const arma::vec w    = sigma2 / arma::square(d + lambda); // n x 1.
  arma::mat VtU2       = VtU % VtU;                      // n x p.
  // sum_i w_i * VtU2_{ik} for each column k = (VtU2' * w)_k.
  arma::vec out = VtU2.t() * w;                          // p x 1.
  // Constant-vector fast path: preserves FP byte-identity vs v9044.
  bool sigma_constant = true;
  const double s0 = sigma_vec(0);
  for (arma::uword k = 1; k < p; ++k) {
    if (sigma_vec(k) != s0) { sigma_constant = false; break; }
  }
  if (sigma_constant) {
    const double scale = 4.0 / (s0 * s0) /
                         static_cast<double>(n * n);
    return scale * out;
  }
  arma::vec scale_k = 4.0 / arma::square(sigma_vec) /
                      static_cast<double>(n) /
                      static_cast<double>(n);
  return scale_k % out;
}

// -------------------------------------------------------------------
// Convenience: V .* V (used to compute diag(G^{-1}) at each lambda).
// Exposed so R-side can precompute once outside the lambda search loop.
// -------------------------------------------------------------------
// [[Rcpp::export]]
arma::mat krls_vsq_cpp(const arma::mat& V) {
  return V % V;
}

// -------------------------------------------------------------------
// Phase Q2 (v0.0.0.9049): GP posterior variance for KRLS predictions.
//
// For a fit (V, d, lambda) on training kernel K, the posterior variance
// at a new point x* is
//   var(f(x*)) = K(x*, x*) - K*' (K + lambda I)^{-1} K*
// where K* = K(X_tr, x*).  In the eigen-basis of K:
//   (K + lambda I)^{-1} = V diag(1/(d + lambda)) V'.
// Returns a length-n_new vector of variances on the *standardised* y
// scale.  Floors at 0 to absorb FP cancellation.
//
// kernel_type / kernel_c determine the kernel.  For Gaussian (0) the
// diagonal K(x*, x*) = 1; for linear, K(x*, x*) = ||x*||^2; for poly,
// K(x*, x*) = (||x*||^2 + c)^d.
// -------------------------------------------------------------------
// [[Rcpp::export]]
arma::vec krls_posterior_var_cpp(const arma::mat& Xnew,
                                 const arma::mat& Xtr,
                                 const arma::mat& V,
                                 const arma::vec& d,
                                 double lambda,
                                 int kernel_type,
                                 const arma::vec& sigma_vec,
                                 double kernel_c) {
  if (kernel_type < 0 || kernel_type > 5) {
    Rcpp::stop("krls_posterior_var_cpp: kernel_type must be 0..5");
  }
  const arma::uword m = Xnew.n_rows;
  const arma::uword n = Xtr.n_rows;
  if (V.n_rows != n) {
    Rcpp::stop("krls_posterior_var_cpp: V must have nrow(Xtr) rows");
  }
  // Build K* = K(Xnew, Xtr) (m x n).
  arma::mat Kstar(m, n);
  if (kernel_type == 0) {
    // Gaussian: K_ij = exp(- sum_k (xnew_ik - xtr_jk)^2 / sigma_k).
    bool sigma_constant = true;
    const double s0 = sigma_vec(0);
    for (arma::uword k = 1; k < sigma_vec.n_elem; ++k) {
      if (sigma_vec(k) != s0) { sigma_constant = false; break; }
    }
    if (sigma_constant) {
      const double inv_sigma = 1.0 / s0;
      for (arma::uword i = 0; i < m; ++i) {
        for (arma::uword j = 0; j < n; ++j) {
          double s = 0.0;
          for (arma::uword k = 0; k < Xnew.n_cols; ++k) {
            const double dxn = Xnew(i, k) - Xtr(j, k);
            s += dxn * dxn;
          }
          Kstar(i, j) = std::exp(-s * inv_sigma);
        }
      }
    } else {
      for (arma::uword i = 0; i < m; ++i) {
        for (arma::uword j = 0; j < n; ++j) {
          double s = 0.0;
          for (arma::uword k = 0; k < Xnew.n_cols; ++k) {
            const double dxn = Xnew(i, k) - Xtr(j, k);
            s += dxn * dxn / sigma_vec(k);
          }
          Kstar(i, j) = std::exp(-s);
        }
      }
    }
  } else if (kernel_type == 1) {
    Kstar = Xnew * Xtr.t();
  } else {
    const int deg = kernel_type - 1;
    arma::mat base = Xnew * Xtr.t() + kernel_c;
    Kstar = base;
    for (int e = 1; e < deg; ++e) Kstar = Kstar % base;
  }

  // Compute diag(K* V diag(1/(d+lam)) V' K*'):
  //   M = K* V              (m x n)
  //   row_i sum_j M_ij^2 * 1/(d_j + lambda)
  arma::mat M = Kstar * V;                          // m x n
  arma::vec inv = 1.0 / (d + lambda);
  arma::mat M2 = M % M;
  arma::vec quad = M2 * inv;                        // m x 1

  // Build diagonal of K(x*, x*).
  arma::vec kss(m);
  if (kernel_type == 0) {
    kss.fill(1.0);
  } else if (kernel_type == 1) {
    for (arma::uword i = 0; i < m; ++i) {
      double s = 0.0;
      for (arma::uword k = 0; k < Xnew.n_cols; ++k) {
        s += Xnew(i, k) * Xnew(i, k);
      }
      kss(i) = s;
    }
  } else {
    const int deg = kernel_type - 1;
    for (arma::uword i = 0; i < m; ++i) {
      double s = 0.0;
      for (arma::uword k = 0; k < Xnew.n_cols; ++k) {
        s += Xnew(i, k) * Xnew(i, k);
      }
      double v = 1.0;
      double base = s + kernel_c;
      for (int e = 0; e < deg; ++e) v *= base;
      kss(i) = v;
    }
  }
  arma::vec var = kss - quad;
  // FP-cancellation floor at 0.
  var.elem(arma::find(var < 0.0)).zeros();
  return var;
}

// ---------------------------------------------------------------------------
// Phase 1 (v0.0.0.9042): shared pairwise squared-distance matrix.
//
// D[i, j] = ||X_a[i, ] - X_b[j, ]||^2
//
// Identity: D = ||X_a||^2 (row sums) + ||X_b||^2^T - 2 X_a X_b^T
// One dgemm dominates; tiny negatives clamped to 0 to absorb FP noise.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
arma::mat krls_pairwise_sqdist_cpp(const arma::mat& X_a, const arma::mat& X_b) {
  if (X_a.n_cols != X_b.n_cols) {
    Rcpp::stop("krls_pairwise_sqdist_cpp: X_a and X_b must have same n_cols");
  }
  arma::vec ra = arma::sum(arma::square(X_a), 1);   // n_a x 1
  arma::vec rb = arma::sum(arma::square(X_b), 1);   // n_b x 1
  arma::mat D = -2.0 * (X_a * X_b.t());             // n_a x n_b
  D.each_col() += ra;
  D.each_row() += rb.t();
  D.elem(arma::find(D < 0.0)).zeros();              // FP-noise floor
  return D;
}

// ---------------------------------------------------------------------------
// Phase 1 (v0.0.0.9042): inner autotune loop in C++.
//
// For each sigma s in sigma_grid:
//   K_tr = exp(-D_tr / s)
//   K_te = exp(-D_te / s)
//   (V, d) = eig_sym(K_tr)
//   lambda = golden-section LOO search (tol=1e-6, log-step L)
//   alpha  = V * ((Vty / (d + lambda)))    (closed-form ridge in eigenbasis)
//   mse_s  = mean((y_te - K_te * alpha)^2)
//
// THIS TASK: sequential only (nthreads ignored). Task 4 adds parallelFor.
// ---------------------------------------------------------------------------

static double krls_loo_loss_inline(const arma::vec& d, const arma::mat& V,
                                   const arma::mat& Vsq, const arma::vec& Vty,
                                   double lambda) {
  arma::vec inv = 1.0 / (d + lambda);
  arma::vec c   = V * (Vty % inv);
  arma::vec g   = Vsq * inv;
  return arma::dot(c / g, c / g);
}

static void krls_one_sigma(const arma::mat& D_tr, const arma::mat& D_te,
                           const arma::vec& y_tr, const arma::vec& y_te,
                           double s,
                           double lam_tol, double L0, double L_step,
                           double& mse_out, double& lam_out) {
  arma::mat K_tr = arma::exp(-D_tr / s);
  arma::mat K_te = arma::exp(-D_te / s);

  arma::vec d;
  arma::mat V;
  arma::eig_sym(d, V, K_tr);

  arma::vec Vty = V.t() * y_tr;
  arma::mat Vsq = V % V;

  // q = which.min(|d - max(d)/1000|), as 1-based R index in the
  // DESCENDING-ordered eigenvalue vector (matches krls_eig_cpp + R reference).
  // arma::eig_sym returns ASCENDING, so an ascending 0-based index q_idx
  // maps to descending 1-based position (n - q_idx).
  double dmax  = d.max();
  double target = dmax / 1000.0;
  arma::uword q_idx = 0;
  double mind = std::abs(d(0) - target);
  for (arma::uword i = 1; i < d.n_elem; ++i) {
    double dd = std::abs(d(i) - target);
    if (dd < mind) { mind = dd; q_idx = i; }
  }
  double q_R = (double)(d.n_elem - q_idx);  // descending 1-based index

  // Lower bracket: grow L until sum(d/(d+L)) <= q_R
  double L = L0;
  while (arma::sum(d / (d + L)) > q_R) {
    L *= L_step;
    if (L > 1e30) break;
  }
  // The climb brackets the smallest admissible penalty between the last two
  // steps; bisect geometrically, as .krls_lower_penalty() does in R.
  if (L > L0 && L_step > 1.0 && L <= 1e30) {
    double lo = L / L_step, hi = L;
    for (int it = 0; it < 60; ++it) {
      const double mid = std::sqrt(lo * hi);
      if (arma::sum(d / (d + mid)) > q_R) lo = mid; else hi = mid;
      if (hi <= lo * (1.0 + 1e-10)) break;
    }
    L = hi;
  }

  // Upper bracket: shrink U from n until sum(d/(d+U)) >= 1
  double U = (double) d.n_elem;
  while (arma::sum(d / (d + U)) < 1.0) {
    U -= 1.0;
    if (U <= L) { U = L * 10.0; break; }
  }

  // Golden section
  const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
  double X1 = L + (1.0 - gr) * (U - L);
  double X2 = L + gr * (U - L);
  double S1 = krls_loo_loss_inline(d, V, Vsq, Vty, X1);
  double S2 = krls_loo_loss_inline(d, V, Vsq, Vty, X2);
  int iter = 0;
  while (std::abs(S1 - S2) > lam_tol && iter < 200) {
    if (S1 < S2) {
      U = X2; X2 = X1; X1 = L + (1.0 - gr) * (U - L);
      S2 = S1; S1 = krls_loo_loss_inline(d, V, Vsq, Vty, X1);
    } else {
      L = X1; X1 = X2; X2 = L + gr * (U - L);
      S1 = S2; S2 = krls_loo_loss_inline(d, V, Vsq, Vty, X2);
    }
    ++iter;
  }
  double lam = 0.5 * (X1 + X2);

  // Closed-form ridge solution in eigenbasis: alpha = V * (Vty / (d + lam))
  arma::vec alpha = V * (Vty / (d + lam));
  arma::vec yhat  = K_te * alpha;
  mse_out = arma::mean(arma::square(y_te - yhat));
  lam_out = lam;
}

// Worker: each task is one sigma cell. Writes into pre-sized output
// buffers indexed by the sigma's slot in sigma_grid. No cross-thread
// shared mutable state inside krls_one_sigma -- all temporaries are
// stack-local arma::mat / arma::vec.
struct KrlsSigmaWorker : public RcppParallel::Worker {
  const arma::mat& D_tr;
  const arma::mat& D_te;
  const arma::vec& y_tr;
  const arma::vec& y_te;
  const arma::vec& sigma_grid;
  double lam_tol, L0, L_step;
  arma::vec& mse;
  arma::vec& lam;

  KrlsSigmaWorker(const arma::mat& D_tr_, const arma::mat& D_te_,
                  const arma::vec& y_tr_, const arma::vec& y_te_,
                  const arma::vec& sigma_grid_,
                  double lam_tol_, double L0_, double L_step_,
                  arma::vec& mse_, arma::vec& lam_)
    : D_tr(D_tr_), D_te(D_te_), y_tr(y_tr_), y_te(y_te_),
      sigma_grid(sigma_grid_), lam_tol(lam_tol_), L0(L0_), L_step(L_step_),
      mse(mse_), lam(lam_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      double m = 0.0, l = 0.0;
      krls_one_sigma(D_tr, D_te, y_tr, y_te, sigma_grid(i),
                     lam_tol, L0, L_step, m, l);
      mse(i) = m;
      lam(i) = l;
    }
  }
};

// [[Rcpp::export]]
Rcpp::List krls_autotune_inner_cpp(const arma::mat& D_tr, const arma::mat& D_te,
                                   const arma::vec& y_tr, const arma::vec& y_te,
                                   const arma::vec& sigma_grid,
                                   Rcpp::List lambda_args,
                                   int nthreads) {
  const arma::uword nsigma = sigma_grid.n_elem;
  arma::vec mse(nsigma, arma::fill::zeros);
  arma::vec lam(nsigma, arma::fill::zeros);

  double lam_tol = Rcpp::as<double>(lambda_args["tol"]);
  double L0      = Rcpp::as<double>(lambda_args["L0"]);
  double L_step  = Rcpp::as<double>(lambda_args["L_step"]);

  // Clamp worker count: at least 1, no more than nsigma (no idle workers).
  int n_workers = nthreads;
  if (n_workers < 1) n_workers = 1;
  if ((arma::uword) n_workers > nsigma) n_workers = (int) nsigma;

  KrlsSigmaWorker worker(D_tr, D_te, y_tr, y_te, sigma_grid,
                         lam_tol, L0, L_step, mse, lam);
  // Constrain the parallel_for to n_workers by passing numThreads directly
  // (mirrors the Phase 2 Nystrom inner). Avoids tbb::task_arena, which
  // depends on TBB symbols not shipped by Rtools45 on Windows.
  RcppParallel::parallelFor(0, nsigma, worker, /*grainSize=*/1,
                            /*numThreads=*/n_workers);

  // Wrap as plain NumericVector (no dim attribute) so tests comparing
  // against R-side numeric vectors pass without dim mismatches.
  Rcpp::NumericVector mse_out(nsigma), lam_out(nsigma);
  for (arma::uword i = 0; i < nsigma; ++i) {
    mse_out[i] = mse(i);
    lam_out[i] = lam(i);
  }

  return Rcpp::List::create(
    Rcpp::Named("mse_per_sigma")    = mse_out,
    Rcpp::Named("lambda_per_sigma") = lam_out,
    Rcpp::Named("nthreads_used")    = n_workers
  );
}

// ---------------------------------------------------------------------------
// Phase 2 (v0.0.0.9043): Nystrom single-fit at fixed sigma.
//
// Builds C = K(X, Z), W = K(Z, Z), eig_sym(W) -> (U, D), regularizes via
// nystrom_eps relative ridge, builds Phi = C @ U @ diag(D_reg^{-1/2}),
// SVD of Phi for the LOO lambda objective, golden-section search,
// recovers alpha = U @ (Dinvsqrt * beta).
//
// Reference: /tmp/krls-reference/R/nystrom.R::.fit_krls_nystrom
//
// Bracket scheme: LINEAR `L_lam += 0.05` step matches the reference R
// `.nystrom_lambda_bounds`. Required so the parity test (NYS-FIT-1) can
// hit `tol = 1e-7` on coeffs against the reference implementation; using a
// log-scale step would bracket lambda from a different starting point and
// drift the golden-section minimum by O(1e-5).
// ---------------------------------------------------------------------------

static double nystrom_loo_loss(const arma::mat& U_phi,
                               const arma::mat& Usq,
                               const arma::vec& Uty,
                               const arma::vec& Sigma2,
                               const arma::vec& y,
                               double lambda) {
  // Usq = square(U_phi) and Uty = U_phi.t() * y are precomputed once per
  // sigma by the caller (both are lambda-invariant); only w changes across
  // the golden-section lambda search. Byte-identical to the inlined form.
  arma::vec w     = Sigma2 / (Sigma2 + lambda);
  arma::vec yfit  = U_phi * (w % Uty);
  // diagS_i = sum_k U_phi(i,k)^2 * w_k
  arma::vec diagS = Usq * w;
  arma::vec denom = 1.0 - diagS;
  if (arma::any(denom <= std::numeric_limits<double>::epsilon())) {
    return std::numeric_limits<double>::max();
  }
  arma::vec resid = (y - yfit) / denom;
  return arma::dot(resid, resid);
}

// [[Rcpp::export]]
Rcpp::List krls_nystrom_fit_cpp(const arma::mat& X_tr, const arma::mat& Z,
                                const arma::vec& y_tr, double sigma,
                                Rcpp::List lambda_args, double eps,
                                bool compute_vcov) {
  const arma::uword n = X_tr.n_rows;
  const arma::uword m = Z.n_rows;

  // C = K(X_tr, Z), W = K(Z, Z)
  arma::mat D_tr_Z = krls_pairwise_sqdist_cpp(X_tr, Z);
  arma::mat D_Z_Z  = krls_pairwise_sqdist_cpp(Z,    Z);
  arma::mat C = arma::exp(-D_tr_Z / sigma);
  arma::mat W = arma::exp(-D_Z_Z  / sigma);

  // eig_sym(W) -> (U, D); arma returns ASCENDING. Reference uses base::eigen
  // (descending) but operations downstream are invariant to eigenvector
  // ordering (we apply Dinvsqrt componentwise and combine via U * (...)),
  // so leaving ASCENDING is numerically equivalent.
  arma::vec D;
  arma::mat U;
  arma::eig_sym(D, U, W);
  D = arma::clamp(D, 0.0, arma::datum::inf);
  double Dmax = D.max();
  if (Dmax <= 0.0) {
    Rcpp::stop("krls_nystrom_fit_cpp: anchor W numerically zero; try larger sigma");
  }
  arma::vec D_reg   = arma::clamp(D, eps * Dmax, arma::datum::inf);
  arma::vec Dinv2   = 1.0 / arma::sqrt(D_reg);
  arma::uword floored_count = arma::sum(arma::conv_to<arma::uvec>::from(D < eps * Dmax));
  double D_min_raw = D.min();

  // Phi = C @ U @ diag(Dinv2)   (n x m)
  arma::mat Phi = C * U;
  Phi.each_row() %= Dinv2.t();

  // SVD of Phi (economy form to match base::svd() in the reference: for
  // Phi n x m with n >= m we want U n x m, V m x m, d length m).
  arma::mat U_phi, V_phi;
  arma::vec sigma_phi;
  bool ok = arma::svd_econ(U_phi, sigma_phi, V_phi, Phi);
  if (!ok) {
    Rcpp::stop("krls_nystrom_fit_cpp: SVD of Phi failed");
  }
  arma::vec Sigma2 = arma::square(sigma_phi);
  if (Sigma2.max() <= 0.0) {
    Rcpp::stop("krls_nystrom_fit_cpp: Nystrom feature spectrum is zero; "
               "increase sigma or change landmarks");
  }

  // Golden-section lambda search bounds (anchored at Sigma2)
  double L0     = Rcpp::as<double>(lambda_args["L0"]);
  double tol    = Rcpp::as<double>(lambda_args["tol"]);

  double Smax = Sigma2.max();
  double U_lam = Smax;
  int iter = 0;
  while (arma::sum(Sigma2 / (Sigma2 + U_lam)) >= 1.0 && iter < 200) {
    U_lam *= 2.0;
    ++iter;
  }
  // L: index q = which.min(|Sigma2 - Smax/1000|), 1-based equivalent.
  // Matches the reference (which.min returns the 1-based position of the
  // smallest |Sigma2 - target|; here we use 0-based q_idx then add 1).
  double tgt = Smax / 1000.0;
  arma::uword q_idx = 0;
  double mind = std::abs(Sigma2(0) - tgt);
  for (arma::uword i = 1; i < Sigma2.n_elem; ++i) {
    double dd = std::abs(Sigma2(i) - tgt);
    if (dd < mind) { mind = dd; q_idx = i; }
  }
  double q_R = (double)(q_idx + 1);
  double L_lam = L0;
  // LINEAR step matching reference R `.nystrom_lambda_bounds` (L + 0.05).
  // Per the user/spec decision (Task 3 critical numerical detail), the
  // C++ uses the same linear climb so NYS-FIT-1 reaches tol=1e-7 on coeffs.
  while (arma::sum(Sigma2 / (Sigma2 + L_lam)) > q_R && L_lam < Smax) {
    L_lam += 0.05;
  }
  if (!(L_lam < U_lam)) {
    Rcpp::stop("krls_nystrom_fit_cpp: lambda bounds collapsed; "
               "supply L and U explicitly");
  }

  // Golden-section search (mirrors reference: X1 = L + gr*(U-L),
  // X2 = U - gr*(U-L), with gr = 0.381966 = (3 - sqrt(5)) / 2).
  const double gr = (3.0 - std::sqrt(5.0)) / 2.0;
  double X1 = L_lam + gr * (U_lam - L_lam);
  double X2 = U_lam - gr * (U_lam - L_lam);
  arma::vec Uty = U_phi.t() * y_tr;     // lambda-invariant; hoisted
  arma::mat Usq = arma::square(U_phi);  // lambda-invariant; hoisted
  double S1 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X1);
  double S2 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X2);
  int it = 0;
  while (std::abs(S1 - S2) > tol && it < 1000) {
    if (S1 < S2) {
      U_lam = X2; X2 = X1; X1 = L_lam + gr * (U_lam - L_lam);
      S2 = S1; S1 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X1);
    } else {
      L_lam = X1; X1 = X2; X2 = U_lam - gr * (U_lam - L_lam);
      S1 = S2; S2 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X2);
    }
    ++it;
  }
  // Reference returns whichever of X1/X2 has the smaller objective; not
  // the midpoint. Matching that to keep the parity test tight.
  double lambda = (S1 < S2) ? X1 : X2;

  // Solve beta + alpha
  // Uty reused from hoisted declaration above
  arma::vec w     = Sigma2 / (Sigma2 + lambda);
  arma::vec yfit  = U_phi * (w % Uty);
  arma::vec beta_coef = V_phi * ((sigma_phi % Uty) / (Sigma2 + lambda));
  arma::vec alpha = U * (Dinv2 % beta_coef);

  // Optional vcov
  arma::mat vcov_alpha;
  if (compute_vcov) {
    double sigmasq = arma::dot(y_tr - yfit, y_tr - yfit) / (double) n;
    arma::vec beta_weights = sigmasq * Sigma2 / arma::square(Sigma2 + lambda);
    arma::mat Vw = V_phi;
    Vw.each_row() %= beta_weights.t();
    arma::mat vcov_beta = Vw * V_phi.t();
    arma::mat alpha_map = U;
    alpha_map.each_row() %= Dinv2.t();
    vcov_alpha = alpha_map * vcov_beta * alpha_map.t();
  }

  Rcpp::List W_eigen = Rcpp::List::create(
    Rcpp::Named("values")  = D,
    Rcpp::Named("vectors") = U
  );

  // coeffs as length-m column matrix (matches reference shape)
  arma::mat coeffs_mat(alpha.n_elem, 1);
  coeffs_mat.col(0) = alpha;

  return Rcpp::List::create(
    Rcpp::Named("coeffs")           = coeffs_mat,
    Rcpp::Named("fitted_std")       = yfit,
    Rcpp::Named("lambda")           = lambda,
    Rcpp::Named("landmarks")        = Z,
    Rcpp::Named("W_eigen")          = W_eigen,
    Rcpp::Named("Dinvsqrt")         = Dinv2,
    Rcpp::Named("Sigma2")           = Sigma2,
    Rcpp::Named("vcov_alpha")       = vcov_alpha,
    Rcpp::Named("floored_count")    = (int) floored_count,
    Rcpp::Named("D_min_raw")        = D_min_raw,
    Rcpp::Named("D_max_raw")        = Dmax,
    Rcpp::Named("nystrom_m")        = (int) m
  );
}

// ---------------------------------------------------------------------------
// Phase 2 (v0.0.0.9043): Nystrom predict.
//
//   yhat = exp(-||X_new - Z||^2 / sigma) @ alpha
//
// Uses the dgemm identity in krls_pairwise_sqdist_cpp for the n_new x m
// cross-distance matrix, then elementwise exp + matrix-vector product.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
Rcpp::NumericVector krls_nystrom_predict_cpp(const arma::mat& X_new,
                                             const arma::mat& Z,
                                             const arma::vec& alpha,
                                             double sigma) {
  if (X_new.n_cols != Z.n_cols) {
    Rcpp::stop("krls_nystrom_predict_cpp: X_new and Z must have same n_cols");
  }
  if (alpha.n_elem != Z.n_rows) {
    Rcpp::stop("krls_nystrom_predict_cpp: length(alpha) must equal nrow(Z)");
  }
  arma::mat D = krls_pairwise_sqdist_cpp(X_new, Z);   // n_new x m
  arma::mat K = arma::exp(-D / sigma);
  arma::vec yhat = K * alpha;
  // Return as a plain numeric vector (no dim attribute) so callers see a
  // length-n_new vector consistent with predict.krls_rr's existing shape.
  Rcpp::NumericVector out(yhat.n_elem);
  std::copy(yhat.begin(), yhat.end(), out.begin());
  return out;
}

// ---------------------------------------------------------------------------
// Phase 2 (v0.0.0.9043): Nystrom autotune inner — parallel sweep over sigma.
//
// For a single CV fold, evaluate the full sigma grid in parallel. Each task
// builds C/W/K_te on the fold's (X_tr, Z, X_te), runs the Nystrom-LOO
// golden-section lambda search, computes alpha, and scores the held-out MSE.
// Reuses nystrom_loo_loss() from the single-fit path so the LOO objective is
// byte-identical to krls_nystrom_fit_cpp.
//
// Bracket scheme: LINEAR `L_lam += 0.05` step — matches Task 3 so the
// per-fold lambda choice (and downstream alpha + MSE) lines up with what the
// non-autotune path would emit at the same fold partition.
//
// Threading: parallelFor receives numThreads directly (no tbb::task_arena —
// Rtools45 on Windows does not ship the task_arena_base symbols). Worker
// count clamped to [1, nsigma].
// ---------------------------------------------------------------------------

struct KrlsNystromSigmaWorker : public RcppParallel::Worker {
  const arma::mat& D_tr_Z;
  const arma::mat& D_Z_Z;
  const arma::mat& D_te_Z;
  const arma::vec& y_tr;
  const arma::vec& y_te;
  const arma::vec& sigma_grid;
  double L0, tol, eps;
  arma::vec& mse;
  arma::vec& lam;

  KrlsNystromSigmaWorker(const arma::mat& D_tr_Z_, const arma::mat& D_Z_Z_,
                         const arma::mat& D_te_Z_,
                         const arma::vec& y_tr_, const arma::vec& y_te_,
                         const arma::vec& sigma_grid_,
                         double L0_, double tol_, double eps_,
                         arma::vec& mse_, arma::vec& lam_)
    : D_tr_Z(D_tr_Z_), D_Z_Z(D_Z_Z_), D_te_Z(D_te_Z_),
      y_tr(y_tr_), y_te(y_te_), sigma_grid(sigma_grid_),
      L0(L0_), tol(tol_), eps(eps_),
      mse(mse_), lam(lam_) {}

  void operator()(std::size_t begin, std::size_t end) {
#ifdef _OPENMP
    // Each TBB worker pins its OWN BLAS thread count to 1. Setting it only on
    // the dispatching thread does not propagate to worker threads, so MKL
    // would still oversubscribe (TBB_workers x BLAS_threads). Per-worker set
    // is the portable fix; the outer BlasThreadGuard restores the prior count.
    omp_set_num_threads(1);
#endif
    for (std::size_t i = begin; i < end; ++i) {
      double s = sigma_grid(i);
      arma::mat C    = arma::exp(-D_tr_Z / s);
      arma::mat W    = arma::exp(-D_Z_Z  / s);
      arma::mat K_te = arma::exp(-D_te_Z / s);

      arma::vec D; arma::mat U;
      bool eig_ok = arma::eig_sym(D, U, W);
      if (!eig_ok) {
        mse(i) = std::numeric_limits<double>::max(); lam(i) = 0.0; continue;
      }
      D = arma::clamp(D, 0.0, arma::datum::inf);
      double Dmax = D.max();
      if (Dmax <= 0.0) {
        mse(i) = std::numeric_limits<double>::max(); lam(i) = 0.0; continue;
      }
      arma::vec D_reg = arma::clamp(D, eps * Dmax, arma::datum::inf);
      arma::vec Dinv2 = 1.0 / arma::sqrt(D_reg);

      arma::mat Phi = C * U;
      Phi.each_row() %= Dinv2.t();

      arma::mat U_phi, V_phi; arma::vec sigma_phi;
      bool ok = arma::svd_econ(U_phi, sigma_phi, V_phi, Phi);
      if (!ok) {
        mse(i) = std::numeric_limits<double>::max(); lam(i) = 0.0; continue;
      }
      arma::vec Sigma2 = arma::square(sigma_phi);
      double Smax = Sigma2.max();
      if (Smax <= 0.0) {
        mse(i) = std::numeric_limits<double>::max(); lam(i) = 0.0; continue;
      }

      // Lambda bracket — mirror krls_nystrom_fit_cpp (linear L += 0.05).
      double U_lam = Smax;
      int it = 0;
      while (arma::sum(Sigma2 / (Sigma2 + U_lam)) >= 1.0 && it < 200) {
        U_lam *= 2.0; ++it;
      }
      double tgt = Smax / 1000.0;
      arma::uword q_idx = 0;
      double mind = std::abs(Sigma2(0) - tgt);
      for (arma::uword j = 1; j < Sigma2.n_elem; ++j) {
        double dd = std::abs(Sigma2(j) - tgt);
        if (dd < mind) { mind = dd; q_idx = j; }
      }
      double q_R = (double)(q_idx + 1);
      double L_lam = L0;
      while (arma::sum(Sigma2 / (Sigma2 + L_lam)) > q_R && L_lam < Smax) {
        L_lam += 0.05;
      }
      if (!(L_lam < U_lam)) {
        mse(i) = std::numeric_limits<double>::max(); lam(i) = 0.0; continue;
      }

      // Golden-section search — same gr and X1/X2 layout as single-fit path.
      const double gr = (3.0 - std::sqrt(5.0)) / 2.0;
      double X1 = L_lam + gr * (U_lam - L_lam);
      double X2 = U_lam - gr * (U_lam - L_lam);
      arma::vec Uty = U_phi.t() * y_tr;     // lambda-invariant; hoisted
      arma::mat Usq = arma::square(U_phi);  // lambda-invariant; hoisted
      double S1 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X1);
      double S2 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X2);
      int it2 = 0;
      while (std::abs(S1 - S2) > tol && it2 < 1000) {
        if (S1 < S2) {
          U_lam = X2; X2 = X1; X1 = L_lam + gr * (U_lam - L_lam);
          S2 = S1; S1 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X1);
        } else {
          L_lam = X1; X1 = X2; X2 = U_lam - gr * (U_lam - L_lam);
          S1 = S2; S2 = nystrom_loo_loss(U_phi, Usq, Uty, Sigma2, y_tr, X2);
        }
        ++it2;
      }
      double lambda = (S1 < S2) ? X1 : X2;

      // alpha + held-out MSE
      // Uty reused from hoisted declaration above
      arma::vec beta_coef = V_phi * ((sigma_phi % Uty) / (Sigma2 + lambda));
      arma::vec alpha     = U * (Dinv2 % beta_coef);
      arma::vec yhat_te   = K_te * alpha;

      mse(i) = arma::mean(arma::square(y_te - yhat_te));
      lam(i) = lambda;
    }
  }
};

// [[Rcpp::export]]
Rcpp::List krls_nystrom_autotune_inner_cpp(
    const arma::mat& X_tr, const arma::mat& Z, const arma::mat& X_te,
    const arma::vec& y_tr, const arma::vec& y_te,
    const arma::vec& sigma_grid, Rcpp::List lambda_args, double eps,
    int nthreads) {
  const arma::uword nsigma = sigma_grid.n_elem;
  arma::vec mse(nsigma, arma::fill::zeros);
  arma::vec lam(nsigma, arma::fill::zeros);

  arma::mat D_tr_Z = krls_pairwise_sqdist_cpp(X_tr, Z);
  arma::mat D_Z_Z  = krls_pairwise_sqdist_cpp(Z,    Z);
  arma::mat D_te_Z = krls_pairwise_sqdist_cpp(X_te, Z);

  double L0  = Rcpp::as<double>(lambda_args["L0"]);
  double tol = Rcpp::as<double>(lambda_args["tol"]);

  int n_workers = nthreads;
  if (n_workers < 1) n_workers = 1;
  if ((arma::uword) n_workers > nsigma) n_workers = (int) nsigma;

  KrlsNystromSigmaWorker worker(D_tr_Z, D_Z_Z, D_te_Z, y_tr, y_te, sigma_grid,
                                L0, tol, eps, mse, lam);
  {
    // Pin BLAS to 1 thread: each worker's per-sigma svd/gemm/eig is small and
    // faster single-threaded, and this removes TBB x BLAS oversubscription
    // (was ~5-40x slowdown vs serial-BLAS). Determinism-preserving.
    BlasThreadGuard blas_guard(true);
    RcppParallel::parallelFor(0, nsigma, worker, /*grainSize=*/1,
                              /*numThreads=*/n_workers);
  }

  Rcpp::NumericVector mse_out(nsigma), lam_out(nsigma);
  for (arma::uword i = 0; i < nsigma; ++i) {
    mse_out[i] = mse(i);
    lam_out[i] = lam(i);
  }

  return Rcpp::List::create(
    Rcpp::Named("mse_per_sigma")    = mse_out,
    Rcpp::Named("lambda_per_sigma") = lam_out,
    Rcpp::Named("nthreads_used")    = n_workers
  );
}

// ---------------------------------------------------------------------------
// Logistic loss: penalised IRLS in coefficient space.
//
// Minimises
//   -2 * sum( w_i [ y_i log(p_i) + (1-y_i) log(1-p_i) ] ) + lambda * c'c
// where p = 1 / (1 + exp(-K c)): a ridge penalty on the coefficients.
//
// A Newton step is the weighted least-squares problem
//   (K W K + lambda I) c = K W z
// with weights W = p*(1-p) and working response z = eta + (y - p) / W. It is
// solved in the equivalent form
//   (S K^2 S + lambda I) v = S z,    c = K S v,    S = diag(sqrt(W)),
// which gives the same c and needs K^2 once for all steps and all penalties
// instead of the product K W K at every step: a step is then one Cholesky
// factorisation. The matrix has the same condition number as K W K +
// lambda I.
//
// Numerical safety:
//   - W floored at 1e-8 (prevents singular step under saturation).
//   - eta clipped to [-30, 30] (prevents `exp` overflow).
//   - Step-halving when the penalised deviance rises, up to 5 halvings per
//     iteration.
//   - Perfect-separation detection: warn + return last finite iterate.
// ---------------------------------------------------------------------------

static inline arma::vec krls_clamp_eta(const arma::vec& eta, double lo, double hi) {
  arma::vec out = eta;
  out.elem(arma::find(out > hi)).fill(hi);
  out.elem(arma::find(out < lo)).fill(lo);
  return out;
}

static inline arma::vec krls_sigmoid_safe(const arma::vec& eta) {
  arma::vec e = krls_clamp_eta(eta, -30.0, 30.0);
  return 1.0 / (1.0 + arma::exp(-e));
}

// Penalised binomial deviance (the IRLS objective):
//   -2 * sum( w_i [ y_i log(p_i) + (1-y_i) log(1-p_i) ] ) + lambda * pen,
// pen being c'c: the function whose Newton step the loop below solves.
static double krls_pen_binomial_dev(const arma::vec& y, const arma::vec& p,
                                    double pen, const arma::vec& w_vec,
                                    double lambda, bool weighted) {
  const arma::uword n = y.n_elem;
  const double eps = 1e-15;
  double dev = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    const double pi = std::min(std::max(p(i), eps), 1.0 - eps);
    const double term = y(i) * std::log(pi) + (1.0 - y(i)) * std::log(1.0 - pi);
    const double wi = weighted ? w_vec(i) : 1.0;
    dev += wi * term;
  }
  return -2.0 * dev + lambda * pen;
}

// What one penalised logistic fit leaves behind.
struct KrlsIrlsOut {
  arma::vec c, eta, p, W, H_diag;
  double dev = 0.0;
  int iter = 0;
  bool converged = false, separated = false;
  bool redo = false;   // quiet mode only: refit with quiet = false
};

// Penalised IRLS for one lambda; G is K^2. With `quiet` set the function
// prints nothing and calls nothing of R, so it may run on a worker thread; a
// linear system it will
// not solve silently (not positive definite, or condition number beyond the
// precision) sets out.redo and ends the fit, and the caller repeats it with
// quiet = false on the main thread.
static void krls_irls_core(const arma::mat& K, const arma::mat& G,
                           const arma::vec& y,
                           double lambda, const arma::vec& w_vec,
                           bool weighted, double tol, int max_iter,
                           int max_halve, int trace, bool quiet,
                           KrlsIrlsOut& out) {
  const arma::uword n = K.n_rows;
  const int ni = (int)n;
  const double dbl_eps = std::numeric_limits<double>::epsilon();
  arma::vec c(n, arma::fill::zeros);
  arma::vec u(n, arma::fill::zeros);      // c = K u
  arma::vec Kc(n, arma::fill::zeros);     // K c = G u
  arma::vec eta(n, arma::fill::zeros);
  arma::vec p = krls_sigmoid_safe(eta);
  double dev = krls_pen_binomial_dev(y, p, arma::dot(c, c), w_vec, lambda, weighted);

  arma::vec c_last_finite = c;
  arma::vec eta_last_finite = eta;
  arma::vec p_last_finite = p;
  double dev_last_finite = dev;
  int iter_last_finite = 0;

  bool converged = false;
  bool separated = false;
  int iter_done = 0;

  arma::mat A(n, n);
  arma::vec s(n), v(n);
  // S G S + lambda I and its Cholesky factor, in A. Returns false when the
  // matrix is not safely positive definite.
  auto factor = [&](const arma::vec& W) {
    for (arma::uword i = 0; i < n; ++i) s[i] = std::sqrt(W[i]);
    rr::scaled_shifted(G.memptr(), ni, s.memptr(), lambda, A.memptr());
    double rcond = 0.0;
    return rr::spd_factor(A.memptr(), ni, rcond) && (rcond >= dbl_eps);
  };
  // The same matrix with both triangles, for Armadillo's solvers.
  auto full_system = [&]() {
    rr::scaled_shifted(G.memptr(), ni, s.memptr(), lambda, A.memptr());
    for (arma::uword j = 0; j < n; ++j)
      for (arma::uword i = j + 1; i < n; ++i) A(j, i) = A(i, j);
  };

  for (int it = 1; it <= max_iter; ++it) {
    // W = p*(1-p) (with case weights baked in for the LHS), floored.
    arma::vec W = p % (1.0 - p);
    if (weighted) W = W % w_vec;
    W.transform([](double v) { return v < 1e-8 ? 1e-8 : v; });

    // z = eta + (y - p) / (p (1-p))  (unweighted denom; weights enter W).
    arma::vec denom = p % (1.0 - p);
    denom.transform([](double v) { return v < 1e-8 ? 1e-8 : v; });
    arma::vec z = eta + (y - p) / denom;

    // (S G S + lambda I) v = S z by the package's own Cholesky and
    // substitutions: the same on a worker thread and on the main thread. A
    // system that is not safely positive definite is left to the caller on
    // a worker thread, and goes to Armadillo's solver (which warns and
    // falls back on an approximate solution) on the main thread.
    if (factor(W)) {
      v = s % z;
      rr::lower_solve(A.memptr(), ni, v.memptr(), 0);
      rr::lower_t_solve(A.memptr(), ni, v.memptr());
    } else {
      if (quiet) {
        out.redo = true;
        return;
      }
      full_system();
      const arma::vec rhs = s % z;
      bool solved = arma::solve(v, A, rhs, arma::solve_opts::likely_sympd);
      if (!solved) {
        solved = arma::solve(v, A, rhs);
        if (!solved) { separated = true; break; }
      }
    }
    arma::vec u_try = s % v;
    arma::vec Kc_try(n), c_try(n);
    rr::matvec_cols(G.memptr(), ni, u_try.memptr(), Kc_try.memptr());
    rr::matvec_cols(K.memptr(), ni, u_try.memptr(), c_try.memptr());

    // Step-halving on penalised deviance increase. c and K c are linear in
    // u, so a halved step is the average with the current iterate.
    arma::vec eta_try, p_try;
    double dev_try = std::numeric_limits<double>::infinity();
    bool any_finite = false;
    bool accepted = false;
    arma::vec c_best = c;
    arma::vec u_best = u;
    arma::vec eta_best = eta;
    arma::vec p_best = p;
    arma::vec Kc_best = Kc;
    double dev_best = dev;
    for (int h = 0; h <= max_halve; ++h) {
      eta_try = krls_clamp_eta(Kc_try, -30.0, 30.0);
      p_try   = krls_sigmoid_safe(Kc_try);
      dev_try = krls_pen_binomial_dev(y, p_try, arma::dot(c_try, c_try), w_vec,
                                      lambda, weighted);
      if (std::isfinite(dev_try)) {
        any_finite = true;
        // Track the best (lowest dev) finite candidate seen so far.
        if (dev_try < dev_best) {
          c_best = c_try; u_best = u_try; eta_best = eta_try; p_best = p_try;
          Kc_best = Kc_try; dev_best = dev_try;
        }
        if (dev_try <= dev + 1e-12) { accepted = true; break; }
      }
      c_try  = 0.5 * (c_try + c);
      u_try  = 0.5 * (u_try + u);
      Kc_try = 0.5 * (Kc_try + Kc);
    }
    if (!any_finite) { separated = true; break; }
    // If no halve achieved descent, fall back to the best candidate seen.
    // If even that is no better than current dev, we've stalled — declare
    // convergence at the current iterate.
    if (!accepted) {
      if (dev_best >= dev) {
        converged = true;
        iter_done = it - 1;
        break;
      }
      c_try = c_best; u_try = u_best; eta_try = eta_best; p_try = p_best;
      Kc_try = Kc_best; dev_try = dev_best;
    }

    // Perfect-separation detection
    const double cn = arma::norm(c_try, "inf");
    if (cn > 1e6 || dev_try < 1e-10) {
      c   = c_try;
      eta = eta_try;
      p   = p_try;
      dev = dev_try;
      iter_done = it;
      separated = true;
      break;
    }

    // Convergence checks (pre-commit)
    const double c_norm_old = std::max(arma::norm(c, 2), dbl_eps);
    const double c_change   = arma::norm(c_try - c, 2) / c_norm_old;
    const double dev_change_rel = std::abs(dev_try - dev) /
                                    std::max(std::abs(dev), 1.0);

    // commit
    c   = c_try;
    u   = u_try;
    eta = eta_try;
    p   = p_try;
    Kc  = Kc_try;
    dev = dev_try;

    // last-finite snapshot
    c_last_finite   = c;
    eta_last_finite = eta;
    p_last_finite   = p;
    dev_last_finite = dev;
    iter_last_finite = it;
    iter_done = it;

    if (trace > 0 && !quiet) {
      Rcpp::Rcout << "[IRLS] iter " << it
                  << "  dev=" << dev
                  << "  d_dev=" << dev_change_rel
                  << "  d_c="   << c_change << std::endl;
    }
    if (c_change < tol || dev_change_rel < tol) {
      converged = true;
      break;
    }
  }

  if (separated) {
    c   = c_last_finite;
    eta = eta_last_finite;
    p   = p_last_finite;
    dev = dev_last_finite;
    iter_done = iter_last_finite;
  }

  // Final W (for downstream LOO / vcov)
  arma::vec W_final = p % (1.0 - p);
  if (weighted) W_final = W_final % w_vec;
  W_final.transform([](double v) { return v < 1e-8 ? 1e-8 : v; });

  // H_diag = diag( K (K W K + lambda I)^{-1} K ), the leverages divided by
  // W. With M = S G S and B = M + lambda I = L L', the leverage of row i is
  //   [M B^{-1}]_ii = 1 - lambda [B^{-1}]_ii,
  // and [B^{-1}]_ii is the sum of squares of column i of L^{-1}. Where the
  // subtraction would lose digits (a leverage under 1e-4) the entry is
  // computed as (L^{-1} m_i)'(L^{-1} e_i) instead, m_i being column i of M.
  // A matrix that is not safely positive definite is handled as in the
  // loop above.
  arma::vec H_diag(n, arma::fill::zeros);
  if (factor(W_final)) {
    arma::vec x(n), mi(n);
    const double* Lm = A.memptr();
    for (int i = 0; i < ni; ++i) {
      const double a = rr::lower_inv_col_sumsq(Lm, ni, i, x.memptr());
      double h = 1.0 - lambda * a;
      if (!(h >= 1e-4)) {
        const double* g = G.colptr(i);
        for (int k = 0; k < ni; ++k) mi[k] = (s[k] * s[i]) * g[k];
        rr::lower_solve(Lm, ni, mi.memptr(), 0);
        h = rr::dot_from(mi.memptr(), x.memptr(), i, ni);
      }
      H_diag[i] = h / W_final[i];
    }
  } else if (quiet) {
    out.redo = true;
    return;
  } else {
    full_system();
    arma::mat Binv;
    bool ok_h = arma::inv_sympd(Binv, A);
    if (!ok_h) ok_h = arma::inv(Binv, A);
    if (ok_h) {
      for (arma::uword i = 0; i < n; ++i)
        H_diag[i] = (1.0 - lambda * Binv(i, i)) / W_final[i];
    } else {
      H_diag.fill(NA_REAL);
    }
  }

  out.c = c;
  out.eta = eta;
  out.p = p;
  out.W = W_final;
  out.H_diag = H_diag;
  out.dev = dev;
  out.iter = iter_done;
  out.converged = converged;
  out.separated = separated;
}

// K^2, the matrix every step of a fit works with.
static arma::mat krls_k_squared(const arma::mat& K, int nthreads) {
  const int n = (int)K.n_rows;
  arma::mat G(n, n);
  const std::vector<double> ones((std::size_t)n, 1.0);
  rr::vdvt(K.memptr(), n, n, ones.data(), G.memptr(), nthreads);
  return G;
}

static Rcpp::List krls_irls_list(const KrlsIrlsOut& f) {
  return Rcpp::List::create(
    Rcpp::Named("coeffs")    = f.c,
    Rcpp::Named("eta")       = f.eta,
    Rcpp::Named("p")         = f.p,
    Rcpp::Named("W")         = f.W,
    Rcpp::Named("deviance")  = f.dev,
    Rcpp::Named("iter")      = f.iter,
    Rcpp::Named("converged") = f.converged,
    Rcpp::Named("separated") = f.separated,
    Rcpp::Named("H_diag")    = f.H_diag
  );
}

// [[Rcpp::export]]
Rcpp::List krls_irls_logistic_cpp(const arma::mat& K, const arma::vec& y,
                                  double lambda,
                                  Rcpp::Nullable<Rcpp::NumericVector> w_obs = R_NilValue,
                                  double tol = 1e-6, int max_iter = 50,
                                  int max_halve = 5, int trace = 0) {
  const arma::uword n = K.n_rows;
  if (K.n_cols != n) Rcpp::stop("krls_irls_logistic_cpp: K must be square");
  if (y.n_elem != n) Rcpp::stop("krls_irls_logistic_cpp: length(y) must equal nrow(K)");
  if (!(lambda > 0)) Rcpp::stop("krls_irls_logistic_cpp: lambda must be positive");

  const bool weighted = w_obs.isNotNull();
  arma::vec w_vec(n, arma::fill::ones);
  if (weighted) {
    Rcpp::NumericVector ww(w_obs);
    if ((arma::uword) ww.size() != n)
      Rcpp::stop("krls_irls_logistic_cpp: length(w_obs) must equal n");
    for (arma::uword i = 0; i < n; ++i) w_vec(i) = ww[i];
  }

  KrlsIrlsOut f;
  const arma::mat G = krls_k_squared(K, -1);
  krls_irls_core(K, G, y, lambda, w_vec, weighted, tol, max_iter, max_halve,
                 trace, /*quiet=*/false, f);
  if (f.separated) {
    Rcpp::warning(
      "krls(loss='logistic'): possible perfect separation detected; "
      "returning last finite iterate. Try larger lambda or fewer features.");
  }
  return krls_irls_list(f);
}

// ---------------------------------------------------------------------------
// CT-2008 closed-form LOO deviance under logistic.
//
//   eta_loo[i] = eta[i] - (y[i] - p[i]) * H_diag[i] / (1 - W[i] * H_diag[i])
//   p_loo[i]   = plogis(eta_loo[i])
//   loo_dev    = -2 * sum( y * log(p_loo) + (1-y) * log(1-p_loo) )
// W = p*(1-p) (with floor); H_diag = diag( K (K W K + lambda I)^{-1} K ).
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
double krls_logistic_loo_loss_cpp(const arma::vec& eta, const arma::vec& y,
                                  const arma::vec& p, const arma::vec& W,
                                  const arma::vec& H_diag) {
  const arma::uword n = eta.n_elem;
  if (y.n_elem != n || p.n_elem != n || W.n_elem != n || H_diag.n_elem != n)
    Rcpp::stop("krls_logistic_loo_loss_cpp: all inputs must have equal length");
  const double eps = 1e-15;
  double dev = 0.0;
  for (arma::uword i = 0; i < n; ++i) {
    double denom = 1.0 - W(i) * H_diag(i);
    if (denom < 1e-8) denom = 1e-8;
    const double eta_loo = eta(i) - (y(i) - p(i)) * H_diag(i) / denom;
    double e = eta_loo;
    if (e >  30.0) e =  30.0;
    if (e < -30.0) e = -30.0;
    const double p_loo = 1.0 / (1.0 + std::exp(-e));
    const double pi    = std::min(std::max(p_loo, eps), 1.0 - eps);
    dev += y(i) * std::log(pi) + (1.0 - y(i)) * std::log(1.0 - pi);
  }
  return -2.0 * dev;
}

// The penalties the leave-one-out search tries between L and U: n_grid
// values equally spaced in the logarithm, the two ends exact.
static std::vector<double> krls_logit_lambda_grid(double L, double U, int n_grid) {
  std::vector<double> g((std::size_t)std::max(n_grid, 0));
  if (n_grid < 1) return g;
  const double lo = std::log(L), hi = std::log(U);
  g[0] = L;
  if (n_grid == 1) return g;
  const double by = (hi - lo) / (double)(n_grid - 1);
  for (int i = 1; i < n_grid - 1; ++i) g[i] = std::exp(lo + (double)i * by);
  g[n_grid - 1] = U;
  return g;
}

// The bracket of that search from the largest eigenvalue of K.
static inline void krls_logit_bracket(double dmax, double& L, double& U) {
  if (!std::isfinite(dmax) || !(dmax > 0.0)) dmax = 1.0;
  L = std::max(dmax * 1e-6, 1e-10);
  U = std::max(dmax * 10.0, L * 100.0);
  if (U <= L) U = L * 10.0;
}

// [[Rcpp::export]]
Rcpp::NumericVector krls_logistic_lambda_grid_cpp(double L, double U, int n_grid = 12) {
  if (!(L > 0) || !(U > 0)) Rcpp::stop("krls_logistic_lambda_grid_cpp: L and U must be positive");
  return Rcpp::wrap(krls_logit_lambda_grid(L, U, n_grid));
}

// ---------------------------------------------------------------------------
// The fits of a grid of penalties, side by side.
//
// Each penalty is its own IRLS problem, so the grid runs on the threads, one
// fit per task, with the linear algebra library held to one thread. A fit is the same computation as krls_irls_logistic_cpp(); one that
// meets a linear system it will not solve silently is repeated afterwards on
// the calling thread, through the same code as before. The number of fits in
// flight is limited so that their n x n work matrices stay within about
// 4 GB.
//
// Returns one entry per penalty: the fit with its closed-form leave-one-out
// deviance in `loo`, or NULL when the fit failed.
// ---------------------------------------------------------------------------

struct KrlsGridWorker : public RcppParallel::Worker {
  const arma::mat& K;
  const arma::mat& G;
  const arma::vec& y;
  const arma::vec& grid;
  const arma::vec& w_vec;
  bool weighted;
  double tol;
  int max_iter, max_halve;
  std::vector<KrlsIrlsOut>& fits;
  std::vector<unsigned char>& failed;
  rr::FpEnv fp;   // the calling thread's floating-point settings

  KrlsGridWorker(const arma::mat& K_, const arma::mat& G_,
                 const arma::vec& y_,
                 const arma::vec& grid_, const arma::vec& w_, bool weighted_,
                 double tol_, int max_iter_, int max_halve_,
                 std::vector<KrlsIrlsOut>& fits_,
                 std::vector<unsigned char>& failed_)
    : K(K_), G(G_), y(y_), grid(grid_), w_vec(w_),
      weighted(weighted_), tol(tol_),
      max_iter(max_iter_), max_halve(max_halve_), fits(fits_),
      failed(failed_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    BlasThreadGuard guard(true);
    for (std::size_t i = begin; i < end; ++i) {
      try {
        krls_irls_core(K, G, y, grid[i], w_vec, weighted, tol, max_iter,
                       max_halve, 0, /*quiet=*/true, fits[i]);
      } catch (...) {
        failed[i] = 1;
      }
    }
  }
};

// [[Rcpp::export]]
Rcpp::List krls_logistic_grid_cpp(const arma::mat& K, const arma::vec& y,
                                  const arma::vec& grid,
                                  Rcpp::Nullable<Rcpp::NumericVector> w_obs = R_NilValue,
                                  double tol = 1e-6, int max_iter = 50,
                                  int max_halve = 5, int nthreads = 1) {
  const arma::uword n = K.n_rows;
  if (K.n_cols != n) Rcpp::stop("krls_logistic_grid_cpp: K must be square");
  if (y.n_elem != n) Rcpp::stop("krls_logistic_grid_cpp: length(y) must equal nrow(K)");
  const bool weighted = w_obs.isNotNull();
  arma::vec w_vec(n, arma::fill::ones);
  if (weighted) {
    Rcpp::NumericVector ww(w_obs);
    if ((arma::uword) ww.size() != n)
      Rcpp::stop("krls_logistic_grid_cpp: length(w_obs) must equal n");
    for (arma::uword i = 0; i < n; ++i) w_vec(i) = ww[i];
  }
  const std::size_t ng = grid.n_elem;
  Rcpp::List out(ng);
  if (ng == 0) return out;

  std::vector<KrlsIrlsOut> fits(ng);
  std::vector<unsigned char> failed(ng, 0);
  for (std::size_t i = 0; i < ng; ++i)
    if (!(grid[i] > 0)) failed[i] = 1;   // as krls_irls_logistic_cpp: an error

  // K^2 once for the whole grid.
  const arma::mat G = krls_k_squared(K, std::max(1, nthreads));

  // Fits in flight: each holds about two n x n matrices. Whether the grid
  // runs side by side is decided by the size of the problem alone, and then
  // every fit uses the linear algebra library on one thread, whatever
  // `nthreads` is: the result must not depend on the number of threads. A
  // problem too large for two fits at once runs one fit after the other and
  // leaves the threads to the library.
  const double per_fit = 2.0 * 8.0 * (double)n * (double)n;
  const double cap = std::max(1.0, std::floor(4.0e9 / per_fit));
  const bool side_by_side = cap >= 2.0;
  int workers = std::max(1, nthreads);
  workers = std::min<double>(workers, cap);
  workers = std::min<int>(workers, (int)ng);

  BlasThreadGuard guard(side_by_side);
  if (side_by_side) {
    KrlsGridWorker worker(K, G, y, grid, w_vec, weighted, tol, max_iter,
                          max_halve, fits, failed);
    if (workers > 1)
      RcppParallel::parallelFor(0, ng, worker, /*grainSize=*/1, workers);
    else
      worker(0, ng);
  } else {
    for (std::size_t i = 0; i < ng; ++i) fits[i].redo = true;
  }
  for (std::size_t i = 0; i < ng; ++i) {
    if (failed[i]) continue;
    if (fits[i].redo) {
      // On this thread, as a single call would do it.
      fits[i] = KrlsIrlsOut();
      try {
        krls_irls_core(K, G, y, grid[i], w_vec, weighted, tol, max_iter,
                       max_halve, 0, /*quiet=*/false, fits[i]);
      } catch (...) {
        continue;
      }
    }
    Rcpp::List f = krls_irls_list(fits[i]);
    f["loo"] = krls_logistic_loo_loss_cpp(fits[i].eta, y, fits[i].p, fits[i].W,
                                          fits[i].H_diag);
    out[i] = f;
  }
  return out;
}

// ---------------------------------------------------------------------------
// The cross-validation of the kernel width for the logistic loss, in one
// call.
//
// For every fold (a column of `fid` holds the fold of each row for one
// repetition) and every width in `sigma_grid` the cell is what the R code
// does one cell at a time: the Gaussian kernel of the training rows, the
// bracket from its largest eigenvalue, the grid of penalties, a fit per
// penalty, the penalty with the smallest leave-one-out deviance, and the
// deviance of that fit on the held-out rows. The cells are independent and
// run on the threads, each on one thread; the arithmetic of a cell is the
// same as in the single calls, so its penalty is the same number and its
// deviance agrees to rounding (the held-out predictions are summed here
// rather than by the linear algebra library).
//
// `wtr` (n x columns) holds the training weights of each column, already
// normalised, and `w` the weights used for the held-out rows; both NULL for
// an unweighted fit. Returns `dev` and `lam` (widths x columns, NA where a
// cell has no result) and `todo`, TRUE for a cell that met a linear system
// it will not solve silently and is left to the caller.
// ---------------------------------------------------------------------------

struct KrlsLogitCvCell {
  int col;       // column of the results
  int sig;       // index into the grid of widths
  int rep;       // column of fid
  int fold;      // the held-out fold
};

struct KrlsLogitCvWorker : public RcppParallel::Worker {
  const arma::mat& D;          // squared distances, n x n
  const arma::vec& y;
  const arma::imat& fid;
  const arma::vec& sigma_grid;
  const arma::mat* wtr;        // nullptr: unweighted
  const arma::vec* wte;
  const std::vector<KrlsLogitCvCell>& cells;
  int n_grid, max_iter, max_halve;
  double tol;
  arma::mat& dev;
  arma::mat& lam;
  arma::umat& todo;
  rr::FpEnv fp;

  KrlsLogitCvWorker(const arma::mat& D_, const arma::vec& y_, const arma::imat& fid_,
                    const arma::vec& sigma_grid_, const arma::mat* wtr_,
                    const arma::vec* wte_, const std::vector<KrlsLogitCvCell>& cells_,
                    int n_grid_, double tol_, int max_iter_, int max_halve_,
                    arma::mat& dev_, arma::mat& lam_, arma::umat& todo_)
    : D(D_), y(y_), fid(fid_), sigma_grid(sigma_grid_), wtr(wtr_), wte(wte_),
      cells(cells_), n_grid(n_grid_), max_iter(max_iter_), max_halve(max_halve_),
      tol(tol_), dev(dev_), lam(lam_), todo(todo_) {}

  void one(const KrlsLogitCvCell& cl) {
    const arma::uword n = D.n_rows;
    std::vector<arma::uword> tr, te;
    for (arma::uword i = 0; i < n; ++i)
      (fid(i, cl.rep) == cl.fold ? te : tr).push_back(i);
    const int m = (int)tr.size();
    const double inv_sigma = 1.0 / sigma_grid[cl.sig];

    arma::mat K((arma::uword)m, (arma::uword)m);
    for (int a = 0; a < m; ++a) {
      K(a, a) = 1.0;
      const double* d = D.colptr(tr[a]);
      for (int b = a + 1; b < m; ++b) {
        const double v = std::exp(-d[tr[b]] * inv_sigma);
        K(a, b) = v;
        K(b, a) = v;
      }
    }
    arma::vec ytr((arma::uword)m), wv((arma::uword)m, arma::fill::ones);
    for (int a = 0; a < m; ++a) ytr[a] = y[tr[a]];
    const bool weighted = wtr != nullptr;
    if (weighted) for (int a = 0; a < m; ++a) wv[a] = (*wtr)(tr[a], cl.col);

    // the bracket
    double dmax = 1.0;
    {
      arma::mat A = K;
      std::vector<double> vals((std::size_t)m);
      if (!rr::sym_eigvals(A.memptr(), m, vals.data(), 1)) {
        todo(cl.sig, cl.col) = 1;
        return;
      }
      dmax = *std::max_element(vals.begin(), vals.end());
    }
    double L = 0.0, U = 0.0;
    krls_logit_bracket(dmax, L, U);
    const std::vector<double> grid = krls_logit_lambda_grid(L, U, n_grid);

    const arma::mat G = krls_k_squared(K, 1);
    double best_loo = std::numeric_limits<double>::infinity();
    int best = -1;
    arma::vec best_c;
    for (int g = 0; g < n_grid; ++g) {
      KrlsIrlsOut f;
      try {
        krls_irls_core(K, G, ytr, grid[g], wv, weighted, tol, max_iter,
                       max_halve, 0, /*quiet=*/true, f);
      } catch (...) {
        continue;
      }
      if (f.redo) {
        todo(cl.sig, cl.col) = 1;
        return;
      }
      if (!f.H_diag.is_finite()) continue;
      const double loo = krls_logistic_loo_loss_cpp(f.eta, ytr, f.p, f.W, f.H_diag);
      if (!std::isfinite(loo)) continue;
      if (loo < best_loo) {
        best_loo = loo;
        best = g;
        best_c = f.c;
      }
    }
    if (best < 0) return;   // no usable fit: the cell stays NA

    // deviance on the held-out rows
    const double eps = 1e-15;
    double sum = 0.0, wsum = 0.0;
    for (std::size_t t = 0; t < te.size(); ++t) {
      const double* d = D.colptr(te[t]);
      double eta = 0.0;
      for (int b = 0; b < m; ++b) eta += std::exp(-d[tr[b]] * inv_sigma) * best_c[b];
      eta = std::min(std::max(eta, -30.0), 30.0);
      double pr = 1.0 / (1.0 + std::exp(-eta));
      pr = std::min(std::max(pr, eps), 1.0 - eps);
      const double yi = y[te[t]];
      const double term = yi * std::log(pr) + (1.0 - yi) * std::log(1.0 - pr);
      if (weighted) {
        const double wi = (*wte)[te[t]];
        sum += wi * term;
        wsum += wi;
      } else {
        sum += term;
      }
    }
    dev(cl.sig, cl.col) = weighted
      ? -2.0 * sum / std::max(wsum, std::numeric_limits<double>::epsilon())
      : -2.0 * sum / (double)te.size();
    lam(cl.sig, cl.col) = grid[best];
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    BlasThreadGuard guard(true);
    for (std::size_t i = begin; i < end; ++i) {
      try {
        one(cells[i]);
      } catch (...) {
        todo(cells[i].sig, cells[i].col) = 1;
      }
    }
  }
};

// [[Rcpp::export]]
Rcpp::List krls_logistic_cv_cpp(const arma::mat& Xs, const arma::vec& y,
                                const arma::imat& fid, int nfold,
                                const arma::vec& sigma_grid,
                                Rcpp::Nullable<Rcpp::NumericMatrix> wtr = R_NilValue,
                                Rcpp::Nullable<Rcpp::NumericVector> wte = R_NilValue,
                                int n_grid = 12, double tol = 1e-6,
                                int max_iter = 50, int max_halve = 5,
                                int nthreads = 1) {
  const arma::uword n = Xs.n_rows, p = Xs.n_cols;
  if (y.n_elem != n || fid.n_rows != n)
    Rcpp::stop("krls_logistic_cv_cpp: y and fid must have one entry per row of Xs");
  const int nrep = (int)fid.n_cols, nsig = (int)sigma_grid.n_elem;
  const int ncol = nrep * nfold;
  const bool weighted = wtr.isNotNull() && wte.isNotNull();
  arma::mat wtr_m;
  arma::vec wte_v;
  if (weighted) {
    wtr_m = Rcpp::as<arma::mat>(wtr.get());
    wte_v = Rcpp::as<arma::vec>(wte.get());
    if (wtr_m.n_rows != n || (int)wtr_m.n_cols != ncol || wte_v.n_elem != n)
      Rcpp::stop("krls_logistic_cv_cpp: weights of the wrong size");
  }
  for (int s = 0; s < nsig; ++s)
    if (!(sigma_grid[s] > 0)) Rcpp::stop("krls_logistic_cv_cpp: widths must be positive");

  // squared distances, each as the kernel routine sums it
  arma::mat D(n, n);
  for (arma::uword i = 0; i < n; ++i) {
    D(i, i) = 0.0;
    for (arma::uword j = i + 1; j < n; ++j) {
      double acc = 0.0;
      for (arma::uword k = 0; k < p; ++k) {
        const double d = Xs(i, k) - Xs(j, k);
        acc += d * d;
      }
      D(i, j) = acc;
      D(j, i) = acc;
    }
  }

  arma::mat dev((arma::uword)nsig, (arma::uword)ncol), lam((arma::uword)nsig, (arma::uword)ncol);
  dev.fill(NA_REAL);
  lam.fill(NA_REAL);
  arma::umat todo((arma::uword)nsig, (arma::uword)ncol, arma::fill::zeros);

  std::vector<KrlsLogitCvCell> cells;
  int m_max = 0;
  for (int r = 0; r < nrep; ++r) {
    for (int k = 1; k <= nfold; ++k) {
      int nte = 0;
      for (arma::uword i = 0; i < n; ++i) nte += fid(i, r) == k;
      const int ntr = (int)n - nte;
      if (nte == 0 || ntr < 3) continue;   // as the R loop: the column stays NA
      m_max = std::max(m_max, ntr);
      for (int s = 0; s < nsig; ++s)
        cells.push_back({r * nfold + (k - 1), s, r, k});
    }
  }
  if (!cells.empty()) {
    // A cell holds about four m x m matrices; the cells in flight stay
    // within about 4 GB. Each cell runs on one thread whatever `nthreads`
    // is, so the result does not depend on it.
    const double per_cell = 4.0 * 8.0 * (double)m_max * (double)m_max;
    int workers = std::max(1, nthreads);
    workers = (int)std::min<double>(workers, std::max(1.0, std::floor(4.0e9 / per_cell)));
    workers = std::min<int>(workers, (int)cells.size());
    BlasThreadGuard guard(true);
    KrlsLogitCvWorker worker(D, y, fid, sigma_grid, weighted ? &wtr_m : nullptr,
                             weighted ? &wte_v : nullptr, cells, n_grid, tol,
                             max_iter, max_halve, dev, lam, todo);
    if (workers > 1)
      RcppParallel::parallelFor(0, cells.size(), worker, /*grainSize=*/1, workers);
    else
      worker(0, cells.size());
  }
  Rcpp::LogicalMatrix todo_r(nsig, ncol);
  for (int s = 0; s < nsig; ++s)
    for (int c = 0; c < ncol; ++c) todo_r(s, c) = todo(s, c) != 0;
  return Rcpp::List::create(Rcpp::Named("dev") = dev, Rcpp::Named("lam") = lam,
                            Rcpp::Named("todo") = todo_r);
}
