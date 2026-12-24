// Threaded dense kernels for the steps of a fit that cost n^3 and would
// otherwise run on one thread inside the linear algebra library.
//
// Every entry of a result is computed by one thread with a fixed sequence of
// operations, so a result does not depend on the thread count, nor on the
// vector instructions of the processor. Nothing here calls R, the BLAS or
// LAPACK.
#ifndef ROADRUNNER_DENSE_H
#define ROADRUNNER_DENSE_H

namespace rr {

// Sets the vector instructions the kernels use: 0 those every processor has,
// 1 AVX2, 2 AVX-512, at most what the processor offers; negative for the
// best it offers, which is also the default. Returns the level now in use.
// The results are the same for every level: this is for the tests.
int simd_level(int level);

// C = V diag(w) V' for V (n x r, by columns) and w (r). C is n x n by
// columns; both triangles are written.
void vdvt(const double* V, int n, int r, const double* w, double* C,
          int nthreads);

// Q Z for Z (n x nz, by columns), where Q = H(0) H(1) ... H(n-2) is
// the orthogonal matrix of a tridiagonal reduction A = Q T Q' stored as
// LAPACK's dsytrd("L") leaves it: H(i) = I - tau[i] v v' with v zero above
// row i+1, one in row i+1 and A[i+2.., i] below (A is n x n by columns).
// The upper triangle and the subdiagonal of A are overwritten.
// The result goes to out (n x nz): column j of Q Z into column j, or into
// column nz-1-j when reverse is set. out may be Z itself unless reverse is
// set.
void apply_q(double* A, int n, const double* tau, const double* Z,
             int nz, double* out, bool reverse, int nthreads);

// Reduces the symmetric A (n x n, by columns; the lower triangle is read)
// to tridiagonal form T = Q' A Q by Householder reflections, a block of
// columns at a time. On exit d (n) and e (n-1) hold the diagonal and
// subdiagonal of T, and tau (n-1) and the part of A below the subdiagonal
// hold Q as LAPACK's dsytrd("L") stores it (see apply_q). The rest of A is
// overwritten.
void tridiag(double* A, int n, double* d, double* e, double* tau,
             int nthreads);

// c = V a and g = (V o V) b in one pass over V (n x r, by columns): c[i] is
// the sum over k of V[i, k] a[k] and g[i] the sum of V[i, k]^2 b[k], both
// added in the order of k.
void matvec_sq(const double* V, int n, int r, const double* a, const double* b,
               double* c, double* g, int nthreads);

// Cholesky factor of the symmetric positive definite A (n x n, by columns;
// the lower triangle is read and overwritten by the factor L, A = L L').
// Returns false if a pivot is not positive and finite. Runs on the calling
// thread.
bool chol_lower(double* A, int n);

// The small kernels of a Cholesky solve, all on the calling thread and by
// columns.
//
// y = A x for a square A (n x n); every entry of y takes its terms in
// column order.
void matvec_cols(const double* A, int n, const double* x, double* y);
// L x = b in place, L the lower triangle of an n x n matrix.
void lower_solve(const double* L, int n, double* x);
// L' x = b in place.
void lower_t_solve(const double* L, int n, double* x);
// The lower triangle of S G S + lambda I into A, S = diag(s).
void scaled_shifted(const double* G, int n, const double* s, double lambda,
                    double* A);
// The leverages of a penalised weighted fit. With M = S G S, S = diag(s), and
// L the Cholesky factor of B = M + lambda I (lower triangle; the upper one is
// overwritten), h[i] = [M B^{-1}]_ii = 1 - lambda [B^{-1}]_ii, where
// [B^{-1}]_ii is the sum of squares of column i of L^{-1}. Where the
// subtraction would lose digits (a leverage under 1e-4) the entry is computed
// as (L^{-1} m_i)'(L^{-1} e_i) instead, m_i being column i of M.
void leverages(double* L, int n, const double* G, const double* s, double lambda,
               double* h);

}  // namespace rr

#endif
