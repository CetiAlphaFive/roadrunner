// The LAPACK routine sequences the package calls directly, kept in a
// translation unit of its own (R's LAPACK header and Armadillo's are not
// meant to be included together).
#ifndef ROADRUNNER_LAPACK_H
#define ROADRUNNER_LAPACK_H

namespace rr {

// Cholesky factor and condition estimate of a symmetric positive definite A
// (n x n, by columns): the lower triangle is overwritten by the factor.
// rcond receives the estimated reciprocal condition number of A in the
// 1-norm. Returns false if A is not positive definite. The factor is the
// package's own (rr::chol_lower); the norm and the condition estimate are
// LAPACK's. Prints nothing and calls nothing of R, so it may run on a worker
// thread.
bool spd_factor(double* A, int n, double& rcond);

// Eigenvalues and eigenvectors of the symmetric A (n x n, by columns; the
// lower triangle is read and A is overwritten). vals (n) receives the eigenvalues and
// V (n x n) the eigenvectors by columns, in ascending order of the
// eigenvalues or, with descending set, in descending order. The reduction
// to tridiagonal form and the transformation of the eigenvectors back are
// the package's own threaded kernels (rr_dense.h); the tridiagonal problem
// in between is LAPACK's (see rr_mrrr.h, or dstedc for small problems and as
// the fallback), on arrays of a fixed alignment so that the result does not
// change from call to call. Returns false if LAPACK reports a failure. Call
// from the main thread.
bool sym_eig(double* A, int n, double* vals, double* V, bool descending,
             int nthreads);

// The eigenvalues alone (ascending, into vals), with the same reduction and
// LAPACK's dsterf: about a third of the work of sym_eig.
bool sym_eigvals(double* A, int n, double* vals, int nthreads);

}  // namespace rr

#endif
