// The one LAPACK routine sequence the package calls directly, kept in a
// translation unit of its own (R's LAPACK header and Armadillo's are not
// meant to be included together).
#ifndef ROADRUNNER_LAPACK_H
#define ROADRUNNER_LAPACK_H

namespace rr {

// Solves A X = B for a symmetric positive definite A (n x n, by columns;
// overwritten by its Cholesky factor) and B (n x nrhs; overwritten by X).
// rcond receives the estimated reciprocal condition number of A in the
// 1-norm. Returns false if A is not positive definite. Prints nothing and
// calls nothing of R, so it may run on a worker thread.
bool spd_solve(double* A, int n, double* B, int nrhs, double& rcond);

}  // namespace rr

#endif
