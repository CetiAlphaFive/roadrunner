#ifndef ROADRUNNER_MRRR_H
#define ROADRUNNER_MRRR_H

namespace rr {

// All eigenvalues (ascending, into w) and eigenvectors (into the columns of
// Z, n x n) of the symmetric tridiagonal matrix with diagonal d (n) and
// subdiagonal e (n - 1), by LAPACK's method of multiple relatively robust
// representations (dstemr). The eigenvectors, most of the work, are computed
// a range at a time on threads, all from the same representation, which is
// what keeps the vectors of different ranges orthogonal. The ranges depend on
// the matrix only, so the result does not depend on the thread count. Returns false if
// LAPACK reports a failure or the matrix would need rescaling first; the
// caller should check the vectors.
bool tridiag_eig(const double* d, const double* e, int n, double* w, double* Z, int nthreads);

}  // namespace rr

#endif
