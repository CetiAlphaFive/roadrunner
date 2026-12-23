// See rr_lapack.h.
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rconfig.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "rr_dense.h"
#include "rr_lapack.h"
#include "rr_mrrr.h"

namespace rr {

// n doubles that start on a 64-byte boundary. Some LAPACK libraries choose
// their code path by the alignment of the arrays they are given, and the last
// digits of the result follow; arrays from the general allocator fall on a
// different boundary from call to call. Everything a LAPACK routine reads or
// writes below is held in one of these, so that a call always gives the same
// result.
namespace {
struct Aligned {
  std::unique_ptr<double[]> store;  // not initialised
  double* p;
  explicit Aligned(std::size_t n) : store(new double[n + 8]), p(nullptr) {
    const std::uintptr_t a = reinterpret_cast<std::uintptr_t>(store.get());
    p = store.get() + ((64 - (a & 63)) & 63) / sizeof(double);
  }
};
}  // namespace

bool spd_factor(double* A, int n, double& rcond) {
  const char uplo = 'L', norm = '1';
  int info = 0;
  rcond = 0.0;
  std::vector<double> work((std::size_t)3 * n);
  std::vector<int> iwork(n);
  const double anorm =
    F77_CALL(dlansy)(&norm, &uplo, &n, A, &n, work.data() FCONE FCONE);
  if (!chol_lower(A, n)) return false;
  F77_CALL(dpocon)(&uplo, &n, A, &n, &anorm, &rcond, work.data(), iwork.data(),
                   &info FCONE);
  if (info != 0) rcond = 0.0;
  return true;
}

bool sym_eigvals(double* A, int n, double* vals, int nthreads) {
  if (n < 1) return true;
  int info = 0;
  const std::size_t m1 = n > 1 ? n - 1 : 1;
  Aligned d((std::size_t)n), e(m1);
  std::vector<double> tau(m1);
  tridiag(A, n, d.p, e.p, tau.data(), nthreads);
  F77_CALL(dsterf)(&n, d.p, e.p, &info);
  std::copy(d.p, d.p + n, vals);
  return info == 0;
}

// Rows from which the tridiagonal problem goes to dstevr (see below).
static const int kMrrrMin = 1000;

// Whether the columns of Z are of unit length and orthogonal to their
// neighbour (where a cluster of eigenvalues would show).
static bool orthonormal(const double* Z, int n) {
  for (int j = 0; j < n; ++j) {
    const double* zj = Z + (std::size_t)j * n;
    const double* zk = j + 1 < n ? zj + n : nullptr;
    double nn = 0.0, cross = 0.0;
    for (int i = 0; i < n; ++i) nn += zj[i] * zj[i];
    if (zk) for (int i = 0; i < n; ++i) cross += zj[i] * zk[i];
    if (!(std::fabs(nn - 1.0) < 1e-9) || !(std::fabs(cross) < 1e-9)) return false;
  }
  return true;
}

bool sym_eig(double* A, int n, double* vals, double* V, bool descending,
             int nthreads) {
  if (n < 1) return true;
  const char compz = 'I';
  int info = 0, lwork = -1, liwork = -1, iq = 0;
  double wq = 0.0;
  const std::size_t m1 = n > 1 ? n - 1 : 1;
  Aligned d((std::size_t)n), e(m1), Zb((std::size_t)n * n);
  std::vector<double> tau(m1);
  double* Z = Zb.p;
  tridiag(A, n, d.p, e.p, tau.data(), nthreads);
  // The tridiagonal problem. From kMrrrMin rows on, the method of multiple
  // relatively robust representations, whose cost grows as n^2:
  // divide and conquer (dstedc) grows as n^3 there, in matrix products that
  // run on one thread. Its eigenvectors are orthogonal to about 1e-12, not
  // 1e-15, which is checked. It runs on threads (rr::tridiag_eig); a failure
  // of the routine or of the check falls back on LAPACK's own driver for the
  // method (dstevr), and that on divide and conquer.
  bool done = false;
  if (n >= kMrrrMin) {
    Aligned w((std::size_t)n);
    done = tridiag_eig(d.p, e.p, n, w.p, Z, nthreads) && orthonormal(Z, n);
    if (done) std::copy(w.p, w.p + n, d.p);
  }
  if (!done && n >= kMrrrMin) {
    const char jobz = 'V', range = 'A';
    const double vl = 0.0, vu = 0.0, abstol = 0.0;
    const int il = 1, iu = n;
    int m = 0;
    Aligned d2((std::size_t)n), e2(m1), w((std::size_t)n);
    std::copy(d.p, d.p + n, d2.p);
    std::copy(e.p, e.p + m1, e2.p);
    std::vector<int> isuppz((std::size_t)2 * n);
    lwork = -1;
    liwork = -1;
    F77_CALL(dstevr)(&jobz, &range, const_cast<int*>(&n), d2.p, e2.p,
                     const_cast<double*>(&vl), const_cast<double*>(&vu),
                     const_cast<int*>(&il), const_cast<int*>(&iu),
                     const_cast<double*>(&abstol), &m, w.p, Z,
                     const_cast<int*>(&n), isuppz.data(), &wq, &lwork, &iq,
                     &liwork, &info FCONE FCONE);
    if (info == 0) {
      lwork = (int)wq;
      liwork = iq;
      Aligned work((std::size_t)std::max(lwork, 1));
      std::vector<int> iwork((std::size_t)std::max(liwork, 1));
      F77_CALL(dstevr)(&jobz, &range, const_cast<int*>(&n), d2.p, e2.p,
                       const_cast<double*>(&vl), const_cast<double*>(&vu),
                       const_cast<int*>(&il), const_cast<int*>(&iu),
                       const_cast<double*>(&abstol), &m, w.p, Z,
                       const_cast<int*>(&n), isuppz.data(), work.p, &lwork,
                       iwork.data(), &liwork, &info FCONE FCONE);
      done = info == 0 && m == n && orthonormal(Z, n);
      if (done) std::copy(w.p, w.p + n, d.p);
    }
  }
  if (!done) {
    lwork = -1;
    liwork = -1;
    F77_CALL(dstedc)(&compz, &n, d.p, e.p, Z, &n, &wq, &lwork, &iq,
                     &liwork, &info FCONE);
    if (info != 0) return false;
    lwork = (int)wq;
    liwork = iq;
    Aligned work((std::size_t)std::max(lwork, 1));
    std::vector<int> iwork((std::size_t)std::max(liwork, 1));
    F77_CALL(dstedc)(&compz, &n, d.p, e.p, Z, &n, work.p, &lwork,
                     iwork.data(), &liwork, &info FCONE);
    if (info != 0) return false;
  }
  apply_q(A, n, tau.data(), Z, n, V, descending, nthreads);
  if (descending) std::reverse_copy(d.p, d.p + n, vals);
  else std::copy(d.p, d.p + n, vals);
  return true;
}

}  // namespace rr
