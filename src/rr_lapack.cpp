// See rr_lapack.h.
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rconfig.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif

#include <cstddef>
#include <vector>

#include "rr_lapack.h"

namespace rr {

bool spd_solve(double* A, int n, double* B, int nrhs, double& rcond) {
  const char uplo = 'L', norm = '1';
  int info = 0;
  rcond = 0.0;
  std::vector<double> work((std::size_t)3 * n);
  std::vector<int> iwork(n);
  const double anorm =
    F77_CALL(dlansy)(&norm, &uplo, &n, A, &n, work.data() FCONE FCONE);
  F77_CALL(dpotrf)(&uplo, &n, A, &n, &info FCONE);
  if (info != 0) return false;
  F77_CALL(dpotrs)(&uplo, &n, &nrhs, A, &n, B, &n, &info FCONE);
  if (info != 0) return false;
  F77_CALL(dpocon)(&uplo, &n, A, &n, &anorm, &rcond, work.data(), iwork.data(),
                   &info FCONE);
  if (info != 0) rcond = 0.0;
  return true;
}

}  // namespace rr
