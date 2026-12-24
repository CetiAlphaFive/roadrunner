// The eigenvectors of a tridiagonal matrix on threads: see rr_mrrr.h.
//
// This file declares the two LAPACK routines it calls itself: the prototypes
// in R's Lapack.h are those of an older LAPACK, with other arguments, than
// the one R has shipped for years. dstemr, which R's eigen() relies on, calls
// both of them, so every LAPACK that serves R has them.
#include <RcppParallel.h>
#include <Rconfig.h>
#include <R_ext/RS.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "rr_fpenv.h"
#include "rr_mrrr.h"

extern "C" {
void F77_NAME(dlarre)(const char* range, const int* n, double* vl, double* vu, const int* il,
                      const int* iu, double* d, double* e, double* e2, const double* rtol1,
                      const double* rtol2, const double* spltol, int* nsplit, int* isplit,
                      int* m, double* w, double* werr, double* wgap, int* iblock, int* indexw,
                      double* gers, double* pivmin, double* work, int* iwork,
                      int* info, std::size_t range_len);
void F77_NAME(dlarrv)(const int* n, const double* vl, const double* vu, double* d, double* l,
                      const double* pivmin, const int* isplit, const int* m, const int* dol,
                      const int* dou, const double* minrgp, const double* rtol1,
                      const double* rtol2, double* w, double* werr, double* wgap,
                      const int* iblock, const int* indexw, const double* gers, double* z,
                      const int* ldz, int* isuppz, double* work, int* iwork, int* info);
}

namespace rr {

namespace {

// What dlarre leaves behind: the root representation (d, e) with its
// eigenvalues, from which any part of the eigenvectors can be computed.
struct Root {
  std::vector<double> d, e, w, werr, wgap, gers;
  std::vector<int> isplit, iblock, indexw;
  double vl, vu, pivmin, rtol1, rtol2;
};

// dlarrv's own criterion: two neighbouring eigenvalues whose gap is at least
// this large relative to their size belong to different clusters.
const double kMinRelGap = 1.0e-3;

// The eigenvectors of the eigenvalues cut[t], ..., cut[t+1] - 1 in task t.
// dlarrv is given these eigenvalues only, as it is when a caller of dstemr
// asks for a part of the spectrum, on copies of what it changes.
struct RangeWorker : public RcppParallel::Worker {
  const Root& root;
  const int n;
  const std::vector<int>& cut;
  double* w;
  double* Z;
  std::vector<int>& info;
  const FpEnv fpenv;

  RangeWorker(const Root& root_, int n_, const std::vector<int>& cut_, double* w_, double* Z_,
              std::vector<int>& info_)
      : root(root_), n(n_), cut(cut_), w(w_), Z(Z_), info(info_) {}

  void operator()(std::size_t t0, std::size_t t1) {
    fpenv.apply();
    const std::size_t N = (std::size_t)n;
    std::vector<double> work(12 * N);
    std::vector<int> iwork(7 * N);
    for (std::size_t t = t0; t < t1; ++t) {
      const int c0 = cut[t], c1 = cut[t + 1], m = c1 - c0, one = 1;
      auto part = [&](const std::vector<double>& x) {
        return std::vector<double>(x.begin() + c0, x.begin() + c1);
      };
      std::vector<double> d(root.d), e(root.e), we(part(root.w)), werr(part(root.werr)),
        wgap(part(root.wgap));
      std::vector<int> isuppz((std::size_t)2 * m);
      F77_CALL(dlarrv)(&n, &root.vl, &root.vu, d.data(), e.data(), &root.pivmin,
                       root.isplit.data(), &m, &one, &m, &kMinRelGap, &root.rtol1, &root.rtol2,
                       we.data(), werr.data(), wgap.data(), root.iblock.data() + c0,
                       root.indexw.data() + c0, root.gers.data(), Z + N * c0, &n,
                       isuppz.data(), work.data(), iwork.data(), &info[t]);
      if (info[t] == 0) std::copy(we.begin(), we.end(), w + c0);
    }
  }
};

}  // namespace

bool tridiag_eig(const double* d, const double* e, int n, double* w, double* Z, int nthreads) {
  if (n < 2) return false;
  double norm = 0.0;
  for (int i = 0; i < n; ++i) norm = std::max(norm, std::fabs(d[i]));
  for (int i = 0; i + 1 < n; ++i) norm = std::max(norm, std::fabs(e[i]));
  if (!(norm > 1e-100) || !(norm < 1e100)) return false;  // dstemr would rescale

  // As dstemr does it, for all eigenvalues and eigenvectors.
  const std::size_t N = (std::size_t)n;
  Root r;
  r.d.assign(d, d + n);
  r.e.assign(e, e + n - 1);
  r.e.push_back(0.0);
  std::vector<double> e2(N), work(6 * N);
  for (int i = 0; i + 1 < n; ++i) e2[i] = e[i] * e[i];
  r.w.resize(N);
  r.werr.resize(N);
  r.wgap.resize(N);
  r.gers.resize(2 * N);
  r.isplit.resize(N);
  r.iblock.resize(N);
  r.indexw.resize(N);
  std::vector<int> iwork(5 * N);
  const double eps = std::numeric_limits<double>::epsilon();  // LAPACK's 'Precision'
  r.rtol1 = std::sqrt(eps);
  r.rtol2 = std::max(std::sqrt(eps) * 5.0e-3, 4.0 * eps);
  const double spltol = -eps;
  const char range = 'A';
  const int il = 1, iu = n;
  int nsplit = 0, m = 0, info = 0;
  r.vl = r.vu = r.pivmin = 0.0;
  F77_CALL(dlarre)(&range, &n, &r.vl, &r.vu, &il, &iu, r.d.data(), r.e.data(), e2.data(),
                   &r.rtol1, &r.rtol2, &spltol, &nsplit, r.isplit.data(), &m, r.w.data(),
                   r.werr.data(), r.wgap.data(), r.iblock.data(), r.indexw.data(),
                   r.gers.data(), &r.pivmin, work.data(), iwork.data(), &info, 1);
  if (info != 0 || m != n) return false;

  // The spectrum cut into ranges, the same for every thread count. A cluster
  // of eigenvalues must not be cut: its vectors are orthogonal only if they
  // come from one representation. So a cut is made at the widest relative gap
  // around the place wanted, and only if that is clearly wide enough.
  const int want = std::min(32, n / 32), window = n / std::max(1, 2 * want) - 1;
  std::vector<int> cut(1, 0);
  for (int t = 1; t < want; ++t) {
    const int mid = (int)((double)n * t / want);
    double widest = 2.0 * kMinRelGap;
    int at = -1;
    for (int i = std::max(1, mid - window); i <= std::min(n - 1, mid + window); ++i) {
      if (r.iblock[i] != r.iblock[i - 1]) {  // a new block of the matrix
        at = i;
        break;
      }
      const double gap = (r.w[i] - r.werr[i]) - (r.w[i - 1] + r.werr[i - 1]);
      const double rel = gap / std::max(std::fabs(r.w[i]), std::fabs(r.w[i - 1]));
      if (rel > widest) {
        widest = rel;
        at = i;
      }
    }
    if (at > cut.back()) cut.push_back(at);
  }
  cut.push_back(n);
  const int tasks = (int)cut.size() - 1;
  std::vector<int> failed(tasks, 0);
  RangeWorker worker(r, n, cut, w, Z, failed);
  if (nthreads == 1 || tasks == 1) worker(0, tasks);
  else RcppParallel::parallelFor(0, tasks, worker, 1, nthreads);
  for (int f : failed) if (f != 0) return false;

  // Ascending within each block of a matrix that splits; now over all.
  if (!std::is_sorted(w, w + n)) {
    for (int i = 0; i < n; ++i) if (std::isnan(w[i])) return false;
    std::vector<int> ord(N);
    for (int i = 0; i < n; ++i) ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return w[a] < w[b]; });
    const std::vector<double> w0(w, w + n), Z0(Z, Z + N * N);
    for (int i = 0; i < n; ++i) {
      w[i] = w0[ord[i]];
      std::copy(Z0.begin() + N * ord[i], Z0.begin() + N * (ord[i] + 1), Z + N * i);
    }
  }
  return true;
}

}  // namespace rr
