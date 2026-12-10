// src/lda.cpp
//
// Linear and quadratic discriminant analysis with plug-in (moment) estimates,
// following Venables & Ripley (2002, ch. 12) and Ripley (1996, ch. 2).
//
// Every floating-point kernel here is a plain loop over column-major storage
// with a fixed operation order; nothing calls BLAS or LAPACK. Vendor BLAS
// libraries may change the last bits of a result with memory alignment or
// with their own threading, and their thread start-up dominates problems of
// this size. Plain loops keep fits and predictions bitwise reproducible from
// run to run and across `nthreads`.
//
// No R API is touched inside a parallel region: inputs are read into raw
// pointers on the main thread, workers write into preallocated slots, and
// every status code is turned into an R condition by the R caller.

#include <Rcpp.h>
#include <RcppParallel.h>
#include "rr_fpenv.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>
// [[Rcpp::depends(RcppParallel)]]

namespace {

// Rows per prediction block. Blocks are the unit of parallel work, and the
// serial path walks the same blocks, so every row sees the same arithmetic.
const int kBlock = 128;

// Dot product with four interleaved partial sums, combined in a fixed order.
inline double dot4(const double* a, const double* b, std::size_t n) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4) {
    s0 += a[i] * b[i];
    s1 += a[i + 1] * b[i + 1];
    s2 += a[i + 2] * b[i + 2];
    s3 += a[i + 3] * b[i + 3];
  }
  for (; i < n; ++i) s0 += a[i] * b[i];
  return (s0 + s1) + (s2 + s3);
}

// dot4(a, b_c, n) for four vectors b_0..b_3 at once. Each result is summed
// exactly as dot4() sums it (same partial sums, same order); interleaving
// the four only gives the processor independent chains to overlap.
inline void dot4x4(const double* a, const double* b0, const double* b1,
                   const double* b2, const double* b3, std::size_t n, double* out) {
  double p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0;
  double q0 = 0.0, q1 = 0.0, q2 = 0.0, q3 = 0.0;
  double r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
  double t0 = 0.0, t1 = 0.0, t2 = 0.0, t3 = 0.0;
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4) {
    const double a0 = a[i], a1 = a[i + 1], a2 = a[i + 2], a3 = a[i + 3];
    p0 += a0 * b0[i]; p1 += a1 * b0[i + 1]; p2 += a2 * b0[i + 2]; p3 += a3 * b0[i + 3];
    q0 += a0 * b1[i]; q1 += a1 * b1[i + 1]; q2 += a2 * b1[i + 2]; q3 += a3 * b1[i + 3];
    r0 += a0 * b2[i]; r1 += a1 * b2[i + 1]; r2 += a2 * b2[i + 2]; r3 += a3 * b2[i + 3];
    t0 += a0 * b3[i]; t1 += a1 * b3[i + 1]; t2 += a2 * b3[i + 2]; t3 += a3 * b3[i + 3];
  }
  for (; i < n; ++i) {
    p0 += a[i] * b0[i];
    q0 += a[i] * b1[i];
    r0 += a[i] * b2[i];
    t0 += a[i] * b3[i];
  }
  out[0] = (p0 + p1) + (p2 + p3);
  out[1] = (q0 + q1) + (q2 + q3);
  out[2] = (r0 + r1) + (r2 + r3);
  out[3] = (t0 + t1) + (t2 + t3);
}

// dot4(b_u, b_u, n) for four vectors at once, each summed exactly as dot4().
inline void selfdot4x4(const double* b0, const double* b1, const double* b2,
                       const double* b3, std::size_t n, double* out) {
  double p0 = 0.0, p1 = 0.0, p2 = 0.0, p3 = 0.0;
  double q0 = 0.0, q1 = 0.0, q2 = 0.0, q3 = 0.0;
  double r0 = 0.0, r1 = 0.0, r2 = 0.0, r3 = 0.0;
  double t0 = 0.0, t1 = 0.0, t2 = 0.0, t3 = 0.0;
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4) {
    p0 += b0[i] * b0[i]; p1 += b0[i + 1] * b0[i + 1]; p2 += b0[i + 2] * b0[i + 2]; p3 += b0[i + 3] * b0[i + 3];
    q0 += b1[i] * b1[i]; q1 += b1[i + 1] * b1[i + 1]; q2 += b1[i + 2] * b1[i + 2]; q3 += b1[i + 3] * b1[i + 3];
    r0 += b2[i] * b2[i]; r1 += b2[i + 1] * b2[i + 1]; r2 += b2[i + 2] * b2[i + 2]; r3 += b2[i + 3] * b2[i + 3];
    t0 += b3[i] * b3[i]; t1 += b3[i + 1] * b3[i + 1]; t2 += b3[i + 2] * b3[i + 2]; t3 += b3[i + 3] * b3[i + 3];
  }
  for (; i < n; ++i) {
    p0 += b0[i] * b0[i];
    q0 += b1[i] * b1[i];
    r0 += b2[i] * b2[i];
    t0 += b3[i] * b3[i];
  }
  out[0] = (p0 + p1) + (p2 + p3);
  out[1] = (q0 + q1) + (q2 + q3);
  out[2] = (r0 + r1) + (r2 + r3);
  out[3] = (t0 + t1) + (t2 + t3);
}

// Squared norms (dot4 of each column with itself) of the c columns of the
// m x c column-major matrix A, four columns at a time.
void col_sumsq(const double* A, std::size_t m, int c, double* out) {
  int j = 0;
  for (; j + 4 <= c; j += 4)
    selfdot4x4(A + j * m, A + (j + 1) * m, A + (j + 2) * m, A + (j + 3) * m, m, out + j);
  for (; j < c; ++j) out[j] = dot4(A + j * m, A + j * m, m);
}

// Per-class means of the rows of x (n x p, column-major); y holds 0-based
// class indices. Returns a K x p column-major matrix.
std::vector<double> class_means(const double* x, int n, int p, const int* y,
                                int K, const std::vector<int>& counts) {
  std::vector<double> M(static_cast<std::size_t>(K) * p, 0.0);
  // Four columns per pass over the rows: each class sum still adds its rows
  // in row order, but the four sums are independent of one another.
  int j = 0;
  for (; j + 4 <= p; j += 4) {
    const double* x0 = x + static_cast<std::size_t>(j) * n;
    const double* x1 = x0 + n;
    const double* x2 = x1 + n;
    const double* x3 = x2 + n;
    double* m0 = M.data() + static_cast<std::size_t>(j) * K;
    double* m1 = m0 + K;
    double* m2 = m1 + K;
    double* m3 = m2 + K;
    for (int i = 0; i < n; ++i) {
      const int g = y[i];
      m0[g] += x0[i];
      m1[g] += x1[i];
      m2[g] += x2[i];
      m3[g] += x3[i];
    }
  }
  for (; j < p; ++j) {
    const double* xj = x + static_cast<std::size_t>(j) * n;
    double* mj = M.data() + static_cast<std::size_t>(j) * K;
    for (int i = 0; i < n; ++i) mj[y[i]] += xj[i];
  }
  for (j = 0; j < p; ++j) {
    double* mj = M.data() + static_cast<std::size_t>(j) * K;
    for (int g = 0; g < K; ++g) mj[g] /= counts[g];
  }
  return M;
}

// Applies the reflector I - tau v v' held in column k of A (v[k] = 1, the
// rest below the diagonal) to the trailing columns k+1 .. c-1. The columns
// are split into fixed units: groups of four from column k+1 on, then the
// remaining columns one by one. Each column receives the same arithmetic in
// the same order whichever unit, thread or batch it is in.
struct ReflectorUpdate : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  double* A;
  int m, c, k;
  double tau;
  int n4;   // number of four-column units

  ReflectorUpdate(double* A_, int m_, int c_, int k_, double tau_)
    : A(A_), m(m_), c(c_), k(k_), tau(tau_), n4((c_ - k_ - 1) / 4) {}

  int units() const { return n4 + (c - k - 1 - 4 * n4); }

  void unit(int u) {
    const double* ak = A + static_cast<std::size_t>(k) * m;
    const std::size_t len = static_cast<std::size_t>(m - k - 1);
    if (u < n4) {
      const int j = k + 1 + 4 * u;
      double* aj[4];
      for (int t = 0; t < 4; ++t) aj[t] = A + static_cast<std::size_t>(j + t) * m;
      double d[4];
      dot4x4(ak + k + 1, aj[0] + k + 1, aj[1] + k + 1, aj[2] + k + 1, aj[3] + k + 1, len, d);
      double sv[4];
      for (int t = 0; t < 4; ++t) {
        sv[t] = tau * (aj[t][k] + d[t]);
        aj[t][k] -= sv[t];
      }
      double* a0 = aj[0];
      double* a1 = aj[1];
      double* a2 = aj[2];
      double* a3 = aj[3];
      for (int i = k + 1; i < m; ++i) {
        const double v = ak[i];
        a0[i] -= sv[0] * v;
        a1[i] -= sv[1] * v;
        a2[i] -= sv[2] * v;
        a3[i] -= sv[3] * v;
      }
    } else {
      double* aj = A + static_cast<std::size_t>(k + 1 + 4 * n4 + (u - n4)) * m;
      double s = tau * (aj[k] + dot4(ak + k + 1, aj + k + 1, len));
      aj[k] -= s;
      for (int i = k + 1; i < m; ++i) aj[i] -= s * ak[i];
    }
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t u = begin; u < end; ++u) unit(static_cast<int>(u));
  }
};

// A reflector step is spread over threads only when its trailing block
// (rows x columns) has at least this many entries.
const double kParallelStep = 1.5e5;

// In-place Householder QR (no pivoting) of the m x c column-major matrix A.
// On return the upper triangle of the leading min(m, c) rows holds R.
//
// Rank rule (used when `rank_tol > 0`): before reducing column k, the norm of
// its unreduced part is compared with `rank_tol` times `norm0[k]`, the norm of
// the column as passed in; a column at or below that (or with norm0 == 0) is
// rank deficient and its index is returned. Returns -1 otherwise.
//
// With nthreads > 1, large reflector steps update their trailing columns in
// parallel; the result is the same as with one thread.
int householder_qr(double* A, int m, int c, double rank_tol,
                   const double* norm0, int nthreads = 1) {
  const int kmax = std::min(m, c);
  for (int k = 0; k < kmax; ++k) {
    double* ak = A + static_cast<std::size_t>(k) * m;
    const double nrm = std::sqrt(dot4(ak + k, ak + k, m - k));
    if (rank_tol > 0.0 && (norm0[k] == 0.0 || nrm <= rank_tol * norm0[k]))
      return k;
    if (nrm == 0.0) continue;                 // zero column: R[k, k] = 0
    const double alpha = ak[k];
    const double beta = (alpha >= 0.0) ? -nrm : nrm;
    const double denom = alpha - beta;        // |denom| = |alpha| + nrm > 0
    for (int i = k + 1; i < m; ++i) ak[i] /= denom;
    const double tau = (beta - alpha) / beta;
    ak[k] = beta;
    ReflectorUpdate upd(A, m, c, k, tau);
    const int units = upd.units();
    const int nw = nthreads < units ? nthreads : units;
    if (nw > 1 && static_cast<double>(m - k - 1) * (c - k - 1) >= kParallelStep) {
      RcppParallel::parallelFor(0, units, upd, 1, nw);
    } else {
      upd(0, units);
    }
  }
  return -1;
}

// Inverse of the r x r upper-triangular matrix held in the leading r x r
// block of R (leading dimension ldr). Output is r x r column-major, upper
// triangular. Returns false if a diagonal entry is zero.
bool upper_inverse(const double* R, int ldr, int r, double* Ri) {
  std::fill(Ri, Ri + static_cast<std::size_t>(r) * r, 0.0);
  for (int k = 0; k < r; ++k) {
    const double rkk = R[k + static_cast<std::size_t>(k) * ldr];
    if (rkk == 0.0) return false;
    double* rik = Ri + static_cast<std::size_t>(k) * r;
    rik[k] = 1.0 / rkk;
    for (int i = k - 1; i >= 0; --i) {
      double s = 0.0;
      for (int l = i + 1; l <= k; ++l)
        s += R[i + static_cast<std::size_t>(l) * ldr] * rik[l];
      rik[i] = -s / R[i + static_cast<std::size_t>(i) * ldr];
    }
  }
  return true;
}

// One-sided (Hestenes) Jacobi: rotates the columns of the m x c column-major
// matrix G until they are mutually orthogonal, accumulating the rotations in
// V (c x c). On return G holds G0 V, whose column norms are the singular
// values of G0.
void jacobi_columns(double* G, int m, int c, double* V) {
  std::fill(V, V + static_cast<std::size_t>(c) * c, 0.0);
  for (int k = 0; k < c; ++k) V[k + static_cast<std::size_t>(k) * c] = 1.0;
  const double eps = DBL_EPSILON;
  for (int sweep = 0; sweep < 80; ++sweep) {
    bool rotated = false;
    for (int i = 0; i < c - 1; ++i) {
      double* gi = G + static_cast<std::size_t>(i) * m;
      double* vi = V + static_cast<std::size_t>(i) * c;
      for (int j = i + 1; j < c; ++j) {
        double* gj = G + static_cast<std::size_t>(j) * m;
        const double a = dot4(gi, gi, m);
        const double b = dot4(gj, gj, m);
        const double cc = dot4(gi, gj, m);
        if (a == 0.0 || b == 0.0) continue;
        if (std::fabs(cc) <= eps * std::sqrt(a) * std::sqrt(b)) continue;
        rotated = true;
        const double zeta = (b - a) / (2.0 * cc);
        const double t = (zeta >= 0.0 ? 1.0 : -1.0) /
          (std::fabs(zeta) + std::sqrt(1.0 + zeta * zeta));
        const double cs = 1.0 / std::sqrt(1.0 + t * t);
        const double sn = cs * t;
        for (int l = 0; l < m; ++l) {
          const double u = gi[l], w = gj[l];
          gi[l] = cs * u - sn * w;
          gj[l] = sn * u + cs * w;
        }
        double* vj = V + static_cast<std::size_t>(j) * c;
        for (int l = 0; l < c; ++l) {
          const double u = vi[l], w = vj[l];
          vi[l] = cs * u - sn * w;
          vj[l] = sn * u + cs * w;
        }
      }
    }
    if (!rotated) break;
  }
}

// Singular values (descending) and right singular vectors of the m x c
// column-major matrix G. Returns s = min(m, c) values in `d` and the matching
// unit vectors as the columns of `W` (c x s). Vectors whose singular value is
// zero are left as zero columns; callers only use those with d > 0.
void right_svd(const double* G, int m, int c, std::vector<double>& d,
               std::vector<double>& W) {
  const int s = std::min(m, c);
  std::vector<double> dd, WW;
  if (m >= c) {
    std::vector<double> A(G, G + static_cast<std::size_t>(m) * c);
    std::vector<double> V(static_cast<std::size_t>(c) * c);
    jacobi_columns(A.data(), m, c, V.data());
    dd.resize(c);
    for (int k = 0; k < c; ++k) {
      const double* ak = A.data() + static_cast<std::size_t>(k) * m;
      dd[k] = std::sqrt(dot4(ak, ak, m));
    }
    WW.swap(V);
  } else {
    // Wide G: rotate the m columns of G' (c x m); the rotated columns are the
    // right singular vectors of G scaled by the singular values.
    std::vector<double> A(static_cast<std::size_t>(c) * m);
    for (int i = 0; i < m; ++i)
      for (int j = 0; j < c; ++j)
        A[j + static_cast<std::size_t>(i) * c] = G[i + static_cast<std::size_t>(j) * m];
    std::vector<double> U(static_cast<std::size_t>(m) * m);
    jacobi_columns(A.data(), c, m, U.data());
    dd.resize(m);
    WW.assign(static_cast<std::size_t>(c) * m, 0.0);
    for (int k = 0; k < m; ++k) {
      const double* ak = A.data() + static_cast<std::size_t>(k) * c;
      dd[k] = std::sqrt(dot4(ak, ak, c));
      if (dd[k] > 0.0)
        for (int j = 0; j < c; ++j) WW[j + static_cast<std::size_t>(k) * c] = ak[j] / dd[k];
    }
  }
  // Order by decreasing singular value; ties keep their original order.
  const int ncol = static_cast<int>(dd.size());
  std::vector<int> ord(ncol);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(),
                   [&dd](int u, int v) { return dd[u] > dd[v]; });
  d.assign(s, 0.0);
  W.assign(static_cast<std::size_t>(c) * s, 0.0);
  for (int k = 0; k < s; ++k) {
    d[k] = dd[ord[k]];
    std::copy(WW.begin() + static_cast<std::size_t>(ord[k]) * c,
              WW.begin() + static_cast<std::size_t>(ord[k] + 1) * c,
              W.begin() + static_cast<std::size_t>(k) * c);
  }
}

// Softmax of the K scores of one row, written with stride n into post; `na`
// (R's NA, read on the main thread) marks a row whose scores are not finite.
inline void softmax_row(const double* score, int K, double* post, std::size_t n,
                        double na) {
  double mx = -INFINITY;
  for (int g = 0; g < K; ++g) if (score[g] > mx) mx = score[g];
  if (!std::isfinite(mx)) {
    for (int g = 0; g < K; ++g) post[g * n] = na;
    return;
  }
  double tot = 0.0;
  for (int g = 0; g < K; ++g) {
    const double e = std::exp(score[g] - mx);
    post[g * n] = e;
    tot += e;
  }
  for (int g = 0; g < K; ++g) post[g * n] /= tot;
}

bool all_finite(const double* x, std::size_t len) {
  for (std::size_t i = 0; i < len; ++i)
    if (!std::isfinite(x[i])) return false;
  return true;
}

int resolve_workers(int nthreads, int nblocks) {
  int w = nthreads < 1 ? 1 : nthreads;
  return w > nblocks ? nblocks : w;
}

// ---------------------------------------------------------------- lda ----

struct LdaPredictWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const double* x;
  std::size_t n;
  int p, q, K;
  const double* xbar;
  const double* S;       // p x q
  const double* zm;      // K x q
  const double* logprior;
  double* post;          // n x K
  double na;

  LdaPredictWorker(const double* x_, std::size_t n_, int p_, int q_, int K_,
                   const double* xbar_, const double* S_, const double* zm_,
                   const double* lp_, double* post_, double na_)
    : x(x_), n(n_), p(p_), q(q_), K(K_), xbar(xbar_), S(S_), zm(zm_),
      logprior(lp_), post(post_), na(na_) {}

  void block(std::size_t b) {
    const std::size_t r0 = b * kBlock;
    const int bs = static_cast<int>(std::min<std::size_t>(kBlock, n - r0));
    std::vector<double> Zbuf(static_cast<std::size_t>(bs) * (q > 0 ? q : 1), 0.0);
    std::vector<double> scorebuf(K);
    double* Z = Zbuf.data();
    double* score = scorebuf.data();
    for (int k = 0; k < q; ++k) {
      double* zk = Z + static_cast<std::size_t>(k) * bs;
      for (int j = 0; j < p; ++j) {
        const double s = S[j + static_cast<std::size_t>(k) * p];
        const double xb = xbar[j];
        const double* xj = x + static_cast<std::size_t>(j) * n + r0;
        for (int i = 0; i < bs; ++i) zk[i] += (xj[i] - xb) * s;
      }
    }
    for (int i = 0; i < bs; ++i) {
      for (int g = 0; g < K; ++g) {
        double dist = 0.0;
        for (int k = 0; k < q; ++k) {
          const double e = Z[i + static_cast<std::size_t>(k) * bs] - zm[g + static_cast<std::size_t>(k) * K];
          dist += e * e;
        }
        score[g] = -0.5 * dist + logprior[g];
      }
      softmax_row(score, K, post + r0 + i, n, na);
    }
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t b = begin; b < end; ++b) block(b);
  }
};

// ---------------------------------------------------------------- qda ----

// Rows per register tile in the qda prediction kernel.
const int kTile = 16;

// For kTile rows of D (stride 1 within a column, column stride ld), sets
// dist[l] to the squared norm of row l times the p x p upper-triangular
// matrix S. The accumulators of one output column stay in registers while
// the column's entries are summed in index order.
inline void tri_norm2_tile(const double* D, int ld, const double* S, int p, double* dist) {
  double out[kTile];
  for (int l = 0; l < kTile; ++l) out[l] = 0.0;
  for (int k = 0; k < p; ++k) {
    const double* sk = S + static_cast<std::size_t>(k) * p;
    double acc[kTile];
    for (int l = 0; l < kTile; ++l) acc[l] = 0.0;
    for (int j = 0; j <= k; ++j) {
      const double c = sk[j];
      const double* dj = D + static_cast<std::size_t>(j) * ld;
      for (int l = 0; l < kTile; ++l) acc[l] += dj[l] * c;
    }
    for (int l = 0; l < kTile; ++l) out[l] += acc[l] * acc[l];
  }
  for (int l = 0; l < kTile; ++l) dist[l] = out[l];
}

struct QdaFitWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  double* work;                         // per-class centred blocks, stacked
  const std::vector<std::size_t>& off;  // offset of class g in work
  const std::vector<int>& counts;
  int p;
  double rank_tol;
  double* scaling;                      // p x p x K
  double* ldet;                         // K
  int* bad;                             // K: 0 ok, 1 rank deficient

  QdaFitWorker(double* work_, const std::vector<std::size_t>& off_,
               const std::vector<int>& counts_, int p_, double rank_tol_,
               double* scaling_, double* ldet_, int* bad_)
    : work(work_), off(off_), counts(counts_), p(p_), rank_tol(rank_tol_),
      scaling(scaling_), ldet(ldet_), bad(bad_) {}

  void fit_class(int g) {
    const int m = counts[g];
    double* A = work + off[g];
    std::vector<double> norm0(p);
    col_sumsq(A, m, p, norm0.data());
    for (int j = 0; j < p; ++j) norm0[j] = std::sqrt(norm0[j]);
    if (householder_qr(A, m, p, rank_tol, norm0.data()) >= 0) {
      bad[g] = 1;
      return;
    }
    double* Sg = scaling + static_cast<std::size_t>(g) * p * p;
    if (!upper_inverse(A, m, p, Sg)) {
      bad[g] = 1;
      return;
    }
    double ld = 0.0;
    for (int k = 0; k < p; ++k) ld += std::log(std::fabs(A[k + static_cast<std::size_t>(k) * m]));
    ldet[g] = ld;
    bad[g] = 0;
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t g = begin; g < end; ++g) fit_class(static_cast<int>(g));
  }
};

struct QdaPredictWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const double* x;
  std::size_t n;
  int p, K;
  const double* means;    // K x p
  const double* scaling;  // p x p x K
  const double* ldet;     // K: half log-determinants
  const double* logprior;
  double* post;           // n x K
  double na;

  QdaPredictWorker(const double* x_, std::size_t n_, int p_, int K_,
                   const double* means_, const double* scaling_,
                   const double* ldet_, const double* lp_, double* post_,
                   double na_)
    : x(x_), n(n_), p(p_), K(K_), means(means_), scaling(scaling_),
      ldet(ldet_), logprior(lp_), post(post_), na(na_) {}

  void block(std::size_t b) {
    const std::size_t r0 = b * kBlock;
    const int bs = static_cast<int>(std::min<std::size_t>(kBlock, n - r0));
    const int bp = (bs + kTile - 1) / kTile * kTile;  // padded to whole tiles
    std::vector<double> Dbuf(static_cast<std::size_t>(bp) * p, 0.0);
    std::vector<double> distbuf(bp), scorebuf(static_cast<std::size_t>(bs) * K);
    double* D = Dbuf.data();
    double* dist = distbuf.data();
    double* score = scorebuf.data();
    for (int g = 0; g < K; ++g) {
      for (int j = 0; j < p; ++j) {
        const double mg = means[g + static_cast<std::size_t>(j) * K];
        const double* xj = x + static_cast<std::size_t>(j) * n + r0;
        double* dj = D + static_cast<std::size_t>(j) * bp;
        for (int i = 0; i < bs; ++i) dj[i] = xj[i] - mg;
      }
      const double* Sg = scaling + static_cast<std::size_t>(g) * p * p;
      for (int t = 0; t < bp; t += kTile)
        tri_norm2_tile(D + t, bp, Sg, p, dist + t);
      const double off = logprior[g] - ldet[g];
      for (int i = 0; i < bs; ++i)
        score[static_cast<std::size_t>(i) * K + g] = -0.5 * dist[i] + off;
    }
    for (int i = 0; i < bs; ++i)
      softmax_row(score + static_cast<std::size_t>(i) * K, K, post + r0 + i, n, na);
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t b = begin; b < end; ++b) block(b);
  }
};

// Runs worker over the row blocks; in parallel only when the total work
// (rows times multiply-adds per row) pays for starting the threads. Either
// way each block runs the same code, so the result is the same.
template <typename W>
void run_blocks(W& worker, std::size_t n, int nthreads, double work_per_row) {
  const std::size_t nblocks = (n + kBlock - 1) / kBlock;
  const int nw = resolve_workers(nthreads, static_cast<int>(nblocks));
  if (nw <= 1 || static_cast<double>(n) * work_per_row < 5e5) {
    worker(0, nblocks);
  } else {
    RcppParallel::parallelFor(0, nblocks, worker, 1, nw);
  }
}

}  // namespace

// Fit. `y` holds 0-based class indices (every class non-empty). Status codes:
// 0 ok, 1 non-finite value in x, 2 predictors constant within groups (their
// 1-based indices in `bad`).
// [[Rcpp::export(rng = false)]]
Rcpp::List lda_fit_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector y, int K,
                       Rcpp::NumericVector prior, double tol, int nthreads) {
  const int n = x.nrow(), p = x.ncol();
  const double* xp = REAL(x);
  const int* yp = INTEGER(y);
  if (!all_finite(xp, static_cast<std::size_t>(n) * p))
    return Rcpp::List::create(Rcpp::Named("status") = 1);
  std::vector<int> counts(K, 0);
  for (int i = 0; i < n; ++i) ++counts[yp[i]];
  std::vector<double> M = class_means(xp, n, p, yp, K, counts);

  // Within-class centred data and the within-class sd of each predictor (divisor n - 1).
  std::vector<double> A(static_cast<std::size_t>(n) * p);
  std::vector<double> f1(p);
  std::vector<int> bad;
  for (int j = 0; j < p; ++j) {
    const double* xj = xp + static_cast<std::size_t>(j) * n;
    const double* mj = M.data() + static_cast<std::size_t>(j) * K;
    double* aj = A.data() + static_cast<std::size_t>(j) * n;
    for (int i = 0; i < n; ++i) aj[i] = xj[i] - mj[yp[i]];
  }
  col_sumsq(A.data(), n, p, f1.data());
  for (int j = 0; j < p; ++j) {
    f1[j] = std::sqrt(f1[j] / (n - 1));
    if (f1[j] < tol) bad.push_back(j + 1);
  }
  if (!bad.empty())
    return Rcpp::List::create(Rcpp::Named("status") = 2,
                              Rcpp::Named("bad") = Rcpp::wrap(bad));

  // Scale to unit within-class sd and by 1 / sqrt(n - K): Xs' Xs is then the
  // pooled within-class correlation matrix.
  const double rs = 1.0 / std::sqrt(static_cast<double>(n - K));
  for (int j = 0; j < p; ++j) {
    double* aj = A.data() + static_cast<std::size_t>(j) * n;
    const double sc = rs / f1[j];
    for (int i = 0; i < n; ++i) aj[i] *= sc;
  }
  householder_qr(A.data(), n, p, 0.0, nullptr, nthreads);
  const int rr = std::min(n, p);  // rows of R

  // Whitening W1 (p x r1) with W1' Xs' Xs W1 = I. Directions whose singular
  // value is <= tol are dropped. When 1 / ||R^-1||_F > tol every singular
  // value exceeds tol (sigma_min >= 1 / ||R^-1||_F), so R^-1 itself serves;
  // otherwise the singular values are computed.
  std::vector<double> W1;
  int r1 = 0;
  bool full = false;
  if (n >= p) {
    std::vector<double> Ri(static_cast<std::size_t>(p) * p);
    if (upper_inverse(A.data(), n, p, Ri.data())) {
      const double fro = std::sqrt(dot4(Ri.data(), Ri.data(), Ri.size()));
      if (std::isfinite(fro) && 1.0 / fro > tol) {
        W1.swap(Ri);
        r1 = p;
        full = true;
      }
    }
  }
  if (!full) {
    std::vector<double> R(static_cast<std::size_t>(rr) * p, 0.0);
    for (int j = 0; j < p; ++j)
      for (int i = 0; i <= std::min(j, rr - 1); ++i)
        R[i + static_cast<std::size_t>(j) * rr] = A[i + static_cast<std::size_t>(j) * n];
    std::vector<double> d, V;
    right_svd(R.data(), rr, p, d, V);
    while (r1 < static_cast<int>(d.size()) && d[r1] > tol) ++r1;
    W1.assign(static_cast<std::size_t>(p) * r1, 0.0);
    for (int k = 0; k < r1; ++k)
      for (int j = 0; j < p; ++j)
        W1[j + static_cast<std::size_t>(k) * p] = V[j + static_cast<std::size_t>(k) * p] / d[k];
  }
  const bool collinear = r1 < p;
  // S1 = diag(1 / f1) W1 whitens the pooled within-class covariance.
  for (int k = 0; k < r1; ++k)
    for (int j = 0; j < p; ++j) W1[j + static_cast<std::size_t>(k) * p] /= f1[j];

  // Prior-weighted grand mean and the weighted between-class matrix
  // B = diag(sqrt(n prior / (K - 1))) (M - xbar) S1 (K x r1).
  const double* pr = REAL(prior);
  std::vector<double> xbar(p, 0.0);
  for (int j = 0; j < p; ++j) {
    double s = 0.0;
    for (int g = 0; g < K; ++g) s += pr[g] * M[g + static_cast<std::size_t>(j) * K];
    xbar[j] = s;
  }
  std::vector<double> Mc(static_cast<std::size_t>(K) * p);
  for (int j = 0; j < p; ++j)
    for (int g = 0; g < K; ++g)
      Mc[g + static_cast<std::size_t>(j) * K] = M[g + static_cast<std::size_t>(j) * K] - xbar[j];
  std::vector<double> B(static_cast<std::size_t>(K) * r1, 0.0);
  for (int k = 0; k < r1; ++k)
    for (int j = 0; j < p; ++j) {
      const double w = W1[j + static_cast<std::size_t>(k) * p];
      for (int g = 0; g < K; ++g)
        B[g + static_cast<std::size_t>(k) * K] += Mc[g + static_cast<std::size_t>(j) * K] * w;
    }
  for (int g = 0; g < K; ++g) {
    const double wg = std::sqrt(n * pr[g] / (K - 1.0));
    for (int k = 0; k < r1; ++k) B[g + static_cast<std::size_t>(k) * K] *= wg;
  }
  std::vector<double> db, Vb;
  int q = 0;
  if (r1 > 0) {
    right_svd(B.data(), K, r1, db, Vb);
    if (!db.empty() && db[0] > 0.0)
      while (q < static_cast<int>(db.size()) && db[q] > tol * db[0]) ++q;
  }

  // Discriminant scaling S = S1 Vb[, 1:q] (p x q) and the class centroids in
  // discriminant coordinates, (M - xbar) S (K x q).
  Rcpp::NumericMatrix S(p, q);
  for (int k = 0; k < q; ++k)
    for (int l = 0; l < r1; ++l) {
      const double v = Vb[l + static_cast<std::size_t>(k) * r1];
      for (int j = 0; j < p; ++j)
        S(j, k) += W1[j + static_cast<std::size_t>(l) * p] * v;
    }
  Rcpp::NumericMatrix zm(K, q);
  for (int k = 0; k < q; ++k)
    for (int j = 0; j < p; ++j) {
      const double s = S(j, k);
      for (int g = 0; g < K; ++g) zm(g, k) += Mc[g + static_cast<std::size_t>(j) * K] * s;
    }
  Rcpp::NumericMatrix means(K, p);
  std::copy(M.begin(), M.end(), means.begin());
  Rcpp::NumericVector sv(q);
  for (int k = 0; k < q; ++k) sv[k] = db[k];
  return Rcpp::List::create(
    Rcpp::Named("status") = 0,
    Rcpp::Named("means") = means,
    Rcpp::Named("scaling") = S,
    Rcpp::Named("svd") = sv,
    Rcpp::Named("xbar") = Rcpp::NumericVector(xbar.begin(), xbar.end()),
    Rcpp::Named("zmeans") = zm,
    Rcpp::Named("rank") = r1,
    Rcpp::Named("collinear") = collinear);
}

// Posterior probabilities (n x K) for new rows. A row whose scores are not
// finite (a non-finite input) gets NA.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix lda_predict_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector xbar,
                                    Rcpp::NumericMatrix scaling, Rcpp::NumericMatrix zmeans,
                                    Rcpp::NumericVector logprior, int nthreads) {
  const std::size_t n = x.nrow();
  const int p = x.ncol(), q = scaling.ncol(), K = zmeans.nrow();
  Rcpp::NumericMatrix post(n, K);
  if (n == 0) return post;
  LdaPredictWorker w(REAL(x), n, p, q, K, REAL(xbar), REAL(scaling), REAL(zmeans),
                     REAL(logprior), REAL(post), NA_REAL);
  run_blocks(w, n, nthreads, static_cast<double>(p) * q + static_cast<double>(K) * q);
  return post;
}

// Fit. Every class needs at least p + 1 rows (checked by the caller). Status
// codes: 0 ok, 1 non-finite value in x, 2 rank-deficient class (its 1-based
// index in `bad`). A class is rank deficient when, in its centred data, some
// column's residual after the earlier columns is at most 1e-7 of its norm.
// [[Rcpp::export(rng = false)]]
Rcpp::List qda_fit_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector y, int K, int nthreads) {
  const int n = x.nrow(), p = x.ncol();
  const double* xp = REAL(x);
  const int* yp = INTEGER(y);
  if (!all_finite(xp, static_cast<std::size_t>(n) * p))
    return Rcpp::List::create(Rcpp::Named("status") = 1);
  std::vector<int> counts(K, 0);
  for (int i = 0; i < n; ++i) ++counts[yp[i]];
  std::vector<double> M = class_means(xp, n, p, yp, K, counts);

  // Stack each class's centred rows, scaled by 1 / sqrt(n_g - 1), into its
  // own column-major block, so R' R is that class's covariance matrix.
  std::vector<std::size_t> off(K, 0);
  for (int g = 1; g < K; ++g) off[g] = off[g - 1] + static_cast<std::size_t>(counts[g - 1]) * p;
  std::vector<double> work(static_cast<std::size_t>(n) * p);
  std::vector<int> pos(K, 0);
  std::vector<int> row_in_class(n);
  for (int i = 0; i < n; ++i) row_in_class[i] = pos[yp[i]]++;
  std::vector<double> root(K);
  for (int g = 0; g < K; ++g) root[g] = std::sqrt(counts[g] - 1.0);
  for (int j = 0; j < p; ++j) {
    const double* xj = xp + static_cast<std::size_t>(j) * n;
    for (int i = 0; i < n; ++i) {
      const int g = yp[i];
      work[off[g] + static_cast<std::size_t>(j) * counts[g] + row_in_class[i]] =
        (xj[i] - M[g + static_cast<std::size_t>(j) * K]) / root[g];
    }
  }
  Rcpp::NumericVector scaling(static_cast<R_xlen_t>(p) * p * K);
  Rcpp::NumericVector ldet(K);
  std::vector<int> bad(K, 0);
  QdaFitWorker w(work.data(), off, counts, p, 1e-7, REAL(scaling), REAL(ldet), bad.data());
  const int nw = resolve_workers(nthreads, K);
  // Parallel over classes only when there is enough work to pay for it.
  if (nw > 1 && static_cast<double>(n) * p * p > 2e6) {
    RcppParallel::parallelFor(0, K, w, 1, nw);
  } else {
    w(0, K);
  }
  for (int g = 0; g < K; ++g)
    if (bad[g])
      return Rcpp::List::create(Rcpp::Named("status") = 2, Rcpp::Named("bad") = g + 1);
  scaling.attr("dim") = Rcpp::IntegerVector::create(p, p, K);
  Rcpp::NumericMatrix means(K, p);
  std::copy(M.begin(), M.end(), means.begin());
  return Rcpp::List::create(Rcpp::Named("status") = 0,
                            Rcpp::Named("means") = means,
                            Rcpp::Named("scaling") = scaling,
                            Rcpp::Named("ldet") = ldet);
}

// Posterior probabilities (n x K) for new rows; see lda_predict_cpp.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix qda_predict_cpp(Rcpp::NumericMatrix x, Rcpp::NumericMatrix means,
                                    Rcpp::NumericVector scaling, Rcpp::NumericVector ldet,
                                    Rcpp::NumericVector logprior, int nthreads) {
  const std::size_t n = x.nrow();
  const int p = x.ncol(), K = means.nrow();
  Rcpp::NumericMatrix post(n, K);
  if (n == 0) return post;
  QdaPredictWorker w(REAL(x), n, p, K, REAL(means), REAL(scaling), REAL(ldet),
                     REAL(logprior), REAL(post), NA_REAL);
  run_blocks(w, n, nthreads, 0.5 * K * p * (p + 1.0));
  return post;
}

// A double matrix (n rows, column names `nm`) holding the vectors of the list
// `cols`, or NULL when the list is empty or any element is not a plain
// numeric column: a double or integer vector of length n without a class or
// dim attribute. Integer NA becomes NA_real_, as in R's coercion.
// [[Rcpp::export(rng = false)]]
SEXP da_bind_cpp(Rcpp::List cols, int n, SEXP nm) {
  const R_xlen_t k = cols.size();
  if (k == 0) return R_NilValue;
  for (R_xlen_t j = 0; j < k; ++j) {
    SEXP v = cols[j];
    if ((TYPEOF(v) != REALSXP && TYPEOF(v) != INTSXP) || Rf_isObject(v) ||
        Rf_getAttrib(v, R_DimSymbol) != R_NilValue || Rf_xlength(v) != n)
      return R_NilValue;
  }
  Rcpp::NumericMatrix out(n, static_cast<int>(k));
  double* o = REAL(out);
  for (R_xlen_t j = 0; j < k; ++j) {
    SEXP v = cols[j];
    double* oj = o + static_cast<std::size_t>(j) * n;
    if (TYPEOF(v) == REALSXP) {
      std::copy(REAL(v), REAL(v) + n, oj);
    } else {
      const int* iv = INTEGER(v);
      for (int i = 0; i < n; ++i) oj[i] = iv[i] == NA_INTEGER ? NA_REAL : static_cast<double>(iv[i]);
    }
  }
  Rcpp::List dn(2);
  dn[1] = nm;
  out.attr("dimnames") = dn;
  return out;
}
