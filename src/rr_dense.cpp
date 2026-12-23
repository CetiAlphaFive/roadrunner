// Threaded dense kernels: see rr_dense.h.
//
// The work that grows as n^3 goes through one inner loop, a tile of a matrix
// product (rr_dense_kernels.h), on pieces of the matrices that fit in the
// cache. The loop exists in a version for each instruction set, chosen when
// the package first needs it from what the processor offers; all versions
// give the same bits.
#include "fpcontract.h"  // first: see the header
#include <RcppParallel.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <vector>

#include "rr_dense.h"
#include "rr_fpenv.h"

namespace rr {

namespace {

// The inner loops of one instruction set (rr_dense_kernels.h).
struct Kernels {
  int MR, NR;  // size of a tile
  void (*tile_add)(int, const double*, const double*, std::ptrdiff_t, std::ptrdiff_t,
                   double*, std::ptrdiff_t);
  void (*tile_sub)(int, const double*, const double*, std::ptrdiff_t, std::ptrdiff_t,
                   double*, std::ptrdiff_t);
  void (*col_add)(int, const double*, const double*, std::ptrdiff_t, double*);
  void (*col_sub)(int, const double*, const double*, std::ptrdiff_t, double*);
  void (*add4)(int, const double*, std::ptrdiff_t, const double*, double*);
  void (*sub4)(int, const double*, std::ptrdiff_t, const double*, double*);
  void (*add1)(int, const double*, double, double*);
  void (*sub2)(int, const double*, double, const double*, double, double*);
  void (*matvec_sq4)(int, const double*, std::ptrdiff_t, const double*, const double*,
                     double*, double*);
  double (*dot)(int, const double*, const double*);
  void (*symv4)(int, const double*, std::ptrdiff_t, const double*, const double*,
                double*, double*);
};

namespace base {
#define RR_VL 2
#define RR_MU 2
#define RR_NR 4
#include "rr_dense_kernels.h"
}  // namespace base

// Not on Windows: GCC does not align the stack there for wider registers.
#if (defined(__x86_64__) && !defined(_WIN32)) && (defined(__GNUC__) || defined(__clang__))
#define RR_X86_DISPATCH 1
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
namespace avx2 {
#define RR_VL 4
#define RR_MU 2
#define RR_NR 6
#include "rr_dense_kernels.h"
}  // namespace avx2
#if defined(__clang__)
#pragma clang attribute pop
#pragma clang attribute push(__attribute__((target("avx512f"))), apply_to = function)
#else
#pragma GCC pop_options
#pragma GCC push_options
#pragma GCC target("avx512f")
#endif
namespace avx512 {
#define RR_VL 8
#define RR_MU 3
#define RR_NR 8
#include "rr_dense_kernels.h"
}  // namespace avx512
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
#endif

int best_level() {
#ifdef RR_X86_DISPATCH
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx512f")) return 2;
  if (__builtin_cpu_supports("avx2")) return 1;
#endif
  return 0;
}

std::atomic<int> level_in_use(-1);

const Kernels& kernels() {
  int lv = level_in_use.load(std::memory_order_relaxed);
  if (lv < 0) {
    lv = best_level();
    level_in_use.store(lv, std::memory_order_relaxed);
  }
#ifdef RR_X86_DISPATCH
  if (lv == 2) return avx512::table;
  if (lv == 1) return avx2::table;
#endif
  return base::table;
}

const int kMaxMR = 24, kMaxNR = 8;  // the largest tile of any version

template <class W>
void run(std::size_t tasks, W& worker, int nthreads) {
  if (nthreads == 1 || tasks <= 1) worker(0, tasks);
  else RcppParallel::parallelFor(0, tasks, worker, 1, nthreads);
}

// ---- C +/- P Q', lower triangle ------------------------------------------

// Rows [0, m) of `terms` columns packed for the tiles: P in panels of MR
// rows and Q in panels of NR rows, a panel holding its rows of term 0, then
// of term 1, and so on; zeros fill the last panel.
inline void pack_col(const double* x, int m, int terms, int k, int width, double* out) {
  for (int i0 = 0; i0 < m; i0 += width) {
    double* o = out + (std::size_t)i0 * terms + (std::size_t)k * width;
    const int w = std::min(width, m - i0);
    for (int i = 0; i < w; ++i) o[i] = x[i0 + i];
    for (int i = w; i < width; ++i) o[i] = 0.0;
  }
}
inline std::size_t packed_size(int m, int terms, int width) {
  return (std::size_t)((m + width - 1) / width) * width * terms;
}

// C[i, j] += (or -=) sum over k of P[i, k] Q[j, k], i >= j, for packed P and
// Q; the strict upper triangle of C is not touched.
struct LowerUpdateWorker : public RcppParallel::Worker {
  const Kernels& kn;
  const int m, terms;
  const double* P;
  const double* Q;
  double* C;
  const std::ptrdiff_t ld;
  const bool sub;
  const FpEnv fpenv;
  static constexpr int kCols = 48;   // columns per task: a multiple of every NR
  static constexpr int kRows = 192;  // rows of P kept in the cache: of every MR

  LowerUpdateWorker(const Kernels& kn_, int m_, int terms_, const double* P_,
                    const double* Q_, double* C_, std::ptrdiff_t ld_, bool sub_)
      : kn(kn_), m(m_), terms(terms_), P(P_), Q(Q_), C(C_), ld(ld_), sub(sub_) {}

  std::size_t tasks() const { return (std::size_t)((m + kCols - 1) / kCols); }

  void operator()(std::size_t t0, std::size_t t1) {
    fpenv.apply();
    const int MR = kn.MR, NR = kn.NR;
    auto tile = sub ? kn.tile_sub : kn.tile_add;
    double tmp[kMaxMR * kMaxNR];
    for (std::size_t t = t0; t < t1; ++t) {
      const int c0 = (int)t * kCols, c1 = std::min(m, c0 + kCols);
      for (int r0 = c0 / kRows * kRows; r0 < m; r0 += kRows) {
        const int r1 = std::min(m, r0 + kRows);
        for (int j = c0; j < c1; j += NR) {
          const double* q = Q + (std::size_t)j * terms;
          const int nj = std::min(NR, m - j);
          for (int i = std::max(r0, j / MR * MR); i < r1; i += MR) {
            const double* p = P + (std::size_t)i * terms;
            double* c = C + (std::ptrdiff_t)j * ld + i;
            if (nj == NR && i >= j + NR - 1 && i + MR <= m) {
              tile(terms, p, q, NR, 1, c, ld);
              continue;
            }
            // a tile on the diagonal or at the edge, through a copy
            const int ni = std::min(MR, m - i);
            for (int b = 0; b < NR; ++b)
              for (int a = 0; a < MR; ++a)
                tmp[b * MR + a] = (b < nj && a < ni && i + a >= j + b) ? c[b * ld + a] : 0.0;
            tile(terms, p, q, NR, 1, tmp, MR);
            for (int b = 0; b < nj; ++b)
              for (int a = std::max(0, j + b - i); a < ni; ++a) c[b * ld + a] = tmp[b * MR + a];
          }
        }
      }
    }
  }
};

// Copies the strict lower triangle of A (n x n) onto the upper one.
struct MirrorWorker : public RcppParallel::Worker {
  double* A;
  const int n;
  static constexpr int kB = 64;
  MirrorWorker(double* A_, int n_) : A(A_), n(n_) {}
  std::size_t tasks() const { return (std::size_t)((n + kB - 1) / kB); }
  void operator()(std::size_t t0, std::size_t t1) {
    for (std::size_t t = t0; t < t1; ++t) {
      const int j0 = (int)t * kB, j1 = std::min(n, j0 + kB);
      for (int i0 = j0; i0 < n; i0 += kB) {
        const int i1 = std::min(n, i0 + kB);
        for (int i = i0; i < i1; ++i) {
          double* up = A + (std::size_t)i * n;
          const int e = std::min(j1, i);
          for (int j = j0; j < e; ++j) up[j] = A[(std::size_t)j * n + i];
        }
      }
    }
  }
};

// ---- V diag(w) V' ------------------------------------------------------

const int kTerms = 128;  // terms of the sum over k per pass

struct VdvtPackWorker : public RcppParallel::Worker {
  const double* V;
  const int n, k0, terms, MR, NR;
  const double* w;
  double* P;
  double* Q;
  const FpEnv fpenv;
  static constexpr int kRows = 192;
  VdvtPackWorker(const double* V_, int n_, int k0_, int terms_, int MR_, int NR_,
                 const double* w_, double* P_, double* Q_)
      : V(V_), n(n_), k0(k0_), terms(terms_), MR(MR_), NR(NR_), w(w_), P(P_), Q(Q_) {}
  std::size_t tasks() const { return (std::size_t)((n + kRows - 1) / kRows); }
  void operator()(std::size_t t0, std::size_t t1) {
    fpenv.apply();
    for (std::size_t t = t0; t < t1; ++t) {
      const int i0 = (int)t * kRows, m = std::min(kRows, n - i0);
      double* p = P + (std::size_t)i0 * terms;
      double* q = Q + (std::size_t)i0 * terms;
      double wv[kRows];
      for (int k = 0; k < terms; ++k) {
        const double* v = V + (std::size_t)(k0 + k) * n + i0;
        const double wk = w[k0 + k];
        for (int i = 0; i < m; ++i) wv[i] = wk * v[i];
        pack_col(v, m, terms, k, MR, p);
        pack_col(wv, m, terms, k, NR, q);
      }
    }
  }
};

struct ZeroLowerWorker : public RcppParallel::Worker {
  double* C;
  const int n;
  ZeroLowerWorker(double* C_, int n_) : C(C_), n(n_) {}
  std::size_t tasks() const { return (std::size_t)((n + 63) / 64); }
  void operator()(std::size_t t0, std::size_t t1) {
    const int j1 = std::min(n, (int)t1 * 64);
    for (int j = (int)t0 * 64; j < j1; ++j)
      std::fill(C + (std::size_t)j * n + j, C + (std::size_t)(j + 1) * n, 0.0);
  }
};

// ---- Q Z ---------------------------------------------------------------

const int kRefl = 48;  // reflectors per block: a multiple of every NR

// The factor T of a block of reflectors, H(l0) ... H(l1-1) = I - V T V',
// upper triangular, kRefl x kRefl by columns.
struct BlockTWorker : public RcppParallel::Worker {
  const Kernels& kn;
  const double* A;
  const int n;
  const double* tau;
  double* T;
  const FpEnv fpenv;
  BlockTWorker(const Kernels& kn_, const double* A_, int n_, const double* tau_, double* T_)
      : kn(kn_), A(A_), n(n_), tau(tau_), T(T_) {}
  void operator()(std::size_t b0, std::size_t b1) {
    fpenv.apply();
    double g[kRefl];
    for (std::size_t b = b0; b < b1; ++b) {
      const int l0 = (int)b * kRefl, nb = std::min(kRefl, n - 1 - l0);
      double* t = T + b * (std::size_t)(kRefl * kRefl);
      std::fill(t, t + kRefl * kRefl, 0.0);
      for (int j = 0; j < nb; ++j) {
        const int cj = l0 + j;
        const double tj = tau[cj];
        t[j * kRefl + j] = tj;
        if (tj == 0.0) continue;
        const double* vj = A + (std::size_t)cj * n;  // one in row cj+1, stored
        for (int l = 0; l < j; ++l)
          g[l] = kn.dot(n - cj - 1, A + (std::size_t)(l0 + l) * n + cj + 1, vj + cj + 1);
        for (int i = 0; i < j; ++i) {
          double s = 0.0;
          for (int l = i; l < j; ++l) s += t[l * kRefl + i] * g[l];
          t[j * kRefl + i] = -tj * s;
        }
      }
    }
  }
};

// A holds the reflectors twice: in the columns of the lower triangle, and
// row by row in the columns of the upper one, the leading ones written out.
struct ApplyQWorker : public RcppParallel::Worker {
  const Kernels& kn;
  const double* A;
  const int n;
  const double* T;
  const double* Z;
  const int nz;
  double* out;
  const bool reverse;
  const FpEnv fpenv;
  static constexpr int kCols = 48;   // columns of Z per task: a multiple of every MR
  static constexpr int kRows = 192;  // rows per pass

  ApplyQWorker(const Kernels& kn_, const double* A_, int n_, const double* T_,
               const double* Z_, int nz_, double* out_, bool reverse_)
      : kn(kn_), A(A_), n(n_), T(T_), Z(Z_), nz(nz_), out(out_), reverse(reverse_) {}

  std::size_t tasks() const { return (std::size_t)((nz + kCols - 1) / kCols); }

  void operator()(std::size_t g0, std::size_t g1) {
    fpenv.apply();
    const int MR = kn.MR, NR = kn.NR;
    std::vector<double> buf((std::size_t)n * kCols);
    double S[kRefl * kCols], R[kRefl * kCols];
    for (std::size_t g = g0; g < g1; ++g) {
      const int c0 = (int)g * kCols, nc = std::min(kCols, nz - c0);
      const int panels = (nc + MR - 1) / MR;
      // panel p holds MR columns, the values of a row next to each other
      for (int p = 0; p < panels; ++p) {
        double* W = buf.data() + (std::size_t)p * MR * n;
        for (int c = 0; c < MR; ++c) {
          const int col = p * MR + c;
          if (col < nc) {
            const double* z = Z + (std::size_t)(c0 + col) * n;
            for (int i = 0; i < n; ++i) W[(std::size_t)i * MR + c] = z[i];
          } else {
            for (int i = 0; i < n; ++i) W[(std::size_t)i * MR + c] = 0.0;
          }
        }
      }
      for (int l0 = (n - 2) / kRefl * kRefl; l0 >= 0; l0 -= kRefl) {
        const int nb = std::min(kRefl, n - 1 - l0), l1 = l0 + nb;
        const double* t = T + (std::size_t)(l0 / kRefl) * (kRefl * kRefl);
        const int top = l1 + 1;  // the block is a full rectangle from this row on
        // S = V'W
        std::fill(S, S + (std::size_t)nb * MR * panels, 0.0);
        for (int p = 0; p < panels; ++p) {
          const double* W = buf.data() + (std::size_t)p * MR * n;
          for (int l = 0; l < nb; ++l)
            kn.col_add(nb - l, W + (std::size_t)(l0 + l + 1) * MR,
                       A + (std::size_t)(l0 + l) * n + l0 + l + 1, 1, S + (p * nb + l) * MR);
        }
        for (int r0 = top; r0 < n; r0 += kRows) {
          const int m = std::min(kRows, n - r0);
          for (int p = 0; p < panels; ++p) {
            const double* W = buf.data() + ((std::size_t)p * n + r0) * MR;
            double* s = S + p * nb * MR;
            int l = 0;
            for (; l + NR <= nb; l += NR)
              kn.tile_add(m, W, A + (std::size_t)(l0 + l) * n + r0, 1, n, s + l * MR, MR);
            for (; l < nb; ++l)
              kn.col_add(m, W, A + (std::size_t)(l0 + l) * n + r0, 1, s + l * MR);
          }
        }
        // R = T S
        std::fill(R, R + (std::size_t)nb * MR * panels, 0.0);
        for (int p = 0; p < panels; ++p)
          for (int l = 0; l < nb; ++l)
            kn.col_add(nb - l, S + (p * nb + l) * MR, t + l * kRefl + l, kRefl,
                       R + (p * nb + l) * MR);
        // W -= V R
        for (int p = 0; p < panels; ++p) {
          double* W = buf.data() + (std::size_t)p * MR * n;
          for (int i = l0 + 1; i < top; ++i)
            kn.col_sub(i - l0, R + p * nb * MR, A + (std::size_t)i * n + l0, 1,
                       W + (std::size_t)i * MR);
        }
        for (int r0 = top; r0 < n; r0 += kRows) {
          const int r1 = std::min(n, r0 + kRows);
          for (int p = 0; p < panels; ++p) {
            double* W = buf.data() + (std::size_t)p * MR * n;
            int i = r0;
            for (; i + NR <= r1; i += NR)
              kn.tile_sub(nb, R + p * nb * MR, A + (std::size_t)i * n + l0, 1, n,
                          W + (std::size_t)i * MR, MR);
            for (; i < r1; ++i)
              kn.col_sub(nb, R + p * nb * MR, A + (std::size_t)i * n + l0, 1,
                         W + (std::size_t)i * MR);
          }
        }
      }
      for (int c = 0; c < nc; ++c) {
        const int col = reverse ? nz - 1 - (c0 + c) : c0 + c;
        double* z = out + (std::size_t)col * n;
        const double* W = buf.data() + (std::size_t)(c / MR) * MR * n + c % MR;
        for (int i = 0; i < n; ++i) z[i] = W[(std::size_t)i * MR];
      }
    }
  }
};

// ---- reduction to tridiagonal form ---------------------------------------

// The part of the symmetric product y = A x, rows and columns [lo, n), that
// the columns [c0, c1) of the lower triangle account for, added into p
// (indexed by row, zero on entry for the rows this piece touches): entry
// A[r, c], r > c, gives A[r, c] x[c] to p[r] and A[r, c] x[r] to p[c], and
// the diagonal entry gives A[c, c] x[c] to p[c]. Each column is read once.
inline void symv_lower_cols(const Kernels& kn, const double* A, int n, int c0, int c1,
                            const double* x, double* p) {
  int c = c0;
  for (; c + 4 <= c1; c += 4) {
    const double* a = A + (std::size_t)c * n;
    double d[4] = {0.0, 0.0, 0.0, 0.0};
    // the four rows of the diagonal block
    for (int j = 0; j < 4; ++j) {
      const double* aj = a + (std::size_t)j * n + c;
      p[c + j] += aj[j] * x[c + j];
      for (int i = j + 1; i < 4; ++i) {
        p[c + i] += aj[i] * x[c + j];
        d[j] += aj[i] * x[c + i];
      }
    }
    // the rows below it
    kn.symv4(n - c - 4, a + c + 4, n, x + c, x + c + 4, p + c + 4, d);
    for (int j = 0; j < 4; ++j) p[c + j] += d[j];
  }
  for (; c < c1; ++c) {
    const double* a = A + (std::size_t)c * n;
    p[c] += a[c] * x[c];
    kn.add1(n - c - 1, a + c + 1, x[c], p + c + 1);
    p[c] += kn.dot(n - c - 1, a + c + 1, x + c + 1);
  }
}

// The columns [lo, n) cut into pieces of about equal area of the lower
// triangle; their number depends on the size only. Each piece gives a
// partial sum and the partial sums are added in order, so the product does
// not depend on the thread count.
struct SymvWorker : public RcppParallel::Worker {
  const Kernels& kn;
  const double* A;
  const int n, lo, pieces;
  const double* x;
  double* part;  // pieces x n
  const FpEnv fpenv;

  SymvWorker(const Kernels& kn_, const double* A_, int n_, int lo_, int pieces_,
             const double* x_, double* part_)
      : kn(kn_), A(A_), n(n_), lo(lo_), pieces(pieces_), x(x_), part(part_) {}

  // the first column of piece q: the area left of it is q / pieces of the triangle
  int start(int q) const {
    if (q <= 0) return lo;
    if (q >= pieces) return n;
    const double m = (double)(n - lo);
    const int c = lo + (int)(m * (1.0 - std::sqrt(1.0 - (double)q / pieces)));
    return std::min(n, std::max(lo, c));
  }
  void operator()(std::size_t q0, std::size_t q1) {
    fpenv.apply();
    for (std::size_t q = q0; q < q1; ++q) {
      const int c0 = start((int)q), c1 = start((int)q + 1);
      double* p = part + q * (std::size_t)n;
      for (int r = c0; r < n; ++r) p[r] = 0.0;   // the rows this piece adds to
      symv_lower_cols(kn, A, n, c0, c1, x, p);
    }
  }
};

inline int symv_pieces(int m) { return m >= 768 ? std::min(16, m / 384) : 1; }

// ---- V a and (V o V) b ---------------------------------------------------

struct MatvecSqWorker : public RcppParallel::Worker {
  const Kernels& kn;
  const double* V;
  const int n, r;
  const double* a;
  const double* b;
  double* c;
  double* g;
  const FpEnv fpenv;
  static constexpr int kRows = 1024;  // rows per task

  MatvecSqWorker(const Kernels& kn_, const double* V_, int n_, int r_, const double* a_,
                 const double* b_, double* c_, double* g_)
      : kn(kn_), V(V_), n(n_), r(r_), a(a_), b(b_), c(c_), g(g_) {}

  void operator()(std::size_t t0, std::size_t t1) {
    fpenv.apply();
    for (std::size_t t = t0; t < t1; ++t) {
      const int i0 = (int)t * kRows, i1 = std::min(n, i0 + kRows);
      for (int i = i0; i < i1; ++i) c[i] = g[i] = 0.0;
      int k = 0;
      for (; k + 4 <= r; k += 4)
        kn.matvec_sq4(i1 - i0, V + (std::size_t)k * n + i0, n, a + k, b + k, c + i0, g + i0);
      for (; k < r; ++k) {
        const double* v = V + (std::size_t)k * n;
        const double ak = a[k], bk = b[k];
        for (int i = i0; i < i1; ++i) {
          const double x = v[i];
          c[i] += x * ak;
          g[i] += (x * x) * bk;
        }
      }
    }
  }
};

}  // namespace

int simd_level(int level) {
  const int best = best_level();
  level_in_use.store(level < 0 ? best : std::min(level, best), std::memory_order_relaxed);
  return level_in_use.load(std::memory_order_relaxed);
}

void matvec_sq(const double* V, int n, int r, const double* a, const double* b,
               double* c, double* g, int nthreads) {
  if (n < 1) return;
  MatvecSqWorker worker(kernels(), V, n, r, a, b, c, g);
  run((std::size_t)((n + MatvecSqWorker::kRows - 1) / MatvecSqWorker::kRows), worker, nthreads);
}

bool chol_lower(double* A, int n) {
  const Kernels& kn = kernels();
  const int NB = 48;
  std::vector<double> P, Q;
  if (n > NB) {
    P.resize(packed_size(n - NB, NB, kn.MR));
    Q.resize(packed_size(n - NB, NB, kn.NR));
  }
  for (int k0 = 0; k0 < n; k0 += NB) {
    const int k1 = std::min(n, k0 + NB);
    // the block of columns; what the columns before it contribute has been
    // subtracted already
    for (int k = k0; k < k1; ++k) {
      double* ak = A + (std::size_t)k * n;
      int j = k0;
      for (; j + 4 <= k; j += 4) {
        const double* a = A + (std::size_t)j * n + k;
        const double x[4] = {a[0], a[n], a[(std::size_t)2 * n], a[(std::size_t)3 * n]};
        kn.sub4(n - k, a, n, x, ak + k);
      }
      for (; j < k; ++j) {
        const double* a = A + (std::size_t)j * n;
        const double x = a[k];
        for (int r = k; r < n; ++r) ak[r] -= a[r] * x;
      }
      double d = ak[k];
      if (!(d > 0.0) || !std::isfinite(d)) return false;
      d = std::sqrt(d);
      ak[k] = d;
      const double inv = 1.0 / d;
      for (int r = k + 1; r < n; ++r) ak[r] *= inv;
    }
    if (k1 == n) break;
    // the columns after it, less what the block contributes
    const int m = n - k1, nb = k1 - k0;
    for (int k = 0; k < nb; ++k) {
      const double* a = A + (std::size_t)(k0 + k) * n + k1;
      pack_col(a, m, nb, k, kn.MR, P.data());
      pack_col(a, m, nb, k, kn.NR, Q.data());
    }
    LowerUpdateWorker worker(kn, m, nb, P.data(), Q.data(), A + (std::size_t)k1 * n + k1, n,
                             true);
    worker(0, worker.tasks());
  }
  return true;
}

void matvec_cols(const double* A, int n, const double* x, double* y) {
  const Kernels& kn = kernels();
  for (int i = 0; i < n; ++i) y[i] = 0.0;
  int j = 0;
  for (; j + 4 <= n; j += 4) kn.add4(n, A + (std::size_t)j * n, n, x + j, y);
  for (; j < n; ++j) kn.add1(n, A + (std::size_t)j * n, x[j], y);
}

void lower_solve(const double* L, int n, double* x) {
  for (int j = 0; j < n; ++j) {
    const double* l = L + (std::size_t)j * n;
    const double xj = x[j] / l[j];
    x[j] = xj;
    for (int k = j + 1; k < n; ++k) x[k] -= l[k] * xj;
  }
}

void lower_t_solve(const double* L, int n, double* x) {
  for (int j = n - 1; j >= 0; --j) {
    const double* l = L + (std::size_t)j * n;
    double t = x[j];
    for (int k = j + 1; k < n; ++k) t -= l[k] * x[k];
    x[j] = t / l[j];
  }
}

void scaled_shifted(const double* G, int n, const double* s, double lambda,
                    double* A) {
  for (int j = 0; j < n; ++j) {
    const double sj = s[j];
    const double* g = G + (std::size_t)j * n;
    double* a = A + (std::size_t)j * n;
    for (int i = j; i < n; ++i) a[i] = (s[i] * sj) * g[i];
    a[j] += lambda;
  }
}

namespace {

// L X = B in place for MR right-hand sides, the values of a row of X next to
// each other; the rows before `from` are zero and stay so. The rows of L are
// read from the upper triangle of the array (its mirror image).
void lower_solve_panel(const Kernels& kn, const double* L, int n, double* X, int from) {
  const int NB = 32, MR = kn.MR, NR = kn.NR;
  for (int j0 = from; j0 < n; j0 += NB) {
    const int j1 = std::min(n, j0 + NB);
    const double* P = X + (std::size_t)j0 * MR;
    for (int k = j0; k < j1; ++k) {
      const double* row = L + (std::size_t)k * n;
      double* x = X + (std::size_t)k * MR;
      kn.col_sub(k - j0, P, row + j0, 1, x);
      for (int c = 0; c < MR; ++c) x[c] /= row[k];
    }
    int r = j1;
    for (; r + NR <= n; r += NR)
      kn.tile_sub(j1 - j0, P, L + (std::size_t)r * n + j0, 1, n, X + (std::size_t)r * MR, MR);
    for (; r < n; ++r)
      kn.col_sub(j1 - j0, P, L + (std::size_t)r * n + j0, 1, X + (std::size_t)r * MR);
  }
}

}  // namespace

void leverages(double* L, int n, const double* G, const double* s, double lambda, double* h) {
  const Kernels& kn = kernels();
  const int MR = kn.MR;
  MirrorWorker mirror(L, n);
  mirror(0, mirror.tasks());
  std::vector<double> X((std::size_t)n * MR), M;
  for (int i0 = 0; i0 < n; i0 += MR) {
    const int nc = std::min(MR, n - i0);
    std::fill(X.begin(), X.end(), 0.0);
    for (int c = 0; c < nc; ++c) X[(std::size_t)(i0 + c) * MR + c] = 1.0;
    lower_solve_panel(kn, L, n, X.data(), i0);
    double a[kMaxMR] = {0.0};
    for (int k = i0; k < n; ++k) {
      const double* x = X.data() + (std::size_t)k * MR;
      for (int c = 0; c < MR; ++c) a[c] += x[c] * x[c];
    }
    bool small = false;
    for (int c = 0; c < nc; ++c) {
      h[i0 + c] = 1.0 - lambda * a[c];
      if (!(h[i0 + c] >= 1e-4)) small = true;
    }
    if (!small) continue;
    M.resize((std::size_t)n * MR);
    std::fill(M.begin(), M.end(), 0.0);
    for (int c = 0; c < nc; ++c) {
      const double* g = G + (std::size_t)(i0 + c) * n;
      const double si = s[i0 + c];
      for (int k = 0; k < n; ++k) M[(std::size_t)k * MR + c] = (s[k] * si) * g[k];
    }
    lower_solve_panel(kn, L, n, M.data(), 0);
    double t[kMaxMR] = {0.0};
    for (int k = i0; k < n; ++k)
      for (int c = 0; c < MR; ++c)
        t[c] += M[(std::size_t)k * MR + c] * X[(std::size_t)k * MR + c];
    for (int c = 0; c < nc; ++c)
      if (!(h[i0 + c] >= 1e-4)) h[i0 + c] = t[c];
  }
}

void tridiag(double* A, int n, double* d, double* e, double* tau,
             int nthreads) {
  if (n < 1) return;
  if (n == 1) {
    d[0] = A[0];
    return;
  }
  const Kernels& kn = kernels();
  const int NB = 32;
  std::vector<double> Vb((std::size_t)n * NB), Wb((std::size_t)n * NB);
  std::vector<double> part((std::size_t)n * symv_pieces(n));
  std::vector<double> P(packed_size(n, 2 * NB, kn.MR)), Q(packed_size(n, 2 * NB, kn.NR));
  double* V = Vb.data();
  double* W = Wb.data();
  for (int k0 = 0; k0 < n - 1; k0 += NB) {
    const int nb = std::min(NB, n - 1 - k0);
    for (int i = 0; i < nb; ++i) {
      const int k = k0 + i;
      double* ak = A + (std::size_t)k * n;
      // column k, rows k .. n-1, brought up to date with the reflectors of the block
      for (int l = 0; l < i; ++l) {
        const double* vl = V + (std::size_t)l * n;
        const double* wl = W + (std::size_t)l * n;
        kn.sub2(n - k, vl + k, wl[k], wl + k, vl[k], ak + k);
      }
      d[k] = ak[k];
      // the reflector that maps (ak[k+1], ak[k+2..]) onto (beta, 0)
      const double alpha = ak[k + 1];
      const double xnorm2 = kn.dot(n - k - 2, ak + k + 2, ak + k + 2);
      double t = 0.0, beta = alpha;
      if (xnorm2 > 0.0) {
        beta = std::sqrt(alpha * alpha + xnorm2);
        if (alpha > 0.0) beta = -beta;
        t = (beta - alpha) / beta;
        const double scale = 1.0 / (alpha - beta);
        for (int r = k + 2; r < n; ++r) ak[r] *= scale;
      }
      e[k] = beta;
      tau[k] = t;
      double* vi = V + (std::size_t)i * n;
      double* wi = W + (std::size_t)i * n;
      for (int r = 0; r <= k; ++r) vi[r] = 0.0;
      vi[k + 1] = 1.0;
      for (int r = k + 2; r < n; ++r) vi[r] = ak[r];
      for (int r = 0; r < n; ++r) wi[r] = 0.0;
      if (t == 0.0) continue;  // nothing to annihilate: the reflector is the identity
      // w = (trailing matrix as it was at the start of the block) v, from
      // its lower triangle
      const int lo = k + 1, m = n - lo, pieces = symv_pieces(m);
      if (pieces == 1) {
        symv_lower_cols(kn, A, n, lo, n, vi, wi);
      } else {
        SymvWorker worker(kn, A, n, lo, pieces, vi, part.data());
        run((std::size_t)pieces, worker, nthreads);
        // piece q holds rows from its first column on
        for (int q = 0; q < pieces; ++q) {
          const double* pq = part.data() + (std::size_t)q * n;
          for (int r = worker.start(q); r < n; ++r) wi[r] += pq[r];
        }
      }
      // less what the earlier reflectors of the block have changed in it
      for (int l = 0; l < i; ++l) {
        const double* vl = V + (std::size_t)l * n + lo;
        const double* wl = W + (std::size_t)l * n + lo;
        const double s1 = kn.dot(m, wl, vi + lo), s2 = kn.dot(m, vl, vi + lo);
        kn.sub2(m, vl, s1, wl, s2, wi + lo);
      }
      for (int r = lo; r < n; ++r) wi[r] *= t;
      const double shift = -0.5 * t * kn.dot(m, wi + lo, vi + lo);
      kn.add1(m, vi + lo, shift, wi + lo);
    }
    // the rows and columns after the block: A -= V W' + W V'
    const int k1 = k0 + nb;
    if (k1 < n) {
      const int m = n - k1;
      for (int l = 0; l < nb; ++l) {
        const double* vl = V + (std::size_t)l * n + k1;
        const double* wl = W + (std::size_t)l * n + k1;
        pack_col(vl, m, 2 * nb, 2 * l, kn.MR, P.data());
        pack_col(wl, m, 2 * nb, 2 * l + 1, kn.MR, P.data());
        pack_col(wl, m, 2 * nb, 2 * l, kn.NR, Q.data());
        pack_col(vl, m, 2 * nb, 2 * l + 1, kn.NR, Q.data());
      }
      LowerUpdateWorker worker(kn, m, 2 * nb, P.data(), Q.data(),
                               A + (std::size_t)k1 * n + k1, n, true);
      run(worker.tasks(), worker, nthreads);
    }
  }
  d[n - 1] = A[(std::size_t)(n - 1) * n + (n - 1)];
}

void apply_q(double* A, int n, const double* tau, const double* Z,
             int nz, double* out, bool reverse, int nthreads) {
  if (nz < 1 || n < 1) return;
  const Kernels& kn = kernels();
  for (int i = 0; i + 1 < n; ++i) A[(std::size_t)i * n + i + 1] = 1.0;
  MirrorWorker mirror(A, n);
  run(mirror.tasks(), mirror, nthreads);
  const std::size_t blocks = (std::size_t)((n - 1 + kRefl - 1) / kRefl);
  std::vector<double> T(blocks * (kRefl * kRefl));
  BlockTWorker tw(kn, A, n, tau, T.data());
  run(blocks, tw, nthreads);
  ApplyQWorker worker(kn, A, n, T.data(), Z, nz, out, reverse);
  run(worker.tasks(), worker, nthreads);
}

void vdvt(const double* V, int n, int r, const double* w, double* C,
          int nthreads) {
  if (n < 1) return;
  const Kernels& kn = kernels();
  ZeroLowerWorker zero(C, n);
  run(zero.tasks(), zero, nthreads);
  const int most = std::min(kTerms, r);
  std::vector<double> P(packed_size(n, most, kn.MR)), Q(packed_size(n, most, kn.NR));
  for (int k0 = 0; k0 < r; k0 += kTerms) {
    const int terms = std::min(kTerms, r - k0);
    VdvtPackWorker pack(V, n, k0, terms, kn.MR, kn.NR, w, P.data(), Q.data());
    run(pack.tasks(), pack, nthreads);
    LowerUpdateWorker worker(kn, n, terms, P.data(), Q.data(), C, n, false);
    run(worker.tasks(), worker, nthreads);
  }
  MirrorWorker mirror(C, n);
  run(mirror.tasks(), mirror, nthreads);
}

}  // namespace rr
