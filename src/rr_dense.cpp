// Threaded dense kernels: see rr_dense.h.
//
// Both kernels work on a group of eight columns copied into a buffer with
// the eight values of a row next to each other. A row operation is then the
// same scalar times eight neighbouring values, which the compiler turns into
// vector instructions without reordering any sum (the eight columns are
// eight independent sums), and the buffer stays in the cache while the
// kernel passes over it many times.
#include "fpcontract.h"  // first: see the header
#include <RcppParallel.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "rr_dense.h"
#include "rr_fpenv.h"

namespace rr {

namespace {

const int CB = 8;  // columns per group

// ---- Q Z ---------------------------------------------------------------

struct ApplyQWorker : public RcppParallel::Worker {
  const double* A;
  const int n;
  const double* tau;
  const double* Z;
  const int nz;
  double* out;
  const bool reverse;
  const FpEnv fpenv;

  ApplyQWorker(const double* A_, int n_, const double* tau_, const double* Z_,
               int nz_, double* out_, bool reverse_)
      : A(A_), n(n_), tau(tau_), Z(Z_), nz(nz_), out(out_), reverse(reverse_) {}

  void operator()(std::size_t g0, std::size_t g1) {
    fpenv.apply();
    std::vector<double> buf((std::size_t)n * CB);
    for (std::size_t g = g0; g < g1; ++g) {
      const int c0 = (int)g * CB, nc = std::min(CB, nz - c0);
      double* __restrict__ W = buf.data();
      for (int c = 0; c < CB; ++c) {
        if (c < nc) {
          const double* z = Z + (std::size_t)(c0 + c) * n;
          for (int i = 0; i < n; ++i) W[(std::size_t)i * CB + c] = z[i];
        } else {
          for (int i = 0; i < n; ++i) W[(std::size_t)i * CB + c] = 0.0;
        }
      }
      // H(n-2) first, H(0) last
      for (int i = n - 2; i >= 0; --i) {
        const double t = tau[i];
        if (t == 0.0) continue;
        const int m = n - 1 - i;                               // rows i+1 .. n-1
        const double* __restrict__ v = A + (std::size_t)i * n + (i + 1);  // v[0] is taken as 1
        double* __restrict__ w = W + (std::size_t)(i + 1) * CB;
        // The eight sums are named variables so that they stay in registers
        // over the rows (an array would be read and written in memory at
        // every row).
        double s0 = w[0], s1 = w[1], s2 = w[2], s3 = w[3];
        double s4 = w[4], s5 = w[5], s6 = w[6], s7 = w[7];
        for (int j = 1; j < m; ++j) {
          const double vj = v[j];
          const double* wj = w + (std::size_t)j * CB;
          s0 += vj * wj[0]; s1 += vj * wj[1]; s2 += vj * wj[2]; s3 += vj * wj[3];
          s4 += vj * wj[4]; s5 += vj * wj[5]; s6 += vj * wj[6]; s7 += vj * wj[7];
        }
        s0 *= t; s1 *= t; s2 *= t; s3 *= t; s4 *= t; s5 *= t; s6 *= t; s7 *= t;
        w[0] -= s0; w[1] -= s1; w[2] -= s2; w[3] -= s3;
        w[4] -= s4; w[5] -= s5; w[6] -= s6; w[7] -= s7;
        for (int j = 1; j < m; ++j) {
          const double vj = v[j];
          double* wj = w + (std::size_t)j * CB;
          wj[0] -= s0 * vj; wj[1] -= s1 * vj; wj[2] -= s2 * vj; wj[3] -= s3 * vj;
          wj[4] -= s4 * vj; wj[5] -= s5 * vj; wj[6] -= s6 * vj; wj[7] -= s7 * vj;
        }
      }
      for (int c = 0; c < nc; ++c) {
        const int col = reverse ? nz - 1 - (c0 + c) : c0 + c;
        double* z = out + (std::size_t)col * n;
        for (int i = 0; i < n; ++i) z[i] = W[(std::size_t)i * CB + c];
      }
    }
  }
};

// ---- V diag(w) V' ------------------------------------------------------

struct VdvtWorker : public RcppParallel::Worker {
  const double* V;
  const int n, r;
  const double* w;
  double* C;
  const FpEnv fpenv;

  VdvtWorker(const double* V_, int n_, int r_, const double* w_, double* C_)
      : V(V_), n(n_), r(r_), w(w_), C(C_) {}

  void operator()(std::size_t g0, std::size_t g1) {
    fpenv.apply();
    std::vector<double> acc_buf((std::size_t)n * CB), coef_buf((std::size_t)r * CB);
    for (std::size_t g = g0; g < g1; ++g) {
      const int j0 = (int)g * CB, nc = std::min(CB, n - j0);
      const int m = n - j0;  // rows j0 .. n-1: the lower triangle of the group
      double* __restrict__ acc = acc_buf.data();
      double* __restrict__ coef = coef_buf.data();
      std::fill(acc, acc + (std::size_t)m * CB, 0.0);
      // coef[k][c] = w[k] V[j0 + c, k]
      for (int k = 0; k < r; ++k) {
        const double* vk = V + (std::size_t)k * n + j0;
        const double wk = w[k];
        for (int c = 0; c < CB; ++c) coef[(std::size_t)k * CB + c] = c < nc ? wk * vk[c] : 0.0;
      }
      // acc[i][c] += V[j0 + i, k] coef[k][c], k in order; four k per pass over the rows
      int k = 0;
      for (; k + 4 <= r; k += 4) {
        const double* __restrict__ a0 = V + (std::size_t)k * n + j0;
        const double* __restrict__ a1 = a0 + n;
        const double* __restrict__ a2 = a1 + n;
        const double* __restrict__ a3 = a2 + n;
        const double* b0 = coef + (std::size_t)k * CB;
        const double* b1 = b0 + CB;
        const double* b2 = b1 + CB;
        const double* b3 = b2 + CB;
        for (int i = 0; i < m; ++i) {
          double* ai = acc + (std::size_t)i * CB;
          const double x0 = a0[i], x1 = a1[i], x2 = a2[i], x3 = a3[i];
          for (int c = 0; c < CB; ++c) {
            double t = ai[c];
            t += x0 * b0[c];
            t += x1 * b1[c];
            t += x2 * b2[c];
            t += x3 * b3[c];
            ai[c] = t;
          }
        }
      }
      for (; k < r; ++k) {
        const double* a0 = V + (std::size_t)k * n + j0;
        const double* b0 = coef + (std::size_t)k * CB;
        for (int i = 0; i < m; ++i) {
          double* ai = acc + (std::size_t)i * CB;
          const double x0 = a0[i];
          for (int c = 0; c < CB; ++c) ai[c] += x0 * b0[c];
        }
      }
      // the lower triangle of columns j0 .. j0+nc-1, and its mirror image
      for (int c = 0; c < nc; ++c) {
        const int j = j0 + c;
        double* cj = C + (std::size_t)j * n;
        for (int i = c; i < m; ++i) {
          const double val = acc[(std::size_t)i * CB + c];
          cj[j0 + i] = val;
          C[(std::size_t)(j0 + i) * n + j] = val;
        }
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
// The sums down the columns are named variables, so that they stay in
// registers.
inline void symv_lower_cols(const double* A, int n, int c0, int c1,
                            const double* x, double* __restrict__ p) {
  int c = c0;
  for (; c + 4 <= c1; c += 4) {
    const double* __restrict__ a0 = A + (std::size_t)c * n;
    const double* __restrict__ a1 = a0 + n;
    const double* __restrict__ a2 = a1 + n;
    const double* __restrict__ a3 = a2 + n;
    const double x0 = x[c], x1 = x[c + 1], x2 = x[c + 2], x3 = x[c + 3];
    double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0;
    // the four rows of the diagonal block
    p[c] += a0[c] * x0;
    p[c + 1] += a0[c + 1] * x0;
    d0 += a0[c + 1] * x1;
    p[c + 1] += a1[c + 1] * x1;
    p[c + 2] += a0[c + 2] * x0;
    d0 += a0[c + 2] * x2;
    p[c + 2] += a1[c + 2] * x1;
    d1 += a1[c + 2] * x2;
    p[c + 2] += a2[c + 2] * x2;
    p[c + 3] += a0[c + 3] * x0;
    d0 += a0[c + 3] * x3;
    p[c + 3] += a1[c + 3] * x1;
    d1 += a1[c + 3] * x3;
    p[c + 3] += a2[c + 3] * x2;
    d2 += a2[c + 3] * x3;
    p[c + 3] += a3[c + 3] * x3;
    // the rows below it
    for (int r = c + 4; r < n; ++r) {
      const double xr = x[r];
      const double v0 = a0[r], v1 = a1[r], v2 = a2[r], v3 = a3[r];
      double t = p[r];
      t += v0 * x0;
      t += v1 * x1;
      t += v2 * x2;
      t += v3 * x3;
      p[r] = t;
      d0 += v0 * xr;
      d1 += v1 * xr;
      d2 += v2 * xr;
      d3 += v3 * xr;
    }
    p[c] += d0;
    p[c + 1] += d1;
    p[c + 2] += d2;
    p[c + 3] += d3;
  }
  for (; c < c1; ++c) {
    const double* __restrict__ a0 = A + (std::size_t)c * n;
    const double x0 = x[c];
    double d0 = 0.0;
    p[c] += a0[c] * x0;
    for (int r = c + 1; r < n; ++r) {
      const double v0 = a0[r];
      p[r] += v0 * x0;
      d0 += v0 * x[r];
    }
    p[c] += d0;
  }
}

// The columns [lo, n) cut into pieces of about equal area of the lower
// triangle; their number depends on the size only. Each piece gives a
// partial sum and the partial sums are added in order, so the product does
// not depend on the thread count.
struct SymvWorker : public RcppParallel::Worker {
  const double* A;
  const int n, lo, pieces;
  const double* x;
  double* part;  // pieces x n
  const FpEnv fpenv;

  SymvWorker(const double* A_, int n_, int lo_, int pieces_, const double* x_,
             double* part_)
      : A(A_), n(n_), lo(lo_), pieces(pieces_), x(x_), part(part_) {}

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
      symv_lower_cols(A, n, c0, c1, x, p);
    }
  }
};

inline int symv_pieces(int m) { return m >= 768 ? std::min(16, m / 384) : 1; }

// A[r, j] -= sum over l < nb of V[r, l] W[j, l] + W[r, l] V[j, l] for the
// lower triangle of the rows and columns [k1, n), a group of eight columns
// at a time; V and W are nb columns of n.
struct Rank2kWorker : public RcppParallel::Worker {
  double* A;
  const int n, k1, nb;
  const double* V;
  const double* W;
  const FpEnv fpenv;

  Rank2kWorker(double* A_, int n_, int k1_, int nb_, const double* V_,
               const double* W_)
      : A(A_), n(n_), k1(k1_), nb(nb_), V(V_), W(W_) {}

  void operator()(std::size_t g0, std::size_t g1) {
    fpenv.apply();
    std::vector<double> acc_buf((std::size_t)(n - k1) * CB), coef_buf((std::size_t)2 * nb * CB);
    for (std::size_t g = g0; g < g1; ++g) {
      const int j0 = k1 + (int)g * CB, nc = std::min(CB, n - j0);
      const int m = n - j0;
      double* __restrict__ acc = acc_buf.data();
      double* __restrict__ coef = coef_buf.data();
      for (int c = 0; c < CB; ++c) {
        if (c < nc) {
          const double* a = A + (std::size_t)(j0 + c) * n + j0;
          for (int i = 0; i < m; ++i) acc[(std::size_t)i * CB + c] = a[i];
        } else {
          for (int i = 0; i < m; ++i) acc[(std::size_t)i * CB + c] = 0.0;
        }
      }
      // term 2l multiplies V[, l] by W[j, l]; term 2l+1 multiplies W[, l] by V[j, l]
      for (int l = 0; l < nb; ++l)
        for (int c = 0; c < CB; ++c) {
          coef[(std::size_t)(2 * l) * CB + c] = c < nc ? W[(std::size_t)l * n + j0 + c] : 0.0;
          coef[(std::size_t)(2 * l + 1) * CB + c] = c < nc ? V[(std::size_t)l * n + j0 + c] : 0.0;
        }
      int l = 0;
      for (; l + 2 <= nb; l += 2) {
        const double* __restrict__ a0 = V + (std::size_t)l * n + j0;
        const double* __restrict__ a1 = W + (std::size_t)l * n + j0;
        const double* __restrict__ a2 = V + (std::size_t)(l + 1) * n + j0;
        const double* __restrict__ a3 = W + (std::size_t)(l + 1) * n + j0;
        const double* b0 = coef + (std::size_t)(2 * l) * CB;
        const double* b1 = b0 + CB;
        const double* b2 = b1 + CB;
        const double* b3 = b2 + CB;
        for (int i = 0; i < m; ++i) {
          double* ai = acc + (std::size_t)i * CB;
          const double x0 = a0[i], x1 = a1[i], x2 = a2[i], x3 = a3[i];
          for (int c = 0; c < CB; ++c) {
            double t = ai[c];
            t -= x0 * b0[c];
            t -= x1 * b1[c];
            t -= x2 * b2[c];
            t -= x3 * b3[c];
            ai[c] = t;
          }
        }
      }
      for (; l < nb; ++l) {
        const double* __restrict__ a0 = V + (std::size_t)l * n + j0;
        const double* __restrict__ a1 = W + (std::size_t)l * n + j0;
        const double* b0 = coef + (std::size_t)(2 * l) * CB;
        const double* b1 = b0 + CB;
        for (int i = 0; i < m; ++i) {
          double* ai = acc + (std::size_t)i * CB;
          const double x0 = a0[i], x1 = a1[i];
          for (int c = 0; c < CB; ++c) {
            double t = ai[c];
            t -= x0 * b0[c];
            t -= x1 * b1[c];
            ai[c] = t;
          }
        }
      }
      for (int c = 0; c < nc; ++c) {
        const int j = j0 + c;
        double* aj = A + (std::size_t)j * n;
        for (int i = c; i < m; ++i) aj[j0 + i] = acc[(std::size_t)i * CB + c];
      }
    }
  }
};

// ---- V a and (V o V) b ---------------------------------------------------

struct MatvecSqWorker : public RcppParallel::Worker {
  const double* V;
  const int n, r;
  const double* a;
  const double* b;
  double* c;
  double* g;
  const FpEnv fpenv;
  static const int kRows = 1024;  // rows per task

  MatvecSqWorker(const double* V_, int n_, int r_, const double* a_,
                 const double* b_, double* c_, double* g_)
      : V(V_), n(n_), r(r_), a(a_), b(b_), c(c_), g(g_) {}

  void operator()(std::size_t t0, std::size_t t1) {
    fpenv.apply();
    for (std::size_t t = t0; t < t1; ++t) {
      const int i0 = (int)t * kRows, i1 = std::min(n, i0 + kRows);
      double* __restrict__ ci = c;
      double* __restrict__ gi = g;
      for (int i = i0; i < i1; ++i) ci[i] = gi[i] = 0.0;
      for (int k = 0; k < r; ++k) {
        const double* __restrict__ v = V + (std::size_t)k * n;
        const double ak = a[k], bk = b[k];
        for (int i = i0; i < i1; ++i) {
          const double x = v[i];
          ci[i] += x * ak;
          gi[i] += (x * x) * bk;
        }
      }
    }
  }
};

}  // namespace

void matvec_sq(const double* V, int n, int r, const double* a, const double* b,
               double* c, double* g, int nthreads) {
  if (n < 1) return;
  MatvecSqWorker worker(V, n, r, a, b, c, g);
  const std::size_t tasks = (std::size_t)((n + MatvecSqWorker::kRows - 1) / MatvecSqWorker::kRows);
  if (nthreads == 1 || tasks == 1) worker(0, tasks);
  else RcppParallel::parallelFor(0, tasks, worker, 1, nthreads);
}

bool chol_lower(double* A, int n) {
  for (int k = 0; k < n; ++k) {
    double* __restrict__ ak = A + (std::size_t)k * n;
    // column k less what the columns before it contribute, in their order
    int j = 0;
    for (; j + 4 <= k; j += 4) {
      const double* __restrict__ a0 = A + (std::size_t)j * n;
      const double* __restrict__ a1 = a0 + n;
      const double* __restrict__ a2 = a1 + n;
      const double* __restrict__ a3 = a2 + n;
      const double x0 = a0[k], x1 = a1[k], x2 = a2[k], x3 = a3[k];
      for (int r = k; r < n; ++r) {
        double t = ak[r];
        t -= a0[r] * x0;
        t -= a1[r] * x1;
        t -= a2[r] * x2;
        t -= a3[r] * x3;
        ak[r] = t;
      }
    }
    for (; j < k; ++j) {
      const double* __restrict__ a0 = A + (std::size_t)j * n;
      const double x0 = a0[k];
      for (int r = k; r < n; ++r) ak[r] -= a0[r] * x0;
    }
    double d = ak[k];
    if (!(d > 0.0) || !std::isfinite(d)) return false;
    d = std::sqrt(d);
    ak[k] = d;
    const double inv = 1.0 / d;
    for (int r = k + 1; r < n; ++r) ak[r] *= inv;
  }
  return true;
}

void matvec_cols(const double* A, int n, const double* x, double* y) {
  for (int i = 0; i < n; ++i) y[i] = 0.0;
  for (int j = 0; j < n; ++j) {
    const double xj = x[j];
    const double* a = A + (std::size_t)j * n;
    for (int i = 0; i < n; ++i) y[i] += a[i] * xj;
  }
}

void lower_solve(const double* L, int n, double* x, int from) {
  for (int j = from; j < n; ++j) {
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

double lower_inv_col_sumsq(const double* L, int n, int i, double* x) {
  for (int k = 0; k < n; ++k) x[k] = 0.0;
  x[i] = 1.0;
  lower_solve(L, n, x, i);
  double a = 0.0;
  for (int k = i; k < n; ++k) a += x[k] * x[k];
  return a;
}

double dot_from(const double* x, const double* y, int from, int n) {
  double t = 0.0;
  for (int k = from; k < n; ++k) t += x[k] * y[k];
  return t;
}

void tridiag(double* A, int n, double* d, double* e, double* tau,
             int nthreads) {
  if (n < 1) return;
  if (n == 1) {
    d[0] = A[0];
    return;
  }
  const int NB = 32;
  std::vector<double> Vb((std::size_t)n * NB), Wb((std::size_t)n * NB);
  std::vector<double> part((std::size_t)n * 16);
  double* V = Vb.data();
  double* W = Wb.data();
  for (int k0 = 0; k0 < n - 1; k0 += NB) {
    const int nb = std::min(NB, n - 1 - k0);
    for (int i = 0; i < nb; ++i) {
      const int k = k0 + i;
      double* __restrict__ ak = A + (std::size_t)k * n;
      // column k, rows k .. n-1, brought up to date with the reflectors of the block
      for (int l = 0; l < i; ++l) {
        const double* __restrict__ vl = V + (std::size_t)l * n;
        const double* __restrict__ wl = W + (std::size_t)l * n;
        const double wk = wl[k], vk = vl[k];
        for (int r = k; r < n; ++r) {
          double t = ak[r];
          t -= vl[r] * wk;
          t -= wl[r] * vk;
          ak[r] = t;
        }
      }
      d[k] = ak[k];
      // the reflector that maps (ak[k+1], ak[k+2..]) onto (beta, 0)
      const double alpha = ak[k + 1];
      double xnorm2 = 0.0;
      for (int r = k + 2; r < n; ++r) xnorm2 += ak[r] * ak[r];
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
      double* __restrict__ vi = V + (std::size_t)i * n;
      double* __restrict__ wi = W + (std::size_t)i * n;
      for (int r = 0; r <= k; ++r) vi[r] = 0.0;
      vi[k + 1] = 1.0;
      for (int r = k + 2; r < n; ++r) vi[r] = ak[r];
      for (int r = 0; r < n; ++r) wi[r] = 0.0;
      if (t == 0.0) continue;  // nothing to annihilate: the reflector is the identity
      // w = (trailing matrix as it was at the start of the block) v, from
      // its lower triangle
      const int lo = k + 1, m = n - lo, pieces = symv_pieces(m);
      if (pieces == 1) {
        symv_lower_cols(A, n, lo, n, vi, wi);
      } else {
        SymvWorker worker(A, n, lo, pieces, vi, part.data());
        if (nthreads == 1) worker(0, (std::size_t)pieces);
        else RcppParallel::parallelFor(0, (std::size_t)pieces, worker, 1, nthreads);
        // piece q holds rows from its first column on
        for (int q = 0; q < pieces; ++q) {
          const double* pq = part.data() + (std::size_t)q * n;
          for (int r = worker.start(q); r < n; ++r) wi[r] += pq[r];
        }
      }
      // less what the earlier reflectors of the block have changed in it
      for (int l = 0; l < i; ++l) {
        const double* __restrict__ vl = V + (std::size_t)l * n;
        const double* __restrict__ wl = W + (std::size_t)l * n;
        double s1 = 0.0, s2 = 0.0;
        for (int r = lo; r < n; ++r) {
          s1 += wl[r] * vi[r];
          s2 += vl[r] * vi[r];
        }
        for (int r = lo; r < n; ++r) {
          double u = wi[r];
          u -= vl[r] * s1;
          u -= wl[r] * s2;
          wi[r] = u;
        }
      }
      double dot = 0.0;
      for (int r = lo; r < n; ++r) {
        wi[r] *= t;
        dot += wi[r] * vi[r];
      }
      const double shift = -0.5 * t * dot;
      for (int r = lo; r < n; ++r) wi[r] += shift * vi[r];
    }
    // the rows and columns after the block
    const int k1 = k0 + nb;
    if (k1 < n) {
      Rank2kWorker worker(A, n, k1, nb, V, W);
      const std::size_t groups = (std::size_t)((n - k1 + CB - 1) / CB);
      if (nthreads == 1 || groups == 1) worker(0, groups);
      else RcppParallel::parallelFor(0, groups, worker, 1, nthreads);
    }
  }
  d[n - 1] = A[(std::size_t)(n - 1) * n + (n - 1)];
}

void apply_q(const double* A, int n, const double* tau, const double* Z,
             int nz, double* out, bool reverse, int nthreads) {
  if (nz < 1 || n < 1) return;
  ApplyQWorker worker(A, n, tau, Z, nz, out, reverse);
  const std::size_t groups = (std::size_t)((nz + CB - 1) / CB);
  if (nthreads == 1 || groups == 1) worker(0, groups);
  else RcppParallel::parallelFor(0, groups, worker, 1, nthreads);
}

void vdvt(const double* V, int n, int r, const double* w, double* C,
          int nthreads) {
  if (n < 1) return;
  VdvtWorker worker(V, n, r, w, C);
  const std::size_t groups = (std::size_t)((n + CB - 1) / CB);
  if (nthreads == 1 || groups == 1) worker(0, groups);
  else RcppParallel::parallelFor(0, groups, worker, 1, nthreads);
}

}  // namespace rr
