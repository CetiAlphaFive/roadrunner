// roadrunner -- src/rr_simd_kernels.h
//
// Kernel source; see rr_simd.h. No include guard: rr_simd.cpp includes this
// file once per build with RR_NS set to the namespace, RR_WIDE to 1 when a
// v4d fits one
// register, and RR_PAIR to 1 when a v4d is best held as two halves. Nothing here may call a library function (memcpy is
// a builtin) or pass a vector to a function that is not inlined.

namespace RR_NS {

#define RR_INLINE static inline __attribute__((always_inline))

// The vector types: four doubles (v4d) and four 64-bit integers (v4i).
#if RR_PAIR
// Two halves of two lanes. GCC keeps a 32-byte vector in memory when the
// target has no register of that size, which costs half the speed; the halves
// stay in registers.
typedef double v2d __attribute__((vector_size(16)));
typedef long long v2i __attribute__((vector_size(16)));
typedef unsigned long long v2u __attribute__((vector_size(16)));
struct v4d { v2d a, b; };
struct v4i { v2i a, b; };
RR_INLINE v4d splat(double c) { const v2d h = {c, c}; return {h, h}; }
RR_INLINE v4i splat_i(long long c) { const v2i h = {c, c}; return {h, h}; }
RR_INLINE double hsum(const v4d& s) { return (s.a[0] + s.a[1]) + (s.b[0] + s.b[1]); }
RR_INLINE void add0(v4d& s, double x) { s.a[0] += x; }
RR_INLINE v4d operator+(const v4d& x, const v4d& y) { return {x.a + y.a, x.b + y.b}; }
RR_INLINE v4d operator-(const v4d& x, const v4d& y) { return {x.a - y.a, x.b - y.b}; }
RR_INLINE v4d operator*(const v4d& x, const v4d& y) { return {x.a * y.a, x.b * y.b}; }
RR_INLINE v4d operator/(const v4d& x, const v4d& y) { return {x.a / y.a, x.b / y.b}; }
RR_INLINE v4d operator-(const v4d& x) { return {-x.a, -x.b}; }
RR_INLINE void operator+=(v4d& x, const v4d& y) { x.a += y.a; x.b += y.b; }
RR_INLINE void operator-=(v4d& x, const v4d& y) { x.a -= y.a; x.b -= y.b; }
RR_INLINE v4i operator+(const v4i& x, const v4i& y) { return {x.a + y.a, x.b + y.b}; }
RR_INLINE v4i operator-(const v4i& x, const v4i& y) { return {x.a - y.a, x.b - y.b}; }
RR_INLINE v4i operator&(const v4i& x, const v4i& y) { return {x.a & y.a, x.b & y.b}; }
RR_INLINE v4i operator|(const v4i& x, const v4i& y) { return {x.a | y.a, x.b | y.b}; }
RR_INLINE v4i operator~(const v4i& x) { return {~x.a, ~x.b}; }
RR_INLINE v4i shl52(const v4i& x) { return {x.a << 52, x.b << 52}; }
RR_INLINE v4i shr52(const v4i& x) { return {(v2i)((v2u)x.a >> 52), (v2i)((v2u)x.b >> 52)}; }
RR_INLINE v4i as_i(const v4d& x) { return {(v2i)x.a, (v2i)x.b}; }
RR_INLINE v4d as_d(const v4i& x) { return {(v2d)x.a, (v2d)x.b}; }
RR_INLINE v4i greater(const v4d& x, const v4d& y) { return {(v2i)(x.a > y.a), (v2i)(x.b > y.b)}; }
#else
typedef double v4d __attribute__((vector_size(32)));
typedef long long v4i __attribute__((vector_size(32)));
typedef unsigned long long v4u __attribute__((vector_size(32)));
#define splat(c) (v4d{(c), (c), (c), (c)})
#define splat_i(c) (v4i{(c), (c), (c), (c)})
RR_INLINE double hsum(const v4d& s) { return (s[0] + s[1]) + (s[2] + s[3]); }
RR_INLINE void add0(v4d& s, double x) { s[0] += x; }
#define shl52(x) ((x) << 52)
#define shr52(x) ((v4i)((v4u)(x) >> 52))
#define as_i(x) ((v4i)(x))
#define as_d(x) ((v4d)(x))
#define greater(x, y) ((v4i)((x) > (y)))
#endif

#define RR_LD(v, ptr) std::memcpy(&(v), (ptr), sizeof(v4d))
#define RR_ST(ptr, v) std::memcpy((ptr), &(v), sizeof(v4d))
#define RR_ZERO splat(0.0)
#define RR_ALL(c) splat(c)

// ---- least squares ---------------------------------------------------------
// Every sum has four partial sums, one per lane, and the leftover rows go to
// the first lane: the order of additions of rr_rows::rr_dot.

// out[k] += a . b_k for four / one b.
RR_INLINE void dot1x4(const double* a, const double* b0, const double* b1,
                      const double* b2, const double* b3, int m, double* out) {
  v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, va, vb;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    RR_LD(va, a + i);
    RR_LD(vb, b0 + i); s0 += va * vb;
    RR_LD(vb, b1 + i); s1 += va * vb;
    RR_LD(vb, b2 + i); s2 += va * vb;
    RR_LD(vb, b3 + i); s3 += va * vb;
  }
  for (; i < m; ++i) {
    add0(s0, a[i] * b0[i]); add0(s1, a[i] * b1[i]);
    add0(s2, a[i] * b2[i]); add0(s3, a[i] * b3[i]);
  }
  out[0] += hsum(s0); out[1] += hsum(s1); out[2] += hsum(s2); out[3] += hsum(s3);
}

RR_INLINE double dot1(const double* a, const double* b, int m) {
  v4d s = RR_ZERO, va, vb;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    RR_LD(va, a + i); RR_LD(vb, b + i);
    s += va * vb;
  }
  for (; i < m; ++i) add0(s, a[i] * b[i]);
  return hsum(s);
}

#if RR_WIDE
// g_j[k] += a_j . b_k for three a and four b.
RR_INLINE void dot3x4(const double* a0, const double* a1, const double* a2,
                      const double* b0, const double* b1, const double* b2,
                      const double* b3, int m, double* g0, double* g1,
                      double* g2) {
  v4d s00 = RR_ZERO, s01 = s00, s02 = s00, s03 = s00;
  v4d s10 = s00, s11 = s00, s12 = s00, s13 = s00;
  v4d s20 = s00, s21 = s00, s22 = s00, s23 = s00;
  v4d x0, x1, x2, b;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    RR_LD(x0, a0 + i); RR_LD(x1, a1 + i); RR_LD(x2, a2 + i);
    RR_LD(b, b0 + i); s00 += x0 * b; s10 += x1 * b; s20 += x2 * b;
    RR_LD(b, b1 + i); s01 += x0 * b; s11 += x1 * b; s21 += x2 * b;
    RR_LD(b, b2 + i); s02 += x0 * b; s12 += x1 * b; s22 += x2 * b;
    RR_LD(b, b3 + i); s03 += x0 * b; s13 += x1 * b; s23 += x2 * b;
  }
  for (; i < m; ++i) {
    add0(s00, a0[i] * b0[i]); add0(s01, a0[i] * b1[i]);
    add0(s02, a0[i] * b2[i]); add0(s03, a0[i] * b3[i]);
    add0(s10, a1[i] * b0[i]); add0(s11, a1[i] * b1[i]);
    add0(s12, a1[i] * b2[i]); add0(s13, a1[i] * b3[i]);
    add0(s20, a2[i] * b0[i]); add0(s21, a2[i] * b1[i]);
    add0(s22, a2[i] * b2[i]); add0(s23, a2[i] * b3[i]);
  }
  g0[0] += hsum(s00); g0[1] += hsum(s01); g0[2] += hsum(s02); g0[3] += hsum(s03);
  g1[0] += hsum(s10); g1[1] += hsum(s11); g1[2] += hsum(s12); g1[3] += hsum(s13);
  g2[0] += hsum(s20); g2[1] += hsum(s21); g2[2] += hsum(s22); g2[3] += hsum(s23);
}
#endif

// G (p x p by rows, entries j <= k) += X'VX and c += X'Vy over m rows. v may
// be null (unit weights) and y may be null (no c). T holds 3 m doubles.
static void gram(const double* X, std::size_t ld, int p, const double* v,
                 const double* y, int m, double* T, double* G, double* c) {
  const int nj = RR_WIDE ? 3 : 1;
  for (int j = 0; j < p; j += nj) {
    const int jn = j + nj < p ? nj : p - j;
    const double* a[3] = {X, X, X};
    for (int t = 0; t < jn; ++t) {
      a[t] = X + (std::size_t)(j + t) * ld;
      if (v) {
        double* tj = T + (std::size_t)t * m;
        v4d x, u;
        int i = 0;
        for (; i + 3 < m; i += 4) {
          RR_LD(x, a[t] + i); RR_LD(u, v + i);
          x = u * x;
          RR_ST(tj + i, x);
        }
        for (; i < m; ++i) tj[i] = v[i] * a[t][i];
        a[t] = tj;
      }
    }
    for (int t = 0; t < jn; ++t) {
      double* Gt = G + (std::size_t)(j + t) * p;
      for (int k = j + t; k < j + jn; ++k)
        Gt[k] += dot1(a[t], X + (std::size_t)k * ld, m);
      if (c) c[j + t] += dot1(a[t], y, m);
    }
    int k = j + jn;
    for (; k + 3 < p; k += 4) {
      const double* b = X + (std::size_t)k * ld;
#if RR_WIDE
      if (jn == 3) {
        dot3x4(a[0], a[1], a[2], b, b + ld, b + 2 * ld, b + 3 * ld, m,
               G + (std::size_t)j * p + k, G + (std::size_t)(j + 1) * p + k,
               G + (std::size_t)(j + 2) * p + k);
        continue;
      }
#endif
      for (int t = 0; t < jn; ++t)
        dot1x4(a[t], b, b + ld, b + 2 * ld, b + 3 * ld, m,
               G + (std::size_t)(j + t) * p + k);
    }
    for (; k < p; ++k)
      for (int t = 0; t < jn; ++t)
        G[(std::size_t)(j + t) * p + k] += dot1(a[t], X + (std::size_t)k * ld, m);
  }
}

// f = f + sg * (b0 x0 + ...), one term after the other, four columns a sweep.
RR_INLINE void add4(double* f, const double* x0, const double* x1,
                    const double* x2, const double* x3, double b0, double b1,
                    double b2, double b3, int m) {
  const v4d v0 = RR_ALL(b0), v1 = RR_ALL(b1), v2 = RR_ALL(b2), v3 = RR_ALL(b3);
  v4d s, x;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    RR_LD(s, f + i);
    RR_LD(x, x0 + i); s += v0 * x;
    RR_LD(x, x1 + i); s += v1 * x;
    RR_LD(x, x2 + i); s += v2 * x;
    RR_LD(x, x3 + i); s += v3 * x;
    RR_ST(f + i, s);
  }
  for (; i < m; ++i)
    f[i] = (((f[i] + b0 * x0[i]) + b1 * x1[i]) + b2 * x2[i]) + b3 * x3[i];
}

RR_INLINE void add1(double* f, const double* x0, double b0, int m) {
  const v4d v0 = RR_ALL(b0);
  v4d s, x;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    RR_LD(s, f + i); RR_LD(x, x0 + i);
    s += v0 * x;
    RR_ST(f + i, s);
  }
  for (; i < m; ++i) f[i] += b0 * x0[i];
}

// f = X b over m rows.
static void lincomb(const double* X, std::size_t ld, int p, const double* b,
                    int m, double* f) {
  for (int i = 0; i < m; ++i) f[i] = 0.0;
  int j = 0;
  for (; j + 3 < p; j += 4) {
    const double* x = X + (std::size_t)j * ld;
    add4(f, x, x + ld, x + 2 * ld, x + 3 * ld, b[j], b[j + 1], b[j + 2],
         b[j + 3], m);
  }
  for (; j < p; ++j) add1(f, X + (std::size_t)j * ld, b[j], m);
}

// g += X'r over m rows.
static void tdots(const double* X, std::size_t ld, int p, const double* r,
                  int m, double* g) {
  int j = 0;
  for (; j + 3 < p; j += 4) {
    const double* x = X + (std::size_t)j * ld;
    dot1x4(r, x, x + ld, x + 2 * ld, x + 3 * ld, m, g + j);
  }
  for (; j < p; ++j) g[j] += dot1(r, X + (std::size_t)j * ld, m);
}

// h = the squared lengths of L^-1 x_i over m rows, by forward substitution a
// column at a time (L by rows). Z is m x p working space.
static void hat(const double* X, std::size_t ld, int p, const double* L, int m,
                double* Z, std::size_t ldz, double* h) {
  for (int i = 0; i < m; ++i) h[i] = 0.0;
  for (int j = 0; j < p; ++j) {
    const double* Lj = L + (std::size_t)j * p;
    const double* xj = X + (std::size_t)j * ld;
    double* zj = Z + (std::size_t)j * ldz;
    std::memcpy(zj, xj, sizeof(double) * (std::size_t)m);
    int k = 0;
    for (; k + 3 < j; k += 4) {
      const double* z = Z + (std::size_t)k * ldz;
      add4(zj, z, z + ldz, z + 2 * ldz, z + 3 * ldz, -Lj[k], -Lj[k + 1],
           -Lj[k + 2], -Lj[k + 3], m);
    }
    for (; k < j; ++k) add1(zj, Z + (std::size_t)k * ldz, -Lj[k], m);
    const v4d l = RR_ALL(Lj[j]);
    v4d z, s;
    int i = 0;
    for (; i + 3 < m; i += 4) {
      RR_LD(z, zj + i); RR_LD(s, h + i);
      z = z / l;
      s += z * z;
      RR_ST(zj + i, z); RR_ST(h + i, s);
    }
    for (; i < m; ++i) {
      zj[i] /= Lj[j];
      h[i] += zj[i] * zj[i];
    }
  }
}

// x * 0 is zero for a finite x and NaN otherwise.
static bool all_finite(const double* x, std::size_t n) {
  std::size_t i = 0;
  while (i + 16 <= n) {
    const std::size_t end = n - i > 4096 ? i + 4096 : n;
    const v4d zero = RR_ZERO;
    v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, v;
    for (; i + 16 <= end; i += 16) {
      RR_LD(v, x + i); s0 += v * zero;
      RR_LD(v, x + i + 4); s1 += v * zero;
      RR_LD(v, x + i + 8); s2 += v * zero;
      RR_LD(v, x + i + 12); s3 += v * zero;
    }
    const v4d s = (s0 + s1) + (s2 + s3);
    if (!(hsum(s) == 0.0)) return false;
  }
  double t = 0.0;
  for (; i < n; ++i) t += x[i] * 0.0;
  return t == 0.0;
}

// ---- elastic net -----------------------------------------------------------

// One pass of cd_sweep over m rows (m a multiple of four except in the last
// tile): NU columns to take out of q, ND columns to correlate with it. WR is
// false when q does not change.
template <int NU, int ND, bool WR, bool SUM>
static void sweep_tile(double* q, const double* w, const double* const* xu,
                       const double* du, double d0, const double* const* xn,
                       int off, int m, double* acc, double* acc_sum) {
  v4d g0 = RR_ZERO, g1 = g0, g2 = g0, g3 = g0, ss = g0;
  if (ND > 0) RR_LD(g0, acc);
  if (ND > 1) RR_LD(g1, acc + 4);
  if (ND > 2) RR_LD(g2, acc + 8);
  if (ND > 3) RR_LD(g3, acc + 12);
  if (SUM) RR_LD(ss, acc_sum);
  const double e0 = NU > 0 ? du[0] : 0.0, e1 = NU > 1 ? du[1] : 0.0;
  const double e2 = NU > 2 ? du[2] : 0.0, e3 = NU > 3 ? du[3] : 0.0;
  const v4d vd = RR_ALL(d0);
  const v4d v0 = RR_ALL(e0), v1 = RR_ALL(e1), v2 = RR_ALL(e2), v3 = RR_ALL(e3);
  const double* u0 = NU > 0 ? xu[0] + off : 0;
  const double* u1 = NU > 1 ? xu[1] + off : 0;
  const double* u2 = NU > 2 ? xu[2] + off : 0;
  const double* u3 = NU > 3 ? xu[3] + off : 0;
  const double* n0 = ND > 0 ? xn[0] + off : 0;
  const double* n1 = ND > 1 ? xn[1] + off : 0;
  const double* n2 = ND > 2 ? xn[2] + off : 0;
  const double* n3 = ND > 3 ? xn[3] + off : 0;
  q += off;
  w += off;
  int i = 0;
  v4d a, b, x;
  for (; i + 3 < m; i += 4) {
    RR_LD(a, q + i);
    if (WR) {
      b = vd;
      if (NU > 0) { RR_LD(x, u0 + i); b += v0 * x; }
      if (NU > 1) { RR_LD(x, u1 + i); b += v1 * x; }
      if (NU > 2) { RR_LD(x, u2 + i); b += v2 * x; }
      if (NU > 3) { RR_LD(x, u3 + i); b += v3 * x; }
      RR_LD(x, w + i);
      a -= x * b;
      RR_ST(q + i, a);
    }
    if (ND > 0) { RR_LD(x, n0 + i); g0 += x * a; }
    if (ND > 1) { RR_LD(x, n1 + i); g1 += x * a; }
    if (ND > 2) { RR_LD(x, n2 + i); g2 += x * a; }
    if (ND > 3) { RR_LD(x, n3 + i); g3 += x * a; }
    if (SUM) ss += a;
  }
  for (; i < m; ++i) {
    if (WR) {
      double t = d0;
      if (NU > 0) t += e0 * u0[i];
      if (NU > 1) t += e1 * u1[i];
      if (NU > 2) t += e2 * u2[i];
      if (NU > 3) t += e3 * u3[i];
      q[i] -= w[i] * t;
    }
    if (ND > 0) add0(g0, n0[i] * q[i]);
    if (ND > 1) add0(g1, n1[i] * q[i]);
    if (ND > 2) add0(g2, n2[i] * q[i]);
    if (ND > 3) add0(g3, n3[i] * q[i]);
    if (SUM) add0(ss, q[i]);
  }
  if (ND > 0) RR_ST(acc, g0);
  if (ND > 1) RR_ST(acc + 4, g1);
  if (ND > 2) RR_ST(acc + 8, g2);
  if (ND > 3) RR_ST(acc + 12, g3);
  if (SUM) RR_ST(acc_sum, ss);
}

// Weighted cross products of ND columns over m rows, lower triangle by rows
// (00, 10, 11, 20, 21, 22, 30, ...), added to acc (four lanes each).
template <int ND>
static void cross_tile(const double* w, const double* const* xn, int off,
                       int m, double* acc) {
  w += off;
  for (int j = 0; j < ND; ++j) {
    double* aj = acc + 4 * (j * (j + 1) / 2);
    const double* xj = xn[j] + off;
    const double* n0 = xn[0] + off;
    const double* n1 = j > 0 ? xn[1] + off : 0;
    const double* n2 = j > 1 ? xn[2] + off : 0;
    const double* n3 = j > 2 ? xn[3] + off : 0;
    v4d s0, s1 = RR_ZERO, s2 = s1, s3 = s1, t, x;
    RR_LD(s0, aj);
    if (j > 0) RR_LD(s1, aj + 4);
    if (j > 1) RR_LD(s2, aj + 8);
    if (j > 2) RR_LD(s3, aj + 12);
    int i = 0;
#define RR_CROSS(EXTRA)                              \
    for (; i + 3 < m; i += 4) {                      \
      RR_LD(t, w + i); RR_LD(x, xj + i); t = t * x;  \
      RR_LD(x, n0 + i); s0 += t * x;                 \
      EXTRA                                          \
    }
    if (j == 0) {
      RR_CROSS()
    } else if (j == 1) {
      RR_CROSS(RR_LD(x, n1 + i); s1 += t * x;)
    } else if (j == 2) {
      RR_CROSS(RR_LD(x, n1 + i); s1 += t * x; RR_LD(x, n2 + i); s2 += t * x;)
    } else {
      RR_CROSS(RR_LD(x, n1 + i); s1 += t * x; RR_LD(x, n2 + i); s2 += t * x;
               RR_LD(x, n3 + i); s3 += t * x;)
    }
#undef RR_CROSS
    for (; i < m; ++i) {
      const double e = w[i] * xj[i];
      add0(s0, e * n0[i]);
      if (j > 0) add0(s1, e * n1[i]);
      if (j > 1) add0(s2, e * n2[i]);
      if (j > 2) add0(s3, e * n3[i]);
    }
    RR_ST(aj, s0);
    if (j > 0) RR_ST(aj + 4, s1);
    if (j > 1) RR_ST(aj + 8, s2);
    if (j > 2) RR_ST(aj + 12, s3);
  }
}

typedef void (*TileFn)(double*, const double*, const double* const*,
                       const double*, double, const double* const*, int, int,
                       double*, double*);

template <int NU, bool WR, bool SUM>
static TileFn pick_nd(int nd) {
  switch (nd) {
    case 0: return sweep_tile<NU, 0, WR, SUM>;
    case 1: return sweep_tile<NU, 1, WR, SUM>;
    case 2: return sweep_tile<NU, 2, WR, SUM>;
    case 3: return sweep_tile<NU, 3, WR, SUM>;
    default: return sweep_tile<NU, 4, WR, SUM>;
  }
}

template <bool SUM>
static TileFn pick(int nu, int nd, bool wr) {
  if (!wr) return pick_nd<0, false, SUM>(nd);
  switch (nu) {
    case 0: return pick_nd<0, true, SUM>(nd);
    case 1: return pick_nd<1, true, SUM>(nd);
    case 2: return pick_nd<2, true, SUM>(nd);
    case 3: return pick_nd<3, true, SUM>(nd);
    default: return pick_nd<4, true, SUM>(nd);
  }
}

// q -= w * (d0 + sum_k du[k] xu[k]) over the nu <= 4 columns xu, then
// g[k] = xn[k] . q for the nd <= 4 columns xn, all in one pass. With C given,
// also C[4 a + b] = sum w xn[a] xn[b] (both triangles). Returns sum(q) when
// want_sum is set, else zero.
static double cd_sweep(double* q, const double* w, int nu,
                       const double* const* xu, const double* du, double d0,
                       int nd, const double* const* xn, int n, double* g,
                       double* C, bool want_sum) {
  const int tile = 512;  // rows; all columns of a tile fit the first cache
  double acc[16] = {0.0}, cr[40] = {0.0}, sm[4] = {0.0};
  const bool wr = nu > 0 || d0 != 0.0;
  const TileFn f = want_sum ? pick<true>(nu, nd, wr) : pick<false>(nu, nd, wr);
  for (int off = 0; off < n; off += tile) {
    const int m = n - off < tile ? n - off : tile;
    f(q, w, xu, du, d0, xn, off, m, acc, sm);
    if (C) {
      if (nd == 4) cross_tile<4>(w, xn, off, m, cr);
      else if (nd == 3) cross_tile<3>(w, xn, off, m, cr);
      else if (nd == 2) cross_tile<2>(w, xn, off, m, cr);
      else if (nd == 1) cross_tile<1>(w, xn, off, m, cr);
    }
  }
  for (int k = 0; k < nd; ++k)
    g[k] = (acc[4 * k] + acc[4 * k + 1]) + (acc[4 * k + 2] + acc[4 * k + 3]);
  if (C) {
    for (int a = 0; a < nd; ++a) {
      for (int b = 0; b <= a; ++b) {
        const double* s = cr + 4 * (a * (a + 1) / 2 + b);
        C[4 * a + b] = C[4 * b + a] = (s[0] + s[1]) + (s[2] + s[3]);
      }
    }
  }
  return want_sum ? (sm[0] + sm[1]) + (sm[2] + sm[3]) : 0.0;
}

// f = a0 + sum_j b[j] x[j] over k columns.
static void lincomb_ptr(const double* const* x, const double* b, int k,
                        double a0, int n, double* f) {
  const int tile = 512;
  for (int off = 0; off < n; off += tile) {
    const int m = n - off < tile ? n - off : tile;
    double* fo = f + off;
    for (int i = 0; i < m; ++i) fo[i] = a0;
    int j = 0;
    for (; j + 3 < k; j += 4)
      add4(fo, x[j] + off, x[j + 1] + off, x[j + 2] + off, x[j + 3] + off,
           b[j], b[j + 1], b[j + 2], b[j + 3], m);
    for (; j < k; ++j) add1(fo, x[j] + off, b[j], m);
  }
}

static double sum(const double* a, int n) {
  v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, v;
  int i = 0;
  for (; i + 15 < n; i += 16) {
    RR_LD(v, a + i); s0 += v;
    RR_LD(v, a + i + 4); s1 += v;
    RR_LD(v, a + i + 8); s2 += v;
    RR_LD(v, a + i + 12); s3 += v;
  }
  const v4d s = (s0 + s1) + (s2 + s3);
  double t = hsum(s);
  for (; i < n; ++i) t += a[i];
  return t;
}

// Weighted mean of x and weighted mean square about it (weights sum to one).
static void moments(const double* x, const double* w, int n, double& mean,
                    double& var) {
  v4d s0 = RR_ZERO, s1 = s0, a, b;
  int i = 0;
  for (; i + 7 < n; i += 8) {
    RR_LD(a, x + i); RR_LD(b, w + i); s0 += b * a;
    RR_LD(a, x + i + 4); RR_LD(b, w + i + 4); s1 += b * a;
  }
  v4d s = s0 + s1;
  double t = hsum(s);
  for (; i < n; ++i) t += w[i] * x[i];
  const v4d m = RR_ALL(t);
  const v4d zero = RR_ZERO;
  s0 = zero;
  s1 = zero;
  for (i = 0; i + 7 < n; i += 8) {
    RR_LD(a, x + i); RR_LD(b, w + i); a -= m; s0 += b * a * a;
    RR_LD(a, x + i + 4); RR_LD(b, w + i + 4); a -= m; s1 += b * a * a;
  }
  s = s0 + s1;
  double u = hsum(s);
  for (; i < n; ++i) u += w[i] * (x[i] - t) * (x[i] - t);
  mean = t;
  var = u;
}

static void center_scale(double* x, int n, double c, double s) {
  const v4d vc = RR_ALL(c), vs = RR_ALL(s);
  v4d a;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    RR_LD(a, x + i);
    a = (a - vc) / vs;
    RR_ST(x + i, a);
  }
  for (; i < n; ++i) x[i] = (x[i] - c) / s;
}

// mask ? a : b, lane by lane.
RR_INLINE void select(const v4i& mask, const v4d& a, const v4d& b, v4d& out) {
  out = as_d((mask & as_i(a)) | (~mask & as_i(b)));
}

// x = exp(x) for |x| <= 700 (larger values are pulled in). x = k log 2 + r
// with |r| <= log(2)/2, and the Taylor series of exp(r) to r^13 (truncation
// error below 5e-18): within about one unit in the last place.
RR_INLINE void vexp(v4d& x) {
  const v4d hi = RR_ALL(700.0), lo = RR_ALL(-700.0);
  select(greater(x, hi), hi, x, x);
  select(greater(lo, x), lo, x, x);
  const v4d magic = RR_ALL(6755399441055744.0);  // 1.5 * 2^52
  const v4d l2e = RR_ALL(1.4426950408889634074);
  const v4d ln2h = RR_ALL(6.93147180369123816490e-01);
  const v4d ln2l = RR_ALL(1.90821492927058770002e-10);
  const v4d t = x * l2e + magic;
  const v4d k = t - magic;
  const v4d r = (x - k * ln2h) - k * ln2l;
  const v4d c13 = RR_ALL(1.0 / 6227020800.0), c12 = RR_ALL(1.0 / 479001600.0);
  const v4d c11 = RR_ALL(1.0 / 39916800.0), c10 = RR_ALL(1.0 / 3628800.0);
  const v4d c9 = RR_ALL(1.0 / 362880.0), c8 = RR_ALL(1.0 / 40320.0);
  const v4d c7 = RR_ALL(1.0 / 5040.0), c6 = RR_ALL(1.0 / 720.0);
  const v4d c5 = RR_ALL(1.0 / 120.0), c4 = RR_ALL(1.0 / 24.0);
  const v4d c3 = RR_ALL(1.0 / 6.0), c2 = RR_ALL(0.5), one = RR_ALL(1.0);
  const v4d r2 = r * r, r4 = r2 * r2;
  const v4d hi8 = ((c10 + c11 * r) + (c12 + c13 * r) * r2);
  const v4d mid = ((c6 + c7 * r) + (c8 + c9 * r) * r2);
  const v4d low = ((c2 + c3 * r) + (c4 + c5 * r) * r2);
  const v4d poly = low + r4 * (mid + r4 * hi8);
  const v4d e = one + (r + r2 * poly);
  // The low bits of t hold k; add it to the exponent of e.
  const v4i sh = shl52(as_i(t));
  x = as_d(as_i(e) + sh);
}

// x = log(x) for a positive normal x (the method and constants of fdlibm's
// e_log.c; error below one unit in the last place).
RR_INLINE void vlog(v4d& x) {
  const v4i ix = as_i(x);
  const v4i off = splat_i(0x3fe6a09e667f3bcdLL);  // sqrt(1/2)
  const v4i emask = splat_i((long long)0xfff0000000000000ULL);
  const v4i d = ix - off;
  const v4i m = ix - (d & emask);                // x / 2^k in [sqrt(1/2), sqrt(2))
  // k as a double: the biased exponent field shifted into a mantissa.
  const v4i bias = splat_i(1024LL << 52);
  const v4i kb = shr52(d + bias);
  const v4i mb = splat_i(0x4330000000000000LL);   // 2^52
  const v4d sub = RR_ALL(4503599627370496.0 + 1024.0);
  const v4d k = as_d(kb | mb) - sub;
  const v4d one = RR_ALL(1.0), two = RR_ALL(2.0), half = RR_ALL(0.5);
  const v4d f = as_d(m) - one;
  const v4d s = f / (two + f);
  const v4d z = s * s, w = z * z;
  const v4d l1 = RR_ALL(6.666666666666735130e-01), l2 = RR_ALL(3.999999999940941908e-01);
  const v4d l3 = RR_ALL(2.857142874366239149e-01), l4 = RR_ALL(2.222219843214978396e-01);
  const v4d l5 = RR_ALL(1.818357216161805012e-01), l6 = RR_ALL(1.531383769920937332e-01);
  const v4d l7 = RR_ALL(1.479819860511658591e-01);
  const v4d t1 = w * (l2 + w * (l4 + w * l6));
  const v4d t2 = z * (l1 + w * (l3 + w * (l5 + w * l7)));
  const v4d r = t2 + t1;
  const v4d hfsq = half * f * f;
  const v4d ln2h = RR_ALL(6.93147180369123816490e-01);
  const v4d ln2l = RR_ALL(1.90821492927058770002e-10);
  x = k * ln2h - ((hfsq - (s * (hfsq + r) + k * ln2l)) - f);
}

// pr = 1 / (1 + exp(-eta)).
static void sigmoid(const double* eta, int n, double* pr) {
  const v4d one = RR_ALL(1.0);
  for (int i = 0; i < n; i += 4) {
    const int m = n - i < 4 ? n - i : 4;
    double buf[4] = {0.0};
    v4d x;
    if (m == 4) {
      RR_LD(x, eta + i);
    } else {
      for (int k = 0; k < m; ++k) buf[k] = eta[i + k];
      RR_LD(x, buf);
    }
    x = -x;
    vexp(x);
    x = one / (one + x);
    if (m == 4) {
      RR_ST(pr + i, x);
    } else {
      RR_ST(buf, x);
      for (int k = 0; k < m; ++k) pr[i + k] = buf[k];
    }
  }
}

// The quadratic approximation at the fitted probabilities pr: q = w (y - p)
// and v = w p (1 - p), where a pr within lo of 0 or 1 counts as p = 0 or 1
// with lo in place of p (1 - p).
static void newton(const double* y, const double* pr, const double* w, int n,
                   double lo, double* v, double* q) {
  const v4d one = RR_ALL(1.0), zero = RR_ZERO;
  const v4d a = RR_ALL(lo), b = RR_ALL(1.0 - lo);
  int i = 0;
  for (; i + 3 < n; i += 4) {
    v4d p, wi, yi, wt;
    RR_LD(p, pr + i); RR_LD(wi, w + i); RR_LD(yi, y + i);
    const v4i low = greater(a, p), high = greater(p, b);
    wt = p * (one - p);
    select(low | high, a, wt, wt);
    select(low, zero, p, p);
    select(high, one, p, p);
    wt = wi * wt;
    p = wi * (yi - p);
    RR_ST(v + i, wt); RR_ST(q + i, p);
  }
  for (; i < n; ++i) {
    double p = pr[i], wt = p * (1.0 - p);
    if (p < lo) { p = 0.0; wt = lo; }
    else if (p > 1.0 - lo) { p = 1.0; wt = lo; }
    v[i] = w[i] * wt;
    q[i] = w[i] * (y[i] - p);
  }
}

// sum_i w_i log(p_i if y_i > 0.5, else 1 - p_i), p clamped to [lo, 1 - lo].
static double loglik(const double* y, const double* pr, const double* w, int n,
                     double lo) {
  const v4d one = RR_ALL(1.0), half = RR_ALL(0.5);
  const v4d a = RR_ALL(lo), b = RR_ALL(1.0 - lo);
  v4d s = RR_ZERO;
  for (int i = 0; i < n; i += 4) {
    const int m = n - i < 4 ? n - i : 4;
    v4d vy, p, vw;
    if (m == 4) {
      RR_LD(vy, y + i); RR_LD(p, pr + i); RR_LD(vw, w + i);
    } else {
      double by[4] = {0.0}, bp[4] = {0.5, 0.5, 0.5, 0.5}, bw[4] = {0.0};
      for (int k = 0; k < m; ++k) {
        by[k] = y[i + k]; bp[k] = pr[i + k]; bw[k] = w[i + k];
      }
      RR_LD(vy, by); RR_LD(p, bp); RR_LD(vw, bw);
    }
    select(greater(a, p), a, p, p);
    select(greater(p, b), b, p, p);
    const v4d c = one - p;
    select(greater(vy, half), p, c, p);
    vlog(p);
    s += vw * p;
  }
  return hsum(s);
}

// Class probabilities of K linear predictors. ex[k] = exp(eta[k] - ref), with
// eta[k] - ref held to [-250, 250], and inv = 1 / (sum of ex over the classes),
// so class k has probability ex[k] * inv, written to pr[k] unless pr is null.
// With one < 0, ref is set to the row's mean predictor and every class is done;
// otherwise only class `one` has a new predictor. Returns
// sum_i w_i sum_k y[k]_i log(probability), which needs one logarithm per row.
static double softmax(int K, int one, const double* const* eta, const double* const* y,
                      const double* w, int n, double* ref, double* const* ex, double* inv,
                      double* const* pr) {
  const v4d top = RR_ALL(250.0), low = RR_ALL(-250.0), kk = RR_ALL((double)K), unit = RR_ALL(1.0);
  v4d total = RR_ZERO;
  for (int i = 0; i < n; i += 4) {
    const int m = n - i < 4 ? n - i : 4;
    double buf[4] = {0.0};
    v4d mean = RR_ZERO, sum = RR_ZERO, fit = RR_ZERO, ys = RR_ZERO, x, v;
#define RR_GET(to, from)                              \
    if (m == 4) {                                     \
      RR_LD(to, (from) + i);                          \
    } else {                                          \
      for (int h = 0; h < 4; ++h) buf[h] = h < m ? (from)[i + h] : 0.0; \
      RR_LD(to, buf);                                 \
    }
#define RR_PUT(to, from)                              \
    if (m == 4) {                                     \
      RR_ST((to) + i, from);                          \
    } else {                                          \
      RR_ST(buf, from);                               \
      for (int h = 0; h < m; ++h) (to)[i + h] = buf[h]; \
    }
    if (one < 0) {
      for (int k = 0; k < K; ++k) {
        RR_GET(x, eta[k])
        mean += x;
      }
      mean = mean / kk;
      RR_PUT(ref, mean)
    } else {
      RR_GET(mean, ref)
    }
    for (int k = 0; k < K; ++k) {
      RR_GET(x, eta[k])
      x = x - mean;
      select(greater(x, top), top, x, x);
      select(greater(low, x), low, x, x);
      RR_GET(v, y[k])
      fit += v * x;
      ys += v;
      if (one < 0 || one == k) {
        vexp(x);
        RR_PUT(ex[k], x)
      } else {
        RR_GET(x, ex[k])
      }
      sum += x;
    }
    if (m < 4) {                     // lanes without a row: any positive sum will do
      RR_ST(buf, sum);
      for (int h = m; h < 4; ++h) buf[h] = 1.0;
      RR_LD(sum, buf);
    }
    const v4d r = unit / sum;
    RR_PUT(inv, r)
    for (int k = 0; pr != nullptr && k < K; ++k) {
      RR_GET(x, ex[k])
      x = x * r;
      RR_PUT(pr[k], x)
    }
    vlog(sum);
    RR_GET(v, w)
    total += v * (fit - ys * sum);
#undef RR_GET
#undef RR_PUT
  }
  return hsum(total);
}

// The working weights and residual of one class with probability p = ex * inv:
// v = w max(p (1 - p), lo) and q = w (y - p).
static void class_newton(const double* y, const double* ex, const double* inv, const double* w,
                         int n, double lo, double* v, double* q) {
  const v4d one = RR_ALL(1.0), a = RR_ALL(lo);
  int i = 0;
  for (; i + 3 < n; i += 4) {
    v4d p, r, wi, yi, wt;
    RR_LD(p, ex + i); RR_LD(r, inv + i); RR_LD(wi, w + i); RR_LD(yi, y + i);
    p = p * r;
    wt = p * (one - p);
    select(greater(a, wt), a, wt, wt);
    wt = wi * wt;
    p = wi * (yi - p);
    RR_ST(v + i, wt); RR_ST(q + i, p);
  }
  for (; i < n; ++i) {
    const double p = ex[i] * inv[i], wt = p * (1.0 - p);
    v[i] = w[i] * (lo > wt ? lo : wt);
    q[i] = w[i] * (y[i] - p);
  }
}

#include "hal_bit_kernel.h"
#include "hal_ramp_kernel.h"
#include "svm_kernel.h"

static const Kernels table = {gram, lincomb, tdots, hat, all_finite, cd_sweep,
                              lincomb_ptr, sum, moments, center_scale, sigmoid,
                              newton, loglik, bit_sweep, ramp_sums4, svm_rbf,
                              svm_update, svm_score, svm_lincombs, svm_add_rows,
                              svm_cross, svm_sums, softmax, class_newton};

#undef RR_INLINE
#undef splat
#undef splat_i
#undef shl52
#undef shr52
#undef as_i
#undef as_d
#undef greater
#undef RR_LD
#undef RR_ST
#undef RR_ZERO
#undef RR_ALL

}  // namespace RR_NS
