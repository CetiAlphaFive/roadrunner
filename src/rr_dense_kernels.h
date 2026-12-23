// The innermost loops of rr_dense.cpp, written with the vector types of GCC
// and clang. No include guard: rr_dense.cpp includes this file once for each
// instruction set, inside a namespace of its own, with
//
//   RR_VL   doubles in a vector register (2, 4 or 8)
//   RR_MU   vectors in a column of a tile
//   RR_NR   columns of a tile (4, 6 or 8)
//
// defined, and under a target pragma. For that reason nothing here may use a
// function or template from elsewhere: it would be compiled for that
// instruction set and could then be picked by the linker for the others.
//
// Every version gives the same bits. A product and the sum it goes into are
// two operations (never one fused instruction), the terms of an entry are
// added in the order of k, and where a sum is cut into partial sums (dot,
// symv4) their number is fixed and not that of the register.

typedef double V __attribute__((vector_size(RR_VL * 8)));
typedef double VU __attribute__((vector_size(RR_VL * 8), aligned(8), may_alias));
#define RR_LD(p) (*(const VU*)(p))
#define RR_ST(p, v) (*(VU*)(p) = (v))

static const int MR = RR_VL * RR_MU;
static const int NR = RR_NR;

#if RR_MU == 3
#define RR_U(X, r) X(r, 0) X(r, 1) X(r, 2)
#else
#define RR_U(X, r) X(r, 0) X(r, 1)
#endif
#if RR_NR == 8
#define RR_R(X) RR_U(X, 0) RR_U(X, 1) RR_U(X, 2) RR_U(X, 3) \
                RR_U(X, 4) RR_U(X, 5) RR_U(X, 6) RR_U(X, 7)
#define RR_C(X) X(0) X(1) X(2) X(3) X(4) X(5) X(6) X(7)
#elif RR_NR == 6
#define RR_R(X) RR_U(X, 0) RR_U(X, 1) RR_U(X, 2) RR_U(X, 3) RR_U(X, 4) RR_U(X, 5)
#define RR_C(X) X(0) X(1) X(2) X(3) X(4) X(5)
#else
#define RR_R(X) RR_U(X, 0) RR_U(X, 1) RR_U(X, 2) RR_U(X, 3)
#define RR_C(X) X(0) X(1) X(2) X(3)
#endif

// A tile of a matrix product: for r < NR and m < MR,
//   C[r * ldc + m] += (or -=) sum over k < K of P[k * MR + m] Q[k * qk + r * qr]
#define RR_LOADC(r, u) V a##r##u = RR_LD(C + (r) * ldc + (u) * RR_VL);
#define RR_STOREC(r, u) RR_ST(C + (r) * ldc + (u) * RR_VL, a##r##u);
#define RR_QPTR(r) const double* q##r = Q + (r) * qr;
#define RR_QSTEP(r) q##r += qk;
#define RR_ADD1(r, u) a##r##u += RR_LD(P + (u) * RR_VL) * *q##r;
#define RR_SUB1(r, u) a##r##u -= RR_LD(P + (u) * RR_VL) * *q##r;

static void tile_add(int K, const double* P, const double* Q, std::ptrdiff_t qk,
                     std::ptrdiff_t qr, double* C, std::ptrdiff_t ldc) {
  RR_R(RR_LOADC)
  RR_C(RR_QPTR)
  for (int k = 0; k < K; ++k, P += MR) { RR_R(RR_ADD1) RR_C(RR_QSTEP) }
  RR_R(RR_STOREC)
}
static void tile_sub(int K, const double* P, const double* Q, std::ptrdiff_t qk,
                     std::ptrdiff_t qr, double* C, std::ptrdiff_t ldc) {
  RR_R(RR_LOADC)
  RR_C(RR_QPTR)
  for (int k = 0; k < K; ++k, P += MR) { RR_R(RR_SUB1) RR_C(RR_QSTEP) }
  RR_R(RR_STOREC)
}
// The same for a single column of the tile.
static void col_add(int K, const double* P, const double* Q, std::ptrdiff_t qk, double* C) {
  const std::ptrdiff_t ldc = 0;
  const double* q0 = Q;
  RR_U(RR_LOADC, 0)
  for (int k = 0; k < K; ++k, P += MR, q0 += qk) { RR_U(RR_ADD1, 0) }
  RR_U(RR_STOREC, 0)
}
static void col_sub(int K, const double* P, const double* Q, std::ptrdiff_t qk, double* C) {
  const std::ptrdiff_t ldc = 0;
  const double* q0 = Q;
  RR_U(RR_LOADC, 0)
  for (int k = 0; k < K; ++k, P += MR, q0 += qk) { RR_U(RR_SUB1, 0) }
  RR_U(RR_STOREC, 0)
}

// y += (or -=) a[0] x0 + a[1] x1 + a[2] x2 + a[3] x3, one term after the
// other; xk is column k of X (ld apart).
static void add4(int n, const double* X, std::ptrdiff_t ld, const double* a, double* y) {
  const double *x0 = X, *x1 = X + ld, *x2 = x1 + ld, *x3 = x2 + ld;
  const double a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];
  int i = 0;
  for (; i + RR_VL <= n; i += RR_VL) {
    V t = RR_LD(y + i);
    t += RR_LD(x0 + i) * a0;
    t += RR_LD(x1 + i) * a1;
    t += RR_LD(x2 + i) * a2;
    t += RR_LD(x3 + i) * a3;
    RR_ST(y + i, t);
  }
  for (; i < n; ++i) {
    double t = y[i];
    t += x0[i] * a0;
    t += x1[i] * a1;
    t += x2[i] * a2;
    t += x3[i] * a3;
    y[i] = t;
  }
}
static void sub4(int n, const double* X, std::ptrdiff_t ld, const double* a, double* y) {
  const double *x0 = X, *x1 = X + ld, *x2 = x1 + ld, *x3 = x2 + ld;
  const double a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];
  int i = 0;
  for (; i + RR_VL <= n; i += RR_VL) {
    V t = RR_LD(y + i);
    t -= RR_LD(x0 + i) * a0;
    t -= RR_LD(x1 + i) * a1;
    t -= RR_LD(x2 + i) * a2;
    t -= RR_LD(x3 + i) * a3;
    RR_ST(y + i, t);
  }
  for (; i < n; ++i) {
    double t = y[i];
    t -= x0[i] * a0;
    t -= x1[i] * a1;
    t -= x2[i] * a2;
    t -= x3[i] * a3;
    y[i] = t;
  }
}
// y += x a
static void add1(int n, const double* x, double a, double* y) {
  int i = 0;
  for (; i + RR_VL <= n; i += RR_VL) RR_ST(y + i, RR_LD(y + i) + RR_LD(x + i) * a);
  for (; i < n; ++i) y[i] += x[i] * a;
}
// y -= x1 a1, then y -= x2 a2
static void sub2(int n, const double* x1, double a1, const double* x2, double a2, double* y) {
  int i = 0;
  for (; i + RR_VL <= n; i += RR_VL) {
    V t = RR_LD(y + i);
    t -= RR_LD(x1 + i) * a1;
    t -= RR_LD(x2 + i) * a2;
    RR_ST(y + i, t);
  }
  for (; i < n; ++i) {
    double t = y[i];
    t -= x1[i] * a1;
    t -= x2[i] * a2;
    y[i] = t;
  }
}

// One pass of matvec_sq over four columns: c += v a, g += (v o v) b.
static void matvec_sq4(int n, const double* X, std::ptrdiff_t ld, const double* a,
                       const double* b, double* c, double* g) {
  const double *x0 = X, *x1 = X + ld, *x2 = x1 + ld, *x3 = x2 + ld;
  const double a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];
  const double b0 = b[0], b1 = b[1], b2 = b[2], b3 = b[3];
  int i = 0;
  for (; i + RR_VL <= n; i += RR_VL) {
    const V v0 = RR_LD(x0 + i), v1 = RR_LD(x1 + i), v2 = RR_LD(x2 + i), v3 = RR_LD(x3 + i);
    V s = RR_LD(c + i), t = RR_LD(g + i);
    s += v0 * a0; s += v1 * a1; s += v2 * a2; s += v3 * a3;
    t += (v0 * v0) * b0; t += (v1 * v1) * b1; t += (v2 * v2) * b2; t += (v3 * v3) * b3;
    RR_ST(c + i, s);
    RR_ST(g + i, t);
  }
  for (; i < n; ++i) {
    const double v0 = x0[i], v1 = x1[i], v2 = x2[i], v3 = x3[i];
    double s = c[i], t = g[i];
    s += v0 * a0; s += v1 * a1; s += v2 * a2; s += v3 * a3;
    t += (v0 * v0) * b0; t += (v1 * v1) * b1; t += (v2 * v2) * b2; t += (v3 * v3) * b3;
    c[i] = s;
    g[i] = t;
  }
}

// The eight partial sums of a dot product, added in a fixed order.
static inline double sum8(const double* l) {
  return ((l[0] + l[1]) + (l[2] + l[3])) + ((l[4] + l[5]) + (l[6] + l[7]));
}
#if RR_VL == 8
#define RR_L8(X, r) X(r, 0)
#elif RR_VL == 4
#define RR_L8(X, r) X(r, 0) X(r, 1)
#else
#define RR_L8(X, r) X(r, 0) X(r, 1) X(r, 2) X(r, 3)
#endif

// x'y as eight partial sums, term i in sum i mod 8; the terms after the last
// full eight are added at the end.
static double dot(int n, const double* x, const double* y) {
#define RR_D0(r, u) V d##u = {};
#define RR_D1(r, u) d##u += RR_LD(x + i + (u) * RR_VL) * RR_LD(y + i + (u) * RR_VL);
#define RR_D2(r, u) RR_ST(l + (u) * RR_VL, d##u);
  RR_L8(RR_D0, 0)
  int i = 0;
  for (; i + 8 <= n; i += 8) { RR_L8(RR_D1, 0) }
  double l[8];
  RR_L8(RR_D2, 0)
  double s = sum8(l);
  for (; i < n; ++i) s += x[i] * y[i];
  return s;
#undef RR_D0
#undef RR_D1
#undef RR_D2
}

// Four neighbouring columns of a symmetric product (see symv_lower_cols),
// the n rows below their diagonal block: p += A x4 and d[c] += A[, c]'x, the
// latter in the partial sums of dot().
#define RR_S0(r, u) V d##r##u = {};
#define RR_S2(r, u) RR_ST(l + (u) * RR_VL, d##r##u);
#if RR_VL == 2
// few registers: two columns at a time
#define RR_S1(r, u) { const V v = RR_LD(a##r + i + (u) * RR_VL); \
                      t##u += v * x##r; d##r##u += v * RR_LD(x + i + (u) * RR_VL); }
#define RR_T0(r, u) V t##u = RR_LD(p + i + (u) * RR_VL);
#define RR_T1(r, u) RR_ST(p + i + (u) * RR_VL, t##u);
static void symv2(int n, const double* A, std::ptrdiff_t ld, const double* x4,
                  const double* x, double* p, double* d) {
  const double *a0 = A, *a1 = A + ld;
  const double x0 = x4[0], x1 = x4[1];
  RR_L8(RR_S0, 0) RR_L8(RR_S0, 1)
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    RR_L8(RR_T0, 0)
    RR_L8(RR_S1, 0) RR_L8(RR_S1, 1)
    RR_L8(RR_T1, 0)
  }
  double l[8];
  RR_L8(RR_S2, 0) double s0 = sum8(l);
  RR_L8(RR_S2, 1) double s1 = sum8(l);
  for (; i < n; ++i) {
    const double v0 = a0[i], v1 = a1[i];
    double t = p[i];
    t += v0 * x0;
    t += v1 * x1;
    p[i] = t;
    s0 += v0 * x[i];
    s1 += v1 * x[i];
  }
  d[0] += s0;
  d[1] += s1;
}
static void symv4(int n, const double* A, std::ptrdiff_t ld, const double* x4,
                  const double* x, double* p, double* d) {
  symv2(n, A, ld, x4, x, p, d);
  symv2(n, A + 2 * ld, ld, x4 + 2, x, p, d + 2);
}
#undef RR_T0
#undef RR_T1
#else
#define RR_S1(r, u) { const V v = RR_LD(a##r + i + (u) * RR_VL); \
                      t += v * x##r; d##r##u += v * xi; }
#define RR_ROW(u) { const V xi = RR_LD(x + i + (u) * RR_VL); V t = RR_LD(p + i + (u) * RR_VL); \
                    RR_S1(0, u) RR_S1(1, u) RR_S1(2, u) RR_S1(3, u) \
                    RR_ST(p + i + (u) * RR_VL, t); }
static void symv4(int n, const double* A, std::ptrdiff_t ld, const double* x4,
                  const double* x, double* p, double* d) {
  const double *a0 = A, *a1 = A + ld, *a2 = a1 + ld, *a3 = a2 + ld;
  const double x0 = x4[0], x1 = x4[1], x2 = x4[2], x3 = x4[3];
  RR_L8(RR_S0, 0) RR_L8(RR_S0, 1) RR_L8(RR_S0, 2) RR_L8(RR_S0, 3)
  int i = 0;
  for (; i + 8 <= n; i += 8) {
    RR_ROW(0)
#if RR_VL == 4
    RR_ROW(1)
#endif
  }
  double l[8];
  RR_L8(RR_S2, 0) double s0 = sum8(l);
  RR_L8(RR_S2, 1) double s1 = sum8(l);
  RR_L8(RR_S2, 2) double s2 = sum8(l);
  RR_L8(RR_S2, 3) double s3 = sum8(l);
  for (; i < n; ++i) {
    const double v0 = a0[i], v1 = a1[i], v2 = a2[i], v3 = a3[i];
    double t = p[i];
    t += v0 * x0;
    t += v1 * x1;
    t += v2 * x2;
    t += v3 * x3;
    p[i] = t;
    s0 += v0 * x[i];
    s1 += v1 * x[i];
    s2 += v2 * x[i];
    s3 += v3 * x[i];
  }
  d[0] += s0;
  d[1] += s1;
  d[2] += s2;
  d[3] += s3;
}
#undef RR_ROW
#endif

static const Kernels table = {MR, NR, tile_add, tile_sub, col_add, col_sub, add4, sub4,
                              add1, sub2, matvec_sq4, dot, symv4};

#undef RR_LD
#undef RR_ST
#undef RR_U
#undef RR_R
#undef RR_C
#undef RR_LOADC
#undef RR_STOREC
#undef RR_QPTR
#undef RR_QSTEP
#undef RR_ADD1
#undef RR_SUB1
#undef RR_L8
#undef RR_S0
#undef RR_S1
#undef RR_S2
#undef RR_VL
#undef RR_MU
#undef RR_NR
