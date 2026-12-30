// src/hal_bit_kernel.h
//
// Part of rr_simd_kernels.h, which includes it once per build: no include guard.
//
// cd_sweep for indicator columns held as bits (hal_bits.h). One word is eight
// rows of four columns: bit 16 (i / 4) + 4 k + i % 4 is row i of column k.

#if RR_PAIR
typedef int v4s __attribute__((vector_size(16)));
struct v8s { v4s a, b; };
RR_INLINE v8s splat_s(int c) { const v4s h = {c, c, c, c}; return {h, h}; }
// x in the lanes whose bit is set, else zero.
RR_INLINE void keep(const v8s& bits, const v8s& lane, const v4d& x, v4d& out) {
  out.a = (v2d)((v2i)((bits.a & lane.a) == lane.a) & (v2i)x.a);
  out.b = (v2d)((v2i)((bits.b & lane.b) == lane.b) & (v2i)x.b);
}
#else
typedef int v8s __attribute__((vector_size(32)));
#define splat_s(c) (v8s{(c), (c), (c), (c), (c), (c), (c), (c)})
RR_INLINE void keep(const v8s& bits, const v8s& lane, const v4d& x, v4d& out) {
  out = (v4d)((v4i)((bits & lane) == lane) & (v4i)x);
}
#endif

// kLane[4 r + k]: the bits of column k in the rows 4 r to 4 r + 3 of a word, each
// in both halves of its lane.
#define RR_BIT(s) (int)(1u << (s))
#if RR_PAIR
#define RR_BITS(s) {{RR_BIT(s), RR_BIT(s), RR_BIT(s + 1), RR_BIT(s + 1)}, \
                    {RR_BIT(s + 2), RR_BIT(s + 2), RR_BIT(s + 3), RR_BIT(s + 3)}}
#else
#define RR_BITS(s) {RR_BIT(s), RR_BIT(s), RR_BIT(s + 1), RR_BIT(s + 1), \
                    RR_BIT(s + 2), RR_BIT(s + 2), RR_BIT(s + 3), RR_BIT(s + 3)}
#endif
static const v8s kLane[8] = {RR_BITS(0), RR_BITS(4), RR_BITS(8), RR_BITS(12),
                             RR_BITS(16), RR_BITS(20), RR_BITS(24), RR_BITS(28)};
#undef RR_BIT
#undef RR_BITS

template <int NU, int ND, bool WR>
static double bit_tile(double* q, const unsigned* xu, const int* cu, const double* du, double d0,
                       const unsigned* xn, const int* cn, int n, double* g) {
  v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, ss = s0;
  const v4d vd = RR_ALL(d0);
  const double e0 = NU > 0 ? du[0] : 0.0, e1 = NU > 1 ? du[1] : 0.0;
  const double e2 = NU > 2 ? du[2] : 0.0, e3 = NU > 3 ? du[3] : 0.0;
  const v4d v0 = RR_ALL(e0), v1 = RR_ALL(e1), v2 = RR_ALL(e2), v3 = RR_ALL(e3);
  const v8s* u0 = kLane + (NU > 0 ? cu[0] : 0);
  const v8s* u1 = kLane + (NU > 1 ? cu[1] : 0);
  const v8s* u2 = kLane + (NU > 2 ? cu[2] : 0);
  const v8s* u3 = kLane + (NU > 3 ? cu[3] : 0);
  const v8s* t0 = kLane + (ND > 0 ? cn[0] : 0);
  const v8s* t1 = kLane + (ND > 1 ? cn[1] : 0);
  const v8s* t2 = kLane + (ND > 2 ? cn[2] : 0);
  const v8s* t3 = kLane + (ND > 3 ? cn[3] : 0);
  v4d a, b, x;
  int i = 0;
  for (; i + 7 < n; i += 8) {
    const v8s bu = splat_s(NU > 0 ? (int)xu[i >> 3] : 0);
    const v8s bn = splat_s(ND > 0 ? (int)xn[i >> 3] : 0);
    // four rows from ROW on; the lanes of their bits are R after the first four's
#define RR_FOUR(ROW, R)                                 \
    RR_LD(a, q + i + ROW);                              \
    if (WR) {                                           \
      b = vd;                                           \
      if (NU > 0) { keep(bu, u0[R], v0, x); b += x; }   \
      if (NU > 1) { keep(bu, u1[R], v1, x); b += x; }   \
      if (NU > 2) { keep(bu, u2[R], v2, x); b += x; }   \
      if (NU > 3) { keep(bu, u3[R], v3, x); b += x; }   \
      a -= b;                                           \
      RR_ST(q + i + ROW, a);                            \
    }                                                   \
    if (ND > 0) { keep(bn, t0[R], a, x); s0 += x; }     \
    if (ND > 1) { keep(bn, t1[R], a, x); s1 += x; }     \
    if (ND > 2) { keep(bn, t2[R], a, x); s2 += x; }     \
    if (ND > 3) { keep(bn, t3[R], a, x); s3 += x; }     \
    ss += a;
    RR_FOUR(0, 0)
    RR_FOUR(4, 4)
#undef RR_FOUR
  }
  for (; i < n; ++i) {
    const int at = 16 * ((i & 7) >> 2) + (i & 3);
    if (WR) {
      double c = d0;
      for (int k = 0; k < NU; ++k) if (xu[i >> 3] >> (at + 4 * cu[k]) & 1u) c += du[k];
      q[i] -= c;
    }
    if (ND > 0 && (xn[i >> 3] >> (at + 4 * cn[0]) & 1u)) add0(s0, q[i]);
    if (ND > 1 && (xn[i >> 3] >> (at + 4 * cn[1]) & 1u)) add0(s1, q[i]);
    if (ND > 2 && (xn[i >> 3] >> (at + 4 * cn[2]) & 1u)) add0(s2, q[i]);
    if (ND > 3 && (xn[i >> 3] >> (at + 4 * cn[3]) & 1u)) add0(s3, q[i]);
    add0(ss, q[i]);
  }
  if (ND > 0) g[0] = hsum(s0);
  if (ND > 1) g[1] = hsum(s1);
  if (ND > 2) g[2] = hsum(s2);
  if (ND > 3) g[3] = hsum(s3);
  return hsum(ss);
}

typedef double (*BitFn)(double*, const unsigned*, const int*, const double*, double,
                        const unsigned*, const int*, int, double*);

template <int NU, bool WR>
static BitFn pick_bits(int nd) {
  switch (nd) {
    case 0: return bit_tile<NU, 0, WR>;
    case 1: return bit_tile<NU, 1, WR>;
    case 2: return bit_tile<NU, 2, WR>;
    case 3: return bit_tile<NU, 3, WR>;
    default: return bit_tile<NU, 4, WR>;
  }
}

// q -= d0 + sum_k du[k] (column cu[k] of the block xu), then g[k] = q summed
// over column cn[k] of the block xn; nu, nd <= 4. Returns sum(q).
static double bit_sweep(double* q, int nu, const unsigned* xu, const int* cu, const double* du,
                        double d0, int nd, const unsigned* xn, const int* cn, int n, double* g) {
  BitFn f;
  switch (nu) {
    case 0: f = d0 != 0.0 ? pick_bits<0, true>(nd) : pick_bits<0, false>(nd); break;
    case 1: f = pick_bits<1, true>(nd); break;
    case 2: f = pick_bits<2, true>(nd); break;
    case 3: f = pick_bits<3, true>(nd); break;
    default: f = pick_bits<4, true>(nd); break;
  }
  return f(q, xu, cu, du, d0, xn, cn, n, g);
}

#undef splat_s
