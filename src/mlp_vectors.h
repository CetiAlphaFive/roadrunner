// roadrunner -- src/mlp_vectors.h
//
// The work of the mlp() solvers on whole parameter vectors: the steps of the
// two-loop recursion, the sum of the lanes' gradients, the penalty and the
// Adam update. mlp.cpp includes this file once per build, right after
// mlp_kernels.h and in the same namespace, whose vector types it uses.
//
// Both builds return the same bits: sums have the eight partial sums of dot()
// in mlp_kernels.h, everything else is element by element. Loops that walk
// the same vector are merged, because with many parameters the time goes into
// reading the vectors from memory. As in mlp_kernels.h, nothing here may call
// an inline library function.

namespace MLP_NS {

#define MLP_INLINE static inline __attribute__((always_inline))
#define MLP_LD(v, ptr) __builtin_memcpy(&(v), (ptr), sizeof(vd))
#define MLP_ST(ptr, v) __builtin_memcpy((ptr), &(v), sizeof(vd))

// MLP_EIGHT(F): F(offset, number of the partial sums) for each vector of eight
// entries. MLP_SUMS(s) declares the partial sums s0, s1, ... and MLP_TOTAL(s)
// adds them in the order of dot().
#if MLP_WIDE
#define MLP_VL 4
#define MLP_SPLAT(c) (vd{(c), (c), (c), (c)})
#define MLP_EIGHT(F) F(0, 0) F(4, 1)
#define MLP_SUMS(s) vd s##0 = MLP_SPLAT(0.0), s##1 = s##0
#define MLP_TOTAL(s) \
  (((s##0[0] + s##0[1]) + (s##0[2] + s##0[3])) + ((s##1[0] + s##1[1]) + (s##1[2] + s##1[3])))
#else
#define MLP_VL 2
#define MLP_SPLAT(c) (vd{(c), (c)})
#define MLP_EIGHT(F) F(0, 0) F(2, 1) F(4, 2) F(6, 3)
#define MLP_SUMS(s) vd s##0 = MLP_SPLAT(0.0), s##1 = s##0, s##2 = s##0, s##3 = s##0
#define MLP_TOTAL(s) \
  (((s##0[0] + s##0[1]) + (s##1[0] + s##1[1])) + ((s##2[0] + s##2[1]) + (s##3[0] + s##3[1])))
#endif

// The sum of x * y.
static double vec_dot(std::size_t n, const double* x, const double* y) {
  MLP_SUMS(s);
  std::size_t i = 0;
  for (; i + 8 <= n; i += 8) {
#define MLP_F(o, j) { vd a, b; MLP_LD(a, x + i + o); MLP_LD(b, y + i + o); s##j += a * b; }
    MLP_EIGHT(MLP_F)
#undef MLP_F
  }
  double r = MLP_TOTAL(s);
  for (; i < n; ++i) r += x[i] * y[i];
  return r;
}

// The largest |x|; a NaN is passed over.
static double vec_maxabs(std::size_t n, const double* x) {
  const vl sign = (vl)MLP_SPLAT(-0.0);
  MLP_SUMS(top);
  std::size_t i = 0;
  for (; i + 8 <= n; i += 8) {
#define MLP_F(o, j) { \
      vd a; MLP_LD(a, x + i + o); \
      a = (vd)((vl)a & ~sign); \
      const vl up = (vl)(top##j < a); \
      top##j = (vd)((up & (vl)a) | (~up & (vl)top##j)); }
    MLP_EIGHT(MLP_F)
#undef MLP_F
  }
  double r = 0.0;
#define MLP_F(o, j) for (int k = 0; k < MLP_VL; ++k) r = r < top##j[k] ? top##j[k] : r;
  MLP_EIGHT(MLP_F)
#undef MLP_F
  for (; i < n; ++i) {
    const double a = __builtin_fabs(x[i]);
    r = r < a ? a : r;
  }
  return r;
}

// out = x + a * d
static void vec_move(std::size_t n, const double* x, double a, const double* d, double* out) {
  const vd va = MLP_SPLAT(a);
  std::size_t i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    vd vx, v;
    MLP_LD(vx, x + i); MLP_LD(v, d + i);
    vx += va * v;
    MLP_ST(out + i, vx);
  }
  for (; i < n; ++i) out[i] = x[i] + a * d[i];
}

// One step of the two-loop recursion and the dot product that the next step
// needs: out = (q + a * x) * c, returning the sum of out * z. `out` may be q.
MLP_INLINE double step_loop(bool times, std::size_t n, const double* q, double a, const double* x,
                            double c, double* out, const double* z) {
  const vd va = MLP_SPLAT(a), vc = MLP_SPLAT(c);
  MLP_SUMS(s);
  std::size_t i = 0;
  for (; i + 8 <= n; i += 8) {
#define MLP_F(o, j) { \
      vd r, v; MLP_LD(r, q + i + o); MLP_LD(v, x + i + o); \
      r += va * v; \
      if (times) r *= vc; \
      MLP_ST(out + i + o, r); \
      MLP_LD(v, z + i + o); s##j += r * v; }
    MLP_EIGHT(MLP_F)
#undef MLP_F
  }
  double t = MLP_TOTAL(s);
  for (; i < n; ++i) {
    double r = q[i] + a * x[i];
    if (times) r *= c;
    out[i] = r;
    t += r * z[i];
  }
  return t;
}
static double vec_step(std::size_t n, const double* q, double a, const double* x, double c,
                       double* out, const double* z) {
  return c == 1.0 ? step_loop(false, n, q, a, x, c, out, z) : step_loop(true, n, q, a, x, c, out, z);
}

// The new pair s = a * d and y = g1 - g0. Returns the sum of y * s; *yy
// receives that of y * y.
static double vec_pair(std::size_t n, double a, const double* d, const double* g1,
                       const double* g0, double* s, double* y, double* yy) {
  const vd va = MLP_SPLAT(a);
  MLP_SUMS(p);
  MLP_SUMS(r);
  std::size_t i = 0;
  for (; i + 8 <= n; i += 8) {
#define MLP_F(o, j) { \
      vd u, v, w; MLP_LD(u, d + i + o); MLP_LD(v, g1 + i + o); MLP_LD(w, g0 + i + o); \
      u = va * u; v = v - w; \
      MLP_ST(s + i + o, u); MLP_ST(y + i + o, v); \
      p##j += v * u; r##j += v * v; }
    MLP_EIGHT(MLP_F)
#undef MLP_F
  }
  double ps = MLP_TOTAL(p), rs = MLP_TOTAL(r);
  for (; i < n; ++i) {
    s[i] = a * d[i];
    y[i] = g1[i] - g0[i];
    ps += y[i] * s[i];
    rs += y[i] * y[i];
  }
  *yy = rs;
  return ps;
}

// g = the sum of the m >= 1 vectors G, G + n, ..., added in this order.
static void vec_sum(std::size_t n, int m, const double* G, double* g) {
  const double* from = G;    // what the next pass adds to
  int L = 1;
  for (; L + 4 <= m; L += 4) {
    const double *x0 = G + L * n, *x1 = x0 + n, *x2 = x1 + n, *x3 = x2 + n;
    std::size_t i = 0;
    for (; i + MLP_VL <= n; i += MLP_VL) {
      vd t, v;
      MLP_LD(t, from + i);
      MLP_LD(v, x0 + i); t += v;
      MLP_LD(v, x1 + i); t += v;
      MLP_LD(v, x2 + i); t += v;
      MLP_LD(v, x3 + i); t += v;
      MLP_ST(g + i, t);
    }
    for (; i < n; ++i) g[i] = (((from[i] + x0[i]) + x1[i]) + x2[i]) + x3[i];
    from = g;
  }
  for (; L < m; ++L) {
    const double* x0 = G + L * n;
    std::size_t i = 0;
    for (; i + MLP_VL <= n; i += MLP_VL) {
      vd t, v;
      MLP_LD(t, from + i); MLP_LD(v, x0 + i);
      t += v;
      MLP_ST(g + i, t);
    }
    for (; i < n; ++i) g[i] = from[i] + x0[i];
    from = g;
  }
  if (from == G) __builtin_memcpy(g, G, sizeof(double) * n);
}

// The penalty on the weights W of a layer: g = (g + alpha * W) * c, returning
// the sum of W * W.
static double vec_penalty(std::size_t n, double alpha, const double* W, double c, double* g) {
  const vd va = MLP_SPLAT(alpha), vc = MLP_SPLAT(c);
  MLP_SUMS(s);
  std::size_t i = 0;
  for (; i + 8 <= n; i += 8) {
#define MLP_F(o, j) { \
      vd w, v; MLP_LD(w, W + i + o); MLP_LD(v, g + i + o); \
      s##j += w * w; \
      v = (v + va * w) * vc; \
      MLP_ST(g + i + o, v); }
    MLP_EIGHT(MLP_F)
#undef MLP_F
  }
  double r = MLP_TOTAL(s);
  for (; i < n; ++i) {
    r += W[i] * W[i];
    g[i] = (g[i] + alpha * W[i]) * c;
  }
  return r;
}

// The Adam step (Lean: adamM, adamV, adamStep) with step size a. The square
// roots are taken one by one: the vector types have no operator for them.
static void vec_adam(std::size_t n, double a, double beta1, double beta2, double eps,
                     const double* g, double* mom, double* vel, double* theta) {
  const double c1 = 1.0 - beta1, c2 = 1.0 - beta2;
  const vd va = MLP_SPLAT(a), b1 = MLP_SPLAT(beta1), b2 = MLP_SPLAT(beta2), ve = MLP_SPLAT(eps),
           d1 = MLP_SPLAT(c1), d2 = MLP_SPLAT(c2);
  std::size_t i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    vd vg, m, v, t;
    MLP_LD(vg, g + i); MLP_LD(m, mom + i); MLP_LD(v, vel + i);
    m = b1 * m + d1 * vg;
    v = b2 * v + d2 * vg * vg;
    MLP_ST(mom + i, m); MLP_ST(vel + i, v);
#if MLP_WIDE
    const vd r = {__builtin_sqrt(v[0]), __builtin_sqrt(v[1]), __builtin_sqrt(v[2]),
                  __builtin_sqrt(v[3])};
#else
    const vd r = {__builtin_sqrt(v[0]), __builtin_sqrt(v[1])};
#endif
    MLP_LD(t, theta + i);
    t -= va * m / (r + ve);
    MLP_ST(theta + i, t);
  }
  for (; i < n; ++i) {
    mom[i] = beta1 * mom[i] + c1 * g[i];
    vel[i] = beta2 * vel[i] + c2 * g[i] * g[i];
    theta[i] -= a * mom[i] / (__builtin_sqrt(vel[i]) + eps);
  }
}

static const MlpVectors vectors = {vec_dot, vec_maxabs, vec_move, vec_step, vec_pair,
                                   vec_sum, vec_penalty, vec_adam};

#undef MLP_INLINE
#undef MLP_VL
#undef MLP_SPLAT
#undef MLP_LD
#undef MLP_ST
#undef MLP_EIGHT
#undef MLP_SUMS
#undef MLP_TOTAL

}  // namespace MLP_NS
