// roadrunner -- src/mlp_kernels.h
//
// The per-row work of the mlp() engine: forward pass, backward pass, and the
// loop over the rows of one lane. No include guard: mlp.cpp includes this file
// once per build (the compiler's default target, and AVX2 where available),
// with MLP_NS set to the namespace and MLP_WIDE to 1 when four doubles fit one
// register.
//
// Both builds return the same bits. Sums over the entries of a vector are
// kept in four fixed partial sums, everything else is element by element in
// the same order, and no multiply-add is fused (fpcontract.h).
//
// As in rr_simd_kernels.h, nothing here may call an inline library function
// (memcpy is a builtin): the linker could keep the AVX2 copy for the whole
// package. Everything works on raw pointers.

namespace MLP_NS {

#define MLP_INLINE static inline __attribute__((always_inline))

#if MLP_WIDE
typedef double vd __attribute__((vector_size(32)));
typedef long long vl __attribute__((vector_size(32)));
#define MLP_VL 4
#define MLP_SPLAT(c) (vd{(c), (c), (c), (c)})
#else
typedef double vd __attribute__((vector_size(16)));
typedef long long vl __attribute__((vector_size(16)));
#define MLP_VL 2
#define MLP_SPLAT(c) (vd{(c), (c)})
#endif
#define MLP_LD(v, ptr) __builtin_memcpy(&(v), (ptr), sizeof(vd))
#define MLP_ST(ptr, v) __builtin_memcpy((ptr), &(v), sizeof(vd))

// y += a * x
MLP_INLINE void axpy(int n, double a, const double* x, double* y) {
  const vd va = MLP_SPLAT(a);
  vd vx, vy;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(vx, x + i); MLP_LD(vy, y + i);
    vy += va * vx;
    MLP_ST(y + i, vy);
  }
  for (; i < n; ++i) y[i] += a * x[i];
}

// y = a * x
MLP_INLINE void scale(int n, double a, const double* x, double* y) {
  const vd va = MLP_SPLAT(a);
  vd vx;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(vx, x + i);
    vx = va * vx;
    MLP_ST(y + i, vx);
  }
  for (; i < n; ++i) y[i] = a * x[i];
}

// y += x
MLP_INLINE void add(int n, const double* x, double* y) {
  vd vx, vy;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(vx, x + i); MLP_LD(vy, y + i);
    vy += vx;
    MLP_ST(y + i, vy);
  }
  for (; i < n; ++i) y[i] += x[i];
}

// y = (((y + a0 x0) + a1 x1) + a2 x2) + a3 x3: four axpy in their order, with
// one load and one store of y.
MLP_INLINE void axpy4(int n, const double* a, const double* x0, const double* x1,
                      const double* x2, const double* x3, double* y) {
  const vd a0 = MLP_SPLAT(a[0]), a1 = MLP_SPLAT(a[1]), a2 = MLP_SPLAT(a[2]),
           a3 = MLP_SPLAT(a[3]);
  vd v, vy;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(vy, y + i);
    MLP_LD(v, x0 + i); vy += a0 * v;
    MLP_LD(v, x1 + i); vy += a1 * v;
    MLP_LD(v, x2 + i); vy += a2 * v;
    MLP_LD(v, x3 + i); vy += a3 * v;
    MLP_ST(y + i, vy);
  }
  for (; i < n; ++i) {
    double t = y[i];
    t += a[0] * x0[i];
    t += a[1] * x1[i];
    t += a[2] * x2[i];
    t += a[3] * x3[i];
    y[i] = t;
  }
}

// A dot product with eight partial sums (entry i goes to sum i mod 8), added
// as ((s0 + s1) + (s2 + s3)) + ((s4 + s5) + (s6 + s7)); the leftover entries
// are added after that.
MLP_INLINE double dot(int n, const double* x, const double* y) {
  int i = 0;
  double s;
#if MLP_WIDE
  vd p0 = MLP_SPLAT(0.0), p1 = p0, vx, vy;
  for (; i + 8 <= n; i += 8) {
    MLP_LD(vx, x + i); MLP_LD(vy, y + i);
    p0 += vx * vy;
    MLP_LD(vx, x + i + 4); MLP_LD(vy, y + i + 4);
    p1 += vx * vy;
  }
  s = ((p0[0] + p0[1]) + (p0[2] + p0[3])) + ((p1[0] + p1[1]) + (p1[2] + p1[3]));
#else
  vd p0 = MLP_SPLAT(0.0), p1 = p0, p2 = p0, p3 = p0, vx, vy;
  for (; i + 8 <= n; i += 8) {
    MLP_LD(vx, x + i); MLP_LD(vy, y + i);
    p0 += vx * vy;
    MLP_LD(vx, x + i + 2); MLP_LD(vy, y + i + 2);
    p1 += vx * vy;
    MLP_LD(vx, x + i + 4); MLP_LD(vy, y + i + 4);
    p2 += vx * vy;
    MLP_LD(vx, x + i + 6); MLP_LD(vy, y + i + 6);
    p3 += vx * vy;
  }
  s = ((p0[0] + p0[1]) + (p1[0] + p1[1])) + ((p2[0] + p2[1]) + (p3[0] + p3[1]));
#endif
  for (; i < n; ++i) s += x[i] * y[i];
  return s;
}

// The signal below a single output unit: e[c] = d0 * W[c] * act'(in[c]),
// where the derivative of the activation is computed from the activation
// `in`. Without branches: for the ReLU the product is kept where in > 0.
MLP_INLINE void pull1(int act, int n, double d0, const double* W, const double* in, double* e) {
  const vd vd0 = MLP_SPLAT(d0), zero = MLP_SPLAT(0.0), one = MLP_SPLAT(1.0);
  vd w, v, r;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(w, W + i); MLP_LD(v, in + i);
    r = vd0 * w;
    if (act == 0) r = (vd)((vl)r & (vl)(v > zero));
    else if (act == 1) r = r * (one - v * v);
    else if (act == 2) r = r * (v * (one - v));
    MLP_ST(e + i, r);
  }
  for (; i < n; ++i) {
    const double x = in[i], t = d0 * W[i];
    e[i] = act == 0 ? (x > 0.0 ? t : 0.0) : act == 1 ? t * (1.0 - x * x)
         : act == 2 ? t * (x * (1.0 - x)) : t;
  }
}

// z = max(z, 0)
MLP_INLINE void relu(int n, double* z) {
  const vd zero = MLP_SPLAT(0.0);
  vd v;
  int i = 0;
  for (; i + MLP_VL <= n; i += MLP_VL) {
    MLP_LD(v, z + i);
    v = (vd)((vl)v & (vl)(v > zero));
    MLP_ST(z + i, v);
  }
  for (; i < n; ++i) z[i] = z[i] > 0.0 ? z[i] : 0.0;
}

// The forward pass for one row (Lean: eval). `a` receives the activations of
// every layer; the last block is the output of the network.
static void forward(const MlpView& s, const double* theta, const double* x, double* a) {
  const double* in = x;
  for (int l = 0; l < s.nlayer; ++l) {
    const int ni = s.size[l], no = s.size[l + 1];
    const double* W = theta + s.woff[l];
    const double* b = theta + s.boff[l];
    double* z = a + s.aoff[l];
    if (no == 1) {
      z[0] = b[0] + dot(ni, in, W);
    } else {
      __builtin_memcpy(z, b, sizeof(double) * no);
      int c = 0;
      for (; c + 4 <= ni; c += 4) {
        if (in[c] == 0.0 && in[c + 1] == 0.0 && in[c + 2] == 0.0 && in[c + 3] == 0.0) continue;
        const double* Wc = W + (std::size_t)c * no;
        axpy4(no, in + c, Wc, Wc + no, Wc + 2 * (std::size_t)no, Wc + 3 * (std::size_t)no, z);
      }
      for (; c < ni; ++c)
        if (in[c] != 0.0) axpy(no, in[c], W + (std::size_t)c * no, z);
    }
    if (l + 1 < s.nlayer) {
      if (s.act == 0) relu(no, z);
      else if (s.act != 3) mlp_activate(s.act, no, z);
    }
    in = z;
  }
}

// The backward pass (Lean: back) for a group of m <= 4 rows, added to `g` with
// the weights `wt`. Row q has input x[q], activations a + q * s.acts and, on
// entry, the derivative in the output in d + q * s.maxw; d and e are work
// space. The rows are added in their order: the four updates of a column of
// the gradient are made with one load and one store (axpy4), which gives the
// bits of four separate updates.
static void backward(const MlpView& s, const double* theta, const double* const* x,
                     const double* a, const double* wt, int m, double* d, double* e, double* g) {
  for (int l = s.nlayer - 1; l >= 0; --l) {
    const int ni = s.size[l], no = s.size[l + 1];
    const double* in[4];
    double* eq[4];
    for (int q = 0; q < 4; ++q) {
      const int r = q < m ? q : 0;
      in[q] = l == 0 ? x[r] : a + (std::size_t)r * s.acts + s.aoff[l - 1];
      eq[q] = e + (std::size_t)r * s.maxw;
    }
    double* gW = g + s.woff[l];
    double* gb = g + s.boff[l];
    // outer: d_j * a_k for the weights, d_j for the biases
    for (int q = 0; q < m; ++q) scale(no, wt[q], d + (std::size_t)q * s.maxw, eq[q]);
    if (no == 1) {
      if (m == 4) {
        const double c4[4] = {eq[0][0], eq[1][0], eq[2][0], eq[3][0]};
        axpy4(ni, c4, in[0], in[1], in[2], in[3], gW);
      } else {
        for (int q = 0; q < m; ++q) axpy(ni, eq[q][0], in[q], gW);
      }
    } else if (m == 4) {
      for (int c = 0; c < ni; ++c) {
        const double c4[4] = {in[0][c], in[1][c], in[2][c], in[3][c]};
        if (c4[0] == 0.0 && c4[1] == 0.0 && c4[2] == 0.0 && c4[3] == 0.0) continue;
        axpy4(no, c4, eq[0], eq[1], eq[2], eq[3], gW + (std::size_t)c * no);
      }
    } else {
      for (int c = 0; c < ni; ++c)
        for (int q = 0; q < m; ++q)
          if (in[q][c] != 0.0) axpy(no, in[q][c], eq[q], gW + (std::size_t)c * no);
    }
    for (int q = 0; q < m; ++q) add(no, eq[q], gb);
    if (l == 0) break;
    // pull: sum_j d_j W_jk, times the derivative of the activation
    const double* W = theta + s.woff[l];
    for (int q = 0; q < m; ++q) {
      double* dq = d + (std::size_t)q * s.maxw;
      if (no == 1) {
        pull1(s.act, ni, dq[0], W, in[q], eq[q]);
      } else {
        for (int c = 0; c < ni; ++c) {
          const double v = in[q][c];
          double dv;
          switch (s.act) {
            case 0: dv = v > 0.0 ? 1.0 : 0.0; break;
            case 1: dv = 1.0 - v * v; break;
            case 2: dv = v * (1.0 - v); break;
            default: dv = 1.0; break;
          }
          eq[q][c] = dv == 0.0 ? 0.0 : dot(no, dq, W + (std::size_t)c * no) * dv;
        }
      }
      __builtin_memcpy(dq, eq[q], sizeof(double) * ni);
    }
  }
}

// The rows of lane L: loss, total weight and (when A.g is not null) gradient.
// Rows are taken four at a time (rows without weight are left out); a, d and
// e hold four rows' worth of work space.
static void lane(const MlpLane& A, std::size_t L, double* a, double* d, double* e) {
  const MlpView& s = *A.view;
  const std::size_t lo = A.nb * L / A.lanes, hi = A.nb * (L + 1) / A.lanes;
  double* g = A.g ? A.g + L * A.npar : nullptr;
  if (g) __builtin_memset(g, 0, sizeof(double) * A.npar);
  double loss = 0.0, sw = 0.0;
  std::size_t r = lo;
  while (r < hi) {
    const double* x[4];
    double wt[4];
    int m = 0;
    while (r < hi && m < 4) {
      const std::size_t i = A.idx ? (std::size_t)A.idx[r] : r;
      ++r;
      const double wi = A.w[i];
      sw += wi;
      if (wi == 0.0) continue;
      x[m] = A.xt + i * A.p;
      wt[m] = wi;
      double* aq = a + (std::size_t)m * s.acts;
      forward(s, A.theta, x[m], aq);
      loss += wi * mlp_loss_delta(A.family, A.k, aq + s.aoff[s.nlayer - 1], A.yt + i * A.k,
                                  d + (std::size_t)m * s.maxw);
      ++m;
    }
    if (m > 0 && g) backward(s, A.theta, x, a, wt, m, d, e, g);
  }
  A.lane_loss[L] = loss;
  A.lane_w[L] = sw;
}

static const MlpKernels table = {forward, lane};

#undef MLP_INLINE
#undef MLP_VL
#undef MLP_SPLAT
#undef MLP_LD
#undef MLP_ST

}  // namespace MLP_NS
