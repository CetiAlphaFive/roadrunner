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

// Tiles of the sum g[k * ld + i] += sum_q v[q][i] * c[q][k] over the rows
// q = 0..m-1: the tile of g stays in registers while the rows are added in
// their order, which gives the bits of m separate updates. The number of
// vectors by the number of columns is in the name; tile1x4s takes one entry
// per column.
MLP_INLINE void tile2x4(int m, const double* const* v, int i, const double* const* c, int k,
                        double* g, std::size_t ld) {
  double *g0 = g, *g1 = g + ld, *g2 = g + 2 * ld, *g3 = g + 3 * ld;
  vd a0, a1, b0, b1, c0, c1, d0, d1;
  MLP_LD(a0, g0); MLP_LD(a1, g0 + MLP_VL);
  MLP_LD(b0, g1); MLP_LD(b1, g1 + MLP_VL);
  MLP_LD(c0, g2); MLP_LD(c1, g2 + MLP_VL);
  MLP_LD(d0, g3); MLP_LD(d1, g3 + MLP_VL);
  for (int q = 0; q < m; ++q) {
    const double *vq = v[q] + i, *cq = c[q] + k;
    vd x0, x1, t;
    MLP_LD(x0, vq); MLP_LD(x1, vq + MLP_VL);
    t = MLP_SPLAT(cq[0]); a0 += t * x0; a1 += t * x1;
    t = MLP_SPLAT(cq[1]); b0 += t * x0; b1 += t * x1;
    t = MLP_SPLAT(cq[2]); c0 += t * x0; c1 += t * x1;
    t = MLP_SPLAT(cq[3]); d0 += t * x0; d1 += t * x1;
  }
  MLP_ST(g0, a0); MLP_ST(g0 + MLP_VL, a1);
  MLP_ST(g1, b0); MLP_ST(g1 + MLP_VL, b1);
  MLP_ST(g2, c0); MLP_ST(g2 + MLP_VL, c1);
  MLP_ST(g3, d0); MLP_ST(g3 + MLP_VL, d1);
}

MLP_INLINE void tile1x4(int m, const double* const* v, int i, const double* const* c, int k,
                        double* g, std::size_t ld) {
  vd a, b, e, f;
  MLP_LD(a, g); MLP_LD(b, g + ld); MLP_LD(e, g + 2 * ld); MLP_LD(f, g + 3 * ld);
  for (int q = 0; q < m; ++q) {
    const double* cq = c[q] + k;
    vd x;
    MLP_LD(x, v[q] + i);
    a += MLP_SPLAT(cq[0]) * x;
    b += MLP_SPLAT(cq[1]) * x;
    e += MLP_SPLAT(cq[2]) * x;
    f += MLP_SPLAT(cq[3]) * x;
  }
  MLP_ST(g, a); MLP_ST(g + ld, b); MLP_ST(g + 2 * ld, e); MLP_ST(g + 3 * ld, f);
}

MLP_INLINE void tile1x4s(int m, const double* const* v, int i, const double* const* c, int k,
                         double* g, std::size_t ld) {
  double a = g[0], b = g[ld], e = g[2 * ld], f = g[3 * ld];
  for (int q = 0; q < m; ++q) {
    const double x = v[q][i], *cq = c[q] + k;
    a += cq[0] * x;
    b += cq[1] * x;
    e += cq[2] * x;
    f += cq[3] * x;
  }
  g[0] = a; g[ld] = b; g[2 * ld] = e; g[3 * ld] = f;
}

MLP_INLINE void tile4x2(int m, const double* const* v, int i, const double* const* c, int k,
                        double* g, std::size_t ld) {
  double* h = g + ld;
  vd a0, a1, a2, a3, b0, b1, b2, b3;
  MLP_LD(a0, g); MLP_LD(a1, g + MLP_VL); MLP_LD(a2, g + 2 * MLP_VL); MLP_LD(a3, g + 3 * MLP_VL);
  MLP_LD(b0, h); MLP_LD(b1, h + MLP_VL); MLP_LD(b2, h + 2 * MLP_VL); MLP_LD(b3, h + 3 * MLP_VL);
  for (int q = 0; q < m; ++q) {
    const double *vq = v[q] + i, *cq = c[q] + k;
    const vd s = MLP_SPLAT(cq[0]), t = MLP_SPLAT(cq[1]);
    vd x;
    MLP_LD(x, vq); a0 += s * x; b0 += t * x;
    MLP_LD(x, vq + MLP_VL); a1 += s * x; b1 += t * x;
    MLP_LD(x, vq + 2 * MLP_VL); a2 += s * x; b2 += t * x;
    MLP_LD(x, vq + 3 * MLP_VL); a3 += s * x; b3 += t * x;
  }
  MLP_ST(g, a0); MLP_ST(g + MLP_VL, a1); MLP_ST(g + 2 * MLP_VL, a2); MLP_ST(g + 3 * MLP_VL, a3);
  MLP_ST(h, b0); MLP_ST(h + MLP_VL, b1); MLP_ST(h + 2 * MLP_VL, b2); MLP_ST(h + 3 * MLP_VL, b3);
}

MLP_INLINE void tile8x1(int m, const double* const* v, int i, const double* const* c, int k,
                        double* g) {
  vd a0, a1, a2, a3, a4, a5, a6, a7;
  MLP_LD(a0, g); MLP_LD(a1, g + MLP_VL); MLP_LD(a2, g + 2 * MLP_VL); MLP_LD(a3, g + 3 * MLP_VL);
  MLP_LD(a4, g + 4 * MLP_VL); MLP_LD(a5, g + 5 * MLP_VL); MLP_LD(a6, g + 6 * MLP_VL);
  MLP_LD(a7, g + 7 * MLP_VL);
  for (int q = 0; q < m; ++q) {
    const double* vq = v[q] + i;
    const vd t = MLP_SPLAT(c[q][k]);
    vd x;
    MLP_LD(x, vq); a0 += t * x;
    MLP_LD(x, vq + MLP_VL); a1 += t * x;
    MLP_LD(x, vq + 2 * MLP_VL); a2 += t * x;
    MLP_LD(x, vq + 3 * MLP_VL); a3 += t * x;
    MLP_LD(x, vq + 4 * MLP_VL); a4 += t * x;
    MLP_LD(x, vq + 5 * MLP_VL); a5 += t * x;
    MLP_LD(x, vq + 6 * MLP_VL); a6 += t * x;
    MLP_LD(x, vq + 7 * MLP_VL); a7 += t * x;
  }
  MLP_ST(g, a0); MLP_ST(g + MLP_VL, a1); MLP_ST(g + 2 * MLP_VL, a2); MLP_ST(g + 3 * MLP_VL, a3);
  MLP_ST(g + 4 * MLP_VL, a4); MLP_ST(g + 5 * MLP_VL, a5); MLP_ST(g + 6 * MLP_VL, a6);
  MLP_ST(g + 7 * MLP_VL, a7);
}

// Entries i to n - 1 of column k, for the ends that fill no tile: four rows at
// a time.
MLP_INLINE void tail(int m, const double* const* v, int i, int n, const double* const* c, int k,
                     double* g) {
  int q = 0;
  for (; q + 4 <= m; q += 4) {
    const double c4[4] = {c[q][k], c[q + 1][k], c[q + 2][k], c[q + 3][k]};
    axpy4(n - i, c4, v[q] + i, v[q + 1] + i, v[q + 2] + i, v[q + 3] + i, g + i);
  }
  for (; q < m; ++q) axpy(n - i, c[q][k], v[q] + i, g + i);
}

// g += sum_q v_q c_q' for m rows, g being nv x nc by column: every entry adds
// its rows in their order.
MLP_INLINE void outer(int m, const double* const* v, const double* const* c, int nv, int nc,
                      double* g) {
  const std::size_t ld = nv;
  int k = 0;
  for (; k + 4 <= nc; k += 4, g += 4 * ld) {
    int i = 0;
    for (; i + 2 * MLP_VL <= nv; i += 2 * MLP_VL) tile2x4(m, v, i, c, k, g + i, ld);
    for (; i + MLP_VL <= nv; i += MLP_VL) tile1x4(m, v, i, c, k, g + i, ld);
    for (; i < nv; ++i) tile1x4s(m, v, i, c, k, g + i, ld);
  }
  if (k + 2 <= nc) {
    int i = 0;
    for (; i + 4 * MLP_VL <= nv; i += 4 * MLP_VL) tile4x2(m, v, i, c, k, g + i, ld);
    if (i < nv) {
      tail(m, v, i, nv, c, k, g);
      tail(m, v, i, nv, c, k + 1, g + ld);
    }
    k += 2;
    g += 2 * ld;
  }
  if (k < nc) {
    int i = 0;
    for (; i + 8 * MLP_VL <= nv; i += 8 * MLP_VL) tile8x1(m, v, i, c, k, g + i);
    if (i < nv) tail(m, v, i, nv, c, k, g);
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

// The signals below a layer of 2 to 7 output units for m rows:
// e[q][c] = (sum_j d[q][j] * W[c * no + j]) * act'(in[q][c]), and 0 where the
// derivative of the activation is 0. The weights are turned, pull_cols inputs
// at a time, so that those of one output are contiguous and a vector holds
// several inputs. Every sum starts at 0 and adds the outputs in their order,
// as dot() does for fewer than eight entries.
enum { pull_cols = 64 };
MLP_INLINE void pullt(int act, int m, int no, int ni, const double* W, const double* const* in,
                      const double* const* d, double* const* e) {
  const vd zero = MLP_SPLAT(0.0), one = MLP_SPLAT(1.0);
  double T[7 * pull_cols];   // T[j * pull_cols + c]: the weight from input lo + c to output j
  for (int lo = 0; lo < ni; lo += pull_cols) {
    const int n = ni - lo < pull_cols ? ni - lo : pull_cols;
    for (int c = 0; c < n; ++c) {
      const double* Wc = W + (std::size_t)(lo + c) * no;
      for (int j = 0; j < no; ++j) T[j * pull_cols + c] = Wc[j];
    }
    for (int q = 0; q < m; ++q) {
      const double *dq = d[q], *v = in[q] + lo;
      double* eq = e[q] + lo;
      int c = 0;
      for (; c + 2 * MLP_VL <= n; c += 2 * MLP_VL) {
        vd r0 = zero, r1 = zero, v0, v1, t;
        for (int j = 0; j < no; ++j) {
          const double* Tj = T + j * pull_cols + c;
          const vd dj = MLP_SPLAT(dq[j]);
          MLP_LD(t, Tj); r0 += dj * t;
          MLP_LD(t, Tj + MLP_VL); r1 += dj * t;
        }
        MLP_LD(v0, v + c); MLP_LD(v1, v + c + MLP_VL);
        if (act == 0) {
          r0 = (vd)((vl)r0 & (vl)(v0 > zero));
          r1 = (vd)((vl)r1 & (vl)(v1 > zero));
        } else if (act == 1 || act == 2) {
          const vd g0 = act == 1 ? one - v0 * v0 : v0 * (one - v0);
          const vd g1 = act == 1 ? one - v1 * v1 : v1 * (one - v1);
          r0 = (vd)((vl)(r0 * g0) & (vl)(g0 != zero));
          r1 = (vd)((vl)(r1 * g1) & (vl)(g1 != zero));
        }
        MLP_ST(eq + c, r0); MLP_ST(eq + c + MLP_VL, r1);
      }
      for (; c < n; ++c) {
        const double x = v[c];
        const double g = act == 0 ? (x > 0.0 ? 1.0 : 0.0) : act == 1 ? 1.0 - x * x
                       : act == 2 ? x * (1.0 - x) : 1.0;
        double r = 0.0;
        for (int j = 0; j < no; ++j) r += dq[j] * T[j * pull_cols + c];
        eq[c] = g == 0.0 ? 0.0 : r * g;
      }
    }
  }
}

// Entries of x and y by number, those of y counted on from the end of x.
#if defined(__clang__)
#define MLP_MIX(x, y, ...) __builtin_shufflevector(x, y, __VA_ARGS__)
#else
#define MLP_MIX(x, y, ...) __builtin_shuffle(x, y, vl{__VA_ARGS__})
#endif

// Four dot products in one pass: s[k] = dot(no, d, w[k]) for k = 0..3,
// with the bits of dot(): the same eight partial sums, added in the same order,
// and the leftover entries after that.
MLP_INLINE void dot4(int no, const double* d, const double* const* w, double* s) {
  const double *w0 = w[0], *w1 = w[1], *w2 = w[2], *w3 = w[3];
  const int n8 = no - no % 8;
#if MLP_WIDE
  vd a = MLP_SPLAT(0.0), b = a, c = a, e = a, a1 = a, b1 = a, c1 = a, e1 = a;
  for (int j = 0; j < n8; j += 8) {
    vd x, y, t;
    MLP_LD(x, d + j); MLP_LD(y, d + j + 4);
    MLP_LD(t, w0 + j); a += x * t; MLP_LD(t, w0 + j + 4); a1 += y * t;
    MLP_LD(t, w1 + j); b += x * t; MLP_LD(t, w1 + j + 4); b1 += y * t;
    MLP_LD(t, w2 + j); c += x * t; MLP_LD(t, w2 + j + 4); c1 += y * t;
    MLP_LD(t, w3 + j); e += x * t; MLP_LD(t, w3 + j + 4); e1 += y * t;
  }
  // (p[0] + p[1]) + (p[2] + p[3]) of each sum p
  a = MLP_MIX(a, b, 0, 4, 2, 6) + MLP_MIX(a, b, 1, 5, 3, 7);
  c = MLP_MIX(c, e, 0, 4, 2, 6) + MLP_MIX(c, e, 1, 5, 3, 7);
  a1 = MLP_MIX(a1, b1, 0, 4, 2, 6) + MLP_MIX(a1, b1, 1, 5, 3, 7);
  c1 = MLP_MIX(c1, e1, 0, 4, 2, 6) + MLP_MIX(c1, e1, 1, 5, 3, 7);
  a = (MLP_MIX(a, c, 0, 1, 4, 5) + MLP_MIX(a, c, 2, 3, 6, 7)) +
      (MLP_MIX(a1, c1, 0, 1, 4, 5) + MLP_MIX(a1, c1, 2, 3, 6, 7));
  MLP_ST(s, a);
#else
  vd r[2][2];
  for (int h = 0; h < 2; ++h) {   // the sums 0 to 3, then 4 to 7
    vd a = MLP_SPLAT(0.0), b = a, c = a, e = a, a1 = a, b1 = a, c1 = a, e1 = a;
    for (int j = 4 * h; j < n8; j += 8) {
      vd x, y, t;
      MLP_LD(x, d + j); MLP_LD(y, d + j + 2);
      MLP_LD(t, w0 + j); a += x * t; MLP_LD(t, w0 + j + 2); a1 += y * t;
      MLP_LD(t, w1 + j); b += x * t; MLP_LD(t, w1 + j + 2); b1 += y * t;
      MLP_LD(t, w2 + j); c += x * t; MLP_LD(t, w2 + j + 2); c1 += y * t;
      MLP_LD(t, w3 + j); e += x * t; MLP_LD(t, w3 + j + 2); e1 += y * t;
    }
    r[h][0] = (MLP_MIX(a, b, 0, 2) + MLP_MIX(a, b, 1, 3)) +
              (MLP_MIX(a1, b1, 0, 2) + MLP_MIX(a1, b1, 1, 3));
    r[h][1] = (MLP_MIX(c, e, 0, 2) + MLP_MIX(c, e, 1, 3)) +
              (MLP_MIX(c1, e1, 0, 2) + MLP_MIX(c1, e1, 1, 3));
  }
  r[0][0] += r[1][0]; r[0][1] += r[1][1];
  MLP_ST(s, r[0][0]); MLP_ST(s + 2, r[0][1]);
#endif
  for (int j = n8; j < no; ++j) {
    s[0] += d[j] * w0[j];
    s[1] += d[j] * w1[j];
    s[2] += d[j] * w2[j];
    s[3] += d[j] * w3[j];
  }
}

// The signals of one row below a layer of 8 or more output units:
// e[c] = dot(no, d, W + c * no) * act'(in[c]), and 0 where the derivative of
// the activation is 0. Four units at a time, without a branch on the
// derivative.
MLP_INLINE void pull(int act, int no, int ni, const double* W, const double* in, const double* d,
                     double* e) {
  const vd zero = MLP_SPLAT(0.0), one = MLP_SPLAT(1.0);
  int c = 0;
  for (; c + 4 <= ni; c += 4) {
    const double* Wc = W + (std::size_t)c * no;
    const double* const w[4] = {Wc, Wc + no, Wc + 2 * (std::size_t)no, Wc + 3 * (std::size_t)no};
    double s[4];
    dot4(no, d, w, s);
    for (int i = 0; i < 4; i += MLP_VL) {
      vd r, v;
      MLP_LD(r, s + i); MLP_LD(v, in + c + i);
      if (act == 0) {
        r = (vd)((vl)r & (vl)(v > zero));
      } else if (act == 1 || act == 2) {
        const vd g = act == 1 ? one - v * v : v * (one - v);
        r = (vd)((vl)(r * g) & (vl)(g != zero));
      }
      MLP_ST(e + c + i, r);
    }
  }
  for (; c < ni; ++c) {
    const double v = in[c];
    const double g = act == 0 ? (v > 0.0 ? 1.0 : 0.0) : act == 1 ? 1.0 - v * v
                   : act == 2 ? v * (1.0 - v) : 1.0;
    e[c] = g == 0.0 ? 0.0 : dot(no, d, W + (std::size_t)c * no) * g;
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

// p = exp(r) - 1 and s = 2^k for x = k log 2 + r with |r| <= log(2)/2, so that
// exp(x) = s + s p: the reduction and the Taylor series of vexp
// (rr_simd_kernels.h). For |x| <= 708, where s is a normal number. A NaN gives
// a NaN in p.
MLP_INLINE void exp_parts(const vd& x, vd& p, vd& s) {
  const vd magic = MLP_SPLAT(6755399441055744.0);  // 1.5 * 2^52
  const vd l2e = MLP_SPLAT(1.4426950408889634074);
  const vd ln2h = MLP_SPLAT(6.93147180369123816490e-01);
  const vd ln2l = MLP_SPLAT(1.90821492927058770002e-10);
  const vd one = MLP_SPLAT(1.0);
  const vd t = x * l2e + magic;
  const vd k = t - magic;
  const vd r = (x - k * ln2h) - k * ln2l;
  const vd c13 = MLP_SPLAT(1.0 / 6227020800.0), c12 = MLP_SPLAT(1.0 / 479001600.0);
  const vd c11 = MLP_SPLAT(1.0 / 39916800.0), c10 = MLP_SPLAT(1.0 / 3628800.0);
  const vd c9 = MLP_SPLAT(1.0 / 362880.0), c8 = MLP_SPLAT(1.0 / 40320.0);
  const vd c7 = MLP_SPLAT(1.0 / 5040.0), c6 = MLP_SPLAT(1.0 / 720.0);
  const vd c5 = MLP_SPLAT(1.0 / 120.0), c4 = MLP_SPLAT(1.0 / 24.0);
  const vd c3 = MLP_SPLAT(1.0 / 6.0), c2 = MLP_SPLAT(0.5);
  const vd r2 = r * r, r4 = r2 * r2;
  const vd hi8 = (c10 + c11 * r) + (c12 + c13 * r) * r2;
  const vd mid = (c6 + c7 * r) + (c8 + c9 * r) * r2;
  const vd low = (c2 + c3 * r) + (c4 + c5 * r) * r2;
  p = r + r2 * (low + r4 * (mid + r4 * hi8));
  // the low bits of t hold k: 2^k is 1 with k added to its exponent
  s = (vd)((vl)one + ((vl)t << 52));
}

// v = tanh(v) = m / (m + 2) with m = exp(2 |v|) - 1, and the sign of v. m is
// formed as s p + (s - 1), which keeps the relative accuracy of a small v.
// From |v| = 20 on the result is 1.
MLP_INLINE void vtanh(vd& v) {
  const vd one = MLP_SPLAT(1.0), two = MLP_SPLAT(2.0), top = MLP_SPLAT(20.0);
  const vl sign = (vl)MLP_SPLAT(-0.0);
  const vl sg = (vl)v & sign;
  const vd a = (vd)((vl)v & ~sign);
  const vl big = (vl)(a > top);                    // false for a NaN
  const vd x = two * (vd)((big & (vl)top) | (~big & (vl)a));
  vd p, s;
  exp_parts(x, p, s);
  const vd m = s * p + (s - one);
  v = (vd)((vl)(m / (m + two)) | sg);
}

// v = 1 / (1 + exp(-v)) for v >= 0 and exp(v) / (1 + exp(v)) below, with
// exp(-|v|) taken as 0 beyond |v| = 708.
MLP_INLINE void vlogistic(vd& v) {
  const vd one = MLP_SPLAT(1.0), zero = MLP_SPLAT(0.0), top = MLP_SPLAT(708.0);
  const vl sign = (vl)MLP_SPLAT(-0.0);
  const vd a = (vd)((vl)v & ~sign);
  const vl big = (vl)(a > top);                    // false for a NaN
  const vd x = (vd)(((big & (vl)top) | (~big & (vl)a)) | sign);   // -min(|v|, 708)
  vd p, s;
  exp_parts(x, p, s);
  const vd e = (vd)(~big & (vl)(s + s * p));
  const vl neg = (vl)(v < zero);
  const vd num = (vd)((neg & (vl)e) | (~neg & (vl)one));
  v = num / (one + e);
}

// z = act(z) for tanh (act 1) and the logistic function (act 2). The leftover
// entries go through the same vector operations in a padded buffer, so the
// value of an entry depends neither on its place nor on the vector width.
static void activate(int act, int n, double* z) {
  vd v;
  for (int i = 0; i < n; i += MLP_VL) {
    const int m = n - i < MLP_VL ? n - i : MLP_VL;
    double buf[MLP_VL] = {0.0};
    if (m == MLP_VL) {
      MLP_LD(v, z + i);
    } else {
      for (int j = 0; j < m; ++j) buf[j] = z[i + j];
      MLP_LD(v, buf);
    }
    if (act == 1) vtanh(v);
    else vlogistic(v);
    if (m == MLP_VL) {
      MLP_ST(z + i, v);
    } else {
      MLP_ST(buf, v);
      for (int j = 0; j < m; ++j) z[i + j] = buf[j];
    }
  }
}

// Tiles of z[q][i] = b[i] + sum_c x[q][c] W[c * ld + i] for four rows q, with
// max(., 0) of it when `pos` is set: the tile of z stays in registers while
// the columns are added in their order, which gives the bits of one update of
// z per column. fwd2 takes two vectors of units from unit i on, fwd1 one vector
// and fwd1s one unit.
MLP_INLINE void fwd2(int ni, std::size_t ld, const double* W, const double* b,
                     const double* const* x, double* const* z, int i, bool pos) {
  const double *x0 = x[0], *x1 = x[1], *x2 = x[2], *x3 = x[3];
  vd a0, a1, b0, b1, c0, c1, d0, d1;
  MLP_LD(a0, b + i); MLP_LD(a1, b + i + MLP_VL);
  b0 = c0 = d0 = a0;
  b1 = c1 = d1 = a1;
  W += i;
  for (int c = 0; c < ni; ++c, W += ld) {
    vd w0, w1, t;
    MLP_LD(w0, W); MLP_LD(w1, W + MLP_VL);
    t = MLP_SPLAT(x0[c]); a0 += t * w0; a1 += t * w1;
    t = MLP_SPLAT(x1[c]); b0 += t * w0; b1 += t * w1;
    t = MLP_SPLAT(x2[c]); c0 += t * w0; c1 += t * w1;
    t = MLP_SPLAT(x3[c]); d0 += t * w0; d1 += t * w1;
  }
  if (pos) {
    const vd zero = MLP_SPLAT(0.0);
    a0 = (vd)((vl)a0 & (vl)(a0 > zero)); a1 = (vd)((vl)a1 & (vl)(a1 > zero));
    b0 = (vd)((vl)b0 & (vl)(b0 > zero)); b1 = (vd)((vl)b1 & (vl)(b1 > zero));
    c0 = (vd)((vl)c0 & (vl)(c0 > zero)); c1 = (vd)((vl)c1 & (vl)(c1 > zero));
    d0 = (vd)((vl)d0 & (vl)(d0 > zero)); d1 = (vd)((vl)d1 & (vl)(d1 > zero));
  }
  MLP_ST(z[0] + i, a0); MLP_ST(z[0] + i + MLP_VL, a1);
  MLP_ST(z[1] + i, b0); MLP_ST(z[1] + i + MLP_VL, b1);
  MLP_ST(z[2] + i, c0); MLP_ST(z[2] + i + MLP_VL, c1);
  MLP_ST(z[3] + i, d0); MLP_ST(z[3] + i + MLP_VL, d1);
}

MLP_INLINE void fwd1(int ni, std::size_t ld, const double* W, const double* b,
                     const double* const* x, double* const* z, int i, bool pos) {
  const double *x0 = x[0], *x1 = x[1], *x2 = x[2], *x3 = x[3];
  vd a0, b0, c0, d0;
  MLP_LD(a0, b + i);
  b0 = c0 = d0 = a0;
  W += i;
  for (int c = 0; c < ni; ++c, W += ld) {
    vd w;
    MLP_LD(w, W);
    a0 += MLP_SPLAT(x0[c]) * w;
    b0 += MLP_SPLAT(x1[c]) * w;
    c0 += MLP_SPLAT(x2[c]) * w;
    d0 += MLP_SPLAT(x3[c]) * w;
  }
  if (pos) {
    const vd zero = MLP_SPLAT(0.0);
    a0 = (vd)((vl)a0 & (vl)(a0 > zero)); b0 = (vd)((vl)b0 & (vl)(b0 > zero));
    c0 = (vd)((vl)c0 & (vl)(c0 > zero)); d0 = (vd)((vl)d0 & (vl)(d0 > zero));
  }
  MLP_ST(z[0] + i, a0); MLP_ST(z[1] + i, b0); MLP_ST(z[2] + i, c0); MLP_ST(z[3] + i, d0);
}

MLP_INLINE void fwd1s(int ni, std::size_t ld, const double* W, const double* b,
                      const double* const* x, double* const* z, int i, bool pos) {
  const double *x0 = x[0], *x1 = x[1], *x2 = x[2], *x3 = x[3];
  double a0 = b[i], b0 = a0, c0 = a0, d0 = a0;
  W += i;
  for (int c = 0; c < ni; ++c, W += ld) {
    const double w = W[0];
    a0 += x0[c] * w;
    b0 += x1[c] * w;
    c0 += x2[c] * w;
    d0 += x3[c] * w;
  }
  z[0][i] = pos && !(a0 > 0.0) ? 0.0 : a0;
  z[1][i] = pos && !(b0 > 0.0) ? 0.0 : b0;
  z[2][i] = pos && !(c0 > 0.0) ? 0.0 : c0;
  z[3][i] = pos && !(d0 > 0.0) ? 0.0 : d0;
}

// Whether every weight is finite and no bias is -0. Then adding 0 * W changes
// no sum, and the forward pass has the same bits whether it skips inputs that
// are 0 (one row) or not (four rows).
static bool plain(const MlpView& s, const double* theta) {
  const vd zero = MLP_SPLAT(0.0);
  vl bad = (vl)zero;
  bool ok = true;
  for (int l = 0; l < s.nlayer; ++l) {
    const double* W = theta + s.woff[l];
    const double* b = theta + s.boff[l];
    const std::size_t n = (std::size_t)s.size[l] * s.size[l + 1];
    vd v;
    std::size_t t = 0;
    for (; t + MLP_VL <= n; t += MLP_VL) {
      MLP_LD(v, W + t);
      bad |= (vl)(v - v != zero);
    }
    for (; t < n; ++t) ok &= W[t] - W[t] == 0.0;
    for (int j = 0; j < s.size[l + 1]; ++j) ok &= b[j] != 0.0 || !__builtin_signbit(b[j]);
  }
  for (int j = 0; j < MLP_VL; ++j) ok &= bad[j] == 0;
  return ok;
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
      else if (s.act != 3) activate(s.act, no, z);
    }
    in = z;
  }
}

// The rows that go through the network together. lane() needs work space for
// this many rows.
enum { block_rows = 16 };

// Rows of a matrix stored by column: out[q * p + j] = (x[j * ld + q] - center[j])
// / scale[j] for m rows q and p columns j, or x[j * ld + q] when center is null.
// The rows are taken block_rows at a time, so that the part of every column in
// use stays in the cache. turn() does MLP_VL columns of such a block for the
// rows lo to hi - 1, a multiple of MLP_VL: squares are turned in registers.
MLP_INLINE void turn(const double* x, std::size_t ld, std::size_t lo, std::size_t hi,
                     std::size_t p, bool scaled, const double* center, const double* scale,
                     double* out) {
  const vd zero = MLP_SPLAT(0.0);
  const vd c0 = scaled ? MLP_SPLAT(center[0]) : zero, s0 = scaled ? MLP_SPLAT(scale[0]) : zero;
  const vd c1 = scaled ? MLP_SPLAT(center[1]) : zero, s1 = scaled ? MLP_SPLAT(scale[1]) : zero;
#if MLP_WIDE
  const vd c2 = scaled ? MLP_SPLAT(center[2]) : zero, s2 = scaled ? MLP_SPLAT(scale[2]) : zero;
  const vd c3 = scaled ? MLP_SPLAT(center[3]) : zero, s3 = scaled ? MLP_SPLAT(scale[3]) : zero;
#endif
  for (std::size_t q = lo; q < hi; q += MLP_VL) {
    double* o = out + q * p;
    vd v0, v1;
    MLP_LD(v0, x + q);
    MLP_LD(v1, x + ld + q);
    if (scaled) {
      v0 = (v0 - c0) / s0;
      v1 = (v1 - c1) / s1;
    }
#if MLP_WIDE
    vd v2, v3;
    MLP_LD(v2, x + 2 * ld + q);
    MLP_LD(v3, x + 3 * ld + q);
    if (scaled) {
      v2 = (v2 - c2) / s2;
      v3 = (v3 - c3) / s3;
    }
    const vd a = MLP_MIX(v0, v1, 0, 4, 2, 6), b = MLP_MIX(v0, v1, 1, 5, 3, 7);
    const vd c = MLP_MIX(v2, v3, 0, 4, 2, 6), d = MLP_MIX(v2, v3, 1, 5, 3, 7);
    v0 = MLP_MIX(a, c, 0, 1, 4, 5);
    v1 = MLP_MIX(b, d, 0, 1, 4, 5);
    v2 = MLP_MIX(a, c, 2, 3, 6, 7);
    v3 = MLP_MIX(b, d, 2, 3, 6, 7);
    MLP_ST(o, v0);
    MLP_ST(o + p, v1);
    MLP_ST(o + 2 * p, v2);
    MLP_ST(o + 3 * p, v3);
#else
    const vd a = MLP_MIX(v0, v1, 0, 2), b = MLP_MIX(v0, v1, 1, 3);
    MLP_ST(o, a);
    MLP_ST(o + p, b);
#endif
  }
}

static void gather(const double* x, std::size_t ld, std::size_t m, int np, const double* center,
                   const double* scale, double* out) {
  const std::size_t p = (std::size_t)np, pv = p - p % MLP_VL;
  for (std::size_t lo = 0; lo < m; lo += block_rows) {
    const std::size_t hi = m - lo < block_rows ? m : lo + block_rows;
    const std::size_t hv = hi - (hi - lo) % MLP_VL;
    for (std::size_t j = 0; j < pv; j += MLP_VL) {
      const double* col = x + j * ld;
      if (center) turn(col, ld, lo, hv, p, true, center + j, scale + j, out + j);
      else turn(col, ld, lo, hv, p, false, nullptr, nullptr, out + j);
    }
    // the leftover columns, and the leftover rows of the others
    for (std::size_t j = 0; j < p; ++j) {
      const double* col = x + j * ld;
      std::size_t q = j < pv ? hv : lo;
      if (center) {
        const vd c = MLP_SPLAT(center[j]), s = MLP_SPLAT(scale[j]);
        for (; q < hv; q += MLP_VL) {
          vd v;
          double t[MLP_VL];
          MLP_LD(v, col + q);
          v = (v - c) / s;
          MLP_ST(t, v);
          for (int i = 0; i < MLP_VL; ++i) out[(q + i) * p + j] = t[i];
        }
        for (; q < hi; ++q) out[q * p + j] = (col[q] - center[j]) / scale[j];
      } else {
        for (; q < hi; ++q) out[q * p + j] = col[q];
      }
    }
  }
}

// The forward pass for m <= block_rows rows, with the bits of m calls of the
// one above: row q has input x[q] and activations a + q * s.acts. Four rows at
// a time when the parameters are `regular` (see plain), the rest one by one.
static void forward(const MlpView& s, const double* theta, const double* const* x, int m,
                    bool regular, double* a) {
  const int m4 = regular ? m - m % 4 : 0;
  for (int q = m4; q < m; ++q) forward(s, theta, x[q], a + (std::size_t)q * s.acts);
  if (m4 == 0) return;
  const double* in[block_rows];
  double* z[block_rows];
  for (int q = 0; q < m4; ++q) in[q] = x[q];
  for (int l = 0; l < s.nlayer; ++l) {
    const int ni = s.size[l], no = s.size[l + 1];
    const double* W = theta + s.woff[l];
    const double* b = theta + s.boff[l];
    const bool hidden = l + 1 < s.nlayer, pos = hidden && s.act == 0;
    for (int q = 0; q < m4; ++q) z[q] = a + (std::size_t)q * s.acts + s.aoff[l];
    if (no == 1) {
      for (int q = 0; q < m4; q += 4) {
        double t[4];
        dot4(ni, W, in + q, t);
        for (int k = 0; k < 4; ++k) z[q + k][0] = b[0] + t[k];
      }
      if (pos)
        for (int q = 0; q < m4; ++q) relu(1, z[q]);
    } else {
      int i = 0;
      for (; i + 2 * MLP_VL <= no; i += 2 * MLP_VL)
        for (int q = 0; q < m4; q += 4) fwd2(ni, no, W, b, in + q, z + q, i, pos);
      for (; i + MLP_VL <= no; i += MLP_VL)
        for (int q = 0; q < m4; q += 4) fwd1(ni, no, W, b, in + q, z + q, i, pos);
      for (; i < no; ++i)
        for (int q = 0; q < m4; q += 4) fwd1s(ni, no, W, b, in + q, z + q, i, pos);
    }
    if (hidden && (s.act == 1 || s.act == 2))
      for (int q = 0; q < m4; ++q) activate(s.act, no, z[q]);
    for (int q = 0; q < m4; ++q) in[q] = z[q];
  }
}

// The backward pass (Lean: back) for a block of m <= block_rows rows, added to
// `g` with the weights `wt`. Row q has input x[q], activations a + q * s.acts
// and, on entry, the derivative in the output in d + q * s.maxw; d and e are
// work space. The weight of a row is multiplied into that derivative, so the
// signals of all layers carry it. Every entry of the gradient adds the rows in
// their order.
static void backward(const MlpView& s, const double* theta, const double* const* x,
                     const double* a, const double* wt, int m, double* d, double* e, double* g) {
  const double* in[block_rows];
  double* cur[block_rows];   // the signal of each row in layer l
  double* next[block_rows];  // and in the layer below
  for (int q = 0; q < m; ++q) {
    cur[q] = d + (std::size_t)q * s.maxw;
    next[q] = e + (std::size_t)q * s.maxw;
    scale(s.size[s.nlayer], wt[q], cur[q], cur[q]);
  }
  for (int l = s.nlayer - 1; l >= 0; --l) {
    const int ni = s.size[l], no = s.size[l + 1];
    for (int q = 0; q < m; ++q)
      in[q] = l == 0 ? x[q] : a + (std::size_t)q * s.acts + s.aoff[l - 1];
    double* gW = g + s.woff[l];
    double* gb = g + s.boff[l];
    // outer: d_j * a_k for the weights, d_j for the biases
    if (no == 1) outer(m, in, cur, ni, 1, gW);
    else outer(m, cur, in, no, ni, gW);
    for (int q = 0; q < m; ++q) add(no, cur[q], gb);
    if (l == 0) break;
    // pull: sum_j d_j W_jk, times the derivative of the activation
    const double* W = theta + s.woff[l];
    const bool few = no >= 2 && no <= 7;
    if (few) pullt(s.act, m, no, ni, W, in, cur, next);
    for (int q = 0; q < m; ++q) {
      double *dq = cur[q], *eq = next[q];
      if (no == 1) {
        pull1(s.act, ni, dq[0], W, in[q], eq);
      } else if (!few) {
        pull(s.act, no, ni, W, in[q], dq, eq);
      }
      cur[q] = eq;
      next[q] = dq;
    }
  }
}

// The rows of lane L: loss, total weight and (when A.g is not null) gradient.
// Rows are taken block_rows at a time (rows without weight are left out); a, d
// and e hold as many rows' worth of work space.
static void lane(const MlpLane& A, std::size_t L, double* a, double* d, double* e) {
  const MlpView& s = *A.view;
  const std::size_t lo = A.nb * L / A.lanes, hi = A.nb * (L + 1) / A.lanes;
  double* g = A.g ? A.g + L * A.npar : nullptr;
  if (g) __builtin_memset(g, 0, sizeof(double) * A.npar);
  const bool regular = plain(s, A.theta);
  double loss = 0.0, sw = 0.0;
  std::size_t r = lo;
  while (r < hi) {
    const double* x[block_rows];
    std::size_t row[block_rows];
    double wt[block_rows];
    int m = 0;
    while (r < hi && m < block_rows) {
      const std::size_t i = A.idx ? (std::size_t)A.idx[r] : r;
      ++r;
      const double wi = A.w[i];
      sw += wi;
      if (wi == 0.0) continue;
      x[m] = A.xt + i * A.p;
      row[m] = i;
      wt[m] = wi;
      ++m;
    }
    forward(s, A.theta, x, m, regular, a);
    for (int q = 0; q < m; ++q)
      loss += wt[q] * mlp_loss_delta(A.family, A.k,
                                     a + (std::size_t)q * s.acts + s.aoff[s.nlayer - 1],
                                     A.yt + row[q] * A.k, d + (std::size_t)q * s.maxw);
    if (m > 0 && g) backward(s, A.theta, x, a, wt, m, d, e, g);
  }
  A.lane_loss[L] = loss;
  A.lane_w[L] = sw;
}

// The type of the table's first entry picks one of the two functions forward().
static const MlpKernels table = {forward, lane};

#undef MLP_INLINE
#undef MLP_VL
#undef MLP_SPLAT
#undef MLP_LD
#undef MLP_ST
#undef MLP_MIX

}  // namespace MLP_NS
