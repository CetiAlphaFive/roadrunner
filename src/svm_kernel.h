// src/svm_kernel.h
//
// Part of rr_simd_kernels.h, which includes it once per build: no include guard.
//
// Element-wise passes of the support vector machine solver (svm.cpp). None
// of them adds across rows, so the two builds agree bit for bit and a result
// does not depend on how the rows are split between threads.

// o[j] = exp(-g * max(0, xs + s[j] - 2 o[j])): the Gaussian kernel from the
// dot products o, the squared norms s of the rows and xs of the point.
static void svm_rbf(double* o, const double* s, double xs, double g, int m) {
  const v4d vxs = RR_ALL(xs), two = RR_ALL(2.0), zero = RR_ZERO, mg = RR_ALL(-g);
  for (int i = 0; i < m; i += 4) {
    const int k = m - i < 4 ? m - i : 4;
    double bo[4] = {0.0}, bs[4] = {0.0};
    v4d d, vs;
    if (k == 4) {
      RR_LD(d, o + i); RR_LD(vs, s + i);
    } else {
      for (int q = 0; q < k; ++q) { bo[q] = o[i + q]; bs[q] = s[i + q]; }
      RR_LD(d, bo); RR_LD(vs, bs);
    }
    d = (vxs + vs) - two * d;
    select(greater(zero, d), zero, d, d);
    d = mg * d;
    vexp(d);
    if (k == 4) {
      RR_ST(o + i, d);
    } else {
      RR_ST(bo, d);
      for (int q = 0; q < k; ++q) o[i + q] = bo[q];
    }
  }
}

RR_INLINE void vmax(v4d& acc, const v4d& x) { select(greater(x, acc), x, acc, acc); }
RR_INLINE void vmin(v4d& acc, const v4d& x) { select(greater(acc, x), x, acc, acc); }
RR_INLINE double hmax(const v4d& x) {
  double b[4];
  RR_ST(b, x);
  double r = b[0];
  for (int q = 1; q < 4; ++q) if (b[q] > r) r = b[q];
  return r;
}
RR_INLINE double hmin(const v4d& x) {
  double b[4];
  RR_ST(b, x);
  double r = b[0];
  for (int q = 1; q < 4; ++q) if (b[q] < r) r = b[q];
  return r;
}

// v[r] -= t * (ki[r] - kj[r]): the violations after a step of length t; then
// *mx = max(*mx, v[r] + upm[r]) and *mn = min(*mn, v[r] + lowm[r]), where upm
// is 0 on `up` and -inf elsewhere, lowm 0 on `low` and +inf elsewhere. A
// maximum does not depend on the order it is taken in.
static void svm_update(double* v, const double* ki, const double* kj, double t,
                       const double* upm, const double* lowm, int m, double* mx,
                       double* mn) {
  const v4d vt = RR_ALL(t);
  v4d amx = RR_ALL(*mx), amn = RR_ALL(*mn);
  int i = 0;
  for (; i + 3 < m; i += 4) {
    v4d a, b, x, u, l;
    RR_LD(x, v + i); RR_LD(a, ki + i); RR_LD(b, kj + i);
    RR_LD(u, upm + i); RR_LD(l, lowm + i);
    x -= vt * (a - b);
    RR_ST(v + i, x);
    vmax(amx, x + u);
    vmin(amn, x + l);
  }
  double rmx = hmax(amx), rmn = hmin(amn);
  for (; i < m; ++i) {
    v[i] -= t * (ki[i] - kj[i]);
    const double xu = v[i] + upm[i], xl = v[i] + lowm[i];
    if (xu > rmx) rmx = xu;
    if (xl < rmn) rmn = xl;
  }
  *mx = rmx;
  *mn = rmn;
}

// sc[r] = b^2 / (e > 0 ? e : tau) with b = mtop - v[r] and
// e = kii + kd[r] - 2 ki[r], or -1 where b is not positive, plus lowneg[r]
// (0 on `low`, -inf elsewhere): the score of every second coordinate of a
// pair. Returns the largest.
static double svm_score(const double* v, const double* kd, const double* ki,
                        const double* lowneg, double mtop, double kii, double tau, int m,
                        double* sc) {
  const v4d vm = RR_ALL(mtop), vk = RR_ALL(kii), two = RR_ALL(2.0), zero = RR_ZERO;
  const v4d vtau = RR_ALL(tau), neg = RR_ALL(-1.0);
  v4d best = neg;
  int i = 0;
  for (; i + 3 < m; i += 4) {
    v4d x, d, k, b, e, s, l;
    RR_LD(x, v + i); RR_LD(d, kd + i); RR_LD(k, ki + i); RR_LD(l, lowneg + i);
    b = vm - x;
    e = (vk + d) - two * k;
    select(greater(e, zero), e, vtau, e);
    s = (b * b) / e;
    select(greater(b, zero), s, neg, s);
    s = s + l;
    RR_ST(sc + i, s);
    vmax(best, s);
  }
  double r = hmax(best);
  for (; i < m; ++i) {
    const double b = mtop - v[i];
    const double e = (kii + kd[i]) - 2.0 * ki[i];
    sc[i] = (b > 0.0 ? (b * b) / (e > 0.0 ? e : tau) : -1.0) + lowneg[i];
    if (sc[i] > r) r = sc[i];
  }
  return r;
}

// f[r] = X b_r over m rows for k vectors b_r = b[r p .. r p + p): each with the
// operations of lincomb() in its order, so with its bits. Four columns of X
// serve all k before the next four; m should be small enough for them and the
// k results to stay in the first cache.
static void svm_lincombs(const double* X, std::size_t ld, int p, const double* b,
                         int k, int m, double* const* f) {
  for (int r = 0; r < k; ++r)
    for (int i = 0; i < m; ++i) f[r][i] = 0.0;
  int j = 0;
  for (; j + 3 < p; j += 4) {
    const double* x = X + (std::size_t)j * ld;
    for (int r = 0; r < k; ++r) {
      const double* c = b + (std::size_t)r * p + j;
      add4(f[r], x, x + ld, x + 2 * ld, x + 3 * ld, c[0], c[1], c[2], c[3], m);
    }
  }
  for (; j < p; ++j)
    for (int r = 0; r < k; ++r)
      add1(f[r], X + (std::size_t)j * ld, b[(std::size_t)r * p + j], m);
}

// f[r] += sum_j b[j] x[j][r] over k rows of the kernel matrix, added in the
// order of j: splitting the k rows over several calls gives the same bits.
static void svm_add_rows(double* f, const double* const* x, const double* b, int k, int n) {
  const int tile = 512;
  for (int off = 0; off < n; off += tile) {
    const int m = n - off < tile ? n - off : tile;
    int j = 0;
    for (; j + 3 < k; j += 4)
      add4(f + off, x[j] + off, x[j + 1] + off, x[j + 2] + off, x[j + 3] + off,
           b[j], b[j + 1], b[j + 2], b[j + 3], m);
    for (; j < k; ++j) add1(f + off, x[j] + off, b[j], m);
  }
}

// Eight rows x (p columns of eight) times four vectors. The eight running sums
// stay in registers; each adds its products in the order of the columns.
RR_INLINE void cross8x4(const double* x, int p, const double* const* b, double* const* f) {
  const double *b0 = b[0], *b1 = b[1], *b2 = b[2], *b3 = b[3];
  v4d l0 = RR_ZERO, l1 = l0, l2 = l0, l3 = l0, h0 = l0, h1 = l0, h2 = l0, h3 = l0;
  for (int j = 0; j < p; ++j, x += 8) {
    v4d lo, hi;
    RR_LD(lo, x); RR_LD(hi, x + 4);
    const v4d c0 = RR_ALL(b0[j]); l0 += c0 * lo; h0 += c0 * hi;
    const v4d c1 = RR_ALL(b1[j]); l1 += c1 * lo; h1 += c1 * hi;
    const v4d c2 = RR_ALL(b2[j]); l2 += c2 * lo; h2 += c2 * hi;
    const v4d c3 = RR_ALL(b3[j]); l3 += c3 * lo; h3 += c3 * hi;
  }
  RR_ST(f[0], l0); RR_ST(f[0] + 4, h0);
  RR_ST(f[1], l1); RR_ST(f[1] + 4, h1);
  RR_ST(f[2], l2); RR_ST(f[2] + 4, h2);
  RR_ST(f[3], l3); RR_ST(f[3] + 4, h3);
}

// Two panels (sixteen rows) times two vectors, and four panels times one: as
// many sums in registers as cross8x4() has, so that one or two vectors left
// over cost no more per product than four. q = 8 p, from one panel to the next.
RR_INLINE void cross16x2(const double* x, int p, const double* b0, const double* b1,
                         double* f0, double* f1) {
  const std::size_t q = 8 * (std::size_t)p;
  v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, t0 = s0, t1 = s0, t2 = s0, t3 = s0;
  for (int j = 0; j < p; ++j, x += 8) {
    v4d x0, x1, x2, x3;
    RR_LD(x0, x); RR_LD(x1, x + 4); RR_LD(x2, x + q); RR_LD(x3, x + q + 4);
    const v4d c0 = RR_ALL(b0[j]); s0 += c0 * x0; s1 += c0 * x1; s2 += c0 * x2; s3 += c0 * x3;
    const v4d c1 = RR_ALL(b1[j]); t0 += c1 * x0; t1 += c1 * x1; t2 += c1 * x2; t3 += c1 * x3;
  }
  RR_ST(f0, s0); RR_ST(f0 + 4, s1); RR_ST(f0 + 8, s2); RR_ST(f0 + 12, s3);
  RR_ST(f1, t0); RR_ST(f1 + 4, t1); RR_ST(f1 + 8, t2); RR_ST(f1 + 12, t3);
}

RR_INLINE void cross32x1(const double* x, int p, const double* b, double* f) {
  const std::size_t q = 8 * (std::size_t)p;
  v4d s0 = RR_ZERO, s1 = s0, s2 = s0, s3 = s0, s4 = s0, s5 = s0, s6 = s0, s7 = s0;
  for (int j = 0; j < p; ++j, x += 8) {
    const v4d c = RR_ALL(b[j]);
    v4d u, v;
    RR_LD(u, x); RR_LD(v, x + 4); s0 += c * u; s1 += c * v;
    RR_LD(u, x + q); RR_LD(v, x + q + 4); s2 += c * u; s3 += c * v;
    RR_LD(u, x + 2 * q); RR_LD(v, x + 2 * q + 4); s4 += c * u; s5 += c * v;
    RR_LD(u, x + 3 * q); RR_LD(v, x + 3 * q + 4); s6 += c * u; s7 += c * v;
  }
  RR_ST(f, s0); RR_ST(f + 4, s1); RR_ST(f + 8, s2); RR_ST(f + 12, s3);
  RR_ST(f + 16, s4); RR_ST(f + 20, s5); RR_ST(f + 24, s6); RR_ST(f + 28, s7);
}

// svm_lincombs() for a matrix packed in panels of eight rows, each panel p
// columns of eight; m is a multiple of eight. The same bits.
static void svm_cross(const double* P, int p, const double* b, int k, int m,
                      double* const* f) {
  double unused[8];
  for (int r = 0; r < k; r += 4) {
    const double* b0 = b + (std::size_t)r * p;
    int i = 0;
    if (k - r == 2)
      for (; i + 15 < m; i += 16)
        cross16x2(P + (std::size_t)i * p, p, b0, b0 + p, f[r] + i, f[r + 1] + i);
    if (k - r == 1)
      for (; i + 31 < m; i += 32) cross32x1(P + (std::size_t)i * p, p, b0, f[r] + i);
    for (; i < m; i += 8) {
      const double* br[4];
      double* fr[4];
      for (int q = 0; q < 4; ++q) {
        const bool in = r + q < k;
        br[q] = in ? b0 + (std::size_t)q * p : b0;
        fr[q] = in ? f[r + q] + i : unused;
      }
      cross8x4(P + (std::size_t)i * p, p, br, fr);
    }
  }
}

// Columns c[0..3] = the rows r[0..3] of a 4 x 4 block.
RR_INLINE void transpose4(const v4d* r, v4d* c) {
#if RR_PAIR
  const v2i lo = {0, 2}, hi = {1, 3};
  c[0] = {__builtin_shuffle(r[0].a, r[1].a, lo), __builtin_shuffle(r[2].a, r[3].a, lo)};
  c[1] = {__builtin_shuffle(r[0].a, r[1].a, hi), __builtin_shuffle(r[2].a, r[3].a, hi)};
  c[2] = {__builtin_shuffle(r[0].b, r[1].b, lo), __builtin_shuffle(r[2].b, r[3].b, lo)};
  c[3] = {__builtin_shuffle(r[0].b, r[1].b, hi), __builtin_shuffle(r[2].b, r[3].b, hi)};
#else
#if defined(__clang__)
#define RR_MIX(x, y, i, j, k, l) __builtin_shufflevector(x, y, i, j, k, l)
#else
#define RR_MIX(x, y, i, j, k, l) __builtin_shuffle(x, y, v4i{i, j, k, l})
#endif
  const v4d e0 = RR_MIX(r[0], r[1], 0, 4, 2, 6), o0 = RR_MIX(r[0], r[1], 1, 5, 3, 7);
  const v4d e1 = RR_MIX(r[2], r[3], 0, 4, 2, 6), o1 = RR_MIX(r[2], r[3], 1, 5, 3, 7);
  c[0] = RR_MIX(e0, e1, 0, 1, 4, 5);
  c[1] = RR_MIX(o0, o1, 0, 1, 4, 5);
  c[2] = RR_MIX(e0, e1, 2, 3, 6, 7);
  c[3] = RR_MIX(o0, o1, 2, 3, 6, 7);
#undef RR_MIX
#endif
}

// s[8 q + u] += sum_j b[q ldb + j] x[u][j] over j < m, for eight vectors x and
// k vectors b. Each of the 8 k sums is one chain of additions in the order of
// j, with one lane per x, so it has the bits of the plain loop, and splitting
// the m values over several calls does not change them.
static void svm_sums(const double* const* x, int m, const double* b, std::size_t ldb,
                     int k, double* s) {
  const int tile = 64;
  double t[8 * 64];  // the tile with its eight values of one j side by side
  for (int off = 0; off < m; off += tile) {
    const int w = m - off < tile ? m - off : tile;
    for (int h = 0; h < 8; h += 4) {
      int j = 0;
      for (; j + 3 < w; j += 4) {
        v4d r[4], c[4];
        for (int u = 0; u < 4; ++u) RR_LD(r[u], x[h + u] + off + j);
        transpose4(r, c);
        for (int u = 0; u < 4; ++u) RR_ST(t + 8 * (j + u) + h, c[u]);
      }
      for (; j < w; ++j)
        for (int u = 0; u < 4; ++u) t[8 * j + h + u] = x[h + u][off + j];
    }
    int q = 0;
    for (; q + 1 < k; q += 2) {
      const double* b0 = b + (std::size_t)q * ldb + off;
      const double* b1 = b0 + ldb;
      double* sq = s + 8 * (std::size_t)q;
      v4d l0, h0, l1, h1;
      RR_LD(l0, sq); RR_LD(h0, sq + 4); RR_LD(l1, sq + 8); RR_LD(h1, sq + 12);
      for (int j = 0; j < w; ++j) {
        v4d lo, hi;
        RR_LD(lo, t + 8 * j); RR_LD(hi, t + 8 * j + 4);
        const v4d c0 = RR_ALL(b0[j]); l0 += c0 * lo; h0 += c0 * hi;
        const v4d c1 = RR_ALL(b1[j]); l1 += c1 * lo; h1 += c1 * hi;
      }
      RR_ST(sq, l0); RR_ST(sq + 4, h0); RR_ST(sq + 8, l1); RR_ST(sq + 12, h1);
    }
    if (q < k) {
      const double* b0 = b + (std::size_t)q * ldb + off;
      double* sq = s + 8 * (std::size_t)q;
      v4d l0, h0;
      RR_LD(l0, sq); RR_LD(h0, sq + 4);
      for (int j = 0; j < w; ++j) {
        v4d lo, hi;
        RR_LD(lo, t + 8 * j); RR_LD(hi, t + 8 * j + 4);
        const v4d c0 = RR_ALL(b0[j]); l0 += c0 * lo; h0 += c0 * hi;
      }
      RR_ST(sq, l0); RR_ST(sq + 4, h0);
    }
  }
}
