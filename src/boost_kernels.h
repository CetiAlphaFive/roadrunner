// roadrunner -- src/boost_kernels.h
//
// Loops over rows and over histogram cells of boosted_trees(), in two builds
// as the kernels of rr_simd.h: boost_kernels.cpp includes this file once per
// build with BK_NS set to the namespace and BK_WIDE to 1 when four doubles
// fit one register. No include guard. Both builds return the same bits: no
// multiply-add is fused, and every sum has a fixed order that does not
// depend on the register width.

namespace BK_NS {

#define BK_INLINE static inline __attribute__((always_inline))

// Four doubles.
#if BK_WIDE
typedef double v4 __attribute__((vector_size(32)));
BK_INLINE v4 make4(double a, double b, double c, double d) { return v4{a, b, c, d}; }
BK_INLINE double hsum(const v4& x) { return (x[0] + x[1]) + (x[2] + x[3]); }
#else
typedef double v2 __attribute__((vector_size(16)));
struct v4 { v2 a, b; };
BK_INLINE v4 make4(double a, double b, double c, double d) { return {v2{a, b}, v2{c, d}}; }
BK_INLINE double hsum(const v4& x) { return (x.a[0] + x.a[1]) + (x.b[0] + x.b[1]); }
BK_INLINE v4 operator+(const v4& x, const v4& y) { return {x.a + y.a, x.b + y.b}; }
BK_INLINE v4 operator-(const v4& x, const v4& y) { return {x.a - y.a, x.b - y.b}; }
BK_INLINE v4 operator*(const v4& x, const v4& y) { return {x.a * y.a, x.b * y.b}; }
BK_INLINE v4 operator/(const v4& x, const v4& y) { return {x.a / y.a, x.b / y.b}; }
#endif
#if BK_WIDE   // lanes 1, 1, 3, 3
#if defined(__clang__)
#define BK_ODD4(x) __builtin_shufflevector(x, x, 1, 1, 3, 3)
#else
typedef long long shuffle4 __attribute__((vector_size(32)));
#define BK_ODD4(x) __builtin_shuffle(x, shuffle4{1, 1, 3, 3})
#endif
#endif
BK_INLINE v4 all4(double c) { return make4(c, c, c, c); }
BK_INLINE v4 load4(const double* p) {
  v4 x;
  std::memcpy(&x, p, sizeof(v4));
  return x;
}

// Adds the terms of four leaves to the two sums of each border's score, and
// the products of the two sides' weights to div (positive where the border
// divides one of the leaves). h: the leaves' tables, (sum of weight *
// gradient, sum of weight) by bin.
static void score4(const double* const* h, int nb, int ncut, bool one_level, bool cosine, double lam,
                   double* __restrict__ num, double* __restrict__ den, double* __restrict__ div) {
  v4 cs[256], cw[256];
  const double *h0 = h[0], *h1 = h[1], *h2 = h[2], *h3 = h[3];
  v4 ts = all4(0.0), tw = ts;
  for (int k = 0; k < nb; ++k) {
    ts = ts + make4(h0[2 * k], h1[2 * k], h2[2 * k], h3[2 * k]);
    tw = tw + make4(h0[2 * k + 1], h1[2 * k + 1], h2[2 * k + 1], h3[2 * k + 1]);
    cs[k] = ts;
    cw[k] = tw;
  }
  if (one_level) {   // one level against the rest
    for (int k = 0; k < ncut; ++k) {
      cs[k] = ts - make4(h0[2 * k], h1[2 * k], h2[2 * k], h3[2 * k]);
      cw[k] = tw - make4(h0[2 * k + 1], h1[2 * k + 1], h2[2 * k + 1], h3[2 * k + 1]);
    }
  }
  const v4 l4 = all4(lam), one = all4(1.0);
  for (int k = 0; k < ncut; ++k) {
    const v4 s0 = cs[k], w0 = cw[k], s1 = ts - s0, w1 = tw - w0;
    // both steps from one division, the slowest operation here
    const v4 d0 = w0 + l4, d1 = w1 + l4, q = one / (d0 * d1);
    const v4 a0 = s0 * (d1 * q), a1 = s1 * (d0 * q);
    num[k] += hsum(s0 * a0 + s1 * a1);
    if (cosine) den[k] += hsum(w0 * a0 * a0 + w1 * a1 * a1);
    div[k] += hsum(w0 * w1);
  }
}

// big -= small for the tables of two children of a leaf, `per` numbers
// each, `big` holding the parent's; a cell whose weight is not above tol is
// empty.
static void subtract(double* __restrict__ big, const double* __restrict__ small, std::size_t per, double tol) {
  std::size_t k = 0;
#if BK_WIDE
  typedef long long i4 __attribute__((vector_size(32)));
  const v4 t = all4(tol);
  for (; k + 4 <= per; k += 4) {
    const v4 d = load4(big + k) - load4(small + k);
    const v4 w = BK_ODD4(d);
    const v4 r = (v4)((i4)d & (i4)(w > t));
    std::memcpy(big + k, &r, sizeof(r));
  }
#endif
  for (; k < per; k += 2) {
    const double s = big[k] - small[k], w = big[k + 1] - small[k + 1];
    big[k] = w > tol ? s : 0.0;
    big[k + 1] = w > tol ? w : 0.0;
  }
}

// out = a + s * b, and out += s * b.
static void code_first(const int* __restrict__ a, const std::uint32_t* __restrict__ b, std::uint32_t s,
                       std::size_t n, std::uint32_t* __restrict__ out) {
  if (b == nullptr) for (std::size_t i = 0; i < n; ++i) out[i] = (std::uint32_t)a[i];
  else for (std::size_t i = 0; i < n; ++i) out[i] = (std::uint32_t)a[i] + s * b[i];
}
static void code_next(const int* __restrict__ b, std::uint32_t s, std::size_t n, std::uint32_t* __restrict__ out) {
  for (std::size_t i = 0; i < n; ++i) out[i] += s * (std::uint32_t)b[i];
}

// The bins of the three priors from the counts before each row: c = rows of
// the upper class, f = borders / (rows + 1). floor(f * (c + prior) + 1e-6).
static void ts_bins(const double* __restrict__ c, const double* __restrict__ f, std::size_t n,
                    std::uint32_t* __restrict__ out) {
  for (std::size_t i = 0; i < n; ++i) {
    const int b0 = (int)(c[i] * f[i] + 1e-6);
    const int b1 = (int)((c[i] + 0.5) * f[i] + 1e-6);
    const int b2 = (int)((c[i] + 1.0) * f[i] + 1e-6);
    out[i] = (std::uint32_t)(b0 | (b1 << 8) | (b2 << 16));
  }
}

// leaf |= (outcome of a split) << k
static void split_above(const std::uint8_t* __restrict__ b, int border, int k, std::size_t n, int* __restrict__ leaf) {
  for (std::size_t i = 0; i < n; ++i) leaf[i] |= (int)(b[i] > border) << k;
}
static void split_equal(const std::uint8_t* __restrict__ b, int level, int k, std::size_t n, int* __restrict__ leaf) {
  for (std::size_t i = 0; i < n; ++i) leaf[i] |= (int)(b[i] == level) << k;
}
static void split_byte(const std::uint32_t* __restrict__ b, int byte, int border, int k, std::size_t n,
                       int* __restrict__ leaf) {
  const int sh = 8 * byte;
  for (std::size_t i = 0; i < n; ++i) leaf[i] |= (int)((int)((b[i] >> sh) & 0xFFu) > border) << k;
}
// bits |= (b > border) << k
static void split_bits(const std::uint8_t* __restrict__ b, int border, int k, std::size_t n,
                       std::uint32_t* __restrict__ bits) {
  for (std::size_t i = 0; i < n; ++i) bits[i] |= (std::uint32_t)(b[i] > border) << k;
}

// r = y - f
static void residual(const double* __restrict__ y, const double* __restrict__ f, std::size_t n, double* __restrict__ r) {
  for (std::size_t i = 0; i < n; ++i) r[i] = y[i] - f[i];
}

// sqrt(g^2 + reg)
static void magnitude(const double* __restrict__ g, double reg, std::size_t n, double* __restrict__ out) {
  for (std::size_t i = 0; i < n; ++i) out[i] = __builtin_sqrt(g[i] * g[i] + reg);
}

// The sum and the largest of |g|.
static void abs_sum_max(const double* g, std::size_t n, double* sum, double* mx) {
  double s[4] = {0, 0, 0, 0}, m[4] = {0, 0, 0, 0};
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4)
    for (int j = 0; j < 4; ++j) {
      const double a = __builtin_fabs(g[i + j]);
      s[j] += a;
      m[j] = a > m[j] ? a : m[j];
    }
  for (; i < n; ++i) {
    const double a = __builtin_fabs(g[i]);
    s[0] += a;
    m[0] = a > m[0] ? a : m[0];
  }
  *sum = (s[0] + s[1]) + (s[2] + s[3]);
  for (int j = 1; j < 4; ++j) m[0] = m[j] > m[0] ? m[j] : m[0];
  *mx = m[0];
}

// The sum of the x not above mu, and the number above it.
static void sum_upto(const double* x, std::size_t n, double mu, double* sum, double* above) {
  v4 s = all4(0.0), c = s;
  std::size_t i = 0;
#if BK_WIDE
  const v4 m = all4(mu), one = all4(1.0);
  typedef long long i4 __attribute__((vector_size(32)));
  for (; i + 4 <= n; i += 4) {
    const v4 v = load4(x + i);
    const i4 up = v > m;
    s = s + (v4)((i4)v & ~up);
    c = c + (v4)((i4)one & up);
  }
#else
  const v2 m = {mu, mu}, one = {1.0, 1.0};
  typedef long long i2 __attribute__((vector_size(16)));
  for (; i + 4 <= n; i += 4) {
    const v4 v = load4(x + i);
    const i2 ua = v.a > m, ub = v.b > m;
    s.a += (v2)((i2)v.a & ~ua);
    s.b += (v2)((i2)v.b & ~ub);
    c.a += (v2)((i2)one & ua);
    c.b += (v2)((i2)one & ub);
  }
#endif
  double st = 0.0, ct = 0.0;
  for (; i < n; ++i) {
    if (x[i] > mu) ct += 1.0; else st += x[i];
  }
  *sum = hsum(s) + st;
  *above = hsum(c) + ct;
}

// The sums of b w and b w g^2.
static void weight_sums(const double* b, const double* w, const double* g, std::size_t n, double* s1, double* s2) {
  v4 a = all4(0.0), c = a;
  std::size_t i = 0;
  for (; i + 4 <= n; i += 4) {
    const v4 bw = load4(b + i) * load4(w + i), gi = load4(g + i);
    a = a + bw;
    c = c + bw * gi * gi;
  }
  double ra = 0.0, rc = 0.0;
  for (; i < n; ++i) {
    const double bw = b[i] * w[i];
    ra += bw;
    rc += bw * g[i] * g[i];
  }
  *s1 = hsum(a) + ra;
  *s2 = hsum(c) + rc;
}

static const Kernels table = {score4, subtract, code_first, code_next, ts_bins, split_above, split_equal,
                              split_byte, split_bits, residual, magnitude, abs_sum_max, sum_upto, weight_sums};

#undef BK_INLINE
#undef BK_ODD4

}  // namespace BK_NS
