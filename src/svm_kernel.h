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
