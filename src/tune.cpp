// The search engine behind rr_tune(): where to look next, given what has been tried.
//
// A setting is a point u of the unit cube. A numeric or whole-number setting is one
// coordinate in [0, 1] (the R side maps it to its range, on a log scale where asked); a
// choice among k values is one coordinate holding 0, ..., k - 1. Coordinates with few
// possible values come with the list of them (`snap`), and every proposal is moved to the
// nearest one, so that what is scored here is what will be fitted.
//
// Four ways to propose:
//   design   random points, or a scrambled Sobol' sequence (direction numbers of Joe and
//            Kuo 2008, a random digital shift);
//   TPE      the tree-structured Parzen estimator (Bergstra et al. 2011) in its
//            multivariate form (Falkner et al. 2018), with Optuna's choices of split,
//            bandwidth and weights;
//   GP       a Gaussian process, Matern 5/2 with one length scale per coordinate and a
//            fitted noise variance, all at their posterior mode, and the logarithm of
//            expected improvement;
//   forest   a random forest of regression trees, whose spread over trees gives the
//            uncertainty, and the logarithm of expected improvement, as in SMAC (Hutter et
//            al. 2011, Lindauer et al. 2022).
// Several proposals at once: each one is added to the data before the next is made, with
// the model's prediction as its loss (among the poor ones for TPE).
//
// Every function is a pure function of its arguments. Random numbers are hashes of the seed
// and a counter, so R's generator is not touched, nothing depends on the thread count, and
// the linear algebra is written out here so that nothing depends on the BLAS in use either.
#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>
#include <R_ext/Applic.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace {

const double kInf = std::numeric_limits<double>::infinity();

struct Rng {  // splitmix64
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
  }
  double unif() { return (double)((next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
  int below(int n) { return (int)(next() % (std::uint64_t)n); }
  double norm() { return R::qnorm(unif(), 0.0, 1.0, 1, 0); }
};
Rng stream(double seed, std::uint64_t a, std::uint64_t b = 0) {
  Rng r((std::uint64_t)(std::int64_t)seed ^ (a * 0xC2B2AE3D27D4EB4Full));
  r.s = r.next() ^ (b * 0xFF51AFD7ED558CCDull);
  r.next();
  return r;
}

using Point = std::vector<double>;

struct Space {
  int d = 0;
  std::vector<int> k;                      // 0: numeric; >= 2: that many unordered choices
  std::vector<std::vector<double>> snap;   // possible values of a numeric coordinate; empty: any
  Space(const Rcpp::IntegerVector& kind, const Rcpp::List& sn) {
    d = kind.size();
    if (d < 1 || sn.size() != d) Rcpp::stop("tune: bad search space");
    k.assign(kind.begin(), kind.end());
    for (int j = 0; j < d; ++j) snap.push_back(Rcpp::as<std::vector<double>>(sn[j]));
  }
  double fit(int j, double u) const {
    if (k[j]) return std::min((double)(k[j] - 1), std::max(0.0, std::floor(u)));
    u = std::min(1.0, std::max(0.0, u));
    const std::vector<double>& s = snap[j];
    if (s.empty()) return u;
    const std::size_t i = std::lower_bound(s.begin(), s.end(), u) - s.begin();
    if (i == 0) return s.front();
    if (i == s.size()) return s.back();
    return u - s[i - 1] <= s[i] - u ? s[i - 1] : s[i];
  }
  // a uniform number to a value of coordinate j
  double from_unif(int j, double v) const {
    return fit(j, k[j] ? v * k[j] : v);
  }
  Point random(Rng& r) const {
    Point p(d);
    for (int j = 0; j < d; ++j) p[j] = from_unif(j, r.unif());
    return p;
  }
};

bool same(const Point& a, const Point& b) {
  for (std::size_t j = 0; j < a.size(); ++j)
    if (std::fabs(a[j] - b[j]) > 1e-9) return false;
  return true;
}
bool seen(const std::vector<Point>& X, const Point& p) {
  for (const Point& q : X) if (same(q, p)) return true;
  return false;
}

// ---- Sobol' ----------------------------------------------------------------

// Joe and Kuo's new-joe-kuo-6.21201, dimensions 2 to 21: degree, coefficients, m.
struct JK { int s, a; int m[7]; };
const JK kJK[20] = {
  {1, 0, {1}},                  {2, 1, {1, 3}},                {3, 1, {1, 3, 1}},
  {3, 2, {1, 1, 1}},            {4, 1, {1, 1, 3, 3}},          {4, 4, {1, 3, 5, 13}},
  {5, 2, {1, 1, 5, 5, 17}},     {5, 4, {1, 1, 5, 5, 5}},       {5, 7, {1, 1, 7, 11, 19}},
  {5, 11, {1, 1, 5, 1, 1}},     {5, 13, {1, 1, 1, 3, 11}},     {5, 14, {1, 3, 5, 5, 31}},
  {6, 1, {1, 3, 3, 9, 7, 49}},  {6, 13, {1, 1, 1, 15, 21, 21}}, {6, 16, {1, 3, 1, 13, 27, 49}},
  {6, 19, {1, 1, 1, 15, 7, 5}}, {6, 22, {1, 3, 1, 15, 13, 25}}, {6, 25, {1, 1, 5, 5, 19, 61}},
  {7, 1, {1, 3, 7, 11, 23, 15, 103}}, {7, 4, {1, 3, 7, 13, 13, 15, 69}}};

// n x d uniforms; coordinates past the 21st are plain random.
std::vector<Point> sobol(int n, int d, double seed) {
  std::vector<Point> out(n, Point(d));
  for (int j = 0; j < d; ++j) {
    Rng r = stream(seed, 0x50B01, j);
    if (j > 20) {
      for (int i = 0; i < n; ++i) out[i][j] = r.unif();
      continue;
    }
    std::uint32_t V[32];
    if (j == 0) {
      for (int b = 0; b < 32; ++b) V[b] = 1u << (31 - b);
    } else {
      const JK& q = kJK[j - 1];
      for (int b = 0; b < q.s; ++b) V[b] = (std::uint32_t)q.m[b] << (31 - b);
      for (int b = q.s; b < 32; ++b) {
        V[b] = V[b - q.s] ^ (V[b - q.s] >> q.s);
        for (int h = 1; h < q.s; ++h) if ((q.a >> (q.s - 1 - h)) & 1) V[b] ^= V[b - h];
      }
    }
    const std::uint32_t shift = (std::uint32_t)(r.next() >> 32);
    std::uint32_t x = 0;
    for (int i = 0; i < n; ++i) {
      out[i][j] = ((double)(x ^ shift) + 0.5) / 4294967296.0;
      std::uint32_t c = (std::uint32_t)i;
      int b = 0;
      while (c & 1u) { c >>= 1; ++b; }
      x ^= V[b & 31];
    }
  }
  return out;
}

// ---- TPE -------------------------------------------------------------------

inline double log_ndtr(double x) { return R::pnorm(x, 0.0, 1.0, 1, 1); }
// log(Phi(b) - Phi(a)), a < b
double log_mass(double a, double b) {
  if (a > 0.0) { const double t = a; a = -b; b = -t; }
  const double lb = log_ndtr(b), la = log_ndtr(a);
  return lb + std::log1p(-std::exp(std::min(la - lb, -1e-300)));
}

// A mixture over trials of products over coordinates, one more component for the prior.
struct Parzen {
  const Space& S;
  std::size_t m;                            // components
  std::vector<double> lw;                   // log weights
  std::vector<std::vector<double>> mu, sd, lz;   // [coordinate][component]
  std::vector<std::vector<double>> cat;     // [coordinate][component * k + value]: log p
  Parzen(const Space& S_, const std::vector<Point>& X) : S(S_), m(X.size() + 1) {
    const std::size_t n = X.size();
    std::vector<double> w(n, 1.0);
    // trials older than the last 25 count less, down to 1 / n
    if (n > 25) for (std::size_t i = 0; i < n - 25; ++i) {
      const double t = n - 25 > 1 ? (double)i / (double)(n - 26) : 0.0;
      w[i] = 1.0 / (double)n + t * (1.0 - 1.0 / (double)n);
    }
    w.push_back(1.0);
    const double sw = std::accumulate(w.begin(), w.end(), 0.0);
    for (double v : w) lw.push_back(std::log(v / sw));
    mu.resize(S.d); sd.resize(S.d); lz.resize(S.d); cat.resize(S.d);
    for (int j = 0; j < S.d; ++j) {
      if (S.k[j]) {
        const int k = S.k[j];
        cat[j].assign(m * k, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
          double s = 0.0;
          for (int c = 0; c < k; ++c) {
            cat[j][i * k + c] = n ? 1.0 / (double)m : 1.0;
            if (i < n && (int)X[i][j] == c) cat[j][i * k + c] += 1.0;
            s += cat[j][i * k + c];
          }
          for (int c = 0; c < k; ++c) cat[j][i * k + c] = std::log(cat[j][i * k + c] / s);
        }
        continue;
      }
      std::vector<std::size_t> o(n);
      std::iota(o.begin(), o.end(), (std::size_t)0);
      std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return X[a][j] < X[b][j]; });
      mu[j].resize(m); sd[j].resize(m); lz[j].resize(m);
      const double lo_sd = 1.0 / std::min(100.0, 1.0 + (double)m);
      for (std::size_t r = 0; r < n; ++r) {
        const double x = X[o[r]][j];
        const double a = r ? x - X[o[r - 1]][j] : x, b = r + 1 < n ? X[o[r + 1]][j] - x : 1.0 - x;
        double s = std::max(a, b);
        if (n >= 2 && r == 0) s = b;
        if (n >= 2 && r + 1 == n) s = a;
        mu[j][o[r]] = x;
        sd[j][o[r]] = std::min(1.0, std::max(lo_sd, s));
      }
      mu[j][n] = 0.5; sd[j][n] = 1.0;
      for (std::size_t i = 0; i < m; ++i)
        lz[j][i] = std::log(sd[j][i]) + log_mass(-mu[j][i] / sd[j][i], (1.0 - mu[j][i]) / sd[j][i]);
    }
  }
  Point sample(Rng& r) const {
    double v = r.unif();
    std::size_t i = 0;
    for (; i + 1 < m; ++i) { v -= std::exp(lw[i]); if (v < 0) break; }
    Point p(S.d);
    for (int j = 0; j < S.d; ++j) {
      if (S.k[j]) {
        double z = r.unif();
        int c = 0;
        for (; c + 1 < S.k[j]; ++c) { z -= std::exp(cat[j][i * S.k[j] + c]); if (z < 0) break; }
        p[j] = c;
      } else {
        const double a = R::pnorm(-mu[j][i] / sd[j][i], 0, 1, 1, 0),
                     b = R::pnorm((1.0 - mu[j][i]) / sd[j][i], 0, 1, 1, 0);
        p[j] = S.fit(j, mu[j][i] + sd[j][i] * R::qnorm(a + r.unif() * (b - a), 0, 1, 1, 0));
      }
    }
    return p;
  }
  double log_pdf(const Point& p) const {
    double top = -kInf;
    std::vector<double> l(lw);
    for (std::size_t i = 0; i < m; ++i) {
      for (int j = 0; j < S.d; ++j) {
        if (S.k[j]) l[i] += cat[j][i * S.k[j] + (int)p[j]];
        else {
          const double z = (p[j] - mu[j][i]) / sd[j][i];
          l[i] -= 0.5 * z * z + lz[j][i];
        }
      }
      top = std::max(top, l[i]);
    }
    double s = 0.0;
    for (double v : l) s += std::exp(v - top);
    return top + std::log(s);
  }
};

Point propose_tpe(const Space& S, const std::vector<Point>& X, const std::vector<double>& y, Rng& r) {
  const std::size_t n = X.size();
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), (std::size_t)0);
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return y[a] < y[b]; });
  const std::size_t nb = std::min<std::size_t>(25, (n + 9) / 10);
  std::vector<char> good(n, 0);
  for (std::size_t i = 0; i < nb; ++i) good[o[i]] = 1;
  std::vector<Point> B, A;
  for (std::size_t i = 0; i < n; ++i) (good[i] ? B : A).push_back(X[i]);
  const Parzen l(S, B), g(S, A);
  Point best, spare;
  double bv = -kInf;
  for (int c = 0; c < 24; ++c) {
    Point p = l.sample(r);
    if (seen(X, p)) { if (spare.empty()) spare = p; continue; }
    const double v = l.log_pdf(p) - g.log_pdf(p);
    if (best.empty() || v > bv) { bv = v; best = p; }
  }
  return best.empty() ? spare : best;
}

// ---- models with a mean and a variance ---------------------------------------

struct Model {
  virtual ~Model() {}
  virtual void predict(const Point& p, double& m, double& v) const = 0;
};

// Losses as the models see them: standardised, the poor half drawn in on a log scale. A
// setting that fails badly then says "poor here" without flattening the differences
// between the good ones.
std::vector<double> warp(const std::vector<double>& y) {
  std::vector<double> s(y);
  std::sort(s.begin(), s.end());
  const std::size_t n = s.size();
  const double med = n % 2 ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
  double w = med - s.front();
  if (!(w > 0.0)) w = s.back() - s.front();
  if (!(w > 0.0)) return std::vector<double>(n, 0.0);
  std::vector<double> z(n);
  double m = 0.0, v = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    z[i] = (y[i] - med) / w;
    if (z[i] > 0.0) z[i] = std::log1p(z[i]);
    m += z[i];
  }
  m /= (double)n;
  for (double q : z) v += (q - m) * (q - m);
  v = std::sqrt(v / (double)n);
  for (double& q : z) q = v > 0.0 ? (q - m) / v : 0.0;
  return z;
}

// ---- Gaussian process ----

struct GP : Model {
  const Space& S;
  const std::vector<Point>& X;
  std::vector<double> y;
  int n, d;
  std::vector<double> th;       // log length scales, log signal variance, log noise variance
  std::vector<double> L, al;    // Cholesky factor by rows, K^-1 y
  double prior_l;
  GP(const Space& S_, const std::vector<Point>& X_, const std::vector<double>& y_)
    : S(S_), X(X_), y(y_), n((int)X_.size()), d(S_.d), prior_l(std::log(0.4) + 0.5 * std::log((double)S_.d)) {}

  double dist2(int j, double a, double b) const { return S.k[j] ? (a != b ? 1.0 : 0.0) : (a - b) * (a - b); }

  static bool chol(std::vector<double>& A, int n) {
    for (int i = 0; i < n; ++i) {
      double* Ai = &A[(std::size_t)i * n];
      for (int j = 0; j <= i; ++j) {
        const double* Aj = &A[(std::size_t)j * n];
        double s = Ai[j];
        for (int q = 0; q < j; ++q) s -= Ai[q] * Aj[q];
        if (i == j) {
          if (!(s > 1e-14)) return false;
          Ai[i] = std::sqrt(s);
        } else Ai[j] = s / Aj[j];
      }
    }
    return true;
  }
  void fwd(std::vector<double>& b) const {
    for (int i = 0; i < n; ++i) {
      const double* Li = &L[(std::size_t)i * n];
      double s = b[i];
      for (int q = 0; q < i; ++q) s -= Li[q] * b[q];
      b[i] = s / Li[i];
    }
  }
  void bwd(std::vector<double>& b) const {
    for (int i = n - 1; i >= 0; --i) {
      b[i] /= L[(std::size_t)i * n + i];
      const double* Li = &L[(std::size_t)i * n];
      for (int q = 0; q < i; ++q) b[q] -= Li[q] * b[i];
    }
  }
  // negative log posterior at t; sets L and al; the gradient when g is given
  double nll(const std::vector<double>& t, double* g) {
    std::vector<double> il(d);
    for (int j = 0; j < d; ++j) il[j] = std::exp(-2.0 * t[j]);
    const double sf = std::exp(t[d]), sn = std::exp(t[d + 1]);
    std::vector<double> R((std::size_t)n * n);
    L.assign((std::size_t)n * n, 0.0);
    for (int a = 0; a < n; ++a) {
      for (int b = 0; b < a; ++b) {
        double r2 = 0.0;
        for (int j = 0; j < d; ++j) r2 += dist2(j, X[a][j], X[b][j]) * il[j];
        const double r = std::sqrt(5.0 * r2), e = std::exp(-r);
        L[(std::size_t)a * n + b] = sf * (1.0 + r + r * r / 3.0) * e;
        R[(std::size_t)a * n + b] = sf * (5.0 / 3.0) * (1.0 + r) * e;   // times dist2 * il: dK / dt_j
      }
      L[(std::size_t)a * n + a] = sf + sn + 1e-8;
    }
    if (!chol(L, n)) return 1e20;
    al = y;
    fwd(al);
    double f = 0.0;
    for (int i = 0; i < n; ++i) f += 0.5 * al[i] * al[i] + std::log(L[(std::size_t)i * n + i]);
    bwd(al);
    // priors: log-normal on each parameter
    auto pr = [&](int i, double m, double s) {
      const double z = (t[i] - m) / s;
      f += 0.5 * z * z;
      if (g) g[i] += z / s;
    };
    if (g) {
      std::fill(g, g + d + 2, 0.0);
      // K^-1 from the inverse of L
      std::vector<double> I((std::size_t)n * n, 0.0);
      for (int c = 0; c < n; ++c) {
        I[(std::size_t)c * n + c] = 1.0 / L[(std::size_t)c * n + c];
        for (int i = c + 1; i < n; ++i) {
          double s = 0.0;
          for (int q = c; q < i; ++q) s -= L[(std::size_t)i * n + q] * I[(std::size_t)c * n + q];
          I[(std::size_t)c * n + i] = s / L[(std::size_t)i * n + i];
        }
      }
      double gsn = 0.0, gsf = 0.0;
      for (int a = 0; a < n; ++a) {
        for (int b = 0; b <= a; ++b) {
          double ki = 0.0;
          const double *Ia = &I[(std::size_t)a * n], *Ib = &I[(std::size_t)b * n];
          for (int q = a; q < n; ++q) ki += Ia[q] * Ib[q];
          const double w = ki - al[a] * al[b];     // d nll / d K_ab, halved below
          if (a == b) { gsn += 0.5 * w * sn; gsf += 0.5 * w * sf; continue; }
          double r2 = 0.0;
          const double c = w * R[(std::size_t)a * n + b];
          for (int j = 0; j < d; ++j) {
            const double q = dist2(j, X[a][j], X[b][j]) * il[j];
            r2 += q;
            g[j] += c * q;
          }
          const double r = std::sqrt(5.0 * r2);
          gsf += w * sf * (1.0 + r + r * r / 3.0) * std::exp(-r);
        }
      }
      g[d] = gsf;
      g[d + 1] = gsn;
    }
    for (int j = 0; j < d; ++j) pr(j, prior_l, 1.0);
    pr(d, 0.0, 1.0);
    pr(d + 1, -4.0, 1.5);
    return f;
  }
  static double fn(int, double* t, void* ex) {
    GP* g = static_cast<GP*>(ex);
    return g->nll(std::vector<double>(t, t + g->d + 2), nullptr);
  }
  static void gr(int, double* t, double* out, void* ex) {
    GP* g = static_cast<GP*>(ex);
    if (g->nll(std::vector<double>(t, t + g->d + 2), out) >= 1e20) std::fill(out, out + g->d + 2, 0.0);
  }
  void fit(const std::vector<double>* start) {
    const int np = d + 2;
    std::vector<double> lo(np, -4.0), up(np, 4.0);
    lo[d] = -4.0; up[d] = 3.0; lo[d + 1] = -13.0; up[d + 1] = 1.0;
    std::vector<int> nbd(np, 2);
    double bf = kInf;
    std::vector<double> best;
    for (int s = 0; s < (start ? 1 : 3); ++s) {
      std::vector<double> t(np);
      for (int j = 0; j < d; ++j) t[j] = prior_l + (s == 1 ? -1.2 : s == 2 ? 0.8 : 0.0);
      t[d] = 0.0;
      t[d + 1] = s == 1 ? -6.0 : s == 2 ? -1.5 : -4.0;
      if (start) t = *start;
      double f = kInf;
      int fail = 0, fc = 0, gc = 0;
      char msg[60];
      lbfgsb(np, 5, t.data(), lo.data(), up.data(), nbd.data(), &f, fn, gr, &fail, this, 1e9, 1e-4,
             &fc, &gc, start ? 15 : 60, msg, 0, 10);
      if (f < bf) { bf = f; best = t; }
    }
    if (best.empty()) best = std::vector<double>(np, 0.0);
    th = best;
    if (nll(th, nullptr) >= 1e20) {        // cannot happen with the bounds above; be safe
      th[d + 1] = 0.0;
      nll(th, nullptr);
    }
  }
  void predict(const Point& p, double& m, double& v) const override {
    std::vector<double> kx(n);
    const double sf = std::exp(th[d]);
    m = 0.0;
    std::vector<double> il(d);
    for (int j = 0; j < d; ++j) il[j] = std::exp(-2.0 * th[j]);
    for (int a = 0; a < n; ++a) {
      double r2 = 0.0;
      for (int j = 0; j < d; ++j) r2 += dist2(j, X[a][j], p[j]) * il[j];
      const double r = std::sqrt(5.0 * r2);
      kx[a] = sf * (1.0 + r + r * r / 3.0) * std::exp(-r);
      m += kx[a] * al[a];
    }
    fwd(kx);
    v = sf;
    for (double q : kx) v -= q * q;
    v = std::max(v, 1e-12);
  }
};

// ---- random forest ----

struct Forest : Model {
  struct Node { int j; double cut; std::uint64_t set; int l, r; double m, v; };
  const Space& S;
  std::vector<std::vector<Node>> tree;
  Forest(const Space& S_, const std::vector<Point>& X, const std::vector<double>& y, Rng& r, int nt)
    : S(S_), tree(nt) {
    const int n = (int)X.size();
    for (int t = 0; t < nt; ++t) {
      std::vector<int> id(n);
      for (int& i : id) i = r.below(n);
      grow(tree[t], id, 0, n, X, y, r);
    }
  }
  bool left(const Node& q, const Point& p) const {
    return S.k[q.j] ? (q.set >> std::min(63, (int)p[q.j])) & 1u : p[q.j] <= q.cut;
  }
  int grow(std::vector<Node>& T, std::vector<int>& id, int lo, int hi, const std::vector<Point>& X,
           const std::vector<double>& y, Rng& r) {
    const int at = (int)T.size(), m = hi - lo;
    double s = 0.0, ss = 0.0;
    for (int i = lo; i < hi; ++i) { s += y[id[i]]; ss += y[id[i]] * y[id[i]]; }
    T.push_back(Node{-1, 0.0, 0, -1, -1, s / m, std::max(0.0, ss / m - s / m * s / m)});
    if (m < 3 || T[at].v < 1e-14) return at;
    double bg = 1e-12;
    Node b = T[at];
    std::vector<std::pair<double, double>> v(m);
    for (int j = 0; j < S.d; ++j) {
      // five coordinates in six are looked at, so that trees differ
      if (S.d > 1 && r.unif() > 5.0 / 6.0) continue;
      std::vector<double> key;
      if (S.k[j]) {      // the choices in the order of their mean loss
        std::vector<double> cs(S.k[j], 0.0), cn(S.k[j], 0.0);
        for (int i = lo; i < hi; ++i) { cs[(int)X[id[i]][j]] += y[id[i]]; cn[(int)X[id[i]][j]] += 1.0; }
        key.resize(S.k[j]);
        for (int c = 0; c < S.k[j]; ++c) key[c] = cn[c] > 0 ? cs[c] / cn[c] : (r.unif() < 0.5 ? -kInf : kInf);
      }
      for (int i = 0; i < m; ++i) {
        const double x = X[id[lo + i]][j];
        v[i] = std::make_pair(S.k[j] ? key[(int)x] : x, y[id[lo + i]]);
      }
      std::sort(v.begin(), v.end());
      double a = 0.0;
      for (int i = 0; i + 1 < m; ++i) {
        a += v[i].second;
        if (!(v[i].first < v[i + 1].first)) continue;
        const double nl = i + 1, nr = m - i - 1;
        const double g = a * a / nl + (s - a) * (s - a) / nr - s * s / m;
        if (g > bg) {
          bg = g;
          b.j = j;
          if (S.k[j]) {
            b.set = 0;
            for (int c = 0; c < S.k[j]; ++c) if (key[c] <= v[i].first) b.set |= (std::uint64_t)1 << std::min(63, c);
          } else b.cut = v[i].first + r.unif() * (v[i + 1].first - v[i].first);
        }
      }
    }
    if (b.j < 0) return at;
    const int mid = (int)(std::stable_partition(id.begin() + lo, id.begin() + hi,
                          [&](int i) { return left(b, X[i]); }) - id.begin());
    if (mid == lo || mid == hi) return at;
    T[at] = b;
    const int l = grow(T, id, lo, mid, X, y, r);
    const int q = grow(T, id, mid, hi, X, y, r);
    T[at].l = l;
    T[at].r = q;
    return at;
  }
  void predict(const Point& p, double& m, double& v) const override {
    double s = 0.0, ss = 0.0, w = 0.0;
    for (const std::vector<Node>& T : tree) {
      const Node* q = &T[0];
      while (q->j >= 0) q = &T[left(*q, p) ? q->l : q->r];
      s += q->m; ss += q->m * q->m; w += q->v;
    }
    const double nt = (double)tree.size();
    m = s / nt;
    v = std::max(1e-10, ss / nt - m * m + w / nt);
  }
};

// ---- expected improvement ----

// log of E max(best - N(m, v), 0), stable far into the tail
double log_ei(double m, double v, double best) {
  const double s = std::sqrt(v), z = (best - m) / s;
  if (z > -5.0) return std::log(s) + std::log(std::max(1e-300, z * R::pnorm(z, 0, 1, 1, 0) + R::dnorm(z, 0, 1, 0)));
  // phi(z) (1 + z Phi(z) / phi(z)) ~ phi(z) / z^2 (1 - 3 / z^2)
  return std::log(s) - 0.5 * z * z - 0.918938533204672742 - 2.0 * std::log(-z) + std::log1p(-3.0 / (z * z));
}

// The point of largest expected improvement: random points and points near the best
// trials, then steps of shrinking length from the best few.
Point maximise(const Space& S, const std::vector<Point>& X, const std::vector<double>& y, const Model& M,
               Rng& r, int nrand) {
  const int n = (int)X.size();
  double best = kInf;
  std::vector<std::pair<double, int>> pm(n);
  for (int i = 0; i < n; ++i) {
    double m, v;
    M.predict(X[i], m, v);
    pm[i] = std::make_pair(m, i);
    best = std::min(best, m);
  }
  std::sort(pm.begin(), pm.end());
  auto score = [&](const Point& p) {
    double m, v;
    M.predict(p, m, v);
    return log_ei(m, v, best);
  };
  auto step = [&](const Point& p, double h) {
    Point q(p);
    bool any = false;
    const double pj = std::max(1.0 / S.d, 0.3);
    while (!any) for (int j = 0; j < S.d; ++j) {
      if (r.unif() > pj) continue;
      any = true;
      if (S.k[j]) q[j] = r.below(S.k[j]);
      else {
        q[j] = S.fit(j, p[j] + h * r.norm());
        if (!S.snap[j].empty() && q[j] == p[j]) {   // the next possible value, up or down
          const std::vector<double>& s = S.snap[j];
          long at = (std::lower_bound(s.begin(), s.end(), p[j] - 1e-12) - s.begin()) + (r.unif() < 0.5 ? -1 : 1);
          q[j] = s[(std::size_t)std::min((long)s.size() - 1, std::max(0L, at))];
        }
      }
    }
    return q;
  };
  std::vector<std::pair<double, Point>> c;
  for (int i = 0; i < nrand; ++i) { Point p = S.random(r); const double v = score(p); c.emplace_back(v, std::move(p)); }
  for (int i = 0; i < std::min(n, 8); ++i)
    for (int s = 0; s < 24; ++s) {
      Point p = step(X[pm[i].second], s % 3 == 0 ? 0.2 : s % 3 == 1 ? 0.06 : 0.015);
      const double v = score(p);
      c.emplace_back(v, std::move(p));
    }
  std::stable_sort(c.begin(), c.end(), [](const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first > b.first; });
  const std::size_t ns = std::min<std::size_t>(6, c.size());
  std::vector<std::pair<double, Point>> fin;
  for (std::size_t s = 0; s < ns; ++s) {
    double h = 0.1;
    std::pair<double, Point> q = c[s];
    for (int it = 0; it < 60; ++it) {
      Point p = step(q.second, h);
      const double v = score(p);
      if (v > q.first) { q.first = v; q.second = std::move(p); }
      else h = std::max(0.002, h * 0.92);
    }
    fin.push_back(std::move(q));
  }
  fin.insert(fin.end(), c.begin(), c.end());
  std::stable_sort(fin.begin(), fin.end(), [](const std::pair<double, Point>& a, const std::pair<double, Point>& b) {
    return a.first > b.first; });
  for (const auto& q : fin) if (!seen(X, q.second)) return q.second;
  return fin[0].second;
}

std::vector<Point> as_points(const Rcpp::NumericMatrix& U) {
  std::vector<Point> X(U.nrow(), Point(U.ncol()));
  for (int j = 0; j < U.ncol(); ++j) for (int i = 0; i < U.nrow(); ++i) X[i][j] = U(i, j);
  return X;
}
Rcpp::NumericMatrix as_matrix(const std::vector<Point>& X, int d) {
  Rcpp::NumericMatrix U((int)X.size(), d);
  for (int i = 0; i < (int)X.size(); ++i) for (int j = 0; j < d; ++j) U(i, j) = X[i][j];
  return U;
}

}  // namespace

// Uniform numbers in (0, 1), a function of the seed and the stream number alone.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector tune_unif_cpp(int n, double seed, int which) {
  Rng r = stream(seed, 0xF01D, (std::uint64_t)which);
  Rcpp::NumericVector u(n);
  for (double& v : u) v = r.unif();
  return u;
}

// n points: random (sobol = false) or evenly spread, repeats of `known` and of each other
// left out as long as new ones are found.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix tune_design_cpp(int n, const Rcpp::IntegerVector& kind, const Rcpp::List& snap,
                                    bool spread, double seed, const Rcpp::NumericMatrix& known) {
  const Space S(kind, snap);
  std::vector<Point> have = as_points(known), out;
  const int tries = 20 * n + 200;
  std::vector<Point> u;
  if (spread) u = sobol(tries, S.d, seed);
  Rng r = stream(seed, 0xDE51);
  for (int i = 0; i < tries && (int)out.size() < n; ++i) {
    Point p(S.d);
    for (int j = 0; j < S.d; ++j) p[j] = S.from_unif(j, spread ? u[i][j] : r.unif());
    if (seen(have, p)) continue;
    have.push_back(p);
    out.push_back(p);
  }
  return as_matrix(out, S.d);
}

// q proposals after the trials U (one row each) with losses y, all finite.
// method: 0 TPE, 1 Gaussian process, 2 random forest. `iter` tells the calls of one search
// apart.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix tune_propose_cpp(const Rcpp::NumericMatrix& U, const Rcpp::NumericVector& y,
                                     const Rcpp::IntegerVector& kind, const Rcpp::List& snap, int method,
                                     int q, double seed, int iter) {
  const Space S(kind, snap);
  if (U.ncol() != S.d || U.nrow() != y.size() || y.size() < 1) Rcpp::stop("tune: bad trials");
  std::vector<Point> X = as_points(U), out;
  std::vector<double> z(y.begin(), y.end());
  for (double v : z) if (!std::isfinite(v)) Rcpp::stop("tune: losses must be finite");
  Rng r = stream(seed, 0x9209 + (std::uint64_t)method, (std::uint64_t)iter);
  if (method != 0) z = warp(z);
  std::vector<double> th;
  for (int i = 0; i < q; ++i) {
    Point p;
    if (method == 0) {
      p = propose_tpe(S, X, z, r);
      z.push_back(*std::max_element(z.begin(), z.end()));
    } else {
      double m, v;
      if (method == 1) {
        GP g(S, X, z);
        g.fit(th.empty() ? nullptr : &th);
        th = g.th;
        p = maximise(S, X, z, g, r, 600);
        g.predict(p, m, v);
      } else {
        Forest f(S, X, z, r, 60);
        // now and then a random point, so that no region is given up for good
        p = r.unif() < 0.08 ? S.random(r) : maximise(S, X, z, f, r, 600);
        f.predict(p, m, v);
      }
      z.push_back(m);
    }
    X.push_back(p);
    out.push_back(p);
  }
  return as_matrix(out, S.d);
}
