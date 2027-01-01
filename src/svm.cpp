// Support vector machines: the solver behind svm().
//
// The problem, its optimality conditions and every step taken here are
// specified and proved in dev/lean/core/RR/Svm (README-svm.md lists what is
// proved and what is only tested). The names in the comments are the Lean
// names.
//
//   minimise  a' Q a / 2 + p' a   subject to  0 <= a_t <= C_t,  y' a = 0
//
// Classification has one coordinate per row (y = the class, p = -1),
// regression two (y = +1 / -1, p = eps - z / eps + z), so a coordinate is
// t = h * n + r with r its row and Q_tu = y_t y_u K(r_t, r_u). The solver
// keeps V_t = viol t = -y_t G_t in the place of the gradient G, because a
// step on the pair (i, j) of length s then changes it by
//   V_t -= s * (K(r_i, r_t) - K(r_j, r_t))            (grad_step)
// whatever the signs are.
//
// Rows of the kernel matrix are computed when first needed and kept in a
// cache; a row is computed in chunks of columns that threads share. No sum
// is split between threads, so a fit does not depend on the number of
// threads.

#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>

#include "bt_pool.h"
#include "rr_simd.h"

namespace {

enum { K_LINEAR = 0, K_POLY = 1, K_RBF = 2, K_MATRIX = 3 };

struct KernelSpec {
  int type;
  double gamma, coef0;
  int degree;
};

inline double ipow(double b, int e) {
  double r = 1.0;
  for (int k = 0; k < e; ++k) r *= b;
  return r;
}

// Kernel values of one row x against the n rows of a column-major matrix.
struct KernelRows {
  const double* X;   // n x p, column-major (n x n kernel matrix for K_MATRIX)
  int n, p;
  KernelSpec ks;
  std::vector<double> sqn;   // squared norms of the rows (rbf)
  rr::BtPool* pool;          // null: one thread
  static constexpr int kChunk = 1024;
  static bool worth_threads(int n, int p) {
    return n > kChunk && static_cast<double>(n) * (p + 4) >= 100000.0;
  }

  KernelRows(const double* X_, int n_, int p_, KernelSpec ks_, rr::BtPool* pool_)
      : X(X_), n(n_), p(p_), ks(ks_), pool(pool_) {
    if (ks.type == K_RBF) {
      sqn.assign(n, 0.0);
      for (int k = 0; k < p; ++k) {
        const double* c = X + static_cast<std::size_t>(k) * n;
        for (int j = 0; j < n; ++j) sqn[j] += c[j] * c[j];
      }
    }
  }

  // out[j] for j in [lo, hi): kernel of x (length p, squared norm xs) and row j
  void chunk(const double* x, double xs, int lo, int hi, double* out) const {
    const int m = hi - lo;
    double* o = out + lo;
    const rr_simd::Kernels& sk = rr_simd::kernels();
    sk.lincomb(X + lo, static_cast<std::size_t>(n), p, x, m, o);
    switch (ks.type) {
      case K_LINEAR:
        break;
      case K_POLY: {
        const double g = ks.gamma, c0 = ks.coef0;
        const int d = ks.degree;
        for (int j = 0; j < m; ++j) o[j] = ipow(g * o[j] + c0, d);
        break;
      }
      default:
        sk.svm_rbf(o, sqn.data() + lo, xs, ks.gamma, m);
    }
  }

  // The whole row for a new point x.
  void row_of(const double* x, double* out, bool parallel) const {
    double xs = 0.0;
    if (ks.type == K_RBF)
      for (int k = 0; k < p; ++k) xs += x[k] * x[k];
    const int nch = (n + kChunk - 1) / kChunk;
    if (parallel && pool != nullptr && nch > 1) {
      pool->run(nch, [&](int c) {
        chunk(x, xs, c * kChunk, std::min(n, (c + 1) * kChunk), out);
      });
    } else {
      for (int c = 0; c < nch; ++c)
        chunk(x, xs, c * kChunk, std::min(n, (c + 1) * kChunk), out);
    }
  }

  // Row i of the kernel matrix of the training rows.
  void row(int i, double* out, std::vector<double>& xbuf) const {
    if (ks.type == K_MATRIX) {
      std::memcpy(out, X + static_cast<std::size_t>(i) * n, sizeof(double) * n);
      return;
    }
    for (int k = 0; k < p; ++k) xbuf[k] = X[static_cast<std::size_t>(k) * n + i];
    row_of(xbuf.data(), out, true);
    // the diagonal of the rbf kernel is exactly one
    if (ks.type == K_RBF) out[i] = 1.0;
  }

  double diag(int i) const {
    if (ks.type == K_MATRIX) return X[static_cast<std::size_t>(i) * n + i];
    if (ks.type == K_RBF) return 1.0;
    double d = 0.0;
    for (int k = 0; k < p; ++k) {
      const double v = X[static_cast<std::size_t>(k) * n + i];
      d += v * v;
    }
    if (ks.type == K_POLY) return ipow(ks.gamma * d + ks.coef0, ks.degree);
    return d;
  }
};

// Least-recently-used cache of kernel rows.
class RowCache {
 public:
  RowCache(int n, double bytes)
      : n_(n), slot_(n, -1), prev_(n, -1), next_(n, -1) {
    double rows = bytes / (8.0 * std::max(1, n));
    cap_ = rows >= n ? n : std::max(2, static_cast<int>(rows));
  }
  // Pointer to row i; `hit` says whether it holds the row already.
  double* get(int i, bool& hit) {
    if (slot_[i] >= 0) {
      hit = true;
      touch(i);
      return buf_[slot_[i]].get();
    }
    hit = false;
    int s;
    if (static_cast<int>(buf_.size()) < cap_) {
      s = static_cast<int>(buf_.size());
      buf_.emplace_back(new double[n_]);
    } else {
      const int old = tail_;
      unlink(old);
      s = slot_[old];
      slot_[old] = -1;
    }
    slot_[i] = s;
    push_front(i);
    return buf_[s].get();
  }

 private:
  void unlink(int i) {
    if (prev_[i] >= 0) next_[prev_[i]] = next_[i]; else head_ = next_[i];
    if (next_[i] >= 0) prev_[next_[i]] = prev_[i]; else tail_ = prev_[i];
    prev_[i] = next_[i] = -1;
  }
  void push_front(int i) {
    prev_[i] = -1;
    next_[i] = head_;
    if (head_ >= 0) prev_[head_] = i;
    head_ = i;
    if (tail_ < 0) tail_ = i;
  }
  void touch(int i) {
    if (head_ == i) return;
    unlink(i);
    push_front(i);
  }
  int n_, cap_ = 2, head_ = -1, tail_ = -1;
  std::vector<int> slot_, prev_, next_;
  std::vector<std::unique_ptr<double[]>> buf_;
};

struct SolveResult {
  std::vector<double> alpha, viol;
  double rho = 0.0, obj = 0.0, gap = 0.0;
  double iter = 0.0;
  bool converged = false;
};

// `tau` stands in for a curvature that is not positive (`score`).
const double kTau = 1e-12;

// The solver. `halves` is 1 (classification) or 2 (regression); y, p, C have
// halves * n entries.
//
// Shrinking (Joachims 1999; Chang and Lin 2011, section 5.1): every
// `shrink_every` steps, coordinates that sit at a limit and are far from
// violating the optimality conditions are set aside, and the passes run over
// the rest (the "active" coordinates, held contiguously). When the stopping
// rule holds on the active coordinates, viol is rebuilt for the others and
// the rule is checked on all of them; if it fails, all become active again.
// The solver therefore stops only when the rule of `stop_near` holds for
// every coordinate, with or without shrinking.
SolveResult solve(const KernelRows& kr, int halves, const std::vector<double>& y,
                  const std::vector<double>& p, const std::vector<double>& C,
                  double tol, double max_iter, double cache_bytes, bool shrinking,
                  bool interruptible) {
  const int n = kr.n;
  const int L = halves * n;
  SolveResult res;
  std::vector<double>& a = res.alpha;
  std::vector<double>& V = res.viol;
  a.assign(L, 0.0);
  V.resize(L);
  for (int t = 0; t < L; ++t) V[t] = -y[t] * p[t];   // viol at a = 0

  std::vector<double> kd(n);
  for (int r = 0; r < n; ++r) kd[r] = kr.diag(r);

  const double inf = std::numeric_limits<double>::infinity();
  // up / low (Lean: `up`, `low`) kept in step with a
  std::vector<unsigned char> isup(L), islow(L);
  // The active coordinates act[0 .. A), and for each its row, its viol and
  // the addends the vector passes use: upc is 0 on `up` and -inf elsewhere,
  // so that max(Vc + upc) is the largest viol on `up`; lowc (+inf) for the
  // smallest on `low`, lownc (-inf) for the largest score on `low`.
  int A = L;
  std::vector<int> act(L), rowc(L), pos(L);
  std::vector<double> Vc(L), upc(L), lowc(L), lownc(L), kdc(L), sc(L);
  auto set_flags = [&](int t) {
    const bool pos_y = y[t] > 0.0;
    const bool below = a[t] < C[t], above = a[t] > 0.0;
    isup[t] = pos_y ? below : above;
    islow[t] = pos_y ? above : below;
    const int q = pos[t];
    if (q >= 0) {
      upc[q] = isup[t] ? 0.0 : -inf;
      lowc[q] = islow[t] ? 0.0 : inf;
      lownc[q] = islow[t] ? 0.0 : -inf;
    }
  };
  auto fill_slot = [&](int q, int t) {
    act[q] = t;
    pos[t] = q;
    rowc[q] = t % n;
    Vc[q] = V[t];
    kdc[q] = kd[t % n];
    upc[q] = isup[t] ? 0.0 : -inf;
    lowc[q] = islow[t] ? 0.0 : inf;
    lownc[q] = islow[t] ? 0.0 : -inf;
  };
  for (int t = 0; t < L; ++t) { pos[t] = -1; set_flags(t); fill_slot(t, t); }

  const rr_simd::Kernels& sk = rr_simd::kernels();
  RowCache cache(n, cache_bytes);
  std::vector<double> xbuf(std::max(1, kr.p)), bufi, bufj;
  auto krow = [&](int r) -> const double* {
    bool hit;
    double* out = cache.get(r, hit);
    if (!hit) kr.row(r, out, xbuf);
    return out;
  };
  // A kernel row laid out like the active coordinates.
  const bool direct_ok = (halves == 1);
  auto compact = [&](const double* K, std::vector<double>& buf) -> const double* {
    if (direct_ok && A == L) return K;
    if (static_cast<int>(buf.size()) < L) buf.resize(L);
    double* o = buf.data();
    const int* rc = rowc.data();
    for (int q = 0; q < A; ++q) o[q] = K[rc[q]];
    return o;
  };
  auto extremes = [&](double& m, double& M) {
    m = -inf;
    M = inf;
    for (int q = 0; q < A; ++q) {
      const double u = Vc[q] + upc[q], l = Vc[q] + lowc[q];
      if (u > m) m = u;
      if (l < M) M = l;
    }
  };
  auto write_back = [&]() { for (int q = 0; q < A; ++q) V[act[q]] = Vc[q]; };
  // viol of the coordinates set aside, from its definition, then all active
  auto activate_all = [&]() {
    write_back();
    if (A < L) {
      std::vector<int> idle;
      for (int t = 0; t < L; ++t)
        if (pos[t] < 0) { idle.push_back(t); V[t] = -y[t] * p[t]; }
      for (int u = 0; u < L; ++u) {
        if (!(a[u] > 0.0)) continue;
        const double c = a[u] * y[u];
        const double* K = krow(u % n);
        for (int t : idle) V[t] -= c * K[t % n];
      }
    }
    A = L;
    for (int t = 0; t < L; ++t) fill_slot(t, t);
  };

  if (max_iter <= 0.0) max_iter = std::max(1e7, 100.0 * L);
  const double shrink_every = std::min(L, 1000);
  double it = 0.0, next_shrink = shrink_every;
  double m, M;
  extremes(m, M);
  for (;;) {
    // the stopping rule (`stop_near`, `sel_stop`, `no_up_stop`), on every
    // coordinate
    if (m == -inf || M == inf || m - M <= tol) {
      if (A < L) {
        activate_all();
        extremes(m, M);
        next_shrink = it + shrink_every;
      }
      if (m == -inf || M == inf || m - M <= tol) { res.converged = true; break; }
    }
    if (it >= max_iter) break;

    // IsSelI: the first coordinate of `up` with the largest viol
    int qi = 0;
    while (!(upc[qi] == 0.0 && Vc[qi] == m)) ++qi;
    const int i = act[qi], ri = rowc[qi];
    const double kii = kd[ri];
    const double* Ki = compact(krow(ri), bufi);

    // IsSelJ: among `low` with viol below viol i, the first coordinate with
    // the largest score
    const double best =
        sk.svm_score(Vc.data(), kdc.data(), Ki, lownc.data(), m, kii, kTau, A, sc.data());
    if (!(best > 0.0)) {   // cannot happen while m > M; leave the loop safely
      if (A < L) { activate_all(); extremes(m, M); continue; }
      res.converged = true;
      break;
    }
    int qj = 0;
    while (sc[qj] != best) ++qj;
    const int j = act[qj], rj = rowc[qj];
    const double* Kj = compact(krow(rj), bufj);
    // the cache holds at least two rows, so row i is still there
    if (direct_ok && A == L) Ki = krow(ri);

    // stepLen: the unconstrained step, cut at the limits
    const double b = Vc[qi] - Vc[qj];
    const double e = kii + kd[rj] - 2.0 * Ki[qj];
    const double ru = y[i] > 0.0 ? C[i] - a[i] : a[i];
    const double rl = y[j] > 0.0 ? a[j] : C[j] - a[j];
    double s = std::min(ru, rl);
    if (e > 0.0) s = std::min(b / e, s);

    // smo: a + s * dir; a coordinate that reaches a limit is set to it
    if (s == ru) a[i] = y[i] > 0.0 ? C[i] : 0.0; else a[i] += s * y[i];
    if (s == rl) a[j] = y[j] > 0.0 ? 0.0 : C[j]; else a[j] -= s * y[j];
    set_flags(i);
    set_flags(j);

    // grad_step, in terms of viol, and the two extremes for the next step
    m = -inf;
    M = inf;
    sk.svm_update(Vc.data(), Ki, Kj, s, upc.data(), lowc.data(), A, &m, &M);
    it += 1.0;
    if (interruptible && std::fmod(it, 2048.0) == 0.0) Rcpp::checkUserInterrupt();

    if (shrinking && it >= next_shrink && m - M > tol) {
      next_shrink = it + shrink_every;
      // set aside: at a limit, and on the safe side of both extremes
      write_back();
      int keep = 0;
      for (int q = 0; q < A; ++q) {
        const int t = act[q];
        const bool u = isup[t], l = islow[t];
        const bool idle = (!u && l && Vc[q] > m) || (u && !l && Vc[q] < M) || (!u && !l);
        if (idle) { pos[t] = -1; continue; }
        if (keep != q) fill_slot(keep, t);
        ++keep;
      }
      A = keep;
    }
  }
  res.iter = it;
  if (A < L) activate_all(); else write_back();
  extremes(m, M);
  res.gap = (m == -inf || M == inf) ? 0.0 : m - M;

  // the intercept (`rho_free_mean`, `rho_between`)
  double sum = 0.0;
  int nfree = 0;
  for (int t = 0; t < L; ++t)
    if (a[t] > 0.0 && a[t] < C[t]) { sum += V[t]; ++nfree; }
  if (nfree > 0) res.rho = sum / nfree;
  else if (m > -inf && M < inf) res.rho = (m + M) / 2.0;
  else if (m > -inf) res.rho = m;
  else if (M < inf) res.rho = M;
  else res.rho = 0.0;

  // dual = sum a_t (G_t + p_t) / 2 with G_t = -y_t V_t
  double obj = 0.0;
  for (int t = 0; t < L; ++t) obj += a[t] * (-y[t] * V[t] + p[t]);
  res.obj = obj / 2.0;
  return res;
}

KernelSpec spec_from(int type, double gamma, double coef0, int degree) {
  KernelSpec ks;
  ks.type = type;
  ks.gamma = gamma;
  ks.coef0 = coef0;
  ks.degree = degree;
  return ks;
}

}  // namespace

// The solver on a problem given by its matrix: for the tests against the
// Lean specification. Q must be y_i y_j K_ij for a symmetric K.
// [[Rcpp::export]]
Rcpp::List svm_qp_cpp(const Rcpp::NumericMatrix& Q, const Rcpp::NumericVector& p,
                      const Rcpp::NumericVector& y, const Rcpp::NumericVector& C,
                      double tol, double max_iter, bool shrinking) {
  const int n = Q.nrow();
  std::vector<double> K(static_cast<std::size_t>(n) * n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      K[static_cast<std::size_t>(j) * n + i] = y[i] * y[j] * Q(i, j);
  KernelRows kr(K.data(), n, n, spec_from(K_MATRIX, 0, 0, 0), nullptr);
  std::vector<double> yv(y.begin(), y.end()), pv(p.begin(), p.end()), Cv(C.begin(), C.end());
  SolveResult r = solve(kr, 1, yv, pv, Cv, tol, max_iter, 1e9, shrinking, true);
  Rcpp::NumericVector G(n);
  for (int t = 0; t < n; ++t) G[t] = -yv[t] * r.viol[t];
  return Rcpp::List::create(
      Rcpp::Named("alpha") = Rcpp::wrap(r.alpha), Rcpp::Named("rho") = r.rho,
      Rcpp::Named("grad") = G, Rcpp::Named("iter") = r.iter,
      Rcpp::Named("obj") = r.obj, Rcpp::Named("gap") = r.gap,
      Rcpp::Named("converged") = r.converged);
}

// Classification: one machine per pair of classes. `cls` holds 0-based class
// codes, `Crow` the cost of every row. Returns, per pair in the order
// (0,1), (0,2), ..., (1,2), ...: the rows with a nonzero coefficient
// (1-based), their coefficients a_i y_i, the intercept and the solver's
// report.
// [[Rcpp::export]]
Rcpp::List svm_fit_class_cpp(const Rcpp::NumericMatrix& X, const Rcpp::IntegerVector& cls,
                             int nclass, const Rcpp::NumericVector& Crow, int ktype,
                             double gamma, double coef0, int degree, double tol,
                             double max_iter, double cache_mb, bool shrinking, int nthreads) {
  const int n = X.nrow(), p = X.ncol();
  const KernelSpec ks = spec_from(ktype, gamma, coef0, degree);
  std::vector<std::vector<int>> members(nclass);
  for (int i = 0; i < n; ++i) members[cls[i]].push_back(i);
  std::vector<std::pair<int, int>> pairs;
  for (int c = 0; c < nclass; ++c)
    for (int d = c + 1; d < nclass; ++d) pairs.emplace_back(c, d);
  const int np = static_cast<int>(pairs.size());

  struct PairFit {
    std::vector<int> rows;
    std::vector<double> coef, dec;
    double rho = 0, iter = 0, obj = 0, gap = 0;
    bool converged = false;
    int nbound = 0;
  };
  std::vector<PairFit> fits(np);
  nthreads = std::max(1, nthreads);
  const bool over_pairs = np > 1 && nthreads > 1;
  const double cache_bytes =
      cache_mb * 1048576.0 / (over_pairs ? std::min(np, nthreads) : 1);

  auto fit_pair = [&](int q, rr::BtPool* inner, bool interruptible) {
    const int c = pairs[q].first, d = pairs[q].second;
    std::vector<int> idx;
    idx.reserve(members[c].size() + members[d].size());
    // rows in their original order
    {
      std::size_t ic = 0, id = 0;
      const std::vector<int>&mc = members[c], &md = members[d];
      while (ic < mc.size() || id < md.size()) {
        if (id >= md.size() || (ic < mc.size() && mc[ic] < md[id])) idx.push_back(mc[ic++]);
        else idx.push_back(md[id++]);
      }
    }
    const int m = static_cast<int>(idx.size());
    const bool whole = (m == n);
    std::vector<double> Xs;
    const double* Xp = X.begin();
    if (!whole) {
      Xs.resize(static_cast<std::size_t>(m) * p);
      for (int k = 0; k < p; ++k) {
        const double* col = X.begin() + static_cast<std::size_t>(k) * n;
        double* o = Xs.data() + static_cast<std::size_t>(k) * m;
        for (int r = 0; r < m; ++r) o[r] = col[idx[r]];
      }
      Xp = Xs.data();
    }
    std::vector<double> y(m), pv(m, -1.0), C(m);
    for (int r = 0; r < m; ++r) {
      y[r] = cls[idx[r]] == c ? 1.0 : -1.0;
      C[r] = Crow[idx[r]];
    }
    KernelRows kr(Xp, m, p, ks, inner);
    SolveResult r = solve(kr, 1, y, pv, C, tol, max_iter, cache_bytes, shrinking, interruptible);
    PairFit& f = fits[q];
    for (int t = 0; t < m; ++t) {
      if (r.alpha[t] > 0.0) {
        f.rows.push_back(idx[t] + 1);
        f.coef.push_back(r.alpha[t] * y[t]);
        if (r.alpha[t] >= C[t]) ++f.nbound;
      }
    }
    f.rho = r.rho; f.iter = r.iter; f.obj = r.obj; f.gap = r.gap;
    f.converged = r.converged;
    // two classes: the decision values of the training rows come with the
    // solution, K coefs = y - viol (`grad_svc`)
    if (whole) {
      f.dec.resize(m);
      for (int t = 0; t < m; ++t) f.dec[t] = y[t] - r.viol[t] + r.rho;
    }
  };

  if (over_pairs) {
    rr::BtPool pool(std::min(np, nthreads));
    pool.run(np, [&](int q) { fit_pair(q, nullptr, false); });
  } else {
    // one machine: threads share the computation of a kernel row, when a
    // row is long enough to be worth it
    std::unique_ptr<rr::BtPool> pool;
    if (nthreads > 1 && KernelRows::worth_threads(n, p)) pool.reset(new rr::BtPool(nthreads));
    for (int q = 0; q < np; ++q) fit_pair(q, pool.get(), true);
  }

  Rcpp::List out(np);
  for (int q = 0; q < np; ++q) {
    const PairFit& f = fits[q];
    out[q] = Rcpp::List::create(
        Rcpp::Named("classes") = Rcpp::IntegerVector::create(pairs[q].first + 1,
                                                             pairs[q].second + 1),
        Rcpp::Named("rows") = Rcpp::wrap(f.rows), Rcpp::Named("coef") = Rcpp::wrap(f.coef),
        Rcpp::Named("rho") = f.rho, Rcpp::Named("iter") = f.iter,
        Rcpp::Named("obj") = f.obj, Rcpp::Named("gap") = f.gap,
        Rcpp::Named("nbound") = f.nbound, Rcpp::Named("converged") = f.converged,
        Rcpp::Named("dec") = Rcpp::wrap(f.dec));
  }
  return out;
}

// Regression. Returns the coefficients beta_i = a_i - a*_i of all rows, the
// two halves, the intercept and the solver's report.
// [[Rcpp::export]]
Rcpp::List svm_fit_reg_cpp(const Rcpp::NumericMatrix& X, const Rcpp::NumericVector& z,
                           const Rcpp::NumericVector& Crow, double epsilon, int ktype,
                           double gamma, double coef0, int degree, double tol,
                           double max_iter, double cache_mb, bool shrinking, int nthreads) {
  const int n = X.nrow(), p = X.ncol();
  const KernelSpec ks = spec_from(ktype, gamma, coef0, degree);
  std::unique_ptr<rr::BtPool> pool;
  if (nthreads > 1 && KernelRows::worth_threads(n, p)) pool.reset(new rr::BtPool(nthreads));
  KernelRows kr(X.begin(), n, p, ks, pool.get());
  std::vector<double> y(2 * n), pv(2 * n), C(2 * n);
  for (int r = 0; r < n; ++r) {
    y[r] = 1.0; y[n + r] = -1.0;
    pv[r] = epsilon - z[r]; pv[n + r] = epsilon + z[r];
    C[r] = C[n + r] = Crow[r];
  }
  SolveResult r = solve(kr, 2, y, pv, C, tol, max_iter, cache_mb * 1048576.0, shrinking, true);
  // fitted values (scaled): K beta + rho = z - eps - viol + rho (`kkt_iff_tube`)
  Rcpp::NumericVector beta(n), up(n), lo(n), dec(n);
  for (int t = 0; t < n; ++t) {
    dec[t] = z[t] - epsilon - r.viol[t] + r.rho;
    up[t] = r.alpha[t];
    lo[t] = r.alpha[n + t];
    beta[t] = r.alpha[t] - r.alpha[n + t];
  }
  return Rcpp::List::create(
      Rcpp::Named("beta") = beta, Rcpp::Named("alpha_up") = up, Rcpp::Named("alpha_low") = lo,
      Rcpp::Named("rho") = r.rho, Rcpp::Named("iter") = r.iter, Rcpp::Named("obj") = r.obj,
      Rcpp::Named("gap") = r.gap, Rcpp::Named("converged") = r.converged,
      Rcpp::Named("dec") = dec);
}

// Decision values of new rows: Xnew %*% kernel against the support vectors
// `SV`, times the coefficient matrix `coef` (one column per machine), plus
// the intercepts.
// [[Rcpp::export]]
Rcpp::NumericMatrix svm_decision_cpp(const Rcpp::NumericMatrix& Xnew,
                                     const Rcpp::NumericMatrix& SV,
                                     const Rcpp::NumericMatrix& coef,
                                     const Rcpp::NumericVector& rho, int ktype, double gamma,
                                     double coef0, int degree, int nthreads) {
  const int m = Xnew.nrow(), p = Xnew.ncol(), ns = SV.nrow(), nq = coef.ncol();
  Rcpp::NumericMatrix out(m, nq);
  if (m == 0) return out;
  const KernelSpec ks = spec_from(ktype, gamma, coef0, degree);
  KernelRows kr(SV.begin(), ns, p, ks, nullptr);
  // rows of the new data, so that a task reads its row in one piece
  std::vector<double> Xr(static_cast<std::size_t>(m) * p);
  for (int k = 0; k < p; ++k)
    for (int r = 0; r < m; ++r)
      Xr[static_cast<std::size_t>(r) * p + k] = Xnew(r, k);
  const double* cf = coef.begin();
  double* o = out.begin();
  const int block = 16;
  const int nb = (m + block - 1) / block;
  auto task = [&](int bi) {
    std::vector<double> kv(std::max(1, ns));
    for (int r = bi * block; r < std::min(m, (bi + 1) * block); ++r) {
      kr.row_of(Xr.data() + static_cast<std::size_t>(r) * p, kv.data(), false);
      for (int q = 0; q < nq; ++q) {
        const double* c = cf + static_cast<std::size_t>(q) * ns;
        double s = 0.0;
        for (int j = 0; j < ns; ++j) s += c[j] * kv[j];
        o[static_cast<std::size_t>(q) * m + r] = s + rho[q];
      }
    }
  };
  if (nthreads > 1 && nb > 1) {
    rr::BtPool pool(std::min(nthreads, nb));
    pool.run(nb, task);
  } else {
    for (int bi = 0; bi < nb; ++bi) task(bi);
  }
  return out;
}
