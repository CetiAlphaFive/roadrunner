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
  static constexpr int kGroup = 8;    // rows() computes this many rows together
  static constexpr int kTile = 256;   // over this many columns at a time
  static constexpr int kPack = 128;   // pack() pays from this many points on
  std::vector<double> packed;         // X in panels of eight rows, or empty
  static constexpr double kShared = 1e5;     // work() that pays for sharing it
  static constexpr double kPerThread = 2e5;  // of a batch, for each thread
  static double work(int n, int p, int k) { return static_cast<double>(k) * n * (p + 4); }
  // rows() of k rows: groups of rows by chunks of columns
  static int tasks(int n, int k) {
    return ((n + kChunk - 1) / kChunk) * ((k + kGroup - 1) / kGroup);
  }
  // Whether k rows computed together are enough work to share between threads.
  static bool worth_threads(int n, int p, int k) {
    return tasks(n, k) > 1 && work(n, p, k) >= kShared;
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

  // Copies X into panels of eight rows (the last one filled up with zeros),
  // for tile(): a faster pass, the same values.
  void pack() {
    packed.assign((static_cast<std::size_t>(n) + 7) / 8 * 8 * p, 0.0);
    for (int i = 0; i < n; i += 8) {
      double* P = packed.data() + static_cast<std::size_t>(i) * p;
      const int w = std::min(8, n - i);
      for (int k = 0; k < p; ++k) {
        const double* c = X + static_cast<std::size_t>(k) * n + i;
        for (int j = 0; j < w; ++j) P[8 * static_cast<std::size_t>(k) + j] = c[j];
      }
    }
  }

  // out[j] for j in [lo, hi): kernel of x (length p, squared norm xs) and row j
  void chunk(const double* x, double xs, int lo, int hi, double* out) const {
    const int m = hi - lo;
    double* o = out + lo;
    rr_simd::kernels().lincomb(X + lo, static_cast<std::size_t>(n), p, x, m, o);
    from_dots(xs, lo, m, o);
  }

  // o[j], the dot product with row lo + j, to the kernel value, j < m
  void from_dots(double xs, int lo, int m, double* o) const {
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
        rr_simd::kernels().svm_rbf(o, sqn.data() + lo, xs, ks.gamma, m);
    }
  }

  // o[u][j] for u < k and j < m: kernel of the point x + u p (squared norm
  // xs[u]) and row lo + j, the values chunk() gives, bit for bit. The points
  // share the passes over X. After pack(), lo is a multiple of eight and o[u]
  // has room for m rounded up to one.
  void tile(const double* x, const double* xs, int k, int lo, int m,
            double* const* o) const {
    const rr_simd::Kernels& sk = rr_simd::kernels();
    if (packed.empty())
      sk.svm_lincombs(X + lo, static_cast<std::size_t>(n), p, x, k, m, o);
    else
      sk.svm_cross(packed.data() + static_cast<std::size_t>(lo) * p, p, x, k,
                   (m + 7) / 8 * 8, o);
    for (int u = 0; u < k; ++u) from_dots(xs[u], lo, m, o[u]);
  }

  // The whole row for a new point x.
  void row_of(const double* x, double* out) const {
    double xs = 0.0;
    if (ks.type == K_RBF)
      for (int k = 0; k < p; ++k) xs += x[k] * x[k];
    const int nch = (n + kChunk - 1) / kChunk;
    if (pool != nullptr && worth_threads(n, p, 1)) {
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
    row_of(xbuf.data(), out);
    // the diagonal of the rbf kernel is exactly one
    if (ks.type == K_RBF) out[i] = 1.0;
  }

  // Rows ids[0 .. k) of the kernel matrix of the training rows, out[u] for
  // ids[u]: the values row() gives, bit for bit. A task is a group of rows
  // over one chunk of columns; the rows of a group share the passes over X.
  // After pack(), out[u] has room for n rounded up to a multiple of eight.
  void rows(const int* ids, int k, double* const* out, std::vector<double>& xbuf) const {
    if (ks.type == K_MATRIX) {
      for (int u = 0; u < k; ++u) row(ids[u], out[u], xbuf);
      return;
    }
    const std::size_t need = static_cast<std::size_t>(k) * (p + 1);
    if (xbuf.size() < need) xbuf.resize(need);
    double* x = xbuf.data();                          // k points, by rows
    double* xs = x + static_cast<std::size_t>(k) * p;   // their squared norms
    for (int u = 0; u < k; ++u) {
      double* xu = x + static_cast<std::size_t>(u) * p;
      xs[u] = 0.0;
      for (int c = 0; c < p; ++c) {
        xu[c] = X[static_cast<std::size_t>(c) * n + ids[u]];
        xs[u] += xu[c] * xu[c];
      }
    }
    static_assert(kChunk % kTile == 0 && kTile % 8 == 0, "tiles start at a panel");
    const int nch = (n + kChunk - 1) / kChunk, ng = (k + kGroup - 1) / kGroup;
    auto task = [&](int t) {
      const int c = t / ng, g = (t % ng) * kGroup, kg = std::min<int>(kGroup, k - g);
      const int end = std::min(n, (c + 1) * kChunk);
      for (int lo = c * kChunk; lo < end; lo += kTile) {
        double* o[kGroup];
        for (int u = 0; u < kg; ++u) o[u] = out[g + u] + lo;
        tile(x + static_cast<std::size_t>(g) * p, xs + g, kg, lo,
             std::min<int>(kTile, end - lo), o);
      }
    };
    if (pool != nullptr && worth_threads(n, p, k)) {
      pool->run(nch * ng, task);
    } else {
      for (int t = 0; t < nch * ng; ++t) task(t);
    }
    // the diagonal of the rbf kernel is exactly one
    if (ks.type == K_RBF)
      for (int u = 0; u < k; ++u) out[u][ids[u]] = 1.0;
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

// Least-recently-used cache of kernel rows, each with room for n rounded up to
// a multiple of eight (KernelRows::rows()).
class RowCache {
 public:
  RowCache(int n, double bytes)
      : n_(n), slot_(n, -1), prev_(n, -1), next_(n, -1) {
    double rows = bytes / (8.0 * std::max(1, n));
    cap_ = rows >= n ? n : std::max(2, static_cast<int>(rows));
  }
  int capacity() const { return cap_; }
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
      buf_.emplace_back(new double[(static_cast<std::size_t>(n_) + 7) / 8 * 8]);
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

// The block phase (working sets, Joachims 1999): pair steps inside small
// blocks of coordinates, before the steps of solve() over all of them. A
// block takes the kBlockNew worst violators of the stopping rule, half from
// `up` and half from `low`, and fills up with members of the block before.
// The pair steps inside it are those of solve() (the same selection,
// `stepLen` and `smo`) on the block's part of the kernel matrix, so each is
// feasible and lowers the objective (`smo_feas`, `smo_lt`); viol of all
// coordinates follows once per block, from the summed changes (`grad_step`).
// The phase ends when the gap of the stopping rule is within
// kBlockEnd * tol; solve() goes on from there, with its own rule.
//
// No decision and no sum depends on the cache or on the threads.
// krows(r, k, out) points out[u] to row r[u] of the kernel matrix, u < k, for
// k <= held (>= 2); the pointers stay valid until the next call.
// Returns the number of pair steps.
const int kBlock = 128;          // coordinates in a block
const int kBlockNew = 32;        // of them chosen as worst violators
const int kBlockMin = 1000;      // coordinates from which the phase is used
const double kBlockEnd = 2.0;    // the phase ends at this multiple of tol
const double kBlockGap = 0.2;    // a block is solved to this share of the gap

// Whether solve() starts with the block phase. It asks for many kernel rows
// together, so X is worth packing for it (KernelRows::pack()).
inline bool has_block_phase(int n, int halves, bool shrinking) {
  return shrinking && static_cast<double>(halves) * n >= kBlockMin;
}

template <class KRows>
double block_phase(const KernelRows& kr, int halves, const std::vector<double>& y,
                   const std::vector<double>& C, const std::vector<double>& kd,
                   double tol, double max_iter, bool interruptible, KRows&& krows, int held,
                   std::vector<double>& a, std::vector<double>& V) {
  const int n = kr.n, L = halves * n;
  const int Q = kBlock, h = kBlockNew / 2;
  const double inf = std::numeric_limits<double>::infinity();
  const rr_simd::Kernels& sk = rr_simd::kernels();
  std::vector<int> B, old;                       // the block, the one before
  std::vector<unsigned char> in(L, 0);
  std::vector<double> bk(static_cast<std::size_t>(Q) * Q), bv(Q), ba(Q), bkd(Q),
      upc(Q), lowc(Q), lownc(Q), sc(Q), coef(Q), D(n);
  std::vector<const double*> rows(Q);
  std::vector<int> chg(Q), ids(Q);
  const int at_once = std::min(held, Q);         // rows asked for together
  B.reserve(Q);
  old.reserve(Q);
  // the h largest of `up` and the h smallest of `low`, sorted, the lower
  // index first among equals
  std::vector<double> tv(h), lv(h);
  std::vector<int> ti(h), li(h);

  double it = 0.0;
  for (;;) {
    int nt = 0, nl = 0;
    double tcut = -inf, lcut = inf;              // enter only beyond these
    for (int t = 0; t < L; ++t) {
      const double v = V[t];
      if (!(v > tcut || v < lcut)) continue;
      const bool below = a[t] < C[t], above = a[t] > 0.0, py = y[t] > 0.0;
      if (v > tcut && (py ? below : above)) {
        int k = nt < h ? nt++ : h - 1;
        for (; k > 0 && tv[k - 1] < v; --k) { tv[k] = tv[k - 1]; ti[k] = ti[k - 1]; }
        tv[k] = v; ti[k] = t;
        if (nt == h) tcut = tv[h - 1];
      }
      if (v < lcut && (py ? above : below)) {
        int k = nl < h ? nl++ : h - 1;
        for (; k > 0 && lv[k - 1] > v; --k) { lv[k] = lv[k - 1]; li[k] = li[k - 1]; }
        lv[k] = v; li[k] = t;
        if (nl == h) lcut = lv[h - 1];
      }
    }
    if (nt == 0 || nl == 0 || tv[0] - lv[0] <= kBlockEnd * tol || it >= max_iter) break;
    const double gap = tv[0] - lv[0];

    B.swap(old);
    B.clear();
    auto put = [&](int t) { if (!in[t]) { in[t] = 1; B.push_back(t); } };
    for (int k = 0; k < std::max(nt, nl); ++k) {
      if (k < nt && tv[k] > lv[0]) put(ti[k]);
      if (k < nl && lv[k] < tv[0]) put(li[k]);
    }
    for (std::size_t k = 0; k < old.size() && static_cast<int>(B.size()) < Q; ++k) put(old[k]);
    const int q = static_cast<int>(B.size());
    for (int t : B) in[t] = 0;

    auto flags = [&](int u) {
      const int t = B[u];
      const bool below = ba[u] < C[t], above = ba[u] > 0.0;
      const bool up = y[t] > 0.0 ? below : above, low = y[t] > 0.0 ? above : below;
      upc[u] = up ? 0.0 : -inf;
      lowc[u] = low ? 0.0 : inf;
      lownc[u] = low ? 0.0 : -inf;
    };
    double m = -inf, M = inf;
    for (int u = 0; u < q; ++u) ids[u] = B[u] % n;
    for (int u = 0; u < q; ++u) {
      const int t = B[u];
      if (u % at_once == 0) krows(ids.data() + u, std::min(at_once, q - u), rows.data());
      const double* K = rows[u % at_once];
      double* o = bk.data() + static_cast<std::size_t>(u) * Q;
      for (int w = 0; w < q; ++w) o[w] = K[ids[w]];
      bv[u] = V[t];
      ba[u] = a[t];
      bkd[u] = kd[t % n];
      flags(u);
      m = std::max(m, bv[u] + upc[u]);
      M = std::min(M, bv[u] + lowc[u]);
    }

    // the pair steps of solve() on the block
    const double btol = kBlockGap * gap;
    for (int steps = 0; m - M > btol && it < max_iter && steps < 100 * Q; ++steps) {
      int i = 0;
      while (!(upc[i] == 0.0 && bv[i] == m)) ++i;
      const double* Ki = bk.data() + static_cast<std::size_t>(i) * Q;
      const double kii = bkd[i];
      const double best =
          sk.svm_score(bv.data(), bkd.data(), Ki, lownc.data(), m, kii, kTau, q, sc.data());
      if (!(best > 0.0)) break;
      int j = 0;
      while (sc[j] != best) ++j;
      const double* Kj = bk.data() + static_cast<std::size_t>(j) * Q;
      const double b = bv[i] - bv[j], e = kii + bkd[j] - 2.0 * Ki[j];
      const double yi = y[B[i]], yj = y[B[j]], Ci = C[B[i]], Cj = C[B[j]];
      const double ru = yi > 0.0 ? Ci - ba[i] : ba[i];
      const double rl = yj > 0.0 ? ba[j] : Cj - ba[j];
      double s = std::min(ru, rl);
      if (e > 0.0) s = std::min(b / e, s);
      if (s == ru) ba[i] = yi > 0.0 ? Ci : 0.0; else ba[i] += s * yi;
      if (s == rl) ba[j] = yj > 0.0 ? 0.0 : Cj; else ba[j] -= s * yj;
      flags(i);
      flags(j);
      m = -inf;
      M = inf;
      sk.svm_update(bv.data(), Ki, Kj, s, upc.data(), lowc.data(), q, &m, &M);
      it += 1.0;
    }

    int nc = 0;
    for (int u = 0; u < q; ++u) {
      const int t = B[u];
      if (ba[u] == a[t]) continue;
      coef[nc] = (a[t] - ba[u]) * y[t];
      chg[nc++] = t % n;
      a[t] = ba[u];
    }
    if (nc == 0) break;      // no step possible: leave it to solve()
    // as many rows at a time as the cache holds: the order of the additions,
    // and so the result, is the same
    std::fill(D.begin(), D.end(), 0.0);
    for (int c = 0; c < nc; c += at_once) {
      const int k = std::min(at_once, nc - c);
      krows(chg.data() + c, k, rows.data());
      sk.svm_add_rows(D.data(), rows.data(), coef.data() + c, k, n);
    }
    for (int c = 0; c < halves; ++c) {
      double* v = V.data() + static_cast<std::size_t>(c) * n;
      for (int r = 0; r < n; ++r) v[r] += D[r];
    }
    if (interruptible) Rcpp::checkUserInterrupt();
  }
  return it;
}

// The threads that pay in a fit with one machine: all of them when a single row
// is enough work to share; else as many as the rows that a round of
// block_phase() asks for together keep busy, when the phase runs; else one. The
// rest of a round runs on the calling thread, and workers that wait slow it.
int fit_threads(int n, int p, int halves, bool shrinking, int nthreads) {
  if (nthreads <= 1 || KernelRows::worth_threads(n, p, 1)) return nthreads;
  if (!has_block_phase(n, halves, shrinking)) return 1;
  const double share = KernelRows::work(n, p, kBlockNew) / KernelRows::kPerThread;
  const int most = std::min(nthreads, KernelRows::tasks(n, kBlockNew));
  return share < most ? std::max(1, static_cast<int>(share)) : most;
}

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
// every coordinate, with or without shrinking. With shrinking, a larger
// problem starts with block_phase().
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
  RowCache cache(n, cache_bytes);
  std::vector<double> xbuf(std::max(1, kr.p)), bufi, bufj;
  auto krow = [&](int r) -> const double* {
    bool hit;
    double* out = cache.get(r, hit);
    if (!hit) kr.row(r, out, xbuf);
    return out;
  };
  // k <= cache.capacity() rows at once: none of them evicts another, and the
  // missing ones are computed together
  std::vector<int> miss;
  std::vector<double*> miss_out;
  auto krows = [&](const int* r, int k, const double** out) {
    miss.clear();
    miss_out.clear();
    for (int u = 0; u < k; ++u) {
      bool hit;   // also true for a row that is already in `miss`
      double* o = cache.get(r[u], hit);
      if (!hit) { miss.push_back(r[u]); miss_out.push_back(o); }
      out[u] = o;
    }
    if (!miss.empty())
      kr.rows(miss.data(), static_cast<int>(miss.size()), miss_out.data(), xbuf);
  };
  if (max_iter <= 0.0) max_iter = std::max(1e7, 100.0 * L);
  double it = 0.0;
  if (has_block_phase(n, halves, shrinking))
    it = block_phase(kr, halves, y, C, kd, tol, max_iter, interruptible, krows,
                     cache.capacity(), a, V);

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

  const double shrink_every = std::min(L, 1000);
  double next_shrink = it + shrink_every;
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
    if (has_block_phase(m, 1, shrinking)) kr.pack();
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
    // one machine: threads share the computation of kernel rows, when those
    // computed together are enough work
    std::unique_ptr<rr::BtPool> pool;
    const int nt = fit_threads(n, p, 1, shrinking, nthreads);
    if (nt > 1) pool.reset(new rr::BtPool(nt));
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
  const int nt = fit_threads(n, p, 2, shrinking, nthreads);
  if (nt > 1) pool.reset(new rr::BtPool(nt));
  KernelRows kr(X.begin(), n, p, ks, pool.get());
  if (has_block_phase(n, 2, shrinking)) kr.pack();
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
  if (m >= KernelRows::kPack) kr.pack();
  // rows of the new data, so that a task reads its row in one piece
  std::vector<double> Xr(static_cast<std::size_t>(m) * p);
  for (int k = 0; k < p; ++k)
    for (int r = 0; r < m; ++r)
      Xr[static_cast<std::size_t>(r) * p + k] = Xnew(r, k);
  const double* cf = coef.begin();
  double* o = out.begin();
  const int block = 16;
  const int nb = (m + block - 1) / block;
  // A group of rows goes through the support vectors together, a tile at a
  // time; each sum runs over the support vectors in their order. A group of
  // fewer than eight rows leaves the other sums unused.
  const int group = KernelRows::kGroup, width = KernelRows::kTile;
  static_assert(KernelRows::kTile % 8 == 0, "tile() writes whole panels");
  static_assert(KernelRows::kGroup == 8, "svm_sums() takes eight rows");
  auto task = [&](int bi) {
    std::vector<double> kv(static_cast<std::size_t>(group) * width);
    std::vector<double> sum(static_cast<std::size_t>(group) * nq);
    double xs[KernelRows::kGroup];
    double* ko[KernelRows::kGroup];
    for (int u = 0; u < group; ++u) ko[u] = kv.data() + static_cast<std::size_t>(u) * width;
    const int end = std::min(m, (bi + 1) * block);
    for (int r = bi * block; r < end; r += group) {
      const int k = std::min(group, end - r);
      const double* x = Xr.data() + static_cast<std::size_t>(r) * p;
      for (int u = 0; u < k; ++u) {
        xs[u] = 0.0;
        for (int c = 0; c < p; ++c) {
          const double v = x[static_cast<std::size_t>(u) * p + c];
          xs[u] += v * v;
        }
      }
      std::fill(sum.begin(), sum.end(), 0.0);
      for (int lo = 0; lo < ns; lo += width) {
        const int w = std::min(width, ns - lo);
        kr.tile(x, xs, k, lo, w, ko);
        if (k * nq < 4) {  // too few sums to pay for the eight lanes
          for (int q = 0; q < nq; ++q) {
            const double* c = cf + static_cast<std::size_t>(q) * ns + lo;
            for (int u = 0; u < k; ++u) {
              double s = sum[static_cast<std::size_t>(q) * group + u];
              for (int j = 0; j < w; ++j) s += c[j] * ko[u][j];
              sum[static_cast<std::size_t>(q) * group + u] = s;
            }
          }
        } else {
          rr_simd::kernels().svm_sums(ko, w, cf + lo, static_cast<std::size_t>(ns), nq,
                                      sum.data());
        }
      }
      for (int u = 0; u < k; ++u)
        for (int q = 0; q < nq; ++q)
          o[static_cast<std::size_t>(q) * m + r + u] =
              sum[static_cast<std::size_t>(q) * group + u] + rho[q];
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
