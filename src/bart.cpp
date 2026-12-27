// roadrunner -- src/bart.cpp
//
// Bayesian additive regression trees: engine for bart().
//
// Model (Chipman, George & McCulloch 2010). f(x) is a sum of `ntree`
// regression trees; y = f(x) + e with e ~ N(0, sigma^2 / w) (gaussian), or
// P(y = 1) = Phi(offset + f(x)) through a latent normal variable (binary,
// Albert & Chib 1993). A node at depth d splits with prior probability
// alpha * (1 + d)^(-beta), the rule is uniform over the predictors and cut
// points still available in the node, leaf values are N(0, tau), and
// sigma^2 ~ nu * lambda / chisq(nu).
//
// Sampler. Bayesian backfitting: each sweep visits every tree, conditional
// on all other trees through the residual e = y - f, makes one
// Metropolis-Hastings move on its structure (grow a leaf, prune a pair of
// sibling leaves, or change the rule above a pair of sibling leaves), and
// redraws its leaf values. Two sets of moves target the same posterior:
// the classical proposals, which draw a rule from its prior
// (bart_mh_tree_uniform), and proposals that score every cut of the chosen
// predictor by its marginal likelihood and draw one in proportion, the idea
// of the grow-from-root sampler of He & Hahn (2023) used inside reversible
// moves (bart_mh_tree_scored).
//
// Data layout. The predictors are binned beforehand: column v holds, for
// each row, the number of cut points of v that lie below the value, and the
// rule (v, c) sends a row left when its bin is <= c. Each tree keeps, for
// every row, the index of the leaf the row falls in, so the sufficient
// statistics of all leaves, and the histogram a move needs, come from one
// pass over the rows; the residual update a tree owes is folded into the
// pass of the next tree.
//
// Determinism. Each chain draws from its own xoshiro256** stream, seeded
// from the seed and the chain number; the normal, gamma and
// truncated-normal draws are written out here, and no draw depends on the
// thread that makes it. Chains run in parallel; the result depends on the
// number of chains, never on the number of threads.
//
// Missing values (optional, `miss` argument of bart_fit_cpp). A predictor
// with missing values (a MIA attribute, "missingness incorporated in
// attributes") has a direction on every rule: (v, c, d) sends a missing row
// left when d = 0 and right when d = 1. The rule space of such a predictor
// is twice as large, and the direction is a fair coin in the prior. Binary
// indicators of missingness are ordinary one-cut attributes supplied by the
// caller. A missing value has bin code 255. Without `miss` none of this is
// active and the sampler is the one without missing values, draw for draw.
//
// Categorical attributes (optional, `cat` argument of bart_fit_cpp). An
// unordered factor with L >= 3 levels is one attribute whose bin is its level
// code 0 .. L - 1. A rule is a left set S of the levels still available in the
// node (those no rule above has separated) together with, when the attribute
// has missing values, the side of the missing rows. S is a non-empty proper
// subset that holds the lowest available level, so a partition is counted
// once; the prior is uniform over them. The passes see a rule through a side
// column (0 left, 1 right) built from the codes, so they do not change. See
// BartCatRules for how the scored sampler searches the rules, and for the
// proposal that is not the prior. Without `cat` none of this is active and
// the sampler is the one without categorical attributes, draw for draw.
//
// Exports:
//   bart_fit_cpp      -- runs the sampler; returns the stored trees, the
//                        sigma draws, fitted means and split counts.
//   bart_predict_cpp  -- evaluates stored trees on new (binned) rows.

// [[Rcpp::depends(RcppParallel)]]
// [[Rcpp::plugins(cpp17)]]

// No fused multiply-add (see the header); must come before every other
// include.
#include "fpcontract.h"

#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <atomic>
#include <cstdint>
#include <thread>
#include <limits>
#include <memory>
#include <vector>

#include "rr_fpenv.h"

namespace {

// ---------------------------------------------------------------- RNG ----

inline std::uint64_t bart_splitmix64(std::uint64_t& s) {
  std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

inline std::uint64_t bart_rotl(std::uint64_t x, int k) {
  return (x << k) | (x >> (64 - k));
}

// xoshiro256** with the draws the sampler needs. Everything is computed from
// the 64-bit output with +, *, /, sqrt, log and exp only.
struct BartRng {
  std::uint64_t s[4];
  bool has_spare = false;
  double spare = 0.0;

  BartRng(std::uint64_t seed, std::uint64_t stream) {
    std::uint64_t sm = seed;
    const std::uint64_t h = bart_splitmix64(sm);
    sm = h ^ (0xD1B54A32D192ED03ULL * (stream + 1ULL));
    for (int i = 0; i < 4; ++i) s[i] = bart_splitmix64(sm);
  }

  inline std::uint64_t next() {
    const std::uint64_t out = bart_rotl(s[1] * 5ULL, 7) * 9ULL;
    const std::uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = bart_rotl(s[3], 45);
    return out;
  }

  // Uniform on (0, 1): never 0 or 1.
  inline double unif() {
    return ((double)(next() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }

  // Uniform integer in [0, n), n >= 1, without modulo bias.
  inline int below(int n) {
    const std::uint64_t bound = (std::uint64_t)n;
    const std::uint64_t limit = (~0ULL) - ((~0ULL) % bound);
    std::uint64_t r;
    do { r = next(); } while (r >= limit);
    return (int)(r % bound);
  }

  // Standard normal (Marsaglia's polar method).
  inline double norm() {
    if (has_spare) {
      has_spare = false;
      return spare;
    }
    double u, v, q;
    do {
      u = 2.0 * unif() - 1.0;
      v = 2.0 * unif() - 1.0;
      q = u * u + v * v;
    } while (q >= 1.0 || q == 0.0);
    const double f = std::sqrt(-2.0 * std::log(q) / q);
    spare = v * f;
    has_spare = true;
    return u * f;
  }

  // Gamma(shape a, scale 1), Marsaglia & Tsang (2000).
  double gamma(double a) {
    if (a < 1.0) {
      const double u = unif();
      return gamma(a + 1.0) * std::exp(std::log(u) / a);
    }
    const double d = a - 1.0 / 3.0;
    const double c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
      double x, v;
      do {
        x = norm();
        v = 1.0 + c * x;
      } while (v <= 0.0);
      v = v * v * v;
      const double u = unif();
      const double x2 = x * x;
      if (u < 1.0 - 0.0331 * x2 * x2) return d * v;
      if (std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v))) return d * v;
    }
  }

  inline double chisq(double df) { return 2.0 * gamma(0.5 * df); }

  // Standard normal conditioned on being above a (Robert 1995).
  double norm_above(double a) {
    if (a <= 0.0) {
      double z;
      do { z = norm(); } while (z <= a);
      return z;
    }
    const double lam = 0.5 * (a + std::sqrt(a * a + 4.0));
    for (;;) {
      const double z = a - std::log(unif()) / lam;
      const double d = z - lam;
      if (std::log(unif()) <= -0.5 * d * d) return z;
    }
  }
};

// Standard normal distribution function.
inline double bart_pnorm(double x) {
  return 0.5 * std::erfc(-x * 0.70710678118654752440);
}

// ------------------------------------------------------- data, settings ----

struct BartData {
  int n = 0, p = 0;
  std::vector<std::uint8_t> xb;   // n x p bins, column-major
  std::vector<int> ncut;          // cut points per predictor
  const double* y = nullptr;      // response (scaled), or 0/1
  const double* w = nullptr;      // weights, or null
  bool binary = false;

  // The passes over the rows work on chunks: chunk c is rows cb[c] ..
  // cb[c + 1] - 1, each chunk fills its own tables, and the tables are
  // added in chunk order. The cut depends on n alone (one chunk below 4096
  // rows), so a result does not depend on the number of threads.
  int nchunk = 1;
  std::vector<int> cb;
  int threads = 1;                // threads for the passes of one chain

  void set_chunks() {
    nchunk = (n >= 4096) ? std::min(16, n / 2048) : 1;
    cb.resize(nchunk + 1);
    // Chunks start at a multiple of four rows (the passes split their sums
    // by row index mod 4).
    for (int c = 0; c < nchunk; ++c)
      cb[c] = (int)(((long long)n * c / nchunk) / 4 * 4);
    cb[nchunk] = n;
  }

  // Missing values (see the header). mia[v] = 1 for a predictor whose bin
  // 255 means "missing"; xl[v] is then a copy of its column in which a
  // missing value has bin 0. With the rule test "bin > cut" a row is right
  // of a rule on the base column when it is missing, and left of it on the
  // copy, so the direction of a rule is chosen by the column handed to the
  // passes, and the passes themselves do not change.
  bool with_mdir = false;               // `miss` was given
  bool any_mia = false;
  std::vector<std::uint8_t> mia;
  std::vector<std::vector<std::uint8_t> > xl;

  // Categorical attributes (see the header): cat[v] = 1 when the bins of v
  // are the codes of an unordered factor with ncut[v] + 1 levels. Such an
  // attribute has no xl copy; its rules go through a side column.
  bool any_cat = false;
  std::vector<std::uint8_t> cat;
  int catw = 0;                         // 32-bit words per stored left set

  const std::uint8_t* col(int v) const { return xb.data() + (std::size_t)v * n; }
  // Column to evaluate a rule on attribute v with direction dir.
  const std::uint8_t* col(int v, int dir) const {
    return (dir == 0 && any_mia && mia[v]) ? xl[v].data() : col(v);
  }
  // Rules per cut position of attribute v: 2 when it has a direction.
  int rules_per_cut(int v) const { return (any_mia && mia[v]) ? 2 : 1; }
};

// A few worker threads kept alive for the passes of one chain. A pass over
// the rows takes tens of microseconds and there is one per tree step, so the
// workers cannot be started, or a thread arena entered, for each of them:
// they wait in a short spin for the next pass.
//
// A pass is "open" while the calling thread works on it. A worker that finds
// an open pass joins it, takes chunks from the shared counter until none is
// left, and leaves; the caller takes chunks too, and closes the pass once no
// worker is inside. The caller never waits for a worker that has not joined,
// so a worker the system has not scheduled (more threads than free cores)
// costs nothing. Which thread runs which chunk does not affect the result.
#if defined(__x86_64__) || defined(__i386__)
#define BART_CPU_RELAX() __builtin_ia32_pause()
#elif defined(__aarch64__)
#define BART_CPU_RELAX() __asm__ __volatile__("yield")
#else
#define BART_CPU_RELAX() ((void)0)
#endif

class BartPool {
 public:
  explicit BartPool(int nthreads) {
    const int nw = std::max(0, nthreads - 1);
    workers_.reserve(nw);
    try {
      for (int t = 0; t < nw; ++t) workers_.emplace_back([this] { loop(); });
    } catch (...) {
      // A thread could not be started: go on with the ones there are.
    }
  }
  ~BartPool() {
    stop_.store(true);
    for (std::thread& t : workers_) t.join();
  }
  BartPool(const BartPool&) = delete;
  BartPool& operator=(const BartPool&) = delete;

  // Runs f(c) for c = 0 .. n - 1 on the workers and the calling thread.
  template <typename F>
  void run(int n, F& f) {
    ctx_ = &f;
    call_ = [](void* ctx, int c) { (*static_cast<F*>(ctx))(c); };
    n_ = n;
    next_.store(0);
    ++pass_;
    const std::uint64_t open = ((std::uint64_t)pass_ << 32) | kOpen;
    const std::uint64_t closed = (std::uint64_t)pass_ << 32;
    state_.store(open);
    for (int c; (c = next_.fetch_add(1)) < n;) f(c);
    // Close the pass: possible only when no worker is inside it.
    for (unsigned spins = 0;; ++spins) {
      std::uint64_t expect = open;
      if (state_.compare_exchange_weak(expect, closed)) break;
      wait_step(spins);
    }
  }

 private:
  // The state word: pass number (high 32 bits), the open flag, and the
  // number of workers inside the pass (low 31 bits).
  static constexpr std::uint64_t kOpen = 1ull << 31;

  // One step of a wait: a few short pauses, then the thread gives its core
  // up each time round, so that waiting costs little when there are more
  // threads than cores.
  static void wait_step(unsigned spins) {
    if (spins < 32u) BART_CPU_RELAX();
    else std::this_thread::yield();
  }

  void loop() {
    fp_.apply();
    std::uint32_t seen = 0;   // the last pass this worker joined or missed
    for (unsigned spins = 0;;) {
      if (stop_.load()) return;
      std::uint64_t s = state_.load();
      const std::uint32_t pass = (std::uint32_t)(s >> 32);
      if (pass != seen && (s & kOpen) != 0) {
        // Join: counted in, unless the pass was closed in the meantime.
        if (state_.compare_exchange_weak(s, s + 1)) {
          for (int c; (c = next_.fetch_add(1)) < n_;) call_(ctx_, c);
          state_.fetch_sub(1);
          seen = pass;
          spins = 0;
        }
        continue;
      }
      seen = pass;
      wait_step(spins++);
    }
  }

  std::vector<std::thread> workers_;
  std::atomic<std::uint64_t> state_{0};
  std::atomic<int> next_{0};
  std::atomic<bool> stop_{false};
  std::uint32_t pass_ = 0;
  void* ctx_ = nullptr;
  void (*call_)(void*, int) = nullptr;
  int n_ = 0;
  rr::FpEnv fp_;   // the creating thread's floating-point settings
};

// Slots from one chunk's histogram table to the next: 516 used, the rest
// padding.
static const int BART_HIST_STRIDE = 544;

// Runs f(chunk) for every chunk of rows, on the pool of the chain when it
// has one.
template <typename F>
inline void bart_for_chunks(const BartData& D, BartPool* pool, F f) {
  if (D.nchunk == 1) {
    f(0);
  } else if (pool == nullptr) {
    for (int c = 0; c < D.nchunk; ++c) f(c);
  } else {
    pool->run(D.nchunk, f);
  }
}

// Categorical attributes. A rule splits the levels still available in a node
// into two groups; the left set S holds the lowest available level (the
// anchor). Sets are bit sets over the level codes 0 .. 254.
#ifndef BART_CAT_EXACT_MAX
#define BART_CAT_EXACT_MAX 8   // up to this many available levels: every rule is scored
#endif
static const double BART_CAT_EPS = 0.1;   // weight of the prior component of the guided proposal

typedef std::array<std::uint64_t, 4> BartSet;

inline bool bset_has(const BartSet& s, int l) { return ((s[l >> 6] >> (l & 63)) & 1ULL) != 0; }
inline void bset_add(BartSet& s, int l) { s[l >> 6] |= (1ULL << (l & 63)); }
inline int bset_count(const BartSet& s) {
  int c = 0;
  for (int w = 0; w < 4; ++w)
    for (std::uint64_t x = s[w]; x; x &= x - 1) ++c;
  return c;
}
inline bool bset_eq(const BartSet& a, const BartSet& b) {
  return a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && a[3] == b[3];
}
// The levels 0 .. L - 1.
inline BartSet bset_full(int L) {
  BartSet s = {{0, 0, 0, 0}};
  for (int l = 0; l < L; ++l) bset_add(s, l);
  return s;
}

struct BartPar {
  int ntree = 200;
  double alpha = 0.95, beta = 2.0;
  double tau = 1.0;               // prior variance of a leaf value
  double nu = 3.0, lambda = 1.0;  // sigma^2 ~ nu * lambda / chisq(nu)
  double offset = 0.0;            // binary: P(y = 1) = Phi(offset + f)
  int min_leaf = 5;
  int max_depth = 20;
  bool scored = false;                    // likelihood-drawn cuts (see bart_mh_tree_scored)
  double p_grow = 0.25, p_prune = 0.25;   // grow and prune moves
  double p_cut = 0.35;                    // scored: cut move; the rest is the switch move
                                          // (classical proposals: the rest is the change move)

  std::vector<double> lsplit, lnosplit;   // log prior of split / no split by depth

  void finish() {
    lsplit.resize(max_depth + 2);
    lnosplit.resize(max_depth + 2);
    for (int d = 0; d <= max_depth + 1; ++d) {
      const double ps = alpha * std::pow(1.0 + d, -beta);
      lsplit[d] = std::log(ps);
      lnosplit[d] = std::log(1.0 - ps);
    }
  }
};

// Log marginal likelihood of a leaf with weight sum sw and weighted residual
// sum sr, the leaf value integrated out (terms common to all leaves dropped).
inline double bart_logm(double sw, double sr, double s2, double tau) {
  const double d = s2 + tau * sw;
  return 0.5 * std::log(s2 / d) + 0.5 * tau * sr * sr / (s2 * d);
}

// ---------------------------------------------------------------- tree ----

struct BartNode {
  int parent = -1, left = -1, right = -1;
  int var = -1, cut = 0;
  int mdir = 0;        // direction of missing rows at a split: 0 left, 1 right
  int depth = 0;
  int navail = 0;      // predictors with a cut point left in this node
  int cnt = 0;         // rows (leaves only)
  double sw = 0.0;     // weight sum (leaves only)
  double mu = 0.0;     // leaf value
};

struct BartTree {
  std::vector<BartNode> nd;
  std::vector<int> free_;
  std::vector<std::uint16_t> leaf;   // leaf of each row
  // Categorical attributes: the left set of every node whose rule is on one
  // (by node index; only when use_cs).
  bool use_cs = false;
  std::vector<BartSet> cs;

  void reset(int n) {
    nd.assign(1, BartNode());
    free_.clear();
    leaf.assign(n, 0);
    if (use_cs) cs.assign(1, BartSet{{0, 0, 0, 0}});
  }
  bool is_leaf(int k) const { return nd[k].left < 0; }
  bool is_nog(int k) const {
    return nd[k].left >= 0 && nd[nd[k].left].left < 0 && nd[nd[k].right].left < 0;
  }
  // -1 when the tree cannot take another node.
  int alloc() {
    if (!free_.empty()) {
      const int k = free_.back();
      free_.pop_back();
      nd[k] = BartNode();
      return k;
    }
    if (nd.size() >= 65535) return -1;
    nd.push_back(BartNode());
    if (use_cs) cs.resize(nd.size(), BartSet{{0, 0, 0, 0}});
    return (int)nd.size() - 1;
  }
  void release(int k) {
    nd[k].parent = -2;   // marks an unused slot
    nd[k].left = nd[k].right = -1;
    free_.push_back(k);
  }
  bool in_use(int k) const { return nd[k].parent != -2; }
};

// The cut points of each predictor still available in node k: [lo, hi).
// Returns the number of predictors with at least one.
// The levels of categorical attribute v still available in node k: those no
// rule above k has sent to the other side.
inline void bart_cat_levels(const BartData& D, const BartTree& t, int k, int v,
                            BartSet& A) {
  A = bset_full(D.ncut[v] + 1);
  int child = k;
  int a = t.nd[k].parent;
  while (a >= 0) {
    const BartNode& An = t.nd[a];
    if (An.var == v) {
      const BartSet& S = t.cs[a];
      if (An.left == child) for (int w = 0; w < 4; ++w) A[w] &= S[w];
      else                  for (int w = 0; w < 4; ++w) A[w] &= ~S[w];
    }
    child = a;
    a = An.parent;
  }
}

int bart_ranges(const BartData& D, const BartTree& t, int k,
                std::vector<int>& lo, std::vector<int>& hi) {
  for (int v = 0; v < D.p; ++v) {
    lo[v] = 0;
    hi[v] = D.ncut[v];
  }
  int child = k;
  int a = t.nd[k].parent;
  while (a >= 0) {
    const BartNode& A = t.nd[a];
    if (D.any_cat && D.cat[A.var]) {
      // handled below
    } else if (A.left == child) hi[A.var] = std::min(hi[A.var], A.cut);
    else                        lo[A.var] = std::max(lo[A.var], A.cut + 1);
    child = a;
    a = A.parent;
  }
  if (D.any_cat) {
    // A categorical attribute: lo = 0 and hi = (available levels) - 1, so
    // that hi > lo exactly when it has a rule left.
    BartSet S;
    for (int v = 0; v < D.p; ++v) {
      if (!D.cat[v]) continue;
      bart_cat_levels(D, t, k, v, S);
      lo[v] = 0;
      hi[v] = bset_count(S) - 1;
    }
  }
  int navail = 0;
  for (int v = 0; v < D.p; ++v) navail += (hi[v] > lo[v]);
  return navail;
}

// The cut points of one predictor still available in node k.
inline void bart_var_range(const BartData& D, const BartTree& t, int k, int var,
                           int& lo, int& hi) {
  if (D.any_cat && D.cat[var]) {
    BartSet S;
    bart_cat_levels(D, t, k, var, S);
    lo = 0;
    hi = bset_count(S) - 1;
    return;
  }
  lo = 0;
  hi = D.ncut[var];
  int child = k;
  int a = t.nd[k].parent;
  while (a >= 0) {
    const BartNode& A = t.nd[a];
    if (A.var == var) {
      if (A.left == child) hi = std::min(hi, A.cut);
      else                 lo = std::max(lo, A.cut + 1);
    }
    child = a;
    a = A.parent;
  }
}

// The pick-th (from 0) of the predictors that have a cut point left in node
// k, of which there are navail, and its range of cuts. When every predictor
// has one, that is predictor `pick` itself, and the other ranges are not
// needed.
inline int bart_pick_var(const BartData& D, const BartTree& t, int k,
                         int navail, int pick, std::vector<int>& wlo,
                         std::vector<int>& whi, int& lo, int& hi) {
  if (navail == D.p) {
    bart_var_range(D, t, k, pick, lo, hi);
    return pick;
  }
  bart_ranges(D, t, k, wlo, whi);
  int v = 0;
  for (; v < D.p; ++v) {
    if (whi[v] > wlo[v]) {
      if (pick == 0) break;
      --pick;
    }
  }
  lo = wlo[v];
  hi = whi[v];
  return v;
}

inline bool bart_growable(const BartNode& x, const BartPar& P) {
  return x.navail > 0 && x.depth < P.max_depth;
}

// Log prior probability that a node stays a leaf.
inline double bart_lleaf(const BartNode& x, const BartPar& P) {
  return bart_growable(x, P) ? P.lnosplit[x.depth] : 0.0;
}

// --------------------------------------------------------- chain state ----

struct BartState {
  std::vector<BartTree> trees;
  std::vector<double> e;      // residual: y (or latent z) minus the fit
  std::vector<double> z;      // binary: latent variable minus offset
  double s2 = 1.0;
  std::vector<int> varcount;  // splits on each predictor in the forest
};

// The cut points of one predictor in a node, scored from the histogram of
// the node's rows: for each cut the statistics of the left child and the
// log of its weight
//   m(left) * m(right) * P(left stays a leaf) * P(right stays a leaf),
// which is what the posterior of the cut is proportional to (the prior of
// the cut is uniform). A cut that leaves a child with fewer than min_leaf
// rows has weight zero.
struct BartCuts {
  int lo = 0, hi = 0;             // cuts lo .. hi - 1
  int cnt = 0;                    // node totals
  double sw = 0.0, sr = 0.0;
  std::vector<int> cl;            // by cut - lo: rows on the left
  std::vector<double> swl, srl;   //              weight and residual sum on the left
  std::vector<double> wt;         //              weight, relative to the largest
  std::vector<double> ex;         //              (work) exponent of the weight
  double wsum = 0.0;              // sum of wt
  double logsum = 0.0;            // log of the sum of the weights
  bool any = false;               // some cut is valid
  // A predictor with missing values (score_mia): the entries are the rules
  // (cut, direction), entry 2 * (c - lo) + d, so there are twice as many.
  bool mia = false;

  // mua, mub: values of leaves a and b, added back to their residuals.
  //
  // With d = s2 + tau * sw, m(sw, sr) = sqrt(s2 / d) * exp(tau sr^2 / (2 s2 d)),
  // so the weight of a cut is a square root times an exponential; the
  // exponents are shifted by their maximum before exp() is taken.
  //
  // invd, rsq: for unweighted data, tables of 1 / (s2 + tau * c) and its
  // square root by row count c (see BartWork::tables), or null. With them a
  // cut costs no division and no square root.
  void score(const BartPar& P, const int* hcnt, const double* hse,
             const double* hsw, double mua, double mub, int lo_, int hi_,
             int navail, int depth, double s2,
             const double* invd = nullptr, const double* rsq = nullptr) {
    mia = false;
    lo = lo_;
    hi = hi_;
    const int nc = hi - lo;
    cl.resize(nc);
    swl.resize(nc);
    srl.resize(nc);
    wt.resize(nc);
    ex.resize(nc);
    // The rows of the node have bins lo .. hi.
    cnt = 0;
    sw = 0.0;
    sr = 0.0;
    for (int b = lo; b <= hi; ++b) {
      const int ca = hcnt[b], cb = hcnt[256 + b];
      const double wa = hsw ? hsw[b] : (double)ca;
      const double wb = hsw ? hsw[256 + b] : (double)cb;
      cnt += ca + cb;
      sw += wa + wb;
      sr += (hse[b] + mua * wa) + (hse[256 + b] + mub * wb);
      if (b < hi) {
        cl[b - lo] = cnt;
        swl[b - lo] = sw;
        srl[b - lo] = sr;
      }
    }
    // A child that still has a predictor to split on, and room below it,
    // could have been split; that it is a leaf has prior probability
    // 1 - P(split). Only the first and the last cut can use up the
    // predictor in a child.
    const bool deeper = depth + 1 < P.max_depth;
    const double pn = deeper ? std::exp(P.lnosplit[depth + 1]) : 1.0;
    const double one_less = (deeper && navail > 1) ? pn : 1.0;
    const double tau = P.tau, half = 0.5 * tau / s2;
    const double neg_inf = -std::numeric_limits<double>::infinity();
    // Two neighbouring cuts with no row between them split the rows the same
    // way and have the same likelihood, so the likelihood part is computed
    // once per run of such cuts.
    double mx = neg_inf;
    double run_ex = neg_inf, run_wt = 0.0;
    int run_cl = -1;
    for (int c = lo; c < hi; ++c) {
      const int j = c - lo;
      if (cl[j] < P.min_leaf || cnt - cl[j] < P.min_leaf) {
        ex[j] = neg_inf;
        wt[j] = 0.0;
        continue;
      }
      if (cl[j] != run_cl) {
        run_cl = cl[j];
        const double rl = srl[j], rr = sr - srl[j];
        if (invd) {
          const int a = cl[j], b = cnt - cl[j];
          run_ex = half * (rl * rl * invd[a] + rr * rr * invd[b]);
          run_wt = s2 * (rsq[a] * rsq[b]);
        } else {
          const double dl = s2 + tau * swl[j];
          const double dr = s2 + tau * (sw - swl[j]);
          const double inv = 1.0 / (dl * dr);
          run_ex = half * (rl * rl * dr + rr * rr * dl) * inv;
          run_wt = s2 * std::sqrt(inv);
        }
      }
      ex[j] = run_ex;
      // Prior that the children are leaves: the predictor is used up in the
      // left child at the first cut and in the right child at the last.
      double pf = 1.0;
      if (deeper) {
        const double left = (c == lo) ? one_less : pn;
        const double right = (c + 1 == hi) ? one_less : pn;
        pf = left * right;
      }
      wt[j] = pf * run_wt;
      mx = std::max(mx, run_ex);
    }
    any = (mx > neg_inf);
    wsum = 0.0;
    logsum = neg_inf;
    if (any) {
      double last_ex = neg_inf, last_e = 0.0;
      for (int j = 0; j < nc; ++j) {
        if (ex[j] > neg_inf) {
          if (ex[j] != last_ex) {
            last_ex = ex[j];
            last_e = std::exp(ex[j] - mx);
          }
          wt[j] *= last_e;
          wsum += wt[j];
        }
      }
      logsum = mx + std::log(wsum);
    }
  }

  // Score the rules (cut, direction) of a predictor with missing values.
  // Rows with a missing value are in the histogram slots 255 (leaf a) and
  // 511 (leaf b), outside the bins lo .. hi. A rule (c, 0) sends them left
  // with the rows of bins lo .. c, a rule (c, 1) sends them right. The
  // weight of a rule is that of score(): m(left) * m(right) * the prior that
  // the children stay leaves, which depends on the cut alone. Neighbouring
  // rules with the same direction and no row between them share the
  // likelihood part, as there.
  void score_mia(const BartPar& P, const int* hcnt, const double* hse,
                 const double* hsw, double mua, double mub, int lo_, int hi_,
                 int navail, int depth, double s2,
                 const double* invd = nullptr, const double* rsq = nullptr) {
    mia = true;
    lo = lo_;
    hi = hi_;
    const int nc = hi - lo;
    const int ne = 2 * nc;
    cl.resize(ne);
    swl.resize(ne);
    srl.resize(ne);
    wt.resize(ne);
    ex.resize(ne);
    // Rows with a missing value.
    const int ma = hcnt[255], mb = hcnt[511];
    const double wma = hsw ? hsw[255] : (double)ma;
    const double wmb = hsw ? hsw[511] : (double)mb;
    const int mcnt = ma + mb;
    const double msw = wma + wmb;
    const double msr = (hse[255] + mua * wma) + (hse[511] + mub * wmb);
    // The rows of the node with a value have bins lo .. hi; the entries of
    // the rules that send missing rows right hold their statistics.
    cnt = 0;
    sw = 0.0;
    sr = 0.0;
    for (int b = lo; b <= hi; ++b) {
      const int ca = hcnt[b], cb = hcnt[256 + b];
      const double wa = hsw ? hsw[b] : (double)ca;
      const double wb = hsw ? hsw[256 + b] : (double)cb;
      cnt += ca + cb;
      sw += wa + wb;
      sr += (hse[b] + mua * wa) + (hse[256 + b] + mub * wb);
      if (b < hi) {
        cl[2 * (b - lo) + 1] = cnt;
        swl[2 * (b - lo) + 1] = sw;
        srl[2 * (b - lo) + 1] = sr;
      }
    }
    for (int j = 0; j < nc; ++j) {
      cl[2 * j] = cl[2 * j + 1] + mcnt;
      swl[2 * j] = swl[2 * j + 1] + msw;
      srl[2 * j] = srl[2 * j + 1] + msr;
    }
    cnt += mcnt;
    sw += msw;
    sr += msr;
    const bool deeper = depth + 1 < P.max_depth;
    const double pn = deeper ? std::exp(P.lnosplit[depth + 1]) : 1.0;
    const double one_less = (deeper && navail > 1) ? pn : 1.0;
    const double tau = P.tau, half = 0.5 * tau / s2;
    const double neg_inf = -std::numeric_limits<double>::infinity();
    double mx = neg_inf;
    double run_ex[2] = {neg_inf, neg_inf}, run_wt[2] = {0.0, 0.0};
    int run_cl[2] = {-1, -1};
    for (int j = 0; j < ne; ++j) {
      const int c = lo + (j >> 1), d = j & 1;
      if (cl[j] < P.min_leaf || cnt - cl[j] < P.min_leaf) {
        ex[j] = neg_inf;
        wt[j] = 0.0;
        continue;
      }
      if (cl[j] != run_cl[d]) {
        run_cl[d] = cl[j];
        const double rl = srl[j], rr = sr - srl[j];
        if (invd) {
          const int a = cl[j], b = cnt - cl[j];
          run_ex[d] = half * (rl * rl * invd[a] + rr * rr * invd[b]);
          run_wt[d] = s2 * (rsq[a] * rsq[b]);
        } else {
          const double dl = s2 + tau * swl[j];
          const double dr = s2 + tau * (sw - swl[j]);
          const double inv = 1.0 / (dl * dr);
          run_ex[d] = half * (rl * rl * dr + rr * rr * dl) * inv;
          run_wt[d] = s2 * std::sqrt(inv);
        }
      }
      ex[j] = run_ex[d];
      double pf = 1.0;
      if (deeper) {
        const double left = (c == lo) ? one_less : pn;
        const double right = (c + 1 == hi) ? one_less : pn;
        pf = left * right;
      }
      wt[j] = pf * run_wt[d];
      mx = std::max(mx, run_ex[d]);
    }
    any = (mx > neg_inf);
    wsum = 0.0;
    logsum = neg_inf;
    if (any) {
      for (int j = 0; j < ne; ++j) {
        if (ex[j] > neg_inf) {
          wt[j] *= std::exp(ex[j] - mx);
          wsum += wt[j];
        }
      }
      logsum = mx + std::log(wsum);
    }
  }

  // Draw a cut in proportion to its weight (requires `any`). With
  // directions, the rule is (cut, dir); ent is its entry.
  int draw(BartRng& rng, int& dir, int& ent) const {
    const int ne = (int)wt.size();
    double u = rng.unif() * wsum;
    int last = 0;
    for (int j = 0; j < ne; ++j) {
      if (!(wt[j] > 0.0)) continue;
      last = j;
      if (u < wt[j]) break;
      u -= wt[j];
    }
    ent = last;
    dir = mia ? (last & 1) : 0;
    return lo + (mia ? (last >> 1) : last);
  }
};

// The rules of one categorical attribute in one node. A rule is (S, d): S
// the left set (a non-empty proper subset of the m available levels that
// contains the lowest one, so that a partition is counted once), d the side
// of the missing rows (0 left, 1 right; only when the attribute has missing
// values). There are R = (2^(m-1) - 1) * (1 + miss) rules, held as a log.
//
// The weight of a rule is that of BartCuts, W = m(left) m(right) * P(the
// children stay leaves), where the prior that a child stays a leaf is 1 when
// it has no attribute left (a child is exhausted of this attribute when its
// side of the rule holds a single level).
//
// Tier 1 (m <= BART_CAT_EXACT_MAX): every rule is scored, and the rule is
// drawn in proportion to W, so a move is the one of BartCuts with R in place
// of the number of cuts.
//
// Tier 2 (more levels): the rules are too many to score. The levels are put
// in order by kappa = (residual sum) / (weight sum + s2 / tau), the
// posterior mean of the leaf value of the level, and the rules scored are the
// m - 1 cuts of that order (times the two directions). The proposal is the
// mixture
//   g(rho) = eps / R + (1 - eps) * [rho scored] * W(rho) / (sum of scored W),
// the prior rule with probability eps, so that g > 0 on every rule. The
// target prior stays uniform over all R rules; the Metropolis-Hastings
// ratios of the scored sampler carry W / (R g) in place of the average
// weight S / R.
struct BartCatRules {
  int v = 0, m = 0;
  bool miss = false;
  bool guided = false;
  bool any = false;               // some rule can be drawn / is valid
  BartSet A;
  std::vector<int> lev;           // available levels, ascending; lev[0] is the anchor
  std::vector<int> lcnt;          // by level: rows, weight, residual sum
  std::vector<double> lsw, lsr;
  int mcnt = 0;                   // rows with a missing value
  double msw = 0.0, msr = 0.0;
  int lvc = 0;                    // totals over the levels (without missing rows)
  double lvsw = 0.0, lvsr = 0.0;
  int cnt = 0;                    // node totals
  double sw = 0.0, sr = 0.0;
  int min_leaf = 1, depth = 0, navail = 0;
  double s2 = 1.0, tau = 1.0, lpn = 0.0;
  bool deeper = false;
  double logR = 0.0;
  int nent = 0;
  std::vector<double> lw;         // log weight of each entry
  std::vector<double> wt;         // exp(lw - mx); 0 for an invalid rule
  double wsum = 0.0, logsum = 0.0, mx = 0.0;
  std::vector<int> ord, pos;      // guided: levels (by index) in order of kappa, and its inverse
  std::vector<double> kap;
  std::vector<int> tc;            // exact: statistics of subsets of the non-anchor levels
  std::vector<double> tw, tr;

  // Log of the weight of a rule whose left side has statistics (cl, swl, srl)
  // and a levels; -inf when a side has fewer than min_leaf rows.
  double logw_from(int cl, double swl, double srl, int a) const {
    if (cl < min_leaf || cnt - cl < min_leaf)
      return -std::numeric_limits<double>::infinity();
    double r = bart_logm(swl, srl, s2, tau) + bart_logm(sw - swl, sr - srl, s2, tau);
    if (deeper) {
      if (navail > 1 || a > 1) r += lpn;
      if (navail > 1 || m - a > 1) r += lpn;
    }
    return r;
  }

  // Statistics of the left side of the rule (S, d).
  void left_stats(const BartSet& S, int d, int& cl, double& swl, double& srl) const {
    cl = 0;
    swl = 0.0;
    srl = 0.0;
    for (int j = 0; j < m; ++j) {
      if (!bset_has(S, lev[j])) continue;
      cl += lcnt[j];
      swl += lsw[j];
      srl += lsr[j];
    }
    if (miss && d == 0) {
      cl += mcnt;
      swl += msw;
      srl += msr;
    }
  }

  // Log weight of any rule, from the statistics of its levels.
  double logw(const BartSet& S, int d) const {
    int cl;
    double swl, srl;
    left_stats(S, d, cl, swl, srl);
    return logw_from(cl, swl, srl, bset_count(S));
  }

  // The histograms hcnt/hse/hsw are those of the pass (bins = level codes,
  // leaf a in slots 0 .., leaf b in 256 ..; missing rows in 255 and 511);
  // mua, mub the values of the leaves added back to their residuals.
  void setup(const BartData& D, const BartPar& P, const BartSet& A_, int v_,
             const int* hcnt, const double* hse, const double* hsw,
             double mua, double mub, int navail_, int depth_, double s2_) {
    v = v_;
    A = A_;
    miss = D.any_mia && D.mia[v];
    lev.clear();
    for (int l = 0; l <= D.ncut[v]; ++l)
      if (bset_has(A, l)) lev.push_back(l);
    m = (int)lev.size();
    lcnt.resize(m);
    lsw.resize(m);
    lsr.resize(m);
    lvc = 0;
    lvsw = 0.0;
    lvsr = 0.0;
    for (int j = 0; j < m; ++j) {
      const int l = lev[j];
      const int ca = hcnt[l], cb = hcnt[256 + l];
      const double wa = hsw ? hsw[l] : (double)ca;
      const double wb = hsw ? hsw[256 + l] : (double)cb;
      lcnt[j] = ca + cb;
      lsw[j] = wa + wb;
      lsr[j] = (hse[l] + mua * wa) + (hse[256 + l] + mub * wb);
      lvc += lcnt[j];
      lvsw += lsw[j];
      lvsr += lsr[j];
    }
    mcnt = 0;
    msw = 0.0;
    msr = 0.0;
    if (miss) {
      const int ma = hcnt[255], mb = hcnt[511];
      const double wma = hsw ? hsw[255] : (double)ma;
      const double wmb = hsw ? hsw[511] : (double)mb;
      mcnt = ma + mb;
      msw = wma + wmb;
      msr = (hse[255] + mua * wma) + (hse[511] + mub * wmb);
    }
    cnt = lvc + mcnt;
    sw = lvsw + msw;
    sr = lvsr + msr;
    min_leaf = P.min_leaf;
    navail = navail_;
    depth = depth_;
    s2 = s2_;
    tau = P.tau;
    deeper = depth + 1 < P.max_depth;
    lpn = deeper ? P.lnosplit[depth + 1] : 0.0;
    guided = m > BART_CAT_EXACT_MAX;
    logR = (m - 1) * 0.69314718055994530942 +
           std::log1p(-std::ldexp(1.0, -(m - 1))) + (miss ? 0.69314718055994530942 : 0.0);
    if (m < 2) {
      any = false;
      nent = 0;
      return;
    }
    if (guided) score_guided();
    else        score_exact();
  }

  // Shift the log weights by their maximum and sum.
  void finish_weights() {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    mx = neg_inf;
    for (int e = 0; e < nent; ++e) mx = std::max(mx, lw[e]);
    wt.assign(nent, 0.0);
    wsum = 0.0;
    logsum = neg_inf;
    if (mx > neg_inf) {
      for (int e = 0; e < nent; ++e) {
        if (lw[e] > neg_inf) {
          wt[e] = std::exp(lw[e] - mx);
          wsum += wt[e];
        }
      }
      logsum = mx + std::log(wsum);
    }
  }

  // Tier 1: every rule. Entry e = mask * (1 + miss) + d, mask in [0, 2^(m-1) - 2]
  // the non-anchor levels (lev[1 ..], bit j - 1) that go left.
  void score_exact() {
    const int nm = m - 1;
    const int nsub = 1 << nm;
    const int nd = miss ? 2 : 1;
    tc.assign(nsub, 0);
    tw.assign(nsub, 0.0);
    tr.assign(nsub, 0.0);
    for (int mask = 1; mask < nsub; ++mask) {
      int low = 0;
      while (!((mask >> low) & 1)) ++low;
      const int prev = mask & (mask - 1);
      tc[mask] = tc[prev] + lcnt[low + 1];
      tw[mask] = tw[prev] + lsw[low + 1];
      tr[mask] = tr[prev] + lsr[low + 1];
    }
    nent = (nsub - 1) * nd;
    lw.assign(nent, 0.0);
    for (int mask = 0; mask < nsub - 1; ++mask) {
      int pc = 0;
      for (int x = mask; x; x &= x - 1) ++pc;
      const int a = 1 + pc;
      for (int d = 0; d < nd; ++d) {
        int cl = lcnt[0] + tc[mask];
        double swl = lsw[0] + tw[mask], srl = lsr[0] + tr[mask];
        if (miss && d == 0) {
          cl += mcnt;
          swl += msw;
          srl += msr;
        }
        lw[mask * nd + d] = logw_from(cl, swl, srl, a);
      }
    }
    finish_weights();
    any = (mx > -std::numeric_limits<double>::infinity());
  }

  // The prefix of the first i levels of the order, as a set of level codes.
  BartSet prefix(int i) const {
    BartSet P = {{0, 0, 0, 0}};
    for (int t = 0; t < i; ++t) bset_add(P, lev[ord[t]]);
    return P;
  }

  // Tier 2: the m - 1 cuts of the order by kappa. Entry e = (i - 1) * (1 + miss) + d
  // for the prefix of length i; its left set is the prefix or its complement,
  // whichever holds the anchor.
  void score_guided() {
    kap.resize(m);
    const double ridge = s2 / tau;
    for (int j = 0; j < m; ++j) kap[j] = lsr[j] / (lsw[j] + ridge);
    ord.resize(m);
    for (int j = 0; j < m; ++j) ord[j] = j;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
      return kap[a] < kap[b] || (kap[a] == kap[b] && a < b);
    });
    pos.resize(m);
    for (int t = 0; t < m; ++t) pos[ord[t]] = t;
    const int nd = miss ? 2 : 1;
    nent = (m - 1) * nd;
    lw.assign(nent, 0.0);
    int cc = 0;
    double cw = 0.0, cr = 0.0;
    for (int i = 1; i < m; ++i) {
      const int j = ord[i - 1];
      cc += lcnt[j];
      cw += lsw[j];
      cr += lsr[j];
      const bool anchor_in = pos[0] < i;
      const int c0 = anchor_in ? cc : lvc - cc;
      const double w0 = anchor_in ? cw : lvsw - cw;
      const double r0 = anchor_in ? cr : lvsr - cr;
      const int a = anchor_in ? i : m - i;
      for (int d = 0; d < nd; ++d) {
        int cl = c0;
        double swl = w0, srl = r0;
        if (miss && d == 0) {
          cl += mcnt;
          swl += msw;
          srl += msr;
        }
        lw[(i - 1) * nd + d] = logw_from(cl, swl, srl, a);
      }
    }
    finish_weights();
    any = true;
  }

  // The rule of entry e.
  void entry_rule(int e, BartSet& S, int& d) const {
    const int nd = miss ? 2 : 1;
    d = miss ? (e & 1) : 0;
    const int q = e / nd;
    S = BartSet{{0, 0, 0, 0}};
    if (!guided) {
      bset_add(S, lev[0]);
      for (int j = 1; j < m; ++j)
        if ((q >> (j - 1)) & 1) bset_add(S, lev[j]);
    } else {
      const int i = q + 1;
      const BartSet Pi = prefix(i);
      if (pos[0] < i) {
        S = Pi;
      } else {
        for (int j = 0; j < m; ++j)
          if (!bset_has(Pi, lev[j])) bset_add(S, lev[j]);
      }
    }
  }

  // A rule from the prior: each non-anchor level goes left with probability
  // 1/2 (one 64-bit word per 64 levels, levels in ascending order), redrawn
  // when none stays right; the direction of the missing rows a fair coin.
  void draw_prior(BartRng& rng, BartSet& S, int& d) const {
    for (;;) {
      S = BartSet{{0, 0, 0, 0}};
      bset_add(S, lev[0]);
      int nleft = 0, used = 64;
      std::uint64_t word = 0;
      for (int j = 1; j < m; ++j) {
        if (used == 64) {
          word = rng.next();
          used = 0;
        }
        if ((word >> used) & 1ULL) {
          bset_add(S, lev[j]);
          ++nleft;
        }
        ++used;
      }
      if (nleft < m - 1) break;
    }
    d = miss ? rng.below(2) : 0;
  }

  // Draw a rule: tier 1 in proportion to W (requires `any`); tier 2 from g.
  void draw(BartRng& rng, BartSet& S, int& d) const {
    if (guided) {
      const double u = rng.unif();
      if (!(wsum > 0.0) || u < BART_CAT_EPS) {
        draw_prior(rng, S, d);
        return;
      }
      double x = rng.unif() * wsum;
      int last = 0;
      for (int e = 0; e < nent; ++e) {
        if (!(wt[e] > 0.0)) continue;
        last = e;
        if (x < wt[e]) break;
        x -= wt[e];
      }
      entry_rule(last, S, d);
      return;
    }
    double x = rng.unif() * wsum;
    int last = 0;
    for (int e = 0; e < nent; ++e) {
      if (!(wt[e] > 0.0)) continue;
      last = e;
      if (x < wt[e]) break;
      x -= wt[e];
    }
    entry_rule(last, S, d);
  }

  // Tier 2: the entry of rule (S, d), or -1 when it is not among those scored.
  int find_entry(const BartSet& S, int d) const {
    const int a = bset_count(S);
    int i = -1;
    if (bset_eq(prefix(a), S)) {
      i = a;
    } else {
      BartSet C = {{0, 0, 0, 0}};
      for (int j = 0; j < m; ++j)
        if (!bset_has(S, lev[j])) bset_add(C, lev[j]);
      if (bset_eq(prefix(m - a), C)) i = m - a;
    }
    if (i < 1 || i > m - 1) return -1;
    return (i - 1) * (miss ? 2 : 1) + (miss ? d : 0);
  }

  // Tier 2: log W(rho) and log g(rho) of any rule. A rule among those scored
  // takes both from its entry, so that they are consistent with the sum.
  void eval(const BartSet& S, int d, double& lw_out, double& lg_out) const {
    const int e = find_entry(S, d);
    lw_out = (e >= 0) ? lw[e] : logw(S, d);
    if (!(wsum > 0.0)) {
      lg_out = -logR;
      return;
    }
    double g = std::exp(std::log(BART_CAT_EPS) - logR);
    if (e >= 0) g += (1.0 - BART_CAT_EPS) * wt[e] / wsum;
    lg_out = std::log(g);
  }
};

struct BartWork {
  BartPool* pool = nullptr;                 // worker threads of the chain, or null
  std::vector<int> lo, hi;                  // available cuts by predictor
  std::vector<double> se;                   // leaf residual sums (4 per leaf)
  std::vector<int> cnt8;                    // classical proposals: counts and
  std::vector<double> sw8;                  // weights by leaf and side
  std::vector<int> h1cnt, h2cnt;            // histograms of the move
  std::vector<double> h1se, h1sw, h2se, h2sw;
  BartCuts cuts1, cuts2;
  BartCatRules cat1, cat2;                  // categorical attributes: the rules scored
  // Categorical attributes: the side of every row under the rule of the move
  // (0 left, 1 right), handed to the passes in place of a column and a cut.
  // Two buffers, because the residual update of the previous step still reads
  // its own side column during the pass that builds the next.
  std::vector<std::uint8_t> rcol[2];
  int rcur = 0;                             // the buffer the next rule is built in
  std::vector<int> leaves, grow_list, nog_list;
  // Unweighted data: 1 / (s2 + tau * c) and its square root for every row
  // count c = 0 .. n, for the current s2. Scoring a cut then needs no
  // division and no square root; the tables cost n of each per sweep, which
  // pays when a sweep scores more cuts than that.
  std::vector<double> invd, rsq;
  double tab_s2 = -1.0;
  bool use_tab = false;

  void tables(int n, double s2, double tau) {
    if (!use_tab || s2 == tab_s2) return;
    tab_s2 = s2;
    for (int c = 0; c <= n; ++c) {
      invd[c] = 1.0 / (s2 + tau * c);
      rsq[c] = std::sqrt(invd[c]);
    }
  }

  void init(const BartData& D) {
    lo.resize(D.p);
    hi.resize(D.p);
    if (D.any_cat) {
      rcol[0].assign(D.n, 0);
      rcol[1].assign(D.n, 0);
      rcur = 0;
    }
    // One histogram table of 516 slots per chunk of rows, a cache line or
    // more apart.
    const std::size_t nh = (std::size_t)BART_HIST_STRIDE * D.nchunk;
    h1se.assign(nh, 0.0);
    h1sw.assign(nh, 0.0);
    h1cnt.assign(nh, 0);
    h2se.assign(nh, 0.0);
    h2sw.assign(nh, 0.0);
    h2cnt.assign(nh, 0);
  }
  void init_tables(const BartData& D, int ntree) {
    use_tab = (D.w == nullptr) && (D.n <= 40 * ntree);
    if (use_tab) {
      invd.assign(D.n + 1, 0.0);
      rsq.assign(D.n + 1, 0.0);
    }
  }
};

// Draw a leaf value from its conditional posterior.
inline double bart_draw_mu(double sw, double sr, double s2, double tau,
                           BartRng& rng) {
  const double d = s2 + tau * sw;
  return tau * sr / d + std::sqrt(s2 * tau / d) * rng.norm();
}

// The side of every row under a rule (S, d) on categorical attribute v, in
// the buffer of the next rule: 0 for a level of S, 1 for any other, d for a
// missing value. The caller hands it to the passes with cut 0 and, when the
// rule is accepted, keeps it as the pending update and flips W.rcur.
inline const std::uint8_t* bart_side_col(const BartData& D, BartWork& W,
                                         const BartSet& S, int d, int v) {
  std::uint8_t side[256];
  for (int l = 0; l < 255; ++l) side[l] = bset_has(S, l) ? 0 : 1;
  side[255] = (std::uint8_t)d;
  std::uint8_t* out = W.rcol[W.rcur].data();
  const std::uint8_t* xv = D.col(v);
  bart_for_chunks(D, W.pool, [&](int c) {
    for (int i = D.cb[c]; i < D.cb[c + 1]; ++i) out[i] = side[xv[i]];
  });
  return out;
}

// --------------------------------------------- Metropolis-Hastings step ----

struct BartAccept {
  long grow_try = 0, grow_acc = 0, prune_try = 0, prune_acc = 0,
       change_try = 0, change_acc = 0, switch_try = 0, switch_acc = 0;
};

// The residual update a tree owes after its step: every row's residual
// changes by (old leaf value - new leaf value), and the rows of the leaves a
// move touched get new leaf ids. It is applied during the pass over the rows
// that the next tree makes anyway, so a tree costs one pass, not two.
//
// Both are table look-ups by (old leaf id, side), where side says whether
// the row lies right of the rule of the move, so that the loop over the rows
// has no branch that depends on the data.
struct BartPending {
  bool active = false;
  bool relabel = false;            // a move was accepted: leaf ids change
  std::uint16_t* leaf = nullptr;   // leaf ids of the tree that owes the update
  std::vector<double> d2;          // old - new value, by 2 * old id + side
  std::vector<std::uint16_t> nid;  // new leaf id, by 2 * old id + side
  const std::uint8_t* xv = nullptr;   // rule of the move (relabel only)
  int cut = 255;
};

// Apply a pending update on its own (end of a sweep).
void bart_flush(const BartData& D, BartPool* pool, BartPending& pd,
                std::vector<double>& e) {
  if (!pd.active) return;
  std::uint16_t* pl = pd.leaf;
  const double* d2 = pd.d2.data();
  double* ep = e.data();
  if (pd.relabel) {
    const std::uint16_t* nid = pd.nid.data();
    const std::uint8_t* pxv = pd.xv;
    const int pcut = pd.cut;
    bart_for_chunks(D, pool, [&](int c) {
      for (int i = D.cb[c]; i < D.cb[c + 1]; ++i) {
        const int idx = ((int)pl[i] << 1) | (int)(pxv[i] > pcut);
        ep[i] += d2[idx];
        pl[i] = nid[idx];
      }
    });
  } else {
    bart_for_chunks(D, pool, [&](int c) {
      for (int i = D.cb[c]; i < D.cb[c + 1]; ++i) ep[i] += d2[(int)pl[i] << 1];
    });
  }
  pd.active = false;
}

// The pass over the rows of one tree step. It applies the pending update of
// the previous tree (PEND: 0 none, 1 values only, 2 values and leaf ids),
// then accumulates the weighted residual sum of every leaf of this tree, and
// (HIST >= 1) the histogram over the bins of predictor xv1 of the rows of
// leaves a and b: weighted residual sum, row count and (WEIGHTED) weight sum
// per bin. HIST == 2 does the same for a second predictor xv2.
//
// Leaf table index: leaf * 4 + row mod 4 (four partial sums, so consecutive
// rows of one leaf do not wait on each other). Histogram index: the bin for
// a row of leaf a, 256 + bin for a row of leaf b, and 512 + row mod 4 for
// any other row, so the loop has no branch that depends on the data.
template <int PEND, bool WEIGHTED, int HIST>
inline void bart_pass(const BartData& D, int r0, int r1, BartPending& pd,
                      double* ep, const std::uint16_t* leaf, double* se4,
                      int a, int b,
                      const std::uint8_t* xv1, double* h1se, int* h1cnt, double* h1sw,
                      const std::uint8_t* xv2, double* h2se, int* h2cnt, double* h2sw) {
  std::uint16_t* pl = pd.leaf;
  const double* d2 = pd.d2.data();
  const std::uint16_t* nid = pd.nid.data();
  const std::uint8_t* pxv = pd.xv;
  const int pcut = pd.cut;
  const double* w = D.w;
  // Written four rows at a time; the slots and the order of the additions
  // are those of a row-by-row loop.
#define BART_HIST_ROW(I, Q)                                                    \
  do {                                                                         \
    if (PEND == 2) {                                                           \
      const int pidx = ((int)pl[I] << 1) | (int)(pxv[I] > pcut);               \
      ep[I] += d2[pidx];                                                       \
      pl[I] = nid[pidx];                                                       \
    } else if (PEND == 1) {                                                    \
      ep[I] += d2[(int)pl[I] << 1];                                            \
    }                                                                          \
    const int l = leaf[I];                                                     \
    const double wi = WEIGHTED ? w[I] : 1.0;                                   \
    const double we = WEIGHTED ? wi * ep[I] : ep[I];                           \
    se4[(l << 2) | (Q)] += we;                                                 \
    if (HIST >= 1) {                                                           \
      /* Slot: bin (+256 for leaf b) for a watched row, 512 + q otherwise, */  \
      /* chosen with a mask and not a branch.                              */  \
      const int isb = (int)(l == b);                                           \
      const int mask = -((int)(l == a) | isb);                                 \
      const int base = (isb << 8);                                             \
      const int other = 512 + (Q);                                             \
      const int s1 = ((base + (int)xv1[I]) & mask) | (other & ~mask);          \
      h1se[s1] += we;                                                          \
      ++h1cnt[s1];                                                             \
      if (WEIGHTED) h1sw[s1] += wi;                                            \
      if (HIST == 2) {                                                         \
        const int s2 = ((base + (int)xv2[I]) & mask) | (other & ~mask);        \
        h2se[s2] += we;                                                        \
        ++h2cnt[s2];                                                           \
        if (WEIGHTED) h2sw[s2] += wi;                                          \
      }                                                                        \
    }                                                                          \
  } while (0)
  int i = r0;
  for (; i + 3 < r1; i += 4) {
    BART_HIST_ROW(i, 0);
    BART_HIST_ROW(i + 1, 1);
    BART_HIST_ROW(i + 2, 2);
    BART_HIST_ROW(i + 3, 3);
  }
  for (; i < r1; ++i) BART_HIST_ROW(i, i & 3);
#undef BART_HIST_ROW
}

// One Metropolis-Hastings update of tree t with likelihood-drawn cuts, then
// new leaf values; the residual update is left in `pd` for the next pass.
//
// Moves. In every move the cut point is not proposed blindly: the pass
// builds the histogram of the node's rows over the bins of the predictor,
// every cut of that predictor is scored (BartCuts), and the cut is drawn in
// proportion to its weight w(c). Writing S(v) for the sum of the weights of
// predictor v in the node and C(v) for its number of cut points, the average
// weight S(v) / C(v) is the marginal likelihood of "split on v" with the cut
// integrated out over its uniform prior.
//
//   grow    a growable leaf (uniform) on a predictor v (uniform among those
//           with a cut left); accepted with probability
//             [P(prune T') G(T)] / [P(grow T) W(T')] * odds(d)
//               * [S(v) / C(v)] / m(leaf),
//           odds(d) the prior odds of a split at depth d, G the number of
//           growable leaves, W the number of parents of two leaves.
//   prune   a parent of two leaves (uniform); the reciprocal, with S(v)
//           taken over the rows of the two leaves.
//   cut     redraw the cut of a parent of two leaves from its full
//           conditional (a Gibbs step: always accepted).
//   switch  give a parent of two leaves another predictor v' (uniform) and
//           a cut drawn as above; accepted with probability
//             [S(v') / C(v')] / [S(v) / C(v)].
//
// Missing values. For a predictor with missing values a rule is a cut and a
// direction for the missing rows, and C(v) is the number of such rules,
// twice the number of cuts: the prior of a rule is uniform over them, S(v)
// is the sum of the weights of all of them, and C(v) in the ratios above is
// that count. Nothing else changes: the weight of a rule has the same form
// with the missing rows on the side the direction names, and the prior that
// the children stay leaves depends on the cut alone.
void bart_mh_tree_scored(const BartData& D, const BartPar& P, BartTree& t,
                  BartState& S, BartRng& rng, BartWork& W, BartAccept& acc,
                  BartPending& pd) {
  std::vector<double>& e = S.e;
  const double s2 = S.s2, tau = P.tau;
  const int nn = (int)t.nd.size();
  BartPool* pool = W.pool;

  // ---- Leaves, growable leaves, parents of two leaves -------------------
  W.leaves.clear();
  W.grow_list.clear();
  W.nog_list.clear();
  for (int k = 0; k < nn; ++k) {
    if (!t.in_use(k)) continue;
    if (t.nd[k].left < 0) {
      W.leaves.push_back(k);
      if (bart_growable(t.nd[k], P)) W.grow_list.push_back(k);
    } else if (t.is_nog(k)) {
      W.nog_list.push_back(k);
    }
  }
  const int nG = (int)W.grow_list.size(), nW = (int)W.nog_list.size();
  const bool root_only = (nW == 0);

  // ---- Choose the move ---------------------------------------------------
  // 1 grow, 2 prune, 3 cut, 4 switch, 0 none.
  int move = 0;
  if (root_only) {
    if (nG > 0) move = 1;
  } else {
    const double u = rng.unif();
    if (u < P.p_grow)                          move = (nG > 0) ? 1 : 0;
    else if (u < P.p_grow + P.p_prune)         move = 2;
    else if (u < P.p_grow + P.p_prune + P.p_cut) move = 3;
    else                                       move = 4;
  }

  // The node, its predictor(s) and their available cuts [lo, hi).
  int node = -1, lc = -1, rc = -1, navail = 0;
  int v1 = 0, lo1 = 0, hi1 = 0;   // predictor whose cuts are scored
  int v2 = 0, lo2 = 0, hi2 = 0;   // switch: the proposed predictor
  if (move == 1) {
    node = W.grow_list[rng.below(nG)];
  } else if (move != 0) {
    node = W.nog_list[rng.below(nW)];
    lc = t.nd[node].left;
    rc = t.nd[node].right;
  }
  if (move != 0) {
    navail = t.nd[node].navail;
    if (move == 1) {
      v1 = bart_pick_var(D, t, node, navail, rng.below(navail), W.lo, W.hi, lo1, hi1);
    } else {
      v1 = t.nd[node].var;
      bart_var_range(D, t, node, v1, lo1, hi1);
      if (move == 4) {
        v2 = bart_pick_var(D, t, node, navail, rng.below(navail), W.lo, W.hi, lo2, hi2);
        if (v2 == v1) move = 3;   // the same predictor: a cut move
      }
    }
  }

  // Categorical attributes among the predictors scored.
  const bool cat1 = D.any_cat && move != 0 && D.cat[v1];
  const bool cat2 = D.any_cat && move == 4 && D.cat[v2];
  const bool catmove = cat1 || cat2;
  // Histogram range: the bins of a categorical attribute are its level codes.
  const int hlo1 = cat1 ? 0 : lo1, hhi1 = cat1 ? D.ncut[v1] : hi1;
  const int hlo2 = cat2 ? 0 : lo2, hhi2 = cat2 ? D.ncut[v2] : hi2;

  // Rules of the predictors scored: cuts, times two with a direction.
  const int R1 = (hi1 - lo1) * D.rules_per_cut(v1);
  const int R2 = (hi2 - lo2) * D.rules_per_cut(v2);
  const bool mia1 = D.any_mia && D.mia[v1];
  const bool mia2 = D.any_mia && D.mia[v2];

  // ---- The pass ------------------------------------------------------------
  // Each chunk of rows fills its own tables; they are added in chunk order.
  // The tables of two chunks are kept at least a cache line apart, so the
  // threads that fill them do not share one.
  const std::size_t nse = (std::size_t)4 * nn;
  const std::size_t sse_stride = (D.nchunk == 1) ? nse : ((nse + 7) / 8 + 1) * 8;
  W.se.assign((std::size_t)D.nchunk * sse_stride, 0.0);
  const int hist = (move == 0) ? 0 : (move == 4 ? 2 : 1);
  // Clear the histogram slots the rows of the node can fall in (bins lo ..
  // hi of each of the two leaves) and the four slots of the other rows.
  auto clear_hist = [&](std::vector<double>& hse, std::vector<int>& hcnt,
                        std::vector<double>& hsw, int lo, int hi, bool mia) {
    for (int c = 0; c < D.nchunk; ++c) {
      const std::size_t at = (std::size_t)c * BART_HIST_STRIDE;
      for (int off = 0; off <= 256; off += 256) {
        std::fill(hse.begin() + at + off + lo, hse.begin() + at + off + hi + 1, 0.0);
        std::fill(hcnt.begin() + at + off + lo, hcnt.begin() + at + off + hi + 1, 0);
        if (D.w)
          std::fill(hsw.begin() + at + off + lo, hsw.begin() + at + off + hi + 1, 0.0);
        if (mia) {   // the slot of a missing value
          hse[at + off + 255] = 0.0;
          hcnt[at + off + 255] = 0;
          if (D.w) hsw[at + off + 255] = 0.0;
        }
      }
      std::fill(hse.begin() + at + 512, hse.begin() + at + 516, 0.0);
      std::fill(hcnt.begin() + at + 512, hcnt.begin() + at + 516, 0);
      if (D.w) std::fill(hsw.begin() + at + 512, hsw.begin() + at + 516, 0.0);
    }
  };
  // Add the tables of chunks 1 .. nchunk - 1 into those of chunk 0.
  auto merge_hist = [&](std::vector<double>& hse, std::vector<int>& hcnt,
                        std::vector<double>& hsw, int lo, int hi, bool mia) {
    for (int c = 1; c < D.nchunk; ++c) {
      const std::size_t at = (std::size_t)c * BART_HIST_STRIDE;
      for (int off = 0; off <= 256; off += 256) {
        for (int k = off + lo; k <= off + hi; ++k) {
          hse[k] += hse[at + k];
          hcnt[k] += hcnt[at + k];
          if (D.w) hsw[k] += hsw[at + k];
        }
        if (mia) {
          const int k = off + 255;
          hse[k] += hse[at + k];
          hcnt[k] += hcnt[at + k];
          if (D.w) hsw[k] += hsw[at + k];
        }
      }
    }
  };
  if (hist >= 1) clear_hist(W.h1se, W.h1cnt, W.h1sw, hlo1, hhi1, mia1);
  if (hist == 2) clear_hist(W.h2se, W.h2cnt, W.h2sw, hlo2, hhi2, mia2);
  {
    const int a = (move == 1) ? node : lc;
    const int b = (move == 1) ? -1 : rc;
    const std::uint16_t* leaf = t.leaf.data();
    const int pend = pd.active ? (pd.relabel ? 2 : 1) : 0;
    double* ep = e.data();
    const std::uint8_t* x1 = D.col(v1);
    const std::uint8_t* x2 = D.col(v2);
    const bool weighted = (D.w != nullptr);
    bart_for_chunks(D, pool, [&](int c) {
      const int r0 = D.cb[c], r1 = D.cb[c + 1];
      const std::size_t at = (std::size_t)c * BART_HIST_STRIDE;
      double* se4 = W.se.data() + (std::size_t)c * sse_stride;
      double* a1 = W.h1se.data() + at;
      int* c1 = W.h1cnt.data() + at;
      double* w1 = W.h1sw.data() + at;
      double* a2 = W.h2se.data() + at;
      int* c2 = W.h2cnt.data() + at;
      double* w2 = W.h2sw.data() + at;
#define BART_PASS(PE, WE, HI) \
      bart_pass<PE, WE, HI>(D, r0, r1, pd, ep, leaf, se4, a, b, x1, a1, c1, w1, x2, a2, c2, w2)
#define BART_PASS_H(PE, WE) \
      do { if (hist == 2) BART_PASS(PE, WE, 2); else if (hist == 1) BART_PASS(PE, WE, 1); \
           else BART_PASS(PE, WE, 0); } while (0)
      if (weighted) {
        if (pend == 2)      BART_PASS_H(2, true);
        else if (pend == 1) BART_PASS_H(1, true);
        else                BART_PASS_H(0, true);
      } else {
        if (pend == 2)      BART_PASS_H(2, false);
        else if (pend == 1) BART_PASS_H(1, false);
        else                BART_PASS_H(0, false);
      }
#undef BART_PASS_H
#undef BART_PASS
    });
    pd.active = false;
    for (int c = 1; c < D.nchunk; ++c) {
      const double* q = W.se.data() + (std::size_t)c * sse_stride;
      for (std::size_t k = 0; k < nse; ++k) W.se[k] += q[k];
    }
    if (hist >= 1) merge_hist(W.h1se, W.h1cnt, W.h1sw, hlo1, hhi1, mia1);
    if (hist == 2) merge_hist(W.h2se, W.h2cnt, W.h2sw, hlo2, hhi2, mia2);
  }
  const double* se4 = W.se.data();
  // Residual sum of leaf k with this tree taken out of the fit.
  auto leaf_sr = [&](int k) {
    const double* q = se4 + ((std::size_t)k << 2);
    return ((q[0] + q[1]) + (q[2] + q[3])) + t.nd[k].mu * t.nd[k].sw;
  };

  // ---- Score the cuts; accept or reject ----------------------------------
  const double* hsw1 = D.w ? W.h1sw.data() : nullptr;
  const double* hsw2 = D.w ? W.h2sw.data() : nullptr;
  W.tables(D.n, s2, tau);
  const double* invd = W.use_tab ? W.invd.data() : nullptr;
  const double* rsq = W.use_tab ? W.rsq.data() : nullptr;
  bool accept = false;
  int var = v1, cut = 0, dir = 0, ent = 0;
  const BartCuts* used = &W.cuts1;   // the scored cuts of the accepted rule
  // Score the rules of a predictor (with directions when it has missing
  // values).
  auto score_cuts = [&](BartCuts& C, bool mia, const std::vector<int>& hc,
                        const std::vector<double>& hs, const double* hw,
                        double mua, double mub, int lo, int hi, int dep) {
    if (mia) C.score_mia(P, hc.data(), hs.data(), hw, mua, mub, lo, hi, navail, dep, s2, invd, rsq);
    else     C.score(P, hc.data(), hs.data(), hw, mua, mub, lo, hi, navail, dep, s2, invd, rsq);
  };
  // Categorical attribute(s) in the move: the rules are scored by BartCatRules
  // (see there) and the rule drawn is a left set.
  bool newcat = false;                    // the accepted rule is on a categorical attribute
  BartSet nset = {{0, 0, 0, 0}};          // ... its left set
  const BartCatRules* usedc = nullptr;
  if (catmove) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    auto cat_setup = [&](BartCatRules& C, int v, const std::vector<int>& hc,
                         const std::vector<double>& hs, const double* hw,
                         double mua, double mub, int dep) {
      BartSet A;
      bart_cat_levels(D, t, node, v, A);
      C.setup(D, P, A, v, hc.data(), hs.data(), hw, mua, mub, navail, dep, s2);
    };
    if (move == 1) {
      ++acc.grow_try;
      const BartNode& x = t.nd[node];
      const int d = x.depth;
      BartCatRules& C = W.cat1;
      cat_setup(C, v1, W.h1cnt, W.h1se, hsw1, x.mu, 0.0, d);
      if (C.any) {
        const int par = x.parent;
        const int nW_new = nW + 1 - ((par >= 0 && t.is_nog(par)) ? 1 : 0);
        const double p_fwd = root_only ? 1.0 : P.p_grow;
        double la = std::log(P.p_prune) - std::log((double)nW_new) -
                    std::log(p_fwd) + std::log((double)nG);
        la += P.lsplit[d] - P.lnosplit[d];
        // Tier 1: the average weight of a rule, S / R. Tier 2: the rule is
        // drawn first, from g, and its own W / (R g) takes the place of that.
        BartSet rS = {{0, 0, 0, 0}};
        int rd = 0;
        bool ok = true;
        double lterm;
        if (C.guided) {
          C.draw(rng, rS, rd);
          double lw, lg;
          C.eval(rS, rd, lw, lg);
          ok = lw > neg_inf;
          lterm = lw - C.logR - lg;
        } else {
          lterm = C.logsum - C.logR;
        }
        if (ok) {
          la += lterm - bart_logm(x.sw, leaf_sr(node), s2, tau);
          accept = std::log(rng.unif()) < la;
          if (accept) {
            if (!C.guided) C.draw(rng, rS, rd);
            newcat = true;
            nset = rS;
            dir = rd;
            usedc = &C;
          }
        }
      }
    } else if (move == 2) {
      ++acc.prune_try;
      const BartNode& x = t.nd[node];
      const BartNode& L = t.nd[lc];
      const BartNode& R = t.nd[rc];
      const int d = x.depth;
      BartCatRules& C = W.cat1;
      cat_setup(C, v1, W.h1cnt, W.h1se, hsw1, L.mu, R.mu, d);
      const int nG_new = nG - (bart_growable(L, P) ? 1 : 0) -
                         (bart_growable(R, P) ? 1 : 0) + 1;
      const bool root_after = (x.parent < 0);
      const double p_rev = root_after ? 1.0 : P.p_grow;
      double la = std::log(p_rev) - std::log((double)nG_new) -
                  std::log(P.p_prune) + std::log((double)nW);
      la += P.lnosplit[d] - P.lsplit[d];
      const double lm = bart_logm(L.sw + R.sw, leaf_sr(lc) + leaf_sr(rc), s2, tau);
      if (!C.guided) {
        accept = C.any && std::log(rng.unif()) < la + lm + C.logR - C.logsum;
      } else {
        // The reverse grow would draw the current rule from g on these rows.
        double lw, lg;
        C.eval(t.cs[node], x.mdir, lw, lg);
        accept = std::log(rng.unif()) < la + lm + C.logR + lg - lw;
      }
    } else if (move == 3) {
      ++acc.change_try;
      BartCatRules& C = W.cat1;
      cat_setup(C, v1, W.h1cnt, W.h1se, hsw1, t.nd[lc].mu, t.nd[rc].mu,
                t.nd[node].depth);
      if (C.any) {
        BartSet rS = {{0, 0, 0, 0}};
        int rd = 0;
        C.draw(rng, rS, rd);
        // Nothing to do when the rule drawn is the current one.
        const bool same = bset_eq(rS, t.cs[node]) && rd == t.nd[node].mdir;
        if (same) {
          ++acc.change_acc;
        } else if (!C.guided) {
          accept = true;
        } else {
          double lw1, lg1, lw0, lg0;
          C.eval(rS, rd, lw1, lg1);
          if (lw1 > neg_inf) {
            C.eval(t.cs[node], t.nd[node].mdir, lw0, lg0);
            accept = std::log(rng.unif()) < (lw1 - lg1) - (lw0 - lg0);
          }
        }
        if (accept) {
          newcat = true;
          nset = rS;
          dir = rd;
          usedc = &C;
        }
      }
    } else if (move == 4) {
      ++acc.switch_try;
      const int d = t.nd[node].depth;
      bool ok1, ok2;
      if (cat1) {
        cat_setup(W.cat1, v1, W.h1cnt, W.h1se, hsw1, t.nd[lc].mu, t.nd[rc].mu, d);
        ok1 = W.cat1.any;
      } else {
        score_cuts(W.cuts1, mia1, W.h1cnt, W.h1se, hsw1, t.nd[lc].mu,
                   t.nd[rc].mu, lo1, hi1, d);
        ok1 = W.cuts1.any;
      }
      if (cat2) {
        cat_setup(W.cat2, v2, W.h2cnt, W.h2se, hsw2, t.nd[lc].mu, t.nd[rc].mu, d);
        ok2 = W.cat2.any;
      } else {
        score_cuts(W.cuts2, mia2, W.h2cnt, W.h2se, hsw2, t.nd[lc].mu,
                   t.nd[rc].mu, lo2, hi2, d);
        ok2 = W.cuts2.any;
      }
      if (ok1 && ok2) {
        // log of [average weight of a rule of the predictor] for each side:
        // S / R, or W(rho) / (R g(rho)) for a rule of a guided attribute (the
        // current rule for the old predictor, the rule drawn for the new one).
        double t1, t2;
        bool ok = true;
        BartSet rS2 = {{0, 0, 0, 0}};
        int rd2 = 0;
        bool drawn2 = false;
        if (cat1) {
          if (W.cat1.guided) {
            double lw, lg;
            W.cat1.eval(t.cs[node], t.nd[node].mdir, lw, lg);
            t1 = lw - lg - W.cat1.logR;
          } else {
            t1 = W.cat1.logsum - W.cat1.logR;
          }
        } else {
          t1 = W.cuts1.logsum - std::log((double)R1);
        }
        if (cat2) {
          if (W.cat2.guided) {
            W.cat2.draw(rng, rS2, rd2);
            drawn2 = true;
            double lw, lg;
            W.cat2.eval(rS2, rd2, lw, lg);
            ok = lw > neg_inf;
            t2 = lw - lg - W.cat2.logR;
          } else {
            t2 = W.cat2.logsum - W.cat2.logR;
          }
        } else {
          t2 = W.cuts2.logsum - std::log((double)R2);
        }
        if (ok) {
          accept = std::log(rng.unif()) < t2 - t1;
          if (accept) {
            var = v2;
            if (cat2) {
              if (!drawn2) W.cat2.draw(rng, rS2, rd2);
              newcat = true;
              nset = rS2;
              dir = rd2;
              usedc = &W.cat2;
            } else {
              cut = W.cuts2.draw(rng, dir, ent);
              used = &W.cuts2;
            }
          }
        }
      }
    }
  } else if (move == 1) {
    ++acc.grow_try;
    const BartNode& x = t.nd[node];
    const int d = x.depth;
    score_cuts(W.cuts1, mia1, W.h1cnt, W.h1se, hsw1, x.mu, 0.0, lo1, hi1, d);
    if (W.cuts1.any) {
      const int par = x.parent;
      const int nW_new = nW + 1 - ((par >= 0 && t.is_nog(par)) ? 1 : 0);
      const double p_fwd = root_only ? 1.0 : P.p_grow;
      double la = std::log(P.p_prune) - std::log((double)nW_new) -
                  std::log(p_fwd) + std::log((double)nG);
      la += P.lsplit[d] - P.lnosplit[d];
      la += W.cuts1.logsum - std::log((double)R1) -
            bart_logm(x.sw, leaf_sr(node), s2, tau);
      accept = std::log(rng.unif()) < la;
      if (accept) cut = W.cuts1.draw(rng, dir, ent);
    }
  } else if (move == 2) {
    ++acc.prune_try;
    const BartNode& x = t.nd[node];
    const BartNode& L = t.nd[lc];
    const BartNode& R = t.nd[rc];
    const int d = x.depth;
    score_cuts(W.cuts1, mia1, W.h1cnt, W.h1se, hsw1, L.mu, R.mu, lo1, hi1, d);
    // After the move the node is a growable leaf, and the tree may be a
    // single root.
    const int nG_new = nG - (bart_growable(L, P) ? 1 : 0) -
                       (bart_growable(R, P) ? 1 : 0) + 1;
    const bool root_after = (x.parent < 0);
    const double p_rev = root_after ? 1.0 : P.p_grow;
    double la = std::log(p_rev) - std::log((double)nG_new) -
                std::log(P.p_prune) + std::log((double)nW);
    la += P.lnosplit[d] - P.lsplit[d];
    la += bart_logm(L.sw + R.sw, leaf_sr(lc) + leaf_sr(rc), s2, tau) +
          std::log((double)R1) - W.cuts1.logsum;
    accept = W.cuts1.any && std::log(rng.unif()) < la;
  } else if (move == 3) {
    ++acc.change_try;
    score_cuts(W.cuts1, mia1, W.h1cnt, W.h1se, hsw1, t.nd[lc].mu,
               t.nd[rc].mu, lo1, hi1, t.nd[node].depth);
    if (W.cuts1.any) {
      cut = W.cuts1.draw(rng, dir, ent);
      // Nothing to do when the rule drawn is the current one.
      accept = (cut != t.nd[node].cut || dir != t.nd[node].mdir);
      if (!accept) ++acc.change_acc;
    }
  } else if (move == 4) {
    ++acc.switch_try;
    const int d = t.nd[node].depth;
    score_cuts(W.cuts1, mia1, W.h1cnt, W.h1se, hsw1, t.nd[lc].mu,
               t.nd[rc].mu, lo1, hi1, d);
    score_cuts(W.cuts2, mia2, W.h2cnt, W.h2se, hsw2, t.nd[lc].mu,
               t.nd[rc].mu, lo2, hi2, d);
    if (W.cuts1.any && W.cuts2.any) {
      const double la = (W.cuts2.logsum - std::log((double)R2)) -
                        (W.cuts1.logsum - std::log((double)R1));
      accept = std::log(rng.unif()) < la;
      if (accept) {
        var = v2;
        cut = W.cuts2.draw(rng, dir, ent);
        used = &W.cuts2;
      }
    }
  }

  // Statistics of the two children under the accepted rule.
  int c_l = 0, c_r = 0, nav_l = 0, nav_r = 0;
  double sw_l = 0.0, sr_l = 0.0, sw_r = 0.0, sr_r = 0.0;
  if (accept && move != 2) {
    if (newcat) {
      const BartCatRules& C = *usedc;
      C.left_stats(nset, dir, c_l, sw_l, sr_l);
      c_r = C.cnt - c_l;
      sw_r = C.sw - sw_l;
      sr_r = C.sr - sr_l;
      const int a = bset_count(nset);
      nav_l = navail - (a == 1 ? 1 : 0);
      nav_r = navail - (C.m - a == 1 ? 1 : 0);
    } else {
      const BartCuts& C = *used;
      const int j = ent;
      c_l = C.cl[j];
      sw_l = C.swl[j];
      sr_l = C.srl[j];
      c_r = C.cnt - c_l;
      sw_r = C.sw - sw_l;
      sr_r = C.sr - sr_l;
      nav_l = navail - (cut == C.lo ? 1 : 0);
      nav_r = navail - (cut + 1 == C.hi ? 1 : 0);
    }
  }

  // A grow needs two free node slots.
  int nl = -1, nr = -1;
  if (accept && move == 1) {
    nl = t.alloc();
    nr = t.alloc();
    if (nl < 0 || nr < 0) {
      if (nl >= 0) t.release(nl);
      accept = false;
    }
  }

  // ---- New leaf values; the residual update is left pending -------------
  // d2[2k + side] = old value - new value for a row of old leaf k on that
  // side of the rule of the move; nid[2k + side] = its new leaf id.
  pd.active = true;
  pd.relabel = accept;
  pd.leaf = t.leaf.data();
  pd.xv = D.col(0);
  pd.cut = 255;
  pd.d2.assign((std::size_t)2 * nn, 0.0);
  if (accept) {
    pd.nid.resize((std::size_t)2 * nn);
    for (int k = 0; k < nn; ++k) pd.nid[2 * k] = pd.nid[2 * k + 1] = (std::uint16_t)k;
  }
  for (int k : W.leaves) {
    if (accept && (k == node || k == lc || k == rc)) continue;
    BartNode& x = t.nd[k];
    const double mu = bart_draw_mu(x.sw, leaf_sr(k), s2, tau, rng);
    pd.d2[2 * k] = pd.d2[2 * k + 1] = x.mu - mu;
    x.mu = mu;
  }
  if (!accept) return;

  if (move == 1) {
    ++acc.grow_acc;
    const double mu_old = t.nd[node].mu;
    const int d = t.nd[node].depth;
    t.nd[node].left = nl;
    t.nd[node].right = nr;
    t.nd[node].var = var;
    t.nd[node].cut = cut;
    t.nd[node].mdir = dir;
    if (newcat) t.cs[node] = nset;
    ++S.varcount[var];
    BartNode& L = t.nd[nl];
    BartNode& R = t.nd[nr];
    L.parent = R.parent = node;
    L.depth = R.depth = d + 1;
    L.navail = nav_l;
    R.navail = nav_r;
    L.cnt = c_l;
    L.sw = sw_l;
    R.cnt = c_r;
    R.sw = sw_r;
    L.mu = bart_draw_mu(sw_l, sr_l, s2, tau, rng);
    R.mu = bart_draw_mu(sw_r, sr_r, s2, tau, rng);
    if (newcat) {
      pd.xv = bart_side_col(D, W, nset, dir, var);
      pd.cut = 0;
      W.rcur ^= 1;
    } else {
      pd.xv = D.col(var, dir);
      pd.cut = cut;
    }
    pd.nid[2 * node] = (std::uint16_t)nl;
    pd.nid[2 * node + 1] = (std::uint16_t)nr;
    pd.d2[2 * node] = mu_old - L.mu;
    pd.d2[2 * node + 1] = mu_old - R.mu;
  } else if (move == 2) {
    ++acc.prune_acc;
    BartNode& x = t.nd[node];
    const double mu_l = t.nd[lc].mu, mu_r = t.nd[rc].mu;
    const double sw = t.nd[lc].sw + t.nd[rc].sw;
    const double sr = leaf_sr(lc) + leaf_sr(rc);
    --S.varcount[x.var];
    x.cnt = t.nd[lc].cnt + t.nd[rc].cnt;
    x.sw = sw;
    x.left = x.right = -1;
    x.var = -1;
    x.cut = 0;
    x.mdir = 0;
    x.mu = bart_draw_mu(sw, sr, s2, tau, rng);
    t.release(lc);
    t.release(rc);
    pd.nid[2 * lc] = pd.nid[2 * lc + 1] = (std::uint16_t)node;
    pd.nid[2 * rc] = pd.nid[2 * rc + 1] = (std::uint16_t)node;
    pd.d2[2 * lc] = pd.d2[2 * lc + 1] = mu_l - x.mu;
    pd.d2[2 * rc] = pd.d2[2 * rc + 1] = mu_r - x.mu;
  } else {
    if (move == 3) ++acc.change_acc;
    else           ++acc.switch_acc;
    BartNode& x = t.nd[node];
    BartNode& L = t.nd[lc];
    BartNode& R = t.nd[rc];
    const double mu_l = L.mu, mu_r = R.mu;
    --S.varcount[x.var];
    x.var = var;
    x.cut = cut;
    x.mdir = dir;
    if (newcat) t.cs[node] = nset;
    ++S.varcount[var];
    L.navail = nav_l;
    R.navail = nav_r;
    L.cnt = c_l;
    L.sw = sw_l;
    R.cnt = c_r;
    R.sw = sw_r;
    L.mu = bart_draw_mu(sw_l, sr_l, s2, tau, rng);
    R.mu = bart_draw_mu(sw_r, sr_r, s2, tau, rng);
    if (newcat) {
      pd.xv = bart_side_col(D, W, nset, dir, var);
      pd.cut = 0;
      W.rcur ^= 1;
    } else {
      pd.xv = D.col(var, dir);
      pd.cut = cut;
    }
    pd.nid[2 * lc] = pd.nid[2 * rc] = (std::uint16_t)lc;
    pd.nid[2 * lc + 1] = pd.nid[2 * rc + 1] = (std::uint16_t)rc;
    pd.d2[2 * lc] = mu_l - L.mu;
    pd.d2[2 * lc + 1] = mu_l - R.mu;
    pd.d2[2 * rc] = mu_r - L.mu;
    pd.d2[2 * rc + 1] = mu_r - R.mu;
  }
}

// Classical proposals: the pass over the rows of one tree step. It applies the pending update of
// the previous tree (PEND: 0 none, 1 values only, 2 values and leaf ids),
// then accumulates, for every leaf of this tree and each side of the
// proposed rule (xv, cut), the weighted residual sum, the row count and
// (WEIGHTED) the weight sum. Each accumulator is split in four by row index
// mod 4, so consecutive rows of one leaf do not wait on each other.
// Table index: ((leaf * 2 + side) * 4 + row mod 4).
// RULE false: no rule is being tried and every row counts as "left". The loop
// is written four rows at a time; the table slots and the order of the
// additions are those of a row-by-row loop.
template <int PEND, bool WEIGHTED, bool RULE>
inline void bart_pass_side(const BartData& D, int r0, int r1, BartPending& pd,
                      double* ep, const std::uint16_t* leaf,
                      const std::uint8_t* xv, int cut, double* se8, int* cnt8,
                      double* sw8) {
  std::uint16_t* pl = pd.leaf;
  const double* d2 = pd.d2.data();
  const std::uint16_t* nid = pd.nid.data();
  const std::uint8_t* pxv = pd.xv;
  const int pcut = pd.cut;
  const double* w = D.w;
#define BART_SIDE_ROW(I, Q)                                                    \
  do {                                                                         \
    if (PEND == 2) {                                                           \
      const int pidx = ((int)pl[I] << 1) | (int)(pxv[I] > pcut);               \
      ep[I] += d2[pidx];                                                       \
      pl[I] = nid[pidx];                                                       \
    } else if (PEND == 1) {                                                    \
      ep[I] += d2[(int)pl[I] << 1];                                            \
    }                                                                          \
    const int idx =                                                            \
      (((((int)leaf[I]) << 1) | (RULE ? (int)(xv[I] > cut) : 0)) << 2) | (Q);  \
    if (WEIGHTED) {                                                            \
      se8[idx] += w[I] * ep[I];                                                \
      sw8[idx] += w[I];                                                        \
    } else {                                                                   \
      se8[idx] += ep[I];                                                       \
    }                                                                          \
    ++cnt8[idx];                                                               \
  } while (0)
  int i = r0;
  for (; i + 3 < r1; i += 4) {
    BART_SIDE_ROW(i, 0);
    BART_SIDE_ROW(i + 1, 1);
    BART_SIDE_ROW(i + 2, 2);
    BART_SIDE_ROW(i + 3, 3);
  }
  for (; i < r1; ++i) BART_SIDE_ROW(i, i & 3);
#undef BART_SIDE_ROW
}

// One Metropolis-Hastings update of tree t with the classical proposals, then
// new leaf values; the residual update is left in `pd` for the next pass.
//
//   grow    a growable leaf (uniform), on a predictor drawn uniformly from
//           those with a cut left in the leaf and a cut drawn uniformly from
//           that predictor's cuts;
//   prune   a parent of two leaves (uniform);
//   change  give a parent of two leaves a new rule, drawn as in grow.
//
// The prior of a rule is the distribution it is proposed from, so the rule
// cancels from the acceptance ratios of grow and prune, and the change move
// is accepted on the likelihood ratio (times the prior that the children
// remain leaves).
void bart_mh_tree_uniform(const BartData& D, const BartPar& P, BartTree& t,
                  BartState& S, BartRng& rng, BartWork& W, BartAccept& acc,
                  BartPending& pd) {
  std::vector<double>& e = S.e;
  const double s2 = S.s2, tau = P.tau;
  const int nn = (int)t.nd.size();
  BartPool* pool = W.pool;

  // ---- Leaves, growable leaves, parents of two leaves -------------------
  W.leaves.clear();
  W.grow_list.clear();
  W.nog_list.clear();
  for (int k = 0; k < nn; ++k) {
    if (!t.in_use(k)) continue;
    if (t.nd[k].left < 0) {
      W.leaves.push_back(k);
      if (bart_growable(t.nd[k], P)) W.grow_list.push_back(k);
    } else if (t.is_nog(k)) {
      W.nog_list.push_back(k);
    }
  }
  const int nG = (int)W.grow_list.size(), nW = (int)W.nog_list.size();
  const bool root_only = (nW == 0);

  // ---- Choose the move ---------------------------------------------------
  // 1 grow, 2 prune, 3 change, 0 none.
  int move = 0;
  if (root_only) {
    if (nG > 0) move = 1;
  } else {
    const double u = rng.unif();
    if (u < P.p_grow)                  move = (nG > 0) ? 1 : 0;
    else if (u < P.p_grow + P.p_prune) move = 2;
    else                               move = 3;
  }

  int node = -1, var = 0, cut = 0, dir = 0, lc = -1, rc = -1;
  int nav_l = 0, nav_r = 0;   // predictors left in the two children
  bool catrule = false;       // the proposed rule is on a categorical attribute
  BartSet cset = {{0, 0, 0, 0}};   // ... and this is its left set
  if (move == 1 || move == 3) {
    node = (move == 1) ? W.grow_list[rng.below(nG)] : W.nog_list[rng.below(nW)];
    const int navail = t.nd[node].navail;
    int vlo = 0, vhi = 0;
    var = bart_pick_var(D, t, node, navail, rng.below(navail), W.lo, W.hi, vlo, vhi);
    if (D.any_cat && D.cat[var]) {
      // A categorical attribute: the rule is drawn from its prior, a partition
      // of the available levels (and a direction for missing values).
      catrule = true;
      BartCatRules& C = W.cat1;
      BartSet A;
      bart_cat_levels(D, t, node, var, A);
      C.lev.clear();
      for (int l = 0; l <= D.ncut[var]; ++l)
        if (bset_has(A, l)) C.lev.push_back(l);
      C.m = (int)C.lev.size();
      C.miss = D.any_mia && D.mia[var];
      C.draw_prior(rng, cset, dir);
      const int a = bset_count(cset);
      nav_l = navail - (a == 1 ? 1 : 0);
      nav_r = navail - (C.m - a == 1 ? 1 : 0);
    } else {
      cut = vlo + rng.below(vhi - vlo);
      // A predictor with missing values: a direction for them, a fair coin.
      // (No random number is drawn for any other predictor.)
      dir = (D.any_mia && D.mia[var]) ? rng.below(2) : 0;
      nav_l = navail - (cut == vlo ? 1 : 0);
      nav_r = navail - (cut + 1 == vhi ? 1 : 0);
    }
    if (move == 3) {
      lc = t.nd[node].left;
      rc = t.nd[node].right;
    }
  } else if (move == 2) {
    node = W.nog_list[rng.below(nW)];
    lc = t.nd[node].left;
    rc = t.nd[node].right;
  }

  // ---- The pass: residual sums of the leaves, by side of the proposal ----
  // Each chunk of rows fills its own tables; they are added in chunk order.
  // The tables of two chunks are kept at least a cache line apart, so the
  // threads that fill them do not share one.
  const std::size_t nt = (std::size_t)8 * nn;
  const std::size_t st = (D.nchunk == 1) ? nt : ((nt + 15) / 16 + 1) * 16;
  W.se.assign((std::size_t)D.nchunk * st, 0.0);
  W.cnt8.assign((std::size_t)D.nchunk * st, 0);
  if (D.w) W.sw8.assign((std::size_t)D.nchunk * st, 0.0);
  {
    // Without a rule to try, every row counts as "left".
    const bool rule = (move == 1 || move == 3);
    const std::uint8_t* xv = D.col(0);
    int xcut = 255;
    if (rule) {
      if (catrule) {
        xv = bart_side_col(D, W, cset, dir, var);
        xcut = 0;
      } else {
        xv = D.col(var, dir);
        xcut = cut;
      }
    }
    const std::uint16_t* leaf = t.leaf.data();
    const int pend = pd.active ? (pd.relabel ? 2 : 1) : 0;
    double* ep = e.data();
    const bool weighted = (D.w != nullptr);
    bart_for_chunks(D, pool, [&](int c) {
      const int r0 = D.cb[c], r1 = D.cb[c + 1];
      double* se8c = W.se.data() + (std::size_t)c * st;
      int* cnt8c = W.cnt8.data() + (std::size_t)c * st;
      double* sw8c = weighted ? W.sw8.data() + (std::size_t)c * st : nullptr;
#define BART_SIDE(PE, WE)                                                      \
      do {                                                                     \
        if (rule) bart_pass_side<PE, WE, true>(D, r0, r1, pd, ep, leaf, xv, xcut, se8c, cnt8c, sw8c); \
        else      bart_pass_side<PE, WE, false>(D, r0, r1, pd, ep, leaf, xv, xcut, se8c, cnt8c, sw8c); \
      } while (0)
      if (weighted) {
        if (pend == 2)      BART_SIDE(2, true);
        else if (pend == 1) BART_SIDE(1, true);
        else                BART_SIDE(0, true);
      } else {
        if (pend == 2)      BART_SIDE(2, false);
        else if (pend == 1) BART_SIDE(1, false);
        else                BART_SIDE(0, false);
      }
#undef BART_SIDE
    });
    pd.active = false;
    for (int c = 1; c < D.nchunk; ++c) {
      const std::size_t at = (std::size_t)c * st;
      for (std::size_t k = 0; k < nt; ++k) {
        W.se[k] += W.se[at + k];
        W.cnt8[k] += W.cnt8[at + k];
        if (weighted) W.sw8[k] += W.sw8[at + k];
      }
    }
  }
  const double* se8 = W.se.data();
  const int* cnt8 = W.cnt8.data();
  const double* sw8 = D.w ? W.sw8.data() : nullptr;
  // Sums over the rows of leaf k on one side of the proposed rule.
  auto side_se = [&](int k, int side) {
    const double* q = se8 + (((std::size_t)k << 1 | (std::size_t)side) << 2);
    return (q[0] + q[1]) + (q[2] + q[3]);
  };
  auto side_cnt = [&](int k, int side) {
    const int* q = cnt8 + (((std::size_t)k << 1 | (std::size_t)side) << 2);
    return q[0] + q[1] + q[2] + q[3];
  };
  auto side_sw = [&](int k, int side) {
    if (!sw8) return (double)side_cnt(k, side);
    const double* q = sw8 + (((std::size_t)k << 1 | (std::size_t)side) << 2);
    return (q[0] + q[1]) + (q[2] + q[3]);
  };
  // Residual sum of leaf k with this tree taken out of the fit.
  auto leaf_sr = [&](int k) {
    return (side_se(k, 0) + side_se(k, 1)) + t.nd[k].mu * t.nd[k].sw;
  };
  // Rows, weight and residual sum the proposed rule sends right.
  int c_r = 0;
  double sw_r = 0.0, sr_r = 0.0;
  if (move == 1) {
    c_r = side_cnt(node, 1);
    sw_r = side_sw(node, 1);
    sr_r = side_se(node, 1) + t.nd[node].mu * sw_r;
  } else if (move == 3) {
    const double swl = side_sw(lc, 1), swr = side_sw(rc, 1);
    c_r = side_cnt(lc, 1) + side_cnt(rc, 1);
    sw_r = swl + swr;
    sr_r = (side_se(lc, 1) + t.nd[lc].mu * swl) + (side_se(rc, 1) + t.nd[rc].mu * swr);
  }

  // ---- Accept or reject --------------------------------------------------
  bool accept = false;
  int c_l = 0;
  double sw_l = 0.0, sr_l = 0.0;   // left child of the proposal
  if (move == 1) {
    ++acc.grow_try;
    const BartNode& x = t.nd[node];
    const double sr_p = leaf_sr(node);
    c_l = x.cnt - c_r;
    sw_l = x.sw - sw_r;
    sr_l = sr_p - sr_r;
    if (c_l >= P.min_leaf && c_r >= P.min_leaf) {
      const int d = x.depth;
      const bool gl = nav_l > 0 && d + 1 < P.max_depth;
      const bool gr = nav_r > 0 && d + 1 < P.max_depth;
      // Parents of two leaves after the move.
      const int par = x.parent;
      const int nW_new = nW + 1 - ((par >= 0 && t.is_nog(par)) ? 1 : 0);
      const double p_fwd = root_only ? 1.0 : P.p_grow;
      double la = std::log(P.p_prune) - std::log((double)nW_new) -
                  std::log(p_fwd) + std::log((double)nG);
      la += P.lsplit[d] + (gl ? P.lnosplit[d + 1] : 0.0) +
            (gr ? P.lnosplit[d + 1] : 0.0) - P.lnosplit[d];
      la += bart_logm(sw_l, sr_l, s2, tau) + bart_logm(sw_r, sr_r, s2, tau) -
            bart_logm(x.sw, sr_p, s2, tau);
      accept = std::log(rng.unif()) < la;
    }
  } else if (move == 2) {
    ++acc.prune_try;
    const BartNode& x = t.nd[node];
    const BartNode& L = t.nd[lc];
    const BartNode& R = t.nd[rc];
    const int d = x.depth;
    const double sr_lc = leaf_sr(lc), sr_rc = leaf_sr(rc);
    // After the move the node is a growable leaf, and the tree may be a
    // single root.
    const int nG_new = nG - (bart_growable(L, P) ? 1 : 0) -
                       (bart_growable(R, P) ? 1 : 0) + 1;
    const bool root_after = (x.parent < 0);
    const double p_rev = root_after ? 1.0 : P.p_grow;
    double la = std::log(p_rev) - std::log((double)nG_new) -
                std::log(P.p_prune) + std::log((double)nW);
    la += P.lnosplit[d] - P.lsplit[d] - bart_lleaf(L, P) - bart_lleaf(R, P);
    la += bart_logm(L.sw + R.sw, sr_lc + sr_rc, s2, tau) -
          bart_logm(L.sw, sr_lc, s2, tau) - bart_logm(R.sw, sr_rc, s2, tau);
    accept = std::log(rng.unif()) < la;
  } else if (move == 3) {
    ++acc.change_try;
    const BartNode& L = t.nd[lc];
    const BartNode& R = t.nd[rc];
    const int d = t.nd[node].depth;
    const double sr_lc = leaf_sr(lc), sr_rc = leaf_sr(rc);
    c_l = L.cnt + R.cnt - c_r;
    sw_l = L.sw + R.sw - sw_r;
    sr_l = sr_lc + sr_rc - sr_r;
    if (c_l >= P.min_leaf && c_r >= P.min_leaf) {
      const bool gl = nav_l > 0 && d + 1 < P.max_depth;
      const bool gr = nav_r > 0 && d + 1 < P.max_depth;
      double la = (gl ? P.lnosplit[d + 1] : 0.0) + (gr ? P.lnosplit[d + 1] : 0.0) -
                  bart_lleaf(L, P) - bart_lleaf(R, P);
      la += bart_logm(sw_l, sr_l, s2, tau) + bart_logm(sw_r, sr_r, s2, tau) -
            bart_logm(L.sw, sr_lc, s2, tau) - bart_logm(R.sw, sr_rc, s2, tau);
      accept = std::log(rng.unif()) < la;
    }
  }

  // A grow needs two free node slots.
  int nl = -1, nr = -1;
  if (accept && move == 1) {
    nl = t.alloc();
    nr = t.alloc();
    if (nl < 0 || nr < 0) {
      if (nl >= 0) t.release(nl);
      accept = false;
    }
  }

  // ---- New leaf values; the residual update is left pending -------------
  // d2[2k + side] = old value - new value for a row of old leaf k on that
  // side of the rule of the move; nid[2k + side] = its new leaf id.
  pd.active = true;
  pd.relabel = accept;
  pd.leaf = t.leaf.data();
  pd.xv = D.col(0);
  pd.cut = 255;
  pd.d2.assign((std::size_t)2 * nn, 0.0);
  if (accept) {
    pd.nid.resize((std::size_t)2 * nn);
    for (int k = 0; k < nn; ++k) pd.nid[2 * k] = pd.nid[2 * k + 1] = (std::uint16_t)k;
  }
  for (int k : W.leaves) {
    if (accept && (k == node || k == lc || k == rc)) continue;
    BartNode& x = t.nd[k];
    const double mu = bart_draw_mu(x.sw, leaf_sr(k), s2, tau, rng);
    pd.d2[2 * k] = pd.d2[2 * k + 1] = x.mu - mu;
    x.mu = mu;
  }
  if (!accept) return;

  if (move == 1) {
    ++acc.grow_acc;
    const double mu_old = t.nd[node].mu;
    const int d = t.nd[node].depth;
    t.nd[node].left = nl;
    t.nd[node].right = nr;
    t.nd[node].var = var;
    t.nd[node].cut = cut;
    t.nd[node].mdir = dir;
    if (catrule) t.cs[node] = cset;
    ++S.varcount[var];
    BartNode& L = t.nd[nl];
    BartNode& R = t.nd[nr];
    L.parent = R.parent = node;
    L.depth = R.depth = d + 1;
    L.navail = nav_l;
    R.navail = nav_r;
    L.cnt = c_l;
    L.sw = sw_l;
    R.cnt = c_r;
    R.sw = sw_r;
    L.mu = bart_draw_mu(sw_l, sr_l, s2, tau, rng);
    R.mu = bart_draw_mu(sw_r, sr_r, s2, tau, rng);
    if (catrule) {
      pd.xv = W.rcol[W.rcur].data();
      pd.cut = 0;
      W.rcur ^= 1;
    } else {
      pd.xv = D.col(var, dir);
      pd.cut = cut;
    }
    pd.nid[2 * node] = (std::uint16_t)nl;
    pd.nid[2 * node + 1] = (std::uint16_t)nr;
    pd.d2[2 * node] = mu_old - L.mu;
    pd.d2[2 * node + 1] = mu_old - R.mu;
  } else if (move == 2) {
    ++acc.prune_acc;
    BartNode& x = t.nd[node];
    const double mu_l = t.nd[lc].mu, mu_r = t.nd[rc].mu;
    const double sw = t.nd[lc].sw + t.nd[rc].sw;
    const double sr = leaf_sr(lc) + leaf_sr(rc);
    --S.varcount[x.var];
    x.cnt = t.nd[lc].cnt + t.nd[rc].cnt;
    x.sw = sw;
    x.left = x.right = -1;
    x.var = -1;
    x.cut = 0;
    x.mdir = 0;
    x.mu = bart_draw_mu(sw, sr, s2, tau, rng);
    t.release(lc);
    t.release(rc);
    pd.nid[2 * lc] = pd.nid[2 * lc + 1] = (std::uint16_t)node;
    pd.nid[2 * rc] = pd.nid[2 * rc + 1] = (std::uint16_t)node;
    pd.d2[2 * lc] = pd.d2[2 * lc + 1] = mu_l - x.mu;
    pd.d2[2 * rc] = pd.d2[2 * rc + 1] = mu_r - x.mu;
  } else {
    ++acc.change_acc;
    BartNode& x = t.nd[node];
    BartNode& L = t.nd[lc];
    BartNode& R = t.nd[rc];
    const double mu_l = L.mu, mu_r = R.mu;
    --S.varcount[x.var];
    x.var = var;
    x.cut = cut;
    x.mdir = dir;
    if (catrule) t.cs[node] = cset;
    ++S.varcount[var];
    L.navail = nav_l;
    R.navail = nav_r;
    L.cnt = c_l;
    L.sw = sw_l;
    R.cnt = c_r;
    R.sw = sw_r;
    L.mu = bart_draw_mu(sw_l, sr_l, s2, tau, rng);
    R.mu = bart_draw_mu(sw_r, sr_r, s2, tau, rng);
    if (catrule) {
      pd.xv = W.rcol[W.rcur].data();
      pd.cut = 0;
      W.rcur ^= 1;
    } else {
      pd.xv = D.col(var, dir);
      pd.cut = cut;
    }
    pd.nid[2 * lc] = pd.nid[2 * rc] = (std::uint16_t)lc;
    pd.nid[2 * lc + 1] = pd.nid[2 * rc + 1] = (std::uint16_t)rc;
    pd.d2[2 * lc] = mu_l - L.mu;
    pd.d2[2 * lc + 1] = mu_l - R.mu;
    pd.d2[2 * rc] = mu_r - L.mu;
    pd.d2[2 * rc + 1] = mu_r - R.mu;
  }
}


// ----------------------------------------------- sigma and latent draws ----

double bart_sse(const BartData& D, BartPool* pool, const std::vector<double>& e) {
  // One partial sum per chunk of rows, added in chunk order.
  std::vector<double> part(D.nchunk, 0.0);
  bart_for_chunks(D, pool, [&](int c) {
    double sse = 0.0;
    if (D.w) {
      for (int i = D.cb[c]; i < D.cb[c + 1]; ++i) sse += D.w[i] * e[i] * e[i];
    } else {
      for (int i = D.cb[c]; i < D.cb[c + 1]; ++i) sse += e[i] * e[i];
    }
    part[c] = sse;
  });
  double sse = part[0];
  for (int c = 1; c < D.nchunk; ++c) sse += part[c];
  return sse;
}

inline double bart_draw_s2(const BartPar& P, int n, double sse, BartRng& rng) {
  return (P.nu * P.lambda + sse) / rng.chisq(P.nu + n);
}

// Binary response: redraw the latent variable given the fit.
void bart_draw_latent(const BartData& D, const BartPar& P, BartState& S,
                      BartRng& rng) {
  const double b = -P.offset;   // y = 1 exactly when z > b
  for (int i = 0; i < D.n; ++i) {
    const double f = S.z[i] - S.e[i];
    const double z = (D.y[i] > 0.5) ? f + rng.norm_above(b - f)
                                    : f - rng.norm_above(f - b);
    S.z[i] = z;
    S.e[i] = z - f;
  }
}

// ------------------------------------------------------- stored forests ----

// A forest draw in flat form. Nodes of a tree are in preorder: the left
// child of node k is k + 1 and `right` holds the right child; code is
// var * 256 + cut for a split and -1 for a leaf.
struct BartStore {
  std::vector<int> code, right;
  std::vector<double> mu;
  std::vector<int> tree_start;   // first node of each tree, in draw order
  // With missing values: the direction of the missing rows at each node
  // (0 for a leaf), aligned with code.
  std::vector<int> mdir;
  std::vector<int> sub;          // work: training rows below each node
  // Categorical attributes: for each node the index of its left set among the
  // sets of this store (-1 when the rule is not on one), and the sets, catw
  // 32-bit words each (bit l: level l goes left).
  std::vector<int> cix, catbits;
  int nsets = 0;

  // Rows below node k: the sum over the leaves under it.
  int count_rows(const BartTree& t, int k) {
    const BartNode& x = t.nd[k];
    if (x.left < 0) return sub[k] = x.cnt;
    return sub[k] = count_rows(t, x.left) + count_rows(t, x.right);
  }

  // mia: per predictor, 1 when it has missing values, or null for a fit
  // without the missing-value rules. The direction stored for a split on a
  // predictor with no missing training values is that of the child with
  // more training rows (left on a tie): where a missing value in new data
  // goes.
  void add_tree(const BartTree& t, std::vector<int>& stack,
                const std::vector<std::uint8_t>* mia = nullptr,
                const std::vector<std::uint8_t>* cat = nullptr, int catw = 0) {
    tree_start.push_back((int)code.size());
    const int base = (int)code.size();
    if (mia) {
      sub.assign(t.nd.size(), 0);
      count_rows(t, 0);
    }
    // (node, position of the parent whose right child this is, or -1)
    stack.clear();
    stack.push_back(0);
    stack.push_back(-1);
    while (!stack.empty()) {
      const int from = stack.back();
      stack.pop_back();
      const int k = stack.back();
      stack.pop_back();
      const int pos = (int)code.size();
      if (from >= 0) right[from] = pos - base;
      const BartNode& x = t.nd[k];
      if (x.left < 0) {
        code.push_back(-1);
        right.push_back(0);
        mu.push_back(x.mu);
        if (mia) mdir.push_back(0);
        if (cat) cix.push_back(-1);
      } else {
        const bool iscat = cat && (*cat)[x.var];
        code.push_back(iscat ? x.var * 256 : x.var * 256 + x.cut);
        right.push_back(0);
        mu.push_back(0.0);
        if (mia)
          mdir.push_back((*mia)[x.var] ? x.mdir : (sub[x.right] > sub[x.left] ? 1 : 0));
        if (cat) {
          if (iscat) {
            cix.push_back(nsets++);
            const BartSet& cs = t.cs[k];
            for (int w = 0; w < catw; ++w)
              catbits.push_back((int)(std::uint32_t)((cs[w >> 1] >> (32 * (w & 1))) & 0xFFFFFFFFULL));
          } else {
            cix.push_back(-1);
          }
        }
        stack.push_back(x.right);
        stack.push_back(pos);
        stack.push_back(x.left);
        stack.push_back(-1);
      }
    }
  }
};

// Everything one chain returns.
struct BartChainOut {
  BartStore store;
  std::vector<double> sigma;        // per kept draw
  std::vector<double> fit_sum;      // sum over kept draws of the fit (link scale)
  std::vector<double> prob_sum;     // binary: sum of Phi(offset + fit)
  std::vector<int> varcount;        // kept draws x p, row-major
  BartAccept acc;
};

// A chain between two calls of the worker: its state, random stream and
// position, so that the chains can be run a few sweeps at a time and the
// main thread can look for a user interrupt in between.
struct BartChain {
  BartState S;
  BartRng rng;
  BartWork W;
  BartPending pend;
  BartChainOut O;
  int done = 0;       // sweeps done
  bool started = false;
  std::unique_ptr<BartPool> pool;   // worker threads for the passes, if any
  std::vector<int> stack;

  BartChain(std::uint64_t seed, int ch) : rng(seed, (std::uint64_t)ch + 1) {}
};

struct BartChainWorker : public RcppParallel::Worker {
  const BartData& D;
  const BartPar& P;
  const BartState& start;   // single-node trees
  std::vector<BartChain>& chains;
  int nburn, nsamp, thin;
  bool keep_trees;
  int upto = 0;             // run every chain until this many sweeps are done
  rr::FpEnv fp;   // the calling thread's floating-point settings

  BartChainWorker(const BartData& D_, const BartPar& P_,
                  const BartState& start_, std::vector<BartChain>& chains_,
                  int nburn_, int nsamp_, int thin_, bool keep_trees_)
    : D(D_), P(P_), start(start_), chains(chains_),
      nburn(nburn_), nsamp(nsamp_), thin(thin_), keep_trees(keep_trees_) {}

  int total() const { return nburn + nsamp * thin; }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t ch = begin; ch < end; ++ch) run_chain(chains[ch]);
  }

  void run_chain(BartChain& C) {
    BartState& S = C.S;
    BartChainOut& O = C.O;
    BartRng& rng = C.rng;
    const int n = D.n;

    if (!C.started) {
      C.started = true;
      S = start;
      C.W.init(D);
      if (D.threads > 1 && D.nchunk > 1) {
        C.pool.reset(new BartPool(std::min(D.threads, D.nchunk)));
        C.W.pool = C.pool.get();
      }
      C.W.init_tables(D, P.ntree);
      O.fit_sum.assign(n, 0.0);
      if (D.binary) O.prob_sum.assign(n, 0.0);
      O.sigma.reserve(nsamp);
      if (keep_trees) {
        // Room for about three nodes per tree; grows if the trees are larger.
        const std::size_t room = (std::size_t)nsamp * P.ntree * 3;
        O.store.code.reserve(room);
        O.store.right.reserve(room);
        O.store.mu.reserve(room);
        if (D.with_mdir) O.store.mdir.reserve(room);
        O.store.tree_start.reserve((std::size_t)nsamp * P.ntree);
      }
      O.varcount.reserve((std::size_t)nsamp * D.p);
      // Binary: starting values of the latent variable.
      if (D.binary) {
        const double b = -P.offset;
        for (int i = 0; i < n; ++i) {
          S.z[i] = (D.y[i] > 0.5) ? rng.norm_above(b) : -rng.norm_above(-b);
          S.e[i] = S.z[i];
        }
      }
    }

    for (; C.done < upto; ++C.done) {
      const int it = C.done;
      for (int m = 0; m < P.ntree; ++m)
        if (P.scored) bart_mh_tree_scored(D, P, S.trees[m], S, rng, C.W, O.acc, C.pend);
        else          bart_mh_tree_uniform(D, P, S.trees[m], S, rng, C.W, O.acc, C.pend);
      bart_flush(D, C.W.pool, C.pend, S.e);
      if (D.binary) bart_draw_latent(D, P, S, rng);
      else          S.s2 = bart_draw_s2(P, n, bart_sse(D, C.W.pool, S.e), rng);

      const int k = it - nburn;
      if (k >= 0 && k % thin == thin - 1) {
        O.sigma.push_back(std::sqrt(S.s2));
        if (D.binary) {
          for (int i = 0; i < n; ++i) {
            const double f = S.z[i] - S.e[i];
            O.fit_sum[i] += f;
            O.prob_sum[i] += bart_pnorm(P.offset + f);
          }
        } else {
          for (int i = 0; i < n; ++i) O.fit_sum[i] += D.y[i] - S.e[i];
        }
        O.varcount.insert(O.varcount.end(), S.varcount.begin(), S.varcount.end());
        if (keep_trees)
          for (int m = 0; m < P.ntree; ++m)
            O.store.add_tree(S.trees[m], C.stack, D.with_mdir ? &D.mia : nullptr,
                             D.any_cat ? &D.cat : nullptr, D.catw);
      }
    }
    // The chain has ended: its worker threads are no longer needed.
    if (C.done >= total()) {
      C.W.pool = nullptr;
      C.pool.reset();
    }
  }
};

}  // namespace

namespace {

// One fit: its data, settings and chains, set up on the main thread, then run on any.
struct BartJob {
  BartData D;
  BartPar P;
  BartState S0;                    // root-only trees
  std::vector<BartChain> chains;
  Rcpp::NumericVector y, w;
  int ntree = 0, nburn = 0, nsamp = 0, thin = 1;
  bool keep_trees = true;
};

std::unique_ptr<BartJob> bart_setup(
    const Rcpp::IntegerMatrix& xbin,
    const Rcpp::IntegerVector& ncut,
    const Rcpp::NumericVector& y,
    Rcpp::Nullable<Rcpp::NumericVector> w,
    bool binary,
    int ntree, int nburn, int nsamp, int thin, int nchain,
    double alpha, double beta, double tau, double nu, double lambda,
    double sigma, double offset,
    int min_leaf, int max_depth,
    double p_grow, double p_prune, double p_cut, bool scored,
    const Rcpp::IntegerVector& seed,
    bool keep_trees,
    Rcpp::Nullable<Rcpp::IntegerVector> miss,
    Rcpp::Nullable<Rcpp::IntegerVector> cat
) {
  const int n = xbin.nrow(), p = xbin.ncol();
  if (n < 1 || p < 1) Rcpp::stop("bart_fit_cpp: x must have rows and columns.");
  if (y.size() != n || ncut.size() != p)
    Rcpp::stop("bart_fit_cpp: y or ncut has the wrong length.");
  if (ntree < 1 || nchain < 1 || nsamp < 0 || nburn < 0 || thin < 1)
    Rcpp::stop("bart_fit_cpp: invalid sampler settings.");
  if (seed.size() != 2) Rcpp::stop("bart_fit_cpp: seed must have two elements.");

  std::unique_ptr<BartJob> job(new BartJob());
  BartData& D = job->D;
  D.n = n;
  D.p = p;
  D.set_chunks();
  D.binary = binary;
  D.ncut.assign(ncut.begin(), ncut.end());
  D.xb.resize((std::size_t)n * p);
  if (miss.isNotNull()) {
    const Rcpp::IntegerVector mv(miss.get());
    if (mv.size() != p) Rcpp::stop("bart_fit_cpp: miss has the wrong length.");
    D.with_mdir = true;
    D.mia.assign(p, 0);
    for (int v = 0; v < p; ++v) {
      if (mv[v] != 0 && mv[v] != 1)
        Rcpp::stop("bart_fit_cpp: miss must hold 0 or 1.");
      D.mia[v] = (std::uint8_t)mv[v];
      D.any_mia = D.any_mia || (mv[v] == 1);
    }
    if (D.any_mia) D.xl.resize(p);
  }
  if (cat.isNotNull()) {
    const Rcpp::IntegerVector cv(cat.get());
    if (cv.size() != p) Rcpp::stop("bart_fit_cpp: cat has the wrong length.");
    D.cat.assign(p, 0);
    int maxL = 0;
    for (int v = 0; v < p; ++v) {
      if (cv[v] != 0 && cv[v] != 1) Rcpp::stop("bart_fit_cpp: cat must hold 0 or 1.");
      D.cat[v] = (std::uint8_t)cv[v];
      if (cv[v] == 1) {
        if (ncut[v] < 2 || ncut[v] > 254)
          Rcpp::stop("bart_fit_cpp: a categorical predictor needs 3 to 255 levels.");
        D.any_cat = true;
        maxL = std::max(maxL, ncut[v] + 1);
      }
    }
    if (D.any_cat) D.catw = (maxL + 31) / 32;
    else           D.cat.clear();
  }
  for (int v = 0; v < p; ++v) {
    if (D.ncut[v] < 0 || D.ncut[v] > 255)
      Rcpp::stop("bart_fit_cpp: ncut must be between 0 and 255.");
    const bool with_na = D.with_mdir && D.mia[v];
    const bool is_cat = D.any_cat && D.cat[v];
    if (with_na && D.ncut[v] > 254)
      Rcpp::stop("bart_fit_cpp: ncut must be at most 254 for a predictor with missing values.");
    for (int i = 0; i < n; ++i) {
      const int b = xbin(i, v);
      if (b < 0 || b > D.ncut[v]) {
        if (!(with_na && b == 255))
          Rcpp::stop("bart_fit_cpp: a bin is out of range.");
      }
      D.xb[(std::size_t)v * n + i] = (std::uint8_t)b;
    }
    if (with_na && !is_cat) {
      // The copy of the column in which a missing value is left of every cut.
      D.xl[v].assign(D.xb.begin() + (std::size_t)v * n,
                     D.xb.begin() + (std::size_t)(v + 1) * n);
      for (int i = 0; i < n; ++i)
        if (D.xl[v][i] == 255) D.xl[v][i] = 0;
    }
  }
  job->y = y;            // keeps the numbers D points to
  D.y = job->y.begin();
  Rcpp::NumericVector& wv = job->w;
  if (w.isNotNull()) {
    wv = Rcpp::NumericVector(w.get());
    if (wv.size() != n) Rcpp::stop("bart_fit_cpp: w has the wrong length.");
    D.w = wv.begin();
  }

  BartPar& P = job->P;
  P.ntree = ntree;
  P.alpha = alpha;
  P.beta = beta;
  P.tau = tau;
  P.nu = nu;
  P.lambda = lambda;
  P.offset = offset;
  P.min_leaf = std::max(1, min_leaf);
  P.max_depth = std::max(1, std::min(max_depth, 60));
  P.p_grow = p_grow;
  P.p_prune = p_prune;
  P.p_cut = p_cut;
  P.scored = scored;
  if (!(p_grow > 0.0 && p_prune > 0.0 && p_cut >= 0.0 && p_grow + p_prune + p_cut <= 1.0))
    Rcpp::stop("bart_fit_cpp: invalid move probabilities.");
  P.finish();

  const std::uint64_t seed64 =
    ((std::uint64_t)(std::uint32_t)seed[0] << 32) | (std::uint64_t)(std::uint32_t)seed[1];

  // ---- Starting state: root-only trees -----------------------------------
  BartState& S0 = job->S0;
  S0.trees.resize(ntree);
  for (int m = 0; m < ntree; ++m) {
    S0.trees[m].use_cs = D.any_cat;
    S0.trees[m].reset(n);
    S0.trees[m].nd[0].cnt = n;
    S0.trees[m].nd[0].navail = 0;
    for (int v = 0; v < p; ++v) S0.trees[m].nd[0].navail += (D.ncut[v] > 0);
  }
  S0.varcount.assign(p, 0);
  S0.s2 = binary ? 1.0 : sigma * sigma;
  S0.e.resize(n);
  {
    double sw = 0.0;
    for (int i = 0; i < n; ++i) sw += D.w ? D.w[i] : 1.0;
    for (int m = 0; m < ntree; ++m) S0.trees[m].nd[0].sw = sw;
  }
  if (binary) S0.z.assign(n, 0.0);
  for (int i = 0; i < n; ++i) S0.e[i] = binary ? 0.0 : y[i];

  job->ntree = ntree;
  job->nburn = nburn;
  job->nsamp = nsamp;
  job->thin = thin;
  job->keep_trees = keep_trees;
  job->chains.reserve(nchain);
  for (int ch = 0; ch < nchain; ++ch) job->chains.emplace_back(seed64, ch);
  return job;
}

// The kept draws of all chains, chain after chain, as R vectors.
Rcpp::List bart_result(const BartJob& J) {
  const BartData& D = J.D;
  const int n = D.n, p = D.p, ntree = J.ntree, nsamp = J.nsamp, nchain = (int)J.chains.size();
  const bool binary = D.binary, keep_trees = J.keep_trees;
  auto out = [&](int ch) -> const BartChainOut& { return J.chains[ch].O; };

  // ---- Assemble ---------------------------------------------------------------
  const int ndraw = nsamp * nchain;
  std::size_t nnode = 0;
  for (int ch = 0; ch < nchain; ++ch) nnode += out(ch).store.code.size();
  if (nnode > (std::size_t)std::numeric_limits<int>::max())
    Rcpp::stop("bart_fit_cpp: too many tree nodes to store; keep fewer draws.");
  Rcpp::IntegerVector code((R_xlen_t)nnode), right((R_xlen_t)nnode);
  Rcpp::IntegerVector mdir_out(D.with_mdir ? (R_xlen_t)nnode : 0);
  Rcpp::IntegerVector cix_out(D.any_cat ? (R_xlen_t)nnode : 0);
  R_xlen_t nbits = 0;
  if (D.any_cat)
    for (int ch = 0; ch < nchain; ++ch) nbits += (R_xlen_t)out(ch).store.catbits.size();
  Rcpp::IntegerVector catbits_out(nbits);
  Rcpp::NumericVector mu((R_xlen_t)nnode);
  Rcpp::IntegerVector tree_start(keep_trees ? (R_xlen_t)ndraw * ntree + 1 : 0);
  Rcpp::NumericVector sig(ndraw), fit(n), prob(binary ? n : 0);
  Rcpp::IntegerMatrix vc(ndraw, p);
  Rcpp::NumericMatrix accept(nchain, 4);
  {
    R_xlen_t at = 0, tr = 0, dr = 0, bit_off = 0;
    int set_off = 0;
    for (int ch = 0; ch < nchain; ++ch) {
      const BartChainOut& O = out(ch);
      std::copy(O.store.code.begin(), O.store.code.end(), code.begin() + at);
      std::copy(O.store.right.begin(), O.store.right.end(), right.begin() + at);
      std::copy(O.store.mu.begin(), O.store.mu.end(), mu.begin() + at);
      if (D.with_mdir)
        std::copy(O.store.mdir.begin(), O.store.mdir.end(), mdir_out.begin() + at);
      if (D.any_cat) {
        // The sets are numbered chain after chain.
        for (std::size_t k = 0; k < O.store.cix.size(); ++k)
          cix_out[at + (R_xlen_t)k] = (O.store.cix[k] < 0) ? -1 : O.store.cix[k] + set_off;
        std::copy(O.store.catbits.begin(), O.store.catbits.end(), catbits_out.begin() + bit_off);
        set_off += O.store.nsets;
        bit_off += (R_xlen_t)O.store.catbits.size();
      }
      for (std::size_t k = 0; k < O.store.tree_start.size(); ++k)
        tree_start[tr++] = (int)(at + O.store.tree_start[k]);
      at += (R_xlen_t)O.store.code.size();
      for (int d = 0; d < nsamp; ++d, ++dr) {
        sig[dr] = O.sigma[d];
        for (int v = 0; v < p; ++v) vc(dr, v) = O.varcount[(std::size_t)d * p + v];
      }
      for (int i = 0; i < n; ++i) fit[i] += O.fit_sum[i];
      if (binary)
        for (int i = 0; i < n; ++i) prob[i] += O.prob_sum[i];
      accept(ch, 0) = O.acc.grow_try ? (double)O.acc.grow_acc / O.acc.grow_try : NA_REAL;
      accept(ch, 1) = O.acc.prune_try ? (double)O.acc.prune_acc / O.acc.prune_try : NA_REAL;
      accept(ch, 2) = O.acc.change_try ? (double)O.acc.change_acc / O.acc.change_try : NA_REAL;
      accept(ch, 3) = O.acc.switch_try ? (double)O.acc.switch_acc / O.acc.switch_try : NA_REAL;
    }
    if (keep_trees) tree_start[tr] = (int)at;
  }
  if (ndraw > 0) {
    for (int i = 0; i < n; ++i) fit[i] /= ndraw;
    if (binary)
      for (int i = 0; i < n; ++i) prob[i] /= ndraw;
  }

  Rcpp::List res;
  if (D.with_mdir) {
    res = Rcpp::List::create(
      Rcpp::Named("code")       = code,
      Rcpp::Named("right")      = right,
      Rcpp::Named("mu")         = mu,
      Rcpp::Named("tree_start") = tree_start,
      Rcpp::Named("sigma")      = sig,
      Rcpp::Named("fit")        = fit,
      Rcpp::Named("prob")       = prob,
      Rcpp::Named("varcount")   = vc,
      Rcpp::Named("accept")     = accept,
      Rcpp::Named("mdir")       = mdir_out
    );
  } else {
    res = Rcpp::List::create(
      Rcpp::Named("code")       = code,
      Rcpp::Named("right")      = right,
      Rcpp::Named("mu")         = mu,
      Rcpp::Named("tree_start") = tree_start,
      Rcpp::Named("sigma")      = sig,
      Rcpp::Named("fit")        = fit,
      Rcpp::Named("prob")       = prob,
      Rcpp::Named("varcount")   = vc,
      Rcpp::Named("accept")     = accept
    );
  }
  if (D.any_cat) {
    res.push_back(cix_out, "cix");
    res.push_back(catbits_out, "catbits");
    res.push_back(D.catw, "catw");
  }
  return res;
}

}  // namespace

// ============================================================================
// bart_fit_cpp
//
// xbin   -- n x p integer matrix of bins (0 .. ncut[v]) of each predictor;
//           with `miss`, a missing value of a predictor with miss = 1 has bin 255
// ncut   -- number of cut points of each predictor (at most 255; at most 254
//           with miss = 1)
// y      -- response on the working scale (gaussian), or 0/1 (binary)
// w      -- weights (gaussian), or NULL
// binary -- probit model for a 0/1 response
// nburn, nsamp, thin -- per chain: sweeps dropped, draws kept, sweeps per draw
// tau    -- prior variance of a leaf value; nu, lambda -- prior of sigma^2;
// sigma  -- starting value of sigma (gaussian)
// seed   -- two 31-bit integers
// miss   -- NULL, or an integer vector with one 0/1 flag per column of xbin:
//           1 for a predictor with missing values (see the header). The
//           result then also holds `mdir`, aligned with `code`.
// cat    -- NULL, or an integer vector with one 0/1 flag per column of xbin:
//           1 for a categorical attribute (ncut + 1 levels, 3 to 255). The
//           result then also holds `cix`, `catbits` and `catw` (see
//           BartStore).
//
// Returns the kept draws of all chains, chain after chain.
// ============================================================================

// [[Rcpp::export]]
Rcpp::List bart_fit_cpp(
    const Rcpp::IntegerMatrix& xbin,
    const Rcpp::IntegerVector& ncut,
    const Rcpp::NumericVector& y,
    Rcpp::Nullable<Rcpp::NumericVector> w,
    bool binary,
    int ntree, int nburn, int nsamp, int thin, int nchain,
    double alpha, double beta, double tau, double nu, double lambda,
    double sigma, double offset,
    int min_leaf, int max_depth,
    double p_grow, double p_prune, double p_cut, bool scored,
    const Rcpp::IntegerVector& seed,
    int nthreads, bool keep_trees,
    Rcpp::Nullable<Rcpp::IntegerVector> miss = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> cat = R_NilValue
) {
  std::unique_ptr<BartJob> J = bart_setup(xbin, ncut, y, w, binary, ntree, nburn, nsamp, thin,
                                          nchain, alpha, beta, tau, nu, lambda, sigma, offset,
                                          min_leaf, max_depth, p_grow, p_prune, p_cut, scored,
                                          seed, keep_trees, miss, cat);
  // ---- Chains ---------------------------------------------------------------
  // Run in slices of sweeps, so that an interrupt is noticed within about a
  // second; the slicing changes nothing in the draws.
  // Threads: the chains run side by side, and what is left over goes to the
  // passes over the rows inside each chain (large data only).
  BartData& D = J->D;
  const int total_threads = std::max(1, nthreads);
  const int chain_threads = std::min(nchain, total_threads);
  D.threads = (D.nchunk > 1) ? std::max(1, total_threads / nchain) : 1;

  BartChainWorker worker(D, J->P, J->S0, J->chains, nburn, nsamp, thin, keep_trees);
  {
    const int total = worker.total();
    // About 2e8 row-tree visits per slice.
    const double per_sweep = (double)D.n * ntree;
    const int slice = (int)std::max(1.0, std::min(1.0e6, 2.0e8 / per_sweep));
    for (int at = 0; at < total;) {
      at = std::min(total, at + slice);
      worker.upto = at;
      if (chain_threads == 1)
        worker(0, (std::size_t)nchain);
      else
        RcppParallel::parallelFor(0, (std::size_t)nchain, worker, /*grainSize=*/1,
                                  chain_threads);
      Rcpp::checkUserInterrupt();
    }
  }
  return bart_result(*J);
}

// Several fits side by side, one thread each: the cross-validation behind the tuning of
// bart(). `args` holds one list per fit with the arguments of bart_fit_cpp() by name, and
// each result is the one bart_fit_cpp() returns for them, for every thread count.
// [[Rcpp::export]]
Rcpp::List bart_many_cpp(const Rcpp::List& args, int nthreads) {
  std::vector<std::unique_ptr<BartJob>> jobs;
  std::vector<std::unique_ptr<BartChainWorker>> work;
  std::vector<int> job_of, chain_of;      // one item per chain
  double visits = 0.0;
  for (R_xlen_t k = 0; k < args.size(); ++k) {
    const Rcpp::List a = args[k];
    auto num = [&](const char* s) { return Rcpp::as<double>(a[s]); };
    auto whole = [&](const char* s) { return Rcpp::as<int>(a[s]); };
    auto flag = [&](const char* s) { return Rcpp::as<bool>(a[s]); };
    jobs.push_back(bart_setup(
      Rcpp::as<Rcpp::IntegerMatrix>(a["xbin"]), Rcpp::as<Rcpp::IntegerVector>(a["ncut"]),
      Rcpp::as<Rcpp::NumericVector>(a["y"]), Rcpp::Nullable<Rcpp::NumericVector>((SEXP)a["w"]),
      flag("binary"), whole("ntree"), whole("nburn"), whole("nsamp"), whole("thin"), whole("nchain"),
      num("alpha"), num("beta"), num("tau"), num("nu"), num("lambda"), num("sigma"), num("offset"),
      whole("min_leaf"), whole("max_depth"), num("p_grow"), num("p_prune"), num("p_cut"),
      flag("scored"), Rcpp::as<Rcpp::IntegerVector>(a["seed"]), flag("keep_trees"),
      Rcpp::Nullable<Rcpp::IntegerVector>((SEXP)a["miss"]), Rcpp::Nullable<Rcpp::IntegerVector>((SEXP)a["cat"])));
    BartJob& J = *jobs.back();
    J.D.threads = 1;
    work.emplace_back(new BartChainWorker(J.D, J.P, J.S0, J.chains, J.nburn, J.nsamp, J.thin, J.keep_trees));
    for (std::size_t c = 0; c < J.chains.size(); ++c) {
      job_of.push_back((int)k);
      chain_of.push_back((int)c);
    }
    visits = std::max(visits, (double)J.D.n * J.ntree);
  }
  struct Items : public RcppParallel::Worker {
    std::vector<std::unique_ptr<BartChainWorker>>& w;
    const std::vector<int>&job, &chain;
    Items(std::vector<std::unique_ptr<BartChainWorker>>& w_, const std::vector<int>& j, const std::vector<int>& c)
      : w(w_), job(j), chain(c) {}
    void operator()(std::size_t lo, std::size_t hi) {
      for (std::size_t i = lo; i < hi; ++i) (*w[job[i]])((std::size_t)chain[i], (std::size_t)chain[i] + 1);
    }
  } items(work, job_of, chain_of);
  // slices of sweeps, so that an interrupt is noticed; they change nothing in the draws
  int total = 0;
  for (const auto& w : work) total = std::max(total, w->total());
  const int slice = (int)std::max(1.0, std::min(1.0e6, 2.0e8 / std::max(1.0, visits)));
  for (int at = 0; at < total;) {
    at = std::min(total, at + slice);
    for (const auto& w : work) w->upto = std::min(w->total(), at);
    if (nthreads <= 1) items(0, job_of.size());
    else RcppParallel::parallelFor(0, job_of.size(), items, /*grainSize=*/1, nthreads);
    Rcpp::checkUserInterrupt();
  }
  Rcpp::List out(args.size());
  for (std::size_t k = 0; k < jobs.size(); ++k) out[(R_xlen_t)k] = bart_result(*jobs[k]);
  return out;
}

// ============================================================================
// bart_predict_cpp
//
// Evaluates stored forests on new rows.
//
// code, right, mu, tree_start -- the stored trees (see BartStore)
// ntree  -- trees per draw
// xbin   -- m x p integer matrix of bins of the new rows
// probs  -- quantiles of the draws to return for each row (may be empty)
// binary, offset -- when binary, a draw is Phi(offset + f) (`link` false) or
//                   f itself (`link` true)
// scale, shift -- gaussian: a draw is shift + scale * f
// draws  -- also return the draws x rows matrix
// mdir   -- NULL, or for every node the direction (0 left, 1 right) of a
//           row whose bin is 255 (a missing value) at that node
// cix, catbits, catw -- NULL/0, or the left sets of categorical rules (see
//           BartStore): a row goes right at such a node when its level code is
//           not in the set
//
// Returns the mean over the draws, the requested quantiles (rows x
// length(probs)), and the draws when asked for. Rows are worked on in
// blocks, each block by one thread, and every number is computed the same
// way whatever the thread count.
// ============================================================================

namespace {

// The stored trees in the form the prediction loop uses: for every node the
// predictor and cut of its rule and the two nodes a row can move to. A leaf
// has a rule no row satisfies and moves to itself, so a row can be stepped a
// fixed number of times (the depth of its tree) without asking whether it has
// arrived, and the loop has no branch that depends on the data.
struct BartFlat {
  std::vector<int> var, to0, to1;      // by node; to0/to1 relative to the tree
  std::vector<std::uint8_t> cut;       // by node
  std::vector<int> depth;              // by tree
  // With missing values (mdir given): a row goes right when
  // x > cut && x < hi, with hi = 255 when missing rows (x = 255) go left
  // and 256 when they go right. A leaf: cut 255, hi 256, so no row moves.
  std::vector<std::uint16_t> hi;       // by node, or empty
  // Categorical attributes (cixp given): for each node the index of its left
  // set, or -1, and the sets (catw 32-bit words each; bit l: level l goes
  // left). A row goes right at such a node when its level is not in the set;
  // a missing value (255) goes the way hi says, as at any other node.
  std::vector<int> cix;
  const int* bits = nullptr;
  int catw = 0;

  BartFlat(const int* code, const int* right, const int* tree_start,
           std::size_t ntrees, std::size_t nnode, const int* mdir = nullptr,
           const int* cixp = nullptr, const int* bits_ = nullptr, int catw_ = 0)
    : var(nnode), to0(nnode), to1(nnode), cut(nnode), depth(ntrees) {
    if (mdir) {
      hi.resize(nnode);
      for (std::size_t k = 0; k < nnode; ++k)
        hi[k] = (std::uint16_t)((code[k] >= 0 && mdir[k] == 0) ? 255 : 256);
    } else if (cixp) {
      hi.assign(nnode, 256);
    }
    if (cixp) {
      cix.assign(cixp, cixp + nnode);
      bits = bits_;
      catw = catw_;
    }
    std::vector<int> dep;
    for (std::size_t t = 0; t < ntrees; ++t) {
      const int a = tree_start[t], b = tree_start[t + 1];
      dep.assign(b - a, 0);
      int mx = 0;
      for (int k = a; k < b; ++k) {
        const int r = k - a;
        if (code[k] < 0) {
          var[k] = 0;
          cut[k] = 255;
          to0[k] = to1[k] = r;
        } else {
          var[k] = code[k] >> 8;
          cut[k] = (std::uint8_t)(code[k] & 255);
          to0[k] = r + 1;
          to1[k] = right[k];
          dep[r + 1] = dep[right[k]] = dep[r] + 1;
          mx = std::max(mx, dep[r] + 1);
        }
      }
      depth[t] = mx;
    }
  }
};

struct BartPredictWorker : public RcppParallel::Worker {
  const BartFlat& F;
  const double* mu;
  const int* tree_start;
  int ntree, ndraw, m, p;
  const std::vector<std::uint8_t>& xb;   // m x p, row-major
  const std::vector<double>& probs;
  bool binary, link;
  double offset, scale, shift;
  double* mean;      // m
  double* quant;     // m x nq, column-major
  double* draws;     // ndraw x m, column-major, or null
  int block;
  rr::FpEnv fp;

  BartPredictWorker(const BartFlat& F_, const double* mu_,
                    const int* tree_start_, int ntree_, int ndraw_, int m_,
                    int p_, const std::vector<std::uint8_t>& xb_,
                    const std::vector<double>& probs_, bool binary_, bool link_,
                    double offset_, double scale_, double shift_, double* mean_,
                    double* quant_, double* draws_, int block_)
    : F(F_), mu(mu_), tree_start(tree_start_),
      ntree(ntree_), ndraw(ndraw_), m(m_), p(p_), xb(xb_), probs(probs_),
      binary(binary_), link(link_), offset(offset_), scale(scale_),
      shift(shift_), mean(mean_), quant(quant_), draws(draws_), block(block_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    if (!F.cix.empty())  work<2>(begin, end);
    else if (F.hi.empty()) work<0>(begin, end);
    else                   work<1>(begin, end);
  }

  // MODE 0: plain; 1: the rules carry a direction for missing rows (bin
  // 255); 2: some rules are on categorical attributes.
  template <int MODE>
  void work(std::size_t begin, std::size_t end) {
    constexpr bool MIA = (MODE != 0);
    std::vector<double> buf((std::size_t)ndraw * block), col(ndraw);
    std::vector<int> at(block);
    std::vector<double> sum(block);
    for (std::size_t blk = begin; blk < end; ++blk) {
      const int r0 = (int)blk * block;
      const int r1 = std::min(m, r0 + block);
      const int nb = r1 - r0;
      const std::uint8_t* xr0 = xb.data() + (std::size_t)r0 * p;
      // buf[d + ndraw * j]: draw d of row r0 + j.
      for (int d = 0; d < ndraw; ++d) {
        std::fill(sum.begin(), sum.begin() + nb, 0.0);
        for (int t = 0; t < ntree; ++t) {
          const std::size_t tt = (std::size_t)d * ntree + t;
          const int base = tree_start[tt];
          const double* mv = mu + base;
          const int dep = F.depth[tt];
          if (dep == 0) {
            const double v = mv[0];
            for (int j = 0; j < nb; ++j) sum[j] += v;
            continue;
          }
          const int* var = F.var.data() + base;
          const int* to0 = F.to0.data() + base;
          const int* to1 = F.to1.data() + base;
          const std::uint8_t* cut = F.cut.data() + base;
          const std::uint16_t* hi = MIA ? F.hi.data() + base : nullptr;
          const int* cixp = (MODE == 2) ? F.cix.data() + base : nullptr;
          // MODE 2: 1 when the row goes right at node k.
          auto go_cat = [&](int k, int x) -> int {
            const int ci = cixp[k];
            if (ci < 0) return (int)((x > (int)cut[k]) & (x < (int)hi[k]));
            if (x >= 255) return (int)hi[k] == 256 ? 1 : 0;
            const int w = x >> 5;
            const int bit = (w < F.catw)
              ? ((F.bits[(std::size_t)ci * F.catw + w] >> (x & 31)) & 1) : 0;
            return 1 - bit;
          };
          if (dep == 1) {
            // One split: the leaf value is picked from the two directly.
            const int v0 = var[0], c0 = cut[0];
            const double m2[2] = {mv[to0[0]], mv[to1[0]]};
            for (int j = 0; j < nb; ++j) {
              const int x0 = xr0[(std::size_t)j * p + v0];
              if constexpr (MODE == 2) sum[j] += m2[go_cat(0, x0)];
              else if constexpr (MIA) sum[j] += m2[(int)((x0 > c0) & (x0 < (int)hi[0]))];
              else     sum[j] += m2[(int)(x0 > c0)];
            }
            continue;
          }
          // First step from the root, then dep - 1 more.
          {
            const int v0 = var[0], c0 = cut[0], a0 = to0[0], a1 = to1[0];
            const int da = a1 - a0;
            for (int j = 0; j < nb; ++j) {
              const int x0 = xr0[(std::size_t)j * p + v0];
              if constexpr (MODE == 2) at[j] = a0 + go_cat(0, x0) * da;
              else if constexpr (MIA) at[j] = a0 + (int)((x0 > c0) & (x0 < (int)hi[0])) * da;
              else     at[j] = a0 + (int)(x0 > c0) * da;
            }
          }
          for (int s = 1; s < dep; ++s) {
            for (int j = 0; j < nb; ++j) {
              const int k = at[j];
              const int xk = xr0[(std::size_t)j * p + var[k]];
              int go;
              if constexpr (MODE == 2) go = go_cat(k, xk);
              else if constexpr (MIA) go = (int)((xk > (int)cut[k]) & (xk < (int)hi[k]));
              else go = (int)(xk > cut[k]);
              at[j] = to0[k] + go * (to1[k] - to0[k]);
            }
          }
          for (int j = 0; j < nb; ++j) sum[j] += mv[at[j]];
        }
        for (int j = 0; j < nb; ++j) buf[d + (std::size_t)ndraw * j] = sum[j];
      }
      for (int j = 0; j < nb; ++j) {
        double* b = buf.data() + (std::size_t)ndraw * j;
        double s = 0.0;
        for (int d = 0; d < ndraw; ++d) {
          double v = b[d];
          if (binary) v = link ? v : bart_pnorm(offset + v);
          else        v = shift + scale * v;
          b[d] = v;
          s += v;
        }
        mean[r0 + j] = s / ndraw;
        if (draws)
          std::copy(b, b + ndraw, draws + (std::size_t)(r0 + j) * ndraw);
        if (!probs.empty()) {
          std::copy(b, b + ndraw, col.begin());
          for (std::size_t q = 0; q < probs.size(); ++q) {
            // Linear interpolation between order statistics (type 7). The
            // two order statistics are found by selection, not a full sort.
            const double h = (ndraw - 1) * probs[q];
            const int lo = (int)std::floor(h);
            const double g = h - lo;
            std::nth_element(col.begin(), col.begin() + lo, col.end());
            const double vlo = col[lo];
            const double vhi = (lo + 1 < ndraw)
              ? *std::min_element(col.begin() + lo + 1, col.end()) : vlo;
            quant[(std::size_t)q * m + r0 + j] = (1.0 - g) * vlo + g * vhi;
          }
        }
      }
    }
  }
};

}  // namespace

// [[Rcpp::export]]
Rcpp::List bart_predict_cpp(
    const Rcpp::IntegerVector& code,
    const Rcpp::IntegerVector& right,
    const Rcpp::NumericVector& mu,
    const Rcpp::IntegerVector& tree_start,
    int ntree,
    const Rcpp::IntegerMatrix& xbin,
    const Rcpp::NumericVector& probs,
    bool binary, bool link, double offset, double scale, double shift,
    bool draws, int nthreads,
    Rcpp::Nullable<Rcpp::IntegerVector> mdir = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> cix = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> catbits = R_NilValue,
    int catw = 0
) {
  const int m = xbin.nrow(), p = xbin.ncol();
  if (ntree < 1 || tree_start.size() < 1 || (tree_start.size() - 1) % ntree != 0)
    Rcpp::stop("bart_predict_cpp: the stored trees are not consistent.");
  const int ndraw = (int)((tree_start.size() - 1) / ntree);
  if (ndraw < 1) Rcpp::stop("bart_predict_cpp: no stored draws.");
  const R_xlen_t nnode = code.size();
  if (right.size() != nnode || mu.size() != nnode ||
      tree_start[tree_start.size() - 1] != nnode)
    Rcpp::stop("bart_predict_cpp: the stored trees are not consistent.");
  // Every split must name a predictor of xbin and a child inside its tree.
  for (R_xlen_t t = 0; t + 1 < tree_start.size(); ++t) {
    const int a = tree_start[t], b = tree_start[t + 1];
    if (a < 0 || b <= a || b > nnode)
      Rcpp::stop("bart_predict_cpp: the stored trees are not consistent.");
    for (int k = a; k < b; ++k) {
      if (code[k] < 0) continue;
      if ((code[k] >> 8) >= p || right[k] <= k - a + 1 || right[k] >= b - a ||
          k + 1 >= b)
        Rcpp::stop("bart_predict_cpp: the stored trees are not consistent.");
    }
    if (code[b - 1] >= 0)
      Rcpp::stop("bart_predict_cpp: the stored trees are not consistent.");
  }

  std::vector<std::uint8_t> xb((std::size_t)m * p);
  for (int v = 0; v < p; ++v) {
    for (int i = 0; i < m; ++i) {
      const int b = xbin(i, v);
      if (b < 0 || b > 255) Rcpp::stop("bart_predict_cpp: a bin is out of range.");
      xb[(std::size_t)i * p + v] = (std::uint8_t)b;
    }
  }
  std::vector<double> pr(probs.begin(), probs.end());
  for (double q : pr)
    if (!(q >= 0.0 && q <= 1.0)) Rcpp::stop("bart_predict_cpp: probs must be in [0, 1].");

  Rcpp::NumericVector mean(m);
  Rcpp::NumericMatrix quant(m, (int)pr.size());
  Rcpp::NumericMatrix dr(draws ? ndraw : 0, draws ? m : 0);

  const int block = 64;
  const std::size_t nblock = (std::size_t)(m + block - 1) / block;
  Rcpp::IntegerVector mdir_v;
  if (mdir.isNotNull()) {
    mdir_v = Rcpp::IntegerVector(mdir.get());
    if (mdir_v.size() != nnode)
      Rcpp::stop("bart_predict_cpp: mdir must have one value per node.");
    for (R_xlen_t k = 0; k < nnode; ++k)
      if (mdir_v[k] != 0 && mdir_v[k] != 1)
        Rcpp::stop("bart_predict_cpp: mdir must hold 0 or 1.");
  }
  Rcpp::IntegerVector cix_v, bits_v;
  if (cix.isNotNull()) {
    cix_v = Rcpp::IntegerVector(cix.get());
    if (cix_v.size() != nnode)
      Rcpp::stop("bart_predict_cpp: cix must have one value per node.");
    if (catbits.isNull() || catw < 1)
      Rcpp::stop("bart_predict_cpp: catbits and catw are needed with cix.");
    bits_v = Rcpp::IntegerVector(catbits.get());
    const R_xlen_t nsets = bits_v.size() / catw;
    if (bits_v.size() % catw != 0)
      Rcpp::stop("bart_predict_cpp: catbits must hold catw words per set.");
    for (R_xlen_t k = 0; k < nnode; ++k)
      if (cix_v[k] < -1 || cix_v[k] >= nsets || (code[k] < 0 && cix_v[k] != -1))
        Rcpp::stop("bart_predict_cpp: cix is not consistent with the stored trees.");
  }
  const BartFlat flat(code.begin(), right.begin(), tree_start.begin(),
                      (std::size_t)ndraw * ntree, (std::size_t)nnode,
                      mdir.isNotNull() ? mdir_v.begin() : nullptr,
                      cix.isNotNull() ? cix_v.begin() : nullptr,
                      cix.isNotNull() ? bits_v.begin() : nullptr, catw);
  BartPredictWorker worker(flat, mu.begin(),
                           tree_start.begin(), ntree, ndraw, m, p, xb, pr,
                           binary, link, offset, scale, shift, mean.begin(),
                           quant.begin(), draws ? dr.begin() : nullptr, block);
  if (nthreads == 1 || nblock <= 1)
    worker(0, nblock);
  else
    RcppParallel::parallelFor(0, nblock, worker, /*grainSize=*/1, nthreads);

  return Rcpp::List::create(
    Rcpp::Named("mean")  = mean,
    Rcpp::Named("quant") = quant,
    Rcpp::Named("draws") = dr
  );
}
