// src/cart.cpp
//
// Classification tree after Breiman, Friedman, Olshen and Stone (1984),
// "Classification and Regression Trees", with the rules as stated in Therneau
// and Atkinson, "An Introduction to Recursive Partitioning Using the RPART
// Routines":
//
//   * binary splits chosen by the Gini index, priors equal to the observed
//     class frequencies and unit misclassification losses, so a node's class
//     probabilities are its class proportions and its risk is the number of
//     observations it misclassifies;
//   * a node is split only if it holds at least `minsplit` observations, lies
//     above depth `maxdepth` (root = depth 0) and some split leaves at least
//     `minbucket` observations on each side with a positive impurity decrease;
//   * the tree is pruned by cost complexity at the scaled parameter cp,
//     R_cp(T) = R(T) + cp * |T| * R(root), as it grows: after both children
//     of a node are grown, the node's complexity is the risk decrease per
//     split of its subtree, where a child whose own complexity is smaller
//     counts as a leaf (it would be pruned first; repeated until no child
//     changes), and the node is collapsed unless that complexity exceeds
//     cp * R(root). A node whose risk is at most cp * R(root) is not split.
//     (These pruning details are not in the documents; they were settled by
//     comparing fitted trees with rpart's on many small data sets.)
//
// Predictors: numeric columns split at the midpoint between adjacent distinct
// values; ordered factors split on their level codes; unordered factors split
// by level subsets. With two classes the levels are ordered by class
// proportion and only the ordered splits are searched (Breiman et al. 1984
// show that this finds the best subset); with more classes every subset is
// enumerated.
//
// The side with the smaller mean class index is sent left. Ties between
// equally good splits go to the earlier predictor and, within a numeric
// predictor, to the smaller split point; scores are compared exactly (in
// integer arithmetic) when they agree to 1e-10, so mathematically equal splits
// are recognised as ties.
//
// Determinism: there are no random numbers. With nthreads > 1 the
// per-predictor search and the partition step at large nodes run in parallel;
// each predictor writes to its own slot and the slots are reduced in column
// order with the same comparison as the serial path, so the tree is
// byte-identical for any thread count. No R API is used inside a parallel
// region.

#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
// [[Rcpp::depends(RcppParallel)]]

namespace {

typedef long long i64;
typedef unsigned long long u64;

// A parallel region gets one thread per this many cells (node rows times
// predictors), so work worth fewer than two threads stays serial.
const i64 kCellsPerThread = 8192;

// Columns at least this long are sorted by radix sort, shorter ones by
// comparison sort.
const int kRadixRows = 256;

// Unsigned key with the order of the double (for finite values).
inline u64 order_key(double d) {
  u64 u;
  std::memcpy(&u, &d, sizeof u);
  return (u >> 63) ? ~u : (u | 0x8000000000000000ULL);
}

// Full 128-bit product of two unsigned 64-bit integers.
inline void mul128(u64 a, u64 b, u64& hi, u64& lo) {
  const u64 a0 = a & 0xffffffffULL, a1 = a >> 32;
  const u64 b0 = b & 0xffffffffULL, b1 = b >> 32;
  const u64 p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
  const u64 mid = (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
  lo = (mid << 32) | (p00 & 0xffffffffULL);
  hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

// Sign of a * b - c * d, exactly.
inline int cmp_prod(u64 a, u64 b, u64 c, u64 d) {
  u64 h1, l1, h2, l2;
  mul128(a, b, h1, l1);
  mul128(c, d, h2, l2);
  if (h1 != h2) return h1 > h2 ? 1 : -1;
  if (l1 != l2) return l1 > l2 ? 1 : -1;
  return 0;
}

// Gini score of a split: sum_k nL_k^2 / nL + sum_k nR_k^2 / nR. Maximising it
// maximises the impurity decrease n_A * dI. The integer parts are kept so that
// near-equal scores can be compared exactly.
struct Score {
  u64 sql = 0, sqr = 0, nl = 0, nr = 0;
  double val = -1.0;  // < 0: no candidate yet
};

inline Score make_score(u64 sql, u64 sqr, u64 nl, u64 nr) {
  Score s;
  s.sql = sql;
  s.sqr = sqr;
  s.nl = nl;
  s.nr = nr;
  s.val = (static_cast<double>(sql) * static_cast<double>(nr) +
           static_cast<double>(sqr) * static_cast<double>(nl)) /
          (static_cast<double>(nl) * static_cast<double>(nr));
  return s;
}

// +1 if a scores higher than b, -1 if lower, 0 if equal. `exact` is false
// only for nodes too large for the 64-bit numerators (more than 2e6 rows),
// where near-equal scores are then treated as ties.
inline int cmp_score(const Score& a, const Score& b, bool exact) {
  if (b.val < 0) return a.val < 0 ? 0 : 1;
  if (a.val < 0) return -1;
  const double d = a.val - b.val;
  const double tol = 1e-10 * std::max(a.val, b.val);
  if (d > tol) return 1;
  if (d < -tol) return -1;
  if (!exact) return 0;
  const u64 na = a.sql * a.nr + a.sqr * a.nl, da = a.nl * a.nr;
  const u64 nb = b.sql * b.nr + b.sqr * b.nl, db = b.nl * b.nr;
  return cmp_prod(na, db, nb, da);
}

// Best split of one predictor at one node.
struct ColBest {
  Score s;
  i64 npos = 0;              // sorted predictors: rows on the low side
  double xlo = 0, xhi = 0;   // values either side of the cut
  i64 wc = 0, nc = 0;        // candidate side: sum of (class + 1), rows
  std::vector<unsigned char> inset;  // unordered: 1 candidate, 0 other, 2 absent
};

// One row of a sorted predictor: value, row index and class, kept together so
// that the scan over a node reads memory in order.
struct Ent {
  double v;
  int r, y;
};

// Scratch for the radix sort of one column.
struct SortBuf {
  struct KR {
    u64 k;
    int r;
  };
  std::vector<KR> a, b;
  std::vector<int> hist;
};

struct Tree {
  std::vector<int> node, nobs, yval, var, dir, left, right, catoff;
  std::vector<double> cut, improve;
  std::vector<int> counts;  // K per node
  std::vector<int> cat;     // level tables of factor splits: 1 left, 3 right, 2 absent
};

// Result of growing a subtree: the node's own risk, the risk of the leaves
// and the number of splits counted for its complexity, and that complexity.
struct Sub {
  i64 risk = 0, sub_risk = 0, nsplit = 0;
  double cplx = 0;
  static Sub leaf(i64 r) {
    Sub s;
    s.risk = r;
    s.sub_risk = r;
    return s;
  }
};

class Engine;

struct SearchWorker : public RcppParallel::Worker {
  Engine& e;
  int lo, hi;
  SearchWorker(Engine& e_, int lo_, int hi_) : e(e_), lo(lo_), hi(hi_) {}
  void operator()(std::size_t begin, std::size_t end);
};

struct PartitionWorker : public RcppParallel::Worker {
  Engine& e;
  int lo, hi, mode;
  PartitionWorker(Engine& e_, int lo_, int hi_, int mode_) : e(e_), lo(lo_), hi(hi_), mode(mode_) {}
  void operator()(std::size_t begin, std::size_t end);
};

struct SortWorker : public RcppParallel::Worker {
  Engine& e;
  explicit SortWorker(Engine& e_) : e(e_) {}
  void operator()(std::size_t begin, std::size_t end);
};

class Engine {
 public:
  int n, p, K;
  const int* y;                    // classes 0..K-1
  std::vector<int> type;           // 0 numeric, 1 ordered, 2 unordered
  std::vector<int> nlev;
  std::vector<const double*> xd;   // numeric columns
  std::vector<const int*> xc;      // factor columns, codes 1..nlev
  int minsplit, minbucket, maxdepth, nthreads;
  double alpha;
  bool exact;

  std::vector<std::vector<Ent>> ent;       // sorted rows per sorted predictor
  std::vector<Ent> ent_tmp;                // partition buffer (serial path)
  std::vector<int> samp, samp_tmp;         // node rows, any order
  std::vector<unsigned char> goleft;
  std::vector<int> tot;                    // class counts of the current node
  std::vector<i64> lcnt;                   // class counts of the two children
  std::vector<ColBest> best;               // one slot per predictor
  std::vector<std::vector<i64>> cnt;       // per-predictor scratch
  Tree out;

  Engine(int n_, int p_, int K_, const int* y_) : n(n_), p(p_), K(K_), y(y_) {}

  // Threads for a parallel region over `tasks` columns with `cells` row x
  // column cells of work: one per kCellsPerThread cells, at most nthreads;
  // 1 means serial. The result does not depend on it.
  int threads_for(i64 cells, int tasks) const {
    i64 t = std::min<i64>(cells / kCellsPerThread, tasks);
    return static_cast<int>(std::max<i64>(1, std::min<i64>(t, nthreads)));
  }

  void setup() {
    exact = n <= 2000000;
    ent.assign(p, std::vector<Ent>());
    best.assign(p, ColBest());
    cnt.assign(p, std::vector<i64>());
    bool any_sorted = false;
    for (int j = 0; j < p; ++j) {
      // scratch padded so that columns searched by different threads do not
      // share cache lines
      if (type[j] == 2) {
        cnt[j].assign(static_cast<std::size_t>(nlev[j]) * (K + 1) + 16, 0);
        best[j].inset.assign(nlev[j], 2);
      } else {
        ent[j].resize(n);
        cnt[j].assign(K + 16, 0);
        any_sorted = true;
      }
    }
    if (any_sorted) ent_tmp.resize(n);
    samp.resize(n);
    samp_tmp.resize(n);
    for (int i = 0; i < n; ++i) samp[i] = i;
    goleft.assign(n, 0);
    tot.assign(K, 0);
    lcnt.assign(2 * static_cast<std::size_t>(K), 0);
    const int nts = threads_for(static_cast<i64>(n) * p, p);
    if (nts > 1) {
      SortWorker w(*this);
      RcppParallel::parallelFor(0, p, w, 1, nts);
    } else {
      SortBuf buf;
      for (int j = 0; j < p; ++j) sort_col(j, buf);
    }
  }

  void sort_col(int j, SortBuf& buf) {
    if (type[j] == 2) return;
    std::vector<Ent>& o = ent[j];
    if (type[j] == 0) {
      // The order within tied values does not matter: cuts fall only
      // between distinct values.
      const double* x = xd[j];
      if (n < kRadixRows) {
        for (int i = 0; i < n; ++i) o[i] = Ent{x[i], i, y[i]};
        std::sort(o.begin(), o.end(), [](const Ent& a, const Ent& b) { return a.v < b.v; });
      } else {
        radix_sort(x, o, buf);
      }
    } else {
      // counting sort on the level codes
      const int* x = xc[j];
      std::vector<int> start(nlev[j] + 2, 0);
      for (int i = 0; i < n; ++i) ++start[x[i] + 1];
      for (int l = 1; l <= nlev[j] + 1; ++l) start[l] += start[l - 1];
      for (int i = 0; i < n; ++i) o[start[x[i]]++] = Ent{static_cast<double>(x[i]), i, y[i]};
    }
  }

  // Least-significant-digit radix sort of a numeric column by its order key,
  // one byte per pass; passes in which every key has the same byte are
  // skipped.
  void radix_sort(const double* x, std::vector<Ent>& o, SortBuf& buf) {
    std::vector<SortBuf::KR>& a = buf.a;
    std::vector<SortBuf::KR>& b = buf.b;
    a.resize(n);
    b.resize(n);
    buf.hist.assign(8 * 256, 0);
    int* hist = buf.hist.data();
    for (int i = 0; i < n; ++i) {
      const u64 k = order_key(x[i]);
      a[i] = SortBuf::KR{k, i};
      for (int d = 0; d < 8; ++d) ++hist[d * 256 + ((k >> (8 * d)) & 0xff)];
    }
    for (int d = 0; d < 8; ++d) {
      int* h = hist + d * 256;
      bool trivial = false;
      for (int c = 0; c < 256; ++c)
        if (h[c] == n) trivial = true;
      if (trivial) continue;
      int sum = 0;
      for (int c = 0; c < 256; ++c) {
        const int t = h[c];
        h[c] = sum;
        sum += t;
      }
      for (int i = 0; i < n; ++i) b[h[(a[i].k >> (8 * d)) & 0xff]++] = a[i];
      a.swap(b);
    }
    for (int i = 0; i < n; ++i) {
      const int r = a[i].r;
      o[i] = Ent{x[r], r, y[r]};
    }
  }

  // Best threshold split of a numeric or ordered predictor, scanning its
  // sorted rows; candidate side = low side.
  void search_sorted(int j, int lo, int hi) {
    const int nA = hi - lo;
    i64* cl = cnt[j].data();
    std::fill(cl, cl + K, 0);
    i64 sql = 0, sqr = 0;
    for (int k = 0; k < K; ++k) sqr += static_cast<i64>(tot[k]) * tot[k];
    i64 wl = 0;
    const Ent* o = ent[j].data();
    Score bs;
    i64 bpos = 0, bw = 0;
    double bxlo = 0, bxhi = 0;
    // rows before the first admissible cut (nl < minbucket) only move left;
    // cuts are admissible while nr >= minbucket, i.e. for i <= hi - minbucket - 1
    const int first = static_cast<int>(std::min<i64>(static_cast<i64>(lo) + minbucket - 1, hi));
    const int last = static_cast<int>(std::max<i64>(static_cast<i64>(hi) - minbucket - 1, lo - 1));
    int i = lo;
    for (; i < first; ++i) {
      const int c = o[i].y;
      sql += 2 * cl[c] + 1;
      sqr -= 2 * (tot[c] - cl[c]) - 1;
      ++cl[c];
      wl += c + 1;
    }
    for (; i <= last; ++i) {
      const int c = o[i].y;
      sql += 2 * cl[c] + 1;
      sqr -= 2 * (tot[c] - cl[c]) - 1;
      ++cl[c];
      wl += c + 1;
      if (!(o[i].v < o[i + 1].v)) continue;
      const i64 nl = i - lo + 1, nr = nA - nl;
      // fast rejection without a division: score <= best * (1 - 1e-10)
      const double dl = static_cast<double>(nl), dr = static_cast<double>(nr);
      const double num = static_cast<double>(sql) * dr + static_cast<double>(sqr) * dl;
      if (num < bs.val * (1 - 1e-10) * dl * dr) continue;
      const Score sc = make_score(static_cast<u64>(sql), static_cast<u64>(sqr), static_cast<u64>(nl),
                                  static_cast<u64>(nr));
      if (cmp_score(sc, bs, exact) > 0) {
        bs = sc;
        bpos = nl;
        bxlo = o[i].v;
        bxhi = o[i + 1].v;
        bw = wl;
      }
    }
    ColBest& b = best[j];
    b.s = bs;
    b.npos = bpos;
    b.xlo = bxlo;
    b.xhi = bxhi;
    b.wc = bw;
    b.nc = bpos;
  }

  // Best level-subset split of an unordered factor.
  void search_unordered(int j, int lo, int hi) {
    ColBest& b = best[j];
    b.s = Score();
    const int L = nlev[j];
    const int nA = hi - lo;
    i64* tab = cnt[j].data();  // L x (K + 1): class counts, then the level total
    std::fill(tab, tab + static_cast<std::size_t>(L) * (K + 1), 0);
    const int* x = xc[j];
    for (int i = lo; i < hi; ++i) {
      const int r = samp[i];
      i64* t = tab + static_cast<std::size_t>(x[r] - 1) * (K + 1);
      ++t[y[r]];
      ++t[K];
    }
    std::vector<int> pres;
    for (int l = 0; l < L; ++l)
      if (tab[static_cast<std::size_t>(l) * (K + 1) + K] > 0) pres.push_back(l);
    const int m = static_cast<int>(pres.size());
    if (m < 2) return;
    auto row = [&](int l) { return tab + static_cast<std::size_t>(l) * (K + 1); };
    std::vector<i64> cl(K, 0);
    u64 best_code = 0;  // K == 2: prefix length; K > 2: subset mask
    if (K == 2) {
      // order the present levels by increasing proportion of the first
      // class, ties in level order
      std::stable_sort(pres.begin(), pres.end(), [&](int a, int c) {
        return row(a)[0] * row(c)[K] < row(c)[0] * row(a)[K];
      });
      i64 nl = 0;
      for (int q = 0; q < m - 1; ++q) {
        const i64* t = row(pres[q]);
        cl[0] += t[0];
        cl[1] += t[1];
        nl += t[K];
        const i64 nr = nA - nl;
        if (nl < minbucket || nr < minbucket) continue;
        const i64 r0 = tot[0] - cl[0], r1 = tot[1] - cl[1];
        const Score s = make_score(static_cast<u64>(cl[0] * cl[0] + cl[1] * cl[1]),
                                   static_cast<u64>(r0 * r0 + r1 * r1), nl, nr);
        if (cmp_score(s, b.s, exact) > 0) {
          b.s = s;
          best_code = static_cast<u64>(q + 1);
        }
      }
    } else {
      // Gray-code walk over the subsets of the first m - 1 present levels;
      // the last present level always stays out of the candidate set.
      const u64 nsub = 1ULL << (m - 1);
      u64 mask = 0;
      i64 nl = 0;
      for (u64 g = 1; g < nsub; ++g) {
        int bit = 0;
        while (!((g >> bit) & 1ULL)) ++bit;
        const i64* t = row(pres[bit]);
        const u64 flag = 1ULL << bit;
        if (mask & flag) {
          for (int k = 0; k < K; ++k) cl[k] -= t[k];
          nl -= t[K];
        } else {
          for (int k = 0; k < K; ++k) cl[k] += t[k];
          nl += t[K];
        }
        mask ^= flag;
        const i64 nr = nA - nl;
        if (nl < minbucket || nr < minbucket) continue;
        u64 sql = 0, sqr = 0;
        for (int k = 0; k < K; ++k) {
          const i64 rk = tot[k] - cl[k];
          sql += static_cast<u64>(cl[k] * cl[k]);
          sqr += static_cast<u64>(rk * rk);
        }
        const Score s = make_score(sql, sqr, nl, nr);
        if (cmp_score(s, b.s, exact) > 0) {
          b.s = s;
          best_code = mask;
        }
      }
    }
    if (b.s.val < 0) return;
    std::fill(b.inset.begin(), b.inset.end(), 2);
    for (int q = 0; q < m; ++q) {
      const bool in = K == 2 ? static_cast<u64>(q) < best_code : ((best_code >> q) & 1ULL) != 0;
      b.inset[pres[q]] = in ? 1 : 0;
    }
    b.wc = 0;
    b.nc = 0;
    for (int q = 0; q < m; ++q) {
      if (b.inset[pres[q]] != 1) continue;
      const i64* t = row(pres[q]);
      for (int k = 0; k < K; ++k) b.wc += (k + 1) * t[k];
      b.nc += t[K];
    }
  }

  void search_col(int j, int lo, int hi) {
    if (type[j] == 2) search_unordered(j, lo, hi);
    else search_sorted(j, lo, hi);
  }

  // Stable partition of a sorted predictor's node range into left and right
  // rows (mode 3), or only the rows of the child that will be searched: the
  // left rows moved to the front (mode 1) or the right rows to the back
  // (mode 2), in place; the other child's range is then never read. `buf`
  // holds at least hi - lo entries (mode 3 only).
  void partition_col(int j, int lo, int hi, int mode, Ent* buf) {
    Ent* o = ent[j].data();
    if (mode == 1) {
      int a = lo;
      for (int i = lo; i < hi; ++i)
        if (goleft[o[i].r]) o[a++] = o[i];
    } else if (mode == 2) {
      int a = hi;
      for (int i = hi - 1; i >= lo; --i)
        if (!goleft[o[i].r]) o[--a] = o[i];
    } else {
      int a = lo, b = 0;
      for (int i = lo; i < hi; ++i) {
        if (goleft[o[i].r]) o[a++] = o[i];
        else buf[b++] = o[i];
      }
      std::copy(buf, buf + b, o + a);
    }
  }

  // True if a node of `nc` rows with class counts `cnt` at depth `depth`
  // would not be searched for a split (the precheck in grow(); a pure node
  // has no split with a positive impurity decrease either).
  bool terminal(i64 nc, const i64* cnt, int depth) const {
    if (nc < minsplit || nc < 2 * static_cast<i64>(minbucket) || depth >= maxdepth) return true;
    i64 mx = 0;
    for (int k = 0; k < K; ++k) mx = std::max(mx, cnt[k]);
    return mx == nc || static_cast<double>(nc - mx) <= alpha;
  }

  // Grows the subtree of node `id` on rows samp[lo, hi) and prunes it.
  Sub grow(int id, int lo, int hi, int depth) {
    const int nA = hi - lo;
    std::fill(tot.begin(), tot.end(), 0);
    for (int i = lo; i < hi; ++i) ++tot[y[samp[i]]];
    int yv = 0;
    for (int k = 1; k < K; ++k)
      if (tot[k] > tot[yv]) yv = k;
    const i64 risk = nA - tot[yv];
    const int idx = static_cast<int>(out.node.size());
    out.node.push_back(id);
    out.nobs.push_back(nA);
    out.yval.push_back(yv);
    out.var.push_back(-1);
    out.dir.push_back(0);
    out.left.push_back(-1);
    out.right.push_back(-1);
    out.catoff.push_back(-1);
    out.cut.push_back(NA_REAL);
    out.improve.push_back(NA_REAL);
    out.counts.insert(out.counts.end(), tot.begin(), tot.end());

    // A node whose risk is at most cp * R(root) cannot carry a kept split.
    if (nA < minsplit || nA < 2 * static_cast<i64>(minbucket) || depth >= maxdepth ||
        risk == 0 || static_cast<double>(risk) <= alpha)
      return Sub::leaf(risk);

    const int ntw = threads_for(static_cast<i64>(nA) * p, p);
    if (ntw > 1) {
      SearchWorker w(*this, lo, hi);
      RcppParallel::parallelFor(0, p, w, 1, ntw);
    } else {
      for (int j = 0; j < p; ++j) search_col(j, lo, hi);
    }
    int bj = -1;
    for (int j = 0; j < p; ++j) {
      if (best[j].s.val < 0) continue;
      if (bj < 0 || cmp_score(best[j].s, best[bj].s, exact) > 0) bj = j;
    }
    if (bj < 0) return Sub::leaf(risk);
    const ColBest& b = best[bj];
    // the impurity decrease must be positive: score > sum_k n_k^2 / nA
    u64 sqt = 0;
    for (int k = 0; k < K; ++k) sqt += static_cast<u64>(tot[k]) * tot[k];
    const u64 num = b.s.sql * b.s.nr + b.s.sqr * b.s.nl, den = b.s.nl * b.s.nr;
    const int pos = exact ? cmp_prod(num, static_cast<u64>(nA), sqt, den)
                          : (b.s.val - static_cast<double>(sqt) / nA > 1e-10 * b.s.val ? 1 : 0);
    if (pos <= 0) return Sub::leaf(risk);

    // direction: the candidate side goes left iff its mean class index is
    // strictly smaller than the other side's
    i64 wsum = 0;
    for (int k = 0; k < K; ++k) wsum += static_cast<i64>(k + 1) * tot[k];
    const i64 wo = wsum - b.wc, no = nA - b.nc;
    const bool cand_left = cmp_prod(static_cast<u64>(b.wc), static_cast<u64>(no),
                                    static_cast<u64>(wo), static_cast<u64>(b.nc)) < 0;
    i64 nleft = 0;
    out.var[idx] = bj;
    out.improve[idx] = b.s.val - static_cast<double>(sqt) / nA;
    if (type[bj] == 2) {
      out.catoff[idx] = static_cast<int>(out.cat.size());
      const int* x = xc[bj];
      for (int l = 0; l < nlev[bj]; ++l) {
        const unsigned char s = b.inset[l];
        out.cat.push_back(s == 2 ? 2 : ((s == 1) == cand_left ? 1 : 3));
      }
      const int off = out.catoff[idx];
      for (int i = lo; i < hi; ++i) {
        const int r = samp[i];
        goleft[r] = out.cat[off + x[r] - 1] == 1;
        nleft += goleft[r];
      }
    } else {
      out.dir[idx] = cand_left ? -1 : 1;
      if (type[bj] == 0) {
        out.cut[idx] = (b.xlo + b.xhi) / 2;
      } else {
        // ordered: codes below the next present code form the low side
        out.cut[idx] = b.xhi;
        out.catoff[idx] = static_cast<int>(out.cat.size());
        for (int l = 1; l <= nlev[bj]; ++l)
          out.cat.push_back((l < b.xhi) == cand_left ? 1 : 3);
      }
      const Ent* o = ent[bj].data();
      for (int i = lo; i < hi; ++i) goleft[o[i].r] = ((i - lo) < b.npos) == cand_left;
      nleft = cand_left ? b.npos : nA - b.npos;
    }
    const std::size_t cat_mark = out.cat.size();

    // node rows: left rows first; class counts of the left child on the way
    i64* lc = lcnt.data();
    std::fill(lc, lc + 2 * K, 0);
    {
      int a = lo, c = 0;
      for (int i = lo; i < hi; ++i) {
        const int r = samp[i];
        if (goleft[r]) {
          samp[a++] = r;
          ++lc[y[r]];
        } else {
          samp_tmp[c++] = r;
        }
      }
      std::copy(samp_tmp.begin(), samp_tmp.begin() + c, samp.begin() + a);
    }
    for (int k = 0; k < K; ++k) lc[K + k] = tot[k] - lc[k];
    const int mode = (terminal(nleft, lc, depth + 1) ? 0 : 1) |
                     (terminal(nA - nleft, lc + K, depth + 1) ? 0 : 2);
    if (mode != 0) {
      if (ntw > 1) {
        PartitionWorker w(*this, lo, hi, mode);
        RcppParallel::parallelFor(0, p, w, 1, ntw);
      } else {
        for (int j = 0; j < p; ++j)
          if (type[j] != 2) partition_col(j, lo, hi, mode, ent_tmp.data());
      }
    }

    const int mid = lo + static_cast<int>(nleft);
    out.left[idx] = idx + 1;
    const Sub sl = grow(2 * id, lo, mid, depth + 1);
    out.right[idx] = static_cast<int>(out.node.size());
    const Sub sr = grow(2 * id + 1, mid, hi, depth + 1);

    // Complexity of the split: the risk decrease per split of the subtree.
    // A child whose own complexity is smaller would be pruned first, so it
    // counts as a leaf here; repeat until no child changes.
    i64 r[2] = {sl.sub_risk, sr.sub_risk}, ns[2] = {sl.nsplit, sr.nsplit};
    const i64 own[2] = {sl.risk, sr.risk};
    const double cc[2] = {sl.cplx, sr.cplx};
    bool done[2] = {ns[0] == 0, ns[1] == 0};
    double tc = static_cast<double>(risk - r[0] - r[1]) / static_cast<double>(ns[0] + ns[1] + 1);
    for (bool changed = true; changed;) {
      changed = false;
      for (int i = 0; i < 2; ++i) {
        if (done[i] || !(cc[i] < tc)) continue;
        r[i] = own[i];
        ns[i] = 0;
        done[i] = true;
        tc = static_cast<double>(risk - r[0] - r[1]) / static_cast<double>(ns[0] + ns[1] + 1);
        changed = true;
      }
    }
    if (tc > alpha) {
      Sub res;
      res.risk = risk;
      res.sub_risk = r[0] + r[1];
      res.nsplit = ns[0] + ns[1] + 1;
      res.cplx = tc;
      return res;
    }

    // collapse: drop the subtree, keep node idx as a leaf
    const std::size_t keep = static_cast<std::size_t>(idx) + 1;
    out.node.resize(keep);
    out.nobs.resize(keep);
    out.yval.resize(keep);
    out.var.resize(keep);
    out.dir.resize(keep);
    out.left.resize(keep);
    out.right.resize(keep);
    out.catoff.resize(keep);
    out.cut.resize(keep);
    out.improve.resize(keep);
    out.counts.resize(keep * K);
    out.cat.resize(cat_mark);
    if (out.catoff[idx] >= 0) out.cat.resize(out.catoff[idx]);
    out.var[idx] = -1;
    out.dir[idx] = 0;
    out.left[idx] = -1;
    out.right[idx] = -1;
    out.catoff[idx] = -1;
    out.cut[idx] = NA_REAL;
    out.improve[idx] = NA_REAL;
    return Sub::leaf(risk);
  }
};

void SearchWorker::operator()(std::size_t begin, std::size_t end) {
  for (std::size_t j = begin; j < end; ++j) e.search_col(static_cast<int>(j), lo, hi);
}

void PartitionWorker::operator()(std::size_t begin, std::size_t end) {
  std::vector<Ent> buf(mode == 3 ? static_cast<std::size_t>(hi - lo) : 0);
  for (std::size_t j = begin; j < end; ++j)
    if (e.type[j] != 2) e.partition_col(static_cast<int>(j), lo, hi, mode, buf.data());
}

void SortWorker::operator()(std::size_t begin, std::size_t end) {
  SortBuf buf;
  for (std::size_t j = begin; j < end; ++j) e.sort_col(static_cast<int>(j), buf);
}

// Column pointers of a predictor set given either as a list of columns
// (doubles for numeric, integer codes for factors) or as a numeric matrix.
void column_pointers(SEXP xs, const Rcpp::IntegerVector& type, int n,
                     std::vector<const double*>& xd, std::vector<const int*>& xc) {
  const int p = static_cast<int>(type.size());
  xd.assign(p, nullptr);
  xc.assign(p, nullptr);
  if (TYPEOF(xs) == VECSXP) {
    if (Rf_xlength(xs) != p) Rcpp::stop("cart: internal error, column count mismatch.");
    for (int j = 0; j < p; ++j) {
      SEXP col = VECTOR_ELT(xs, j);
      if (Rf_xlength(col) != n) Rcpp::stop("cart: internal error, column length mismatch.");
      if (type[j] == 0) {
        if (TYPEOF(col) != REALSXP) Rcpp::stop("cart: internal error, numeric column expected.");
        xd[j] = REAL(col);
      } else {
        if (TYPEOF(col) != INTSXP) Rcpp::stop("cart: internal error, factor codes expected.");
        xc[j] = INTEGER(col);
      }
    }
  } else if (TYPEOF(xs) == REALSXP) {
    if (Rf_xlength(xs) != static_cast<R_xlen_t>(n) * p)
      Rcpp::stop("cart: internal error, matrix size mismatch.");
    for (int j = 0; j < p; ++j) {
      if (type[j] != 0) Rcpp::stop("cart: internal error, a matrix holds numeric columns only.");
      xd[j] = REAL(xs) + static_cast<R_xlen_t>(n) * j;
    }
  } else {
    Rcpp::stop("cart: internal error, predictors must be a list or a numeric matrix.");
  }
}

struct PredictWorker : public RcppParallel::Worker {
  const std::vector<const double*>& xd;
  const std::vector<const int*>& xc;
  const int *var, *dir, *left, *right, *catoff, *cat, *type, *nlev;
  const double* cut;
  int* res;
  PredictWorker(const std::vector<const double*>& xd_, const std::vector<const int*>& xc_,
                const int* var_, const int* dir_, const int* left_, const int* right_,
                const int* catoff_, const int* cat_, const int* type_, const int* nlev_,
                const double* cut_, int* res_)
    : xd(xd_), xc(xc_), var(var_), dir(dir_), left(left_), right(right_), catoff(catoff_),
      cat(cat_), type(type_), nlev(nlev_), cut(cut_), res(res_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) {
      int r = 0;
      while (var[r] > 0) {
        const int j = var[r] - 1;
        bool gl;
        if (type[j] == 0) {
          const bool low = xd[j][i] < cut[r];
          gl = dir[r] < 0 ? low : !low;
        } else {
          const int code = xc[j][i];
          if (code < 1 || code > nlev[j]) break;
          const int d = cat[catoff[r] - 1 + code - 1];
          if (d == 2) break;  // level absent at this node: stop here
          gl = d == 1;
        }
        r = (gl ? left[r] : right[r]) - 1;
      }
      res[i] = r + 1;
    }
  }
};

}  // namespace

// Grows and prunes a classification tree. `xs` holds the predictors (list of
// columns or numeric matrix), `type` their kinds (0 numeric, 1 ordered,
// 2 unordered), `nlev` the factor level counts, `y` the classes 1..K.
// [[Rcpp::export(rng = false)]]
Rcpp::List cart_fit_cpp(SEXP xs, Rcpp::IntegerVector type, Rcpp::IntegerVector nlev,
                        Rcpp::IntegerVector y, int K, double cp, int minsplit,
                        int minbucket, int maxdepth, int nthreads,
                        Rcpp::CharacterVector names, Rcpp::List levels,
                        Rcpp::CharacterVector classes, Rcpp::IntegerVector seen) {
  const int n = static_cast<int>(y.size());
  const int p = static_cast<int>(type.size());
  std::vector<int> y0(n);
  for (int i = 0; i < n; ++i) {
    if (y[i] < 1 || y[i] > K) Rcpp::stop("cart: internal error, class code out of range.");
    y0[i] = y[i] - 1;
  }
  Engine e(n, p, K, y0.data());
  e.type.assign(type.begin(), type.end());
  e.nlev.assign(nlev.begin(), nlev.end());
  column_pointers(xs, type, n, e.xd, e.xc);
  for (int j = 0; j < p; ++j) {
    if (type[j] == 0) {
      const double* x = e.xd[j];
      for (int i = 0; i < n; ++i)
        if (!std::isfinite(x[i]))
          Rcpp::stop("cart: x contains NaN or +/-Inf values; aborting fit.");
      continue;
    }
    const int* x = e.xc[j];
    for (int i = 0; i < n; ++i)
      if (x[i] < 1 || x[i] > nlev[j]) Rcpp::stop("cart: internal error, factor code out of range.");
  }
  e.minsplit = minsplit;
  e.minbucket = minbucket;
  e.maxdepth = maxdepth;
  e.nthreads = nthreads;
  std::vector<int> tot(K, 0);
  for (int i = 0; i < n; ++i) ++tot[y0[i]];
  const int root_risk = n - *std::max_element(tot.begin(), tot.end());
  e.alpha = cp * static_cast<double>(root_risk);
  e.setup();
  e.grow(1, 0, n, 0);

  const Tree& t = e.out;
  const int nn = static_cast<int>(t.node.size());
  Rcpp::IntegerVector var(nn), left(nn), right(nn), catoff(nn), yval(nn);
  for (int i = 0; i < nn; ++i) {
    var[i] = t.var[i] + 1;
    left[i] = t.left[i] + 1;
    right[i] = t.right[i] + 1;
    catoff[i] = t.catoff[i] + 1;
    yval[i] = t.yval[i] + 1;
  }
  // leaf of each training row
  Rcpp::IntegerVector where(n);
  PredictWorker w(e.xd, e.xc, var.begin(), t.dir.data(), left.begin(), right.begin(), catoff.begin(),
                  t.cat.data(), type.begin(), nlev.begin(), t.cut.data(), where.begin());
  w(0, n);
  Rcpp::List tree = Rcpp::List::create(
    Rcpp::Named("var") = var, Rcpp::Named("dir") = Rcpp::wrap(t.dir),
    Rcpp::Named("cut") = Rcpp::wrap(t.cut), Rcpp::Named("left") = left,
    Rcpp::Named("right") = right, Rcpp::Named("catoff") = catoff,
    Rcpp::Named("cat") = Rcpp::wrap(t.cat));

  // the node table, with the empty classes put back as zero columns
  const int Kf = static_cast<int>(classes.size());
  Rcpp::IntegerMatrix counts(nn, Kf);
  Rcpp::NumericMatrix prob(nn, Kf);
  Rcpp::IntegerVector yfull(nn), loss(nn), nobs(nn);
  for (int i = 0; i < nn; ++i) {
    nobs[i] = t.nobs[i];
    for (int k = 0; k < K; ++k) counts(i, seen[k] - 1) = t.counts[static_cast<std::size_t>(i) * K + k];
    for (int k = 0; k < Kf; ++k)
      prob(i, k) = static_cast<double>(counts(i, k)) / static_cast<double>(t.nobs[i]);
    yfull[i] = seen[t.yval[i]];
    loss[i] = t.nobs[i] - counts(i, yfull[i] - 1);
  }
  Rcpp::List dn = Rcpp::List::create(R_NilValue, classes);
  counts.attr("dimnames") = dn;
  prob.attr("dimnames") = dn;
  Rcpp::CharacterVector vname(nn), lab_l(nn), lab_r(nn);
  Rcpp::NumericVector fcut(nn, NA_REAL);
  std::vector<int> todo;  // factor splits with non-ASCII levels: labels made in R
  char buf[64];
  for (int i = 0; i < nn; ++i) {
    lab_l[i] = NA_STRING;
    lab_r[i] = NA_STRING;
    if (var[i] == 0) {
      vname[i] = "<leaf>";
      continue;
    }
    const int j = var[i] - 1;
    vname[i] = names[j];
    if (type[j] == 0) {
      fcut[i] = t.cut[i];
      std::snprintf(buf, sizeof buf, "< %.7g", t.cut[i]);
      Rcpp::String lo(buf);
      std::snprintf(buf, sizeof buf, ">= %.7g", t.cut[i]);
      Rcpp::String hi(buf);
      lab_l[i] = t.dir[i] < 0 ? lo : hi;
      lab_r[i] = t.dir[i] < 0 ? hi : lo;
      continue;
    }
    SEXP lv = levels[j];
    bool ascii = true;
    for (int l = 0; l < nlev[j] && ascii; ++l)
      for (const char* c = CHAR(STRING_ELT(lv, l)); *c; ++c)
        if (static_cast<unsigned char>(*c) > 127) {
          ascii = false;
          break;
        }
    if (!ascii) {
      todo.push_back(i + 1);
      continue;
    }
    std::string sl, sr;
    int nl = 0, nr = 0;
    const int off = t.catoff[i];
    for (int l = 0; l < nlev[j]; ++l) {
      const int d = t.cat[static_cast<std::size_t>(off) + l];
      if (d == 2) continue;
      std::string& sd = d == 1 ? sl : sr;
      int& cnt = d == 1 ? nl : nr;
      if (cnt++ > 0) sd += ",";
      sd += CHAR(STRING_ELT(lv, l));
    }
    lab_l[i] = sl;
    lab_r[i] = sr;
  }
  Rcpp::IntegerVector yv = Rcpp::clone(yfull);
  yv.attr("levels") = classes;
  yv.attr("class") = "factor";
  Rcpp::List frame = Rcpp::List::create(
    Rcpp::Named("node") = Rcpp::wrap(t.node), Rcpp::Named("var") = vname,
    Rcpp::Named("n") = nobs, Rcpp::Named("loss") = loss, Rcpp::Named("yval") = yv,
    Rcpp::Named("left") = lab_l, Rcpp::Named("right") = lab_r, Rcpp::Named("cut") = fcut,
    Rcpp::Named("improve") = Rcpp::wrap(t.improve), Rcpp::Named("counts") = counts,
    Rcpp::Named("prob") = prob);
  frame.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -nn);
  frame.attr("class") = "data.frame";
  return Rcpp::List::create(
    Rcpp::Named("frame") = frame, Rcpp::Named("tree") = tree, Rcpp::Named("prob") = prob,
    Rcpp::Named("yval") = yfull, Rcpp::Named("where") = where,
    Rcpp::Named("todo") = Rcpp::wrap(todo));
}

// Row (1-based) of the node at which each observation of `xs` stops: its leaf,
// or the deepest node whose factor split does not cover its level.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector cart_predict_cpp(Rcpp::List tree, SEXP xs, Rcpp::IntegerVector type,
                                     Rcpp::IntegerVector nlev, int n, int nthreads) {
  std::vector<const double*> xd;
  std::vector<const int*> xc;
  column_pointers(xs, type, n, xd, xc);
  Rcpp::IntegerVector var = tree["var"], dir = tree["dir"], left = tree["left"],
                      right = tree["right"], catoff = tree["catoff"], cat = tree["cat"];
  Rcpp::NumericVector cut = tree["cut"];
  for (int r = 0; r < var.size(); ++r)
    if (var[r] > type.size()) Rcpp::stop("cart: internal error, split variable out of range.");
  Rcpp::IntegerVector res(n);
  PredictWorker w(xd, xc, var.begin(), dir.begin(), left.begin(), right.begin(), catoff.begin(),
                  cat.begin(), type.begin(), nlev.begin(), cut.begin(), res.begin());
  if (nthreads > 1 && n >= 20000) RcppParallel::parallelFor(0, n, w, 1024, nthreads);
  else w(0, n);
  return res;
}

// Fast path of predict() for a data frame: `cols` are the newdata columns in
// the training order. Returns the stop rows as cart_predict_cpp() does when
// every column can be used as it is (numeric columns double, integer or
// logical; factor columns factors with the training levels; no missing
// values), else NULL, and the caller takes the general path.
// [[Rcpp::export(rng = false)]]
SEXP cart_predict_df_cpp(Rcpp::List tree, Rcpp::List cols, Rcpp::IntegerVector type,
                         Rcpp::IntegerVector nlev, Rcpp::List levels, int nthreads) {
  const int p = static_cast<int>(type.size());
  if (cols.size() != p || p == 0) return R_NilValue;
  const R_xlen_t nx = Rf_xlength(cols[0]);
  if (nx > INT_MAX) return R_NilValue;
  const int n = static_cast<int>(nx);
  std::vector<const double*> xd(p, nullptr);
  std::vector<const int*> xc(p, nullptr);
  std::vector<std::vector<double>> conv;
  for (int j = 0; j < p; ++j) {
    SEXP col = cols[j];
    if (Rf_xlength(col) != n) return R_NilValue;
    if (type[j] == 0) {
      if (Rf_isFactor(col)) return R_NilValue;
      if (TYPEOF(col) == REALSXP) {
        const double* v = REAL(col);
        for (int i = 0; i < n; ++i)
          if (ISNAN(v[i])) return R_NilValue;
        xd[j] = v;
      } else if (TYPEOF(col) == INTSXP || TYPEOF(col) == LGLSXP) {
        const int* v = TYPEOF(col) == INTSXP ? INTEGER(col) : LOGICAL(col);
        conv.emplace_back(n);
        std::vector<double>& d = conv.back();
        for (int i = 0; i < n; ++i) {
          if (v[i] == NA_INTEGER) return R_NilValue;
          d[i] = static_cast<double>(v[i]);
        }
        xd[j] = d.data();
      } else {
        return R_NilValue;
      }
    } else {
      if (!Rf_isFactor(col)) return R_NilValue;
      SEXP lv = Rf_getAttrib(col, R_LevelsSymbol);
      SEXP tl = levels[j];
      if (TYPEOF(lv) != STRSXP || TYPEOF(tl) != STRSXP || Rf_xlength(lv) != Rf_xlength(tl))
        return R_NilValue;
      for (R_xlen_t l = 0; l < Rf_xlength(lv); ++l)
        if (STRING_ELT(lv, l) != STRING_ELT(tl, l)) return R_NilValue;
      const int* v = INTEGER(col);
      for (int i = 0; i < n; ++i)
        if (v[i] == NA_INTEGER || v[i] < 1 || v[i] > nlev[j]) return R_NilValue;
      xc[j] = v;
    }
  }
  Rcpp::IntegerVector var = tree["var"], dir = tree["dir"], left = tree["left"],
                      right = tree["right"], catoff = tree["catoff"], cat = tree["cat"];
  Rcpp::NumericVector cut = tree["cut"];
  for (int r = 0; r < var.size(); ++r)
    if (var[r] > p) Rcpp::stop("cart: internal error, split variable out of range.");
  Rcpp::IntegerVector res(n);
  PredictWorker w(xd, xc, var.begin(), dir.begin(), left.begin(), right.begin(), catoff.begin(),
                  cat.begin(), type.begin(), nlev.begin(), cut.begin(), res.begin());
  if (nthreads > 1 && n >= 20000) RcppParallel::parallelFor(0, n, w, 1024, nthreads);
  else w(0, n);
  return res;
}

// Fast preparation of a data frame of predictors (the common case of
// .cart_x() in R): every column numeric (double, integer or logical, without
// a class or dimensions) or a factor, no missing values, distinct non-empty
// names. Returns the same list as .cart_x(), or NULL for anything else, and
// the caller takes the R path (which also gives its errors).
// [[Rcpp::export(rng = false)]]
SEXP cart_prep_cpp(Rcpp::List x) {
  const int p = static_cast<int>(x.size());
  if (p == 0) return R_NilValue;
  SEXP nm = Rf_getAttrib(x, R_NamesSymbol);
  if (TYPEOF(nm) != STRSXP || Rf_xlength(nm) != p) return R_NilValue;
  std::vector<SEXP> seen_names;
  for (int j = 0; j < p; ++j) {
    SEXP s = STRING_ELT(nm, j);
    if (s == NA_STRING || CHAR(s)[0] == '\0') return R_NilValue;
    for (SEXP t : seen_names)
      if (t == s) return R_NilValue;  // same string: duplicated name
    seen_names.push_back(s);
  }
  const R_xlen_t n = Rf_xlength(x[0]);
  Rcpp::List xs(p), lev(p);
  Rcpp::IntegerVector type(p), nlev(p);
  for (int j = 0; j < p; ++j) {
    SEXP v = x[j];
    if (Rf_xlength(v) != n || !Rf_isNull(Rf_getAttrib(v, R_DimSymbol))) return R_NilValue;
    if (Rf_isFactor(v)) {
      SEXP lv = Rf_getAttrib(v, R_LevelsSymbol);
      if (TYPEOF(lv) != STRSXP) return R_NilValue;
      const int* c = INTEGER(v);
      for (R_xlen_t i = 0; i < n; ++i)
        if (c[i] == NA_INTEGER) return R_NilValue;
      type[j] = Rf_inherits(v, "ordered") ? 1 : 2;
      nlev[j] = static_cast<int>(Rf_xlength(lv));
      lev[j] = lv;
      xs[j] = v;  // the engine reads the codes in place
      continue;
    }
    if (!Rf_isNull(Rf_getAttrib(v, R_ClassSymbol))) return R_NilValue;
    if (TYPEOF(v) == REALSXP) {
      const double* d = REAL(v);
      for (R_xlen_t i = 0; i < n; ++i)
        if (ISNAN(d[i])) return R_NilValue;
      xs[j] = v;
    } else if (TYPEOF(v) == INTSXP || TYPEOF(v) == LGLSXP) {
      const int* c = TYPEOF(v) == INTSXP ? INTEGER(v) : LOGICAL(v);
      Rcpp::NumericVector d(n);
      for (R_xlen_t i = 0; i < n; ++i) {
        if (c[i] == NA_INTEGER) return R_NilValue;
        d[i] = static_cast<double>(c[i]);
      }
      xs[j] = d;
    } else {
      return R_NilValue;
    }
  }
  return Rcpp::List::create(
    Rcpp::Named("xs") = xs, Rcpp::Named("n") = static_cast<int>(n), Rcpp::Named("type") = type,
    Rcpp::Named("nlev") = nlev, Rcpp::Named("levels") = lev, Rcpp::Named("names") = nm,
    Rcpp::Named("matrix") = false, Rcpp::Named("anyna") = false);
}

// model.frame()'s data classes of plain columns: "numeric" (double or
// integer without class or dimensions), "logical", "character", "factor",
// "ordered"; "" where the caller has to ask stats::.MFclass().
// [[Rcpp::export(rng = false)]]
Rcpp::CharacterVector cart_mfclass_cpp(Rcpp::List cols) {
  const int p = static_cast<int>(cols.size());
  Rcpp::CharacterVector out(p);
  for (int j = 0; j < p; ++j) {
    SEXP v = cols[j];
    SEXP cl = Rf_getAttrib(v, R_ClassSymbol);
    const bool plain = Rf_isNull(cl) && Rf_isNull(Rf_getAttrib(v, R_DimSymbol));
    if (plain && (TYPEOF(v) == REALSXP || TYPEOF(v) == INTSXP)) {
      out[j] = "numeric";
    } else if (plain && TYPEOF(v) == LGLSXP) {
      out[j] = "logical";
    } else if (plain && TYPEOF(v) == STRSXP) {
      out[j] = "character";
    } else if (TYPEOF(v) == INTSXP && TYPEOF(cl) == STRSXP && Rf_xlength(cl) == 1 &&
               std::strcmp(CHAR(STRING_ELT(cl, 0)), "factor") == 0 &&
               Rf_isNull(Rf_getAttrib(v, R_DimSymbol))) {
      out[j] = "factor";
    } else if (TYPEOF(v) == INTSXP && TYPEOF(cl) == STRSXP && Rf_xlength(cl) == 2 &&
               std::strcmp(CHAR(STRING_ELT(cl, 0)), "ordered") == 0 &&
               std::strcmp(CHAR(STRING_ELT(cl, 1)), "factor") == 0 &&
               Rf_isNull(Rf_getAttrib(v, R_DimSymbol))) {
      out[j] = "ordered";
    } else {
      out[j] = "";
    }
  }
  out.attr("names") = Rf_getAttrib(cols, R_NamesSymbol);
  return out;
}
