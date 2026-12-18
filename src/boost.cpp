// Gradient boosting on symmetric (oblivious) trees with ordered target
// statistics for categorical predictors: the engine of boosted_trees().
//
// Written from the two CatBoost papers (Prokhorenkova et al. 2018, Dorogush
// et al. 2018), the minimal variance sampling paper (Ibragimov and Gusev
// 2019) and the public CatBoost documentation.
//
// The model. Every tree has one split per level, shared by all nodes of the
// level, so a tree of depth d is d splits and 2^d leaf values, and the leaf
// of a row is the d-bit number of its split outcomes. A split is one of
//   - a numeric predictor above one of its borders,
//   - a categorical predictor with few levels equal to one level,
//   - a target statistic of a categorical predictor, or of a combination of
//     categorical predictors and numeric splits, above k / ctr_borders.
//
// Target statistics. For a category value c the statistic is
//   (countInClass(c) + prior) / (totalCount(c) + 1),
// countInClass being the rows with value c whose response is in the upper
// class (above the median for a numeric response). While trees are grown the
// counts of a row are taken over the rows before it in a random permutation
// only ("ordered"), so a row's own response never enters its own statistic;
// one permutation in `permutation_count` is kept for the leaf values and the
// others are used in turn to choose tree structures. A new row is scored
// with the counts of all training rows. The counter statistic,
// count(c) / (largest count + 1), does not use the response.
//
// Determinism. Every random number is a hash of the seed and of what it is
// for (tree, row, candidate split), and every sum over rows is formed in an
// order the thread count does not change (in row order, or in row order
// within fixed chunks of 8192 rows, the chunks' sums added in chunk order),
// so a fit is the same for every thread count.
// [[Rcpp::depends(RcppParallel)]]
#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>
#include <RcppParallel.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <queue>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "rr_fpenv.h"
#include "bt_pool.h"

namespace {

// ---- random numbers by hashing -------------------------------------------

inline std::uint64_t mix64(std::uint64_t x) {
  x += 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  return x ^ (x >> 31);
}
inline std::uint64_t hkey(std::uint64_t seed, std::uint64_t a, std::uint64_t b,
                          std::uint64_t c) {
  return mix64(mix64(mix64(mix64(seed) ^ a) ^ (b * 0x9E3779B97F4A7C15ull)) ^
               (c * 0xC2B2AE3D27D4EB4Full));
}
inline double u01(std::uint64_t h) {
  return ((double)(h >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
// A standard normal value from a hash: the uniform value through the inverse
// normal distribution function (the rational approximation of P. J. Acklam,
// accurate to about 1e-9, which is ample for noise).
inline double gauss(std::uint64_t h) {
  const double p = u01(h);
  static const double a[6] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                              1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
  static const double b[5] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                              6.680131188771972e+01, -1.328068155288572e+01};
  static const double c[6] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                              -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
  static const double d[4] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                              3.754408661907416e+00};
  const double lo = 0.02425;
  if (p < lo || p > 1.0 - lo) {
    const double q = std::sqrt(-2.0 * std::log(p < lo ? p : 1.0 - p));
    const double x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
                     ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    return p < lo ? x : -x;
  }
  const double q = p - 0.5, r = q * q;
  return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
         (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
}

// No value of gauss() exceeds this in size (its argument is at least 2^-54
// from 0 and 1).
const double kGaussMax = 8.5;

// ---- borders of a numeric predictor ---------------------------------------

// Up to `max_borders` borders between the distinct values of x, chosen
// greedily to maximise the sum over buckets of log(bucket weight): the
// bucket whose best cut gains most is cut next, and the best cut of a bucket
// is the one that divides its rows most evenly. Missing values are below
// every value: when x has any, the first border separates them.
std::vector<double> make_borders(const double* x, int n, int max_borders) {
  std::vector<double> v;
  v.reserve(n);
  bool has_nan = false;
  for (int i = 0; i < n; ++i) {
    if (std::isnan(x[i])) has_nan = true;
    else v.push_back(x[i]);
  }
  std::sort(v.begin(), v.end());
  std::vector<double> val;   // distinct values
  std::vector<double> cum;   // rows up to and including each
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (val.empty() || v[i] != val.back()) {
      val.push_back(v[i]);
      cum.push_back((double)(i + 1));
    } else {
      cum.back() = (double)(i + 1);
    }
  }
  std::vector<double> out;
  if (has_nan && !val.empty()) {
    out.push_back(-std::numeric_limits<double>::max());
    --max_borders;
  }
  const int m = (int)val.size();
  if (m < 2 || max_borders < 1) return out;
  auto mid = [&](int k) {   // the border between distinct values k and k + 1
    double b = 0.5 * (val[k] + val[k + 1]);
    if (!(b > val[k]) || !(b <= val[k + 1])) b = val[k + 1];
    return b;
  };
  std::vector<int> cuts;
  if (m - 1 <= max_borders) {
    for (int k = 0; k + 1 < m; ++k) cuts.push_back(k);
  } else {
    struct Seg { double gain; int lo, hi, cut; };   // distinct values lo..hi
    auto weight = [&](int lo, int hi) { return cum[hi] - (lo > 0 ? cum[lo - 1] : 0.0); };
    auto best = [&](int lo, int hi) {
      Seg s{-1.0, lo, hi, -1};
      if (hi <= lo) return s;
      const double base = lo > 0 ? cum[lo - 1] : 0.0, w = weight(lo, hi);
      // the cut whose left weight is nearest to half
      int a = lo, b = hi - 1;
      while (a < b) {
        const int c = (a + b) / 2;
        if (cum[c] - base < 0.5 * w) a = c + 1; else b = c;
      }
      int k = a;
      if (k > lo && std::fabs(cum[k - 1] - base - 0.5 * w) <= std::fabs(cum[k] - base - 0.5 * w)) --k;
      const double wl = cum[k] - base, wr = w - wl;
      s.cut = k;
      s.gain = std::log(wl) + std::log(wr) - std::log(w);
      return s;
    };
    auto cmp = [](const Seg& a, const Seg& b) {
      if (a.gain != b.gain) return a.gain < b.gain;
      return a.lo > b.lo;
    };
    std::priority_queue<Seg, std::vector<Seg>, decltype(cmp)> q(cmp);
    q.push(best(0, m - 1));
    while ((int)cuts.size() < max_borders && !q.empty()) {
      const Seg s = q.top();
      q.pop();
      if (s.cut < 0) continue;
      cuts.push_back(s.cut);
      if (s.cut > s.lo) q.push(best(s.lo, s.cut));
      if (s.hi > s.cut + 1) q.push(best(s.cut + 1, s.hi));
    }
    std::sort(cuts.begin(), cuts.end());
  }
  for (int k : cuts) out.push_back(mid(k));
  return out;
}

// The bin of a value: the number of borders below it. A missing value is in
// bin 0.
inline int bin_of(double x, const std::vector<double>& b) {
  if (std::isnan(x)) return 0;
  return (int)(std::lower_bound(b.begin(), b.end(), x) - b.begin());
}

// ---- data ------------------------------------------------------------------

struct Data {
  int n = 0, pf = 0, pc = 0;
  std::vector<std::vector<std::uint8_t>> fbin;   // pf x n
  std::vector<std::vector<int>> ccode;           // pc x n; -1: level not in the training data
};

// A combination of categorical predictors and numeric splits whose joint
// value is treated as one categorical value.
struct Proj {
  std::vector<int> cats;                    // increasing
  std::vector<std::pair<int, int>> fs;      // (numeric predictor, border): the value is bin > border
  std::vector<double> stride;               // mixed-radix place of each element, cats first
  std::unordered_map<std::uint64_t, int> ids;   // joint value -> id
  std::vector<std::uint64_t> keys;          // id -> joint value
  std::vector<int> code;                    // training rows -> id
  std::vector<int> cnt1, tot;               // per id, over all training rows
  int maxtot = 0;
  // bins of the statistics on the training rows: [perm * 3 + prior] ordered
  // (each permutation filled when first needed), and the counter
  std::vector<std::vector<std::uint8_t>> ts;
  std::vector<std::uint8_t> counter;
  // bins on the evaluation rows, filled when first needed: [kind]
  std::vector<std::vector<std::uint8_t>> ev;
  int used = 0;                             // splits of the model that use it
  int used_ts = 0, used_counter = 0;        // ... by the ordered statistics, by the counter
  double place = 1.0;                       // number of possible joint values
  const std::uint32_t* fsbits = nullptr;    // the joint value of its numeric splits per row (while built)
  bool live = false;                        // codes and counter are in memory
  int stamp = -1;                           // last tree that listed it
  std::uint64_t tag = 0;                    // the tag of its statistics (from its name)
  int next_same = -1;                       // the next projection with the same lookup hash
};

std::string proj_name(const Proj& p) {
  std::string s;
  for (int c : p.cats) s += "c" + std::to_string(c) + ";";
  for (const auto& f : p.fs) s += "f" + std::to_string(f.first) + ">" + std::to_string(f.second) + ";";
  return s;
}

const double kPrior[3] = {0.0, 0.5, 1.0};

inline std::uint8_t ctr_bin(double ctr, int nb) {
  int b = (int)std::floor(ctr * nb + 1e-6);
  if (b < 0) b = 0;
  if (b > nb) b = nb;
  return (std::uint8_t)b;
}

// The joint value of a row, or false when one of its categorical values was
// not in the training data.
template <class GetCat, class GetBin>
inline bool proj_key(const Proj& p, GetCat cat, GetBin fbin, std::uint64_t& key) {
  double k = 0.0;
  std::size_t e = 0;
  for (int c : p.cats) {
    const int v = cat(c);
    if (v < 0) return false;
    k += p.stride[e++] * (double)v;
  }
  for (const auto& f : p.fs) k += p.stride[e++] * (fbin(f.first) > f.second ? 1.0 : 0.0);
  key = (std::uint64_t)k;
  return true;
}

struct Split {
  int type;   // 0 numeric, 1 one level of a categorical, 2 target statistic
  int idx;    // predictor, or projection
  int kind;   // statistic: 0, 1, 2 the three priors, 3 the counter
  int bin;    // numeric and statistic: bin > this; categorical: level == this
};

struct Tree {
  std::vector<Split> splits;
  std::vector<double> leaf, leafw;
};

struct Params {
  int loss = 0;            // 0 squared error, 1 logistic
  int iterations = 1000, depth = 6;
  double lr = 0.03, l2 = 3.0, random_strength = 1.0;
  int bootstrap = 3;       // 0 none, 1 Bayesian, 2 Bernoulli, 3 minimal variance sampling
  double subsample = 0.8, bagging_temperature = 1.0, rsm = 1.0;
  int border_count = 254, one_hot_max = 2, max_ctr = 4, ctr_borders = 15, nperm = 4;
  int score = 0;           // 0 cosine, 1 L2
  std::uint64_t seed = 0;
  int nthreads = 1, od_wait = 0;
  bool use_best = true;
  bool has_time = false;   // the rows' own order instead of random permutations
  double model_size_reg = 0.5;
  bool ordered = false;    // boosting_type = "Ordered"
};

// A candidate predictor at one level of a tree.
struct Cand {
  int type, idx, kind;
  const std::uint8_t* bins;   // training rows
  int nbins;                  // bins are 0 .. nbins - 1
  std::uint64_t tag;          // identifies the candidate in the random stream
  double mult;                // factor on the score (the model-size penalty)
  const int* order;           // the rows by bin (ties in row order), or nullptr
  std::vector<double>* store; // a numeric predictor's table, kept from level to level
  int* store_level;           // the level that table is for (-1: none)
};

struct BestOf {
  double score = -std::numeric_limits<double>::infinity();
  int bin = -1;
};

// The best split of each candidate: a histogram of the weighted gradients of
// the sampled rows by (leaf, bin), then every border scored over all leaves.
struct LevelWorker : public RcppParallel::Worker {
  const std::vector<Cand>& cands;
  const std::vector<int>& rows;        // sampled rows
  const std::vector<double>& bg;       // weight * gradient
  const std::vector<double>& bw;       // weight
  const std::vector<int>& leaf;
  const std::vector<int>& lcnt;        // sampled rows in each leaf
  const std::vector<int>& rows_small;  // sampled rows in the smaller child of each parent leaf
  const std::vector<unsigned char>& small_upper;   // per parent: is that the child with the new bit set
  int nleaf;
  double lambda, noise_sd;
  int score;
  std::uint64_t seed, tree, level;
  std::vector<BestOf>& out;
  rr::FpEnv fp;

  LevelWorker(const std::vector<Cand>& cands_, const std::vector<int>& rows_,
              const std::vector<double>& bg_, const std::vector<double>& bw_,
              const std::vector<int>& leaf_, const std::vector<int>& lcnt_,
              const std::vector<int>& rows_small_,
              const std::vector<unsigned char>& small_upper_, int nleaf_, double lambda_,
              double noise_sd_, int score_, std::uint64_t seed_,
              std::uint64_t tree_, std::uint64_t level_, std::vector<BestOf>& out_)
    : cands(cands_), rows(rows_), bg(bg_), bw(bw_), leaf(leaf_), lcnt(lcnt_), rows_small(rows_small_),
      small_upper(small_upper_), nleaf(nleaf_),
      lambda(lambda_), noise_sd(noise_sd_), score(score_), seed(seed_),
      tree(tree_), level(level_), out(out_) {}

  // The same scores when the rows are few against (leaves x bins): the rows
  // are walked in bin order and each leaf collects its filled bins as a short
  // list, instead of a table that is mostly zeros. Every sum is formed in
  // the order of the table version, so the result is the same number.
  struct Scratch {   // one per thread
    std::vector<int> ev_start, ev_fill, ev_bin;
    std::vector<double> ev_s, ev_w, snum, sden;
    std::vector<unsigned char> sdiv;
  };
  void sparse(const Cand& c, std::size_t ci, Scratch& z) const {
    std::vector<int>& ev_start = z.ev_start;
    std::vector<int>& ev_fill = z.ev_fill;
    std::vector<int>& ev_bin = z.ev_bin;
    std::vector<double>& ev_s = z.ev_s;
    std::vector<double>& ev_w = z.ev_w;
    std::vector<double>& snum = z.snum;
    std::vector<double>& sden = z.sden;
    std::vector<unsigned char>& sdiv = z.sdiv;
    const int nb = c.nbins, ncut = nb - 1;
    const std::size_t nr = rows.size();
    ev_start.resize(nleaf + 1);
    ev_fill.resize(nleaf);
    ev_start[0] = 0;
    for (int l = 0; l < nleaf; ++l) {
      ev_start[l + 1] = ev_start[l] + lcnt[l];
      ev_fill[l] = ev_start[l];
    }
    ev_bin.resize(nr);
    ev_s.resize(nr);
    ev_w.resize(nr);
    const std::uint8_t* bins = c.bins;
    const int n = (int)leaf.size();
    for (int t = 0; t < n; ++t) {
      const int i = c.order[t];
      if (!(bw[i] > 0.0)) continue;
      const int l = leaf[i], b = bins[i], f = ev_fill[l];
      if (f > ev_start[l] && ev_bin[f - 1] == b) {
        ev_s[f - 1] += bg[i];
        ev_w[f - 1] += bw[i];
      } else {
        ev_bin[f] = b;
        ev_s[f] = bg[i];
        ev_w[f] = bw[i];
        ev_fill[l] = f + 1;
      }
    }
    snum.assign(ncut, 0.0);
    sden.assign(ncut, 0.0);
    sdiv.assign(ncut, 0);
    const double lam = lambda;
    for (int l = 0; l < nleaf; ++l) {
      const int e0 = ev_start[l], e1 = ev_fill[l];
      if (e1 == e0) continue;
      double ts = 0.0, tw = 0.0;
      for (int e = e0; e < e1; ++e) { ts += ev_s[e]; tw += ev_w[e]; }
      double s = 0.0, w = 0.0;
      double a1 = ts / (tw + lam);
      double cn = score == 0 ? 0.0 * 0.0 + ts * a1 : 0.0 * (0.0 / (0.0 + lam)) + ts * (ts / (tw + lam));
      double cd = 0.0 * 0.0 * 0.0 + tw * a1 * a1;
      unsigned char cv = 0;
      int k = 0;
      for (int e = e0; e <= e1; ++e) {
        // borders below the next filled bin keep the current terms
        const int upto = e < e1 ? std::min(ev_bin[e], ncut) : ncut;
        for (; k < upto; ++k) { snum[k] += cn; sden[k] += cd; sdiv[k] |= cv; }
        if (e == e1 || k >= ncut) break;
        s += ev_s[e];
        w += ev_w[e];
        const double s1 = ts - s, w1 = tw - w;
        const double a0 = s / (w + lam);
        a1 = s1 / (w1 + lam);
        if (score == 0) {
          cn = s * a0 + s1 * a1;
          cd = w * a0 * a0 + w1 * a1 * a1;
        } else {
          cn = s * (s / (w + lam)) + s1 * (s1 / (w1 + lam));
        }
        cv = (unsigned char)((w > 0.0) & (w1 > 0.0));
      }
    }
    BestOf best;
    const std::uint64_t nh = hkey(seed, tree * 64 + level, c.tag, 0);
    for (int k = 0; k < ncut; ++k) {
      if (!sdiv[k]) continue;
      double sc = score == 0 ? (sden[k] > 0.0 ? snum[k] / std::sqrt(sden[k]) : 0.0) : snum[k];
      sc *= c.mult;
      if (noise_sd > 0.0) {
        if (sc + kGaussMax * noise_sd <= best.score) continue;
        sc += noise_sd * gauss(mix64(nh + ((std::uint64_t)k + 1) * 0x9E3779B97F4A7C15ull));
      }
      if (sc > best.score) {
        best.score = sc;
        best.bin = k;
      }
    }
    out[ci] = best;
  }

  struct Dense {   // one per thread
    std::vector<double> h, cs, cw, num, den;
    std::vector<unsigned char> div;
    Dense() : cs(256), cw(256), num(256), den(256), div(256) {}
  };

  // The best border of a candidate from its table H: (sum of weight *
  // gradient, sum of weight) by (leaf, bin). num and den are the two sums of
  // the score of each border, over the leaves in order.
  void score_dense(const Cand& c, const double* H, std::size_t ci, Dense& z) const {
    score_sums(c, H, z.num.data(), z.den.data(), z.div.data(), z);
    pick(c, z.num.data(), z.den.data(), z.div.data(), ci);
  }

  // num, den and div of score_dense(): ncut values each.
  void score_sums(const Cand& c, const double* H, double* num, double* den, unsigned char* div,
                  Dense& z) const {
    const int nb = c.nbins;
    const int ncut = c.type == 1 ? nb : nb - 1;
    double* cs = z.cs.data();
    double* cw = z.cw.data();
    for (int k = 0; k < ncut; ++k) { num[k] = 0.0; den[k] = 0.0; div[k] = 0; }
    const double lam = lambda;
    for (int l = 0; l < nleaf; ++l) {
      const double* hl = H + (std::size_t)l * nb * 2;
      // running sums over the bins; the totals are the last ones
      double ts = 0.0, tw = 0.0;
      int filled = 0;
      for (int k = 0; k < nb; ++k) {
        ts += hl[2 * k];
        tw += hl[2 * k + 1];
        cs[k] = ts;
        cw[k] = tw;
        filled += hl[2 * k + 1] != 0.0;
      }
      if (filled == 0) continue;   // an empty leaf adds nothing to any border
      if (c.type != 1 && filled * 4 < ncut) {
        // Few bins hold rows: the leaf's terms change only at those bins,
        // so they are recomputed there and repeated in between. The values
        // are the ones the loop below would compute.
        double a1 = ts / (tw + lam);
        double cn = score == 0 ? 0.0 * 0.0 + ts * a1 : 0.0 * (0.0 / (0.0 + lam)) + ts * (ts / (tw + lam));
        double cd = 0.0 * 0.0 * 0.0 + tw * a1 * a1;
        unsigned char cv = 0;
        for (int k = 0; k < ncut; ++k) {
          if (hl[2 * k + 1] != 0.0 || hl[2 * k] != 0.0) {
            const double s = cs[k], w = cw[k];
            const double s1 = ts - s, w1 = tw - w;
            const double a0 = s / (w + lam);
            a1 = s1 / (w1 + lam);
            if (score == 0) {
              cn = s * a0 + s1 * a1;
              cd = w * a0 * a0 + w1 * a1 * a1;
            } else {
              cn = s * (s / (w + lam)) + s1 * (s1 / (w1 + lam));
            }
            cv = (unsigned char)((w > 0.0) & (w1 > 0.0));
          }
          num[k] += cn;
          den[k] += cd;
          div[k] |= cv;
        }
        continue;
      }
      if (c.type == 1) {
        // one level against the rest
        for (int k = 0; k < ncut; ++k) { cs[k] = ts - hl[2 * k]; cw[k] = tw - hl[2 * k + 1]; }
      }
      double* __restrict__ np_ = num;
      double* __restrict__ dp_ = den;
      unsigned char* __restrict__ vp = div;
      const double* __restrict__ sp = cs;
      const double* __restrict__ wp = cw;
      if (score == 0) {
        for (int k = 0; k < ncut; ++k) {
          const double s0 = sp[k], w0 = wp[k], s1 = ts - s0, w1 = tw - w0;
          const double a0 = s0 / (w0 + lam), a1 = s1 / (w1 + lam);
          np_[k] += s0 * a0 + s1 * a1;
          dp_[k] += w0 * a0 * a0 + w1 * a1 * a1;
          vp[k] |= (unsigned char)((w0 > 0.0) & (w1 > 0.0));
        }
      } else {
        for (int k = 0; k < ncut; ++k) {
          const double s0 = sp[k], w0 = wp[k], s1 = ts - s0, w1 = tw - w0;
          np_[k] += s0 * (s0 / (w0 + lam)) + s1 * (s1 / (w1 + lam));
          vp[k] |= (unsigned char)((w0 > 0.0) & (w1 > 0.0));
        }
      }
    }
  }

  // The best border from num, den and div: each border's score, times the
  // candidate's factor, plus its noise.
  void pick(const Cand& c, const double* num, const double* den, const unsigned char* div,
            std::size_t ci) const {
    const int ncut = c.type == 1 ? c.nbins : c.nbins - 1;
    BestOf best;
    const std::uint64_t nh = hkey(seed, tree * 64 + level, c.tag, 0);
    for (int k = 0; k < ncut; ++k) {
      if (!div[k]) continue;
      double sc = score == 0 ? (den[k] > 0.0 ? num[k] / std::sqrt(den[k]) : 0.0) : num[k];
      sc *= c.mult;
      if (noise_sd > 0.0) {
        // no draw can lift this border above the best so far: skip the draw
        if (sc + kGaussMax * noise_sd <= best.score) continue;
        sc += noise_sd * gauss(mix64(nh + ((std::uint64_t)k + 1) * 0x9E3779B97F4A7C15ull));
      }
      if (sc > best.score) {
        best.score = sc;
        best.bin = k;
      }
    }
    out[ci] = best;
  }

  // Ordered boosting: the step a row is scored with comes only from rows
  // before it in the permutation. The permutation is cut into segments;
  // segment j's model is fitted on its first blen[j] rows (the body) and
  // scores the rows from blen[j] to tlen[j] (the tail). A tail row's step
  // is the mean gradient of the body rows in its leaf under that model, and
  // the score compares these steps with the tail rows' own gradients.
  struct Ordered {
    const int* order = nullptr;            // the rows in permutation order
    int nseg = 0;
    const int* blen = nullptr;
    const int* tlen = nullptr;
    const std::size_t* boff = nullptr;     // where segment j's body starts in bgb
    const double* bgb = nullptr;           // weight * gradient of the body rows, segment by segment
  };
  const Ordered* ord = nullptr;

  // num, den and div of a candidate under ordered boosting, as score_sums().
  void ordered_sums(const Cand& c, double* num, double* den, unsigned char* div, Dense& z) const {
    const int nb = c.nbins;
    const int ncut = c.type == 1 ? nb : nb - 1;
    for (int k = 0; k < ncut; ++k) { num[k] = 0.0; den[k] = 0.0; div[k] = 0; }
    const std::size_t sz = (std::size_t)nleaf * nb * 2;
    z.h.resize(2 * sz);
    double* hb = z.h.data();
    double* ht = hb + sz;
    const int* lf = leaf.data();
    const double* g = bg.data();
    const double* w = bw.data();
    const std::uint8_t* bins = c.bins;
    const int* order = ord->order;
    const double lam = lambda;
    for (int j = 0; j < ord->nseg; ++j) {
      std::fill(hb, hb + 2 * sz, 0.0);
      const int b = ord->blen[j], e = ord->tlen[j];
      const double* gb = ord->bgb + ord->boff[j];
      for (int p = 0; p < b; ++p) {
        const int i = order[p];
        const double wi = w[i];
        if (!(wi > 0.0)) continue;
        double* cell = hb + ((std::size_t)lf[i] * nb + bins[i]) * 2;
        cell[0] += gb[p];
        cell[1] += wi;
      }
      for (int p = b; p < e; ++p) {
        const int i = order[p];
        const double wi = w[i];
        if (!(wi > 0.0)) continue;
        double* cell = ht + ((std::size_t)lf[i] * nb + bins[i]) * 2;
        cell[0] += g[i];
        cell[1] += wi;
      }
      // the last segment holds every row: whether a border divides a leaf
      // is read there
      const bool last = j == ord->nseg - 1;
      for (int l = 0; l < nleaf; ++l) {
        const double* bl = hb + (std::size_t)l * nb * 2;
        const double* tl = ht + (std::size_t)l * nb * 2;
        double bs = 0.0, bwt = 0.0, ts = 0.0, tw = 0.0;
        for (int k = 0; k < nb; ++k) {
          bs += bl[2 * k];
          bwt += bl[2 * k + 1];
          ts += tl[2 * k];
          tw += tl[2 * k + 1];
        }
        if (tw == 0.0 && !(last && bwt > 0.0)) continue;   // adds nothing
        double cbs = 0.0, cbw = 0.0, cts = 0.0, ctw = 0.0;
        for (int k = 0; k < ncut; ++k) {
          double s0b, w0b, s0t, w0t;
          if (c.type == 1) {   // one level against the rest
            s0b = bs - bl[2 * k];
            w0b = bwt - bl[2 * k + 1];
            s0t = ts - tl[2 * k];
            w0t = tw - tl[2 * k + 1];
          } else {
            cbs += bl[2 * k];
            cbw += bl[2 * k + 1];
            cts += tl[2 * k];
            ctw += tl[2 * k + 1];
            s0b = cbs;
            w0b = cbw;
            s0t = cts;
            w0t = ctw;
          }
          const double s1b = bs - s0b, w1b = bwt - w0b, s1t = ts - s0t, w1t = tw - w0t;
          const double a0 = s0b / (w0b + lam), a1 = s1b / (w1b + lam);
          num[k] += s0t * a0 + s1t * a1;
          den[k] += w0t * a0 * a0 + w1t * a1 * a1;
          if (last) div[k] |= (unsigned char)((w0b + w0t > 0.0) & (w1b + w1t > 0.0));
        }
      }
    }
  }

  // The best split of candidate c0 (a numeric or one-level predictor).
  void one(std::size_t c0, Dense& dense, Scratch& scratch) const {
    if (ord) {
      ordered_sums(cands[c0], dense.num.data(), dense.den.data(), dense.div.data(), dense);
      pick(cands[c0], dense.num.data(), dense.den.data(), dense.div.data(), c0);
      return;
    }
    const int* lf = leaf.data();
    const double* g = bg.data();
    const double* w = bw.data();
    const Cand& c = cands[c0];
    const int nb = c.nbins;
    if (c.order != nullptr && rows.size() * 2 < (std::size_t)nleaf * nb) {
      sparse(c, c0, scratch);
      return;
    }
    const std::size_t sz = (std::size_t)nleaf * nb * 2;
    if (c.store != nullptr && rows.size() * 2 >= (std::size_t)nleaf * nb) {
      // A numeric predictor with many rows per cell keeps its table. From
      // the second level on only the rows of the smaller child of each
      // parent leaf are added up; the other child is the parent less that.
      std::vector<double>& H = *c.store;
      const std::uint8_t* bins = c.bins;
      const int half = nleaf >> 1;
      if (level > 0 && *c.store_level == (int)level - 1 && H.size() == sz / 2 &&
          rows.size() >= (std::size_t)nleaf * nb) {
        H.resize(sz, 0.0);
        double* hp = H.data();
        for (int i : rows_small) {
          double* cell = hp + ((std::size_t)((lf[i] & (half - 1)) + half) * nb + bins[i]) * 2;
          cell[0] += g[i];
          cell[1] += w[i];
        }
        const std::size_t per = (std::size_t)nb * 2;
        for (int p = 0; p < half; ++p) {
          double* lo = hp + (std::size_t)p * per;
          double* up = hp + (std::size_t)(p + half) * per;
          if (small_upper[p]) {
            for (std::size_t k = 0; k < per; ++k) lo[k] -= up[k];
          } else {
            for (std::size_t k = 0; k < per; ++k) {
              const double small = up[k];
              up[k] = lo[k] - small;
              lo[k] = small;
            }
          }
        }
      } else {
        H.assign(sz, 0.0);
        double* hp = H.data();
        for (int i : rows) {
          double* cell = hp + ((std::size_t)lf[i] * nb + bins[i]) * 2;
          cell[0] += g[i];
          cell[1] += w[i];
        }
      }
      *c.store_level = (int)level;
      score_dense(c, H.data(), c0, dense);
      return;
    }
    dense.h.assign(sz, 0.0);
    double* hp = dense.h.data();
    const std::uint8_t* bins = c.bins;
    for (int i : rows) {
      double* cell = hp + ((std::size_t)lf[i] * nb + bins[i]) * 2;
      cell[0] += g[i];
      cell[1] += w[i];
    }
    score_dense(c, hp, c0, dense);
  }

  // The four statistics of a combination (c4[0..3], the same number of
  // bins) in one pass over the rows: num, den and div of each, ncut values
  // each, one after the other. Their factors and noise come later, in pick().
  void four(const Cand* c4, double* num, double* den, unsigned char* div, Dense& dense) const {
    if (ord) {
      const int ncut4 = c4[0].nbins - 1;
      for (int j = 0; j < 4; ++j)
        ordered_sums(c4[j], num + j * ncut4, den + j * ncut4, div + j * ncut4, dense);
      return;
    }
    const int* lf = leaf.data();
    const double* g = bg.data();
    const double* w = bw.data();
    const int nb = c4[0].nbins, ncut = nb - 1;
    const std::size_t sz = (std::size_t)nleaf * nb * 2;
    dense.h.assign(sz * 4, 0.0);
    double* hp = dense.h.data();
    const std::uint8_t* b0 = c4[0].bins;
    const std::uint8_t* b1 = c4[1].bins;
    const std::uint8_t* b2 = c4[2].bins;
    const std::uint8_t* b3 = c4[3].bins;
    for (int i : rows) {
      const std::size_t base = (std::size_t)lf[i] * nb;
      const double gi_ = g[i], wi = w[i];
      double* q0 = hp + (base + b0[i]) * 2;
      double* q1 = hp + sz + (base + b1[i]) * 2;
      double* q2 = hp + 2 * sz + (base + b2[i]) * 2;
      double* q3 = hp + 3 * sz + (base + b3[i]) * 2;
      q0[0] += gi_; q0[1] += wi;
      q1[0] += gi_; q1[1] += wi;
      q2[0] += gi_; q2[1] += wi;
      q3[0] += gi_; q3[1] += wi;
    }
    for (int j = 0; j < 4; ++j)
      score_sums(c4[j], hp + sz * j, num + j * ncut, den + j * ncut, div + j * ncut, dense);
  }

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    Dense dense;
    Scratch scratch;
    for (std::size_t ci = begin; ci < end; ++ci) one(ci, dense, scratch);
  }
};

// A table from joint values to ids for build_codes() when the joint values
// are too many for a direct table: open addressing with linear probing,
// at most half full (n rows give at most n distinct values). Kept between
// builds so that each build only clears it.
struct KeyTable {
  std::vector<std::uint64_t> key;
  std::vector<int> id;                      // -1: empty
  std::uint64_t mask = 0;
  void reset(int n) {
    std::size_t cap = 16;
    while (cap < 2 * (std::size_t)n) cap *= 2;
    if (cap != id.size()) {
      key.assign(cap, 0);
      id.assign(cap, -1);
    } else {
      std::fill(id.begin(), id.end(), -1);
    }
    mask = cap - 1;
  }
  // the slot holding `k`, or the empty slot where it belongs
  std::size_t find(std::uint64_t k) const {
    std::size_t s = (std::size_t)(mix64(k) & mask);
    while (id[s] >= 0 && key[s] != k) s = (s + 1) & mask;
    return s;
  }
};

struct Fitter {
  const Params& P;
  Data tr, ev;
  bool has_ev = false;
  std::vector<double> y, w, yev, wev;
  std::vector<std::vector<double>> borders;
  std::vector<int> ccard;                         // levels of each categorical
  std::vector<std::vector<std::uint8_t>> ccode8;  // one-hot predictors only
  std::vector<std::vector<int>> forder;           // rows of each numeric predictor by bin
  std::vector<std::vector<double>> fhist;         // table of each numeric predictor at the last level
  std::vector<int> fhist_level;
  std::vector<int> tcls;                          // upper class of the response
  std::vector<double> inv_count;                  // ctr_borders / (count + 1)
  std::vector<std::vector<int>> perm;             // nperm permutations of the rows
  std::vector<std::vector<std::uint8_t>> pcls;    // tcls of the rows in the order of each permutation
  std::vector<std::vector<int>> ppos;             // the position of each row in each permutation
  std::vector<Proj> projs;
  std::unordered_map<std::uint64_t, int> proj_of;   // lookup hash -> first projection with it
  std::map<std::vector<std::pair<int, int>>, std::vector<std::uint32_t>> fsbits_cache;   // per tree
  std::vector<Tree> trees;
  // hash tables of build_codes(), one per build running at once
  mutable std::mutex tables_mu;
  mutable std::vector<std::unique_ptr<KeyTable>> tables;
  // the workers of the parallel passes, while fit() runs with more than one
  // thread; none otherwise, and the passes run on the calling thread
  std::unique_ptr<rr::BtPool> pool;
  std::vector<double> F, Fev, evhist;
  std::vector<double> ofit;   // ordered boosting: each training row's prediction from rows before it
  double bias = 0.0, wsum = 0.0;
  int best_iter = 0;

  explicit Fitter(const Params& p) : P(p) {}

  bool is_onehot(int c) const { return ccard[c] <= P.one_hot_max; }

  // The index of a projection, registered when it is new (its codes and
  // statistics are built by build_codes() and build_ts()). -1 when its joint
  // values would not fit in an exact integer.
  int get_proj(const std::vector<int>& cats, const std::vector<std::pair<int, int>>& fs) {
    // a hash of the combination finds it; equal elements confirm it
    std::uint64_t h = mix64((std::uint64_t)cats.size() * 0x10001ull + (std::uint64_t)fs.size());
    for (int c : cats) h = mix64(h ^ (std::uint64_t)(std::uint32_t)c);
    for (const auto& f : fs)
      h = mix64(h ^ (((std::uint64_t)(std::uint32_t)f.first << 32) | (std::uint64_t)(std::uint32_t)f.second));
    auto it = proj_of.find(h);
    const int head = it != proj_of.end() ? it->second : -1;
    for (int k = head; k >= 0; k = projs[(std::size_t)k].next_same)
      if (projs[(std::size_t)k].cats == cats && projs[(std::size_t)k].fs == fs) return k;
    Proj p;
    p.cats = cats;
    p.fs = fs;
    double place = 1.0;
    for (int c : cats) {
      p.stride.push_back(place);
      place *= (double)ccard[c];
    }
    for (std::size_t e = 0; e < fs.size(); ++e) {
      p.stride.push_back(place);
      place *= 2.0;
    }
    if (!(place < 9.0e15)) return -1;
    p.place = place;
    p.ts.assign((std::size_t)P.nperm * 3, std::vector<std::uint8_t>());
    p.ev.assign(4, std::vector<std::uint8_t>());
    std::uint64_t nh = 1469598103934665603ull;   // FNV-1a of the name
    for (unsigned char ch : proj_name(p)) nh = (nh ^ ch) * 1099511628211ull;
    p.tag = ((std::uint64_t)2 << 40) + (mix64(nh) % ((std::uint64_t)1 << 36)) * 4;
    p.next_same = head;
    projs.push_back(std::move(p));
    const int id = (int)projs.size() - 1;
    proj_of[h] = id;
    return id;
  }

  // The codes of the training rows (ids in order of first appearance), the
  // counts over all rows and the counter statistic. Touches only `p`, so
  // different projections can be built at the same time. Rebuilding a
  // projection whose arrays were dropped gives the same ids again.
  void build_codes(Proj& p) const {
    build_dedup(p);
    build_counts(p);
  }

  // The first stage of build_codes(): the ids of the joint values (p.keys)
  // and the codes of the training rows (p.code). build_ts() needs only this.
  void build_dedup(Proj& p) const {
    const int n = tr.n;
    p.code.resize(n);
    p.keys.clear();
    const bool direct = p.place <= std::max(65536.0, 4.0 * (double)n);
    std::vector<int> table;
    std::unique_ptr<KeyTable> map;
    if (direct) {
      table.assign((std::size_t)p.place, -1);
    } else {
      {
        std::lock_guard<std::mutex> lock(tables_mu);
        if (!tables.empty()) {
          map = std::move(tables.back());
          tables.pop_back();
        }
      }
      if (!map) map.reset(new KeyTable());
      map->reset(n);
    }
    // the joint value of a row: its categorical codes in mixed radix, then
    // the bits of the numeric splits
    const std::size_t nc = p.cats.size();
    const int* c0 = nc > 0 ? tr.ccode[p.cats[0]].data() : nullptr;
    const int* c1p = nc > 1 ? tr.ccode[p.cats[1]].data() : nullptr;
    const std::uint64_t s1 = nc > 1 ? (std::uint64_t)p.stride[1] : 0;
    const std::uint64_t sf = p.fs.empty() ? 0 : (std::uint64_t)p.stride[nc];
    const std::uint32_t* fb = p.fsbits;
    for (int i = 0; i < n; ++i) {
      std::uint64_t key = c0 ? (std::uint64_t)c0[i] : 0;
      if (c1p) key += s1 * (std::uint64_t)c1p[i];
      for (std::size_t e = 2; e < nc; ++e)
        key += (std::uint64_t)p.stride[e] * (std::uint64_t)tr.ccode[p.cats[e]][i];
      if (fb) key += sf * (std::uint64_t)fb[i];
      int id;
      if (direct) {
        id = table[key];
        if (id < 0) {
          id = (int)p.keys.size();
          table[key] = id;
          p.keys.push_back(key);
        }
      } else {
        const std::size_t s = map->find(key);
        id = map->id[s];
        if (id < 0) {
          id = (int)p.keys.size();
          map->key[s] = key;
          map->id[s] = id;
          p.keys.push_back(key);
        }
      }
      p.code[i] = id;
    }
    if (map) {
      std::lock_guard<std::mutex> lock(tables_mu);
      tables.push_back(std::move(map));
    }
  }

  // The second stage of build_codes(), after build_dedup(): the counts of
  // each id over all rows and the counter statistic. Reads p.code and
  // writes only what build_ts() does not read, so the two can run at once.
  void build_counts(Proj& p) const {
    const int n = tr.n;
    const int m = (int)p.keys.size();
    p.cnt1.assign(m, 0);
    p.tot.assign(m, 0);
    for (int i = 0; i < n; ++i) {
      p.tot[p.code[i]] += 1;
      p.cnt1[p.code[i]] += tcls[i];
    }
    p.maxtot = *std::max_element(p.tot.begin(), p.tot.end());
    const int nb = P.ctr_borders;
    std::vector<std::uint8_t> cbin(m);
    for (int k = 0; k < m; ++k) cbin[k] = ctr_bin((double)p.tot[k] / ((double)p.maxtot + 1.0), nb);
    p.counter.resize(n);
    for (int i = 0; i < n; ++i) p.counter[i] = cbin[p.code[i]];
    p.live = true;
  }

  // The ordered statistics of permutation r: the bins of the three priors.
  void build_ts(Proj& p, int r) const {
    if (!p.ts[(std::size_t)r * 3].empty()) return;
    const int n = tr.n, m = (int)p.keys.size(), nb = P.ctr_borders;
    // the two counts of an id side by side: one cache line per row
    std::vector<int> cc(2 * (std::size_t)m, 0);
    std::uint8_t* out[3];
    for (int k = 0; k < 3; ++k) {
      p.ts[(std::size_t)r * 3 + k].resize(n);
      out[k] = p.ts[(std::size_t)r * 3 + k].data();
    }
    const int* order = perm[r].data();
    const double* inv = inv_count.data();   // inv[c] = nb / (c + 1)
    const int* code = p.code.data();
    const std::uint8_t* cls = pcls[r].data();   // cls[t] = tcls[order[t]]
    // the three bins of the t-th row of the permutation, packed in one word
    // and written in permutation order, then read back in row order: one
    // scattered access per row where there were three scattered stores
    std::vector<std::uint32_t> packed(n);
    std::uint32_t* pk = packed.data();
    for (int t = 0; t < n; ++t) {
      const int id = code[order[t]];
      int* c = cc.data() + 2 * (std::size_t)id;
      const int c1 = c[0], ct = c[1];
      // floor(nb * (c1 + prior) / (ct + 1) + 1e-6): never above nb, never negative
      const double q = inv[ct], a = (double)c1;
      const std::uint32_t b0 = (std::uint8_t)(int)(a * q + 1e-6);
      const std::uint32_t b1 = (std::uint8_t)(int)((a + 0.5) * q + 1e-6);
      const std::uint32_t b2 = (std::uint8_t)(int)((a + 1.0) * q + 1e-6);
      pk[t] = b0 | (b1 << 8) | (b2 << 16);
      c[0] = c1 + cls[t];
      c[1] = ct + 1;
    }
    const int* pos = ppos[r].data();   // pos[order[t]] = t
    std::uint8_t* o0 = out[0];
    std::uint8_t* o1 = out[1];
    std::uint8_t* o2 = out[2];
    for (int i = 0; i < n; ++i) {
      const std::uint32_t v = pk[pos[i]];
      o0[i] = (std::uint8_t)(v & 0xFFu);
      o1[i] = (std::uint8_t)((v >> 8) & 0xFFu);
      o2[i] = (std::uint8_t)((v >> 16) & 0xFFu);
    }
  }

  // Makes the listed projections ready for permutation r (or for every
  // permutation with r < 0), several at a time.
  void prepare(const std::vector<int>& list, int r) {
    const std::vector<int> todo = pending(list, r);
    if (todo.empty()) return;
    set_fsbits(todo);
    on_pool(todo.size(), true, [&](std::size_t k) {
      Proj& p = projs[todo[k]];
      if (!p.live) build_codes(p);
      if (r >= 0) build_ts(p, r);
      else for (int q = 0; q < P.nperm; ++q) build_ts(p, q);
    });
  }

  // The listed projections that are not ready for permutation r (for every
  // permutation with r < 0).
  std::vector<int> pending(const std::vector<int>& list, int r) const {
    std::vector<int> todo;
    for (int pi : list) {
      const Proj& p = projs[pi];
      bool ready = p.live;
      if (ready) {
        if (r >= 0) ready = !p.ts[(std::size_t)r * 3].empty();
        else for (int q = 0; q < P.nperm; ++q) if (p.ts[(std::size_t)q * 3].empty()) ready = false;
      }
      if (!ready) todo.push_back(pi);
    }
    return todo;
  }

  // Before the projections in todo are built: the joint value of each
  // distinct set of numeric splits, once per set.
  void set_fsbits(const std::vector<int>& todo) {
    for (int pi : todo) {
      Proj& p = projs[pi];
      p.fsbits = nullptr;
      if (p.live || p.fs.empty()) continue;
      auto it = fsbits_cache.find(p.fs);
      if (it == fsbits_cache.end()) {
        std::vector<std::uint32_t> bits(tr.n, 0u);
        const std::vector<std::pair<int, int>>& fs = p.fs;
        std::uint32_t* bp = bits.data();
        per_row((std::size_t)tr.n, true, [&](std::size_t lo, std::size_t hi) {
          for (std::size_t e = 0; e < fs.size(); ++e) {
            const std::uint8_t* b = tr.fbin[fs[e].first].data();
            const int border = fs[e].second;
            for (std::size_t i = lo; i < hi; ++i) bp[i] |= (std::uint32_t)(b[i] > border) << e;
          }
        });
        it = fsbits_cache.emplace(p.fs, std::move(bits)).first;
      }
      p.fsbits = it->second.data();
    }
  }

  // Drops the arrays of the combinations that have not been listed for the
  // longest, beyond `keep` of them; the counts stay, and a dropped
  // projection is rebuilt when it is listed again.
  void evict(int tree, std::size_t keep) {
    std::vector<std::pair<int, int>> live;   // (stamp, index)
    for (std::size_t k = 0; k < projs.size(); ++k) {
      const Proj& p = projs[k];
      if (p.live && p.cats.size() + p.fs.size() > 1 && p.stamp < tree) live.emplace_back(p.stamp, (int)k);
    }
    if (live.size() <= keep) return;
    std::sort(live.begin(), live.end());
    for (std::size_t k = 0; k + keep < live.size(); ++k) {
      Proj& p = projs[live[k].second];
      std::vector<int>().swap(p.code);
      std::vector<std::uint8_t>().swap(p.counter);
      for (auto& v : p.ts) std::vector<std::uint8_t>().swap(v);
      p.live = false;
      if (p.used <= 0) {
        std::vector<std::uint64_t>().swap(p.keys);
        std::vector<int>().swap(p.cnt1);
        std::vector<int>().swap(p.tot);
        p.ids.clear();
        for (auto& v : p.ev) std::vector<std::uint8_t>().swap(v);
      }
    }
  }

  void ensure_ids(Proj& p) const {
    if (!p.ids.empty()) return;
    for (std::size_t e = 0; e < p.keys.size(); ++e) p.ids.emplace(p.keys[e], (int)e);
  }

  // The bins of a statistic on the evaluation rows, from the counts of all
  // training rows.
  const std::vector<std::uint8_t>& ev_bins(int pi, int kind) {
    Proj& p = projs[pi];
    std::vector<std::uint8_t>& b = p.ev[kind];
    if (!b.empty() || ev.n == 0) return b;
    ensure_ids(p);
    b.resize(ev.n);
    const int nb = P.ctr_borders;
    for (int i = 0; i < ev.n; ++i) {
      std::uint64_t key = 0;
      int c1 = 0, ct = 0;
      if (proj_key(p, [&](int c) { return ev.ccode[c][i]; },
                   [&](int f) { return (int)ev.fbin[f][i]; }, key)) {
        auto f = p.ids.find(key);
        if (f != p.ids.end()) {
          c1 = p.cnt1[f->second];
          ct = p.tot[f->second];
        }
      }
      b[i] = kind == 3 ? ctr_bin((double)ct / ((double)p.maxtot + 1.0), nb)
                       : ctr_bin(((double)c1 + kPrior[kind]) / ((double)ct + 1.0), nb);
    }
    return b;
  }

  // Runs f(lo, hi) over the rows [0, n): on P.nthreads threads, in fixed
  // chunks, when par is set and n is large. f may only compute values of row
  // i from row i, so the result is the same for every thread count; sums over
  // rows go through per_chunk, one partial sum per fixed chunk.
  template <class F> void per_row(std::size_t n, bool par, const F& f) const {
    if (par && pool && n >= 16384) {
      const std::size_t nck = (n + kRowChunk - 1) / kRowChunk;
      pool->run((int)nck, [&](int k) {
        const std::size_t lo = (std::size_t)k * kRowChunk;
        f(lo, std::min(n, lo + kRowChunk));
      });
    } else {
      f((std::size_t)0, n);
    }
  }

  // Rows per chunk of per_chunk's callers: fixed, so the chunks, and what
  // is kept per chunk, are the same for every thread count.
  static constexpr std::size_t kRowChunk = 8192;

  // Runs f(k) for every chunk index k in [0, nchunk): on P.nthreads threads
  // when par is set and there is more than one chunk. f may write only what
  // belongs to chunk k; the caller combines the chunks in chunk order.
  template <class F> void per_chunk(std::size_t nchunk, bool par, const F& f) const {
    on_pool(nchunk, par, f);
  }

  // Runs f(k) for every task k in [0, ntask): on the pool when par is set
  // and there is one, else in order on the calling thread. The tasks may
  // run in any order and at once.
  template <class F> void on_pool(std::size_t ntask, bool par, const F& f) const {
    if (par && pool && ntask > 1) {
      pool->run((int)ntask, [&](int k) { f((std::size_t)k); });
    } else {
      for (std::size_t k = 0; k < ntask; ++k) f(k);
    }
  }

  // par: the caller is the main thread, outside any parallel region.
  void gradients(const std::vector<double>& f, const std::vector<double>& yy,
                 std::vector<double>& g, std::vector<double>& h, bool par = false) const {
    const std::size_t n = f.size();
    g.resize(n);
    h.resize(n);
    const double* fp = f.data();
    const double* yp = yy.data();
    double* gp = g.data();
    double* hp = h.data();
    if (P.loss == 0) {
      gradient_rows(fp, yp, gp, hp, 0, n);
    } else {
      per_row(n, par, [&](std::size_t lo, std::size_t hi) { gradient_rows(fp, yp, gp, hp, lo, hi); });
    }
  }

  // The gradients and hessians of the rows [lo, hi), each from its own row.
  void gradient_rows(const double* fp, const double* yp, double* gp, double* hp,
                     std::size_t lo, std::size_t hi) const {
    if (P.loss == 0) {
      for (std::size_t i = lo; i < hi; ++i) { gp[i] = yp[i] - fp[i]; hp[i] = 1.0; }
    } else {
      for (std::size_t i = lo; i < hi; ++i) {
        const double p = 1.0 / (1.0 + std::exp(-fp[i]));
        gp[i] = yp[i] - p;
        hp[i] = p * (1.0 - p);
      }
    }
  }

  double metric(const std::vector<double>& f, const std::vector<double>& yy,
                const std::vector<double>& ww) const {
    double s = 0.0, sw = 0.0;
    for (std::size_t i = 0; i < f.size(); ++i) {
      double l;
      if (P.loss == 0) {
        l = (yy[i] - f[i]) * (yy[i] - f[i]);
      } else {
        // log(1 + exp(f)) - y f, without overflow
        l = (f[i] > 0.0 ? f[i] + std::log1p(std::exp(-f[i])) : std::log1p(std::exp(f[i]))) - yy[i] * f[i];
      }
      s += ww[i] * l;
      sw += ww[i];
    }
    return P.loss == 0 ? std::sqrt(s / sw) : s / sw;
  }

  // Scratch of sample(), kept by fit() across its trees so it is not
  // allocated and cleared for each tree; every slot is written before it
  // is read.
  struct SampleScratch {
    std::vector<double> gh, ctop, csum, ctot, cpart;
    std::vector<int> bk, ccnt;
  };

  // Sampling weights of the rows for one tree.
  void sample(int t, const std::vector<double>& g, std::vector<double>& b, SampleScratch& sc) const {
    const int n = tr.n;
    // every branch but "none" writes each row's weight
    if (P.bootstrap >= 1 && P.bootstrap <= 3) b.resize(n); else b.assign(n, 1.0);
    const std::uint64_t T = (std::uint64_t)t;
    double* bp = b.data();
    const std::uint64_t seed = P.seed;
    if (P.bootstrap == 1) {
      const double temp = P.bagging_temperature;
      per_row((std::size_t)n, true, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i)
          bp[i] = std::pow(-std::log(u01(hkey(seed, 0x51, T, (std::uint64_t)i))), temp);
      });
    } else if (P.bootstrap == 2) {
      const double sub = P.subsample;
      per_row((std::size_t)n, true, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i)
          bp[i] = u01(hkey(seed, 0x52, T, (std::uint64_t)i)) < sub ? 1.0 : 0.0;
      });
    } else if (P.bootstrap == 3) {
      // Minimal variance sampling: a row is kept with probability
      // min(1, ghat / mu), ghat = sqrt(g^2 + reg), and weighted by the
      // inverse; mu makes the expected sample subsample * n. reg is the
      // squared mean absolute gradient.
      //
      // The largest ghat is the one of the largest |g| (each step from |g|
      // to ghat rounds monotonically, and fpcontract.h keeps both
      // expressions unfused), so it is known before ghat is.
      // the mean and the largest |g|: a sum and a largest value per fixed
      // chunk of rows, the chunks' sums added in chunk order
      const std::size_t nck = ((std::size_t)n + kRowChunk - 1) / kRowChunk;
      double mean_abs = 0.0, gabs = 0.0;
      {
        std::vector<double>& cp = sc.cpart;
        cp.resize(2 * nck);
        const double* gp = g.data();
        double* cpp = cp.data();
        per_chunk(nck, n >= 16384, [&](std::size_t c) {
          const std::size_t lo = c * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
          double sa = 0.0, ma = 0.0;
          for (std::size_t i = lo; i < hi; ++i) {
            const double a = std::fabs(gp[i]);
            sa += a;
            ma = std::max(ma, a);
          }
          cpp[2 * c] = sa;
          cpp[2 * c + 1] = ma;
        });
        for (std::size_t c = 0; c < nck; ++c) {
          mean_abs += cpp[2 * c];
          gabs = std::max(gabs, cpp[2 * c + 1]);
        }
      }
      mean_abs /= (double)n;
      const double reg = mean_abs * mean_abs;
      const double target = P.subsample * (double)n;
      const bool part = P.subsample < 1.0;
      const int nbk = 2048;
      const double gmax = n > 0 ? std::sqrt(gabs * gabs + reg) : 0.0;
      const double scale = gmax > 0.0 ? (double)nbk / gmax : 0.0;
      // ghat, and (for mu) each row's bucket by size and each fixed chunk
      // of rows' counts, sums and largest value per bucket, and its total
      std::vector<double>& gh = sc.gh;
      std::vector<int>& bk = sc.bk;
      std::vector<int>& ccnt = sc.ccnt;
      std::vector<double>& ctop = sc.ctop;
      std::vector<double>& csum = sc.csum;
      std::vector<double>& ctot = sc.ctot;
      gh.resize(n);
      if (part) {
        bk.resize(n);
        ccnt.resize(nck * nbk);
        ctop.resize(nck * nbk);
        csum.resize(nck * nbk);
        ctot.resize(nck);
      }
      {
        const double* gp = g.data();
        double* ghp = gh.data();
        int* bkp = bk.data();
        int* ccp = ccnt.data();
        double* ctp = ctop.data();
        double* csp = csum.data();
        double* cto = ctot.data();
        per_chunk(nck, n >= 16384, [&](std::size_t c) {
          const std::size_t lo = c * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
          for (std::size_t i = lo; i < hi; ++i) ghp[i] = std::sqrt(gp[i] * gp[i] + reg);
          if (!part) return;
          int* cc = ccp + c * nbk;
          double* ct = ctp + c * nbk;
          double* cs = csp + c * nbk;
          std::fill(cc, cc + nbk, 0);
          std::fill(ct, ct + nbk, 0.0);
          std::fill(cs, cs + nbk, 0.0);
          double tot = 0.0;
          for (std::size_t i = lo; i < hi; ++i) {
            int k = (int)(ghp[i] * scale);
            if (k >= nbk) k = nbk - 1;
            bkp[i] = k;
            cc[k] += 1;
            if (ghp[i] > ct[k]) ct[k] = ghp[i];
            cs[k] += ghp[i];
            tot += ghp[i];
          }
          cto[c] = tot;
        });
      }
      // mu: with the k largest kept for certain, mu = (sum of the rest) /
      // (target - k), for the smallest k whose next largest value is not
      // above that. The values are bucketed by size, the buckets scanned
      // from the top, and only the bucket where the condition turns is
      // sorted.
      double mu = std::numeric_limits<double>::infinity();
      if (part) {
        // counts, sums and largest values over the chunks, in chunk order
        std::vector<int> cnt(ccnt.begin(), ccnt.begin() + (nck > 0 ? nbk : 0));
        std::vector<double> top(ctop.begin(), ctop.begin() + (nck > 0 ? nbk : 0));
        cnt.resize(nbk, 0);
        top.resize(nbk, 0.0);
        for (std::size_t c = 1; c < nck; ++c) {
          const int* cc = ccnt.data() + c * nbk;
          const double* ct = ctop.data() + c * nbk;
          for (int k = 0; k < nbk; ++k) {
            cnt[k] += cc[k];
            if (ct[k] > top[k]) top[k] = ct[k];
          }
        }
        double total = 0.0;
        std::vector<double> sum(nbk, 0.0);
        for (std::size_t c = 0; c < nck; ++c) {
          const double* cs = csum.data() + c * nbk;
          for (int k = 0; k < nbk; ++k) sum[k] += cs[k];
          total += ctot[c];
        }
        std::vector<int> used;   // the buckets that hold values, from the top
        for (int bkt = nbk - 1; bkt >= 0; --bkt) if (cnt[bkt] > 0) used.push_back(bkt);
        int k = 0;              // values in the buckets above the current one
        double rest = total;    // sum of the values not above it
        for (std::size_t u = 0; u < used.size(); ++u) {
          const int bkt = used[u];
          const double need = target - (double)k;
          if (need <= 0.0) break;
          if (top[bkt] <= rest / need) { mu = rest / need; break; }
          // The largest value of this bucket is still kept for certain. If
          // the condition also fails once the whole bucket is kept, go on.
          const int k2 = k + cnt[bkt];
          const double rest2 = rest - sum[bkt], need2 = target - (double)k2;
          if (u + 1 < used.size() && need2 > 0.0 && !(top[used[u + 1]] <= rest2 / need2)) {
            k = k2;
            rest = rest2;
            continue;
          }
          // It turns inside this bucket: its values one by one, largest
          // first. Each chunk writes its values at its own offset.
          std::vector<std::size_t> off(nck + 1, 0);
          for (std::size_t c = 0; c < nck; ++c) off[c + 1] = off[c] + (std::size_t)ccnt[c * nbk + bkt];
          std::vector<double> in(off[nck]);
          {
            const int* bkp = bk.data();
            const double* ghp = gh.data();
            double* inp = in.data();
            per_chunk(nck, n >= 16384, [&](std::size_t c) {
              const std::size_t lo = c * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
              std::size_t w = off[c];
              for (std::size_t i = lo; i < hi; ++i) if (bkp[i] == bkt) inp[w++] = ghp[i];
            });
          }
          std::sort(in.begin(), in.end());
          bool found = false;
          for (int j = (int)in.size() - 1; j >= 0; --j) {
            const double nd = target - (double)k;
            if (nd <= 0.0) { found = true; break; }
            if (in[j] <= rest / nd) { mu = rest / nd; found = true; break; }
            rest -= in[j];
            k += 1;
          }
          if (found) break;
        }
      }
      const double* ghp = gh.data();
      per_row((std::size_t)n, true, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i) {
          const double p = mu > 0.0 && std::isfinite(mu) ? std::min(1.0, ghp[i] / mu) : 1.0;
          bp[i] = u01(hkey(seed, 0x53, T, (std::uint64_t)i)) < p ? 1.0 / p : 0.0;
        }
      });
    }
  }

  void fit() {
    // the workers live while the trees are grown, and are stopped however
    // fit() is left
    struct PoolScope {
      std::unique_ptr<rr::BtPool>& p;
      PoolScope(std::unique_ptr<rr::BtPool>& p_, int nthreads) : p(p_) {
        if (nthreads > 1) p.reset(new rr::BtPool(nthreads));
      }
      ~PoolScope() { p.reset(); }
    } pool_scope(pool, P.nthreads);
    const int n = tr.n;
    if (has_ev) Fev.assign(ev.n, bias);
    std::vector<double> g, h, b, bg(n), bw(n);
    std::vector<int> rows, leaf(n), lcnt;
    // per level: the sampled rows in the smaller child of each parent leaf,
    // and the per-chunk counts behind rows_small and lcnt
    std::vector<int> rows_small, ck_lcnt;
    std::vector<std::size_t> ck_cnt, ck_rows;
    // per fixed chunk of rows: sum of weights and of weighted squared
    // gradients; the update's per-leaf sums
    std::vector<double> ck_sw, upart;
    SampleScratch sscratch;
    std::vector<unsigned char> sampled(n);
    const double lambda = P.l2 * wsum / (double)n;
    double best_metric = std::numeric_limits<double>::infinity();
    // categorical predictors that get target statistics, and their projections
    std::vector<int> big;
    for (int c = 0; c < tr.pc; ++c) if (!is_onehot(c)) big.push_back(c);
    std::vector<int> simple(big.size());
    for (std::size_t k = 0; k < big.size(); ++k) simple[k] = get_proj({big[k]}, {});
    prepare(simple, -1);
    // One running model per permutation: the rows' values under that
    // permutation's ordered statistics. Permutation 0 gives the leaf values
    // that are kept; a tree's structure is chosen on one of the others, from
    // its own gradients. Without target statistics they would all be equal.
    const bool ord = P.ordered;
    const int np = big.empty() && !ord ? 1 : P.nperm;
    const int nstruct = std::max(1, np - 1);
    std::vector<std::vector<double>> Fp(ord ? 1 : np, std::vector<double>(n, bias));
    std::vector<std::vector<double>> gbuf(np), hbuf(np);
    std::vector<std::vector<int>> lbuf(np);
    // Ordered boosting: the segments of a permutation (bodies of 1, 2, 4,
    // ... rows, each tail as long again), and for each permutation that
    // chooses structures one model per segment, kept on the segment's rows
    // in permutation order.
    std::vector<int> oblen, otlen;
    std::vector<std::size_t> oboff, oaoff;
    std::size_t obtot = 0, oatot = 0;
    if (ord) {
      for (int b = 1; b < n;) {
        const int e = (int)std::min<long long>(2LL * b, (long long)n);
        oblen.push_back(b);
        otlen.push_back(e);
        oboff.push_back(obtot);
        oaoff.push_back(oatot);
        obtot += (std::size_t)b;
        oatot += (std::size_t)e;
        b = e;
      }
    }
    const int nseg = (int)oblen.size();
    const int ofirst = np > 1 ? 1 : 0;   // the permutations with ordered models
    std::vector<std::vector<double>> oA(np);
    if (ord) for (int q = ofirst; q < np; ++q) oA[q].assign(oatot, bias);
    std::vector<double> obgb(obtot);
    LevelWorker::Ordered octx;
    const int loss = P.loss;
    auto grad1 = [loss](double f, double yy) {
      return loss == 0 ? yy - f : yy - 1.0 / (1.0 + std::exp(-f));
    };

    for (int t = 0; t < P.iterations; ++t) {
      if (t % 16 == 0) Rcpp::checkUserInterrupt();
      // the permutation whose ordered statistics choose this tree
      const int r = np > 1
        ? 1 + (int)(hkey(P.seed, 0x54, (std::uint64_t)t, 0) % (std::uint64_t)nstruct) : 0;
      if (ord) {
        // each row's gradient under the model of the segment whose tail
        // holds it; the first row has only the starting value. The body
        // rows' gradients under each segment's model, for the scores.
        g.resize(n);
        const int* order = perm[r].data();
        const double* A = oA[r].data();
        const double* yp = y.data();
        double* gp = g.data();
        double* bgp = obgb.data();
        if (n > 0) gp[order[0]] = grad1(bias, yp[order[0]]);
        for (int j = 0; j < nseg; ++j) {
          const double* Aj = A + oaoff[j];
          double* bj = bgp + oboff[j];
          const int bl = oblen[j];
          per_row((std::size_t)otlen[j], true, [&](std::size_t lo, std::size_t hi) {
            for (std::size_t p = lo; p < hi; ++p) {
              const int i = order[p];
              const double v = grad1(Aj[p], yp[i]);
              if ((int)p < bl) bj[p] = v; else gp[i] = v;
            }
          });
        }
      } else {
        gradients(Fp[r], y, g, h, true);
      }
      sample(t, g, b, sscratch);
      // the weights, every row back in leaf 0, and the sampled rows: each
      // fixed chunk of rows keeps its sampled rows in place at the chunk's
      // start, and the chunks are moved together in chunk order, so the
      // rows stay in row order
      {
        const std::size_t nck = ((std::size_t)n + kRowChunk - 1) / kRowChunk;
        rows.resize(n);
        ck_rows.assign(nck, 0);
        ck_sw.resize(2 * nck);
        const double* bp = b.data();
        const double* wp = w.data();
        const double* gp = g.data();
        double* bwp = bw.data();
        double* bgp = bg.data();
        unsigned char* sp = sampled.data();
        int* lfp = leaf.data();
        int* out = rows.data();
        std::size_t* cc = ck_rows.data();
        double* csw = ck_sw.data();
        per_chunk(nck, n >= 16384, [&](std::size_t k) {
          const std::size_t lo = k * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
          std::size_t wr = lo;
          double s1 = 0.0, s2 = 0.0;   // over the sampled rows
          for (std::size_t i = lo; i < hi; ++i) {
            bwp[i] = bp[i] * wp[i];
            bgp[i] = bwp[i] * gp[i];
            const bool s = bwp[i] > 0.0;
            sp[i] = s;
            lfp[i] = 0;
            out[wr] = (int)i;
            wr += s;
            s1 += s ? bwp[i] : 0.0;
            s2 += s ? bwp[i] * gp[i] * gp[i] : 0.0;
          }
          cc[k] = wr - lo;
          csw[2 * k] = s1;
          csw[2 * k + 1] = s2;
        });
        std::size_t wr = 0;
        for (std::size_t k = 0; k < nck; ++k) {
          if (wr != k * kRowChunk) std::memmove(out + wr, out + k * kRowChunk, cc[k] * sizeof(int));
          wr += cc[k];
        }
        rows.resize(wr);
      }
      double sw = 0.0, sg2 = 0.0;
      for (std::size_t k = 0; k < ck_sw.size() / 2; ++k) {
        sw += ck_sw[2 * k];
        sg2 += ck_sw[2 * k + 1];
      }
      if (ord) {   // the body gradients take the rows' sampling weights
        const int* order = perm[r].data();
        for (int j = 0; j < nseg; ++j) {
          double* bj = obgb.data() + oboff[j];
          for (int p = 0; p < oblen[j]; ++p) bj[p] *= bw[order[p]];
        }
        octx.order = order;
        octx.nseg = nseg;
        octx.blen = oblen.data();
        octx.tlen = otlen.data();
        octx.boff = oboff.data();
        octx.bgb = obgb.data();
      }
      const double sdg = sw > 0.0 ? std::sqrt(sg2 / sw) : 0.0;
      const double noise_sd = P.random_strength * sdg / (1.0 + P.lr * (double)t);

      Tree tree;
      std::fill(fhist_level.begin(), fhist_level.end(), -1);
      fsbits_cache.clear();
      for (int level = 0; level < P.depth; ++level) {
        std::vector<Cand> cands;
        for (int f = 0; f < tr.pf; ++f) {
          if (borders[f].empty()) continue;
          if (P.rsm < 1.0 && u01(hkey(P.seed, 0x55, (std::uint64_t)t * 64 + level, (std::uint64_t)f)) >= P.rsm) continue;
          cands.push_back({0, f, 0, tr.fbin[f].data(), (int)borders[f].size() + 1, (std::uint64_t)f, 1.0, forder[f].data(), &fhist[f], &fhist_level[f]});
        }
        for (int c = 0; c < tr.pc; ++c) {
          if (!is_onehot(c) || ccard[c] < 2) continue;
          cands.push_back({1, c, 0, ccode8[c].data(), ccard[c], ((std::uint64_t)1 << 40) + (std::uint64_t)c, 1.0, nullptr, nullptr, nullptr});
        }
        // statistics of single predictors, then of what this tree has used
        // so far, combined with every categorical predictor: the
        // combination behind each statistic it has split on, and all its
        // numeric splits taken jointly as one many-valued feature
        std::vector<int> pl(simple);
        if (level > 0 && P.max_ctr > 1 && !big.empty()) {
          std::vector<std::pair<std::vector<int>, std::vector<std::pair<int, int>>>> bases;
          auto add_base = [&](const std::vector<int>& cats, const std::vector<std::pair<int, int>>& fs) {
            for (const auto& x : bases) if (x.first == cats && x.second == fs) return;
            bases.emplace_back(cats, fs);
          };
          std::vector<std::pair<int, int>> allfs;
          for (const Split& s : tree.splits) {
            if (s.type == 0) {
              if (std::find(allfs.begin(), allfs.end(), std::make_pair(s.idx, s.bin)) == allfs.end())
                allfs.emplace_back(s.idx, s.bin);
            } else if (s.type == 2) {
              add_base(projs[s.idx].cats, projs[s.idx].fs);
            }
          }
          std::sort(allfs.begin(), allfs.end());
          if (!allfs.empty()) add_base({}, allfs);
          for (const auto& base : bases) {
            // the limit counts categorical predictors
            if ((int)base.first.size() + 1 > P.max_ctr) continue;
            for (int c : big) {
              if (std::find(base.first.begin(), base.first.end(), c) != base.first.end()) continue;
              std::vector<int> cats(base.first);
              cats.push_back(c);
              std::sort(cats.begin(), cats.end());
              std::vector<std::pair<int, int>> fs(base.second);
              std::sort(fs.begin(), fs.end());
              const int pi = get_proj(cats, fs);
              if (pi >= 0 && std::find(pl.begin(), pl.end(), pi) == pl.end()) pl.push_back(pi);
            }
          }
        }
        pl.erase(std::remove(pl.begin(), pl.end(), -1), pl.end());
        // The level's work in one parallel region: each combination of pl is
        // made ready for permutation r if it is not, then its four
        // statistics are added up; each other candidate is scored. The
        // combinations' scores need U (below), which needs every build, so
        // they are finished after the region.
        const std::vector<int> todo = pending(pl, r);
        set_fsbits(todo);
        if (level == 0) lcnt.assign(1, (int)rows.size());
        // the smaller child of each parent leaf, and its sampled rows
        std::vector<unsigned char> small_upper;
        rows_small.clear();
        if (level > 0) {
          const int half = 1 << (level - 1);
          small_upper.resize(half);
          for (int p = 0; p < half; ++p) small_upper[p] = lcnt[p + half] <= lcnt[p];
          // each chunk of rows keeps its rows in place at the chunk's start;
          // the chunks are then moved together in chunk order, so the rows
          // stay in row order
          const std::size_t m = rows.size(), nck = (m + kRowChunk - 1) / kRowChunk;
          rows_small.resize(m);
          ck_cnt.assign(nck, 0);
          int* out = rows_small.data();
          const int* rp = rows.data();
          const int* lp = leaf.data();
          const unsigned char* su = small_upper.data();
          std::size_t* cc = ck_cnt.data();
          per_chunk(nck, m >= 16384, [&](std::size_t k) {
            const std::size_t lo = k * kRowChunk, hi = std::min(m, lo + kRowChunk);
            std::size_t w = lo;
            for (std::size_t j = lo; j < hi; ++j) {
              const int i = rp[j], l = lp[i];
              out[w] = i;
              w += (l >= half) == (su[l & (half - 1)] != 0);
            }
            cc[k] = w - lo;
          });
          std::size_t w = 0;
          for (std::size_t k = 0; k < nck; ++k) {
            if (w != k * kRowChunk) std::memmove(out + w, out + k * kRowChunk, cc[k] * sizeof(int));
            w += cc[k];
          }
          rows_small.resize(w);
        }
        const std::size_t nplain = cands.size();
        std::vector<BestOf> best(nplain);
        LevelWorker worker(cands, rows, bg, bw, leaf, lcnt, rows_small, small_upper, 1 << level, lambda, noise_sd,
                           P.score, P.seed, (std::uint64_t)t, (std::uint64_t)level, best);
        if (ord) worker.ord = &octx;
        const int ncut = P.ctr_borders;
        std::vector<double> pnum(pl.size() * 4 * ncut), pden(pl.size() * 4 * ncut);
        std::vector<unsigned char> pdiv(pl.size() * 4 * ncut);
        // The tasks, the longest first: combinations to build on a hash
        // table, on a direct table, ones that need only this permutation's
        // statistics, ready ones, then the other candidates. A task < 0 is
        // combination -1 - task of pl.
        std::vector<int> tasks;
        {
          std::vector<int> rank(pl.size(), 3);
          for (int pi : todo) {
            const Proj& p = projs[pi];
            const int j = (int)(std::find(pl.begin(), pl.end(), pi) - pl.begin());
            rank[j] = p.live ? 2 : p.place <= std::max(65536.0, 4.0 * (double)n) ? 1 : 0;
          }
          for (int q = 0; q <= 3; ++q)
            for (std::size_t j = 0; j < pl.size(); ++j) if (rank[j] == q) tasks.push_back(-1 - (int)j);
          for (std::size_t k = 0; k < nplain; ++k) tasks.push_back((int)k);
        }
        // one slot per thread, each with its own scratch; a slot takes the
        // next task until none is left.
        //
        // With more than one slot, a combination built from scratch is built
        // in two stages after its ids: build_ts() on the slot that built the
        // ids, and build_counts() (which build_ts() does not need) offered to
        // a slot that has run out of tasks. A slot without tasks takes
        // offered stages until every build has offered its own; the builder
        // runs its stage itself when no slot has taken it. Whichever of the
        // two stages ends last adds up the four statistics. Only which thread
        // runs a pass changes, never the pass.
        {
          std::atomic<std::size_t> next(0);
          double* num = pnum.data();
          double* den = pden.data();
          unsigned char* div = pdiv.data();
          const LevelWorker& lw = worker;
          const std::size_t nslot = std::min(tasks.size(), (std::size_t)(pool ? pool->threads() : 1));
          const int nb = ncut + 1;
          // the combinations of pl built in two stages; per combination of
          // pl, its stage state (0: not offered, 1: offered, 2: taken) and the
          // number of its stages done
          std::vector<std::size_t> staged;
          if (nslot > 1)
            for (std::size_t j = 0; j < pl.size(); ++j)
              if (!projs[pl[j]].live) staged.push_back(j);
          std::unique_ptr<std::atomic<int>[]> stage(new std::atomic<int>[pl.size() + 1]);
          std::unique_ptr<std::atomic<int>[]> ndone(new std::atomic<int>[pl.size() + 1]);
          for (std::size_t j = 0; j <= pl.size(); ++j) {
            stage[j].store(0, std::memory_order_relaxed);
            ndone[j].store(0, std::memory_order_relaxed);
          }
          std::atomic<int> unoffered((int)staged.size());
          std::atomic<bool> failed(false);
          auto add_four = [&](std::size_t j, LevelWorker::Dense& dense) {
            const int pi = pl[j];
            const Proj& p = projs[pi];
            if (p.keys.size() < 2) return;
            Cand c4[4];
            for (int q = 0; q < 4; ++q)
              c4[q] = {2, pi, q, q < 3 ? p.ts[(std::size_t)r * 3 + q].data() : p.counter.data(), nb, 0, 1.0,
                       nullptr, nullptr, nullptr};
            const std::size_t off = j * 4 * ncut;
            lw.four(c4, num + off, den + off, div + off, dense);
          };
          on_pool(nslot, true, [&](std::size_t) {
            LevelWorker::Dense dense;
            LevelWorker::Scratch scratch;
            try {
              for (;;) {
                const std::size_t k = next.fetch_add(1);
                if (k >= tasks.size()) break;
                if (tasks[k] >= 0) {
                  lw.one((std::size_t)tasks[k], dense, scratch);
                  continue;
                }
                const std::size_t j = (std::size_t)(-1 - tasks[k]);
                Proj& p = projs[pl[j]];
                if (!p.live && nslot > 1) {
                  build_dedup(p);
                  stage[j].store(1, std::memory_order_release);
                  unoffered.fetch_sub(1, std::memory_order_acq_rel);
                  build_ts(p, r);
                  int e = 1;
                  if (stage[j].compare_exchange_strong(e, 2, std::memory_order_acq_rel)) {
                    build_counts(p);
                  } else if (ndone[j].fetch_add(1, std::memory_order_acq_rel) == 0) {
                    continue;   // the other stage ends last and adds up
                  }
                } else {
                  if (!p.live) build_codes(p);
                  build_ts(p, r);
                }
                add_four(j, dense);
              }
              // out of tasks: take the offered stages until every build has
              // offered its own
              for (unsigned spins = 0; !staged.empty();) {
                if (failed.load(std::memory_order_relaxed)) break;
                const bool last = unoffered.load(std::memory_order_acquire) == 0;
                bool took = false;
                for (std::size_t j : staged) {
                  if (stage[j].load(std::memory_order_relaxed) != 1) continue;
                  int e = 1;
                  if (!stage[j].compare_exchange_strong(e, 2, std::memory_order_acq_rel)) continue;
                  build_counts(projs[pl[j]]);
                  if (ndone[j].fetch_add(1, std::memory_order_acq_rel) == 1) add_four(j, dense);
                  took = true;
                  break;
                }
                if (took) {
                  spins = 0;
                } else if (last) {
                  break;
                } else if (spins++ < 32u) {
                  BT_POOL_CPU_RELAX();
                } else {
                  std::this_thread::yield();
                }
              }
            } catch (...) {
              failed.store(true);
              throw;
            }
          });
        }
        // U of the model-size penalty: the most joint values among this
        // level's candidates
        double msr_U = 1.0;
        for (int pi : pl) msr_U = std::max(msr_U, (double)projs[pi].keys.size());
        for (std::size_t j = 0; j < pl.size(); ++j) {
          const int pi = pl[j];
          projs[pi].stamp = t;
          const Proj& p = projs[pi];
          if (p.keys.size() < 2) continue;
          const std::uint64_t tag = p.tag;
          // A statistic whose table is not in the model yet would add
          // u = (its distinct values) entries: its score is scaled by
          // (1 + u / U)^(-model_size_reg). The ordered statistics of a
          // combination share one table, the counter has its own, and a
          // table counts as in the model from the split that first uses it.
          const double pen = std::pow(1.0 + (double)p.keys.size() / msr_U, -P.model_size_reg);
          const double m_ts = p.used_ts > 0 ? 1.0 : pen, m_cn = p.used_counter > 0 ? 1.0 : pen;
          const std::size_t c0 = cands.size();
          for (int k = 0; k < 3; ++k)
            cands.push_back({2, pi, k, p.ts[(std::size_t)r * 3 + k].data(), P.ctr_borders + 1, tag + (std::uint64_t)k, m_ts, nullptr, nullptr, nullptr});
          cands.push_back({2, pi, 3, p.counter.data(), P.ctr_borders + 1, tag + 3, m_cn, nullptr, nullptr, nullptr});
          best.resize(cands.size());
          for (int k = 0; k < 4; ++k) {
            const std::size_t off = (j * 4 + k) * ncut;
            worker.pick(cands[c0 + k], pnum.data() + off, pden.data() + off, pdiv.data() + off, c0 + k);
          }
        }
        if (cands.empty()) break;
        int bi = -1;
        for (std::size_t k = 0; k < cands.size(); ++k)
          if (best[k].bin >= 0 && (bi < 0 || best[k].score > best[bi].score)) bi = (int)k;
        if (bi < 0) break;
        const Split s{cands[bi].type, cands[bi].idx, cands[bi].kind, best[bi].bin};
        tree.splits.push_back(s);
        if (s.type == 2) {   // its table is in the model from here on
          if (s.kind == 3) projs[s.idx].used_counter += 1; else projs[s.idx].used_ts += 1;
        }
        const std::uint8_t* bins = cands[bi].bins;
        // the rows' new leaves, and the sampled rows in each
        // over fixed chunks of rows, each with its own counts (padded to a
        // cache line), added up after
        const std::size_t nl = (std::size_t)2 << level, stride = std::max<std::size_t>(nl, 16);
        const std::size_t nck = ((std::size_t)n + kRowChunk - 1) / kRowChunk;
        lcnt.assign(nl, 0);
        ck_lcnt.assign(nck * stride, 0);
        {
          const unsigned char* smp = sampled.data();
          int* lp = leaf.data();
          int* cbase = ck_lcnt.data();
          const int sb = s.bin;
          const bool eq = s.type == 1;
          per_chunk(nck, n >= 16384, [&](std::size_t k) {
            const std::size_t lo = k * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
            int* cnt = cbase + k * stride;
            if (eq) {
              for (std::size_t i = lo; i < hi; ++i) {
                const int l = lp[i] | ((bins[i] == sb) << level);
                lp[i] = l;
                cnt[l] += smp[i];
              }
            } else {
              for (std::size_t i = lo; i < hi; ++i) {
                const int l = lp[i] | ((bins[i] > sb) << level);
                lp[i] = l;
                cnt[l] += smp[i];
              }
            }
          });
        }
        for (std::size_t k = 0; k < nck; ++k)
          for (std::size_t l = 0; l < nl; ++l) lcnt[l] += ck_lcnt[k * stride + l];
      }
      const int d = (int)tree.splits.size();
      if (d == 0) break;   // nothing left to split on
      // Every permutation's model takes the tree with its own leaves (the
      // rows placed by its own statistics) and its own leaf values, one
      // Newton step per leaf on all rows. Permutation 0's are the tree's.
      bool has_ts = false;
      std::vector<int> chosen;
      for (const Split& s : tree.splits) {
        if (s.type != 2) continue;
        if (s.kind != 3) has_ts = true;
        if (std::find(chosen.begin(), chosen.end(), s.idx) == chosen.end()) chosen.push_back(s.idx);
      }
      const int nl = 1 << d;
      // one permutation's update; the permutations do not touch each other.
      // The chosen combinations are live (built at this tree's levels, and
      // nothing is evicted before the tree is done) and have permutation r's
      // statistics; each other permutation builds its own here, writing
      // only its own ts vectors.
      auto update = [&](int q) {
        std::vector<double>& gq = q == r && !ord ? g : gbuf[q];
        std::vector<double>& hq = q == r && !ord ? h : hbuf[q];
        const std::vector<int>* lp = &leaf;
        if (q != r && has_ts) {
          for (int pi : chosen) build_ts(projs[pi], q);
          std::vector<int>& lq = lbuf[q];
          lq.assign(n, 0);
          int* lw = lq.data();
          // split by split: each split's column resolved once, one pass over the rows
          for (int k = 0; k < d; ++k) {
            const Split& s = tree.splits[k];
            const int sb = s.bin;
            if (s.type == 1) {
              const int* cc = tr.ccode[s.idx].data();
              for (int i = 0; i < n; ++i) lw[i] |= (cc[i] == sb) << k;
            } else {
              const std::uint8_t* bs;
              if (s.type == 0) {
                bs = tr.fbin[s.idx].data();
              } else {
                const Proj& p = projs[s.idx];
                bs = s.kind == 3 ? p.counter.data() : p.ts[(std::size_t)q * 3 + s.kind].data();
              }
              for (int i = 0; i < n; ++i) lw[i] |= (bs[i] > sb) << k;
            }
          }
          lp = &lq;
        }
        const int* lf = lp->data();
        std::vector<double> sg(nl, 0.0), sh(nl, 0.0), lv(nl);
        if (ord && q >= ofirst) {
          // each segment's model: one Newton step per leaf on its body rows,
          // added to all its rows
          const int* oq = perm[q].data();
          double* A = oA[q].data();
          const double* yp = y.data();
          const double* wp = w.data();
          for (int j = 0; j < nseg; ++j) {
            double* Aj = A + oaoff[j];
            std::fill(sg.begin(), sg.end(), 0.0);
            std::fill(sh.begin(), sh.end(), 0.0);
            for (int p = 0; p < oblen[j]; ++p) {
              const int i = oq[p];
              double gi, hi;
              if (loss == 0) {
                gi = yp[i] - Aj[p];
                hi = 1.0;
              } else {
                const double pr = 1.0 / (1.0 + std::exp(-Aj[p]));
                gi = yp[i] - pr;
                hi = pr * (1.0 - pr);
              }
              sg[lf[i]] += wp[i] * gi;
              sh[lf[i]] += wp[i] * hi;
            }
            for (int l = 0; l < nl; ++l) lv[l] = P.lr * sg[l] / (sh[l] + lambda);
            for (int p = 0; p < otlen[j]; ++p) Aj[p] += lv[lf[oq[p]]];
          }
        }
        if (ord && q != 0) return;
        if (ord || q != r) gradients(Fp[q], y, gq, hq);
        std::fill(sg.begin(), sg.end(), 0.0);
        std::fill(sh.begin(), sh.end(), 0.0);
        for (int i = 0; i < n; ++i) {
          sg[lf[i]] += w[i] * gq[i];
          sh[lf[i]] += w[i] * hq[i];
        }
        for (int l = 0; l < nl; ++l) lv[l] = P.lr * sg[l] / (sh[l] + lambda);
        double* fq = Fp[q].data();
        for (int i = 0; i < n; ++i) fq[i] += lv[lf[i]];
        if (q == 0) {
          tree.leaf = lv;
          tree.leafw.assign(nl, 0.0);
          for (int i = 0; i < n; ++i) tree.leafw[lf[i]] += w[i];
        }
      };
      if (ord) {
        if (np > 1 && pool) {
          on_pool((std::size_t)np, true, [&](std::size_t q) { update((int)q); });
        } else {
          for (int q = np - 1; q >= 0; --q) update(q);
        }
      } else {
        // Plain boosting: the same update in at most three passes, each over
        // many tasks; every sum over a permutation's rows is one partial sum
        // per fixed chunk of rows, the chunks added in chunk order between
        // the passes.
        //  1. the other permutations' statistics of the chosen combinations
        //     and their gradients, and permutation r's sums (its leaves and
        //     gradients are ready); without statistics among the splits the
        //     other permutations' leaves are r's, and their sums are here too
        //  2. with statistics among the splits, their leaves and their sums
        //  3. every permutation's new values
        const std::size_t nck = ((std::size_t)n + kRowChunk - 1) / kRowChunk;
        std::vector<int> others;
        for (int q = 0; q < np; ++q) if (q != r) others.push_back(q);
        const std::size_t no = others.size();
        // the statistics still missing: only those split on read them (the
        // counter is the same for every permutation)
        std::vector<std::pair<int, int>> bts;   // (combination, permutation)
        for (int q : others)
          for (int pi : chosen) {
            bool need = false;
            for (const Split& s : tree.splits) need = need || (s.type == 2 && s.idx == pi && s.kind != 3);
            if (need && projs[pi].ts[(std::size_t)q * 3].empty()) bts.emplace_back(pi, q);
          }
        for (int q : others) {
          gbuf[q].resize(n);
          hbuf[q].resize(n);
          if (has_ts) lbuf[q].resize(n);
        }
        auto leaves_of = [&](int q) -> const int* {
          return q != r && has_ts ? lbuf[q].data() : leaf.data();
        };
        // per permutation and chunk: the sums of w g, w h and (permutation 0
        // under log loss) w per leaf, padded to a cache line. With many
        // leaves (a chunk's three tables above an eighth of its rows: depth 9
        // and up) each permutation's sums are one task over all its rows, in
        // row order, after its leaves and gradients.
        const bool fine = 3 * (std::size_t)nl <= kRowChunk / 8;
        const std::size_t nsc = fine ? nck : 1;
        const std::size_t pst = (3 * (std::size_t)nl + 7) / 8 * 8;
        upart.resize((std::size_t)np * nsc * pst);
        auto chunk_sums = [&](int q, std::size_t k) {
          const std::size_t lo = fine ? k * kRowChunk : 0;
          const std::size_t hi = fine ? std::min((std::size_t)n, lo + kRowChunk) : (std::size_t)n;
          const int* lf = leaves_of(q);
          const double* gq = (q == r ? g : gbuf[q]).data();
          const double* hq = (q == r ? h : hbuf[q]).data();
          const double* wp = w.data();
          double* sg = upart.data() + ((std::size_t)q * nsc + k) * pst;
          double* sh = sg + nl;
          double* sw = sh + nl;
          const bool lw = q == 0 && loss != 0;
          std::fill(sg, sg + (lw ? 3 : 2) * (std::size_t)nl, 0.0);
          if (lw) {
            for (std::size_t i = lo; i < hi; ++i) {
              sg[lf[i]] += wp[i] * gq[i];
              sh[lf[i]] += wp[i] * hq[i];
              sw[lf[i]] += wp[i];
            }
          } else {
            for (std::size_t i = lo; i < hi; ++i) {
              sg[lf[i]] += wp[i] * gq[i];
              sh[lf[i]] += wp[i] * hq[i];
            }
          }
        };
        std::vector<std::vector<double>> lvq(np);
        // permutation q's leaf values from its chunks' sums; permutation 0's
        // are the tree's, with the weight in each leaf (the sum of the
        // hessians under squared error, where each is 1)
        auto finish = [&](int q) {
          const bool lw = q == 0 && loss != 0;
          std::vector<double> sg(nl, 0.0), sh(nl, 0.0), sw(lw ? nl : 0, 0.0);
          for (std::size_t k = 0; k < nsc; ++k) {
            const double* p = upart.data() + ((std::size_t)q * nsc + k) * pst;
            for (int l = 0; l < nl; ++l) {
              sg[l] += p[l];
              sh[l] += p[nl + l];
            }
            if (lw) for (int l = 0; l < nl; ++l) sw[l] += p[2 * nl + l];
          }
          std::vector<double>& lv = lvq[q];
          lv.resize(nl);
          for (int l = 0; l < nl; ++l) lv[l] = P.lr * sg[l] / (sh[l] + lambda);
          if (q == 0) {
            tree.leaf = lv;
            tree.leafw = loss == 0 ? sh : sw;
          }
        };
        auto add = [&](int q, std::size_t k) {
          const std::size_t lo = k * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
          const int* lf = leaves_of(q);
          const double* lv = lvq[q].data();
          double* fq = Fp[q].data();
          for (std::size_t i = lo; i < hi; ++i) fq[i] += lv[lf[i]];
        };
        const double* yp = y.data();
        on_pool(bts.size() + (fine ? nck : 0) + no * nck, true, [&](std::size_t k) {
          if (k < bts.size()) { build_ts(projs[bts[k].first], bts[k].second); return; }
          k -= bts.size();
          if (fine) {
            if (k < nck) { chunk_sums(r, k); return; }
            k -= nck;
          }
          const int q = others[k / nck];
          const std::size_t c = k % nck;
          const std::size_t lo = c * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
          gradient_rows(Fp[q].data(), yp, gbuf[q].data(), hbuf[q].data(), lo, hi);
          if (fine && !has_ts) chunk_sums(q, c);
        });
        if (has_ts) {
          on_pool(no * nck, true, [&](std::size_t k) {
            const int q = others[k / nck];
            const std::size_t c = k % nck;
            const std::size_t lo = c * kRowChunk, hi = std::min((std::size_t)n, lo + kRowChunk);
            int* lw = lbuf[q].data();
            std::fill(lw + lo, lw + hi, 0);
            // split by split: each split's column resolved once
            for (int j = 0; j < d; ++j) {
              const Split& s = tree.splits[j];
              const int sb = s.bin;
              if (s.type == 1) {
                const int* cc = tr.ccode[s.idx].data();
                for (std::size_t i = lo; i < hi; ++i) lw[i] |= (cc[i] == sb) << j;
              } else {
                const std::uint8_t* bs;
                if (s.type == 0) {
                  bs = tr.fbin[s.idx].data();
                } else {
                  const Proj& p = projs[s.idx];
                  bs = s.kind == 3 ? p.counter.data() : p.ts[(std::size_t)q * 3 + s.kind].data();
                }
                for (std::size_t i = lo; i < hi; ++i) lw[i] |= (bs[i] > sb) << j;
              }
            }
            if (fine) chunk_sums(q, c);
          });
        }
        if (!fine) on_pool((std::size_t)np, true, [&](std::size_t q) { chunk_sums((int)q, 0); });
        for (int q = 0; q < np; ++q) finish(q);
        on_pool((std::size_t)np * nck, true, [&](std::size_t k) { add((int)(k / nck), k % nck); });
      }
      for (const Split& s : tree.splits) if (s.type == 2) projs[s.idx].used += 1;
      if (has_ev) {
        std::vector<const std::uint8_t*> eb(d, nullptr);
        for (int k = 0; k < d; ++k)
          if (tree.splits[k].type == 2) eb[k] = ev_bins(tree.splits[k].idx, tree.splits[k].kind).data();
        for (int i = 0; i < ev.n; ++i) {
          int l = 0;
          for (int k = 0; k < d; ++k) {
            const Split& s = tree.splits[k];
            const int bt = s.type == 0 ? ev.fbin[s.idx][i] > s.bin
                         : s.type == 1 ? ev.ccode[s.idx][i] == s.bin : eb[k][i] > s.bin;
            l |= bt << k;
          }
          Fev[i] += tree.leaf[l];
        }
        const double m = metric(Fev, yev, wev);
        evhist.push_back(m);
        if (m < best_metric) {
          best_metric = m;
          best_iter = t + 1;
        }
      }
      trees.push_back(std::move(tree));
      evict(t, 96);
      if (has_ev && P.od_wait > 0 && (int)trees.size() - best_iter >= P.od_wait) break;
    }
    if (ord && n > 0) {
      // each row's value from the model of the segment whose tail holds it,
      // averaged over the permutations that chose structures
      ofit.assign(n, 0.0);
      for (int q = ofirst; q < np; ++q) {
        const int* oq = perm[q].data();
        const double* A = oA[q].data();
        ofit[oq[0]] += bias;
        for (int j = 0; j < nseg; ++j)
          for (int p = oblen[j]; p < otlen[j]; ++p) ofit[oq[p]] += A[oaoff[j] + p];
      }
      for (double& v : ofit) v /= (double)(np - ofirst);
    }
    if (!has_ev) best_iter = (int)trees.size();
    if (has_ev && P.use_best) {
      for (std::size_t k = (std::size_t)best_iter; k < trees.size(); ++k)
        for (const Split& s : trees[k].splits) if (s.type == 2) projs[s.idx].used -= 1;
      trees.resize(best_iter);
    }
  }
};

// Borders (when `make` is set), bins and the rows by bin of each numeric
// column: one column per task.
struct ColumnWorker : public RcppParallel::Worker {
  const double* x;   // n x pf by columns
  int n, max_borders;
  bool make;
  std::vector<std::vector<double>>& borders;
  std::vector<std::vector<std::uint8_t>>& fbin;
  std::vector<std::vector<int>>* forder;
  ColumnWorker(const double* x_, int n_, int mb, bool make_, std::vector<std::vector<double>>& b_,
               std::vector<std::vector<std::uint8_t>>& fb_, std::vector<std::vector<int>>* fo_)
    : x(x_), n(n_), max_borders(mb), make(make_), borders(b_), fbin(fb_), forder(fo_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t f = begin; f < end; ++f) {
      const double* col = x + f * (std::size_t)n;
      if (make) borders[f] = make_borders(col, n, max_borders);
      std::uint8_t* b = fbin[f].data();
      for (int i = 0; i < n; ++i) b[i] = (std::uint8_t)bin_of(col[i], borders[f]);
      if (forder != nullptr) {
        int start[257] = {0};
        for (int i = 0; i < n; ++i) start[b[i] + 1] += 1;
        for (int k = 0; k < 256; ++k) start[k + 1] += start[k];
        int* o = (*forder)[f].data();
        for (int i = 0; i < n; ++i) o[start[b[i]]++] = i;
      }
    }
  }
};

void bin_data(const Rcpp::NumericMatrix& Xf, const Rcpp::IntegerMatrix& Xc,
              std::vector<std::vector<double>>& borders, Data& d, bool make, int max_borders,
              std::vector<std::vector<int>>* forder, int nthreads) {
  d.n = Xf.nrow() > 0 || Xf.ncol() > 0 ? Xf.nrow() : Xc.nrow();
  d.pf = Xf.ncol();
  d.pc = Xc.ncol();
  d.fbin.assign(d.pf, std::vector<std::uint8_t>(d.n));
  if (forder != nullptr) forder->assign(d.pf, std::vector<int>(d.n));
  if (d.pf > 0) {
    ColumnWorker cw(&Xf[0], d.n, max_borders, make, borders, d.fbin, forder);
    if (nthreads > 1 && d.pf > 1) RcppParallel::parallelFor(0, (std::size_t)d.pf, cw, 1, nthreads);
    else cw(0, (std::size_t)d.pf);
  }
  d.ccode.assign(d.pc, std::vector<int>(d.n));
  for (int c = 0; c < d.pc; ++c)
    for (int i = 0; i < d.n; ++i) d.ccode[c][i] = Xc(i, c);
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List boost_fit_cpp(const Rcpp::NumericMatrix& Xf, const Rcpp::IntegerMatrix& Xc,
                         const Rcpp::IntegerVector& ccard, const Rcpp::NumericVector& y,
                         const Rcpp::NumericVector& w, const Rcpp::List& par,
                         const Rcpp::NumericMatrix& Xf_ev, const Rcpp::IntegerMatrix& Xc_ev,
                         const Rcpp::NumericVector& y_ev, const Rcpp::NumericVector& w_ev) {
  Params P;
  P.loss = Rcpp::as<int>(par["loss"]);
  P.iterations = Rcpp::as<int>(par["iterations"]);
  P.depth = Rcpp::as<int>(par["depth"]);
  P.lr = Rcpp::as<double>(par["learning_rate"]);
  P.l2 = Rcpp::as<double>(par["l2_leaf_reg"]);
  P.random_strength = Rcpp::as<double>(par["random_strength"]);
  P.bootstrap = Rcpp::as<int>(par["bootstrap"]);
  P.subsample = Rcpp::as<double>(par["subsample"]);
  P.bagging_temperature = Rcpp::as<double>(par["bagging_temperature"]);
  P.rsm = Rcpp::as<double>(par["rsm"]);
  P.border_count = Rcpp::as<int>(par["border_count"]);
  P.one_hot_max = Rcpp::as<int>(par["one_hot_max_size"]);
  P.max_ctr = Rcpp::as<int>(par["max_ctr_complexity"]);
  P.ctr_borders = Rcpp::as<int>(par["ctr_border_count"]);
  P.nperm = Rcpp::as<int>(par["permutation_count"]);
  P.score = Rcpp::as<int>(par["score"]);
  P.seed = (std::uint64_t)Rcpp::as<double>(par["seed"]);
  P.nthreads = Rcpp::as<int>(par["nthreads"]);
  P.od_wait = Rcpp::as<int>(par["od_wait"]);
  P.use_best = Rcpp::as<bool>(par["use_best_model"]);
  P.has_time = Rcpp::as<bool>(par["has_time"]);
  P.model_size_reg = Rcpp::as<double>(par["model_size_reg"]);
  if (par.containsElementNamed("ordered")) P.ordered = Rcpp::as<bool>(par["ordered"]);
  if (P.has_time) P.nperm = 1;

  Fitter fit(P);
  const int n = y.size(), pf = Xf.ncol(), pc = Xc.ncol();
  fit.borders.resize(pf);
  bin_data(Xf, Xc, fit.borders, fit.tr, true, P.border_count, &fit.forder, P.nthreads);
  fit.tr.n = n;
  fit.fhist.resize(pf);
  fit.fhist_level.assign(pf, -1);
  fit.ccard.assign(ccard.begin(), ccard.end());
  fit.ccode8.resize(pc);
  for (int c = 0; c < pc; ++c) {
    if (!fit.is_onehot(c)) continue;
    fit.ccode8[c].resize(n);
    for (int i = 0; i < n; ++i) fit.ccode8[c][i] = (std::uint8_t)fit.tr.ccode[c][i];
  }
  fit.y.assign(y.begin(), y.end());
  fit.w.assign(w.begin(), w.end());
  fit.wsum = std::accumulate(fit.w.begin(), fit.w.end(), 0.0);
  // the upper class of the response, for the target statistics
  fit.tcls.resize(n);
  if (P.loss == 0) {
    std::vector<double> s(fit.y);
    std::sort(s.begin(), s.end());
    const double med = n % 2 ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
    for (int i = 0; i < n; ++i) fit.tcls[i] = fit.y[i] > med;
    double m = 0.0;
    for (int i = 0; i < n; ++i) m += fit.w[i] * fit.y[i];
    fit.bias = m / fit.wsum;
  } else {
    for (int i = 0; i < n; ++i) fit.tcls[i] = fit.y[i] > 0.5;
  }
  fit.inv_count.resize((std::size_t)n + 1);
  for (int k = 0; k <= n; ++k) fit.inv_count[k] = (double)P.ctr_borders / ((double)k + 1.0);
  // permutations: Fisher-Yates driven by the hash
  fit.perm.assign(P.nperm, std::vector<int>(n));
  for (int r = 0; r < P.nperm; ++r) {
    std::vector<int>& p = fit.perm[r];
    std::iota(p.begin(), p.end(), 0);
    if (P.has_time) continue;
    for (int i = n - 1; i > 0; --i) {
      const int j = (int)(hkey(P.seed, 0x50, (std::uint64_t)r, (std::uint64_t)i) % (std::uint64_t)(i + 1));
      std::swap(p[i], p[j]);
    }
  }
  fit.pcls.assign(P.nperm, std::vector<std::uint8_t>(n));
  for (int r = 0; r < P.nperm; ++r)
    for (int t = 0; t < n; ++t) fit.pcls[r][t] = (std::uint8_t)fit.tcls[fit.perm[r][t]];
  fit.ppos.assign(P.nperm, std::vector<int>(n));
  for (int r = 0; r < P.nperm; ++r)
    for (int t = 0; t < n; ++t) fit.ppos[r][fit.perm[r][t]] = t;
  if (y_ev.size() > 0) {
    fit.has_ev = true;
    bin_data(Xf_ev, Xc_ev, fit.borders, fit.ev, false, 0, nullptr, P.nthreads);
    fit.ev.n = y_ev.size();
    fit.yev.assign(y_ev.begin(), y_ev.end());
    fit.wev.assign(w_ev.begin(), w_ev.end());
  }
  fit.fit();

  // ---- the model as plain vectors -----------------------------------------
  std::vector<int> pmap(fit.projs.size(), -1);
  Rcpp::List pout;
  for (std::size_t k = 0; k < fit.projs.size(); ++k) {
    const Proj& p = fit.projs[k];
    if (p.used <= 0) continue;
    pmap[k] = pout.size();
    Rcpp::IntegerVector fsf(p.fs.size()), fsb(p.fs.size());
    for (std::size_t e = 0; e < p.fs.size(); ++e) { fsf[e] = p.fs[e].first; fsb[e] = p.fs[e].second; }
    Rcpp::NumericVector keys(p.keys.size());
    for (std::size_t e = 0; e < p.keys.size(); ++e) keys[e] = (double)p.keys[e];
    pout.push_back(Rcpp::List::create(
      Rcpp::Named("cats") = Rcpp::IntegerVector(p.cats.begin(), p.cats.end()),
      Rcpp::Named("fs_feature") = fsf, Rcpp::Named("fs_border") = fsb,
      Rcpp::Named("stride") = Rcpp::NumericVector(p.stride.begin(), p.stride.end()),
      Rcpp::Named("keys") = keys,
      Rcpp::Named("cnt1") = Rcpp::IntegerVector(p.cnt1.begin(), p.cnt1.end()),
      Rcpp::Named("tot") = Rcpp::IntegerVector(p.tot.begin(), p.tot.end()),
      Rcpp::Named("maxtot") = p.maxtot));
  }
  const int nt = (int)fit.trees.size();
  std::size_t nsplit = 0, nleaf = 0;
  for (const Tree& t : fit.trees) { nsplit += t.splits.size(); nleaf += t.leaf.size(); }
  Rcpp::IntegerVector tdepth(nt);
  Rcpp::IntegerMatrix splits((int)nsplit, 4);
  Rcpp::NumericVector leaf((R_xlen_t)nleaf), leafw((R_xlen_t)nleaf);
  std::vector<double> imp(pf + pc, 0.0);
  std::size_t si = 0, li = 0;
  for (int t = 0; t < nt; ++t) {
    const Tree& tr = fit.trees[t];
    const int d = (int)tr.splits.size();
    tdepth[t] = d;
    for (int k = 0; k < d; ++k) {
      const Split& s = tr.splits[k];
      splits((int)si, 0) = s.type;
      splits((int)si, 1) = s.type == 2 ? pmap[s.idx] : s.idx;
      splits((int)si, 2) = s.kind;
      splits((int)si, 3) = s.bin;
      ++si;
      // importance: what the leaf values lose when this split is undone
      double v = 0.0;
      for (int l = 0; l < (1 << d); ++l) {
        if (l & (1 << k)) continue;
        const int l1 = l | (1 << k);
        const double c0 = tr.leafw[l], c1 = tr.leafw[l1];
        if (c0 + c1 <= 0.0) continue;
        const double avr = (tr.leaf[l] * c0 + tr.leaf[l1] * c1) / (c0 + c1);
        v += (tr.leaf[l] - avr) * (tr.leaf[l] - avr) * c0 + (tr.leaf[l1] - avr) * (tr.leaf[l1] - avr) * c1;
      }
      if (s.type == 0) imp[s.idx] += v;
      else if (s.type == 1) imp[pf + s.idx] += v;
      else {
        const Proj& p = fit.projs[s.idx];
        const double share = v / (double)(p.cats.size() + p.fs.size());
        for (int c : p.cats) imp[pf + c] += share;
        for (const auto& f : p.fs) imp[f.first] += share;
      }
    }
    for (std::size_t l = 0; l < tr.leaf.size(); ++l) { leaf[(R_xlen_t)li] = tr.leaf[l]; leafw[(R_xlen_t)li] = tr.leafw[l]; ++li; }
  }
  double isum = std::accumulate(imp.begin(), imp.end(), 0.0);
  if (isum > 0.0) for (double& v : imp) v *= 100.0 / isum;
  Rcpp::List bl(pf);
  for (int f = 0; f < pf; ++f) bl[f] = Rcpp::NumericVector(fit.borders[f].begin(), fit.borders[f].end());
  return Rcpp::List::create(
    Rcpp::Named("bias") = fit.bias, Rcpp::Named("borders") = bl,
    Rcpp::Named("tree_depth") = tdepth, Rcpp::Named("splits") = splits,
    Rcpp::Named("leaf_values") = leaf, Rcpp::Named("leaf_weights") = leafw,
    Rcpp::Named("projections") = pout, Rcpp::Named("ctr_border_count") = P.ctr_borders,
    Rcpp::Named("importance") = Rcpp::NumericVector(imp.begin(), imp.end()),
    Rcpp::Named("eval_metric") = Rcpp::NumericVector(fit.evhist.begin(), fit.evhist.end()),
    Rcpp::Named("best_iteration") = fit.best_iter,
    Rcpp::Named("ordered_fitted") = Rcpp::NumericVector(fit.ofit.begin(), fit.ofit.end()));
}

namespace {

// Joint values above this many possible values (and above 4 per id) go
// through a hash table rather than a direct table, as in build_codes().
const std::uint64_t kDirectMin = 65536;

// A read-only view of a vector: a pointer and a length.
template <class T>
struct CSpan {
  const T* p = nullptr;
  std::size_t n = 0;
  const T* begin() const { return p; }
  const T* end() const { return p + n; }
  std::size_t size() const { return n; }
  const T& operator[](std::size_t i) const { return p[i]; }
};

// A projection at prediction time, its vectors read where the model holds
// them (one stored as another type is converted, into own_i / own_d).
struct PredProj {
  CSpan<int> cats, fsf, fsb, cnt1, tot;   // fs: (fsf[j], fsb[j]) as Proj::fs
  CSpan<double> stride, keys;
  int maxtot = 0;
  Rcpp::RObject hold;   // the model's list of the projection, kept while read
  std::vector<std::vector<int>> own_i;
  std::vector<std::vector<double>> own_d;
  CSpan<int> ints(SEXP v) {
    if (TYPEOF(v) == INTSXP) return {INTEGER(v), (std::size_t)Rf_xlength(v)};
    own_i.push_back(Rcpp::as<std::vector<int>>(v));
    return {own_i.back().data(), own_i.back().size()};
  }
  CSpan<double> doubles(SEXP v) {
    if (TYPEOF(v) == REALSXP) return {REAL(v), (std::size_t)Rf_xlength(v)};
    own_d.push_back(Rcpp::as<std::vector<double>>(v));
    return {own_d.back().data(), own_d.back().size()};
  }
  // (moving a vector of own_i / own_d keeps its storage, so the views stay)
  void read(SEXP x) {
    const Rcpp::List p(x);
    hold = p;
    own_i.reserve(5);
    own_d.reserve(2);
    cats = ints(p["cats"]);
    fsf = ints(p["fs_feature"]);
    fsb = ints(p["fs_border"]);
    stride = doubles(p["stride"]);
    keys = doubles(p["keys"]);
    cnt1 = ints(p["cnt1"]);
    tot = ints(p["tot"]);
    maxtot = Rcpp::as<int>(p["maxtot"]);
    if (fsb.size() != fsf.size() || stride.size() < cats.size() + fsf.size() || tot.size() < cnt1.size())
      Rcpp::stop("boost_predict_cpp: a projection of the model has vectors of inconsistent lengths.");
  }
};

// proj_key() for a projection at prediction time.
template <class GetCat, class GetBin>
inline bool proj_key(const PredProj& p, GetCat cat, GetBin fbin, std::uint64_t& key) {
  double k = 0.0;
  std::size_t e = 0;
  for (int c : p.cats) {
    const int v = cat(c);
    if (v < 0) return false;
    k += p.stride[e++] * (double)v;
  }
  for (std::size_t j = 0; j < p.fsf.size(); ++j)
    k += p.stride[e++] * (fbin(p.fsf[j]) > p.fsb[j] ? 1.0 : 0.0);
  key = (std::uint64_t)k;
  return true;
}

// A projection's joint value -> id at prediction time: a direct table
// indexed by the joint value when the largest one is small enough, else an
// open-addressing table. -1: not in the training data.
struct KeyLookup {
  std::vector<int> direct;
  KeyTable map;
  bool use_map = false;
  void build(const CSpan<double>& keys) {
    std::uint64_t maxkey = 0;
    for (double k : keys) maxkey = std::max(maxkey, (std::uint64_t)k);
    const std::uint64_t n = keys.size();
    use_map = n > 0 && maxkey >= std::max(kDirectMin, 4 * n);
    if (use_map) {
      map.reset((int)n);
      for (std::size_t e = 0; e < keys.size(); ++e) {
        const std::uint64_t k = (std::uint64_t)keys[e];
        const std::size_t s = map.find(k);
        if (map.id[s] < 0) { map.key[s] = k; map.id[s] = (int)e; }
      }
    } else if (n > 0) {
      direct.assign((std::size_t)maxkey + 1, -1);
      for (std::size_t e = 0; e < keys.size(); ++e) {
        int& d = direct[(std::size_t)(std::uint64_t)keys[e]];
        if (d < 0) d = (int)e;
      }
    }
  }
  int find(std::uint64_t k) const {
    if (use_map) return map.id[map.find(k)];
    return k < direct.size() ? direct[(std::size_t)k] : -1;
  }
};

// A projection's numeric splits at prediction time, each as the predictor,
// the border its bin must exceed and the element's stride. The borders are
// increasing, so a bin is above border b exactly when the value is above
// borders[b]; a missing value is in bin 0 and above no border.
struct NumSplit {
  int f;
  double thr, stride;
  std::uint64_t ustride;   // the stride as an integer
};
// The strides are integers whose product with the codes stays below 2^53
// (the fit refuses a projection whose joint values would not), so the joint
// value can be summed in 64-bit integers, as the fit does, with the same
// result as a sum in doubles.
struct PredSplits {
  std::vector<NumSplit> fs;
  std::vector<std::uint64_t> cstride;   // the categorical elements' strides
  bool exact = true;   // every border index is in range; else bins are searched
  void build(const PredProj& p, const std::vector<std::vector<double>>& borders) {
    const std::size_t nc = p.cats.size();
    for (std::size_t e = 0; e < nc; ++e) cstride.push_back((std::uint64_t)p.stride[e]);
    for (std::size_t j = 0; j < p.fsf.size(); ++j) {
      const int f = p.fsf[j], b = p.fsb[j];
      if (b < 0 || f < 0 || (std::size_t)f >= borders.size()) { exact = false; continue; }
      const double thr = (std::size_t)b < borders[f].size()
        ? borders[f][(std::size_t)b] : std::numeric_limits<double>::infinity();
      fs.push_back({f, thr, p.stride[nc + j], (std::uint64_t)p.stride[nc + j]});
    }
  }
};

// proj_key() with each numeric element compared to its border's value.
template <class GetCat, class GetX>
inline bool proj_key_x(const PredProj& p, const PredSplits& ps, GetCat cat, GetX xval,
                       std::uint64_t& key) {
  double k = 0.0;
  std::size_t e = 0;
  for (int c : p.cats) {
    const int v = cat(c);
    if (v < 0) return false;
    k += p.stride[e++] * (double)v;
  }
  for (const NumSplit& s : ps.fs) k += s.stride * (xval(s.f) > s.thr ? 1.0 : 0.0);
  key = (std::uint64_t)k;
  return true;
}

// One split of the trees at prediction time: type 0 is a numeric predictor
// above thr (its border's value; a missing value is above no border), type 1
// a categorical predictor equal to bin, any other a statistic (idx: its place
// in gmem) above bin.
struct PredSplit {
  int type, idx, bin;
  double thr;
};

// A run of numeric conditions on one column, conds[c0 .. c0 + nt), whose
// values thr are strictly increasing, nt <= 127. A row's rank, the number
// of them its value is above, is found by one binary search; condition
// c0 + j then holds exactly when the rank is above j, since a value above
// a threshold is above every smaller one. rthr[toff ..] holds the values
// and +infinity up to 2^lev > nt places, which no value is above.
struct RankRun {
  int col;
  std::uint32_t c0, nt;
  int lev;
  std::size_t toff;
};
const std::uint32_t kRankMax = 127;

// The distinct conditions of the splits: a split's (type, idx, bin), its
// condition cond[s] in conds, which are ordered by type and column; the
// numeric ones in runs found by rank where they can be, and the others,
// rest, one by one.
struct PredConds {
  std::vector<PredSplit> conds;
  std::vector<std::uint32_t> cond;   // one per split
  std::vector<RankRun> runs;
  std::vector<double> rthr;
  std::vector<std::uint32_t> rest;
  // the numeric conditions of a column, ordered by bin, in runs of at most
  // kRankMax; a run whose values do not increase strictly (a bin out of
  // range has the value +infinity) is left to the conditions one by one
  void build_runs() {
    const std::size_t nc = conds.size();
    std::size_t c = 0;
    while (c < nc) {
      if (conds[c].type != 0) { rest.push_back((std::uint32_t)c++); continue; }
      std::size_t e = c + 1;
      while (e < nc && e - c < kRankMax && conds[e].type == 0 && conds[e].idx == conds[c].idx) ++e;
      bool inc = true;
      for (std::size_t k = c + 1; k < e; ++k) inc = inc && conds[k - 1].thr < conds[k].thr;
      if (!inc) {
        for (std::size_t k = c; k < e; ++k) rest.push_back((std::uint32_t)k);
      } else {
        RankRun r;
        r.col = conds[c].idx;
        r.c0 = (std::uint32_t)c;
        r.nt = (std::uint32_t)(e - c);
        r.lev = 0;
        while (((std::uint32_t)1 << r.lev) <= r.nt) ++r.lev;
        r.toff = rthr.size();
        for (std::size_t k = c; k < e; ++k) rthr.push_back(conds[k].thr);
        rthr.resize(r.toff + ((std::size_t)1 << r.lev), std::numeric_limits<double>::infinity());
        runs.push_back(r);
      }
      c = e;
    }
  }
  void build(const std::vector<PredSplit>& sp) {
    const std::size_t ns = sp.size();
    std::vector<std::uint32_t> ord(ns);
    for (std::size_t s = 0; s < ns; ++s) ord[s] = (std::uint32_t)s;
    auto less = [&](std::uint32_t a, std::uint32_t b) {
      const PredSplit& x = sp[a];
      const PredSplit& y = sp[b];
      if (x.type != y.type) return x.type < y.type;
      if (x.idx != y.idx) return x.idx < y.idx;
      if (x.bin != y.bin) return x.bin < y.bin;
      return a < b;
    };
    std::sort(ord.begin(), ord.end(), less);
    cond.assign(ns, 0);
    for (std::size_t i = 0; i < ns; ++i) {
      const PredSplit& x = sp[ord[i]];
      if (conds.empty() || conds.back().type != x.type || conds.back().idx != x.idx ||
          conds.back().bin != x.bin)
        conds.push_back(x);
      cond[ord[i]] = (std::uint32_t)(conds.size() - 1);
    }
    build_runs();
  }
};

// Rows are taken in blocks of up to kPredBlock. For each block, the bins of
// the statistics are found projection by projection over all its rows, then
// the trees are evaluated one at a time over all its rows, each split
// reading its column for the whole block. Every row keeps its own sum,
// started at the bias and given the trees' leaf values in tree order.
const std::size_t kPredBlock = 256;

// A categorical column of newdata: its codes and, when `map` is not null,
// the map of a factor's integer codes 1..nmap to the training codes, any
// other code (NA) giving `na`.
struct PredCat {
  const int* x;
  const int* map;
  unsigned nmap;
  int na;
};

// The elements of a keyed group for the rows of a block: NC categorical
// codes with their strides, then NN numeric columns with their borders'
// values and strides (the joint value as the separate passes of
// PredictWorker sum it).
struct KeyedCols {
  const int* c[2];
  std::uint64_t cs[2];
  const double* x[4];
  double thr[4];
  std::uint64_t us[4];
};
const std::size_t kKeyedMaxCat = 2, kKeyedMaxNum = 4;

// One pass over the rows of a keyed group: each row's joint value, its
// slot in the group's table (lim for a row with a negative code or a joint
// value from lim on) and the bins of its gs statistics, copied from the
// slot's place in src to dst[e * bs + r]; G1: gs is 1. The elements are
// copied into locals first: a store through dst may alias anything, the
// locals nothing.
template <int NC, int NN, bool G1>
void keyed_rows(const KeyedCols& kc, std::size_t m, std::uint64_t lim, std::size_t gs,
                const std::uint8_t* src, std::uint8_t* dst, std::size_t bs) {
  const int* c0 = kc.c[0];
  const int* c1 = kc.c[1];
  const std::uint64_t s0 = kc.cs[0], s1 = kc.cs[1];
  const double* x0 = kc.x[0];
  const double* x1 = kc.x[1];
  const double* x2 = kc.x[2];
  const double* x3 = kc.x[3];
  const double t0 = kc.thr[0], t1 = kc.thr[1], t2 = kc.thr[2], t3 = kc.thr[3];
  const std::uint64_t u0 = kc.us[0], u1 = kc.us[1], u2 = kc.us[2], u3 = kc.us[3];
  for (std::size_t r = 0; r < m; ++r) {
    const int v0 = c0[r];
    bool ok = v0 >= 0;
    std::uint64_t k = s0 * (std::uint64_t)(std::int64_t)v0;
    if constexpr (NC > 1) {
      const int v1 = c1[r];
      ok = ok && v1 >= 0;
      k += s1 * (std::uint64_t)(std::int64_t)v1;
    }
    if constexpr (NN > 0) k += (std::uint64_t)(x0[r] > t0) * u0;
    if constexpr (NN > 1) k += (std::uint64_t)(x1[r] > t1) * u1;
    if constexpr (NN > 2) k += (std::uint64_t)(x2[r] > t2) * u2;
    if constexpr (NN > 3) k += (std::uint64_t)(x3[r] > t3) * u3;
    const std::uint64_t s = ok ? std::min<std::uint64_t>(k, lim) : lim;
    if constexpr (G1) dst[r] = src[(std::size_t)s];
    else {
      const std::uint8_t* t = src + (std::size_t)s * gs;
      for (std::size_t e = 0; e < gs; ++e) dst[e * bs + r] = t[e];
    }
  }
}

// keyed_rows for the group's numbers of elements, 1 <= nc <= kKeyedMaxCat
// and nn <= kKeyedMaxNum (other groups use the separate passes).
template <bool G1>
void keyed_rows_n(const KeyedCols& kc, std::size_t nc, std::size_t nn, std::size_t m,
                  std::uint64_t lim, std::size_t gs, const std::uint8_t* src, std::uint8_t* dst,
                  std::size_t bs) {
  using F = void (*)(const KeyedCols&, std::size_t, std::uint64_t, std::size_t,
                     const std::uint8_t*, std::uint8_t*, std::size_t);
  static const F fn[kKeyedMaxCat][kKeyedMaxNum + 1] = {
    {keyed_rows<1, 0, G1>, keyed_rows<1, 1, G1>, keyed_rows<1, 2, G1>, keyed_rows<1, 3, G1>,
     keyed_rows<1, 4, G1>},
    {keyed_rows<2, 0, G1>, keyed_rows<2, 1, G1>, keyed_rows<2, 2, G1>, keyed_rows<2, 3, G1>,
     keyed_rows<2, 4, G1>}};
  fn[nc - 1][nn](kc, m, lim, gs, src, dst, bs);
}

struct PredictWorker : public RcppParallel::Worker {
  const std::vector<const double*>& xf;   // the numeric columns
  const std::vector<PredCat>& xc;         // the categorical columns
  const std::vector<std::vector<double>>& borders;
  const std::vector<PredProj>& projs;
  const std::vector<KeyLookup>& lookup;
  const std::vector<PredSplits>& psplits;
  const int* tdepth;
  const std::vector<PredSplit>& sp;   // the splits of the trees, in order
  const PredConds& pc;                // their distinct conditions
  const double* leaf;
  int ntree, nb;
  double bias;
  // the statistics the trees use: (projection, kind)
  const std::vector<std::pair<int, int>>& feats;
  // the same statistics grouped by projection: group g is projection
  // gproj[g] and the statistics gmem[gbeg[g] .. gbeg[g + 1])
  const std::vector<int>& gproj;
  const std::vector<int>& gbeg;
  const std::vector<int>& gmem;
  // when not empty, the bins of group g for id i (i = the projection's
  // number of ids: not in the training data) at
  // tab[goff[g] + i * size of g ...], in the order of gmem; or, for a
  // group with gslot[g] >= 0, the bins of joint value i (i = gslot[g]: any
  // joint value from gslot[g] on, or not known) at the same place
  const std::uint8_t* tab;   // nullptr: no table
  const std::vector<std::size_t>& goff;
  const std::vector<std::int64_t>& gslot;
  double* out;
  rr::FpEnv fp;

  PredictWorker(const std::vector<const double*>& xf_, const std::vector<PredCat>& xc_,
                const std::vector<std::vector<double>>& borders_,
                const std::vector<PredProj>& projs_, const std::vector<KeyLookup>& lookup_,
                const std::vector<PredSplits>& psplits_, const int* tdepth_,
                const std::vector<PredSplit>& sp_, const PredConds& pc_, const double* leaf_, int ntree_,
                int nb_, double bias_, const std::vector<std::pair<int, int>>& feats_,
                const std::vector<int>& gproj_,
                const std::vector<int>& gbeg_, const std::vector<int>& gmem_,
                const std::uint8_t* tab_, const std::vector<std::size_t>& goff_,
                const std::vector<std::int64_t>& gslot_, double* out_)
    : xf(xf_), xc(xc_), borders(borders_), projs(projs_), lookup(lookup_),
      psplits(psplits_), tdepth(tdepth_), sp(sp_), pc(pc_), leaf(leaf_), ntree(ntree_), nb(nb_), bias(bias_),
      feats(feats_), gproj(gproj_), gbeg(gbeg_), gmem(gmem_),
      tab(tab_), goff(goff_), gslot(gslot_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    if (end <= begin) return;
    const std::size_t bs = std::min(kPredBlock, end - begin);
    // the bins of the statistics, statistic-major in the order of gmem:
    // fb[e * bs + r] for row r of the block
    // (8 bytes beyond the last statistic: the word reads below may pass
    // the end of a column by up to 7 bytes)
    std::vector<std::uint8_t> fb(feats.size() * bs + 8);
    // each condition's value, 0 or 1, for the rows of the block:
    // cb[c * bw + r], every byte up to the block's whole words written
    // before it is read
    const std::size_t bw = (bs + 7) / 8 * 8;
    const std::size_t nc = pc.conds.size();
    std::unique_ptr<std::uint8_t[]> cbuf(new std::uint8_t[nc * bw + 8]);
    std::uint8_t* cb = cbuf.get();
    std::vector<std::size_t> coff(pc.cond.size());
    for (std::size_t s = 0; s < coff.size(); ++s) coff[s] = (std::size_t)pc.cond[s] * bw;
    std::vector<std::uint64_t> kb(bs);
    std::vector<double> f(bw);
    std::vector<std::uint8_t> ok(bs);
    std::vector<int> ids(bs);
    std::vector<std::size_t> sl(bs);
    std::vector<std::uint32_t> lb(bs);
    std::vector<std::uint8_t> rkb(bw);   // the rows' ranks in a run
    // the codes of each categorical column for the rows of the block: a
    // factor's mapped into cbk, any other read where it is
    const std::size_t ncat = xc.size();
    std::vector<int> cbk;
    {
      std::size_t nmapped = 0;
      for (const PredCat& c : xc) nmapped += c.map != nullptr;
      cbk.resize(nmapped * bs);
    }
    std::vector<const int*> cp(ncat);
    const bool use_tab = tab != nullptr;
    // every bin is in [0, nb]: with nb <= 127 a statistic split can compare
    // the bins of 8 rows in one 64-bit word
    const bool swar = nb >= 0 && nb <= 127;
    for (std::size_t b0 = begin; b0 < end; b0 += bs) {
      const std::size_t m = std::min(bs, end - b0);
      for (std::size_t c = 0, k = 0; c < ncat; ++c) {
        const PredCat& pcc = xc[c];
        if (pcc.map == nullptr) { cp[c] = pcc.x + b0; continue; }
        int* dst = cbk.data() + (k++) * bs;
        const int* src = pcc.x + b0;
        const int* map = pcc.map;
        const unsigned nmap = pcc.nmap;
        const int na = pcc.na;
        for (std::size_t r = 0; r < m; ++r) {
          const unsigned v = (unsigned)src[r] - 1u;   // NA and codes < 1 wrap past nmap
          dst[r] = v < nmap ? map[v] : na;
        }
        cp[c] = dst;
      }
      for (std::size_t g = 0; g < gproj.size(); ++g) {
        const PredProj& p = projs[gproj[g]];
        const KeyLookup& lk = lookup[gproj[g]];
        const PredSplits& ps = psplits[gproj[g]];
        const std::size_t gs = (std::size_t)(gbeg[g + 1] - gbeg[g]);
        // the group's table is indexed by the joint value: one read per
        // statistic, with no id between
        const bool keyed = use_tab && gslot[g] >= 0;
        const std::uint64_t lim = keyed ? (std::uint64_t)gslot[g] : 0;
        const std::size_t ncat_g = ps.cstride.size(), nnum_g = ps.fs.size();
        if (keyed && ps.exact && ncat_g >= 1 && ncat_g <= kKeyedMaxCat && nnum_g <= kKeyedMaxNum) {
          // the joint value, slot and bins of each row in one pass
          KeyedCols kc{};
          for (std::size_t e = 0; e < ncat_g; ++e) {
            kc.c[e] = cp[(std::size_t)p.cats[e]];
            kc.cs[e] = ps.cstride[e];
          }
          for (std::size_t j = 0; j < nnum_g; ++j) {
            const NumSplit& s = ps.fs[j];
            kc.x[j] = xf[(std::size_t)s.f] + b0;
            kc.thr[j] = s.thr;
            kc.us[j] = s.ustride;
          }
          const std::uint8_t* src = tab + goff[g];
          std::uint8_t* dst = fb.data() + (std::size_t)gbeg[g] * bs;
          if (gs == 1) keyed_rows_n<true>(kc, ncat_g, nnum_g, m, lim, gs, src, dst, bs);
          else keyed_rows_n<false>(kc, ncat_g, nnum_g, m, lim, gs, src, dst, bs);
          continue;
        } else if (ps.exact) {
          // the joint value of each row, element by element
          // (in 64-bit integers: a row with a negative code wraps, and is
          // not used)
          for (std::size_t r = 0; r < m; ++r) { kb[r] = 0; ok[r] = 1; }
          std::size_t e = 0;
          for (int c : p.cats) {
            const int* col = cp[(std::size_t)c];
            const std::uint64_t s = ps.cstride[e++];
            for (std::size_t r = 0; r < m; ++r) {
              const int v = col[r];
              ok[r] &= (std::uint8_t)(v >= 0);
              kb[r] += s * (std::uint64_t)(std::int64_t)v;
            }
          }
          for (const NumSplit& s : ps.fs) {
            const double* col = xf[(std::size_t)s.f] + b0;
            const std::uint64_t st = s.ustride;
            for (std::size_t r = 0; r < m; ++r) kb[r] += (std::uint64_t)(col[r] > s.thr) * st;
          }
          if (keyed) {
            for (std::size_t r = 0; r < m; ++r)
              sl[r] = (std::size_t)(ok[r] ? std::min<std::uint64_t>(kb[r], lim) : lim) * gs;
          } else {
            for (std::size_t r = 0; r < m; ++r)
              ids[r] = ok[r] ? lk.find(kb[r]) : -1;
          }
        } else {
          for (std::size_t r = 0; r < m; ++r) {
            const std::size_t row = b0 + r;
            std::uint64_t key = 0;
            const bool known = proj_key(p, [&](int c) { return cp[(std::size_t)c][r]; },
                                        [&](int f) { return bin_of(xf[(std::size_t)f][row], borders[f]); },
                                        key);
            if (keyed)
              sl[r] = (std::size_t)(known ? std::min<std::uint64_t>(key, lim) : lim) * gs;
            else
              ids[r] = known ? lk.find(key) : -1;
          }
        }
        if (keyed) {
          for (std::size_t e = 0; e < gs; ++e) {
            const std::uint8_t* src = tab + goff[g] + e;
            std::uint8_t* dst = fb.data() + ((std::size_t)gbeg[g] + e) * bs;
            for (std::size_t r = 0; r < m; ++r) dst[r] = src[sl[r]];
          }
          continue;
        }
        if (use_tab) {
          const std::size_t unseen = p.cnt1.size();
          for (std::size_t e = 0; e < gs; ++e) {
            const std::uint8_t* src = tab + goff[g] + e;
            std::uint8_t* dst = fb.data() + ((std::size_t)gbeg[g] + e) * bs;
            for (std::size_t r = 0; r < m; ++r) {
              const std::size_t ti = ids[r] >= 0 ? (std::size_t)ids[r] : unseen;
              dst[r] = src[ti * gs];
            }
          }
          continue;
        }
        for (std::size_t r = 0; r < m; ++r) {
          int c1 = 0, ct = 0;
          if (ids[r] >= 0) { c1 = p.cnt1[ids[r]]; ct = p.tot[ids[r]]; }
          for (int e = gbeg[g]; e < gbeg[g + 1]; ++e) {
            const int k = gmem[e];
            fb[(std::size_t)e * bs + r] = feats[k].second == 3
              ? ctr_bin((double)ct / ((double)p.maxtot + 1.0), nb)
              : ctr_bin(((double)c1 + kPrior[feats[k].second]) / ((double)ct + 1.0), nb);
          }
        }
      }
      const std::size_t mw = (m + 7) / 8 * 8;
      const std::uint64_t hi = 0x8080808080808080ULL;
      // the numeric conditions of each run from the rows' ranks
      for (const RankRun& k : pc.runs) {
        const double* col = xf[(std::size_t)k.col] + b0;
        const double* thr = pc.rthr.data() + k.toff;
        const std::uint32_t top = (std::uint32_t)1 << k.lev;
        std::uint8_t* rk = rkb.data();
        // a binary search for every row of the block, one step at a time:
        // before the step of h, each row's value x is above every value of
        // thr[0 .. rk) and above none from thr[rk + 2h] on; the last place,
        // thr[top - 1], is +infinity, so rk ends at most top - 1 <= 127
        for (std::size_t r = 0; r < m; ++r) rk[r] = 0;
        for (std::uint32_t h = top >> 1; h > 0; h >>= 1) {
          const double* th = thr + (h - 1);
          const std::uint8_t hb = (std::uint8_t)h;
          for (std::size_t r = 0; r < m; ++r)
            rk[r] += hb & (std::uint8_t)(0u - (std::uint32_t)(col[r] > th[rk[r]]));
        }
        for (std::size_t r = 0; r < m; ++r) rk[r] += (std::uint8_t)(col[r] > thr[rk[r]]);
        for (std::size_t r = m; r < mw; ++r) rk[r] = 0;
        // with each rank v <= 127 and 1 <= j + 1 <= 127, the byte
        // (v | 0x80) - (j + 1) does not borrow, and its high bit is set
        // exactly when v > j
        for (std::uint32_t j = 0; j < k.nt; ++j) {
          std::uint8_t* dst = cb + (std::size_t)(k.c0 + j) * bw;
          const std::uint64_t sub = (std::uint64_t)(j + 1) * 0x0101010101010101ULL;
          for (std::size_t r = 0; r < mw; r += 8) {
            std::uint64_t v;
            std::memcpy(&v, rk + r, 8);
            v = (((v | hi) - sub) & hi) >> 7;
            std::memcpy(dst + r, &v, 8);
          }
        }
      }
      // every other distinct condition once over the block
      for (std::uint32_t c : pc.rest) {
        const PredSplit& s = pc.conds[c];
        std::uint8_t* dst = cb + c * bw;
        if (s.type == 0) {
          const double* col = xf[(std::size_t)s.idx] + b0;
          const double thr = s.thr;
          for (std::size_t r = 0; r < m; ++r) dst[r] = (std::uint8_t)(col[r] > thr);
        } else if (s.type == 1) {
          const int* col = cp[(std::size_t)s.idx];
          const int bin = s.bin;
          for (std::size_t r = 0; r < m; ++r) dst[r] = (std::uint8_t)(col[r] == bin);
        } else if (swar && s.bin >= 0 && s.bin < 127) {
          // with each bin v <= 127 and 1 <= bin + 1 <= 128, the byte
          // (v | 0x80) - (bin + 1) is in [0, 254], so no lane borrows from
          // the next, and its high bit is set exactly when v > bin
          const std::uint8_t* col = fb.data() + (std::size_t)s.idx * bs;
          const std::uint64_t sub = (std::uint64_t)(s.bin + 1) * 0x0101010101010101ULL;
          for (std::size_t r = 0; r < mw; r += 8) {
            std::uint64_t v;
            std::memcpy(&v, col + r, 8);
            v = (((v | hi) - sub) & hi) >> 7;
            std::memcpy(dst + r, &v, 8);
          }
          continue;
        } else {
          const std::uint8_t* col = fb.data() + (std::size_t)s.idx * bs;
          const int bin = s.bin;
          for (std::size_t r = 0; r < m; ++r) dst[r] = (std::uint8_t)((int)col[r] > bin);
        }
        for (std::size_t r = m; r < mw; ++r) dst[r] = 0;
      }
      for (std::size_t r = 0; r < m; ++r) f[r] = bias;
      std::size_t si = 0, li = 0;
      for (int t = 0; t < ntree; ++t) {
        const int d = tdepth[t];
        if (d <= 8) {
          // A byte holds a row's leaf index: the 0/1 bytes of a split's
          // condition, shifted by its level k <= 7, stay in their lanes, so
          // 8 rows are ORed in one 64-bit word, whatever the byte order.
          const std::size_t* co = coff.data() + si;
          const double* lv = leaf + li;
          for (std::size_t r = 0; r < mw; r += 8) {
            std::uint64_t w = 0;
            for (int k = 0; k < d; ++k) {
              std::uint64_t v;
              std::memcpy(&v, cb + co[k] + r, 8);
              w |= v << k;
            }
            std::uint8_t l[8];
            std::memcpy(l, &w, 8);
            const std::size_t e = std::min<std::size_t>(8, m - r);
            for (std::size_t j = 0; j < e; ++j) f[r + j] += lv[l[j]];
          }
          si += (std::size_t)d;
          li += (std::size_t)1 << d;
          continue;
        }
        // a deeper tree: the leaf index needs more than a byte, so build it
        // row by row from the same condition bytes
        std::uint32_t* l = lb.data();
        for (std::size_t r = 0; r < m; ++r) l[r] = 0;
        for (int k = 0; k < d; ++k, ++si) {
          const std::uint8_t* c = cb + coff[si];
          for (std::size_t r = 0; r < m; ++r) l[r] |= (std::uint32_t)c[r] << k;
        }
        const double* lv = leaf + li;
        for (std::size_t r = 0; r < m; ++r) f[r] += lv[l[r]];
        li += (std::size_t)1 << d;
      }
      for (std::size_t r = 0; r < m; ++r) out[b0 + r] = f[r];
    }
  }
};

// Fills the bins of each group for every id of its projection, and for a
// value not in the training data (no counts), with the expressions of
// PredictWorker. A group with gslot[g] >= 0 is filled by joint value
// instead: every joint value below gslot[g] and gslot[g] itself first get
// the bins of a value not in the training data, then each id's joint value
// the bins of that id, the ids from last to first, so that a joint value
// listed twice keeps its first id, as KeyLookup does.
struct BinTableWorker : public RcppParallel::Worker {
  const std::vector<PredProj>& projs;
  const std::vector<std::pair<int, int>>& feats;
  const std::vector<int>& gproj;
  const std::vector<int>& gbeg;
  const std::vector<int>& gmem;
  const std::vector<std::size_t>& goff;
  const std::vector<std::int64_t>& gslot;
  int nb;
  std::uint8_t* tab;
  rr::FpEnv fp;
  BinTableWorker(const std::vector<PredProj>& projs_, const std::vector<std::pair<int, int>>& feats_,
                 const std::vector<int>& gproj_, const std::vector<int>& gbeg_,
                 const std::vector<int>& gmem_, const std::vector<std::size_t>& goff_,
                 const std::vector<std::int64_t>& gslot_, int nb_, std::uint8_t* tab_)
    : projs(projs_), feats(feats_), gproj(gproj_), gbeg(gbeg_), gmem(gmem_), goff(goff_),
      gslot(gslot_), nb(nb_), tab(tab_) {}
  // the bins of the group's statistics for counts c1 of ct
  void bins(const PredProj& p, std::size_t g, std::size_t gs, int c1, int ct, std::uint8_t* dst) const {
    for (std::size_t e = 0; e < gs; ++e) {
      const int k = gmem[(std::size_t)gbeg[g] + e];
      dst[e] = feats[k].second == 3
        ? ctr_bin((double)ct / ((double)p.maxtot + 1.0), nb)
        : ctr_bin(((double)c1 + kPrior[feats[k].second]) / ((double)ct + 1.0), nb);
    }
  }
  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t g = begin; g < end; ++g) {
      const PredProj& p = projs[gproj[g]];
      const std::size_t gs = (std::size_t)(gbeg[g + 1] - gbeg[g]), m = p.cnt1.size();
      std::uint8_t* dst = tab + goff[g];
      if (gslot[g] >= 0) {
        const std::size_t ns = (std::size_t)gslot[g];
        bins(p, g, gs, 0, 0, dst + ns * gs);
        for (std::size_t k = 0; k < ns; ++k) std::memcpy(dst + k * gs, dst + ns * gs, gs);
        const CSpan<double>& keys = p.keys;
        for (std::size_t id = std::min(m, keys.size()); id-- > 0;)
          bins(p, g, gs, p.cnt1[id], p.tot[id], dst + (std::size_t)(std::uint64_t)keys[id] * gs);
        continue;
      }
      for (std::size_t id = 0; id <= m; ++id, dst += gs)
        bins(p, g, gs, id < m ? p.cnt1[id] : 0, id < m ? p.tot[id] : 0, dst);
    }
  }
};

// Decides, for each group, whether its table is indexed by joint value
// (gslot[g]: the largest one + 1, the place of any value not in the
// training data) or by id (-1): at most 16 bytes per id and statistic, or
// 64 KiB per statistic.
struct GroupSlotWorker : public RcppParallel::Worker {
  const std::vector<PredProj>& projs;
  const std::vector<int>& gproj;
  std::vector<std::int64_t>& gslot;
  GroupSlotWorker(const std::vector<PredProj>& projs_, const std::vector<int>& gproj_,
                  std::vector<std::int64_t>& gslot_)
    : projs(projs_), gproj(gproj_), gslot(gslot_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t g = begin; g < end; ++g) {
      const CSpan<double>& keys = projs[(std::size_t)gproj[g]].keys;
      std::uint64_t maxkey = 0;
      for (double k : keys) maxkey = std::max(maxkey, (std::uint64_t)k);
      const std::uint64_t nk = keys.size();
      if (nk == 0) { gslot[g] = 0; continue; }
      gslot[g] = maxkey < std::max<std::uint64_t>(kDirectMin, 16 * nk) - 1 ? (std::int64_t)maxkey + 1 : -1;
    }
  }
};

}  // namespace

// The model's value on the link scale for each of the `n` rows, from the
// first `ntree` trees. `xnum`: the numeric columns, doubles; `xcat`: the
// categorical columns, integers, with `cmap` and `cna` as .bt_columns()
// gives them.
// [[Rcpp::export]]
Rcpp::NumericVector boost_predict_cpp(const Rcpp::List& model, const Rcpp::List& xnum,
                                      const Rcpp::List& xcat, const Rcpp::List& cmap,
                                      const Rcpp::IntegerVector& cna, int n, int ntree, int nthreads) {
  if (n < 0) Rcpp::stop("boost_predict_cpp: n must be >= 0.");
  std::vector<const double*> xf((std::size_t)xnum.size());
  for (R_xlen_t j = 0; j < xnum.size(); ++j) {
    SEXP v = xnum[j];
    if (TYPEOF(v) != REALSXP || Rf_xlength(v) != n)
      Rcpp::stop("boost_predict_cpp: numeric column %d is not a double vector of %d rows.", (int)j + 1, n);
    xf[(std::size_t)j] = REAL(v);
  }
  if (cmap.size() != xcat.size() || cna.size() != xcat.size())
    Rcpp::stop("boost_predict_cpp: xcat, cmap and cna differ in length.");
  std::vector<PredCat> xc((std::size_t)xcat.size());
  for (R_xlen_t j = 0; j < xcat.size(); ++j) {
    SEXP v = xcat[j], mp = cmap[j];
    if (TYPEOF(v) != INTSXP || Rf_xlength(v) != n)
      Rcpp::stop("boost_predict_cpp: categorical column %d is not an integer vector of %d rows.", (int)j + 1, n);
    PredCat& c = xc[(std::size_t)j];
    c.x = INTEGER(v);
    c.map = nullptr; c.nmap = 0; c.na = cna[j];
    if (!Rf_isNull(mp)) {
      if (TYPEOF(mp) != INTSXP) Rcpp::stop("boost_predict_cpp: level map %d is not an integer vector.", (int)j + 1);
      c.map = INTEGER(mp);
      c.nmap = (unsigned)Rf_xlength(mp);
    }
  }
  const Rcpp::List bl = model["borders"];
  std::vector<std::vector<double>> borders(bl.size());
  for (R_xlen_t f = 0; f < bl.size(); ++f) borders[f] = Rcpp::as<std::vector<double>>(bl[f]);
  const Rcpp::List pl = model["projections"];
  std::vector<PredProj> projs(pl.size());
  std::vector<KeyLookup> lookup(pl.size());
  std::vector<PredSplits> psplits(pl.size());
  for (R_xlen_t k = 0; k < pl.size(); ++k) {
    projs[k].read(pl[k]);
    psplits[k].build(projs[k], borders);
  }
  const Rcpp::IntegerVector tdepth = model["tree_depth"];
  const Rcpp::IntegerMatrix splits = Rcpp::as<Rcpp::IntegerMatrix>(model["splits"]);
  const Rcpp::NumericVector leaf = model["leaf_values"];
  ntree = std::min<int>(ntree, tdepth.size());
  std::vector<std::pair<int, int>> feats;
  std::vector<int> fos(splits.nrow(), -1);
  int si = 0;
  for (int t = 0; t < ntree; ++t) {
    for (int k = 0; k < tdepth[t]; ++k, ++si) {
      if (splits(si, 0) != 2) continue;
      const std::pair<int, int> f(splits(si, 1), splits(si, 2));
      auto it = std::find(feats.begin(), feats.end(), f);
      fos[si] = (int)(it - feats.begin());
      if (it == feats.end()) feats.push_back(f);
    }
  }
  // group the statistics by projection, so a row's joint value is found
  // once per projection however many statistics use it
  std::vector<int> gproj, gbeg, gmem;
  {
    std::vector<int> gof(pl.size(), -1), gcount;
    for (const auto& f : feats) {
      if (gof[f.first] < 0) { gof[f.first] = (int)gproj.size(); gproj.push_back(f.first); gcount.push_back(0); }
      ++gcount[gof[f.first]];
    }
    gbeg.assign(gproj.size() + 1, 0);
    for (std::size_t g = 0; g < gproj.size(); ++g) gbeg[g + 1] = gbeg[g] + gcount[g];
    gmem.assign(feats.size(), 0);
    std::vector<int> pos(gbeg.begin(), gbeg.end() - 1);
    std::vector<int> at(feats.size());
    for (std::size_t k = 0; k < feats.size(); ++k) {
      at[k] = pos[gof[feats[k].first]]++;
      gmem[at[k]] = (int)k;
    }
    // the splits name a statistic by its place in gmem
    for (int& f : fos) if (f >= 0) f = at[f];
  }
  const int nb = Rcpp::as<int>(model["ctr_border_count"]);
  // the bins of every id, when that is less work than computing them for
  // each row
  std::vector<std::size_t> goff(gproj.size() + 1, 0);
  for (std::size_t g = 0; g < gproj.size(); ++g)
    goff[g + 1] = goff[g] + (projs[gproj[g]].cnt1.size() + 1) * (std::size_t)(gbeg[g + 1] - gbeg[g]);
  // (uninitialized: BinTableWorker writes every byte)
  std::unique_ptr<std::uint8_t[]> tab;
  // with the table, a group whose largest joint value is small enough is
  // indexed by joint value, with no lookup of the id
  std::vector<std::int64_t> gslot(gproj.size(), -1);
  const bool use_tab = !gproj.empty() && goff.back() <= (std::size_t)n * feats.size();
  if (use_tab) {
    GroupSlotWorker sw(projs, gproj, gslot);
    if (nthreads > 1 && gproj.size() > 1)
      RcppParallel::parallelFor(0, gproj.size(), sw, 1, nthreads);
    else
      sw(0, gproj.size());
    for (std::size_t g = 0; g < gproj.size(); ++g) {
      const std::size_t rows = gslot[g] >= 0 ? (std::size_t)gslot[g] + 1 : projs[gproj[g]].cnt1.size() + 1;
      goff[g + 1] = goff[g] + rows * (std::size_t)(gbeg[g + 1] - gbeg[g]);
    }
    tab.reset(new std::uint8_t[goff.back()]);
    BinTableWorker tw(projs, feats, gproj, gbeg, gmem, goff, gslot, nb, tab.get());
    if (nthreads > 1 && gproj.size() > 1)
      RcppParallel::parallelFor(0, gproj.size(), tw, 1, nthreads);
    else
      tw(0, gproj.size());
  }
  // the id lookups of the groups not indexed by joint value
  for (std::size_t g = 0; g < gproj.size(); ++g)
    if (gslot[g] < 0) lookup[(std::size_t)gproj[g]].build(projs[(std::size_t)gproj[g]].keys);
  // the splits of the trees, decoded once
  std::vector<PredSplit> sp((std::size_t)si);
  for (int s = 0; s < si; ++s) {
    PredSplit& q = sp[(std::size_t)s];
    q.type = splits(s, 0); q.idx = splits(s, 1); q.bin = splits(s, 3); q.thr = 0.0;
    if (q.type == 0) {
      const std::vector<double>& b = borders[(std::size_t)q.idx];
      q.thr = q.bin >= 0 && (std::size_t)q.bin < b.size() ? b[(std::size_t)q.bin]
        : std::numeric_limits<double>::infinity();
    } else if (q.type != 1) {
      q.idx = fos[(std::size_t)s];
    }
  }
  PredConds pc;
  pc.build(sp);
  Rcpp::NumericVector out(n);
  PredictWorker worker(xf, xc,
                       borders, projs, lookup, psplits, tdepth.begin(), sp, pc, leaf.begin(), ntree,
                       nb, Rcpp::as<double>(model["bias"]),
                       feats, gproj, gbeg, gmem, tab.get(), goff, gslot, out.begin());
  if (nthreads > 1 && n > 256)
    RcppParallel::parallelFor(0, (std::size_t)n, worker, 256, nthreads);
  else
    worker(0, (std::size_t)n);
  return out;
}
