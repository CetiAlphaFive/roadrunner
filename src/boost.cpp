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
// for (tree, row, candidate split), and every sum is formed by one thread in
// row order, so a fit is the same for every thread count.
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

  // The best split of candidate c0 (a numeric or one-level predictor).
  void one(std::size_t c0, Dense& dense, Scratch& scratch) const {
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
  std::unordered_map<std::string, int> proj_of;
  std::map<std::vector<std::pair<int, int>>, std::vector<std::uint32_t>> fsbits_cache;   // per tree
  std::vector<Tree> trees;
  // hash tables of build_codes(), one per build running at once
  mutable std::mutex tables_mu;
  mutable std::vector<std::unique_ptr<KeyTable>> tables;
  std::vector<double> F, Fev, evhist;
  double bias = 0.0, wsum = 0.0;
  int best_iter = 0;

  explicit Fitter(const Params& p) : P(p) {}

  bool is_onehot(int c) const { return ccard[c] <= P.one_hot_max; }

  // The index of a projection, registered when it is new (its codes and
  // statistics are built by build_codes() and build_ts()). -1 when its joint
  // values would not fit in an exact integer.
  int get_proj(const std::vector<int>& cats, const std::vector<std::pair<int, int>>& fs) {
    Proj p;
    p.cats = cats;
    p.fs = fs;
    const std::string name = proj_name(p);
    auto it = proj_of.find(name);
    if (it != proj_of.end()) return it->second;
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
    projs.push_back(std::move(p));
    const int id = (int)projs.size() - 1;
    proj_of.emplace(name, id);
    return id;
  }

  // The codes of the training rows (ids in order of first appearance), the
  // counts over all rows and the counter statistic. Touches only `p`, so
  // different projections can be built at the same time. Rebuilding a
  // projection whose arrays were dropped gives the same ids again.
  void build_codes(Proj& p) const {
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
    struct W : public RcppParallel::Worker {
      Fitter& f;
      const std::vector<int>& list;
      int r;
      rr::FpEnv fp;
      W(Fitter& f_, const std::vector<int>& l_, int r_) : f(f_), list(l_), r(r_) {}
      void operator()(std::size_t b, std::size_t e) {
        fp.apply();
        for (std::size_t k = b; k < e; ++k) {
          Proj& p = f.projs[list[k]];
          if (!p.live) f.build_codes(p);
          if (r >= 0) f.build_ts(p, r);
          else for (int q = 0; q < f.P.nperm; ++q) f.build_ts(p, q);
        }
      }
    };
    const std::vector<int> todo = pending(list, r);
    if (todo.empty()) return;
    set_fsbits(todo);
    W w(*this, todo, r);
    if (P.nthreads > 1 && todo.size() > 1) RcppParallel::parallelFor(0, todo.size(), w, 1, P.nthreads);
    else w(0, todo.size());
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
        struct BW : public RcppParallel::Worker {
          const Fitter& f;
          const std::vector<std::pair<int, int>>& fs;
          std::uint32_t* bits;
          BW(const Fitter& f_, const std::vector<std::pair<int, int>>& fs_, std::uint32_t* b_) : f(f_), fs(fs_), bits(b_) {}
          void operator()(std::size_t lo, std::size_t hi) {
            for (std::size_t e = 0; e < fs.size(); ++e) {
              const std::uint8_t* b = f.tr.fbin[fs[e].first].data();
              const int border = fs[e].second;
              for (std::size_t i = lo; i < hi; ++i) bits[i] |= (std::uint32_t)(b[i] > border) << e;
            }
          }
        };
        BW bwk(*this, p.fs, bits.data());
        if (P.nthreads > 1 && tr.n >= 16384) RcppParallel::parallelFor(0, (std::size_t)tr.n, bwk, 8192, P.nthreads);
        else bwk(0, (std::size_t)tr.n);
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
  // rows stay outside, on the calling thread, in row order.
  template <class F> void per_row(std::size_t n, bool par, const F& f) const {
    struct RW : public RcppParallel::Worker {
      const F& f;
      rr::FpEnv fp;
      explicit RW(const F& f_) : f(f_) {}
      void operator()(std::size_t lo, std::size_t hi) {
        fp.apply();
        f(lo, hi);
      }
    };
    if (par && P.nthreads > 1 && n >= 16384) {
      RW rw(f);
      RcppParallel::parallelFor(0, n, rw, 8192, P.nthreads);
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
    struct CW : public RcppParallel::Worker {
      const F& f;
      rr::FpEnv fp;
      explicit CW(const F& f_) : f(f_) {}
      void operator()(std::size_t lo, std::size_t hi) {
        fp.apply();
        for (std::size_t k = lo; k < hi; ++k) f(k);
      }
    };
    if (par && P.nthreads > 1 && nchunk > 1) {
      CW cw(f);
      RcppParallel::parallelFor(0, nchunk, cw, 1, P.nthreads);
    } else {
      for (std::size_t k = 0; k < nchunk; ++k) f(k);
    }
  }

  // par: the caller is the main thread, outside any parallel region.
  void gradients(const std::vector<double>& f, const std::vector<double>& yy,
                 std::vector<double>& g, std::vector<double>& h, bool par = false) const {
    const std::size_t n = f.size();
    g.resize(n);
    h.resize(n);
    if (P.loss == 0) {
      for (std::size_t i = 0; i < n; ++i) { g[i] = yy[i] - f[i]; h[i] = 1.0; }
    } else {
      const double* fp = f.data();
      const double* yp = yy.data();
      double* gp = g.data();
      double* hp = h.data();
      per_row(n, par, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i) {
          const double p = 1.0 / (1.0 + std::exp(-fp[i]));
          gp[i] = yp[i] - p;
          hp[i] = p * (1.0 - p);
        }
      });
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

  // Sampling weights of the rows for one tree.
  void sample(int t, const std::vector<double>& g, std::vector<double>& b) const {
    const int n = tr.n;
    b.assign(n, 1.0);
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
      double mean_abs = 0.0;
      for (int i = 0; i < n; ++i) mean_abs += std::fabs(g[i]);
      mean_abs /= (double)n;
      const double reg = mean_abs * mean_abs;
      std::vector<double> gh(n);
      {
        const double* gp = g.data();
        double* ghp = gh.data();
        per_row((std::size_t)n, true, [&](std::size_t lo, std::size_t hi) {
          for (std::size_t i = lo; i < hi; ++i) ghp[i] = std::sqrt(gp[i] * gp[i] + reg);
        });
      }
      // mu: with the k largest kept for certain, mu = (sum of the rest) /
      // (target - k), for the smallest k whose next largest value is not
      // above that. The values are bucketed by size, the buckets scanned
      // from the top, and only the bucket where the condition turns is
      // sorted.
      const double target = P.subsample * (double)n;
      double mu = std::numeric_limits<double>::infinity();
      if (P.subsample < 1.0) {
        const int nbk = 2048;
        double gmax = 0.0, total = 0.0;
        for (int i = 0; i < n; ++i) { gmax = std::max(gmax, gh[i]); total += gh[i]; }
        const double scale = gmax > 0.0 ? (double)nbk / gmax : 0.0;
        std::vector<int> cnt(nbk, 0), bk(n);
        std::vector<double> sum(nbk, 0.0), top(nbk, 0.0);
        for (int i = 0; i < n; ++i) {
          int k = (int)(gh[i] * scale);
          if (k >= nbk) k = nbk - 1;
          bk[i] = k;
          cnt[k] += 1;
          sum[k] += gh[i];
          if (gh[i] > top[k]) top[k] = gh[i];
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
          // It turns inside this bucket: its values one by one, largest first.
          std::vector<double> in;
          in.reserve(cnt[bkt]);
          for (int i = 0; i < n; ++i) if (bk[i] == bkt) in.push_back(gh[i]);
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
    const int n = tr.n;
    if (has_ev) Fev.assign(ev.n, bias);
    std::vector<double> g, h, b, bg(n), bw(n);
    std::vector<int> rows, leaf(n), lcnt;
    // per level: the sampled rows in the smaller child of each parent leaf,
    // and the per-chunk counts behind rows_small and lcnt
    std::vector<int> rows_small, ck_lcnt;
    std::vector<std::size_t> ck_cnt;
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
    const int np = big.empty() ? 1 : P.nperm;
    const int nstruct = std::max(1, np - 1);
    std::vector<std::vector<double>> Fp(np, std::vector<double>(n, bias));
    std::vector<std::vector<double>> gbuf(np), hbuf(np);
    std::vector<std::vector<int>> lbuf(np);

    for (int t = 0; t < P.iterations; ++t) {
      if (t % 16 == 0) Rcpp::checkUserInterrupt();
      // the permutation whose ordered statistics choose this tree
      const int r = np > 1
        ? 1 + (int)(hkey(P.seed, 0x54, (std::uint64_t)t, 0) % (std::uint64_t)nstruct) : 0;
      gradients(Fp[r], y, g, h, true);
      sample(t, g, b);
      rows.clear();
      {
        const double* bp = b.data();
        const double* wp = w.data();
        const double* gp = g.data();
        double* bwp = bw.data();
        double* bgp = bg.data();
        unsigned char* sp = sampled.data();
        per_row((std::size_t)n, true, [&](std::size_t lo, std::size_t hi) {
          for (std::size_t i = lo; i < hi; ++i) {
            bwp[i] = bp[i] * wp[i];
            bgp[i] = bwp[i] * gp[i];
            sp[i] = bwp[i] > 0.0;
          }
        });
      }
      double sw = 0.0, sg2 = 0.0;
      for (int i = 0; i < n; ++i) {
        if (sampled[i]) {
          rows.push_back(i);
          sw += bw[i];
          sg2 += bw[i] * g[i] * g[i];
        }
      }
      const double sdg = sw > 0.0 ? std::sqrt(sg2 / sw) : 0.0;
      const double noise_sd = P.random_strength * sdg / (1.0 + P.lr * (double)t);

      Tree tree;
      std::fill(fhist_level.begin(), fhist_level.end(), -1);
      fsbits_cache.clear();
      std::fill(leaf.begin(), leaf.end(), 0);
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
        struct FW : public RcppParallel::Worker {
          Fitter& f;
          const LevelWorker& lw;
          const std::vector<int>& tasks;
          const std::vector<int>& pl;
          int r;
          double* num;
          double* den;
          unsigned char* div;
          std::atomic<std::size_t> next;
          rr::FpEnv fp;
          FW(Fitter& f_, const LevelWorker& lw_, const std::vector<int>& tasks_, const std::vector<int>& pl_,
             int r_, double* num_, double* den_, unsigned char* div_)
            : f(f_), lw(lw_), tasks(tasks_), pl(pl_), r(r_), num(num_), den(den_), div(div_), next(0) {}
          // each call takes the next task until none is left
          void operator()(std::size_t, std::size_t) {
            fp.apply();
            LevelWorker::Dense dense;
            LevelWorker::Scratch scratch;
            const int ncut = f.P.ctr_borders, nb = ncut + 1;
            for (;;) {
              const std::size_t k = next.fetch_add(1);
              if (k >= tasks.size()) break;
              if (tasks[k] >= 0) {
                lw.one((std::size_t)tasks[k], dense, scratch);
                continue;
              }
              const std::size_t j = (std::size_t)(-1 - tasks[k]);
              const int pi = pl[j];
              Proj& p = f.projs[pi];
              if (!p.live) f.build_codes(p);
              f.build_ts(p, r);
              if (p.keys.size() < 2) continue;
              Cand c4[4];
              for (int q = 0; q < 4; ++q)
                c4[q] = {2, pi, q, q < 3 ? p.ts[(std::size_t)r * 3 + q].data() : p.counter.data(), nb, 0, 1.0,
                         nullptr, nullptr, nullptr};
              const std::size_t off = j * 4 * ncut;
              lw.four(c4, num + off, den + off, div + off, dense);
            }
          }
        };
        FW fw(*this, worker, tasks, pl, r, pnum.data(), pden.data(), pdiv.data());
        if (P.nthreads > 1 && tasks.size() > 1)
          RcppParallel::parallelFor(0, std::min(tasks.size(), (std::size_t)P.nthreads), fw, 1, P.nthreads);
        else
          fw(0, 1);
        // U of the model-size penalty: the most joint values among this
        // level's candidates
        double msr_U = 1.0;
        for (int pi : pl) msr_U = std::max(msr_U, (double)projs[pi].keys.size());
        for (std::size_t j = 0; j < pl.size(); ++j) {
          const int pi = pl[j];
          projs[pi].stamp = t;
          const Proj& p = projs[pi];
          if (p.keys.size() < 2) continue;
          std::uint64_t nh = 1469598103934665603ull;   // FNV-1a of the name
          for (unsigned char ch : proj_name(p)) nh = (nh ^ ch) * 1099511628211ull;
          const std::uint64_t tag = ((std::uint64_t)2 << 40) + (mix64(nh) % ((std::uint64_t)1 << 36)) * 4;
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
        std::vector<double>& gq = q == r ? g : gbuf[q];
        std::vector<double>& hq = q == r ? h : hbuf[q];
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
        if (q != r) gradients(Fp[q], y, gq, hq);
        std::vector<double> sg(nl, 0.0), sh(nl, 0.0), lv(nl);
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
      if (np > 1 && P.nthreads > 1) {
        struct PW : public RcppParallel::Worker {
          const std::function<void(int)>& f;
          rr::FpEnv fp;
          explicit PW(const std::function<void(int)>& f_) : f(f_) {}
          void operator()(std::size_t b, std::size_t e) {
            fp.apply();
            for (std::size_t q = b; q < e; ++q) f((int)q);
          }
        };
        const std::function<void(int)> fn = update;
        PW pw(fn);
        RcppParallel::parallelFor(0, (std::size_t)np, pw, 1, P.nthreads);
      } else {
        for (int q = np - 1; q >= 0; --q) update(q);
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
    Rcpp::Named("best_iteration") = fit.best_iter);
}

namespace {

struct PredictWorker : public RcppParallel::Worker {
  const Rcpp::NumericMatrix& Xf;
  const Rcpp::IntegerMatrix& Xc;
  const std::vector<std::vector<double>>& borders;
  const std::vector<Proj>& projs;
  const int* tdepth;
  const Rcpp::IntegerMatrix& splits;
  const double* leaf;
  int ntree, nb;
  double bias;
  // the statistics the trees use: (projection, kind)
  const std::vector<std::pair<int, int>>& feats;
  const std::vector<int>& feat_of_split;
  double* out;
  rr::FpEnv fp;

  PredictWorker(const Rcpp::NumericMatrix& Xf_, const Rcpp::IntegerMatrix& Xc_,
                const std::vector<std::vector<double>>& borders_,
                const std::vector<Proj>& projs_, const int* tdepth_,
                const Rcpp::IntegerMatrix& splits_, const double* leaf_, int ntree_,
                int nb_, double bias_, const std::vector<std::pair<int, int>>& feats_,
                const std::vector<int>& fos_, double* out_)
    : Xf(Xf_), Xc(Xc_), borders(borders_), projs(projs_), tdepth(tdepth_),
      splits(splits_), leaf(leaf_), ntree(ntree_), nb(nb_), bias(bias_),
      feats(feats_), feat_of_split(fos_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    std::vector<int> fb(feats.size());
    for (std::size_t i = begin; i < end; ++i) {
      const int row = (int)i;
      for (std::size_t k = 0; k < feats.size(); ++k) {
        const Proj& p = projs[feats[k].first];
        std::uint64_t key = 0;
        int c1 = 0, ct = 0;
        if (proj_key(p, [&](int c) { return Xc(row, c); },
                     [&](int f) { return bin_of(Xf(row, f), borders[f]); }, key)) {
          auto f = p.ids.find(key);
          if (f != p.ids.end()) { c1 = p.cnt1[f->second]; ct = p.tot[f->second]; }
        }
        fb[k] = feats[k].second == 3
          ? ctr_bin((double)ct / ((double)p.maxtot + 1.0), nb)
          : ctr_bin(((double)c1 + kPrior[feats[k].second]) / ((double)ct + 1.0), nb);
      }
      double f = bias;
      int si = 0;
      std::size_t li = 0;
      for (int t = 0; t < ntree; ++t) {
        const int d = tdepth[t];
        int l = 0;
        for (int k = 0; k < d; ++k, ++si) {
          const int type = splits(si, 0), idx = splits(si, 1), bin = splits(si, 3);
          int bt;
          if (type == 0) {
            const double x = Xf(row, idx);
            bt = !std::isnan(x) && x > borders[idx][bin];
          } else if (type == 1) {
            bt = Xc(row, idx) == bin;
          } else {
            bt = fb[feat_of_split[si]] > bin;
          }
          l |= bt << k;
        }
        f += leaf[li + l];
        li += (std::size_t)1 << d;
      }
      out[i] = f;
    }
  }
};

}  // namespace

// The model's value on the link scale for each row, from the first `ntree`
// trees.
// [[Rcpp::export]]
Rcpp::NumericVector boost_predict_cpp(const Rcpp::List& model, const Rcpp::NumericMatrix& Xf,
                                      const Rcpp::IntegerMatrix& Xc, int ntree, int nthreads) {
  const Rcpp::List bl = model["borders"];
  std::vector<std::vector<double>> borders(bl.size());
  for (R_xlen_t f = 0; f < bl.size(); ++f) borders[f] = Rcpp::as<std::vector<double>>(bl[f]);
  const Rcpp::List pl = model["projections"];
  std::vector<Proj> projs(pl.size());
  for (R_xlen_t k = 0; k < pl.size(); ++k) {
    const Rcpp::List p = pl[k];
    Proj& q = projs[k];
    q.cats = Rcpp::as<std::vector<int>>(p["cats"]);
    const std::vector<int> fsf = Rcpp::as<std::vector<int>>(p["fs_feature"]);
    const std::vector<int> fsb = Rcpp::as<std::vector<int>>(p["fs_border"]);
    for (std::size_t e = 0; e < fsf.size(); ++e) q.fs.emplace_back(fsf[e], fsb[e]);
    q.stride = Rcpp::as<std::vector<double>>(p["stride"]);
    const std::vector<double> keys = Rcpp::as<std::vector<double>>(p["keys"]);
    for (std::size_t e = 0; e < keys.size(); ++e) q.ids.emplace((std::uint64_t)keys[e], (int)e);
    q.cnt1 = Rcpp::as<std::vector<int>>(p["cnt1"]);
    q.tot = Rcpp::as<std::vector<int>>(p["tot"]);
    q.maxtot = Rcpp::as<int>(p["maxtot"]);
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
  const int n = Xf.ncol() > 0 ? Xf.nrow() : Xc.nrow();
  Rcpp::NumericVector out(n);
  PredictWorker worker(Xf, Xc, borders, projs, tdepth.begin(), splits, leaf.begin(), ntree,
                       Rcpp::as<int>(model["ctr_border_count"]), Rcpp::as<double>(model["bias"]),
                       feats, fos, out.begin());
  if (nthreads > 1 && n > 256)
    RcppParallel::parallelFor(0, (std::size_t)n, worker, 256, nthreads);
  else
    worker(0, (std::size_t)n);
  return out;
}
