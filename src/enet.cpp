// src/enet.cpp
//
// Elastic-net penalised regression with a cross-validated lambda: the tasks of
// one cross-validated fit and the calls from R. The path fitters are in
// enet_path.h (one linear predictor) and enet_multi.h (several), the losses
// other than the logistic and squared error in enet_loss.h. The algorithm is
// described here for the logistic model.
//
// Algorithm (Friedman, Hastie & Tibshirani 2010, JSS 33(1), sections 2-3):
//   * predictors centred by their weighted mean and scaled by their weighted
//     standard deviation (divisor sum of weights); observation weights are
//     normalised to sum to one, so the loss is the weighted mean binomial
//     negative log-likelihood and the penalty is
//     lambda * ((1 - alpha) / 2 * ||b||_2^2 + alpha * ||b||_1) on the
//     standardised coefficients;
//   * lambda_max is the smallest lambda with every coefficient zero; the
//     sequence runs log-linearly down to lambda_max * ratio, with warm starts;
//   * for each lambda an outer Newton (IRLS) loop forms the quadratic
//     approximation and an inner coordinate-descent loop solves the penalised
//     weighted least-squares problem, iterating on the active set between
//     full cycles;
//   * the sequential strong rule and KKT checks of Tibshirani et al. (2012,
//     JRSS-B 74(2), section 8, "combined strategy") restrict each solve to the
//     ever-active set.
//
// Gaussian family (fam = 1): the same engine on the squared-error loss
//   (1/2) sum wn (y - b0 - z'b)^2 + lambda (alpha ||b||_1 + (1-alpha)/(2 s_y) ||b||^2)
// with s_y the weighted standard deviation of y (glmnet's scaling: it fits
// y / s_y and reports lambda * s_y; y itself is not standardised). The loss is exactly quadratic, so
// one coordinate-descent solve per lambda replaces the Newton loop. The
// full-data path is fitted first; the K training-fold paths then run on that
// path's lambdas (as cv.glmnet(lambda = fit$lambda)), so the CV curve needs no
// interpolation. The weights never change, so with up to kCovMax predictors
// (and no fewer rows) the predictors' cross products are formed once and the
// whole path is solved on them, without going back to the rows (the
// "covariance updates" of section 2.2 of the paper). Every gaussian branch
// sits behind `fam == kGaussian`.
//
// Those cross products are sums over rows, so the K + 1 gaussian paths share
// them: each fold's are formed once, on data centred near the full-data means,
// and a path adds up the folds it trains on, then centres and scales the sums
// (FoldSums). Where that would lose digits the path goes back to its rows. The
// held-out squared error of a fold at each lambda is a quadratic form in the
// coefficients on that fold's own sums, with the same way back to the rows.
//
// Penalty factors multiply lambda per predictor (an infinite one excludes it,
// zero leaves it unpenalised; lambda_max is then taken at the fit of the
// unpenalised predictors). Limits clip each coordinate update.
//
// Cross-validation: the full-data path and the K training-fold paths are
// independent tasks run over RcppParallel. Each training fold uses its own
// lambda sequence (or the user's); its coefficients are interpolated linearly
// in lambda at the full-data lambdas and scored on the held-out rows. Every
// task writes only its own slot and the CV curve is reduced in fold order, so
// results do not depend on the number of threads. No R API is touched inside
// a parallel region; inputs are read to raw pointers first and every failure
// is returned as a status code for the R side to report.

#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>
#include <RcppParallel.h>
#include "rr_fpenv.h"
#include "enet_multi.h"
#include "enet_path.h"
#include "rr_simd.h"
// [[Rcpp::depends(RcppParallel)]]

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>


namespace {

// Forms the cross products of FoldSums, one fold per task.
struct FoldSumsWorker : public RcppParallel::Worker {
  rr::FpEnv fp;
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; const double* y; const double* w;
  const std::vector<std::vector<int>>& test;  // the rows of each fold
  FoldSums& f;
  std::vector<int>& failed;
  FoldSumsWorker(const double* x_, const double* y_, const double* w_,
                 const std::vector<std::vector<int>>& te, FoldSums& f_, std::vector<int>& fl)
    : x(x_), y(y_), w(w_), test(te), f(f_), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        form(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  void form(std::size_t k) {
    const std::vector<int>& te = test[k];
    const int nt = static_cast<int>(te.size()), q = f.q, tile = 512;
    // Copied tile by tile. The columns of a tile lie a cache line more than
    // `tile` apart, so that they do not all start in the same cache set.
    const std::size_t ld = tile + 8;
    std::unique_ptr<double, FreeBuffer> buf(new_buffer(ld * q));
    dvec wt(tile), t(3 * tile);
    dvec& cross = f.cross[k];
    cross.assign(static_cast<std::size_t>(q) * q, 0.0);
    std::fill(buf.get() + ld * (q - 1), buf.get() + ld * q, 1.0);
    for (int off = 0; off < nt; off += tile) {
      const int m = std::min(tile, nt - off);
      const int* rows = te.data() + off;
      for (int j = 0; j < q - 1; ++j) {
        const double* src = j < q - 2 ? x + static_cast<std::size_t>(j) * f.n : y;
        double* dst = buf.get() + ld * j;
        if (off == 0) f.first[k][j] = src[rows[0]];
        if (f.same[k][j]) {
          const double first = f.first[k][j];
          for (int i = 0; i < m; ++i)
            if (src[rows[i]] != first) { f.same[k][j] = 0; break; }
        }
        const double c = f.centre[j];
        for (int i = 0; i < m; ++i) dst[i] = src[rows[i]] - c;
      }
      for (int i = 0; i < m; ++i) wt[i] = w[rows[i]];
      kn.gram(buf.get(), ld, q, wt.data(), nullptr, m, t.data(), cross.data(), nullptr);
    }
  }
};

struct PathWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const std::vector<PathSpec>& specs;
  std::vector<PathOut>& outs;
  PathWorker(const std::vector<PathSpec>& s, std::vector<PathOut>& o) : specs(s), outs(o) {}
  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t t = begin; t < end; ++t) {
      try {
        PathFitter f(specs[t]);
        f.run(outs[t]);
      } catch (Rcpp::LongjumpException&) {
        throw;  // an interrupt in an R-level family (main thread)
      } catch (...) {
        outs[t].status = kFailed;
      }
    }
  }
};

// hal(): the full-data path and the fold paths as one list of tasks. Each
// thread takes the next task until none is left. So a fold path, which waits for
// the lambdas of the full-data path, only starts once a thread has that one.
struct HalPathWorker : public RcppParallel::Worker {
  PathWorker& one;
  std::vector<PathOut>& outs;
  HalGrid& grid;
  std::atomic<std::size_t> next{0};
  HalPathWorker(PathWorker& w, std::vector<PathOut>& o, HalGrid& g) : one(w), outs(o), grid(g) {}
  void operator()(std::size_t, std::size_t) {
    for (std::size_t t; (t = next.fetch_add(1)) < outs.size();) {
      one(t, t + 1);
      if (t == 0) grid.finish(outs[0].status == kFailed ? 0 : outs[0].L);
    }
  }
};

// The columns with a nonzero coefficient anywhere on a path, in order.
inline std::vector<int> used_columns(const Coefs& b, int p) {
  std::vector<char> in(p, 0);
  for (int j : b.idx) in[j] = 1;
  std::vector<int> out;
  for (int j = 0; j < p; ++j) if (in[j]) out.push_back(j);
  return out;
}

// Held-out deviance of one fold at the full-data lambdas: the fold's path is
// interpolated linearly in lambda (constant beyond its ends), as glmnet's
// predict does for a lambda between two fitted values.
struct FoldScore : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; int ldx, p;
  const double* y; const double* w;
  const std::vector<std::vector<int>>& test;
  const std::vector<PathOut>& outs;  // outs[k + 1] is fold k
  const dvec& lam;            // full-data lambdas
  std::vector<dvec>& dev;     // per fold: sum of w * deviance, per lambda
  dvec& wfold;                // per fold: sum of weights
  std::vector<int>& failed;   // per fold: 1 if scoring threw
  FoldScore(const double* x_, int ldx_, int p_, const double* y_, const double* w_,
            const std::vector<std::vector<int>>& te, const std::vector<PathOut>& o,
            const dvec& l, std::vector<dvec>& d, dvec& wf, std::vector<int>& fl)
    : x(x_), ldx(ldx_), p(p_), y(y_), w(w_), test(te), outs(o), lam(l), dev(d),
      wfold(wf), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        score(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  void score(std::size_t k) {
    const std::vector<int>& te = test[k];
    const PathOut& f = outs[k + 1];
    const int nt = static_cast<int>(te.size());
    const int L = static_cast<int>(lam.size());
    dvec& out = dev[k];
    out.assign(L, 0.0);
    double ws = 0.0;
    for (int i = 0; i < nt; ++i) ws += w[te[i]];
    wfold[k] = ws;
    // Held-out rows of the columns the fold's path ever uses, contiguous.
    const std::vector<int> used = used_columns(f.beta, p);
    const int nu = static_cast<int>(used.size());
    dvec xt(static_cast<std::size_t>(nt) * nu);
    for (int u = 0; u < nu; ++u) {
      const double* xc = x + static_cast<std::size_t>(used[u]) * ldx;
      double* dst = xt.data() + static_cast<std::size_t>(u) * nt;
      for (int i = 0; i < nt; ++i) dst[i] = xc[te[i]];
    }
    dvec b(p), eta(nt), pr(nt), yt(nt), wt(nt);
    for (int i = 0; i < nt; ++i) {
      yt[i] = y[te[i]];
      wt[i] = w[te[i]];
    }
    std::vector<const double*> xu;
    std::vector<double> bu;
    int j = 0;  // fold path index: lam_f[j] >= s > lam_f[j + 1]
    for (int l = 0; l < L; ++l) {
      double a0;
      if (f.L == 0) {
        a0 = f.a0null;
        std::fill(b.begin(), b.end(), 0.0);
      } else {
        int lo;
        double fr;
        f.locate(lam[l], j, lo, fr);
        std::fill(b.begin(), b.end(), 0.0);
        if (fr == 0.0) {
          a0 = f.a0[lo];
          f.beta.add_to(lo, 1.0, b.data());
        } else {
          a0 = (1.0 - fr) * f.a0[lo] + fr * f.a0[lo + 1];
          f.beta.add_to(lo, 1.0 - fr, b.data());
          f.beta.add_to(lo + 1, fr, b.data());
        }
      }
      xu.clear();
      bu.clear();
      for (int u = 0; u < nu; ++u) {
        if (b[used[u]] == 0.0) continue;
        xu.push_back(xt.data() + static_cast<std::size_t>(u) * nt);
        bu.push_back(b[used[u]]);
      }
      kn.lincomb_ptr(xu.data(), bu.data(), static_cast<int>(xu.size()), a0, nt,
                     eta.data());
      kn.sigmoid(eta.data(), nt, pr.data());
      out[l] = -2.0 * kn.loglik(yt.data(), pr.data(), wt.data(), nt, kCvPmin);
    }
  }
};

// Gaussian held-out loss of one fold at the full-data lambdas: the fold path was
// fitted on exactly those lambdas, so its k-th solution scores the k-th value
// (the last solution is carried over if the pass budget cut the path short).
struct FoldScoreGauss : public RcppParallel::Worker {
  rr::FpEnv fp;
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const double* x; int ldx, p;
  const double* y; const double* w;
  const std::vector<std::vector<int>>& test;
  const std::vector<PathOut>& outs;  // outs[k + 1] is fold k
  const FoldSums* sums;       // the folds' cross products (nullptr: score by rows)
  int L;
  std::vector<dvec>& dev;     // per fold: sum of w * squared error, per lambda
  dvec& wfold;
  std::vector<int>& failed;
  FoldScoreGauss(const double* x_, int ldx_, int p_, const double* y_, const double* w_,
                 const std::vector<std::vector<int>>& te, const std::vector<PathOut>& o,
                 const FoldSums* f, int L_, std::vector<dvec>& d, dvec& wf, std::vector<int>& fl)
    : x(x_), ldx(ldx_), p(p_), y(y_), w(w_), test(te), outs(o), sums(f), L(L_),
      dev(d), wfold(wf), failed(fl) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        score(k);
      } catch (...) {
        failed[k] = 1;
      }
    }
  }

  // The held-out squared error of fold k for the coefficients b (nullptr: all
  // zero) and a0, from the fold's cross products C. On the common centre the
  // residual is a combination of the columns of C, with coefficients v = (-b,
  // 1, -d), so the error is v'Cv. Returns a negative value when the rows have
  // to be used: the terms of the sum are so much larger than the sum that it
  // would lose digits, or a sum is not finite.
  double from_sums(std::size_t k, const double* b, double a0, dvec& v, dvec& cv) const {
    const std::size_t q = sums->q;
    const double* C = sums->cross[k].data();
    const dvec& centre = sums->centre;
    double d = a0 - centre[p];
    v.assign(q, 0.0);
    if (b != nullptr) {
      for (int c = 0; c < p; ++c) {
        if (b[c] == 0.0) continue;
        v[c] = -b[c];
        d += centre[c] * b[c];
      }
    }
    v[p] = 1.0;
    v[p + 1] = -d;
    // cv[j] is the sum over i < j of v[i] C[i, j]; only i <= j is stored.
    cv.assign(q, 0.0);
    double sse = 0.0, size = 0.0;
    for (std::size_t j = 0; j < q; ++j) {
      const double vj = v[j];
      if (vj == 0.0) continue;
      const double* cj = C + j * q;
      sse += vj * (2.0 * cv[j] + vj * cj[j]);
      size += std::fabs(vj) * std::sqrt(cj[j]);  // bounds every term, by Cauchy-Schwarz
      for (std::size_t i = j + 1; i < q; ++i) cv[i] += vj * cj[i];
    }
    if (!std::isfinite(size * size) || !(sse > 0.0)) return -1.0;
    return size * size <= kCancelSse * sse ? sse : -1.0;
  }

  void score(std::size_t k) {
    const std::vector<int>& te = test[k];
    const PathOut& f = outs[k + 1];
    const int nt = static_cast<int>(te.size());
    dvec& out = dev[k];
    out.assign(L, 0.0);
    double ws = 0.0;
    for (int i = 0; i < nt; ++i) ws += w[te[i]];
    wfold[k] = ws;
    std::vector<int> todo;  // the lambdas to score by rows
    dvec b(p, 0.0);
    if (sums != nullptr) {
      dvec v, cv;
      for (int l = 0; l < L; ++l) {
        const int lo = std::min(l, f.L - 1);
        if (f.L == 0) {
          out[l] = from_sums(k, nullptr, f.a0null, v, cv);
        } else {
          f.beta.add_to(lo, 1.0, b.data());
          out[l] = from_sums(k, b.data(), f.a0[lo], v, cv);
          f.beta.clear_from(lo, b.data());
        }
        if (!(out[l] >= 0.0)) todo.push_back(l);
      }
      if (todo.empty()) return;
    } else {
      for (int l = 0; l < L; ++l) todo.push_back(l);
    }
    const std::vector<int> used = used_columns(f.beta, p);
    const int nu = static_cast<int>(used.size());
    dvec xt(static_cast<std::size_t>(nt) * nu);
    for (int u = 0; u < nu; ++u) {
      const double* xc = x + static_cast<std::size_t>(used[u]) * ldx;
      double* dst = xt.data() + static_cast<std::size_t>(u) * nt;
      for (int i = 0; i < nt; ++i) dst[i] = xc[te[i]];
    }
    dvec eta(nt), yt(nt), wt(nt);
    for (int i = 0; i < nt; ++i) {
      yt[i] = y[te[i]];
      wt[i] = w[te[i]];
    }
    std::vector<const double*> xu;
    std::vector<double> bu;
    for (int l : todo) {
      double a0;
      std::fill(b.begin(), b.end(), 0.0);
      if (f.L == 0) {
        a0 = f.a0null;
      } else {
        const int lo = std::min(l, f.L - 1);
        a0 = f.a0[lo];
        f.beta.add_to(lo, 1.0, b.data());
      }
      xu.clear();
      bu.clear();
      for (int u = 0; u < nu; ++u) {
        if (b[used[u]] == 0.0) continue;
        xu.push_back(xt.data() + static_cast<std::size_t>(u) * nt);
        bu.push_back(b[used[u]]);
      }
      kn.lincomb_ptr(xu.data(), bu.data(), static_cast<int>(xu.size()), a0, nt, eta.data());
      double d = 0.0;
      for (int i = 0; i < nt; ++i) {
        const double r = yt[i] - eta[i];
        d += wt[i] * r * r;
      }
      out[l] = d;
    }
  }
};

// Counter-based generator (SplitMix64) for the fold assignment.
inline std::uint64_t splitmix64(std::uint64_t& state) {
  std::uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// Uniform integer in [0, bound) by rejection, free of modulo bias.
inline std::uint64_t below(std::uint64_t& state, std::uint64_t bound) {
  const std::uint64_t lim = (~std::uint64_t(0)) - ((~std::uint64_t(0)) % bound);
  for (;;) {
    const std::uint64_t r = splitmix64(state);
    if (r < lim) return r % bound;
  }
}

// ---- Any measure -----------------------------------------------------------------

struct MultiWorker : public RcppParallel::Worker {
  rr::FpEnv fp;
  const std::vector<MultiSpec>& specs;
  std::vector<MultiOut>& outs;
  MultiWorker(const std::vector<MultiSpec>& s, std::vector<MultiOut>& o) : specs(s), outs(o) {}
  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t t = begin; t < end; ++t) {
      try {
        MultiFitter f(specs[t]);
        f.run(outs[t]);
      } catch (...) {
        outs[t].k.resize(specs[t].K);
        outs[t].k[0].status = kFailed;
      }
    }
  }
};

enum Measure { kDeviance = 0, kMse = 1, kMae = 2, kClass = 3, kAuc = 4, kConcordance = 5 };
const int kMultinomial = 5;   // more family codes
const int kMgaussian = 6;

// Weighted area under the ROC curve; an observation counts y w as a case and
// (1 - y) w as a control. NaN when either is missing.
double auc(const double* eta, const double* y, const double* w, int n) {
  std::vector<int> o(n);
  for (int i = 0; i < n; ++i) o[i] = i;
  std::sort(o.begin(), o.end(), [&](int a, int b) { return eta[a] != eta[b] ? eta[a] < eta[b] : a < b; });
  double below = 0.0, cases = 0.0, area = 0.0;
  for (int i = 0; i < n;) {
    double c1 = 0.0, c0 = 0.0;
    const double e = eta[o[i]];
    for (; i < n && eta[o[i]] == e; ++i) {
      c1 += w[o[i]] * y[o[i]];
      c0 += w[o[i]] * (1.0 - y[o[i]]);
    }
    area += c1 * (below + 0.5 * c0);
    below += c0;
    cases += c1;
  }
  return cases > 0.0 && below > 0.0 ? area / (cases * below) : NAN;
}

// Harrell's concordance for a higher eta meaning an earlier event: over the
// pairs (i, j) of a stratum where i has an event at a time j is at risk past,
// weighted by w_i w_j, the share with eta_i > eta_j (ties in eta count half).
// A binary indexed tree over the ranks of eta holds the subjects at risk.
double concordance(const double* eta, const CoxData& c, const std::vector<int>& rows, const double* w) {
  const int n = static_cast<int>(rows.size());
  std::vector<double> val(eta, eta + n);
  std::sort(val.begin(), val.end());
  val.erase(std::unique(val.begin(), val.end()), val.end());
  const int m = static_cast<int>(val.size());
  std::vector<int> rank(n), bystop(n), bystart(n);
  for (int i = 0; i < n; ++i) {
    rank[i] = static_cast<int>(std::lower_bound(val.begin(), val.end(), eta[i]) - val.begin()) + 1;
    bystop[i] = bystart[i] = i;
  }
  auto stratum = [&](int i) { return c.stratum != nullptr ? c.stratum[rows[i]] : 0; };
  auto stop = [&](int i) { return c.stop[rows[i]]; };
  auto start = [&](int i) { return c.start != nullptr ? c.start[rows[i]] : -HUGE_VAL; };
  std::sort(bystop.begin(), bystop.end(), [&](int a, int b) {
    if (stratum(a) != stratum(b)) return stratum(a) < stratum(b);
    if (stop(a) != stop(b)) return stop(a) > stop(b);
    return a < b;
  });
  if (c.start != nullptr)
    std::sort(bystart.begin(), bystart.end(), [&](int a, int b) {
      if (stratum(a) != stratum(b)) return stratum(a) < stratum(b);
      if (start(a) != start(b)) return start(a) > start(b);
      return a < b;
    });
  std::vector<double> tree(m + 1, 0.0), at(m + 1, 0.0);
  auto add = [&](int r, double v) {
    at[r] += v;
    for (int k = r; k <= m; k += k & -k) tree[k] += v;
  };
  auto upto = [&](int r) {
    double s = 0.0;
    for (int k = r; k > 0; k -= k & -k) s += tree[k];
    return s;
  };
  double good = 0.0, pairs = 0.0;
  for (int i = 0; i < n;) {
    const int s = stratum(bystop[i]), first = i;
    std::fill(tree.begin(), tree.end(), 0.0);
    std::fill(at.begin(), at.end(), 0.0);
    double total = 0.0;
    int out = first;
    while (i < n && stratum(bystop[i]) == s) {
      const double t = stop(bystop[i]);
      int e = i;
      for (; e < n && stratum(bystop[e]) == s && stop(bystop[e]) == t; ++e) {
        // censored at t: still at risk just after an event at t
        const int r = bystop[e];
        if (c.event[rows[r]] == 0) { add(rank[r], w[r]); total += w[r]; }
      }
      if (c.start != nullptr)
        for (; out < n && stratum(bystart[out]) == s && start(bystart[out]) >= t; ++out) {
          add(rank[bystart[out]], -w[bystart[out]]);
          total -= w[bystart[out]];
        }
      for (int h = i; h < e; ++h) {
        const int r = bystop[h];
        if (c.event[rows[r]] == 0) continue;
        good += w[r] * (upto(rank[r] - 1) + 0.5 * at[rank[r]]);
        pairs += w[r] * total;
      }
      for (int h = i; h < e; ++h) {
        const int r = bystop[h];
        if (c.event[rows[r]] != 0) { add(rank[r], w[r]); total += w[r]; }
      }
      i = e;
    }
  }
  return pairs > 0.0 ? good / pairs : NAN;
}

// The response and what to measure on it.
struct ScoreSpec {
  Design x;
  int fam = 0, R = 1;          // R linear predictors
  const double* y = nullptr;   // n x R (n for one linear predictor)
  const double* w = nullptr;
  const double* off = nullptr; // n x R, or null
  const CoxData* cox = nullptr;
  const GlmFamily* glm = nullptr;
  int measure = kDeviance;
  bool grouped = true;         // cox: deviance by subtraction
  bool relaxed = false;
  bool by_fraction = false;    // match folds by position on the path, not lambda
  std::vector<double> gamma{1.0};
};

// Loss per observation for the linear predictors eta (n x R), into `loss`.
// Definitions as in glmnet: for two classes the squared and absolute errors
// count both classes.
void observation_loss(const ScoreSpec& s, const double* eta, const double* y, int n, double* loss) {
  const int R = s.R;
  auto entropy = [](double v) { return v > 0.0 ? v * std::log(v) : 0.0; };
  if (s.fam == kBinomial) {
    for (int i = 0; i < n; ++i) {
      const double p = 1.0 / (1.0 + std::exp(-eta[i])), d = std::fabs(y[i] - p);
      if (s.measure == kMse) loss[i] = 2.0 * d * d;
      else if (s.measure == kMae) loss[i] = 2.0 * d;
      else if (s.measure == kClass) loss[i] = p > 0.5 ? 1.0 - y[i] : y[i];
      else {
        const double c = std::min(std::max(p, kCvPmin), 1.0 - kCvPmin);
        loss[i] = 2.0 * (entropy(y[i]) + entropy(1.0 - y[i]) -
                         (y[i] * std::log(c) + (1.0 - y[i]) * std::log(1.0 - c)));
      }
    }
    return;
  }
  if (s.fam == kMultinomial) {
    std::vector<double> p(R);
    for (int i = 0; i < n; ++i) {
      double top = -HUGE_VAL, sum = 0.0, l = 0.0;
      int best = 0;
      for (int k = 0; k < R; ++k) {
        const double e = eta[static_cast<std::size_t>(k) * n + i];
        if (e > top) { top = e; best = k; }
      }
      for (int k = 0; k < R; ++k) sum += p[k] = std::exp(eta[static_cast<std::size_t>(k) * n + i] - top);
      for (int k = 0; k < R; ++k) {
        const double q = p[k] / sum, yk = y[static_cast<std::size_t>(k) * n + i];
        if (s.measure == kMse) l += (yk - q) * (yk - q);
        else if (s.measure == kMae) l += std::fabs(yk - q);
        else if (s.measure == kDeviance)
          l += 2.0 * (entropy(yk) - yk * std::log(std::min(std::max(q, kCvPmin), 1.0 - kCvPmin)));
      }
      loss[i] = s.measure == kClass ? 1.0 - y[static_cast<std::size_t>(best) * n + i] : l;
    }
    return;
  }
  if (s.fam == kGlm) {
    dvec one(n, 1.0), fit(n);
    if (!std::isfinite(s.glm->step(eta, y, one.data(), n, nullptr, nullptr, loss, fit.data()))) {
      std::fill(loss, loss + n, HUGE_VAL);
      return;
    }
    if (s.measure == kDeviance) return;
    for (int i = 0; i < n; ++i) {
      const double d = std::fabs(y[i] - fit[i]);
      loss[i] = s.measure == kMse ? d * d : d;
    }
    return;
  }
  for (int i = 0; i < n; ++i) {
    double l = 0.0;
    for (int k = 0; k < R; ++k) {
      const double e = eta[static_cast<std::size_t>(k) * n + i], v = y[static_cast<std::size_t>(k) * n + i];
      const double mu = s.fam == kPoisson ? std::exp(e) : e;
      if (s.measure == kMae) l += std::fabs(v - mu);
      else if (s.measure == kDeviance && s.fam == kPoisson) l += 2.0 * (entropy(v) - v - (v * e - mu));
      else l += (v - mu) * (v - mu);
    }
    loss[i] = l;
  }
}

// One held-out fold at every (gamma, lambda): its measure, weight, and sums
// over the observations.
struct FoldStat {
  double weight = 0.0;
  std::vector<double> stat, sum, sum2;  // L x gammas
  bool failed = false;
};

struct Scorer : public RcppParallel::Worker {
  rr::FpEnv fp;
  const rr_simd::Kernels& kn = rr_simd::kernels();
  const ScoreSpec& s;
  const std::vector<std::vector<int>>& test;
  const std::vector<std::vector<const PathOut*>>& paths;  // paths[k]: R linear predictors of fold k
  const dvec& lam;
  std::vector<FoldStat>& out;
  double* keep;  // n x R x L x gammas, or null
  Scorer(const ScoreSpec& sp, const std::vector<std::vector<int>>& te,
         const std::vector<std::vector<const PathOut*>>& pa, const dvec& l,
         std::vector<FoldStat>& o, double* kp)
    : s(sp), test(te), paths(pa), lam(l), out(o), keep(kp) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t k = begin; k < end; ++k) {
      try {
        score(k);
      } catch (Rcpp::LongjumpException&) {
        throw;
      } catch (...) {
        out[k].failed = true;
      }
    }
  }

  void score(std::size_t k) {
    const int n = s.x.n, p = s.x.p, L = static_cast<int>(lam.size()), G = static_cast<int>(s.gamma.size());
    const std::vector<int>& te = test[k];
    const PathOut& f0 = *paths[k][0];
    const int nt = static_cast<int>(te.size());
    // The Cox deviance of a fold by subtraction needs every row, the held-out
    // ones last.
    const bool all = s.fam == kCox && s.measure == kDeviance && s.grouped;
    std::vector<int> rows;
    if (all) {
      std::vector<char> held(n, 0);
      for (int i : te) held[i] = 1;
      for (int i = 0; i < n; ++i) if (!held[i]) rows.push_back(i);
    }
    const int before = static_cast<int>(rows.size());
    rows.insert(rows.end(), te.begin(), te.end());
    const int m = static_cast<int>(rows.size());

    FoldStat& r = out[k];
    r.stat.assign(static_cast<std::size_t>(L) * G, NAN);
    r.sum.assign(static_cast<std::size_t>(L) * G, 0.0);
    r.sum2.assign(static_cast<std::size_t>(L) * G, 0.0);
    dvec wt(nt), y;
    for (int i = 0; i < nt; ++i) {
      wt[i] = s.w[te[i]];
      r.weight += wt[i];
    }
    if (s.fam != kCox) {
      y.resize(static_cast<std::size_t>(nt) * s.R);
      for (int c = 0; c < s.R; ++c)
        for (int i = 0; i < nt; ++i)
          y[static_cast<std::size_t>(c) * nt + i] = s.y[static_cast<std::size_t>(c) * n + te[i]];
    }
    // cox: the partial likelihood of these rows, and of the training rows
    CoxRisk risk, risk_train;
    double wrisk = 0.0, wtrain = 0.0;
    if (s.fam == kCox && s.measure == kDeviance) {
      auto prepare = [&](CoxRisk& c, const std::vector<int>& rw, double& total) {
        dvec wn(rw.size());
        for (std::size_t i = 0; i < rw.size(); ++i) total += wn[i] = s.w[rw[i]];
        for (double& v : wn) v /= total;
        c.setup(*s.cox, rw, wn);
      };
      prepare(risk, rows, wrisk);
      if (all) prepare(risk_train, std::vector<int>(rows.begin(), rows.begin() + before), wtrain);
    }

    // Held-out rows of the columns the paths ever use.
    std::vector<int> place(p, -1), used;
    auto mark = [&](const Coefs& c) {
      for (int j : c.idx) if (place[j] < 0) { place[j] = 0; used.push_back(j); }
    };
    for (const PathOut* f : paths[k]) { mark(f->beta); mark(f->betar); }
    std::sort(used.begin(), used.end());
    for (std::size_t u = 0; u < used.size(); ++u) place[used[u]] = static_cast<int>(u);
    dvec xt;
    SparseCols xs;
    if (s.x.sparse()) {
      std::vector<int> pos(n, -1);
      for (int i = 0; i < m; ++i) pos[rows[i]] = i;
      for (int j : used) {
        for (int t = s.x.ptr[j]; t < s.x.ptr[j + 1]; ++t)
          if (pos[s.x.row[t]] >= 0) { xs.row.push_back(pos[s.x.row[t]]); xs.val.push_back(s.x.val[t]); }
        xs.ptr.push_back(xs.row.size());
      }
    } else {
      xt.resize(static_cast<std::size_t>(m) * used.size());
      for (std::size_t u = 0; u < used.size(); ++u) {
        const double* xc = s.x.dense + static_cast<std::size_t>(used[u]) * n;
        for (int i = 0; i < m; ++i) xt[u * m + i] = xc[rows[i]];
      }
    }

    dvec b(p, 0.0), eta(static_cast<std::size_t>(m) * s.R), er, mix, loss(nt);
    if (s.relaxed) er.resize(eta.size());
    std::vector<const double*> xu;
    std::vector<double> bu;
    auto linear = [&](const PathOut& f, bool relaxed, int lo, double fr, double* e) {
      double a0 = f.a0null;
      const Coefs& c = relaxed ? f.betar : f.beta;
      const dvec& a = relaxed ? f.a0r : f.a0;
      if (f0.L > 0) {
        a0 = fr == 0.0 ? a[lo] : (1.0 - fr) * a[lo] + fr * a[lo + 1];
        c.add_to(lo, fr == 0.0 ? 1.0 : 1.0 - fr, b.data());
        if (fr != 0.0) c.add_to(lo + 1, fr, b.data());
      }
      if (s.x.sparse()) {
        std::fill(e, e + m, a0);
        for (std::size_t u = 0; u < used.size(); ++u)
          if (b[used[u]] != 0.0) xs.axpy(static_cast<int>(u), b[used[u]], e);
      } else {
        xu.clear();
        bu.clear();
        for (std::size_t u = 0; u < used.size(); ++u) {
          if (b[used[u]] == 0.0) continue;
          xu.push_back(xt.data() + u * m);
          bu.push_back(b[used[u]]);
        }
        kn.lincomb_ptr(xu.data(), bu.data(), static_cast<int>(xu.size()), a0, m, e);
      }
      for (int j : used) b[j] = 0.0;
    };

    int j = 0;
    for (int l = 0; l < L; ++l) {
      int lo = 0;
      double fr = 0.0;
      if (f0.L > 0) {
        if (s.by_fraction) lo = std::min(l, f0.L - 1);
        else f0.locate(lam[l], j, lo, fr);
      }
      for (int c = 0; c < s.R; ++c) {
        const std::size_t at = static_cast<std::size_t>(c) * m;
        linear(*paths[k][c], false, lo, fr, eta.data() + at);
        if (s.relaxed) linear(*paths[k][c], true, lo, fr, er.data() + at);
      }
      for (int g = 0; g < G; ++g) {
        const double gm = s.gamma[g];
        if (gm == 1.0) mix = eta;
        else {
          mix.resize(eta.size());
          for (std::size_t i = 0; i < eta.size(); ++i) mix[i] = gm * eta[i] + (1.0 - gm) * er[i];
        }
        if (s.off != nullptr)
          for (int c = 0; c < s.R; ++c)
            for (int i = 0; i < m; ++i)
              mix[static_cast<std::size_t>(c) * m + i] += s.off[static_cast<std::size_t>(c) * n + rows[i]];
        const std::size_t cell = static_cast<std::size_t>(g) * L + l;
        if (keep != nullptr)
          for (int c = 0; c < s.R; ++c)
            for (int i = 0; i < nt; ++i)
              keep[(cell * s.R + c) * n + te[i]] = mix[static_cast<std::size_t>(c) * m + before + i];
        if (s.measure == kAuc) {
          r.stat[cell] = auc(mix.data(), y.data(), wt.data(), nt);
        } else if (s.measure == kConcordance) {
          r.stat[cell] = concordance(mix.data(), *s.cox, te, wt.data());
        } else if (s.fam == kCox) {
          double d = risk.any_event() ? wrisk * risk.step(mix.data(), nullptr, nullptr) : 0.0;
          if (all && risk_train.any_event()) d -= wtrain * risk_train.step(mix.data(), nullptr, nullptr);
          r.stat[cell] = r.weight > 0.0 ? d / r.weight : NAN;
        } else {
          observation_loss(s, mix.data(), y.data(), nt, loss.data());
          double a = 0.0, a2 = 0.0;
          for (int i = 0; i < nt; ++i) {
            a += wt[i] * loss[i];
            a2 += wt[i] * loss[i] * loss[i];
          }
          r.sum[cell] = a;
          r.sum2[cell] = a2;
          r.stat[cell] = a / r.weight;
        }
      }
    }
  }
};

}  // namespace

// Random balanced fold ids: a uniform permutation of rep(1:nfolds, length = n).
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector enet_folds_cpp(int n, int nfolds, double seed) {
  Rcpp::IntegerVector out(n);
  std::vector<int> f(n);
  for (int i = 0; i < n; ++i) f[i] = i % nfolds + 1;
  std::uint64_t state = static_cast<std::uint64_t>(static_cast<std::int64_t>(seed));
  for (int i = n - 1; i > 0; --i) {
    const int j = static_cast<int>(below(state, static_cast<std::uint64_t>(i) + 1));
    std::swap(f[i], f[j]);
  }
  for (int i = 0; i < n; ++i) out[i] = f[i];
  return out;
}

namespace {

// Settings that arrive from R as a list.
struct Inputs {
  Rcpp::List ctl;
  explicit Inputs(Rcpp::List c) : ctl(c) {}
  bool has(const char* nm) const { return ctl.containsElementNamed(nm) && !Rf_isNull(ctl[nm]); }
  double num(const char* nm) const { return Rcpp::as<double>(ctl[nm]); }
  int whole(const char* nm) const { return Rcpp::as<int>(ctl[nm]); }
  bool flag(const char* nm) const { return Rcpp::as<bool>(ctl[nm]); }
  const double* vec(const char* nm) const { return has(nm) ? REAL(ctl[nm]) : nullptr; }
};

// Coefficients as a dense matrix or the pieces of a dgCMatrix.
SEXP coef_matrix(const Coefs& c, int p, int L, bool sparse) {
  if (!sparse) {
    Rcpp::NumericMatrix beta(p, L);
    for (int l = 0; l < L; ++l) c.add_to(l, 1.0, beta.begin() + static_cast<std::size_t>(l) * p);
    return beta;
  }
  Rcpp::IntegerVector ptr(L + 1);
  for (int l = 0; l <= L; ++l) ptr[l] = static_cast<int>(c.start[l]);
  return Rcpp::List::create(Rcpp::Named("i") = Rcpp::IntegerVector(c.idx.begin(), c.idx.end()),
                            Rcpp::Named("p") = ptr,
                            Rcpp::Named("x") = Rcpp::NumericVector(c.val.begin(), c.val.end()));
}

}  // namespace

// Full-data path plus K training-fold paths, and the CV curve. `x` is a
// matrix or a dgCMatrix, `y` a vector, an n x R matrix, or for the Cox model
// the stopping times; the settings are documented where .enet_engine() (R)
// builds them.
// [[Rcpp::export(rng = false)]]
Rcpp::List enet_fit_cpp(SEXP x, Rcpp::NumericVector y, Rcpp::NumericVector w,
                        Rcpp::IntegerVector foldid, Rcpp::List ctl) {
  const Inputs in(ctl);
  const int fam = in.whole("family"), K = in.whole("nfolds"), R = in.whole("nresp");
  const bool gauss = fam == kGaussian;
  const bool multi = fam == kMultinomial || fam == kMgaussian;
  int nthreads = in.whole("nthreads");
  Design X;
  Rcpp::IntegerVector xp_i, xp_p, dims;
  Rcpp::NumericVector xp_x;
  if (Rf_isS4(x)) {
    Rcpp::S4 m(x);
    xp_i = m.slot("i");
    xp_p = m.slot("p");
    xp_x = m.slot("x");
    dims = m.slot("Dim");
    X.n = dims[0];
    X.p = dims[1];
    X.ptr = xp_p.begin();
    X.row = xp_i.begin();
    X.val = xp_x.begin();
  } else {
    X.n = Rf_nrows(x);
    X.p = Rf_ncols(x);
    X.dense = REAL(x);
  }
  const int n = X.n, p = X.p;
  const double* xp = X.dense;
  const double* yp = y.begin();
  const double* wp = w.begin();
  const Rcpp::NumericVector lambda = ctl["lambda"];
  const bool intercept = in.flag("intercept");
  const double* off = in.vec("offset");

  CoxData cox;
  if (fam == kCox) {
    cox.stop = yp;
    cox.start = in.vec("start");
    cox.event = INTEGER(ctl["event"]);
    if (in.has("strata")) cox.stratum = INTEGER(ctl["strata"]);
    cox.efron = in.flag("efron");
  }
  GlmFamily glm;
  if (fam == kGlm) {
    glm.link = in.whole("link");
    glm.variance = in.whole("variance");
    glm.theta = in.num("theta");
    glm.link_at_mean = in.num("link_at_mean");
    if (in.has("callback")) {
      glm.callback = ctl["callback"];
      nthreads = 1;  // R functions run on the main thread only
    }
  }

  // Gaussian: form each fold's cross products once and share them between the
  // paths, unless they would take more memory than the design itself.
  const int chunks = std::max(K, 1);
  FoldSums sums;
  bool shared = gauss && !X.sparse() && p <= kCovMax && static_cast<double>(chunks) * (p + 2) <= n;
  if (shared) {
    // The centres are the unweighted means: any value near a column's mean
    // serves. A sum that is finite also shows that the column is.
    const rr_simd::Kernels& kn = rr_simd::kernels();
    sums.n = n;
    sums.q = p + 2;
    sums.foldid = foldid.begin();
    sums.centre.assign(p + 1, 0.0);
    for (int j = 0; j <= p; ++j) {
      const double s = kn.sum(j < p ? xp + static_cast<std::size_t>(j) * n : yp, n);
      if (!std::isfinite(s)) shared = false;
      if (intercept) sums.centre[j] = s / n;
    }
  }
  if (!shared) {
    const R_xlen_t len = X.sparse() ? xp_x.size() : static_cast<R_xlen_t>(n) * p;
    const double* v = X.sparse() ? X.val : xp;
    for (R_xlen_t i = 0; i < len; ++i)
      if (!std::isfinite(v[i]))
        Rcpp::stop("enet: x contains NaN or +/-Inf values; aborting fit.");
  }

  // Penalty factors: p values for every fit, or one column per fit (the full
  // data first) when they were derived from the training rows.
  const Rcpp::NumericVector pf = ctl["penalty.factor"];
  const bool own_pf = K > 0 && pf.size() > p;
  const Rcpp::NumericVector lo = ctl["lower"], hi = ctl["upper"];
  std::vector<std::vector<int>> test(chunks);
  std::vector<PathSpec> specs(K + 1);
  const int maxp = in.whole("maxp");
  for (int t = 0; t <= K; ++t) {
    PathSpec& s = specs[t];
    s.x = X; s.p = p; s.y = yp; s.w = wp;
    if (!gauss && !multi) s.off = off;  // taken out of y for the squared error
    s.pf = pf.begin() + (own_pf ? static_cast<std::size_t>(t) * p : 0);
    s.lo = lo.begin();
    s.hi = hi.begin();
    s.limits = in.flag("limits");
    s.ratio = in.num("lambda.min.ratio");
    s.dfmax = in.whole("dfmax");
    s.pmax = in.whole("pmax");
    s.relax = in.flag("relax");
    s.alpha = in.num("alpha"); s.standardize = in.flag("standardize"); s.intercept = intercept;
    s.thresh = in.num("thresh"); s.maxit = in.num("maxit"); s.nlambda = in.whole("nlambda");
    s.fam = fam == kMultinomial ? kBinomial : (fam == kMgaussian ? kGaussian : fam);
    if (fam == kCox) s.cox = &cox;
    if (fam == kGlm) s.glm = &glm;
    if (lambda.size() > 0) { s.ulam = lambda.begin(); s.nulam = lambda.size(); }
    if (shared) { s.sums = &sums; s.out = t - 1; }
  }
  for (int i = 0; i < n; ++i) {
    const int k = foldid[i] - 1;
    test[k].push_back(i);
    if (shared) continue;
    specs[0].rows.push_back(i);
    for (int t = 0; t < K; ++t) if (t != k) specs[t + 1].rows.push_back(i);
  }
  for (int t = 0; t <= K; ++t) {
    const int nt = t == 0 ? n : n - static_cast<int>(test[t - 1].size());
    specs[t].maxp = maxp >= 0 ? std::min(maxp, nt - 3) : nt - 3;
  }

  // hal() hands over the nonzero cells of its dense design as an attribute.
  ScanCols scan;
  if (gauss && !shared && !X.sparse()) {
    const SEXP cells = Rf_getAttrib(x, Rf_install("rr_hal_cells"));
    if (TYPEOF(cells) == VECSXP && Rf_length(cells) == 3) {
      const SEXP ci = VECTOR_ELT(cells, 0), cp = VECTOR_ELT(cells, 1), cx = VECTOR_ELT(cells, 2);
      if (TYPEOF(ci) == INTSXP && TYPEOF(cp) == REALSXP && TYPEOF(cx) == REALSXP &&
          Rf_xlength(cp) == static_cast<R_xlen_t>(p) + 1 && Rf_xlength(ci) == Rf_xlength(cx) &&
          hal_cells_match(xp, n, p, REAL(cp), INTEGER(ci), REAL(cx),
                          static_cast<double>(Rf_xlength(ci)))) {
        scan.setup(n, p, REAL(cp), INTEGER(ci), REAL(cx));
        hal_scan_sets(scan, Rf_getAttrib(x, Rf_install("rr_hal_sets")), xp, n, p);
        for (PathSpec& s : specs) s.scan = &scan;
      }
    }
  }

  std::vector<PathOut> outs(multi ? 0 : K + 1);
  std::vector<MultiOut> mouts(multi ? K + 1 : 0);
  int workers = std::max(1, std::min(nthreads, K + 1));
  auto spread = [](RcppParallel::Worker& wk, auto& call, int from, int to, int threads) {
    if (threads <= 1 || to - from <= 1) call(from, to);
    else RcppParallel::parallelFor(from, to, wk, 1, threads);
  };
  dvec lamfull;  // gaussian: the full-data lambdas the fold paths run on
  if (multi) {
    std::vector<MultiSpec> ms(K + 1);
    for (int t = 0; t <= K; ++t) {
      ms[t].base = specs[t];
      ms[t].K = R;
      ms[t].Y = yp;
      ms[t].Off = fam == kMgaussian ? nullptr : off;
      ms[t].gaussian = fam == kMgaussian;
      ms[t].grouped = in.flag("type.grouped");
      ms[t].scale_y = in.flag("standardize.response");
    }
    MultiWorker mw(ms, mouts);
    spread(mw, mw, 0, K + 1, workers);
  } else if (gauss) {
    PathWorker pw(specs, outs);
    if (shared) {
      sums.cross.resize(chunks);
      sums.first.assign(chunks, std::vector<double>(p + 1, 0.0));
      sums.same.assign(chunks, std::vector<char>(p + 1, 1));
      std::vector<int> sfailed(chunks, 0);
      FoldSumsWorker sw(xp, yp, wp, test, sums, sfailed);
      spread(sw, sw, 0, chunks, std::max(1, std::min(nthreads, chunks)));
      for (int k = 0; k < chunks; ++k)
        if (sfailed[k]) outs[0].status = kFailed;
    }
    // hal() on several threads: all paths side by side.
    const bool beside = scan.n > 0 && K > 0 && workers > 1 && !in.flag("relax") &&
      !in.flag("by.fraction");
    HalGrid grid;
    if (beside) {
      for (PathSpec& s : specs) s.grid = &grid;
      specs[0].leads = true;
      HalPathWorker hw(pw, outs, grid);
      RcppParallel::parallelFor(0, workers, hw, 1, workers);
      const int kept = outs[0].status == kFailed ? 0 : outs[0].L;
      for (int t = 1; t <= K; ++t) {
        if (kept == 0) outs[t] = PathOut();
        else outs[t].cut(kept);
      }
    } else if (outs[0].status == kOk) {
      // Stage 1: the full-data path, on the calling thread.
      pw(0, 1);
    }
    const PathOut& m0 = outs[0];
    if (!beside && m0.L > 0 && K > 0) {
      if (!in.flag("by.fraction")) {
        lamfull = m0.lambda;
        for (int t = 1; t <= K; ++t) {
          specs[t].ulam = lamfull.data();
          specs[t].nulam = static_cast<int>(lamfull.size());
        }
      }
      // Stage 2: the K training-fold paths.
      spread(pw, pw, 1, K + 1, workers);
    }
  } else {
    PathWorker pw(specs, outs);
    spread(pw, pw, 0, K + 1, workers);
  }

  std::vector<std::vector<const PathOut*>> paths(K + 1);
  for (int t = 0; t <= K; ++t) {
    if (!multi) paths[t].push_back(&outs[t]);
    else for (const PathOut& o : mouts[t].k) paths[t].push_back(&o);
  }
  const PathOut& m = *paths[0][0];
  Rcpp::IntegerVector fstatus(K);
  bool fold_bad = false, relax_short = m.relax_short;
  for (int k = 0; k < K; ++k) {
    const PathOut& f = *paths[k + 1][0];
    fstatus[k] = f.status;
    if (f.status == kOneClass || f.status == kFailed || f.status == kBadStart) fold_bad = true;
    if (f.relax_short) relax_short = true;
  }
  Rcpp::List res = Rcpp::List::create(
    Rcpp::Named("status") = m.status, Rcpp::Named("status_at") = m.status_at,
    Rcpp::Named("fold_status") = fstatus, Rcpp::Named("relax_short") = relax_short);
  if (m.L == 0 || fold_bad || m.status == kFailed) return res;

  const int L = m.L;
  const bool sparse = X.sparse(), relaxed = in.flag("relax");
  Rcpp::List betas(R), betars(relaxed ? R : 0);
  Rcpp::NumericMatrix a0(R, L), a0r(relaxed ? R : 0, L);
  for (int c = 0; c < R; ++c) {
    const PathOut& o = *paths[0][c];
    betas[c] = coef_matrix(o.beta, p, L, sparse);
    for (int l = 0; l < L; ++l) a0(c, l) = o.a0[l];
    if (!relaxed) continue;
    betars[c] = coef_matrix(o.betar, p, L, sparse);
    for (int l = 0; l < L; ++l) a0r(c, l) = o.a0r[l];
  }
  res["lambda"] = Rcpp::NumericVector(m.lambda.begin(), m.lambda.end());
  res["a0"] = a0;
  res["beta"] = betas;
  if (relaxed) {
    res["a0.relaxed"] = a0r;
    res["beta.relaxed"] = betars;
    res["dev.ratio.relaxed"] = Rcpp::NumericVector(m.devratior.begin(), m.devratior.end());
  }
  res["dev.ratio"] = Rcpp::NumericVector(m.devratio.begin(), m.devratio.end());
  res["nulldev"] = m.nulldev;
  res["npasses"] = m.npasses;
  res["nthreads_used"] = workers;
  if (K == 0) return res;

  // ---- Cross-validation -----------------------------------------------------------
  const Rcpp::NumericVector gamma = ctl["gamma"];
  const int G = gamma.size(), measure = in.whole("measure");
  const bool keep = in.flag("keep"), grouped = in.flag("grouped");
  bool binary = fam == kBinomial;
  if (binary)
    for (int i = 0; i < n && binary; ++i) binary = yp[i] == 0.0 || yp[i] == 1.0;
  const bool plain = !sparse && !relaxed && !keep && grouped && !in.flag("by.fraction") &&
    ((binary && measure == kDeviance && off == nullptr) || (gauss && (measure == kMse || measure == kDeviance)));
  workers = std::max(1, std::min(nthreads, K));
  std::vector<FoldStat> fs(K);
  Rcpp::NumericVector preval(keep ? static_cast<R_xlen_t>(n) * R * L * G : 0);
  if (plain) {
    std::vector<dvec> dev(K);
    dvec wfold(K, 0.0);
    std::vector<int> failed(K, 0);
    if (gauss) {
      FoldScoreGauss fg(xp, n, p, yp, wp, test, outs, shared ? &sums : nullptr, L, dev,
                        wfold, failed);
      spread(fg, fg, 0, K, workers);
    } else {
      FoldScore fb(xp, n, p, yp, wp, test, outs, m.lambda, dev, wfold, failed);
      spread(fb, fb, 0, K, workers);
    }
    for (int k = 0; k < K; ++k) {
      fs[k].weight = wfold[k];
      fs[k].failed = failed[k] != 0;
      if (fs[k].failed) continue;
      fs[k].sum.assign(dev[k].begin(), dev[k].end());
      fs[k].stat.resize(L);
      for (int l = 0; l < L; ++l) fs[k].stat[l] = dev[k][l] / wfold[k];
    }
  } else {
    ScoreSpec sc;
    sc.x = X; sc.fam = fam; sc.R = R; sc.y = yp; sc.w = wp;
    sc.off = gauss || fam == kMgaussian ? nullptr : off;
    sc.cox = &cox; sc.glm = &glm;
    sc.measure = measure;
    sc.grouped = grouped;
    sc.relaxed = relaxed;
    sc.by_fraction = in.flag("by.fraction");
    sc.gamma.assign(gamma.begin(), gamma.end());
    const std::vector<std::vector<const PathOut*>> fold_paths(paths.begin() + 1, paths.end());
    Scorer sw(sc, test, fold_paths, m.lambda, fs, keep ? preval.begin() : nullptr);
    spread(sw, sw, 0, K, workers);
  }
  for (int k = 0; k < K; ++k)
    if (fs[k].failed) {
      fstatus[k] = kFailed;
      res["fold_status"] = fstatus;
      return res;
    }

  // Reduce in fold order: cvm is the weighted mean over the folds, cvsd its
  // standard error over the folds (or, not grouped, over the observations). A
  // fold without a value (an AUC with one class) is left out.
  Rcpp::NumericMatrix cvm(L, G), cvsd(L, G);
  const bool by_obs = !grouped && fam != kCox && measure != kAuc && measure != kConcordance;
  for (int g = 0; g < G; ++g) {
    for (int l = 0; l < L; ++l) {
      const std::size_t cell = static_cast<std::size_t>(g) * L + l;
      double a = 0.0, wtot = 0.0, ss = 0.0;
      int used = 0;
      for (int k = 0; k < K; ++k) {
        const double e = fs[k].stat[cell];
        if (std::isnan(e)) continue;
        // (for losses of observations the sum itself, not mean times weight)
        a += fs[k].sum.empty() || fs[k].sum[cell] == 0.0 ? fs[k].weight * e : fs[k].sum[cell];
        wtot += fs[k].weight;
        ++used;
      }
      const double mu = a / wtot;
      if (by_obs) {
        for (int k = 0; k < K; ++k) ss += fs[k].sum2[cell];
        ss = std::max(0.0, ss / wtot - mu * mu);
        cvsd(l, g) = std::sqrt(ss / (n - 1));
      } else {
        for (int k = 0; k < K; ++k) {
          if (std::isnan(fs[k].stat[cell])) continue;
          const double e = fs[k].stat[cell] - mu;
          ss += fs[k].weight * e * e;
        }
        cvsd(l, g) = std::sqrt(ss / wtot / (used - 1));
      }
      cvm(l, g) = used > 0 ? mu : NA_REAL;
    }
  }
  res["cvm"] = cvm;
  res["cvsd"] = cvsd;
  if (keep) res["fit.preval"] = preval;
  return res;
}

// The measures of predictions already made: `eta` is n x R x cells. Returns
// cells x 6 (deviance, mse, mae, class, auc, C), NA where a measure does not
// apply.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix enet_measure_cpp(Rcpp::NumericVector eta, Rcpp::NumericVector y,
                                     Rcpp::NumericVector w, Rcpp::List ctl) {
  const Inputs in(ctl);
  const int n = w.size();
  ScoreSpec s;
  s.fam = in.whole("family");
  s.R = in.whole("nresp");
  CoxData cox;
  GlmFamily glm;
  s.cox = &cox;
  s.glm = &glm;
  if (s.fam == kCox) {
    cox.stop = y.begin();
    cox.start = in.vec("start");
    cox.event = INTEGER(ctl["event"]);
    if (in.has("strata")) cox.stratum = INTEGER(ctl["strata"]);
    cox.efron = in.flag("efron");
  }
  if (s.fam == kGlm) {
    glm.link = in.whole("link");
    glm.variance = in.whole("variance");
    glm.theta = in.num("theta");
    if (in.has("callback")) glm.callback = ctl["callback"];
  }
  const R_xlen_t size = static_cast<R_xlen_t>(n) * s.R;
  const int cells = static_cast<int>(eta.size() / size);
  Rcpp::NumericMatrix out(cells, 6);
  std::fill(out.begin(), out.end(), NA_REAL);
  std::vector<int> rows(n);
  double wtot = 0.0;
  for (int i = 0; i < n; ++i) { rows[i] = i; wtot += w[i]; }
  dvec loss(n), wn(n);
  for (int i = 0; i < n; ++i) wn[i] = w[i] / wtot;
  CoxRisk risk;
  if (s.fam == kCox) risk.setup(cox, rows, wn);
  for (int c = 0; c < cells; ++c) {
    const double* e = eta.begin() + size * c;
    if (s.fam == kCox) {
      out(c, kDeviance) = wtot * risk.step(e, nullptr, nullptr);
      const double v = concordance(e, cox, rows, w.begin());
      if (!std::isnan(v)) out(c, kConcordance) = v;
      continue;
    }
    const int last = s.fam == kBinomial || s.fam == kMultinomial ? kClass : kMae;
    for (int m = kDeviance; m <= last; ++m) {
      s.measure = m;
      observation_loss(s, e, y.begin(), n, loss.data());
      double a = 0.0;
      for (int i = 0; i < n; ++i) a += wn[i] * loss[i];
      out(c, m) = a;
    }
    if (s.fam == kBinomial) {
      const double v = auc(e, y.begin(), w.begin(), n);
      if (!std::isnan(v)) out(c, kAuc) = v;
    }
  }
  return out;
}

// Baseline hazard increments of a Cox model at the linear predictors `eta` of
// its training rows: one row per event time and stratum.
// [[Rcpp::export(rng = false)]]
Rcpp::DataFrame enet_baseline_cpp(Rcpp::NumericVector eta, Rcpp::NumericVector stop,
                                  Rcpp::NumericVector w, Rcpp::List ctl) {
  const Inputs in(ctl);
  CoxData cox;
  cox.stop = stop.begin();
  cox.start = in.vec("start");
  cox.event = INTEGER(ctl["event"]);
  if (in.has("strata")) cox.stratum = INTEGER(ctl["strata"]);
  cox.efron = in.flag("efron");
  std::vector<int> rows(stop.size());
  for (std::size_t i = 0; i < rows.size(); ++i) rows[i] = static_cast<int>(i);
  CoxRisk risk;
  risk.setup(cox, rows, dvec(w.begin(), w.end()));
  if (!std::isfinite(risk.step(eta.begin(), nullptr, nullptr)))
    Rcpp::stop("enet: the baseline hazard cannot be computed.");
  const int g = risk.n_times();
  Rcpp::NumericVector time(g), hazard(g);
  Rcpp::IntegerVector stratum(g);
  for (int k = 0; k < g; ++k) {
    time[k] = risk.time(k);
    hazard[k] = risk.hazard(k);
    stratum[k] = cox.stratum != nullptr ? cox.stratum[risk.first_row(k)] : 1;
  }
  return Rcpp::DataFrame::create(Rcpp::Named("time") = time, Rcpp::Named("hazard") = hazard,
                                 Rcpp::Named("stratum") = stratum);
}

// Linear predictors a0[l] + x %*% beta[, l] for each column l, by plain loops
// (no BLAS, so the result does not depend on the BLAS build or its threads).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix enet_link_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector a0,
                                  Rcpp::NumericMatrix beta) {
  const int n = x.nrow(), p = x.ncol(), m = beta.ncol();
  if (beta.nrow() != p) Rcpp::stop("enet: newdata has the wrong number of columns.");
  Rcpp::NumericMatrix out(n, m);
  dvec o(n), xc(n);
  const double* xp = x.begin();
  for (int l = 0; l < m; ++l) {
    std::fill(o.begin(), o.end(), a0[l]);
    for (int c = 0; c < p; ++c) {
      const double b = beta(c, l);
      if (b == 0.0) continue;
      std::copy(xp + static_cast<std::size_t>(c) * n, xp + static_cast<std::size_t>(c + 1) * n,
                xc.begin());
      for (int i = 0; i < n; ++i) o[i] += b * xc[i];
    }
    std::copy(o.begin(), o.end(), out.begin() + static_cast<std::size_t>(l) * n);
  }
  return out;
}

// Smallest and largest value of each column, its mean with weights w, and how many values it
// has: 1, 2 or 3 for more. Missing values are passed over.
// [[Rcpp::export(rng = false)]]
Rcpp::List enet_column_info_cpp(Rcpp::NumericMatrix x, Rcpp::NumericVector w) {
  const int n = x.nrow(), p = x.ncol();
  Rcpp::NumericVector lo(p), hi(p), mean(p);
  Rcpp::IntegerVector values(p);
  const double* xp = x.begin();
  for (int c = 0; c < p; ++c, xp += n) {
    double a = R_PosInf, b = R_NegInf, s = 0.0, t = 0.0;
    for (int i = 0; i < n; ++i) {
      if (std::isnan(xp[i])) continue;
      a = std::min(a, xp[i]);
      b = std::max(b, xp[i]);
      s += w[i] * xp[i];
      t += w[i];
    }
    int k = a < b ? 2 : 1;
    for (int i = 0; i < n && k == 2; ++i)
      if (!std::isnan(xp[i]) && xp[i] != a && xp[i] != b) k = 3;
    lo[c] = a;
    hi[c] = b;
    mean[c] = std::min(std::max(s / t, a), b);
    values[c] = k;
  }
  return Rcpp::List::create(Rcpp::Named("lo") = lo, Rcpp::Named("hi") = hi,
                            Rcpp::Named("mean") = mean, Rcpp::Named("values") = values);
}

// Columns (x_i - center_i) * (x_j - center_j) for the pairs (i, j), counted from 1, with x
// held to [lo, hi].
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix enet_products_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector i,
                                      Rcpp::IntegerVector j, Rcpp::NumericVector center,
                                      Rcpp::NumericVector lo, Rcpp::NumericVector hi) {
  const std::size_t n = x.nrow();
  const int p = x.ncol(), m = i.size();
  std::vector<double> z(n * p);
  for (int c = 0; c < p; ++c)
    for (std::size_t r = 0; r < n; ++r)
      z[c * n + r] = std::min(std::max(x[c * n + r], lo[c]), hi[c]) - center[c];
  Rcpp::NumericMatrix out(n, m);
  double* o = out.begin();
  for (int k = 0; k < m; ++k, o += n) {
    const double* a = z.data() + static_cast<std::size_t>(i[k] - 1) * n;
    const double* b = z.data() + static_cast<std::size_t>(j[k] - 1) * n;
    for (std::size_t r = 0; r < n; ++r) o[r] = a[r] * b[r];
  }
  return out;
}

// Does each of those columns take more than one value, and is it more than the two columns
// it is made of? (The product of two indicators that are never 1 together is not.)
// [[Rcpp::export(rng = false)]]
Rcpp::LogicalVector enet_products_vary_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerVector i,
                                           Rcpp::IntegerVector j, Rcpp::NumericVector center) {
  const std::size_t n = x.nrow();
  const int m = i.size();
  Rcpp::LogicalVector out(m);
  for (int k = 0; k < m; ++k) {
    const double* a = x.begin() + static_cast<std::size_t>(i[k] - 1) * n;
    const double* b = x.begin() + static_cast<std::size_t>(j[k] - 1) * n;
    const double ca = center[i[k] - 1], cb = center[j[k] - 1];
    const double first = (a[0] - ca) * (b[0] - cb);
    bool varies = false, product = false;
    for (std::size_t r = 0; r < n && !(varies && product); ++r) {
      varies = varies || (a[r] - ca) * (b[r] - cb) != first;
      product = product || (a[r] != 0.0 && b[r] != 0.0);
    }
    out[k] = varies && product;
  }
  return out;
}
