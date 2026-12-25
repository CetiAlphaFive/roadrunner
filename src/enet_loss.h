// src/enet_loss.h
//
// Data structures and losses shared by the elastic-net engines
// (enet_path.h, enet_multi.h): the design (dense or compressed sparse
// column), the Cox partial likelihood, and generalised linear models given by
// a link and a variance function.
//
// Every loss is used through its quadratic approximation: for a linear
// predictor eta it returns the deviance and fills, per row, the working weight
// v (a diagonal approximation to minus the second derivative of the weighted
// log-likelihood) and the gradient q (its first derivative). Observation
// weights sum to one, so a deviance here is a weighted mean.
#ifndef ROADRUNNER_ENET_LOSS_H
#define ROADRUNNER_ENET_LOSS_H

#include <Rcpp.h>
#include <Rmath.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>

namespace {

// Every working array is 64-byte aligned. Vectorised loops then take the
// same path through their scalar remainders on every call and every thread,
// whatever malloc returns, which keeps results bit-for-bit reproducible.
template <class T>
struct Aligned64 {
  typedef T value_type;
  Aligned64() noexcept {}
  template <class U>
  Aligned64(const Aligned64<U>&) noexcept {}
  T* allocate(std::size_t n) {
    return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(64)));
  }
  void deallocate(T* p, std::size_t) noexcept {
    ::operator delete(p, std::align_val_t(64));
  }
};
template <class T, class U>
bool operator==(const Aligned64<T>&, const Aligned64<U>&) { return true; }
template <class T, class U>
bool operator!=(const Aligned64<T>&, const Aligned64<U>&) { return false; }
typedef std::vector<double, Aligned64<double>> dvec;

// An aligned array that is not filled at first (a dvec writes zeros).
struct FreeBuffer {
  void operator()(double* p) const { ::operator delete(p, std::align_val_t(64)); }
};
inline double* new_buffer(std::size_t n) {
  return static_cast<double*>(::operator new(n * sizeof(double), std::align_val_t(64)));
}

// The full design: a dense column-major matrix or a compressed sparse column
// matrix (dgCMatrix: 0-based rows, ncol + 1 pointers).
struct Design {
  int n = 0, p = 0;
  const double* dense = nullptr;
  const int* ptr = nullptr;
  const int* row = nullptr;
  const double* val = nullptr;
  bool sparse() const { return ptr != nullptr; }
};

// Columns of a sparse design restricted to the rows of one fit.
struct SparseCols {
  std::vector<std::size_t> ptr{0};
  std::vector<int> row;
  std::vector<double> val;
  double dot(int j, const double* q) const {
    double a = 0.0;
    for (std::size_t t = ptr[j]; t < ptr[j + 1]; ++t) a += q[row[t]] * val[t];
    return a;
  }
  void axpy(int j, double b, double* f) const {
    for (std::size_t t = ptr[j]; t < ptr[j + 1]; ++t) f[row[t]] += b * val[t];
  }
};

// ---- Poisson, log link --------------------------------------------------------

// `sat`: the saturated log-likelihood, sum of wn (y log y - y).
inline double poisson_step(const double* eta, const double* y, const double* wn, int n,
                           double sat, double* v, double* q) {
  double ll = 0.0;
  for (int i = 0; i < n; ++i) {
    const double mu = std::exp(eta[i]);
    v[i] = wn[i] * mu;
    q[i] = wn[i] * (y[i] - mu);
    ll += wn[i] * (y[i] * eta[i] - mu);
  }
  const double dev = 2.0 * (sat - ll);
  return std::isfinite(dev) ? std::max(0.0, dev) : HUGE_VAL;
}

// ---- Cox partial likelihood ----------------------------------------------------

// Survival response of all rows. `start` is null for right-censored data; a
// row is at risk at time t when start < t <= stop.
struct CoxData {
  const double* start = nullptr;
  const double* stop = nullptr;
  const int* event = nullptr;
  const int* stratum = nullptr;  // null: one stratum
  bool efron = false;
};

// Partial likelihood of a subset of the rows. Stratified, with left
// truncation, ties by Breslow's or Efron's approximation. One evaluation
// takes time linear in the number of rows.
class CoxRisk {
 public:
  void setup(const CoxData& c, const std::vector<int>& rows, const dvec& wn) {
    n_ = static_cast<int>(rows.size());
    efron_ = c.efron;
    w_ = wn;
    ev_.resize(n_);
    from_.assign(n_, 0);
    upto_.assign(n_, 0);
    group_.assign(n_, -1);
    std::vector<double> st(n_, -HUGE_VAL), sp(n_);
    std::vector<int> sg(n_, 0);
    for (int i = 0; i < n_; ++i) {
      if (c.start != nullptr) st[i] = c.start[rows[i]];
      sp[i] = c.stop[rows[i]];
      ev_[i] = c.event[rows[i]] != 0;
      if (c.stratum != nullptr) sg[i] = c.stratum[rows[i]];
    }
    bystop_.resize(n_);
    for (int i = 0; i < n_; ++i) bystop_[i] = i;
    bystart_ = bystop_;
    // the row number breaks ties, so the order is the same everywhere
    std::sort(bystop_.begin(), bystop_.end(), [&](int a, int b) {
      if (sg[a] != sg[b]) return sg[a] < sg[b];
      if (sp[a] != sp[b]) return sp[a] < sp[b];
      return a < b;
    });
    if (c.start != nullptr) {
      std::sort(bystart_.begin(), bystart_.end(), [&](int a, int b) {
        if (sg[a] != sg[b]) return sg[a] < sg[b];
        if (st[a] != st[b]) return st[a] < st[b];
        return a < b;
      });
    } else {
      bystart_.clear();
    }
    // distinct event times, by stratum
    for (int k = 0; k < n_;) {
      const int s = sg[bystop_[k]], first = k, g0 = static_cast<int>(time_.size());
      while (k < n_ && sg[bystop_[k]] == s) {
        const double t = sp[bystop_[k]];
        const int at = k;
        double dw = 0.0;
        int d = 0;
        for (; k < n_ && sg[bystop_[k]] == s && sp[bystop_[k]] == t; ++k) {
          const int i = bystop_[k];
          if (ev_[i]) { dw += w_[i]; ++d; }
        }
        if (d > 0) {
          for (int h = at; h < k; ++h)
            if (ev_[bystop_[h]]) group_[bystop_[h]] = static_cast<int>(time_.size());
          time_.push_back(t);
          stop_at_.push_back(at);
          dw_.push_back(dw);
          d_.push_back(d);
        }
        for (int h = at; h < k; ++h) upto_[bystop_[h]] = static_cast<int>(time_.size());
      }
      const int g1 = static_cast<int>(time_.size());
      start_at_.resize(g1, 0);
      if (!bystart_.empty()) {
        // the block of this stratum is the same in both orders
        int g = g0;
        for (int h = first; h < k; ++h) {
          const int i = bystart_[h];
          while (g < g1 && time_[g] <= st[i]) { start_at_[g] = h; ++g; }
          from_[i] = g;
        }
        for (; g < g1; ++g) start_at_[g] = k;
      } else {
        for (int h = first; h < k; ++h) from_[bystop_[h]] = g0;
      }
      block_.push_back({first, k, g0, g1});
    }
    sat_ = 0.0;
    for (std::size_t g = 0; g < time_.size(); ++g) {
      if (!efron_) {
        sat_ -= dw_[g] * std::log(dw_[g]);
        continue;
      }
      for (int l = 0; l < d_[g]; ++l)
        sat_ -= dw_[g] / d_[g] * std::log(dw_[g] * (1.0 - static_cast<double>(l) / d_[g]));
    }
    r_.resize(n_);
    const std::size_t ng = time_.size();
    a_.resize(ng + 1);
    b_.resize(ng + 1);
    a1_.resize(ng);
    b1_.resize(ng);
  }

  bool any_event() const { return !time_.empty(); }

  // Deviance 2 (saturated - log partial likelihood); v and q may be null.
  // Afterwards hazard(g) is the baseline hazard at event time g.
  double step(const double* eta, double* v, double* q) {
    double ll = 0.0;
    a_[0] = b_[0] = 0.0;
    top_.resize(time_.size());
    for (const Block& bl : block_) {
      double top = -HUGE_VAL;
      for (int h = bl.first; h < bl.last; ++h) top = std::max(top, eta[bystop_[h]]);
      if (!std::isfinite(top)) return HUGE_VAL;
      for (int h = bl.first; h < bl.last; ++h) {
        const int i = bystop_[h];
        r_[i] = w_[i] * std::exp(eta[i] - top);
        if (ev_[i]) ll += w_[i] * (eta[i] - top);
      }
      double in = 0.0, out = 0.0;
      int h = bl.last, e = bl.last;
      for (int g = bl.g1 - 1; g >= bl.g0; --g) {
        for (; h > stop_at_[g]; --h) in += r_[bystop_[h - 1]];
        if (!bystart_.empty())
          for (; e > start_at_[g]; --e) out += r_[bystart_[e - 1]];
        double risk = in - out;
        double tied = 0.0;
        for (int t = stop_at_[g], left = d_[g]; left > 0; ++t)
          if (ev_[bystop_[t]]) { tied += r_[bystop_[t]]; --left; }
        // truncation takes sums apart; the risk set holds at least the events
        if (risk < tied) risk = tied;
        if (!(risk > 0.0)) return HUGE_VAL;
        double a = 0.0, b = 0.0, a1 = 0.0, b1 = 0.0;
        if (!efron_ || d_[g] == 1) {
          a = a1 = dw_[g] / risk;
          b = b1 = a / risk;
          ll -= dw_[g] * std::log(risk);
        } else {
          for (int l = 0; l < d_[g]; ++l) {
            const double f = static_cast<double>(l) / d_[g], den = risk - f * tied;
            const double x = dw_[g] / d_[g] / den;
            a += x;
            b += x / den;
            a1 += (1.0 - f) * x;
            b1 += (1.0 - f) * (1.0 - f) * x / den;
            ll -= dw_[g] / d_[g] * std::log(den);
          }
        }
        a_[g + 1] = a;
        b_[g + 1] = b;
        a1_[g] = a1;
        b1_[g] = b1;
      }
      for (int g = bl.g0; g < bl.g1; ++g) top_[g] = top;
    }
    const double dev = 2.0 * (sat_ - ll);
    if (!std::isfinite(dev)) return HUGE_VAL;
    if (v == nullptr) return std::max(0.0, dev);
    const int ng = static_cast<int>(time_.size());
    ca_.assign(ng + 1, 0.0);
    cb_.assign(ng + 1, 0.0);
    for (const Block& bl : block_) {
      // cumulated within the stratum, so that strata do not lose each other's
      // digits
      double a = 0.0, b = 0.0;
      for (int g = bl.g0; g < bl.g1; ++g) {
        a += a_[g + 1];
        b += b_[g + 1];
        ca_[g] = a;
        cb_[g] = b;
      }
      for (int h = bl.first; h < bl.last; ++h) {
        const int i = bystop_[h], hi = upto_[i], lo = from_[i];
        double sa = 0.0, sb = 0.0;
        if (hi > lo) {
          sa = ca_[hi - 1] - (lo > bl.g0 ? ca_[lo - 1] : 0.0);
          sb = cb_[hi - 1] - (lo > bl.g0 ? cb_[lo - 1] : 0.0);
          if (group_[i] >= 0) {
            sa += a1_[group_[i]] - a_[group_[i] + 1];
            sb += b1_[group_[i]] - b_[group_[i] + 1];
          }
        }
        q[i] = (ev_[i] ? w_[i] : 0.0) - r_[i] * sa;
        v[i] = std::max(0.0, r_[i] * (sa - r_[i] * sb));
      }
    }
    return std::max(0.0, dev);
  }

  // The baseline: event times, their strata (in the order of the blocks) and
  // the hazard increments at the eta of the last step().
  int n_times() const { return static_cast<int>(time_.size()); }
  double time(int g) const { return time_[g]; }
  double hazard(int g) const { return a_[g + 1] * std::exp(-top_[g]); }
  int first_row(int g) const { return bystop_[stop_at_[g]]; }

 private:
  struct Block { int first, last, g0, g1; };
  int n_ = 0;
  bool efron_ = false;
  double sat_ = 0.0;
  dvec w_, r_;
  std::vector<char> ev_;
  std::vector<int> bystop_, bystart_;    // rows by stratum and time
  std::vector<int> from_, upto_, group_; // event times a row is at risk for; its own
  std::vector<double> time_, dw_;        // per event time: time, weight of the events
  std::vector<int> d_, stop_at_, start_at_;
  std::vector<Block> block_;
  std::vector<double> a_, b_, a1_, b1_, ca_, cb_, top_;
};

// ---- Generalised linear models ----------------------------------------------------

const double kEps = 2.220446049250313e-16;

struct GlmFamily {
  enum Link { kIdentity, kLog, kLogit, kProbit, kCloglog, kInverse, kSqrt, kCauchit };
  enum Variance { kConst, kMu, kMuOneMinusMu, kMuSquared, kMuCubed, kNegBin };
  int link = kLog, variance = kMu;
  double theta = 1.0;
  double link_at_mean = 0.0;     // link of the mean response (from R)
  SEXP callback = R_NilValue;    // an R function for any other family; main thread only

  double start(double) const { return link_at_mean; }

  // mean and d mean / d eta; false when the mean is outside the family's range
  bool mean(double eta, double& mu, double& me) const {
    switch (link) {
      case kIdentity: mu = eta; me = 1.0; break;
      case kLog: mu = std::max(std::exp(eta), kEps); me = mu; break;
      case kLogit: {
        const double e = std::exp(-std::fabs(eta)), s = 1.0 / (1.0 + e);
        mu = eta > 0.0 ? s : e * s;
        me = std::max(e * s * s, kEps);
        break;
      }
      case kProbit:
        mu = R::pnorm(eta, 0.0, 1.0, 1, 0);
        me = std::max(0.3989422804014327 * std::exp(-0.5 * eta * eta), kEps);
        break;
      case kCloglog: {
        const double e = std::exp(std::min(eta, 700.0));
        mu = -std::expm1(-e);
        me = std::max(e * std::exp(-e), kEps);
        break;
      }
      case kInverse: mu = 1.0 / eta; me = -mu * mu; break;
      case kSqrt: mu = eta * eta; me = 2.0 * eta; if (!(eta > 0.0)) return false; break;
      default:
        mu = 0.5 + std::atan(eta) / 3.141592653589793;
        me = std::max(1.0 / (3.141592653589793 * (1.0 + eta * eta)), kEps);
    }
    if (variance == kMuOneMinusMu) mu = std::min(std::max(mu, kEps), 1.0 - kEps);
    return std::isfinite(mu) && std::isfinite(me) && (variance == kConst || mu > 0.0);
  }

  double var(double mu) const {
    switch (variance) {
      case kConst: return 1.0;
      case kMu: return mu;
      case kMuOneMinusMu: return mu * (1.0 - mu);
      case kMuSquared: return mu * mu;
      case kMuCubed: return mu * mu * mu;
      default: return mu + mu * mu / theta;
    }
  }

  static double ylogy(double y, double mu) { return y > 0.0 ? y * std::log(y / mu) : 0.0; }

  // unit deviance
  double unit(double y, double mu) const {
    switch (variance) {
      case kConst: return (y - mu) * (y - mu);
      case kMu: return 2.0 * (ylogy(y, mu) - (y - mu));
      case kMuOneMinusMu: return 2.0 * (ylogy(y, mu) + ylogy(1.0 - y, 1.0 - mu));
      case kMuSquared: return 2.0 * ((y - mu) / mu - std::log(y / mu));
      case kMuCubed: return (y - mu) * (y - mu) / (y * mu * mu);
      default:
        return 2.0 * (ylogy(y, mu) - (y + theta) * std::log((y + theta) / (mu + theta)));
    }
  }

  // v and q may be null; `dev` (may be null) gets the unit deviances and `fit`
  // (may be null) the means.
  double step(const double* eta, const double* y, const double* wn, int n, double* v,
              double* q, double* dev = nullptr, double* fit = nullptr) const {
    double total = 0.0;
    if (callback != R_NilValue) {
      Rcpp::NumericVector e(eta, eta + n), yy(y, y + n);
      Rcpp::Function f(callback);
      Rcpp::NumericMatrix r = f(e, yy);  // columns: mean, d mean / d eta, variance, deviance
      if (r.nrow() != n || r.ncol() != 4) return HUGE_VAL;
      for (int i = 0; i < n; ++i) {
        const double mu = r(i, 0), me = r(i, 1), vr = r(i, 2);
        total += wn[i] * r(i, 3);
        if (v != nullptr) {
          v[i] = wn[i] * me * me / vr;
          q[i] = wn[i] * (y[i] - mu) * me / vr;
          if (!std::isfinite(v[i]) || !std::isfinite(q[i])) return HUGE_VAL;
        }
        if (dev != nullptr) dev[i] = r(i, 3);
        if (fit != nullptr) fit[i] = mu;
      }
      return std::isfinite(total) ? total : HUGE_VAL;
    }
    for (int i = 0; i < n; ++i) {
      double mu, me;
      if (!mean(eta[i], mu, me)) return HUGE_VAL;
      const double vr = var(mu), d = unit(y[i], mu);
      total += wn[i] * d;
      if (v != nullptr) {
        v[i] = wn[i] * me * me / vr;
        q[i] = wn[i] * (y[i] - mu) * me / vr;
      }
      if (dev != nullptr) dev[i] = d;
      if (fit != nullptr) fit[i] = mu;
    }
    return std::isfinite(total) ? total : HUGE_VAL;
  }
};

}  // namespace

#endif
