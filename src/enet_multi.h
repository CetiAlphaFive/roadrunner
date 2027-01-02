// src/enet_multi.h
//
// Elastic-net paths for models with several linear predictors: multinomial
// logistic regression (lasso on single coefficients, or a group lasso on the
// coefficients of a predictor across classes) and least squares with several
// responses (group lasso). Included by enet.cpp.
//
// Ungrouped multinomial: one coordinate-descent solver (PathFitter) per class,
// all on one copy of the standardised design. The classes take turns: each
// takes a Newton step for its own coefficients given the others.
// Adding a constant to one predictor's coefficients in every class leaves the
// likelihood alone, so after each round every predictor's coefficients are
// moved by the constant that makes their penalty smallest.
//
// Grouped: block coordinate descent over predictors. For the multinomial
// likelihood the curvature of a row is bounded by 2 max_k p_k (1 - p_k) in
// every direction, which makes each step a weighted least-squares problem with
// weights common to all classes and never raises the objective.
#ifndef ROADRUNNER_ENET_MULTI_H
#define ROADRUNNER_ENET_MULTI_H

#include "enet_path.h"

namespace {

struct MultiSpec {
  PathSpec base;                // y and off unused
  int K = 0;                    // classes or responses
  const double* Y = nullptr;    // n x K: class proportions (rows sum to one) or responses
  const double* Off = nullptr;  // n x K, or null (squared error: taken out of Y)
  bool gaussian = false;        // squared error; else multinomial
  bool grouped = false;         // group penalty (always for squared error)
  bool scale_y = false;         // squared error: standardise each response
};

// One PathOut per class or response; lambda, devratio, L, status and nulldev
// are those of the first.
struct MultiOut {
  std::vector<PathOut> k;
};

class MultiFitter {
 public:
  explicit MultiFitter(const MultiSpec& m)
    : m_(m), s_(m.base), K_(m.K), group_(m.grouped || m.gaussian), d_(m.base) {}

  void run(MultiOut& out) {
    out.k.assign(K_, PathOut());
    PathOut& o = out.k[0];
    if (!setup(o)) return;
    path(out);
    if (s_.relax && o.L > 0) relax(out);
  }

 private:
  const MultiSpec& m_;
  const PathSpec& s_;
  const int K_;
  const bool group_;
  PathFitter d_;                             // holds the design
  std::vector<std::unique_ptr<PathFitter>> f_;  // ungrouped: one solver per class
  const rr_simd::Kernels& kn_ = rr_simd::kernels();
  int n_ = 0, pc_ = 0;
  std::vector<dvec> y_, off_, eta_, pr_;     // per class, n_ long
  // multinomial: exp(eta - ref_) per class, 1 over their sum, the log likelihood
  std::vector<dvec> ex_;
  dvec ref_, inv_;
  double ll_ = 0.0;
  double sat_ = 0.0, nulldev_ = 0.0, thr_ = 0.0, npasses_ = 0.0;
  dvec sy_;                                  // squared error: scale of each response
  // grouped solver
  std::vector<dvec> q_;                      // per class: weighted working residual
  dvec w_, B_, Bold_, g_, v_, b0_, b0old_;   // B_ and g_: K x pc (a predictor's K together)
  std::vector<char> inE_, strong_;
  std::vector<int> E_, active_;
  bool cov_ = false;
  bool free_ = false;                        // in the relaxed fits: no penalty
  dvec gram_, xy_;                           // pc x pc; K x pc: gradient at the null model
  std::vector<double> shift_, sq_, xw_;      // sparse design, as in PathFitter
  double wtot_ = 0.0;
  // the change not yet applied to q_: column pend_ times pd_[k]
  int pend_ = -1;
  std::vector<double> pd_, u_, bn_;

  double& B(int jj, int k) { return B_[static_cast<std::size_t>(jj) * K_ + k]; }

  bool setup(PathOut& o) {
    const std::vector<int>& rows = s_.rows;
    n_ = static_cast<int>(rows.size());
    const int nall = s_.x.n;
    d_.n_ = n_;
    d_.wn_.resize(n_);
    double wsum = 0.0;
    for (int i = 0; i < n_; ++i) wsum += d_.wn_[i] = s_.w[rows[i]];
    for (int i = 0; i < n_; ++i) d_.wn_[i] /= wsum;
    const dvec& wn = d_.wn_;
    y_.assign(K_, dvec(n_));
    eta_.assign(K_, dvec(n_));
    pr_.assign(K_, dvec(n_));
    if (m_.Off != nullptr) off_.assign(K_, dvec(n_));
    dvec ybar(K_, 0.0);
    sy_.assign(K_, 1.0);
    b0_.assign(K_, 0.0);
    double raw = 0.0;
    for (int k = 0; k < K_; ++k) {
      const double* yk = m_.Y + static_cast<std::size_t>(k) * nall;
      for (int i = 0; i < n_; ++i) {
        y_[k][i] = yk[rows[i]];
        ybar[k] += wn[i] * y_[k][i];
      }
      if (m_.Off != nullptr)
        for (int i = 0; i < n_; ++i)
          off_[k][i] = m_.Off[static_cast<std::size_t>(k) * nall + rows[i]];
      if (!m_.gaussian) {
        if (!(ybar[k] > 0.0)) { o.status = kOneClass; return false; }
        for (int i = 0; i < n_; ++i)
          if (y_[k][i] > 0.0 && y_[k][i] < 1.0) sat_ += wn[i] * y_[k][i] * std::log(y_[k][i]);
        continue;
      }
      double var = 0.0, ss = 0.0;
      const double c = s_.intercept ? ybar[k] : 0.0;
      for (int i = 0; i < n_; ++i) {
        const double r = y_[k][i] - c, dm = y_[k][i] - ybar[k];
        ss += wn[i] * r * r;
        var += wn[i] * dm * dm;
      }
      if (!(var > 0.0)) { o.status = kOneClass; return false; }
      raw += ss;
      if (m_.scale_y) {
        sy_[k] = std::sqrt(var);
        for (int i = 0; i < n_; ++i) y_[k][i] /= sy_[k];
        ss /= var;
      }
      b0_[k] = c / sy_[k];
      nulldev_ += ss;
    }
    if (!d_.build_design(rows.data())) { o.status = kNoColumn; return false; }
    pc_ = d_.pc_;
    d_.column_settings();
    d_.g_.assign(pc_, 0.0);
    d_.v_.assign(pc_, 0.0);

    if (!group_) {
      for (int k = 0; k < K_; ++k) {
        f_.emplace_back(new PathFitter(s_));
        PathFitter& f = *f_[k];
        f.n_ = n_;
        f.pc_ = pc_;
        f.cols_ = d_.cols_;
        f.xs_ = d_.xs_;
        f.sx_ = d_.sx_;
        f.center_ = d_.center_;
        f.scale_ = d_.scale_;
        f.pf_ = d_.pf_;
        f.lo_ = d_.lo_;
        f.hi_ = d_.hi_;
        f.beta_.assign(pc_, 0.0);
        f.bold_.assign(pc_, 0.0);
        f.v_.assign(pc_, 0.0);
        f.g_.assign(pc_, 0.0);
        f.inE_.assign(pc_, 0);
        f.strong_.assign(pc_, 0);
        f.eta_.assign(n_, 0.0);
        f.w_.assign(n_, 0.0);
        f.q_.assign(n_, 0.0);
        if (s_.x.sparse()) f.xw_.assign(pc_, 0.0);
        if (m_.Off != nullptr) f.off_ = off_[k];
      }
    } else {
      q_.assign(K_, dvec(n_, 0.0));
      B_.assign(static_cast<std::size_t>(pc_) * K_, 0.0);
      Bold_ = B_;
      g_ = B_;
      v_.assign(pc_, 0.0);
      inE_.assign(pc_, 0);
      strong_.assign(pc_, 0);
      shift_.assign(K_, 0.0);
      sq_.assign(K_, 0.0);
      xw_.assign(pc_, 0.0);
    }
    pd_.assign(K_, 0.0);
    u_.assign(K_, 0.0);
    bn_.assign(K_, 0.0);

    if (m_.gaussian) {
      thr_ = s_.thresh * nulldev_ / K_;
      w_ = wn;
      d_.y_.assign(n_, 0.0);
      for (int k = 0; k < K_; ++k)
        for (int i = 0; i < n_; ++i) q_[k][i] = wn[i] * (y_[k][i] - b0_[k]);
      cov_ = pc_ <= kCovMax && n_ >= pc_;
      curvature_all();
      if (cov_) {
        d_.form_gram();
        gram_.swap(d_.gram_);
        for (int jj = 0; jj < pc_; ++jj) v_[jj] = gram_[static_cast<std::size_t>(jj) * pc_ + jj];
      }
    } else {
      // null model: the log class proportions, or Newton steps next to an offset
      if (s_.intercept) {
        double m = 0.0;
        for (int k = 0; k < K_; ++k) m += b0_[k] = std::log(ybar[k]);
        for (int k = 0; k < K_; ++k) b0_[k] -= m / K_;
      }
      put_b0();
      linear_all();
      if (m_.Off != nullptr && s_.intercept) null_offset();
      nulldev_ = deviance();
      thr_ = s_.thresh * nulldev_;
      if (!(nulldev_ > 0.0)) { o.status = kOneClass; return false; }
    }
    for (int k = 0; !group_ && k < K_; ++k) f_[k]->thr_ = thr_;
    for (int k = 0; k < K_; ++k) o.nulldev = (m_.gaussian ? raw : nulldev_) * wsum;
    return true;
  }

  // Keeps the intercepts of the per-class solvers equal to b0_.
  void put_b0() { for (std::size_t k = 0; k < f_.size(); ++k) f_[k]->b0_ = b0_[k]; }

  // Intercepts next to an offset: steps with the curvature bound, which cannot
  // overshoot, until they no longer move.
  void null_offset() {
    for (int it = 0; it < 10000; ++it) {
      probabilities();
      double dlx = 0.0;
      double w = 0.0;
      for (int i = 0; i < n_; ++i) w += d_.wn_[i] * bound(i);
      for (int k = 0; k < K_; ++k) {
        double s = 0.0;
        for (int i = 0; i < n_; ++i) s += d_.wn_[i] * (y_[k][i] - pr_[k][i]);
        b0_[k] += s / w;
        dlx = std::max(dlx, s * s / w);
      }
      put_b0();
      linear_all();
      if (dlx < 1e-18) break;
    }
  }

  // ---- multinomial likelihood --------------------------------------------------

  // eta of every class from the coefficients, and the probabilities.
  void linear_all() {
    for (int k = 0; k < K_; ++k) linear(k);
    sums();
  }

  void linear(int k) {
    if (!group_) {
      f_[k]->recompute_eta();
      eta_[k] = f_[k]->eta_;
      return;
    }
    dvec& e = eta_[k];
    if (d_.sp()) {
      double a0 = b0_[k];
      for (int jj : E_) if (B(jj, k) != 0.0) a0 -= d_.center_[jj] * B(jj, k) / d_.scale_[jj];
      std::fill(e.begin(), e.end(), a0);
      for (int jj : E_)
        if (B(jj, k) != 0.0) d_.sx_->axpy(jj, B(jj, k) / d_.scale_[jj], e.data());
    } else {
      std::vector<const double*> x;
      std::vector<double> b;
      for (int jj : E_) {
        if (B(jj, k) == 0.0) continue;
        x.push_back(d_.col_ptr(jj));
        b.push_back(B(jj, k));
      }
      kn_.lincomb_ptr(x.data(), b.data(), static_cast<int>(x.size()), b0_[k], n_, e.data());
    }
    if (!off_.empty()) for (int i = 0; i < n_; ++i) e[i] += off_[k][i];
  }

  // The probabilities of every class and the log likelihood. Rows are centred
  // on their mean first, so that exp() cannot overflow for a reason the
  // likelihood does not see.
  void sums() { softmax(-1); }

  // The same when only eta_[k] is new since the last sums(). pr_ is left as it
  // is: class_step() works from ex_ and inv_.
  void sums_of(int k) { softmax(k); }

  void softmax(int one) {
    std::vector<const double*> e(K_), y(K_);
    std::vector<double*> x(K_), p(K_);
    ex_.resize(K_);
    ref_.resize(n_);
    inv_.resize(n_);
    for (int k = 0; k < K_; ++k) {
      ex_[k].resize(n_);
      e[k] = eta_[k].data();
      y[k] = y_[k].data();
      x[k] = ex_[k].data();
      p[k] = pr_[k].data();
    }
    ll_ = kn_.softmax(K_, one, e.data(), y.data(), d_.wn_.data(), n_, ref_.data(), x.data(),
                      inv_.data(), one < 0 ? p.data() : nullptr);
  }
  void probabilities() { sums(); }

  double bound(int i) const {
    double b = 0.0;
    for (int k = 0; k < K_; ++k) b = std::max(b, pr_[k][i] * (1.0 - pr_[k][i]));
    return std::max(2.0 * b, 1e-9);
  }

  double deviance() const { return std::max(0.0, 2.0 * (sat_ - ll_)); }

  // ---- ungrouped ------------------------------------------------------------------

  void class_step(int k) {
    PathFitter& f = *f_[k];
    kn_.class_newton(y_[k].data(), ex_[k].data(), inv_.data(), d_.wn_.data(), n_, 1e-9,
                     f.w_.data(), f.q_.data());
  }

  double penalty(const PathFitter& f, double l1, double l2) const {
    double pen = 0.0;
    for (int jj : f.E_) {
      const double b = f.beta_[jj];
      pen += f.pf_[jj] * (l1 * std::fabs(b) + 0.5 * l2 * b * b);
    }
    return pen;
  }

  // Rounds over the classes until no coefficient moves.
  bool rounds(double l1, double l2) {
    double dev = 0.5 * deviance();
    for (int it = 0; it < 100000; ++it) {
      double dlx = 0.0;
      for (int k = 0; k < K_; ++k) {
        PathFitter& f = *f_[k];
        class_step(k);
        f.v0_ = kn_.sum(f.w_.data(), n_);
        const double b0old = f.b0_;
        for (int jj : f.E_) f.bold_[jj] = f.beta_[jj];
        const double before = dev + penalty(f, l1, l2);
        const double p0 = f.npasses_;
        const bool ok = f.cd(l1, l2);
        npasses_ += f.npasses_ - p0;
        f.npasses_ = 0.0;
        if (!ok || npasses_ > s_.maxit) return false;
        for (int t = 0;; ++t) {
          linear(k);
          sums_of(k);
          dev = 0.5 * deviance();
          if (dev + penalty(f, l1, l2) <= before + 1e-9 * nulldev_) break;
          const bool stop = t >= 40;
          f.b0_ = stop ? b0old : 0.5 * (f.b0_ + b0old);
          for (int jj : f.E_) f.beta_[jj] = stop ? f.bold_[jj] : 0.5 * (f.beta_[jj] + f.bold_[jj]);
          if (stop) {
            linear(k);
            sums_of(k);
            dev = 0.5 * deviance();
            break;
          }
        }
        dlx = std::max(dlx, f.v0_ * (f.b0_ - b0old) * (f.b0_ - b0old));
        for (int jj : f.E_) {
          const double d = f.beta_[jj] - f.bold_[jj];
          dlx = std::max(dlx, f.v_[jj] * d * d);
        }
      }
      if (!s_.limits) recentre();
      if (dlx < thr_) return true;
    }
    return true;
  }

  // Moves the K coefficients of every predictor by the constant c that
  // minimises (1 - alpha) / 2 sum (b_k - c)^2 + alpha sum |b_k - c|: for the
  // lasso a median, for ridge the mean. The probabilities do not change.
  void recentre() {
    std::vector<double> b(K_);
    bool any = false;
    for (int jj = 0; jj < pc_; ++jj) {
      // unpenalised: nothing decides, and the coefficients are made to sum to zero
      const double a = d_.pf_[jj] > 0.0 && !free_ ? s_.alpha : 0.0;
      bool zero = true;
      for (int k = 0; k < K_; ++k) if ((b[k] = f_[k]->beta_[jj]) != 0.0) zero = false;
      if (zero) continue;
      double c = 0.0, mean = 0.0;
      std::sort(b.begin(), b.end());
      for (double x : b) mean += x / K_;
      // slope at c: (1 - a) K (c - mean) + a (#below - #above)
      auto slope = [&](double x, bool right) {
        int below = 0, above = 0;
        for (double y : b) {
          if (y < x || (right && y == x)) ++below;
          else if (y > x || (!right && y == x)) ++above;
        }
        return (1.0 - a) * K_ * (x - mean) + a * (below - above);
      };
      if (slope(0.0, false) <= 0.0 && slope(0.0, true) >= 0.0) continue;  // zero is best
      if (a <= 0.0) {
        c = mean;
      } else {
        bool found = false;
        double best = HUGE_VAL;
        // a minimiser at a coefficient; of several, the one nearest zero
        for (double x : b)
          if (slope(x, false) <= 0.0 && slope(x, true) >= 0.0 && std::fabs(x) < best) {
            c = x;
            best = std::fabs(x);
            found = true;
          }
        for (int h = 0; !found && h + 1 < K_; ++h) {
          if (!(slope(b[h], true) < 0.0 && slope(b[h + 1], false) > 0.0)) continue;
          c = mean - a * (2 * (h + 1) - K_) / ((1.0 - a) * K_);
          found = true;
        }
        if (!found) continue;
      }
      if (c == 0.0) continue;
      any = true;
      for (int k = 0; k < K_; ++k) {
        PathFitter& f = *f_[k];
        if (!f.inE_[jj]) f.add_to_E(jj);
        f.beta_[jj] = f.beta_[jj] == c ? 0.0 : f.beta_[jj] - c;
      }
    }
    if (any) linear_all();
  }

  // The gradient of every class at the current coefficients, for all columns.
  void gradients() {
    std::vector<int> all(pc_);
    for (int jj = 0; jj < pc_; ++jj) all[jj] = jj;
    if (!group_) {
      for (int k = 0; k < K_; ++k) {
        class_step(k);
        f_[k]->correlate(all);
      }
      return;
    }
    for (int k = 0; k < K_; ++k) {
      d_.q_.swap(q_[k]);
      d_.correlate(all);
      d_.q_.swap(q_[k]);
      for (int jj = 0; jj < pc_; ++jj) g_[static_cast<std::size_t>(jj) * K_ + k] = d_.g_[jj];
    }
  }

  double gnorm(int jj) const {
    double s = 0.0;
    for (int k = 0; k < K_; ++k) {
      const double x = g_[static_cast<std::size_t>(jj) * K_ + k];
      s += x * x;
    }
    return std::sqrt(s);
  }

  bool solve_single(double l1, double l2, double cut) {
    for (int k = 0; k < K_; ++k) {
      PathFitter& f = *f_[k];
      for (int jj = 0; jj < pc_; ++jj)
        f.strong_[jj] = f.inE_[jj] || std::fabs(f.g_[jj]) >= cut * f.pf_[jj];
    }
    for (;;) {
      if (!rounds(l1, l2)) return false;
      bool viol = false;
      for (int k = 0; k < K_; ++k) {
        class_step(k);
        if (f_[k]->kkt_violated(l1)) viol = true;
      }
      if (!viol) return true;
    }
  }

  // ---- grouped ---------------------------------------------------------------------

  // Second moments of all columns for fixed weights (squared error).
  void curvature_all() {
    std::vector<int> all(pc_);
    for (int jj = 0; jj < pc_; ++jj) all[jj] = jj;
    curvature(all);
  }

  void curvature(const std::vector<int>& list) {
    wtot_ = kn_.sum(w_.data(), n_);
    if (d_.sp()) {
      const SparseCols& x = *d_.sx_;
      for (int jj : list) {
        double a = 0.0, b = 0.0;
        for (std::size_t t = x.ptr[jj]; t < x.ptr[jj + 1]; ++t) {
          const double wx = w_[x.row[t]] * x.val[t];
          a += wx;
          b += wx * x.val[t];
        }
        const double c = d_.center_[jj];
        xw_[jj] = a;
        v_[jj] = std::max(0.0, b - 2.0 * c * a + c * c * wtot_) / (d_.scale_[jj] * d_.scale_[jj]);
      }
      return;
    }
    double g[4], C[16];
    for (int jj : list) {
      const double* x = d_.col_ptr(jj);
      kn_.cd_sweep(q_[0].data(), w_.data(), 0, nullptr, nullptr, 0.0, 1, &x, n_, g, C, false);
      v_[jj] = C[0];
    }
  }

  // The minimiser over the coefficients of one predictor, u = gradient + v *
  // old values, into bn_: the vector soft threshold, or with limits the
  // solution of b = clip(u / (v + l2 + l1 / |b|)).
  void group_update(int jj, double v, double l1, double l2) {
    const double a1 = l1 * d_.pf_[jj], den = v + l2 * d_.pf_[jj];
    const double lo = d_.lo_[jj], hi = d_.hi_[jj];
    double s = 0.0;
    for (int k = 0; k < K_; ++k) {
      if ((u_[k] > 0.0 && !(hi > 0.0)) || (u_[k] < 0.0 && !(lo < 0.0))) u_[k] = 0.0;
      s += u_[k] * u_[k];
    }
    const double nrm = std::sqrt(s);
    if (!(nrm > a1)) {
      std::fill(bn_.begin(), bn_.end(), 0.0);
      return;
    }
    const double f = (1.0 - a1 / nrm) / den;
    bool inside = true;
    for (int k = 0; k < K_; ++k) {
      bn_[k] = f * u_[k];
      if (bn_[k] > hi || bn_[k] < lo) inside = false;
    }
    if (inside) return;
    auto clip = [&](double t) {  // the clipped vector for |b| = t; returns its length
      double r = 0.0;
      for (int k = 0; k < K_; ++k) {
        const double b = u_[k] * t / (den * t + a1);
        bn_[k] = b > hi ? hi : (b < lo ? lo : b);
        r += bn_[k] * bn_[k];
      }
      return std::sqrt(r);
    };
    double below = 0.0, above = f * nrm;
    for (int it = 0; it < 200 && above - below > 1e-15 * above; ++it) {
      const double t = 0.5 * (below + above);
      if (clip(t) > t) below = t;
      else above = t;
    }
    clip(above);
  }

  // Applies the outstanding change to q_.
  void flush() {
    if (pend_ < 0) return;
    const double* x = d_.col_ptr(pend_);
    for (int k = 0; k < K_; ++k)
      if (pd_[k] != 0.0)
        kn_.cd_sweep(q_[k].data(), w_.data(), 1, &x, &pd_[k], 0.0, 0, nullptr, n_, nullptr, nullptr, false);
    pend_ = -1;
  }

  double cycle(const std::vector<int>& list, double l1, double l2) {
    double dlx = 0.0;
    const bool sp = d_.sp();
    for (int jj : list) {
      const double vj = v_[jj];
      if (!(vj > 0.0)) continue;
      double* bj = B_.data() + static_cast<std::size_t>(jj) * K_;
      const double c = d_.center_[jj], sc = d_.scale_[jj];
      if (cov_) {
        const double* gj = g_.data() + static_cast<std::size_t>(jj) * K_;
        for (int k = 0; k < K_; ++k) u_[k] = gj[k] + vj * bj[k];
      } else if (sp) {
        for (int k = 0; k < K_; ++k)
          u_[k] = (d_.sx_->dot(jj, q_[k].data()) + shift_[k] * xw_[jj] - c * sq_[k]) / sc + vj * bj[k];
      } else {
        const double* xn = d_.col_ptr(jj);
        const double* xu = pend_ >= 0 ? d_.col_ptr(pend_) : nullptr;
        for (int k = 0; k < K_; ++k) {
          double g;
          const int nu = pend_ >= 0 && pd_[k] != 0.0 ? 1 : 0;
          kn_.cd_sweep(q_[k].data(), w_.data(), nu, &xu, &pd_[k], 0.0, 1, &xn, n_, &g, nullptr, false);
          u_[k] = g + vj * bj[k];
        }
        pend_ = -1;
      }
      group_update(jj, vj, l1, l2);
      bool moved = false;
      for (int k = 0; k < K_; ++k) {
        const double d = bn_[k] - bj[k];
        pd_[k] = d;
        if (d == 0.0) continue;
        moved = true;
        dlx = std::max(dlx, vj * d * d);
        bj[k] = bn_[k];
        if (sp) {
          const double ds = d / sc;
          const SparseCols& x = *d_.sx_;
          double* q = q_[k].data();
          for (std::size_t t = x.ptr[jj]; t < x.ptr[jj + 1]; ++t)
            q[x.row[t]] -= ds * w_[x.row[t]] * x.val[t];
          shift_[k] += ds * c;
          sq_[k] -= ds * (xw_[jj] - c * wtot_);
        }
      }
      if (!moved) continue;
      if (cov_) {
        const double* gr = gram_.data() + static_cast<std::size_t>(jj) * pc_;
        for (int h = 0; h < pc_; ++h) {
          double* gh = g_.data() + static_cast<std::size_t>(h) * K_;
          for (int k = 0; k < K_; ++k) gh[k] -= pd_[k] * gr[h];
        }
      } else if (!sp) {
        pend_ = jj;
      }
    }
    // Squared error: the columns are centred, so the intercepts stay put.
    if (s_.intercept && !m_.gaussian) {
      flush();
      for (int k = 0; k < K_; ++k) {
        const double s = sp ? sq_[k] : kn_.sum(q_[k].data(), n_);
        const double d0 = s / wtot_;
        dlx = std::max(dlx, wtot_ * d0 * d0);
        b0_[k] += d0;
        if (sp) {
          shift_[k] -= d0;
          sq_[k] = 0.0;
        } else if (d0 != 0.0) {
          kn_.cd_sweep(q_[k].data(), w_.data(), 0, nullptr, nullptr, d0, 0, nullptr, n_, nullptr, nullptr, false);
        }
      }
    }
    return dlx;
  }

  // Block coordinate descent on E_ for the current weights and residual.
  bool descend(double l1, double l2) {
    if (d_.sp()) {
      for (int k = 0; k < K_; ++k) {
        shift_[k] = 0.0;
        sq_[k] = kn_.sum(q_[k].data(), n_);
      }
    }
    pend_ = -1;
    for (;;) {
      const double dlx = cycle(E_, l1, l2);
      npasses_ += 1.0;
      if (npasses_ > s_.maxit) return false;
      if (dlx < thr_) break;
      active_.clear();
      for (int jj : E_)
        for (int k = 0; k < K_; ++k) if (B(jj, k) != 0.0) { active_.push_back(jj); break; }
      for (;;) {
        const double dlx2 = cycle(active_, l1, l2);
        npasses_ += 1.0;
        if (npasses_ > s_.maxit) return false;
        if (dlx2 < thr_) break;
      }
    }
    pend_ = -1;
    return true;
  }

  // Working weights and residuals of the multinomial likelihood.
  void group_step() {
    for (int i = 0; i < n_; ++i) w_[i] = d_.wn_[i] * bound(i);
    for (int k = 0; k < K_; ++k)
      for (int i = 0; i < n_; ++i) q_[k][i] = d_.wn_[i] * (y_[k][i] - pr_[k][i]);
  }

  // Squared error: residuals (or gradient) afresh from the coefficients;
  // returns the weighted mean squared error summed over the responses.
  double group_refresh() {
    if (cov_) {
      g_ = xy_;
      for (int jj : E_) {
        const double* gr = gram_.data() + static_cast<std::size_t>(jj) * pc_;
        for (int k = 0; k < K_; ++k) {
          const double b = B(jj, k);
          if (b == 0.0) continue;
          for (int h = 0; h < pc_; ++h) g_[static_cast<std::size_t>(h) * K_ + k] -= b * gr[h];
        }
      }
      double fit = 0.0;
      for (int jj : E_)
        for (int k = 0; k < K_; ++k) {
          const std::size_t at = static_cast<std::size_t>(jj) * K_ + k;
          fit += B_[at] * (xy_[at] + g_[at]);
        }
      return std::max(0.0, nulldev_ - fit);
    }
    double mse = 0.0;
    for (int k = 0; k < K_; ++k) {
      linear(k);
      for (int i = 0; i < n_; ++i) {
        const double r = y_[k][i] - eta_[k][i];
        q_[k][i] = d_.wn_[i] * r;
        mse += q_[k][i] * r;
      }
    }
    return mse;
  }

  bool settle(double l1, double l2) {
    if (m_.gaussian) return descend(l1, l2);
    w_.resize(n_);
    for (int it = 0; it < 100000; ++it) {
      group_step();
      curvature(E_);
      const dvec b0old = b0_;
      for (int jj : E_) for (int k = 0; k < K_; ++k) Bold_[static_cast<std::size_t>(jj) * K_ + k] = B(jj, k);
      if (!descend(l1, l2)) return false;
      linear_all();
      double dlx = 0.0;
      for (int k = 0; k < K_; ++k)
        dlx = std::max(dlx, wtot_ * (b0_[k] - b0old[k]) * (b0_[k] - b0old[k]));
      for (int jj : E_)
        for (int k = 0; k < K_; ++k) {
          const double d = B(jj, k) - Bold_[static_cast<std::size_t>(jj) * K_ + k];
          dlx = std::max(dlx, v_[jj] * d * d);
        }
      if (dlx < thr_) return true;
    }
    return true;
  }

  bool solve_group(double l1, double l2, double cut, double& mse) {
    for (int jj = 0; jj < pc_; ++jj) strong_[jj] = inE_[jj] || gnorm(jj) >= cut * d_.pf_[jj];
    for (;;) {
      if (!settle(l1, l2)) return false;
      if (m_.gaussian) mse = group_refresh();
      else group_step();
      bool viol = false;
      std::vector<int> list;
      for (int pass = 0; pass < 2 && !viol; ++pass) {
        list.clear();
        for (int jj = 0; jj < pc_; ++jj)
          if (!inE_[jj] && (strong_[jj] != 0) == (pass == 0)) list.push_back(jj);
        for (int k = 0; k < K_ && !cov_; ++k) {
          d_.q_.swap(q_[k]);
          d_.correlate(list);
          d_.q_.swap(q_[k]);
          for (int jj : list) g_[static_cast<std::size_t>(jj) * K_ + k] = d_.g_[jj];
        }
        for (int jj : list) {
          if (inE_[jj] || !(gnorm(jj) > l1 * d_.pf_[jj])) continue;
          inE_[jj] = 1;
          strong_[jj] = 1;
          E_.push_back(jj);
          viol = true;
        }
      }
      if (!viol) return true;
    }
  }

  // ---- path --------------------------------------------------------------------------

  void store(MultiOut& out, bool relaxed) {
    std::vector<double> a0(K_);
    for (int k = 0; k < K_; ++k) {
      PathOut& o = out.k[k];
      Coefs& c = relaxed ? o.betar : o.beta;
      a0[k] = group_ ? b0_[k] * sy_[k] : f_[k]->b0_;
      for (int jj = 0; jj < pc_; ++jj) {
        const double z = group_ ? B(jj, k) * sy_[k] : f_[k]->beta_[jj];
        if (z == 0.0) continue;
        const double b = z / d_.scale_[jj];
        c.push(d_.cols_[jj], b);
        a0[k] -= d_.center_[jj] * b;
      }
      c.end_column();
    }
    if (!m_.gaussian && s_.intercept) {
      double m = 0.0;
      for (double a : a0) m += a / K_;
      for (double& a : a0) a -= m;
    }
    for (int k = 0; k < K_; ++k) (relaxed ? out.k[k].a0r : out.k[k].a0).push_back(a0[k]);
  }

  bool active(int jj) {
    for (int k = 0; k < K_; ++k)
      if ((group_ ? B(jj, k) : f_[k]->beta_[jj]) != 0.0) return true;
    return false;
  }

  void path(MultiOut& out) {
    PathOut& o = out.k[0];
    double dr_prev = 0.0, mse = nulldev_;
    bool unpen = false;
    for (int jj = 0; jj < pc_; ++jj) {
      if (d_.pf_[jj] != 0.0) continue;
      unpen = true;
      if (group_) { inE_[jj] = 1; E_.push_back(jj); }
      else for (int k = 0; k < K_; ++k) f_[k]->add_to_E(jj);
    }
    if (!m_.gaussian) {
      w_.resize(n_);
      if (group_) group_step();
    }
    gradients();
    if (cov_) xy_ = g_;
    if (unpen) {
      if (!(group_ ? settle(0.0, 0.0) : rounds(0.0, 0.0))) {
        o.status = kMaxit;
        o.status_at = 1;
        return;
      }
      if (m_.gaussian) mse = group_refresh();
      else if (group_) group_step();
      dr_prev = 1.0 - (m_.gaussian ? mse : deviance()) / nulldev_;
      if (!cov_) gradients();
    }
    double gmax = 0.0;
    for (int jj = 0; jj < pc_; ++jj) {
      if (!(d_.pf_[jj] > 0.0)) continue;
      if (group_) {
        gmax = std::max(gmax, gnorm(jj) / d_.pf_[jj]);
      } else {
        for (int k = 0; k < K_; ++k) gmax = std::max(gmax, std::fabs(f_[k]->g_[jj]) / d_.pf_[jj]);
      }
    }
    const double lmax = gmax / std::max(s_.alpha, kAlphaFloor);
    const bool user = s_.ulam != nullptr;
    const int nlam = user ? s_.nulam : s_.nlambda;
    const double ratio = s_.ratio > 0.0 ? s_.ratio : ((n_ < s_.p) ? 1e-2 : 1e-4);
    std::vector<char> ever(pc_, 0);
    int n_ever = 0;
    double lam_prev = lmax;
    for (int l = 0; l < nlam; ++l) {
      const double lam = user ? s_.ulam[l]
                              : (l == 0 ? lmax : lmax * std::pow(ratio, static_cast<double>(l) / (nlam - 1)));
      double dr = dr_prev;
      if (user || l > 0) {
        const double l1 = s_.alpha * lam, l2 = (1.0 - s_.alpha) * lam;
        const double cut = s_.alpha * (2.0 * lam - lam_prev);
        if (!(group_ ? solve_group(l1, l2, cut, mse) : solve_single(l1, l2, cut))) {
          o.status = kMaxit;
          o.status_at = l + 1;
          break;
        }
        dr = 1.0 - (m_.gaussian ? mse : deviance()) / nulldev_;
      }
      int nz = 0;
      for (int jj = 0; jj < pc_; ++jj) {
        if (!active(jj)) continue;
        ++nz;
        if (!ever[jj]) { ever[jj] = 1; ++n_ever; }
      }
      if (s_.pmax >= 0 && n_ever > s_.pmax) {
        o.status = kPmax;
        o.status_at = l + 1;
        break;
      }
      o.lambda.push_back(lam);
      o.devratio.push_back(dr);
      store(out, false);
      ++o.L;
      if (!user && l > 0 && l + 1 >= kMnlam) {
        if (dr - dr_prev < (m_.gaussian ? kFsml * dr : kFdev) || dr > kDevmax) break;
        if (s_.dfmax >= 0 && nz > s_.dfmax) break;
      }
      lam_prev = lam;
      dr_prev = dr;
    }
    o.npasses = npasses_;
  }

  double& coef(int jj, int k) { return group_ ? B(jj, k) : f_[k]->beta_[jj]; }
  double& icpt(int k) { return group_ ? b0_[k] : f_[k]->b0_; }

  // Whether the unpenalised multinomial model on m predictors is solved by
  // Newton steps on all classes together.
  bool newton_fits(int m) const {
    return !s_.limits && static_cast<double>(m + 1) * (K_ - 1) <= 600.0 &&
      static_cast<double>(n_) * (m + 1) <= 5e7;
  }

  // Those Newton steps, for the predictors `set`. The last class keeps its
  // coefficients (they are free up to a constant per predictor); at the end
  // each predictor's coefficients are made to sum to zero.
  void newton_free(const std::vector<int>& set) {
    const int m = static_cast<int>(set.size()), q = m + (s_.intercept ? 1 : 0), D = q * (K_ - 1);
    if (q == 0) return;
    dvec X(static_cast<std::size_t>(n_) * q, 1.0);
    for (int t = 0; t < m; ++t) d_.dense_col(set[t], X.data() + static_cast<std::size_t>(t) * n_);
    const int tile = 512;
    dvec t3(3 * tile), G, h(n_);
    std::vector<double> A(static_cast<std::size_t>(D) * D), b(D), old(D);
    sums();
    double dev = deviance();
    for (int it = 0; it < 50; ++it) {
      for (int k = 0; k + 1 < K_; ++k) {
        for (int l = k; l + 1 < K_; ++l) {
          for (int i = 0; i < n_; ++i)
            h[i] = d_.wn_[i] * pr_[k][i] * ((k == l ? 1.0 : 0.0) - pr_[l][i]);
          G.assign(static_cast<std::size_t>(q) * q, 0.0);
          for (int off = 0; off < n_; off += tile)
            kn_.gram(X.data() + off, n_, q, h.data() + off, nullptr, std::min(tile, n_ - off),
                     t3.data(), G.data(), nullptr);
          for (int a = 0; a < q; ++a)
            for (int c = a; c < q; ++c) {
              const double v = G[static_cast<std::size_t>(a) * q + c];
              const std::size_t ka = k * q + a, kc = k * q + c, la = l * q + a, lc = l * q + c;
              A[ka * D + lc] = A[lc * D + ka] = v;
              A[kc * D + la] = A[la * D + kc] = v;
            }
        }
        for (int a = 0; a < q; ++a) {
          const double* x = X.data() + static_cast<std::size_t>(a) * n_;
          double g = 0.0;
          for (int i = 0; i < n_; ++i) g += d_.wn_[i] * (y_[k][i] - pr_[k][i]) * x[i];
          b[k * q + a] = g;
        }
      }
      const std::vector<double> grad(b);
      PathFitter::solve_spd(A, b, D);
      double gain = 0.0;  // of the quadratic model, in units of the deviance
      for (int a = 0; a < D; ++a) gain += b[a] * grad[a];
      auto param = [&](int a) -> double& { return a % q < m ? coef(set[a % q], a / q) : icpt(a / q); };
      for (int a = 0; a < D; ++a) old[a] = param(a);
      double f = 1.0;
      for (int t = 0;; ++t) {
        for (int a = 0; a < D; ++a) param(a) = old[a] + (t < 40 ? f * b[a] : 0.0);
        linear_all();
        const double now = deviance();
        if (now <= dev + 1e-14 * nulldev_ || t >= 40) { dev = now; break; }
        f *= 0.5;
      }
      if (gain < thr_ || dev < 1e-6 * nulldev_) break;
    }
    for (int t = 0; t < q; ++t) {
      double mean = 0.0;
      for (int k = 0; k < K_; ++k) mean += (t < m ? coef(set[t], k) : icpt(k)) / K_;
      for (int k = 0; k < K_; ++k) (t < m ? coef(set[t], k) : icpt(k)) -= mean;
    }
  }

  // Refits every distinct active set of the path without penalty. A predictor
  // that is active for one class is refitted for all.
  void relax(MultiOut& out) {
    PathOut& o = out.k[0];
    std::vector<int> comp(s_.p, -1);
    for (int jj = 0; jj < pc_; ++jj) comp[d_.cols_[jj]] = jj;
    std::vector<int> have, now;
    bool any = false;
    free_ = true;
    double dr = 0.0;
    for (int l = 0; l < o.L; ++l) {
      std::vector<char> in(pc_, 0);
      for (int k = 0; k < K_; ++k) {
        const Coefs& c = out.k[k].beta;
        for (std::size_t t = c.start[l]; t < c.start[l + 1]; ++t) in[comp[c.idx[t]]] = 1;
      }
      now.clear();
      for (int jj = 0; jj < pc_; ++jj) if (in[jj]) now.push_back(jj);
      const int size = static_cast<int>(now.size());
      if (size > s_.maxp && !any) {
        for (int k = 0; k < K_; ++k) {
          PathOut& ok = out.k[k];
          for (std::size_t t = ok.beta.start[l]; t < ok.beta.start[l + 1]; ++t)
            ok.betar.push(ok.beta.idx[t], ok.beta.val[t]);
          ok.betar.end_column();
          ok.a0r.push_back(ok.a0[l]);
        }
        o.devratior.push_back(o.devratio[l]);
        continue;
      }
      if (size <= s_.maxp && (!any || now != have)) {
        any = true;
        have = now;
        npasses_ = 0.0;
        bool ok = true;
        if (group_) {
          std::fill(B_.begin(), B_.end(), 0.0);
          E_ = now;
        }
        for (int k = 0; k < K_; ++k) {
          const Coefs& c = out.k[k].beta;
          double a0 = out.k[k].a0[l] / sy_[k];
          if (!group_) {
            std::fill(f_[k]->beta_.begin(), f_[k]->beta_.end(), 0.0);
            f_[k]->E_ = now;
            f_[k]->csize_.assign(f_[k]->csize_.size(), 0);
          }
          for (std::size_t t = c.start[l]; t < c.start[l + 1]; ++t) {
            const int jj = comp[c.idx[t]];
            const double z = c.val[t] * d_.scale_[jj] / sy_[k];
            a0 += z * d_.center_[jj] / d_.scale_[jj];
            if (group_) B(jj, k) = z;
            else f_[k]->beta_[jj] = z;
          }
          b0_[k] = a0;
        }
        put_b0();
        if (m_.gaussian) {
          group_refresh();
          if (cov_ && !s_.limits) {
            const int m = static_cast<int>(E_.size());
            std::vector<double> A(static_cast<std::size_t>(m) * m), b(m);
            for (int k = 0; k < K_; ++k) {
              for (int a = 0; a < m; ++a) {
                b[a] = g_[static_cast<std::size_t>(E_[a]) * K_ + k];
                for (int h = 0; h < m; ++h)
                  A[static_cast<std::size_t>(a) * m + h] = gram_[static_cast<std::size_t>(E_[a]) * pc_ + E_[h]];
              }
              PathFitter::solve_spd(A, b, m);
              for (int a = 0; a < m; ++a) B(E_[a], k) += b[a];
            }
          } else {
            ok = descend(0.0, 0.0);
          }
          dr = 1.0 - group_refresh() / nulldev_;
        } else {
          linear_all();
          if (newton_fits(static_cast<int>(now.size()))) newton_free(now);
          else ok = group_ ? settle(0.0, 0.0) : rounds(0.0, 0.0);
          linear_all();
          dr = 1.0 - deviance() / nulldev_;
        }
        if (!ok) o.relax_short = true;
      }
      store(out, true);
      o.devratior.push_back(dr);
    }
  }
};

}  // namespace

#endif
