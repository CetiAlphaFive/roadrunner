// src/hal_sums.h
//
// The KKT scan of hal(): X'q for all the columns of a coordinate set at once.
//
// The columns of a set differ in their knot only, and column u of X'q is
//   order 0:  the sum of q_i               over the rows with x_i >= u,
//   order 1:  the sum of q_i prod(x_i - u) over the same rows.
// With the rows binned on the grid of the set's knots, these sums obey a
// recursion along each axis, from the last level to the first. For order 1 it
// runs on the moments of the residual about the corner of each cell: moving
// from level a + 1 to level a adds (u[a + 1] - u[a]) times the sum without the
// factor x - u to the sum with it. A set then costs about its rows plus its
// grid cells, whatever its number of knots.
//
// Nothing is ever subtracted: each q_i enters with weights that only grow to
// its cell of the column, so the rounding error is that of a plain dot product
// with a few more operations (`steps`), relative to the largest cell.
#ifndef ROADRUNNER_HAL_SUMS_H
#define ROADRUNNER_HAL_SUMS_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "rr_simd.h"

namespace {

// One coordinate set of one to three predictors. The outermost axis is swept
// slab by slab, so the scratch holds one slab: nb x nc cells.
class HalSet {
 public:
  int first = 0, count = 0;    // its columns of the design
  int steps = 0;               // rounding steps beyond one per row
  double span = 1.0;           // no factor x - u product exceeds this

  // The operations of sums(), in units of one nonzero cell of a dot product.
  double cost() const {
    const double cells = static_cast<double>(na_) * nb_ * nc_;
    return static_cast<double>(row_.size()) * (ramp_ ? 1 << d_ : 1) +
      cells * (ramp_ ? 4 + (1 << d_) : 4);
  }

  // x: n rows, column-major; cols: d 1-based columns; knots: m x d. False when
  // the set is not of a form served here.
  bool setup(const double* x, int n, int p, const int* cols, int d, const double* knots,
             int m, bool ramp, int first_) {
    if (d < 1 || d > 3 || m < 1) return false;
    d_ = d;
    rows_ = n;
    ramp_ = ramp;
    first = first_;
    count = m;
    std::vector<double> lev[3];
    for (int c = 0; c < d; ++c) {
      if (cols[c] < 1 || cols[c] > p) return false;
      const double* u = knots + static_cast<std::size_t>(c) * m;
      for (int r = 0; r < m; ++r) if (!std::isfinite(u[r])) return false;
      lev[c].assign(u, u + m);
      std::sort(lev[c].begin(), lev[c].end());
      lev[c].erase(std::unique(lev[c].begin(), lev[c].end()), lev[c].end());
    }
    // axes: the longest outermost
    int ax[3] = {0, 1, 2};
    for (int c = 1; c < d; ++c) if (lev[c].size() > lev[ax[0]].size()) std::swap(ax[0], ax[c]);
    na_ = static_cast<int>(lev[ax[0]].size());
    nb_ = d == 3 ? static_cast<int>(lev[ax[1]].size()) : 1;
    nc_ = d >= 2 ? static_cast<int>(lev[ax[d - 1]].size()) : 1;
    steps = 2 * (na_ + nb_ + nc_);
    if (static_cast<double>(nb_) * nc_ > 1e8) return false;

    // the rows, slab by slab; those below the first level of an axis are in
    // no column
    std::vector<int> cell(n, 0), slab(n, 0);
    std::vector<double> rest(static_cast<std::size_t>(n) * d);
    for (int c = 0; c < d; ++c) {
      const std::vector<double>& l = lev[ax[c]];
      const double* xc = x + static_cast<std::size_t>(cols[ax[c]] - 1) * n;
      double widest = 1.0;
      for (int i = 0; i < n; ++i) {
        const int b = static_cast<int>(std::upper_bound(l.begin(), l.end(), xc[i]) - l.begin()) - 1;
        if (b < 0) { slab[i] = -1; continue; }
        if (c == 0) { if (slab[i] >= 0) slab[i] = b; }
        else cell[i] = cell[i] * (c == 2 ? nc_ : 1) + b;
        rest[static_cast<std::size_t>(i) * d + c] = xc[i] - l[b];
        widest = std::max(widest, xc[i] - l[0]);
      }
      span *= widest;
    }
    rows_at_.assign(na_ + 1, 0);
    for (int i = 0; i < n; ++i) if (slab[i] >= 0) ++rows_at_[slab[i] + 1];
    for (int a = 0; a < na_; ++a) rows_at_[a + 1] += rows_at_[a];
    row_.resize(rows_at_[na_]);
    cell_.resize(row_.size());
    if (ramp) rest_.resize(row_.size() * d);
    std::vector<int> at(rows_at_.begin(), rows_at_.end() - 1);
    for (int i = 0; i < n; ++i) {
      if (slab[i] < 0) continue;
      const int k = at[slab[i]]++;
      row_[k] = i;
      cell_[k] = cell[i];
      if (ramp) std::copy_n(rest.data() + static_cast<std::size_t>(i) * d, d,
                            rest_.data() + static_cast<std::size_t>(k) * d);
    }
    if (ramp) {
      auto gaps = [](const std::vector<double>& l) {
        std::vector<double> g(l.size(), 0.0);
        for (std::size_t a = 0; a + 1 < l.size(); ++a) g[a] = l[a + 1] - l[a];
        return g;
      };
      ga_ = gaps(lev[ax[0]]);
      if (d == 3) gb_ = gaps(lev[ax[1]]);
      if (d >= 2) gc_ = gaps(lev[ax[d - 1]]);
    }

    // the knots, slab by slab, the last cell first
    knot_.resize(m);
    for (int r = 0; r < m; ++r) {
      int b[3] = {0, 0, 0};
      for (int c = 0; c < d; ++c) {
        const std::vector<double>& l = lev[ax[c]];
        b[c] = static_cast<int>(
          std::lower_bound(l.begin(), l.end(), knots[static_cast<std::size_t>(ax[c]) * m + r]) -
          l.begin());
      }
      knot_[r] = {b[0], d == 3 ? b[1] : 0, d == 3 ? b[2] : b[1], r};
    }
    std::sort(knot_.begin(), knot_.end(), [](const Knot& s, const Knot& t) {
      if (s.a != t.a) return s.a > t.a;
      if (s.b != t.b) return s.b > t.b;
      return s.c != t.c ? s.c > t.c : s.r < t.r;
    });
    return true;
  }

  // X'q of the set's columns into out[0 .. count - 1]; q has the n rows.
  void sums(const double* q, std::vector<double>& work, double* out) const {
    if (!ramp_) indicators(q, work, out);
    else if (d_ == 1) ramps<1>(q, work, out);
    else if (d_ == 2) ramps<2>(q, work, out);
    else ramps<3>(q, work, out);
  }

  // Order 1: the set for the kernel ramp_sums4, and the scratch that needs.
  bool ramp() const { return ramp_; }
  rr_simd::RampGrid grid() const {
    return {d_, na_, nb_, nc_, count, rows_at_.data(), row_.data(), cell_.data(), rest_.data(),
            ga_.data(), gb_.data(), gc_.data(), knot_.data()};
  }
  std::size_t work4() const {
    return (static_cast<std::size_t>(nb_) * 8 + 4) * nc_ * (std::size_t{1} << (d_ - 1));
  }

  // Whether spread() is there and takes fewer operations than adding `hits`
  // dense columns: a vector operation handles four cells of a dense column, and
  // spread() takes about two for a row and a scalar one for a cell it adds to.
  bool spreads(int hits) const {
    return !ramp_ && static_cast<double>(hits) * (rows_ - 2.0 * nb_ * nc_) > 8.0 * rows_;
  }

  // f += X b over all rows of the design, b being the set's coefficients: the
  // transpose of sums(), for order 0.
  void spread(const double* b, std::vector<double>& work, double* f) const {
    work.assign(static_cast<std::size_t>(nb_) * nc_, 0.0);
    double* at = work.data();  // per cell: the coefficients at knots up to it
    std::size_t k = knot_.size();
    for (int a = 0; a < na_; ++a) {
      for (; k > 0 && knot_[k - 1].a == a; --k) {
        const Knot& u = knot_[k - 1];
        const double v = b[u.r];
        if (v == 0.0) continue;
        for (int e = u.b; e < nb_; ++e) {
          double* z = at + static_cast<std::size_t>(e) * nc_;
          for (int c = u.c; c < nc_; ++c) z[c] += v;
        }
      }
      for (int i = rows_at_[a]; i < rows_at_[a + 1]; ++i) f[row_[i]] += at[cell_[i]];
    }
  }

 private:
  using Knot = rr_simd::RampGrid::Knot;
  int d_ = 0, na_ = 1, nb_ = 1, nc_ = 1, rows_ = 0;
  bool ramp_ = false;
  std::vector<int> rows_at_, row_, cell_;  // rows by slab, and their cell in it
  std::vector<double> rest_;               // order 1: x less its level, d per row
  std::vector<double> ga_, gb_, gc_;       // order 1: from each level to the next
  std::vector<Knot> knot_;

  void indicators(const double* q, std::vector<double>& work, double* out) const {
    const int nc = nc_;
    work.assign(static_cast<std::size_t>(nb_) * nc + nc, 0.0);
    double* sum = work.data();           // the rows of this slab and later ones
    double* run = sum + static_cast<std::size_t>(nb_) * nc;  // ... and of this b and later ones
    std::size_t k = 0;
    for (int a = na_ - 1; a >= 0 && k < knot_.size(); --a) {
      for (int i = rows_at_[a]; i < rows_at_[a + 1]; ++i) sum[cell_[i]] += q[row_[i]];
      if (knot_[k].a != a) continue;
      std::fill_n(run, nc, 0.0);
      for (int b = nb_ - 1; b >= 0 && k < knot_.size() && knot_[k].a == a; --b) {
        const double* s = sum + static_cast<std::size_t>(b) * nc;
        for (int c = 0; c < nc; ++c) run[c] += s[c];
        double z = 0.0;
        int c = nc;
        for (; k < knot_.size() && knot_[k].a == a && knot_[k].b == b; ++k) {
          while (c > knot_[k].c) z += run[--c];
          out[knot_[k].r] = z;
        }
      }
    }
  }

  // Per cell 2^(D - 1) moments: q times the factors x - u of the inner axes
  // that are in the index (bit 0: c, bit 1: b); m1 has the outer factor too.
  template <int D>
  void ramps(const double* q, std::vector<double>& work, double* out) const {
    constexpr int P = 1 << (D - 1);
    const int nc = nc_;
    const std::size_t cells = static_cast<std::size_t>(nb_) * nc * P;
    work.assign(2 * cells + static_cast<std::size_t>(nc) * P, 0.0);
    double* m0 = work.data();
    double* m1 = m0 + cells;
    double* run = m1 + cells;
    std::size_t k = 0;
    for (int a = na_ - 1; a >= 0 && k < knot_.size(); --a) {
      const double ga = ga_[a];
      for (std::size_t e = 0; e < cells; ++e) m1[e] += ga * m0[e];
      for (int i = rows_at_[a]; i < rows_at_[a + 1]; ++i) {
        const double* r = rest_.data() + static_cast<std::size_t>(i) * D;
        double w[P];
        w[0] = q[row_[i]];
        if (D == 2) w[P - 1] = w[0] * r[D - 1];
        if (D == 3) {
          w[1 % P] = w[0] * r[D - 1];
          w[2 % P] = w[0] * r[1 % D];
          w[P - 1] = w[2 % P] * r[D - 1];
        }
        double* c0 = m0 + static_cast<std::size_t>(cell_[i]) * P;
        double* c1 = m1 + static_cast<std::size_t>(cell_[i]) * P;
        for (int e = 0; e < P; ++e) {
          c0[e] += w[e];
          c1[e] += w[e] * r[0];
        }
      }
      if (knot_[k].a != a) continue;
      if (D == 3) std::fill_n(run, static_cast<std::size_t>(nc) * P, 0.0);
      for (int b = nb_ - 1; b >= 0 && k < knot_.size() && knot_[k].a == a; --b) {
        const double* s = m1;
        if (D == 3) {
          const double* m = m1 + static_cast<std::size_t>(b) * nc * P;
          const double gb = gb_[b];
          for (int c = 0; c < nc; ++c) {
            double* t = run + static_cast<std::size_t>(c) * P;
            const double* v = m + static_cast<std::size_t>(c) * P;
            t[2 % P] += gb * t[0] + v[2 % P];
            t[3 % P] += gb * t[1 % P] + v[3 % P];
            t[0] += v[0];
            t[1 % P] += v[1 % P];
          }
          s = run;
        }
        // the sums over c, without and with its factor
        double z0 = 0.0, z1 = 0.0;
        int c = nc;
        for (; k < knot_.size() && knot_[k].a == a && knot_[k].b == b; ++k) {
          if constexpr (D == 1) {
            z1 = s[0];
          } else {
            while (c > knot_[k].c) {
              --c;
              z1 += gc_[c] * z0 + s[c * P + P - 1];
              z0 += s[c * P + P - 2];
            }
          }
          out[knot_[k].r] = z1;
        }
      }
    }
  }
};

}  // namespace

#endif
