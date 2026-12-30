// src/hal_inner.h
//
// Cross products of the nonzero members of one path of hal().
//
// Between two full cycles coordinate descent (enet_path.h) visits the nonzero
// members over and over, and each visit reads their dense columns. On the cross
// products of those members alone a visit reads one number a member instead.
// They are formed only once cycles on the columns have cost more than the
// products that are missing (wait()), and are kept for the later lambdas.
#ifndef ROADRUNNER_HAL_INNER_H
#define ROADRUNNER_HAL_INNER_H

#include <algorithm>
#include <climits>
#include <cstddef>
#include <limits>
#include <vector>

#include "rr_simd.h"

namespace {

class HalInner {
 public:
  static const int kFirst = 4;  // cycles on the columns before wait() is asked

  // The cycles on the columns after which the products of `list` pay. Sorts
  // `list`: members with a place first, by place.
  double wait(std::vector<int>& list, int p) {
    slot_.resize(p, INT_MAX);
    std::stable_sort(list.begin(), list.end(), [&](int a, int b) { return slot_[a] < slot_[b]; });
    const std::size_t m = list.size();
    double missing = 0.0;
    for (std::size_t a = 0; a < m; ++a) {
      if (slot_[list[a]] == INT_MAX) { missing += a + 1.0; continue; }
      const double* r = row_[slot_[list[a]]].data();
      int none = 0;
      for (std::size_t b = 0; b <= a; ++b) none += !(r[slot_[list[b]]] == r[slot_[list[b]]]);
      missing += none;
    }
    // Twice the price: a visit costs about four products, copying them out
    // about 1.7 cycles.
    return 2.0 * (missing / (4.0 * m) + 1.7);
  }

  // The products of `list` (as wait() left it), weighted by w, into c, rows ld
  // apart. col(j) is column j, n values.
  template <class Col>
  void form(const rr_simd::Kernels& kn, const std::vector<int>& list, const double* w, int n,
            Col col, double* c, std::size_t ld) {
    const std::size_t m = list.size();
    wx_.resize(n);
    for (std::size_t a = 0; a < m; ++a) {
      int& s = slot_[list[a]];
      if (s == INT_MAX) {
        s = static_cast<int>(row_.size());
        row_.emplace_back(s + 1, std::numeric_limits<double>::quiet_NaN());
      }
      double* r = row_[s].data();
      need_.clear();
      for (std::size_t b = 0; b <= a; ++b)
        if (!(r[slot_[list[b]]] == r[slot_[list[b]]])) need_.push_back(list[b]);
      if (!need_.empty()) {
        const double* x = col(list[a]);
        for (int i = 0; i < n; ++i) wx_[i] = w[i] * x[i];
      }
      for (std::size_t k = 0; k < need_.size(); k += 4) {
        const int nd = static_cast<int>(std::min<std::size_t>(4, need_.size() - k));
        const double* xn[4];
        double g[4];
        for (int t = 0; t < nd; ++t) xn[t] = col(need_[k + t]);
        kn.cd_sweep(wx_.data(), w, 0, nullptr, nullptr, 0.0, nd, xn, n, g, nullptr, false);
        for (int t = 0; t < nd; ++t) r[slot_[need_[k + t]]] = g[t];
      }
      for (std::size_t b = 0; b <= a; ++b) c[a * ld + b] = r[slot_[list[b]]];
    }
    for (std::size_t from = 0; from < m; from += 8)  // the other triangle
      for (std::size_t b = 0; b < m; ++b)
        for (std::size_t a = std::max(from, b + 1); a < std::min(m, from + 8); ++a)
          c[b * ld + a] = c[a * ld + b];
  }

 private:
  std::vector<int> slot_;                 // place of a column, or INT_MAX
  std::vector<std::vector<double>> row_;  // by place: products with the places up to
                                          // its own, NaN where not formed
  std::vector<double> wx_;
  std::vector<int> need_;
};

}  // namespace

#endif  // ROADRUNNER_HAL_INNER_H
