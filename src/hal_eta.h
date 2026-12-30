// src/hal_eta.h
//
// The linear predictor of hal() from sums over coordinate sets.
//
// The columns of an indicator set differ in their knot only, so a row's part of
// X b is the sum of the coefficients at the knots that do not exceed it:
// HalSet::spread (hal_sums.h) gives it to every row in one pass. The path
// fitter (enet_path.h) adds the other columns from their dense values.
#ifndef ROADRUNNER_HAL_ETA_H
#define ROADRUNNER_HAL_ETA_H

#include <algorithm>
#include <cstddef>
#include <vector>

#include "hal_scan.h"

namespace {

class HalEta {
 public:
  // First count() every nonzero coefficient, then take() them, then add().
  void start(const ScanCols& x) {
    x_ = &x;
    hits_.assign(x.sets.size(), 0);
    if (!x.sets.empty()) b_.resize(x.set_of.size(), 0.0);
  }
  void count(int j) {
    if (x_->set_of[j] >= 0) ++hits_[x_->set_of[j]];
  }
  // Column j with coefficient b on the scale of the design; false when it is
  // left to the caller.
  bool take(int j, double b) {
    const int t = x_->set_of[j];
    if (t < 0 || !x_->sets[t].spreads(hits_[t])) return false;
    b_[j] = b;
    return true;
  }
  // eta += the columns taken, on the rows `rows` of the design.
  void add(const std::vector<int>& rows, double* eta) {
    bool any = false;
    for (std::size_t t = 0; t < hits_.size(); ++t) {
      const HalSet& s = x_->sets[t];
      if (!s.spreads(hits_[t])) continue;
      if (!any) f_.assign(x_->n, 0.0);
      any = true;
      s.spread(b_.data() + s.first, work_, f_.data());
      std::fill_n(b_.begin() + s.first, s.count, 0.0);
    }
    if (!any) return;
    for (std::size_t i = 0; i < rows.size(); ++i) eta[i] += f_[rows[i]];
  }

 private:
  const ScanCols* x_ = nullptr;
  std::vector<int> hits_;             // per set: its nonzero coefficients
  std::vector<double> b_, f_, work_;  // per column, per row, scratch
};

}  // namespace

#endif  // ROADRUNNER_HAL_ETA_H
