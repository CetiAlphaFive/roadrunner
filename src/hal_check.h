// src/hal_check.h
//
// Whether the attributes that hal() puts on its design describe that design.
//
// The path fitter reads the cells and the coordinate sets in place of the dense
// columns, so attributes left on a matrix that has changed would give a wrong
// fit. All offsets and row numbers are checked, and the values of some columns.
#ifndef ROADRUNNER_HAL_CHECK_H
#define ROADRUNNER_HAL_CHECK_H

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace {

// x: the dense n x p design; ptr, row, val: the cells by column, `len` of them.
inline bool hal_cells_match(const double* x, int n, int p, const double* ptr, const int* row,
                            const double* val, double len) {
  if (ptr[0] != 0.0 || ptr[p] != len) return false;
  for (int j = 0; j < p; ++j)
    if (!(ptr[j + 1] >= ptr[j]) || ptr[j] != std::floor(ptr[j])) return false;
  const std::size_t m = static_cast<std::size_t>(len);
  int lo = 0, hi = 0;
  for (std::size_t k = 0; k < m; ++k) {
    lo = std::min(lo, row[k]);
    hi = std::max(hi, row[k]);
  }
  if (lo < 0 || hi >= n) return false;
  const int step = std::max(1, (p - 1) / 31);  // about 32 columns, the last one too
  for (int j = p - 1; j >= 0; j -= step) {
    const double* xj = x + static_cast<std::size_t>(j) * n;
    std::size_t k = static_cast<std::size_t>(ptr[j]);
    const std::size_t end = static_cast<std::size_t>(ptr[j + 1]);
    for (int i = 0; i < n; ++i) {
      const bool cell = k < end && row[k] == i;
      if (xj[i] != (cell ? val[k] : 0.0)) return false;
      k += cell;
    }
    if (k != end) return false;
  }
  return true;
}

// h: the first dense column of a coordinate set; z: the predictors, n x pz; the
// other arguments as in HalSet::setup (hal_sums.h). Checks three of its columns.
inline bool hal_set_matches(const double* h, const double* z, int n, int pz, const int* cols, int d,
                            const double* knots, int m, bool ramp) {
  for (int c = 0; c < d; ++c) if (cols[c] < 1 || cols[c] > pz) return false;
  if (m < 1) return true;
  for (const int r : {0, m / 2, m - 1}) {
    const double* hr = h + static_cast<std::size_t>(r) * n;
    for (int i = 0; i < n; ++i) {
      double v = 1.0;
      for (int c = 0; c < d; ++c) {
        const double a = z[static_cast<std::size_t>(cols[c] - 1) * n + i] -
          knots[static_cast<std::size_t>(c) * m + r];
        v *= ramp ? std::max(a, 0.0) : (a >= 0.0 ? 1.0 : 0.0);
      }
      if (!(std::fabs(hr[i] - v) <= 1e-12 * std::fabs(v))) return false;
    }
  }
  return true;
}

}  // namespace

#endif  // ROADRUNNER_HAL_CHECK_H
