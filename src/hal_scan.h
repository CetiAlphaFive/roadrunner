// src/hal_scan.h
//
// The KKT scan of hal(): X'q on the compressed columns of its basis.
//
// Between solves the path fitter (enet_path.h) only compares the gradient of a
// column outside the ever-active set with two cuts: the strong rule's and the
// penalty. Most cells of a hal() basis are zero, so an estimate of the gradient
// from the nonzero cells, with a bound on its distance from the value of the
// dense kernel, settles nearly every comparison and reads far less memory. The
// fitter calls the dense kernel for the columns the bound leaves undecided, so
// the sets it forms, and the fit, are those of the dense scan bit for bit. One
// copy of the columns serves all the paths of a fit.
#ifndef ROADRUNNER_HAL_SCAN_H
#define ROADRUNNER_HAL_SCAN_H

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

// The nonzero cells of a dense n x p design, column by column.
struct ScanCols {
  int n = 0;
  const double* ptr = nullptr;     // p + 1 offsets
  const double* val = nullptr;     // null: every nonzero cell is one
  const int* row = nullptr;        // 0-based
  std::vector<std::uint16_t> row16;  // the same rows, when they fit
  std::vector<double> big;         // largest absolute value of each column

  void setup(int n_, int p, const double* ptr_, const int* row_, const double* val_) {
    n = n_;
    ptr = ptr_;
    row = row_;
    big.assign(p, 0.0);
    bool ones = true;
    for (int j = 0; j < p; ++j) {
      double b = 0.0;
      for (std::size_t k = from(j); k < from(j + 1); ++k) {
        const double a = std::fabs(val_[k]);
        if (a > b) b = a;
        ones = ones && val_[k] == 1.0;
      }
      big[j] = b;
    }
    val = ones ? nullptr : val_;
    if (n <= 65536) row16.assign(row, row + from(p));
  }

  std::size_t from(int j) const { return static_cast<std::size_t>(ptr[j]); }

  double dot(int j, const double* q) const {
    const std::size_t lo = from(j), len = from(j + 1) - lo;
    if (!row16.empty()) return dot(row16.data() + lo, val ? val + lo : nullptr, len, q);
    return dot(row + lo, val ? val + lo : nullptr, len, q);
  }

 private:
  // Four running sums, so that an addition need not wait for the one before.
  template <class Index>
  static double dot(const Index* r, const double* v, std::size_t len, const double* q) {
    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
    std::size_t k = 0;
    if (v == nullptr) {
      for (; k + 3 < len; k += 4) {
        a0 += q[r[k]];
        a1 += q[r[k + 1]];
        a2 += q[r[k + 2]];
        a3 += q[r[k + 3]];
      }
      for (; k < len; ++k) a0 += q[r[k]];
    } else {
      for (; k + 3 < len; k += 4) {
        a0 += v[k] * q[r[k]];
        a1 += v[k + 1] * q[r[k + 1]];
        a2 += v[k + 2] * q[r[k + 2]];
        a3 += v[k + 3] * q[r[k + 3]];
      }
      for (; k < len; ++k) a0 += v[k] * q[r[k]];
    }
    return (a0 + a1) + (a2 + a3);
  }
};

// The estimates of one path at one residual.
class HalScan {
 public:
  // The residual q of the n rows `rows` of the design, zero on the others.
  void load(const ScanCols& x, const double* q, const std::vector<int>& rows) {
    x_ = &x;
    q_.assign(x.n, 0.0);
    double s = 0.0, size = 0.0;
    const std::size_t n = rows.size();
    for (std::size_t i = 0; i < n; ++i) {
      q_[rows[i]] = q[i];
      s += q[i];
      size += std::fabs(q[i]);
    }
    sum_ = s;
    // With u = DBL_EPSILON / 2 and B = (largest |x| + |centre|) / scale, the
    // dense dot product is within (n + 5) u B sum|q| of the exact one, its
    // cells being rounded themselves, and so is the estimate. The bound is
    // four times the sum of the two; the last term is for underflow.
    unit_ = 4.0 * (static_cast<double>(n) + 8.0) * DBL_EPSILON * size;
    tiny_ = 4.0 * (static_cast<double>(n) + 8.0) * DBL_MIN;
  }

  // Column j of the design, centred and scaled: the estimate, and a bound on
  // its distance from the dense kernel's value (NaN or infinite when q is).
  double estimate(int j, double centre, double scale, double& bound) const {
    bound = unit_ * ((x_->big[j] + std::fabs(centre)) / scale) + tiny_ * (1.0 + 1.0 / scale);
    return (x_->dot(j, q_.data()) - centre * sum_) / scale;
  }

 private:
  const ScanCols* x_ = nullptr;
  std::vector<double> q_;
  double sum_ = 0.0, unit_ = 0.0, tiny_ = 0.0;
};

}  // namespace

#endif
