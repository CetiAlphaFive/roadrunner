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
// the sets it forms, and the fit, are those of the dense scan bit for bit. The
// columns of a coordinate set are estimated together (hal_sums.h) where that
// takes fewer operations than its nonzero cells. One copy of the columns serves
// all the paths of a fit.
#ifndef ROADRUNNER_HAL_SCAN_H
#define ROADRUNNER_HAL_SCAN_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include <Rcpp.h>

#include "hal_check.h"
#include "hal_sums.h"

namespace {

// The nonzero cells of a dense n x p design, column by column.
struct ScanCols {
  int n = 0;
  const double* ptr = nullptr;     // p + 1 offsets
  const double* val = nullptr;     // null: every nonzero cell is one
  const int* row = nullptr;        // 0-based
  std::vector<std::uint16_t> row16;  // the same rows, when they fit
  std::vector<double> big;         // largest absolute value of each column
  std::vector<HalSet> sets;        // the coordinate sets that are summed together
  std::vector<int> set_of;         // per column: its place in `sets`, or -1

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
    set_of.assign(p, -1);
  }

  // The next coordinate set, whose columns start at `first`: see HalSet::setup.
  void add_set(const double* x, int px, const int* cols, int d, const double* knots, int m,
               bool ramp, int first) {
    HalSet s;
    if (!s.setup(x, n, px, cols, d, knots, m, ramp, first)) return;
    if (!(s.cost() < static_cast<double>(from(first + m) - from(first)))) return;
    std::fill_n(set_of.begin() + first, m, static_cast<int>(sets.size()));
    sets.push_back(std::move(s));
  }

  std::size_t from(int j) const { return static_cast<std::size_t>(ptr[j]); }

  // out[place[i]] = x[i, j] for the nonzero cells of column j.
  void scatter(int j, const int* place, double* out) const {
    const std::size_t hi = from(j + 1);
    for (std::size_t k = from(j); k < hi; ++k)
      out[place[row16.empty() ? row[k] : row16[k]]] = val ? val[k] : 1.0;
  }

  // The operations of X'q for every column, in units of one nonzero cell.
  double cost() const {
    double c = 0.0;
    for (const HalSet& s : sets) c += s.cost();
    for (std::size_t j = 0; j < set_of.size(); ++j)
      if (set_of[j] < 0) c += static_cast<double>(from(static_cast<int>(j) + 1) - from(static_cast<int>(j)));
    return c;
  }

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
    size_ = size;
    done_.assign(x.sets.size(), 0);
    if (!x.sets.empty()) sums_.resize(x.set_of.size());
  }

  // Column j of the design, centred and scaled: the estimate, and a bound on
  // its distance from the dense kernel's value (NaN or infinite when q is).
  double estimate(int j, double centre, double scale, double& bound) {
    double unit = unit_, tiny = tiny_, xq;
    const int t = x_->set_of[j];
    if (t < 0) {
      xq = x_->dot(j, q_.data());
    } else {
      const HalSet& s = x_->sets[t];
      if (!done_[t]) {
        s.sums(q_.data(), work_, sums_.data() + s.first);
        done_[t] = 1;
      }
      xq = sums_[j];
      // the sums over a set take up to 1.5 steps + 8 roundings more than n
      unit += 4.0 * s.steps * DBL_EPSILON * size_;
      tiny *= s.span * (1.0 + s.steps);
    }
    bound = unit * ((x_->big[j] + std::fabs(centre)) / scale) + tiny * (1.0 + 1.0 / scale);
    return (xq - centre * sum_) / scale;
  }

 private:
  const ScanCols* x_ = nullptr;
  std::vector<double> q_;
  double sum_ = 0.0, size_ = 0.0, unit_ = 0.0, tiny_ = 0.0;
  std::vector<char> done_;           // per set: its part of sums_ is for this q
  std::vector<double> sums_, work_;  // X'q of the columns in sets, scratch
};

// The coordinate sets of the columns of `scan`, from the attribute hal() gives
// its design: the predictors, and per set its predictors, its knots (a column
// each, in order) and the order of the basis. Nothing is added when the
// attribute does not have that form, and no set that is not in the design h.
inline void hal_scan_sets(ScanCols& scan, SEXP a, const double* h, int n, int p) {
  if (TYPEOF(a) != VECSXP || Rf_length(a) != 4) return;
  const SEXP x = VECTOR_ELT(a, 0), cols = VECTOR_ELT(a, 1), knots = VECTOR_ELT(a, 2),
             order = VECTOR_ELT(a, 3);
  if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) || Rf_nrows(x) != n || TYPEOF(cols) != VECSXP ||
      TYPEOF(knots) != VECSXP || Rf_xlength(cols) != Rf_xlength(knots) ||
      TYPEOF(order) != INTSXP || Rf_length(order) != 1)
    return;
  const R_xlen_t ns = Rf_xlength(cols);
  double total = 0.0;
  for (R_xlen_t t = 0; t < ns; ++t) {
    const SEXP c = VECTOR_ELT(cols, t), u = VECTOR_ELT(knots, t);
    if (TYPEOF(c) != INTSXP || TYPEOF(u) != REALSXP || !Rf_isMatrix(u) ||
        Rf_ncols(u) != Rf_length(c))
      return;
    total += Rf_nrows(u);
  }
  if (total != p) return;
  int first = 0;
  for (R_xlen_t t = 0; t < ns; ++t) {
    const SEXP c = VECTOR_ELT(cols, t), u = VECTOR_ELT(knots, t);
    const bool ramp = INTEGER(order)[0] != 0;
    if (hal_set_matches(h + static_cast<std::size_t>(first) * n, REAL(x), n, Rf_ncols(x),
                        INTEGER(c), Rf_length(c), REAL(u), Rf_nrows(u), ramp))
      scan.add_set(REAL(x), Rf_ncols(x), INTEGER(c), Rf_length(c), REAL(u), Rf_nrows(u), ramp,
                   first);
    first += Rf_nrows(u);
  }
}

}  // namespace

#endif
