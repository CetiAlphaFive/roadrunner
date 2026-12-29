// hal.cpp -- basis matrix of the highly adaptive lasso.
//
// A basis function is a set of predictor columns and a knot. Its value at a
// row is the product, over those columns, of
//   order 0:  1 if x >= knot, else 0
//   order 1:  max(x - knot, 0)
// which is `HAL.basis` in dev/lean/hal/HAL/Basis.lean. The matrix is returned
// in compressed column form (slots i, p, x of a dgCMatrix).

#include <Rcpp.h>
#include <RcppParallel.h>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>
#include "rr_fpenv.h"

// [[Rcpp::depends(RcppParallel)]]

namespace {

inline std::uint64_t mix(std::uint64_t h, std::uint64_t v) {
  h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
  return h;
}

std::uint64_t hash_column(const std::vector<int>& rows, const std::vector<double>& vals,
                          bool binary) {
  std::uint64_t h = 1469598103934665603ULL;
  const std::size_t m = rows.size();
  for (std::size_t k = 0; k < m; ++k) {
    h = mix(h, static_cast<std::uint64_t>(rows[k]));
    if (!binary) {
      std::uint64_t b;
      std::memcpy(&b, &vals[k], sizeof b);
      h = mix(h, b);
    }
  }
  return h;
}

}  // namespace

#include "hal_basis.h"

// x      n x p matrix of predictors (already shifted and scaled).
// cols   one integer vector per coordinate set (1-based columns of x).
// knots  one matrix per coordinate set, a knot per row.
// order  0 or 1.
// reduce drop columns that are all zero, columns that are constant 1 (order 0)
//        and columns identical to an earlier one. FALSE when predicting.
// nthreads  the result is the same for any number (src/hal_basis.h).
// [[Rcpp::export]]
Rcpp::List hal_design_cpp(const Rcpp::NumericMatrix& x, const Rcpp::List& cols,
                          const Rcpp::List& knots, int order, bool reduce,
                          int nthreads = 1) {
  if (nthreads > 1) return hal_design_threads(x, cols, knots, order, reduce, nthreads);
  const int n = x.nrow();
  const bool binary = order == 0;
  const R_xlen_t nset = cols.size();

  std::vector<int> out_i;
  std::vector<double> out_x;
  std::vector<double> out_p(1, 0.0);
  std::vector<int> out_set, out_knot;
  // hash of a kept column -> index of the kept columns with that hash
  std::unordered_map<std::uint64_t, std::vector<std::size_t>> seen;

  std::vector<int> rows;
  std::vector<double> vals;
  rows.reserve(n);
  vals.reserve(n);

  for (R_xlen_t t = 0; t < nset; ++t) {
    Rcpp::IntegerVector cs = cols[t];
    Rcpp::NumericMatrix U = knots[t];
    const int d = cs.size();
    const int m = U.nrow();
    if (U.ncol() != d) Rcpp::stop("hal: a knot matrix has the wrong number of columns.");
    for (int r = 0; r < m; ++r) {
      rows.clear();
      vals.clear();
      {
        const double* xc = &x(0, cs[0] - 1);
        const double u = U(r, 0);
        if (binary) {
          for (int i = 0; i < n; ++i)
            if (xc[i] >= u) { rows.push_back(i); vals.push_back(1.0); }
        } else {
          for (int i = 0; i < n; ++i)
            if (xc[i] > u) { rows.push_back(i); vals.push_back(xc[i] - u); }
        }
      }
      for (int c = 1; c < d && !rows.empty(); ++c) {
        const double* xc = &x(0, cs[c] - 1);
        const double u = U(r, c);
        std::size_t w = 0;
        const std::size_t len = rows.size();
        if (binary) {
          for (std::size_t k = 0; k < len; ++k)
            if (xc[rows[k]] >= u) rows[w++] = rows[k];
        } else {
          for (std::size_t k = 0; k < len; ++k) {
            const double v = xc[rows[k]];
            if (v > u) { rows[w] = rows[k]; vals[w] = vals[k] * (v - u); ++w; }
          }
        }
        rows.resize(w);
        vals.resize(w);
      }
      if (reduce) {
        if (rows.empty()) continue;
        if (binary && static_cast<int>(rows.size()) == n) continue;
        const std::uint64_t h = hash_column(rows, vals, binary);
        std::vector<std::size_t>& bucket = seen[h];
        bool dup = false;
        for (std::size_t b : bucket) {
          const std::size_t lo = static_cast<std::size_t>(out_p[b]);
          const std::size_t len = static_cast<std::size_t>(out_p[b + 1]) - lo;
          if (len != rows.size()) continue;
          if (std::memcmp(&out_i[lo], rows.data(), len * sizeof(int)) != 0) continue;
          if (!binary) {
            bool same = true;
            for (std::size_t k = 0; k < len && same; ++k) same = out_x[lo + k] == vals[k];
            if (!same) continue;
          }
          dup = true;
          break;
        }
        if (dup) continue;
        bucket.push_back(out_set.size());
      }
      out_i.insert(out_i.end(), rows.begin(), rows.end());
      out_x.insert(out_x.end(), vals.begin(), vals.end());
      out_p.push_back(static_cast<double>(out_i.size()));
      out_set.push_back(static_cast<int>(t) + 1);
      out_knot.push_back(r + 1);
    }
    if ((t & 15) == 0) Rcpp::checkUserInterrupt();
  }
  return Rcpp::List::create(
    Rcpp::Named("i") = Rcpp::wrap(out_i),
    Rcpp::Named("p") = Rcpp::wrap(out_p),
    Rcpp::Named("x") = Rcpp::wrap(out_x),
    Rcpp::Named("set") = Rcpp::wrap(out_set),
    Rcpp::Named("knot") = Rcpp::wrap(out_knot),
    Rcpp::Named("n") = n);
}

// The same matrix, dense.
// [[Rcpp::export]]
Rcpp::NumericMatrix hal_dense_cpp(const Rcpp::IntegerVector& i, const Rcpp::NumericVector& p,
                                  const Rcpp::NumericVector& x, int n, int nthreads = 1) {
  if (nthreads > 1) return hal_dense_threads(i, p, x, n, nthreads);
  const R_xlen_t nc = p.size() - 1;
  Rcpp::NumericMatrix out(n, nc);
  for (R_xlen_t j = 0; j < nc; ++j) {
    double* col = &out(0, j);
    const R_xlen_t hi = static_cast<R_xlen_t>(p[j + 1]);
    for (R_xlen_t k = static_cast<R_xlen_t>(p[j]); k < hi; ++k) col[i[k]] = x[k];
  }
  return out;
}
