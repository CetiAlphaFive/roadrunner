// roadrunner -- src/linear.cpp
//
// Design matrices and linear predictors from plain numeric columns, for the
// formula methods and for predict() of the linear models. Every function
// returns NULL when the columns are anything else, and the caller then takes
// the general route through model.frame() and model.matrix().
#include "fpcontract.h"  // first: no fused multiply-add
#include <Rcpp.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <vector>

namespace {

// A plain double or integer vector of length n: no class, no dimensions.
inline bool plain_column(SEXP v, R_xlen_t n) {
  return (TYPEOF(v) == REALSXP || TYPEOF(v) == INTSXP) && !Rf_isObject(v) &&
         Rf_isNull(Rf_getAttrib(v, R_DimSymbol)) && Rf_xlength(v) == n;
}

inline void copy_column(SEXP v, R_xlen_t lo, R_xlen_t m, double* out) {
  if (TYPEOF(v) == REALSXP) {
    std::copy(REAL(v) + lo, REAL(v) + lo + m, out);
  } else {
    const int* p = INTEGER(v) + lo;
    for (R_xlen_t i = 0; i < m; ++i) out[i] = p[i] == NA_INTEGER ? NA_REAL : (double)p[i];
  }
}

const R_xlen_t kBlock = 1024;   // rows worked on together

// eta = b0 + sum_j b[j] * col(j), columns in their order, a block of rows at a
// time. `get(j, lo, m, buf)` returns rows lo to lo + m - 1 of column j. False
// when a value is not finite, as it is when any x is not.
template <class Get>
bool linear_eta(R_xlen_t n, int p, double b0, const double* b, Get get, double* eta) {
  std::vector<double> buf(4 * kBlock);
  bool ok = true;
  for (R_xlen_t lo = 0; lo < n && ok; lo += kBlock) {
    const R_xlen_t m = std::min(kBlock, n - lo);
    double* e = eta + lo;
    std::fill(e, e + m, b0);
    int j = 0;
    for (; j + 4 <= p; j += 4) {
      const double *x0 = get(j, lo, m, buf.data()), *x1 = get(j + 1, lo, m, buf.data() + kBlock),
                   *x2 = get(j + 2, lo, m, buf.data() + 2 * kBlock),
                   *x3 = get(j + 3, lo, m, buf.data() + 3 * kBlock);
      const double c0 = b[j], c1 = b[j + 1], c2 = b[j + 2], c3 = b[j + 3];
      for (R_xlen_t i = 0; i < m; ++i)
        e[i] = (((e[i] + c0 * x0[i]) + c1 * x1[i]) + c2 * x2[i]) + c3 * x3[i];
    }
    for (; j < p; ++j) {
      const double* x0 = get(j, lo, m, buf.data());
      const double c0 = b[j];
      for (R_xlen_t i = 0; i < m; ++i) e[i] += c0 * x0[i];
    }
    double s = 0.0;                                  // 0 when every e is finite, else NaN
    for (R_xlen_t i = 0; i < m; ++i) s += e[i] - e[i];
    ok = s == 0.0;
  }
  return ok;
}

}  // namespace

// The matrix with the columns `cols`, after a column of ones when `intercept`.
// [[Rcpp::export]]
SEXP rr_design_cpp(const Rcpp::List& cols, double nrow, bool intercept) {
  const int p = cols.size(), off = intercept ? 1 : 0;
  const R_xlen_t n = (R_xlen_t)nrow;
  if (n > INT_MAX || p + off == 0) return R_NilValue;
  for (int j = 0; j < p; ++j)
    if (!plain_column(cols[j], n)) return R_NilValue;
  Rcpp::NumericMatrix out(Rcpp::no_init((int)n, p + off));
  double* o = out.begin();
  if (intercept) std::fill(o, o + n, 1.0);
  for (int j = 0; j < p; ++j) copy_column(cols[j], 0, n, o + (R_xlen_t)(j + off) * n);
  return out;
}

// b0 + X b for the columns `cols` (a list) of X; NULL also when a value is
// missing or infinite.
// [[Rcpp::export]]
SEXP rr_eta_cols_cpp(const Rcpp::List& cols, double nrow, const Rcpp::NumericVector& b, double b0) {
  const int p = cols.size();
  const R_xlen_t n = (R_xlen_t)nrow;
  if (n < 1 || b.size() != p) return R_NilValue;
  std::vector<SEXP> col(p);
  for (int j = 0; j < p; ++j) {
    col[j] = cols[j];
    if (!plain_column(col[j], n)) return R_NilValue;
  }
  Rcpp::NumericVector eta(Rcpp::no_init(n));
  const bool ok = linear_eta(n, p, b0, b.begin(),
    [&](int j, R_xlen_t lo, R_xlen_t m, double* buf) -> const double* {
      if (TYPEOF(col[j]) == REALSXP) return REAL(col[j]) + lo;
      copy_column(col[j], lo, m, buf);
      return buf;
    }, eta.begin());
  if (!ok) return R_NilValue;
  return eta;
}

// The same for a numeric matrix.
// [[Rcpp::export]]
SEXP rr_eta_mat_cpp(const Rcpp::NumericMatrix& x, const Rcpp::NumericVector& b, double b0) {
  const R_xlen_t n = x.nrow();
  if (n < 1 || b.size() != x.ncol()) return R_NilValue;
  Rcpp::NumericVector eta(Rcpp::no_init(n));
  const double* px = x.begin();
  const bool ok = linear_eta(n, x.ncol(), b0, b.begin(),
    [&](int j, R_xlen_t lo, R_xlen_t, double*) { return px + (R_xlen_t)j * n + lo; }, eta.begin());
  if (!ok) return R_NilValue;
  return eta;
}
