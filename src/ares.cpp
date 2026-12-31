// ares — Fast Multivariate Adaptive Regression Splines (C++ engine)
// Author: Jack Trametta <jtrametta@gmail.com>
// License: GPL-3
// References:
//   Friedman (1991), "Multivariate Adaptive Regression Splines",
//   Annals of Statistics 19(1):1-67.
//   Friedman (1993), "Fast MARS", Stanford TR-LCS-110 (priority cache).
//
// File layout (roughly top to bottom):
//   1. ares::ares helpers   -- safe_div, auto_minspan/endspan, hinge eval,
//                              build_term_column, ols_qr.
//   2. KnotScanner          -- per-(parent, var) joint-hinge scoring via
//                              Friedman fast-LS prefix sums, kept between steps.
//   3. ForwardWorker        -- RcppParallel::Worker dispatching the
//                              KnotScanner across (parent, var) pairs.
//   4. QR / downdate helpers -- householder_qr_R, qr_downdate_col,
//                              chol_diag_inverse (backward subset path).
//   5. mars_fit_cpp         -- main Rcpp entry: forward + backward,
//                              incremental Q maintenance, fast-MARS cache,
//                              optional force_size / return_path for the
//                              R-side CV pruning orchestrator.
//   6. mars_basis_cpp       -- basis builder used by predict().
//   7. mars_backward_only_cpp -- backward replay used by the shared
//                                 forward-pass tuning path.
//
// Invariants:
//   - Determinism: at a fixed seed.cv (or no RNG), fits are byte-identical
//     across nthreads. The forward Q/QR/Qty state is maintained in a
//     single serial thread; per-pair scoring is parallel but each pair's
//     output goes into its own slot.
//   - Rank-deficient columns are rejected at qr_append_col time so the
//     maintained R has no zero diagonals; backward downdate can read it
//     directly.

// [[Rcpp::depends(RcppParallel)]]
// [[Rcpp::plugins(cpp17)]]

#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>
#include <numeric>


using namespace Rcpp;

namespace ares {

// ----- Helpers ----------------------------------------------------------------

inline double safe_div(double a, double b, double eps = 1e-300) {
  return std::fabs(b) < eps ? 0.0 : a / b;
}

// Auto minspan / endspan (Friedman 1991 / earth conventions)
static int auto_minspan(int p, int n) {
  if (p <= 0) p = 1;
  if (n <= 0) return 1;
  double v = -std::log2(-(1.0 / (double(p) * double(n))) * std::log(1.0 - 0.05)) / 2.5;
  int ms = int(std::floor(v));
  if (ms < 1) ms = 1;
  return ms;
}

static int auto_endspan(int p) {
  if (p <= 0) p = 1;
  double v = std::floor(3.0 - std::log2(0.05 / double(p)));
  int es = int(v);
  if (es < 1) es = 1;
  return es;
}

// Hinge function h(s, x, t) = max(0, s*(x - t))
inline double hinge(int s, double x, double t) {
  double v = (s == 1) ? (x - t) : (t - x);
  return v > 0.0 ? v : 0.0;
}

// Build basis column for a single term given dirs/cuts row and selected x
static void build_term_column(const double* x, int n, int p,
                              const int* dirs_row, const double* cuts_row,
                              double* out) {
  for (int i = 0; i < n; ++i) out[i] = 1.0;
  for (int j = 0; j < p; ++j) {
    int d = dirs_row[j];
    if (d == 0) continue;
    double t = cuts_row[j];
    if (d == 2) {
      // `t` is 0 unless the column was centred (see `Units`).
      if (t == 0.0) {
        for (int i = 0; i < n; ++i) out[i] *= x[i + size_t(j) * n];
      } else {
        for (int i = 0; i < n; ++i) out[i] *= x[i + size_t(j) * n] - t;
      }
    } else {
      int s = d;
      for (int i = 0; i < n; ++i) {
        double v = (s == 1) ? (x[i + size_t(j) * n] - t) : (t - x[i + size_t(j) * n]);
        out[i] *= (v > 0.0 ? v : 0.0);
      }
    }
  }
}

// ----- Units of the data ------------------------------------------------------
// The search uses absolute tolerances and running sums of x and x^2, so a
// column in extreme units (metres as 1e-9, seconds since 1970) used to lose
// its signal to rounding. Such columns are shifted and rescaled on the way in,
// and knots, coefficients, RSS and GCV are put back on the way out, so the
// caller only ever sees the original units. MARS is equivariant to the
// rescaling, and to the shift as far as hinges go: the knots move along. It
// is not equivariant to the shift for a linear term (Auto.linpreds) inside an
// interaction: a linear term is the column measured from 0, so its products
// with other terms, and the rows where it is zero (which the knot scan leaves
// out when the term is a parent), depend on the origin. With auto.linpreds
// and degree >= 2 the fit therefore depends on the origin of a predictor in
// general (as in earth), and for a column centred here the linear term is the
// column measured from `shift`, which is what `cuts` reports for it. Columns
// in ordinary units are left alone (shift 0, scale 1), which keeps their fits
// bit-identical. Scales are powers of two and shifts are near the data, so a
// knot maps back to exactly the data value it came from.
struct Units {
  std::vector<double> shift, scale;   // per column of x
  double y_shift = 0.0, y_scale = 1.0;
  bool any = false;

  static void one(const double* v, int n, double& c, double& s) {
    c = 0.0; s = 1.0;
    double m = 0.0;
    for (int i = 0; i < n; ++i) m += v[i] / n;
    if (!std::isfinite(m)) return;
    double d = 0.0;                   // largest distance from the mean
    for (int i = 0; i < n; ++i) d = std::max(d, std::fabs(v[i] - m));
    if (!(d > 0.0) || !std::isfinite(d)) return;
    if (std::fabs(m) > 1e4 * d) c = m;
    if (d < 1e-3 || d > 1e6) s = std::ldexp(1.0, std::ilogb(d));
  }

  Units(const NumericMatrix& x, const NumericVector& y)
    : shift(x.ncol(), 0.0), scale(x.ncol(), 1.0) {
    int n = x.nrow();
    for (int j = 0; j < x.ncol(); ++j) {
      one(&x(0, 0) + size_t(j) * n, n, shift[j], scale[j]);
      if (shift[j] != 0.0 || scale[j] != 1.0) any = true;
    }
    one(&y[0], n, y_shift, y_scale);
    if (y_shift != 0.0 || y_scale != 1.0) any = true;
  }

  double x_in(double v, int j) const { return (v - shift[j]) / scale[j]; }
  double x_out(double v, int j) const { return v * scale[j] + shift[j]; }
  double y_in(double v) const { return (v - y_shift) / y_scale; }
  double ss_out(double v) const { return v * y_scale * y_scale; }

  // Factor that takes a basis column back to the original units.
  double term(const int* dirs_row) const {
    double f = 1.0;
    for (size_t j = 0; j < scale.size(); ++j)
      if (dirs_row[j] != 0) f *= scale[j];
    return f;
  }

  // Coefficients of the terms `set` (0-based rows of dirs), in place.
  void coefs_out(std::vector<double>& beta, const std::vector<int>& set,
                 const std::vector<int>& dirs) const {
    if (!any) return;
    size_t p = scale.size();
    for (size_t k = 0; k < beta.size(); ++k) {
      beta[k] = beta[k] * y_scale / term(&dirs[size_t(set[k]) * p]);
      if (set[k] == 0) beta[k] += y_shift;
    }
  }
};

// s[c] = sum_i v[i] A_c[i] for the K columns A_c = A + c * ld. Every sum takes
// its terms in the order of i, as a loop of its own would; side by side they do
// not wait for each other's additions.
template <int K>
inline void dots_block(const double* A, std::size_t ld, const double* v, int n, double* s) {
  double t[K];
  for (int c = 0; c < K; ++c) t[c] = 0.0;
  for (int i = 0; i < n; ++i) {
    const double vi = v[i];
    for (int c = 0; c < K; ++c) t[c] += vi * A[c * ld + i];
  }
  for (int c = 0; c < K; ++c) s[c] = t[c];
}
inline void dots(const double* A, std::size_t ld, int k, const double* v, int n, double* s) {
  int c = 0;
  for (; c + 8 <= k; c += 8) dots_block<8>(A + c * ld, ld, v, n, s + c);
  if (c + 4 <= k) { dots_block<4>(A + c * ld, ld, v, n, s + c); c += 4; }
  if (c + 2 <= k) { dots_block<2>(A + c * ld, ld, v, n, s + c); c += 2; }
  if (c < k) dots_block<1>(A + c * ld, ld, v, n, s + c);
}

// OLS least squares via QR (LAPACK dgels-style via Eigen-free hand-rolled QR using
// Householder reflections). For modest M, plain QR is fine and avoids extra deps.
// Returns RSS; fills beta (length M).
static double ols_qr(const double* B, int n, int M, const double* y,
                     std::vector<double>& beta, std::vector<double>& fitted) {
  // Copy B into a column-major working array A(n x M) and y into b
  std::vector<double> A(size_t(n) * M);
  for (int j = 0; j < M; ++j)
    for (int i = 0; i < n; ++i)
      A[i + size_t(j)*n] = B[i + size_t(j)*n];
  std::vector<double> b(y, y + n);

  // Householder QR with column pivoting — for simplicity, no pivoting (rank check via tiny diag)
  std::vector<double> tau(M, 0.0);
  for (int k = 0; k < M; ++k) {
    // Householder vector for column k below diagonal
    double norm_x = 0.0;
    for (int i = k; i < n; ++i) norm_x += A[i + size_t(k)*n] * A[i + size_t(k)*n];
    norm_x = std::sqrt(norm_x);
    if (norm_x == 0.0) { tau[k] = 0.0; continue; }
    double sign = A[k + size_t(k)*n] >= 0 ? 1.0 : -1.0;
    double alpha = -sign * norm_x;
    A[k + size_t(k)*n] -= alpha;
    double v_norm_sq = 0.0;
    for (int i = k; i < n; ++i) v_norm_sq += A[i + size_t(k)*n] * A[i + size_t(k)*n];
    if (v_norm_sq == 0.0) { tau[k] = 0.0; continue; }
    tau[k] = 2.0 / v_norm_sq;
    // Apply Householder to remaining columns
    for (int j = k + 1; j < M; ++j) {
      double dot = 0.0;
      for (int i = k; i < n; ++i) dot += A[i + size_t(k)*n] * A[i + size_t(j)*n];
      dot *= tau[k];
      for (int i = k; i < n; ++i) A[i + size_t(j)*n] -= dot * A[i + size_t(k)*n];
    }
    // Apply to b
    double dot_b = 0.0;
    for (int i = k; i < n; ++i) dot_b += A[i + size_t(k)*n] * b[i];
    dot_b *= tau[k];
    for (int i = k; i < n; ++i) b[i] -= dot_b * A[i + size_t(k)*n];
    // Restore A(k,k) = alpha (but we use the diag of R we just computed)
    A[k + size_t(k)*n] = alpha;
  }
  // Back-substitute: R beta = b[0:M]
  beta.assign(M, 0.0);
  for (int k = M - 1; k >= 0; --k) {
    double sum = b[k];
    for (int j = k + 1; j < M; ++j) sum -= A[k + size_t(j)*n] * beta[j];
    double dkk = A[k + size_t(k)*n];
    if (std::fabs(dkk) < 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + std::fabs(sum))) {
      beta[k] = 0.0;       // rank-deficient; pseudo-zero
    } else {
      beta[k] = sum / dkk;
    }
  }
  // Compute fitted = B beta (n vector) and rss
  fitted.assign(n, 0.0);
  for (int j = 0; j < M; ++j) {
    double bj = beta[j];
    if (bj == 0.0) continue;
    for (int i = 0; i < n; ++i) fitted[i] += bj * B[i + size_t(j)*n];
  }
  double rss = 0.0;
  for (int i = 0; i < n; ++i) {
    double r = y[i] - fitted[i];
    rss += r * r;
  }
  return rss;
}

// A column counts as in the span of the basis when at most this share of its
// squared norm is outside it.
static const double kSpanTol = 1e-10;

// ----- Forward-pass parallel worker ------------------------------------------
struct Candidate {
  double rss_red = -1.0;        // RSS reduction (larger is better)
  int parent     = -1;
  int var        = -1;
  double cut     =  0.0;
  bool is_boundary = false;     // best knot was at the leftmost or rightmost
                                // eligible position — Auto.linpreds substitutes
                                // a linear basis here.
};

// Ties. Candidates whose scores are equal in exact arithmetic (the same
// predictor in two units, every knot of a response that is exactly linear)
// come out of the scan differing in their last digits, so comparing the
// scores as they are let rounding pick the winner. A score therefore counts
// as tied with the largest one when it is within a relative tolerance of it,
// and the choice among tied candidates is by rule. It is made in two stages:
//   1. within a (parent, var): the smallest knot whose score is within
//      kKnotTieTol of the largest score of that pair;
//   2. among these, one per (parent, var): of those whose score is within
//      kTieTol of the largest, the one `preferred()`: smallest var, then
//      smallest cut, then smallest parent. (That order empirically aligns with
//      earth on Friedman-1 benchmark seeds; it deviates from Friedman 1991's
//      literal first-found ordering, which would put parent ahead of var.)
// Each stage is "largest score first, then the first in the rule's order
// within the band of it", so it does not depend on the order in which the
// candidates were scored (or on the number of threads), and the chosen score
// is at least (1 - kTieTol)(1 - kKnotTieTol) times the best one.
// The sizes: rounding moves the scores of the same predictor in two units by
// up to a few 1e-7 of their size (the running sums see different magnitudes),
// while unrelated (parent, var) are almost never within 1e-6 of each other.
// Neighbouring knots of one predictor, however, have nearly equal scores by
// nature (a gap of 1e-6 is common once n is in the thousands), and their
// exact ties (a response the model fits exactly) come out within 1e-10, so
// the band for knots is much narrower.
static const double kTieTol     = 1e-6;
static const double kKnotTieTol = 1e-9;

// Lowest score that is tied with the largest score `mx`.
inline double tie_floor(double mx, double tol) { return mx - tol * std::fabs(mx); }

// A response fitted exactly. Once the model reproduces the response the
// residual sum of squares is rounding error (measured: below 1e-17 of the
// total sum of squares about the mean, and below 1e-15 with the rounding of a
// response whose mean is a million standard deviations from 0), and tests of
// it against zero were decided by
// rounding: the forward pass added one more pair that "improved" 1e-28 to
// 1e-30, and the backward pass chose among the exactly fitted sizes by GCV
// values that differed in rounding only. A sum of squares therefore counts as
// zero when it is at most kExactTol times the total sum of squares:
//   - the forward pass stops when the residual sum of squares is that small,
//     and a candidate whose reduction is that small is no improvement;
//   - of the sizes of the backward pass whose residual sum of squares is that
//     small the smallest is returned (same fit, fewer terms); when there is
//     none the choice is by GCV as before.
// The smallest residual sum of squares with structure left in it was 6e-13
// of the total in the same measurements, and 1e-6 on data with noise.
static const double kExactTol = 1e-14;

// The smallest size (number of terms, 1-based) within `cap` that fits the
// response exactly and has a finite GCV; 0 when there is none.
// rss[m - 1] is the residual sum of squares of size m, rss[0] the total one.
inline int exact_fit_size(const std::vector<double>& rss, int cap, int n,
                          double penalty) {
  if (rss.empty() || !std::isfinite(rss[0])) return 0;
  const double floor = kExactTol * rss[0];
  for (int m = 1; m <= cap && m <= (int)rss.size(); ++m) {
    double C = double(m) + penalty * (double(m) - 1.0) / 2.0;
    if (1.0 - C / double(n) <= 0.0) continue;
    if (std::isfinite(rss[m - 1]) && rss[m - 1] <= floor) return m;
  }
  return 0;
}

// The choice among tied candidates: smallest var, then cut, then parent.
inline bool preferred(const Candidate& a, const Candidate& b) {
  if (a.var     != b.var    ) return a.var     < b.var;
  if (a.cut     != b.cut    ) return a.cut     < b.cut;
  return a.parent < b.parent;
}

// For a single (parent, var) pair, scan all eligible knots and compute the best
// RSS reduction from adding the *pair* of hinges (h+, h-) multiplied by the
// parent column.
//
// Friedman fast-LS scoring (1991, §3.5): instead of recomputing
// (Q' h+, Q' h-, ||h+||^2, ||h-||^2, h+ . r, h- . r) at O(n·Mq) per knot, we
// maintain prefix sums over the eligible rows sorted ascending by x_j and
// derive each per-knot quantity as a closed-form combination of those sums in
// O(Mq) per knot. Total cost per (parent, var) pair drops from O(K·n·Mq) to
// O((n + K)·Mq), where K is the number of candidate knots.
//
// Identities (with low-side L = rows with x_i < t, high-side H = rows with x_i > t):
//   h+(i)·r_i summed over H = (sum_{H} p_i x_i r_i) - t · (sum_{H} p_i r_i)
//   h-(i)·r_i summed over L = t · (sum_{L} p_i r_i) - (sum_{L} p_i x_i r_i)
//   ||h+||^2 = sum_{H} p_i^2 x_i^2 - 2t · sum_{H} p_i^2 x_i + t^2 · sum_{H} p_i^2
//   ||h-||^2 = t^2 · sum_{L} p_i^2 - 2t · sum_{L} p_i^2 x_i + sum_{L} p_i^2 x_i^2
//   (Q' h+)_q = sum_{H} Q_{i,q} p_i x_i - t · sum_{H} Q_{i,q} p_i
//   (Q' h-)_q = t · sum_{L} Q_{i,q} p_i - sum_{L} Q_{i,q} p_i x_i
// All "sum_{H}" expressions are reconstructed as Total - sum_{L} - row_k.
//
// What a forward step has to add. The rows of a pair, their order, the knots
// and the columns of Q found so far are the same in every step; a step brings
// a new residual and one or two new columns of Q. The scanner therefore keeps
// for every pair, per knot, the three sums over q that the score needs,
//   ||h+||^2 - sum_q (Q'h+)_q^2,  ||h-||^2 - sum_q (Q'h-)_q^2,
//   - sum_q (Q'h+)_q (Q'h-)_q,
// and brings them up to date with the new columns only: O(n * new columns)
// for a rescored pair instead of O(n * Mq). The terms enter in the order of q,
// so the sums are the same bits as when they are formed from the start.
struct PairState {
  std::vector<int> idx;         // eligible rows (parent != 0) in the order of x_j
  std::vector<int> knot_pos;    // positions in idx of the candidate knots
  std::vector<double> cp_n2, cm_n2;            // ||h+||^2, ||h-||^2 per knot
  std::vector<double> cp_perp, cm_perp, cpm;   // the three sums above
  double x0 = 0.0, tiny = 0.0;
  int q_done = 0;               // columns of Q in the sums
  bool ready = false, none = false;            // none: no candidate knot
  std::size_t bytes() const {
    return idx.capacity() * sizeof(int) + knot_pos.capacity() * sizeof(int) +
           5 * knot_pos.size() * sizeof(double);
  }
};

struct KnotScanner {
  // inputs
  const double* parent_col;     // n
  const double* xj;             // n
  const double* resid;          // n  (current residual: y - B beta, already orthogonal to span(Q))
  const double* QT;             // n x QT_stride, row-major over q: QT[r*QT_stride + q] is Q[r,q]
  const int* var_sort;          // length-n permutation of rows sorted by xj (ascending).
                                // Built once per variable (amortises across all
                                // parents sharing this variable). Filter to parent's support is O(n).
  int n;
  int Mq;                       // number of valid Q-cols to scan (cols 0..Mq-1)
  int QT_stride;                // stride between row r and r+1 in QT (>= Mq)
  int minspan_user;             // user override; <=0 means auto via Friedman eq. 43 with N_m = n_eli
  int endspan;
  int p_pred;                   // total #predictors (used in auto_minspan formula)
  // Scratch owned by the caller (ForwardWorker), reused across pairs.
  std::vector<double>* scr_snap;  // running sums at the knots
  std::vector<double>* scr_red;   // score of each candidate knot
  // output
  Candidate best;

  // Rows, knots and the sums without Q or the residual.
  void prepare(PairState& st) const {
    st.ready = true;
    st.none = true;
    // Filter the precomputed `var_sort` (rows sorted by xj) down to those
    // also in this parent's support (parent_col[r] != 0). Linear pass.
    std::vector<int>& idx = st.idx;
    idx.resize(n);
    int n_eli = 0;
    for (int i = 0; i < n; ++i) {
      int r = var_sort[i];
      idx[n_eli] = r;
      n_eli += parent_col[r] != 0.0;
    }
    idx.resize(n_eli);
    if (n_eli < 2 * endspan + 3) return;

    // Auto-minspan via Friedman/earth conventions.
    int minspan = (minspan_user > 0) ? minspan_user : auto_minspan(p_pred, n);

    // Candidate knots: positions at least endspan from either end and minspan
    // apart. Within a run of tied values any position gives the same hinge, so
    // a value counts once one of its rows is far enough along, not only when
    // its first row is. Otherwise a 0/1 column with fewer than endspan ones (or
    // zeros) had no knot at all and could not enter the model, and columns with
    // few distinct values lost good knots. A knot at the largest value gives a
    // straight line, as one at the smallest does; it is used only when there is
    // no other, so that rounding never has to choose between the two.
    std::vector<int>& knot_pos = st.knot_pos;
    knot_pos.clear();
    int last_pos = -1;
    for (int k = endspan; k < n_eli - endspan; ++k) {
      if (last_pos >= 0 && (k - last_pos) < minspan) continue;
      if (last_pos >= 0 && xj[idx[k]] == xj[idx[last_pos]]) continue;
      if (!knot_pos.empty() && xj[idx[k]] == xj[idx[n_eli - 1]]) break;
      knot_pos.push_back(k);
      last_pos = k;
    }
    if (knot_pos.empty()) return;
    st.none = false;

    // The sums below hold x and x^2, so they lose digits when x is far from
    // zero for its spread (a time stamp, an id): measure x from its median.
    const double x0 = st.x0 = xj[idx[n_eli / 2]];

    const std::size_t K = knot_pos.size();
    st.cp_n2.resize(K);
    st.cm_n2.resize(K);
    std::vector<double>& snap = *scr_snap;
    snap.resize(3 * K);
    double S_pp = 0.0, S_ppx = 0.0, S_ppxx = 0.0;
    std::size_t kp = 0;
    for (int k = 0; k < n_eli; ++k) {
      if (kp < K && knot_pos[kp] == k) {
        snap[3 * kp] = S_pp;
        snap[3 * kp + 1] = S_ppx;
        snap[3 * kp + 2] = S_ppxx;
        ++kp;
      }
      int r = idx[k];
      double p = parent_col[r];
      double xv = xj[r] - x0;
      double pp = p * p;
      S_pp   += pp;
      S_ppx  += pp * xv;
      S_ppxx += pp * xv * xv;
    }
    // Below these a hinge counts as in the span of the basis: what is left of
    // it is rounding error, of the size of the totals it was subtracted from,
    // and dividing by it gave a redundant hinge a large RSS reduction.
    st.tiny = std::max(1e-12, 1e-12 * S_ppxx);
    for (kp = 0; kp < K; ++kp) {
      int rk     = idx[knot_pos[kp]];
      double pk  = parent_col[rk];
      double t   = xj[rk] - x0;
      double pk2 = pk * pk;
      double L_pp = snap[3 * kp], L_ppx = snap[3 * kp + 1], L_ppxx = snap[3 * kp + 2];
      // High-side sums = Total - low-side - row k.
      double H_pp   = S_pp   - L_pp   - pk2;
      double H_ppx  = S_ppx  - L_ppx  - pk2 * t;
      double H_ppxx = S_ppxx - L_ppxx - pk2 * t * t;
      st.cp_n2[kp] = H_ppxx - 2.0 * t * H_ppx + t * t * H_pp;
      st.cm_n2[kp] = t * t * L_pp - 2.0 * t * L_ppx + L_ppxx;
    }
    st.cp_perp = st.cp_n2;
    st.cm_perp = st.cm_n2;
    st.cpm.assign(K, 0.0);   // h+.h- = 0 (disjoint supports)
    st.q_done = 0;
  }

  // One pass over the rows: the running sums of p x r and p r (when `with_r`)
  // and of Q_q p and Q_q p x for the W columns from q0, each kept as a pair,
  // written to `snap` at every knot; the totals follow the last knot.
  template <int W>
  void sweep(const PairState& st, int q0, double* snap) const {
    const int n_eli = (int)st.idx.size();
    const std::size_t K = st.knot_pos.size();
    const int* idx = st.idx.data();
    const double x0 = st.x0;
    double S[2 * W + 2];
    for (int c = 0; c < 2 * W + 2; ++c) S[c] = 0.0;
    int k = 0;
    for (std::size_t kp = 0; kp <= K; ++kp) {
      const int stop = kp < K ? st.knot_pos[kp] : n_eli;
      for (; k < stop; ++k) {
        const int r = idx[k];
        const double p = parent_col[r];
        const double xv = xj[r] - x0;
        const double pxv = p * xv;
        const double rv = resid[r];
        S[0] += p * rv;
        S[1] += pxv * rv;
        const double* Qr = QT + std::size_t(r) * QT_stride + q0;
        for (int c = 0; c < W; ++c) {
          S[2 * c + 2] += Qr[c] * p;
          S[2 * c + 3] += Qr[c] * pxv;
        }
      }
      for (int c = 0; c < 2 * W + 2; ++c) snap[c] = S[c];
      snap += 2 * W + 2;
    }
  }

  void sweep_w(int W, const PairState& st, int q0, double* snap) const {
    switch (W) {
      case 0: sweep<0>(st, q0, snap); break;
      case 1: sweep<1>(st, q0, snap); break;
      case 2: sweep<2>(st, q0, snap); break;
      case 3: sweep<3>(st, q0, snap); break;
      case 4: sweep<4>(st, q0, snap); break;
      case 5: sweep<5>(st, q0, snap); break;
      case 6: sweep<6>(st, q0, snap); break;
      case 7: sweep<7>(st, q0, snap); break;
      default: sweep<8>(st, q0, snap); break;
    }
  }

  void run(int parent_idx, int var_idx, PairState& st) {
    if (!st.ready) prepare(st);
    if (st.none) return;
    const std::vector<int>& idx = st.idx;
    const std::vector<int>& knot_pos = st.knot_pos;
    const std::size_t K = knot_pos.size();
    const double x0 = st.x0;

    // Boundary-knot values: leftmost = xj at knot_pos.front(); rightmost at back().
    // Used at end of scan to flag is_boundary for Auto.linpreds.
    double leftmost_t  = xj[idx[knot_pos.front()]];
    double rightmost_t = xj[idx[knot_pos.back()]];

    // ---- Bring the sums over q up to date, at most eight columns a pass ----
    std::vector<double>& snap = *scr_snap;
    int W = 0;
    do {
      const int q0 = st.q_done;
      W = std::min(8, Mq - q0);
      const std::size_t w = 2 * W + 2;
      snap.resize((K + 1) * w);
      sweep_w(W, st, q0, snap.data());
      const double* Tot = snap.data() + K * w;
      for (std::size_t kp = 0; kp < K && W > 0; ++kp) {
        const int rk = idx[knot_pos[kp]];
        const double pk = parent_col[rk];
        const double t = xj[rk] - x0;
        const double pkxk = pk * t;
        const double* L = snap.data() + kp * w;
        const double* Qk = QT + std::size_t(rk) * QT_stride + q0;
        double a = st.cp_perp[kp], b = st.cm_perp[kp], ab = st.cpm[kp];
        for (int c = 0; c < W; ++c) {
          // (Q' h+)_q = H_Qpx_q - t * H_Qp_q;  (Q' h-)_q = t * L_Qp_q - L_Qpx_q
          const double Lp = L[2 * c + 2], Lpx = L[2 * c + 3];
          const double Hp  = Tot[2 * c + 2] - Lp  - Qk[c] * pk;
          const double Hpx = Tot[2 * c + 3] - Lpx - Qk[c] * pkxk;
          const double dp = Hpx - t * Hp;
          const double dm = t * Lp - Lpx;
          a  -= dp * dp;
          b  -= dm * dm;
          ab -= dp * dm;
        }
        st.cp_perp[kp] = a;
        st.cm_perp[kp] = b;
        st.cpm[kp] = ab;
      }
      st.q_done += W;
    } while (st.q_done < Mq);

    // ---- Score the knots, in ascending order --------------------------------
    // `snap` still holds the sums with the residual, in its first two columns.
    const std::size_t w = 2 * W + 2;
    const double T_pr = snap[K * w], T_pxr = snap[K * w + 1];
    std::vector<double>& knot_red = *scr_red;
    knot_red.assign(K, -1.0);   // -1: knot not scored
    double max_red = -1.0;
    for (std::size_t kp = 0; kp < K; ++kp) {
      const double cp_norm2 = st.cp_n2[kp], cm_norm2 = st.cm_n2[kp];
      if (!(cp_norm2 >= 1e-300 || cm_norm2 >= 1e-300)) continue;
      const int rk = idx[knot_pos[kp]];
      const double pk = parent_col[rk];
      const double t = xj[rk] - x0;
      const double rk_v = resid[rk];
      const double S_pr = snap[kp * w], S_pxr = snap[kp * w + 1];
      const double H_pr  = T_pr  - S_pr  - pk * rk_v;
      const double H_pxr = T_pxr - S_pxr - pk * t * rk_v;
      // h+ . r and h- . r
      const double cp_dot_r = H_pxr - t * H_pr;
      const double cm_dot_r = t * S_pr - S_pxr;
      const double cp_perp_norm2 = st.cp_perp[kp];
      const double cm_perp_norm2 = st.cm_perp[kp];
      const double cp_perp_dot_cm_perp = st.cpm[kp];
      // Joint reduction via 2-step Gram-Schmidt.
      double red_p = 0.0, red_m = 0.0;
      const double tiny_p = std::max(st.tiny, kSpanTol * cp_norm2);
      const double tiny_m = std::max(st.tiny, kSpanTol * cm_norm2);
      if (cp_perp_norm2 > tiny_p) {
        red_p = cp_dot_r * cp_dot_r / cp_perp_norm2;
        double alpha = cp_perp_dot_cm_perp / cp_perp_norm2;
        double e2_norm2 = cm_perp_norm2 - alpha * cp_perp_dot_cm_perp;
        double e2_dot_r = cm_dot_r - alpha * cp_dot_r;
        if (e2_norm2 > tiny_m) red_m = e2_dot_r * e2_dot_r / e2_norm2;
      } else if (cm_perp_norm2 > tiny_m) {
        red_m = cm_dot_r * cm_dot_r / cm_perp_norm2;
      }
      const double red = red_p + red_m;
      knot_red[kp] = red;
      if (red > max_red) max_red = red;
    }

    // The knot: the smallest one whose score is tied with the largest (see
    // kKnotTieTol).
    Candidate local_best;
    const double floor = tie_floor(max_red, kKnotTieTol);
    for (std::size_t kp = 0; kp < K; ++kp) {
      if (!(knot_red[kp] >= 0.0) || !(knot_red[kp] >= floor)) continue;
      local_best.rss_red = knot_red[kp];
      local_best.parent  = parent_idx;
      local_best.var     = var_idx;
      local_best.cut     = xj[idx[knot_pos[kp]]];
      break;
    }
    if (local_best.parent >= 0) {
      local_best.is_boundary = (local_best.cut == leftmost_t ||
                                local_best.cut == rightmost_t);
    }
    best = local_best;
  }
};

// The kept states take about 10 n bytes a pair. Beyond this many bytes in all
// a pair is scanned from the start each time instead (same result).
static const std::size_t kPairStateBytes = std::size_t(256) << 20;

struct ForwardWorker : public RcppParallel::Worker {
  const double* x;             // n*p flat column-major
  const double* B_cols;         // n*M_active flat column-major (parent columns, in same order as parent_global_idx)
  const double* resid;          // n
  const double* QT;             // n × QT_stride, row-major-over-q (per-row Mq slice contiguous)
  int Mq;
  int QT_stride;
  const std::vector<std::pair<int,int>>* pairs;  // (parent_local_idx, var_idx)
  const std::vector<int>* parent_global_idx;
  const std::vector<int>* pair_endspans;          // per-pair endspan (Adjust.endspan applied)
  const int* var_sort_flat;     // p * n ints, [v*n + i] = rows sorted by x[:, v] ascending
  int n, p;
  int minspan_user;             // minspan_user <=0 ⇒ auto per parent
  std::vector<Candidate>* out;  // size = pairs->size()
  std::vector<PairState>* states;         // per (parent term, variable): term * p + var
  std::atomic<std::size_t>* state_bytes;  // held by `states`

  ForwardWorker(const double* x_, const double* B_, const double* r_,
                const double* QT_, int Mq_, int QT_stride_,
                const std::vector<std::pair<int,int>>& pairs_,
                const std::vector<int>& parent_global_,
                const std::vector<int>& pair_endspans_,
                const int* var_sort_flat_,
                int n_, int p_, int ms_,
                std::vector<Candidate>& out_, std::vector<PairState>& states_,
                std::atomic<std::size_t>& state_bytes_)
    : x(x_), B_cols(B_), resid(r_), QT(QT_), Mq(Mq_), QT_stride(QT_stride_),
      pairs(&pairs_), parent_global_idx(&parent_global_),
      pair_endspans(&pair_endspans_),
      var_sort_flat(var_sort_flat_),
      n(n_), p(p_), minspan_user(ms_), out(&out_), states(&states_),
      state_bytes(&state_bytes_) {}

  void operator()(std::size_t begin, std::size_t end) override {
    // Per-thread scratch buffers, reused across pairs in this thread to
    // eliminate the per-pair allocator churn.
    std::vector<double> sc_snap;
    PairState sc_state;
    std::vector<double> sc_red; sc_red.reserve(n / 2 + 1);
    for (std::size_t i = begin; i < end; ++i) {
      int parent_local = (*pairs)[i].first;
      int var_idx     = (*pairs)[i].second;
      int es_pair     = (*pair_endspans)[i];
      KnotScanner sc{
        B_cols + size_t(parent_local) * n,
        x      + size_t(var_idx)     * n,
        resid, QT,
        var_sort_flat + size_t(var_idx) * n,
        n, Mq, QT_stride, minspan_user, es_pair, p,
        &sc_snap, &sc_red, Candidate{}
      };
      const int parent_global = (*parent_global_idx)[parent_local];
      PairState& kept = (*states)[size_t(parent_global) * p + var_idx];
      if (kept.ready) {
        sc.run(parent_global, var_idx, kept);
      } else if (state_bytes->load(std::memory_order_relaxed) < kPairStateBytes) {
        sc.run(parent_global, var_idx, kept);
        state_bytes->fetch_add(kept.bytes(), std::memory_order_relaxed);
      } else {
        sc_state.ready = false;
        sc.run(parent_global, var_idx, sc_state);
      }
      (*out)[i] = sc.best;
    }
  }
};

// ----- Main fit --------------------------------------------------------------

static void recompute_residual(const double* B, int n, int M,
                               const double* y,
                               std::vector<double>& beta,
                               std::vector<double>& fitted,
                               std::vector<double>& resid,
                               double& rss) {
  rss = ols_qr(B, n, M, y, beta, fitted);
  resid.resize(n);
  for (int i = 0; i < n; ++i) resid[i] = y[i] - fitted[i];
}

// ============================================================================
// QR-with-downdate machinery for the backward pass.
//
// Backward subset selection drops one term per step; previously every step
// rebuilt a full Householder QR for each of M-1 candidate removals at O(n·M²)
// per trial. Profiling at v0.1 showed this loop was 63 % of wall-clock at
// n=5000. Replace with: factor B once, then maintain R (M×M upper triangular)
// across removals via Givens-rotation column downdate at O(M²) per step;
// pick the best column to drop in closed form using
//   ΔRSS_j = β_j² / [(R'R)^{-1}]_{j,j}
// (the standard "increase from constrained-to-zero" formula). One full
// Householder QR up front: O(n·M²); subsequent M backward steps: O(M³) each
// for the diag-of-inverse + downdate; total O(n·M² + M⁴).
// ============================================================================

// In-place Householder QR of (B|y). On exit:
//   - B's upper triangle (rows 0..M-1, cols 0..M-1) holds R; lower part holds
//     Householder reflectors (we don't need them again).
//   - y[0..M-1] holds Q'y (the regression "RHS" Qty).
//   - rss = ||y||^2 - ||Qty||^2 = sum of squared residual on rows M..n-1.
// R_out is written column-major with stride R_stride (>= M); the M×M
// upper-tri block lives at R_out[i + j*R_stride] for i, j in [0, M).
static void householder_qr_R(double* B, int n, int M, double* y,
                             double* R_out, int R_stride,
                             double* Qty, double& rss) {
  std::vector<double> dt(M);
  for (int k = 0; k < M; ++k) {
    double norm_x = 0.0;
    for (int i = k; i < n; ++i) norm_x += B[i + size_t(k)*n] * B[i + size_t(k)*n];
    norm_x = std::sqrt(norm_x);
    if (norm_x == 0.0) continue;
    double sign = B[k + size_t(k)*n] >= 0 ? 1.0 : -1.0;
    double alpha = -sign * norm_x;
    B[k + size_t(k)*n] -= alpha;
    double v_norm_sq = 0.0;
    for (int i = k; i < n; ++i) v_norm_sq += B[i + size_t(k)*n] * B[i + size_t(k)*n];
    if (v_norm_sq == 0.0) continue;
    double tau = 2.0 / v_norm_sq;
    dots(B + k + size_t(k + 1)*n, n, M - k - 1, B + k + size_t(k)*n, n - k, dt.data());
    for (int j = k + 1; j < M; ++j) {
      const double dot = dt[j - k - 1] * tau;
      for (int i = k; i < n; ++i) B[i + size_t(j)*n] -= dot * B[i + size_t(k)*n];
    }
    double dot_y = 0.0;
    for (int i = k; i < n; ++i) dot_y += B[i + size_t(k)*n] * y[i];
    dot_y *= tau;
    for (int i = k; i < n; ++i) y[i] -= dot_y * B[i + size_t(k)*n];
    B[k + size_t(k)*n] = alpha;
  }
  for (int j = 0; j < M; ++j) {
    for (int i = 0; i <= j; ++i) R_out[i + size_t(j)*R_stride] = B[i + size_t(j)*n];
    for (int i = j + 1; i < M; ++i) R_out[i + size_t(j)*R_stride] = 0.0;
  }
  for (int i = 0; i < M; ++i) Qty[i] = y[i];
  rss = 0.0;
  for (int i = M; i < n; ++i) rss += y[i] * y[i];
}

// Solve R x = b where R is upper triangular (size M_active in an M_alloc-stride
// column-major buffer). Pseudo-inverts near-zero diagonal pivots.
static void solve_R_back(const double* R, int M_alloc, int M_active,
                         const double* b, double* x) {
  const double tol_eps = 1e3 * std::numeric_limits<double>::epsilon();
  for (int k = M_active - 1; k >= 0; --k) {
    double sum = b[k];
    for (int j = k + 1; j < M_active; ++j) sum -= R[k + size_t(j)*M_alloc] * x[j];
    double dkk = R[k + size_t(k)*M_alloc];
    x[k] = (std::fabs(dkk) < tol_eps * (1.0 + std::fabs(sum))) ? 0.0 : sum / dkk;
  }
}

// diag[j] = [(R'R)^{-1}]_{j,j} = sum_{k>=j} W[j,k]^2 where W = R^{-1}
// (upper triangular). O(M³) per call.
static void chol_diag_inverse(const double* R, int M_alloc, int M_active,
                              double* diag) {
  const double tol_eps = 1e3 * std::numeric_limits<double>::epsilon();
  std::vector<double> W(size_t(M_active) * M_active, 0.0);
  for (int j = 0; j < M_active; ++j) {
    double dkk = R[j + size_t(j)*M_alloc];
    W[j + size_t(j)*M_active] = (std::fabs(dkk) < tol_eps) ? 0.0 : 1.0 / dkk;
    for (int k = j - 1; k >= 0; --k) {
      double sum = 0.0;
      for (int i = k + 1; i <= j; ++i)
        sum -= R[k + size_t(i)*M_alloc] * W[i + size_t(j)*M_active];
      double rkk = R[k + size_t(k)*M_alloc];
      W[k + size_t(j)*M_active] = (std::fabs(rkk) < tol_eps) ? 0.0 : sum / rkk;
    }
  }
  for (int j = 0; j < M_active; ++j) {
    double s = 0.0;
    for (int k = j; k < M_active; ++k) {
      double w = W[j + size_t(k)*M_active];
      s += w * w;
    }
    diag[j] = s;
  }
}

// Remove column `k` from the M_active-active R (col-major in M_alloc-stride
// storage), and apply the resulting row-Givens rotations to b (length M_active).
// On exit, R is (M_active-1)×(M_active-1) upper triangular in cols 0..M_active-2
// and rows 0..M_active-2. b[0..M_active-2] is the new Q'y; b[M_active-1] is
// the orthogonal residue, whose square is exactly the RSS increase from
// dropping column k. Caller must decrement M_active.
static double qr_downdate_col(double* R, int M_alloc, int M_active, int k,
                              double* b) {
  // 1) Shift columns k+1..M_active-1 left by one (overwriting column k).
  for (int j = k; j < M_active - 1; ++j) {
    for (int i = 0; i <= j + 1; ++i)
      R[i + size_t(j)*M_alloc] = R[i + size_t(j + 1)*M_alloc];
  }
  // 2) Re-triangulate via Givens rotations on rows (c, c+1), c = k..M_active-2.
  for (int c = k; c < M_active - 1; ++c) {
    double a = R[c     + size_t(c)*M_alloc];
    double v = R[c + 1 + size_t(c)*M_alloc];
    if (v == 0.0) continue;
    double r = std::hypot(a, v);
    if (r == 0.0) continue;
    double cs = a / r;
    double sn = v / r;
    R[c     + size_t(c)*M_alloc] = r;
    R[c + 1 + size_t(c)*M_alloc] = 0.0;
    for (int j = c + 1; j < M_active - 1; ++j) {
      double rcj  = R[c     + size_t(j)*M_alloc];
      double rc1j = R[c + 1 + size_t(j)*M_alloc];
      R[c     + size_t(j)*M_alloc] =  cs * rcj + sn * rc1j;
      R[c + 1 + size_t(j)*M_alloc] = -sn * rcj + cs * rc1j;
    }
    double bc  = b[c];
    double bc1 = b[c + 1];
    b[c]     =  cs * bc + sn * bc1;
    b[c + 1] = -sn * bc + cs * bc1;
  }
  // RSS increase = (b[M_active-1])^2 (orthogonal residue from the eliminated row)
  return b[M_active - 1] * b[M_active - 1];
}

// Compute orthonormal Q (n x M) of B (n x M) via Modified Gram-Schmidt with
// pivoting-free dropping of near-zero columns. Returns the actual rank Mq <= M.
// Q is laid out column-major in q_out (size n*M, only first Mq columns valid).
static int build_Q(const double* B, int n, int M, double* q_out) {
  int Mq = 0;
  std::vector<double> v(n);
  const double tol = 1e3 * std::numeric_limits<double>::epsilon();
  for (int j = 0; j < M; ++j) {
    for (int i = 0; i < n; ++i) v[i] = B[i + size_t(j) * n];
    // Project out previously accepted q-columns
    for (int k = 0; k < Mq; ++k) {
      const double* qk = q_out + size_t(k) * n;
      double dot = 0.0;
      for (int i = 0; i < n; ++i) dot += qk[i] * v[i];
      for (int i = 0; i < n; ++i) v[i] -= dot * qk[i];
    }
    double norm2 = 0.0;
    for (int i = 0; i < n; ++i) norm2 += v[i] * v[i];
    double norm = std::sqrt(norm2);
    // Reference scale: max abs of column entries
    double col_scale = 0.0;
    for (int i = 0; i < n; ++i) col_scale = std::max(col_scale, std::fabs(B[i + size_t(j)*n]));
    if (norm < tol * (col_scale + 1.0)) continue;  // rank-deficient — skip
    double inv = 1.0 / norm;
    double* qj = q_out + size_t(Mq) * n;
    for (int i = 0; i < n; ++i) qj[i] = v[i] * inv;
    ++Mq;
  }
  return Mq;
}

// Count how many variables a term uses (interaction depth)
static int term_degree(const int* dirs_row, int p) {
  int d = 0;
  for (int j = 0; j < p; ++j) if (dirs_row[j] != 0) ++d;
  return d;
}

// Check if a term uses variable j
static bool term_uses_var(const int* dirs_row, int j) {
  return dirs_row[j] != 0;
}

} // namespace ares

// =============================================================================
// Public R-callable entries
// =============================================================================

// [[Rcpp::export]]
List mars_fit_cpp(const NumericMatrix& x_in,
                  const NumericVector& y_in,
                  int degree, int nk, double penalty, double thresh,
                  int minspan_in, int endspan_in,
                  int adjust_endspan, int auto_linpreds,
                  int fast_k, double fast_beta,
                  int nprune,
                  int pmethod, int trace, int nthreads,
                  int force_size, int return_path,
                  const Rcpp::Nullable<Rcpp::NumericVector>& weights_in =
                    R_NilValue,
                  int compute_forward_qr = 0) {
  using namespace ares;
  int n = x_in.nrow();
  int p = x_in.ncol();
  if (n < 3) stop("ares: need at least 3 observations.");
  if (p < 1) stop("ares: x must have at least one column.");
  if (y_in.size() != n) stop("ares: length(y) must equal nrow(x).");
  if (nk < 3) nk = 3;
  if (degree < 1) stop("ares: degree must be >= 1.");

  // ---- Weights handling (WLS via sqrt(w) transform) ----------------------
  // If `weights_in` is NULL / empty (default), unweighted OLS path: w = 1,
  // sqw = 1 everywhere, and every subsequent computation is byte-identical
  // to the pre-weights engine. When supplied, the caller MUST have:
  //   - validated weights (non-negative, finite, length == n)
  //   - normalised so mean(w) == 1 (so n_effective == n and GCV stays valid)
  // The C++ side trusts those preconditions (R-side enforces them).
  //
  // Math: WLS on (X, y, w) equals OLS on (sqw .* X, sqw .* y). We maintain
  // the basis matrix B in *transformed* form internally: B_internal[:, t] =
  // sqw .* B_orig[:, t]. The intercept column becomes sqw (not 1). Every
  // forward emission B[:, M] = parent_col * (x - cut)+ inherits sqw from
  // parent_col automatically — parent_col is already sqw-prefixed because it
  // came from B_internal. Y is replaced by Y_tilde = sqw .* y. All inner
  // products in the KnotScanner become weighted by w_i. The reported RSS is
  // the *weighted* RSS = sum w_i * (y_i - yhat_i)^2. Output bx is divided by
  // sqw at return time so predict() (which rebuilds basis from dirs/cuts in
  // the original scale via mars_basis_cpp) sees a consistent design.
  bool use_weights = false;
  std::vector<double> sqw(n, 1.0);
  if (weights_in.isNotNull()) {
    NumericVector w_in(weights_in);
    if (w_in.size() > 0) {
      if (w_in.size() != n)
        stop("ares: length(weights) must equal nrow(x).");
      use_weights = true;
      for (int i = 0; i < n; ++i) {
        double w = w_in[i];
        if (!std::isfinite(w) || w < 0.0)
          stop("ares: weights must be non-negative and finite.");
        sqw[i] = std::sqrt(w);
      }
    }
  }

  const Units units(x_in, y_in);

  // Flatten to std::vector<double> for thread-safety
  std::vector<double> X(size_t(n) * p);
  for (int j = 0; j < p; ++j)
    for (int i = 0; i < n; ++i)
      X[i + size_t(j) * n] = units.x_in(x_in(i, j), j);
  // Y in *transformed* scale: y_tilde = sqw .* y. Identical to y when
  // use_weights == false (sqw is all 1s).
  std::vector<double> Y(n);
  for (int i = 0; i < n; ++i) Y[i] = sqw[i] * units.y_in(y_in[i]);

  // ms <= 0 means "auto per parent"; KnotScanner derives auto_minspan from
  // the actual N_m at scan time. ms > 0 forces a fixed user value.
  int ms = (minspan_in > 0) ? minspan_in : 0;
  int es = (endspan_in > 0) ? endspan_in : auto_endspan(p);
  // With few rows the automatic endspan would leave no eligible knot at all and
  // the fit would be a constant. Shrink it to keep the middle of the data.
  if (endspan_in <= 0 && n < 2 * es + 3) es = std::max(1, (n - 3) / 2);
  // For reporting in the returned list, expose the auto-derived value at the
  // top-level n (the value used for full-support parents like the intercept).
  int ms_reported = (minspan_in > 0) ? minspan_in : auto_minspan(p, n);

  // Cap nk at n - 1 for safety
  int nk_cap = std::min(nk, n - 1);
  if (nk_cap < 3) nk_cap = std::min(3, n - 1);

  // Allocate basis: B(n x nk_cap), dirs(nk_cap x p), cuts(nk_cap x p)
  std::vector<double> B(size_t(n) * nk_cap, 0.0);
  std::vector<int> dirs(size_t(nk_cap) * p, 0);
  std::vector<double> cuts(size_t(nk_cap) * p, 0.0);

  // Term 0: intercept. Under weights, B_internal[:, 0] = sqw (not 1) so the
  // maintained QR of B_internal corresponds to the WLS QR of (sqw .* X).
  // sqw is all-ones in the unweighted path, so this matches the original.
  for (int i = 0; i < n; ++i) B[i + 0 * size_t(n)] = sqw[i];
  int M = 1;

  // Incremental QR maintenance (replaces per-step build_Q + ols_qr).
  //   Q1: n × nk_cap, orthonormal columns of B[:, 0:M_active] (col-major).
  //   QT: n × nk_cap, row-major-over-q transpose of Q1 (per-row Mq slice
  //       contiguous → unit-stride q-loop in KnotScanner, auto-vectorisable).
  //   R:  nk_cap × nk_cap upper triangular, the QR factor of B[:, 0:M_active].
  //   Qty: length nk_cap, Qty[q] = Q1[:, q]' · y (the OLS RHS in QR form).
  //   resid = y - Q1[:, 0:M_active] · Qty[0:M_active]. Per added column this
  //   updates as resid -= Q1[:, M] * Qty[M]; an O(n) update vs the old
  //   O(n·M²) recompute_residual call.
  std::vector<double> Q1(size_t(n) * nk_cap, 0.0);
  std::vector<double> QT(size_t(n) * nk_cap, 0.0);
  std::vector<double> R(size_t(nk_cap) * nk_cap, 0.0);
  std::vector<double> Qty(nk_cap, 0.0);
  std::vector<double> resid(n);

  // Initialise QR for M=1 (intercept).
  //   Internal column is sqw[i]; ||sqw||^2 = sum(w) = n (normalised).
  //   Q1[:, 0] = sqw[i] / ||sqw||;  R[0,0] = ||sqw||;  Qty[0] = (sqw . Y_tilde)/||sqw||
  //                                                          = sum(w*y) / sqrt(n).
  // Unweighted path (sqw == 1, ||sqw|| == sqrt(n)) is byte-identical to the
  // pre-weights init.
  {
    double sw2 = 0.0;
    for (int i = 0; i < n; ++i) sw2 += sqw[i] * sqw[i];
    double sn = std::sqrt(sw2);
    double inv_sn = (sn > 0.0) ? 1.0 / sn : 0.0;
    double dot_sqw_Y = 0.0;
    for (int i = 0; i < n; ++i) dot_sqw_Y += sqw[i] * Y[i];
    R[0] = sn;
    Qty[0] = dot_sqw_Y * inv_sn;
    for (int i = 0; i < n; ++i) {
      Q1[i] = sqw[i] * inv_sn;
      QT[size_t(i) * nk_cap + 0] = Q1[i];
    }
    // Fitted on internal scale = Qty[0] * Q1[i] = (sum w*y / n) * sqw[i].
    // Residual is Y_tilde - fitted_internal.
    for (int i = 0; i < n; ++i) resid[i] = Y[i] - Qty[0] * Q1[i];
  }
  double sum_y2 = 0.0;
  for (int i = 0; i < n; ++i) sum_y2 += Y[i] * Y[i];
  double rss = sum_y2 - Qty[0] * Qty[0];
  double rss0 = rss;
  if (rss0 <= 0.0) rss0 = 1.0; // pathological all-zero y
  // The total sum of squares about the mean from the residuals (rss above is a
  // difference of two large numbers when the mean of y is far from 0), and the
  // level at or below which a sum of squares counts as zero (see kExactTol).
  double tss = 0.0;
  for (int i = 0; i < n; ++i) tss += resid[i] * resid[i];
  const double exact_floor = kExactTol * tss;

  // Lambda: append one column c (length n) to the maintained QR. Returns
  // true if the column was accepted (full-rank) and Q1/R/Qty/resid/rss
  // were updated; false if c is in span(existing basis) within tolerance,
  // in which case the maintained state is left unchanged. The caller must
  // then NOT increment M (so the rejected column never enters B).
  // Keeping rank-deficient columns out of B means the maintained R has no
  // zero diagonals — the Givens downdate path in backward works directly
  // off this R, removing the need for the per-step Householder commit.
  auto qr_append_col = [&](const double* c) -> bool {
    int M_now = M;
    if (M_now >= nk_cap) return false;
    double c_norm2 = 0.0;
    for (int i = 0; i < n; ++i) c_norm2 += c[i] * c[i];
    // The part of c outside the basis, from the vector itself: the difference
    // ||c||^2 - ||u||^2 is all rounding error when c is in the span (as the
    // second hinge of a pair is once its variable has a linear trend in the
    // basis), so whether c was accepted depended on the order of the rows.
    // Projecting twice keeps Q orthogonal when c is nearly in the span.
    double* Qcol_new = Q1.data() + size_t(M_now) * n;
    std::copy(c, c + n, Qcol_new);
    std::vector<double> u(M_now, 0.0), du(M_now, 0.0);
    for (int pass = 0; pass < 2; ++pass) {
      ares::dots(Q1.data(), n, M_now, Qcol_new, n, du.data());
      for (int q = 0; q < M_now; ++q) u[q] += du[q];
      for (int q = 0; q < M_now; ++q) {
        const double* Qcol = Q1.data() + size_t(q) * n;
        for (int i = 0; i < n; ++i) Qcol_new[i] -= Qcol[i] * du[q];
      }
    }
    double d2 = 0.0;
    for (int i = 0; i < n; ++i) d2 += Qcol_new[i] * Qcol_new[i];
    if (!(d2 > kSpanTol * c_norm2)) {
      return false;  // rank-deficient: reject; caller will skip this slot
    }
    double d = std::sqrt(d2);
    double inv_d = 1.0 / d;
    for (int i = 0; i < n; ++i) {
      Qcol_new[i] *= inv_d;
      QT[size_t(i) * nk_cap + M_now] = Qcol_new[i];
    }
    for (int q = 0; q < M_now; ++q) R[q + size_t(M_now) * nk_cap] = u[q];
    R[M_now + size_t(M_now) * nk_cap] = d;
    // From the residuals, which are orthogonal to the basis already; the
    // equal c'y - u'Q'y, and subtracting squares from the RSS, lost all their
    // digits on nearly collinear bases (the RSS went negative).
    double qty_new = 0.0;
    for (int i = 0; i < n; ++i) qty_new += Qcol_new[i] * resid[i];
    Qty[M_now] = qty_new;
    rss = 0.0;
    for (int i = 0; i < n; ++i) {
      resid[i] -= Qcol_new[i] * qty_new;
      rss += resid[i] * resid[i];
    }
    return true;
  };

  // RSS reduction from appending column c alone; 0 when c is in the span of
  // the basis. The maintained state is only read.
  auto single_col_gain = [&](const double* c) -> double {
    std::vector<double> cp(c, c + n);
    double c_norm2 = 0.0;
    for (int i = 0; i < n; ++i) c_norm2 += c[i] * c[i];
    std::vector<double> u(M, 0.0);
    ares::dots(Q1.data(), n, M, c, n, u.data());
    for (int q = 0; q < M; ++q) {
      const double* Qcol = Q1.data() + size_t(q) * n;
      const double s = u[q];
      for (int i = 0; i < n; ++i) cp[i] -= Qcol[i] * s;
    }
    double d2 = 0.0, cr = 0.0;
    for (int i = 0; i < n; ++i) { d2 += cp[i] * cp[i]; cr += cp[i] * resid[i]; }
    return (d2 > kSpanTol * c_norm2) ? cr * cr / d2 : 0.0;
  };

  // Thread count is set from the R-side wrapper via RcppParallel::setThreadOptions.
  (void)nthreads;

  // Per-variable row-sort: rows sorted ascending by x[:, v] (stable on row
  // index for ties). Depends only on X, so build once before the forward
  // loop and reuse across every forward step. The p sorts are independent
  // → dispatched in parallel via RcppParallel::parallelFor.
  std::vector<int> var_sort_flat(size_t(p) * n);
  {
    struct VarSortWorker : public RcppParallel::Worker {
      const double* X_ptr;
      int n;
      std::vector<int>* dst;
      VarSortWorker(const double* X_, int n_, std::vector<int>& d)
        : X_ptr(X_), n(n_), dst(&d) {}
      void operator()(std::size_t begin, std::size_t end) override {
        for (std::size_t v = begin; v < end; ++v) {
          int* d = dst->data() + size_t(v) * n;
          const double* xv = X_ptr + size_t(v) * n;
          for (int i = 0; i < n; ++i) d[i] = i;
          std::stable_sort(d, d + n,
                           [xv](int a, int b){
                             if (xv[a] != xv[b]) return xv[a] < xv[b];
                             return a < b;
                           });
        }
      }
    };
    VarSortWorker vw(X.data(), n, var_sort_flat);
    if (nthreads <= 1 || p < 2) {
      vw(0, (size_t)p);
    } else {
      RcppParallel::parallelFor(0, (size_t)p, vw);
    }
  }

  // ---- Fast-MARS score cache (fast.k / fast.beta) -----------------------
  // For each (parent_global, var) pair we cache the most-recent best
  // Candidate (rss_red, cut, ...) and the number of forward steps since
  // it was last fully rescored. Each forward step:
  //   1. "fresh" pairs — those whose parent_global was added in the
  //      *previous* step — are always rescored.
  //   2. From the remaining (stale) pairs, the top `fast_k` ranked by
  //      discounted cached score (`rss_red / (1 + fast_beta * age)`) are
  //      also rescored.
  //   3. The remaining stale pairs contribute their cached Candidate
  //      directly to the per-step reduction.
  // fast_k <= 0 disables the cache (every pair is rescored every step,
  // matching pre-fast-MARS behaviour). fast_beta = 0 means "trust the
  // raw cached score, no age penalty" — useful for testing.
  std::vector<Candidate> cache_cand(size_t(nk_cap) * p);
  std::vector<int>       cache_age(size_t(nk_cap) * p, -1);   // -1 = never scored
  std::vector<int>       last_added_global = { 0 };           // intercept = "freshly added"

  // What the knot scan keeps per (term, variable) between steps (PairState).
  std::vector<PairState> pair_states(size_t(nk_cap) * p);
  std::atomic<std::size_t> pair_state_bytes{0};

  // --- Forward pass ---
  while (M < nk_cap - 1) {
    // The response is fitted exactly: nothing is left to explain.
    if (rss <= exact_floor || tss <= 0.0) break;
    // Build candidate (parent, var) pairs
    std::vector<std::pair<int,int>> pairs;
    std::vector<int> pair_endspans;     // per-pair endspan (Adjust.endspan applied)
    std::vector<int> parent_global_idx; // for each local parent index, its M-index
    // We need to iterate over current M parent terms; for each parent, exclude
    // variables already used in that parent (so depth doesn't exceed `degree`).
    pairs.reserve(size_t(M) * p);
    pair_endspans.reserve(size_t(M) * p);
    int parent_local_counter = 0;
    // Pre-stack parent columns
    std::vector<double> B_cols_flat;
    B_cols_flat.reserve(size_t(M) * n);
    for (int parent_idx = 0; parent_idx < M; ++parent_idx) {
      int* dr = &dirs[size_t(parent_idx) * p];
      int td = term_degree(dr, p);
      if (td >= degree) continue;
      // Adjust.endspan: when adding a hinge would create a deg>=2 term, scale
      // up the endspan to keep candidate knots away from variable boundaries.
      // Earth default `Adjust.endspan = 2`. Setting it to 1 disables.
      int eff_es = (td >= 1) ? adjust_endspan * es : es;
      // candidate vars: those not already used in this parent term
      bool any_var = false;
      int local = parent_local_counter;
      for (int j = 0; j < p; ++j) {
        if (term_uses_var(dr, j)) continue;
        pairs.emplace_back(local, j);
        pair_endspans.push_back(eff_es);
        any_var = true;
      }
      if (any_var) {
        // commit this parent's column
        B_cols_flat.insert(B_cols_flat.end(),
                           B.begin() + size_t(parent_idx) * n,
                           B.begin() + size_t(parent_idx + 1) * n);
        parent_global_idx.push_back(parent_idx);
        ++parent_local_counter;
      }
    }
    if (pairs.empty()) break;

    int Mq = M;

    // ---- Fast-MARS pair classification: fresh vs stale, top-K rescore ----
    // Build a fast lookup of "fresh" parent_globals (just-added in previous step).
    std::vector<unsigned char> is_fresh(M, 0);
    for (int pg : last_added_global) if (pg >= 0 && pg < M) is_fresh[pg] = 1;

    std::vector<size_t> rescore_idx;   // indices into `pairs` to rescore
    std::vector<size_t> cache_only_idx;
    rescore_idx.reserve(pairs.size());
    cache_only_idx.reserve(pairs.size());
    for (size_t i = 0; i < pairs.size(); ++i) {
      int parent_global = parent_global_idx[pairs[i].first];
      int var_j = pairs[i].second;
      int ci = parent_global * p + var_j;
      bool fresh = is_fresh[parent_global] || cache_age[ci] < 0;
      if (fresh) {
        rescore_idx.push_back(i);
      } else {
        cache_only_idx.push_back(i);
      }
    }
    // Stale pairs: pick top fast_k by discounted cached score for additional rescore.
    if (fast_k <= 0 || (int)cache_only_idx.size() <= fast_k) {
      // Either caching disabled or stale set fits within rescore budget:
      // rescore all stale pairs (no cached-only fall-through).
      for (size_t i : cache_only_idx) rescore_idx.push_back(i);
      cache_only_idx.clear();
    } else {
      // More stale pairs than fast_k: prioritise by discounted cached score.
      std::stable_sort(cache_only_idx.begin(), cache_only_idx.end(),
                       [&](size_t a, size_t b) {
                         int ca = parent_global_idx[pairs[a].first] * p + pairs[a].second;
                         int cb = parent_global_idx[pairs[b].first] * p + pairs[b].second;
                         double sa = cache_cand[ca].rss_red /
                                     (1.0 + fast_beta * cache_age[ca]);
                         double sb = cache_cand[cb].rss_red /
                                     (1.0 + fast_beta * cache_age[cb]);
                         return sa > sb;
                       });
      for (int k = 0; k < fast_k; ++k) rescore_idx.push_back(cache_only_idx[k]);
      cache_only_idx.erase(cache_only_idx.begin(),
                           cache_only_idx.begin() + fast_k);
    }

    // Build sub-pair vectors for the worker (only the rescored set).
    std::vector<std::pair<int,int>> rescore_pairs;
    std::vector<int> rescore_endspans;
    rescore_pairs.reserve(rescore_idx.size());
    rescore_endspans.reserve(rescore_idx.size());
    for (size_t i : rescore_idx) {
      rescore_pairs.push_back(pairs[i]);
      rescore_endspans.push_back(pair_endspans[i]);
    }

    std::vector<Candidate> rescore_out(rescore_pairs.size());
    if (!rescore_pairs.empty()) {
      ForwardWorker w(X.data(), B_cols_flat.data(), resid.data(),
                      QT.data(), Mq, nk_cap,
                      rescore_pairs, parent_global_idx, rescore_endspans,
                      var_sort_flat.data(),
                      n, p, ms, rescore_out, pair_states, pair_state_bytes);
      if (nthreads <= 1) {
        w(0, rescore_pairs.size());
      } else {
        RcppParallel::parallelFor(0, rescore_pairs.size(), w);
      }
    }

    // Update cache for rescored pairs and reduce. The winner is picked
    // ONLY from the rescored set — cached scores are stale (computed against
    // an earlier residual) and using them directly to pick the winner caused
    // forward to terminate with bad picks (R²-on-signal collapsing to ~0.35
    // at fast.k=20). Cached scores are kept solely to *prioritise* which
    // stale pairs get re-scored.
    //
    // The choice (see kTieTol): the largest score of the step first, then,
    // among the candidates tied with it, the preferred one. Serial and in a
    // fixed order, so the result is the same for any number of threads.
    double step_max = -1.0;
    for (size_t k = 0; k < rescore_idx.size(); ++k) {
      const Candidate& c = rescore_out[k];
      int parent_global = parent_global_idx[pairs[rescore_idx[k]].first];
      int var_j = pairs[rescore_idx[k]].second;
      int ci = parent_global * p + var_j;
      cache_cand[ci] = c;
      cache_age[ci] = 0;
      if (c.parent >= 0 && c.rss_red > step_max) step_max = c.rss_red;
    }
    const double step_floor = tie_floor(step_max, kTieTol);
    Candidate best;
    for (size_t k = 0; k < rescore_idx.size(); ++k) {
      const Candidate& c = rescore_out[k];
      if (c.parent < 0 || !(c.rss_red >= step_floor)) continue;
      if (best.parent < 0 || preferred(c, best)) best = c;
    }
    // Age the un-rescored stale pairs by 1 (they'll get picked into the
    // top-K rescore set sooner if their (discounted) cached score climbs).
    for (size_t i : cache_only_idx) {
      int parent_global = parent_global_idx[pairs[i].first];
      int var_j = pairs[i].second;
      int ci = parent_global * p + var_j;
      if (cache_age[ci] >= 0) cache_age[ci]++;
    }
    // No candidate improves the fit (a reduction at the level of rounding is
    // none: see kExactTol).
    if (best.rss_red <= exact_floor || best.parent < 0) break;

    // Emission. Default is the hinge pair (s=+1 then s=-1). When
    // Auto.linpreds is enabled and the best knot was at the variable's
    // boundary (leftmost or rightmost eligible position in the parent's
    // support), a single linear term (dirs=2) replaces the pair unless the pair
    // fits clearly better: an F statistic above 16 for its extra column (8, 16
    // and 30 did about equally well on 360 real two-class datasets). The outermost
    // eligible knot is not always near the end of the data: a variable with
    // values -1, 0, 1 has 0 as its only knot, where the pair is far from
    // linear. Substituting regardless lost that shape, and the forward pass
    // then stopped, because the same knot stayed the best one and its linear
    // term was already in the basis.
    int parent = best.parent;
    int var = best.var;
    double cut = best.cut;
    int* dr_p = &dirs[size_t(parent) * p];
    double* cr_p = &cuts[size_t(parent) * p];
    int added = 0;
    int M_before_emit = M;
    double rss_before = rss;
    bool use_linear = false;
    if (auto_linpreds && best.is_boundary && M < nk_cap) {
      double* Bcol = &B[size_t(M) * n];
      const double* parent_col = &B[size_t(parent) * n];
      const double* xj = &X[size_t(var) * n];
      for (int i = 0; i < n; ++i) Bcol[i] = parent_col[i] * xj[i];
      double gain = single_col_gain(Bcol);
      double extra = best.rss_red - gain;
      double rss_pair = std::max(rss - best.rss_red, 0.0);
      use_linear = gain > 0.0 &&
        (extra <= 1e-9 * rss || extra * (n - M - 2) <= 16.0 * rss_pair);
    }
    if (use_linear) {
      if (qr_append_col(&B[size_t(M) * n])) {
        int* dr_new = &dirs[size_t(M) * p];
        double* cr_new = &cuts[size_t(M) * p];
        for (int j = 0; j < p; ++j) { dr_new[j] = dr_p[j]; cr_new[j] = cr_p[j]; }
        dr_new[var] = 2;
        cr_new[var] = 0.0;
        ++M;
        ++added;
      }
    } else {
      for (int s : {1, -1}) {
        if (M >= nk_cap) break;
        double* Bcol = &B[size_t(M) * n];
        const double* parent_col = &B[size_t(parent) * n];
        const double* xj = &X[size_t(var) * n];
        for (int i = 0; i < n; ++i) {
          double v = (s == 1) ? (xj[i] - cut) : (cut - xj[i]);
          Bcol[i] = (v > 0.0) ? parent_col[i] * v : 0.0;
        }
        if (qr_append_col(Bcol)) {
          int* dr_new = &dirs[size_t(M) * p];
          double* cr_new = &cuts[size_t(M) * p];
          for (int j = 0; j < p; ++j) { dr_new[j] = dr_p[j]; cr_new[j] = cr_p[j]; }
          dr_new[var] = s;
          cr_new[var] = cut;
          ++M;
          ++added;
        }
      }
    }
    if (added == 0) break;
    // Class (e) numerical guard: with the QR maintained incrementally, rss
    // is the exact OLS minimum so a blowup would only come from a
    // catastrophically ill-conditioned new column. The qr_append_col path
    // already zeroes the column on rank deficiency (rss unchanged), so the
    // guard is now mostly a backstop.
    if (!std::isfinite(rss) || rss > 1e6 * rss0 + 1.0) {
      // Roll back: M -= added; rss not easily restorable, but we're stopping
      // anyway. Caller sees the rolled-back M.
      M -= added;
      if (trace > 0) {
        Rcpp::Rcout << "forward step: REJECTED ill-conditioned pair "
                    << "(parent=" << parent << ", var=" << var
                    << ", cut=" << units.x_out(cut, var)
                    << ") — rss=" << units.ss_out(rss)
                    << "; stopping forward pass at M=" << M << "\n";
      }
      break;
    }
    double rel_imp = (rss_before - rss) / rss0;
    if (trace > 0) {
      Rcpp::Rcout << "forward step: M=" << M
                  << " rss=" << units.ss_out(rss)
                  << " rel_imp=" << rel_imp << " (parent=" << parent
                  << ", var=" << var << ", cut=" << units.x_out(cut, var) << ")\n";
    }
    // Update fast-MARS fresh set: parents added this step are fresh next step.
    last_added_global.clear();
    for (int p_g = M_before_emit; p_g < M; ++p_g) last_added_global.push_back(p_g);

    if (rel_imp < thresh) break;
  }

  // ---- Optional: pre-compute Householder R / Qty on the full forward basis
  // ----
  // Used by R-side .ares_path to skip the redundant initial QR setup
  // inside each mars_backward_only_cpp call. Householder QR is deterministic,
  // so the R / Qty produced here is byte-identical to what
  // mars_backward_only_cpp would compute on the same B[:, 0:M] and Y. Adds
  // ~ O(n * M^2) FLOPs once here, saved many times downstream.
  NumericMatrix forward_R_out;
  NumericVector forward_Qty_out;
  if (compute_forward_qr != 0 && M >= 1) {
    std::vector<double> Bw_fwd(B.begin(), B.begin() + size_t(M) * n);
    std::vector<double> yw_fwd(Y.begin(), Y.end());
    std::vector<double> R_fwd(size_t(M) * M, 0.0);
    std::vector<double> Qty_fwd(M, 0.0);
    double dummy_rss;
    ares::householder_qr_R(Bw_fwd.data(), n, M, yw_fwd.data(),
                           R_fwd.data(), M, Qty_fwd.data(), dummy_rss);
    forward_R_out = NumericMatrix(M, M);
    for (int j = 0; j < M; ++j)
      for (int i = 0; i < M; ++i)
        forward_R_out(i, j) = R_fwd[i + size_t(j) * M];
    forward_Qty_out = NumericVector(Qty_fwd.begin(), Qty_fwd.end());
  }

  // --- Backward pass (pmethod == 0) ---
  std::vector<int> selected_idx;
  std::vector<double> rss_per_subset(M, NA_REAL);
  std::vector<double> gcv_per_subset(M, NA_REAL);
  double final_rss = rss, final_gcv;
  std::vector<double> final_beta;
  // Per-size backward path (filled only when pmethod == 0). Outer scope so the
  // return-list block below can pack it for R when return_path != 0.
  std::vector<std::vector<int>>    path_subsets_outer;
  std::vector<std::vector<double>> path_betas_outer;

  auto compute_gcv = [&](double rss_val, int n_terms) {
    double C = double(n_terms) + penalty * (double(n_terms) - 1.0) / 2.0;
    double denom = 1.0 - C / double(n);
    if (denom <= 0.0) return std::numeric_limits<double>::infinity();
    return rss_val / (double(n) * denom * denom);
  };

  if (pmethod == 0 && M > 1) {
    // Backward subset-selection via QR-with-downdate.
    //   1. One initial Householder QR of B[:, 0:M] gives R (M_alloc×M_alloc),
    //      Qty (length M_alloc) and rss_full = ||y||^2 - ||Qty||^2.
    //   2. Per backward step:
    //      - For each candidate drop ki ∈ [1, M_active-1], run a Givens
    //        downdate on a *copy* of (R, Qty); the orthogonal-residue squared
    //        b[M_active-1]^2 of the rotated b is the exact RSS increase.
    //        Trials are independent and parallelisable.
    //      - Pick smallest RSS = cur_rss + rss_inc.
    //      - Re-do the chosen downdate on the actual (R, Qty) to commit.
    //      - cur.erase(ki*); M_active--.
    // Per-step cost: O(M^2) per trial × M-1 trials = O(M^3); plus O(M^2)
    // commit. Total backward: O(M^4). At n=5000, M=21 this is ~200K ops vs
    // ~10^9 ops for the per-trial Householder rebuild approach — ~5000x.
    std::vector<int> cur(M);
    std::iota(cur.begin(), cur.end(), 0);

    // Initial Householder QR for backward. Conceptually we could reuse the
    // forward-maintained (R, Qty) directly, but empirically the
    // outer-state has slightly different rounding and forward and
    // backward end up disagreeing on which knot to drop on tightly tied
    // designs. Cost was 0.8% in v0.4 — keep the fresh init for safety.
    int M_alloc = M;
    std::vector<double> R_b(size_t(M_alloc) * M_alloc, 0.0);
    std::vector<double> Qty_b(M_alloc, 0.0);
    double cur_rss;
    {
      std::vector<double> Bw(B.begin(), B.begin() + size_t(M) * n);
      std::vector<double> yw(Y.begin(), Y.end());
      ares::householder_qr_R(Bw.data(), n, M, yw.data(),
                             R_b.data(), M_alloc, Qty_b.data(), cur_rss);
    }
    int M_active = M;

    std::vector<double> beta_active(M_active, 0.0);
    ares::solve_R_back(R_b.data(), M_alloc, M_active, Qty_b.data(), beta_active.data());

    double cur_gcv = compute_gcv(cur_rss, M_active);
    rss_per_subset[M_active - 1] = cur_rss;
    gcv_per_subset[M_active - 1] = cur_gcv;
    // nprune cap (BUG-032 / M1): the GCV-best subset may contain at most
    // `nprune` terms (intercept inclusive). nprune <= 0 or >= M means no cap
    // (default `nprune = nk` behaviour is byte-identical). Sizes above the cap
    // are still walked (the downdate path must reach size <= cap) but are
    // ineligible to win the GCV argmin.
    int gcv_cap = (nprune > 0 && nprune < M) ? nprune : M;
    bool best_seeded = (M_active <= gcv_cap);
    int best_size = M_active;
    double best_gcv = best_seeded ? cur_gcv
                                  : std::numeric_limits<double>::infinity();
    std::vector<int> best_set = cur;
    std::vector<double> best_beta = beta_active;

    // Per-size path. path_subsets[s-1] holds the surviving terms (0-indexed
    // forward-pass indices) at backward-pass active size s; path_betas[s-1]
    // holds the OLS coefficients at that size, in 1:1 order with path_subsets.
    // Used by pmethod="cv" (R-side) to evaluate each candidate subset size on
    // a holdout fold without refitting, and by force_size to pick a size other
    // than the GCV-best at the C++ level.
    std::vector<std::vector<int>> path_subsets(M);
    std::vector<std::vector<double>> path_betas(M);
    path_subsets[M_active - 1] = cur;
    path_betas[M_active - 1] = beta_active;

    struct DowndateTrialWorker : public RcppParallel::Worker {
      const double* R_ptr;
      const double* Qty_ptr;
      int M_alloc;
      int M_active;
      std::vector<double>* rss_inc_out;  // length M_active - 1
      DowndateTrialWorker(const double* R_, const double* Q_, int Ma, int Mc,
                          std::vector<double>& out)
        : R_ptr(R_), Qty_ptr(Q_), M_alloc(Ma), M_active(Mc), rss_inc_out(&out) {}
      void operator()(std::size_t begin, std::size_t end) override {
        // Each trial works on its own copy of R and Qty (so ki may run in any order).
        std::vector<double> R_trial(size_t(M_alloc) * M_active);
        std::vector<double> Qty_trial(M_active);
        for (std::size_t t = begin; t < end; ++t) {
          int ki = (int)t + 1;
          if (ki >= M_active) continue;
          // Copy active sub-region of R (cols 0..M_active-1) and Qty.
          for (int j = 0; j < M_active; ++j)
            for (int i = 0; i <= j && i < M_active; ++i)
              R_trial[i + size_t(j) * M_alloc] = R_ptr[i + size_t(j) * M_alloc];
          for (int i = 0; i < M_active; ++i) Qty_trial[i] = Qty_ptr[i];
          double inc = ares::qr_downdate_col(R_trial.data(), M_alloc, M_active,
                                             ki, Qty_trial.data());
          (*rss_inc_out)[t] = inc;
        }
      }
    };

    while (M_active > 1) {
      std::vector<double> rss_inc(M_active - 1, std::numeric_limits<double>::infinity());
      DowndateTrialWorker w(R_b.data(), Qty_b.data(), M_alloc, M_active, rss_inc);
      if (nthreads <= 1 || M_active - 1 < 4) {
        w(0, (size_t)(M_active - 1));
      } else {
        RcppParallel::parallelFor(0, (size_t)(M_active - 1), w);
      }
      double best_inc = std::numeric_limits<double>::infinity();
      int best_t = -1;
      for (int t = 0; t < M_active - 1; ++t) {
        if (rss_inc[t] < best_inc) { best_inc = rss_inc[t]; best_t = t; }
      }
      if (best_t < 0) break;
      int drop_ki = best_t + 1;

      // Commit: redo the chosen Givens downdate on the actual (R_b, Qty_b).
      // Periodically (every 4 steps) refresh from a fresh Householder QR
      // of the surviving B columns to eat any cumulative rotation drift.
      // Drops the per-step O(n·M²) Householder cost on most steps.
      double commit_inc = ares::qr_downdate_col(R_b.data(), M_alloc, M_active,
                                                drop_ki, Qty_b.data());
      cur.erase(cur.begin() + drop_ki);
      cur_rss += commit_inc;
      --M_active;

      static const int REFRESH_EVERY = 4;
      bool need_refresh = (M_active >= 2) && ((M - M_active) % REFRESH_EVERY == 0);
      if (need_refresh) {
        std::vector<double> Bw_re(size_t(n) * M_active);
        for (int j = 0; j < M_active; ++j)
          for (int i = 0; i < n; ++i)
            Bw_re[i + size_t(j) * n] = B[i + size_t(cur[j]) * n];
        std::vector<double> yw_re(Y.begin(), Y.end());
        std::fill(R_b.begin(), R_b.end(), 0.0);
        std::fill(Qty_b.begin(), Qty_b.end(), 0.0);
        ares::householder_qr_R(Bw_re.data(), n, M_active, yw_re.data(),
                               R_b.data(), M_alloc, Qty_b.data(), cur_rss);
      }

      beta_active.assign(M_active, 0.0);
      ares::solve_R_back(R_b.data(), M_alloc, M_active, Qty_b.data(), beta_active.data());

      cur_gcv = compute_gcv(cur_rss, M_active);
      rss_per_subset[M_active - 1] = cur_rss;
      gcv_per_subset[M_active - 1] = cur_gcv;
      path_subsets[M_active - 1] = cur;
      path_betas[M_active - 1] = beta_active;
      if (M_active <= gcv_cap && cur_gcv < best_gcv) {
        best_gcv = cur_gcv;
        best_size = M_active;
        best_set = cur;
        best_beta = beta_active;
      }
    }
    // Exactly fitted sizes: the smallest one, whatever their GCV values,
    // which differ by rounding only (see kExactTol).
    {
      int ex = exact_fit_size(rss_per_subset, gcv_cap, n, penalty);
      if (ex > 0 && ex != best_size && !path_subsets[ex - 1].empty()) {
        best_size = ex;
        best_gcv  = gcv_per_subset[ex - 1];
        best_set  = path_subsets[ex - 1];
        best_beta = path_betas[ex - 1];
      }
    }
    // pmethod="cv" (force_size > 0) overrides the GCV-best pick: use the
    // path subset of exactly that size if available, else fall back to GCV.
    if (force_size > 0 && force_size <= M &&
        !path_subsets[force_size - 1].empty()) {
      selected_idx = path_subsets[force_size - 1];
      final_beta   = path_betas[force_size - 1];
      final_rss    = rss_per_subset[force_size - 1];
      final_gcv    = compute_gcv(final_rss, force_size);
    } else {
      selected_idx = best_set;
      final_beta = best_beta;
      final_rss = rss_per_subset[best_size - 1];
      final_gcv = best_gcv;
    }
    // Promote per-size path to outer scope for return_path handling.
    path_subsets_outer = std::move(path_subsets);
    path_betas_outer   = std::move(path_betas);
  } else {
    // pmethod == "none": keep all M terms. The maintained outer (R, Qty)
    // is the QR of B[:, 0:M] and `rss` is the residual norm² already; just
    // back-substitute for β.
    selected_idx.resize(M);
    std::iota(selected_idx.begin(), selected_idx.end(), 0);
    std::vector<double> beta_full(M, 0.0);
    ares::solve_R_back(R.data(), nk_cap, M, Qty.data(), beta_full.data());
    final_beta = beta_full;
    final_rss = rss;
    final_gcv = compute_gcv(rss, M);
    rss_per_subset[M - 1] = rss;
    gcv_per_subset[M - 1] = final_gcv;
  }

  if (units.any) {
    units.coefs_out(final_beta, selected_idx, dirs);
    for (size_t k = 0; k < path_betas_outer.size(); ++k)
      units.coefs_out(path_betas_outer[k], path_subsets_outer[k], dirs);
    final_rss = units.ss_out(final_rss);
    final_gcv = units.ss_out(final_gcv);
    for (double& v : rss_per_subset) v = units.ss_out(v);
    for (double& v : gcv_per_subset) v = units.ss_out(v);
  }

  // Build outputs.
  //   - bx_internal holds the *transformed* basis (sqw .* B_orig). For the
  //     R side we return the *untransformed* basis so bx %*% coef directly
  //     equals the original-scale fitted value. Divide each column by sqw;
  //     rows where sqw == 0 (zero-weight obs) get 0 (their contribution to
  //     the fit was already 0 in the transformed problem).
  //   - coefs are the WLS estimates in the original basis space (because
  //     the transform is linear and the design columns scale by the same
  //     sqw): beta = (B_t' B_t)^{-1} B_t' y_t = (B' W B)^{-1} B' W y.
  int L = (int)selected_idx.size();
  NumericMatrix bx(n, L);
  for (int j = 0; j < L; ++j) {
    double f = units.term(&dirs[size_t(selected_idx[j]) * p]);
    for (int i = 0; i < n; ++i) {
      double v = B[i + size_t(selected_idx[j]) * n] * f;
      bx(i, j) = (sqw[i] > 0.0) ? v / sqw[i] : 0.0;
    }
  }
  NumericVector coefs(final_beta.begin(), final_beta.end());

  // dirs and cuts: keep ALL forward-pass rows (size M x p)
  IntegerMatrix dirs_out(M, p);
  NumericMatrix cuts_out(M, p);
  for (int t = 0; t < M; ++t)
    for (int j = 0; j < p; ++j) {
      dirs_out(t, j) = dirs[size_t(t) * p + j];
      double t_in = cuts[size_t(t) * p + j];
      cuts_out(t, j) = (dirs[size_t(t) * p + j] != 0) ? units.x_out(t_in, j)
                                                      : t_in;
    }

  IntegerVector sel(L);
  for (int j = 0; j < L; ++j) sel[j] = selected_idx[j] + 1; // 1-indexed for R

  NumericVector rss_ps(rss_per_subset.begin(), rss_per_subset.end());
  NumericVector gcv_ps(gcv_per_subset.begin(), gcv_per_subset.end());

  // Optional per-size backward path. Only meaningful when pmethod == 0 (the
  // "none" branch leaves path_*_outer empty). R-side pmethod="cv" reads
  // these to score each subset size on holdout folds.
  List path_subs_R = List::create();
  List path_coefs_R = List::create();
  if (return_path != 0 && !path_subsets_outer.empty()) {
    path_subs_R  = List(path_subsets_outer.size());
    path_coefs_R = List(path_betas_outer.size());
    for (size_t s = 0; s < path_subsets_outer.size(); ++s) {
      const auto& subs = path_subsets_outer[s];
      const auto& bets = path_betas_outer[s];
      if (subs.empty()) {
        path_subs_R[s]  = IntegerVector::create();
        path_coefs_R[s] = NumericVector::create();
      } else {
        IntegerVector iv(subs.size());
        for (size_t k = 0; k < subs.size(); ++k) iv[k] = subs[k] + 1; // 1-indexed
        path_subs_R[s] = iv;
        NumericVector nv(bets.begin(), bets.end());
        path_coefs_R[s] = nv;
      }
    }
  }

  return List::create(
    _["coefficients"]   = coefs,
    _["bx"]             = bx,
    _["dirs"]           = dirs_out,
    _["cuts"]           = cuts_out,
    _["selected.terms"] = sel,
    _["rss"]            = final_rss,
    _["gcv"]            = final_gcv,
    _["rss.per.subset"] = rss_ps,
    _["gcv.per.subset"] = gcv_ps,
    _["path.subsets"]   = path_subs_R,
    _["path.coefs"]     = path_coefs_R,
    _["nk"]             = nk_cap,
    _["thresh"]         = thresh,
    _["penalty"]        = penalty,
    _["minspan"]        = ms_reported,
    _["endspan"]        = es,
    _["degree"]         = degree,
    _["nthreads"]       = nthreads,
    _["forward_R"]      = forward_R_out,
    _["forward_Qty"]    = forward_Qty_out
  );
}

// [[Rcpp::export]]
NumericMatrix mars_basis_cpp(const NumericMatrix& xnew,
                             const IntegerMatrix& dirs,
                             const NumericMatrix& cuts,
                             const IntegerVector& selected) {
  using namespace ares;
  int n = xnew.nrow();
  int p = xnew.ncol();
  int L = selected.size();
  if (dirs.nrow() != cuts.nrow() || dirs.ncol() != cuts.ncol())
    stop("ares: dirs and cuts must have the same dimensions.");
  if (dirs.ncol() != p)
    stop("ares: ncol(xnew) does not match ncol(dirs)/ncol(cuts).");
  std::vector<double> X(size_t(n) * p);
  for (int j = 0; j < p; ++j)
    for (int i = 0; i < n; ++i)
      X[i + size_t(j) * n] = xnew(i, j);
  std::vector<int> dr(size_t(dirs.nrow()) * p);
  std::vector<double> ct(size_t(cuts.nrow()) * p);
  for (int t = 0; t < dirs.nrow(); ++t)
    for (int j = 0; j < p; ++j) {
      dr[size_t(t) * p + j] = dirs(t, j);
      ct[size_t(t) * p + j] = cuts(t, j);
    }
  NumericMatrix bx(n, L);
  std::vector<double> col(n);
  for (int k = 0; k < L; ++k) {
    int term_id = selected[k] - 1;
    if (term_id < 0 || term_id >= dirs.nrow())
      stop("ares: selected.terms index out of range.");
    build_term_column(X.data(), n, p,
                      &dr[size_t(term_id) * p], &ct[size_t(term_id) * p],
                      col.data());
    for (int i = 0; i < n; ++i) bx(i, k) = col[i];
  }
  return bx;
}

// ============================================================================
// Backward-only entry: replay GCV-backward selection on a pre-computed forward
// term set (dirs, cuts, M rows). Used by R-side .ares_path to share
// one forward pass across all (penalty, nprune) cells in a (degree, nk,
// fast.k) group. Forward output is independent of penalty, so this skips
// the expensive forward-pass repetition.
//
// Returns the GCV-best subset's coefficients, bx, selected.terms, plus rss /
// gcv / per-size paths — same shape as mars_fit_cpp's pmethod="backward"
// output. force_size > 0 picks that exact size from the path; 0 = GCV-best.
// ============================================================================

// [[Rcpp::export]]
List mars_backward_only_cpp(const NumericMatrix& x_in,
                            const NumericVector& y_in,
                            const IntegerMatrix& dirs_in,
                            const NumericMatrix& cuts_in,
                            double penalty,
                            int nprune,
                            int nthreads,
                            int force_size,
                            int return_path,
                            const Rcpp::Nullable<Rcpp::NumericVector>&
                              weights_in = R_NilValue,
                            const Rcpp::Nullable<Rcpp::NumericMatrix>&
                              R_in = R_NilValue,
                            const Rcpp::Nullable<Rcpp::NumericVector>&
                              Qty_in = R_NilValue) {
  using namespace ares;
  int n = x_in.nrow();
  int p = x_in.ncol();
  int M = dirs_in.nrow();
  if (dirs_in.ncol() != p || cuts_in.ncol() != p || cuts_in.nrow() != M)
    stop("ares: dirs/cuts shape does not match x.");
  if (y_in.size() != n) stop("ares: length(y) must equal nrow(x).");
  if (M < 1) stop("ares: dirs has zero rows.");

  // Weights: same WLS-via-sqrt(w) transform as mars_fit_cpp. Default NULL
  // → sqw = 1 → byte-identical to the pre-weights backward replay.
  bool use_weights = false;
  std::vector<double> sqw(n, 1.0);
  if (weights_in.isNotNull()) {
    NumericVector w_in(weights_in);
    if (w_in.size() > 0) {
      if (w_in.size() != n)
        stop("ares: length(weights) must equal nrow(x).");
      use_weights = true;
      for (int i = 0; i < n; ++i) {
        double w = w_in[i];
        if (!std::isfinite(w) || w < 0.0)
          stop("ares: weights must be non-negative and finite.");
        sqw[i] = std::sqrt(w);
      }
    }
  }

  // The same data give the same units as in mars_fit_cpp, so a cached R / Qty
  // from there can be used as is.
  const Units units(x_in, y_in);

  // Flatten inputs.
  std::vector<double> X(size_t(n) * p);
  for (int j = 0; j < p; ++j)
    for (int i = 0; i < n; ++i)
      X[i + size_t(j) * n] = units.x_in(x_in(i, j), j);
  // Y in transformed scale.
  std::vector<double> Y(n);
  for (int i = 0; i < n; ++i) Y[i] = sqw[i] * units.y_in(y_in[i]);
  std::vector<int>    dirs(size_t(M) * p);
  std::vector<double> cuts(size_t(M) * p);
  for (int t = 0; t < M; ++t)
    for (int j = 0; j < p; ++j) {
      dirs[size_t(t) * p + j] = dirs_in(t, j);
      cuts[size_t(t) * p + j] =
        (dirs_in(t, j) != 0) ? units.x_in(cuts_in(t, j), j) : cuts_in(t, j);
    }

  // Build B (n x M) from dirs/cuts, then pre-multiply each column by sqw
  // so B holds the *transformed* basis (sqw .* B_orig). The QR / downdate
  // path below sees only B, so this single multiply propagates weighting
  // through every downstream computation.
  std::vector<double> B(size_t(n) * M, 0.0);
  for (int t = 0; t < M; ++t) {
    build_term_column(X.data(), n, p,
                      &dirs[size_t(t) * p], &cuts[size_t(t) * p],
                      B.data() + size_t(t) * n);
  }
  if (use_weights) {
    for (int t = 0; t < M; ++t) {
      double* col = B.data() + size_t(t) * n;
      for (int i = 0; i < n; ++i) col[i] *= sqw[i];
    }
  }

  // Set thread options (caller passes the effective count).
  (void)nthreads;

  std::vector<int> selected_idx;
  std::vector<double> rss_per_subset(M, NA_REAL);
  std::vector<double> gcv_per_subset(M, NA_REAL);
  double final_rss, final_gcv;
  std::vector<double> final_beta;
  std::vector<std::vector<int>>    path_subsets_outer;
  std::vector<std::vector<double>> path_betas_outer;

  auto compute_gcv = [&](double rss_val, int n_terms) {
    double C = double(n_terms) + penalty * (double(n_terms) - 1.0) / 2.0;
    double denom = 1.0 - C / double(n);
    if (denom <= 0.0) return std::numeric_limits<double>::infinity();
    return rss_val / (double(n) * denom * denom);
  };

  if (M > 1) {
    std::vector<int> cur(M);
    std::iota(cur.begin(), cur.end(), 0);
    int M_alloc = M;
    std::vector<double> R_b(size_t(M_alloc) * M_alloc, 0.0);
    std::vector<double> Qty_b(M_alloc, 0.0);
    double cur_rss;
    // Cached QR fast path (tuning): when the R-side caller passes the
    // Householder R / Qty computed in the shared-forward mars_fit_cpp call,
    // skip the redundant initial Householder pass here. Householder QR is
    // deterministic on a given (B, Y), so the cached R / Qty are byte-
    // identical to what we'd recompute. cur_rss = ||Y||^2 - ||Qty||^2
    // (matches the residue accumulator inside householder_qr_R).
    bool used_cached_qr = false;
    if (R_in.isNotNull() && Qty_in.isNotNull()) {
      NumericMatrix Rmat(R_in);
      NumericVector Qvec(Qty_in);
      if (Rmat.nrow() == M && Rmat.ncol() == M && Qvec.size() == M) {
        for (int j = 0; j < M; ++j)
          for (int i = 0; i < M; ++i)
            R_b[i + size_t(j) * M_alloc] = Rmat(i, j);
        for (int i = 0; i < M; ++i) Qty_b[i] = Qvec[i];
        double sum_Y2 = 0.0;
        for (int i = 0; i < n; ++i) sum_Y2 += Y[i] * Y[i];
        double sum_Qty2 = 0.0;
        for (int i = 0; i < M; ++i) sum_Qty2 += Qty_b[i] * Qty_b[i];
        cur_rss = sum_Y2 - sum_Qty2;
        used_cached_qr = true;
      }
    }
    if (!used_cached_qr) {
      std::vector<double> Bw(B.begin(), B.begin() + size_t(M) * n);
      std::vector<double> yw(Y.begin(), Y.end());
      ares::householder_qr_R(Bw.data(), n, M, yw.data(),
                             R_b.data(), M_alloc, Qty_b.data(), cur_rss);
    }
    int M_active = M;
    std::vector<double> beta_active(M_active, 0.0);
    ares::solve_R_back(R_b.data(), M_alloc, M_active,
                       Qty_b.data(), beta_active.data());

    double cur_gcv = compute_gcv(cur_rss, M_active);
    rss_per_subset[M_active - 1] = cur_rss;
    gcv_per_subset[M_active - 1] = cur_gcv;
    // nprune cap (BUG-032 / M1): the GCV-best subset may contain at most
    // `nprune` terms (intercept inclusive). nprune <= 0 or >= M means no cap
    // (default `nprune = nk` behaviour is byte-identical). Sizes above the cap
    // are still walked (the downdate path must reach size <= cap) but are
    // ineligible to win the GCV argmin.
    int gcv_cap = (nprune > 0 && nprune < M) ? nprune : M;
    bool best_seeded = (M_active <= gcv_cap);
    int best_size = M_active;
    double best_gcv = best_seeded ? cur_gcv
                                  : std::numeric_limits<double>::infinity();
    std::vector<int> best_set = cur;
    std::vector<double> best_beta = beta_active;

    std::vector<std::vector<int>>    path_subsets(M);
    std::vector<std::vector<double>> path_betas(M);
    path_subsets[M_active - 1] = cur;
    path_betas[M_active - 1] = beta_active;

    while (M_active > 1) {
      // Per-trial Givens downdate is fast enough serial for this entry —
      // most uses (tuning trials) are already wrapped in a
      // parallel-friendly loop at the R level.
      double best_inc = std::numeric_limits<double>::infinity();
      int best_t = -1;
      std::vector<double> R_trial(size_t(M_alloc) * M_active);
      std::vector<double> Qty_trial(M_active);
      for (int ki = 1; ki < M_active; ++ki) {
        for (int j = 0; j < M_active; ++j)
          for (int i = 0; i <= j && i < M_active; ++i)
            R_trial[i + size_t(j) * M_alloc] =
              R_b[i + size_t(j) * M_alloc];
        for (int i = 0; i < M_active; ++i) Qty_trial[i] = Qty_b[i];
        double inc = ares::qr_downdate_col(R_trial.data(), M_alloc,
                                           M_active, ki,
                                           Qty_trial.data());
        if (inc < best_inc) { best_inc = inc; best_t = ki; }
      }
      if (best_t < 0) break;
      int drop_ki = best_t;
      double commit_inc = ares::qr_downdate_col(R_b.data(), M_alloc,
                                                M_active, drop_ki,
                                                Qty_b.data());
      cur.erase(cur.begin() + drop_ki);
      cur_rss += commit_inc;
      --M_active;

      static const int REFRESH_EVERY = 4;
      bool need_refresh = (M_active >= 2) &&
                          ((M - M_active) % REFRESH_EVERY == 0);
      if (need_refresh) {
        std::vector<double> Bw_re(size_t(n) * M_active);
        for (int j = 0; j < M_active; ++j)
          for (int i = 0; i < n; ++i)
            Bw_re[i + size_t(j) * n] =
              B[i + size_t(cur[j]) * n];
        std::vector<double> yw_re(Y.begin(), Y.end());
        std::fill(R_b.begin(), R_b.end(), 0.0);
        std::fill(Qty_b.begin(), Qty_b.end(), 0.0);
        ares::householder_qr_R(Bw_re.data(), n, M_active, yw_re.data(),
                               R_b.data(), M_alloc, Qty_b.data(),
                               cur_rss);
      }

      beta_active.assign(M_active, 0.0);
      ares::solve_R_back(R_b.data(), M_alloc, M_active,
                         Qty_b.data(), beta_active.data());

      cur_gcv = compute_gcv(cur_rss, M_active);
      rss_per_subset[M_active - 1] = cur_rss;
      gcv_per_subset[M_active - 1] = cur_gcv;
      path_subsets[M_active - 1] = cur;
      path_betas[M_active - 1] = beta_active;
      if (M_active <= gcv_cap && cur_gcv < best_gcv) {
        best_gcv = cur_gcv;
        best_size = M_active;
        best_set = cur;
        best_beta = beta_active;
      }
    }

    // Exactly fitted sizes: the smallest one, whatever their GCV values,
    // which differ by rounding only (see kExactTol).
    {
      int ex = exact_fit_size(rss_per_subset, gcv_cap, n, penalty);
      if (ex > 0 && ex != best_size && !path_subsets[ex - 1].empty()) {
        best_size = ex;
        best_gcv  = gcv_per_subset[ex - 1];
        best_set  = path_subsets[ex - 1];
        best_beta = path_betas[ex - 1];
      }
    }
    if (force_size > 0 && force_size <= M &&
        !path_subsets[force_size - 1].empty()) {
      selected_idx = path_subsets[force_size - 1];
      final_beta   = path_betas[force_size - 1];
      final_rss    = rss_per_subset[force_size - 1];
      final_gcv    = compute_gcv(final_rss, force_size);
    } else {
      selected_idx = best_set;
      final_beta = best_beta;
      final_rss = rss_per_subset[best_size - 1];
      final_gcv = best_gcv;
    }
    path_subsets_outer = std::move(path_subsets);
    path_betas_outer   = std::move(path_betas);
  } else {
    // M == 1: only intercept. With the sqw transform, B[:, 0] = sqw and
    // Y = sqw .* y, so the OLS solution on (B, Y) yields the weighted mean
    // of y; the residual norm² is the weighted RSS = sum w_i (y_i - mean)^2.
    // Reduces exactly to mean(y) and sum (y - mean)^2 when sqw == 1.
    selected_idx = {0};
    double dot_sqw_Y = 0.0;
    double sw2 = 0.0;
    for (int i = 0; i < n; ++i) {
      dot_sqw_Y += sqw[i] * Y[i];
      sw2 += sqw[i] * sqw[i];
    }
    double mean_y = (sw2 > 0.0) ? dot_sqw_Y / sw2 : 0.0;
    final_beta = {mean_y};
    double rss = 0.0;
    for (int i = 0; i < n; ++i) {
      double r = Y[i] - mean_y * sqw[i];
      rss += r * r;
    }
    final_rss = rss;
    final_gcv = compute_gcv(rss, 1);
    rss_per_subset[0] = rss;
    gcv_per_subset[0] = final_gcv;
  }

  if (units.any) {
    units.coefs_out(final_beta, selected_idx, dirs);
    for (size_t k = 0; k < path_betas_outer.size(); ++k)
      units.coefs_out(path_betas_outer[k], path_subsets_outer[k], dirs);
    final_rss = units.ss_out(final_rss);
    final_gcv = units.ss_out(final_gcv);
    for (double& v : rss_per_subset) v = units.ss_out(v);
    for (double& v : gcv_per_subset) v = units.ss_out(v);
  }

  // Build outputs. Untransform bx by dividing each column by sqw so the
  // returned basis is on the original scale (consistent with mars_basis_cpp).
  int L = (int)selected_idx.size();
  NumericMatrix bx_out(n, L);
  for (int j = 0; j < L; ++j) {
    double f = units.term(&dirs[size_t(selected_idx[j]) * p]);
    for (int i = 0; i < n; ++i) {
      double v = B[i + size_t(selected_idx[j]) * n] * f;
      bx_out(i, j) = (sqw[i] > 0.0) ? v / sqw[i] : 0.0;
    }
  }
  NumericVector coefs(final_beta.begin(), final_beta.end());

  IntegerVector sel(L);
  for (int j = 0; j < L; ++j) sel[j] = selected_idx[j] + 1;
  NumericVector rss_ps(rss_per_subset.begin(), rss_per_subset.end());
  NumericVector gcv_ps(gcv_per_subset.begin(), gcv_per_subset.end());

  List path_subs_R = List::create();
  List path_coefs_R = List::create();
  if (return_path != 0 && !path_subsets_outer.empty()) {
    path_subs_R  = List(path_subsets_outer.size());
    path_coefs_R = List(path_betas_outer.size());
    for (size_t s = 0; s < path_subsets_outer.size(); ++s) {
      const auto& subs = path_subsets_outer[s];
      const auto& bets = path_betas_outer[s];
      if (subs.empty()) {
        path_subs_R[s]  = IntegerVector::create();
        path_coefs_R[s] = NumericVector::create();
      } else {
        IntegerVector iv(subs.size());
        for (size_t k = 0; k < subs.size(); ++k) iv[k] = subs[k] + 1;
        path_subs_R[s] = iv;
        NumericVector nv(bets.begin(), bets.end());
        path_coefs_R[s] = nv;
      }
    }
  }
  // nprune is enforced above via gcv_cap in the backward GCV argmin
  // (BUG-032 / M1); no further action needed here.

  return List::create(
    _["coefficients"]   = coefs,
    _["bx"]             = bx_out,
    _["selected.terms"] = sel,
    _["rss"]            = final_rss,
    _["gcv"]            = final_gcv,
    _["rss.per.subset"] = rss_ps,
    _["gcv.per.subset"] = gcv_ps,
    _["path.subsets"]   = path_subs_R,
    _["path.coefs"]     = path_coefs_R,
    _["penalty"]        = penalty
  );
}

