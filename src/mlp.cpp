// roadrunner -- src/mlp.cpp
//
// The engine of mlp(): a fully connected feed-forward network trained by
// L-BFGS (full batch) or Adam (mini-batches).
//
// The mathematics is specified in Lean in dev/lean/core/RR/Mlp (see
// dev/lean/core/README-mlp.md): the forward pass `eval`, the backward pass
// `back`, the objective `obj` and its gradient `grad`, the two-loop recursion
// `twoLoop`, the line search `backtrack` and the Adam step `adamStep`. The
// names in the comments below refer to those definitions, and
// tests/testthat/test-lean-mlp.R compares this file with R copies of them.
//
// Parameters are one vector: for each layer in turn the weight matrix W
// (units x inputs, stored by column, so the weights leaving one input are
// contiguous) and then the biases.
//
// Threads. The rows of a batch are cut into lanes whose number depends only
// on the number of rows and parameters. Each lane adds up its rows in order,
// and the lanes are added in order, so the result does not depend on the
// number of threads.
#include "fpcontract.h"  // first: no fused multiply-add
#include <Rcpp.h>
#include <RcppParallel.h>

#include "rr_simd.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

// [[Rcpp::depends(RcppParallel)]]

namespace {

enum Act { ACT_RELU = 0, ACT_TANH = 1, ACT_LOGISTIC = 2, ACT_IDENTITY = 3 };
enum Family { FAM_GAUSSIAN = 0, FAM_BINOMIAL = 1, FAM_MULTINOMIAL = 2 };

struct MlpView;
struct Shape {
  std::vector<int> size;            // inputs, hidden widths, outputs
  std::vector<std::size_t> woff;    // offset of W of each layer
  std::vector<std::size_t> boff;    // offset of b of each layer
  std::size_t npar = 0;
  int nlayer = 0;                   // number of weight matrices
  int maxw = 0;
  std::size_t acts = 0;             // doubles needed for the activations of one row
  std::vector<std::size_t> aoff;    // offset of the activations of each layer's output

  explicit Shape(const Rcpp::IntegerVector& s) : size(s.begin(), s.end()) {
    nlayer = (int)size.size() - 1;
    woff.resize(nlayer);
    boff.resize(nlayer);
    aoff.resize(nlayer);
    for (int l = 0; l < nlayer; ++l) {
      woff[l] = npar;
      npar += (std::size_t)size[l] * size[l + 1];
      boff[l] = npar;
      npar += size[l + 1];
      aoff[l] = acts;
      acts += size[l + 1];
      maxw = std::max(maxw, size[l + 1]);
    }
    maxw = std::max(maxw, size[0]);
  }
  inline struct MlpView view(int act) const;
};

inline double sigmoid(double t) {
  if (t >= 0) {
    double e = std::exp(-t);
    return 1.0 / (1.0 + e);
  }
  double e = std::exp(t);
  return e / (1.0 + e);
}

inline double softplus(double t) {
  return (t > 0 ? t : 0.0) + std::log1p(std::exp(-std::fabs(t)));
}

// What the per-row kernels (mlp_kernels.h) see of a network and of a batch.
struct MlpView {
  int nlayer, act;
  std::size_t acts, maxw;   // doubles of activations per row; the largest width
  const int* size;
  const std::size_t* woff;
  const std::size_t* boff;
  const std::size_t* aoff;
};
struct MlpLane {
  const MlpView* view;
  const double* theta;
  const double* xt;
  const double* yt;
  const double* w;
  const int* idx;       // the rows of the batch (nullptr: 0..nb-1)
  std::size_t nb, npar;
  int lanes, p, k, family;
  double* g;            // lanes x npar, or nullptr
  double* lane_loss;
  double* lane_w;
};
struct MlpKernels {
  void (*forward)(const MlpView&, const double*, const double* const*, int, bool, double*);
  void (*lane)(const MlpLane&, std::size_t, double*, double*, double*);
};
// The solvers' loops over whole parameter vectors (mlp_vectors.h).
struct MlpVectors {
  double (*dot)(std::size_t n, const double* x, const double* y);
  double (*maxabs)(std::size_t n, const double* x);
  void (*move)(std::size_t n, const double* x, double a, const double* d, double* out);
  double (*step)(std::size_t n, const double* q, double a, const double* x, double c, double* out,
                 const double* z);
  double (*pair)(std::size_t n, double a, const double* d, const double* g1, const double* g0,
                 double* s, double* y, double* yy);
  void (*sum)(std::size_t n, int m, const double* G, double* g);
  double (*penalty)(std::size_t n, double alpha, const double* W, double c, double* g);
  void (*adam)(std::size_t n, double a, double beta1, double beta2, double eps, const double* g,
               double* mom, double* vel, double* theta);
};

// The loss of one row and its derivative in the output (Lean: sqLoss/sqDelta,
// binLoss/binDelta, mnLoss/mnDelta). `d` receives the derivative.
__attribute__((noinline)) double mlp_loss_delta(int family, int k, const double* o,
                                                const double* y, double* d) {
  double loss = 0.0;
  if (family == FAM_GAUSSIAN) {
    for (int j = 0; j < k; ++j) {
      d[j] = o[j] - y[j];
      loss += d[j] * d[j] / 2.0;
    }
  } else if (family == FAM_BINOMIAL) {
    loss = softplus(o[0]) - y[0] * o[0];
    d[0] = sigmoid(o[0]) - y[0];
  } else {
    double mx = o[0];
    for (int j = 1; j < k; ++j) mx = o[j] > mx ? o[j] : mx;
    double se = 0.0;
    for (int j = 0; j < k; ++j) {
      d[j] = std::exp(o[j] - mx);
      se += d[j];
    }
    double lse = mx + std::log(se), yo = 0.0;
    for (int j = 0; j < k; ++j) {
      d[j] = d[j] / se - y[j];
      yo += y[j] * o[j];
    }
    loss = lse - yo;
  }
  return loss;
}

#if defined(__x86_64__) && !defined(_WIN32)
#define MLP_HAVE_AVX2 1
#else
#define MLP_HAVE_AVX2 0
#endif

#define MLP_NS base
#if defined(__AVX__)
#define MLP_WIDE 1
#else
#define MLP_WIDE 0
#endif
#include "mlp_kernels.h"
#include "mlp_vectors.h"
#undef MLP_NS
#undef MLP_WIDE

#if MLP_HAVE_AVX2
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
#define MLP_NS avx2
#define MLP_WIDE 1
#include "mlp_kernels.h"
#include "mlp_vectors.h"
#undef MLP_NS
#undef MLP_WIDE
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
#endif

inline MlpView Shape::view(int act) const {
  return MlpView{nlayer, act, acts, (std::size_t)maxw, size.data(), woff.data(), boff.data(), aoff.data()};
}

#if MLP_HAVE_AVX2
bool have_avx2() {
  __builtin_cpu_init();
  return __builtin_cpu_supports("avx2");
}
const bool mlp_avx2 = have_avx2();
const MlpKernels* const mlp_best = mlp_avx2 ? &avx2::table : &base::table;
const MlpVectors* const mlp_best_vectors = mlp_avx2 ? &avx2::vectors : &base::vectors;
#else
const MlpKernels* const mlp_best = &base::table;
const MlpVectors* const mlp_best_vectors = &base::vectors;
#endif

// The kernels in use: those for this processor unless rr_simd_use_cpp(FALSE)
// asked for the default build (for the tests).
inline const MlpKernels& kernels() {
  return rr_simd::vector_build() ? *mlp_best : base::table;
}
inline const MlpVectors& vectors() {
  return rr_simd::vector_build() ? *mlp_best_vectors : base::vectors;
}
typedef void (*MlpGather)(const double* x, std::size_t ld, std::size_t m, int p,
                          const double* center, const double* scale, double* out);
inline MlpGather gather_rows() {
#if MLP_HAVE_AVX2
  if (mlp_avx2 && rr_simd::vector_build()) return avx2::gather;
#endif
  return base::gather;
}

// The units the network sees x in: (x - center) / scale, one value per column,
// or x as it is when both are missing.
struct Units {
  Rcpp::NumericVector center, scale;
  bool scaled;
  Units(const Rcpp::Nullable<Rcpp::NumericVector>& c, const Rcpp::Nullable<Rcpp::NumericVector>& s,
        int p)
      : center(0), scale(0), scaled(c.isNotNull() || s.isNotNull()) {
    if (!scaled) return;
    if (c.isNotNull()) center = Rcpp::NumericVector(c.get());
    if (s.isNotNull()) scale = Rcpp::NumericVector(s.get());
    if (center.size() != p || scale.size() != p)
      Rcpp::stop("mlp: x_center and x_scale need one value per column.");
  }
};

struct Problem {
  Shape shape;
  MlpView view;
  int act, family;
  int n, p, k;
  std::vector<double> xt;   // p x n: the rows of x, contiguous
  std::vector<double> yt;   // k x n
  std::vector<double> w;
  double alpha;
  int nthreads;

  Problem(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y,
          const Rcpp::NumericVector& w_, const Rcpp::IntegerVector& sizes, int act_,
          int family_, double alpha_, int nthreads_, const Units* units = nullptr)
      : shape(sizes), act(act_), family(family_), n(x.nrow()), p(x.ncol()), k(y.ncol()),
        xt((std::size_t)x.nrow() * x.ncol()), yt((std::size_t)y.nrow() * y.ncol()),
        w(w_.begin(), w_.end()), alpha(alpha_), nthreads(std::max(1, nthreads_)) {
    view = shape.view(act);
    if (p != shape.size[0] || k != shape.size[shape.nlayer] || (int)w.size() != n ||
        y.nrow() != n)
      Rcpp::stop("mlp: the data do not match the network.");
    const bool scaled = units && units->scaled;
    gather_rows()(x.begin(), (std::size_t)n, (std::size_t)n, p,
                  scaled ? units->center.begin() : nullptr,
                  scaled ? units->scale.begin() : nullptr, xt.data());
    for (int j = 0; j < k; ++j)
      for (int i = 0; i < n; ++i) yt[(std::size_t)i * k + j] = y(i, j);
  }
};

// The number of lanes for a batch of nb rows: a function of nb and the number
// of parameters only. A lane has about 128 rows, or fewer (at least 25) to make
// up to 8 lanes of a small batch. A batch whose work (each row costs about
// npar + 100) does not pay for starting threads is one lane.
inline int lanes_for(std::size_t nb, std::size_t npar) {
  if (nb * (npar + 100) < 80000) return 1;
  std::size_t by_rows = std::max(nb / 128, std::min<std::size_t>(8, nb / 25));
  std::size_t by_mem = (std::size_t)8000000 / std::max<std::size_t>(npar, 1);
  std::size_t nl = std::min<std::size_t>(64, std::min(by_rows, by_mem));
  return (int)std::max<std::size_t>(nl, 1);
}

struct Work {
  std::vector<double> lane_g;     // lanes x npar
  std::vector<double> lane_loss;  // lanes
  std::vector<double> lane_w;
  int lanes = 0;
};

struct LaneWorker : public RcppParallel::Worker {
  const MlpLane& args;
  const MlpKernels& ker;
  std::size_t acts, maxw;
  LaneWorker(const MlpLane& args_, const MlpKernels& ker_, std::size_t acts_, std::size_t maxw_)
      : args(args_), ker(ker_), acts(acts_), maxw(maxw_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t m = base::block_rows;   // the same in both builds
    std::vector<double> a(m * acts), d(m * maxw), e(m * maxw);
    for (std::size_t L = begin; L < end; ++L) ker.lane(args, L, a.data(), d.data(), e.data());
  }
};

// The objective (Lean: obj) and, when g is not null, its gradient (Lean:
// grad) over the rows idx[0..nb). Returns the objective; *sw_out receives the
// total weight of the batch.
double objgrad(const Problem& pr, const double* theta, const int* idx, std::size_t nb,
               double* g, Work& wk, double* sw_out = nullptr) {
  const Shape& s = pr.shape;
  const int lanes = lanes_for(nb, s.npar);
  if (wk.lanes < lanes) {
    wk.lane_loss.assign(lanes, 0.0);
    wk.lane_w.assign(lanes, 0.0);
    wk.lanes = lanes;
  }
  if (g && wk.lane_g.size() < (std::size_t)lanes * s.npar)
    wk.lane_g.resize((std::size_t)lanes * s.npar);
  MlpLane args{&pr.view, theta, pr.xt.data(), pr.yt.data(), pr.w.data(), idx, nb, s.npar, lanes,
               pr.p, pr.k, pr.family, g ? wk.lane_g.data() : nullptr, wk.lane_loss.data(),
               wk.lane_w.data()};
  LaneWorker worker(args, kernels(), s.acts, (std::size_t)s.maxw);
  if (pr.nthreads > 1 && lanes > 1)
    RcppParallel::parallelFor(0, (std::size_t)lanes, worker, 1, pr.nthreads);
  else
    worker(0, (std::size_t)lanes);
  double loss = 0.0, sw = 0.0;
  for (int L = 0; L < lanes; ++L) {
    loss += wk.lane_loss[L];
    sw += wk.lane_w[L];
  }
  // the penalty: alpha / 2 times the squared weights (not the biases)
  const MlpVectors& vec = vectors();
  const double inv = 1.0 / sw;
  double pen = 0.0;
  if (g) vec.sum(s.npar, lanes, wk.lane_g.data(), g);
  for (int l = 0; l < s.nlayer; ++l) {
    const double* W = theta + s.woff[l];
    const std::size_t m = (std::size_t)s.size[l] * s.size[l + 1];
    if (g) {
      pen += vec.penalty(m, pr.alpha, W, inv, g + s.woff[l]);
      for (int j = 0; j < s.size[l + 1]; ++j) g[s.boff[l] + j] *= inv;
    } else {
      pen += vec.dot(m, W, W);
    }
  }
  if (sw_out) *sw_out = sw;
  return (loss + pr.alpha / 2.0 * pen) / sw;
}

// The permutation of epoch `epoch` (from 1): the generator is stepped on from
// the seed, so epoch e needs the state left by epoch e - 1.
struct Shuffler {
  std::uint64_t state;
  explicit Shuffler(int seed) : state((std::uint64_t)(std::uint32_t)seed) {}
  std::uint64_t next() {  // splitmix64
    std::uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  void shuffle(std::vector<int>& v) {
    const int n = (int)v.size();
    for (int i = 0; i < n; ++i) v[i] = i;
    for (int i = n - 1; i > 0; --i) {
      const double u = (double)(next() >> 11) * (1.0 / 9007199254740992.0);
      int j = (int)(u * (i + 1));
      if (j > i) j = i;
      std::swap(v[i], v[j]);
    }
  }
};

}  // namespace

// The objective and gradient at theta over the rows `rows` (0-based; all rows
// when empty). For the tests.
// [[Rcpp::export]]
Rcpp::List mlp_grad_cpp(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y,
                        const Rcpp::NumericVector& w, const Rcpp::IntegerVector& sizes,
                        int act, int family, double alpha, const Rcpp::NumericVector& theta,
                        const Rcpp::IntegerVector& rows, int nthreads = 1) {
  Problem pr(x, y, w, sizes, act, family, alpha, nthreads);
  if ((std::size_t)theta.size() != pr.shape.npar) Rcpp::stop("mlp: wrong number of parameters.");
  Work wk;
  Rcpp::NumericVector g(pr.shape.npar);
  const bool all = rows.size() == 0;
  const double f = objgrad(pr, theta.begin(), all ? nullptr : rows.begin(),
                           all ? (std::size_t)pr.n : (std::size_t)rows.size(), g.begin(), wk);
  return Rcpp::List::create(Rcpp::Named("objective") = f, Rcpp::Named("gradient") = g);
}

// The outputs of the network (before the output transformation), n x k. With
// x_center and x_scale (one value per column, both or neither) the network
// sees (x - x_center) / x_scale.
// [[Rcpp::export]]
Rcpp::NumericMatrix mlp_predict_cpp(const Rcpp::NumericMatrix& x,
                                    const Rcpp::IntegerVector& sizes, int act,
                                    const Rcpp::NumericVector& theta, int nthreads = 1,
                                    Rcpp::Nullable<Rcpp::NumericVector> x_center = R_NilValue,
                                    Rcpp::Nullable<Rcpp::NumericVector> x_scale = R_NilValue) {
  Shape s(sizes);
  if ((std::size_t)theta.size() != s.npar) Rcpp::stop("mlp: wrong number of parameters.");
  const int n = x.nrow(), p = x.ncol(), k = s.size[s.nlayer];
  if (p != s.size[0]) Rcpp::stop("mlp: wrong number of columns.");
  const Units units(x_center, x_scale, p);
  Rcpp::NumericMatrix out(n, k);
  const MlpView view = s.view(act);
  struct PW : public RcppParallel::Worker {
    const Shape& s; const MlpView& view; const MlpKernels& ker; MlpGather gather; const double* theta;
    const double* x; double* out; int n, p, k;
    const double* center; const double* scale;   // both nullptr: x as it is
    bool regular;
    PW(const Shape& s_, const MlpView& v_, const MlpKernels& ker_, MlpGather gather_,
       const double* th, const double* x_, double* o, int n_, int p_, int k_, const double* c_,
       const double* d_)
        : s(s_), view(v_), ker(ker_), gather(gather_), theta(th), x(x_), out(o), n(n_), p(p_),
          k(k_), center(c_), scale(d_), regular(base::plain(v_, th)) {}
    void operator()(std::size_t begin, std::size_t end) {
      const int B = base::block_rows;
      std::vector<double> a(B * s.acts), rows((std::size_t)B * p);
      const double* xr[base::block_rows];
      for (int q = 0; q < B; ++q) xr[q] = rows.data() + (std::size_t)q * p;
      for (std::size_t i = begin; i < end; i += B) {
        const int m = (int)std::min<std::size_t>(B, end - i);
        gather(x + i, (std::size_t)n, (std::size_t)m, p, center, scale, rows.data());
        ker.forward(view, theta, xr, m, regular, a.data());
        for (int q = 0; q < m; ++q) {
          const double* o = a.data() + q * s.acts + s.aoff[s.nlayer - 1];
          for (int j = 0; j < k; ++j) out[(std::size_t)j * n + i + q] = o[j];
        }
      }
    }
  } worker(s, view, kernels(), gather_rows(), theta.begin(), x.begin(), out.begin(), n, p, k,
           units.scaled ? units.center.begin() : nullptr,
           units.scaled ? units.scale.begin() : nullptr);
  if (nthreads > 1 && n > 256) RcppParallel::parallelFor(0, (std::size_t)n, worker, 256, nthreads);
  else worker(0, (std::size_t)n);
  return out;
}

// The row orders of the first `epochs` epochs for a seed (0-based), one
// column per epoch. For the tests.
// [[Rcpp::export]]
Rcpp::IntegerMatrix mlp_perm_cpp(int seed, int n, int epochs) {
  Shuffler sh(seed);
  std::vector<int> v(n);
  Rcpp::IntegerMatrix out(n, epochs);
  for (int e = 0; e < epochs; ++e) {
    sh.shuffle(v);
    std::copy(v.begin(), v.end(), out.begin() + (std::size_t)e * n);
  }
  return out;
}

// For each column of x, the sum over the rows of w (x - center)^2, in four
// partial sums.
// [[Rcpp::export]]
Rcpp::NumericVector mlp_spread_cpp(const Rcpp::NumericMatrix& x, const Rcpp::NumericVector& w,
                                   const Rcpp::NumericVector& center) {
  const int n = x.nrow(), p = x.ncol();
  if (w.size() != n || center.size() != p) Rcpp::stop("mlp: w or center has the wrong length.");
  Rcpp::NumericVector out(p);
  const double* pw = w.begin();
  for (int j = 0; j < p; ++j) {
    const double* col = x.begin() + (std::size_t)j * n;
    const double c = center[j];
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int i = 0;
    for (; i + 4 <= n; i += 4) {
      const double d0 = col[i] - c, d1 = col[i + 1] - c, d2 = col[i + 2] - c, d3 = col[i + 3] - c;
      s0 += pw[i] * (d0 * d0);
      s1 += pw[i + 1] * (d1 * d1);
      s2 += pw[i + 2] * (d2 * d2);
      s3 += pw[i + 3] * (d3 * d3);
    }
    double s = (s0 + s1) + (s2 + s3);
    for (; i < n; ++i) s += pw[i] * ((col[i] - c) * (col[i] - c));
    out[j] = s;
  }
  return out;
}

// Fit. solver 0: L-BFGS, 1: Adam. With x_center and x_scale the network sees
// (x - x_center) / x_scale, as in mlp_predict_cpp().
// status: 0 the iteration limit was reached, 1 the stopping rule was met,
//         2 the line search found no step (L-BFGS), 3 the objective is not finite.
// [[Rcpp::export]]
Rcpp::List mlp_fit_cpp(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y,
                       const Rcpp::NumericVector& w, const Rcpp::IntegerVector& sizes,
                       int act, int family, double alpha, const Rcpp::NumericVector& theta0,
                       int solver, const Rcpp::NumericVector& ctrl, int nthreads = 1,
                       Rcpp::Nullable<Rcpp::NumericVector> x_center = R_NilValue,
                       Rcpp::Nullable<Rcpp::NumericVector> x_scale = R_NilValue) {
  // ctrl: max_iter, tol, then for L-BFGS memory, gtol, max_ls, then for Adam
  // batch_size, lr, beta1, beta2, eps, n_iter_no_change, shuffle, seed
  if (ctrl.size() != 13) Rcpp::stop("mlp: wrong control vector.");
  const int max_iter = (int)ctrl[0];
  const double tol = ctrl[1];
  const int memory = (int)ctrl[2];
  const double gtol = ctrl[3];
  const int max_ls = (int)ctrl[4];
  const int batch_size = (int)ctrl[5];
  const double lr = ctrl[6], beta1 = ctrl[7], beta2 = ctrl[8], eps = ctrl[9];
  const int n_iter_no_change = (int)ctrl[10];
  const bool shuffle = ctrl[11] != 0.0;
  const int seed = (int)ctrl[12];
  const Units units(x_center, x_scale, x.ncol());
  Problem pr(x, y, w, sizes, act, family, alpha, nthreads, &units);
  const std::size_t P = pr.shape.npar;
  const MlpVectors& vec = vectors();
  if ((std::size_t)theta0.size() != P) Rcpp::stop("mlp: wrong number of parameters.");
  Work wk;
  std::vector<double> theta(theta0.begin(), theta0.end());
  std::vector<double> curve;
  int status = 0, iter = 0;
  double fbest = 0.0;

  if (solver == 0) {
    // ---- L-BFGS (Lean: twoLoop, direction, push, Armijo, backtrack) --------
    std::vector<double> g(P), gn(P), d(P), tn(P), q(P);
    std::vector<std::vector<double> > S, Y;   // newest first
    std::vector<double> rho, al;
    double gamma = 1.0;                       // y's / y'y of the newest pair
    double f = objgrad(pr, theta.data(), nullptr, pr.n, g.data(), wk);
    curve.push_back(f);
    if (!std::isfinite(f)) status = 3;
    const double c1 = 1e-4;
    while (status == 0 && iter < max_iter) {
      if (vec.maxabs(P, g.data()) <= gtol) { status = 1; break; }
      // two-loop recursion: q = g, then q -= al_i y_i from the newest pair to
      // the oldest, q *= gamma, q += (al_i - be_i) s_i back to the newest, and
      // d = -q. Each step also returns the dot product the next one needs; the
      // last returns g'd.
      const int m = (int)S.size();
      double gd, t0 = 1.0;
      if (m == 0) {
        for (std::size_t t = 0; t < P; ++t) d[t] = -g[t];
        gd = vec.dot(P, g.data(), d.data());
        t0 = std::min(1.0, 1.0 / std::sqrt(vec.dot(P, g.data(), g.data())));
      } else {
        al.assign(m, 0.0);
        const double* from = g.data();
        double dt = vec.dot(P, S[0].data(), from);
        for (int i = 0; i < m; ++i) {
          const bool last = i + 1 == m;
          al[i] = rho[i] * dt;
          dt = vec.step(P, from, -al[i], Y[i].data(), last ? gamma : 1.0, q.data(),
                        last ? Y[i].data() : S[i + 1].data());
          from = q.data();
        }
        for (int i = m - 1; i > 0; --i) {
          const double be = rho[i] * dt;
          dt = vec.step(P, q.data(), al[i] - be, S[i].data(), 1.0, q.data(), Y[i - 1].data());
        }
        gd = vec.step(P, q.data(), al[0] - rho[0] * dt, S[0].data(), -1.0, d.data(), g.data());
      }
      // backtracking line search
      double step = t0, fn = 0.0;
      bool ok = false;
      for (int ls = 0; ls <= max_ls; ++ls) {
        vec.move(P, theta.data(), step, d.data(), tn.data());
        fn = objgrad(pr, tn.data(), nullptr, pr.n, gn.data(), wk);
        if (std::isfinite(fn) && fn <= f + c1 * step * gd) { ok = true; break; }
        step /= 2.0;
      }
      if (!ok) { status = 2; break; }
      ++iter;
      // the new pair
      std::vector<double> s(P), yv(P);
      double yy;
      const double ys = vec.pair(P, step, d.data(), gn.data(), g.data(), s.data(), yv.data(), &yy);
      if (1e-10 * yy < ys) {
        S.insert(S.begin(), std::move(s));
        Y.insert(Y.begin(), std::move(yv));
        rho.insert(rho.begin(), 1.0 / ys);
        gamma = ys / yy;
        if ((int)S.size() > memory) { S.pop_back(); Y.pop_back(); rho.pop_back(); }
      }
      const double rel = (f - fn) / std::max(std::max(std::fabs(f), std::fabs(fn)), 1.0);
      theta.swap(tn);
      g.swap(gn);
      f = fn;
      curve.push_back(f);
      if (rel <= tol) { status = 1; break; }
      if (iter % 16 == 0) Rcpp::checkUserInterrupt();
    }
    fbest = f;
  } else {
    // ---- Adam (Lean: adamM, adamV, adamStep) --------------------------------
    std::vector<double> g(P), mom(P, 0.0), vel(P, 0.0);
    std::vector<int> perm(pr.n);
    for (int i = 0; i < pr.n; ++i) perm[i] = i;
    Shuffler sh(seed);
    double sw_all = 0.0;
    for (int i = 0; i < pr.n; ++i) sw_all += pr.w[i];
    const int bs = std::max(1, std::min(batch_size, pr.n));
    double best = R_PosInf, b1t = 1.0, b2t = 1.0;
    int no_improve = 0;
    while (iter < max_iter) {
      if (shuffle) sh.shuffle(perm);
      double acc = 0.0;
      bool bad = false;
      for (int start = 0; start < pr.n; start += bs) {
        const int nb = std::min(bs, pr.n - start);
        double swb = 0.0;
        const double f = objgrad(pr, theta.data(), perm.data() + start, nb, g.data(), wk, &swb);
        if (swb <= 0.0) continue;   // a batch with no weight
        if (!std::isfinite(f)) { bad = true; break; }
        acc += f * swb;
        b1t *= beta1;
        b2t *= beta2;
        const double a = lr * std::sqrt(1.0 - b2t) / (1.0 - b1t);
        vec.adam(P, a, beta1, beta2, eps, g.data(), mom.data(), vel.data(), theta.data());
      }
      if (bad) { status = 3; break; }
      ++iter;
      const double loss = acc / sw_all;
      curve.push_back(loss);
      if (loss > best - tol) ++no_improve; else no_improve = 0;
      if (loss < best) best = loss;
      if (no_improve > n_iter_no_change) { status = 1; break; }
      Rcpp::checkUserInterrupt();
    }
    fbest = curve.empty() ? NA_REAL : curve.back();
  }
  return Rcpp::List::create(
      Rcpp::Named("theta") = Rcpp::NumericVector(theta.begin(), theta.end()),
      Rcpp::Named("loss") = fbest,
      Rcpp::Named("loss_curve") = Rcpp::NumericVector(curve.begin(), curve.end()),
      Rcpp::Named("iterations") = iter, Rcpp::Named("status") = status);
}
