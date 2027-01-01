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

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

// [[Rcpp::depends(RcppParallel)]]

namespace {

enum Act { ACT_RELU = 0, ACT_TANH = 1, ACT_LOGISTIC = 2, ACT_IDENTITY = 3 };
enum Family { FAM_GAUSSIAN = 0, FAM_BINOMIAL = 1, FAM_MULTINOMIAL = 2 };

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
};

// y += a * x, element by element (no reduction, so any vector width gives
// the same bits).
inline void axpy(int n, double a, const double* x, double* y) {
  for (int i = 0; i < n; ++i) y[i] += a * x[i];
}

// A dot product with four fixed lanes.
inline double dot4(int n, const double* x, const double* y) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    s0 += x[i] * y[i];
    s1 += x[i + 1] * y[i + 1];
    s2 += x[i + 2] * y[i + 2];
    s3 += x[i + 3] * y[i + 3];
  }
  double s = (s0 + s1) + (s2 + s3);
  for (; i < n; ++i) s += x[i] * y[i];
  return s;
}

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

struct Problem {
  Shape shape;
  int act, family;
  int n, p, k;
  std::vector<double> xt;   // p x n: the rows of x, contiguous
  std::vector<double> yt;   // k x n
  std::vector<double> w;
  double alpha;
  int nthreads;

  Problem(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y,
          const Rcpp::NumericVector& w_, const Rcpp::IntegerVector& sizes, int act_,
          int family_, double alpha_, int nthreads_)
      : shape(sizes), act(act_), family(family_), n(x.nrow()), p(x.ncol()), k(y.ncol()),
        xt((std::size_t)x.nrow() * x.ncol()), yt((std::size_t)y.nrow() * y.ncol()),
        w(w_.begin(), w_.end()), alpha(alpha_), nthreads(std::max(1, nthreads_)) {
    for (int j = 0; j < p; ++j)
      for (int i = 0; i < n; ++i) xt[(std::size_t)i * p + j] = x(i, j);
    for (int j = 0; j < k; ++j)
      for (int i = 0; i < n; ++i) yt[(std::size_t)i * k + j] = y(i, j);
  }
};

// The forward pass for one row (Lean: eval). `a` receives the activations of
// every layer; the last block is the output of the network.
inline void forward(const Shape& s, int act, const double* theta, const double* x, double* a) {
  const double* in = x;
  for (int l = 0; l < s.nlayer; ++l) {
    const int ni = s.size[l], no = s.size[l + 1];
    const double* W = theta + s.woff[l];
    double* z = a + s.aoff[l];
    std::memcpy(z, theta + s.boff[l], sizeof(double) * no);
    for (int c = 0; c < ni; ++c) {
      const double v = in[c];
      if (v != 0.0) axpy(no, v, W + (std::size_t)c * no, z);
    }
    if (l + 1 < s.nlayer) {
      switch (act) {
        case ACT_RELU:
          for (int j = 0; j < no; ++j) z[j] = z[j] > 0.0 ? z[j] : 0.0;
          break;
        case ACT_TANH:
          for (int j = 0; j < no; ++j) z[j] = std::tanh(z[j]);
          break;
        case ACT_LOGISTIC:
          for (int j = 0; j < no; ++j) z[j] = sigmoid(z[j]);
          break;
        default:
          break;
      }
    }
    in = z;
  }
}

// The loss of one row and its derivative in the output (Lean: sqLoss/sqDelta,
// binLoss/binDelta, mnLoss/mnDelta). `d` receives the derivative.
inline double loss_delta(int family, int k, const double* o, const double* y, double* d) {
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
    for (int j = 1; j < k; ++j) mx = std::max(mx, o[j]);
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

// The backward pass for one row (Lean: back), added to `g` with weight `wi`.
// `d` holds the derivative in the output on entry; `d` and `e` are work space
// of the largest layer width.
inline void backward(const Shape& s, int act, const double* theta, const double* x,
                     const double* a, double wi, double* d, double* e, double* g) {
  for (int l = s.nlayer - 1; l >= 0; --l) {
    const int ni = s.size[l], no = s.size[l + 1];
    const double* in = l == 0 ? x : a + s.aoff[l - 1];
    double* gW = g + s.woff[l];
    double* gb = g + s.boff[l];
    // outer: d_j * a_k for the weights, d_j for the biases
    for (int j = 0; j < no; ++j) e[j] = wi * d[j];
    for (int c = 0; c < ni; ++c) {
      const double v = in[c];
      if (v != 0.0) axpy(no, v, e, gW + (std::size_t)c * no);
    }
    axpy(no, 1.0, e, gb);
    if (l == 0) break;
    // pull: sum_j d_j W_jk, times the derivative of the activation
    const double* W = theta + s.woff[l];
    for (int c = 0; c < ni; ++c) {
      const double v = in[c];
      double dv;
      switch (act) {
        case ACT_RELU: dv = v > 0.0 ? 1.0 : 0.0; break;
        case ACT_TANH: dv = 1.0 - v * v; break;
        case ACT_LOGISTIC: dv = v * (1.0 - v); break;
        default: dv = 1.0; break;
      }
      e[c] = dv == 0.0 ? 0.0 : dot4(no, d, W + (std::size_t)c * no) * dv;
    }
    std::memcpy(d, e, sizeof(double) * ni);
  }
}

// The number of lanes for a batch of nb rows: a function of nb and the number
// of parameters only.
inline int lanes_for(std::size_t nb, std::size_t npar) {
  std::size_t by_rows = nb / 128;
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
  const Problem& pr;
  const double* theta;
  const int* idx;       // the rows of the batch (nullptr: 0..nb-1)
  std::size_t nb;
  int lanes;
  bool want_grad;
  Work& wk;

  LaneWorker(const Problem& pr_, const double* theta_, const int* idx_, std::size_t nb_,
             int lanes_, bool want_grad_, Work& wk_)
      : pr(pr_), theta(theta_), idx(idx_), nb(nb_), lanes(lanes_), want_grad(want_grad_),
        wk(wk_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const Shape& s = pr.shape;
    std::vector<double> a(s.acts), d(s.maxw), e(s.maxw);
    for (std::size_t L = begin; L < end; ++L) {
      const std::size_t lo = nb * L / lanes, hi = nb * (L + 1) / lanes;
      double* g = want_grad ? wk.lane_g.data() + L * s.npar : nullptr;
      if (g) std::fill(g, g + s.npar, 0.0);
      double loss = 0.0, sw = 0.0;
      for (std::size_t r = lo; r < hi; ++r) {
        const std::size_t i = idx ? (std::size_t)idx[r] : r;
        const double wi = pr.w[i];
        sw += wi;
        if (wi == 0.0) continue;
        const double* x = pr.xt.data() + i * pr.p;
        forward(s, pr.act, theta, x, a.data());
        const double* o = a.data() + s.aoff[s.nlayer - 1];
        loss += wi * loss_delta(pr.family, pr.k, o, pr.yt.data() + i * pr.k, d.data());
        if (g) backward(s, pr.act, theta, x, a.data(), wi, d.data(), e.data(), g);
      }
      wk.lane_loss[L] = loss;
      wk.lane_w[L] = sw;
    }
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
  LaneWorker worker(pr, theta, idx, nb, lanes, g != nullptr, wk);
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
  double pen = 0.0;
  for (int l = 0; l < s.nlayer; ++l) {
    const double* W = theta + s.woff[l];
    const std::size_t m = (std::size_t)s.size[l] * s.size[l + 1];
    double q = 0.0;
    for (std::size_t t = 0; t < m; ++t) q += W[t] * W[t];
    pen += q;
  }
  if (g) {
    std::memcpy(g, wk.lane_g.data(), sizeof(double) * s.npar);
    for (int L = 1; L < lanes; ++L) axpy((int)s.npar, 1.0, wk.lane_g.data() + L * s.npar, g);
    for (int l = 0; l < s.nlayer; ++l) {
      const std::size_t m = (std::size_t)s.size[l] * s.size[l + 1];
      axpy((int)m, pr.alpha, theta + s.woff[l], g + s.woff[l]);
    }
    const double inv = 1.0 / sw;
    for (std::size_t t = 0; t < s.npar; ++t) g[t] *= inv;
  }
  if (sw_out) *sw_out = sw;
  return (loss + pr.alpha / 2.0 * pen) / sw;
}

double vdot(std::size_t n, const double* a, const double* b) {
  double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
  return s;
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

// The outputs of the network (before the output transformation), n x k.
// [[Rcpp::export]]
Rcpp::NumericMatrix mlp_predict_cpp(const Rcpp::NumericMatrix& x,
                                    const Rcpp::IntegerVector& sizes, int act,
                                    const Rcpp::NumericVector& theta, int nthreads = 1) {
  Shape s(sizes);
  if ((std::size_t)theta.size() != s.npar) Rcpp::stop("mlp: wrong number of parameters.");
  const int n = x.nrow(), p = x.ncol(), k = s.size[s.nlayer];
  if (p != s.size[0]) Rcpp::stop("mlp: wrong number of columns.");
  Rcpp::NumericMatrix out(n, k);
  struct PW : public RcppParallel::Worker {
    const Shape& s; int act; const double* theta; const double* x; double* out; int n, p, k;
    PW(const Shape& s_, int act_, const double* th, const double* x_, double* o, int n_, int p_,
       int k_) : s(s_), act(act_), theta(th), x(x_), out(o), n(n_), p(p_), k(k_) {}
    void operator()(std::size_t begin, std::size_t end) {
      std::vector<double> a(s.acts), row(p);
      for (std::size_t i = begin; i < end; ++i) {
        for (int j = 0; j < p; ++j) row[j] = x[(std::size_t)j * n + i];
        forward(s, act, theta, row.data(), a.data());
        const double* o = a.data() + s.aoff[s.nlayer - 1];
        for (int j = 0; j < k; ++j) out[(std::size_t)j * n + i] = o[j];
      }
    }
  } worker(s, act, theta.begin(), x.begin(), out.begin(), n, p, k);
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

// Fit. solver 0: L-BFGS, 1: Adam.
// status: 0 the iteration limit was reached, 1 the stopping rule was met,
//         2 the line search found no step (L-BFGS), 3 the objective is not finite.
// [[Rcpp::export]]
Rcpp::List mlp_fit_cpp(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y,
                       const Rcpp::NumericVector& w, const Rcpp::IntegerVector& sizes,
                       int act, int family, double alpha, const Rcpp::NumericVector& theta0,
                       int solver, const Rcpp::NumericVector& ctrl, int nthreads = 1) {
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
  Problem pr(x, y, w, sizes, act, family, alpha, nthreads);
  const std::size_t P = pr.shape.npar;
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
    double f = objgrad(pr, theta.data(), nullptr, pr.n, g.data(), wk);
    curve.push_back(f);
    if (!std::isfinite(f)) status = 3;
    const double c1 = 1e-4;
    while (status == 0 && iter < max_iter) {
      double gmax = 0.0;
      for (std::size_t t = 0; t < P; ++t) gmax = std::max(gmax, std::fabs(g[t]));
      if (gmax <= gtol) { status = 1; break; }
      // two-loop recursion
      const int m = (int)S.size();
      double gamma = 1.0;
      if (m > 0) gamma = vdot(P, Y[0].data(), S[0].data()) / vdot(P, Y[0].data(), Y[0].data());
      q = g;
      al.assign(m, 0.0);
      for (int i = 0; i < m; ++i) {
        al[i] = rho[i] * vdot(P, S[i].data(), q.data());
        for (std::size_t t = 0; t < P; ++t) q[t] -= al[i] * Y[i][t];
      }
      for (std::size_t t = 0; t < P; ++t) q[t] *= gamma;
      for (int i = m - 1; i >= 0; --i) {
        const double be = rho[i] * vdot(P, Y[i].data(), q.data());
        for (std::size_t t = 0; t < P; ++t) q[t] += (al[i] - be) * S[i][t];
      }
      for (std::size_t t = 0; t < P; ++t) d[t] = -q[t];
      double gd = vdot(P, g.data(), d.data());
      double t0 = 1.0;
      if (m == 0) t0 = std::min(1.0, 1.0 / std::sqrt(vdot(P, g.data(), g.data())));
      // backtracking line search
      double step = t0, fn = 0.0;
      bool ok = false;
      for (int ls = 0; ls <= max_ls; ++ls) {
        for (std::size_t t = 0; t < P; ++t) tn[t] = theta[t] + step * d[t];
        fn = objgrad(pr, tn.data(), nullptr, pr.n, gn.data(), wk);
        if (std::isfinite(fn) && fn <= f + c1 * step * gd) { ok = true; break; }
        step /= 2.0;
      }
      if (!ok) { status = 2; break; }
      ++iter;
      // the new pair
      std::vector<double> s(P), yv(P);
      for (std::size_t t = 0; t < P; ++t) { s[t] = step * d[t]; yv[t] = gn[t] - g[t]; }
      const double ys = vdot(P, yv.data(), s.data()), yy = vdot(P, yv.data(), yv.data());
      if (1e-10 * yy < ys) {
        S.insert(S.begin(), std::move(s));
        Y.insert(Y.begin(), std::move(yv));
        rho.insert(rho.begin(), 1.0 / ys);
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
        for (std::size_t t = 0; t < P; ++t) {
          mom[t] = beta1 * mom[t] + (1.0 - beta1) * g[t];
          vel[t] = beta2 * vel[t] + (1.0 - beta2) * g[t] * g[t];
          theta[t] -= a * mom[t] / (std::sqrt(vel[t]) + eps);
        }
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
