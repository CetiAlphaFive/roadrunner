// roadrunner -- src/rr_rows.h
//
// Row chunks and kernels shared by the least-squares and logistic engines:
// X'VX and X'Vy accumulated over chunks of rows, a Cholesky factorisation and
// its solves.
//
// Determinism: the rows are cut into chunks whose boundaries depend only on
// the size of the problem, each chunk is summed on its own, and the caller
// adds the chunk sums in order. A result is therefore the same for every
// thread count, and nothing here calls the BLAS.
//
// Include "fpcontract.h" before this header (it must come before every other
// include of the translation unit).
#ifndef ROADRUNNER_ROWS_H
#define ROADRUNNER_ROWS_H

#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <algorithm>
#include <cmath>
#include <vector>

#include "rr_fpenv.h"

namespace rr_rows {

// Dot product with four partial sums (the order of the additions is fixed).
inline double rr_dot(const double* a, const double* b, int n) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 3 < n; i += 4) {
    s0 += a[i]     * b[i];
    s1 += a[i + 1] * b[i + 1];
    s2 += a[i + 2] * b[i + 2];
    s3 += a[i + 3] * b[i + 3];
  }
  for (; i < n; ++i) s0 += a[i] * b[i];
  return (s0 + s1) + (s2 + s3);
}

// The data of one fit, and the cut of its rows into chunks.
struct RowData {
  const double* X;    // n x p, column-major
  const double* y;    // n
  const double* w;    // n, or null for unit weights
  int n, p;
  int nchunk;         // chunks of rows (fixed by n and p)
  int block;          // rows worked on at a time inside a chunk

  int chunk_begin(int c) const {
    return (int)((double)n * c / nchunk);
  }
  const double* col(int j) const { return X + (std::size_t)j * n; }
};

// Runs f(chunk) for every chunk, on one thread or many.
template <typename F>
struct RowChunkWorker : public RcppParallel::Worker {
  F& f;
  rr::FpEnv fp;   // the calling thread's floating-point settings
  explicit RowChunkWorker(F& f_) : f(f_) {}
  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    for (std::size_t c = begin; c < end; ++c) f((int)c);
  }
};

template <typename F>
inline void rr_for_chunks(const RowData& d, int nthreads, F f) {
  if (nthreads == 1 || d.nchunk == 1) {
    for (int c = 0; c < d.nchunk; ++c) f(c);
  } else {
    RowChunkWorker<F> worker(f);
    RcppParallel::parallelFor(0, (std::size_t)d.nchunk, worker,
                              /*grainSize=*/1, nthreads);
  }
}

// G (p x p row-major, entries j <= k) += X'WX and c += X'Wy over the rows
// [r0, r1). `v` weights the rows in place of w when given.
inline void rr_gram_rows(const RowData& d, const double* v, int r0, int r1,
                   double* G, double* c) {
  const int p = d.p;
  std::vector<double> t(d.block);
  for (int b0 = r0; b0 < r1; b0 += d.block) {
    const int m = std::min(d.block, r1 - b0);
    for (int j = 0; j < p; ++j) {
      const double* xj = d.col(j) + b0;
      const double* tj = xj;
      if (v) {
        for (int i = 0; i < m; ++i) t[i] = v[b0 + i] * xj[i];
        tj = t.data();
      }
      double* Gj = G + (std::size_t)j * p;
      for (int k = j; k < p; ++k) Gj[k] += rr_dot(tj, d.col(k) + b0, m);
      if (c) c[j] += rr_dot(tj, d.y + b0, m);
    }
  }
}

// Lower Cholesky factor in place (row-major; the upper triangle is not read
// afterwards). False if a pivot is not positive and finite.
inline bool rr_chol(double* A, int p) {
  for (int j = 0; j < p; ++j) {
    double* Aj = A + (std::size_t)j * p;
    double dj = Aj[j] - rr_dot(Aj, Aj, j);
    if (!(dj > 0.0) || !std::isfinite(dj)) return false;
    dj = std::sqrt(dj);
    Aj[j] = dj;
    for (int i = j + 1; i < p; ++i) {
      double* Ai = A + (std::size_t)i * p;
      Ai[j] = (Ai[j] - rr_dot(Ai, Aj, j)) / dj;
    }
  }
  return true;
}

// Solve L L' x = b in place.
inline void rr_chol_solve(const double* L, int p, double* x) {
  for (int i = 0; i < p; ++i) {
    const double* Li = L + (std::size_t)i * p;
    x[i] = (x[i] - rr_dot(Li, x, i)) / Li[i];
  }
  for (int i = p - 1; i >= 0; --i) {
    double sum = x[i];
    for (int k = i + 1; k < p; ++k) sum -= L[(std::size_t)k * p + i] * x[k];
    x[i] = sum / L[(std::size_t)i * p + i];
  }
}

// |L'x|: the size of X x in the weighted norm.
inline double rr_fit_norm(const double* L, int p, const double* x) {
  double ss = 0.0;
  for (int k = 0; k < p; ++k) {
    double sum = 0.0;
    for (int i = k; i < p; ++i) sum += L[(std::size_t)i * p + k] * x[i];
    ss += sum * sum;
  }
  return std::sqrt(ss);
}

inline RowData rr_row_data(const arma::mat& X, const arma::vec& y, const arma::vec& w) {
  RowData d;
  d.X = X.memptr();
  d.y = y.memptr();
  d.w = w.n_elem ? w.memptr() : nullptr;
  d.n = (int)X.n_rows;
  d.p = (int)X.n_cols;
  // At least 4096 rows in a chunk, at most 64 chunks, and no more than
  // 256 MB for the per-chunk copies of G.
  const double mem_cap = 256.0 * 1024.0 * 1024.0 / (8.0 * d.p * d.p);
  int nchunk = std::min(64, d.n / 4096);
  if ((double)nchunk > mem_cap) nchunk = (int)mem_cap;
  d.nchunk = std::max(1, nchunk);
  // Rows at a time: the block of all columns should stay in the cache.
  d.block = std::max(32, std::min(512, 16000 / std::max(1, d.p)));
  return d;
}

// The rows of positive weight of one resample, gathered.
struct BootRows {
  arma::mat X;
  arma::vec y, w;
  std::vector<int> mult;

  // Returns the number of rows kept.
  arma::uword gather(const arma::mat& X0, const arma::vec& y0,
                     const arma::vec& w0, const int* idx) {
    const arma::uword n = X0.n_rows, p = X0.n_cols;
    mult.assign(n, 0);
    for (arma::uword i = 0; i < n; ++i) ++mult[idx[i] - 1];
    std::vector<arma::uword> pos;
    pos.reserve(n);
    for (arma::uword i = 0; i < n; ++i) {
      const double wi = (double)mult[i] * (w0.n_elem ? w0[i] : 1.0);
      if (wi > 0.0) pos.push_back(i);
    }
    const arma::uword m = pos.size();
    X.set_size(m, p);
    y.set_size(m);
    w.set_size(m);
    for (arma::uword k = 0; k < m; ++k) {
      const arma::uword i = pos[k];
      y[k] = y0[i];
      w[k] = (double)mult[i] * (w0.n_elem ? w0[i] : 1.0);
    }
    for (arma::uword j = 0; j < p; ++j) {
      const double* src = X0.colptr(j);
      double* dst = X.colptr(j);
      for (arma::uword k = 0; k < m; ++k) dst[k] = src[pos[k]];
    }
    return m;
  }
};

// Bootstrap replicates to run at the same time: no more than the threads,
// the replicates, or what about 2 GB of gathered rows (n x p doubles each)
// allow.
inline int rr_boot_workers(int nthreads, int nb, arma::uword n, arma::uword p) {
  const double per = 8.0 * (double)n * (double)p;
  const double cap = std::max(1.0, std::floor(2.0e9 / std::max(per, 1.0)));
  int w = std::max(1, std::min(nthreads, nb));
  if ((double)w > cap) w = (int)cap;
  return w;
}

}  // namespace rr_rows

#endif
