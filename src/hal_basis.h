// src/hal_basis.h
//
// The basis of hal() on several threads: hal_design_cpp() and hal_dense_cpp()
// with nthreads > 1. The knots are cut into blocks and each block is made on its
// own. The calling thread then drops the columns seen before, in the order of the
// serial code, and allocates the result; the blocks are copied into it on the
// threads. No thread but the calling one touches R. Included by hal.cpp only.
#ifndef ROADRUNNER_HAL_BASIS_H
#define ROADRUNNER_HAL_BASIS_H

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <new>
#include <utility>

namespace {

constexpr int kBasisBlock = 64;  // knots, or columns, per task

// Runs f(0), ..., f(count - 1); each thread takes the next task until none is left.
template <class F>
struct BasisWorker : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const F& f;
  const std::size_t count;
  std::atomic<std::size_t> next{0};
  std::atomic<bool> failed{false};
  BasisWorker(const F& f_, std::size_t count_) : f(f_), count(count_) {}
  void operator()(std::size_t, std::size_t) {
    fp.apply();
    try {
      for (std::size_t t; (t = next.fetch_add(1)) < count;) f(t);
    } catch (...) {
      failed = true;
    }
  }
};

template <class F>
void basis_tasks(std::size_t count, int nthreads, const F& f) {
  BasisWorker<F> w(f, count);
  const std::size_t workers = std::min(count, static_cast<std::size_t>(nthreads));
  if (workers > 1) RcppParallel::parallelFor(0, workers, w, 1, static_cast<int>(workers));
  else w(0, 1);
  if (w.failed) throw std::bad_alloc();
}

// The columns of knots from, ..., to - 1 of one coordinate set.
struct BasisBlock {
  int set, from, to;
  const int* cols;
  const double* knots;
  int d, m;
  std::vector<int> rows;
  std::vector<double> vals;     // order 1 only
  std::vector<std::size_t> at;  // column c holds cells at[c], ..., at[c + 1] - 1
  std::vector<std::uint64_t> hash;
  std::vector<char> keep;
  std::size_t out_cell = 0, out_col = 0;

  void make(const double* x, int n, bool binary, bool reduce) {
    std::vector<int> r(n);
    std::vector<double> v(binary ? 0 : n);
    at.assign(1, 0);
    for (int k = from; k < to; ++k) {
      const double* xc = x + static_cast<std::size_t>(cols[0] - 1) * n;
      double u = knots[k];
      int len = 0;
      if (binary) {
        for (int i = 0; i < n; ++i) { r[len] = i; len += xc[i] >= u; }
      } else {
        for (int i = 0; i < n; ++i) { r[len] = i; v[len] = xc[i] - u; len += xc[i] > u; }
      }
      for (int c = 1; c < d && len > 0; ++c) {
        xc = x + static_cast<std::size_t>(cols[c] - 1) * n;
        u = knots[k + static_cast<std::size_t>(c) * m];
        int w = 0;
        if (binary) {
          for (int q = 0; q < len; ++q) { const int i = r[q]; r[w] = i; w += xc[i] >= u; }
        } else {
          for (int q = 0; q < len; ++q) {
            const int i = r[q];
            r[w] = i;
            v[w] = v[q] * (xc[i] - u);
            w += xc[i] > u;
          }
        }
        len = w;
      }
      const bool kept = !reduce || (len > 0 && !(binary && len == n));
      std::uint64_t h = 0;
      if (kept) {
        rows.insert(rows.end(), r.begin(), r.begin() + len);
        if (!binary) vals.insert(vals.end(), v.begin(), v.begin() + len);
        for (int q = 0; reduce && q < len; ++q) {
          h = mix(h, static_cast<std::uint64_t>(r[q]));
          if (binary) continue;
          std::uint64_t b;
          std::memcpy(&b, &v[q], sizeof b);
          h = mix(h, b);
        }
      }
      keep.push_back(kept);
      hash.push_back(h);
      at.push_back(rows.size());
    }
  }

  bool same(std::size_t c, const BasisBlock& o, std::size_t oc) const {
    const std::size_t len = at[c + 1] - at[c];
    if (o.at[oc + 1] - o.at[oc] != len) return false;
    const int* r = rows.data() + at[c];
    if (!std::equal(r, r + len, o.rows.data() + o.at[oc])) return false;
    if (vals.empty()) return true;
    const double* v = vals.data() + at[c];
    return std::equal(v, v + len, o.vals.data() + o.at[oc]);
  }
};

Rcpp::List hal_design_threads(const Rcpp::NumericMatrix& x, const Rcpp::List& cols,
                              const Rcpp::List& knots, int order, bool reduce, int nthreads) {
  const int n = x.nrow();
  const bool binary = order == 0;
  std::vector<Rcpp::IntegerVector> cs;  // these two keep converted vectors alive
  std::vector<Rcpp::NumericMatrix> us;
  std::vector<BasisBlock> blocks;
  for (R_xlen_t t = 0; t < cols.size(); ++t) {
    cs.push_back(Rcpp::IntegerVector(cols[t]));
    us.push_back(Rcpp::NumericMatrix(static_cast<SEXP>(knots[t])));
    const int d = cs.back().size(), m = us.back().nrow();
    if (us.back().ncol() != d) Rcpp::stop("hal: a knot matrix has the wrong number of columns.");
    for (int from = 0; from < m; from += kBasisBlock) {
      BasisBlock b;
      b.set = static_cast<int>(t) + 1;
      b.from = from;
      b.to = std::min(m, from + kBasisBlock);
      b.cols = cs.back().begin();
      b.knots = us.back().begin();
      b.d = d;
      b.m = m;
      blocks.push_back(std::move(b));
    }
  }
  const double* xp = x.begin();
  basis_tasks(blocks.size(), nthreads,
              [&](std::size_t t) { blocks[t].make(xp, n, binary, reduce); });
  Rcpp::checkUserInterrupt();

  // drop repeated columns, and place the others
  std::unordered_map<std::uint64_t, std::vector<std::pair<std::size_t, std::size_t>>> seen;
  std::size_t cells = 0, ncol = 0;
  for (std::size_t t = 0; t < blocks.size(); ++t) {
    BasisBlock& b = blocks[t];
    b.out_cell = cells;
    b.out_col = ncol;
    for (std::size_t c = 0; c < b.keep.size(); ++c) {
      if (!b.keep[c]) continue;
      if (reduce) {
        auto& bucket = seen[b.hash[c]];
        for (const auto& s : bucket)
          if (b.same(c, blocks[s.first], s.second)) { b.keep[c] = 0; break; }
        if (!b.keep[c]) continue;
        bucket.emplace_back(t, c);
      }
      cells += b.at[c + 1] - b.at[c];
      ++ncol;
    }
  }

  Rcpp::IntegerVector oi(Rcpp::no_init(static_cast<R_xlen_t>(cells)));
  Rcpp::NumericVector ox(Rcpp::no_init(static_cast<R_xlen_t>(cells)));
  Rcpp::NumericVector op(static_cast<R_xlen_t>(ncol + 1));
  Rcpp::IntegerVector oset(static_cast<R_xlen_t>(ncol)), oknot(static_cast<R_xlen_t>(ncol));
  int *pi = oi.begin(), *pset = oset.begin(), *pknot = oknot.begin();
  double *px = ox.begin(), *pp = op.begin();
  basis_tasks(blocks.size(), nthreads, [&](std::size_t t) {
    BasisBlock& b = blocks[t];
    std::size_t w = b.out_cell, j = b.out_col;
    for (std::size_t c = 0; c < b.keep.size(); ++c) {
      if (!b.keep[c]) continue;
      const std::size_t lo = b.at[c], len = b.at[c + 1] - lo;
      std::copy_n(b.rows.data() + lo, len, pi + w);
      if (binary) std::fill_n(px + w, len, 1.0);
      else std::copy_n(b.vals.data() + lo, len, px + w);
      w += len;
      pset[j] = b.set;
      pknot[j] = b.from + static_cast<int>(c) + 1;
      pp[++j] = static_cast<double>(w);
    }
    std::vector<int>().swap(b.rows);
    std::vector<double>().swap(b.vals);
  });
  return Rcpp::List::create(
    Rcpp::Named("i") = oi, Rcpp::Named("p") = op, Rcpp::Named("x") = ox,
    Rcpp::Named("set") = oset, Rcpp::Named("knot") = oknot, Rcpp::Named("n") = n);
}

Rcpp::NumericMatrix hal_dense_threads(const Rcpp::IntegerVector& i, const Rcpp::NumericVector& p,
                                      const Rcpp::NumericVector& x, int n, int nthreads) {
  const std::size_t nc = p.size() - 1;
  Rcpp::NumericMatrix out(Rcpp::no_init(n, static_cast<int>(nc)));
  const int* ip = i.begin();
  const double *pp = p.begin(), *xp = x.begin();
  double* op = out.begin();
  basis_tasks((nc + kBasisBlock - 1) / kBasisBlock, nthreads, [&](std::size_t t) {
    for (std::size_t j = t * kBasisBlock; j < std::min(nc, (t + 1) * kBasisBlock); ++j) {
      double* col = op + j * n;
      std::fill_n(col, n, 0.0);
      const std::size_t hi = static_cast<std::size_t>(pp[j + 1]);
      for (std::size_t k = static_cast<std::size_t>(pp[j]); k < hi; ++k) col[ip[k]] = xp[k];
    }
  });
  return out;
}

}  // namespace

#endif
