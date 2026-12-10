// src/ferns.cpp
//
// Random ferns classifier (Ozuysal et al. 2010; Kursa 2014, JSS 61(10)).
//
// A fern of depth D is a list of D binary tests. Each test picks a predictor
// uniformly at random (with replacement across the D levels) and a random
// split for it:
//   * real-valued column:      bit = x < (x[i] + x[j]) / 2, rows i, j drawn
//                              uniformly from the training rows where x is
//                              observed;
//   * integer / ordered column: bit = x < x[r], one such row r;
//   * unordered factor with L levels: bit = level in S, where S is a random
//     level subset coded as a bit mask drawn uniformly from 1 .. 2^(L-1) - 1
//     (the last level is never in S, so each two-way partition of the levels
//     has exactly one code).
// A missing value fails every test (bit 0), and a column with no observed
// value gives a test every row fails. With no missing values, the draws are
// those over all n rows.
// The leaf of a row is sum_d bit_d << d. Each fern is trained on a bootstrap
// bag of n draws with replacement; with c_{l,y} the bag count of class y in
// leaf l (multiplicity included), c_l = sum_y c_{l,y} and n_y the bag count of
// class y, the leaf score is
//   S_{l,y} = log((1 + c_{l,y}) / (c_l + C)) - log((1 + n_y) / (n + C)),
// a smoothed class posterior in the leaf divided by the smoothed class prior
// of the bag. Out-of-bag scores of a training row are the SUM of the leaf
// scores over the ferns for which the row is out of bag; scores for new rows
// are the MEAN over all ferns.
//
// Randomness: every fern draws from its own xoshiro256** stream seeded from
// (seed, fern index), so a fit does not depend on the number of threads.
// Out-of-bag sums are always added in ascending fern order.
//
// Threading rule: no R API inside the TBB regions. Inputs are read into raw
// pointers on the main thread; workers write only to their own slots.

#include <Rcpp.h>
#include <RcppParallel.h>
#include "rr_fpenv.h"
// [[Rcpp::depends(RcppParallel)]]

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace {

// ---------------------------------------------------------------- RNG ----
inline std::uint64_t splitmix64(std::uint64_t& s) {
  std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

inline std::uint64_t rotl(std::uint64_t x, int k) {
  return (x << k) | (x >> (64 - k));
}

struct Xoshiro {
  std::uint64_t s[4];
  Xoshiro(std::uint64_t seed, std::uint64_t stream) {
    std::uint64_t sm = seed;
    std::uint64_t h = splitmix64(sm);
    sm = h ^ (0xD1B54A32D192ED03ULL * (stream + 1ULL));
    for (int i = 0; i < 4; ++i) s[i] = splitmix64(sm);
  }
  inline std::uint64_t next() {
    const std::uint64_t out = rotl(s[1] * 5ULL, 7) * 9ULL;
    const std::uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return out;
  }
  // Uniform integer in [0, range), range >= 1 (Lemire's multiply-shift with
  // rejection, on the top 32 bits).
  inline std::uint32_t below(std::uint32_t range) {
    std::uint64_t m = (next() >> 32) * static_cast<std::uint64_t>(range);
    std::uint32_t l = static_cast<std::uint32_t>(m);
    if (l < range) {
      const std::uint32_t t = static_cast<std::uint32_t>(-range) % range;
      while (l < t) {
        m = (next() >> 32) * static_cast<std::uint64_t>(range);
        l = static_cast<std::uint32_t>(m);
      }
    }
    return static_cast<std::uint32_t>(m >> 32);
  }
};

// ------------------------------------------------------------ columns ----
// A predictor column as raw pointers: exactly one of d / iv is set. For the
// fit, obs lists the rows where the column is observed (nullptr: all nobs = n
// rows).
struct Col {
  const double* d;
  const int* iv;
  const std::uint32_t* obs;
  std::uint32_t nobs;
};

// kind: 0 = threshold on a real column (mean of two rows), 1 = threshold on
// an integer-valued column (one row), 2 = level subset.
enum { KIND_REAL = 0, KIND_INT = 1, KIND_SUBSET = 2 };

// Read the columns of a data frame (list) or a numeric matrix. Main thread.
std::vector<Col> read_columns(SEXP x, int& n, int& p) {
  std::vector<Col> cols;
  if (Rf_isMatrix(x)) {
    n = Rf_nrows(x);
    p = Rf_ncols(x);
    cols.resize(p);
    for (int j = 0; j < p; ++j) {
      if (TYPEOF(x) == REALSXP) {
        cols[j].d = REAL(x) + static_cast<R_xlen_t>(j) * n;
        cols[j].iv = nullptr;
        cols[j].obs = nullptr;
        cols[j].nobs = static_cast<std::uint32_t>(n);
      } else if (TYPEOF(x) == INTSXP || TYPEOF(x) == LGLSXP) {
        cols[j].d = nullptr;
        cols[j].iv = INTEGER(x) + static_cast<R_xlen_t>(j) * n;
        cols[j].obs = nullptr;
        cols[j].nobs = static_cast<std::uint32_t>(n);
      } else {
        Rcpp::stop("ferns: unsupported matrix type.");
      }
    }
    return cols;
  }
  if (TYPEOF(x) != VECSXP) Rcpp::stop("ferns: x must be a data frame or a matrix.");
  p = Rf_length(x);
  n = p > 0 ? Rf_length(VECTOR_ELT(x, 0)) : 0;
  cols.resize(p);
  for (int j = 0; j < p; ++j) {
    SEXP cj = VECTOR_ELT(x, j);
    if (Rf_length(cj) != n) Rcpp::stop("ferns: columns of x differ in length.");
    cols[j].obs = nullptr;
    cols[j].nobs = static_cast<std::uint32_t>(n);
    if (TYPEOF(cj) == REALSXP) {
      cols[j].d = REAL(cj);
      cols[j].iv = nullptr;
    } else if (TYPEOF(cj) == INTSXP || TYPEOF(cj) == LGLSXP) {
      cols[j].d = nullptr;
      cols[j].iv = INTEGER(cj);
    } else {
      Rcpp::stop("ferns: unsupported column type.");
    }
  }
  return cols;
}

// Prediction sums for a block of rows: acc += sk[leaf[i], ] for rows i < m.
// With AVX2 the compiler vectorises the class-major form (acc[c * stride + i])
// with gathers, and handles the row-major form (acc[i * C + c]) badly;
// without AVX2 it is the other way round. Both add the same values in the
// same order, so the choice changes speed only, never results. CC = C when it
// is a small compile-time constant, 0 otherwise.
#if defined(__AVX2__)
constexpr bool kClassMajor = true;
#else
constexpr bool kClassMajor = false;
#endif

template <int CC>
inline void add_scores(const double* sk, const std::uint32_t* leaf, std::size_t m,
                       int C, std::size_t stride, double* acc) {
  const int nc = CC > 0 ? CC : C;
  if (kClassMajor) {
    for (std::size_t i = 0; i < m; ++i) {
      const double* t = sk + static_cast<std::size_t>(leaf[i]) * nc;
      for (int c = 0; c < nc; ++c) acc[static_cast<std::size_t>(c) * stride + i] += t[c];
    }
  } else {
    for (std::size_t i = 0; i < m; ++i) {
      const double* t = sk + static_cast<std::size_t>(leaf[i]) * nc;
      double* a = acc + i * nc;
      for (int c = 0; c < nc; ++c) a[c] += t[c];
    }
  }
}

// acc[r, ] += sk[leaf of r, ] for the listed rows r = oidx[0 .. m) (acc is
// n x C, row-major; cell holds leaf * C + y); CC as for add_scores. The loop
// stores only doubles, so its index loads need no reloading.
template <int CC>
inline void add_oob(const double* sk, const std::uint32_t* cell, const int* y,
                    const std::uint32_t* oidx, std::size_t m, int C, double* acc) {
  const int nc = CC > 0 ? CC : C;
  for (std::size_t q = 0; q < m; ++q) {
    const std::size_t r = oidx[q];
    const double* s = sk + (cell[r] - static_cast<std::uint32_t>(y[r]));
    double* a = acc + r * nc;
    for (int c = 0; c < nc; ++c) a[c] += s[c];
  }
}

// Key of an integer threshold test: for an integer v (NA_INTEGER included),
// v < thr exactly when int_key(v) < int_key_of(thr) as unsigned values.
// int_key maps INT_MIN + 1 .. INT_MAX in order onto 0 .. 2^32 - 2 and
// NA_INTEGER (INT_MIN) onto 2^32 - 1, which is never below a threshold key, so
// a missing value fails the test.
inline std::uint32_t int_key(int v) {
  return static_cast<std::uint32_t>(v) + 0x7FFFFFFFU;
}
inline std::uint32_t int_key_of(double thr) {
  if (!(thr > -2147483647.0)) return 0U;           // NaN, or no integer below it
  if (thr > 2147483647.0) return 0xFFFFFFFFU;      // every observed integer below it
  return int_key(static_cast<int>(std::ceil(thr)));  // v < thr <=> v < ceil(thr)
}

// OR the bits of test d into leaf[0 .. m) for rows [r0, r0 + m). A missing
// value gives bit 0: NaN compares false; NA_INTEGER has the largest int_key;
// and for a subset test the shift (code - 1) & 31 is 31 for NA_INTEGER, while
// masks use at most bits 0 .. 28.
inline void add_bits(const Col& c, int kind, double thr, std::uint32_t mask,
                     int d, std::size_t r0, std::size_t m, std::uint32_t* leaf) {
  if (kind == KIND_SUBSET) {
    const int* v = c.iv + r0;
    for (std::size_t i = 0; i < m; ++i)
      leaf[i] |= ((mask >> ((static_cast<std::uint32_t>(v[i]) - 1U) & 31U)) & 1U) << d;
  } else if (c.d) {
    const double* v = c.d + r0;
    for (std::size_t i = 0; i < m; ++i)
      leaf[i] |= static_cast<std::uint32_t>(v[i] < thr) << d;
  } else {
    const int* v = c.iv + r0;
    const std::uint32_t key = int_key_of(thr);
    for (std::size_t i = 0; i < m; ++i)
      leaf[i] |= static_cast<std::uint32_t>(int_key(v[i]) < key) << d;
  }
}

// Placed after the test loops, this empty statement keeps GCC at -O2 from
// carrying values out of them, which stopped it vectorising them (about 20%
// of a fit). It emits no instruction; removing it changes speed only, never
// results, and compilers without GNU extensions skip it.
inline void optimization_barrier() {
#if defined(__GNUC__)
  __asm__ __volatile__("" ::: "memory");
#endif
}

// Row index drawn uniformly from the column's observed rows (all n when obs
// is nullptr, which is the draw used for complete columns).
template <typename Rng>
inline std::uint32_t observed_row(const Col& c, Rng& rng, std::uint32_t n) {
  return c.obs ? c.obs[rng.below(c.nobs)] : rng.below(n);
}

inline double col_value(const Col& c, std::size_t i) {
  return c.d ? c.d[i] : static_cast<double>(c.iv[i]);
}

// Buffered out-of-bag leaves: rows in blocks of kOobBlock; block b, fern k
// holds leaf * C of its rows (the type's maximum when the row is in the bag).
constexpr std::size_t kOobBlock = 64;

template <typename T>
inline void put_leaves(T* buf, const int* bag, const std::uint32_t* cell, const int* y,
                       std::size_t n, std::size_t K, std::size_t k) {
  const T none = std::numeric_limits<T>::max();
  for (std::size_t r0 = 0; r0 < n; r0 += kOobBlock) {
    T* dst = buf + ((r0 / kOobBlock) * K + k) * kOobBlock;
    const std::size_t m = std::min(n - r0, kOobBlock);
    for (std::size_t i = 0; i < m; ++i)
      dst[i] = bag[r0 + i] ? none : static_cast<T>(cell[r0 + i] - static_cast<std::uint32_t>(y[r0 + i]));
  }
}

// From this many rows up a fern counts its bootstrap in a separate pass over
// the rows instead of while drawing (see FernFit).
constexpr std::size_t kFuseRows = 8192;

// Below this many row-fern pairs a fit or a prediction runs on the calling
// thread whatever nthreads says: the work (about 2 ns a pair) would not pay
// for starting threads. The answer is the same either way.
constexpr double kSerialWork = 30000.0;

// ---------------------------------------------------------------- fit ----
struct FernFit : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const std::vector<Col>& m_cols;
  const int* m_kind;     // per column
  const int* m_nlev;     // per column (levels for subset columns)
  const int* m_y;        // 0-based class, length n
  const double* m_logt;  // logt[j] = log(j), j = 0 .. n + C
  std::size_t m_n;
  int m_p, m_C, m_D;
  std::uint64_t m_seed;
  // outputs, one slot per fern
  int* m_var;            // D x K, 1-based column
  double* m_thr;         // D x K, NaN for subset tests
  int* m_mask;           // D x K, 0 for threshold tests
  double* m_score;       // C x 2^D x K
  int* m_count;          // C x 2^D x K, or nullptr
  int* m_inbag;          // n x K, or nullptr
  // out-of-bag: either summed directly (serial) or leaf per (fern, row)
  bool m_direct;
  double* m_oob;         // n x C, column-major (direct mode)
  int* m_oob_n;          // n (direct mode)
  void* m_oob_leaf;      // leaf * C per (row block, fern, row), buffered mode
  bool m_small;          // buffer of uint16 (else uint32)
  std::size_t m_K;

  FernFit(const std::vector<Col>& cols, const int* kind, const int* nlev,
          const int* y, const double* logt, std::size_t n, int p, int C,
          int D, std::uint64_t seed, int* var, double* thr, int* mask,
          double* score, int* count, int* inbag, bool direct, double* oob,
          int* oob_n, void* oob_leaf, bool small, std::size_t K)
    : m_cols(cols), m_kind(kind), m_nlev(nlev), m_y(y), m_logt(logt), m_n(n), m_p(p),
      m_C(C), m_D(D), m_seed(seed), m_var(var), m_thr(thr), m_mask(mask),
      m_score(score), m_count(count), m_inbag(inbag), m_direct(direct), m_oob(oob),
      m_oob_n(oob_n), m_oob_leaf(oob_leaf), m_small(small), m_K(K) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    // Local copies, so stores through the int outputs cannot alias them.
    const std::vector<Col>& cols = m_cols;
    const std::size_t n = m_n;
    const int C = m_C, D = m_D, p = m_p;
    const std::uint64_t seed = m_seed;
    const int* const y = m_y;
    const int* const kind = m_kind;
    const int* const nlev = m_nlev;
    const double* const logt = m_logt;
    int* const var = m_var;
    double* const thr = m_thr;
    int* const mask = m_mask;
    double* const score = m_score;
    int* const count = m_count;
    int* const inbag = m_inbag;
    const bool direct = m_direct;
    double* const oob = m_oob;
    int* const oob_n = m_oob_n;
    void* const oob_leaf = m_oob_leaf;
    const std::size_t L = static_cast<std::size_t>(1) << D;
    const std::size_t LC = L * C;
    // Below kFuseRows rows each bootstrap draw is counted into its row's cell
    // as it is made, into two tables (one per 32-bit half of each generator
    // output); above, where the per-row arrays outgrow the cache, the draws
    // only fill the bag and a sequential pass counts it into four tables
    // (rows i % 4). Tables are summed afterwards, to break store-to-load
    // chains on repeated cells; deep ferns, whose cells rarely repeat, use
    // one. The counts, and so the results, are the same either way. The
    // direct path sums out-of-bag scores row-major in accr.
    const bool fuse = n < kFuseRows;
    const std::size_t ntab = LC > 4096 ? 1 : (fuse ? 2 : 4);
    std::vector<int> bagv(n);
    std::vector<std::uint32_t> cellv(n);
    std::vector<std::uint32_t> oidxv(direct ? n : 0);
    std::vector<double> accv(direct ? n * C : 0);
    std::vector<int> cntv(LC * ntab);
    std::vector<int> nyv(C);
    std::vector<double> lpriorv(C);
    int* bag = bagv.data();
    std::uint32_t* cell = cellv.data();
    std::uint32_t* oidx = oidxv.data();
    double* accr = accv.data();
    int* cnt = cntv.data();
    int* cnt2 = ntab > 1 ? cnt + LC : cnt;
    int* ny = nyv.data();
    double* lprior = lpriorv.data();
    const std::uint32_t un = static_cast<std::uint32_t>(n);
    // Lemire's bounded draw accepts the low word m when m >= 2^32 mod n.
    const std::uint32_t reject = static_cast<std::uint32_t>(-un) % un;
    for (std::size_t k = begin; k < end; ++k) {
      Xoshiro rng(seed, k);
      int* vk = var + k * D;
      double* tk = thr + k * D;
      int* mk = mask + k * D;
      // 1. the D tests
      for (int d = 0; d < D; ++d) {
        const int j = static_cast<int>(rng.below(static_cast<std::uint32_t>(p)));
        vk[d] = j + 1;
        if (kind[j] == KIND_SUBSET) {
          const int nl = nlev[j];
          std::uint32_t m = 0;
          if (nl >= 2) {
            const std::uint32_t range = (1U << (nl - 1)) - 1U;
            m = 1U + rng.below(range);
          }
          mk[d] = static_cast<int>(m);
          tk[d] = NAN;
        } else if (cols[j].nobs == 0) {
          tk[d] = NAN;                  // no observed value: every row fails
          mk[d] = 0;
        } else if (kind[j] == KIND_REAL) {
          const std::uint32_t a = observed_row(cols[j], rng, un);
          const std::uint32_t b = observed_row(cols[j], rng, un);
          tk[d] = 0.5 * col_value(cols[j], a) + 0.5 * col_value(cols[j], b);
          mk[d] = 0;
        } else {
          const std::uint32_t a = observed_row(cols[j], rng, un);
          tk[d] = col_value(cols[j], a);
          mk[d] = 0;
        }
      }
      // 2. the cell (leaf * C + class) of every training row; no random draws
      std::fill(cell, cell + n, 0U);
      for (int d = 0; d < D; ++d) {
        const int j = vk[d] - 1;
        add_bits(cols[j], kind[j], tk[d], static_cast<std::uint32_t>(mk[d]), d,
                 0, n, cell);
      }
      const std::uint32_t uC = static_cast<std::uint32_t>(C);
      for (std::size_t i = 0; i < n; ++i)
        cell[i] = cell[i] * uC + static_cast<std::uint32_t>(y[i]);
      optimization_barrier();
      // 3. the bootstrap bag: n draws, two 32-bit draws per generator output,
      // and the bag counts per cell (see above)
      std::fill(bag, bag + n, 0);
      std::fill(cnt, cnt + ntab * LC, 0);
      if (fuse) {
        for (std::size_t drawn = 0; drawn < n;) {
          const std::uint64_t r = rng.next();
          std::uint64_t m = (r >> 32) * static_cast<std::uint64_t>(un);
          if (static_cast<std::uint32_t>(m) >= reject) {
            const std::size_t i = static_cast<std::size_t>(m >> 32);
            ++bag[i];
            ++cnt[cell[i]];
            if (++drawn == n) break;
          }
          m = (r & 0xFFFFFFFFULL) * static_cast<std::uint64_t>(un);
          if (static_cast<std::uint32_t>(m) >= reject) {
            const std::size_t i = static_cast<std::size_t>(m >> 32);
            ++bag[i];
            ++cnt2[cell[i]];
            ++drawn;
          }
        }
      } else {
        for (std::size_t drawn = 0; drawn < n;) {
          const std::uint64_t r = rng.next();
          std::uint64_t m = (r >> 32) * static_cast<std::uint64_t>(un);
          if (static_cast<std::uint32_t>(m) >= reject) {
            ++bag[m >> 32];
            if (++drawn == n) break;
          }
          m = (r & 0xFFFFFFFFULL) * static_cast<std::uint64_t>(un);
          if (static_cast<std::uint32_t>(m) >= reject) {
            ++bag[m >> 32];
            ++drawn;
          }
        }
        std::size_t i = 0;
        if (ntab == 4) {
          int* c1 = cnt + LC;
          int* c2 = cnt + 2 * LC;
          int* c3 = cnt + 3 * LC;
          for (; i + 4 <= n; i += 4) {
            cnt[cell[i]] += bag[i];
            c1[cell[i + 1]] += bag[i + 1];
            c2[cell[i + 2]] += bag[i + 2];
            c3[cell[i + 3]] += bag[i + 3];
          }
        }
        for (; i < n; ++i) cnt[cell[i]] += bag[i];
      }
      for (std::size_t t2 = 1; t2 < ntab; ++t2) {
        const int* ct = cnt + t2 * LC;
        for (std::size_t t = 0; t < LC; ++t) cnt[t] += ct[t];
      }
      std::fill(ny, ny + C, 0);
      for (std::size_t l = 0; l < L; ++l)
        for (int c = 0; c < C; ++c) ny[c] += cnt[l * C + c];
      // leaf scores
      for (int c = 0; c < C; ++c)
        lprior[c] = logt[1 + ny[c]] - logt[n + C];
      double* sk = score + k * LC;
      for (std::size_t l = 0; l < L; ++l) {
        const int* cl = cnt + l * C;
        int tot = 0;
        for (int c = 0; c < C; ++c) tot += cl[c];
        const double lden = logt[tot + C];
        for (int c = 0; c < C; ++c)
          sk[l * C + c] = (logt[1 + cl[c]] - lden) - lprior[c];
      }
      if (count) std::copy(cnt, cnt + LC, count + k * LC);
      if (inbag) std::copy(bag, bag + n, inbag + k * n);
      // 4. out of bag: list the out-of-bag rows, then add their leaf scores
      if (direct) {
        std::size_t m = 0;
        for (std::size_t r = 0; r < n; ++r) {
          oidx[m] = static_cast<std::uint32_t>(r);
          m += bag[r] == 0;
        }
        for (std::size_t r = 0; r < n; ++r) oob_n[r] += bag[r] == 0;
        switch (C) {
        case 2: add_oob<2>(sk, cell, y, oidx, m, 2, accr); break;
        case 3: add_oob<3>(sk, cell, y, oidx, m, 3, accr); break;
        case 4: add_oob<4>(sk, cell, y, oidx, m, 4, accr); break;
        default: add_oob<0>(sk, cell, y, oidx, m, C, accr);
        }
      } else if (m_small) {
        put_leaves(static_cast<std::uint16_t*>(oob_leaf), bag, cell, y, n, m_K, k);
      } else {
        put_leaves(static_cast<std::uint32_t*>(oob_leaf), bag, cell, y, n, m_K, k);
      }
    }
    if (direct)
      for (std::size_t r = 0; r < n; ++r)
        for (int c = 0; c < C; ++c) oob[r + c * n] = accr[r * C + c];
  }
};

// acc[i, ] += sk[ol[i], ] for the listed rows i = idx[0 .. q) (acc row-major,
// C per row; ol holds leaf * C); CC as for add_scores.
template <int CC, typename T>
inline void add_rows(const double* sk, const T* ol, const std::uint32_t* idx, std::size_t q,
                     int C, double* acc, int* cnt) {
  const int nc = CC > 0 ? CC : C;
  for (std::size_t j = 0; j < q; ++j) {
    const std::size_t i = idx[j];
    const double* s = sk + ol[i];
    double* a = acc + i * nc;
    for (int c = 0; c < nc; ++c) a[c] += s[c];
    ++cnt[i];
  }
}

// Out-of-bag sums from the buffered leaves, one block of kOobBlock rows per
// task; each row adds its ferns in ascending order, as the direct path does.
template <typename T>
struct OobSum : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const T* m_buf;
  const double* m_score;
  std::size_t m_n, m_K, m_LC;
  int m_C;
  double* m_oob;
  int* m_oob_n;

  OobSum(const T* buf, const double* score, std::size_t n, std::size_t K,
         std::size_t LC, int C, double* oob, int* oob_n)
    : m_buf(buf), m_score(score), m_n(n), m_K(K), m_LC(LC), m_C(C), m_oob(oob),
      m_oob_n(oob_n) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    const T* const buf = m_buf;
    const double* const score = m_score;
    const std::size_t n = m_n, K = m_K, LC = m_LC;
    const int C = m_C;
    double* const oob = m_oob;
    int* const oob_n = m_oob_n;
    const T none = std::numeric_limits<T>::max();
    std::vector<double> accv(kOobBlock * C);
    std::vector<int> cntv(kOobBlock);
    std::vector<std::uint32_t> idxv(kOobBlock);
    double* acc = accv.data();
    int* cnt = cntv.data();
    std::uint32_t* idx = idxv.data();
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t r0 = b * kOobBlock;
      const std::size_t m = std::min(n - r0, kOobBlock);
      const T* src = buf + b * K * kOobBlock;
      std::fill(acc, acc + kOobBlock * C, 0.0);
      std::fill(cnt, cnt + kOobBlock, 0);
      for (std::size_t k = 0; k < K; ++k) {
        const T* ol = src + k * kOobBlock;
        const double* sk = score + k * LC;
        // list this fern's out-of-bag rows, then add their leaf scores
        std::size_t q = 0;
        for (std::size_t i = 0; i < m; ++i) {
          idx[q] = static_cast<std::uint32_t>(i);
          q += ol[i] != none;
        }
        switch (C) {
        case 2: add_rows<2, T>(sk, ol, idx, q, 2, acc, cnt); break;
        case 3: add_rows<3, T>(sk, ol, idx, q, 3, acc, cnt); break;
        case 4: add_rows<4, T>(sk, ol, idx, q, 4, acc, cnt); break;
        default: add_rows<0, T>(sk, ol, idx, q, C, acc, cnt);
        }
      }
      for (std::size_t i = 0; i < m; ++i) {
        for (int c = 0; c < C; ++c) oob[r0 + i + c * n] = acc[i * C + c];
        oob_n[r0 + i] = cnt[i];
      }
    }
  }
};

std::uint64_t seed_bits(double seed) {
  return static_cast<std::uint64_t>(static_cast<std::int64_t>(seed));
}

}  // namespace

// Describe the columns of a data frame or matrix for ferns_fit_cpp: kind 0 =
// double, 1 = integer / logical / ordered factor, 2 = unordered factor,
// -1 = character, -2 = unsupported; whether a column is a factor, its levels
// and their number; and whether each column has a missing value.
// [[Rcpp::export(rng = false)]]
Rcpp::List ferns_describe_cpp(SEXP x) {
  const bool is_mat = Rf_isMatrix(x);
  if (!is_mat && TYPEOF(x) != VECSXP) Rcpp::stop("ferns: x must be a data frame or a matrix.");
  const int p = is_mat ? Rf_ncols(x) : Rf_length(x);
  const R_xlen_t n = is_mat ? Rf_nrows(x) : (p > 0 ? Rf_xlength(VECTOR_ELT(x, 0)) : 0);
  Rcpp::IntegerVector kind(p), nlev(p);
  Rcpp::LogicalVector na(p), factor(p);
  Rcpp::List levels(p);
  for (int j = 0; j < p; ++j) {
    SEXP cj = is_mat ? x : VECTOR_ELT(x, j);
    const R_xlen_t off = is_mat ? static_cast<R_xlen_t>(j) * n : 0;
    if (!is_mat && (Rf_xlength(cj) != n || Rf_isMatrix(cj))) {
      kind[j] = -2;
      continue;
    }
    bool has_na = false;
    switch (TYPEOF(cj)) {
    case REALSXP: {
      kind[j] = 0;
      const double* v = REAL(cj) + off;
      for (R_xlen_t i = 0; i < n; ++i) has_na |= ISNAN(v[i]);
      break;
    }
    case INTSXP:
    case LGLSXP: {
      if (!is_mat && Rf_isFactor(cj)) {
        kind[j] = Rf_inherits(cj, "ordered") ? 1 : 2;
        SEXP lev = Rf_getAttrib(cj, R_LevelsSymbol);
        nlev[j] = Rf_length(lev);
        factor[j] = true;
        levels[j] = lev;
      } else {
        kind[j] = 1;
      }
      const int* v = (TYPEOF(cj) == INTSXP ? INTEGER(cj) : LOGICAL(cj)) + off;
      for (R_xlen_t i = 0; i < n; ++i) has_na |= (v[i] == NA_INTEGER);
      break;
    }
    case STRSXP:
      kind[j] = -1;
      break;
    default:
      kind[j] = -2;
    }
    na[j] = has_na;
  }
  return Rcpp::List::create(Rcpp::Named("kind") = kind, Rcpp::Named("nlev") = nlev,
                            Rcpp::Named("factor") = factor, Rcpp::Named("na") = na,
                            Rcpp::Named("levels") = levels,
                            Rcpp::Named("n") = static_cast<double>(n));
}

// Fit a ferns ensemble. `x` is a data frame (list of columns) or a numeric
// matrix; `kind` / `nlev` describe each column; `y` holds 1-based codes of
// `classes`. The returned score arrays and factors carry their R attributes.
// [[Rcpp::export(rng = false)]]
Rcpp::List ferns_fit_cpp(SEXP x, Rcpp::IntegerVector kind, Rcpp::IntegerVector nlev,
                         Rcpp::LogicalVector na, Rcpp::IntegerVector y,
                         Rcpp::CharacterVector classes, int ferns, int depth, double seed,
                         int nthreads, bool keep_inbag) {
  const int nclass = classes.size();
  int n = 0, p = 0;
  std::vector<Col> cols = read_columns(x, n, p);
  if (na.size() != p) Rcpp::stop("ferns: column description has the wrong length.");
  // Observed rows of the columns with missing values (thresholds are drawn
  // from these); complete columns keep obs = nullptr.
  std::vector<std::vector<std::uint32_t>> obs(p);
  for (int j = 0; j < p; ++j) {
    if (!na[j]) continue;
    std::vector<std::uint32_t>& o = obs[j];
    o.reserve(n);
    for (int i = 0; i < n; ++i) {
      const bool seen = cols[j].d ? !ISNAN(cols[j].d[i]) : cols[j].iv[i] != NA_INTEGER;
      if (seen) o.push_back(static_cast<std::uint32_t>(i));
    }
    cols[j].obs = o.data();
    cols[j].nobs = static_cast<std::uint32_t>(o.size());
  }
  if (n < 1 || p < 1) Rcpp::stop("ferns: x has no rows or no columns.");
  if (kind.size() != p || nlev.size() != p) Rcpp::stop("ferns: column description has the wrong length.");
  if (y.size() != n) Rcpp::stop("ferns: y has the wrong length.");
  if (depth < 1 || depth > 16) Rcpp::stop("ferns: depth must be in 1..16.");
  const int C = nclass, D = depth, K = ferns;
  const std::size_t L = static_cast<std::size_t>(1) << D;
  const std::size_t un = static_cast<std::size_t>(n);
  const std::size_t uK = static_cast<std::size_t>(K);

  std::vector<int> y0(un);
  for (std::size_t i = 0; i < un; ++i) y0[i] = y[i] - 1;
  std::vector<double> logt(un + C + 1);
  logt[0] = R_NegInf;
  for (std::size_t j = 1; j < logt.size(); ++j) logt[j] = std::log(static_cast<double>(j));

  Rcpp::IntegerMatrix var(D, K);
  Rcpp::NumericMatrix thr(D, K);
  Rcpp::IntegerMatrix mask(D, K);
  // every leaf score and every out-of-bag entry is written below
  Rcpp::NumericVector score(Rcpp::no_init(L * C * uK));
  Rcpp::IntegerVector count = keep_inbag ? Rcpp::IntegerVector(L * C * uK) : Rcpp::IntegerVector(0);
  Rcpp::IntegerMatrix inbag = keep_inbag ? Rcpp::IntegerMatrix(n, K) : Rcpp::IntegerMatrix(0, 0);
  Rcpp::NumericMatrix oob(Rcpp::no_init(n, C));
  Rcpp::IntegerVector oob_n(n);

  int nt = nthreads < 1 ? 1 : nthreads;
  if (nt > K) nt = K;
  const bool direct = (nt == 1) || static_cast<double>(n) * K < kSerialWork;
  // leaf * C fits in uint16 below its maximum, which marks in-bag rows
  const bool small = (L - 1) * static_cast<std::size_t>(C) < 0xFFFFU;
  const std::size_t nblock = (un + kOobBlock - 1) / kOobBlock;
  const std::size_t nbuf = direct ? 0 : nblock * uK * kOobBlock;
  std::unique_ptr<std::uint16_t[]> buf16(small && nbuf ? new std::uint16_t[nbuf] : nullptr);
  std::unique_ptr<std::uint32_t[]> buf32(!small && nbuf ? new std::uint32_t[nbuf] : nullptr);
  void* buf = small ? static_cast<void*>(buf16.get()) : static_cast<void*>(buf32.get());

  FernFit fit(cols, kind.begin(), nlev.begin(), y0.data(), logt.data(), un, p, C, D,
              seed_bits(seed), var.begin(), thr.begin(), mask.begin(), score.begin(),
              keep_inbag ? count.begin() : nullptr,
              keep_inbag ? inbag.begin() : nullptr, direct, oob.begin(),
              oob_n.begin(), buf, small, uK);
  if (direct) {
    fit(0, uK);
  } else {
    RcppParallel::parallelFor(0, uK, fit, 1, nt);
    if (small) {
      OobSum<std::uint16_t> os(buf16.get(), score.begin(), un, uK, L * C, C,
                               oob.begin(), oob_n.begin());
      RcppParallel::parallelFor(0, nblock, os, 1, nt);
    } else {
      OobSum<std::uint32_t> os(buf32.get(), score.begin(), un, uK, L * C, C,
                               oob.begin(), oob_n.begin());
      RcppParallel::parallelFor(0, nblock, os, 1, nt);
    }
  }
  // Out-of-bag class (first largest score) and error; NA where never out of bag.
  Rcpp::IntegerVector oob_class(n);
  std::size_t tested = 0, wrong = 0;
  for (std::size_t i = 0; i < un; ++i) {
    if (oob_n[i] == 0) {
      for (int c = 0; c < C; ++c) oob[i + c * un] = NA_REAL;
      oob_class[i] = NA_INTEGER;
      continue;
    }
    int best = 0;
    double bv = oob[i];
    for (int c = 1; c < C; ++c)
      if (oob[i + c * un] > bv) { bv = oob[i + c * un]; best = c; }
    oob_class[i] = best + 1;
    ++tested;
    wrong += (best != y0[i]);
  }
  const double oob_error = tested ? static_cast<double>(wrong) / tested : R_NaN;

  const R_xlen_t ntest = static_cast<R_xlen_t>(D) * K;
  for (R_xlen_t d = 0; d < ntest; ++d)
    if (mask[d] != 0 || std::isnan(thr[d])) thr[d] = NA_REAL;

  // R attributes, as the R code that used to set them did
  const Rcpp::IntegerVector dims = Rcpp::IntegerVector::create(C, static_cast<int>(L), K);
  const Rcpp::List score_names = Rcpp::List::create(classes, R_NilValue, R_NilValue);
  score.attr("dim") = dims;
  score.attr("dimnames") = score_names;
  if (keep_inbag) {
    count.attr("dim") = dims;
    count.attr("dimnames") = score_names;
  }
  oob.attr("dimnames") = Rcpp::List::create(R_NilValue, classes);
  oob_class.attr("levels") = classes;
  oob_class.attr("class") = "factor";
  Rcpp::IntegerVector yf = Rcpp::clone(y);
  yf.attr("levels") = classes;
  yf.attr("class") = "factor";
  return Rcpp::List::create(
    Rcpp::Named("var") = var, Rcpp::Named("threshold") = thr,
    Rcpp::Named("subset") = mask, Rcpp::Named("scores") = score,
    Rcpp::Named("counts") = count, Rcpp::Named("inbag") = inbag,
    Rcpp::Named("oob") = oob, Rcpp::Named("oob_n") = oob_n,
    Rcpp::Named("oob_class") = oob_class, Rcpp::Named("oob_error") = oob_error,
    Rcpp::Named("y") = yf, Rcpp::Named("nthreads_used") = nt);
}

namespace {

struct FernPredict : public RcppParallel::Worker {
  rr::FpEnv fp;  // the calling thread's floating-point settings
  const std::vector<Col>& m_cols;
  const int* m_kind;     // per column
  const int* m_var;      // D x K, 1-based
  const double* m_thr;   // D x K
  const int* m_mask;     // D x K
  const double* m_score; // C x 2^D x K
  std::size_t m_n, m_K;
  int m_C, m_D;
  double* m_out;         // n x C, column-major
  std::size_t m_block;

  FernPredict(const std::vector<Col>& cols, const int* kind, const int* var,
              const double* thr, const int* mask, const double* score,
              std::size_t n, std::size_t K, int C, int D, double* out,
              std::size_t block)
    : m_cols(cols), m_kind(kind), m_var(var), m_thr(thr), m_mask(mask), m_score(score),
      m_n(n), m_K(K), m_C(C), m_D(D), m_out(out), m_block(block) {}

  void operator()(std::size_t begin, std::size_t end) {
    fp.apply();
    const std::vector<Col>& cols = m_cols;
    const std::size_t n = m_n, K = m_K, block = m_block;
    const int C = m_C, D = m_D;
    const int* const kind = m_kind;
    const int* const var = m_var;
    const double* const thr = m_thr;
    const int* const mask = m_mask;
    const double* const score = m_score;
    double* const out = m_out;
    const std::size_t LC = (static_cast<std::size_t>(1) << D) * C;
    std::vector<std::uint32_t> leafv(block);
    std::vector<double> accv(block * C);
    std::uint32_t* leaf = leafv.data();
    double* acc = accv.data();
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t r0 = b * block;
      const std::size_t m = std::min(n, r0 + block) - r0;
      std::fill(acc, acc + block * C, 0.0);
      for (std::size_t k = 0; k < K; ++k) {
        std::fill(leaf, leaf + m, 0U);
        for (int d = 0; d < D; ++d) {
          const int j = var[k * D + d] - 1;
          add_bits(cols[j], kind[j], thr[k * D + d],
                   static_cast<std::uint32_t>(mask[k * D + d]), d, r0, m, leaf);
        }
        const double* sk = score + k * LC;
        switch (C) {
        case 2: add_scores<2>(sk, leaf, m, 2, block, acc); break;
        case 3: add_scores<3>(sk, leaf, m, 3, block, acc); break;
        case 4: add_scores<4>(sk, leaf, m, 4, block, acc); break;
        default: add_scores<0>(sk, leaf, m, C, block, acc);
        }
      }
      const double dk = static_cast<double>(K);
      for (std::size_t i = 0; i < m; ++i)
        for (int c = 0; c < C; ++c)
          out[r0 + i + c * n] = (kClassMajor ? acc[c * block + i] : acc[i * C + c]) / dk;
    }
  }
};

}  // namespace

// Mean leaf scores over all ferns for the rows of `x` (columns in training
// order, factor codes already matched to the training levels), as a matrix
// with class column names, or with want_class the classes as a factor.
// [[Rcpp::export(rng = false)]]
SEXP ferns_predict_cpp(SEXP x, Rcpp::IntegerVector kind, Rcpp::IntegerMatrix var,
                       Rcpp::NumericMatrix thr, Rcpp::IntegerMatrix subset,
                       Rcpp::NumericVector scores, Rcpp::CharacterVector classes,
                       int nthreads, bool want_class) {
  int n = 0, p = 0;
  std::vector<Col> cols = read_columns(x, n, p);
  const int D = var.nrow(), K = var.ncol(), C = classes.size();
  if (kind.size() != p) Rcpp::stop("ferns: newdata has the wrong number of columns.");
  const R_xlen_t ntest = static_cast<R_xlen_t>(D) * K;
  for (R_xlen_t i = 0; i < ntest; ++i)
    if (var[i] < 1 || var[i] > p) Rcpp::stop("ferns: corrupt fern structure.");
  const std::size_t L = static_cast<std::size_t>(1) << D;
  if (static_cast<std::size_t>(scores.size()) != L * C * static_cast<std::size_t>(K))
    Rcpp::stop("ferns: corrupt score table.");
  Rcpp::NumericMatrix out(n, C);
  if (n > 0) {
    // Rows go in blocks of 256, or with threads in about one block per
    // thread (64 to 256 rows); each row adds its ferns in order either way.
    const std::size_t un = static_cast<std::size_t>(n);
    int nt = nthreads < 1 ? 1 : nthreads;
    if (static_cast<double>(n) * K < kSerialWork) nt = 1;
    std::size_t block = 256;
    if (nt > 1) {
      block = (un + nt - 1) / nt;
      block = std::min<std::size_t>(256, std::max<std::size_t>(64, (block + 7) / 8 * 8));
    }
    const std::size_t nblock = (un + block - 1) / block;
    if (static_cast<std::size_t>(nt) > nblock) nt = static_cast<int>(nblock);
    FernPredict pr(cols, kind.begin(), var.begin(), thr.begin(), subset.begin(),
                   scores.begin(), static_cast<std::size_t>(n), static_cast<std::size_t>(K),
                   C, D, out.begin(), block);
    if (nt == 1) pr(0, nblock);
    else RcppParallel::parallelFor(0, nblock, pr, 1, nt);
  }
  if (!want_class) {
    out.attr("dimnames") = Rcpp::List::create(R_NilValue, classes);
    return out;
  }
  // classes: the first largest score of each row
  Rcpp::IntegerVector cls(n);
  for (int i = 0; i < n; ++i) {
    int best = 0;
    double bv = out[i];
    for (int c = 1; c < C; ++c)
      if (out[i + static_cast<R_xlen_t>(c) * n] > bv) {
        bv = out[i + static_cast<R_xlen_t>(c) * n];
        best = c;
      }
    cls[i] = best + 1;
  }
  cls.attr("levels") = classes;
  cls.attr("class") = "factor";
  return cls;
}

// TRUE when the data frame `x` can go to the engine as it is: the training
// columns in order, numeric where the fit had numbers (no classed objects),
// and factors with the training levels (same strings) where it had factors.
// [[Rcpp::export(rng = false)]]
bool ferns_newdata_ok_cpp(SEXP x, Rcpp::List levels) {
  const R_xlen_t p = levels.size();
  if (TYPEOF(x) != VECSXP || Rf_xlength(x) != p || p == 0) return false;
  const R_xlen_t n = Rf_xlength(VECTOR_ELT(x, 0));
  for (R_xlen_t j = 0; j < p; ++j) {
    SEXP cj = VECTOR_ELT(x, j);
    if (Rf_xlength(cj) != n || Rf_isMatrix(cj)) return false;
    SEXP lev = levels[j];
    if (Rf_isNull(lev)) {
      const int t = TYPEOF(cj);
      if (!(t == REALSXP || t == INTSXP || t == LGLSXP) || Rf_isObject(cj)) return false;
    } else {
      if (TYPEOF(cj) != INTSXP || !Rf_isFactor(cj)) return false;
      SEXP lv = Rf_getAttrib(cj, R_LevelsSymbol);
      if (TYPEOF(lv) != STRSXP || TYPEOF(lev) != STRSXP || Rf_xlength(lv) != Rf_xlength(lev))
        return false;
      for (R_xlen_t i = 0; i < Rf_xlength(lv); ++i)
        if (STRING_ELT(lv, i) != STRING_ELT(lev, i)) return false;
    }
  }
  return true;
}
