// One classification or probability forest per label vector on the same predictors,
// the fits spread over threads: the engine behind frf_many().
//
// Written on the forest engine's own headers (src/frf/), which are copied from the frf
// package and are not edited here (dev/frf/README.md).  The predictors are coded once.
// Fit b then grows, on one thread, the trees frf() grows from the labels y[, b] and the
// seed seeds[b], and adds up its out-of-bag rows as frf() does: per row in tree order,
// then one division by the number of trees the row was out of bag for.  A slab of the
// result is therefore identical to frf()$probabilities, for every thread count.
//
// Only the output is kept: a tree is overwritten by the next one as soon as its
// out-of-bag rows have been sent down it.
#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>

#include <algorithm>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdint>
#include <vector>

#include "codes.h"
#include "descent.h"
#include "forest.h"
#include "grow.h"
#include "parallel.h"
#include "rr_fpenv.h"

using namespace frf;

namespace {

// Interrupt polling for the main thread while the workers run: R_ToplevelExec keeps R's
// longjmp from unwinding through the C++ frames.
void many_check_interrupt(void*) { R_CheckUserInterrupt(); }
bool many_interrupt_pending() {
  return R_ToplevelExec(many_check_interrupt, nullptr) == FALSE;
}

// The memory guard of the factor split bitsets, read as frf() reads it:
// getOption("frf.max.bitset.bytes") in 4-byte words, 2 GiB when unset.
uint64_t many_bitset_words() {
  const uint64_t cap = static_cast<uint64_t>(INT_MAX);
  SEXP o = Rf_GetOption1(Rf_install("frf.max.bitset.bytes"));
  if (Rf_isNull(o)) return uint64_t{1} << 29;
  if (!Rf_isNumeric(o) || Rf_xlength(o) != 1 || ISNAN(Rf_asReal(o)) || Rf_asReal(o) < 0)
    Rcpp::stop("frf: getOption(\"frf.max.bitset.bytes\") must be one number >= 0");
  const double w = std::floor(Rf_asReal(o) / 4);
  return w >= static_cast<double>(cap) ? cap : static_cast<uint64_t>(w);
}

// Scratch of one worker, reused by every fit it runs.
struct ManyScratch {
  std::vector<uint32_t> votes;  // n x K, row-major: trees per row and class
  std::vector<double> psum;     // n x K, row-major: sums of leaf proportions
  std::vector<uint32_t> rows;   // the out-of-bag rows of one tree
  Tree tree;                    // the tree being grown: grow() resets it and keeps its
                                // storage, so a worker allocates for the largest tree only
};

}  // namespace

// x: n x p doubles as prep_x() leaves them.  y: n x B class codes, 0-based.
// Returns the n x K x B array of out-of-bag class probabilities (NA: never out of bag).
// [[Rcpp::export(rng = false)]]
SEXP forest_many_cpp(SEXP x, SEXP y, int K, int mtry, double min_node_size,
                     SEXP min_node_class, double min_bucket, int max_depth, bool replace,
                     int n_sample, int num_trees, SEXP seeds, int split_path, int max_bins,
                     int num_threads, SEXP fac_k, bool extratrees, int num_random_splits,
                     bool probability) {
  const size_t n = static_cast<size_t>(Rf_nrows(x)), p = static_cast<size_t>(Rf_ncols(x));
  const size_t B = static_cast<size_t>(Rf_ncols(y));
  const uint32_t KK = static_cast<uint32_t>(K);
  if (TYPEOF(x) != REALSXP || TYPEOF(y) != INTSXP || TYPEOF(seeds) != REALSXP ||
      static_cast<size_t>(Rf_nrows(y)) != n || static_cast<size_t>(Rf_xlength(seeds)) != B ||
      K < 2 || num_trees < 1)
    Rcpp::stop("frf_many: bad arguments to the engine");
  const int threads = num_threads < 1 ? 1 : num_threads;

  // ---- the work that depends on x only (main thread) ----
  CodeMatrix cm;
  if (!build_codes(REAL(x), n, p, static_cast<uint32_t>(max_bins), threads,
                   many_interrupt_pending, cm, Rf_xlength(fac_k) ? INTEGER(fac_k) : nullptr))
    Rcpp::stop("frf_many: interrupted by the user");
  TrainData data0;
  data0.codes = &cm;
  data0.n = n;
  data0.p = p;
  Params P0;  // the fields frf() sets for a plain classification or probability forest
  P0.classification = true;
  P0.K = KK;
  P0.mtry = static_cast<uint32_t>(mtry);
  P0.min_node_size = static_cast<uint64_t>(min_node_size);
  P0.min_bucket = static_cast<uint64_t>(min_bucket);
  P0.max_depth = max_depth > 0 ? static_cast<uint32_t>(max_depth) : 0;
  P0.replace = replace;
  P0.n_sample = static_cast<uint32_t>(n_sample);
  P0.num_trees = static_cast<uint32_t>(num_trees);
  P0.oob = true;
  P0.extratrees = extratrees;
  P0.num_random_splits = static_cast<uint32_t>(num_random_splits);
  P0.split_path = static_cast<SplitPath>(split_path);
  P0.probability = probability;
  if (!Rf_isNull(min_node_class)) {
    if (TYPEOF(min_node_class) != REALSXP || Rf_xlength(min_node_class) != K)
      Rcpp::stop("frf_many: bad class-wise min.node.size");
    const double* mc = REAL(min_node_class);
    for (uint32_t k = 0; k < KK; ++k) P0.min_node_class.push_back(static_cast<uint64_t>(mc[k]));
    P0.min_node_size = 0;
  }
  P0.max_bitset_words = many_bitset_words();

  const double* xp = REAL(x);
  const int* yp = INTEGER(y);
  const double* sp = REAL(seeds);
  const bool train_na = cm.any_na;
  const double na_real = NA_REAL;
  Rcpp::NumericVector out(static_cast<R_xlen_t>(n * KK * B));
  double* op = REAL(out);
  const size_t n_words = (n + 63) / 64;

  // ---- one fit per item; each fit runs on the thread that took it ----
  const rr::FpEnv fpenv;
  std::atomic<bool> stop{false};
  const bool interrupted = parallel_items(
      B, threads, stop, many_interrupt_pending,
      [&](int) {
        fpenv.apply();
        ManyScratch sc;
        sc.votes.resize(n * KK);
        sc.psum.resize(probability ? n * KK : 0);
        sc.rows.resize(n);
        return sc;
      },
      [&](ManyScratch& sc, uint64_t b) {
        Params P = P0;
        P.seed64 = static_cast<uint64_t>(static_cast<int64_t>(sp[b]));
        std::atomic<uint64_t> bitset_words{0};  // the guard counts one forest's words
        P.bitset_words = &bitset_words;
        TrainData data = data0;
        data.ycls = yp + b * n;
        TreeBuilder builder(data, P);
        std::vector<uint32_t>& votes = sc.votes;
        std::vector<uint32_t>& rows = sc.rows;
        std::fill(votes.begin(), votes.end(), 0u);
        std::fill(sc.psum.begin(), sc.psum.end(), 0.0);
        double* psum = sc.psum.data();
        auto row_at = [&rows](size_t q) { return static_cast<size_t>(rows[q]); };
        for (uint32_t t = 0; t < P.num_trees; ++t) {
          if (stop.load(std::memory_order_relaxed)) return;
          Tree& tr = sc.tree;
          builder.grow(t, tr);
          size_t mo = 0;
          for (size_t wd = 0; wd < n_words; ++wd) {
            uint64_t bits = tr.oob_bits[wd];
            while (bits) {
              rows[mo++] = static_cast<uint32_t>(wd * 64 + __builtin_ctzll(bits));
              bits &= bits - 1;
            }
          }
          const Node* nd = tr.nodes.data();
          PackedView tv{nd};
          const double* lprob = tr.lprob.data();
          // a leaf's value is its class; a probability leaf also has K proportions
          auto emit = [&](size_t i, uint32_t k) {
            ++votes[i * KK + static_cast<uint32_t>(nd[k].value)];
            if (probability) {
              const double* lp = lprob + static_cast<size_t>(k) * KK;
              double* ps = psum + i * KK;
              for (uint32_t c = 0; c < KK; ++c) ps[c] += lp[c];
            }
          };
          if (nodes_have_factor(nd, tr.nodes.size())) {  // factor splits: bitsets, NA-aware
            tv.bits = tr.bits.data();
            descend_lockstep<2>(tv, xp, n, mo, row_at, emit);
          } else if (train_na) {  // missing values in x: the NA-aware lanes
            descend_lockstep<1>(tv, xp, n, mo, row_at, emit);
          } else {
            descend_lockstep(tv, xp, n, mo, row_at, emit);
          }
        }
        double* ob = op + b * n * KK;  // slab b, n x K column-major
        for (size_t i = 0; i < n; ++i) {
          const uint32_t* vq = &votes[i * KK];
          uint32_t tot = 0;
          for (uint32_t k = 0; k < KK; ++k) tot += vq[k];
          if (tot == 0) {
            for (uint32_t k = 0; k < KK; ++k) ob[i + k * n] = na_real;
          } else if (probability) {  // one division by the tree count
            const double* ps = psum + i * KK;
            for (uint32_t k = 0; k < KK; ++k) ob[i + k * n] = ps[k] / static_cast<double>(tot);
          } else {  // vote fractions
            for (uint32_t k = 0; k < KK; ++k)
              ob[i + k * n] = static_cast<double>(vq[k]) / static_cast<double>(tot);
          }
        }
      });
  if (interrupted) Rcpp::stop("frf_many: interrupted by the user");
  out.attr("dim") = Rcpp::IntegerVector::create(static_cast<int>(n), K, static_cast<int>(B));
  return out;
}
