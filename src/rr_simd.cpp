// roadrunner -- src/rr_simd.cpp
//
// The two builds of the vector kernels and the choice between them: see
// rr_simd.h.
#include "fpcontract.h"  // first: see the header
#include <Rcpp.h>

#include "rr_simd.h"

#if defined(__x86_64__) && !defined(_WIN32)
#define RR_HAVE_AVX2 1
#else
#define RR_HAVE_AVX2 0
#endif

namespace rr_simd {

#define RR_NS base
#if defined(__AVX__) || defined(__aarch64__)
#define RR_WIDE 1
#else
#define RR_WIDE 0
#endif
#if defined(__clang__) || defined(__AVX__)
#define RR_PAIR 0
#else
#define RR_PAIR 1
#endif
#include "rr_simd_kernels.h"
#undef RR_NS
#undef RR_WIDE
#undef RR_PAIR

#if RR_HAVE_AVX2
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
#define RR_NS avx2
#define RR_WIDE 1
#define RR_PAIR 0
#include "rr_simd_kernels.h"
#undef RR_NS
#undef RR_WIDE
#undef RR_PAIR
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
#endif

namespace {

const Kernels* best() {
#if RR_HAVE_AVX2
  __builtin_cpu_init();
  if (__builtin_cpu_supports("avx2")) return &avx2::table;
#endif
  return &base::table;
}

// Set when the package is loaded; changed only by use_vector_build().
const Kernels* current = best();

}  // namespace

const Kernels& kernels() { return *current; }

void use_vector_build(bool on) { current = on ? best() : &base::table; }

bool vector_build() { return current != &base::table; }

}  // namespace rr_simd

// Selects the default build of the kernels (on = FALSE) or the one for this
// processor. For the tests, which check that both give the same bits.
// [[Rcpp::export(rng = false)]]
bool rr_simd_use_cpp(bool on) {
  rr_simd::use_vector_build(on);
  return &rr_simd::kernels() != &rr_simd::base::table;
}

// TRUE when every element is finite.
// [[Rcpp::export(rng = false)]]
bool rr_all_finite_cpp(Rcpp::NumericVector x) {
  return rr_simd::kernels().all_finite(x.begin(), (std::size_t)x.size());
}

// The elementwise functions of the elastic-net engine, for the tests:
// 1 / (1 + exp(-x)), and log(x) for x in [lo, 1 - lo].
// [[Rcpp::export(rng = false)]]
Rcpp::List rr_simd_math_cpp(Rcpp::NumericVector x, Rcpp::NumericVector p) {
  Rcpp::NumericVector s(x.size()), l(p.size());
  rr_simd::kernels().sigmoid(x.begin(), (int)x.size(), s.begin());
  const double one = 1.0;
  for (R_xlen_t i = 0; i < p.size(); ++i)
    l[i] = rr_simd::kernels().loglik(&one, &p[i], &one, 1, 1e-9);
  return Rcpp::List::create(Rcpp::Named("sigmoid") = s, Rcpp::Named("log") = l);
}
