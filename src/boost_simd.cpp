// roadrunner -- src/boost_simd.cpp
//
// The two builds of the vector kernels of boosted_trees(): see boost_simd.h.
#include "fpcontract.h"  // first: see the header
#include "boost_simd.h"
#include "rr_simd.h"

#if defined(__x86_64__) && !defined(_WIN32)
#define BK_HAVE_AVX2 1
#else
#define BK_HAVE_AVX2 0
#endif

// Most kernels are plain loops for the compiler to vectorise, which GCC does
// at -O2 only from version 12 on and then for few of them; and it can
// vectorise a square root only when errno is not wanted.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("tree-vectorize", "vect-cost-model=dynamic", "no-math-errno")
#endif

namespace boost_simd {

#define BK_NS base
#if defined(__AVX__)
#define BK_WIDE 1
#else
#define BK_WIDE 0
#endif
#include "boost_kernels.h"
#undef BK_NS
#undef BK_WIDE

#if BK_HAVE_AVX2
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
#define BK_NS avx2
#define BK_WIDE 1
#include "boost_kernels.h"
#undef BK_NS
#undef BK_WIDE
#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
#endif

const Kernels& kernels() {
#if BK_HAVE_AVX2
  if (rr_simd::vector_build()) return avx2::table;
#endif
  return base::table;
}

}  // namespace boost_simd
