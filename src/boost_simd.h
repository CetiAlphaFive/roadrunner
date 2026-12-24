// roadrunner -- src/boost_simd.h
//
// The vector kernels of boosted_trees() (boost_kernels.h), picked at run
// time like those of rr_simd.h and switched by the same rr_simd_use_cpp().
#ifndef ROADRUNNER_BOOST_SIMD_H
#define ROADRUNNER_BOOST_SIMD_H

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace boost_simd {

struct Kernels {
  void (*score4)(const double* const* h, int nb, int ncut, bool one_level, bool cosine, double lam,
                 double* num, double* den, double* div);
  void (*subtract)(double* big, const double* small, std::size_t per, double tol);
  void (*code_first)(const int* a, const std::uint32_t* b, std::uint32_t s, std::size_t n, std::uint32_t* out);
  void (*code_next)(const int* b, std::uint32_t s, std::size_t n, std::uint32_t* out);
  void (*ts_bins)(const double* c, const double* f, std::size_t n, std::uint32_t* out);
  void (*split_above)(const std::uint8_t* b, int border, int k, std::size_t n, int* leaf);
  void (*split_equal)(const std::uint8_t* b, int level, int k, std::size_t n, int* leaf);
  void (*split_byte)(const std::uint32_t* b, int byte, int border, int k, std::size_t n, int* leaf);
  void (*split_bits)(const std::uint8_t* b, int border, int k, std::size_t n, std::uint32_t* bits);
  void (*residual)(const double* y, const double* f, std::size_t n, double* r);
  void (*magnitude)(const double* g, double reg, std::size_t n, double* out);
  void (*abs_sum_max)(const double* g, std::size_t n, double* sum, double* mx);
  void (*sum_upto)(const double* x, std::size_t n, double mu, double* sum, double* above);
  void (*weight_sums)(const double* b, const double* w, const double* g, std::size_t n, double* s1, double* s2);
};

const Kernels& kernels();   // the build that rr_simd::kernels() uses

}  // namespace boost_simd

#endif
