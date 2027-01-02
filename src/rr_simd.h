// roadrunner -- src/rr_simd.h
//
// Vector kernels of the least-squares, logistic and elastic-net engines, in
// two builds: one for the compiler's default target and one for AVX2, picked
// at run time. The kernel source (rr_simd_kernels.h) is included once per
// build, in a namespace of its own.
//
// Both builds return the same bits. The kernels are written with four-lane
// vectors and a fixed order of operations, and no multiply-add is fused
// (AVX2 is enabled without FMA, and fpcontract.h switches contraction off),
// so the instruction set decides only how many lanes one instruction does.
//
// The AVX2 build is left out on Windows, where GCC does not keep the stack
// aligned for 32-byte spills (GCC bug 54412), and on other processors.
// rr_simd_use_cpp(FALSE) selects the default build (for tests).
//
// Include "fpcontract.h" before this header (it must come before every other
// include of the translation unit).
#ifndef ROADRUNNER_SIMD_H
#define ROADRUNNER_SIMD_H

// Everything the kernel source needs is included here, outside the target
// region: an inline library function compiled for AVX2 could otherwise be
// the copy the linker keeps for the whole package.
#include <cstddef>
#include <cstring>

namespace rr_simd {

// A coordinate set of hal() with order 1: the fields of HalSet (hal_sums.h).
struct RampGrid {
  struct Knot { int a, b, c, r; };
  int d, na, nb, nc, count;
  const int *rows_at, *row, *cell;
  const double *rest, *ga, *gb, *gc;
  const Knot* knot;
};

struct Kernels {
  void (*gram)(const double* X, std::size_t ld, int p, const double* v,
               const double* y, int m, double* T, double* G, double* c);
  void (*lincomb)(const double* X, std::size_t ld, int p, const double* b,
                  int m, double* f);
  void (*tdots)(const double* X, std::size_t ld, int p, const double* r,
                int m, double* g);
  void (*hat)(const double* X, std::size_t ld, int p, const double* L, int m,
              double* Z, std::size_t ldz, double* h);
  bool (*all_finite)(const double* x, std::size_t n);
  double (*cd_sweep)(double* q, const double* w, int nu,
                     const double* const* xu, const double* du, double d0,
                     int nd, const double* const* xn, int n, double* g,
                     double* C, bool want_sum);
  void (*lincomb_ptr)(const double* const* x, const double* b, int k,
                      double a0, int n, double* f);
  double (*sum)(const double* a, int n);
  void (*moments)(const double* x, const double* w, int n, double& mean,
                  double& var);
  void (*center_scale)(double* x, int n, double c, double s);
  void (*sigmoid)(const double* eta, int n, double* pr);
  void (*newton)(const double* y, const double* pr, const double* w, int n,
                 double lo, double* v, double* q);
  double (*loglik)(const double* y, const double* pr, const double* w, int n,
                   double lo);
  double (*bit_sweep)(double* q, int nu, const unsigned* xu, const int* cu,
                      const double* du, double d0, int nd, const unsigned* xn,
                      const int* cn, int n, double* g);  // hal_bits.h
  // HalSet::sums() for nq <= 4 vectors: q[4 i + e], e < nq, gives
  // out[4 j + e]; work holds HalSet::work4() values
  void (*ramp_sums4)(const RampGrid& s, int nq, const double* q, double* work,
                     double* out);
  // svm_kernel.h: element-wise passes of the support vector machine solver
  void (*svm_rbf)(double* o, const double* s, double xs, double g, int m);
  void (*svm_update)(double* v, const double* ki, const double* kj, double t,
                     const double* upm, const double* lowm, int m, double* mx, double* mn);
  double (*svm_score)(const double* v, const double* kd, const double* ki,
                      const double* lowneg, double mtop, double kii, double tau, int m,
                      double* sc);
  void (*svm_lincombs)(const double* X, std::size_t ld, int p, const double* b, int k, int m,
                       double* const* f);
  void (*svm_add_rows)(double* f, const double* const* x, const double* b, int k, int n);
  void (*svm_cross)(const double* P, int p, const double* b, int k, int m, double* const* f);
  void (*svm_sums)(const double* const* x, int m, const double* b, std::size_t ldb, int k,
                   double* s);
  // enet_multi.h: class probabilities, and one class's quadratic approximation
  double (*softmax)(int K, int one, const double* const* eta, const double* const* y,
                    const double* w, int n, double* ref, double* const* ex, double* inv,
                    double* const* pr);
  void (*class_newton)(const double* y, const double* ex, const double* inv, const double* w,
                       int n, double lo, double* v, double* q);
};

const Kernels& kernels();       // the build for this processor
void use_vector_build(bool on); // false: the default build
bool vector_build();            // whether kernels() is the AVX2 build

}  // namespace rr_simd

#endif
