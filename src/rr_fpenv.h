// The floating-point settings of the thread that starts a parallel region.
//
// A worker thread does not always start with the settings of the thread that
// called into the package. On Windows, R runs its main thread with the x87
// unit in extended precision while new threads start in double precision, and
// the C library's exp() and pow() there depend on that setting in the last
// bit. A result must not depend on which thread computed it, so each worker
// holds an FpEnv, which captures the caller's settings where the worker is
// built, and installs them with apply() before it computes anything.
#ifndef ROADRUNNER_FPENV_H
#define ROADRUNNER_FPENV_H

#include <cfenv>

namespace rr {

struct FpEnv {
  std::fenv_t env;
  FpEnv() { std::fegetenv(&env); }
  void apply() const { std::fesetenv(&env); }
};

}  // namespace rr

#endif
