// A few worker threads kept alive for the parallel passes of one fit of
// boosted trees.
//
// A tree opens about twenty parallel passes (sampling, each level's
// candidates, the rows' new leaves, the update), many of them over a few
// chunks of rows that take tens of microseconds. Entering a thread arena for
// each of them costs about as much as the work, so the fit starts its
// workers once and they wait in a short spin for the next pass.
//
// A pass is "open" while the calling thread works on it. A worker that finds
// an open pass joins it, takes tasks from the shared counter until none is
// left, and leaves; the caller takes tasks too, and closes the pass once no
// worker is inside. The caller never waits for a worker that has not joined,
// so a worker the system has not scheduled (more threads than free cores)
// costs nothing. Which thread runs which task does not affect the result.
//
// An exception thrown by a task stops the pass (no task is started after
// it), and the first one is thrown again on the calling thread once the pass
// is closed.
#ifndef ROADRUNNER_BT_POOL_H
#define ROADRUNNER_BT_POOL_H

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

#include "rr_fpenv.h"

#if defined(__x86_64__) || defined(__i386__)
#define BT_POOL_CPU_RELAX() __builtin_ia32_pause()
#elif defined(__aarch64__)
#define BT_POOL_CPU_RELAX() __asm__ __volatile__("yield")
#else
#define BT_POOL_CPU_RELAX() ((void)0)
#endif

namespace rr {

class BtPool {
 public:
  // nthreads - 1 workers; the calling thread is the last one. The workers
  // take the calling thread's floating-point settings.
  explicit BtPool(int nthreads) {
    const int nw = std::max(0, nthreads - 1);
    workers_.reserve(nw);
    try {
      for (int t = 0; t < nw; ++t) workers_.emplace_back([this] { loop(); });
    } catch (...) {
      // A thread could not be started: go on with the ones there are.
    }
  }
  ~BtPool() {
    stop_.store(true);
    for (std::thread& t : workers_) t.join();
  }
  BtPool(const BtPool&) = delete;
  BtPool& operator=(const BtPool&) = delete;

  // Runs f(k) for k = 0 .. n - 1 on the workers and the calling thread. Not
  // reentrant: f must not call run().
  template <typename F>
  void run(int n, const F& f) {
    if (n <= 0) return;
    if (workers_.empty() || n == 1) {
      for (int k = 0; k < n; ++k) f(k);
      return;
    }
    ctx_ = &f;
    call_ = [](const void* ctx, int k) { (*static_cast<const F*>(ctx))(k); };
    n_ = n;
    err_ = nullptr;
    next_.store(0);
    ++pass_;
    const std::uint64_t open = ((std::uint64_t)pass_ << 32) | kOpen;
    const std::uint64_t closed = (std::uint64_t)pass_ << 32;
    state_.store(open);
    std::exception_ptr mine;
    try {
      for (int k; (k = next_.fetch_add(1)) < n;) f(k);
    } catch (...) {
      mine = std::current_exception();
      next_.store(n);   // no task starts after this one
    }
    // Close the pass: possible only when no worker is inside it.
    for (unsigned spins = 0;; ++spins) {
      std::uint64_t expect = open;
      if (state_.compare_exchange_weak(expect, closed)) break;
      wait_step(spins);
    }
    if (mine) std::rethrow_exception(mine);
    if (err_) {
      std::exception_ptr e = err_;
      err_ = nullptr;
      std::rethrow_exception(e);
    }
  }

  int threads() const { return (int)workers_.size() + 1; }

 private:
  // The state word: pass number (high 32 bits), the open flag, and the
  // number of workers inside the pass (low 31 bits).
  static constexpr std::uint64_t kOpen = 1ull << 31;

  // One step of a wait: a few short pauses, then the thread gives its core
  // up each time round, so that waiting costs little when there are more
  // threads than cores.
  static void wait_step(unsigned spins) {
    if (spins < 32u) BT_POOL_CPU_RELAX();
    else std::this_thread::yield();
  }

  void loop() {
    fp_.apply();
    std::uint32_t seen = 0;   // the last pass this worker joined or missed
    for (unsigned spins = 0;;) {
      if (stop_.load()) return;
      std::uint64_t s = state_.load();
      const std::uint32_t pass = (std::uint32_t)(s >> 32);
      if (pass != seen && (s & kOpen) != 0) {
        // Join: counted in, unless the pass was closed in the meantime.
        if (state_.compare_exchange_weak(s, s + 1)) {
          try {
            for (int k; (k = next_.fetch_add(1)) < n_;) call_(ctx_, k);
          } catch (...) {
            std::lock_guard<std::mutex> lock(err_mu_);
            if (!err_) err_ = std::current_exception();
            next_.store(n_);
          }
          state_.fetch_sub(1);
          seen = pass;
          spins = 0;
        }
        continue;
      }
      seen = pass;
      wait_step(spins++);
    }
  }

  std::vector<std::thread> workers_;
  std::atomic<std::uint64_t> state_{0};
  std::atomic<int> next_{0};
  std::atomic<bool> stop_{false};
  std::uint32_t pass_ = 0;
  const void* ctx_ = nullptr;
  void (*call_)(const void*, int) = nullptr;
  int n_ = 0;
  std::mutex err_mu_;
  std::exception_ptr err_;   // a worker's first exception in this pass
  FpEnv fp_;                 // the creating thread's floating-point settings
};

}  // namespace rr

#endif
