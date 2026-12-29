// src/hal_paths.h
//
// The full-data path of hal() and its fold paths, run side by side.
//
// The fold paths run on the lambdas of the full-data path. That grid is known
// once the full-data path has its largest lambda, before its first solve; only
// the length at which the path stops is known at the end. So the folds start at
// once, wait for the grid when they have set up their design, and look before
// each lambda whether the full-data path has stopped short of it. A fold that
// meets the stopping rule itself, a sign that the full-data path is about to
// stop too, waits for that path before it goes on. A fold that was ahead is cut
// back afterwards (PathOut::cut): a solution does not depend on the lambdas
// after it, so what is left is the path a fold started later gives.
#ifndef ROADRUNNER_HAL_PATHS_H
#define ROADRUNNER_HAL_PATHS_H

#include <atomic>
#include <climits>
#include <condition_variable>
#include <cstddef>
#include <mutex>
#include <vector>

namespace {

// What the full-data path tells the fold paths.
class HalGrid {
 public:
  // From the full-data path: its lambdas, before the first solve, ...
  void publish(const std::vector<double>& lam) {
    {
      std::lock_guard<std::mutex> hold(m_);
      lam_ = lam;
      ready_ = true;
    }
    cv_.notify_all();
  }
  // it goes on to lambda k (0-based), ...
  void reach(int k) {
    {
      std::lock_guard<std::mutex> hold(m_);
      at_ = k;
    }
    cv_.notify_all();
  }
  // ... and the number it kept, at the end, however it ended.
  void finish(int kept) {
    {
      std::lock_guard<std::mutex> hold(m_);
      kept_.store(kept);
      ready_ = true;
    }
    cv_.notify_all();
  }
  // From a fold path: waits for the lambdas. Empty when the full-data path
  // ended without them. They do not change any more.
  const std::vector<double>& lambdas() {
    std::unique_lock<std::mutex> hold(m_);
    cv_.wait(hold, [this] { return ready_; });
    return lam_;
  }
  // The full-data path has ended before lambda k. With `sure`, waits until it
  // has ended or gone on to k.
  bool past(int k, bool sure) {
    if (sure) {
      std::unique_lock<std::mutex> hold(m_);
      cv_.wait(hold, [this, k] { return at_ >= k || kept_.load() != INT_MAX; });
    }
    return k >= kept_.load();
  }

 private:
  std::mutex m_;
  std::condition_variable cv_;
  bool ready_ = false;
  int at_ = 0;
  std::vector<double> lam_;
  std::atomic<int> kept_{INT_MAX};
};

}  // namespace

#endif  // ROADRUNNER_HAL_PATHS_H
