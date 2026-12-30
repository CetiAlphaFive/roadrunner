// src/hal_cols.h
//
// The dense columns of one path of hal().
//
// The path fitter (enet_path.h) needs the centred and scaled values of a column
// once it joins the ever-active set, or when the scan (hal_scan.h) leaves a
// comparison undecided: a small part of a hal() basis. The columns are made then,
// in the order they are asked for, instead of all of them for every path.
#ifndef ROADRUNNER_HAL_COLS_H
#define ROADRUNNER_HAL_COLS_H

#include <cstddef>
#include <memory>
#include <vector>

#include "enet_loss.h"

namespace {

class HalCols {
 public:
  // p columns of n values, none of them made.
  void setup(int n, int p) {
    n_ = n;
    made_ = 0;
    at_.assign(p, nullptr);
    blocks_.clear();
  }
  // Null until the column is made.
  const double* get(int j) const { return at_[j]; }
  // The place of column j, for the caller to fill. It does not move later.
  double* make(int j) {
    if (made_ % kBlock == 0)
      blocks_.emplace_back(new_buffer(static_cast<std::size_t>(n_) * kBlock));
    double* col = blocks_.back().get() + (made_ % kBlock) * n_;
    ++made_;
    at_[j] = col;
    return col;
  }

 private:
  static const std::size_t kBlock = 32;  // columns allocated at once
  std::size_t n_ = 0, made_ = 0;
  std::vector<const double*> at_;
  std::vector<std::unique_ptr<double, FreeBuffer>> blocks_;
};

}  // namespace

#endif  // ROADRUNNER_HAL_COLS_H
