// src/hal_bits.h
//
// The ever-active columns of hal() with smoothness 0, one bit a row.
//
// Coordinate descent (enet_path.h) reads the columns of E_ over and over. An
// indicator column is 0 or 1 before it is centred and scaled, so a product
// with it is a sum over the set bits, an update subtracts one number there, and
// the centre and the scale enter as scalars. When all rows weigh the same the
// cross products are counts of common bits. The iterates are those of the dense
// columns up to rounding; 64 times less memory is read.
#ifndef ROADRUNNER_HAL_BITS_H
#define ROADRUNNER_HAL_BITS_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "hal_scan.h"
#include "rr_simd.h"

namespace {

class HalBits {
 public:
  bool on() const { return x_ != nullptr; }

  // `rows`: the rows of the design in this fit, which weigh w each.
  void setup(const ScanCols& x, const std::vector<int>& rows, double w) {
    x_ = &x;
    n_ = static_cast<int>(rows.size());
    w_ = w;
    place_.assign(x.n, -1);
    for (int i = 0; i < n_; ++i) place_[rows[i]] = i;
  }

  // Column j of the design becomes the next member.
  void add(int j, double centre, double scale) {
    const int k = static_cast<int>(centre_.size());
    if (k % 4 == 0) blocks_.emplace_back((n_ + 7) / 8, 0u);
    std::vector<unsigned>& to = blocks_.back();
    for (std::size_t t = x_->from(j); t < x_->from(j + 1); ++t) {
      const int i = place_[x_->row16.empty() ? x_->row[t] : x_->row16[t]];
      if (i >= 0) to[i >> 3] |= 1u << (16 * ((i & 7) >> 2) + 4 * (k % 4) + (i & 3));
    }
    centre_.push_back(centre);
    scale_.push_back(scale);
  }

  // cd_sweep() (rr_simd.h) with the members at `u` taken out of q and the
  // members at `x` correlated with it, each lot from one block. Returns sum(q).
  double sweep(const rr_simd::Kernels& kn, double* q, int nu, const int* u, const double* d,
               double d0, int nd, const int* x, double* g) const {
    int cu[4], cx[4];
    double e[4];
    for (int k = 0; k < nu; ++k) {
      cu[k] = u[k] % 4;
      e[k] = w_ * d[k] / scale_[u[k]];
      d0 -= d[k] * centre_[u[k]] / scale_[u[k]];
    }
    for (int k = 0; k < nd; ++k) cx[k] = x[k] % 4;
    const double s = kn.bit_sweep(q, nu, nu > 0 ? blocks_[u[0] / 4].data() : nullptr, cu, e, w_ * d0,
                                  nd, nd > 0 ? blocks_[x[0] / 4].data() : nullptr, cx, n_, g);
    for (int k = 0; k < nd; ++k) g[k] = (g[k] - centre_[x[k]] * s) / scale_[x[k]];
    return s;
  }

  // The weighted cross products of block b (4 x 4).
  void cross(int b, double* C) const {
    const std::vector<unsigned>& x = blocks_[b];
    const int size = std::min<int>(4, static_cast<int>(centre_.size()) - 4 * b);
    double both[4][4];
    for (int s = 0; s < size; ++s)
      for (int t = 0; t <= s; ++t) both[s][t] = both[t][s] = common(x, 4 * s, 4 * t);
    for (int s = 0; s < size; ++s) {
      const double cs = centre_[4 * b + s];
      for (int t = 0; t < size; ++t) {
        const double ct = centre_[4 * b + t];
        C[4 * s + t] = w_ * (both[s][t] - ct * both[s][s] - cs * both[t][t] + cs * ct * n_) /
          (scale_[4 * b + s] * scale_[4 * b + t]);
      }
    }
  }

  // Member k with coefficient b on the scale of the design, for add_to().
  void take(int k, double b) {
    at_.push_back(k);
    b_.push_back(-b);
  }
  // f += the members taken, not centred.
  void add_to(const rr_simd::Kernels& kn, double* f) {
    for (std::size_t k = 0; k < at_.size();) {
      const int block = at_[k] / 4;
      int c[4], nu = 0;
      const double* b = b_.data() + k;
      for (; k < at_.size() && at_[k] / 4 == block; ++k) c[nu++] = at_[k] % 4;
      kn.bit_sweep(f, nu, blocks_[block].data(), c, b, 0.0, 0, nullptr, nullptr, n_, nullptr);
    }
    at_.clear();
    b_.clear();
  }

 private:
  // The rows in both of two columns of a block, whose bits start at s and t.
  static double common(const std::vector<unsigned>& x, int s, int t) {
    std::uint32_t n = 0;
    for (const std::uint32_t z : x) {
      std::uint32_t y = (z >> s) & (z >> t) & 0x000F000Fu;
      y -= (y >> 1) & 0x00050005u;
      y = (y & 0x00030003u) + ((y >> 2) & 0x00030003u);
      n += (y + (y >> 16)) & 0xFu;
    }
    return n;
  }

  const ScanCols* x_ = nullptr;
  int n_ = 0;
  double w_ = 0.0;
  std::vector<int> place_;                     // of a row of the design in this fit, or -1
  std::vector<std::vector<unsigned>> blocks_;  // four members each, in the order of E_
  std::vector<double> centre_, scale_;         // per member
  std::vector<int> at_;                        // the members taken,
  std::vector<double> b_;                      // and minus their coefficients
};

}  // namespace

#endif  // ROADRUNNER_HAL_BITS_H
