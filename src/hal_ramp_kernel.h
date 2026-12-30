// src/hal_ramp_kernel.h
//
// Part of rr_simd_kernels.h, which includes it once per build: no include guard.
//
// HalSet::sums() of hal_sums.h for order 1 and as many vectors q at once as a
// register has lanes (RR_LANES): the grid is walked once, and every lane takes
// the scalar code's operations in its order. A lane is one of four in q and out.

#if RR_PAIR
#define RR_LANES 2
typedef v2d vreg;
#define RR_REG(c) (v2d{(c), (c)})
#else
#define RR_LANES 4
typedef v4d vreg;
#define RR_REG(c) splat(c)
#endif
#define RR_LDR(v, ptr) std::memcpy(&(v), (ptr), sizeof(vreg))
#define RR_STR(ptr, v) std::memcpy((ptr), &(v), sizeof(vreg))

template <int D>
static void ramps_by_lane(const RampGrid& grid, const double* q, double* work, double* out) {
  const RampGrid s = grid;  // a copy: the stores below could change `grid`
  constexpr int P = 1 << (D - 1), L = RR_LANES, H = P / 2 * L;
  const std::size_t slab = (std::size_t)s.nc * P * L, cells = s.nb * slab;
  double* m0 = work;
  double* m1 = m0 + cells;
  double* run = m1 + cells;
  const vreg zero = RR_REG(0.0);
  vreg x, y;
  for (std::size_t e = 0; e < 2 * cells + slab; e += L) RR_STR(work + e, zero);
  int k = 0;
  for (int a = s.na - 1; a >= 0 && k < s.count; --a) {
    const vreg ga = RR_REG(s.ga[a]);
    for (std::size_t e = 0; e < cells; e += L) {
      RR_LDR(x, m1 + e); RR_LDR(y, m0 + e);
      x += ga * y;
      RR_STR(m1 + e, x);
    }
    for (int i = s.rows_at[a], end = s.rows_at[a + 1]; i < end; ++i) {
      const double* r = s.rest + (std::size_t)i * D;
      double* c0 = m0 + (std::size_t)s.cell[i] * P * L;
      double* c1 = m1 + (std::size_t)s.cell[i] * P * L;
      const vreg r0 = RR_REG(r[0]);
      vreg w;
      RR_LDR(w, q + 4 * (std::size_t)s.row[i]);
#define RR_CELL(E, W)                                             \
      y = (W);                                                    \
      RR_LDR(x, c0 + (E) * L); x += y; RR_STR(c0 + (E) * L, x);   \
      RR_LDR(x, c1 + (E) * L); x += y * r0; RR_STR(c1 + (E) * L, x);
      RR_CELL(0, w)
      if (D >= 2) { const vreg rc = RR_REG(r[D - 1]); RR_CELL(1 % P, w * rc) }
      if (D == 3) {
        const vreg rb = RR_REG(r[1 % D]), rc = RR_REG(r[D - 1]);
        w = w * rb;
        RR_CELL(2 % P, w)
        RR_CELL(3 % P, w * rc)
      }
#undef RR_CELL
    }
    if (s.knot[k].a != a) continue;
    if (D == 3) for (std::size_t e = 0; e < slab; e += L) RR_STR(run + e, zero);
    for (int b = s.nb - 1; b >= 0 && k < s.count && s.knot[k].a == a; --b) {
      const double* t = m1;
      if (D == 3) {
        const vreg gb = RR_REG(s.gb[b]);
        const double* m = m1 + b * slab;
        for (std::size_t c = 0; c < slab; c += P * L)
          for (int e = 0; e < H; e += L) {  // the sums without b's factor, then with it
            vreg f, g;
            RR_LDR(x, run + c + e); RR_LDR(y, run + c + e + H);
            RR_LDR(f, m + c + e); RR_LDR(g, m + c + e + H);
            y += gb * x + g;
            x += f;
            RR_STR(run + c + e, x); RR_STR(run + c + e + H, y);
          }
        t = run;
      }
      vreg z0 = zero, z1 = zero;
      int c = s.nc;
      for (; k < s.count && s.knot[k].a == a && s.knot[k].b == b; ++k) {
        if (D == 1) RR_LDR(z1, t);
        while (D > 1 && c > s.knot[k].c) {
          --c;
          RR_LDR(x, t + ((std::size_t)c * P + P - 1) * L);
          z1 += RR_REG(s.gc[c]) * z0 + x;
          RR_LDR(x, t + ((std::size_t)c * P + P - 1 - (D > 1)) * L);
          z0 += x;
        }
        RR_STR(out + 4 * (std::size_t)s.knot[k].r, z1);
      }
    }
  }
}

static void ramp_sums4(const RampGrid& s, int nq, const double* q, double* work, double* out) {
  for (int h = 0; h < nq; h += RR_LANES) {
    if (s.d == 1) ramps_by_lane<1>(s, q + h, work, out + h);
    else if (s.d == 2) ramps_by_lane<2>(s, q + h, work, out + h);
    else ramps_by_lane<3>(s, q + h, work, out + h);
  }
}

#undef RR_LANES
#undef RR_REG
#undef RR_LDR
#undef RR_STR
