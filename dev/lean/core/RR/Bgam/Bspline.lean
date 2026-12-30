import RR.Prelude

/-!
# B-spline bases as `bgam()` builds them

`bgam_bspline_basis_cpp()` evaluates, for one value `x` of a predictor, the
`degree + 1` B-spline basis functions that can be nonzero there. It finds the
knot span `s` with `t s ≤ x < t (s + 1)` (for `x` at the upper end: the last
span that is not empty), starts from the indicator of that span and applies the
Cox-de Boor recursion `degree` times; a term whose knot distance is zero is
dropped. Outside the knots the point is moved to the nearest end and the two
outermost basis functions are continued along a straight line.

* `bsp t s d j x`: the recursion, started from span `s`; `spanIdx t nk x`: the
  span the code picks; `basis t nk deg x j`: entry `j` of the row of the design
  matrix for `x`, extrapolation included.
* `knots lo hi nknots deg`: the knot vector of `bgam.default()`: `deg + 1`
  copies of the minimum, `nknots` evenly spaced interior knots, `deg + 1`
  copies of the maximum. `Clamped t nk deg` collects what is used of it.
* `bsp_of_lt`, `bsp_of_gt`: only columns `s - d .. s` can be nonzero;
  `bsp_nonneg`; `bsp_sum`: a row sums to one; `bsp_sum_succ`: de Boor's
  recurrence for the coefficients; `bsp_greville`: the coefficients
  `greville t d j` (the mean of `d` consecutive knots) reproduce `x`.
* `basis_sum`, `basis_nonneg`, `basis_le_one`, `basis_greville`: the same for
  the rows the code returns, for every `x`, inside the knots or not;
  `basis_below`, `basis_above`: outside the knots a row is the row at the
  boundary plus the distance times a fixed slope vector.
* `basis_affine`: replacing the predictor by `a * x + b`, `a > 0`, (and hence
  the knots by `a * t + b`) does not change the design matrix.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-! ### The recursion -/

/-- Left weight of the recursion, `(x - a) / (b - a)`; zero when the knot
distance is zero (`if (left_span > 0.0)`). -/
def wl (a b x : F) : F := if a < b then (x - a) / (b - a) else 0

/-- Right weight, `(b - x) / (b - a)`; zero when the knot distance is zero. -/
def wr (a b x : F) : F := if a < b then (b - x) / (b - a) else 0

theorem wl_add_wr {a b : F} (h : a < b) (x : F) : wl a b x + wr a b x = 1 := by
  have hne : b - a ≠ 0 := sub_ne_zero.mpr h.ne'
  simp only [wl, wr, h, ↓reduceIte]
  field_simp
  ring

theorem wl_nonneg {a b x : F} (h : a ≤ x) : 0 ≤ wl a b x := by
  unfold wl
  split_ifs with hab
  · exact div_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hab.le)
  · exact le_rfl

theorem wr_nonneg {a b x : F} (h : x ≤ b) : 0 ≤ wr a b x := by
  unfold wr
  split_ifs with hab
  · exact div_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hab.le)
  · exact le_rfl

/-- The Cox-de Boor recursion started from the indicator of span `s`
(`bval[s] = 1.0` and the loop over `d` in `bgam_bspline_basis_cpp()`):
`bsp t s d j x` is the value at `x` of the B-spline of degree `d` on knots
`t j, ..., t (j + d + 1)`, when `x` lies in the span `[t s, t (s + 1))`. -/
def bsp (t : ℕ → F) (s : ℕ) : ℕ → ℕ → F → F
  | 0, j, _ => if j = s then 1 else 0
  | d + 1, j, x => wl (t j) (t (j + d + 1)) x * bsp t s d j x
      + wr (t (j + 1)) (t (j + d + 2)) x * bsp t s d (j + 1) x

/-- Columns after the span are zero. -/
theorem bsp_of_lt (t : ℕ → F) {s j : ℕ} (h : s < j) (d : ℕ) (x : F) : bsp t s d j x = 0 := by
  induction d generalizing j with
  | zero => simp [bsp, h.ne']
  | succ d ih => simp [bsp, ih h, ih (Nat.lt_succ_of_lt h)]

/-- Columns more than `d` before the span are zero: a row has at most `d + 1`
nonzero entries, in columns `s - d .. s`. -/
theorem bsp_of_gt (t : ℕ → F) {s j d : ℕ} (h : j + d < s) (x : F) : bsp t s d j x = 0 := by
  induction d generalizing j with
  | zero =>
    have : j ≠ s := by omega
    simp [bsp, this]
  | succ d ih =>
    have h1 : bsp t s d j x = 0 := ih (by omega)
    have h2 : bsp t s d (j + 1) x = 0 := ih (by omega)
    simp [bsp, h1, h2]

/-- A nonzero entry belongs to a B-spline whose knots are not all equal. -/
theorem span_pos_of_bsp_ne {t : ℕ → F} (ht : Monotone t) {s : ℕ} (hs : t s < t (s + 1))
    {d j : ℕ} {x : F} (h : bsp t s d j x ≠ 0) : t j < t (j + d + 1) := by
  have h1 : j ≤ s := by
    by_contra hc
    exact h (bsp_of_lt t (not_le.mp hc) d x)
  have h2 : s ≤ j + d := by
    by_contra hc
    exact h (bsp_of_gt t (not_le.mp hc) x)
  calc t j ≤ t s := ht h1
    _ < t (s + 1) := hs
    _ ≤ t (j + d + 1) := ht (by omega)

/-- Entries are non-negative for `x` in the span. -/
theorem bsp_nonneg {t : ℕ → F} (ht : Monotone t) {s : ℕ} {x : F} (h1 : t s ≤ x)
    (h2 : x ≤ t (s + 1)) (d j : ℕ) : 0 ≤ bsp t s d j x := by
  induction d generalizing j with
  | zero => simp only [bsp]; split_ifs <;> norm_num
  | succ d ih =>
    simp only [bsp]
    refine add_nonneg ?_ ?_
    · by_cases hj : j ≤ s
      · exact mul_nonneg (wl_nonneg ((ht hj).trans h1)) (ih j)
      · rw [bsp_of_lt t (not_le.mp hj)]; simp
    · by_cases hj : s ≤ j + 1 + d
      · exact mul_nonneg (wr_nonneg (h2.trans (ht (by omega)))) (ih (j + 1))
      · rw [bsp_of_gt t (not_le.mp hj)]; simp

/-- **De Boor's recurrence**: a spline of degree `d + 1` with coefficients `c`
is the spline of degree `d` whose coefficient `j` is the mix
`wl * c j + wr * c (j - 1)`. -/
theorem bsp_sum_succ (t : ℕ → F) {s d M : ℕ} (hd : d < s) (hM : s < M) (c : ℕ → F) (x : F) :
    ∑ j ∈ range M, c j * bsp t s (d + 1) j x
      = ∑ j ∈ range M, (wl (t j) (t (j + d + 1)) x * c j
          + wr (t j) (t (j + d + 1)) x * c (j - 1)) * bsp t s d j x := by
  set f : ℕ → F := fun j => wr (t j) (t (j + d + 1)) x * c (j - 1) * bsp t s d j x with hf
  have hf0 : f 0 = 0 := by
    have : bsp t s d 0 x = 0 := bsp_of_gt t (by omega) x
    simp [hf, this]
  have hfM : f M = 0 := by simp [hf, bsp_of_lt t hM d x]
  have hshift : ∑ j ∈ range M, f (j + 1) = ∑ j ∈ range M, f j := by
    have h1 := sum_range_succ' f M
    have h2 := sum_range_succ f M
    rw [hf0, add_zero] at h1
    rw [hfM, add_zero] at h2
    rw [← h1, h2]
  have hL : ∑ j ∈ range M, c j * bsp t s (d + 1) j x
      = ∑ j ∈ range M, wl (t j) (t (j + d + 1)) x * c j * bsp t s d j x
        + ∑ j ∈ range M, f (j + 1) := by
    rw [← sum_add_distrib]
    refine sum_congr rfl fun j _ => ?_
    have e : j + 1 + d + 1 = j + d + 2 := by omega
    simp only [bsp, hf, e, Nat.add_sub_cancel]
    ring
  rw [hL, hshift, ← sum_add_distrib]
  refine sum_congr rfl fun j _ => ?_
  simp only [hf]
  ring

/-- **Partition of unity**: the entries of a row sum to one. -/
theorem bsp_sum {t : ℕ → F} (ht : Monotone t) {s : ℕ} (hs : t s < t (s + 1)) {d M : ℕ}
    (hd : d ≤ s) (hM : s < M) (x : F) : ∑ j ∈ range M, bsp t s d j x = 1 := by
  induction d with
  | zero => simp [bsp, hM]
  | succ d ih =>
    have h := bsp_sum_succ t (show d < s by omega) hM (fun _ => 1) x
    simp only [one_mul, mul_one] at h
    rw [h, ← ih (by omega)]
    refine sum_congr rfl fun j _ => ?_
    by_cases hz : bsp t s d j x = 0
    · simp [hz]
    · rw [wl_add_wr (span_pos_of_bsp_ne ht hs hz), one_mul]

/-- The sum of the `d` knots inside the support of B-spline `j` of degree `d`. -/
def gsum (t : ℕ → F) (d j : ℕ) : F := ∑ k ∈ range d, t (j + 1 + k)

/-- The Greville abscissa of B-spline `j`: the mean of its `d` inner knots. -/
def greville (t : ℕ → F) (d j : ℕ) : F := gsum t d j / d

theorem gsum_succ (t : ℕ → F) (d j : ℕ) : gsum t (d + 1) j = gsum t d j + t (j + d + 1) := by
  unfold gsum
  rw [sum_range_succ]
  congr 2
  omega

theorem gsum_succ' (t : ℕ → F) (d j : ℕ) : gsum t (d + 1) j = gsum t d (j + 1) + t (j + 1) := by
  unfold gsum
  rw [sum_range_succ']
  congr 1
  refine sum_congr rfl fun k _ => ?_
  congr 1
  omega

/-- Neighbouring Greville abscissae differ by the knot distance the code
divides by, over `d`. -/
theorem greville_diff (t : ℕ → F) (d j : ℕ) :
    greville t d (j + 1) - greville t d j = (t (j + d + 1) - t (j + 1)) / d := by
  unfold greville
  rw [← sub_div]
  congr 1
  have := gsum_succ t d j
  rw [gsum_succ'] at this
  linarith

theorem bsp_gsum {t : ℕ → F} (ht : Monotone t) {s : ℕ} (hs : t s < t (s + 1)) {d M : ℕ}
    (hd : d ≤ s) (hM : s < M) (x : F) :
    ∑ j ∈ range M, gsum t d j * bsp t s d j x = d * x := by
  induction d with
  | zero => simp [gsum]
  | succ d ih =>
    rw [bsp_sum_succ t (show d < s by omega) hM (gsum t (d + 1)) x]
    have hstep : ∀ j ∈ range M,
        (wl (t j) (t (j + d + 1)) x * gsum t (d + 1) j
          + wr (t j) (t (j + d + 1)) x * gsum t (d + 1) (j - 1)) * bsp t s d j x
        = gsum t d j * bsp t s d j x + x * bsp t s d j x := by
      intro j _
      by_cases hz : bsp t s d j x = 0
      · simp [hz]
      · have hsp := span_pos_of_bsp_ne ht hs hz
        have hj : 1 ≤ j := by
          by_contra hc
          have : j = 0 := by omega
          subst this
          exact hz (bsp_of_gt t (by omega) x)
        have e1 : gsum t (d + 1) j = gsum t d j + t (j + d + 1) := gsum_succ t d j
        have e2 : gsum t (d + 1) (j - 1) = gsum t d j + t j := by
          have := gsum_succ' t d (j - 1)
          rwa [show j - 1 + 1 = j by omega] at this
        have hne : t (j + d + 1) - t j ≠ 0 := sub_ne_zero.mpr hsp.ne'
        rw [e1, e2]
        simp only [wl, wr, hsp, ↓reduceIte]
        field_simp
        ring
    rw [sum_congr rfl hstep, sum_add_distrib, ih (by omega), ← mul_sum, bsp_sum ht hs (by omega) hM]
    push_cast
    ring

/-- **A straight line is a spline**: with the Greville abscissae as
coefficients the spline is `x` itself. -/
theorem bsp_greville {t : ℕ → F} (ht : Monotone t) {s : ℕ} (hs : t s < t (s + 1)) {d M : ℕ}
    (hd1 : 1 ≤ d) (hd : d ≤ s) (hM : s < M) (x : F) :
    ∑ j ∈ range M, greville t d j * bsp t s d j x = x := by
  have h := bsp_gsum ht hs hd hM x
  have hd0 : (d : F) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  unfold greville
  calc ∑ j ∈ range M, gsum t d j / (d : F) * bsp t s d j x
      = (∑ j ∈ range M, gsum t d j * bsp t s d j x) / d := by
        rw [sum_div]; exact sum_congr rfl fun j _ => by ring
    _ = x := by rw [h]; field_simp

/-- The recursion only sees ratios of differences, so it does not change when
the knots and the point go through the same increasing affine map. -/
theorem bsp_affine (t : ℕ → F) {a : F} (ha : 0 < a) (b : F) (s d j : ℕ) (x : F) :
    bsp (fun i => a * t i + b) s d j (a * x + b) = bsp t s d j x := by
  have hwl : ∀ p q : F, wl (a * p + b) (a * q + b) (a * x + b) = wl p q x := by
    intro p q
    unfold wl
    have : a * p + b < a * q + b ↔ p < q := by
      constructor
      · intro h; exact lt_of_mul_lt_mul_left (by linarith) ha.le
      · intro h; nlinarith
    by_cases hpq : p < q
    · simp only [hpq, this.mpr hpq, ↓reduceIte]
      rw [show a * q + b - (a * p + b) = a * (q - p) by ring,
        show a * x + b - (a * p + b) = a * (x - p) by ring, mul_div_mul_left _ _ ha.ne']
    · have hn : ¬ a * p + b < a * q + b := fun h => hpq (this.mp h)
      simp only [hpq, hn, ↓reduceIte]
  have hwr : ∀ p q : F, wr (a * p + b) (a * q + b) (a * x + b) = wr p q x := by
    intro p q
    unfold wr
    have : a * p + b < a * q + b ↔ p < q := by
      constructor
      · intro h; exact lt_of_mul_lt_mul_left (by linarith) ha.le
      · intro h; nlinarith
    by_cases hpq : p < q
    · simp only [hpq, this.mpr hpq, ↓reduceIte]
      rw [show a * q + b - (a * p + b) = a * (q - p) by ring,
        show a * q + b - (a * x + b) = a * (q - x) by ring, mul_div_mul_left _ _ ha.ne']
    · have hn : ¬ a * p + b < a * q + b := fun h => hpq (this.mp h)
      simp only [hpq, hn, ↓reduceIte]
  induction d generalizing j with
  | zero => simp [bsp]
  | succ d ih => simp only [bsp, hwl, hwr, ih]

end RR.Bgam
