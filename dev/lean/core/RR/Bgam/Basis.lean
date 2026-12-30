import RR.Bgam.Bspline

/-!
# The design matrix of one `bgam()` base-learner

* `spanIdx t nk x`: the knot span `bgam_bspline_basis_cpp()` picks for a point
  inside the knots; `spanIdx_spec`: it contains the point and is not empty.
* `basis t nk deg x j`: entry `j` of the row for `x`: the point is moved to
  the nearest end of the knots, the recursion `bsp` is run there, and
  `extra`, the distance moved times `± deg / (knot distance)`, is added to the
  two outermost columns.
* `Clamped t nk deg`: what is used of the knot vector: non-decreasing, the
  first `deg + 1` and the last `deg + 1` knots equal, and a non-empty span next
  to each end. `knots lo hi nknots deg` is the knot vector of
  `bgam.default()` (`knots_clamped`).
* `basis_sum`, `basis_nonneg`, `basis_le_one`, `basis_greville`,
  `basis_below`, `basis_above`, `basis_affine`, `knots_affine`: see
  `RR/Bgam/Bspline.lean`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-! ### The knot span -/

/-- The span the code evaluates a point in, for `t 0 ≤ x ≤ t (nk - 1)`: the
last `s` with `t s ≤ x` (`std::upper_bound(...) - 1`), or, for `x` at the
upper end, the last span with `t s < t (s + 1)` (`last_span`). -/
def spanIdx (t : ℕ → F) (nk : ℕ) (x : F) : ℕ :=
  if t (nk - 1) ≤ x then Nat.findGreatest (fun j => t j < t (j + 1)) (nk - 2)
  else Nat.findGreatest (fun j => t j ≤ x) (nk - 1)

/-- The chosen span contains the point, is not empty, and is a span of the
knot vector. -/
theorem spanIdx_spec {t : ℕ → F} (ht : Monotone t) {nk : ℕ} (hnk : 2 ≤ nk)
    (h0 : t 0 < t (nk - 1)) {x : F} (hx0 : t 0 ≤ x) (hx1 : x ≤ t (nk - 1)) :
    t (spanIdx t nk x) ≤ x ∧ x ≤ t (spanIdx t nk x + 1)
      ∧ t (spanIdx t nk x) < t (spanIdx t nk x + 1) ∧ spanIdx t nk x + 2 ≤ nk := by
  unfold spanIdx
  split_ifs with hc
  · have hx : x = t (nk - 1) := le_antisymm hx1 hc
    set P : ℕ → Prop := fun j => t j < t (j + 1) with hP
    have hex : ∃ j, j ≤ nk - 2 ∧ P j := by
      by_contra hne
      push Not at hne
      have hall : ∀ k, k ≤ nk - 1 → t k ≤ t 0 := by
        intro k
        induction k with
        | zero => intro _; exact le_rfl
        | succ k ih =>
          intro hk
          have := hne k (by omega)
          simp only [hP, not_lt] at this
          exact this.trans (ih (by omega))
      exact absurd (hall (nk - 1) le_rfl) (not_le.mpr h0)
    obtain ⟨j0, hj0, hPj0⟩ := hex
    set s := Nat.findGreatest P (nk - 2) with hs
    have hPs : P s := Nat.findGreatest_spec hj0 hPj0
    have hsle : s ≤ nk - 2 := Nat.findGreatest_le _
    have hflat : ∀ m, s + 1 + m ≤ nk - 1 → t (s + 1 + m) = t (s + 1) := by
      intro m
      induction m with
      | zero => intro _; rfl
      | succ m ih =>
        intro hm
        have hnP : ¬ P (s + 1 + m) :=
          Nat.findGreatest_is_greatest (P := P) (n := nk - 2)
            (show Nat.findGreatest P (nk - 2) < s + 1 + m by omega) (by omega)
        simp only [hP, not_lt] at hnP
        have h1 : t (s + 1 + (m + 1)) ≤ t (s + 1) := by
          rw [← ih (by omega)]; exact hnP
        exact le_antisymm h1 (ht (by omega))
    have hend : t (s + 1) = t (nk - 1) := by
      have := hflat (nk - 1 - (s + 1)) (by omega)
      rw [← this]; congr 1; omega
    refine ⟨?_, ?_, hPs, by omega⟩
    · rw [hx, ← hend]; exact (show t s < t (s + 1) from hPs).le
    · rw [hx, hend]
  · have hlt : x < t (nk - 1) := not_le.mp hc
    set Q : ℕ → Prop := fun j => t j ≤ x with hQ
    set s := Nat.findGreatest Q (nk - 1) with hs
    have hQs : Q s := Nat.findGreatest_spec (Nat.zero_le _) (show Q 0 from hx0)
    have hsle : s ≤ nk - 1 := Nat.findGreatest_le _
    have hsne : s ≠ nk - 1 := by
      intro h
      rw [h] at hQs
      exact absurd hQs (not_le.mpr hlt)
    have hnQ : ¬ Q (s + 1) := Nat.findGreatest_is_greatest (P := Q) (n := nk - 1)
      (show Nat.findGreatest Q (nk - 1) < s + 1 by omega) (by omega)
    simp only [hQ, not_le] at hnQ
    exact ⟨hQs, hnQ.le, lt_of_le_of_lt hQs hnQ, by omega⟩

/-! ### A row of the design matrix -/

/-- `1` in column `k`, `0` elsewhere. -/
def ind (j k : ℕ) : F := if j = k then 1 else 0

/-- What the code adds to a row for a point outside the knots: the distance
from the boundary times the slope `± deg / (knot distance)` of the two
outermost basis functions there (`bval[0] -= h; bval[1] += h` below the knots,
columns `K - 2` and `K - 1` above, `K = nk - deg - 1`). -/
def extra (t : ℕ → F) (nk deg : ℕ) (x : F) (j : ℕ) : F :=
  if x < t 0 then
    (deg : F) * (x - t 0) / (t (deg + 1) - t 1) * (ind j 1 - ind j 0)
  else if t (nk - 1) < x then
    (deg : F) * (x - t (nk - 1)) / (t (nk - 2) - t (nk - 2 - deg))
      * (ind j (nk - deg - 2) - ind j (nk - deg - 3))
  else 0

/-- The point moved to the nearest end of the knots. -/
def clampX (t : ℕ → F) (nk : ℕ) (x : F) : F := max (t 0) (min (t (nk - 1)) x)

/-- Entry `j` of the row of the design matrix for the value `x`
(`bgam_bspline_basis_cpp()`), for a knot vector `t 0, ..., t (nk - 1)`. -/
def basis (t : ℕ → F) (nk deg : ℕ) (x : F) (j : ℕ) : F :=
  bsp t (spanIdx t nk (clampX t nk x)) deg j (clampX t nk x) + extra t nk deg x j

/-- What is used of the knot vector `bgam.default()` builds. -/
structure Clamped (t : ℕ → F) (nk deg : ℕ) : Prop where
  mono : Monotone t
  deg_pos : 1 ≤ deg
  size : 2 * deg + 2 ≤ nk
  lo : t deg = t 0
  lo_lt : t deg < t (deg + 1)
  hi_lt : t (nk - 2 - deg) < t (nk - 1 - deg)
  hi : t (nk - 1 - deg) = t (nk - 1)

namespace Clamped

variable {t : ℕ → F} {nk deg : ℕ}

theorem lt_ends (h : Clamped t nk deg) : t 0 < t (nk - 1) :=
  calc t 0 = t deg := h.lo.symm
    _ < t (deg + 1) := h.lo_lt
    _ ≤ t (nk - 1) := h.mono (by have := h.size; omega)

theorem clamp_mem (h : Clamped t nk deg) (x : F) :
    t 0 ≤ clampX t nk x ∧ clampX t nk x ≤ t (nk - 1) :=
  ⟨le_max_left _ _, max_le h.lt_ends.le (min_le_left _ _)⟩

/-- The span of a (clamped) point: it contains the point, is not empty, and
all `deg + 1` basis functions over it are columns of the matrix. -/
theorem span (h : Clamped t nk deg) (x : F) :
    t (spanIdx t nk (clampX t nk x)) ≤ clampX t nk x
      ∧ clampX t nk x ≤ t (spanIdx t nk (clampX t nk x) + 1)
      ∧ t (spanIdx t nk (clampX t nk x)) < t (spanIdx t nk (clampX t nk x) + 1)
      ∧ deg ≤ spanIdx t nk (clampX t nk x)
      ∧ spanIdx t nk (clampX t nk x) < nk - deg - 1 := by
  have hsz := h.size
  obtain ⟨h1, h2, h3, h4⟩ := spanIdx_spec h.mono (by omega) h.lt_ends
    (h.clamp_mem x).1 (h.clamp_mem x).2
  refine ⟨h1, h2, h3, ?_, ?_⟩
  · by_contra hc
    have hle : t (spanIdx t nk (clampX t nk x) + 1) ≤ t deg := h.mono (by omega)
    have hge : t 0 ≤ t (spanIdx t nk (clampX t nk x)) := h.mono (Nat.zero_le _)
    rw [h.lo] at hle
    exact absurd (lt_of_lt_of_le h3 hle) (not_lt.mpr hge)
  · by_contra hc
    have hge : t (nk - 1 - deg) ≤ t (spanIdx t nk (clampX t nk x)) := h.mono (by omega)
    have hle : t (spanIdx t nk (clampX t nk x) + 1) ≤ t (nk - 1) := h.mono (by omega)
    rw [h.hi] at hge
    exact absurd (lt_of_lt_of_le h3 hle) (not_lt.mpr hge)

end Clamped

theorem extra_of_mem {t : ℕ → F} {nk : ℕ} {x : F} (h0 : t 0 ≤ x) (h1 : x ≤ t (nk - 1))
    (deg j : ℕ) : extra t nk deg x j = 0 := by
  simp [extra, not_lt.mpr h0, not_lt.mpr h1]

theorem clampX_of_mem {t : ℕ → F} {nk : ℕ} {x : F} (h0 : t 0 ≤ x) (h1 : x ≤ t (nk - 1)) :
    clampX t nk x = x := by
  simp [clampX, h0, h1]

theorem sum_mul_ind (c : ℕ → F) {K a : ℕ} (ha : a < K) :
    ∑ j ∈ range K, c j * ind j a = c a := by
  simp [ind, ha]

/-- The added terms of a row sum to zero, and with coefficients `c` they sum
to the distance moved times a difference of two neighbouring coefficients. -/
theorem sum_mul_extra (t : ℕ → F) {nk deg : ℕ} (hsz : 2 * deg + 2 ≤ nk) (hd : 1 ≤ deg)
    (c : ℕ → F) (x : F) :
    ∑ j ∈ range (nk - deg - 1), c j * extra t nk deg x j
      = if x < t 0 then (deg : F) * (x - t 0) / (t (deg + 1) - t 1) * (c 1 - c 0)
        else if t (nk - 1) < x then
          (deg : F) * (x - t (nk - 1)) / (t (nk - 2) - t (nk - 2 - deg))
            * (c (nk - deg - 2) - c (nk - deg - 3))
        else 0 := by
  unfold extra
  split_ifs with h1 h2
  · have e : ∀ j ∈ range (nk - deg - 1),
        c j * ((deg : F) * (x - t 0) / (t (deg + 1) - t 1) * (ind j 1 - ind j 0))
        = (deg : F) * (x - t 0) / (t (deg + 1) - t 1) * (c j * ind j 1 - c j * ind j 0) :=
      fun j _ => by ring
    rw [sum_congr rfl e, ← mul_sum, sum_sub_distrib, sum_mul_ind c (by omega),
      sum_mul_ind c (by omega)]
  · have e : ∀ j ∈ range (nk - deg - 1),
        c j * ((deg : F) * (x - t (nk - 1)) / (t (nk - 2) - t (nk - 2 - deg))
          * (ind j (nk - deg - 2) - ind j (nk - deg - 3)))
        = (deg : F) * (x - t (nk - 1)) / (t (nk - 2) - t (nk - 2 - deg))
          * (c j * ind j (nk - deg - 2) - c j * ind j (nk - deg - 3)) :=
      fun j _ => by ring
    rw [sum_congr rfl e, ← mul_sum, sum_sub_distrib, sum_mul_ind c (by omega),
      sum_mul_ind c (by omega)]
  · simp

/-- **Every row of the design matrix sums to one**, inside the knots and
outside. -/
theorem basis_sum {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) (x : F) :
    ∑ j ∈ range (nk - deg - 1), basis t nk deg x j = 1 := by
  obtain ⟨_, _, h3, h4, h5⟩ := h.span x
  unfold basis
  rw [sum_add_distrib, bsp_sum h.mono h3 h4 h5]
  have := sum_mul_extra t h.size h.deg_pos (fun _ => 1) x
  simp only [one_mul, sub_self, mul_zero, ite_self] at this
  rw [this, add_zero]

/-- Inside the knots the entries are non-negative. -/
theorem basis_nonneg {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) {x : F}
    (h0 : t 0 ≤ x) (h1 : x ≤ t (nk - 1)) (j : ℕ) : 0 ≤ basis t nk deg x j := by
  obtain ⟨hs1, hs2, _, _, _⟩ := h.span x
  unfold basis
  rw [extra_of_mem h0 h1, add_zero]
  exact bsp_nonneg h.mono hs1 hs2 deg j

/-- Inside the knots the entries are at most one. -/
theorem basis_le_one {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) {x : F}
    (h0 : t 0 ≤ x) (h1 : x ≤ t (nk - 1)) {j : ℕ} (hj : j < nk - deg - 1) :
    basis t nk deg x j ≤ 1 := by
  rw [← basis_sum h x]
  exact single_le_sum (fun k _ => basis_nonneg h h0 h1 k) (mem_range.mpr hj)

/-- **A straight line is reproduced everywhere**: with the Greville abscissae
as coefficients the component is `x`, also outside the knots, where the code
extrapolates. -/
theorem basis_greville {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) (x : F) :
    ∑ j ∈ range (nk - deg - 1), greville t deg j * basis t nk deg x j = x := by
  obtain ⟨_, _, h3, h4, h5⟩ := h.span x
  have hsz := h.size
  have hdp := h.deg_pos
  have hd0 : (deg : F) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  unfold basis
  simp only [mul_add]
  rw [sum_add_distrib, bsp_greville h.mono h3 h.deg_pos h4 h5,
    sum_mul_extra t h.size h.deg_pos (greville t deg) x]
  have hlo : t 1 ≤ t 0 := by rw [← h.lo]; exact h.mono hdp
  have hlo' : t 1 = t 0 := le_antisymm hlo (h.mono (Nat.zero_le _))
  split_ifs with hx1 hx2
  · -- below the knots
    have hc : clampX t nk x = t 0 := by
      unfold clampX
      rw [min_eq_right (hx1.le.trans h.lt_ends.le), max_eq_left hx1.le]
    have hdiff := greville_diff t deg 0
    simp only [zero_add] at hdiff
    have hne : t (deg + 1) - t 1 ≠ 0 := by
      rw [hlo', ← h.lo]; exact sub_ne_zero.mpr h.lo_lt.ne'
    rw [hc, hdiff]
    field_simp
    ring
  · -- above the knots
    have hc : clampX t nk x = t (nk - 1) := by
      unfold clampX
      rw [min_eq_left hx2.le, max_eq_right h.lt_ends.le]
    have hdiff := greville_diff t deg (nk - deg - 3)
    rw [show nk - deg - 3 + 1 = nk - deg - 2 by omega,
      show nk - deg - 3 + deg + 1 = nk - 2 by omega,
      show nk - deg - 2 = nk - 2 - deg by omega] at hdiff
    have hlt : t (nk - 2 - deg) < t (nk - 2) :=
      lt_of_lt_of_le h.hi_lt (h.mono (by omega))
    have hne : t (nk - 2) - t (nk - 2 - deg) ≠ 0 := sub_ne_zero.mpr hlt.ne'
    rw [hc, show nk - deg - 2 = nk - 2 - deg by omega, hdiff]
    field_simp
    ring
  · rw [add_zero]
    exact clampX_of_mem (not_lt.mp hx1) (not_lt.mp hx2)

/-! ### Outside the knots -/

/-- **Below the knots a row is the row at the lower end plus the distance
times a fixed slope vector**: every component continues as a straight line and
is continuous at the boundary. -/
theorem basis_below {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) {x : F} (hx : x ≤ t 0)
    (j : ℕ) :
    basis t nk deg x j = basis t nk deg (t 0) j
      + (x - t 0) * ((deg : F) / (t (deg + 1) - t 1) * (ind j 1 - ind j 0)) := by
  have hc : clampX t nk x = clampX t nk (t 0) := by
    unfold clampX
    rw [min_eq_right (hx.trans h.lt_ends.le), min_eq_right h.lt_ends.le, max_eq_left hx,
      max_self]
  unfold basis
  rw [hc, extra_of_mem le_rfl h.lt_ends.le, add_zero]
  congr 1
  unfold extra
  rcases hx.lt_or_eq with hlt | heq
  · simp only [hlt, ↓reduceIte]; ring
  · simp [heq, not_lt.mpr h.lt_ends.le]

/-- The same above the knots. -/
theorem basis_above {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) {x : F}
    (hx : t (nk - 1) ≤ x) (j : ℕ) :
    basis t nk deg x j = basis t nk deg (t (nk - 1)) j
      + (x - t (nk - 1)) * ((deg : F) / (t (nk - 2) - t (nk - 2 - deg))
          * (ind j (nk - deg - 2) - ind j (nk - deg - 3))) := by
  have hc : clampX t nk x = clampX t nk (t (nk - 1)) := by
    unfold clampX
    rw [min_eq_left hx, min_self]
  unfold basis
  rw [hc, extra_of_mem h.lt_ends.le le_rfl, add_zero]
  congr 1
  unfold extra
  have hn : ¬ x < t 0 := not_lt.mpr (h.lt_ends.le.trans hx)
  rcases hx.lt_or_eq with hlt | heq
  · simp only [hn, hlt, ↓reduceIte]; ring
  · simp [← heq, not_lt.mpr h.lt_ends.le]

/-! ### An affine change of the predictor -/

/-- **The design matrix does not change when the predictor goes through an
increasing affine map** (the knots, placed on its range, go through the same
map). -/
theorem basis_affine (t : ℕ → F) {a : F} (ha : 0 < a) (b : F) (nk deg : ℕ) (x : F) (j : ℕ) :
    basis (fun i => a * t i + b) nk deg (a * x + b) j = basis t nk deg x j := by
  have hle : ∀ p q : F, a * p + b ≤ a * q + b ↔ p ≤ q := fun p q =>
    ⟨fun h => le_of_mul_le_mul_left (by linarith) ha, fun h => by nlinarith⟩
  have hlt : ∀ p q : F, a * p + b < a * q + b ↔ p < q := fun p q =>
    ⟨fun h => lt_of_mul_lt_mul_left (by linarith) ha.le, fun h => by nlinarith⟩
  have hmax : ∀ p q : F, max (a * p + b) (a * q + b) = a * max p q + b := by
    intro p q
    rcases le_total p q with hpq | hpq
    · rw [max_eq_right hpq, max_eq_right ((hle p q).mpr hpq)]
    · rw [max_eq_left hpq, max_eq_left ((hle q p).mpr hpq)]
  have hmin : ∀ p q : F, min (a * p + b) (a * q + b) = a * min p q + b := by
    intro p q
    rcases le_total p q with hpq | hpq
    · rw [min_eq_left hpq, min_eq_left ((hle p q).mpr hpq)]
    · rw [min_eq_right hpq, min_eq_right ((hle q p).mpr hpq)]
  have hclamp : clampX (fun i => a * t i + b) nk (a * x + b) = a * clampX t nk x + b := by
    simp only [clampX, hmin, hmax]
  have hspan : ∀ y : F, spanIdx (fun i => a * t i + b) nk (a * y + b) = spanIdx t nk y := by
    intro y
    simp only [spanIdx, hle, hlt]
  have hratio : ∀ p q r s : F, (deg : F) * (a * p + b - (a * q + b)) / (a * r + b - (a * s + b))
      = (deg : F) * (p - q) / (r - s) := by
    intro p q r s
    rw [show a * p + b - (a * q + b) = a * (p - q) by ring,
      show a * r + b - (a * s + b) = a * (r - s) by ring, mul_left_comm,
      mul_div_mul_left _ _ ha.ne']
  have hextra : extra (fun i => a * t i + b) nk deg (a * x + b) j = extra t nk deg x j := by
    simp only [extra, hlt, hratio]
  unfold basis
  rw [hclamp, hspan, bsp_affine t ha b, hextra]

/-! ### The knot vector of `bgam.default()` -/

/-- Knot `i` (counted from 0) of the vector
`c(rep(lo, deg + 1), lo + (hi - lo) * (1:nknots) / (nknots + 1), rep(hi, deg + 1))`. -/
def knots (lo hi : F) (nknots deg i : ℕ) : F :=
  lo + (hi - lo) * ((min (i - deg) (nknots + 1) : ℕ) : F) / ((nknots : F) + 1)

theorem knots_lt {lo hi : F} (h : lo < hi) {n deg i i' : ℕ}
    (hi' : min (i - deg) (n + 1) < min (i' - deg) (n + 1)) :
    knots lo hi n deg i < knots lo hi n deg i' := by
  unfold knots
  have hn : (0 : F) < (n : F) + 1 := by positivity
  have hc : ((min (i - deg) (n + 1) : ℕ) : F) < ((min (i' - deg) (n + 1) : ℕ) : F) :=
    Nat.cast_lt.mpr hi'
  have h1 := mul_lt_mul_of_pos_left hc (sub_pos.mpr h)
  have h2 := div_lt_div_of_pos_right h1 hn
  linarith

theorem knots_eq (lo hi : F) {n deg i i' : ℕ}
    (hi' : min (i - deg) (n + 1) = min (i' - deg) (n + 1)) :
    knots lo hi n deg i = knots lo hi n deg i' := by
  unfold knots
  rw [hi']

theorem knots_mono {lo hi : F} (h : lo < hi) (n deg : ℕ) : Monotone (knots lo hi n deg) := by
  intro i i' hii
  rcases Nat.lt_or_ge (min (i - deg) (n + 1)) (min (i' - deg) (n + 1)) with hlt | hge
  · exact (knots_lt h hlt).le
  · refine (knots_eq lo hi ?_).le
    simp only [Nat.min_def] at hge ⊢
    split_ifs at hge ⊢ <;> omega

theorem knots_zero (lo hi : F) (n deg : ℕ) : knots lo hi n deg 0 = lo := by
  simp [knots]

theorem knots_last (lo hi : F) (n deg : ℕ) : knots lo hi n deg (n + 2 * deg + 2 - 1) = hi := by
  have e : min (n + 2 * deg + 2 - 1 - deg) (n + 1) = n + 1 := by
    simp only [Nat.min_def]; split_ifs <;> omega
  have hn : (n : F) + 1 ≠ 0 := by positivity
  unfold knots
  rw [e]
  push_cast
  field_simp
  ring

/-- The knot vector of `bgam.default()` is clamped, for a predictor that is
not constant and `degree ≥ 1`. -/
theorem knots_clamped {lo hi : F} (h : lo < hi) (n : ℕ) {deg : ℕ} (hd : 1 ≤ deg) :
    Clamped (knots lo hi n deg) (n + 2 * deg + 2) deg where
  mono := knots_mono h n deg
  deg_pos := hd
  size := by omega
  lo := knots_eq lo hi (by simp)
  lo_lt := knots_lt h (by simp only [Nat.min_def]; split_ifs <;> omega)
  hi_lt := knots_lt h (by simp only [Nat.min_def]; split_ifs <;> omega)
  hi := knots_eq lo hi (by simp only [Nat.min_def]; split_ifs <;> omega)

/-- Every B-spline of the basis, and of the lower-degree bases the penalty
uses, has a support that is not empty: the code's check "too many tied knots"
never fires for these knots. -/
theorem knots_span_pos {lo hi : F} (h : lo < hi) {n deg i l : ℕ} (hl : 1 ≤ l) (hld : l ≤ deg)
    (hi' : i + l < n + deg + 1) :
    knots lo hi n deg (i + l) < knots lo hi n deg (i + deg + 1) :=
  knots_lt h (by simp only [Nat.min_def]; split_ifs <;> omega)

/-- The knots of `a * x + b` are `a * t + b`. -/
theorem knots_affine (a b lo hi : F) (n deg i : ℕ) :
    knots (a * lo + b) (a * hi + b) n deg i = a * knots lo hi n deg i + b := by
  unfold knots
  ring

/-- **Affine invariance of a base-learner's design matrix**: `bgam()` gives
the same matrix for the predictor `a * x + b`, `a > 0`, whose range is
`[a * lo + b, a * hi + b]`. -/
theorem basis_knots_affine {a : F} (ha : 0 < a) (b lo hi : F) (n deg : ℕ) (x : F) (j : ℕ) :
    basis (knots (a * lo + b) (a * hi + b) n deg) (n + 2 * deg + 2) deg (a * x + b) j
      = basis (knots lo hi n deg) (n + 2 * deg + 2) deg x j := by
  rw [← basis_affine (knots lo hi n deg) ha b]
  congr 1
  funext i
  exact knots_affine a b lo hi n deg i

end RR.Bgam
