import HAL.Prelude

/-!
# The lasso problem that HAL solves, and when a solution is optimal

`hal()` hands its basis matrix to `enet()` with `alpha = 1`. For a numeric
outcome that minimises

  `obj = 1/(2N) * Σ i, (y i - a - Σ j, X i j * β j)² + lam * Σ j, |β j|`

over the intercept `a` and the coefficients `β`. This file proves

* `obj_diff`: an exact formula for the difference of two objective values;
* `kkt_optimal`: the usual (KKT) conditions are sufficient for a global optimum;
* `kkt_gap`: if the conditions hold only approximately, the objective is within
  an explicit distance of any competitor (this is what the tests evaluate);
* `soft_min`, `cd_fixed_point_optimal`: the soft-threshold update is the exact
  coordinate-wise minimiser, and a point that every update leaves unchanged is
  a global optimum;
* `merge_dup`: dropping one of two identical columns loses nothing.
-/

set_option linter.unusedSectionVars false

namespace HAL

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Fitted value for row `i`. -/
def fit (X : ι → κ → K) (a : K) (β : κ → K) (i : ι) : K := a + ∑ j, X i j * β j

/-- Residual for row `i`. -/
def resid (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) (i : ι) : K :=
  y i - fit X a β i

/-- The lasso penalty. -/
def l1 (β : κ → K) : K := ∑ j, |β j|

/-- The lasso objective; `N` is the number of rows. -/
def obj (N lam : K) (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) : K :=
  1 / (2 * N) * ∑ i, (resid X y a β i) ^ 2 + lam * l1 β

/-- Minus the derivative of the loss in coefficient `j`. -/
def grad (N : K) (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) (j : κ) : K :=
  1 / N * ∑ i, X i j * resid X y a β i

/-- Minus the derivative of the loss in the intercept: the mean residual. -/
def meanResid (N : K) (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) : K :=
  1 / N * ∑ i, resid X y a β i

theorem resid_sub (X : ι → κ → K) (y : ι → K) (a a' : K) (β β' : κ → K) (i : ι) :
    resid X y a' β' i
      = resid X y a β i - ((a' - a) + ∑ j, X i j * (β' j - β j)) := by
  unfold resid fit
  simp only [mul_sub, sum_sub_distrib]; ring

theorem cross (X : ι → κ → K) (y : ι → K) (a a' : K) (β β' : κ → K) :
    ∑ i, resid X y a β i * ((a' - a) + ∑ j, X i j * (β' j - β j))
      = (a' - a) * ∑ i, resid X y a β i
        + ∑ j, (β' j - β j) * ∑ i, X i j * resid X y a β i := by
  simp only [mul_add, sum_add_distrib, mul_sum]
  congr 1
  · exact sum_congr rfl fun i _ => by ring
  · rw [sum_comm]
    exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring

/-- Exact difference between the objective at `(a', β')` and at `(a, β)`. -/
theorem obj_diff {N : K} (hN : N ≠ 0) (lam : K) (X : ι → κ → K) (y : ι → K)
    (a a' : K) (β β' : κ → K) :
    obj N lam X y a' β' - obj N lam X y a β
      = 1 / (2 * N) * ∑ i, ((a' - a) + ∑ j, X i j * (β' j - β j)) ^ 2
        - (a' - a) * meanResid N X y a β
        - ∑ j, grad N X y a β j * (β' j - β j)
        + lam * (l1 β' - l1 β) := by
  have h1 : ∑ i, (resid X y a' β' i) ^ 2
      = ∑ i, (resid X y a β i) ^ 2
        - 2 * ∑ i, resid X y a β i * ((a' - a) + ∑ j, X i j * (β' j - β j))
        + ∑ i, ((a' - a) + ∑ j, X i j * (β' j - β j)) ^ 2 := by
    rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun i _ => by rw [resid_sub X y a a' β β' i]; ring
  have h2 : ∑ j, grad N X y a β j * (β' j - β j)
      = 1 / N * ∑ j, (β' j - β j) * ∑ i, X i j * resid X y a β i := by
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by unfold grad; ring
  unfold obj meanResid
  rw [h1, h2, cross]
  field_simp
  ring

/-- A lower bound on any competitor's objective in terms of the gradient at
`(a, β)`: the convexity inequality. -/
theorem gap_bound {N : K} (hN : 0 < N) (lam : K) (X : ι → κ → K) (y : ι → K)
    (a a' : K) (β β' : κ → K) :
    obj N lam X y a β
        - (a' - a) * meanResid N X y a β
        - ∑ j, grad N X y a β j * (β' j - β j)
        + lam * (l1 β' - l1 β)
      ≤ obj N lam X y a' β' := by
  have h := obj_diff hN.ne' lam X y a a' β β'
  have hsq : 0 ≤ 1 / (2 * N) * ∑ i, ((a' - a) + ∑ j, X i j * (β' j - β j)) ^ 2 :=
    mul_nonneg (by positivity) (sum_nonneg fun i _ => sq_nonneg _)
  linarith

/-- **KKT conditions are sufficient.** If the mean residual is zero, every
gradient entry is at most `lam` in absolute value, and `grad j * β j = lam * |β j|`
(so the gradient is `± lam` wherever `β j ≠ 0`), then `(a, β)` minimises the
lasso objective over all intercepts and coefficient vectors. -/
theorem kkt_optimal {N : K} (hN : 0 < N) (lam : K) (X : ι → κ → K) (y : ι → K)
    (a : K) (β : κ → K)
    (h0 : meanResid N X y a β = 0)
    (h1 : ∀ j, |grad N X y a β j| ≤ lam)
    (h2 : ∀ j, grad N X y a β j * β j = lam * |β j|)
    (a' : K) (β' : κ → K) :
    obj N lam X y a β ≤ obj N lam X y a' β' := by
  have hg := gap_bound hN lam X y a a' β β'
  have h3 : ∑ j, grad N X y a β j * (β' j - β j) ≤ lam * (l1 β' - l1 β) := by
    unfold l1
    rw [← sum_sub_distrib, mul_sum]
    refine sum_le_sum fun j _ => ?_
    have hb : grad N X y a β j * β' j ≤ lam * |β' j| :=
      calc grad N X y a β j * β' j ≤ |grad N X y a β j * β' j| := le_abs_self _
        _ = |grad N X y a β j| * |β' j| := abs_mul _ _
        _ ≤ lam * |β' j| := mul_le_mul_of_nonneg_right (h1 j) (abs_nonneg _)
    have := h2 j
    linarith [mul_sub (grad N X y a β j) (β' j) (β j), mul_sub lam |β' j| |β j|]
  rw [h0] at hg
  linarith

/-- **Approximate KKT conditions give an approximate optimum.** For any
competitor `(a', β')`, the objective at `(a, β)` exceeds the competitor's by at
most: the mean residual times the intercept change, the amount by which each
gradient entry exceeds `lam` times `|β' j|`, and the slack `lam * |β j| - grad j * β j`. -/
theorem kkt_gap {N : K} (hN : 0 < N) (lam : K) (X : ι → κ → K) (y : ι → K)
    (a a' : K) (β β' : κ → K) :
    obj N lam X y a β
      ≤ obj N lam X y a' β'
        + |a' - a| * |meanResid N X y a β|
        + ∑ j, max (|grad N X y a β j| - lam) 0 * |β' j|
        + ∑ j, (lam * |β j| - grad N X y a β j * β j) := by
  have hg := gap_bound hN lam X y a a' β β'
  have h0 : (a' - a) * meanResid N X y a β ≤ |a' - a| * |meanResid N X y a β| := by
    rw [← abs_mul]; exact le_abs_self _
  have h3 : ∑ j, grad N X y a β j * (β' j - β j) - lam * (l1 β' - l1 β)
      ≤ ∑ j, max (|grad N X y a β j| - lam) 0 * |β' j|
        + ∑ j, (lam * |β j| - grad N X y a β j * β j) := by
    unfold l1
    rw [← sum_add_distrib, mul_sub, mul_sum, mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    refine sum_le_sum fun j _ => ?_
    have hb : grad N X y a β j * β' j ≤ |grad N X y a β j| * |β' j| := by
      rw [← abs_mul]; exact le_abs_self _
    have hc : (|grad N X y a β j| - lam) * |β' j|
        ≤ max (|grad N X y a β j| - lam) 0 * |β' j| :=
      mul_le_mul_of_nonneg_right (le_max_left _ _) (abs_nonneg _)
    linarith [mul_sub (grad N X y a β j) (β' j) (β j), sub_mul |grad N X y a β j| lam |β' j|]
  linarith

/-! ### Coordinate descent -/

/-- The soft-threshold operator. -/
def soft (lam z : K) : K := if lam < z then z - lam else if z < -lam then z + lam else 0

/-- The soft-threshold update satisfies the one-coordinate KKT conditions. -/
theorem soft_kkt {c lam : K} (hc : 0 < c) (hl : 0 ≤ lam) (z : K) :
    |z - c * (soft lam z / c)| ≤ lam
      ∧ (z - c * (soft lam z / c)) * (soft lam z / c) = lam * |soft lam z / c| := by
  have hcs : c * (soft lam z / c) = soft lam z := by field_simp
  rw [hcs]
  unfold soft
  split_ifs with h1 h2
  · have hpos : 0 < (z - lam) / c := div_pos (by linarith) hc
    refine ⟨?_, ?_⟩
    · rw [abs_le]; constructor <;> linarith
    · rw [abs_of_pos hpos]; ring
  · have hneg : (z + lam) / c < 0 := div_neg_of_neg_of_pos (by linarith) hc
    refine ⟨?_, ?_⟩
    · rw [abs_le]; constructor <;> linarith
    · rw [abs_of_neg hneg]; ring
  · refine ⟨?_, by simp⟩
    rw [abs_le]; constructor <;> linarith

/-- **The soft-threshold update is the exact coordinate-wise minimiser** of
`b ↦ c/2 * b² - z * b + lam * |b|`, the lasso objective in one coefficient
(up to a constant) when the others are held fixed. -/
theorem soft_min {c lam : K} (hc : 0 < c) (hl : 0 ≤ lam) (z b : K) :
    c / 2 * (soft lam z / c) ^ 2 - z * (soft lam z / c) + lam * |soft lam z / c|
      ≤ c / 2 * b ^ 2 - z * b + lam * |b| := by
  obtain ⟨hk1, hk2⟩ := soft_kkt hc hl z
  set s := soft lam z / c with hs
  have hb : (z - c * s) * b ≤ lam * |b| :=
    calc (z - c * s) * b ≤ |(z - c * s) * b| := le_abs_self _
      _ = |z - c * s| * |b| := abs_mul _ _
      _ ≤ lam * |b| := mul_le_mul_of_nonneg_right hk1 (abs_nonneg _)
  nlinarith [mul_nonneg hc.le (sq_nonneg (b - s))]

/-- **A fixed point of coordinate descent is a global optimum.** Write
`c j > 0` for the curvature of coordinate `j` (in the lasso, `1/N * Σ i, X i j ^ 2`).
If the mean residual is zero and every coefficient equals its own soft-threshold
update, then `(a, β)` minimises the lasso objective. -/
theorem cd_fixed_point_optimal {N : K} (hN : 0 < N) {lam : K} (hl : 0 ≤ lam)
    (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) (c : κ → K) (hc : ∀ j, 0 < c j)
    (h0 : meanResid N X y a β = 0)
    (hfix : ∀ j, β j = soft lam (grad N X y a β j + c j * β j) / c j)
    (a' : K) (β' : κ → K) :
    obj N lam X y a β ≤ obj N lam X y a' β' := by
  refine kkt_optimal hN lam X y a β h0 (fun j => ?_) (fun j => ?_) a' β'
  · have h := (soft_kkt (hc j) hl (grad N X y a β j + c j * β j)).1
    rw [← hfix j] at h
    simpa using h
  · have h := (soft_kkt (hc j) hl (grad N X y a β j + c j * β j)).2
    rw [← hfix j] at h
    simpa using h

/-! ### Identical columns -/

/-- **Dropping a duplicate column loses nothing.** If columns `j` and `k` of
the design are identical, moving the coefficient of `k` onto `j` leaves every
fitted value unchanged and does not increase the penalty. So the lasso over
the design without column `k` attains the same minimum. -/
theorem merge_dup [DecidableEq κ] (N : K) {lam : K} (hl : 0 ≤ lam)
    (X : ι → κ → K) (y : ι → K) (a : K) (β : κ → K) {j k : κ} (hjk : j ≠ k)
    (hX : ∀ i, X i j = X i k) :
    obj N lam X y a (Function.update (Function.update β j (β j + β k)) k 0)
      ≤ obj N lam X y a β := by
  set β' := Function.update (Function.update β j (β j + β k)) k 0 with hβ'
  have hj : β' j = β j + β k := by
    rw [hβ', Function.update_of_ne hjk, Function.update_self]
  have hk : β' k = 0 := by rw [hβ', Function.update_self]
  have ho : ∀ l, l ≠ j → l ≠ k → β' l = β l := fun l h1 h2 => by
    rw [hβ', Function.update_of_ne h2, Function.update_of_ne h1]
  have hfit : ∀ i, fit X a β' i = fit X a β i := fun i => by
    unfold fit
    have : ∑ l, (X i l * β' l - X i l * β l) = 0 := by
      rw [sum_eq_add j k hjk (fun l _ hl => by rw [ho l hl.1 hl.2]; ring)
        (fun h => absurd (mem_univ _) h) (fun h => absurd (mem_univ _) h)]
      rw [hj, hk, hX i]; ring
    rw [sum_sub_distrib] at this
    linarith
  have hl1 : l1 β' ≤ l1 β := by
    unfold l1
    have : ∑ l, (|β' l| - |β l|) = (|β' j| - |β j|) + (|β' k| - |β k|) :=
      sum_eq_add j k hjk (fun l _ hl => by rw [ho l hl.1 hl.2]; ring)
        (fun h => absurd (mem_univ _) h) (fun h => absurd (mem_univ _) h)
    rw [sum_sub_distrib, hj, hk, abs_zero] at this
    have := abs_add_le (β j) (β k)
    linarith
  unfold obj resid
  simp only [hfit]
  linarith [mul_le_mul_of_nonneg_left hl1 hl]

end HAL
