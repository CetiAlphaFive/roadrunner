import HAL.Prelude

/-!
# The basis of the highly adaptive lasso (HAL)

A HAL basis function is given by a set `s` of coordinates and a knot `u`.
At a point `x` it is the product over `j ∈ s` of a one-dimensional factor:

* smoothness 0: the indicator `1[u j ≤ x j]`;
* smoothness 1: the ramp `max (x j - u j) 0`.

Everything is stated over an arbitrary linearly ordered field `K`, so the
results hold for the real numbers and the definitions can be run on the
rationals (see `HAL/Golden.lean`).
-/

set_option linter.unusedSectionVars false

namespace HAL

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- Zero-order factor: the indicator that `x` is at or above the knot `u`. -/
def ind (u x : K) : K := if u ≤ x then 1 else 0

/-- First-order factor: the ramp `(x - u)₊`. -/
def ramp (u x : K) : K := max (x - u) 0

/-- The one-dimensional factor of a given smoothness order (0, otherwise 1). -/
def factor (order : ℕ) (u x : K) : K := if order = 0 then ind u x else ramp u x

/-- The HAL basis function for coordinate set `s` and knot `u`. -/
def basis {d : ℕ} (order : ℕ) (s : Finset (Fin d)) (u x : Fin d → K) : K :=
  ∏ j ∈ s, factor order (u j) (x j)

/-! ### One-dimensional factors -/

theorem ind_nonneg (u x : K) : 0 ≤ ind u x := by
  unfold ind; split_ifs <;> norm_num

theorem ind_le_one (u x : K) : ind u x ≤ 1 := by
  unfold ind; split_ifs <;> norm_num

theorem ind_eq_zero_or_one (u x : K) : ind u x = 0 ∨ ind u x = 1 := by
  unfold ind; split_ifs <;> simp

theorem ramp_nonneg (u x : K) : 0 ≤ ramp u x := le_max_right _ _

theorem ramp_of_le {u x : K} (h : u ≤ x) : ramp u x = x - u :=
  max_eq_left (sub_nonneg.mpr h)

theorem ramp_of_ge {u x : K} (h : x ≤ u) : ramp u x = 0 :=
  max_eq_right (sub_nonpos.mpr h)

theorem factor_nonneg (order : ℕ) (u x : K) : 0 ≤ factor order u x := by
  unfold factor; split_ifs
  · exact ind_nonneg u x
  · exact ramp_nonneg u x

/-- Each factor is non-decreasing in `x`. -/
theorem ind_mono (u : K) {x x' : K} (h : x ≤ x') : ind u x ≤ ind u x' := by
  unfold ind
  by_cases h1 : u ≤ x
  · simp [h1, h1.trans h]
  · simp only [h1, ite_false]; split_ifs <;> norm_num

theorem ramp_mono (u : K) {x x' : K} (h : x ≤ x') : ramp u x ≤ ramp u x' :=
  max_le_max (sub_le_sub_right h u) le_rfl

theorem factor_mono (order : ℕ) (u : K) {x x' : K} (h : x ≤ x') :
    factor order u x ≤ factor order u x' := by
  unfold factor; split_ifs
  · exact ind_mono u h
  · exact ramp_mono u h

/-! ### Basis functions -/

/-- With no coordinates the basis function is the constant 1 (the intercept). -/
@[simp] theorem basis_empty {d : ℕ} (order : ℕ) (u x : Fin d → K) :
    basis order ∅ u x = 1 := by simp [basis]

theorem basis_nonneg {d : ℕ} (order : ℕ) (s : Finset (Fin d)) (u x : Fin d → K) :
    0 ≤ basis order s u x :=
  prod_nonneg fun j _ => factor_nonneg order (u j) (x j)

/-- A zero-order basis function is the indicator of the upper orthant at its knot. -/
theorem basis_zero_eq_ite {d : ℕ} (s : Finset (Fin d)) (u x : Fin d → K) :
    basis 0 s u x = if ∀ j ∈ s, u j ≤ x j then 1 else 0 := by
  unfold basis factor ind
  simp only [ite_true]
  split_ifs with h
  · exact prod_eq_one fun j hj => by simp [h j hj]
  · push Not at h
    obtain ⟨j, hj, hlt⟩ := h
    exact prod_eq_zero hj (by simp [hlt])

/-- A first-order basis function is the product of the distances to the knot
inside the upper orthant, and zero outside it. -/
theorem basis_one_eq_ite {d : ℕ} (s : Finset (Fin d)) (u x : Fin d → K) :
    basis 1 s u x = if ∀ j ∈ s, u j ≤ x j then ∏ j ∈ s, (x j - u j) else 0 := by
  unfold basis factor
  simp only [one_ne_zero, ite_false]
  split_ifs with h
  · exact prod_congr rfl fun j hj => ramp_of_le (h j hj)
  · push Not at h
    obtain ⟨j, hj, hlt⟩ := h
    exact prod_eq_zero hj (ramp_of_ge hlt.le)

/-- Basis functions are non-decreasing in every coordinate. -/
theorem basis_mono {d : ℕ} (order : ℕ) (s : Finset (Fin d)) (u : Fin d → K)
    {x x' : Fin d → K} (h : ∀ j ∈ s, x j ≤ x' j) :
    basis order s u x ≤ basis order s u x' :=
  Finset.prod_le_prod₀ (fun j _ => factor_nonneg order (u j) (x j))
    (fun j hj => factor_mono order (u j) (h j hj))

/-- A zero-order basis function whose knot is at or below every training point
is constant 1 on the training data: it duplicates the intercept. This is why
the implementation drops it. -/
theorem basis_zero_const {d : ℕ} {ι : Type*} (s : Finset (Fin d)) (u : Fin d → K)
    (X : ι → Fin d → K) (h : ∀ i, ∀ j ∈ s, u j ≤ X i j) (i : ι) :
    basis 0 s u (X i) = 1 := by
  rw [basis_zero_eq_ite]; simp only [ite_eq_left_iff]; intro hn; exact absurd (h i) hn

/-- The basis only looks at the coordinates in `s`. -/
theorem basis_congr {d : ℕ} (order : ℕ) (s : Finset (Fin d)) {u u' x x' : Fin d → K}
    (hu : ∀ j ∈ s, u j = u' j) (hx : ∀ j ∈ s, x j = x' j) :
    basis order s u x = basis order s u' x' :=
  prod_congr rfl fun j hj => by rw [hu j hj, hx j hj]

/-! ### Changing the units of the predictors

`hal()` first shifts and rescales every predictor, `x j ↦ c j * (x j - m j)` with
`c j > 0`. Zero-order basis functions do not change at all. A first-order basis
function is multiplied by the constant `∏ j ∈ s, c j`, which is the same as
changing the penalty on its coefficient. -/

theorem ind_affine {c : K} (hc : 0 < c) (m u x : K) :
    ind (c * (u - m)) (c * (x - m)) = ind u x := by
  unfold ind
  have : c * (u - m) ≤ c * (x - m) ↔ u ≤ x := by
    rw [mul_le_mul_iff_right₀ hc]; exact sub_le_sub_iff_right m
  simp only [this]

theorem ramp_affine {c : K} (hc : 0 < c) (m u x : K) :
    ramp (c * (u - m)) (c * (x - m)) = c * ramp u x := by
  unfold ramp
  have : c * (x - m) - c * (u - m) = c * (x - u) := by ring
  rw [this, mul_max_of_nonneg _ _ hc.le, mul_zero]

theorem basis_zero_affine {d : ℕ} (s : Finset (Fin d)) (c m u x : Fin d → K)
    (hc : ∀ j ∈ s, 0 < c j) :
    basis 0 s (fun j => c j * (u j - m j)) (fun j => c j * (x j - m j)) = basis 0 s u x := by
  unfold basis factor
  simp only [ite_true]
  exact prod_congr rfl fun j hj => ind_affine (hc j hj) _ _ _

theorem basis_one_affine {d : ℕ} (s : Finset (Fin d)) (c m u x : Fin d → K)
    (hc : ∀ j ∈ s, 0 < c j) :
    basis 1 s (fun j => c j * (u j - m j)) (fun j => c j * (x j - m j))
      = (∏ j ∈ s, c j) * basis 1 s u x := by
  unfold basis factor
  simp only [one_ne_zero, ite_false]
  rw [← prod_mul_distrib]
  exact prod_congr rfl fun j hj => ramp_affine (hc j hj) _ _ _

/-- Zero-order basis functions are unchanged by any strictly increasing change
of units, not only affine ones. -/
theorem basis_zero_strictMono {d : ℕ} (s : Finset (Fin d)) (g : Fin d → K → K)
    (hg : ∀ j ∈ s, StrictMono (g j)) (u x : Fin d → K) :
    basis 0 s (fun j => g j (u j)) (fun j => g j (x j)) = basis 0 s u x := by
  unfold basis factor ind
  simp only [ite_true]
  exact prod_congr rfl fun j hj => by simp only [(hg j hj).le_iff_le]

/-! ### One predictor: the basis can represent any values on the data

With one predictor and knots at the (distinct, sorted) data points, the
zero-order basis reproduces any values `y 0, …, y (n-1)` at those points. The
coefficient of the first knot is the level `y 0` (the intercept, since that
basis function is constant 1 on the data) and the others are the jumps
`y k - y (k-1)`. So the lasso penalty on the non-intercept coefficients is the
total variation of the fitted values. -/

/-- The jump coefficients. -/
def jump (y : ℕ → K) (k : ℕ) : K := if k = 0 then y 0 else y k - y (k - 1)

theorem sum_jump (y : ℕ → K) (i : ℕ) : ∑ k ∈ range (i + 1), jump y k = y i := by
  induction i with
  | zero => simp [jump]
  | succ m ih => rw [sum_range_succ, ih]; simp [jump]

theorem repr_one_dim (x y : ℕ → K) (hx : StrictMono x) {n i : ℕ} (hi : i < n) :
    ∑ k ∈ range n, jump y k * ind (x k) (x i) = y i := by
  have h1 : ∀ k, ind (x k) (x i) = if k ≤ i then 1 else 0 := fun k => by
    unfold ind; simp only [hx.le_iff_le]
  simp only [h1, mul_ite, mul_one, mul_zero]
  rw [← sum_filter]
  have h2 : (range n).filter (fun k => k ≤ i) = range (i + 1) := by
    ext k; simp only [mem_filter, mem_range]; omega
  rw [h2, sum_jump]

/-- The penalised part of the representing coefficients is the total variation
of `y` along the sorted data. -/
theorem repr_one_dim_l1 (y : ℕ → K) (n : ℕ) :
    ∑ k ∈ range n, |jump y (k + 1)| = ∑ k ∈ range n, |y (k + 1) - y k| := by
  simp [jump]

end HAL
