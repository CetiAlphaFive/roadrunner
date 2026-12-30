import RR.Enet.Coord

/-!
# Ridge regression, the null model and `lambda_max`

`enet(alpha, lambda, penalty.factor = v)` uses, on the standardised
predictors, the lasso weights `enetP1 alpha lambda v` and the ridge weights
`enetP2 alpha lambda sy v`, where `sy` is the weighted standard deviation of
`y` for the squared-error loss (`solve_gauss()` in `src/enet_path.h`; this is
glmnet's convention, see `Scale.lean`) and `1` for the other families.

This file proves

* `ridge_isMin_iff`, `ridge_isMin_iff_eq`: with `alpha = 0` the minimiser is the
  solution of `(X'WX + diag(p2)) β = X'Wy`;
* `ridge_obj_eq_aug`, `ridge_isMin_iff_isOLS`: ridge regression is least
  squares on the data with one extra row per coefficient;
* `null_isMin_iff`, `lamMax_spec`: the model with every penalised coefficient
  zero is optimal exactly when `lambda` is at least
  `max_j |g j| / v j / alpha`, the first value of the generated `lambda`
  sequence.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Enet

open Finset Matrix
open RR.Ols (fit resid wrss score gram xty)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The lasso weight of coefficient `j`: `alpha * lambda * v j`. -/
def enetP1 (α lam : K) (v : κ → K) (j : κ) : K := α * lam * v j

/-- The ridge weight of coefficient `j`: `(1 - alpha) * lambda / sy * v j`. -/
def enetP2 (α lam sy : K) (v : κ → K) (j : κ) : K := (1 - α) * lam / sy * v j

theorem enetP1_nonneg {α lam : K} (hα : 0 ≤ α) (hl : 0 ≤ lam) {v : κ → K}
    (hv : ∀ j, 0 ≤ v j) (j : κ) : 0 ≤ enetP1 α lam v j :=
  mul_nonneg (mul_nonneg hα hl) (hv j)

theorem enetP2_nonneg {α lam sy : K} (hα : α ≤ 1) (hl : 0 ≤ lam) (hsy : 0 < sy) {v : κ → K}
    (hv : ∀ j, 0 ≤ v j) (j : κ) : 0 ≤ enetP2 α lam sy v j :=
  mul_nonneg (div_nonneg (mul_nonneg (by linarith) hl) hsy.le) (hv j)

/-! ### Ridge regression -/

/-- **Ridge regression: the stationarity equations.** Without a lasso part
and without limits, `β` is the global optimum exactly when
`X'W(y - Xβ) = p2 * β` in every coordinate. -/
theorem ridge_isMin_iff {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {p2 : κ → K} (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → K} :
    IsMin (fun _ => Set.univ) w X y (fun _ => 0) p2 β
      ↔ ∀ j, score w X y β j = p2 j * β j := by
  rw [isMin_iff_kkt0 hw (fun _ => le_rfl) hp2]
  unfold KKT0 dgrad
  constructor
  · intro h j
    have := (h j).1
    have h0 := abs_nonpos_iff.mp this
    linarith
  · intro h j
    rw [h j]; simp

/-- The same in matrix form: `(X'WX + diag(p2)) β = X'Wy`. -/
theorem ridge_isMin_iff_normal [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → K} {y : ι → K} {p2 : κ → K} (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → K} :
    IsMin (fun _ => Set.univ) w X y (fun _ => 0) p2 β
      ↔ (gram w X + diagonal p2) *ᵥ β = xty w X y := by
  rw [ridge_isMin_iff hw hp2, Ols.score_eq]
  constructor
  · intro h
    funext j
    have := h j
    simp only [Pi.sub_apply] at this
    rw [add_mulVec, Pi.add_apply, mulVec_diagonal]
    linarith
  · intro h j
    have := congrFun h j
    rw [add_mulVec, Pi.add_apply, mulVec_diagonal] at this
    simp only [Pi.sub_apply]
    linarith

/-- **The ridge closed form.** If `A` is the inverse of `X'WX + diag(p2)`, the
ridge solution is `A X'Wy`. -/
theorem ridge_isMin_iff_eq [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → K} {y : ι → K} {p2 : κ → K} (hp2 : ∀ j, 0 ≤ p2 j) {A : Matrix κ κ K}
    (hA : (gram w X + diagonal p2) * A = 1) {β : κ → K} :
    IsMin (fun _ => Set.univ) w X y (fun _ => 0) p2 β ↔ β = A *ᵥ xty w X y := by
  rw [ridge_isMin_iff_normal hw hp2]
  constructor
  · intro h
    rw [← h, mulVec_mulVec, mul_eq_one_comm.mp hA, one_mulVec]
  · intro h
    rw [h, mulVec_mulVec, hA, one_mulVec]

/-- **Ridge regression is least squares on augmented data**: add one row per
coefficient `j`, with weight `p2 j`, response `0` and predictor values `1` in
column `j` and `0` elsewhere. -/
theorem ridge_obj_eq_aug [DecidableEq κ] (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (p2 : κ → K) (β : κ → K) :
    obj w X y (fun _ => 0) p2 β
      = 1 / 2 * wrss (Sum.elim w p2) (Sum.elim X (fun j k => if j = k then 1 else 0))
          (Sum.elim y (fun _ => 0)) β := by
  unfold obj pen wrss
  rw [Fintype.sum_sum_type, mul_add, mul_sum (a := (1 : K) / 2) (s := univ)
    (f := fun j => Sum.elim w p2 (Sum.inr j) * resid (Sum.elim X
      (fun j k => if j = k then (1 : K) else 0)) (Sum.elim y (fun _ => 0)) β (Sum.inr j) ^ 2)]
  congr 1
  refine sum_congr rfl fun j _ => ?_
  have : resid (Sum.elim X (fun j k => if j = k then (1 : K) else 0))
      (Sum.elim y (fun _ => 0)) β (Sum.inr j) = -β j := by
    unfold resid fit
    simp
  rw [this]
  simp only [Sum.elim_inr]
  ring

theorem ridge_isMin_iff_isOLS [DecidableEq κ] (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (p2 : κ → K) (β : κ → K) :
    IsMin (fun _ => Set.univ) w X y (fun _ => 0) p2 β
      ↔ Ols.IsOLS (Sum.elim w p2) (Sum.elim X (fun j k => if j = k then 1 else 0))
          (Sum.elim y (fun _ => 0)) β := by
  unfold IsMin Ols.IsOLS Feasible
  simp only [ridge_obj_eq_aug, Set.mem_univ, implies_true, true_and, forall_const]
  constructor
  · intro h b; have := h b; linarith
  · intro h b; have := h b; linarith

/-! ### The null model and `lambda_max` -/

/-- **When the null model is optimal.** Let `β` have every penalised
coefficient zero and be stationary in the unpenalised ones (the intercept and
columns with penalty factor zero: `solve_unpenalised()`). Then `β` is the
global optimum at `lambda` exactly when every gradient entry is at most
`alpha * lambda * v j` in absolute value. -/
theorem null_isMin_iff {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {α lam sy : K} (hα : 0 ≤ α) (hα1 : α ≤ 1) (hl : 0 ≤ lam) (hsy : 0 < sy) {v : κ → K}
    (hv : ∀ j, 0 ≤ v j) {β : κ → K} (h0 : ∀ j, 0 < v j → β j = 0)
    (hu : ∀ j, v j = 0 → score w X y β j = 0) :
    IsMin (fun _ => Set.univ) w X y (enetP1 α lam v) (enetP2 α lam sy v) β
      ↔ ∀ j, |score w X y β j| ≤ α * lam * v j := by
  rw [isMin_iff_kkt0 hw (enetP1_nonneg hα hl hv) (enetP2_nonneg hα1 hl hsy hv)]
  have hd : ∀ j, dgrad w X y (enetP2 α lam sy v) β j = score w X y β j := by
    intro j
    unfold dgrad enetP2
    rcases (hv j).eq_or_lt with h | h
    · rw [← h]; ring
    · rw [h0 j h]; ring
  unfold KKT0
  simp only [hd]
  constructor
  · intro h j; exact (h j).1
  · intro h j
    refine ⟨h j, ?_⟩
    unfold enetP1
    rcases (hv j).eq_or_lt with hz | hz
    · rw [hu j hz.symm, ← hz]; ring
    · rw [h0 j hz]; simp

/-- **`lambda_max`.** With `gmax = max_j |g j| / v j` over the penalised
columns (the gradient taken at the null model), the null model is optimal
exactly for `lambda ≥ gmax / alpha`. The code starts a generated sequence at
`gmax / max(alpha, 0.001)`. -/
theorem lamMax_spec {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {α lam sy : K} (hα : 0 < α) (hα1 : α ≤ 1) (hl : 0 ≤ lam) (hsy : 0 < sy) {v : κ → K}
    (hv : ∀ j, 0 ≤ v j) {β : κ → K} (h0 : ∀ j, 0 < v j → β j = 0)
    (hu : ∀ j, v j = 0 → score w X y β j = 0) {gmax : K}
    (hg : ∀ j, 0 < v j → |score w X y β j| ≤ gmax * v j)
    (hatt : ∃ j, 0 < v j ∧ |score w X y β j| = gmax * v j) :
    IsMin (fun _ => Set.univ) w X y (enetP1 α lam v) (enetP2 α lam sy v) β
      ↔ gmax / α ≤ lam := by
  rw [null_isMin_iff hw hα.le hα1 hl hsy hv h0 hu, div_le_iff₀ hα]
  constructor
  · intro h
    obtain ⟨j, hj, he⟩ := hatt
    have := h j
    rw [he] at this
    have h2 : gmax * v j ≤ (lam * α) * v j := by linarith
    exact le_of_mul_le_mul_right h2 hj
  · intro h j
    rcases (hv j).eq_or_lt with hz | hz
    · rw [hu j hz.symm, ← hz]; simp
    · calc |score w X y β j| ≤ gmax * v j := hg j hz
        _ ≤ (lam * α) * v j := mul_le_mul_of_nonneg_right h hz.le
        _ = α * lam * v j := by ring

end RR.Enet
