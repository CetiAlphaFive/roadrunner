import RR.Ols.Basic

/-!
# Least squares: what the fit does not depend on

* `wrss_rowEquiv`: the order of the rows;
* `wrss_fiber`, `isOLS_fiber`: repeating rows is the same as adding their
  weights (so a bootstrap resample is a weighted fit, as `ols_boot_cpp` treats
  it);
* `normal_colScale`, `isOLS_colScale`, `fit_colScale`: rescaling a column
  divides its coefficient by the same factor and leaves the fit unchanged;
* `normal_colPerm`, `isOLS_colPerm`: the order of the columns;
* `normal_weightScale`, `isOLS_weightScale`, `wrss_weightScale`: multiplying
  all weights by a constant;
* `normal_affine`, `isOLS_affine`: rescaling the response and adding a linear
  function of the predictors to it changes the coefficients in the same way;
* `isOLS_extend`: for a rank-deficient design, a fit on columns that span all
  the others, with zeros for the columns left out, is a minimiser for the full
  design (what `singular.ok = TRUE` returns, with `NA` in place of the zeros).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ols

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ ι' κ' : Type*} [Fintype ι] [Fintype κ] [Fintype ι'] [Fintype κ']

/-! ### Rows -/

/-- Reordering the rows does not change the objective. -/
theorem wrss_rowEquiv (e : ι' ≃ ι) (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    wrss (fun i => w (e i)) (fun i => X (e i)) (fun i => y (e i)) β = wrss w X y β :=
  Equiv.sum_comp e (fun i => w i * resid X y β i ^ 2)

/-- A data set whose rows are rows of another one (`f` says which), with
weights `w'`, has the same objective as the other data set with each row
weighted by the total weight of its copies. -/
theorem wrss_fiber [DecidableEq ι] (f : ι' → ι) (w' : ι' → K) (X : ι → κ → K) (y : ι → K)
    (β : κ → K) :
    wrss w' (fun i' => X (f i')) (fun i' => y (f i')) β
      = wrss (fun i => ∑ i' ∈ univ.filter (fun i' => f i' = i), w' i') X y β := by
  unfold wrss
  rw [← Finset.sum_fiberwise univ f]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_mul]
  refine sum_congr rfl fun i' hi' => ?_
  have hi : f i' = i := (mem_filter.mp hi').2
  have : resid (fun i' => X (f i')) (fun i' => y (f i')) β i' = resid X y β i := by
    rw [← hi]; rfl
  rw [this]

/-- Repeated rows and summed weights give the same minimisers. -/
theorem isOLS_fiber [DecidableEq ι] (f : ι' → ι) (w' : ι' → K) (X : ι → κ → K) (y : ι → K)
    (β : κ → K) :
    IsOLS w' (fun i' => X (f i')) (fun i' => y (f i')) β
      ↔ IsOLS (fun i => ∑ i' ∈ univ.filter (fun i' => f i' = i), w' i') X y β := by
  unfold IsOLS
  simp only [wrss_fiber]

/-- When every copy of row `i` carries the weight `w i`, the total weight of
the copies is `w i` times their number. -/
theorem fiber_weight [DecidableEq ι] (f : ι' → ι) (w : ι → K) (i : ι) :
    ∑ i' ∈ univ.filter (fun i' => f i' = i), w (f i')
      = ((univ.filter (fun i' => f i' = i)).card : K) * w i := by
  rw [sum_congr rfl (fun i' hi' => by rw [(mem_filter.mp hi').2] : ∀ i' ∈ univ.filter
    (fun i' => f i' = i), w (f i') = w i), sum_const, nsmul_eq_mul]

/-! ### Columns -/

theorem fit_colScale (X : ι → κ → K) (c β : κ → K) (i : ι) :
    fit (fun i j => X i j * c j) β i = fit X (fun j => c j * β j) i := by
  unfold fit; exact sum_congr rfl fun j _ => by ring

theorem score_colScale (w : ι → K) (X : ι → κ → K) (y : ι → K) (c β : κ → K) (j : κ) :
    score w (fun i j => X i j * c j) y β j = c j * score w X y (fun j => c j * β j) j := by
  unfold score resid
  simp only [fit_colScale]
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

/-- Multiplying column `j` by `c j ≠ 0`: `β` solves the normal equations of the
rescaled design exactly when `c * β` solves those of the original one. -/
theorem normal_colScale {c : κ → K} (hc : ∀ j, c j ≠ 0) (w : ι → K) (X : ι → κ → K)
    (y : ι → K) (β : κ → K) :
    Normal w (fun i j => X i j * c j) y β ↔ Normal w X y (fun j => c j * β j) := by
  unfold Normal
  simp only [score_colScale]
  constructor
  · intro h j; exact (mul_eq_zero.mp (h j)).resolve_left (hc j)
  · intro h j; rw [h j, mul_zero]

theorem isOLS_colScale {c : κ → K} (hc : ∀ j, c j ≠ 0) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    IsOLS w (fun i j => X i j * c j) y β ↔ IsOLS w X y (fun j => c j * β j) := by
  rw [isOLS_iff_normal hw, isOLS_iff_normal hw, normal_colScale hc]

theorem fit_colPerm (σ : κ' ≃ κ) (X : ι → κ → K) (β : κ → K) (i : ι) :
    fit (fun i j => X i (σ j)) (fun j => β (σ j)) i = fit X β i :=
  Equiv.sum_comp σ (fun j => X i j * β j)

/-- Reordering the columns reorders the coefficients. -/
theorem normal_colPerm (σ : κ' ≃ κ) (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    Normal w (fun i j => X i (σ j)) y (fun j => β (σ j)) ↔ Normal w X y β := by
  have h : ∀ j, score w (fun i j => X i (σ j)) y (fun j => β (σ j)) j
      = score w X y β (σ j) := by
    intro j; unfold score resid; simp only [fit_colPerm]
  unfold Normal
  simp only [h]
  exact ⟨fun h j => by simpa using h (σ.symm j), fun h j => h (σ j)⟩

theorem isOLS_colPerm (σ : κ' ≃ κ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → K)
    (y : ι → K) (β : κ → K) :
    IsOLS w (fun i j => X i (σ j)) y (fun j => β (σ j)) ↔ IsOLS w X y β := by
  rw [isOLS_iff_normal hw, isOLS_iff_normal hw, normal_colPerm]

/-! ### Weights -/

theorem wrss_weightScale (c : K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    wrss (fun i => c * w i) X y β = c * wrss w X y β := by
  unfold wrss; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

theorem score_weightScale (c : K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K)
    (j : κ) : score (fun i => c * w i) X y β j = c * score w X y β j := by
  unfold score; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

/-- Multiplying every weight by the same non-zero constant does not change the
solution of the normal equations. -/
theorem normal_weightScale {c : K} (hc : c ≠ 0) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (β : κ → K) : Normal (fun i => c * w i) X y β ↔ Normal w X y β := by
  unfold Normal
  simp only [score_weightScale]
  constructor
  · intro h j; exact (mul_eq_zero.mp (h j)).resolve_left hc
  · intro h j; rw [h j, mul_zero]

theorem isOLS_weightScale {c : K} (hc : 0 < c) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    IsOLS (fun i => c * w i) X y β ↔ IsOLS w X y β := by
  rw [isOLS_iff_normal hw, isOLS_iff_normal (fun i => mul_nonneg hc.le (hw i)),
    normal_weightScale hc.ne']

/-! ### The response -/

/-- If the response is multiplied by `a` and a linear function `Xγ` of the
predictors is added to it, the coefficients become `aβ + γ`. -/
theorem normal_affine {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : Normal w X y β) (a : K) (γ : κ → K) :
    Normal w X (fun i => a * y i + fit X γ i) (a • β + γ) := by
  intro j
  have hr : ∀ i, resid X (fun i => a * y i + fit X γ i) (a • β + γ) i
      = a * resid X y β i := by
    intro i; unfold resid; rw [fit_add, fit_smul]; ring
  have : score w X (fun i => a * y i + fit X γ i) (a • β + γ) j = a * score w X y β j := by
    unfold score; simp only [hr]; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  rw [this, h j, mul_zero]

theorem isOLS_affine {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {β : κ → K} (h : IsOLS w X y β) (a : K) (γ : κ → K) :
    IsOLS w X (fun i => a * y i + fit X γ i) (a • β + γ) :=
  isOLS_of_normal hw (normal_affine (normal_of_isOLS h) a γ)

/-! ### Rank-deficient designs -/

/-- Coefficients on a subset `e` of the columns, with zero for the others,
give the fitted values of the subset. -/
theorem fit_extend (e : κ' → κ) (he : Function.Injective e) (X : ι → κ → K) (β' : κ' → K)
    (i : ι) : fit X (Function.extend e β' 0) i = fit (fun i k => X i (e k)) β' i := by
  unfold fit
  symm
  apply Fintype.sum_of_injective e he
  · intro j hj
    rw [Function.extend_apply' _ _ _ hj]; simp
  · intro k; rw [he.extend_apply]

/-- If every column is a combination of the kept columns (`C` holds the
combinations), any fitted values of the full design are fitted values of the
kept columns. -/
theorem fit_of_span (e : κ' → κ) (X : ι → κ → K) (C : κ' → κ → K)
    (hC : ∀ i j, X i j = ∑ k, X i (e k) * C k j) (b : κ → K) (i : ι) :
    fit X b i = fit (fun i k => X i (e k)) (fun k => ∑ j, C k j * b j) i := by
  unfold fit
  calc ∑ j, X i j * b j = ∑ j, (∑ k, X i (e k) * C k j) * b j :=
        sum_congr rfl fun j _ => congrArg (· * b j) (hC i j)
    _ = ∑ k, X i (e k) * ∑ j, C k j * b j := by
        simp only [sum_mul, mul_sum]
        rw [sum_comm]
        exact sum_congr rfl fun k _ => sum_congr rfl fun j _ => by ring

/-- Dropping aliased columns: a minimiser for the kept columns, extended by
zeros, is a minimiser for the full design. -/
theorem isOLS_extend (e : κ' → κ) (he : Function.Injective e) {w : ι → K} {X : ι → κ → K}
    (C : κ' → κ → K) (hC : ∀ i j, X i j = ∑ k, X i (e k) * C k j) {y : ι → K} {β' : κ' → K}
    (h : IsOLS w (fun i k => X i (e k)) y β') : IsOLS w X y (Function.extend e β' 0) := by
  intro b
  have h1 : wrss w X y (Function.extend e β' 0) = wrss w (fun i k => X i (e k)) y β' := by
    unfold wrss resid
    exact sum_congr rfl fun i _ => by rw [fit_extend e he]
  have h2 : wrss w X y b = wrss w (fun i k => X i (e k)) y (fun k => ∑ j, C k j * b j) := by
    unfold wrss resid
    exact sum_congr rfl fun i _ => by rw [fit_of_span e X C hC]
  rw [h1, h2]
  exact h _

end RR.Ols
