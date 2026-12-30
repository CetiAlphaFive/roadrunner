import RR.Enet.Path
import RR.Ols.Invariance

/-!
# Standardisation and other changes of scale

`enet()` centres every predictor by its weighted mean `c j` (when there is an
intercept), divides it by its weighted standard deviation `s j` (when
`standardize = TRUE`), solves for coefficients `γ` of the standardised
columns, and reports `γ j / s j` and the intercept
`γ₀ - Σ j, c j * γ j / s j` (`build_design()` and `store()` in
`src/enet_path.h`).

A design with an intercept is written `addIcpt X`: its columns are indexed by
`Option κ`, `none` being the column of ones.

This file proves

* `obj_unstd`, `isMin_unstd`: the standardised problem is the problem on the
  original predictors with the lasso weight of coefficient `j` multiplied by
  `s j` and its ridge weight by `s j ^ 2`, and the reported coefficients are
  its solution; the fitted values are the same (`fit_unstd`);
* `obj_colScale`, `isMin_colScale`: the same without an intercept;
* `obj_yScale`, `isMin_yScale`: multiplying `y` and the lasso weights by `a`
  multiplies the solution by `a` while the ridge weights stay. Hence glmnet's
  convention, which the code follows: `(1 - alpha) * lambda / sy` as ridge
  weight, so that `enet(a * y, lambda = a * lambda)` is `a` times
  `enet(y, lambda)` (`enet_yScale`);
* `obj_weightScale`, `obj_rowEquiv`, `obj_fiber`, `obj_colPerm`: the weights
  only matter up to a factor (with the penalty), the order of rows and columns
  does not matter, and repeated rows are the same as summed weights.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Enet

open Finset
open RR.Ols (fit resid wrss score gram xty)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ ι' κ' : Type*} [Fintype ι] [Fintype κ] [Fintype ι'] [Fintype κ']

/-! ### The centres and scales -/

/-- The weighted mean, for weights that sum to one (the centre of a column). -/
def wmean (w x : ι → K) : K := ∑ i, w i * x i

/-- The weighted variance with divisor the sum of the weights (one). The scale
of a column is its square root (`moments()`), also when there is no intercept
and the column is not centred. -/
def wvar (w x : ι → K) : K := ∑ i, w i * (x i - wmean w x) ^ 2

/-! ### Column scaling without an intercept -/

theorem obj_colScale {s : κ → K} (hs : ∀ j, s j ≠ 0) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (p1 p2 : κ → K) (γ : κ → K) :
    obj w (fun i j => X i j / s j) y p1 p2 γ
      = obj w X y (fun j => p1 j * |s j|) (fun j => p2 j * s j ^ 2) (fun j => γ j / s j) := by
  unfold obj pen
  congr 1
  · unfold wrss resid fit
    refine congrArg _ (sum_congr rfl fun i _ => ?_)
    have : ∑ j, X i j / s j * γ j = ∑ j, X i j * (γ j / s j) :=
      sum_congr rfl fun j _ => by ring
    rw [this]
  · refine sum_congr rfl fun j _ => ?_
    have h := hs j
    have ha : |s j| ≠ 0 := abs_ne_zero.mpr h
    rw [abs_div]
    field_simp

/-- **Scaling the columns** (no intercept; `intercept = FALSE`). `γ` solves
the problem on the columns divided by `s` exactly when `γ / s` solves the
problem on the original columns with lasso weights `p1 * |s|` and ridge
weights `p2 * s²`; limits are divided by `s` too. -/
theorem isMin_colScale {s : κ → K} (hs : ∀ j, s j ≠ 0) (S : κ → Set K) (w : ι → K)
    (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (γ : κ → K) :
    IsMin (fun j => {g | g / s j ∈ S j}) w (fun i j => X i j / s j) y p1 p2 γ
      ↔ IsMin S w X y (fun j => p1 j * |s j|) (fun j => p2 j * s j ^ 2)
          (fun j => γ j / s j) := by
  unfold IsMin Feasible
  constructor
  · rintro ⟨hf, hm⟩
    refine ⟨hf, fun β' hβ' => ?_⟩
    have := hm (fun j => s j * β' j) (fun j => by
      show s j * β' j / s j ∈ S j
      rw [mul_div_cancel_left₀ _ (hs j)]; exact hβ' j)
    rw [obj_colScale hs, obj_colScale hs] at this
    have e : (fun j => s j * β' j / s j) = β' := by
      funext j; rw [mul_div_cancel_left₀ _ (hs j)]
    rwa [e] at this
  · rintro ⟨hf, hm⟩
    refine ⟨hf, fun γ' hγ' => ?_⟩
    rw [obj_colScale hs, obj_colScale hs]
    exact hm _ hγ'

/-! ### Standardisation with an intercept -/

/-- The design with a column of ones in front (`none`). -/
def addIcpt (X : ι → κ → K) : ι → Option κ → K := fun i o => o.elim 1 (X i)

/-- The standardised design: an intercept and the columns `(x - c) / s`. -/
def stdDesign (c s : κ → K) (X : ι → κ → K) : ι → Option κ → K :=
  addIcpt (fun i j => (X i j - c j) / s j)

/-- From coefficients of the standardised columns to those of the original
ones (`store()`): divide by the scale, and move the centres into the
intercept. -/
def unstd (c s : κ → K) (γ : Option κ → K) : Option κ → K
  | none => γ none - ∑ j, c j * (γ (some j) / s j)
  | some j => γ (some j) / s j

/-- The other way round. -/
def toStd (c s : κ → K) (β : Option κ → K) : Option κ → K
  | none => β none + ∑ j, c j * β (some j)
  | some j => s j * β (some j)

/-- Penalty weights on the original scale. -/
def scaleP (s : κ → K) (p : Option κ → K) : Option κ → K
  | none => p none
  | some j => p (some j) * s j

/-- Limits on the standardised scale (`column_settings()`: `lo * scale`). -/
def stdBox (s : κ → K) (S : Option κ → Set K) : Option κ → Set K
  | none => S none
  | some j => {g | g / s j ∈ S (some j)}

theorem unstd_toStd {c s : κ → K} (hs : ∀ j, s j ≠ 0) (β : Option κ → K) :
    unstd c s (toStd c s β) = β := by
  funext o
  cases o with
  | none =>
    simp only [unstd, toStd]
    have : ∑ j, c j * (s j * β (some j) / s j) = ∑ j, c j * β (some j) :=
      sum_congr rfl fun j _ => by rw [mul_div_cancel_left₀ _ (hs j)]
    rw [this]; ring
  | some j => simp only [unstd, toStd]; rw [mul_div_cancel_left₀ _ (hs j)]

/-- **The fitted values do not depend on the scale** on which the
coefficients are expressed. -/
theorem fit_unstd (c s : κ → K) (X : ι → κ → K) (γ : Option κ → K) (i : ι) :
    fit (stdDesign c s X) γ i = fit (addIcpt X) (unstd c s γ) i := by
  unfold fit stdDesign addIcpt
  rw [Fintype.sum_option, Fintype.sum_option]
  simp only [Option.elim, unstd]
  have : ∑ j, (X i j - c j) / s j * γ (some j)
      = ∑ j, X i j * (γ (some j) / s j) - ∑ j, c j * (γ (some j) / s j) := by
    rw [← sum_sub_distrib]; exact sum_congr rfl fun j _ => by ring
  rw [this]; ring

/-- **The standardised objective on the original scale**: lasso weights times
`s`, ridge weights times `s²`. The intercept must be unpenalised. -/
theorem obj_unstd {c s : κ → K} (hs : ∀ j, 0 < s j) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    {p1 p2 : Option κ → K} (h1 : p1 none = 0) (h2 : p2 none = 0) (γ : Option κ → K) :
    obj w (stdDesign c s X) y p1 p2 γ
      = obj w (addIcpt X) y (scaleP s p1) (scaleP (fun j => s j ^ 2) p2) (unstd c s γ) := by
  unfold obj
  congr 1
  · unfold wrss resid
    simp only [fit_unstd]
  · unfold pen
    rw [Fintype.sum_option, Fintype.sum_option]
    simp only [scaleP, unstd, h1, h2]
    congr 1
    · ring
    · refine sum_congr rfl fun j _ => ?_
      have h := (hs j).ne'
      rw [abs_div, abs_of_pos (hs j)]
      field_simp

theorem feasible_unstd (c s : κ → K) (S : Option κ → Set K) (hS : S none = Set.univ)
    (γ : Option κ → K) : Feasible (stdBox s S) γ ↔ Feasible S (unstd c s γ) := by
  unfold Feasible
  constructor
  · intro h o
    cases o with
    | none => rw [hS]; exact Set.mem_univ _
    | some j => exact h (some j)
  · intro h o
    cases o with
    | none => simp only [stdBox]; rw [hS]; exact Set.mem_univ _
    | some j => exact h (some j)

/-- **Standardisation is a change of variables.** `γ` solves the standardised
problem exactly when the reported coefficients `unstd c s γ` solve the problem
on the original predictors with the rescaled penalty weights. Limits on the
original scale `S` correspond to `stdBox s S`; the intercept has none. -/
theorem isMin_unstd {c s : κ → K} (hs : ∀ j, 0 < s j) (S : Option κ → Set K)
    (hS : S none = Set.univ) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    {p1 p2 : Option κ → K} (h1 : p1 none = 0) (h2 : p2 none = 0) (γ : Option κ → K) :
    IsMin (stdBox s S) w (stdDesign c s X) y p1 p2 γ
      ↔ IsMin S w (addIcpt X) y (scaleP s p1) (scaleP (fun j => s j ^ 2) p2)
          (unstd c s γ) := by
  unfold IsMin
  rw [feasible_unstd c s S hS]
  refine and_congr_right fun _ => ?_
  constructor
  · intro hm β' hβ'
    have e := unstd_toStd (c := c) (fun j => (hs j).ne') β'
    have := hm (toStd c s β') ((feasible_unstd c s S hS _).mpr (by rw [e]; exact hβ'))
    rw [obj_unstd hs w X y h1 h2, obj_unstd hs w X y h1 h2, e] at this
    exact this
  · intro hm γ' hγ'
    rw [obj_unstd hs w X y h1 h2, obj_unstd hs w X y h1 h2]
    exact hm _ ((feasible_unstd c s S hS _).mp hγ')

/-! ### The scale of the response -/

theorem obj_yScale {a : K} (ha : 0 ≤ a) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (p1 p2 : κ → K) (β : κ → K) :
    obj w X (fun i => a * y i) (fun j => a * p1 j) p2 (fun j => a * β j)
      = a ^ 2 * obj w X y p1 p2 β := by
  unfold obj pen wrss
  rw [mul_add, mul_sum (a := a ^ 2) (s := univ)
    (f := fun j => p1 j * |β j| + p2 j / 2 * β j ^ 2)]
  congr 1
  · rw [mul_left_comm, mul_sum (a := a ^ 2)]
    refine congrArg _ (sum_congr rfl fun i _ => ?_)
    have : resid X (fun i => a * y i) (fun j => a * β j) i = a * resid X y β i := by
      unfold resid fit
      rw [mul_sub, mul_sum]
      congr 1
      exact sum_congr rfl fun j _ => by ring
    rw [this]; ring
  · refine sum_congr rfl fun j _ => ?_
    rw [abs_mul, abs_of_nonneg ha]; ring

/-- If `β` solves the problem for `y`, then `a * β` solves it for `a * y`
with the lasso weights multiplied by `a` and the same ridge weights. -/
theorem isMin_yScale {a : K} (ha : 0 < a) {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} {β : κ → K} (h : IsMin (fun _ => Set.univ) w X y p1 p2 β) :
    IsMin (fun _ => Set.univ) w X (fun i => a * y i) (fun j => a * p1 j)
      p2 (fun j => a * β j) := by
  refine ⟨fun _ => Set.mem_univ _, fun β' _ => ?_⟩
  have e : β' = fun j => a * (β' j / a) := by
    funext j; rw [mul_div_cancel₀ _ ha.ne']
  rw [e, obj_yScale ha.le, obj_yScale ha.le]
  exact mul_le_mul_of_nonneg_left (h.2 _ (fun _ => Set.mem_univ _)) (sq_nonneg a)

/-- The objective on the scale of `y / sy` with penalties `lam / sy`. -/
theorem obj_div_sy {sy : K} (hsy : 0 < sy) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (α lam : K) (v : κ → K) (β : κ → K) :
    obj w X y (enetP1 α lam v) (enetP2 α lam sy v) β
      = sy ^ 2 * obj w X (fun i => y i / sy) (enetP1 α (lam / sy) v)
          (fun j => (1 - α) * (lam / sy) * v j) (fun j => β j / sy) := by
  rw [← obj_yScale hsy.le]
  have h := hsy.ne'
  congr 1
  · funext i; field_simp
  · funext j; unfold enetP1; field_simp
  · funext j; unfold enetP2; field_simp
  · funext j; field_simp

/-- **glmnet's convention for the response.** The code's problem for `y` at
`lambda` (ridge weight `(1 - alpha) * lambda / sy`) is the textbook elastic
net `alpha * l * |b| + (1 - alpha) * l / 2 * b²` for the response `y / sy`
at `l = lambda / sy`, with the solution multiplied by `sy`. -/
theorem isMin_div_sy {sy : K} (hsy : 0 < sy) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (α lam : K) (v : κ → K) (β : κ → K) :
    IsMin (fun _ => Set.univ) w X y (enetP1 α lam v) (enetP2 α lam sy v) β
      ↔ IsMin (fun _ => Set.univ) w X (fun i => y i / sy) (enetP1 α (lam / sy) v)
          (fun j => (1 - α) * (lam / sy) * v j) (fun j => β j / sy) := by
  unfold IsMin Feasible
  simp only [Set.mem_univ, implies_true, true_and, forall_const]
  have hpos : 0 < sy ^ 2 := by positivity
  constructor
  · intro h b'
    have := h (fun j => sy * b' j)
    rw [obj_div_sy hsy, obj_div_sy hsy] at this
    have e : (fun j => sy * b' j / sy) = b' := by
      funext j; rw [mul_div_cancel_left₀ _ hsy.ne']
    rw [e] at this
    exact le_of_mul_le_mul_left this hpos
  · intro h β'
    rw [obj_div_sy hsy, obj_div_sy hsy]
    exact mul_le_mul_of_nonneg_left (h _) hpos.le

/-- **Equivariance in the scale of `y`.** If `β` is the solution for
`(y, lambda)` and `sy` the standard deviation of `y`, then `a * β` is the
solution for `(a * y, a * lambda)`, whose standard deviation is `a * sy`. -/
theorem enet_yScale {a sy : K} (ha : 0 < a) (hsy : 0 < sy) {w : ι → K} {X : ι → κ → K}
    {y : ι → K} {α lam : K} {v : κ → K} {β : κ → K}
    (h : IsMin (fun _ => Set.univ) w X y (enetP1 α lam v) (enetP2 α lam sy v) β) :
    IsMin (fun _ => Set.univ) w X (fun i => a * y i) (enetP1 α (a * lam) v)
      (enetP2 α (a * lam) (a * sy) v) (fun j => a * β j) := by
  rw [isMin_div_sy (mul_pos ha hsy)]
  rw [isMin_div_sy hsy] at h
  have h1 : (fun i => a * y i / (a * sy)) = fun i => y i / sy := by
    funext i; rw [mul_div_mul_left _ _ ha.ne']
  have h2 : (fun j => a * β j / (a * sy)) = fun j => β j / sy := by
    funext j; rw [mul_div_mul_left _ _ ha.ne']
  have h3 : a * lam / (a * sy) = lam / sy := mul_div_mul_left _ _ ha.ne'
  rw [h1, h2, h3]
  exact h

/-! ### Weights, rows, columns -/

/-- Multiplying the weights and both penalties by `a` multiplies the objective
by `a`: only the weights' proportions matter. The code divides the weights by
their sum. -/
theorem obj_weightScale (a : K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) :
    obj (fun i => a * w i) X y (fun j => a * p1 j) (fun j => a * p2 j) β
      = a * obj w X y p1 p2 β := by
  unfold obj pen
  rw [Ols.wrss_weightScale, mul_add, mul_sum (a := a) (s := univ)
    (f := fun j => p1 j * |β j| + p2 j / 2 * β j ^ 2)]
  congr 1
  · ring
  · exact sum_congr rfl fun j _ => by ring

/-- Reordering the rows does not change the objective. -/
theorem obj_rowEquiv (e : ι' ≃ ι) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) :
    obj (fun i => w (e i)) (fun i => X (e i)) (fun i => y (e i)) p1 p2 β
      = obj w X y p1 p2 β := by
  unfold obj; rw [Ols.wrss_rowEquiv]

/-- Repeated rows are the same as one row with the summed weight. -/
theorem obj_fiber [DecidableEq ι] (f : ι' → ι) (w' : ι' → K) (X : ι → κ → K) (y : ι → K)
    (p1 p2 : κ → K) (β : κ → K) :
    obj w' (fun i' => X (f i')) (fun i' => y (f i')) p1 p2 β
      = obj (fun i => ∑ i' ∈ univ.filter (fun i' => f i' = i), w' i') X y p1 p2 β := by
  unfold obj; rw [Ols.wrss_fiber]

/-- Reordering the columns (with their penalty weights) reorders the
coefficients. -/
theorem obj_colPerm (σ : κ' ≃ κ) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) :
    obj w (fun i j => X i (σ j)) y (fun j => p1 (σ j)) (fun j => p2 (σ j)) (fun j => β (σ j))
      = obj w X y p1 p2 β := by
  unfold obj pen wrss resid
  simp only [Ols.fit_colPerm]
  congr 1
  exact Equiv.sum_comp σ (fun j => p1 j * |β j| + p2 j / 2 * β j ^ 2)

end RR.Enet
