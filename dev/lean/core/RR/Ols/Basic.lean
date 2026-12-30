import RR.Prelude

/-!
# Least squares: the objective, the normal equations and the minimiser

`ols()` minimises the weighted residual sum of squares

  `wrss w X y β = Σ i, w i * (y i - Σ j, X i j * β j)²`

over `β`. The intercept, when there is one, is simply a column of ones in `X`
(the R code prepends it), so it needs no separate treatment here.

This file proves

* `wrss_diff`: an exact formula for the difference of two objective values;
* `isOLS_of_normal`, `normal_of_isOLS`, `isOLS_iff_normal`: `β` is a minimiser
  exactly when it solves the normal equations `X'W(y - Xβ) = 0`;
* `fit_eq_of_isOLS`: all minimisers have the same fitted values, even for a
  rank-deficient design;
* `coef_unique`, `gram_det_ne_zero`: with independent columns the minimiser is
  unique and `X'WX` is nonsingular;
* `normal_iff_eq_olsCoef`, `isOLS_iff_eq_olsCoef`: the closed form
  `β = (X'WX)⁻¹ X'Wy`;
* `refine_normal`: the refinement step of `ols_coef_chol` (src/ols.cpp) lands
  on the normal equations from any starting point;
* `wrss_refine`, `wrss_gap`: how far the objective at any `β` is above the
  minimum, in terms of how badly `β` misses the normal equations;
* `sum_resid_eq_zero`, `fit_orthogonal`, `pythagoras`: the residuals are
  orthogonal to the columns and to the fitted values.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ols

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Fitted value (and prediction) for a row with predictor values `X i`. -/
def fit (X : ι → κ → K) (β : κ → K) (i : ι) : K := ∑ j, X i j * β j

/-- Residual for row `i`. -/
def resid (X : ι → κ → K) (y : ι → K) (β : κ → K) (i : ι) : K := y i - fit X β i

/-- The weighted residual sum of squares: what `ols()` minimises. -/
def wrss (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) : K :=
  ∑ i, w i * resid X y β i ^ 2

/-- The Gram matrix `X'WX`. -/
def gram (w : ι → K) (X : ι → κ → K) : Matrix κ κ K :=
  fun j k => ∑ i, w i * X i j * X i k

/-- The right-hand side `X'Wy` of the normal equations. -/
def xty (w : ι → K) (X : ι → κ → K) (y : ι → K) (j : κ) : K := ∑ i, w i * X i j * y i

/-- `X'W(y - Xβ)`: minus half the gradient of `wrss` at `β`. -/
def score (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) (j : κ) : K :=
  ∑ i, w i * X i j * resid X y β i

/-- `β` solves the normal equations. -/
def Normal (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) : Prop :=
  ∀ j, score w X y β j = 0

/-- `β` minimises the weighted residual sum of squares. -/
def IsOLS (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) : Prop :=
  ∀ b, wrss w X y β ≤ wrss w X y b

/-- The closed-form coefficients `A X'Wy`, where `A` is meant to be `(X'WX)⁻¹`. -/
def olsCoef (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y : ι → K) : κ → K :=
  A *ᵥ xty w X y

/-- The residual variance estimate `wrss / (n - p)`. -/
def sigma2 (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) : K :=
  wrss w X y β / ((Fintype.card ι : K) - (Fintype.card κ : K))

@[simp] theorem gram_apply (w : ι → K) (X : ι → κ → K) (j k : κ) :
    gram w X j k = ∑ i, w i * X i j * X i k := rfl

/-! ### Linearity of the fitted values -/

theorem fit_add (X : ι → κ → K) (β d : κ → K) (i : ι) :
    fit X (β + d) i = fit X β i + fit X d i := by
  unfold fit; simp only [Pi.add_apply, mul_add, sum_add_distrib]

theorem fit_sub (X : ι → κ → K) (β d : κ → K) (i : ι) :
    fit X (β - d) i = fit X β i - fit X d i := by
  unfold fit; simp only [Pi.sub_apply, mul_sub, sum_sub_distrib]

theorem fit_smul (X : ι → κ → K) (a : K) (β : κ → K) (i : ι) :
    fit X (a • β) i = a * fit X β i := by
  unfold fit; rw [mul_sum]; exact sum_congr rfl fun j _ => by simp; ring

theorem resid_sub (X : ι → κ → K) (y : ι → K) (β b : κ → K) (i : ι) :
    resid X y b i = resid X y β i - fit X (b - β) i := by
  unfold resid; rw [fit_sub]; ring

/-! ### The normal equations in matrix form -/

theorem score_eq (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    score w X y β = xty w X y - gram w X *ᵥ β := by
  funext j
  show score w X y β j = xty w X y j - ∑ k, gram w X j k * β k
  unfold score xty resid fit
  simp only [gram_apply, sum_mul]
  rw [sum_comm, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sub, mul_sum]
  congr 1
  exact sum_congr rfl fun k _ => by ring

theorem normal_iff (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    Normal w X y β ↔ gram w X *ᵥ β = xty w X y := by
  unfold Normal
  rw [score_eq]
  constructor
  · intro h; funext j; have := h j; simp only [Pi.sub_apply] at this; exact (sub_eq_zero.mp this).symm
  · intro h j; simp [h]

/-! ### The difference of two objective values -/

/-- `Σ w r (Xd) = d · X'Wr`. -/
theorem cross (w : ι → K) (X : ι → κ → K) (y : ι → K) (β d : κ → K) :
    ∑ i, w i * resid X y β i * fit X d i = ∑ j, d j * score w X y β j := by
  unfold score fit
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring

/-- Exact difference of the objective at two coefficient vectors: a term linear
in the score at `β` plus a weighted sum of squares. -/
theorem wrss_diff (w : ι → K) (X : ι → κ → K) (y : ι → K) (β b : κ → K) :
    wrss w X y b = wrss w X y β - 2 * ∑ j, (b - β) j * score w X y β j
      + ∑ i, w i * fit X (b - β) i ^ 2 := by
  unfold wrss
  have h : ∀ i, w i * resid X y b i ^ 2
      = w i * resid X y β i ^ 2 - 2 * (w i * resid X y β i * fit X (b - β) i)
        + w i * fit X (b - β) i ^ 2 := by
    intro i; rw [resid_sub X y β b i]; ring
  rw [sum_congr rfl (fun i _ => h i), sum_add_distrib, sum_sub_distrib, ← mul_sum, cross]

/-- `v'(X'WX)v = Σ w (Xv)²`. -/
theorem quad_eq (w : ι → K) (X : ι → κ → K) (v : κ → K) :
    ∑ j, v j * (gram w X *ᵥ v) j = ∑ i, w i * fit X v i ^ 2 := by
  have h := cross w X (0 : ι → K) v v
  rw [score_eq] at h
  have hx : xty w X (0 : ι → K) = 0 := by funext j; simp [xty]
  have hr : ∀ i, resid X (0 : ι → K) v i = - fit X v i := by intro i; simp [resid]
  simp only [hx, hr, zero_sub, Pi.neg_apply, mul_neg, neg_mul, sum_neg_distrib, neg_inj] at h
  rw [← h]
  exact sum_congr rfl fun i _ => by ring

/-! ### The normal equations characterise the minimiser -/

/-- Sufficiency: with non-negative weights, a solution of the normal equations
is a global minimiser. -/
theorem isOLS_of_normal {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {β : κ → K} (h : Normal w X y β) : IsOLS w X y β := by
  intro b
  rw [wrss_diff w X y β b]
  have h0 : ∑ j, (b - β) j * score w X y β j = 0 :=
    sum_eq_zero fun j _ => by rw [h j, mul_zero]
  have h1 : 0 ≤ ∑ i, w i * fit X (b - β) i ^ 2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  rw [h0]; linarith

/-- Necessity: a minimiser solves the normal equations (for any weights). -/
theorem normal_of_isOLS {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : IsOLS w X y β) : Normal w X y β := by
  classical
  intro j
  set s := score w X y β j with hs
  set G := ∑ i, w i * X i j ^ 2 with hG
  -- moving coefficient `j` by `t` changes the objective by `-2ts + t²G`
  have key : ∀ t : K, 0 ≤ -2 * t * s + t ^ 2 * G := by
    intro t
    let d : κ → K := Pi.single j t
    have hb := h (β + d)
    have hd := wrss_diff w X y β (β + d)
    have hadd : β + d - β = d := add_sub_cancel_left β d
    rw [hadd] at hd
    have e1 : ∑ k, d k * score w X y β k = t * s := by
      simp [d, Pi.single_apply, hs]
    have e2 : ∑ i, w i * fit X d i ^ 2 = t ^ 2 * G := by
      rw [hG, mul_sum]
      refine sum_congr rfl fun i _ => ?_
      have : fit X d i = X i j * t := by
        simp [fit, d, Pi.single_apply]
      rw [this]; ring
    rw [e1, e2] at hd
    linarith
  by_contra hne
  have hpos : 0 < s ^ 2 := by positivity
  set ε : K := 1 / (|G| + 1) with hε
  have hεpos : 0 < ε := by positivity
  have hεG : ε * G < 1 := by
    rw [hε, one_div, inv_mul_lt_iff₀ (by positivity)]
    have := le_abs_self G
    linarith
  have hk := key (ε * s)
  have : -2 * (ε * s) * s + (ε * s) ^ 2 * G = ε * s ^ 2 * (ε * G - 2) := by ring
  rw [this] at hk
  have hneg : ε * s ^ 2 * (ε * G - 2) < 0 :=
    mul_neg_of_pos_of_neg (mul_pos hεpos hpos) (by linarith)
  linarith

/-- With non-negative weights, minimising the weighted residual sum of squares
and solving the normal equations are the same thing. -/
theorem isOLS_iff_normal {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {β : κ → K} : IsOLS w X y β ↔ Normal w X y β :=
  ⟨normal_of_isOLS, isOLS_of_normal hw⟩

/-! ### Uniqueness -/

/-- Two minimisers have the same fitted values (positive weights). This holds
for a rank-deficient design too, where the coefficients are not unique. -/
theorem fit_eq_of_isOLS {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K} {y : ι → K}
    {β b : κ → K} (hβ : IsOLS w X y β) (hb : IsOLS w X y b) (i : ι) :
    fit X β i = fit X b i := by
  have hn := normal_of_isOLS hβ
  have hd := wrss_diff w X y β b
  have h0 : ∑ j, (b - β) j * score w X y β j = 0 :=
    sum_eq_zero fun j _ => by rw [hn j, mul_zero]
  rw [h0] at hd
  have hle := hb β
  have hq : ∑ i, w i * fit X (b - β) i ^ 2 = 0 := by
    have h1 : 0 ≤ ∑ i, w i * fit X (b - β) i ^ 2 :=
      sum_nonneg fun i _ => mul_nonneg (hw i).le (sq_nonneg _)
    linarith
  have hz := (sum_eq_zero_iff_of_nonneg
    (fun i _ => mul_nonneg (hw i).le (sq_nonneg (fit X (b - β) i)))).mp hq i (mem_univ i)
  have : fit X (b - β) i = 0 := by
    rcases mul_eq_zero.mp hz with h | h
    · exact absurd h (hw i).ne'
    · exact pow_eq_zero_iff (two_ne_zero) |>.mp h
  rw [fit_sub] at this
  linarith

/-- The columns of `X` are linearly independent. -/
def ColIndep (X : ι → κ → K) : Prop := ∀ d : κ → K, (∀ i, fit X d i = 0) → d = 0

/-- With independent columns and positive weights the minimiser is unique. -/
theorem coef_unique {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K} (hX : ColIndep X)
    {y : ι → K} {β b : κ → K} (hβ : IsOLS w X y β) (hb : IsOLS w X y b) : β = b := by
  have h := hX (β - b) (fun i => by rw [fit_sub, fit_eq_of_isOLS hw hβ hb i, sub_self])
  exact sub_eq_zero.mp h

/-- With independent columns and positive weights, `X'WX` is nonsingular. -/
theorem gram_det_ne_zero [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K}
    (hX : ColIndep X) : (gram w X).det ≠ 0 := by
  intro hdet
  obtain ⟨v, hv, hGv⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
  have hq := quad_eq w X v
  rw [hGv] at hq
  simp only [Pi.zero_apply, mul_zero, sum_const_zero] at hq
  apply hv
  apply hX
  intro i
  have hz := (sum_eq_zero_iff_of_nonneg
    (fun i _ => mul_nonneg (hw i).le (sq_nonneg (fit X v i)))).mp hq.symm i (mem_univ i)
  rcases mul_eq_zero.mp hz with h | h
  · exact absurd h (hw i).ne'
  · exact pow_eq_zero_iff (two_ne_zero) |>.mp h

/-! ### The closed form -/

/-- If `A` is the inverse of `X'WX`, the normal equations have the single
solution `A X'Wy`. -/
theorem normal_iff_eq_olsCoef [DecidableEq κ] {w : ι → K} {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) (y : ι → K) (β : κ → K) :
    Normal w X y β ↔ β = olsCoef A w X y := by
  rw [normal_iff]
  unfold olsCoef
  constructor
  · intro h
    rw [← h, Matrix.mulVec_mulVec, mul_eq_one_comm.mp hA, Matrix.one_mulVec]
  · intro h
    rw [h, Matrix.mulVec_mulVec, hA, Matrix.one_mulVec]

/-- The minimiser is `(X'WX)⁻¹ X'Wy`. -/
theorem isOLS_iff_eq_olsCoef [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → K} {A : Matrix κ κ K} (hA : gram w X * A = 1) (y : ι → K) (β : κ → K) :
    IsOLS w X y β ↔ β = olsCoef A w X y := by
  rw [isOLS_iff_normal hw, normal_iff_eq_olsCoef hA]

/-! ### The refinement step -/

/-- The update of `ols_coef_chol`: from any `β₀`, solve `X'WX δ = X'W(y - Xβ₀)`
and move to `β₀ + δ`. In exact arithmetic the result solves the normal
equations whatever `β₀` was; in floating point it removes the error of `β₀`. -/
theorem refine_normal {w : ι → K} {X : ι → κ → K} {y : ι → K} {β₀ δ : κ → K}
    (hδ : gram w X *ᵥ δ = score w X y β₀) : Normal w X y (β₀ + δ) := by
  rw [normal_iff, Matrix.mulVec_add, hδ, score_eq]
  abel

/-- The objective at any `β` is the objective at the refined point plus
`s'As`, where `s` is the score at `β` and `A = (X'WX)⁻¹`. -/
theorem wrss_refine [DecidableEq κ] {w : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : gram w X * A = 1) (y : ι → K) (β : κ → K) :
    wrss w X y β = wrss w X y (β + A *ᵥ score w X y β)
      + ∑ j, score w X y β j * (A *ᵥ score w X y β) j := by
  set u := A *ᵥ score w X y β with hu
  have hGu : gram w X *ᵥ u = score w X y β := by
    rw [hu, Matrix.mulVec_mulVec, hA, Matrix.one_mulVec]
  have hn : Normal w X y (β + u) := refine_normal hGu
  have hd := wrss_diff w X y (β + u) β
  have h0 : ∑ j, (β - (β + u)) j * score w X y (β + u) j = 0 :=
    sum_eq_zero fun j _ => by rw [hn j, mul_zero]
  rw [h0] at hd
  have hq := quad_eq w X u
  rw [hGu] at hq
  have hfit : ∀ i, fit X (β - (β + u)) i ^ 2 = fit X u i ^ 2 := by
    intro i
    have : β - (β + u) = -u := by abel
    rw [this]
    have : fit X (-u) i = - fit X u i := by simp [fit]
    rw [this]; ring
  simp only [hfit] at hd
  rw [hd, ← hq]
  simp only [mul_zero, sub_zero]
  congr 1
  exact sum_congr rfl fun j _ => mul_comm _ _

/-- How far a point that only approximately solves the normal equations can be
from optimal: the objective at `β` exceeds the objective anywhere else by at
most `s'(X'WX)⁻¹s`, with `s` the score at `β`. -/
theorem wrss_gap [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) (y : ι → K) (β b : κ → K) :
    wrss w X y β ≤ wrss w X y b + ∑ j, score w X y β j * (A *ᵥ score w X y β) j := by
  rw [wrss_refine hA y β]
  have hGu : gram w X *ᵥ (A *ᵥ score w X y β) = score w X y β := by
    rw [Matrix.mulVec_mulVec, hA, Matrix.one_mulVec]
  have := isOLS_of_normal hw (refine_normal hGu) b
  linarith

/-! ### Orthogonality of the residuals -/

/-- With an intercept (a column of ones), the weighted residuals sum to zero. -/
theorem sum_resid_eq_zero {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : Normal w X y β) {j₀ : κ} (h1 : ∀ i, X i j₀ = 1) :
    ∑ i, w i * resid X y β i = 0 := by
  have := h j₀
  unfold score at this
  simpa [h1] using this

/-- The residuals are orthogonal to the fitted values. -/
theorem fit_orthogonal {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : Normal w X y β) : ∑ i, w i * resid X y β i * fit X β i = 0 := by
  rw [cross]
  exact sum_eq_zero fun j _ => by rw [h j, mul_zero]

/-- `Σ w y² = Σ w ŷ² + wrss` at a solution of the normal equations. -/
theorem pythagoras {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : Normal w X y β) :
    ∑ i, w i * y i ^ 2 = ∑ i, w i * fit X β i ^ 2 + wrss w X y β := by
  have ho := fit_orthogonal h
  unfold wrss
  rw [← sum_add_distrib]
  have : ∀ i, w i * y i ^ 2 = w i * fit X β i ^ 2 + w i * resid X y β i ^ 2
      + 2 * (w i * resid X y β i * fit X β i) := by
    intro i; unfold resid; ring
  rw [sum_congr rfl (fun i _ => this i), sum_add_distrib, ← mul_sum, ho]
  ring

end RR.Ols
