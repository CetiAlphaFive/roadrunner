import RR.Logreg.Basic
import RR.Ols.Leverage

/-!
# Logistic regression: the Fisher-scoring step, leverages and covariance

`logreg_scoring()` in `src/logistic.cpp` starts from `β = 0` and repeats

  `β ← β + (X'WX)⁻¹ X'(w (y - μ))`,   `W = w μ (1 - μ)`,

where `μ` are the current fitted probabilities clamped to `[1e-10, 1 - 1e-10]`.
The fallback `logreg_fit_qr()` instead solves the weighted least-squares
problem with weights `W` and working response `z = η + (y - μ) / (μ (1 - μ))`.
There is no step-halving, damping, ridge term or bias correction. The
iteration stops when `|dev - dev_old| / (|dev| + 0.1) < tol`.

Everything here is over an arbitrary ordered field and for arbitrary current
probabilities `p` (so it covers the clamped ones), except where the
maximum-likelihood estimate is mentioned.

* `scoreAt`, `info`, `newton`: the score, the Fisher information `X'WX` and
  the step; `A` stands for the inverse of the information;
* `newton_eq_wls`, `newton_isOLS`: the two routes agree: the step is the
  weighted least-squares fit on the working response (`RR.Ols.olsCoef`,
  `RR.Ols.IsOLS`);
* `newton_fixed_iff`, `newton_fixed_iff_isMLE`: the step leaves `β` unchanged
  exactly when the score is zero, that is, exactly at the maximum-likelihood
  estimate;
* `first_step`: the first step from zero is `4 (X'WX)⁻¹ X'W(y - 1/2)` with the
  prior weights;
* `Stop`: the stopping rule;
* `hatv`, `hatv_nonneg`, `hatv_le_one`, `hatv_sum`: the leverages
  `W i * x i' A x i`;
* `vcovHC`, `vcovHC_diag_nonneg`, `sandwich_info`: the robust covariance
  matrices of `logreg_vcov_cpp`;
* `varLink`, `varLink_nonneg`, `seResp`: standard errors of predictions.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Logreg

open Finset Matrix
open RR.Ols (fit resid score gram olsCoef Normal IsOLS hat sandwich HC hcFactor)
open RR.Enet (irlsW irlsZ irls_score prob gradL sigmoid_pos sigmoid_lt_one)

section field

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The score `X'(w (y - p))` at probabilities `p` (`delta` after `factor()`
in the C++, before the solve). -/
def scoreAt (w : ι → K) (X : ι → κ → K) (y p : ι → K) (j : κ) : K :=
  ∑ i, w i * X i j * (y i - p i)

/-- The Fisher information `X' diag(w p (1 - p)) X`. -/
def info (w p : ι → K) (X : ι → κ → K) : Matrix κ κ K := gram (irlsW w p) X

/-- One Fisher-scoring step from `β`, with `A` the inverse of the information. -/
def newton (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y p : ι → K) (β : κ → K) :
    κ → K := β + A *ᵥ scoreAt w X y p

/-- The stopping rule: the relative change of the deviance (the code writes
`0.1` for `1/10`). -/
def Stop (tol devNew devOld : K) : Prop := |devNew - devOld| / (|devNew| + 1 / 10) < tol

theorem score_irls (w : ι → K) (X : ι → κ → K) (y p : ι → K)
    (hp : ∀ i, p i * (1 - p i) ≠ 0) (β : κ → K) :
    score (irlsW w p) X (irlsZ (fit X β) y p) β = scoreAt w X y p :=
  funext fun j => irls_score w X y p hp β j

/-- **The step solves the weighted least-squares problem on the working
response**: the normal equations hold at `β + A X'(w (y - p))`. -/
theorem newton_normal [DecidableEq κ] {w p : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) (hp : ∀ i, p i * (1 - p i) ≠ 0) (y : ι → K) (β : κ → K) :
    Normal (irlsW w p) X (irlsZ (fit X β) y p) (newton A w X y p β) := by
  apply RR.Ols.refine_normal
  rw [score_irls w X y p hp, Matrix.mulVec_mulVec]
  unfold info at hA
  rw [hA, Matrix.one_mulVec]

/-- **The scoring route and the QR route compute the same step**:
`β + (X'WX)⁻¹ X'(w (y - p)) = (X'WX)⁻¹ X'W z`. -/
theorem newton_eq_wls [DecidableEq κ] {w p : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) (hp : ∀ i, p i * (1 - p i) ≠ 0) (y : ι → K) (β : κ → K) :
    newton A w X y p β = olsCoef A (irlsW w p) X (irlsZ (fit X β) y p) :=
  (RR.Ols.normal_iff_eq_olsCoef hA _ _).mp (newton_normal hA hp y β)

/-- The step minimises the weighted residual sum of squares on the working
response (weights `w ≥ 0`, probabilities strictly between 0 and 1). -/
theorem newton_isOLS [DecidableEq κ] {w p : ι → K} (hw : ∀ i, 0 ≤ w i)
    (hp0 : ∀ i, 0 < p i) (hp1 : ∀ i, p i < 1) {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) (y : ι → K) (β : κ → K) :
    IsOLS (irlsW w p) X (irlsZ (fit X β) y p) (newton A w X y p β) :=
  RR.Ols.isOLS_of_normal
    (fun i => mul_nonneg (hw i) (mul_nonneg (hp0 i).le (by linarith [hp1 i])))
    (newton_normal hA (fun i => (mul_pos (hp0 i) (by linarith [hp1 i])).ne') y β)

/-- **The step leaves `β` unchanged exactly when the score is zero.** -/
theorem newton_fixed_iff [DecidableEq κ] {w p : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) (y : ι → K) (β : κ → K) :
    newton A w X y p β = β ↔ ∀ j, scoreAt w X y p j = 0 := by
  unfold newton
  constructor
  · intro h j
    have h0 : A *ᵥ scoreAt w X y p = 0 := by
      have := congrArg (fun v => v - β) h
      simpa using this
    have : scoreAt w X y p = info w p X *ᵥ (A *ᵥ scoreAt w X y p) := by
      rw [Matrix.mulVec_mulVec, hA, Matrix.one_mulVec]
    rw [this, h0, Matrix.mulVec_zero]; rfl
  · intro h
    have : scoreAt w X y p = 0 := funext h
    rw [this, Matrix.mulVec_zero, add_zero]

/-- The size of a step is controlled by the score: the step is `A` times it. -/
theorem newton_sub (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y p : ι → K)
    (β : κ → K) : newton A w X y p β - β = A *ᵥ scoreAt w X y p := by
  unfold newton; simp

/-- **The first step.** From `β = 0`, where every probability is `1/2`, the
step is four times the weighted least-squares fit of `y - 1/2` with the prior
weights (`A₀` is the inverse of `X'WX` for those weights). -/
theorem first_step [DecidableEq κ] {w : ι → K} {X : ι → κ → K} {A₀ : Matrix κ κ K}
    (hA : gram w X * A₀ = 1) (y : ι → K) :
    info w (fun _ => 1 / 2) X * ((4 : K) • A₀) = 1
      ∧ newton ((4 : K) • A₀) w X y (fun _ => 1 / 2) 0
          = (4 : K) • olsCoef A₀ w X (fun i => y i - 1 / 2) := by
  have hG : info w (fun _ => (1 : K) / 2) X = (1 / 4 : K) • gram w X := by
    unfold info
    rw [← RR.Ols.gram_weightScale]
    congr 1
    funext i; unfold irlsW; ring
  refine ⟨?_, ?_⟩
  · rw [hG, Matrix.smul_mul, Matrix.mul_smul, hA, smul_smul]; norm_num
  · unfold newton olsCoef
    rw [zero_add, Matrix.smul_mulVec]
    rfl

/-! ### Leverages -/

/-- The hat values `W i * x i' A x i` (`$hatvalues`). -/
def hatv (A : Matrix κ κ K) (w p : ι → K) (X : ι → κ → K) : ι → K := hat A (irlsW w p) X

private theorem irlsW_nonneg {w p : ι → K} (hw : ∀ i, 0 ≤ w i) (hp0 : ∀ i, 0 ≤ p i)
    (hp1 : ∀ i, p i ≤ 1) (i : ι) : 0 ≤ irlsW w p i :=
  mul_nonneg (hw i) (mul_nonneg (hp0 i) (by linarith [hp1 i]))

theorem hatv_nonneg [DecidableEq κ] {w p : ι → K} (hw : ∀ i, 0 ≤ w i) (hp0 : ∀ i, 0 ≤ p i)
    (hp1 : ∀ i, p i ≤ 1) {X : ι → κ → K} {A : Matrix κ κ K} (hA : info w p X * A = 1)
    (i : ι) : 0 ≤ hatv A w p X i :=
  RR.Ols.hat_nonneg (irlsW_nonneg hw hp0 hp1) hA i

theorem hatv_le_one [DecidableEq κ] {w p : ι → K} (hw : ∀ i, 0 ≤ w i) (hp0 : ∀ i, 0 ≤ p i)
    (hp1 : ∀ i, p i ≤ 1) {X : ι → κ → K} {A : Matrix κ κ K} (hA : info w p X * A = 1)
    (i : ι) : hatv A w p X i ≤ 1 :=
  RR.Ols.hat_le_one (irlsW_nonneg hw hp0 hp1) hA i

/-- The hat values add up to the number of columns. -/
theorem hatv_sum [DecidableEq κ] {w p : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) : ∑ i, hatv A w p X i = (Fintype.card κ : K) :=
  RR.Ols.hat_sum hA

/-! ### Covariance matrices -/

/-- The robust covariance matrix as `logreg_vcov_cpp` computes it:
`A (X' diag(s² c) X) A` with score residuals `s i = w i * (y i - p i)` and
the leverage correction `c` of `RR.Ols.hcFactor`. The classical matrix is `A`
itself. -/
def vcovHC (t : HC) (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y p : ι → K) :
    Matrix κ κ K :=
  sandwich A (fun i => (w i * (y i - p i)) ^ 2
    * hcFactor (Fintype.card ι : K) (Fintype.card κ : K) (hatv A w p X) t i) X

/-- The variances reported by all four robust estimators are non-negative
(non-negative working weights; at least as many rows as columns, for HC1). -/
theorem vcovHC_diag_nonneg [DecidableEq κ] (t : HC) {w p : ι → K}
    (hW : ∀ i, 0 ≤ irlsW w p i) {X : ι → κ → K} {A : Matrix κ κ K} (hA : info w p X * A = 1)
    (hn : Fintype.card κ ≤ Fintype.card ι) (y : ι → K) (j : κ) :
    0 ≤ vcovHC t A w X y p j j := by
  unfold vcovHC
  apply RR.Ols.sandwich_diag_nonneg (RR.Ols.inv_transpose hA)
  intro i
  apply mul_nonneg (sq_nonneg _)
  cases t
  · exact zero_le_one
  · show 0 ≤ (Fintype.card ι : K) / ((Fintype.card ι : K) - (Fintype.card κ : K))
    have : (Fintype.card κ : K) ≤ (Fintype.card ι : K) := by exact_mod_cast hn
    exact div_nonneg (Nat.cast_nonneg _) (by linarith)
  · show 0 ≤ 1 / (1 - hatv A w p X i)
    have h1 : hatv A w p X i ≤ 1 := RR.Ols.hat_le_one hW hA i
    exact div_nonneg zero_le_one (by linarith)
  · show 0 ≤ 1 / (1 - hatv A w p X i) ^ 2
    exact div_nonneg zero_le_one (sq_nonneg _)

/-- When the meat weights equal the working weights (the squared score
residual replaced by its expectation `w² p (1 - p)` with unit prior weights),
the sandwich is the classical matrix: the information equality. -/
theorem sandwich_info [DecidableEq κ] {w p : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : info w p X * A = 1) : sandwich A (irlsW w p) X = A := by
  have := RR.Ols.sandwich_const hA (1 : K)
  simpa using this

/-! ### Standard errors of predictions -/

/-- The variance `x' V x` of the linear predictor at a new row `x`. -/
def varLink (V : Matrix κ κ K) (x : κ → K) : K := ∑ j, x j * (V *ᵥ x) j

/-- With the classical covariance matrix the variance of a linear predictor is
non-negative (non-negative working weights). -/
theorem varLink_nonneg [DecidableEq κ] {w p : ι → K} (hw : ∀ i, 0 ≤ irlsW w p i)
    {X : ι → κ → K} {A : Matrix κ κ K} (hA : info w p X * A = 1) (x : κ → K) :
    0 ≤ varLink A x := by
  have hq := RR.Ols.quad_eq (irlsW w p) X (A *ᵥ x)
  have hGu : gram (irlsW w p) X *ᵥ (A *ᵥ x) = x := by
    rw [Matrix.mulVec_mulVec]; unfold info at hA; rw [hA, Matrix.one_mulVec]
  rw [hGu] at hq
  have : varLink A x = ∑ j, (A *ᵥ x) j * x j := by
    unfold varLink; exact sum_congr rfl fun j _ => mul_comm _ _
  rw [this, hq]
  exact sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)

end field

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The standard error of a predicted probability by the delta method:
`sqrt(x' V x) * μ (1 - μ)` (`predict(se.fit = TRUE, type = "response")`). -/
noncomputable def seResp (V : Matrix κ κ ℝ) (x : κ → ℝ) (μ : ℝ) : ℝ :=
  Real.sqrt (varLink V x) * (μ * (1 - μ))

/-- At the unclamped probabilities the score of the step is the gradient of
the log-likelihood. -/
theorem scoreAt_prob (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    scoreAt w X y (prob X β) = gradL w X y β := rfl

/-- **The fixed points of Fisher scoring are exactly the maximum-likelihood
estimates** (non-negative weights; `A` the inverse of the information at `β`). -/
theorem newton_fixed_iff_isMLE [DecidableEq κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → ℝ} {A : Matrix κ κ ℝ} {β : κ → ℝ} (hA : info w (prob X β) X * A = 1)
    (y : ι → ℝ) : newton A w X y (prob X β) β = β ↔ IsMLE w X y β := by
  rw [newton_fixed_iff hA, isMLE_iff_score hw]
  rfl

/-- With positive weights and independent columns the information matrix at
any `β` is nonsingular, so the step is defined. -/
theorem info_det_ne_zero [DecidableEq κ] {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ}
    (hX : RR.Ols.ColIndep X) (β : κ → ℝ) : (info w (prob X β) X).det ≠ 0 :=
  RR.Ols.gram_det_ne_zero (fun i => mul_pos (hw i)
    (mul_pos (sigmoid_pos (fit X β i)) (sub_pos.mpr (sigmoid_lt_one (fit X β i))))) hX

end RR.Logreg
