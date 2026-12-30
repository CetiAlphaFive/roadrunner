import RR.Enet.Logistic

/-!
# Logistic regression: deviance, score and the maximum-likelihood estimate

`logreg()` minimises the binomial deviance

  `deviance w y μ = Σ i, w i * 2 * (y i * log (y i / μ i) + (1 - y i) * log ((1 - y i) / (1 - μ i)))`

(`dev_resid_sq` in `src/logistic.cpp`, with the convention `0 log 0 = 0`) at
`μ i = sigmoid (Σ j, X i j * β j)`. The intercept, when there is one, is a
column of ones in `X`; `w` are the prior weights (ones when none are given),
used as they are, not rescaled.

The logistic loss `softplus`, the fitted probabilities `prob`, minus the
log-likelihood `nll`, its gradient `gradL` (the score `X'W(y - μ)`) and the
tangent inequality `nll_lower` are those of `RR/Enet/Logistic.lean`.

This file proves

* `deviance_eq`: for a 0/1 response the deviance is `2 * nll`;
* `isMLE_of_score`, `score_of_isMLE`, `isMLE_iff_score`: `β` minimises the
  deviance exactly when the score is zero;
* `nll_gap`: a point whose score is at most `ε` in every coordinate is within
  `ε * Σ j, |b j - β j|` of the deviance at any other point `b`;
* `nll_descent`: a non-zero score entry means the deviance can be lowered by
  at least `g² / (4 Σ w x²)`;
* `fit_eq_of_isMLE`, `coef_unique`: all minimisers have the same linear
  predictor; with independent columns the minimiser is unique;
* `sum_resid_eq_zero`: with an intercept the weighted residuals `y - μ` add up
  to zero;
* `isMLE_of_prob`: a rational recipe for exact examples;
* `null_isMLE`, `nll_le_null`, `prob_zero`: the null deviance is the minimum
  of the intercept-only model, attained at the logit of the weighted mean of
  `y`, and is never below the deviance of a model with an intercept;
* `clamp_mem`, `clamp_eq_self`: the clamp on the probabilities;
* `lt_sigmoid_iff`: thresholding the probability is thresholding the linear
  predictor.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Logreg

open Finset
open RR.Ols (fit ColIndep fit_add fit_sub)
open RR.Enet (sigmoid softplus nll prob gradL sigmoid_pos sigmoid_lt_one softplus_tangent
  nll_lower)

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-! ### The deviance as the code computes it -/

/-- The unit deviance `2 (y log (y / μ) + (1 - y) log ((1 - y) / (1 - μ)))`,
with the two branches of `dev_resid_sq` (a term is left out when its factor is
zero). -/
noncomputable def unitDev (y μ : ℝ) : ℝ :=
  2 * ((if 0 < y then y * Real.log (y / μ) else 0)
    + (if y < 1 then (1 - y) * Real.log ((1 - y) / (1 - μ)) else 0))

/-- The deviance at fitted probabilities `μ`. -/
noncomputable def deviance (w y μ : ι → ℝ) : ℝ := ∑ i, w i * unitDev (y i) (μ i)

/-- The clamp of the fitted probabilities to `[eps, 1 - eps]` (the code uses
`eps = 1e-10`). -/
def clamp {K : Type*} [LinearOrder K] [Sub K] [One K] (eps μ : K) : K :=
  min (max μ eps) (1 - eps)

theorem clamp_mem {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {eps : K}
    (h : eps ≤ 1 - eps) (μ : K) : eps ≤ clamp eps μ ∧ clamp eps μ ≤ 1 - eps :=
  ⟨le_min (le_max_right _ _) h, min_le_right _ _⟩

/-- Inside `[eps, 1 - eps]` the clamp does nothing. -/
theorem clamp_eq_self {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    {eps μ : K} (h0 : eps ≤ μ) (h1 : μ ≤ 1 - eps) : clamp eps μ = μ := by
  unfold clamp; rw [max_eq_left h0, min_eq_left h1]

/-- A clamped probability has a positive variance function, so the working
weights are positive and the working response is defined. -/
theorem clamp_var_pos {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {eps : K}
    (h0 : 0 < eps) (h : eps ≤ 1 - eps) (μ : K) : 0 < clamp eps μ * (1 - clamp eps μ) := by
  obtain ⟨h1, h2⟩ := clamp_mem h μ
  exact mul_pos (by linarith) (by linarith)

theorem log_sigmoid (t : ℝ) : Real.log (sigmoid t) = t - softplus t := by
  unfold sigmoid softplus
  rw [Real.log_div (Real.exp_pos t).ne' (by positivity), Real.log_exp]

theorem one_sub_sigmoid (t : ℝ) : 1 - sigmoid t = 1 / (1 + Real.exp t) := by
  unfold sigmoid
  have : (1 + Real.exp t) ≠ 0 := by positivity
  field_simp
  ring

theorem log_one_sub_sigmoid (t : ℝ) : Real.log (1 - sigmoid t) = - softplus t := by
  rw [one_sub_sigmoid, one_div, Real.log_inv]; rfl

/-- For a response of 0 or 1 the unit deviance at `sigmoid t` is twice the
logistic loss. -/
theorem unitDev_sigmoid {y : ℝ} (hy : y = 0 ∨ y = 1) (t : ℝ) :
    unitDev y (sigmoid t) = 2 * (softplus t - y * t) := by
  rcases hy with rfl | rfl
  · unfold unitDev
    simp only [lt_irrefl, ite_false, zero_lt_one, ite_true, sub_zero, one_mul, zero_add,
      zero_mul]
    rw [one_div, Real.log_inv, log_one_sub_sigmoid]; ring
  · unfold unitDev
    simp only [lt_irrefl, ite_false, zero_lt_one, ite_true, one_mul, add_zero]
    rw [one_div, Real.log_inv, log_sigmoid]; ring

/-- **The deviance is twice minus the log-likelihood** for a 0/1 response:
`eng$deviance = 2 * nll`. -/
theorem deviance_eq (w : ι → ℝ) (X : ι → κ → ℝ) {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1)
    (β : κ → ℝ) : deviance w y (prob X β) = 2 * nll w X y β := by
  unfold deviance nll prob
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by rw [unitDev_sigmoid (hy i)]; ring

/-! ### The maximum-likelihood estimate -/

/-- `β` minimises minus the log-likelihood (for a 0/1 response: the deviance). -/
def IsMLE (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) : Prop :=
  ∀ b, nll w X y β ≤ nll w X y b

/-- A minimiser of `nll` minimises the deviance. -/
theorem deviance_le_of_isMLE {w : ι → ℝ} {X : ι → κ → ℝ} {y : ι → ℝ}
    (hy : ∀ i, y i = 0 ∨ y i = 1) {β : κ → ℝ} (h : IsMLE w X y β) (b : κ → ℝ) :
    deviance w y (prob X β) ≤ deviance w y (prob X b) := by
  rw [deviance_eq w X hy, deviance_eq w X hy]; linarith [h b]

/-- **A zero score is sufficient**: the logistic loss is convex. -/
theorem isMLE_of_score {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    {β : κ → ℝ} (h : ∀ j, gradL w X y β j = 0) : IsMLE w X y β := by
  intro b
  have := nll_lower hw X y β b
  have h0 : ∑ j, gradL w X y β j * (b j - β j) = 0 :=
    sum_eq_zero fun j _ => by rw [h j, zero_mul]
  linarith

/-- **Approximately zero score, approximately optimal.** If every entry of the
score at `β` is at most `ε` in size, the loss at `β` exceeds the loss at any
`b` by at most `ε * Σ j, |b j - β j|`. -/
theorem nll_gap {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → ℝ) (y : ι → ℝ) {β : κ → ℝ}
    {ε : ℝ} (hg : ∀ j, |gradL w X y β j| ≤ ε) (b : κ → ℝ) :
    nll w X y β ≤ nll w X y b + ε * ∑ j, |b j - β j| := by
  have h1 := nll_lower hw X y β b
  have h2 : ∑ j, gradL w X y β j * (b j - β j) ≤ ε * ∑ j, |b j - β j| := by
    rw [mul_sum]
    refine sum_le_sum fun j _ => ?_
    calc gradL w X y β j * (b j - β j) ≤ |gradL w X y β j * (b j - β j)| := le_abs_self _
      _ = |gradL w X y β j| * |b j - β j| := abs_mul _ _
      _ ≤ ε * |b j - β j| := mul_le_mul_of_nonneg_right (hg j) (abs_nonneg _)
  linarith

/-! ### The loss lies below a parabola -/

theorem sigmoid_strictMono : StrictMono sigmoid := by
  intro a b hab
  unfold sigmoid
  have ha := Real.exp_pos a
  have hb := Real.exp_pos b
  have := Real.exp_lt_exp.mpr hab
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith

/-- The fitted probability changes by at most the change of the linear
predictor. -/
theorem sigmoid_sub_le {a b : ℝ} (hab : a ≤ b) : sigmoid b - sigmoid a ≤ b - a := by
  have ha := Real.exp_pos a
  have hb := Real.exp_pos b
  have hd : 0 ≤ b - a := by linarith
  -- exp b - exp a ≤ (b - a) exp b
  have h1 := Real.add_one_le_exp (a - b)
  have e : Real.exp (a - b) * Real.exp b = Real.exp a := by
    rw [← Real.exp_add]; congr 1; ring
  have h2 : Real.exp b - Real.exp a ≤ (b - a) * Real.exp b := by
    have := mul_le_mul_of_nonneg_right h1 hb.le
    rw [e] at this
    linarith
  have e2 : sigmoid b - sigmoid a
      = (Real.exp b - Real.exp a) / ((1 + Real.exp a) * (1 + Real.exp b)) := by
    unfold sigmoid
    field_simp
    ring
  rw [e2, div_le_iff₀ (by positivity)]
  have h3 : (b - a) * Real.exp b ≤ (b - a) * ((1 + Real.exp a) * (1 + Real.exp b)) :=
    mul_le_mul_of_nonneg_left (by nlinarith) hd
  linarith

/-- The logistic loss lies below the parabola `tangent + (b - a)²`. -/
theorem softplus_upper (a b : ℝ) :
    softplus b ≤ softplus a + sigmoid a * (b - a) + (b - a) ^ 2 := by
  have h1 := softplus_tangent b a
  rcases le_total a b with hab | hab
  · have h2 := sigmoid_sub_le hab
    nlinarith
  · have h2 := sigmoid_sub_le hab
    nlinarith

/-- The loss is at most its linear approximation at `β` plus
`Σ i, w i * (x i · (β' - β))²`. -/
theorem nll_upper {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β β' : κ → ℝ) :
    nll w X y β' ≤ nll w X y β - ∑ j, gradL w X y β j * (β' j - β j)
      + ∑ i, w i * fit X (β' - β) i ^ 2 := by
  have hsw : ∑ j, gradL w X y β j * (β' j - β j)
      = ∑ i, w i * (y i - prob X β i) * (fit X β' i - fit X β i) := by
    unfold gradL
    have : ∀ i, fit X β' i - fit X β i = ∑ j, X i j * (β' j - β j) := by
      intro i; unfold fit; rw [← sum_sub_distrib]
      exact sum_congr rfl fun j _ => by ring
    simp only [this, mul_sum, sum_mul]
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  rw [hsw]
  unfold nll
  rw [← sum_sub_distrib, ← sum_add_distrib]
  refine sum_le_sum fun i _ => ?_
  have ht := softplus_upper (fit X β i) (fit X β' i)
  have := mul_le_mul_of_nonneg_left ht (hw i)
  rw [fit_sub]
  unfold prob
  nlinarith

/-- Moving coefficient `j` by `t` changes the loss by at most `-t g + t² G`,
with `g` the score entry and `G = Σ i, w i * X i j ^ 2`. -/
theorem nll_coord [DecidableEq κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → ℝ)
    (y : ι → ℝ) (β : κ → ℝ) (j : κ) (t : ℝ) :
    nll w X y (β + Pi.single j t) ≤ nll w X y β - t * gradL w X y β j
      + t ^ 2 * ∑ i, w i * X i j ^ 2 := by
  have h := nll_upper hw X y β (β + Pi.single j t)
  have hadd : β + Pi.single j t - β = Pi.single j t := add_sub_cancel_left β _
  rw [hadd] at h
  have e1 : ∑ k, gradL w X y β k * ((β + Pi.single j t : κ → ℝ) k - β k)
      = t * gradL w X y β j := by
    simp [Pi.single_apply, mul_comm]
  have e2 : ∑ i, w i * fit X (Pi.single j t) i ^ 2 = t ^ 2 * ∑ i, w i * X i j ^ 2 := by
    rw [mul_sum]
    refine sum_congr rfl fun i _ => ?_
    have : fit X (Pi.single j t) i = X i j * t := by simp [fit, Pi.single_apply]
    rw [this]; ring
  rw [e1, e2] at h
  exact h

/-- **A non-zero score entry means a strictly better point exists**: moving
coefficient `j` alone lowers the loss by at least `g² / (4 G)`. -/
theorem nll_descent [DecidableEq κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → ℝ)
    (y : ι → ℝ) (β : κ → ℝ) (j : κ) (hG : 0 < ∑ i, w i * X i j ^ 2) :
    nll w X y (β + Pi.single j (gradL w X y β j / (2 * ∑ i, w i * X i j ^ 2)))
      ≤ nll w X y β - gradL w X y β j ^ 2 / (4 * ∑ i, w i * X i j ^ 2) := by
  have h := nll_coord hw X y β j (gradL w X y β j / (2 * ∑ i, w i * X i j ^ 2))
  set G := ∑ i, w i * X i j ^ 2
  set g := gradL w X y β j
  have e : -(g / (2 * G) * g) + (g / (2 * G)) ^ 2 * G = -(g ^ 2 / (4 * G)) := by
    field_simp
    ring
  linarith

/-- **A zero score is necessary.** -/
theorem score_of_isMLE {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    {β : κ → ℝ} (h : IsMLE w X y β) (j : κ) : gradL w X y β j = 0 := by
  classical
  set s := gradL w X y β j with hs
  set G := ∑ i, w i * X i j ^ 2 with hG
  have key : ∀ t : ℝ, 0 ≤ -(t * s) + t ^ 2 * G := by
    intro t
    have h1 := nll_coord hw X y β j t
    have h2 := h (β + Pi.single j t)
    linarith
  by_contra hne
  have hpos : 0 < s ^ 2 := by positivity
  set ε : ℝ := 1 / (|G| + 1) with hε
  have hεpos : 0 < ε := by positivity
  have hεG : ε * G < 1 := by
    rw [hε, one_div, inv_mul_lt_iff₀ (by positivity)]
    have := le_abs_self G
    linarith
  have hk := key (ε * s)
  have : -(ε * s * s) + (ε * s) ^ 2 * G = ε * s ^ 2 * (ε * G - 1) := by ring
  rw [this] at hk
  have hneg : ε * s ^ 2 * (ε * G - 1) < 0 :=
    mul_neg_of_pos_of_neg (mul_pos hεpos hpos) (by linarith)
  linarith

/-- **The maximum-likelihood estimate is exactly a zero of the score**
`X'W(y - μ)` (non-negative weights). -/
theorem isMLE_iff_score {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    {β : κ → ℝ} : IsMLE w X y β ↔ ∀ j, gradL w X y β j = 0 :=
  ⟨score_of_isMLE hw, isMLE_of_score hw⟩

/-! ### Uniqueness -/

/-- Strict convexity: away from the point of contact the loss is strictly
above its tangent. -/
theorem softplus_tangent_strict {a b : ℝ} (hab : a ≠ b) :
    softplus a + sigmoid a * (b - a) < softplus b := by
  set m := (a + b) / 2 with hm
  have h1 := softplus_tangent a m
  have h2 := softplus_tangent m b
  have e1 : m - a = (b - a) / 2 := by rw [hm]; ring
  have e2 : b - m = (b - a) / 2 := by rw [hm]; ring
  rw [e1] at h1
  rw [e2] at h2
  have h3 : 0 < (sigmoid m - sigmoid a) * (b - a) := by
    rcases lt_or_gt_of_ne hab with h | h
    · have : a < m := by rw [hm]; linarith
      exact mul_pos (sub_pos.mpr (sigmoid_strictMono this)) (by linarith)
    · have : m < a := by rw [hm]; linarith
      exact mul_pos_of_neg_of_neg (sub_neg.mpr (sigmoid_strictMono this)) (by linarith)
  nlinarith

/-- Two maximum-likelihood estimates have the same linear predictor (positive
weights), hence the same fitted probabilities, also for a rank-deficient
design. -/
theorem fit_eq_of_isMLE {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    {β b : κ → ℝ} (hβ : IsMLE w X y β) (hb : IsMLE w X y b) (i : ι) :
    fit X β i = fit X b i := by
  have hw' : ∀ i, 0 ≤ w i := fun i => (hw i).le
  have hs := score_of_isMLE hw' hβ
  have hsw : ∑ j, gradL w X y β j * (b j - β j)
      = ∑ i, w i * (y i - prob X β i) * (fit X b i - fit X β i) := by
    unfold gradL
    have : ∀ i, fit X b i - fit X β i = ∑ j, X i j * (b j - β j) := by
      intro i; unfold fit; rw [← sum_sub_distrib]
      exact sum_congr rfl fun j _ => by ring
    simp only [this, mul_sum, sum_mul]
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  have h0 : ∑ i, w i * (y i - prob X β i) * (fit X b i - fit X β i) = 0 := by
    rw [← hsw]; exact sum_eq_zero fun j _ => by rw [hs j, zero_mul]
  -- every term of nll b - nll β - (linear part) is non-negative and they add up to ≤ 0
  have hterm : ∀ i, 0 ≤ w i * (softplus (fit X b i) - softplus (fit X β i)
      - sigmoid (fit X β i) * (fit X b i - fit X β i)) := fun i =>
    mul_nonneg (hw' i) (by linarith [softplus_tangent (fit X β i) (fit X b i)])
  have hsum : ∑ i, w i * (softplus (fit X b i) - softplus (fit X β i)
      - sigmoid (fit X β i) * (fit X b i - fit X β i)) = nll w X y b - nll w X y β := by
    have : nll w X y b - nll w X y β
        = nll w X y b - nll w X y β
          + ∑ i, w i * (y i - prob X β i) * (fit X b i - fit X β i) := by rw [h0, add_zero]
    rw [this]
    unfold nll prob
    rw [← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun i _ => by ring
  have hle : nll w X y b - nll w X y β ≤ 0 := by linarith [hb β]
  have hz := (sum_eq_zero_iff_of_nonneg (fun i _ => hterm i)).mp
    (le_antisymm (hsum ▸ hle) (sum_nonneg fun i _ => hterm i)) i (mem_univ i)
  by_contra hne
  have := softplus_tangent_strict hne
  rcases mul_eq_zero.mp hz with h | h
  · exact absurd h (hw i).ne'
  · linarith

/-- **With independent columns and positive weights the maximum-likelihood
estimate is unique.** -/
theorem coef_unique {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ} (hX : ColIndep X)
    {y : ι → ℝ} {β b : κ → ℝ} (hβ : IsMLE w X y β) (hb : IsMLE w X y b) : β = b := by
  have h := hX (β - b) (fun i => by rw [fit_sub, fit_eq_of_isMLE hw hβ hb i, sub_self])
  exact sub_eq_zero.mp h

/-! ### Consequences of a zero score -/

/-- With an intercept (a column of ones) the weighted residuals `y - μ` add up
to zero: the weighted mean fitted probability is the weighted mean of `y`. -/
theorem sum_resid_eq_zero {w : ι → ℝ} {X : ι → κ → ℝ} {y : ι → ℝ} {β : κ → ℝ}
    (h : ∀ j, gradL w X y β j = 0) {j₀ : κ} (h1 : ∀ i, X i j₀ = 1) :
    ∑ i, w i * (y i - prob X β i) = 0 := by
  have := h j₀
  unfold gradL at this
  simpa [h1] using this

theorem sigmoid_log {o : ℝ} (ho : 0 < o) : sigmoid (Real.log o) = o / (1 + o) := by
  unfold sigmoid; rw [Real.exp_log ho]

/-- The logit of `μ` is the linear predictor whose probability is `μ`. -/
theorem sigmoid_logit {μ : ℝ} (h0 : 0 < μ) (h1 : μ < 1) :
    sigmoid (Real.log (μ / (1 - μ))) = μ := by
  have : 0 < 1 - μ := by linarith
  rw [sigmoid_log (div_pos h0 this)]
  field_simp
  ring

/-- **A recipe for exact examples.** If the fitted probabilities at `β` are
`μ` and the score equations `Σ i, w i * X i j * (y i - μ i) = 0` hold, `β` is
a maximum-likelihood estimate. -/
theorem isMLE_of_prob {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    {β : κ → ℝ} {μ : ι → ℝ} (hμ : ∀ i, prob X β i = μ i)
    (h : ∀ j, ∑ i, w i * X i j * (y i - μ i) = 0) : IsMLE w X y β :=
  isMLE_of_score hw fun j => by
    unfold gradL; simp only [hμ]; exact h j

/-! ### The null deviance -/

/-- The weighted mean of `y` (`mu0` in the C++ when there is an intercept). -/
def wmean {K : Type*} [Field K] (w y : ι → K) : K := (∑ i, w i * y i) / ∑ i, w i

/-- The null deviance: the deviance at one common probability `μ₀` (the
weighted mean of `y` with an intercept, `1/2` without). -/
noncomputable def nullDeviance (w y : ι → ℝ) (μ₀ : ℝ) : ℝ := deviance w y fun _ => μ₀

/-- The intercept-only design. -/
def ones : ι → Unit → ℝ := fun _ _ => 1

/-- **The intercept-only fit is the logit of the weighted mean of `y`**, so
the null deviance the code reports is the smallest deviance of a constant
probability. -/
theorem null_isMLE {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {y : ι → ℝ}
    (h0 : 0 < wmean w y) (h1 : wmean w y < 1) :
    IsMLE w ones y (fun _ => Real.log (wmean w y / (1 - wmean w y)))
      ∧ ∀ i, prob (ones : ι → Unit → ℝ)
          (fun _ => Real.log (wmean w y / (1 - wmean w y))) i = wmean w y := by
  have hp : ∀ i, prob (ones : ι → Unit → ℝ)
      (fun _ => Real.log (wmean w y / (1 - wmean w y))) i = wmean w y := by
    intro i
    unfold prob fit ones
    simp only [univ_unique, sum_singleton, one_mul]
    exact sigmoid_logit h0 h1
  refine ⟨isMLE_of_prob hw hp fun j => ?_, hp⟩
  have hW : (∑ i, w i) ≠ 0 := by
    intro h; unfold wmean at h0; rw [h, div_zero] at h0; exact lt_irrefl _ h0
  have : ∑ i, w i * (y i - wmean w y) = 0 := by
    simp only [mul_sub, sum_sub_distrib, ← sum_mul]
    unfold wmean
    field_simp
    ring
  simpa [ones] using this

/-- The null deviance equals the deviance of the intercept-only fit. -/
theorem nullDeviance_eq (w : ι → ℝ) {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1)
    {μ₀ : ℝ} (h0 : 0 < μ₀) (h1 : μ₀ < 1) :
    nullDeviance w y μ₀ = 2 * nll w ones y (fun _ : Unit => Real.log (μ₀ / (1 - μ₀))) := by
  rw [← deviance_eq w ones hy]
  unfold nullDeviance
  congr 1
  funext i
  unfold prob fit ones
  simp only [univ_unique, sum_singleton, one_mul]
  exact (sigmoid_logit h0 h1).symm

/-- **A model with an intercept never has a larger deviance than the null
model**: its minimum is at most the loss at any constant linear predictor. -/
theorem nll_le_null [DecidableEq κ] {w : ι → ℝ} {X : ι → κ → ℝ} {y : ι → ℝ} {β : κ → ℝ}
    (h : IsMLE w X y β) {j₀ : κ} (h1 : ∀ i, X i j₀ = 1) (c : Unit → ℝ) :
    nll w X y β ≤ nll w ones y c := by
  have e : nll w X y (Pi.single j₀ (c ())) = nll w ones y c := by
    unfold nll
    refine sum_congr rfl fun i _ => ?_
    have : fit X (Pi.single j₀ (c ())) i = fit ones c i := by
      simp [fit, ones, Pi.single_apply, h1]
    rw [this]
  rw [← e]
  exact h _

/-- At `β = 0` every fitted probability is `1/2`: the starting point of the
iteration, and the null model when there is no intercept. -/
theorem prob_zero (X : ι → κ → ℝ) (i : ι) : prob X 0 i = 1 / 2 := by
  unfold prob fit sigmoid; simp; norm_num

/-! ### Prediction -/

/-- `predict(type = "class")`: the probability exceeds a threshold `c` exactly
when the linear predictor exceeds the logit of `c`. -/
theorem lt_sigmoid_iff {c : ℝ} (h0 : 0 < c) (h1 : c < 1) (t : ℝ) :
    c < sigmoid t ↔ Real.log (c / (1 - c)) < t := by
  have hc : 0 < 1 - c := by linarith
  have he := Real.exp_pos t
  rw [Real.log_lt_iff_lt_exp (div_pos h0 hc), div_lt_iff₀ hc]
  unfold sigmoid
  rw [lt_div_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith

/-- With the default threshold `1/2`: class 1 exactly when the linear
predictor is positive. -/
theorem half_lt_prob_iff (X : ι → κ → ℝ) (β : κ → ℝ) (i : ι) :
    1 / 2 < prob X β i ↔ 0 < fit X β i := by
  unfold prob
  rw [lt_sigmoid_iff (by norm_num) (by norm_num)]
  norm_num

end RR.Logreg
