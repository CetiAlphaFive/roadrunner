import RR.Prelude

/-!
# BART: one leaf

A leaf of one tree holds rows `i ∈ s` with weights `w i` and partial
residuals `r i` (the response minus the fit of all the other trees). The
model for the leaf is `r i ~ N(mu, s2 / w i)` with prior `mu ~ N(0, tau)`;
`s2` is the current residual variance and `tau` the prior variance of a leaf
value. The sampler needs two things from it, and both come from one identity
(`complete_square`):

* the conditional distribution of the leaf value, normal with mean `muMean`
  and variance `muVar` (`bart_draw_mu` in src/bart.cpp), and
* the likelihood of the leaf with the value integrated out, `marg`
  (`bart_logm` is its logarithm with the factors common to all trees
  dropped).

Everything up to the square root and the exponential is stated over an
arbitrary field, so it runs on the rationals: a Gaussian quantity is written
as (rational prefactor) and (rational exponent).

* `sw`, `sr`, `srr`: the leaf's sums of `w`, `w r` and `w r²`.
* `quad`: `Σ w (r - mu)² / s2 + mu² / tau`, minus twice the log of the joint
  density of the residuals and the leaf value, up to a constant.
* `muMean = tau sr / (s2 + tau sw)`, `muVar = s2 tau / (s2 + tau sw)`.
* `mlPre = s2 / (s2 + tau sw)` and `mlExp = tau sr² / (2 s2 (s2 + tau sw))`:
  the marginal likelihood is `sqrt mlPre * exp mlExp` times factors that do
  not depend on how rows are grouped into leaves.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset

section field

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*}

/-- Weight sum of a leaf (`sw`; the row count without weights). -/
def sw (w : ι → K) (s : Finset ι) : K := ∑ i ∈ s, w i

/-- Weighted residual sum of a leaf (`sr`). -/
def sr (w r : ι → K) (s : Finset ι) : K := ∑ i ∈ s, w i * r i

/-- Weighted sum of squared residuals of a leaf. -/
def srr (w r : ι → K) (s : Finset ι) : K := ∑ i ∈ s, w i * r i ^ 2

/-- Minus twice the exponent of (likelihood of the leaf) x (prior of its
value) at the value `mu`. -/
def quad (s2 tau : K) (w r : ι → K) (s : Finset ι) (mu : K) : K :=
  (∑ i ∈ s, w i * (r i - mu) ^ 2) / s2 + mu ^ 2 / tau

/-- Mean of the conditional distribution of a leaf value:
`tau * sr / (s2 + tau * sw)` (`bart_draw_mu`). -/
def muMean (s2 tau sw sr : K) : K := tau * sr / (s2 + tau * sw)

/-- Variance of the conditional distribution of a leaf value:
`s2 * tau / (s2 + tau * sw)` (`bart_draw_mu`). -/
def muVar (s2 tau sw : K) : K := s2 * tau / (s2 + tau * sw)

/-- The square of the prefactor of the marginal likelihood of a leaf. -/
def mlPre (s2 tau sw : K) : K := s2 / (s2 + tau * sw)

/-- The exponent of the marginal likelihood of a leaf
(`0.5 * tau * sr * sr / (s2 * d)` in `bart_logm`). -/
def mlExp (s2 tau sw sr : K) : K := tau * sr ^ 2 / (2 * s2 * (s2 + tau * sw))

theorem sum_sq_sub (w r : ι → K) (s : Finset ι) (mu : K) :
    ∑ i ∈ s, w i * (r i - mu) ^ 2 = srr w r s - 2 * mu * sr w r s + mu ^ 2 * sw w s := by
  unfold srr sr sw
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun i _ => ?_
  ring

/-- The textbook form of the conditional variance: the precisions add. -/
theorem muVar_eq_inv_precision {s2 tau : K} (hs : s2 ≠ 0) (ht : tau ≠ 0) (sw : K)
    (hd : s2 + tau * sw ≠ 0) : muVar s2 tau sw = 1 / (sw / s2 + 1 / tau) := by
  unfold muVar
  have : sw / s2 + 1 / tau = (s2 + tau * sw) / (s2 * tau) := by field_simp; ring
  rw [this, one_div_div]

/-- The textbook form of the conditional mean: `(sr / s2) / (sw / s2 + 1 / tau)`. -/
theorem muMean_eq_precision_form {s2 tau : K} (hs : s2 ≠ 0) (ht : tau ≠ 0) (sw sr : K)
    (hd : s2 + tau * sw ≠ 0) : muMean s2 tau sw sr = (sr / s2) / (sw / s2 + 1 / tau) := by
  unfold muMean
  have : sw / s2 + 1 / tau = (s2 + tau * sw) / (s2 * tau) := by field_simp; ring
  rw [this]
  field_simp

/-- The conditional mean shrinks the leaf's weighted mean residual towards 0. -/
theorem muMean_eq_shrunk_mean {s2 tau : K} (sw sr : K) (hw : sw ≠ 0)
    (hd : s2 + tau * sw ≠ 0) :
    muMean s2 tau sw sr = (tau * sw / (s2 + tau * sw)) * (sr / sw) := by
  unfold muMean; field_simp

/-- **Completing the square.** For every value `mu` of the leaf,
`Σ w (r - mu)² / s2 + mu² / tau
   = (mu - muMean)² / muVar + Σ w r² / s2 - 2 mlExp`,
constant included. -/
theorem complete_square {s2 tau : K} (hs : s2 ≠ 0) (ht : tau ≠ 0) (w r : ι → K)
    (s : Finset ι) (hd : s2 + tau * sw w s ≠ 0) (mu : K) :
    quad s2 tau w r s mu
      = (mu - muMean s2 tau (sw w s) (sr w r s)) ^ 2 / muVar s2 tau (sw w s)
        + srr w r s / s2 - 2 * mlExp s2 tau (sw w s) (sr w r s) := by
  unfold quad muMean muVar mlExp
  rw [sum_sq_sub]
  generalize sw w s = W at hd ⊢
  generalize sr w r s = B
  generalize srr w r s = A
  obtain ⟨d, hdd⟩ : ∃ d, d = s2 + tau * W := ⟨_, rfl⟩
  rw [← hdd] at hd ⊢
  field_simp
  rw [hdd]
  ring

/-- The conditional mean is where the joint density is largest. -/
theorem quad_min {s2 tau : K} (hs : 0 < s2) (ht : 0 < tau) (w r : ι → K)
    (s : Finset ι) (hw : 0 ≤ sw w s) (mu : K) :
    quad s2 tau w r s (muMean s2 tau (sw w s) (sr w r s)) ≤ quad s2 tau w r s mu := by
  have hd : 0 < s2 + tau * sw w s := by positivity
  rw [complete_square hs.ne' ht.ne' w r s hd.ne', complete_square hs.ne' ht.ne' w r s hd.ne']
  have hv : 0 < muVar s2 tau (sw w s) := by unfold muVar; positivity
  have : 0 ≤ (mu - muMean s2 tau (sw w s) (sr w r s)) ^ 2 / muVar s2 tau (sw w s) := by
    positivity
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_div,
    zero_add]
  linarith

/-- The prefactor of the marginal likelihood is the ratio of the conditional
variance to the prior variance (the ratio of the two normalising constants,
squared). -/
theorem mlPre_eq {s2 tau : K} (ht : tau ≠ 0) (sw : K) (hd : s2 + tau * sw ≠ 0) :
    mlPre s2 tau sw = muVar s2 tau sw / tau := by
  unfold mlPre muVar; field_simp

/-- The exponent of the marginal likelihood is half the squared conditional
mean over the conditional variance. -/
theorem mlExp_eq {s2 tau : K} (hs : s2 ≠ 0) (ht : tau ≠ 0) (sw sr : K)
    (hd : s2 + tau * sw ≠ 0) :
    mlExp s2 tau sw sr = muMean s2 tau sw sr ^ 2 / (2 * muVar s2 tau sw) := by
  unfold mlExp muMean muVar; field_simp

theorem mlPre_pos {s2 tau sw : K} (hs : 0 < s2) (ht : 0 < tau) (hw : 0 ≤ sw) :
    0 < mlPre s2 tau sw := by unfold mlPre; positivity

theorem mlPre_le_one {s2 tau sw : K} (hs : 0 < s2) (ht : 0 < tau) (hw : 0 ≤ sw) :
    mlPre s2 tau sw ≤ 1 := by
  unfold mlPre
  rw [div_le_one (by positivity)]
  nlinarith [mul_nonneg ht.le hw]

theorem mlExp_nonneg {s2 tau sw : K} (hs : 0 < s2) (ht : 0 < tau) (hw : 0 ≤ sw) (sr : K) :
    0 ≤ mlExp s2 tau sw sr := by unfold mlExp; positivity

/-- An empty leaf has marginal likelihood 1 and its value is drawn from the
prior. -/
theorem empty_leaf {s2 tau : K} (hs : s2 ≠ 0) :
    mlPre s2 tau 0 = 1 ∧ mlExp s2 tau 0 0 = 0 ∧ muMean s2 tau 0 0 = 0
      ∧ muVar s2 tau 0 = tau := by
  unfold mlPre mlExp muMean muVar
  simp [hs]

/-! ### Sums over the two children of a node -/

theorem sw_union [DecidableEq ι] (w : ι → K) {a b : Finset ι} (h : Disjoint a b) :
    sw w (a ∪ b) = sw w a + sw w b := sum_union h

theorem sr_union [DecidableEq ι] (w r : ι → K) {a b : Finset ι} (h : Disjoint a b) :
    sr w r (a ∪ b) = sr w r a + sr w r b := sum_union h

theorem srr_union [DecidableEq ι] (w r : ι → K) {a b : Finset ι} (h : Disjoint a b) :
    srr w r (a ∪ b) = srr w r a + srr w r b := sum_union h

/-- The rational part of the log marginal-likelihood ratio of "split into
left and right" against "one leaf". -/
def splitExp (s2 tau swL srL swR srR : K) : K :=
  mlExp s2 tau swL srL + mlExp s2 tau swR srR - mlExp s2 tau (swL + swR) (srL + srR)

/-- The number whose square root is the prefactor of that ratio. -/
def splitPre (s2 tau swL swR : K) : K :=
  mlPre s2 tau swL * mlPre s2 tau swR / mlPre s2 tau (swL + swR)

/-- The exponent of the split ratio in the form the scored sampler computes
for a cut (`run_ex` in `BartCuts::score`):
`half * (rl² dr + rr² dl) / (dl dr)` with `half = tau / (2 s2)`, the two
children only. -/
theorem cut_exponent {s2 tau : K} (hs : s2 ≠ 0) (swL srL swR srR : K)
    (hl : s2 + tau * swL ≠ 0) (hr : s2 + tau * swR ≠ 0) :
    mlExp s2 tau swL srL + mlExp s2 tau swR srR
      = (1 / 2 * tau / s2) * (srL ^ 2 * (s2 + tau * swR) + srR ^ 2 * (s2 + tau * swL))
          * (1 / ((s2 + tau * swL) * (s2 + tau * swR))) := by
  unfold mlExp; field_simp

/-- A cut that sends no row to one side gains nothing in the exponent. -/
theorem splitExp_empty_child {s2 tau : K} (hs : s2 ≠ 0) (swL srL : K) :
    splitExp s2 tau swL srL 0 0 = 0 := by
  unfold splitExp mlExp; simp

end field

/-! ### The Gaussian forms (real numbers) -/

section real

variable {ι : Type*}

open Real

/-- Density of the normal distribution with mean `m` and variance `v`. -/
noncomputable def normalPdf (m v x : ℝ) : ℝ :=
  (Real.sqrt (2 * π * v))⁻¹ * Real.exp (-(x - m) ^ 2 / (2 * v))

/-- Marginal likelihood of a leaf, the factors common to all groupings of
the rows dropped: `sqrt(s2 / d) * exp(tau sr² / (2 s2 d))`, `d = s2 + tau sw`. -/
noncomputable def marg (s2 tau sw sr : ℝ) : ℝ :=
  Real.sqrt (mlPre s2 tau sw) * Real.exp (mlExp s2 tau sw sr)

/-- `bart_logm` of src/bart.cpp:
`0.5 * log(s2 / d) + 0.5 * tau * sr * sr / (s2 * d)` with `d = s2 + tau * sw`. -/
noncomputable def logm (sw sr s2 tau : ℝ) : ℝ :=
  0.5 * Real.log (s2 / (s2 + tau * sw)) + 0.5 * tau * sr * sr / (s2 * (s2 + tau * sw))

theorem marg_pos {s2 tau sw : ℝ} (hs : 0 < s2) (ht : 0 < tau) (hw : 0 ≤ sw) (sr : ℝ) :
    0 < marg s2 tau sw sr := by
  unfold marg
  have := mlPre_pos hs ht hw
  positivity

/-- **The code's `bart_logm` is the logarithm of `marg`.** -/
theorem logm_eq_log_marg {s2 tau sw : ℝ} (hs : 0 < s2) (ht : 0 < tau) (hw : 0 ≤ sw)
    (sr : ℝ) : logm sw sr s2 tau = Real.log (marg s2 tau sw sr) := by
  unfold logm marg
  have hp := mlPre_pos hs ht hw
  rw [Real.log_mul (Real.sqrt_pos.mpr hp).ne' (Real.exp_pos _).ne', Real.log_sqrt hp.le,
    Real.log_exp]
  unfold mlPre mlExp
  have hd : s2 + tau * sw ≠ 0 := by positivity
  field_simp
  ring

/-- The joint density of the residuals of a leaf and its value. -/
noncomputable def jointPdf (s2 tau : ℝ) (w r : ι → ℝ) (s : Finset ι) (mu : ℝ) : ℝ :=
  (∏ i ∈ s, normalPdf mu (s2 / w i) (r i)) * normalPdf 0 tau mu

/-- The part of the likelihood of a set of rows that does not depend on how
the rows are grouped into leaves: the normalising constants and
`exp(-Σ w r² / (2 s2))`. -/
noncomputable def common (s2 : ℝ) (w r : ι → ℝ) (s : Finset ι) : ℝ :=
  (∏ i ∈ s, (Real.sqrt (2 * π * (s2 / w i)))⁻¹) * Real.exp (-(srr w r s) / (2 * s2))

/-- The whole marginal likelihood of a leaf. -/
noncomputable def fullMarg (s2 tau : ℝ) (w r : ι → ℝ) (s : Finset ι) : ℝ :=
  common s2 w r s * marg s2 tau (sw w s) (sr w r s)

/-- **Leaf conjugacy.** The joint density of the residuals and the leaf
value factors, for every value `mu`, into the marginal likelihood of the
leaf and the normal density with mean `muMean` and variance `muVar`. The
second factor integrates to one over `mu`, so `fullMarg` is the likelihood
with the leaf value integrated out and the conditional distribution of the
value is `N(muMean, muVar)`. (The Gaussian integral itself is not formalised;
this identity is all the sampler's algebra uses.) -/
theorem joint_eq_marg_mul_posterior {s2 tau : ℝ} (hs : 0 < s2) (ht : 0 < tau)
    (w r : ι → ℝ) (s : Finset ι) (hw : ∀ i ∈ s, 0 < w i) (mu : ℝ) :
    jointPdf s2 tau w r s mu
      = fullMarg s2 tau w r s
        * normalPdf (muMean s2 tau (sw w s) (sr w r s)) (muVar s2 tau (sw w s)) mu := by
  have hsw : 0 ≤ sw w s := sum_nonneg fun i hi => (hw i hi).le
  have hd : 0 < s2 + tau * sw w s := by positivity
  have hv : 0 < muVar s2 tau (sw w s) := by unfold muVar; positivity
  have hpre : 0 < mlPre s2 tau (sw w s) := mlPre_pos hs ht hsw
  unfold jointPdf fullMarg common marg
  -- the product of the densities
  have hprod : ∏ i ∈ s, normalPdf mu (s2 / w i) (r i)
      = (∏ i ∈ s, (Real.sqrt (2 * π * (s2 / w i)))⁻¹)
        * Real.exp (-(∑ i ∈ s, w i * (r i - mu) ^ 2) / (2 * s2)) := by
    unfold normalPdf
    rw [prod_mul_distrib, ← Real.exp_sum]
    congr 2
    rw [neg_div, sum_div, ← sum_neg_distrib]
    refine sum_congr rfl fun i hi => ?_
    have := (hw i hi).ne'
    field_simp
  rw [hprod]
  -- the prefactors: sqrt(2 pi v) = sqrt(mlPre) * sqrt(2 pi tau)
  have hsq : Real.sqrt (2 * π * muVar s2 tau (sw w s))
      = Real.sqrt (mlPre s2 tau (sw w s)) * Real.sqrt (2 * π * tau) := by
    rw [← Real.sqrt_mul hpre.le]
    congr 1
    rw [mlPre_eq ht.ne' _ hd.ne']
    field_simp
  have hsq0 : Real.sqrt (mlPre s2 tau (sw w s)) ≠ 0 := (Real.sqrt_pos.mpr hpre).ne'
  have h2 : Real.sqrt (2 * π * tau) ≠ 0 := (Real.sqrt_pos.mpr (by positivity)).ne'
  -- the exponents
  have hq := complete_square hs.ne' ht.ne' w r s hd.ne' mu
  unfold quad at hq
  have hexp : -(∑ i ∈ s, w i * (r i - mu) ^ 2) / (2 * s2) + -(mu - 0) ^ 2 / (2 * tau)
      = -(srr w r s) / (2 * s2) + mlExp s2 tau (sw w s) (sr w r s)
        + -(mu - muMean s2 tau (sw w s) (sr w r s)) ^ 2 / (2 * muVar s2 tau (sw w s)) := by
    have e1 : -(∑ i ∈ s, w i * (r i - mu) ^ 2) / (2 * s2) + -(mu - 0) ^ 2 / (2 * tau)
        = -((∑ i ∈ s, w i * (r i - mu) ^ 2) / s2 + mu ^ 2 / tau) / 2 := by
      field_simp; ring
    rw [e1, hq]
    field_simp
    ring
  unfold normalPdf
  rw [hsq]
  rw [mul_inv]
  calc (∏ i ∈ s, (Real.sqrt (2 * π * (s2 / w i)))⁻¹)
          * Real.exp (-(∑ i ∈ s, w i * (r i - mu) ^ 2) / (2 * s2))
          * ((Real.sqrt (2 * π * tau))⁻¹ * Real.exp (-(mu - 0) ^ 2 / (2 * tau)))
      = (∏ i ∈ s, (Real.sqrt (2 * π * (s2 / w i)))⁻¹) * (Real.sqrt (2 * π * tau))⁻¹
          * (Real.exp (-(∑ i ∈ s, w i * (r i - mu) ^ 2) / (2 * s2))
              * Real.exp (-(mu - 0) ^ 2 / (2 * tau))) := by ring
    _ = (∏ i ∈ s, (Real.sqrt (2 * π * (s2 / w i)))⁻¹) * (Real.sqrt (2 * π * tau))⁻¹
          * (Real.exp (-(srr w r s) / (2 * s2)) * Real.exp (mlExp s2 tau (sw w s) (sr w r s))
              * Real.exp (-(mu - muMean s2 tau (sw w s) (sr w r s)) ^ 2
                  / (2 * muVar s2 tau (sw w s)))) := by
        rw [← Real.exp_add, hexp, Real.exp_add, Real.exp_add]
    _ = _ := by
        field_simp

/-- The common factor of two disjoint sets of rows multiplies. -/
theorem common_union [DecidableEq ι] (s2 : ℝ) (w r : ι → ℝ) {a b : Finset ι}
    (h : Disjoint a b) : common s2 w r (a ∪ b) = common s2 w r a * common s2 w r b := by
  unfold common
  rw [prod_union h, srr_union w r h, neg_add, add_div, Real.exp_add]
  ring

/-- **The terms dropped by `bart_logm` cancel between a leaf and its two
children**: the ratio of whole marginal likelihoods of "split" against "one
leaf" is the ratio of the `marg`s. (The normalising constants and
`Σ w r²` are sums over rows, whatever the grouping.) -/
theorem fullMarg_split [DecidableEq ι] {s2 tau : ℝ} (hs : 0 < s2) (w r : ι → ℝ)
    {a b : Finset ι} (h : Disjoint a b) (hw : ∀ i ∈ a ∪ b, 0 < w i) :
    fullMarg s2 tau w r a * fullMarg s2 tau w r b / fullMarg s2 tau w r (a ∪ b)
      = marg s2 tau (sw w a) (sr w r a) * marg s2 tau (sw w b) (sr w r b)
        / marg s2 tau (sw w a + sw w b) (sr w r a + sr w r b) := by
  unfold fullMarg
  rw [common_union s2 w r h, sw_union w h, sr_union w r h]
  have ha : common s2 w r a ≠ 0 := by
    unfold common
    refine mul_ne_zero (prod_ne_zero_iff.mpr fun i hi => ?_) (Real.exp_pos _).ne'
    have := hw i (mem_union_left _ hi)
    exact inv_ne_zero (Real.sqrt_pos.mpr (by positivity)).ne'
  have hb : common s2 w r b ≠ 0 := by
    unfold common
    refine mul_ne_zero (prod_ne_zero_iff.mpr fun i hi => ?_) (Real.exp_pos _).ne'
    have := hw i (mem_union_right _ hi)
    exact inv_ne_zero (Real.sqrt_pos.mpr (by positivity)).ne'
  rw [mul_mul_mul_comm, mul_div_mul_left _ _ (mul_ne_zero ha hb)]

/-- **The likelihood part of the code's acceptance ratio for a grow move**:
`logm(left) + logm(right) - logm(leaf)` is the log of the ratio of marginal
likelihoods, and splits into half the log of a rational number and a
rational number. -/
theorem log_split_ratio {s2 tau swL swR : ℝ} (hs : 0 < s2) (ht : 0 < tau) (hl : 0 ≤ swL)
    (hr : 0 ≤ swR) (srL srR : ℝ) :
    logm swL srL s2 tau + logm swR srR s2 tau - logm (swL + swR) (srL + srR) s2 tau
      = Real.log (marg s2 tau swL srL * marg s2 tau swR srR
          / marg s2 tau (swL + swR) (srL + srR))
      ∧ logm swL srL s2 tau + logm swR srR s2 tau - logm (swL + swR) (srL + srR) s2 tau
      = 1 / 2 * Real.log (splitPre s2 tau swL swR) + splitExp s2 tau swL srL swR srR := by
  have hlr : 0 ≤ swL + swR := add_nonneg hl hr
  have mL := marg_pos hs ht hl srL
  have mR := marg_pos hs ht hr srR
  have mP := marg_pos hs ht hlr (srL + srR)
  have pL := mlPre_pos hs ht hl
  have pR := mlPre_pos hs ht hr
  have pP := mlPre_pos hs ht hlr
  constructor
  · rw [Real.log_div (mul_pos mL mR).ne' mP.ne', Real.log_mul mL.ne' mR.ne',
      logm_eq_log_marg hs ht hl, logm_eq_log_marg hs ht hr, logm_eq_log_marg hs ht hlr]
  · unfold splitPre splitExp
    rw [Real.log_div (mul_pos pL pR).ne' pP.ne', Real.log_mul pL.ne' pR.ne']
    unfold logm mlPre mlExp
    have h1 : s2 + tau * swL ≠ 0 := by positivity
    have h2 : s2 + tau * swR ≠ 0 := by positivity
    have h3 : s2 + tau * (swL + swR) ≠ 0 := by positivity
    field_simp
    ring

/-- **The weight the scored sampler gives a cut** (`BartCuts::score`:
`run_wt = s2 * sqrt(1 / (dl dr))` times `exp(run_ex)`) **is the product of the
marginal likelihoods of the two children.** -/
theorem cut_weight_eq {s2 tau swL swR : ℝ} (hs : 0 < s2) (ht : 0 < tau) (hl : 0 ≤ swL)
    (hr : 0 ≤ swR) (srL srR : ℝ) :
    s2 * Real.sqrt (1 / ((s2 + tau * swL) * (s2 + tau * swR)))
        * Real.exp ((1 / 2 * tau / s2)
            * (srL ^ 2 * (s2 + tau * swR) + srR ^ 2 * (s2 + tau * swL))
            * (1 / ((s2 + tau * swL) * (s2 + tau * swR))))
      = marg s2 tau swL srL * marg s2 tau swR srR := by
  have h1 : 0 < s2 + tau * swL := by positivity
  have h2 : 0 < s2 + tau * swR := by positivity
  unfold marg
  rw [← cut_exponent hs.ne' swL srL swR srR h1.ne' h2.ne', Real.exp_add]
  have : s2 * Real.sqrt (1 / ((s2 + tau * swL) * (s2 + tau * swR)))
      = Real.sqrt (mlPre s2 tau swL) * Real.sqrt (mlPre s2 tau swR) := by
    rw [← Real.sqrt_mul (mlPre_pos hs ht hl).le]
    nth_rewrite 1 [← Real.sqrt_sq hs.le]
    rw [← Real.sqrt_mul (by positivity)]
    congr 1
    unfold mlPre
    field_simp
  rw [this]
  ring

end real

end RR.Bart
