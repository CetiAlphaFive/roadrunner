import RR.Logreg
import RR.Bgam.Fit

/-!
# The binomial family of `bgam()`

The response is coded 0/1 and the model `F` is the log-odds (not half the
log-odds, as in mboost); probabilities are `sigmoid F = 1 / (1 + exp(-F))`.
The loss is the weighted negative log-likelihood
`logLoss w y F = Σ w (log(1 + exp F) - y F)` of `RR/Boost/Logit.lean`; the
deviance the code reports is twice that (`deviance_eq_logLoss`).

In each step the base-learners are fitted, by the same penalised weighted
least squares as for the gaussian family, to the pseudo-residuals
`binResid y F = 4 (y - sigmoid F)`: the gradient of the log-likelihood divided
by the bound `1/4` on its curvature. Because the curvature never exceeds
`1/4`, the loss lies below a parabola, and the step cannot increase it:

* `logLoss_step`: after `F += nu * B β` the loss is at most
  `logLoss - nu/4 * ((1 - nu/2) β'Gβ + lam β'Pβ)`;
* `logLoss_step_le`: so it does not increase for `0 ≤ nu ≤ 2`, whichever
  base-learner is chosen.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset Matrix
open RR.Ols (fit gram xty)
open RR.Krls (PSD)
open RR.Enet (sigmoid softplus)
open RR.Boost (logLoss logGrad logLoss_upper)

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The binomial pseudo-residuals `u = 4 (y - mu)`. -/
noncomputable def binResid (y Fv : ι → ℝ) (i : ι) : ℝ := 4 * (y i - sigmoid (Fv i))

/-- **Bound on the binomial loss after one step**, for the base-learner fit
`β` to the pseudo-residuals and any step length `nu`. -/
theorem logLoss_step {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → ℝ} {P : Matrix κ κ ℝ}
    {y Fv : ι → ℝ} {lam : ℝ} {β : κ → ℝ} (h : NormalP w B P (binResid y Fv) lam β) (nu : ℝ) :
    logLoss w y (fun i => Fv i + nu * fit B β i)
      ≤ logLoss w y Fv - nu / 4 * ((1 - nu / 2) * quad (gram w B) β + lam * quad P β) := by
  have hu := logLoss_upper hw y Fv (fun i => nu * fit B β i)
  have h1 : ∑ i, w i * logGrad (Fv i) (y i) * (nu * fit B β i)
      = nu / 4 * (β ⬝ᵥ xty w B (binResid y Fv)) := by
    rw [dot_xty, mul_sum]
    exact sum_congr rfl fun i _ => by unfold logGrad binResid; ring
  have h2 : ∑ i, w i * (nu * fit B β i) ^ 2 / 8 = nu ^ 2 / 8 * quad (gram w B) β := by
    rw [quad_gram, mul_sum]
    exact sum_congr rfl fun i _ => by ring
  rw [h1, h2, normalP_dot h] at hu
  have e : logLoss w y Fv - nu / 4 * (quad (gram w B) β + lam * quad P β)
        + nu ^ 2 / 8 * quad (gram w B) β
      = logLoss w y Fv - nu / 4 * ((1 - nu / 2) * quad (gram w B) β + lam * quad P β) := by
    ring
  linarith

/-- **A binomial boosting step never increases the weighted negative
log-likelihood** for `0 ≤ nu ≤ 2` (the code requires `0 < nu ≤ 1`). -/
theorem logLoss_step_le {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → ℝ} {P : Matrix κ κ ℝ}
    (hP : PSD P) {y Fv : ι → ℝ} {lam : ℝ} (hl : 0 ≤ lam) {β : κ → ℝ}
    (h : NormalP w B P (binResid y Fv) lam β) {nu : ℝ} (h0 : 0 ≤ nu) (h2 : nu ≤ 2) :
    logLoss w y (fun i => Fv i + nu * fit B β i) ≤ logLoss w y Fv := by
  have hs := logLoss_step hw h nu
  have h1 : 0 ≤ (1 - nu / 2) * quad (gram w B) β :=
    mul_nonneg (by linarith) (quad_gram_nonneg hw B β)
  have h3 : 0 ≤ lam * quad P β := mul_nonneg hl (hP.2 β)
  have h4 : 0 ≤ nu / 4 * ((1 - nu / 2) * quad (gram w B) β + lam * quad P β) :=
    mul_nonneg (by linarith) (by linarith)
  linarith

/-- For a 0/1 response the deviance at the fitted probabilities is twice the
loss. -/
theorem deviance_eq_logLoss (w : ι → ℝ) {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1)
    (Fv : ι → ℝ) : RR.Logreg.deviance w y (fun i => sigmoid (Fv i)) = 2 * logLoss w y Fv := by
  unfold RR.Logreg.deviance logLoss
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by rw [RR.Logreg.unitDev_sigmoid (hy i)]; ring

end RR.Bgam
