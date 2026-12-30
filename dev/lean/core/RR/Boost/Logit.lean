import RR.Boost.Score
import RR.Logreg.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# Boosted trees: the logistic loss

For `loss_function = "Logloss"` the response is 0 or 1, the model `F` is on
the log-odds scale and starts from 0, and the loss of a row is
`log(1 + exp F) - y F`. The code's gradient and curvature are

    g = y - p,   h = p (1 - p),   p = 1 / (1 + exp(-F))

(`gradient_rows`). They are the negative first and the second derivative of
the loss (`hasDerivAt_rowLoss`, `hasDerivAt_sigmoid`). A leaf moves by
`eta * G / (H + lam)`, one Newton step on the penalised second-order model
(`RR.Boost.newton_minimises`).

The curvature is at most 1/4 (`sigmoid_var_le`), so the loss lies below a
parabola (`softplus_upper_quarter`), which gives the change of the loss under
any move of the rows (`logLoss_upper`) and a condition under which the
code's step cannot increase the training loss: `eta * W ≤ 8 (H + lam)` in
every leaf, `W` being the leaf's weight (`logLoss_newton_le`). Without that
condition a Newton step on the logistic loss can overshoot; nothing in the
code guards against it.

`predict(type = "response")` is `1 / (1 + exp(-F))`, and `type = "class"` is
the second level exactly when `F > 0` (`half_lt_sigmoid_iff`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Boost

open Finset
open RR.Enet (sigmoid softplus sigmoid_pos sigmoid_lt_one)

/-- The probability as the code writes it. -/
theorem sigmoid_eq (t : ℝ) : sigmoid t = 1 / (1 + Real.exp (-t)) := by
  unfold sigmoid
  rw [Real.exp_neg]
  have := Real.exp_pos t
  field_simp
  ring

/-- At the starting value 0 the probability is 1/2, so the first tree has
gradients `y - 1/2` and curvatures `1/4`. -/
theorem sigmoid_zero : sigmoid 0 = 1 / 2 := by
  unfold sigmoid
  norm_num

/-- The gradient the code uses. -/
noncomputable def logGrad (F y : ℝ) : ℝ := y - sigmoid F

/-- The curvature the code uses. -/
noncomputable def logHess (F : ℝ) : ℝ := sigmoid F * (1 - sigmoid F)

theorem logGrad_zero (y : ℝ) : logGrad 0 y = y - 1 / 2 := by simp [logGrad, sigmoid_zero]

theorem logHess_zero : logHess 0 = 1 / 4 := by
  simp only [logHess, sigmoid_zero]; norm_num

theorem hasDerivAt_softplus (t : ℝ) : HasDerivAt softplus (sigmoid t) t := by
  have h1 : HasDerivAt (fun t => 1 + Real.exp t) (Real.exp t) t :=
    (Real.hasDerivAt_exp t).const_add 1
  have h2 := h1.log (by positivity)
  exact h2

/-- The derivative of the probability is the curvature. -/
theorem hasDerivAt_sigmoid (t : ℝ) : HasDerivAt sigmoid (logHess t) t := by
  have h1 : HasDerivAt (fun t => 1 + Real.exp t) (Real.exp t) t :=
    (Real.hasDerivAt_exp t).const_add 1
  have h2 := (Real.hasDerivAt_exp t).div h1 (by positivity)
  have e : (Real.exp t * (1 + Real.exp t) - Real.exp t * Real.exp t) / (1 + Real.exp t) ^ 2
      = logHess t := by
    unfold logHess sigmoid
    have := Real.exp_pos t
    field_simp
  rw [e] at h2
  exact h2

/-- The loss of a row, `log(1 + exp F) - y F`, has derivative `-(y - p)`:
the code's gradient is the negative gradient. -/
theorem hasDerivAt_rowLoss (y t : ℝ) :
    HasDerivAt (fun t => softplus t - y * t) (-(logGrad t y)) t := by
  have h := (hasDerivAt_softplus t).sub ((hasDerivAt_id t).const_mul y)
  have e : sigmoid t - y * 1 = -(logGrad t y) := by unfold logGrad; ring
  rw [e] at h
  exact h

/-- **The curvature is at most 1/4.** -/
theorem sigmoid_var_le (t : ℝ) : logHess t ≤ 1 / 4 := by
  unfold logHess
  nlinarith [sq_nonneg (sigmoid t - 1 / 2)]

theorem logHess_pos (t : ℝ) : 0 < logHess t :=
  mul_pos (sigmoid_pos t) (by linarith [sigmoid_lt_one t])

/-- The probability changes by at most a quarter of the change of `F`. -/
theorem sigmoid_sub_le_quarter {a b : ℝ} (hab : a ≤ b) : sigmoid b - sigmoid a ≤ (b - a) / 4 := by
  have hd : ∀ t, HasDerivAt (fun t => sigmoid t - t / 4) (logHess t - 1 / 4) t := fun t =>
    (hasDerivAt_sigmoid t).sub ((hasDerivAt_id t).div_const 4)
  have hanti : Antitone fun t => sigmoid t - t / 4 :=
    antitone_of_deriv_nonpos (fun t => (hd t).differentiableAt) fun t => by
      rw [(hd t).deriv]; linarith [sigmoid_var_le t]
  have := hanti hab
  simp only at this
  linarith

/-- **The logistic loss lies below its tangent plus `(b - a)² / 8`.** -/
theorem softplus_upper_quarter (a b : ℝ) :
    softplus b ≤ softplus a + sigmoid a * (b - a) + (b - a) ^ 2 / 8 := by
  set φ : ℝ → ℝ := fun t => softplus a + sigmoid a * (t - a) + (t - a) ^ 2 / 8 - softplus t with hφ
  have hd : ∀ t, HasDerivAt φ (sigmoid a + (t - a) / 4 - sigmoid t) t := by
    intro t
    have h1 : HasDerivAt (fun t => sigmoid a * (t - a)) (sigmoid a) t := by
      simpa using ((hasDerivAt_id t).sub_const a).const_mul (sigmoid a)
    have h2 : HasDerivAt (fun t => (t - a) ^ 2 / 8) ((t - a) / 4) t := by
      have h := (((hasDerivAt_id' t).sub_const a).pow 2).div_const 8
      refine h.congr_deriv ?_
      norm_num; ring
    have := ((h1.const_add (softplus a)).add h2).sub (hasDerivAt_softplus t)
    convert this using 1
  have hdiff : Differentiable ℝ φ := fun t => (hd t).differentiableAt
  have h0 : φ a = 0 := by simp [hφ]
  suffices h : 0 ≤ φ b by simp only [hφ] at h; linarith
  rcases le_total a b with hab | hab
  · have hmono : MonotoneOn φ (Set.Ici a) :=
      monotoneOn_of_deriv_nonneg (convex_Ici a) hdiff.continuous.continuousOn
        hdiff.differentiableOn fun t ht => by
          rw [interior_Ici, Set.mem_Ioi] at ht
          rw [(hd t).deriv]
          linarith [sigmoid_sub_le_quarter ht.le]
    have := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hab) hab
    linarith
  · have hanti : AntitoneOn φ (Set.Iic a) :=
      antitoneOn_of_deriv_nonpos (convex_Iic a) hdiff.continuous.continuousOn
        hdiff.differentiableOn fun t ht => by
          rw [interior_Iic, Set.mem_Iio] at ht
          rw [(hd t).deriv]
          linarith [sigmoid_sub_le_quarter ht.le]
    have := hanti (Set.mem_Iic.mpr hab) (Set.mem_Iic.mpr le_rfl) hab
    linarith

variable {ι : Type*} [Fintype ι] {Λ : Type*} [DecidableEq Λ]

/-- The weighted logistic loss of the training rows (the sum behind the
`Logloss` metric). -/
noncomputable def logLoss (w y F : ι → ℝ) : ℝ := ∑ i, w i * (softplus (F i) - y i * F i)

/-- **Moving the rows by `δ` changes the loss by at most
`-Σ w g δ + Σ w δ² / 8`.** -/
theorem logLoss_upper {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (y F δ : ι → ℝ) :
    logLoss w y (fun i => F i + δ i) ≤ logLoss w y F - ∑ i, w i * logGrad (F i) (y i) * δ i
      + ∑ i, w i * δ i ^ 2 / 8 := by
  unfold logLoss
  rw [← sum_sub_distrib, ← sum_add_distrib]
  refine sum_le_sum fun i _ => ?_
  have h := softplus_upper_quarter (F i) (F i + δ i)
  have := mul_le_mul_of_nonneg_left h (hw i)
  unfold logGrad
  nlinarith

/-- The same, leaf by leaf, when every row of a leaf moves by the same
amount `v l`: the loss changes by at most `Σ_l (-G v + W v² / 8)`. -/
theorem logLoss_upper_leaves {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (y F : ι → ℝ) (lf : ι → Λ)
    (v : Λ → ℝ) :
    logLoss w y (fun i => F i + v (lf i)) ≤ logLoss w y F
      - ∑ l ∈ univ.image lf, (leafSum lf (fun i => w i * logGrad (F i) (y i)) l * v l
          - leafSum lf w l * v l ^ 2 / 8) := by
  have h := logLoss_upper hw y F fun i => v (lf i)
  have e : ∑ i, w i * logGrad (F i) (y i) * v (lf i) - ∑ i, w i * v (lf i) ^ 2 / 8
      = ∑ l ∈ univ.image lf, (leafSum lf (fun i => w i * logGrad (F i) (y i)) l * v l
          - leafSum lf w l * v l ^ 2 / 8) := by
    rw [sum_fiber lf fun i l => w i * logGrad (F i) (y i) * v l,
      sum_fiber lf fun i l => w i * v l ^ 2 / 8, ← sum_sub_distrib]
    refine sum_congr rfl fun l _ => ?_
    unfold leafSum
    rw [sum_mul, sum_mul, sum_div]
    congr 1 <;> exact sum_congr rfl fun i _ => by split_ifs <;> ring
  linarith

/-- **The code's step does not increase the training loss when
`eta * W ≤ 8 (H + lam)` in every leaf** (`W` the weight of the leaf, `H` its
sum of weighted curvatures). The loss then falls by at least
`Σ_l eta G² / (H + lam) * (1 - eta W / (8 (H + lam)))`. -/
theorem logLoss_newton_le {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (y F : ι → ℝ) (lf : ι → Λ)
    {lam eta : ℝ} (hl : 0 < lam) (h0 : 0 ≤ eta)
    (hstep : ∀ i, eta * leafSum lf w (lf i)
      ≤ 8 * (leafSum lf (fun i => w i * logHess (F i)) (lf i) + lam)) :
    logLoss w y (fun i => F i + eta * newton lam lf w (fun i => logGrad (F i) (y i))
        (fun i => logHess (F i)) (lf i)) ≤ logLoss w y F := by
  have h := logLoss_upper_leaves hw y F lf fun l =>
    eta * newton lam lf w (fun i => logGrad (F i) (y i)) (fun i => logHess (F i)) l
  have hnn : 0 ≤ ∑ l ∈ univ.image lf, (leafSum lf (fun i => w i * logGrad (F i) (y i)) l
      * (eta * newton lam lf w (fun i => logGrad (F i) (y i)) (fun i => logHess (F i)) l)
      - leafSum lf w l
        * (eta * newton lam lf w (fun i => logGrad (F i) (y i)) (fun i => logHess (F i)) l) ^ 2
        / 8) := by
    refine sum_nonneg fun l hl' => ?_
    obtain ⟨i, -, rfl⟩ := mem_image.mp hl'
    have hs := hstep i
    unfold newton
    set G := leafSum lf (fun i => w i * logGrad (F i) (y i)) (lf i)
    set W := leafSum lf w (lf i)
    have hH : 0 ≤ leafSum lf (fun i => w i * logHess (F i)) (lf i) :=
      leafSum_nonneg lf (fun i => mul_nonneg (hw i) (logHess_pos (F i)).le) _
    set H := leafSum lf (fun i => w i * logHess (F i)) (lf i)
    have hD : 0 < H + lam := by linarith
    have e : G * (eta * (G / (H + lam))) - W * (eta * (G / (H + lam))) ^ 2 / 8
        = eta * G ^ 2 / (H + lam) ^ 2 * ((8 * (H + lam) - eta * W) / 8) := by
      field_simp
    rw [e]
    exact mul_nonneg (div_nonneg (mul_nonneg h0 (sq_nonneg _)) (sq_nonneg _))
      (div_nonneg (by linarith) (by norm_num))
  linarith

/-- The predicted class is the second level exactly when the model's value
is positive (`p > 0.5`). -/
theorem half_lt_sigmoid_iff (t : ℝ) : 1 / 2 < sigmoid t ↔ 0 < t := by
  have := RR.Logreg.lt_sigmoid_iff (c := 1 / 2) (by norm_num) (by norm_num) t
  rw [this]
  norm_num

end RR.Boost
