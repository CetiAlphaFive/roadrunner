import RR.Svm.Classify
import RR.Enet.Logistic

/-!
# Class probabilities for a two-class machine (Platt scaling)

`svm(probability = TRUE)` turns the decision value `f` of a two-class machine
into a probability of the first class,

  `P(first class | f) = sigmoid (a * f + b)`,

where the slope `a` and the intercept `b` minimise the weighted cross-entropy
between these probabilities and Platt's targets on decision values that were
computed for rows the machine did not see (Platt 2000; Lin, Lin and Weng
2007). LIBSVM writes the same curve as `1 / (1 + exp (A f + B))`, with
`A = -a` and `B = -b` (`plattP_libsvm`).

* `plattP_pos`, `plattP_lt_one`: the probability is strictly between 0 and 1.
* `plattP_mono`, `plattP_lt`: with a non-negative (positive) slope the
  probability does not fall (rises) with the decision value, so the order of
  the rows is kept.
* `plattP_gt_half_iff`: the probability is above one half exactly where
  `a * f + b > 0`.
* `tPos_mem`, `tNeg_mem`: Platt's targets lie strictly inside (0, 1), on the
  right side of one half.
* `plattLoss_eq_crossEntropy`: the form the code sums, `softplus z - t z`, is
  the cross-entropy.
* `plattLoss_eq_nll`: the loss is the logistic-regression loss of
  `RR.Enet` with one predictor and an intercept.
* `platt_isMin_of_stationary`: **where both derivatives vanish, the loss is
  at its global minimum** (non-negative weights). The Newton iteration of the
  code stops when both derivatives are small.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset
open RR.Enet (sigmoid softplus sigmoid_pos sigmoid_lt_one)

/-- The probability of the first class at decision value `f`. -/
noncomputable def plattP (a b f : ℝ) : ℝ := sigmoid (a * f + b)

theorem plattP_pos (a b f : ℝ) : 0 < plattP a b f := sigmoid_pos _

theorem plattP_lt_one (a b f : ℝ) : plattP a b f < 1 := sigmoid_lt_one _

theorem sigmoid_eq_one_sub (t : ℝ) : sigmoid t = 1 - 1 / (1 + Real.exp t) := by
  unfold sigmoid
  have h : (1 + Real.exp t) ≠ 0 := by positivity
  field_simp
  ring

/-- The form that does not overflow for large positive `t`. -/
theorem sigmoid_eq_inv (t : ℝ) : sigmoid t = 1 / (1 + Real.exp (-t)) := by
  unfold sigmoid
  rw [Real.exp_neg]
  have h : Real.exp t ≠ 0 := (Real.exp_pos t).ne'
  have h2 : (1 + Real.exp t) ≠ 0 := by positivity
  field_simp
  ring

/-- LIBSVM's way of writing the curve. -/
theorem plattP_libsvm (a b f : ℝ) : plattP a b f = 1 / (1 + Real.exp ((-a) * f + (-b))) := by
  unfold plattP
  rw [sigmoid_eq_inv]
  congr 3
  ring

theorem sigmoid_mono {s t : ℝ} (h : s ≤ t) : sigmoid s ≤ sigmoid t := by
  rw [sigmoid_eq_one_sub, sigmoid_eq_one_sub]
  have hs : 0 < 1 + Real.exp s := by positivity
  have he : Real.exp s ≤ Real.exp t := Real.exp_le_exp.mpr h
  have : 1 / (1 + Real.exp t) ≤ 1 / (1 + Real.exp s) :=
    one_div_le_one_div_of_le hs (by linarith)
  linarith

theorem sigmoid_lt {s t : ℝ} (h : s < t) : sigmoid s < sigmoid t := by
  rw [sigmoid_eq_one_sub, sigmoid_eq_one_sub]
  have hs : 0 < 1 + Real.exp s := by positivity
  have he : Real.exp s < Real.exp t := Real.exp_lt_exp.mpr h
  have : 1 / (1 + Real.exp t) < 1 / (1 + Real.exp s) :=
    one_div_lt_one_div_of_lt hs (by linarith)
  linarith

/-- A non-negative slope keeps the order of the decision values. -/
theorem plattP_mono {a : ℝ} (ha : 0 ≤ a) (b : ℝ) {f g : ℝ} (h : f ≤ g) :
    plattP a b f ≤ plattP a b g :=
  sigmoid_mono (by nlinarith)

theorem plattP_lt {a : ℝ} (ha : 0 < a) (b : ℝ) {f g : ℝ} (h : f < g) :
    plattP a b f < plattP a b g :=
  sigmoid_lt (by nlinarith)

theorem sigmoid_zero : sigmoid 0 = 1 / 2 := by
  unfold sigmoid; rw [Real.exp_zero]; norm_num

theorem plattP_gt_half_iff (a b f : ℝ) : 1 / 2 < plattP a b f ↔ 0 < a * f + b := by
  unfold plattP
  constructor
  · intro h
    by_contra hn
    have := sigmoid_mono (not_lt.mp hn)
    rw [sigmoid_zero] at this
    linarith
  · intro h
    have := sigmoid_lt h
    rwa [sigmoid_zero] at this

/-! ## Platt's targets -/

/-- Target of a row of the first class, with `np` rows (or weight) in it. -/
noncomputable def tPos (np : ℝ) : ℝ := (np + 1) / (np + 2)

/-- Target of a row of the second class, with `nn` rows (or weight) in it. -/
noncomputable def tNeg (nn : ℝ) : ℝ := 1 / (nn + 2)

theorem tPos_mem {np : ℝ} (h : 0 ≤ np) : 1 / 2 ≤ tPos np ∧ tPos np < 1 := by
  unfold tPos
  have h2 : 0 < np + 2 := by linarith
  constructor
  · rw [div_le_div_iff₀ (by norm_num) h2]; linarith
  · rw [div_lt_one h2]; linarith

theorem tNeg_mem {nn : ℝ} (h : 0 ≤ nn) : 0 < tNeg nn ∧ tNeg nn ≤ 1 / 2 := by
  unfold tNeg
  have h2 : 0 < nn + 2 := by linarith
  constructor
  · positivity
  · rw [div_le_div_iff₀ h2 (by norm_num)]; linarith

/-! ## The loss and its minimum -/

variable {ι : Type*} [Fintype ι]

/-- The weighted cross-entropy between the targets `t` and the probabilities
at the decision values `f`, in the form the code sums. -/
noncomputable def plattLoss (w f t : ι → ℝ) (a b : ℝ) : ℝ :=
  ∑ i, w i * (softplus (a * f i + b) - t i * (a * f i + b))

theorem log_sigmoid (z : ℝ) : Real.log (sigmoid z) = z - softplus z := by
  unfold sigmoid softplus
  rw [Real.log_div (Real.exp_pos z).ne' (by positivity), Real.log_exp]

theorem log_one_sub_sigmoid (z : ℝ) : Real.log (1 - sigmoid z) = -softplus z := by
  have h : 1 - sigmoid z = 1 / (1 + Real.exp z) := by rw [sigmoid_eq_one_sub]; ring
  rw [h, one_div, Real.log_inv]
  rfl

/-- One term of the loss is the cross-entropy of the target and the
probability. -/
theorem plattLoss_eq_crossEntropy (w f t : ι → ℝ) (a b : ℝ) :
    plattLoss w f t a b
      = -∑ i, w i * (t i * Real.log (plattP a b (f i))
                      + (1 - t i) * Real.log (1 - plattP a b (f i))) := by
  unfold plattLoss plattP
  rw [← sum_neg_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [log_sigmoid, log_one_sub_sigmoid]
  ring

/-- The design of the logistic regression behind the fit: the decision value
and a constant. -/
def plattX (f : ι → ℝ) (i : ι) (j : Bool) : ℝ := if j then f i else 1

/-- Slope and intercept as a coefficient vector. -/
def plattB (a b : ℝ) (j : Bool) : ℝ := if j then a else b

theorem plattX_fit (f : ι → ℝ) (a b : ℝ) (i : ι) :
    RR.Ols.fit (plattX f) (plattB a b) i = a * f i + b := by
  unfold RR.Ols.fit plattX plattB
  rw [Fintype.sum_bool]
  simp
  ring

/-- The loss is the logistic-regression loss of `RR.Enet`. -/
theorem plattLoss_eq_nll (w f t : ι → ℝ) (a b : ℝ) :
    plattLoss w f t a b = RR.Enet.nll w (plattX f) t (plattB a b) := by
  unfold plattLoss RR.Enet.nll
  refine sum_congr rfl fun i _ => ?_
  rw [plattX_fit]

/-- Minus the derivative of the loss in the slope. -/
noncomputable def plattGa (w f t : ι → ℝ) (a b : ℝ) : ℝ :=
  ∑ i, w i * f i * (t i - plattP a b (f i))

/-- Minus the derivative of the loss in the intercept. -/
noncomputable def plattGb (w f t : ι → ℝ) (a b : ℝ) : ℝ :=
  ∑ i, w i * (t i - plattP a b (f i))

/-- The loss lies above its linear approximation at `(a, b)`. -/
theorem plattLoss_lower {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (f t : ι → ℝ) (a b a' b' : ℝ) :
    plattLoss w f t a b - (plattGa w f t a b * (a' - a) + plattGb w f t a b * (b' - b))
      ≤ plattLoss w f t a' b' := by
  have h := RR.Enet.nll_lower hw (plattX f) t (plattB a b) (plattB a' b')
  rw [← plattLoss_eq_nll, ← plattLoss_eq_nll, Fintype.sum_bool] at h
  have e1 : RR.Enet.gradL w (plattX f) t (plattB a b) true = plattGa w f t a b := by
    unfold RR.Enet.gradL plattGa RR.Enet.prob plattP
    refine sum_congr rfl fun i _ => ?_
    rw [plattX_fit]; simp [plattX]
  have e2 : RR.Enet.gradL w (plattX f) t (plattB a b) false = plattGb w f t a b := by
    unfold RR.Enet.gradL plattGb RR.Enet.prob plattP
    refine sum_congr rfl fun i _ => ?_
    rw [plattX_fit]; simp [plattX]
  rw [e1, e2] at h
  simpa [plattB] using h

/-- **Where both derivatives vanish the loss is smallest**: no other slope
and intercept give a lower cross-entropy. -/
theorem platt_isMin_of_stationary {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (f t : ι → ℝ) {a b : ℝ}
    (ha : plattGa w f t a b = 0) (hb : plattGb w f t a b = 0) (a' b' : ℝ) :
    plattLoss w f t a b ≤ plattLoss w f t a' b' := by
  have h := plattLoss_lower hw f t a b a' b'
  rw [ha, hb] at h
  linarith

end RR.Svm
