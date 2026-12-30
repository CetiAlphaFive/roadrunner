import RR.Bgam.Fit
import RR.Bgam.Logit
import RR.Bgam.Df

/-!
# Observation weights, the loss path and the cross-product route of `bgam()`

What `bgam()` does with `weights`, and two things the engine does around the
step of `Fit.lean`.

**Weights are frequencies, up to the scale of a fixed `lambda`.** Every
statistic of a weighted fit is the weighted one: the starting value, the
centre of a linear base-learner (`wmean`), the Gram matrix `B'WB` in the
base-learner fit *and in the calibration of `lam`*, the loss. The weights are
first rescaled to mean one.

* `gram_fiber`, `xty_fiber`, `normalP_fiber`, `gain_fiber`: a data set with
  repeated rows has the Gram matrix, right-hand side, base-learner fit and
  gain of the distinct rows weighted by their numbers of copies (`lam` the
  same).
* `gram_weightScale`, `gain_weightScale`, `df_weightScale`: a common factor
  `c` on the weights multiplies the Gram matrix and every gain by `c`; the
  degrees of freedom `tr((G + lam P)⁻¹ G)` at `(c G, c lam)` are those at
  `(G, lam)`.
* `repeated_rows`: so, with `lambda_method = "df"`, **the fit with integer
  weights (rescaled to mean one by `c`) is the fit on the repeated rows**: if
  `lam` has the target degrees of freedom on the repeated rows then `c * lam`
  has them on the weighted rows, the two base-learner fits have the same
  coefficients, and all gains differ by the factor `c`, so the same
  base-learner is kept (`isBest_scale`). With `lambda_method = "fixed"` the
  same `lam` is used for both and the fits agree only after `lam` is
  multiplied by `c` (`normalP_weightScale`).
* `trace_smoother_weighted`: `tr((B'WB + lam P)⁻¹ B'WB)` is the trace of the
  smoother matrix `B (B'WB + lam P)⁻¹ B'W` of the weighted fit.
* `centre_sum`, `linear_keeps_mean`, `spline_keeps_mean`: a linear
  base-learner centred by the weighted mean, and a spline base-learner (rows
  summing to one, constants not penalised), leave the weighted mean of the
  residuals where it is: zero from the start, so the starting value stays the
  intercept of the weighted fit. (`wmean_fiber` of `RR/Krls`: the centre is the
  same for repeated rows.)

**The loss path.** `$loss_path` is the weighted mean of the loss over the
training rows, `wmean w (y - F)²` or `deviance / Σ w`.

* `sqLossPath_step_le`, `devPath_step_le`: it does not increase from one step
  to the next (`0 ≤ nu ≤ 2`).

**The cross-product route** (`gram = 1` in `bgam_boost_cpp()`): for a
gaussian fit the right-hand sides `B_k'Wu` are not recomputed from the
residuals but updated through stored blocks `B_k'WB_j`.

* `cross`, `cross_transpose`, `cross_self`: the block, the block of the pair
  in the other order (the engine stores one of the two), `B_j'WB_j`.
* `xty_cross_update`, `xty_cross_update_transpose`: after
  `u := u - c * B_j β` the right-hand side of base-learner `k` is the old one
  less `c * (B_k'WB_j) β`: both routes compute the same numbers.
* `not_isBest_of_eq_of_lt`: of two base-learners with equal gains the one
  with the higher index is never the one kept (two identical predictors).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset Matrix
open RR.Ols (fit wrss gram xty)
open RR.Krls (PSD wmean fiberSum sum_fiber sum_fiberSum)

section field

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ κ' ι' : Type*} [Fintype ι] [Fintype κ] [Fintype κ'] [Fintype ι']

/-! ### Repeated rows and summed weights -/

/-- The Gram matrix of a data set whose rows are rows of another one (`g`
says which), with weights `w'`, is that of the other data set with each row
weighted by the total weight of its copies. -/
theorem gram_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (B : ι → κ → F) :
    gram w' (fun i' => B (g i')) = gram (fiberSum g w') B := by
  funext j k
  simp only [RR.Ols.gram_apply]
  have h := sum_fiber g w' fun i => B i j * B i k
  simp only [← mul_assoc] at h
  exact h

theorem xty_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (B : ι → κ → F) (u : ι → F) :
    xty w' (fun i' => B (g i')) (fun i' => u (g i')) = xty (fiberSum g w') B u := by
  funext j
  unfold xty
  have h := sum_fiber g w' fun i => B i j * u i
  simp only [← mul_assoc] at h
  exact h

/-- Repeated rows and summed weights give the same base-learner fit. -/
theorem normalP_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (B : ι → κ → F)
    (P : Matrix κ κ F) (u : ι → F) (lam : F) (β : κ → F) :
    NormalP w' (fun i' => B (g i')) P (fun i' => u (g i')) lam β
      ↔ NormalP (fiberSum g w') B P u lam β := by
  unfold NormalP
  rw [gram_fiber, xty_fiber]

/-- ... and the same gain. -/
theorem gain_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (B : ι → κ → F) (u : ι → F)
    (β : κ → F) :
    gain w' (fun i' => B (g i')) (fun i' => u (g i')) β = gain (fiberSum g w') B u β := by
  unfold gain
  rw [gram_fiber, xty_fiber]

/-! ### A common factor on the weights -/

theorem gram_weightScale (c : F) (w : ι → F) (B : ι → κ → F) :
    gram (fun i => c * w i) B = c • gram w B := by
  funext j k
  simp only [RR.Ols.gram_apply, Matrix.smul_apply, smul_eq_mul]
  rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

theorem xty_weightScale (c : F) (w : ι → F) (B : ι → κ → F) (u : ι → F) :
    xty (fun i => c * w i) B u = c • xty w B u := by
  funext j
  unfold xty
  simp only [Pi.smul_apply, smul_eq_mul]
  rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

/-- A common factor on the weights is a common factor on every gain: the same
base-learner is kept (`isBest_scale`). -/
theorem gain_weightScale (c : F) (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) :
    gain (fun i => c * w i) B u β = c * gain w B u β := by
  unfold gain quad
  rw [gram_weightScale, xty_weightScale, Matrix.smul_mulVec, dotProduct_smul, dotProduct_smul]
  simp only [smul_eq_mul]
  ring

/-- **The degrees of freedom do not depend on the scale of the weights once
`lam` follows it**: with `Ai = (G + lam P)⁻¹`, the inverse of `c G + c lam P`
is `c⁻¹ Ai` and `tr((c G + c lam P)⁻¹ (c G)) = tr((G + lam P)⁻¹ G)`. So if
`lam` is calibrated for `G`, `c * lam` is calibrated for `c G`. -/
theorem df_weightScale [DecidableEq κ] {G P Ai : Matrix κ κ F} {lam c : F} (hc : c ≠ 0)
    (hA : (G + lam • P) * Ai = 1) :
    (c • G + (c * lam) • P) * (c⁻¹ • Ai) = 1
      ∧ ((c⁻¹ • Ai) * (c • G)).trace = (Ai * G).trace := by
  constructor
  · have e : c • G + (c * lam) • P = c • (G + lam • P) := by
      rw [smul_add, smul_smul]
    rw [e, Matrix.smul_mul, Matrix.mul_smul, hA, smul_smul, mul_inv_cancel₀ hc, one_smul]
  · rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, inv_mul_cancel₀ hc, one_smul]

/-- The trace the calibration evaluates is the trace of the smoother matrix
of the weighted fit, `B (B'WB + lam P)⁻¹ B'W`. -/
theorem trace_smoother_weighted [DecidableEq ι] (B : Matrix ι κ F) (w : ι → F)
    (Ai : Matrix κ κ F) :
    (B * Ai * (Bᵀ * diagonal w)).trace = (Ai * gram w B).trace := by
  have hg : gram w B = Bᵀ * diagonal w * B := by
    ext j k
    show ∑ i, w i * B i j * B i k = _
    rw [Matrix.mul_apply]
    exact sum_congr rfl fun i _ => by rw [Matrix.mul_diagonal, Matrix.transpose_apply]; ring
  rw [hg, Matrix.mul_assoc B, Matrix.trace_mul_comm, Matrix.mul_assoc, Matrix.mul_assoc]

/-- **Integer weights are repeated rows** (`lambda_method = "df"`). The long
data set has the rows `g i'` of the short one, each with weight one; the
short one has the weights `c * (number of copies)`, where `c > 0` is the
factor that brings them to mean one. If `lam` is the penalty of a base-learner
on the long data (`Ai` the inverse of its penalised Gram matrix), then on the
short data

* `c * lam` has the same degrees of freedom, so it is the penalty the
  calibration finds there (it is unique: `dfPencil_inj`);
* the base-learner fits are the same: `β` solves the normal equations of one
  exactly when it solves those of the other;
* every gain is `c` times the gain on the long data, so the same base-learner
  is kept (`isBest_scale`).

The fitted values of the copies are those of their rows by definition
(`fit (fun i' => B (g i')) β i' = fit B β (g i')`), so by induction over the
steps the two runs select the same base-learners and store the same
coefficients. -/
theorem repeated_rows [DecidableEq ι] [DecidableEq κ] (g : ι' → ι) (B : ι → κ → F)
    (P : Matrix κ κ F) {c : F} (hc : c ≠ 0) {lam : F} {Ai : Matrix κ κ F}
    (hA : (gram (fun _ : ι' => (1 : F)) (fun i' => B (g i')) + lam • P) * Ai = 1) :
    ((gram (fun i => c * fiberSum g (fun _ => (1 : F)) i) B + (c * lam) • P) * (c⁻¹ • Ai) = 1
      ∧ ((c⁻¹ • Ai) * gram (fun i => c * fiberSum g (fun _ => (1 : F)) i) B).trace
          = (Ai * gram (fun _ : ι' => (1 : F)) (fun i' => B (g i'))).trace)
    ∧ (∀ (u : ι → F) (β : κ → F),
        NormalP (fun i => c * fiberSum g (fun _ => (1 : F)) i) B P u (c * lam) β
          ↔ NormalP (fun _ : ι' => (1 : F)) (fun i' => B (g i')) P (fun i' => u (g i')) lam β)
    ∧ ∀ (u : ι → F) (β : κ → F),
        gain (fun i => c * fiberSum g (fun _ => (1 : F)) i) B u β
          = c * gain (fun _ : ι' => (1 : F)) (fun i' => B (g i')) (fun i' => u (g i')) β := by
  refine ⟨?_, fun u β => ?_, fun u β => ?_⟩
  · rw [gram_weightScale, ← gram_fiber]
    exact df_weightScale hc hA
  · rw [normalP_weightScale hc]
    exact (normalP_fiber g _ B P u lam β).symm
  · rw [gain_weightScale]
    congr 1
    exact (gain_fiber g _ B u β).symm

/-! ### The weighted mean of the residuals -/

/-- A predictor centred by its weighted mean has weighted sum zero. -/
theorem centre_sum {w : ι → F} (hw : ∑ i, w i ≠ 0) (x : ι → F) :
    ∑ i, w i * (x i - wmean w x) = 0 := by
  unfold wmean
  simp only [mul_sub]
  rw [sum_sub_distrib, ← sum_mul]
  field_simp
  ring

/-- **A linear base-learner centred by the weighted mean does not move the
weighted mean of the residuals**, whatever its coefficient. (Centred by the
unweighted mean it does, and a weighted fit made of linear base-learners then
misses the weighted least-squares fit by a constant it cannot represent.) -/
theorem linear_keeps_mean {w : ι → F} (hw : ∑ i, w i ≠ 0) (x u : ι → F) (c : F) (β : κ → F) :
    ∑ i, w i * (u i - c * fit (fun i (_ : κ) => x i - wmean w x) β i) = ∑ i, w i * u i := by
  have hf : ∀ i, fit (fun i (_ : κ) => x i - wmean w x) β i = (x i - wmean w x) * ∑ k, β k := by
    intro i; unfold fit; rw [mul_sum]
  have e : ∀ i, w i * (u i - c * fit (fun i (_ : κ) => x i - wmean w x) β i)
      = w i * u i - c * (∑ k, β k) * (w i * (x i - wmean w x)) := by
    intro i; rw [hf i]; ring
  rw [sum_congr rfl fun i _ => e i, sum_sub_distrib, ← mul_sum, centre_sum hw]
  ring

/-- **A spline base-learner does not move it either**: when the rows of `B`
sum to one (`basis_sum`) and the penalty leaves constants alone (its columns
sum to zero: `dop_const`), the fit has the weighted sum of the residuals it
was fitted to. -/
theorem spline_keeps_mean {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P u lam β) (hB : ∀ i, ∑ k, B i k = 1)
    (hP : ∀ k, ∑ j, P j k = 0) :
    ∑ i, w i * fit B β i = ∑ i, w i * u i := by
  have hs : ∑ j, ((gram w B *ᵥ β) j + lam * (P *ᵥ β) j) = ∑ j, xty w B u j :=
    sum_congr rfl fun j _ => h j
  have h1 : ∑ j, (gram w B *ᵥ β) j = ∑ i, w i * fit B β i := by
    have e : ∀ j, (gram w B *ᵥ β) j = ∑ i, w i * B i j * fit B β i := by
      intro j
      show ∑ k, gram w B j k * β k = _
      simp only [RR.Ols.gram_apply, sum_mul, fit, mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun i _ => sum_congr rfl fun k _ => by ring
    rw [sum_congr rfl fun j _ => e j, sum_comm]
    refine sum_congr rfl fun i _ => ?_
    rw [← sum_mul, ← mul_sum, hB i, mul_one]
  have h2 : ∑ j, (P *ᵥ β) j = 0 := by
    show ∑ j, ∑ k, P j k * β k = 0
    rw [sum_comm]
    exact sum_eq_zero fun k _ => by rw [← sum_mul, hP k, zero_mul]
  have h3 : ∑ j, xty w B u j = ∑ i, w i * u i := by
    unfold xty
    rw [sum_comm]
    refine sum_congr rfl fun i _ => ?_
    rw [← sum_mul, ← mul_sum, hB i, mul_one]
  rw [sum_add_distrib, ← mul_sum, h1, h2, h3] at hs
  linarith

/-! ### The loss path -/

/-- **`$loss_path` of a gaussian fit does not increase**: the weighted mean
squared error after `F += nu * B β`, `β` the base-learner fit to `y - F`, is
at most the one before (`0 ≤ nu ≤ 2`). The unweighted mean squared error of a
weighted fit can go up. -/
theorem sqLossPath_step_le {w : ι → F} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → F} {P : Matrix κ κ F}
    (hP : PSD P) {y Fv : ι → F} {lam : F} (hl : 0 ≤ lam) {β : κ → F}
    (h : NormalP w B P (fun i => y i - Fv i) lam β) {nu : F} (h0 : 0 ≤ nu) (h2 : nu ≤ 2) :
    wmean w (fun i => (y i - (Fv i + nu * fit B β i)) ^ 2)
      ≤ wmean w (fun i => (y i - Fv i) ^ 2) := by
  unfold wmean
  apply div_le_div_of_nonneg_right _ (sum_nonneg fun i _ => hw i)
  rw [sqLoss_step h nu]
  have h1 : 0 ≤ nu * (2 - nu) * quad (gram w B) β :=
    mul_nonneg (mul_nonneg h0 (by linarith)) (quad_gram_nonneg hw B β)
  have h3 : 0 ≤ 2 * nu * lam * quad P β :=
    mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) h0) hl) (hP.2 β)
  linarith

/-! ### The cross-product route -/

/-- The block `B_k'WB_j`, each term `w i * (B_k i a * B_j i c)` as
`bgam_cross()` forms it. -/
def cross (w : ι → F) (Bk : ι → κ → F) (Bj : ι → κ' → F) : Matrix κ κ' F :=
  fun a c => ∑ i, w i * (Bk i a * Bj i c)

/-- The block of the pair in the other order is the transpose: the engine
stores one block for each pair and reads it in both directions. -/
theorem cross_transpose (w : ι → F) (Bk : ι → κ → F) (Bj : ι → κ' → F) :
    (cross w Bk Bj)ᵀ = cross w Bj Bk := by
  funext c a
  exact sum_congr rfl fun i _ => by ring

theorem cross_self (w : ι → F) (B : ι → κ → F) : cross w B B = gram w B := by
  funext a c
  exact sum_congr rfl fun i _ => by ring

/-- **The update of the right-hand sides**: after the residuals lose
`c * B_j β` (a step along base-learner `j`), `B_k'Wu` is the old one less
`c * (B_k'WB_j) β`. The cross-product route and the route that recomputes
`B_k'Wu` from the residuals compute the same numbers. -/
theorem xty_cross_update (w : ι → F) (Bk : ι → κ → F) (Bj : ι → κ' → F) (u : ι → F) (c : F)
    (β : κ' → F) (a : κ) :
    xty w Bk (fun i => u i - c * fit Bj β i) a = xty w Bk u a - c * (cross w Bk Bj *ᵥ β) a := by
  unfold xty cross Matrix.mulVec dotProduct fit
  simp only [sum_mul, mul_sum]
  rw [sum_comm, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sub, mul_sum]
  congr 1
  exact sum_congr rfl fun b _ => by ring

/-- The same through the block stored for the pair in the other order. -/
theorem xty_cross_update_transpose (w : ι → F) (Bk : ι → κ → F) (Bj : ι → κ' → F) (u : ι → F)
    (c : F) (β : κ' → F) (a : κ) :
    xty w Bk (fun i => u i - c * fit Bj β i) a
      = xty w Bk u a - c * ∑ b, cross w Bj Bk b a * β b := by
  rw [xty_cross_update, ← cross_transpose w Bj Bk]
  rfl

/-- Of two base-learners with equal gains (two identical predictors, on
either route) the one with the higher index is not the one kept. -/
theorem not_isBest_of_eq_of_lt {p : ℕ} {g : Fin p → F} {j k : Fin p} (h : g j = g k)
    (hjk : j < k) : ¬ IsBest g k := fun hk => absurd (hk.2 j h) (not_le.mpr hjk)

end field

/-! ### The loss path of a binomial fit -/

section binomial

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

open RR.Boost (logLoss)
open RR.Enet (sigmoid)

/-- **`$loss_path` of a binomial fit does not increase**: the weighted mean
deviance `deviance / Σ w` after a step is at most the one before
(`0 ≤ nu ≤ 2`, 0/1 response). -/
theorem devPath_step_le {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → ℝ} {P : Matrix κ κ ℝ}
    (hP : PSD P) {y Fv : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1) {lam : ℝ} (hl : 0 ≤ lam)
    {β : κ → ℝ} (h : NormalP w B P (binResid y Fv) lam β) {nu : ℝ} (h0 : 0 ≤ nu) (h2 : nu ≤ 2) :
    RR.Logreg.deviance w y (fun i => sigmoid (Fv i + nu * fit B β i)) / ∑ i, w i
      ≤ RR.Logreg.deviance w y (fun i => sigmoid (Fv i)) / ∑ i, w i := by
  apply div_le_div_of_nonneg_right _ (sum_nonneg fun i _ => hw i)
  rw [deviance_eq_logLoss w hy, deviance_eq_logLoss w hy]
  have := logLoss_step_le hw hP hl h h0 h2
  linarith

end binomial

end RR.Bgam
