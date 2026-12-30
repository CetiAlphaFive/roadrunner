import RR.Plda.Deflate

/-!
# The classifier of `plda()`

`predict.plda` (R/predict.R) standardises a new row with the stored `mu` and
`sdw`, projects it on the discriminant vectors (`discrim`, a `p × K` matrix
`D`), and gives class `g` the score

  `score D M c z g = c g - ½ Σ k, ((z D) k - (M g D) k)²`,

`z` the standardised row, `M g` the standardised class mean (`cmeans`) and
`c g = log prior g` (the training class proportions). The class is the one
with the largest score, the first at an exact tie; `type = "posterior"`
returns the softmax of the scores (`RR.Lda.softmax`, whose properties are in
`RR/Lda/Score.lean`). The cross-validation in `PldaLambdaWorker` uses the
same rule.

This file proves

* `score_eq_discScore`: this is the nearest-centroid score of `lda()` with
  `scaling = D / s` and the overall mean in place of `xbar`, so the lemmas
  about `RR.Lda.IsPred` and `RR.Lda.softmax` apply;
* `score_expand`: the expanded form of the squared distance in `predict.plda`;
* `score_zero`, `isPred_zero`, `isPred_log`: when all discriminant vectors are
  zero the class with the largest prior is predicted (the first of them);
* `score_mul_orth`: the scores do not change when the discriminant vectors are
  rotated or change sign;
* `score_relabel`, `score_rescale`: renaming the classes renames the scores;
  the scores do not depend on the units of the predictors.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Plda

open Finset Matrix
open RR.Lda (maha IsPred)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {p q ι ι' : Type*} [Fintype p] [Fintype q] [Fintype ι] [Fintype ι']

/-- The score of class `g` for a standardised row `z`. -/
def score (D : Matrix p q K) (M : ι → p → K) (c : ι → K) (z : p → K) (g : ι) : K :=
  c g - (∑ k, ((z ᵥ* D) k - (M g ᵥ* D) k) ^ 2) / 2

/-- The score is that of `lda()`'s predictor with `scaling j k = D j k / s j`. -/
theorem score_eq_discScore (D : Matrix p q K) (m : ι → p → K) (mu s : p → K) (c : ι → K)
    (x : p → K) (g : ι) :
    score D (fun g => zscore mu s (m g)) c (zscore mu s x) g
      = RR.Lda.discScore (Matrix.of fun j k => D j k / s j) mu m c x g := by
  unfold score RR.Lda.discScore
  congr 2
  refine Finset.sum_congr rfl fun k _ => ?_
  congr 1
  simp only [vecMul, dotProduct, zscore, Pi.sub_apply, Matrix.of_apply]
  congr 1 <;> exact Finset.sum_congr rfl fun j _ => by ring

/-- The form `predict.plda` evaluates: `‖z D‖² + ‖M g D‖² - 2 (z D) · (M g D)`. -/
theorem score_expand (D : Matrix p q K) (M : ι → p → K) (c : ι → K) (z : p → K) (g : ι) :
    score D M c z g
      = c g - ((z ᵥ* D) ⬝ᵥ (z ᵥ* D) + (M g ᵥ* D) ⬝ᵥ (M g ᵥ* D)
          - 2 * ((z ᵥ* D) ⬝ᵥ (M g ᵥ* D))) / 2 := by
  unfold score
  congr 2
  simp only [dotProduct, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun k _ => by ring

theorem score_dist (D : Matrix p q K) (M : ι → p → K) (c : ι → K) (z : p → K) (g : ι) :
    score D M c z g = c g - maha (D * Dᵀ) (z - M g) / 2 := by
  unfold score
  rw [← RR.Lda.sum_vecMul_sq]
  congr 2
  exact Finset.sum_congr rfl fun k _ => by simp [sub_vecMul]

/-- With all discriminant vectors zero, the score is the log prior. -/
theorem score_zero (M : ι → p → K) (c : ι → K) (z : p → K) :
    score (0 : Matrix p q K) M c z = c := by
  funext g
  simp [score]

/-- **Rotating the discriminant vectors, or changing their signs, changes no
score.** -/
theorem score_mul_orth [DecidableEq q] (D : Matrix p q K) (Q : Matrix q q K)
    (hQ : Q * Qᵀ = 1) (M : ι → p → K) (c : ι → K) (z : p → K) (g : ι) :
    score (D * Q) M c z g = score D M c z g := by
  rw [score_dist, score_dist, transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc Q, hQ,
    Matrix.one_mul]

/-- Renaming the classes renames the scores. -/
theorem score_relabel (e : ι ≃ ι') (D : Matrix p q K) (M : ι → p → K) (c : ι → K)
    (z : p → K) (g : ι) :
    score D (M ∘ e.symm) (c ∘ e.symm) z (e g) = score D M c z g := by
  simp [score]

/-- The scores do not depend on the units of the predictors: replace every
predictor `x j` by `a j * x j + b j`, hence `mu j` by `a j * mu j + b j`, the
class means likewise, and `s j` by `a j * s j`. -/
theorem score_rescale (a b : p → K) (ha : ∀ j, a j ≠ 0) (D : Matrix p q K) (m : ι → p → K)
    (mu s : p → K) (c : ι → K) (x : p → K) (g : ι) :
    score D (fun g => zscore (fun j => a j * mu j + b j) (fun j => a j * s j)
        (fun j => a j * m g j + b j)) c
        (zscore (fun j => a j * mu j + b j) (fun j => a j * s j) (fun j => a j * x j + b j)) g
      = score D (fun g => zscore mu s (m g)) c (zscore mu s x) g := by
  simp only [zscore_rescale a b ha]

variable [LinearOrder ι]

/-- With all discriminant vectors zero the predicted class is decided by the
priors alone. -/
theorem isPred_zero (M : ι → p → K) (c : ι → K) (z : p → K) (g : ι) :
    IsPred (score (0 : Matrix p q K) M c z) g ↔ IsPred c g := by
  rw [score_zero]

/-- The class with the largest log prior is the class with the largest prior
(the first of them): the largest class, for the default prior. -/
theorem isPred_log (π : ι → ℝ) (hπ : ∀ g, 0 < π g) (g : ι) :
    IsPred (fun h => Real.log (π h)) g ↔ IsPred π g :=
  RR.Lda.isPred_congr (fun a b => Real.log_le_log_iff (hπ a) (hπ b)) g

end RR.Plda
