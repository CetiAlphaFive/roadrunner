import RR.Lda.Score

/-!
# Invariances of the discriminant analysis estimates and predictions

* Row order (`*_perm`): reordering the rows, labels with them, changes none
  of the counts, class means or scatter matrices.
* Class relabelling (`*_relabel`): renaming the classes renames the estimates
  and scores and changes nothing else (the tie-breaking rule follows the new
  order of the labels).
* Affine change of predictors (`*_affine`): replacing every row `x` by
  `A x + b` with `A` invertible maps the class means to `A m + b` and the
  scatter and covariance matrices to `A C A'`; Mahalanobis distances do not
  change (`maha_affine`), so the `lda` scores are unchanged
  (`ldaScore_affine`) and the `qda` scores all move by the same constant
  `log |det A|` (`qdaScore_affine`, `log_sqrt_det_affine`). Predicted classes
  and posteriors are therefore unchanged for both
  (`qda_posterior_affine`, `qda_isPred_affine`).

The code has no observation weights, so there is no duplicated-rows
statement.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Lda

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n n' p ι ι' : Type*} [Fintype n] [Fintype n'] [Fintype p] [Fintype ι] [Fintype ι']
variable [DecidableEq ι] [DecidableEq ι']

/-! ### Row order -/

theorem count_perm (e : n' ≃ n) (y : n → ι) (g : ι) :
    count (K := K) (y ∘ e) g = count y g :=
  Equiv.sum_comp e (fun i => if y i = g then (1 : K) else 0)

theorem classMean_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) :
    classMean (X.submatrix e id) (y ∘ e) = classMean X y := by
  funext g j
  unfold classMean
  rw [count_perm]
  congr 1
  exact Equiv.sum_comp e (fun i => if y i = g then X i j else 0)

theorem centred_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) (i : n') :
    centred (X.submatrix e id) (y ∘ e) i = centred X y (e i) := by
  unfold centred
  rw [classMean_perm]
  rfl

theorem withinScatter_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) :
    withinScatter (X.submatrix e id) (y ∘ e) = withinScatter X y := by
  unfold withinScatter
  simp_rw [centred_perm]
  exact Equiv.sum_comp e (fun i => vecMulVec (centred X y i) (centred X y i))

theorem classScatter_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) (g : ι) :
    classScatter (X.submatrix e id) (y ∘ e) g = classScatter X y g := by
  unfold classScatter
  simp_rw [centred_perm]
  exact Equiv.sum_comp e
    (fun i => if y i = g then vecMulVec (centred X y i) (centred X y i) else 0)

/-- The pooled covariance does not depend on the order of the rows. -/
theorem pooledCov_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) :
    pooledCov (X.submatrix e id) (y ∘ e) = pooledCov X y := by
  unfold pooledCov
  rw [withinScatter_perm, Fintype.card_congr e]

/-- Nor do the class covariances. -/
theorem classCov_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) (g : ι) :
    classCov (X.submatrix e id) (y ∘ e) g = classCov X y g := by
  unfold classCov
  rw [classScatter_perm, count_perm]

/-! ### Class relabelling -/

theorem count_relabel {f : ι → ι'} (hf : Function.Injective f) (y : n → ι) (g : ι) :
    count (K := K) (f ∘ y) (f g) = count y g := by
  simp [count, hf.eq_iff]

theorem classMean_relabel {f : ι → ι'} (hf : Function.Injective f) (X : Matrix n p K)
    (y : n → ι) (g : ι) : classMean X (f ∘ y) (f g) = classMean X y g := by
  funext j
  unfold classMean
  rw [count_relabel hf]
  simp [classSum, hf.eq_iff]

theorem centred_relabel {f : ι → ι'} (hf : Function.Injective f) (X : Matrix n p K)
    (y : n → ι) (i : n) : centred X (f ∘ y) i = centred X y i := by
  unfold centred
  rw [Function.comp_apply, classMean_relabel hf]

theorem withinScatter_relabel {f : ι → ι'} (hf : Function.Injective f) (X : Matrix n p K)
    (y : n → ι) : withinScatter X (f ∘ y) = withinScatter X y := by
  unfold withinScatter
  simp_rw [centred_relabel hf]

theorem classScatter_relabel {f : ι → ι'} (hf : Function.Injective f) (X : Matrix n p K)
    (y : n → ι) (g : ι) : classScatter X (f ∘ y) (f g) = classScatter X y g := by
  unfold classScatter
  simp_rw [centred_relabel hf]
  simp [hf.eq_iff]

theorem pooledCov_relabel (e : ι ≃ ι') (X : Matrix n p K) (y : n → ι) :
    pooledCov X (e ∘ y) = pooledCov X y := by
  unfold pooledCov
  rw [withinScatter_relabel e.injective, Fintype.card_congr e]

theorem classCov_relabel {f : ι → ι'} (hf : Function.Injective f) (X : Matrix n p K)
    (y : n → ι) (g : ι) : classCov X (f ∘ y) (f g) = classCov X y g := by
  unfold classCov
  rw [classScatter_relabel hf, count_relabel hf]

/-- Renaming the classes renames the scores. -/
theorem ldaScore_relabel (e : ι ≃ ι') (P : Matrix p p K) (m : ι → p → K) (c : ι → K)
    (x : p → K) (g : ι) :
    ldaScore P (m ∘ e.symm) (c ∘ e.symm) x (e g) = ldaScore P m c x g := by
  simp [ldaScore]

theorem qdaScore_relabel (e : ι ≃ ι') (P : ι → Matrix p p K) (m : ι → p → K) (ld c : ι → K)
    (x : p → K) (g : ι) :
    qdaScore (P ∘ e.symm) (m ∘ e.symm) (ld ∘ e.symm) (c ∘ e.symm) x (e g)
      = qdaScore P m ld c x g := by
  simp [qdaScore]

/-! ### Affine change of predictors -/

/-- Every row `x` replaced by `A x + b`. -/
def affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) : Matrix n p K :=
  fun i => A *ᵥ X i + b

theorem classMean_eq_smul (X : Matrix n p K) (y : n → ι) (g : ι) :
    classMean X y g = (count (K := K) y g)⁻¹ • classSum X y g := by
  funext j
  simp [classMean, div_eq_inv_mul]

theorem classSum_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι)
    (g : ι) :
    classSum (affine A b X) y g = A *ᵥ classSum X y g + count (K := K) y g • b := by
  funext j
  simp only [classSum, affine, Pi.add_apply, mulVec, dotProduct, Pi.smul_apply, smul_eq_mul,
    count, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs <;> simp

/-- Class means move with the data. -/
theorem classMean_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι)
    (g : ι) (h : count (K := K) y g ≠ 0) :
    classMean (affine A b X) y g = A *ᵥ classMean X y g + b := by
  rw [classMean_eq_smul, classMean_eq_smul, classSum_affine, smul_add, mulVec_smul, smul_smul,
    inv_mul_cancel₀ h, one_smul]

theorem centred_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι)
    (i : n) : centred (affine A b X) y i = A *ᵥ centred X y i := by
  unfold centred
  rw [classMean_affine A b X y (y i) (count_self_ne_zero y i), mulVec_sub]
  simp [affine]

variable [DecidableEq p]

/-- The within-class scatter becomes `A W A'`. -/
theorem withinScatter_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι) :
    withinScatter (affine A b X) y = A * withinScatter X y * Aᵀ := by
  unfold withinScatter
  simp_rw [centred_affine]
  rw [Matrix.mul_sum, Matrix.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_vecMulVec, vecMulVec_mul, vecMul_transpose]

theorem classScatter_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι)
    (g : ι) : classScatter (affine A b X) y g = A * classScatter X y g * Aᵀ := by
  unfold classScatter
  simp_rw [centred_affine]
  rw [Matrix.mul_sum, Matrix.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs
  · rw [mul_vecMulVec, vecMulVec_mul, vecMul_transpose]
  · simp

/-- The pooled covariance becomes `A C A'`. -/
theorem pooledCov_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι) :
    pooledCov (affine A b X) y = A * pooledCov X y * Aᵀ := by
  unfold pooledCov
  rw [withinScatter_affine, Matrix.mul_smul, Matrix.smul_mul]

/-- Each class covariance becomes `A C_g A'`. -/
theorem classCov_affine (A : Matrix p p K) (b : p → K) (X : Matrix n p K) (y : n → ι)
    (g : ι) : classCov (affine A b X) y g = A * classCov X y g * Aᵀ := by
  unfold classCov
  rw [classScatter_affine, Matrix.mul_smul, Matrix.smul_mul]

/-- The inverse of `A C A'` is `A⁻¹' P A⁻¹`. -/
theorem inv_affine (A Ai C P : Matrix p p K) (hA : A * Ai = 1) (hCP : C * P = 1) :
    (A * C * Aᵀ) * (Aiᵀ * P * Ai) = 1 := by
  have h1 : Aᵀ * Aiᵀ = 1 := by
    rw [← transpose_mul, mul_eq_one_comm.mp hA, transpose_one]
  calc (A * C * Aᵀ) * (Aiᵀ * P * Ai)
      = A * C * (Aᵀ * Aiᵀ) * P * Ai := by simp only [Matrix.mul_assoc]
    _ = A * (C * P) * Ai := by rw [h1, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = 1 := by rw [hCP, Matrix.mul_one, hA]

/-- Mahalanobis distances do not change. -/
theorem maha_affine (A Ai P : Matrix p p K) (hA : A * Ai = 1) (d : p → K) :
    maha (Aiᵀ * P * Ai) (A *ᵥ d) = maha P d := by
  have h1 : Ai * A = 1 := mul_eq_one_comm.mp hA
  unfold maha
  rw [mulVec_mulVec, Matrix.mul_assoc, h1, Matrix.mul_one, ← mulVec_mulVec, dotProduct_mulVec,
    vecMul_transpose, mulVec_mulVec, h1, one_mulVec]

/-- **`lda` scores are unchanged by an invertible affine change of the
predictors**, hence so are predicted classes and posteriors. -/
theorem ldaScore_affine (A Ai P : Matrix p p K) (hA : A * Ai = 1) (b : p → K)
    (m : ι → p → K) (c : ι → K) (x : p → K) (g : ι) :
    ldaScore (Aiᵀ * P * Ai) (fun h => A *ᵥ m h + b) c (A *ᵥ x + b) g = ldaScore P m c x g := by
  unfold ldaScore
  rw [add_sub_add_right_eq_sub, ← mulVec_sub, maha_affine A Ai P hA]

/-- **`qda` scores all move by the same constant** `a` (the change in the
half log-determinants, `log |det A|` by `log_sqrt_det_affine`). -/
theorem qdaScore_affine (A Ai : Matrix p p K) (hA : A * Ai = 1) (b : p → K)
    (P : ι → Matrix p p K) (m : ι → p → K) (ld c : ι → K) (a : K) (x : p → K) (g : ι) :
    qdaScore (fun h => Aiᵀ * P h * Ai) (fun h => A *ᵥ m h + b) (fun h => ld h + a) c
        (A *ᵥ x + b) g
      = qdaScore P m ld c x g + -a := by
  unfold qdaScore
  rw [add_sub_add_right_eq_sub, ← mulVec_sub, maha_affine A Ai (P g) hA]
  ring

/-- Half the log-determinant of `A C A'` is that of `C` plus `log |det A|`. -/
theorem log_sqrt_det_affine (A C : Matrix p p ℝ) (hA : A.det ≠ 0) (hC : 0 < C.det) :
    Real.log (Real.sqrt (A * C * Aᵀ).det) = Real.log (Real.sqrt C.det) + Real.log |A.det| := by
  have e : (A * C * Aᵀ).det = A.det ^ 2 * C.det := by
    rw [det_mul, det_mul, det_transpose]; ring
  rw [e, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq_eq_abs,
    Real.log_mul (abs_ne_zero.mpr hA) (Real.sqrt_pos.mpr hC).ne', add_comm]

/-- `qda` posteriors are unchanged by an invertible affine change of the
predictors. -/
theorem qda_posterior_affine (A Ai : Matrix p p ℝ) (hA : A * Ai = 1) (b : p → ℝ)
    (P : ι → Matrix p p ℝ) (m : ι → p → ℝ) (ld c : ι → ℝ) (a : ℝ) (x : p → ℝ) :
    softmax (qdaScore (fun h => Aiᵀ * P h * Ai) (fun h => A *ᵥ m h + b) (fun h => ld h + a) c
        (A *ᵥ x + b))
      = softmax (qdaScore P m ld c x) := by
  funext g
  rw [← softmax_add_const (qdaScore P m ld c x) (-a)]
  congr 1
  funext h
  exact qdaScore_affine A Ai hA b P m ld c a x h

/-- `qda` predicted classes are unchanged by an invertible affine change of
the predictors. -/
theorem qda_isPred_affine [LinearOrder ι] (A Ai : Matrix p p K) (hA : A * Ai = 1)
    (b : p → K) (P : ι → Matrix p p K) (m : ι → p → K) (ld c : ι → K) (a : K) (x : p → K)
    (g : ι) :
    IsPred (qdaScore (fun h => Aiᵀ * P h * Ai) (fun h => A *ᵥ m h + b) (fun h => ld h + a) c
        (A *ᵥ x + b)) g
      ↔ IsPred (qdaScore P m ld c x) g := by
  rw [← isPred_add_const (qdaScore P m ld c x) (-a)]
  have : qdaScore (fun h => Aiᵀ * P h * Ai) (fun h => A *ᵥ m h + b) (fun h => ld h + a) c
      (A *ᵥ x + b) = fun h => qdaScore P m ld c x h + -a := by
    funext h
    exact qdaScore_affine A Ai hA b P m ld c a x h
  rw [this]

end RR.Lda
