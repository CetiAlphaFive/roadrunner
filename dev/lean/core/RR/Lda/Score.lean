import RR.Lda.Basic

/-!
# Discriminant scores, the classification rule and the posterior

For a new row `x` the code computes one score per class and returns the
softmax of the scores (`softmax_row` in src/lda.cpp); `predict(type =
"class")` takes the class with the largest posterior, the first one in level
order at a tie (`max.col(ties.method = "first")`).

* `lda`: `score g = log prior g - ‖z - z_g‖² / 2` with `z = (x - xbar) S`,
  `z_g = (m g - xbar) S` and `S` the `scaling` matrix (`discScore`).
* `qda`: `score g = log prior g - ldet g - ‖(x - m g) S_g‖² / 2` with `S_g`
  the inverse of the triangular factor of the class covariance
  (`qdaScoreCode`).

`c g` stands for the log prior throughout, so everything except the softmax
is stated over an ordered field.

This file proves

* `ldaScore_eq_lin`: the direct score is linear in `x` up to a term common to
  all classes (`linScore`, with coefficients `P m_g`);
* `discScore_eq`, `discScore_eq_of_full`: the score in discriminant
  coordinates equals the direct score with the full inverse covariance up to
  a term common to all classes, when the dropped directions carry no
  between-class variation;
* `whiten_of_qr`, `mul_transpose_eq_inv`, `split_orth`, `scaling_spherical`:
  the factorisation steps that produce `scaling`;
* `qdaScoreCode_eq`, `ldet_eq`: the same for `qda`, and `ldet` is half the
  log-determinant of the class covariance;
* `exists_isPred`, `isPred_unique`, `isPred_add_const`, `isPred_softmax`:
  the classification rule is well defined, ignores a common shift of the
  scores, and is the same on scores and on posteriors;
* `softmax_sum`, `softmax_add_const`, `log_softmax_div`,
  `softmax_eq_posterior`: the softmax of the scores is the Gaussian posterior;
* `isPred_two`, `lda_two_class`: for two classes the rule is a threshold on
  `w · (x - (m₀ + m₁)/2)` with Fisher's direction `w = P (m₁ - m₀)`;
* `fisher_rayleigh`, `fisher_rayleigh_eq`: that direction maximises the ratio
  of between- to within-class variance.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Lda

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n p q r ι : Type*} [Fintype n] [Fintype p] [Fintype q] [Fintype r] [Fintype ι]

/-! ### Scores -/

/-- The direct `lda` score: `c g - (x - m g)' P (x - m g) / 2`, `P` the
inverse of the pooled covariance. -/
def ldaScore (P : Matrix p p K) (m : ι → p → K) (c : ι → K) (x : p → K) (g : ι) : K :=
  c g - maha P (x - m g) / 2

/-- Coefficients of the linear discriminant function of class `g`: `P m_g`. -/
def ldaCoef (P : Matrix p p K) (m : ι → p → K) (g : ι) : p → K := P *ᵥ m g

/-- Its intercept: `c g - m_g' P m_g / 2`. -/
def ldaIntercept (P : Matrix p p K) (m : ι → p → K) (c : ι → K) (g : ι) : K :=
  c g - maha P (m g) / 2

/-- The linear discriminant function. -/
def linScore (P : Matrix p p K) (m : ι → p → K) (c : ι → K) (x : p → K) (g : ι) : K :=
  ldaIntercept P m c g + ldaCoef P m g ⬝ᵥ x

/-- The score `lda_predict_cpp` computes: squared distance to the class
centroid in discriminant coordinates (`scaling`, `xbar`, `zmeans`). -/
def discScore (S : Matrix p q K) (xbar : p → K) (m : ι → p → K) (c : ι → K) (x : p → K)
    (g : ι) : K :=
  c g - (∑ k, (((x - xbar) ᵥ* S) k - ((m g - xbar) ᵥ* S) k) ^ 2) / 2

/-- The direct `qda` score; `P g` is the inverse covariance of class `g` and
`ld g` half its log-determinant. -/
def qdaScore (P : ι → Matrix p p K) (m : ι → p → K) (ld c : ι → K) (x : p → K) (g : ι) : K :=
  c g - ld g - maha (P g) (x - m g) / 2

/-- The score `qda_predict_cpp` computes, `S g` being `R_g⁻¹` (`scaling`). -/
def qdaScoreCode (S : ι → Matrix p p K) (m : ι → p → K) (ld c : ι → K) (x : p → K)
    (g : ι) : K :=
  c g - ld g - (∑ k, (((x - m g) ᵥ* S g) k) ^ 2) / 2

/-- `g` is the predicted class for scores `s`: a largest score, and the first
such class (`max.col(ties.method = "first")` in `.da_finish`). -/
def IsPred [LinearOrder ι] (s : ι → K) (g : ι) : Prop :=
  (∀ h, s h ≤ s g) ∧ ∀ h, h < g → s h < s g

instance [LinearOrder ι] (s : ι → K) (g : ι) : Decidable (IsPred s g) := by
  unfold IsPred; infer_instance

/-- Posterior probabilities from scores (`softmax_row`). -/
noncomputable def softmax (s : ι → ℝ) (g : ι) : ℝ := Real.exp (s g) / ∑ h, Real.exp (s h)

/-! ### The `lda` score is linear -/

theorem maha_add (A B : Matrix p p K) (d : p → K) : maha (A + B) d = maha A d + maha B d := by
  simp [maha, add_mulVec, dotProduct_add]

theorem maha_sub (P : Matrix p p K) (hP : Pᵀ = P) (x m : p → K) :
    maha P (x - m) = maha P x - 2 * ((P *ᵥ m) ⬝ᵥ x) + maha P m := by
  have h1 : m ⬝ᵥ (P *ᵥ x) = (P *ᵥ m) ⬝ᵥ x := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hP]
  have h2 : x ⬝ᵥ (P *ᵥ m) = (P *ᵥ m) ⬝ᵥ x := dotProduct_comm _ _
  simp only [maha, mulVec_sub, dotProduct_sub, sub_dotProduct, h1, h2]
  ring

/-- The `lda` score is a linear function of `x` plus a term that is the same
for every class: differences of scores are linear, and decision boundaries
are hyperplanes. -/
theorem ldaScore_eq_lin (P : Matrix p p K) (hP : Pᵀ = P) (m : ι → p → K) (c : ι → K)
    (x : p → K) (g : ι) :
    ldaScore P m c x g = linScore P m c x g - maha P x / 2 := by
  simp only [ldaScore, linScore, ldaIntercept, ldaCoef, maha_sub P hP]
  ring

/-- The log posterior odds of two classes is linear in `x`. -/
theorem ldaScore_sub (P : Matrix p p K) (hP : Pᵀ = P) (m : ι → p → K) (c : ι → K)
    (x : p → K) (g h : ι) :
    ldaScore P m c x g - ldaScore P m c x h
      = (ldaIntercept P m c g - ldaIntercept P m c h) + (P *ᵥ (m g - m h)) ⬝ᵥ x := by
  rw [ldaScore_eq_lin P hP, ldaScore_eq_lin P hP]
  simp only [linScore, ldaCoef, mulVec_sub, sub_dotProduct]
  ring

/-! ### Discriminant coordinates -/

/-- `‖d S‖² = d' (S S') d`. -/
theorem sum_vecMul_sq (S : Matrix p q K) (d : p → K) :
    ∑ k, ((d ᵥ* S) k) ^ 2 = maha (S * Sᵀ) d := by
  unfold maha
  rw [← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose]
  simp [dotProduct, pow_two]

/-- The squared distance in discriminant coordinates that the code computes. -/
theorem disc_dist (S : Matrix p q K) (xbar x m : p → K) :
    ∑ k, (((x - xbar) ᵥ* S) k - ((m - xbar) ᵥ* S) k) ^ 2 = maha (S * Sᵀ) (x - m) := by
  rw [← sum_vecMul_sq]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp [sub_vecMul]

/-- **The discriminant-coordinate score equals the direct score up to a term
common to all classes.** `S` holds the directions kept and `T` those dropped,
together a square root of the inverse covariance `P`; every class mean has the
same coordinates as `xbar` along `T` (the dropped singular values of the
between-class matrix are zero). -/
theorem discScore_eq (S : Matrix p q K) (T : Matrix p r K) (P : Matrix p p K)
    (hST : S * Sᵀ + T * Tᵀ = P) (xbar : p → K) (m : ι → p → K)
    (hT : ∀ g, (m g - xbar) ᵥ* T = 0) (c : ι → K) (x : p → K) (g : ι) :
    discScore S xbar m c x g
      = ldaScore P m c x g + (∑ k, (((x - xbar) ᵥ* T) k) ^ 2) / 2 := by
  have h1 := disc_dist T xbar x (m g)
  simp only [hT g, Pi.zero_apply, sub_zero] at h1
  unfold discScore ldaScore
  rw [disc_dist, h1, ← hST, maha_add]
  ring

/-- With nothing dropped the two scores are equal. -/
theorem discScore_eq_of_full (S : Matrix p q K) (P : Matrix p p K) (hS : S * Sᵀ = P)
    (xbar : p → K) (m : ι → p → K) (c : ι → K) (x : p → K) (g : ι) :
    discScore S xbar m c x g = ldaScore P m c x g := by
  unfold discScore ldaScore
  rw [disc_dist, hS]

/-- The code's `qda` score is the direct one when `S g S g' = P g`. -/
theorem qdaScoreCode_eq (S P : ι → Matrix p p K) (hS : ∀ g, S g * (S g)ᵀ = P g)
    (m : ι → p → K) (ld c : ι → K) (x : p → K) (g : ι) :
    qdaScoreCode S m ld c x g = qdaScore P m ld c x g := by
  unfold qdaScoreCode qdaScore
  rw [sum_vecMul_sq, hS]

/-! ### The factorisation that produces `scaling` -/

variable [DecidableEq p] [DecidableEq q] [DecidableEq r]

/-- Whitening from a triangular (or any invertible) factor: if `R' R = D C D`
(`D` the diagonal rescaling by within-class standard deviations, `R` from the
QR step) then `S₁ = D R⁻¹` has `S₁' C S₁ = 1`. The rescaling cancels. -/
theorem whiten_of_qr (R Ri D C : Matrix p p K) (hD : Dᵀ = D) (hR : Rᵀ * R = D * C * D)
    (hRi : R * Ri = 1) : (D * Ri)ᵀ * C * (D * Ri) = 1 := by
  have h : (D * Ri)ᵀ * C * (D * Ri) = Riᵀ * (D * C * D) * Ri := by
    rw [transpose_mul, hD]; simp only [Matrix.mul_assoc]
  rw [h, ← hR]
  have h2 : Riᵀ * (Rᵀ * R) * Ri = (R * Ri)ᵀ * (R * Ri) := by
    rw [transpose_mul]; simp only [Matrix.mul_assoc]
  rw [h2, hRi, transpose_one, Matrix.mul_one]

/-- A square whitening matrix is a square root of the inverse covariance:
`S' C S = 1` gives `(S S') C = 1`. -/
theorem mul_transpose_eq_inv (S C : Matrix p p K) (h : Sᵀ * C * S = 1) : S * Sᵀ * C = 1 := by
  have h1 : (Sᵀ * C) * S = 1 := h
  have h2 : S * (Sᵀ * C) = 1 := mul_eq_one_comm.mp h1
  rw [Matrix.mul_assoc]; exact h2

/-- Rotating a whitening matrix by an orthogonal matrix split into kept
columns `V₁` and dropped columns `V₂` keeps `S S' + T T' = S₁ S₁'`. -/
theorem split_orth (S₁ : Matrix p p K) (V₁ : Matrix p q K) (V₂ : Matrix p r K)
    (hV : V₁ * V₁ᵀ + V₂ * V₂ᵀ = 1) :
    (S₁ * V₁) * (S₁ * V₁)ᵀ + (S₁ * V₂) * (S₁ * V₂)ᵀ = S₁ * S₁ᵀ := by
  have : (S₁ * V₁) * (S₁ * V₁)ᵀ + (S₁ * V₂) * (S₁ * V₂)ᵀ
      = S₁ * (V₁ * V₁ᵀ + V₂ * V₂ᵀ) * S₁ᵀ := by
    simp only [transpose_mul, Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc]
  rw [this, hV, Matrix.mul_one]

/-- `scaling` makes the within-class covariance spherical. -/
theorem scaling_spherical (S₁ C : Matrix p p K) (V₁ : Matrix p q K) (hS : S₁ᵀ * C * S₁ = 1)
    (hV : V₁ᵀ * V₁ = 1) : (S₁ * V₁)ᵀ * C * (S₁ * V₁) = 1 := by
  have : (S₁ * V₁)ᵀ * C * (S₁ * V₁) = V₁ᵀ * (S₁ᵀ * C * S₁) * V₁ := by
    simp only [transpose_mul, Matrix.mul_assoc]
  rw [this, hS, Matrix.mul_one, hV]

/-- `qda`: with `R' R = C` and `S = R⁻¹`, `S S'` is the inverse of `C`. -/
theorem qda_scaling_inv (R S C : Matrix p p K) (hR : Rᵀ * R = C) (hS : R * S = 1) :
    S * Sᵀ * C = 1 := by
  have hS' : S * R = 1 := mul_eq_one_comm.mp hS
  have hT : Sᵀ * Rᵀ = 1 := by rw [← transpose_mul, hS, transpose_one]
  rw [← hR, Matrix.mul_assoc, ← Matrix.mul_assoc Sᵀ, hT, Matrix.one_mul, hS']

/-- `ldet` (the sum of `log |R k k|`) is half the log-determinant of the class
covariance `C = R' R`, `R` upper triangular. -/
theorem ldet_eq [LinearOrder p] (R C : Matrix p p ℝ) (hR : ∀ i j, j < i → R i j = 0)
    (h : Rᵀ * R = C) (hd : ∀ k, R k k ≠ 0) :
    ∑ k, Real.log |R k k| = Real.log (Real.sqrt C.det) := by
  rw [← h, det_mul, det_transpose, ← pow_two, Real.sqrt_sq_eq_abs,
    det_of_isUpperTriangular (M := R) (fun i j hij => hR i j hij), Finset.abs_prod, Real.log_prod]
  intro k _
  exact abs_ne_zero.mpr (hd k)

/-! ### The classification rule -/

section pred

variable [LinearOrder ι]

theorem isPred_unique {s : ι → K} {g g' : ι} (h : IsPred s g) (h' : IsPred s g') : g = g' := by
  rcases lt_trichotomy g g' with hlt | heq | hgt
  · exact absurd (h'.2 g hlt) (not_lt.mpr (h.1 g'))
  · exact heq
  · exact absurd (h.2 g' hgt) (not_lt.mpr (h'.1 g))

/-- Every score vector has a predicted class (and by `isPred_unique` only
one). -/
theorem exists_isPred [Nonempty ι] (s : ι → K) : ∃ g, IsPred s g := by
  classical
  obtain ⟨g₀, -, hg₀⟩ := Finset.exists_max_image Finset.univ s Finset.univ_nonempty
  let F : Finset ι := Finset.univ.filter fun g => ∀ h, s h ≤ s g
  have hF : F.Nonempty := ⟨g₀, by simp [F]; exact fun h => hg₀ h (Finset.mem_univ h)⟩
  refine ⟨F.min' hF, ?_, ?_⟩
  · have := Finset.min'_mem F hF
    simpa [F] using this
  · intro h hlt
    by_contra hns
    have hmax : ∀ h', s h' ≤ s (F.min' hF) := by
      have := Finset.min'_mem F hF
      simpa [F] using this
    have hmem : h ∈ F := by
      simp only [F, Finset.mem_filter, Finset.mem_univ, true_and]
      exact fun h' => (hmax h').trans (not_lt.mp hns)
    exact absurd (Finset.min'_le F h hmem) (not_le.mpr hlt)

/-- Only the order of the scores matters. -/
theorem isPred_congr {L : Type*} [LinearOrder L] {s : ι → K} {t : ι → L}
    (h : ∀ a b, t a ≤ t b ↔ s a ≤ s b) (g : ι) : IsPred t g ↔ IsPred s g := by
  have hl : ∀ a b, t a < t b ↔ s a < s b := fun a b => by
    rw [← not_le, ← not_le, h]
  simp only [IsPred, h, hl]

/-- A term common to all classes does not change the predicted class. -/
theorem isPred_add_const (s : ι → K) (a : K) (g : ι) :
    IsPred (fun h => s h + a) g ↔ IsPred s g :=
  isPred_congr (fun _ _ => add_le_add_iff_right a) g

/-- For two classes: class 1 exactly when its score is strictly larger. -/
theorem isPred_two (s : Fin 2 → K) : (IsPred s 1 ↔ s 0 < s 1) ∧ (IsPred s 0 ↔ s 1 ≤ s 0) := by
  constructor
  · constructor
    · intro h; exact h.2 0 (by decide)
    · intro h
      refine ⟨fun k => ?_, fun k hk => ?_⟩
      · fin_cases k
        · exact h.le
        · exact le_rfl
      · fin_cases k
        · exact h
        · exact absurd hk (by decide)
  · constructor
    · intro h; exact h.1 1
    · intro h
      refine ⟨fun k => ?_, fun k hk => ?_⟩
      · fin_cases k
        · exact le_rfl
        · exact h
      · exact absurd hk (by fin_cases k <;> decide)

end pred

/-! ### Two classes: Fisher's direction -/

/-- **Two classes.** Class 1 has the larger score exactly when
`w · (x - (m₀ + m₁) / 2) > c₀ - c₁`, with `w = P (m₁ - m₀)` Fisher's
direction: a threshold on one linear function of `x`. -/
theorem lda_two_class (P : Matrix p p K) (hP : Pᵀ = P) (m : Fin 2 → p → K) (c : Fin 2 → K)
    (x : p → K) :
    ldaScore P m c x 0 < ldaScore P m c x 1
      ↔ c 0 - c 1 < (P *ᵥ (m 1 - m 0)) ⬝ᵥ (x - (1 / 2 : K) • (m 0 + m 1)) := by
  rw [← sub_pos, ldaScore_sub P hP]
  have h1 : (m 0) ⬝ᵥ (P *ᵥ m 1) = (m 1) ⬝ᵥ (P *ᵥ m 0) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hP, dotProduct_comm]
  have e : (P *ᵥ (m 1 - m 0)) ⬝ᵥ (x - (1 / 2 : K) • (m 0 + m 1))
      = (P *ᵥ (m 1 - m 0)) ⬝ᵥ x - (maha P (m 1) - maha P (m 0)) / 2 := by
    simp only [maha, mulVec_sub, dotProduct_sub, sub_dotProduct, dotProduct_smul,
      dotProduct_add, smul_eq_mul, dotProduct_comm (P *ᵥ m 1) (m 0),
      dotProduct_comm (P *ᵥ m 0) (m 1), dotProduct_comm (P *ᵥ m 1) (m 1),
      dotProduct_comm (P *ᵥ m 0) (m 0), h1]
    ring
  rw [e]
  simp only [ldaIntercept]
  constructor <;> intro h <;> linarith

/-- Cauchy-Schwarz for a symmetric positive semidefinite matrix. -/
theorem maha_cauchy_schwarz (C : Matrix p p K) (hC : Cᵀ = C) (hpsd : ∀ v, 0 ≤ maha C v)
    (v w : p → K) : (v ⬝ᵥ (C *ᵥ w)) ^ 2 ≤ maha C v * maha C w := by
  have hs : w ⬝ᵥ (C *ᵥ v) = v ⬝ᵥ (C *ᵥ w) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hC, dotProduct_comm]
  have key : ∀ a b : K, 0 ≤ a ^ 2 * maha C v + 2 * a * b * (v ⬝ᵥ (C *ᵥ w)) + b ^ 2 * maha C w := by
    intro a b
    have := hpsd (a • v + b • w)
    have e : maha C (a • v + b • w)
        = a ^ 2 * maha C v + 2 * a * b * (v ⬝ᵥ (C *ᵥ w)) + b ^ 2 * maha C w := by
      simp only [maha, mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct,
        smul_dotProduct, dotProduct_smul, smul_eq_mul, hs]
      ring
    rwa [e] at this
  set A := maha C v
  set B := v ⬝ᵥ (C *ᵥ w)
  set D := maha C w
  have hA : 0 ≤ A := hpsd v
  have hD : 0 ≤ D := hpsd w
  rcases hD.lt_or_eq with hpos | hzero
  · have h := key D (-B)
    have h' : 0 ≤ D * (A * D - B ^ 2) := by nlinarith
    have := nonneg_of_mul_nonneg_right h' hpos
    linarith
  · have h := key B (-(A + 1))
    rw [← hzero] at h ⊢
    have : B ^ 2 * (A + 2) ≤ 0 := by nlinarith
    have hB : B ^ 2 ≤ 0 := by
      by_contra hcon
      have hBpos : 0 < B ^ 2 := not_le.mp hcon
      nlinarith
    linarith

/-- **Fisher's criterion.** For every direction `v`, the squared separation
of the two means along `v` is at most `d' P d` times the within-class
variance along `v` (`d = m₁ - m₀`, `C` the covariance, `P` its inverse)... -/
theorem fisher_rayleigh (C P : Matrix p p K) (hC : Cᵀ = C) (hpsd : ∀ v, 0 ≤ maha C v)
    (hCP : C * P = 1) (d v : p → K) : (v ⬝ᵥ d) ^ 2 ≤ maha C v * maha P d := by
  have hd : C *ᵥ (P *ᵥ d) = d := by rw [mulVec_mulVec, hCP, one_mulVec]
  have h := maha_cauchy_schwarz C hC hpsd v (P *ᵥ d)
  have e : maha C (P *ᵥ d) = maha P d := by
    unfold maha; rw [hd, dotProduct_comm]
  rwa [hd, e] at h

/-- ...and Fisher's direction `v = P d` attains the bound, so it maximises
the ratio `(v · d)² / (v' C v)` of between- to within-class variance. -/
theorem fisher_rayleigh_eq (C P : Matrix p p K) (hCP : C * P = 1) (d : p → K) :
    ((P *ᵥ d) ⬝ᵥ d) ^ 2 = maha C (P *ᵥ d) * maha P d := by
  have hd : C *ᵥ (P *ᵥ d) = d := by rw [mulVec_mulVec, hCP, one_mulVec]
  unfold maha
  rw [hd, dotProduct_comm d (P *ᵥ d), pow_two]

/-! ### Posterior probabilities -/

theorem softmax_denom_pos [Nonempty ι] (s : ι → ℝ) : 0 < ∑ h, Real.exp (s h) :=
  Finset.sum_pos (fun h _ => Real.exp_pos _) Finset.univ_nonempty

theorem softmax_pos [Nonempty ι] (s : ι → ℝ) (g : ι) : 0 < softmax s g :=
  div_pos (Real.exp_pos _) (softmax_denom_pos s)

/-- The posteriors add up to one. -/
theorem softmax_sum [Nonempty ι] (s : ι → ℝ) : ∑ g, softmax s g = 1 := by
  unfold softmax
  rw [← Finset.sum_div]
  exact div_self (softmax_denom_pos s).ne'

/-- A term common to all classes does not change the posterior (the code
subtracts the largest score before exponentiating). -/
theorem softmax_add_const (s : ι → ℝ) (a : ℝ) (g : ι) :
    softmax (fun h => s h + a) g = softmax s g := by
  unfold softmax
  simp only [Real.exp_add]
  rw [← Finset.sum_mul, mul_div_mul_right _ _ (Real.exp_pos a).ne']

/-- The log posterior odds of two classes is the difference of their scores. -/
theorem log_softmax_div [Nonempty ι] (s : ι → ℝ) (g h : ι) :
    Real.log (softmax s g / softmax s h) = s g - s h := by
  unfold softmax
  rw [div_div_div_cancel_right₀ (softmax_denom_pos s).ne', ← Real.exp_sub, Real.log_exp]

theorem softmax_le_iff [Nonempty ι] (s : ι → ℝ) (g h : ι) :
    softmax s g ≤ softmax s h ↔ s g ≤ s h := by
  unfold softmax
  rw [div_le_div_iff_of_pos_right (softmax_denom_pos s), Real.exp_le_exp]

/-- The class with the largest posterior is the class with the largest score,
with the same tie-breaking. -/
theorem isPred_softmax [Nonempty ι] [LinearOrder ι] (s : ι → ℝ) (g : ι) :
    IsPred (softmax s) g ↔ IsPred s g :=
  isPred_congr (softmax_le_iff s) g

/-- Bayes' rule: the softmax of `log π g + a g` is `π g e^{a g} / Σ π h e^{a h}`. -/
theorem softmax_log_add (π a : ι → ℝ) (hπ : ∀ g, 0 < π g) (g : ι) :
    softmax (fun h => Real.log (π h) + a h) g
      = π g * Real.exp (a g) / ∑ h, π h * Real.exp (a h) := by
  unfold softmax
  simp only [Real.exp_add, Real.exp_log (hπ _)]

/-- The Gaussian density with squared Mahalanobis distance `d` and covariance
determinant `D`; `c` is the constant `(2π)^(-p/2)`. -/
noncomputable def gauss (c D d : ℝ) : ℝ := c / Real.sqrt D * Real.exp (-d / 2)

/-- **The posterior the code returns is the Gaussian posterior.** With scores
`log π g - log √(det Σ_g) - d g / 2` (`qda`; `d g` the squared Mahalanobis
distance to class `g`), the softmax is `π g φ_g(x) / Σ h, π h φ_h(x)`. -/
theorem softmax_eq_posterior (π D d : ι → ℝ) (c : ℝ) (hc : 0 < c) (hπ : ∀ g, 0 < π g)
    (hD : ∀ g, 0 < D g) (g : ι) :
    softmax (fun h => Real.log (π h) - Real.log (Real.sqrt (D h)) - d h / 2) g
      = π g * gauss c (D g) (d g) / ∑ h, π h * gauss c (D h) (d h) := by
  have e : ∀ h, Real.log (π h) - Real.log (Real.sqrt (D h)) - d h / 2
      = Real.log (π h) + (-Real.log (Real.sqrt (D h)) + -d h / 2) := fun h => by ring
  simp_rw [e]
  rw [softmax_log_add π _ hπ]
  have e2 : ∀ h, π h * gauss c (D h) (d h)
      = (π h * Real.exp (-Real.log (Real.sqrt (D h)) + -d h / 2)) * c := by
    intro h
    unfold gauss
    rw [Real.exp_add, Real.exp_neg, Real.exp_log (Real.sqrt_pos.mpr (hD h))]
    field_simp
  simp_rw [e2]
  rw [← Finset.sum_mul, mul_div_mul_right _ _ hc.ne']

/-- The same for `lda`, where the covariance is common to the classes and its
determinant is left out of the score. -/
theorem softmax_eq_posterior_lda (π d : ι → ℝ) (c D : ℝ) (hc : 0 < c) (hπ : ∀ g, 0 < π g)
    (hD : 0 < D) (g : ι) :
    softmax (fun h => Real.log (π h) - d h / 2) g
      = π g * gauss c D (d g) / ∑ h, π h * gauss c D (d h) := by
  rw [← softmax_eq_posterior π (fun _ => D) d c hc hπ (fun _ => hD),
    ← softmax_add_const _ (-Real.log (Real.sqrt D))]
  congr 1
  funext h
  ring

end RR.Lda
