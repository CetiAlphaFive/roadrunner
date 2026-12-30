import RR.Lda.Basic
import RR.Lda.Score
import RR.Lda.Invariance
import RR.Enet.Coord

/-!
# Penalised linear discriminant analysis: the problem `plda()` poses

`plda()` (R/plda.R, src/plda.cpp; Witten and Tibshirani 2011) standardises
every predictor by its overall mean and its within-class standard deviation
(divisor `n`), and works with the class means `M` of the standardised data
and the class proportions `π`. Everything the solver uses is the
between-class matrix

  `between π M = Σ g, π g • M g (M g)'`      (`B' B` in the code),

where the code's `B` is `M` with row `g` multiplied by `√(n_g / n)`. A
discriminant vector `β` (in standardised coordinates) is sought to make

  `crit A lo hi d λ λ₂ β = β' A β - d (λ Σ j, |β j| + λ₂ Σ k, |β (hi k) - β (lo k)|)`

large subject to `β ⬝ᵥ β ≤ 1`; `A` is `between π M` for the first vector and
a deflated matrix for the later ones (`Deflate.lean`), `d` is the largest
eigenvalue of `A`, and `lo`, `hi` list the pairs of neighbouring predictors
(the fused penalty; absent for `penalty = "L1"`).

This file has the definitions, the facts about the standardisation and the
between-class matrix, the two-class case, and the invariances of the inputs
of the solver. `Step.lean` has the iteration.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Plda

open Finset Matrix
open RR.Lda (count classSum classMean centred withinScatter maha propPrior)
open RR.Enet (soft)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n n' p r ι ι' : Type*} [Fintype n] [Fintype n'] [Fintype p] [Fintype r]
variable [Fintype ι] [Fintype ι'] [DecidableEq ι] [DecidableEq ι']

/-! ### Definitions -/

/-- Overall mean of predictor `j` (`$mu`). -/
def mu (X : Matrix n p K) (j : p) : K := (∑ i, X i j) / (Fintype.card n : K)

/-- Within-class variance of predictor `j`, divisor `n`. `$sdw` is its square
root (unless the predictor is constant within every class). -/
def wvar (X : Matrix n p K) (y : n → ι) (j : p) : K :=
  withinScatter X y j j / (Fintype.card n : K)

/-- `s` is the vector of within-class standard deviations (`$sdw`) in the
regular case. -/
def IsSd (X : Matrix n p K) (y : n → ι) (s : p → K) : Prop :=
  ∀ j, 0 < s j ∧ s j ^ 2 = wvar X y j

/-- A standardised row: `(x - mu) / s`. -/
def zscore (m s x : p → K) : p → K := fun j => (x j - m j) / s j

/-- Class means of the standardised data (`$cmeans`; `M` in `PldaPrep`). -/
def stdMean (X : Matrix n p K) (y : n → ι) (s : p → K) (g : ι) : p → K :=
  zscore (mu X) s (classMean X y g)

/-- The code's `B`: row `g` of `M` times `rt g`, where `rt g = √(n_g / n)`. -/
def bmat (rt : ι → K) (M : ι → p → K) : Matrix ι p K := fun g j => rt g * M g j

/-- The between-class matrix `Σ g, π g • M g (M g)'` (`B' B`; never formed). -/
def between (π : ι → K) (M : ι → p → K) : Matrix p p K :=
  ∑ g, π g • vecMulVec (M g) (M g)

/-- The lasso penalty `Σ j, |b j|`. -/
def l1 (b : p → K) : K := ∑ j, |b j|

/-- The fusion penalty `Σ k, |b (hi k) - b (lo k)|` over the pairs
`(lo k, hi k)`; in the code the pairs are the neighbours `(j, j + 1)`. -/
def tv (lo hi : r → p) (b : p → K) : K := ∑ k, |b (hi k) - b (lo k)|

/-- `τ₁ Σ |b j| + τ₂ Σ |b (hi k) - b (lo k)|`. -/
def pen (lo hi : r → p) (τ₁ τ₂ : K) (b : p → K) : K := τ₁ * l1 b + τ₂ * tv lo hi b

/-- The criterion the code evaluates (`crit` in `plda_discriminant`). -/
def crit (A : Matrix p p K) (lo hi : r → p) (d lam lam2 : K) (b : p → K) : K :=
  maha A b - d * pen lo hi lam lam2 b

/-- The criterion with the lasso penalty only. -/
def critL1 (A : Matrix p p K) (d lam : K) (b : p → K) : K := maha A b - d * (lam * l1 b)

/-- Soft threshold of every entry (`soft_threshold`). -/
def softv (τ : K) (u : p → K) : p → K := fun j => soft τ (u j)

/-- `(d, v)` is a leading eigenpair of `A` with `v` of unit length: the
starting direction of the iteration and the scale `d` of the penalty. -/
structure IsLead (A : Matrix p p K) (d : K) (v : p → K) : Prop where
  eig : A *ᵥ v = d • v
  unit : v ⬝ᵥ v = 1
  top : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)

/-- The sign convention of the starting direction: the first of the entries
largest in size is positive. -/
def SignOK [LinearOrder p] (v : p → K) : Prop :=
  ∃ j, 0 < v j ∧ (∀ k, |v k| ≤ |v j|) ∧ ∀ k, k < j → |v k| < |v j|

/-! ### The penalty -/

theorem l1_nonneg (b : p → K) : 0 ≤ l1 b := Finset.sum_nonneg fun _ _ => abs_nonneg _

theorem tv_nonneg (lo hi : r → p) (b : p → K) : 0 ≤ tv lo hi b :=
  Finset.sum_nonneg fun _ _ => abs_nonneg _

theorem l1_smul {c : K} (hc : 0 ≤ c) (b : p → K) : l1 (c • b) = c * l1 b := by
  simp [l1, Finset.mul_sum, abs_mul, abs_of_nonneg hc]

theorem tv_smul (lo hi : r → p) {c : K} (hc : 0 ≤ c) (b : p → K) :
    tv lo hi (c • b) = c * tv lo hi b := by
  simp [tv, Finset.mul_sum, ← mul_sub, abs_mul, abs_of_nonneg hc]

/-- The penalty is positively homogeneous. -/
theorem pen_smul (lo hi : r → p) (τ₁ τ₂ : K) {c : K} (hc : 0 ≤ c) (b : p → K) :
    pen lo hi τ₁ τ₂ (c • b) = c * pen lo hi τ₁ τ₂ b := by
  simp only [pen, l1_smul hc, tv_smul lo hi hc]; ring

theorem pen_zero (lo hi : r → p) (τ₁ τ₂ : K) : pen lo hi τ₁ τ₂ 0 = 0 := by
  simp [pen, l1, tv]

theorem pen_scale (lo hi : r → p) (a τ₁ τ₂ : K) (b : p → K) :
    pen lo hi (a * τ₁) (a * τ₂) b = a * pen lo hi τ₁ τ₂ b := by
  simp only [pen]; ring

/-- Without pairs, or with `λ₂ = 0`, the criterion is the lasso one. -/
theorem crit_lam2_zero (A : Matrix p p K) (lo hi : r → p) (d lam : K) (b : p → K) :
    crit A lo hi d lam 0 b = critL1 A d lam b := by
  simp [crit, critL1, pen]

/-! ### The between-class matrix -/

theorem between_apply (π : ι → K) (M : ι → p → K) (j k : p) :
    between π M j k = ∑ g, π g * (M g j * M g k) := by
  simp [between, Matrix.sum_apply, vecMulVec_apply]

theorem between_transpose (π : ι → K) (M : ι → p → K) : (between π M)ᵀ = between π M := by
  ext j k
  simp only [transpose_apply, between_apply]
  exact Finset.sum_congr rfl fun g _ => by ring

/-- `b' (between π M) b = Σ g, π g (M g · b)²`: the variance between the
classes of the projection on `b`. -/
theorem maha_between (π : ι → K) (M : ι → p → K) (b : p → K) :
    maha (between π M) b = ∑ g, π g * (M g ⬝ᵥ b) ^ 2 := by
  unfold maha between
  rw [Matrix.sum_mulVec, dotProduct_sum]
  refine Finset.sum_congr rfl fun g _ => ?_
  rw [smul_mulVec, vecMulVec_mulVec, dotProduct_smul, dotProduct_comm b]
  simp [pow_two]

theorem maha_between_nonneg (π : ι → K) (hπ : ∀ g, 0 ≤ π g) (M : ι → p → K) (b : p → K) :
    0 ≤ maha (between π M) b := by
  rw [maha_between]
  exact Finset.sum_nonneg fun g _ => mul_nonneg (hπ g) (sq_nonneg _)

/-- A way to show that `d` bounds the quadratic form of `A` on the unit ball
(the last condition of `IsLead`): write `d • 1 - A` as a nonnegative
combination of squares. -/
theorem top_of_between [DecidableEq p] {A : Matrix p p K} {d : K} (w : ι → K) (C : ι → p → K)
    (hw : ∀ k, 0 ≤ w k) (h : d • (1 : Matrix p p K) - A = between w C) (x : p → K) :
    maha A x ≤ d * (x ⬝ᵥ x) := by
  have := maha_between_nonneg w hw C x
  rw [← h] at this
  simp only [maha, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul,
    smul_eq_mul] at this ⊢
  linarith

/-- The matrix the code works with, `B' B`, is the between-class matrix. -/
theorem bmat_transpose_mul (rt π : ι → K) (h : ∀ g, rt g ^ 2 = π g) (M : ι → p → K) :
    (bmat rt M)ᵀ * bmat rt M = between π M := by
  ext j k
  simp only [Matrix.mul_apply, transpose_apply, bmat, between_apply]
  exact Finset.sum_congr rfl fun g _ => by rw [← h g]; ring

/-- The standardised class means, weighted by the class proportions, add up to
zero: the data are centred at the overall mean. -/
theorem stdMean_centred (X : Matrix n p K) (y : n → ι) (s : p → K) (j : p) :
    ∑ g, propPrior y g * stdMean X y s g j = 0 := by
  by_cases hn : (Fintype.card n : K) = 0
  · simp [propPrior, hn]
  have h1 := RR.Lda.grandMean_propPrior X y j
  unfold RR.Lda.grandMean at h1
  have h2 : ∑ g, propPrior (K := K) y g = 1 := by
    unfold propPrior
    rw [← Finset.sum_div, RR.Lda.count_sum]
    exact div_self hn
  have e : ∀ g, propPrior y g * stdMean X y s g j
      = (propPrior y g * classMean X y g j - propPrior y g * mu X j) / s j := by
    intro g; simp only [stdMean, zscore]; ring
  simp_rw [e]
  rw [← Finset.sum_div, Finset.sum_sub_distrib, ← Finset.sum_mul, h1, h2]
  simp [mu]

theorem wvar_nonneg (X : Matrix n p K) (y : n → ι) (j : p) : 0 ≤ wvar X y j := by
  unfold wvar
  rw [RR.Lda.withinScatter_apply]
  exact div_nonneg (Finset.sum_nonneg fun i _ => mul_self_nonneg _) (Nat.cast_nonneg _)

/-- Total variance = within-class variance + between-class variance, for every
predictor (all with divisor `n`). The code uses the total standard deviation
when a predictor is constant within every class. -/
theorem total_var (X : Matrix n p K) (y : n → ι) (j : p) :
    (∑ i, (X i j - mu X j) ^ 2) / (Fintype.card n : K)
      = wvar X y j + ∑ g, propPrior y g * (classMean X y g j - mu X j) ^ 2 := by
  have h := RR.Lda.total_scatter X y (mu X) j j
  simp only [← pow_two] at h
  rw [h, add_div, Finset.sum_div]
  congr 1
  exact Finset.sum_congr rfl fun g _ => by simp only [propPrior]; ring

/-- After standardisation by the within-class standard deviation, the diagonal
of the between-class matrix is (total variance) / (within variance) - 1. -/
theorem between_diag (X : Matrix n p K) (y : n → ι) (s : p → K) (hs : IsSd X y s) (j : p) :
    between (propPrior y) (stdMean X y s) j j
      = (∑ i, (X i j - mu X j) ^ 2) / (Fintype.card n : K) / wvar X y j - 1 := by
  obtain ⟨hpos, hsq⟩ := hs j
  have hw : wvar X y j ≠ 0 := by rw [← hsq]; positivity
  rw [total_var X y j, between_apply, add_div, div_self hw, add_sub_cancel_left, Finset.sum_div]
  refine Finset.sum_congr rfl fun g _ => ?_
  simp only [stdMean, zscore]
  rw [← hsq]
  field_simp

/-! ### The problem in the units of the data -/

/-- In the original units, with `b j = β j / s j` the coefficients applied to
the centred data: the quadratic form is that of the between-class covariance
of the raw class means, ... -/
theorem maha_between_orig (π : ι → K) (m : ι → p → K) (c s β : p → K) :
    maha (between π fun g => zscore c s (m g)) β
      = maha (between π fun g => m g - c) (fun j => β j / s j) := by
  rw [maha_between, maha_between]
  refine Finset.sum_congr rfl fun g _ => ?_
  congr 2
  simp only [dotProduct, zscore, Pi.sub_apply]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- ... the lasso penalty is `Σ j, s j |b j|`, ... -/
theorem l1_orig (s β : p → K) (hs : ∀ j, 0 < s j) :
    l1 β = ∑ j, s j * |β j / s j| := by
  unfold l1
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [abs_div, abs_of_pos (hs j)]
  field_simp [(hs j).ne']

/-- ... and the constraint `β ⬝ᵥ β ≤ 1` is `b' diag(within variance) b ≤ 1`. -/
theorem norm_orig (X : Matrix n p K) (y : n → ι) (s : p → K) (hs : IsSd X y s) (β : p → K) :
    β ⬝ᵥ β = ∑ j, wvar X y j * (β j / s j) ^ 2 := by
  unfold dotProduct
  refine Finset.sum_congr rfl fun j _ => ?_
  obtain ⟨hpos, hsq⟩ := hs j
  rw [← hsq]
  field_simp [hpos.ne']

/-! ### Two classes -/

/-- With two classes the between-class matrix has rank one:
`π₀ π₁ δ δ'`, `δ` the difference of the standardised class means. -/
theorem between_two (π : Fin 2 → K) (M : Fin 2 → p → K) (hπ : π 0 + π 1 = 1)
    (hM : ∀ j, π 0 * M 0 j + π 1 * M 1 j = 0) :
    between π M = (π 0 * π 1) • vecMulVec (M 0 - M 1) (M 0 - M 1) := by
  ext j k
  have h0 : ∀ j, M 0 j = π 1 * (M 0 j - M 1 j) := fun j => by
    have := hM j
    have e : M 0 j = (π 0 + π 1) * M 0 j := by rw [hπ, one_mul]
    linear_combination e + this
  have h1 : ∀ j, M 1 j = -(π 0 * (M 0 j - M 1 j)) := fun j => by
    have := hM j
    have e : M 1 j = (π 0 + π 1) * M 1 j := by rw [hπ, one_mul]
    linear_combination e + this
  simp only [between_apply, Fin.sum_univ_two, Matrix.smul_apply, vecMulVec_apply, Pi.sub_apply,
    smul_eq_mul]
  have e : π 0 * (M 0 j * M 0 k) + π 1 * (M 1 j * M 1 k)
      = (π 0 + π 1) * (π 0 * π 1 * ((M 0 j - M 1 j) * (M 0 k - M 1 k))) := by
    linear_combination (π 0 * M 0 k) * h0 j + (π 0 * π 1 * (M 0 j - M 1 j)) * h0 k
      + (π 1 * M 1 k) * h1 j - (π 1 * π 0 * (M 0 j - M 1 j)) * h1 k
  rw [e, hπ, one_mul]

/-- A rank-one matrix `κ δ δ'` has leading eigenvector `δ`, eigenvalue
`κ (δ · δ)`. -/
theorem rank_one_mulVec (κ : K) (δ x : p → K) :
    (κ • vecMulVec δ δ) *ᵥ x = (κ * (δ ⬝ᵥ x)) • δ := by
  funext j
  simp only [smul_mulVec, vecMulVec_mulVec, Pi.smul_apply, smul_eq_mul,
    MulOpposite.smul_eq_mul_unop, MulOpposite.unop_op]
  ring

theorem rank_one_maha (κ : K) (δ x : p → K) :
    maha (κ • vecMulVec δ δ) x = κ * (δ ⬝ᵥ x) ^ 2 := by
  unfold maha
  rw [rank_one_mulVec, dotProduct_smul, dotProduct_comm x δ]
  simp [pow_two, mul_assoc]

theorem rank_one_top (κ : K) (hκ : 0 ≤ κ) (δ x : p → K) :
    maha (κ • vecMulVec δ δ) x ≤ κ * (δ ⬝ᵥ δ) * (x ⬝ᵥ x) := by
  rw [rank_one_maha, mul_assoc]
  refine mul_le_mul_of_nonneg_left ?_ hκ
  have := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ δ x
  simpa [dotProduct, pow_two] using this

/-- **Two classes, no penalty.** The starting direction, which is also where
the iteration stays when `λ = 0`, is the difference `δ` of the standardised
class means scaled to unit length `c δ`, and `d = π₀ π₁ (δ · δ)`. -/
theorem two_class_lead (π : Fin 2 → K) (M : Fin 2 → p → K) (hπ : π 0 + π 1 = 1)
    (hπ0 : 0 ≤ π 0) (hπ1 : 0 ≤ π 1) (hM : ∀ j, π 0 * M 0 j + π 1 * M 1 j = 0) (c : K)
    (hc : (c • (M 0 - M 1)) ⬝ᵥ (c • (M 0 - M 1)) = 1) :
    IsLead (between π M) (π 0 * π 1 * ((M 0 - M 1) ⬝ᵥ (M 0 - M 1))) (c • (M 0 - M 1)) := by
  rw [between_two π M hπ hM]
  refine ⟨?_, hc, fun x => rank_one_top _ (mul_nonneg hπ0 hπ1) _ x⟩
  rw [rank_one_mulVec]
  funext j
  simp only [dotProduct_smul, Pi.smul_apply, smul_eq_mul]
  ring

/-- In the units of the data that direction is `(m₀ - m₁) / s²` entry by
entry: Fisher's direction when the within-class covariance is replaced by its
diagonal. -/
theorem two_class_orig (m0 m1 c s : p → K) (j : p) :
    (zscore c s m0 - zscore c s m1) j / s j = (m0 j - m1 j) / s j ^ 2 := by
  simp only [zscore, Pi.sub_apply]
  by_cases h : s j = 0
  · simp [h]
  · field_simp
    ring

/-- Fisher's criterion with a diagonal within-class covariance: for every
direction `v`, `(v · δ)² ≤ (Σ s² v²) (Σ δ² / s²)`, with equality at
`v = δ / s²` (`RR.Lda.fisher_rayleigh_eq`). -/
theorem fisher_diag [DecidableEq p] (s : p → K) (hs : ∀ j, s j ≠ 0) (δ v : p → K) :
    (v ⬝ᵥ δ) ^ 2 ≤ maha (diagonal fun j => s j ^ 2) v * maha (diagonal fun j => (s j ^ 2)⁻¹) δ := by
  refine RR.Lda.fisher_rayleigh _ _ (diagonal_transpose _) (fun w => ?_) ?_ δ v
  · simp only [maha, mulVec_diagonal, dotProduct]
    exact Finset.sum_nonneg fun j _ => by nlinarith [sq_nonneg (s j * w j)]
  · rw [diagonal_mul_diagonal, ← diagonal_one]
    congr 1; funext j
    exact mul_inv_cancel₀ (pow_ne_zero 2 (hs j))

/-! ### Invariances of what the solver is given -/

/-- Row order does not matter. -/
theorem mu_perm (e : n' ≃ n) (X : Matrix n p K) : mu (X.submatrix e id) = mu X := by
  funext j
  unfold mu
  rw [Fintype.card_congr e]
  congr 1
  exact Equiv.sum_comp e (fun i => X i j)

theorem wvar_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) :
    wvar (X.submatrix e id) (y ∘ e) = wvar X y := by
  funext j
  unfold wvar
  rw [RR.Lda.withinScatter_perm, Fintype.card_congr e]

theorem stdMean_perm (e : n' ≃ n) (X : Matrix n p K) (y : n → ι) (s : p → K) :
    stdMean (X.submatrix e id) (y ∘ e) s = stdMean X y s := by
  funext g
  unfold stdMean
  rw [RR.Lda.classMean_perm, mu_perm]

theorem propPrior_perm (e : n' ≃ n) (y : n → ι) :
    propPrior (K := K) (y ∘ e) = propPrior y := by
  funext g
  unfold propPrior
  rw [RR.Lda.count_perm, Fintype.card_congr e]

/-- Renaming the classes does not change the between-class matrix. -/
theorem between_relabel (e : ι ≃ ι') (π : ι → K) (M : ι → p → K) :
    between (π ∘ e.symm) (M ∘ e.symm) = between π M := by
  unfold between
  exact Equiv.sum_comp e.symm (fun g => π g • vecMulVec (M g) (M g))

/-- Predictor `j` replaced by `a j * x + b j`. -/
def rescale (a b : p → K) (X : Matrix n p K) : Matrix n p K := fun i j => a j * X i j + b j

theorem rescale_eq_affine [DecidableEq p] (a b : p → K) (X : Matrix n p K) :
    rescale a b X = RR.Lda.affine (diagonal a) b X := by
  funext i j
  simp [rescale, RR.Lda.affine, mulVec_diagonal]

theorem mu_rescale [Nonempty n] (a b : p → K) (X : Matrix n p K) (j : p) :
    mu (rescale a b X) j = a j * mu X j + b j := by
  have hn : (Fintype.card n : K) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  simp only [mu, rescale, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, nsmul_eq_mul]
  field_simp

theorem classMean_rescale (a b : p → K) (X : Matrix n p K) (y : n → ι) (g : ι)
    (h : count (K := K) y g ≠ 0) (j : p) :
    classMean (rescale a b X) y g j = a j * classMean X y g j + b j := by
  classical
  rw [rescale_eq_affine, RR.Lda.classMean_affine _ _ _ _ _ h]
  simp [mulVec_diagonal]

/-- The within-class variance is multiplied by `a²`, so the standard deviation
by `|a|`. -/
theorem wvar_rescale (a b : p → K) (X : Matrix n p K) (y : n → ι) (j : p) :
    wvar (rescale a b X) y j = a j ^ 2 * wvar X y j := by
  classical
  unfold wvar
  rw [rescale_eq_affine, RR.Lda.withinScatter_affine, diagonal_transpose, mul_diagonal,
    diagonal_mul]
  ring

/-- **Units do not matter.** If predictor `j` is replaced by `a j * x + b j`
and its scale by `a j * s j` (`a j > 0` when `s` is the standard deviation),
the standardised class means are the same. -/
theorem stdMean_rescale [Nonempty n] (a b : p → K) (ha : ∀ j, a j ≠ 0) (X : Matrix n p K)
    (y : n → ι) (s : p → K) (g : ι) (h : count (K := K) y g ≠ 0) :
    stdMean (rescale a b X) y (fun j => a j * s j) g = stdMean X y s g := by
  funext j
  simp only [stdMean, zscore]
  rw [classMean_rescale a b X y g h, mu_rescale]
  by_cases hs : s j = 0
  · simp [hs]
  · field_simp [ha j]
    ring

/-- With the scale `-a j * s j` (a predictor whose sign was flipped) the
standardised class means change sign. -/
theorem stdMean_rescale_neg [Nonempty n] (a b : p → K) (ha : ∀ j, a j ≠ 0)
    (X : Matrix n p K) (y : n → ι) (s : p → K) (g : ι) (h : count (K := K) y g ≠ 0) (j : p) :
    stdMean (rescale a b X) y (fun j => -(a j * s j)) g j = -stdMean X y s g j := by
  have := congrFun (stdMean_rescale a b ha X y s g h) j
  simp only [stdMean, zscore] at this ⊢
  rw [div_neg, this]

/-- A standardised row does not depend on the units either. -/
theorem zscore_rescale (a b : p → K) (ha : ∀ j, a j ≠ 0) (m s x : p → K) :
    zscore (fun j => a j * m j + b j) (fun j => a j * s j) (fun j => a j * x j + b j)
      = zscore m s x := by
  funext j
  simp only [zscore]
  by_cases hs : s j = 0
  · simp [hs]
  · field_simp [ha j]
    ring

end RR.Plda
