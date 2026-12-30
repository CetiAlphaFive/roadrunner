import RR.Ols.Basic

/-!
# Least squares: leverage, leave-one-out, covariance and the Cholesky route

Throughout, `A` stands for `(X'WX)⁻¹`; the hypothesis `gram w X * A = 1` says so.

* `hat`: the leverage `h i = w i * x i' A x i` (`$hatvalues`);
* `hat_nonneg`, `hat_le_one`, `hat_sum`: leverages lie in `[0, 1]` and add up
  to the number of columns;
* `loo_resid`: the residual of row `i` from a fit without row `i` is
  `r i / (1 - h i)`;
* `sandwich`, `vcovHC`: the robust covariance matrices of `ols_vcov_cpp`;
  `sandwich_const`: they reduce to the classical form when the squared
  residuals carry no information; `vcovHC_diag_nonneg`: their diagonals (the
  squared standard errors) are never negative;
* `chol_solve`, `chol_inv`, `chol_hat`, `chol_unscale`: the identities the
  Cholesky route of `ols_fit_cpp` relies on.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ols

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- Leverage (hat value) of row `i`: `w i * x i' A x i`. -/
def hat (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (i : ι) : K :=
  w i * ∑ j, X i j * (A *ᵥ X i) j

/-- The classical covariance matrix of the coefficients, `sigma2 * A`. -/
def vcov (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    Matrix κ κ K := sigma2 w X y β • A

/-- `A (X' diag(v) X) A`. -/
def sandwich (A : Matrix κ κ K) (v : ι → K) (X : ι → κ → K) : Matrix κ κ K :=
  A * gram v X * A

/-- The four heteroskedasticity-consistent variants. -/
inductive HC | HC0 | HC1 | HC2 | HC3
  deriving DecidableEq

/-- The leverage correction applied to the squared residual of row `i`
(`h` are the hat values, `n` and `p` the numbers of rows and columns). -/
def hcFactor (n p : K) (h : ι → K) : HC → ι → K
  | .HC0, _ => 1
  | .HC1, _ => n / (n - p)
  | .HC2, i => 1 / (1 - h i)
  | .HC3, i => 1 / (1 - h i) ^ 2

/-- The robust covariance matrix as `ols_vcov_cpp` computes it: the meat
weights are `(w i * r i)² * c i`. -/
def vcovHC (t : HC) (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (β : κ → K) : Matrix κ κ K :=
  sandwich A (fun i => (w i * resid X y β i) ^ 2
    * hcFactor (Fintype.card ι : K) (Fintype.card κ : K) (hat A w X) t i) X

/-! ### Leverage -/

private theorem hat_aux [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) (i : ι) :
    0 ≤ fit X (A *ᵥ X i) i ∧ w i * fit X (A *ᵥ X i) i ^ 2 ≤ fit X (A *ᵥ X i) i := by
  set u := A *ᵥ X i with hu
  have hGu : gram w X *ᵥ u = X i := by
    rw [hu, Matrix.mulVec_mulVec, hA, Matrix.one_mulVec]
  have hq := quad_eq w X u
  rw [hGu] at hq
  have hq' : fit X u i = ∑ k, w k * fit X u k ^ 2 := by
    rw [← hq]; unfold fit; exact sum_congr rfl fun j _ => mul_comm _ _
  constructor
  · rw [hq']; exact sum_nonneg fun k _ => mul_nonneg (hw k) (sq_nonneg _)
  · conv_rhs => rw [hq']
    exact single_le_sum (f := fun k => w k * fit X u k ^ 2)
      (fun k _ => mul_nonneg (hw k) (sq_nonneg _)) (mem_univ i)

theorem hat_eq (A : Matrix κ κ K) (w : ι → K) (X : ι → κ → K) (i : ι) :
    hat A w X i = w i * fit X (A *ᵥ X i) i := rfl

/-- Leverages are non-negative. -/
theorem hat_nonneg [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) (i : ι) : 0 ≤ hat A w X i := by
  rw [hat_eq]; exact mul_nonneg (hw i) (hat_aux hw hA i).1

/-- Leverages are at most one. -/
theorem hat_le_one [DecidableEq κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) (i : ι) : hat A w X i ≤ 1 := by
  rw [hat_eq]
  obtain ⟨h0, h1⟩ := hat_aux hw hA i
  set q := fit X (A *ᵥ X i) i
  by_contra hlt
  rw [not_le] at hlt
  have h2 : (w i * q) * (w i * q) ≤ w i * q := by
    have := mul_le_mul_of_nonneg_left h1 (hw i)
    calc (w i * q) * (w i * q) = w i * (w i * q ^ 2) := by ring
      _ ≤ w i * q := this
  nlinarith

/-- The leverages add up to the number of columns. -/
theorem hat_sum [DecidableEq κ] {w : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : gram w X * A = 1) : ∑ i, hat A w X i = (Fintype.card κ : K) := by
  have h1 : ∀ j, (A * gram w X) j j = 1 := by
    intro j; rw [mul_eq_one_comm.mp hA]; simp
  calc ∑ i, hat A w X i = ∑ j, (A * gram w X) j j := by
        unfold hat
        simp only [Matrix.mul_apply, Matrix.mulVec, dotProduct, gram_apply, mul_sum]
        rw [sum_comm]
        refine sum_congr rfl fun j _ => ?_
        rw [sum_comm]
        exact sum_congr rfl fun k _ => sum_congr rfl fun i _ => by ring
    _ = (Fintype.card κ : K) := by simp [h1]

/-! ### Leave one out -/

theorem score_update [DecidableEq ι] (w : ι → K) (X : ι → κ → K) (y : ι → K) (b : κ → K)
    (i : ι) (j : κ) :
    score w X y b j
      = score (Function.update w i 0) X y b j + w i * X i j * resid X y b i := by
  unfold score
  have : ∀ k, w k * X k j * resid X y b k
      = Function.update w i 0 k * X k j * resid X y b k
        + (if k = i then w i * X i j * resid X y b i else 0) := by
    intro k
    by_cases h : k = i
    · subst h; simp
    · simp [h]
  rw [sum_congr rfl (fun k _ => this k), sum_add_distrib, sum_ite_eq' univ i]
  simp

/-- Leave-one-out without refitting: if `b` is fitted with row `i` given
weight zero, then its residual at row `i` times `1 - h i` is the residual of
the full fit. -/
theorem loo_resid [DecidableEq ι] [DecidableEq κ] {w : ι → K} {X : ι → κ → K}
    {A : Matrix κ κ K} (hA : gram w X * A = 1) {y : ι → K} {β b : κ → K} (i : ι)
    (hβ : Normal w X y β) (hb : Normal (Function.update w i 0) X y b) :
    resid X y b i * (1 - hat A w X i) = resid X y β i := by
  set e := resid X y b i with he
  have hs : score w X y b = (w i * e) • X i := by
    funext j
    rw [score_update w X y b i j, hb j]
    simp only [Pi.smul_apply, smul_eq_mul]; ring
  have hGβ := (normal_iff w X y β).mp hβ
  have hG : gram w X *ᵥ (β - b) = score w X y b := by
    rw [Matrix.mulVec_sub, hGβ, score_eq]
  have hd : β - b = (w i * e) • (A *ᵥ X i) := by
    have := congrArg (A *ᵥ ·) hG
    simp only [Matrix.mulVec_mulVec, mul_eq_one_comm.mp hA, Matrix.one_mulVec] at this
    rw [this, hs, Matrix.mulVec_smul]
  have hf : fit X β i - fit X b i = w i * e * fit X (A *ᵥ X i) i := by
    rw [← fit_sub, hd, fit_smul]
  rw [hat_eq]
  have h1 : resid X y β i = y i - fit X β i := rfl
  have h2 : e = y i - fit X b i := rfl
  rw [h1]
  linear_combination hf + h2

/-! ### Covariance matrices -/

theorem gram_transpose (w : ι → K) (X : ι → κ → K) : (gram w X)ᵀ = gram w X := by
  ext j k; simp only [Matrix.transpose_apply, gram_apply]
  exact sum_congr rfl fun i _ => by ring

/-- The inverse of `X'WX` is symmetric. -/
theorem inv_transpose [DecidableEq κ] {w : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : gram w X * A = 1) : Aᵀ = A := by
  have h1 : A * gram w X = 1 := mul_eq_one_comm.mp hA
  have h2 : gram w X * Aᵀ = 1 := by
    have := congrArg Matrix.transpose h1
    rwa [Matrix.transpose_mul, gram_transpose, Matrix.transpose_one] at this
  calc Aᵀ = (A * gram w X) * Aᵀ := by rw [h1, Matrix.one_mul]
    _ = A := by rw [Matrix.mul_assoc, h2, Matrix.mul_one]

theorem gram_weightScale (s : K) (w : ι → K) (X : ι → κ → K) :
    gram (fun i => s * w i) X = s • gram w X := by
  ext j k
  simp only [gram_apply, Matrix.smul_apply, smul_eq_mul, mul_sum]
  exact sum_congr rfl fun i _ => by ring

/-- If the meat weights are a constant `s` times the fitting weights, the
sandwich is the classical form `s * (X'WX)⁻¹`. -/
theorem sandwich_const [DecidableEq κ] {w : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : gram w X * A = 1) (s : K) : sandwich A (fun i => s * w i) X = s • A := by
  unfold sandwich
  rw [gram_weightScale, Matrix.mul_smul, Matrix.smul_mul, mul_eq_one_comm.mp hA,
    Matrix.one_mul]

/-- A diagonal entry of the sandwich is a weighted sum of squares. -/
theorem sandwich_diag {A : Matrix κ κ K} (hA : Aᵀ = A) (v : ι → K) (X : ι → κ → K) (j : κ) :
    sandwich A v X j j = ∑ i, v i * fit X (fun a => A a j) i ^ 2 := by
  rw [← quad_eq v X (fun a => A a j)]
  have hs : ∀ a, A j a = A a j := fun a => by
    conv_lhs => rw [← hA]
    rfl
  simp only [sandwich, Matrix.mul_apply, Matrix.mulVec, dotProduct, sum_mul, mul_sum, hs]
  rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

/-- With non-negative meat weights the diagonal of the sandwich is non-negative. -/
theorem sandwich_diag_nonneg {A : Matrix κ κ K} (hA : Aᵀ = A) {v : ι → K}
    (hv : ∀ i, 0 ≤ v i) (X : ι → κ → K) (j : κ) : 0 ≤ sandwich A v X j j := by
  rw [sandwich_diag hA]
  exact sum_nonneg fun i _ => mul_nonneg (hv i) (sq_nonneg _)

/-- The variances reported by all four robust estimators are non-negative
(given at least as many rows as columns, for HC1). -/
theorem vcovHC_diag_nonneg [DecidableEq κ] (t : HC) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → K} {A : Matrix κ κ K} (hA : gram w X * A = 1)
    (hn : Fintype.card κ ≤ Fintype.card ι) (y : ι → K) (β : κ → K) (j : κ) :
    0 ≤ vcovHC t A w X y β j j := by
  unfold vcovHC
  apply sandwich_diag_nonneg (inv_transpose hA)
  intro i
  apply mul_nonneg (sq_nonneg _)
  have hn' : (Fintype.card κ : K) ≤ (Fintype.card ι : K) := by exact_mod_cast hn
  have hh := hat_le_one hw hA i
  cases t <;> simp only [hcFactor]
  · exact zero_le_one
  · exact div_nonneg (Nat.cast_nonneg _) (by linarith)
  · exact div_nonneg zero_le_one (by linarith)
  · exact div_nonneg zero_le_one (sq_nonneg _)

/-! ### The Cholesky route -/

/-- Two triangular solves with a factor `L` of `G = L L'` solve `G β = c`. -/
theorem chol_solve {G L : Matrix κ κ K} (hL : G = L * Lᵀ) {c z β : κ → K}
    (h1 : L *ᵥ z = c) (h2 : Lᵀ *ᵥ β = z) : G *ᵥ β = c := by
  rw [hL, ← Matrix.mulVec_mulVec, h2, h1]

/-- `(L L')⁻¹ = L⁻ᵀ L⁻¹`: how `$XtXinv` is formed from the factor. -/
theorem chol_inv [DecidableEq κ] {G L Li : Matrix κ κ K} (hL : G = L * Lᵀ)
    (hLi : L * Li = 1) : G * (Liᵀ * Li) = 1 := by
  have h : Lᵀ * Liᵀ = 1 := by
    rw [← Matrix.transpose_mul, mul_eq_one_comm.mp hLi, Matrix.transpose_one]
  rw [hL, Matrix.mul_assoc, ← Matrix.mul_assoc Lᵀ, h, Matrix.one_mul, hLi]

/-- The hat diagonal from the factor: if `L z = x` then `|z|² = x' G⁻¹ x`. -/
theorem chol_hat [DecidableEq κ] {G L A : Matrix κ κ K} (hL : G = L * Lᵀ)
    (hA : G * A = 1) {x z : κ → K} (hz : L *ᵥ z = x) :
    ∑ j, z j * z j = ∑ j, x j * (A *ᵥ x) j := by
  have h1 : Lᵀ * A * L = 1 := by
    have : L * (Lᵀ * A) = 1 := by rw [← Matrix.mul_assoc, ← hL, hA]
    exact mul_eq_one_comm.mp this
  have h2 : Lᵀ *ᵥ (A *ᵥ x) = z := by
    rw [← hz, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, h1, Matrix.one_mulVec]
  have h3 : x ⬝ᵥ (A *ᵥ x) = z ⬝ᵥ z := by
    calc x ⬝ᵥ (A *ᵥ x) = (L *ᵥ z) ⬝ᵥ (A *ᵥ x) := by rw [hz]
      _ = (A *ᵥ x) ⬝ᵥ (L *ᵥ z) := dotProduct_comm _ _
      _ = ((A *ᵥ x) ᵥ* L) ⬝ᵥ z := Matrix.dotProduct_mulVec _ _ _
      _ = (Lᵀ *ᵥ (A *ᵥ x)) ⬝ᵥ z := by rw [Matrix.mulVec_transpose]
      _ = z ⬝ᵥ z := by rw [h2]
  exact h3.symm

/-- The factor is computed for the Gram matrix with columns scaled to unit
length, `D G D = Ls Ls'` with `D = diag(1/s)`, and scaled back: `diag(s) Ls`
is a factor of `G` itself. -/
theorem chol_unscale [DecidableEq κ] {G Ls : Matrix κ κ K} {s : κ → K} (hs : ∀ j, s j ≠ 0)
    (h : Matrix.diagonal (fun j => (s j)⁻¹) * G * Matrix.diagonal (fun j => (s j)⁻¹)
      = Ls * Lsᵀ) :
    G = (Matrix.diagonal s * Ls) * (Matrix.diagonal s * Ls)ᵀ := by
  have hSD : Matrix.diagonal s * Matrix.diagonal (fun j => (s j)⁻¹) = (1 : Matrix κ κ K) := by
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1; funext j; exact mul_inv_cancel₀ (hs j)
  have hDS : Matrix.diagonal (fun j => (s j)⁻¹) * Matrix.diagonal s = (1 : Matrix κ κ K) :=
    mul_eq_one_comm.mp hSD
  rw [Matrix.transpose_mul, Matrix.diagonal_transpose, Matrix.mul_assoc,
    ← Matrix.mul_assoc Ls, ← h]
  simp only [Matrix.mul_assoc, hDS, Matrix.mul_one]
  rw [← Matrix.mul_assoc, hSD, Matrix.one_mul]

end RR.Ols
