import RR.Krls.Eigen
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Pow

/-!
# Kernels, predictions, scales, marginal effects

* `dot`, `sqdist`, `sqdist_eq`: the squared distance is
  `‖a‖² + ‖b‖² - 2 a'b` (`krls_pairwise_sqdist_cpp()`).
* `linKer`, `polyKer`, `gaussKer`: the three kinds of kernel; `kmat` the kernel
  matrix; `predS` the fitted function `x ↦ Σ j, k(x, X j) * c j` and `pred` the
  same on the original scale of the data.
* `linK_psd`, `poly1_psd`: the linear kernel matrix, and the degree-one
  polynomial one for `c ≥ 0`, are positive semidefinite.
* `gaussKer_symm`, `gaussKer_self`, `gaussKer_pos`, `gaussKer_le_one`,
  `gaussKer_const`: the facts about the Gaussian kernel the code relies on.
* `stdX_affine`, `sqdist_flip`, `dot_flip`, `pred_y_affine`, `obj_rowEquiv`,
  `obj_fiber`, `predS_fiber`: what does not change when columns or the
  response are shifted and rescaled, rows reordered or repeated.
* `gauss_hasDerivAt`, `poly_hasDerivAt`, `lin_slope`, `hasDerivAt_unstd`: the
  marginal effects the code reports are the partial derivatives of the fitted
  function; `derivMat_code`, `avgDeriv_linear`, `varAvgDeriv_eq`: the
  rearrangements `krls_deriv_cpp()` and `krls_avg_deriv_var_cpp()` use.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

section field

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι ι' κ : Type*} [Fintype ι] [Fintype ι'] [Fintype κ]

/-! ### Definitions -/

def dot (a b : κ → F) : F := ∑ k, a k * b k

def sqdist (a b : κ → F) : F := ∑ k, (a k - b k) ^ 2

/-- `whichkernel = "linear"`. -/
def linKer (a b : κ → F) : F := dot a b

/-- `whichkernel = "poly1"`, ..., `"poly4"`: `(a'b + c) ^ deg`. -/
def polyKer (c : F) (deg : ℕ) (a b : κ → F) : F := (dot a b + c) ^ deg

/-- The kernel matrix of the rows of `X` (`krls_kernel_cpp()`). -/
def kmat (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) : Matrix ι ι F :=
  Matrix.of fun i j => ker (X i) (X j)

/-- The fitted function on the standardised scale: `Σ j, k(x, X j) * c j`
(`krls_kernel_pred_cpp()` times the coefficients). -/
def predS (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) (c : ι → F) (x : κ → F) : F :=
  ∑ j, ker x (X j) * c j

/-- Standardising a row of predictors: subtract the column means `μ`, divide
by the column standard deviations `s`. -/
def stdX (μ s : κ → F) (x : κ → F) : κ → F := fun k => (x k - μ k) / s k

/-- Standardising the response. -/
def stdY (my sy : F) (y : ι → F) : ι → F := fun i => (y i - my) / sy

/-- The prediction on the original scale (`predict()`): `Xs` are the
standardised training rows. -/
def pred (ker : (κ → F) → (κ → F) → F) (μ s : κ → F) (my sy : F) (Xs : ι → κ → F) (c : ι → F)
    (x : κ → F) : F :=
  my + sy * predS ker Xs c (stdX μ s x)

/-- Pointwise marginal effects on the standardised scale for the Gaussian
kernel, from the kernel matrix (`krls_deriv_cpp()`). -/
def derivMat (σ : κ → F) (X : ι → κ → F) (K : Matrix ι ι F) (c : ι → F) (i : ι) (k : κ) : F :=
  -2 / σ k * ∑ j, (X i k - X j k) * K i j * c j

/-- Average marginal effect of column `k`. -/
def avgDeriv (σ : κ → F) (X : ι → κ → F) (K : Matrix ι ι F) (c : ι → F) (k : κ) : F :=
  (∑ i, derivMat σ X K c i k) / (Fintype.card ι : F)

/-- `u j = X j k * (K 1) j - (K X) j k`, the vector `krls_avg_deriv_var_cpp()`
builds for column `k`. -/
def derivU (X : ι → κ → F) (K : Matrix ι ι F) (k : κ) (j : ι) : F :=
  X j k * (K *ᵥ fun _ => 1) j - (K *ᵥ fun i => X i k) j

/-- Variance of the average marginal effect as the code computes it, for a
coefficient covariance matrix `Vc`. -/
def varAvgDeriv (σ : κ → F) (X : ι → κ → F) (K Vc : Matrix ι ι F) (k : κ) : F :=
  4 / σ k ^ 2 / (Fintype.card ι : F) ^ 2 * (derivU X K k ⬝ᵥ Vc *ᵥ derivU X K k)

/-- The gradient of a polynomial kernel fit on the standardised scale:
`Σ j, deg * (x'X j + c0) ^ (deg - 1) * X j k * c j` (`krls_deriv_cpp()`). -/
def polyGrad (c0 : F) (deg : ℕ) (X : ι → κ → F) (c : ι → F) (x : κ → F) (k : κ) : F :=
  ∑ j, (deg : F) * (dot x (X j) + c0) ^ (deg - 1) * X j k * c j

/-! ### Distances and the kernel matrices -/

theorem sqdist_eq (a b : κ → F) : sqdist a b = dot a a + dot b b - 2 * dot a b := by
  unfold sqdist dot
  rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun k _ => by ring

theorem sqdist_nonneg (a b : κ → F) : 0 ≤ sqdist a b :=
  sum_nonneg fun k _ => sq_nonneg _

theorem sqdist_self (a : κ → F) : sqdist a a = 0 := by simp [sqdist]

theorem sqdist_comm (a b : κ → F) : sqdist a b = sqdist b a :=
  sum_congr rfl fun k _ => by ring

theorem dot_comm (a b : κ → F) : dot a b = dot b a :=
  sum_congr rfl fun k _ => by ring

theorem predS_train (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) (c : ι → F) (i : ι) :
    predS ker X c (X i) = (kmat ker X *ᵥ c) i := rfl

theorem kmat_symm {ker : (κ → F) → (κ → F) → F} (h : ∀ a b, ker a b = ker b a)
    (X : ι → κ → F) : (kmat ker X).IsSymm := by
  ext i j; exact h _ _

/-- The linear kernel matrix `X X'` is positive semidefinite. -/
theorem linK_psd [DecidableEq κ] (X : ι → κ → F) : PSD (kmat linKer X) := by
  have : kmat linKer X = Matrix.of X * Matrix.diagonal (fun _ => (1 : F)) * (Matrix.of X)ᵀ := by
    ext i j
    simp [kmat, linKer, dot, Matrix.mul_apply]
  rw [this]
  exact psd_of_factor _ fun _ => zero_le_one

/-- The kernel matrix of `poly1`, `X X' + c`, is positive semidefinite for
`c ≥ 0`. -/
theorem poly1_psd [DecidableEq κ] (X : ι → κ → F) {c : F} (hc : 0 ≤ c) :
    PSD (kmat (polyKer c 1) X) := by
  refine ⟨kmat_symm (fun a b => by simp only [polyKer, dot_comm a b]) X, fun v => ?_⟩
  have h : v ⬝ᵥ kmat (polyKer c 1) X *ᵥ v
      = v ⬝ᵥ kmat linKer X *ᵥ v + c * (∑ i, v i) ^ 2 := by
    simp only [kmat, polyKer, linKer, Matrix.mulVec, dotProduct, Matrix.of_apply, pow_one,
      add_mul, sum_add_distrib, mul_add]
    congr 1
    rw [sq, mul_sum, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [mul_sum, sum_mul, mul_sum]
    exact sum_congr rfl fun j _ => by ring
  rw [h]
  exact add_nonneg ((linK_psd X).2 v) (mul_nonneg hc (sq_nonneg _))

/-! ### Shifting and rescaling columns and the response -/

/-- Standardised predictors after `x ↦ a x + b` in every column (with the new
means `a μ + b` and standard deviations `|a| s`): each column keeps its values
up to the sign of `a`. -/
theorem stdX_affine {a s : κ → F} (ha : ∀ k, a k ≠ 0) (hs : ∀ k, s k ≠ 0) (b μ x : κ → F) :
    stdX (fun k => a k * μ k + b k) (fun k => |a k| * s k) (fun k => a k * x k + b k)
      = fun k => a k / |a k| * stdX μ s x k := by
  funext k
  have h1 : |a k| ≠ 0 := abs_ne_zero.mpr (ha k)
  simp only [stdX]
  field_simp
  ring

theorem sign_sq {a : F} (ha : a ≠ 0) : (a / |a|) ^ 2 = 1 := by
  rw [div_pow, sq_abs]; exact div_self (pow_ne_zero 2 ha)

/-- Squared distances do not see sign changes of columns. -/
theorem sqdist_flip {e : κ → F} (he : ∀ k, e k ^ 2 = 1) (a b : κ → F) :
    sqdist (fun k => e k * a k) (fun k => e k * b k) = sqdist a b := by
  unfold sqdist
  exact sum_congr rfl fun k _ => by rw [← mul_sub, mul_pow, he k, one_mul]

/-- Nor do inner products. -/
theorem dot_flip {e : κ → F} (he : ∀ k, e k ^ 2 = 1) (a b : κ → F) :
    dot (fun k => e k * a k) (fun k => e k * b k) = dot a b := by
  unfold dot
  exact sum_congr rfl fun k _ => by
    rw [show e k * a k * (e k * b k) = e k ^ 2 * (a k * b k) by ring, he k, one_mul]

/-- Hence the squared distances between standardised rows, on which the
Gaussian kernel depends, are unchanged by shifting and rescaling columns. -/
theorem sqdist_colAffine {a s : κ → F} (ha : ∀ k, a k ≠ 0) (hs : ∀ k, s k ≠ 0)
    (b μ x z : κ → F) :
    sqdist (stdX (fun k => a k * μ k + b k) (fun k => |a k| * s k) (fun k => a k * x k + b k))
        (stdX (fun k => a k * μ k + b k) (fun k => |a k| * s k) (fun k => a k * z k + b k))
      = sqdist (stdX μ s x) (stdX μ s z) := by
  rw [stdX_affine ha hs, stdX_affine ha hs]
  exact sqdist_flip (fun k => sign_sq (ha k)) _ _

/-- And so are the inner products, on which the linear and polynomial kernels
depend. -/
theorem dot_colAffine {a s : κ → F} (ha : ∀ k, a k ≠ 0) (hs : ∀ k, s k ≠ 0)
    (b μ x z : κ → F) :
    dot (stdX (fun k => a k * μ k + b k) (fun k => |a k| * s k) (fun k => a k * x k + b k))
        (stdX (fun k => a k * μ k + b k) (fun k => |a k| * s k) (fun k => a k * z k + b k))
      = dot (stdX μ s x) (stdX μ s z) := by
  rw [stdX_affine ha hs, stdX_affine ha hs]
  exact dot_flip (fun k => sign_sq (ha k)) _ _

theorem predS_smul (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) (t : F) (c : ι → F)
    (x : κ → F) : predS ker X (fun j => t * c j) x = t * predS ker X c x := by
  unfold predS; rw [mul_sum]; exact sum_congr rfl fun j _ => by ring

/-- Replacing `y` by `a y + b` (`a ≠ 0`; the mean becomes `a my + b` and the
standard deviation `|a| sy`) replaces every prediction `p` by `a p + b`, for a
fixed `lam` and kernel. -/
theorem pred_y_affine (ker : (κ → F) → (κ → F) → F) (μ s : κ → F) (Xs : ι → κ → F)
    (Gi : Matrix ι ι F) {a sy : F} (ha : a ≠ 0) (hsy : sy ≠ 0) (b my : F) (y : ι → F)
    (x : κ → F) :
    pred ker μ s (a * my + b) (|a| * sy) Xs
        (coef Gi (stdY (a * my + b) (|a| * sy) (fun i => a * y i + b))) x
      = a * pred ker μ s my sy Xs (coef Gi (stdY my sy y)) x + b := by
  have h1 : |a| ≠ 0 := abs_ne_zero.mpr ha
  have h2 : stdY (a * my + b) (|a| * sy) (fun i => a * y i + b)
      = fun i => a / |a| * stdY my sy y i := by
    funext i; simp only [stdY]; field_simp; ring
  have h3 : coef Gi (fun i => a / |a| * stdY my sy y i)
      = fun j => a / |a| * coef Gi (stdY my sy y) j := by
    unfold coef
    rw [show (fun i => a / |a| * stdY my sy y i) = (a / |a|) • stdY my sy y from rfl,
      Matrix.mulVec_smul]
    rfl
  unfold pred
  rw [h2, h3, predS_smul]
  field_simp
  ring

/-! ### Row order and repeated rows -/

theorem kmat_comp (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) (g : ι' → ι) :
    kmat ker (fun i' => X (g i')) = (kmat ker X).submatrix g g := rfl

/-- Reordering the observations reorders the coefficients. -/
theorem obj_rowEquiv (e : ι' ≃ ι) (w : ι → F) (K : Matrix ι ι F) (y : ι → F) (lam : F)
    (c : ι → F) :
    obj (fun i' => w (e i')) (K.submatrix e e) (fun i' => y (e i')) lam (fun i' => c (e i'))
      = obj w K y lam c := by
  have h : ∀ i', (K.submatrix e e *ᵥ fun i' => c (e i')) i' = (K *ᵥ c) (e i') := by
    intro i'
    simp only [Matrix.mulVec, dotProduct, Matrix.submatrix_apply]
    exact Equiv.sum_comp e (fun j => K (e i') j * c j)
  unfold obj dotProduct
  simp only [h]
  rw [Equiv.sum_comp e (fun i => w i * (y i - (K *ᵥ c) i) ^ 2),
    Equiv.sum_comp e (fun i => c i * (K *ᵥ c) i)]

theorem mulVec_fiber [DecidableEq ι] (g : ι' → ι) (K : Matrix ι ι F) (c' : ι' → F) (i' : ι') :
    (K.submatrix g g *ᵥ c') i'
      = (K *ᵥ fun j => ∑ j' ∈ univ.filter (fun j' => g j' = j), c' j') (g i') := by
  simp only [Matrix.mulVec, dotProduct, Matrix.submatrix_apply]
  rw [← Finset.sum_fiberwise univ g]
  refine sum_congr rfl fun j _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun j' hj' => by rw [(mem_filter.mp hj').2]

/-- Repeated rows: a data set in which row `i` appears once for every `i'`
with `g i' = i` has the objective of the distinct rows with the weights and
the coefficients of the copies added up. So repeating a row is the same as
giving it a larger weight, at the level of the kernel matrix. -/
theorem obj_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (K : Matrix ι ι F) (y : ι → F)
    (lam : F) (c' : ι' → F) :
    obj w' (K.submatrix g g) (fun i' => y (g i')) lam c'
      = obj (fun i => ∑ i' ∈ univ.filter (fun i' => g i' = i), w' i') K y lam
          (fun i => ∑ i' ∈ univ.filter (fun i' => g i' = i), c' i') := by
  unfold obj dotProduct
  simp only [mulVec_fiber]
  congr 1
  · rw [← Finset.sum_fiberwise univ g]
    refine sum_congr rfl fun i _ => ?_
    rw [sum_mul]
    exact sum_congr rfl fun i' hi' => by rw [(mem_filter.mp hi').2]
  · congr 1
    rw [← Finset.sum_fiberwise univ g]
    refine sum_congr rfl fun i _ => ?_
    rw [sum_mul]
    exact sum_congr rfl fun i' hi' => by rw [(mem_filter.mp hi').2]

/-- The fitted function likewise only sees the summed coefficients of copies. -/
theorem predS_fiber [DecidableEq ι] (ker : (κ → F) → (κ → F) → F) (g : ι' → ι) (X : ι → κ → F)
    (c' : ι' → F) (x : κ → F) :
    predS ker (fun i' => X (g i')) c' x
      = predS ker X (fun i => ∑ i' ∈ univ.filter (fun i' => g i' = i), c' i') x := by
  unfold predS
  rw [← Finset.sum_fiberwise univ g]
  refine sum_congr rfl fun j _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun j' hj' => by simp only [(mem_filter.mp hj').2]

/-! ### Marginal effects: the algebra -/

/-- The form `krls_deriv_cpp()` evaluates: `X i k * (K c) i - (K diag(c) X) i k`. -/
theorem derivMat_code (σ : κ → F) (X : ι → κ → F) (K : Matrix ι ι F) (c : ι → F) (i : ι)
    (k : κ) :
    derivMat σ X K c i k
      = -2 / σ k * (X i k * (K *ᵥ c) i - (K *ᵥ fun j => c j * X j k) i) := by
  unfold derivMat
  congr 1
  simp only [Matrix.mulVec, dotProduct]
  rw [mul_sum, ← sum_sub_distrib]
  exact sum_congr rfl fun j _ => by ring

/-- The average marginal effect is linear in the coefficients, with weights
`2 / (σ k n) * u j`. -/
theorem avgDeriv_linear {K : Matrix ι ι F} (hK : K.IsSymm) (σ : κ → F) (X : ι → κ → F)
    (c : ι → F) (k : κ) :
    avgDeriv σ X K c k
      = (fun j => 2 / (σ k * (Fintype.card ι : F)) * derivU X K k j) ⬝ᵥ c := by
  have hsym : ∀ i j, K i j = K j i := fun i j => by
    have := congrFun (congrFun hK.eq j) i; rw [Matrix.transpose_apply] at this; exact this
  unfold avgDeriv derivMat derivU dotProduct
  simp only [Matrix.mulVec, dotProduct, mul_one]
  rw [← mul_sum, sum_comm]
  have : ∀ j, ∑ i, (X i k - X j k) * K i j * c j
      = -((X j k * ∑ i, K j i - ∑ i, K j i * X i k) * c j) := by
    intro j
    rw [mul_sum, ← sum_sub_distrib, sum_mul, ← sum_neg_distrib]
    exact sum_congr rfl fun i _ => by rw [hsym i j]; ring
  rw [sum_congr rfl fun j _ => this j, sum_neg_distrib]
  rw [show ∀ a b n : F, -2 / a * -b / n = 2 / (a * n) * b from fun a b n => by
    rw [div_mul_eq_mul_div, div_div, div_mul_eq_mul_div]; ring, mul_sum]
  exact sum_congr rfl fun j _ => by ring

/-- So the variance the code reports is the variance of that linear
combination under the coefficient covariance `Vc`. -/
theorem varAvgDeriv_eq (σ : κ → F) (X : ι → κ → F) (K Vc : Matrix ι ι F) (k : κ) :
    varAvgDeriv σ X K Vc k
      = (fun j => 2 / (σ k * (Fintype.card ι : F)) * derivU X K k j)
        ⬝ᵥ Vc *ᵥ (fun j => 2 / (σ k * (Fintype.card ι : F)) * derivU X K k j) := by
  unfold varAvgDeriv
  rw [show (fun j => 2 / (σ k * (Fintype.card ι : F)) * derivU X K k j)
      = (2 / (σ k * (Fintype.card ι : F))) • derivU X K k from rfl,
    Matrix.mulVec_smul, dotProduct_smul, smul_dotProduct, smul_eq_mul, smul_eq_mul, ← mul_assoc]
  congr 1
  ring

/-- Linear kernel: the fitted function has slope `Σ j, X j k * c j` in
coordinate `k` (the constant `krls_deriv_cpp()` fills column `k` with). -/
theorem lin_slope [DecidableEq κ] (X : ι → κ → F) (c : ι → F) (x : κ → F) (k : κ) (t : F) :
    predS linKer X c (Function.update x k t)
      = predS linKer X c x + (t - x k) * ∑ j, X j k * c j := by
  have h : ∀ z : κ → F, dot (Function.update x k t) z = dot x z + (t - x k) * z k := by
    intro z
    unfold dot
    rw [← Finset.add_sum_erase univ _ (mem_univ k), ← Finset.add_sum_erase univ (fun m => x m * z m)
      (mem_univ k), Function.update_self]
    rw [sum_congr rfl fun m hm => by rw [Function.update_of_ne (ne_of_mem_erase hm)]]
    ring
  unfold predS linKer
  simp only [h]
  rw [mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun j _ => by ring

end field

/-! ### The Gaussian kernel (real numbers) -/

section real

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The Gaussian kernel with one width per column:
`exp(-Σ k, (a k - b k)² / σ k)`. `krls()` uses the same width `σ` for every
column unless a vector `sigma` or `ard` is given. Note the divisor is `σ`, not
`2 σ²`. -/
noncomputable def gaussKer (σ : κ → ℝ) (a b : κ → ℝ) : ℝ :=
  Real.exp (-(∑ k, (a k - b k) ^ 2 / σ k))

/-- With one width it is `exp(-‖a - b‖² / σ)`. -/
theorem gaussKer_const (s : ℝ) (a b : κ → ℝ) :
    gaussKer (fun _ => s) a b = Real.exp (-(sqdist a b / s)) := by
  unfold gaussKer sqdist; rw [sum_div]

/-- And, by the distance identity, `exp(-(‖a‖² + ‖b‖² - 2 a'b) / σ)`, the form
the Nystrom route evaluates. -/
theorem gaussKer_const' (s : ℝ) (a b : κ → ℝ) :
    gaussKer (fun _ => s) a b = Real.exp (-((dot a a + dot b b - 2 * dot a b) / s)) := by
  rw [gaussKer_const, sqdist_eq]

theorem gaussKer_symm (σ : κ → ℝ) (a b : κ → ℝ) : gaussKer σ a b = gaussKer σ b a := by
  unfold gaussKer
  congr 2
  exact sum_congr rfl fun k _ => by ring

/-- The diagonal of the kernel matrix is one. -/
theorem gaussKer_self (σ : κ → ℝ) (a : κ → ℝ) : gaussKer σ a a = 1 := by
  simp [gaussKer]

theorem gaussKer_pos (σ : κ → ℝ) (a b : κ → ℝ) : 0 < gaussKer σ a b := Real.exp_pos _

theorem gaussKer_le_one {σ : κ → ℝ} (hσ : ∀ k, 0 < σ k) (a b : κ → ℝ) : gaussKer σ a b ≤ 1 := by
  unfold gaussKer
  rw [← Real.exp_zero]
  apply Real.exp_le_exp.mpr
  have : 0 ≤ ∑ k, (a k - b k) ^ 2 / σ k :=
    sum_nonneg fun k _ => div_nonneg (sq_nonneg _) (hσ k).le
  linarith

/-- Distinct points have kernel value below one. -/
theorem gaussKer_lt_one {σ : κ → ℝ} (hσ : ∀ k, 0 < σ k) {a b : κ → ℝ} (hab : a ≠ b) :
    gaussKer σ a b < 1 := by
  unfold gaussKer
  rw [← Real.exp_zero]
  apply Real.exp_lt_exp.mpr
  obtain ⟨k, hk⟩ : ∃ k, a k ≠ b k := by
    by_contra h; exact hab (funext fun k => not_not.mp fun hk => h ⟨k, hk⟩)
  have h1 : 0 < (a k - b k) ^ 2 / σ k := div_pos (by positivity [sub_ne_zero.mpr hk]) (hσ k)
  have h2 : (a k - b k) ^ 2 / σ k ≤ ∑ m, (a m - b m) ^ 2 / σ m :=
    single_le_sum (f := fun m => (a m - b m) ^ 2 / σ m)
      (fun m _ => div_nonneg (sq_nonneg _) (hσ m).le) (mem_univ k)
  linarith

/-- The gradient the code reports for the Gaussian kernel, on the
standardised scale: `Σ j, (-2 / σ k) * (x k - X j k) * k(x, X j) * c j`. -/
noncomputable def gaussGrad (σ : κ → ℝ) (X : ι → κ → ℝ) (c : ι → ℝ) (x : κ → ℝ) (k : κ) : ℝ :=
  ∑ j, -2 / σ k * (x k - X j k) * gaussKer σ x (X j) * c j

/-- At a training row it is `derivMat` of the kernel matrix. -/
theorem gaussGrad_train (σ : κ → ℝ) (X : ι → κ → ℝ) (c : ι → ℝ) (i : ι) (k : κ) :
    gaussGrad σ X c (X i) k = derivMat σ X (kmat (gaussKer σ) X) c i k := by
  unfold gaussGrad derivMat kmat
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by simp only [Matrix.of_apply]; ring

theorem gaussKer_update [DecidableEq κ] (σ : κ → ℝ) (x z : κ → ℝ) (k : κ) (t : ℝ) :
    gaussKer σ (Function.update x k t) z
      = Real.exp (-((t - z k) ^ 2 / σ k + ∑ m ∈ univ.erase k, (x m - z m) ^ 2 / σ m)) := by
  unfold gaussKer
  rw [← Finset.add_sum_erase univ _ (mem_univ k), Function.update_self]
  rw [sum_congr rfl fun m hm => by rw [Function.update_of_ne (ne_of_mem_erase hm)]]

/-- **The marginal effects are the partial derivatives of the fitted
function** (Gaussian kernel, standardised scale). -/
theorem gauss_hasDerivAt [DecidableEq κ] (σ : κ → ℝ) (X : ι → κ → ℝ) (c : ι → ℝ) (x : κ → ℝ)
    (k : κ) :
    HasDerivAt (fun t => predS (gaussKer σ) X c (Function.update x k t)) (gaussGrad σ X c x k)
      (x k) := by
  unfold predS gaussGrad
  apply HasDerivAt.fun_sum
  intro j _
  simp only [gaussKer_update]
  have hx : gaussKer σ x (X j)
      = Real.exp (-((x k - X j k) ^ 2 / σ k + ∑ m ∈ univ.erase k, (x m - X j m) ^ 2 / σ m)) := by
    rw [← gaussKer_update σ x (X j) k (x k), Function.update_eq_self]
  rw [hx]
  have h1 : HasDerivAt (fun t : ℝ => (t - X j k) ^ 2 / σ k
      + ∑ m ∈ univ.erase k, (x m - X j m) ^ 2 / σ m)
      ((2 * (x k - X j k) ^ (2 - 1) * 1) / σ k) (x k) :=
    ((((hasDerivAt_id' (x k)).sub_const (X j k)).pow 2).div_const (σ k)).add_const _
  have h2 := (h1.fun_neg.exp).mul_const (c j)
  convert h2 using 1
  simp only [mul_one]
  ring

/-- It is the partial derivative of the fitted function. -/
theorem poly_hasDerivAt [DecidableEq κ] (c0 : ℝ) (deg : ℕ) (X : ι → κ → ℝ) (c : ι → ℝ)
    (x : κ → ℝ) (k : κ) :
    HasDerivAt (fun t => predS (polyKer c0 deg) X c (Function.update x k t))
      (polyGrad c0 deg X c x k) (x k) := by
  have h : ∀ (t : ℝ) (z : κ → ℝ),
      dot (Function.update x k t) z = t * z k + ∑ m ∈ univ.erase k, x m * z m := by
    intro t z
    unfold dot
    rw [← Finset.add_sum_erase univ _ (mem_univ k), Function.update_self]
    rw [sum_congr rfl fun m hm => by rw [Function.update_of_ne (ne_of_mem_erase hm)]]
  unfold predS polyGrad polyKer
  apply HasDerivAt.fun_sum
  intro j _
  simp only [h]
  have hx : dot x (X j) = x k * X j k + ∑ m ∈ univ.erase k, x m * X j m := by
    rw [← h (x k) (X j), Function.update_eq_self]
  rw [hx]
  have h1 : HasDerivAt (fun t : ℝ => t * X j k + ∑ m ∈ univ.erase k, x m * X j m + c0)
      (1 * X j k) (x k) :=
    (((hasDerivAt_id' (x k)).mul_const (X j k)).add_const _).add_const _
  have h2 := (h1.pow deg).mul_const (c j)
  convert h2 using 1
  ring

/-- Back to the original scale: if `f` has derivative `f'` at the standardised
point, then `t ↦ my + sy * f((t - μ) / s)` has derivative `sy / s * f'`. This
is the factor `sd(y) / sd(x k)` applied to `$derivatives`. -/
theorem hasDerivAt_unstd {f : ℝ → ℝ} {f' : ℝ} (μ s my sy x : ℝ)
    (hf : HasDerivAt f f' ((x - μ) / s)) :
    HasDerivAt (fun t => my + sy * f ((t - μ) / s)) (sy / s * f') x := by
  have h1 : HasDerivAt (fun t : ℝ => (t - μ) / s) (1 / s) x :=
    ((hasDerivAt_id' x).sub_const μ).div_const s
  have h2 : HasDerivAt (fun t => my + sy * f ((t - μ) / s)) (sy * (f' * (1 / s))) x :=
    ((hf.comp x h1).const_mul sy).const_add my
  exact h2.congr_deriv (by ring)

end real

end RR.Krls
