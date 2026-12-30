import RR.Krls.Basic

/-!
# The eigendecomposition route

`krls()` never inverts `K + lam I`. It decomposes `K = Q diag(d) Q'` once
(`krls_eig_cpp()`; `Q` orthogonal, its columns the eigenvectors) and then
every quantity, for every `lam` tried by the search, is a sum over the
eigenvalues. Here `Q` is any square matrix with `Q Q' = 1` and
`K = Q diag(d) Q'`; `eigM Q a` is `Q diag(a) Q'`.

* `eig_inv`: `Q diag(1 / (d + lam)) Q'` is the inverse of `K + lam I`;
* `eig_coef`: the coefficients are `Q ((Q' y) / (d + lam))`;
* `eig_ginv_diag`: the diagonal of the inverse is `Σ k, Q i k ^ 2 / (d k + lam)`;
* `eig_looLoss`: so `krls_loo_loss_cpp()` computes `looLoss`;
* `eig_hat`, `eig_trace`: the smoother matrix is `Q diag(d / (d + lam)) Q'`
  and its trace, the effective degrees of freedom, is `Σ k, d k / (d k + lam)`;
* `eig_vcov_c`, `eig_vcov_fitted`: the two covariance matrices;
* `eig_rss`: the residual sum of squares in the form the GCV criterion uses;
* `eig_psd`: non-negative eigenvalues make `K` positive semidefinite;
* `eig_quad`: `u' (Q diag(a) Q') u = Σ k, a k * (Q' u) k ^ 2`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- `Q diag(a) Q'` (`krls_vdvt_cpp()`). -/
def eigM [DecidableEq κ] (Q : Matrix ι κ F) (a : κ → F) : Matrix ι ι F :=
  Q * Matrix.diagonal a * Qᵀ

/-- Coefficients by the eigen route: `Q ((Q' y) / (d + lam))` (`krls_solve_cpp()`). -/
def eigCoef (Q : Matrix ι κ F) (d : κ → F) (lam : F) (y : ι → F) : ι → F :=
  Q *ᵥ (fun k => (Qᵀ *ᵥ y) k / (d k + lam))

/-- Diagonal of `(K + lam I)⁻¹` by the eigen route (`diagGinv`). -/
def eigGinvDiag (Q : Matrix ι κ F) (d : κ → F) (lam : F) (i : ι) : F :=
  ∑ k, Q i k ^ 2 / (d k + lam)

/-- The leave-one-out loss as `krls_loo_loss_cpp()` computes it. -/
def eigLooLoss (Q : Matrix ι κ F) (d : κ → F) (lam : F) (y : ι → F) : F :=
  ∑ i, (eigCoef Q d lam y i / eigGinvDiag Q d lam i) ^ 2

/-- Effective degrees of freedom (`$Neffective`). -/
def effDf (d : κ → F) (lam : F) : F := ∑ k, d k / (d k + lam)

/-- The GCV criterion as `krls_gcv_loss_cpp()` computes it when no eigenvalue
is dropped (without the floor `1e-8` on the denominator). -/
def gcvLoss (Q : Matrix ι κ F) (d : κ → F) (lam : F) (y : ι → F) : F :=
  (∑ k, (lam / (d k + lam)) ^ 2 * (Qᵀ *ᵥ y) k ^ 2) / (Fintype.card ι : F)
    / (1 - effDf d lam / (Fintype.card ι : F)) ^ 2

theorem eigM_apply [DecidableEq κ] (Q : Matrix ι κ F) (a : κ → F) (i j : ι) :
    eigM Q a i j = ∑ k, Q i k * a k * Q j k := by
  unfold eigM
  rw [Matrix.mul_apply]
  exact sum_congr rfl fun k _ => by rw [Matrix.mul_diagonal, Matrix.transpose_apply]

theorem eigM_mul [DecidableEq κ] {Q : Matrix ι κ F} (hQ : Qᵀ * Q = 1) (a b : κ → F) :
    eigM Q a * eigM Q b = eigM Q (fun k => a k * b k) := by
  unfold eigM
  calc Q * Matrix.diagonal a * Qᵀ * (Q * Matrix.diagonal b * Qᵀ)
      = Q * Matrix.diagonal a * (Qᵀ * Q) * Matrix.diagonal b * Qᵀ := by
        simp only [Matrix.mul_assoc]
    _ = Q * (Matrix.diagonal a * Matrix.diagonal b) * Qᵀ := by
        rw [hQ, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = _ := by rw [Matrix.diagonal_mul_diagonal]

theorem eigM_add [DecidableEq κ] (Q : Matrix ι κ F) (a b : κ → F) :
    eigM Q a + eigM Q b = eigM Q (fun k => a k + b k) := by
  unfold eigM
  rw [← Matrix.diagonal_add, Matrix.mul_add, Matrix.add_mul]

theorem eigM_one [DecidableEq ι] [DecidableEq κ] {Q : Matrix ι κ F} (hQ : Q * Qᵀ = 1) :
    eigM Q (fun _ => 1) = 1 := by
  unfold eigM
  rw [show Matrix.diagonal (fun _ : κ => (1 : F)) = 1 from Matrix.diagonal_one, Matrix.mul_one, hQ]

theorem eigM_smul [DecidableEq κ] (Q : Matrix ι κ F) (t : F) (a : κ → F) :
    t • eigM Q a = eigM Q (fun k => t * a k) := by
  unfold eigM
  rw [show (fun k => t * a k) = t • a from rfl, Matrix.diagonal_smul, Matrix.mul_smul,
    Matrix.smul_mul]

theorem eigM_mulVec [DecidableEq κ] (Q : Matrix ι κ F) (a : κ → F) (y : ι → F) :
    eigM Q a *ᵥ y = Q *ᵥ (fun k => a k * (Qᵀ *ᵥ y) k) := by
  unfold eigM
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
  congr 1; funext k; rw [Matrix.mulVec_diagonal]

/-- `u' (Q diag(a) Q') u = Σ k, a k * (Q' u) k ^ 2`. -/
theorem eig_quad [DecidableEq κ] (Q : Matrix ι κ F) (a : κ → F) (u : ι → F) :
    u ⬝ᵥ eigM Q a *ᵥ u = ∑ k, a k * (Qᵀ *ᵥ u) k ^ 2 := by
  rw [eigM_mulVec, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose]
  unfold dotProduct
  exact sum_congr rfl fun k _ => by ring

/-- Non-negative eigenvalues make the kernel matrix positive semidefinite. -/
theorem eig_psd [DecidableEq κ] (Q : Matrix ι κ F) {d : κ → F} (hd : ∀ k, 0 ≤ d k) :
    PSD (eigM Q d) := psd_of_factor Q hd

section square

variable [DecidableEq ι] {Q : Matrix ι ι F} {d : ι → F} {lam : F}

/-- `K + lam I = Q diag(d + lam) Q'`. -/
theorem eig_shift (hQ : Q * Qᵀ = 1) (d : ι → F) (lam : F) :
    eigM Q d + lam • (1 : Matrix ι ι F) = eigM Q (fun k => d k + lam) := by
  rw [← eigM_one hQ, eigM_smul, eigM_add]; simp

/-- The inverse of `K + lam I` is `Q diag(1 / (d + lam)) Q'`. -/
theorem eig_inv (hQ : Q * Qᵀ = 1) (hd : ∀ k, d k + lam ≠ 0) :
    (eigM Q d + lam • (1 : Matrix ι ι F)) * eigM Q (fun k => 1 / (d k + lam)) = 1 := by
  rw [eig_shift hQ, eigM_mul (mul_eq_one_comm.mp hQ)]
  rw [← eigM_one hQ]
  congr 1; funext k; field_simp [hd k]

/-- The coefficients of the eigen route are `(K + lam I)⁻¹ y`. -/
theorem eig_coef (Q : Matrix ι ι F) (d : ι → F) (lam : F) (y : ι → F) :
    eigCoef Q d lam y = coef (eigM Q (fun k => 1 / (d k + lam))) y := by
  unfold eigCoef coef
  rw [eigM_mulVec]
  congr 1; funext k; ring

/-- Hence they are the unique solution of `(K + lam I) c = y`. -/
theorem eig_coef_stat (hQ : Q * Qᵀ = 1) (hd : ∀ k, d k + lam ≠ 0) (y : ι → F) :
    Stat (fun _ => 1) (eigM Q d) y lam (eigCoef Q d lam y) := by
  rw [eig_coef]; exact stat_coef (eig_inv hQ hd) y

/-- The diagonal of the inverse. -/
theorem eig_ginv_diag (Q : Matrix ι ι F) (d : ι → F) (lam : F) (i : ι) :
    eigM Q (fun k => 1 / (d k + lam)) i i = eigGinvDiag Q d lam i := by
  rw [eigM_apply]; unfold eigGinvDiag
  exact sum_congr rfl fun k _ => by ring

/-- `krls_loo_loss_cpp()` computes `looLoss`: the sum of the squared
leave-one-out residuals (`loo_resid_coef`). -/
theorem eig_looLoss (Q : Matrix ι ι F) (d : ι → F) (lam : F) (y : ι → F) :
    eigLooLoss Q d lam y = looLoss (eigM Q (fun k => 1 / (d k + lam))) y := by
  unfold eigLooLoss looLoss
  exact sum_congr rfl fun i _ => by rw [eig_coef, eig_ginv_diag]

/-- The smoother matrix is `Q diag(d / (d + lam)) Q'`. -/
theorem eig_hat (hQ : Q * Qᵀ = 1) (d : ι → F) (lam : F) :
    eigM Q d * eigM Q (fun k => 1 / (d k + lam)) = eigM Q (fun k => d k / (d k + lam)) := by
  rw [eigM_mul (mul_eq_one_comm.mp hQ)]
  congr 1; funext k; ring

/-- Its trace, the effective degrees of freedom, is `Σ k, d k / (d k + lam)`. -/
theorem eig_trace (hQ : Q * Qᵀ = 1) (a : ι → F) : (eigM Q a).trace = ∑ k, a k := by
  unfold eigM
  rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, mul_eq_one_comm.mp hQ, Matrix.one_mul,
    Matrix.trace_diagonal]

theorem eig_effDf (hQ : Q * Qᵀ = 1) (d : ι → F) (lam : F) :
    (eigM Q d * eigM Q (fun k => 1 / (d k + lam))).trace = effDf d lam := by
  rw [eig_hat hQ, eig_trace hQ]; rfl

/-- Covariance of the coefficients: `s2 Gi Gi = Q diag(s2 / (d + lam)²) Q'`
(`vcovmatc`). -/
theorem eig_vcov_c (hQ : Q * Qᵀ = 1) (d : ι → F) (lam s2 : F) :
    s2 • (eigM Q (fun k => 1 / (d k + lam)) * eigM Q (fun k => 1 / (d k + lam)))
      = eigM Q (fun k => s2 / (d k + lam) ^ 2) := by
  rw [eigM_mul (mul_eq_one_comm.mp hQ), eigM_smul]
  congr 1; funext k; rw [one_div, ← sq, inv_pow, div_eq_mul_inv]

/-- Covariance of the fitted values: `K V K = Q diag(d² s2 / (d + lam)²) Q'`
(`vcovmatyhat`). -/
theorem eig_vcov_fitted (hQ : Q * Qᵀ = 1) (d : ι → F) (lam s2 : F) :
    eigM Q d * eigM Q (fun k => s2 / (d k + lam) ^ 2) * eigM Q d
      = eigM Q (fun k => d k ^ 2 * (s2 / (d k + lam) ^ 2)) := by
  rw [eigM_mul (mul_eq_one_comm.mp hQ), eigM_mul (mul_eq_one_comm.mp hQ)]
  congr 1; funext k; ring

/-- The residual sum of squares of the fit is
`Σ k, (lam / (d k + lam))² (Q' y) k ²`, the numerator of the GCV criterion. -/
theorem eig_rss (hQ : Q * Qᵀ = 1) (hd : ∀ k, d k + lam ≠ 0) (y : ι → F) :
    ∑ i, (y i - (eigM Q d *ᵥ eigCoef Q d lam y) i) ^ 2
      = ∑ k, (lam / (d k + lam)) ^ 2 * (Qᵀ *ᵥ y) k ^ 2 := by
  have h1 : ∀ i, y i - (eigM Q d *ᵥ eigCoef Q d lam y) i
      = (eigM Q (fun k => lam / (d k + lam)) *ᵥ y) i := by
    intro i
    rw [resid_eq (eig_coef_stat hQ hd y) i, eig_coef]
    unfold coef
    rw [show (fun k => lam / (d k + lam)) = fun k => lam * (1 / (d k + lam)) from
      funext fun k => by ring, ← eigM_smul, Matrix.smul_mulVec]
    rfl
  rw [sum_congr rfl fun i _ => by rw [h1 i]]
  have h2 : ∑ i, (eigM Q (fun k => lam / (d k + lam)) *ᵥ y) i ^ 2
      = y ⬝ᵥ (eigM Q (fun k => lam / (d k + lam)) * eigM Q (fun k => lam / (d k + lam))) *ᵥ y := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose]
    have : (eigM Q (fun k => lam / (d k + lam)))ᵀ = eigM Q (fun k => lam / (d k + lam)) :=
      (psd_of_factor_symm Q _)
    rw [this]; unfold dotProduct
    exact sum_congr rfl fun i _ => by ring
  rw [h2, eigM_mul (mul_eq_one_comm.mp hQ), eig_quad]
  exact sum_congr rfl fun k _ => by ring

end square

end RR.Krls
