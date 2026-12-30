import RR.Krls.Kernel

/-!
# Ridge regression on features, and the Nystrom route

`krls(approx = "nystrom")` picks `m` landmark rows `Z`, forms
`C = k(X, Z)` (`n x m`) and `W = k(Z, Z) = U diag(D) U'`, and runs ridge
regression of `y` on the `m` features `Φ = C U diag(r)` with `r = D^(-1/2)`
(eigenvalues below `nystrom_eps * max(D)` are raised to that floor first). It
reports `α = U diag(r) β`, so that fitted values are `C α` and predictions
`k(x, Z) α`.

* `push_through`: `(Φ'Φ + lam I)⁻¹ Φ' = Φ' (Φ Φ' + lam I)⁻¹`;
* `ridge_dual`, `ridge_fit_dual`, `ridge_hat`: ridge regression on features `Φ`
  is kernel ridge with kernel matrix `Φ Φ'`: same fitted values, same
  smoother matrix, and `β = Φ' c`. For `Φ` the standardised predictors this
  says that `krls(whichkernel = "linear")` is ridge regression;
* `ridge_loo`: the leave-one-out residuals `nystrom_loo_loss()` computes,
  `(y i - fit i) / (1 - S i i)`, are those of that kernel ridge fit;
* `nys_kernel`, `nys_winv`, `nys_psd`: the kernel matrix in question is
  `C W⁻¹ C'`, the Nystrom approximation of `K`, and it is positive
  semidefinite;
* `nys_fit`, `nys_alpha_dual`, `nys_pred`: fitted values are `C α`;
  `α = W⁻¹ C' c`; a prediction is the kernel ridge prediction with the
  approximate kernel `k(x, Z) W⁻¹ k(Z, x i)`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]

/-- Ridge coefficients on features `Φ`: `B Φ' y` with `B = (Φ'Φ + lam I)⁻¹`. -/
def ridgeCoef (B : Matrix κ κ F) (Φ : Matrix ι κ F) (y : ι → F) : κ → F := B *ᵥ (Φᵀ *ᵥ y)

/-- The Nystrom features `C U diag(r)`. -/
def nysPhi (C : Matrix ι κ F) (U : Matrix κ κ F) (r : κ → F) : Matrix ι κ F :=
  C * U * Matrix.diagonal r

/-- The reported coefficients `α = U diag(r) β`. -/
def nysAlpha (U : Matrix κ κ F) (r : κ → F) (β : κ → F) : κ → F := U *ᵥ fun k => r k * β k

/-- The push-through identity. -/
theorem push_through {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) : B * Φᵀ = Φᵀ * Gi := by
  have h : Φᵀ * (Φ * Φᵀ + lam • (1 : Matrix ι ι F))
      = (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * Φᵀ := by
    rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc, Matrix.mul_smul, Matrix.smul_mul,
      Matrix.mul_one, Matrix.one_mul]
  calc B * Φᵀ = B * Φᵀ * ((Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi) := by
        rw [hG, Matrix.mul_one]
    _ = B * (Φᵀ * (Φ * Φᵀ + lam • (1 : Matrix ι ι F))) * Gi := by simp only [Matrix.mul_assoc]
    _ = B * (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * Φᵀ * Gi := by
        rw [h]; simp only [Matrix.mul_assoc]
    _ = Φᵀ * Gi := by rw [mul_eq_one_comm.mp hB, Matrix.one_mul]

/-- Ridge coefficients are `Φ'` times the kernel ridge coefficients for the
kernel matrix `Φ Φ'`. -/
theorem ridge_dual {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) :
    ridgeCoef B Φ y = Φᵀ *ᵥ coef Gi y := by
  unfold ridgeCoef coef
  rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, push_through hB hG]

/-- Ridge regression on `Φ` and kernel ridge with `Φ Φ'` have the same fitted
values. -/
theorem ridge_fit_dual {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) :
    Φ *ᵥ ridgeCoef B Φ y = (Φ * Φᵀ) *ᵥ coef Gi y := by
  rw [ridge_dual hB hG, Matrix.mulVec_mulVec]

/-- And the same smoother matrix. -/
theorem ridge_hat {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) : Φ * B * Φᵀ = Φ * Φᵀ * Gi := by
  rw [Matrix.mul_assoc, push_through hB hG, Matrix.mul_assoc]

/-- The leave-one-out residual of the ridge fit in hat-matrix form is the
kernel ridge shortcut `c i / Gi i i`, hence (`loo_resid_coef`) the residual of
observation `i` from the fit without it, with the features held fixed. -/
theorem ridge_loo {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (i : ι) :
    (y i - (Φ *ᵥ ridgeCoef B Φ y) i) * Gi i i = (1 - (Φ * B * Φᵀ) i i) * coef Gi y i := by
  rw [ridge_hat hB hG, ridge_fit_dual hB hG]
  have := loo_hat hG y i
  unfold coef at this ⊢
  rw [Matrix.mulVec_mulVec]
  exact this

/-- Fitted values of the Nystrom route are `C α`. -/
theorem nys_fit (C : Matrix ι κ F) (U : Matrix κ κ F) (r β : κ → F) :
    nysPhi C U r *ᵥ β = C *ᵥ nysAlpha U r β := by
  unfold nysPhi nysAlpha
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
  congr 2; funext k; rw [Matrix.mulVec_diagonal]

/-- The kernel matrix of the Nystrom features is `C (U diag(r²) U') C'`. -/
theorem nys_kernel (C : Matrix ι κ F) (U : Matrix κ κ F) (r : κ → F) :
    nysPhi C U r * (nysPhi C U r)ᵀ = C * eigM U (fun k => r k ^ 2) * Cᵀ := by
  unfold nysPhi eigM
  rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.diagonal_transpose]
  have : Matrix.diagonal (fun k => r k ^ 2) = Matrix.diagonal r * Matrix.diagonal r := by
    rw [Matrix.diagonal_mul_diagonal]; congr 1; funext k; ring
  rw [this]
  simp only [Matrix.mul_assoc]

/-- `U diag(r²) U'` is the inverse of the (floored) landmark kernel matrix
`W = U diag(D) U'` when `r k ^ 2 * D k = 1`. -/
theorem nys_winv {U : Matrix κ κ F} (hU : U * Uᵀ = 1) {D r : κ → F}
    (hr : ∀ k, D k * r k ^ 2 = 1) : eigM U D * eigM U (fun k => r k ^ 2) = 1 := by
  rw [eigM_mul (mul_eq_one_comm.mp hU), ← eigM_one hU]
  congr 1; funext k; exact hr k

/-- The Nystrom kernel matrix is positive semidefinite. -/
theorem nys_psd (C : Matrix ι κ F) (U : Matrix κ κ F) (r : κ → F) :
    PSD (C * eigM U (fun k => r k ^ 2) * Cᵀ) := by
  have : C * eigM U (fun k => r k ^ 2) * Cᵀ
      = (C * U) * Matrix.diagonal (fun k => r k ^ 2) * (C * U)ᵀ := by
    unfold eigM; rw [Matrix.transpose_mul]; simp only [Matrix.mul_assoc]
  rw [this]
  exact psd_of_factor _ fun k => sq_nonneg _

/-- The reported coefficients are `W⁻¹ C' c`, with `c` the kernel ridge
coefficients for the Nystrom kernel matrix. -/
theorem nys_alpha_dual {C : Matrix ι κ F} {U : Matrix κ κ F} {r : κ → F} {lam : F}
    {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : ((nysPhi C U r)ᵀ * nysPhi C U r + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (nysPhi C U r * (nysPhi C U r)ᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) :
    nysAlpha U r (ridgeCoef B (nysPhi C U r) y)
      = eigM U (fun k => r k ^ 2) *ᵥ (Cᵀ *ᵥ coef Gi y) := by
  rw [ridge_dual hB hG]
  unfold nysAlpha nysPhi eigM
  rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.diagonal_transpose,
    ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
  congr 1; funext k
  rw [Matrix.mulVec_diagonal, Matrix.mulVec_diagonal]; ring

/-- A prediction `k(x, Z) α` is the kernel ridge prediction
`Σ i, ktilde(x, x i) * c i` with the approximate kernel
`ktilde(x, x i) = k(x, Z) W⁻¹ k(Z, x i)`. -/
theorem nys_pred {C : Matrix ι κ F} {U : Matrix κ κ F} {r : κ → F} {lam : F}
    {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hB : ((nysPhi C U r)ᵀ * nysPhi C U r + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (nysPhi C U r * (nysPhi C U r)ᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F)
    (kz : κ → F) :
    kz ⬝ᵥ nysAlpha U r (ridgeCoef B (nysPhi C U r) y)
      = ((C * eigM U (fun k => r k ^ 2)) *ᵥ kz) ⬝ᵥ coef Gi y := by
  have hE : (eigM U (fun k => r k ^ 2))ᵀ = eigM U (fun k => r k ^ 2) := psd_of_factor_symm U _
  rw [nys_alpha_dual hB hG, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hE,
    Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, Matrix.transpose_transpose,
    Matrix.mulVec_mulVec]

end RR.Krls
