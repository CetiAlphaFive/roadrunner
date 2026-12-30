import HAL.Basis
import HAL.Lasso

/-!
# The HAL estimator

The design matrix has one row per training point and one column per basis
function `(S k, U k)`: a coordinate set and a knot. The HAL fit at penalty
`lam` is a minimiser of the lasso objective on that design.
-/

set_option linter.unusedSectionVars false

namespace HAL

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ] {d : ℕ}

/-- The HAL design matrix. -/
def design (order : ℕ) (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) : ι → κ → K :=
  fun i k => basis order (S k) (U k) (X i)

/-- `(a, β)` is a HAL fit: it minimises the lasso objective on the HAL design. -/
def IsHAL (order : ℕ) (N lam : K) (X : ι → Fin d → K) (y : ι → K)
    (S : κ → Finset (Fin d)) (U : κ → Fin d → K) (a : K) (β : κ → K) : Prop :=
  ∀ (a' : K) (β' : κ → K),
    obj N lam (design order X S U) y a β ≤ obj N lam (design order X S U) y a' β'

/-- The prediction of a HAL fit at a new point. -/
def predict (order : ℕ) (S : κ → Finset (Fin d)) (U : κ → Fin d → K)
    (a : K) (β : κ → K) (x : Fin d → K) : K :=
  a + ∑ k, basis order (S k) (U k) x * β k

/-- Predicting at a training point gives that row's fitted value. -/
theorem predict_train (order : ℕ) (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) (a : K) (β : κ → K) (i : ι) :
    predict order S U a β (X i) = fit (design order X S U) a β i := rfl

/-- A point that satisfies the KKT conditions on the HAL design is a HAL fit. -/
theorem isHAL_of_kkt (order : ℕ) {N : K} (hN : 0 < N) (lam : K)
    (X : ι → Fin d → K) (y : ι → K) (S : κ → Finset (Fin d)) (U : κ → Fin d → K)
    (a : K) (β : κ → K)
    (h0 : meanResid N (design order X S U) y a β = 0)
    (h1 : ∀ k, |grad N (design order X S U) y a β k| ≤ lam)
    (h2 : ∀ k, grad N (design order X S U) y a β k * β k = lam * |β k|) :
    IsHAL order N lam X y S U a β :=
  kkt_optimal hN lam _ y a β h0 h1 h2

/-- A fixed point of coordinate descent on the HAL design is a HAL fit. -/
theorem isHAL_of_cd_fixed_point (order : ℕ) {N : K} (hN : 0 < N) {lam : K} (hl : 0 ≤ lam)
    (X : ι → Fin d → K) (y : ι → K) (S : κ → Finset (Fin d)) (U : κ → Fin d → K)
    (a : K) (β : κ → K) (c : κ → K) (hc : ∀ k, 0 < c k)
    (h0 : meanResid N (design order X S U) y a β = 0)
    (hfix : ∀ k, β k
      = soft lam (grad N (design order X S U) y a β k + c k * β k) / c k) :
    IsHAL order N lam X y S U a β :=
  cd_fixed_point_optimal hN hl _ y a β c hc h0 hfix

/-- Shifting and rescaling the predictors (and the knots with them) does not
change a zero-order design matrix. So a zero-order HAL fit does not depend on
the units of the predictors. -/
theorem design_zero_affine (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) (c m : Fin d → K) (hc : ∀ j, 0 < c j) :
    design 0 (fun i j => c j * (X i j - m j)) S (fun k j => c j * (U k j - m j))
      = design 0 X S U := by
  funext i k
  exact basis_zero_affine (S k) c m (U k) (X i) fun j _ => hc j

/-- For a first-order design the same change of units multiplies column `k`
by the positive constant `∏ j ∈ S k, c j`. -/
theorem design_one_affine (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) (c m : Fin d → K) (hc : ∀ j, 0 < c j) (i : ι) (k : κ) :
    design 1 (fun i j => c j * (X i j - m j)) S (fun k j => c j * (U k j - m j)) i k
      = (∏ j ∈ S k, c j) * design 1 X S U i k :=
  basis_one_affine (S k) c m (U k) (X i) fun j _ => hc j

/-- Every entry of a zero-order design is 0 or 1. -/
theorem design_zero_mem (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) (i : ι) (k : κ) :
    design 0 X S U i k = 0 ∨ design 0 X S U i k = 1 := by
  unfold design
  rw [basis_zero_eq_ite]
  split_ifs <;> simp

/-- Every entry of a HAL design is non-negative. -/
theorem design_nonneg (order : ℕ) (X : ι → Fin d → K) (S : κ → Finset (Fin d))
    (U : κ → Fin d → K) (i : ι) (k : κ) : 0 ≤ design order X S U i k :=
  basis_nonneg order (S k) (U k) (X i)

end HAL
