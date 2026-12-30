import RR.Bgam.Fit

/-!
# Effective degrees of freedom and the calibration of `lam`

With `lambda_method = "df"` (the default), `.bgam_lambda_from_df()` chooses
`lam_j` so that the effective degrees of freedom of the base-learner, the
trace of its smoother matrix `B (B'B + lam P)⁻¹ B'`, equal `df_target`. With
observation weights the smoother is `B (B'WB + lam P)⁻¹ B'W` and `G = B'WB`
takes the place of `B'B` below (`trace_smoother_weighted`, `df_weightScale`
in `Weights.lean`). `bgam_pencil_cpp()` diagonalises `G` and `P` together once,
after which the trace is `dfPencil mu lam = Σ mu / (mu + lam (1 - mu))`, and
`uniroot()` searches `lam` in `[1e-6, 1e8]`.

* `trace_smoother`: the trace of the smoother matrix is `tr((B'B + lam P)⁻¹ B'B)`.
* `trace_eq_dfPencil`: if `V' G V = diag(mu)` and `V' (G + P) V = 1`, then
  `tr((G + lam P)⁻¹ G) = dfPencil mu lam`.
* `dfPencil_anti`, `dfPencil_strictAnti`, `dfPencil_inj`: for `mu` in `[0, 1]`
  the degrees of freedom do not increase with `lam`, and decrease strictly as
  soon as one `mu` is strictly inside `(0, 1)`: the `lam` with a given `df` is
  unique.
* `dfPencil_zero`: without penalty the degrees of freedom are the number of
  nonzero `mu` (the rank of `B'B`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset Matrix
open RR.Ols (gram)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The degrees of freedom as the code evaluates them, from the joint
spectrum `mu` of `B'B` (`B'WB` with weights) and `P` (`df_fn` in
`.bgam_lambda_from_df()`). -/
def dfPencil (mu : κ → F) (lam : F) : F := ∑ k, mu k / (mu k + lam * (1 - mu k))

/-- The unweighted Gram matrix is `B'B`. -/
theorem gram_one (B : Matrix ι κ F) : gram (fun _ => (1 : F)) B = Bᵀ * B := by
  ext j k
  show ∑ i, (1 : F) * B i j * B i k = (Bᵀ * B) j k
  simp [Matrix.mul_apply]

/-- The trace of the smoother matrix `B Ai B'` is `tr(Ai B'B)`. -/
theorem trace_smoother (B : Matrix ι κ F) (Ai : Matrix κ κ F) :
    (B * Ai * Bᵀ).trace = (Ai * gram (fun _ => (1 : F)) B).trace := by
  rw [gram_one, Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc]

/-- **The trace formula the calibration uses**: when `V` diagonalises `G` and
`G + P` together, `tr((G + lam P)⁻¹ G) = Σ mu / (mu + lam (1 - mu))`. -/
theorem trace_eq_dfPencil [DecidableEq κ] {G P V Ai : Matrix κ κ F} {mu : κ → F} {lam : F}
    (hG : Vᵀ * G * V = diagonal mu) (hS : Vᵀ * (G + P) * V = 1)
    (hA : (G + lam • P) * Ai = 1) (hd : ∀ k, mu k + lam * (1 - mu k) ≠ 0) :
    (Ai * G).trace = dfPencil mu lam := by
  set d : κ → F := fun k => mu k + lam * (1 - mu k) with hdd
  have hVAV : Vᵀ * (G + lam • P) * V = diagonal d := by
    have e : G + lam • P = (1 - lam) • G + lam • (G + P) := by
      simp only [smul_add, sub_smul, one_smul]; abel
    rw [e, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      Matrix.smul_mul, hG, hS]
    ext i j
    by_cases hij : i = j
    · subst hij; simp [hdd]; ring
    · simp [hij]
  have hVR : V * (Vᵀ * (G + P)) = 1 := mul_eq_one_comm.mp hS
  have hDD : diagonal (fun k => (d k)⁻¹) * diagonal d = 1 := by
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1
    funext k
    exact inv_mul_cancel₀ (hd k)
  set W : Matrix κ κ F := V * diagonal (fun k => (d k)⁻¹) * Vᵀ with hW
  have hWA : W * (G + lam • P) = 1 := by
    calc W * (G + lam • P)
        = V * diagonal (fun k => (d k)⁻¹) * (Vᵀ * (G + lam • P) * (V * (Vᵀ * (G + P)))) := by
          rw [hVR, Matrix.mul_one, hW]; simp only [Matrix.mul_assoc]
      _ = V * (diagonal (fun k => (d k)⁻¹) * (Vᵀ * (G + lam • P) * V)) * (Vᵀ * (G + P)) := by
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hVAV, hDD, Matrix.mul_one, hVR]
  have hAi : Ai = W := by
    calc Ai = W * (G + lam • P) * Ai := by rw [hWA, Matrix.one_mul]
      _ = W := by rw [Matrix.mul_assoc, hA, Matrix.mul_one]
  rw [hAi, hW, Matrix.mul_assoc, Matrix.mul_assoc, Matrix.trace_mul_comm]
  have e2 : diagonal (fun k => (d k)⁻¹) * (Vᵀ * G) * V
      = diagonal (fun k => (d k)⁻¹) * diagonal mu := by
    rw [← hG]; simp only [Matrix.mul_assoc]
  rw [e2, Matrix.diagonal_mul_diagonal, Matrix.trace_diagonal]
  unfold dfPencil
  exact sum_congr rfl fun k _ => by rw [div_eq_inv_mul]

theorem dfTerm_anti {m l1 l2 : F} (h0 : 0 ≤ m) (h1 : m ≤ 1) (hl : 0 ≤ l1) (h12 : l1 ≤ l2) :
    m / (m + l2 * (1 - m)) ≤ m / (m + l1 * (1 - m)) := by
  rcases h0.eq_or_lt with rfl | hpos
  · simp
  · have hd1 : 0 < m + l1 * (1 - m) := by
      have := mul_nonneg hl (sub_nonneg.mpr h1); linarith
    have hle : m + l1 * (1 - m) ≤ m + l2 * (1 - m) := by
      have := mul_le_mul_of_nonneg_right h12 (sub_nonneg.mpr h1); linarith
    exact div_le_div_of_nonneg_left h0 hd1 hle

theorem dfTerm_strictAnti {m l1 l2 : F} (h0 : 0 < m) (h1 : m < 1) (hl : 0 ≤ l1) (h12 : l1 < l2) :
    m / (m + l2 * (1 - m)) < m / (m + l1 * (1 - m)) := by
  have hd1 : 0 < m + l1 * (1 - m) := by
    have := mul_nonneg hl (sub_nonneg.mpr h1.le); linarith
  have hlt : m + l1 * (1 - m) < m + l2 * (1 - m) := by
    have := mul_lt_mul_of_pos_right h12 (sub_pos.mpr h1); linarith
  exact div_lt_div_of_pos_left h0 hd1 hlt

/-- The degrees of freedom do not increase with `lam`. -/
theorem dfPencil_anti {mu : κ → F} (h0 : ∀ k, 0 ≤ mu k) (h1 : ∀ k, mu k ≤ 1) {l1 l2 : F}
    (hl : 0 ≤ l1) (h12 : l1 ≤ l2) : dfPencil mu l2 ≤ dfPencil mu l1 :=
  sum_le_sum fun k _ => dfTerm_anti (h0 k) (h1 k) hl h12

/-- **They decrease strictly** when some `mu` lies strictly between 0 and 1
(a direction that is neither in the null space of `B'B` nor unpenalised). -/
theorem dfPencil_strictAnti {mu : κ → F} (h0 : ∀ k, 0 ≤ mu k) (h1 : ∀ k, mu k ≤ 1)
    (hk : ∃ k, 0 < mu k ∧ mu k < 1) {l1 l2 : F} (hl : 0 ≤ l1) (h12 : l1 < l2) :
    dfPencil mu l2 < dfPencil mu l1 := by
  obtain ⟨k, hk0, hk1⟩ := hk
  exact sum_lt_sum (fun k _ => dfTerm_anti (h0 k) (h1 k) hl h12.le)
    ⟨k, mem_univ k, dfTerm_strictAnti hk0 hk1 hl h12⟩

/-- **The calibration is well posed**: at most one `lam ≥ 0` has a given
number of degrees of freedom. -/
theorem dfPencil_inj {mu : κ → F} (h0 : ∀ k, 0 ≤ mu k) (h1 : ∀ k, mu k ≤ 1)
    (hk : ∃ k, 0 < mu k ∧ mu k < 1) {l1 l2 : F} (hl1 : 0 ≤ l1) (hl2 : 0 ≤ l2)
    (h : dfPencil mu l1 = dfPencil mu l2) : l1 = l2 := by
  rcases lt_trichotomy l1 l2 with hlt | heq | hgt
  · exact absurd h (dfPencil_strictAnti h0 h1 hk hl1 hlt).ne'
  · exact heq
  · exact absurd h (dfPencil_strictAnti h0 h1 hk hl2 hgt).ne

/-- Without penalty every nonzero `mu` counts one. -/
theorem dfPencil_zero (mu : κ → F) : dfPencil mu 0 = ∑ k, if mu k = 0 then 0 else 1 := by
  unfold dfPencil
  refine sum_congr rfl fun k _ => ?_
  split_ifs with h
  · simp [h]
  · simp [h]

/-- A direction the penalty leaves alone (`mu = 1`) counts one for every
`lam`: the degrees of freedom never fall below the number of such directions. -/
theorem dfTerm_one (lam : F) : (1 : F) / (1 + lam * (1 - 1)) = 1 := by simp

end RR.Bgam
