import RR.Ols
import RR.Krls
import RR.Boost
import RR.Bgam.Penalty

/-!
# The base-learner fit and one boosting step of `bgam()`

In every step `bgam_boost_core()` fits each base-learner `j` to the current
pseudo-residuals `u` by penalised weighted least squares,
`β_j = (B_j' W B_j + lam_j P_j)⁻¹ B_j' W u`, keeps the one whose (unshrunk)
fit leaves the smallest weighted residual sum of squares, and adds `nu` times
its fit to the model: `acc_j += nu * β_j`, `F += nu * B_j β_j`. `W` holds the
observation weights only, so `B_j' W B_j + lam_j P_j` is factorised once.
For the gaussian family `u = y - F`.

Here `B : ι → κ → F` is one design matrix (`RR.Bgam.basis` for a spline, the
centred predictor for a linear base-learner), `P` its penalty matrix, and the
definitions of `RR/Ols` are used for `B' W B` (`gram`), `B' W u` (`xty`), the
fitted values (`fit`) and the weighted sum of squares (`wrss`).

* `pobj`, `NormalP`, `blCoef`: the penalised objective, the penalised normal
  equations, the coefficients `Ai (B' W u)`; `normalP_blCoef`, `pobj_gap`,
  `pobj_isMin`: the code's coefficients minimise the objective.
* `gain w B u β = 2 β'r - β'Gβ`: what the scan compares; `gain_eq`: it is the
  drop of the weighted residual sum of squares when `B β` is subtracted from
  `u`, so the largest gain is the smallest residual sum of squares;
  `gain_normal`, `gain_nonneg`.
* `wrss_step`, `step_drop`, `step_drop_nonneg`, `sqLoss_step`: the exact
  change of the training loss under the shrunk update; it cannot go up for
  `0 ≤ nu ≤ 2`.
* `IsBest`, `select`, `select_isBest`: the scan keeps the largest gain and, on
  ties, the lowest predictor index.
* `State`, `State.step`, `State.run`, `run_fitted`, `predict`: the model is
  `F0 + Σ_j B_j acc_j`; the fitted values the loop carries along are exactly
  those of the stored coefficients.
* `normalP_of_exact`, `line_fit`: a residual that is a straight line in the
  predictor is fitted exactly, whatever `lam` (`dpen ≥ 2`).
* Invariances: `normalP_smul`, `gain_smul`, `isBest_scale` (rescaling the
  residuals: an affine change of `y`), `gram_rowEquiv`, `xty_rowEquiv` (row
  order), `normalP_weightScale` (a common factor on the weights is a factor on
  `lam`). Repeated rows, the loss path and the cross-product updates of the
  right-hand sides are in `Weights.lean`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset Matrix
open RR.Ols (fit wrss gram xty score)
open RR.Krls (PSD symm_dot)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ ι' : Type*} [Fintype ι] [Fintype κ] [Fintype ι']

/-! ### Definitions -/

/-- `b' M b`. -/
def quad (M : Matrix κ κ F) (b : κ → F) : F := b ⬝ᵥ M *ᵥ b

/-- The penalised weighted least-squares objective of one base-learner:
`Σ w (u - B b)² + lam * b' P b`. -/
def pobj (w : ι → F) (B : ι → κ → F) (P : Matrix κ κ F) (u : ι → F) (lam : F) (b : κ → F) : F :=
  wrss w B u b + lam * quad P b

/-- The penalised normal equations `(B'WB + lam P) β = B'Wu`. -/
def NormalP (w : ι → F) (B : ι → κ → F) (P : Matrix κ κ F) (u : ι → F) (lam : F)
    (β : κ → F) : Prop :=
  ∀ j, (gram w B *ᵥ β) j + lam * (P *ᵥ β) j = xty w B u j

/-- The base-learner coefficients, given `Ai = (B'WB + lam P)⁻¹` (the code
solves with the Cholesky factor). -/
def blCoef (Ai : Matrix κ κ F) (w : ι → F) (B : ι → κ → F) (u : ι → F) : κ → F :=
  Ai *ᵥ xty w B u

/-- The quantity the scan over base-learners maximises: `2 β'r - β'Gβ` with
`r = B'Wu`, `G = B'WB`. -/
def gain (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) : F :=
  2 * (β ⬝ᵥ xty w B u) - quad (gram w B) β

/-! ### The fit of one base-learner -/

theorem quad_gram (w : ι → F) (B : ι → κ → F) (β : κ → F) :
    quad (gram w B) β = ∑ i, w i * fit B β i ^ 2 := RR.Ols.quad_eq w B β

theorem quad_gram_nonneg {w : ι → F} (hw : ∀ i, 0 ≤ w i) (B : ι → κ → F) (β : κ → F) :
    0 ≤ quad (gram w B) β := by
  rw [quad_gram]
  exact sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)

theorem dot_xty (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) :
    β ⬝ᵥ xty w B u = ∑ i, w i * u i * fit B β i := by
  unfold dotProduct xty fit
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring

/-- The code's coefficients solve the penalised normal equations. -/
theorem normalP_blCoef [DecidableEq κ] {w : ι → F} {B : ι → κ → F} {P Ai : Matrix κ κ F}
    {lam : F} (h : (gram w B + lam • P) * Ai = 1) (u : ι → F) :
    NormalP w B P u lam (blCoef Ai w B u) := by
  intro j
  have h1 : (gram w B + lam • P) *ᵥ (Ai *ᵥ xty w B u) = xty w B u := by
    rw [Matrix.mulVec_mulVec, h, Matrix.one_mulVec]
  have h2 := congrFun h1 j
  rw [Matrix.add_mulVec, Matrix.smul_mulVec] at h2
  simpa [blCoef] using h2

/-- They are the only solution. -/
theorem normalP_unique [DecidableEq κ] {w : ι → F} {B : ι → κ → F} {P Ai : Matrix κ κ F}
    {lam : F} (h : (gram w B + lam • P) * Ai = 1) {u : ι → F} {β : κ → F}
    (hβ : NormalP w B P u lam β) : β = blCoef Ai w B u := by
  have h' : Ai * (gram w B + lam • P) = 1 := mul_eq_one_comm.mp h
  have h1 : (gram w B + lam • P) *ᵥ β = xty w B u := by
    funext j
    rw [Matrix.add_mulVec, Matrix.smul_mulVec]
    simpa using hβ j
  unfold blCoef
  rw [← h1, Matrix.mulVec_mulVec, h', Matrix.one_mulVec]

/-- At a solution of the normal equations, `β'r = β'Gβ + lam β'Pβ`. -/
theorem normalP_dot {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P u lam β) :
    β ⬝ᵥ xty w B u = quad (gram w B) β + lam * quad P β := by
  unfold quad dotProduct
  rw [mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun j _ => by rw [← h j]; ring

theorem quad_add {P : Matrix κ κ F} (hP : P.IsSymm) (β d : κ → F) :
    quad P (β + d) = quad P β + 2 * (d ⬝ᵥ P *ᵥ β) + quad P d := by
  unfold quad
  rw [Matrix.mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct, symm_dot hP β d]
  ring

/-- **Exact gap of the penalised objective**: at a solution `β` of the normal
equations every other vector is worse by `Σ w (B d)² + lam d'Pd`, `d` the
difference. -/
theorem pobj_gap {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} (hP : P.IsSymm) {u : ι → F}
    {lam : F} {β : κ → F} (h : NormalP w B P u lam β) (b : κ → F) :
    pobj w B P u lam b
      = pobj w B P u lam β + ∑ i, w i * fit B (b - β) i ^ 2 + lam * quad P (b - β) := by
  unfold pobj
  have hs : ∀ j, score w B u β j = lam * (P *ᵥ β) j := by
    intro j
    rw [RR.Ols.score_eq]
    have := h j
    simp only [Pi.sub_apply]
    linarith
  have h1 := RR.Ols.wrss_diff w B u β b
  have h2 : ∑ j, (b - β) j * score w B u β j = lam * ((b - β) ⬝ᵥ P *ᵥ β) := by
    unfold dotProduct
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by rw [hs j]; ring
  have h3 := quad_add hP β (b - β)
  rw [add_sub_cancel] at h3
  rw [h1, h2, h3]
  ring

/-- **The base-learner fit is the minimiser** of the penalised weighted
least-squares objective (`w ≥ 0`, `lam ≥ 0`, `P` positive semidefinite). -/
theorem pobj_isMin {w : ι → F} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → F} {P : Matrix κ κ F}
    (hP : PSD P) {u : ι → F} {lam : F} (hl : 0 ≤ lam) {β : κ → F}
    (h : NormalP w B P u lam β) (b : κ → F) : pobj w B P u lam β ≤ pobj w B P u lam b := by
  rw [pobj_gap hP.1 h b]
  have h1 : 0 ≤ ∑ i, w i * fit B (b - β) i ^ 2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have h2 : 0 ≤ lam * quad P (b - β) := mul_nonneg hl (hP.2 _)
  linarith

/-! ### The change of the loss -/

/-- The weighted residual sum of squares after subtracting `c` times the fit
`B β` from `u`, for any `β`. -/
theorem wrss_step (w : ι → F) (B : ι → κ → F) (u : ι → F) (c : F) (β : κ → F) :
    wrss w B u (c • β)
      = ∑ i, w i * u i ^ 2 - (2 * c * (β ⬝ᵥ xty w B u) - c ^ 2 * quad (gram w B) β) := by
  rw [dot_xty, quad_gram]
  unfold wrss RR.Ols.resid
  have e : ∀ i, w i * (u i - fit B (c • β) i) ^ 2
      = w i * u i ^ 2 - 2 * c * (w i * u i * fit B β i) + c ^ 2 * (w i * fit B β i ^ 2) := by
    intro i; rw [RR.Ols.fit_smul]; ring
  rw [sum_congr rfl fun i _ => e i, sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum]
  ring

/-- **The gain is the drop of the weighted residual sum of squares** when the
base-learner's fit is subtracted from the residuals. The scan's "largest gain"
is "smallest residual sum of squares". -/
theorem gain_eq (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) :
    gain w B u β = ∑ i, w i * u i ^ 2 - wrss w B u β := by
  have h := wrss_step w B u 1 β
  rw [one_smul] at h
  rw [h]
  unfold gain
  ring

/-- At the base-learner fit the gain is `β'Gβ + 2 lam β'Pβ`. -/
theorem gain_normal {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P u lam β) :
    gain w B u β = quad (gram w B) β + 2 * lam * quad P β := by
  unfold gain
  rw [normalP_dot h]
  ring

theorem gain_nonneg {w : ι → F} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → F} {P : Matrix κ κ F}
    (hP : PSD P) {u : ι → F} {lam : F} (hl : 0 ≤ lam) {β : κ → F}
    (h : NormalP w B P u lam β) : 0 ≤ gain w B u β := by
  rw [gain_normal h]
  have h1 := quad_gram_nonneg hw B β
  have h2 : 0 ≤ lam * quad P β := mul_nonneg hl (hP.2 β)
  linarith

/-- **Exact drop of the loss under the shrunk update**: subtracting
`nu * B β` from the residuals lowers the weighted sum of squares by
`nu (2 - nu) β'Gβ + 2 nu lam β'Pβ`. -/
theorem step_drop {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P u lam β) (nu : F) :
    wrss w B u (nu • β) = ∑ i, w i * u i ^ 2
      - (nu * (2 - nu) * quad (gram w B) β + 2 * nu * lam * quad P β) := by
  rw [wrss_step, normalP_dot h]
  ring

/-- **A boosting step never increases the weighted squared-error loss** for
`0 ≤ nu ≤ 2` (the code requires `0 < nu ≤ 1`). -/
theorem step_drop_nonneg {w : ι → F} (hw : ∀ i, 0 ≤ w i) {B : ι → κ → F} {P : Matrix κ κ F}
    (hP : PSD P) {u : ι → F} {lam : F} (hl : 0 ≤ lam) {β : κ → F}
    (h : NormalP w B P u lam β) {nu : F} (h0 : 0 ≤ nu) (h2 : nu ≤ 2) :
    wrss w B u (nu • β) ≤ ∑ i, w i * u i ^ 2 := by
  rw [step_drop h]
  have h1 : 0 ≤ nu * (2 - nu) * quad (gram w B) β :=
    mul_nonneg (mul_nonneg h0 (by linarith)) (quad_gram_nonneg hw B β)
  have h3 : 0 ≤ 2 * nu * lam * quad P β :=
    mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) h0) hl) (hP.2 β)
  linarith

/-- The same in terms of the response and the fitted values: the gaussian
training loss `Σ w (y - F)²` after `F += nu * B β`, with `β` fitted to
`u = y - F`. -/
theorem sqLoss_step {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {y Fv : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P (fun i => y i - Fv i) lam β) (nu : F) :
    ∑ i, w i * (y i - (Fv i + nu * fit B β i)) ^ 2 = ∑ i, w i * (y i - Fv i) ^ 2
      - (nu * (2 - nu) * quad (gram w B) β + 2 * nu * lam * quad P β) := by
  rw [← step_drop h nu]
  unfold wrss RR.Ols.resid
  exact sum_congr rfl fun i _ => by rw [RR.Ols.fit_smul]; ring

/-- The fitted part never exceeds the total: `0 ≤ gain ≤ Σ w u²`. -/
theorem gain_le {w : ι → F} (hw : ∀ i, 0 ≤ w i) (B : ι → κ → F) (u : ι → F) (β : κ → F) :
    gain w B u β ≤ ∑ i, w i * u i ^ 2 := by
  rw [gain_eq]
  have : 0 ≤ wrss w B u β := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  linarith

/-! ### The matrices of a spline base-learner -/

/-- The penalty matrix of a spline base-learner with `K` columns. -/
def penMatrix (τ : ℕ → F) (deg dpen K : ℕ) : Matrix (Fin K) (Fin K) F :=
  Matrix.of fun r c => penMat τ deg dpen K r c

/-- The design matrix of a spline base-learner for the predictor values `x`. -/
def design (t : ℕ → F) (nk deg K : ℕ) (x : ι → F) : ι → Fin K → F :=
  fun i k => basis t nk deg (x i) k

/-- **The penalty matrix is symmetric positive semidefinite.** -/
theorem penMatrix_psd (τ : ℕ → F) (deg dpen K : ℕ) : PSD (penMatrix τ deg dpen K) := by
  refine ⟨Matrix.IsSymm.ext fun i j => penMat_symm τ deg dpen K j i, fun d => ?_⟩
  set b : ℕ → F := fun k => if h : k < K then d ⟨k, h⟩ else 0 with hb'
  have hb : ∀ a : Fin K, b a = d a := by
    intro a; simp [hb']
  have h : d ⬝ᵥ penMatrix τ deg dpen K *ᵥ d = pen τ deg dpen K b := by
    rw [pen_eq_quad, ← Fin.sum_univ_eq_sum_range
      (fun a => b a * ∑ c ∈ range K, penMat τ deg dpen K a c * b c) K]
    unfold dotProduct
    refine sum_congr rfl fun a _ => ?_
    rw [hb a, ← Fin.sum_univ_eq_sum_range (fun c => penMat τ deg dpen K a c * b c) K]
    congr 1
    show ∑ c : Fin K, penMat τ deg dpen K a c * d c = _
    exact sum_congr rfl fun c _ => by rw [hb c]
  rw [h]
  exact pen_nonneg τ deg dpen K b

/-! ### A residual the base-learner can represent without penalty -/

/-- If the residuals are exactly `B β` and `P β = 0`, then `β` is the
base-learner fit for every `lam`: such a component is not shrunk by the
penalty. -/
theorem normalP_of_exact (w : ι → F) {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F}
    {β : κ → F} (hu : ∀ i, u i = fit B β i) (hP : P *ᵥ β = 0) (lam : F) :
    NormalP w B P u lam β := by
  intro j
  rw [hP]
  simp only [Pi.zero_apply, mul_zero, add_zero]
  show ∑ k, gram w B j k * β k = xty w B u j
  unfold xty
  simp only [RR.Ols.gram_apply, sum_mul]
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [hu i]
  unfold fit
  rw [mul_sum]
  exact sum_congr rfl fun k _ => by ring

/-- **`bgam()` does not shrink a linear effect** (`dpen ≥ 2`): if the
residuals are `a + b * x i`, the spline base-learner of that predictor, with
the knots and penalty of `bgam()`, returns the coefficients
`a + b * greville` of exactly that line, for every `lam` and every weights.
(After the step the component is `nu` times the line.) -/
theorem line_fit {lo hi : F} (h : lo < hi) (n : ℕ) {deg : ℕ} (hd : 1 ≤ deg) {dpen : ℕ}
    (h2 : 2 ≤ dpen) (w x : ι → F) (a b lam : F) :
    NormalP w
      (design (knots lo hi n deg) (n + 2 * deg + 2) deg (n + deg + 1) x)
      (penMatrix (rescale (knots lo hi n deg) (n + 2 * deg + 2) deg) deg dpen (n + deg + 1))
      (fun i => a + b * x i) lam
      (fun k : Fin (n + deg + 1) => a + b * greville (knots lo hi n deg) deg k) := by
  refine normalP_of_exact w (fun i => ?_) ?_ lam
  · have hl := line_basis (knots_clamped h n hd) a b (x i)
    rw [show n + 2 * deg + 2 - deg - 1 = n + deg + 1 by omega] at hl
    unfold fit design
    rw [← hl, ← Fin.sum_univ_eq_sum_range
      (fun j => (a + b * greville (knots lo hi n deg) deg j)
        * basis (knots lo hi n deg) (n + 2 * deg + 2) deg (x i) j)]
    exact sum_congr rfl fun k _ => by ring
  · funext r
    have hl := penMat_line h n hd h2 a b r
    rw [← Fin.sum_univ_eq_sum_range
      (fun c => penMat (rescale (knots lo hi n deg) (n + 2 * deg + 2) deg) deg dpen
        (n + deg + 1) r c * (a + b * greville (knots lo hi n deg) deg c))] at hl
    simpa [penMatrix, Matrix.mulVec, dotProduct] using hl

/-! ### Which base-learner is kept -/

/-- The base-learner the scan keeps: the largest gain, and among equal gains
the lowest index (`gain > best_gain || (gain == best_gain && j < best_j)`). -/
def IsBest {p : ℕ} (g : Fin p → F) (j : Fin p) : Prop :=
  (∀ k, g k ≤ g j) ∧ ∀ k, g k = g j → j ≤ k

theorem IsBest.unique {p : ℕ} {g : Fin p → F} {j k : Fin p} (hj : IsBest g j)
    (hk : IsBest g k) : j = k :=
  le_antisymm (hj.2 k (le_antisymm (hj.1 k) (hk.1 j))) (hk.2 j (le_antisymm (hk.1 j) (hj.1 k)))

/-- The scan, as a fold over the predictors in ascending order that replaces
the best so far only on a strictly larger gain. -/
def select {p : ℕ} (g : Fin p → F) : Option (Fin p) :=
  RR.Boost.firstBest g (fun _ => true) (List.finRange p)

theorem select_isBest {p : ℕ} {g : Fin p → F} {j : Fin p} (h : select g = some j) :
    IsBest g j := by
  obtain ⟨pre, post, hsplit, -, hpre, hpost⟩ := RR.Boost.firstBest_spec g _ _ j h
  have hpw := List.pairwise_lt_finRange p
  rw [hsplit, List.pairwise_append] at hpw
  obtain ⟨-, hpw2, hpw3⟩ := hpw
  have hpost_lt : ∀ c ∈ post, j < c := (List.pairwise_cons.mp hpw2).1
  have hpre_lt : ∀ c ∈ pre, c < j := fun c hc => hpw3 c hc j (List.mem_cons_self)
  have hmem : ∀ k : Fin p, k ∈ pre ∨ k = j ∨ k ∈ post := by
    intro k
    have : k ∈ List.finRange p := List.mem_finRange k
    rw [hsplit, List.mem_append, List.mem_cons] at this
    exact this
  refine ⟨fun k => ?_, fun k hk => ?_⟩
  · rcases hmem k with h1 | h1 | h1
    · exact (hpre k h1 rfl).le
    · rw [h1]
    · exact hpost k h1 rfl
  · rcases hmem k with h1 | h1 | h1
    · exact absurd hk (hpre k h1 rfl).ne
    · rw [h1]
    · exact (hpost_lt k h1).le

/-- Multiplying all gains by the same positive number does not change the
choice. -/
theorem isBest_scale {p : ℕ} {g : Fin p → F} {c : F} (hc : 0 < c) (j : Fin p) :
    IsBest (fun k => c * g k) j ↔ IsBest g j := by
  unfold IsBest
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨fun k => le_of_mul_le_mul_left (h1 k) hc, fun k hk => h2 k (by simp only [hk])⟩
  · rintro ⟨h1, h2⟩
    exact ⟨fun k => mul_le_mul_of_nonneg_left (h1 k) hc.le,
      fun k hk => h2 k (mul_left_cancel₀ hc.ne' hk)⟩

/-! ### The model: an additive function stored as coefficients -/

section model

variable {J : Type*} [Fintype J] [DecidableEq J] {K : J → Type*} [∀ j, Fintype (K j)]

/-- What the loop carries: the fitted values `F` (link scale) of the training
rows and the accumulated coefficients of every base-learner. -/
structure State (ι : Type*) (J : Type*) (K : J → Type*) (F : Type*) where
  fitted : ι → F
  acc : ∀ j, K j → F

/-- The update of one step: base-learner `j` with fitted coefficients `β`
(`acc[k] += nu * beta_star[k]`, `bgam_addfit(B[jstar], beta_star, nu, F)`). -/
def State.step (B : ∀ j, ι → K j → F) (nu : F) (s : State ι J K F) (j : J) (β : K j → F) :
    State ι J K F where
  fitted := fun i => s.fitted i + nu * fit (B j) β i
  acc := Function.update s.acc j (s.acc j + nu • β)

/-- Several steps, each given by the base-learner chosen and its coefficients. -/
def State.run (B : ∀ j, ι → K j → F) (nu : F) (s : State ι J K F)
    (steps : List (Σ j, K j → F)) : State ι J K F :=
  steps.foldl (fun s st => s.step B nu st.1 st.2) s

/-- The prediction for a new point whose basis rows are `X j`
(`bgam_predict_cpp()`): the starting value plus the sum of the components. -/
def predict (F0 : F) (acc : ∀ j, K j → F) (X : ∀ j, K j → F) : F :=
  F0 + ∑ j, ∑ k, X j k * acc j k

/-- A step changes the coefficients of the chosen base-learner only. -/
theorem step_acc_self (B : ∀ j, ι → K j → F) (nu : F) (s : State ι J K F) (j : J)
    (β : K j → F) : (s.step B nu j β).acc j = s.acc j + nu • β := by
  simp [State.step]

theorem step_acc_of_ne (B : ∀ j, ι → K j → F) (nu : F) (s : State ι J K F) {j j' : J}
    (h : j' ≠ j) (β : K j → F) : (s.step B nu j β).acc j' = s.acc j' := by
  simp [State.step, Function.update_of_ne h]

/-- One step keeps the fitted values equal to the model of the stored
coefficients. -/
theorem step_fitted (B : ∀ j, ι → K j → F) (nu F0 : F) {s : State ι J K F}
    (h : ∀ i, s.fitted i = predict F0 s.acc fun j => B j i) (j : J) (β : K j → F) (i : ι) :
    (s.step B nu j β).fitted i = predict F0 (s.step B nu j β).acc fun j => B j i := by
  have hterm : ∀ j', ∑ k, B j' i k * (s.step B nu j β).acc j' k
      = ∑ k, B j' i k * s.acc j' k + if j' = j then nu * fit (B j) β i else 0 := by
    intro j'
    by_cases hj : j' = j
    · subst hj
      rw [step_acc_self]
      simp only [↓reduceIte]
      unfold fit
      rw [mul_sum, ← sum_add_distrib]
      exact sum_congr rfl fun k _ => by simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
    · rw [step_acc_of_ne B nu s hj]
      simp only [hj, ↓reduceIte, add_zero]
  unfold predict
  rw [sum_congr rfl fun j' _ => hterm j', sum_add_distrib, sum_ite_eq' univ j]
  simp only [mem_univ, ↓reduceIte]
  show s.fitted i + nu * fit (B j) β i = _
  rw [h i]
  unfold predict
  ring

/-- **Storing only the coefficients is exact**: after any number of steps the
fitted values the loop has accumulated are `F0 + Σ_j B_j acc_j`, the values
`predict()` computes from the stored coefficients. -/
theorem run_fitted (B : ∀ j, ι → K j → F) (nu F0 : F) (steps : List (Σ j, K j → F))
    {s : State ι J K F} (h : ∀ i, s.fitted i = predict F0 s.acc fun j => B j i) (i : ι) :
    (s.run B nu steps).fitted i = predict F0 (s.run B nu steps).acc fun j => B j i := by
  induction steps generalizing s with
  | nil => exact h i
  | cons st rest ih => exact ih fun i => step_fitted B nu F0 h st.1 st.2 i

/-- The starting state: all coefficients zero, fitted values `F0`. -/
def State.init (F0 : F) : State ι J K F := ⟨fun _ => F0, fun _ _ => 0⟩

theorem init_fitted (B : ∀ j, ι → K j → F) (F0 : F) (i : ι) :
    (State.init F0 : State ι J K F).fitted i
      = predict F0 (State.init F0 : State ι J K F).acc fun j => B j i := by
  simp [State.init, predict]

/-- A base-learner that is never chosen keeps zero coefficients. -/
theorem run_acc_of_not_mem (B : ∀ j, ι → K j → F) (nu : F) (steps : List (Σ j, K j → F))
    (s : State ι J K F) {j : J} (h : ∀ st ∈ steps, st.1 ≠ j) :
    (s.run B nu steps).acc j = s.acc j := by
  induction steps generalizing s with
  | nil => rfl
  | cons st rest ih =>
    show ((s.step B nu st.1 st.2).run B nu rest).acc j = s.acc j
    rw [ih _ fun st' hst' => h st' (List.mem_cons_of_mem _ hst'),
      step_acc_of_ne B nu s (h st List.mem_cons_self).symm]

/-- The selection frequencies sum to one. -/
theorem selFreq_sum (sel : List J) (h : sel ≠ []) :
    ∑ j, ((sel.count j : ℕ) : F) / (sel.length : F) = 1 := by
  have hlen : (sel.length : F) ≠ 0 := Nat.cast_ne_zero.mpr (by simpa using h)
  rw [← sum_div, ← Nat.cast_sum, div_eq_one_iff_eq hlen]
  have h2 : ∑ j : J, sel.count j = sel.length := by
    rw [← List.sum_toFinset_count_eq_length sel]
    symm
    apply Finset.sum_subset (Finset.subset_univ sel.toFinset)
    intro j _ hj
    exact List.count_eq_zero_of_not_mem (by simpa using hj)
  rw [h2]

end model

/-! ### Invariances -/

/-- Rescaling the residuals rescales the base-learner fit: with `y` replaced
by `a * y + c` and the starting value by `a * F0 + c`, every residual, every
coefficient and every fitted value of a gaussian fit is multiplied by `a`. -/
theorem normalP_smul {w : ι → F} {B : ι → κ → F} {P : Matrix κ κ F} {u : ι → F} {lam : F}
    {β : κ → F} (h : NormalP w B P u lam β) (a : F) :
    NormalP w B P (fun i => a * u i) lam (a • β) := by
  intro j
  have hx : xty w B (fun i => a * u i) j = a * xty w B u j := by
    unfold xty; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  rw [Matrix.mulVec_smul, Matrix.mulVec_smul, hx, ← h j]
  simp only [Pi.smul_apply, smul_eq_mul]
  ring

/-- ... and every gain by `a²`, so the same base-learner is chosen. -/
theorem gain_smul (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) (a : F) :
    gain w B (fun i => a * u i) (a • β) = a ^ 2 * gain w B u β := by
  have hx : xty w B (fun i => a * u i) = a • xty w B u := by
    funext j
    unfold xty
    simp only [Pi.smul_apply, smul_eq_mul]
    rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  unfold gain quad
  rw [hx, Matrix.mulVec_smul, smul_dotProduct, dotProduct_smul, smul_dotProduct, dotProduct_smul]
  simp only [smul_eq_mul]
  ring

/-- The order of the rows does not matter. -/
theorem gram_rowEquiv (e : ι' ≃ ι) (w : ι → F) (B : ι → κ → F) :
    gram (fun i => w (e i)) (fun i => B (e i)) = gram w B := by
  funext j k
  exact Equiv.sum_comp e (fun i => w i * B i j * B i k)

theorem xty_rowEquiv (e : ι' ≃ ι) (w : ι → F) (B : ι → κ → F) (u : ι → F) :
    xty (fun i => w (e i)) (fun i => B (e i)) (fun i => u (e i)) = xty w B u := by
  funext j
  exact Equiv.sum_comp e (fun i => w i * B i j * u i)

theorem normalP_rowEquiv (e : ι' ≃ ι) (w : ι → F) (B : ι → κ → F) (P : Matrix κ κ F)
    (u : ι → F) (lam : F) (β : κ → F) :
    NormalP (fun i => w (e i)) (fun i => B (e i)) P (fun i => u (e i)) lam β
      ↔ NormalP w B P u lam β := by
  unfold NormalP
  rw [gram_rowEquiv, xty_rowEquiv]

theorem gain_rowEquiv (e : ι' ≃ ι) (w : ι → F) (B : ι → κ → F) (u : ι → F) (β : κ → F) :
    gain (fun i => w (e i)) (fun i => B (e i)) (fun i => u (e i)) β = gain w B u β := by
  unfold gain
  rw [gram_rowEquiv, xty_rowEquiv]

/-- A common factor `c` on the weights is the same as dividing `lam` by `c`:
`(c w, c lam)` and `(w, lam)` give the same fit. (`bgam()` rescales the
weights to mean one, so only their relative sizes matter; a `lambda_fixed` is
applied to the rescaled weights, a calibrated `lam` follows them: see
`repeated_rows` in `Weights.lean`.) -/
theorem normalP_weightScale {c : F} (hc : c ≠ 0) (w : ι → F) (B : ι → κ → F)
    (P : Matrix κ κ F) (u : ι → F) (lam : F) (β : κ → F) :
    NormalP (fun i => c * w i) B P u (c * lam) β ↔ NormalP w B P u lam β := by
  have hg : gram (fun i => c * w i) B = c • gram w B := by
    funext j k
    simp only [RR.Ols.gram_apply, Matrix.smul_apply, smul_eq_mul]
    rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  have hx : ∀ j, xty (fun i => c * w i) B u j = c * xty w B u j := by
    intro j
    unfold xty; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  unfold NormalP
  refine forall_congr' fun j => ?_
  rw [hg, hx, Matrix.smul_mulVec]
  simp only [Pi.smul_apply, smul_eq_mul]
  constructor
  · intro h
    apply mul_left_cancel₀ hc
    rw [← h]; ring
  · intro h
    rw [← h]; ring

end RR.Bgam
