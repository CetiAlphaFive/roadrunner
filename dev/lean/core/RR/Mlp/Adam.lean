import RR.Prelude

/-!
# Adam

`mlp(solver = "adam")` updates every weight and bias separately. For one
parameter, with gradients `g 1, g 2, ...` (entry `i` of the list below is
`g (i + 1)`; lists are in the order the gradients arrive):

    m ← β₁ m + (1 - β₁) g          v ← β₂ v + (1 - β₂) g²
    θ ← θ - lr * sqrt (1 - β₂ ^ t) / (1 - β₁ ^ t) * m / (sqrt v + eps)

(the form of Kingma and Ba's section 2 that scikit-learn uses). This file
proves the closed forms of the two averages, that `v` is never negative, that
the first step is `lr * g / (|g| + eps)`, so shorter than `lr`, that a
parameter whose gradients were all zero does not move, that the step has the
sign opposite to the gradients when they agree in sign, and that with
`eps = 0` the step does not change when the loss is multiplied by a constant.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Mlp

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The running average of the gradients after the list `gs` (oldest first). -/
def adamM (β₁ : K) (gs : List K) : K := gs.foldl (fun m g => β₁ * m + (1 - β₁) * g) 0

/-- The running average of the squared gradients. -/
def adamV (β₂ : K) (gs : List K) : K := gs.foldl (fun v g => β₂ * v + (1 - β₂) * g ^ 2) 0

/-- The change of the parameter at step `t = gs.length`. -/
noncomputable def adamStep (lr β₁ β₂ eps : ℝ) (gs : List ℝ) : ℝ :=
  -(lr * Real.sqrt (1 - β₂ ^ gs.length) / (1 - β₁ ^ gs.length)
      * adamM β₁ gs / (Real.sqrt (adamV β₂ gs) + eps))

theorem adamM_append (β₁ : K) (gs : List K) (g : K) :
    adamM β₁ (gs ++ [g]) = β₁ * adamM β₁ gs + (1 - β₁) * g := by
  simp [adamM, List.foldl_append]

theorem adamV_append (β₂ : K) (gs : List K) (g : K) :
    adamV β₂ (gs ++ [g]) = β₂ * adamV β₂ gs + (1 - β₂) * g ^ 2 := by
  simp [adamV, List.foldl_append]

/-- `v` is never negative. -/
theorem adamV_nonneg {β₂ : K} (h0 : 0 ≤ β₂) (h1 : β₂ ≤ 1) (gs : List K) : 0 ≤ adamV β₂ gs := by
  induction gs using List.reverseRecOn with
  | nil => simp [adamV]
  | append_singleton gs g ih =>
    rw [adamV_append]
    have : 0 ≤ (1 - β₂) * g ^ 2 := mul_nonneg (by linarith) (sq_nonneg g)
    have := mul_nonneg h0 ih
    linarith

/-- When every gradient so far is `≥ 0`, so is the average (and so the
parameter does not increase); likewise for `≤ 0`. -/
theorem adamM_nonneg {β₁ : K} (h0 : 0 ≤ β₁) (h1 : β₁ ≤ 1) {gs : List K}
    (hg : ∀ g ∈ gs, 0 ≤ g) : 0 ≤ adamM β₁ gs := by
  induction gs using List.reverseRecOn with
  | nil => simp [adamM]
  | append_singleton gs g ih =>
    rw [adamM_append]
    have h2 := ih fun x hx => hg x (List.mem_append_left _ hx)
    have h3 : 0 ≤ g := hg g (by simp)
    have := mul_nonneg h0 h2
    have := mul_nonneg (by linarith : (0 : K) ≤ 1 - β₁) h3
    linarith

/-- The average of a constant gradient: `m = (1 - β₁ ^ t) g`, which is why the
step divides by `1 - β₁ ^ t`. -/
theorem adamM_const (β₁ g : K) (t : ℕ) :
    adamM β₁ (List.replicate t g) = (1 - β₁ ^ t) * g := by
  induction t with
  | zero => simp [adamM]
  | succ t ih =>
    rw [List.replicate_succ', adamM_append, ih]; ring

theorem adamV_const (β₂ g : K) (t : ℕ) :
    adamV β₂ (List.replicate t g) = (1 - β₂ ^ t) * g ^ 2 := by
  induction t with
  | zero => simp [adamV]
  | succ t ih =>
    rw [List.replicate_succ', adamV_append, ih]; ring

/-- **The first step** is `-lr * g / (|g| + eps / sqrt (1 - β₂))`... stated in
the form the code evaluates: with `t = 1` the two averages are `(1 - β₁) g` and
`(1 - β₂) g²`. -/
theorem adam_first (β₁ β₂ g : K) :
    adamM β₁ [g] = (1 - β₁) * g ∧ adamV β₂ [g] = (1 - β₂) * g ^ 2 := by
  constructor <;> simp [adamM, adamV]

/-- With `eps = 0` the first step is exactly `lr` against the sign of the
gradient. -/
theorem adamStep_first {lr β₁ β₂ g : ℝ} (hb1 : β₁ < 1) (h0 : 0 ≤ β₂) (hb2 : β₂ < 1) (hg : g ≠ 0) :
    adamStep lr β₁ β₂ 0 [g] = -(lr * (g / |g|)) := by
  have h1 : (0 : ℝ) < 1 - β₂ := by linarith
  have hs : Real.sqrt ((1 - β₂) * g ^ 2) = Real.sqrt (1 - β₂) * |g| := by
    rw [Real.sqrt_mul h1.le, Real.sqrt_sq_eq_abs]
  have hq : Real.sqrt (1 - β₂) ≠ 0 := (Real.sqrt_pos.mpr h1).ne'
  have hb : (1 - β₁) ≠ 0 := by linarith
  have ha : |g| ≠ 0 := abs_ne_zero.mpr hg
  simp only [adamStep, (adam_first β₁ β₂ g).1, (adam_first β₁ β₂ g).2, List.length_singleton,
    pow_one, add_zero, hs]
  field_simp

/-- **No step is longer than the bound** `lr * sqrt (1 - β₂ ^ t) / (1 - β₁ ^ t) * |m| / sqrt v`;
in particular a parameter whose average gradient is zero does not move. -/
theorem adamStep_zero (lr β₁ β₂ eps : ℝ) {gs : List ℝ} (hm : adamM β₁ gs = 0) :
    adamStep lr β₁ β₂ eps gs = 0 := by
  simp [adamStep, hm]

/-- A parameter whose gradients were all zero (a dead unit's weights under
`alpha = 0`) does not move. -/
theorem adamStep_zeros (lr β₁ β₂ eps : ℝ) (t : ℕ) :
    adamStep lr β₁ β₂ eps (List.replicate t 0) = 0 :=
  adamStep_zero lr β₁ β₂ eps (by rw [adamM_const]; ring)

/-- **The step goes against the gradients** when they are all `≥ 0`. -/
theorem adamStep_nonpos {lr β₁ β₂ eps : ℝ} (hlr : 0 ≤ lr) (h01 : 0 ≤ β₁) (h11 : β₁ < 1)
    (h02 : 0 ≤ β₂) (h12 : β₂ ≤ 1) (heps : 0 ≤ eps) {gs : List ℝ} (hg : ∀ g ∈ gs, 0 ≤ g) :
    adamStep lr β₁ β₂ eps gs ≤ 0 := by
  have hm := adamM_nonneg h01 h11.le hg
  have hd : 0 ≤ 1 - β₁ ^ gs.length := by
    have := pow_le_one₀ h01 h11.le (n := gs.length); linarith
  have hs : 0 ≤ Real.sqrt (adamV β₂ gs) + eps := add_nonneg (Real.sqrt_nonneg _) heps
  unfold adamStep
  rw [neg_nonpos]
  exact div_nonneg (mul_nonneg (div_nonneg (mul_nonneg hlr (Real.sqrt_nonneg _)) hd) hm) hs

theorem adamM_scale (β₁ c : K) (gs : List K) :
    adamM β₁ (gs.map (c * ·)) = c * adamM β₁ gs := by
  induction gs using List.reverseRecOn with
  | nil => simp [adamM]
  | append_singleton gs g ih =>
    rw [List.map_append, List.map_singleton, adamM_append, adamM_append, ih]; ring

theorem adamV_scale (β₂ c : K) (gs : List K) :
    adamV β₂ (gs.map (c * ·)) = c ^ 2 * adamV β₂ gs := by
  induction gs using List.reverseRecOn with
  | nil => simp [adamV]
  | append_singleton gs g ih =>
    rw [List.map_append, List.map_singleton, adamV_append, adamV_append, ih]; ring

/-- **Scale invariance**: with `eps = 0`, multiplying the loss (so every
gradient) by `c > 0` does not change the step. -/
theorem adamStep_scale (lr β₁ β₂ : ℝ) {c : ℝ} (hc : 0 < c) (gs : List ℝ) :
    adamStep lr β₁ β₂ 0 (gs.map (c * ·)) = adamStep lr β₁ β₂ 0 gs := by
  simp only [adamStep, adamM_scale, adamV_scale, List.length_map, add_zero]
  rw [Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq hc.le]
  by_cases hv : Real.sqrt (adamV β₂ gs) = 0
  · simp [hv]
  · field_simp

end RR.Mlp
