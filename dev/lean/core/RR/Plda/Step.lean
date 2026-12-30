import RR.Plda.Basic

/-!
# The minorise-maximise iteration of `plda()`

One pass of the loop in `plda_discriminant` (src/plda.cpp), for the current
vector `b` with `b ⬝ᵥ b ≤ 1`:

1. `u = A b`;
2. `z` = the total-variation (fusion) proximal map of `u` with weight
   `d λ₂ / 2` (`tv1d`; `z = u` for `penalty = "L1"`);
3. `q` = the soft threshold of `z` at `d λ / 2`;
4. the new vector is `q / ‖q‖`, or `0` if `q = 0`.

`IsStep A lo hi d λ λ₂ b b'` says that `b'` is the result of such a pass,
without square roots: `q = c • b'` with `c > 0` and `b' ⬝ᵥ b' = 1`. Step 2 is
specified by its optimality certificate `TVCert` (a vector `t` of one number
per pair of neighbours); that Condat's algorithm returns a vector with such a
certificate is not proved here, only tested.

Main results

* `soft_cases`, `abs_sub_soft_le`, `sub_soft_mul`, `soft_mono`: the soft
  threshold;
* `flsa_min`: a vector with a certificate, soft-thresholded, minimises the
  fused-lasso signal approximation objective
  `½ ‖q - u‖² + τ₁ Σ |q j| + τ₂ Σ |q (hi k) - q (lo k)|` (so "fuse, then
  threshold" is the exact proximal map, and with `τ₁ = 0` the certificate is
  sufficient for the total-variation problem);
* `minorise`: the linear minoriser of the quadratic form;
* `step_max`, `step_zero_max`: the new vector maximises the minorised
  criterion over the unit ball;
* `mm_ascent`, `mm_ascent_l1`: a pass does not decrease the criterion;
* `fixed_stationary`, `fixed_l1_kkt`: what a fixed point satisfies;
* `abs_mulVec_le`, `step_l1_zero`, `isStepL1_zero_of_two_le`: for
  `penalty = "L1"` and `λ ≥ 2` the first pass gives the zero vector;
* `lead_step`, `lead_max`: with `λ = 0` the starting direction (a leading
  eigenvector) is a fixed point and the global maximiser.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Plda

open Finset Matrix
open RR.Lda (maha)
open RR.Enet (soft)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {p r : Type*} [Fintype p] [Fintype r]

/-! ### The soft threshold -/

/-- The three cases of the soft threshold. -/
theorem soft_cases {τ : K} (hτ : 0 ≤ τ) (u : K) :
    (τ < u ∧ soft τ u = u - τ) ∨ (u < -τ ∧ soft τ u = u + τ) ∨ (|u| ≤ τ ∧ soft τ u = 0) := by
  unfold soft
  by_cases h : 0 < |u| - τ
  · by_cases h0 : 0 ≤ u
    · left
      refine ⟨by rw [abs_of_nonneg h0] at h; linarith, ?_⟩
      rw [ite_eq_left_of_eq_true _ _ (eq_true h), ite_eq_left_of_eq_true _ _ (eq_true h0), abs_of_nonneg h0]
    · right; left
      have hneg : u < 0 := not_le.mp h0
      refine ⟨by rw [abs_of_neg hneg] at h; linarith, ?_⟩
      rw [ite_eq_left_of_eq_true _ _ (eq_true h), ite_eq_right_of_eq_false _ _ (eq_false h0), abs_of_neg hneg]
      ring
  · right; right
    exact ⟨by linarith, ite_eq_right_of_eq_false _ _ (eq_false h)⟩

theorem soft_eq_zero {τ : K} (hτ : 0 ≤ τ) {u : K} (h : |u| ≤ τ) : soft τ u = 0 := by
  rcases soft_cases hτ u with ⟨h1, -⟩ | ⟨h1, -⟩ | ⟨-, h2⟩
  · exact absurd (le_abs_self u) (by linarith)
  · exact absurd (neg_abs_le u) (by linarith)
  · exact h2

/-- With threshold zero nothing changes (`λ = 0`). -/
theorem soft_zero_left (u : K) : soft 0 u = u := by
  rcases soft_cases (le_refl (0 : K)) u with ⟨-, h⟩ | ⟨-, h⟩ | ⟨h1, h⟩
  · rw [h, sub_zero]
  · rw [h, add_zero]
  · rw [h]; exact (abs_nonpos_iff.mp h1).symm

/-- The soft threshold moves a number by at most the threshold. -/
theorem abs_sub_soft_le {τ : K} (hτ : 0 ≤ τ) (u : K) : |u - soft τ u| ≤ τ := by
  rcases soft_cases hτ u with ⟨h1, h⟩ | ⟨h1, h⟩ | ⟨h1, h⟩ <;> rw [h]
  · rw [abs_le]; constructor <;> linarith
  · rw [abs_le]; constructor <;> linarith
  · simpa using h1

/-- ... and by exactly the threshold, towards zero, where the result is not
zero. -/
theorem sub_soft_mul {τ : K} (hτ : 0 ≤ τ) (u : K) :
    (u - soft τ u) * soft τ u = τ * |soft τ u| := by
  rcases soft_cases hτ u with ⟨h1, h⟩ | ⟨h1, h⟩ | ⟨h1, h⟩ <;> rw [h]
  · rw [abs_of_pos (by linarith)]; ring
  · rw [abs_of_neg (by linarith)]; ring
  · simp

/-- The soft threshold keeps the order. -/
theorem soft_mono {τ : K} (hτ : 0 ≤ τ) {u v : K} (h : u ≤ v) : soft τ u ≤ soft τ v := by
  rcases soft_cases hτ u with ⟨h1, e1⟩ | ⟨h1, e1⟩ | ⟨h1, e1⟩ <;>
  rcases soft_cases hτ v with ⟨h2, e2⟩ | ⟨h2, e2⟩ | ⟨h2, e2⟩ <;>
  rw [e1, e2] <;> first | linarith | (have := abs_le.mp h1; linarith) |
    (have := abs_le.mp h2; linarith)

theorem softv_zero_left (u : p → K) : softv 0 u = u := funext fun j => soft_zero_left (u j)

/-! ### The fusion step and its certificate -/

section cert

variable [DecidableEq p]

/-- The transpose of the difference operator: `(D' t) j = Σ k, t k ([hi k = j] - [lo k = j])`. -/
def dtr (lo hi : r → p) (t : r → K) (j : p) : K :=
  ∑ k, t k * ((if hi k = j then 1 else 0) - (if lo k = j then 1 else 0))

theorem dtr_dot (lo hi : r → p) (t : r → K) (x : p → K) :
    dtr lo hi t ⬝ᵥ x = ∑ k, t k * (x (hi k) - x (lo k)) := by
  unfold dtr dotProduct
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp_rw [mul_assoc, ← Finset.mul_sum, sub_mul, Finset.sum_sub_distrib]
  simp

/-- **Optimality certificate of the fusion step.** `z` is the output for
input `u` and weight `τ₂`: `u = z + τ₂ D' t`, where every `t k` lies in
`[-1, 1]` and is the sign of `z (hi k) - z (lo k)` where that is not zero. -/
structure TVCert (lo hi : r → p) (τ₂ : K) (u z : p → K) (t : r → K) : Prop where
  bound : ∀ k, |t k| ≤ 1
  sign : ∀ k, t k * (z (hi k) - z (lo k)) = |z (hi k) - z (lo k)|
  stat : ∀ j, u j = z j + τ₂ * dtr lo hi t j

/-- With weight zero the input is its own output (`tv1d` returns `u`). -/
theorem tvCert_zero (lo hi : r → p) (u : p → K) :
    TVCert lo hi 0 u u (fun k => if 0 ≤ u (hi k) - u (lo k) then 1 else -1) := by
  refine ⟨fun k => ?_, fun k => ?_, fun j => by simp⟩
  · split_ifs <;> simp
  · split_ifs with h
    · rw [one_mul, abs_of_nonneg h]
    · rw [abs_of_neg (not_le.mp h)]; ring

variable {lo hi : r → p} {τ₁ τ₂ : K} {u z : p → K} {t : r → K}

theorem cert_dot (h : TVCert lo hi τ₂ u z t) (τ₁ : K) (x : p → K) :
    (u - softv τ₁ z) ⬝ᵥ x
      = ∑ j, (z j - soft τ₁ (z j)) * x j + τ₂ * ∑ k, t k * (x (hi k) - x (lo k)) := by
  rw [← dtr_dot, dotProduct, dotProduct, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [Pi.sub_apply, softv, h.stat j]
  ring

/-- `u - q` is a subgradient of the penalty at zero, ... -/
theorem cert_le (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) (hτ₂ : 0 ≤ τ₂) (x : p → K) :
    (u - softv τ₁ z) ⬝ᵥ x ≤ pen lo hi τ₁ τ₂ x := by
  rw [cert_dot h, pen, l1, tv]
  have hA : ∑ j, (z j - soft τ₁ (z j)) * x j ≤ τ₁ * ∑ j, |x j| := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    calc (z j - soft τ₁ (z j)) * x j ≤ |(z j - soft τ₁ (z j)) * x j| := le_abs_self _
      _ = |z j - soft τ₁ (z j)| * |x j| := abs_mul _ _
      _ ≤ τ₁ * |x j| := mul_le_mul_of_nonneg_right (abs_sub_soft_le hτ₁ _) (abs_nonneg _)
  have hB : ∑ k, t k * (x (hi k) - x (lo k)) ≤ ∑ k, |x (hi k) - x (lo k)| := by
    refine Finset.sum_le_sum fun k _ => ?_
    calc t k * (x (hi k) - x (lo k)) ≤ |t k * (x (hi k) - x (lo k))| := le_abs_self _
      _ = |t k| * |x (hi k) - x (lo k)| := abs_mul _ _
      _ ≤ 1 * |x (hi k) - x (lo k)| := mul_le_mul_of_nonneg_right (h.bound k) (abs_nonneg _)
      _ = _ := one_mul _
  exact add_le_add hA (mul_le_mul_of_nonneg_left hB hτ₂)

/-- ... and at `q` itself (Friedman et al. 2007: soft-thresholding keeps the
order of neighbours, so the signs `t` remain valid after it). -/
theorem cert_eq (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) :
    (u - softv τ₁ z) ⬝ᵥ softv τ₁ z = pen lo hi τ₁ τ₂ (softv τ₁ z) := by
  rw [cert_dot h, pen, l1, tv]
  congr 1
  · rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => sub_soft_mul hτ₁ (z j)
  · congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [softv]
    have hs := h.sign k
    have hb := abs_le.mp (h.bound k)
    rcases lt_trichotomy (z (lo k)) (z (hi k)) with hlt | heq | hgt
    · have ht : t k = 1 := by
        rw [abs_of_pos (sub_pos.mpr hlt)] at hs
        have : (t k - 1) * (z (hi k) - z (lo k)) = 0 := by linarith
        rcases mul_eq_zero.mp this with h0 | h0
        · linarith
        · linarith
      rw [ht, one_mul, abs_of_nonneg (sub_nonneg.mpr (soft_mono hτ₁ hlt.le))]
    · rw [heq]; simp
    · have ht : t k = -1 := by
        rw [abs_of_neg (sub_neg.mpr hgt)] at hs
        have : (t k + 1) * (z (hi k) - z (lo k)) = 0 := by linarith
        rcases mul_eq_zero.mp this with h0 | h0
        · linarith
        · linarith
      rw [ht, abs_of_nonpos (sub_nonpos.mpr (soft_mono hτ₁ hgt.le))]
      ring

/-- **"Fuse, then threshold" is the exact proximal map.** If `z` has a
certificate for the fusion step, `q = soft τ₁ z` minimises
`½ ‖q - u‖² + τ₁ Σ |q j| + τ₂ Σ |q (hi k) - q (lo k)|`, and every other `c`
is worse by at least `½ ‖c - q‖²` (so the minimiser is unique). With
`τ₁ = 0` this says that the certificate is sufficient for the fusion step. -/
theorem flsa_min (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) (hτ₂ : 0 ≤ τ₂) (c : p → K) :
    1 / 2 * ∑ j, (softv τ₁ z j - u j) ^ 2 + pen lo hi τ₁ τ₂ (softv τ₁ z)
        + 1 / 2 * ∑ j, (c j - softv τ₁ z j) ^ 2
      ≤ 1 / 2 * ∑ j, (c j - u j) ^ 2 + pen lo hi τ₁ τ₂ c := by
  have h1 := cert_le h hτ₁ hτ₂ c
  have h2 := cert_eq (τ₁ := τ₁) h hτ₁
  have e : ∑ j, (c j - u j) ^ 2
      = ∑ j, (softv τ₁ z j - u j) ^ 2 + ∑ j, (c j - softv τ₁ z j) ^ 2
        - 2 * ((u - softv τ₁ z) ⬝ᵥ c) + 2 * ((u - softv τ₁ z) ⬝ᵥ softv τ₁ z) := by
    simp only [dotProduct, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib,
      Pi.sub_apply]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [e]
  linarith

/-- The fusion step alone: a vector with a certificate is the minimiser of
`½ ‖z - u‖² + τ₂ Σ |z (hi k) - z (lo k)|`. -/
theorem tv_min (h : TVCert lo hi τ₂ u z t) (hτ₂ : 0 ≤ τ₂) (c : p → K) :
    1 / 2 * ∑ j, (z j - u j) ^ 2 + τ₂ * tv lo hi z + 1 / 2 * ∑ j, (c j - z j) ^ 2
      ≤ 1 / 2 * ∑ j, (c j - u j) ^ 2 + τ₂ * tv lo hi c := by
  have := flsa_min h (le_refl 0) hτ₂ c
  simpa [softv_zero_left, pen] using this

/-- The output of the fusion step is unique. -/
theorem tvCert_unique {z' : p → K} {t' : r → K} (h : TVCert lo hi τ₂ u z t)
    (h' : TVCert lo hi τ₂ u z' t') (hτ₂ : 0 ≤ τ₂) : z = z' := by
  have a := tv_min h hτ₂ z'
  have b := tv_min h' hτ₂ z
  have e : ∑ j, (z j - z' j) ^ 2 = ∑ j, (z' j - z j) ^ 2 :=
    Finset.sum_congr rfl fun j _ => by ring
  have hz : ∑ j, (z' j - z j) ^ 2 ≤ 0 := by linarith
  have h0 := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => sq_nonneg (z' j - z j)).mp
    (le_antisymm hz (Finset.sum_nonneg fun j _ => sq_nonneg _))
  funext j
  have := h0 j (Finset.mem_univ j)
  have := pow_eq_zero_iff (two_ne_zero) |>.mp this
  linarith

/-! ### The update maximises the minorised criterion -/

/-- **The update is exact.** Over the unit ball, `β ↦ β · u - pen β` is
largest at `b' = q / ‖q‖` (`q = c • b'`, `c > 0`, `b'` of unit length), where
`q` is the fused and thresholded `u`. -/
theorem step_max (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) (hτ₂ : 0 ≤ τ₂) {bs : p → K}
    {c : K} (hc : 0 < c) (hq : softv τ₁ z = c • bs) (hn : bs ⬝ᵥ bs = 1) (β : p → K)
    (hβ : β ⬝ᵥ β ≤ 1) :
    β ⬝ᵥ u - pen lo hi τ₁ τ₂ β ≤ bs ⬝ᵥ u - pen lo hi τ₁ τ₂ bs := by
  have h1 := cert_le h hτ₁ hτ₂ β
  have h2 := cert_eq (τ₁ := τ₁) h hτ₁
  rw [hq, pen_smul lo hi τ₁ τ₂ hc.le, dotProduct_smul, smul_eq_mul] at h2
  have h3 : (u - c • bs) ⬝ᵥ bs = pen lo hi τ₁ τ₂ bs := mul_left_cancel₀ hc.ne' h2
  rw [hq] at h1
  rw [sub_dotProduct, dotProduct_comm u β] at h1
  rw [sub_dotProduct, dotProduct_comm u bs, smul_dotProduct, hn, smul_eq_mul, mul_one] at h3
  have h4 : (c • bs) ⬝ᵥ β = c * (bs ⬝ᵥ β) := by rw [smul_dotProduct, smul_eq_mul]
  have h5 : bs ⬝ᵥ β ≤ 1 := by
    have : 0 ≤ (bs - β) ⬝ᵥ (bs - β) := Finset.sum_nonneg fun j _ => mul_self_nonneg _
    simp only [sub_dotProduct, dotProduct_sub, dotProduct_comm β bs] at this
    linarith
  nlinarith

/-- The value of the maximum is `‖q‖`. -/
theorem step_value (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) {bs : p → K}
    {c : K} (hc : 0 < c) (hq : softv τ₁ z = c • bs) (hn : bs ⬝ᵥ bs = 1) :
    bs ⬝ᵥ u - pen lo hi τ₁ τ₂ bs = c := by
  have h2 := cert_eq (τ₁ := τ₁) h hτ₁
  rw [hq, pen_smul lo hi τ₁ τ₂ hc.le, dotProduct_smul, smul_eq_mul] at h2
  have h3 : (u - c • bs) ⬝ᵥ bs = pen lo hi τ₁ τ₂ bs := mul_left_cancel₀ hc.ne' h2
  rw [sub_dotProduct, dotProduct_comm u bs, smul_dotProduct, hn, smul_eq_mul, mul_one] at h3
  linarith

/-- When everything is thresholded away, the maximiser is the zero vector
(over all `β`, not only the unit ball). -/
theorem step_zero_max (h : TVCert lo hi τ₂ u z t) (hτ₁ : 0 ≤ τ₁) (hτ₂ : 0 ≤ τ₂)
    (hq : softv τ₁ z = 0) (β : p → K) :
    β ⬝ᵥ u - pen lo hi τ₁ τ₂ β ≤ (0 : p → K) ⬝ᵥ u - pen lo hi τ₁ τ₂ 0 := by
  have h1 := cert_le h hτ₁ hτ₂ β
  rw [hq, sub_zero, dotProduct_comm] at h1
  rw [pen_zero, zero_dotProduct]
  linarith

end cert

/-! ### Monotone ascent -/

/-- **The minoriser.** For a symmetric positive semidefinite `A`, the
quadratic form lies above its tangent at `b`. -/
theorem minorise (A : Matrix p p K) (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v) (b β : p → K) :
    2 * (β ⬝ᵥ A *ᵥ b) - maha A b ≤ maha A β := by
  have h := hpsd (β - b)
  have hs : b ⬝ᵥ A *ᵥ β = β ⬝ᵥ A *ᵥ b := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hA, dotProduct_comm]
  simp only [maha, mulVec_sub, sub_dotProduct, dotProduct_sub, hs] at h ⊢
  linarith

variable [DecidableEq p]

/-- `b'` is the result of one pass of the loop from `b`. -/
def IsStep (A : Matrix p p K) (lo hi : r → p) (d lam lam2 : K) (b b' : p → K) : Prop :=
  ∃ (z : p → K) (t : r → K), TVCert lo hi (d * lam2 / 2) (A *ᵥ b) z t ∧
    ((softv (d * lam / 2) z = 0 ∧ b' = 0) ∨
      ∃ c : K, 0 < c ∧ softv (d * lam / 2) z = c • b' ∧ b' ⬝ᵥ b' = 1)

/-- One pass for `penalty = "L1"`: threshold `A b` at `d λ / 2`, normalise. -/
def IsStepL1 (A : Matrix p p K) (d lam : K) (b b' : p → K) : Prop :=
  (softv (d * lam / 2) (A *ᵥ b) = 0 ∧ b' = 0) ∨
    ∃ c : K, 0 < c ∧ softv (d * lam / 2) (A *ᵥ b) = c • b' ∧ b' ⬝ᵥ b' = 1

/-- The lasso pass is the fused pass with `λ₂ = 0`, whatever the pairs. -/
theorem isStep_of_l1 {A : Matrix p p K} (lo hi : r → p) {d lam : K} {b b' : p → K}
    (h : IsStepL1 A d lam b b') : IsStep A lo hi d lam 0 b b' :=
  ⟨A *ᵥ b, _, by simpa using tvCert_zero lo hi (A *ᵥ b), h⟩

/-- The result of a pass is the zero vector or has unit length. -/
theorem isStep_norm {A : Matrix p p K} {lo hi : r → p} {d lam lam2 : K} {b b' : p → K}
    (h : IsStep A lo hi d lam lam2 b b') : b' ⬝ᵥ b' ≤ 1 := by
  obtain ⟨z, t, -, ⟨-, rfl⟩ | ⟨c, -, -, hn⟩⟩ := h
  · simp
  · exact hn.le

/-- The result of a pass maximises the minorised criterion
`β ↦ 2 β · A b - d pen β` over the unit ball. -/
theorem isStep_max {A : Matrix p p K} {lo hi : r → p} {d lam lam2 : K} {b b' : p → K}
    (hd : 0 ≤ d) (hlam : 0 ≤ lam) (hlam2 : 0 ≤ lam2) (h : IsStep A lo hi d lam lam2 b b')
    (β : p → K) (hβ : β ⬝ᵥ β ≤ 1) :
    2 * (β ⬝ᵥ A *ᵥ b) - d * pen lo hi lam lam2 β
      ≤ 2 * (b' ⬝ᵥ A *ᵥ b) - d * pen lo hi lam lam2 b' := by
  have h1 : 0 ≤ d * lam / 2 := by positivity
  have h2 : 0 ≤ d * lam2 / 2 := by positivity
  have e : ∀ x, pen lo hi (d * lam / 2) (d * lam2 / 2) x = d / 2 * pen lo hi lam lam2 x := by
    intro x; simp only [pen]; ring
  obtain ⟨z, t, hcert, ⟨hq, rfl⟩ | ⟨c, hc, hq, hn⟩⟩ := h
  · have := step_zero_max hcert h1 h2 hq β
    rw [e, e] at this
    linarith
  · have := step_max hcert h1 h2 hc hq hn β hβ
    rw [e, e] at this
    linarith

/-- **Monotone ascent.** A pass of the loop does not decrease the criterion.
(The code stops with an error if it ever sees a decrease of more than
`1e-6`.) -/
theorem mm_ascent {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v)
    {lo hi : r → p} {d lam lam2 : K} (hd : 0 ≤ d) (hlam : 0 ≤ lam) (hlam2 : 0 ≤ lam2)
    {b b' : p → K} (hb : b ⬝ᵥ b ≤ 1) (h : IsStep A lo hi d lam lam2 b b') :
    crit A lo hi d lam lam2 b ≤ crit A lo hi d lam lam2 b' := by
  have h1 := isStep_max hd hlam hlam2 h b hb
  have h2 := minorise A hA hpsd b b'
  simp only [crit]
  have e : b ⬝ᵥ A *ᵥ b = maha A b := rfl
  rw [e] at h1
  linarith

theorem mm_ascent_l1 {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v)
    {d lam : K} (hd : 0 ≤ d) (hlam : 0 ≤ lam) {b b' : p → K} (hb : b ⬝ᵥ b ≤ 1)
    (h : IsStepL1 A d lam b b') : critL1 A d lam b ≤ critL1 A d lam b' := by
  have := mm_ascent hA hpsd hd hlam (le_refl 0) hb
    (isStep_of_l1 (fun k : Fin 0 => k.elim0) (fun k : Fin 0 => k.elim0) h)
  simpa only [crit_lam2_zero] using this

/-- **A fixed point is stationary**: at a vector the loop does not move,
no vector of the unit ball improves the minorised criterion; that is, the
directional derivative of the criterion at `b` towards any `β` of the unit
ball is not positive. -/
theorem fixed_stationary {A : Matrix p p K} {lo hi : r → p} {d lam lam2 : K} {b : p → K}
    (hd : 0 ≤ d) (hlam : 0 ≤ lam) (hlam2 : 0 ≤ lam2) (h : IsStep A lo hi d lam lam2 b b)
    (β : p → K) (hβ : β ⬝ᵥ β ≤ 1) :
    2 * ((β - b) ⬝ᵥ A *ᵥ b) ≤ d * (pen lo hi lam lam2 β - pen lo hi lam lam2 b) := by
  have := isStep_max hd hlam hlam2 h β hβ
  rw [sub_dotProduct]
  linarith

/-- The fixed-point conditions for `penalty = "L1"`, entry by entry: for some
`c > 0`, `(A b) j = c b j + (d λ / 2) sign (b j)` where `b j ≠ 0`, and
`|(A b) j| ≤ d λ / 2` where `b j = 0`. -/
theorem fixed_l1_kkt {A : Matrix p p K} {d lam : K} {b : p → K} (hd : 0 ≤ d) (hlam : 0 ≤ lam)
    (h : IsStepL1 A d lam b b) (hb : b ≠ 0) :
    ∃ c, 0 < c ∧ ∀ j, (0 < b j → (A *ᵥ b) j = c * b j + d * lam / 2) ∧
      (b j < 0 → (A *ᵥ b) j = c * b j - d * lam / 2) ∧
      (b j = 0 → |(A *ᵥ b) j| ≤ d * lam / 2) := by
  have hτ : 0 ≤ d * lam / 2 := by positivity
  rcases h with ⟨-, h0⟩ | ⟨c, hc, hq, -⟩
  · exact absurd h0 hb
  refine ⟨c, hc, fun j => ?_⟩
  have hj : soft (d * lam / 2) ((A *ᵥ b) j) = c * b j := by
    have := congrFun hq j
    simpa [softv] using this
  rcases soft_cases hτ ((A *ᵥ b) j) with ⟨h1, e⟩ | ⟨h1, e⟩ | ⟨h1, e⟩ <;> rw [e] at hj
  · have hpos : 0 < b j := by
      have : 0 < c * b j := by linarith
      rcases (mul_pos_iff.mp this) with ⟨_, h⟩ | ⟨h', _⟩
      · exact h
      · exact absurd h' (not_lt.mpr hc.le)
    exact ⟨fun _ => by linarith, fun hn => absurd hpos (not_lt.mpr hn.le),
      fun hz => absurd hz hpos.ne'⟩
  · have hneg : b j < 0 := by
      have : c * b j < 0 := by linarith
      rcases (mul_neg_iff.mp this) with ⟨_, h⟩ | ⟨h', _⟩
      · exact h
      · exact absurd h' (not_lt.mpr hc.le)
    exact ⟨fun hp => absurd hneg (not_lt.mpr hp.le), fun _ => by linarith,
      fun hz => absurd hz hneg.ne⟩
  · have hz : b j = 0 := by
      rcases mul_eq_zero.mp hj.symm with h | h
      · exact absurd h hc.ne'
      · exact h
    exact ⟨fun hp => absurd hz hp.ne', fun hn => absurd hz hn.ne, fun _ => h1⟩

/-! ### The penalty above which the solution is zero -/

/-- If `d` bounds the quadratic form of `A` on the unit ball (it is the
largest eigenvalue), no entry of `A b` exceeds `d` for `b` in the unit ball. -/
theorem abs_mulVec_le {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v) {d : K}
    (hd : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)) {b : p → K} (hb : b ⬝ᵥ b ≤ 1) (j : p) :
    |(A *ᵥ b) j| ≤ d := by
  have hcs := RR.Lda.maha_cauchy_schwarz A hA hpsd (Pi.single j 1) b
  rw [single_dotProduct, one_mul] at hcs
  have h1 := hd (Pi.single j 1)
  rw [single_dotProduct, one_mul, Pi.single_eq_same, mul_one] at h1
  have h0 := hpsd (Pi.single j 1)
  have hd0 : 0 ≤ d := h0.trans h1
  have h2 : maha A b ≤ d := (hd b).trans (by nlinarith)
  have h3 : ((A *ᵥ b) j) ^ 2 ≤ d ^ 2 := by
    calc ((A *ᵥ b) j) ^ 2 ≤ maha A (Pi.single j 1) * maha A b := hcs
      _ ≤ d * d := mul_le_mul h1 h2 (hpsd b) hd0
      _ = d ^ 2 := (pow_two d).symm
  exact abs_le.mpr (abs_le_of_sq_le_sq' h3 hd0)

/-- **For `λ ≥ 2` everything is thresholded away** (`penalty = "L1"`): the
threshold `d λ / 2` is at least `d`, and no entry of `A b` exceeds `d`. -/
theorem step_l1_zero {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v) {d : K}
    (hd : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)) {lam : K} (hlam : 2 ≤ lam) {b : p → K}
    (hb : b ⬝ᵥ b ≤ 1) : softv (d * lam / 2) (A *ᵥ b) = 0 := by
  funext j
  have h := abs_mulVec_le hA hpsd hd hb j
  have hd0 : 0 ≤ d := (abs_nonneg _).trans h
  have hle : d ≤ d * lam / 2 := by nlinarith
  exact soft_eq_zero (hd0.trans hle) (h.trans hle)

/-- So for `λ ≥ 2` the first pass ends at the zero vector, where the loop
stops: the fitted discriminant vector is zero. -/
theorem isStepL1_zero_of_two_le {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v)
    {d : K} (hd : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)) {lam : K} (hlam : 2 ≤ lam) {b b' : p → K}
    (hb : b ⬝ᵥ b ≤ 1) : IsStepL1 A d lam b b' ↔ b' = 0 := by
  have h0 := step_l1_zero hA hpsd hd hlam hb
  constructor
  · rintro (⟨-, h⟩ | ⟨c, hc, hq, hn⟩)
    · exact h
    · rw [h0] at hq
      have : b' = 0 := by
        funext j
        have := congrFun hq j
        simp only [Pi.zero_apply, Pi.smul_apply, smul_eq_mul] at this
        rcases mul_eq_zero.mp this.symm with h | h
        · exact absurd h hc.ne'
        · exact h
      exact this
  · rintro rfl
    exact Or.inl ⟨h0, rfl⟩

/-! ### No penalty -/

/-- A leading eigenvalue is not negative. -/
theorem IsLead.nonneg {A : Matrix p p K} {d : K} {v : p → K} (h : IsLead A d v)
    (hpsd : ∀ x, 0 ≤ maha A x) : 0 ≤ d := by
  have := h.top v
  rw [h.unit, mul_one] at this
  exact (hpsd v).trans this

theorem IsLead.maha_eq {A : Matrix p p K} {d : K} {v : p → K} (h : IsLead A d v) :
    maha A v = d := by
  unfold maha
  rw [h.eig, dotProduct_smul, h.unit, smul_eq_mul, mul_one]

/-- With `λ = 0` the loop is the power iteration, and the starting direction
(a leading eigenvector) is a fixed point. -/
theorem lead_step {A : Matrix p p K} {d : K} {v : p → K} (h : IsLead A d v) (hd : 0 < d) :
    IsStepL1 A d 0 v v :=
  Or.inr ⟨d, hd, by simp [softv_zero_left, h.eig], h.unit⟩

/-- ... and it is the global maximiser of the unpenalised criterion over the
unit ball, with value `d`. -/
theorem lead_max {A : Matrix p p K} {d : K} {v : p → K} (h : IsLead A d v)
    (hpsd : ∀ x, 0 ≤ maha A x) (β : p → K) (hβ : β ⬝ᵥ β ≤ 1) : maha A β ≤ maha A v := by
  rw [h.maha_eq]
  have hd := h.nonneg hpsd
  calc maha A β ≤ d * (β ⬝ᵥ β) := h.top β
    _ ≤ d * 1 := mul_le_mul_of_nonneg_left hβ hd
    _ = d := mul_one d

end RR.Plda
