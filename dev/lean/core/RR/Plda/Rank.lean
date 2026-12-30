import RR.Plda.Deflate

/-!
# Where the discriminant vectors must be zero, decided without rounding

Two comparisons in `plda_solve` / `plda_discriminant` (src/plda.cpp) are
equalities in exact arithmetic for whole families of inputs, and rounding used
to decide them. This file has the facts that let the code decide them by a
rule instead.

**The penalty at or above 2.** For `λ ≥ 2` the threshold `d λ / 2` is at least
`d`, and no entry of `A b` exceeds `d` (`abs_mulVec_le`). With one predictor
the entry *equals* `d`. `isStepL1_zero_of_two_le` (Step.lean) covers
`penalty = "L1"`; here

* `tvCert_abs_le`: the fusion step does not take any entry outside the range
  of its input, so
* `isStep_zero_of_two_le`: the same holds for `penalty = "fused"`.

The code therefore returns zero vectors for `λ ≥ 2` without running a pass.

**More vectors than the between-class matrix has rank.**

* `rank_bmat_le_card`, `rank_bmat_lt_card`, `rank_bmat_stdMean_lt_card`: the
  code's `B` has rank at most the number of predictors, and less than the
  number of classes, because its rows weighted by `√π g` add up to zero
  (the data are centred at the overall mean);
* `isStep_mulVec_ne_zero`, `not_mem_span_of_deflated_ne_zero`: a vector found
  by a pass on the deflated matrix is zero or `B` sends it outside the span of
  the earlier `B β`: every vector that is not zero uses up one dimension;
* `orth_linearIndependent`, `deflated_eq_zero_of_rank`: once as many mutually
  orthogonal non-zero vectors `B β` have been found as `B` has rank, the
  deflated matrix is zero, so every further vector is zero.

So vector number `k` (counting from 1) is zero whenever
`k > min (number of predictors) (number of classes - 1)`; the code does not
compute it. (A class without rows has a zero row in `B` and is not counted.)

**Below that bound** the class means can still span fewer dimensions (a
constant or repeated predictor, classes with equal means). Then the leading
eigenvalue `d` of the deflated matrix is zero in exact arithmetic and rounding
error in floating point, and the code treats `d ≤ tol * d₁ + e` as zero
(`Negligible`; `d₁` is the `d` of the first vector, `e` an allowance for the
centring of the predictors).

* `negligible_iff_eq_zero`: the rule agrees with the exact one (`d = 0`)
  whenever the exact `d` is zero or above the level;
* `maha_le_of_negligible`: what the rule can drop is a direction whose
  between-class variance is at most the level.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Plda

open Finset Matrix
open RR.Lda (maha propPrior)
open RR.Enet (soft)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n p r ι c : Type*} [Fintype n] [Fintype p] [Fintype r] [Fintype ι] [Fintype c]

/-! ### The fusion step stays within the range of its input -/

/-- `x` brought into `[-m, m]`. -/
def clampv (m x : K) : K := max (-m) (min m x)

theorem clampv_abs_le {m : K} (hm : 0 ≤ m) (x : K) : |clampv m x| ≤ m := by
  unfold clampv
  rw [abs_le]
  constructor
  · exact le_max_left _ _
  · exact max_le (by linarith) (min_le_left _ _)

theorem clampv_cases {m : K} (hm : 0 ≤ m) (x : K) :
    (x < -m ∧ clampv m x = -m) ∨ (m < x ∧ clampv m x = m) ∨ (|x| ≤ m ∧ clampv m x = x) := by
  unfold clampv
  rcases lt_or_ge x (-m) with h | h
  · left
    exact ⟨h, by rw [min_eq_right (by linarith), max_eq_left h.le]⟩
  · rcases lt_or_ge m x with h' | h'
    · right; left
      exact ⟨h', by rw [min_eq_left h'.le, max_eq_right (by linarith)]⟩
    · right; right
      exact ⟨abs_le.mpr ⟨h, h'⟩, by rw [min_eq_right h', max_eq_right h]⟩

/-- Clamping does not move two numbers apart. -/
theorem clampv_lip {m : K} (hm : 0 ≤ m) (x y : K) : |clampv m x - clampv m y| ≤ |x - y| := by
  rcases clampv_cases hm x with ⟨h1, e1⟩ | ⟨h1, e1⟩ | ⟨h1, e1⟩ <;>
  rcases clampv_cases hm y with ⟨h2, e2⟩ | ⟨h2, e2⟩ | ⟨h2, e2⟩ <;>
  rw [e1, e2] <;> (try rw [abs_le] at h1) <;> (try rw [abs_le] at h2) <;>
  rcases abs_cases (x - y) with ⟨ha, _⟩ | ⟨ha, _⟩ <;> rw [ha, abs_le] <;>
  constructor <;> linarith

/-- Clamping moves a number towards any point of `[-m, m]`. -/
theorem clampv_near {m : K} (hm : 0 ≤ m) (x : K) {v : K} (hv : |v| ≤ m) :
    (clampv m x - v) ^ 2 ≤ (x - v) ^ 2 := by
  rw [abs_le] at hv
  rcases clampv_cases hm x with ⟨h1, e1⟩ | ⟨h1, e1⟩ | ⟨h1, e1⟩ <;> rw [e1]
  · nlinarith
  · nlinarith

section cert

variable [DecidableEq p]
variable {lo hi : r → p} {τ₂ : K} {u z : p → K} {t : r → K}

/-- **The fusion step does not leave the range of its input**: if every
entry of `u` is at most `m` in size, so is every entry of the output. (The
output clamped to `[-m, m]` is no worse for the total-variation problem, and
the minimiser is unique.) -/
theorem tvCert_abs_le (h : TVCert lo hi τ₂ u z t) (hτ₂ : 0 ≤ τ₂) {m : K}
    (hm : ∀ j, |u j| ≤ m) (j : p) : |z j| ≤ m := by
  have hm0 : 0 ≤ m := (abs_nonneg _).trans (hm j)
  have key := tv_min h hτ₂ (fun j => clampv m (z j))
  have h1 : ∑ j, (clampv m (z j) - u j) ^ 2 ≤ ∑ j, (z j - u j) ^ 2 :=
    Finset.sum_le_sum fun j _ => clampv_near hm0 (z j) (hm j)
  have h2 : tv lo hi (fun j => clampv m (z j)) ≤ tv lo hi z :=
    Finset.sum_le_sum fun k _ => clampv_lip hm0 _ _
  have h3 := mul_le_mul_of_nonneg_left h2 hτ₂
  have hz : ∑ j, (clampv m (z j) - z j) ^ 2 ≤ 0 := by linarith
  have h0 := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => sq_nonneg (clampv m (z j) - z j)).mp
    (le_antisymm hz (Finset.sum_nonneg fun j _ => sq_nonneg _))
  have hj := pow_eq_zero_iff (two_ne_zero) |>.mp (h0 j (Finset.mem_univ j))
  have : z j = clampv m (z j) := by linarith
  rw [this]
  exact clampv_abs_le hm0 _

/-- **For `λ ≥ 2` a pass ends at zero, with either penalty.** The fused
counterpart of `isStepL1_zero_of_two_le`. -/
theorem isStep_zero_of_two_le {A : Matrix p p K} (hA : Aᵀ = A) (hpsd : ∀ v, 0 ≤ maha A v)
    {d : K} (hd : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)) {lam lam2 : K} (hlam : 2 ≤ lam)
    (hlam2 : 0 ≤ lam2) {b b' : p → K} (hb : b ⬝ᵥ b ≤ 1)
    (h : IsStep A lo hi d lam lam2 b b') : b' = 0 := by
  obtain ⟨z, t, hcert, hstep⟩ := h
  have hu : ∀ j, |(A *ᵥ b) j| ≤ d := abs_mulVec_le hA hpsd hd hb
  have hq : softv (d * lam / 2) z = 0 := by
    funext j
    have hd0 : 0 ≤ d := (abs_nonneg _).trans (hu j)
    have hz := tvCert_abs_le hcert (by positivity) hu j
    have hle : d ≤ d * lam / 2 := by nlinarith
    exact soft_eq_zero (hd0.trans hle) (hz.trans hle)
  rcases hstep with ⟨-, h0⟩ | ⟨c, hc, hq', -⟩
  · exact h0
  · rw [hq] at hq'
    funext j
    have := congrFun hq' j
    simp only [Pi.zero_apply, Pi.smul_apply, smul_eq_mul] at this
    rcases mul_eq_zero.mp this.symm with h | h
    · exact absurd h hc.ne'
    · exact h

/-- **A vector that is not zero has between-class variation of its own**:
the result `b'` of a pass on `A` is zero or `A b' ≠ 0`. -/
theorem isStep_mulVec_ne_zero {A : Matrix p p K} (hA : Aᵀ = A) {d lam lam2 : K} (hd : 0 ≤ d)
    (hlam : 0 ≤ lam) (hlam2 : 0 ≤ lam2) {b b' : p → K} (h : IsStep A lo hi d lam lam2 b b')
    (hb' : b' ≠ 0) : A *ᵥ b' ≠ 0 := by
  obtain ⟨z, t, hcert, ⟨-, h0⟩ | ⟨c, hc, hq, hn⟩⟩ := h
  · exact absurd h0 hb'
  have h1 : 0 ≤ d * lam / 2 := by positivity
  have h2 : 0 ≤ d * lam2 / 2 := by positivity
  have hv := step_value hcert h1 hc hq hn
  have hpen : 0 ≤ pen lo hi (d * lam / 2) (d * lam2 / 2) b' :=
    add_nonneg (mul_nonneg h1 (l1_nonneg _)) (mul_nonneg h2 (tv_nonneg _ _ _))
  have hpos : 0 < b' ⬝ᵥ A *ᵥ b := by linarith
  intro hz
  have hs : b' ⬝ᵥ A *ᵥ b = b ⬝ᵥ A *ᵥ b' := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hA, dotProduct_comm]
  rw [hs, hz, dotProduct_zero] at hpos
  exact lt_irrefl _ hpos

end cert

/-! ### The rank of `B` -/

/-- `B` has rank at most the number of predictors. -/
theorem rank_bmat_le_card (rt : ι → K) (M : ι → p → K) :
    (bmat rt M).rank ≤ Fintype.card p :=
  Matrix.rank_le_card_width _

/-- A matrix whose rows satisfy a linear relation has rank below the number
of rows. -/
theorem rank_lt_card_of_vecMul_eq_zero [DecidableEq p] [DecidableEq ι] {B : Matrix ι p K}
    {w : ι → K} (hw : w ≠ 0) (h : w ᵥ* B = 0) : B.rank < Fintype.card ι := by
  rw [← Matrix.rank_transpose B]
  have hk : w ∈ LinearMap.ker Bᵀ.mulVecLin := by
    rw [LinearMap.mem_ker, Matrix.mulVecLin_apply, Matrix.mulVec_transpose]
    exact h
  have hpos : 0 < Module.finrank K (LinearMap.ker Bᵀ.mulVecLin) :=
    Module.finrank_pos_iff_exists_ne_zero.mpr ⟨⟨w, hk⟩, fun e => hw (congrArg Subtype.val e)⟩
  have hsum := LinearMap.finrank_range_add_finrank_ker Bᵀ.mulVecLin
  rw [Module.finrank_fintype_fun_eq_card, Matrix.finrank_range_mulVecLin] at hsum
  omega

/-- **`B` has rank at most the number of classes minus one**: with
`rt g ^ 2 = π g`, the rows of `B` weighted by `rt` add up to `Σ g, π g • M g`,
which is zero for class means centred at the overall mean. -/
theorem rank_bmat_lt_card [DecidableEq p] [DecidableEq ι] (rt π : ι → K)
    (h : ∀ g, rt g ^ 2 = π g) (M : ι → p → K) (hc : ∀ j, ∑ g, π g * M g j = 0)
    (hrt : rt ≠ 0) : (bmat rt M).rank < Fintype.card ι := by
  refine rank_lt_card_of_vecMul_eq_zero hrt ?_
  funext j
  simp only [vecMul, dotProduct, bmat, Pi.zero_apply]
  rw [← hc j]
  exact Finset.sum_congr rfl fun g _ => by rw [← h g]; ring

/-- ... as it is for the class means of the standardised data. -/
theorem rank_bmat_stdMean_lt_card [DecidableEq p] [DecidableEq ι] (X : Matrix n p K)
    (y : n → ι) (s : p → K) (rt : ι → K) (h : ∀ g, rt g ^ 2 = propPrior y g) (hrt : rt ≠ 0) :
    (bmat rt (stdMean X y s)).rank < Fintype.card ι :=
  rank_bmat_lt_card rt (propPrior y) h _ (stdMean_centred X y s) hrt

/-! ### Every vector uses up a dimension; after `rank B` of them nothing is left -/

variable [DecidableEq ι]

/-- `Pmat` removes every combination of the vectors. -/
theorem proj_mulVec_sum {U : c → ι → K} (hU : Orth U) (a : c → K) :
    proj U *ᵥ (∑ k, a k • U k) = 0 := by
  rw [mulVec_sum]
  simp [mulVec_smul, proj_mulVec_self hU]

/-- If the deflated matrix does not send `β` to zero, `B β` is not a
combination of the earlier vectors: it is a new direction. -/
theorem not_mem_span_of_deflated_ne_zero (B : Matrix ι p K) {U : c → ι → K} (hU : Orth U)
    {β : p → K} (h : deflated B U *ᵥ β ≠ 0) : ¬ ∃ a : c → K, B *ᵥ β = ∑ k, a k • U k := by
  rintro ⟨a, ha⟩
  apply h
  unfold deflated
  rw [← mulVec_mulVec, ← mulVec_mulVec, ha, proj_mulVec_sum hU, mulVec_zero]

/-- Mutually orthogonal vectors, none of them zero, are linearly
independent. -/
theorem orth_linearIndependent {U : c → ι → K} (hU : Orth U) (h0 : ∀ k, U k ≠ 0) :
    LinearIndependent K U := by
  classical
  rw [Fintype.linearIndependent_iff]
  intro g hg k
  have h1 : U k ⬝ᵥ (∑ l, g l • U l) = g k * (U k ⬝ᵥ U k) := by
    rw [dotProduct_sum, Finset.sum_eq_single k]
    · rw [dotProduct_smul, smul_eq_mul]
    · intro l _ hl
      rw [dotProduct_smul, hU k l (Ne.symm hl), smul_zero]
    · intro h; exact absurd (Finset.mem_univ k) h
  rw [hg, dotProduct_zero] at h1
  rcases mul_eq_zero.mp h1.symm with h | h
  · exact h
  · exact absurd (dotProduct_self_eq_zero.mp h) (h0 k)

/-- **Nothing left beyond the rank.** If as many mutually orthogonal non-zero
vectors `B x` have been found as `B` has rank, the deflated matrix is zero:
every further discriminant vector is zero. With `rank_bmat_le_card` and
`rank_bmat_lt_card` this holds after `min (predictors) (classes - 1)`
vectors at the latest. -/
theorem deflated_eq_zero_of_rank [DecidableEq p] (B : Matrix ι p K) {U : c → ι → K}
    (hU : Orth U) (h0 : ∀ k, U k ≠ 0) (hr : ∀ k, ∃ x, U k = B *ᵥ x)
    (hrank : B.rank ≤ Fintype.card c) : deflated B U = 0 := by
  have hli := orth_linearIndependent hU h0
  have hle : Submodule.span K (Set.range U) ≤ LinearMap.range B.mulVecLin := by
    rw [Submodule.span_le]
    rintro _ ⟨k, rfl⟩
    obtain ⟨x, hx⟩ := hr k
    exact ⟨x, by rw [hx]; rfl⟩
  have hfin : Module.finrank K (LinearMap.range B.mulVecLin)
      ≤ Module.finrank K (Submodule.span K (Set.range U)) := by
    rw [finrank_span_eq_card hli, Matrix.finrank_range_mulVecLin]
    exact hrank
  have heq := Submodule.eq_of_le_of_finrank_le hle hfin
  refine deflated_eq_zero_of_span B hU fun x => ?_
  have hx : B *ᵥ x ∈ Submodule.span K (Set.range U) := by
    rw [heq]; exact ⟨x, rfl⟩
  obtain ⟨a, ha⟩ := (Submodule.mem_span_range_iff_exists_fun K).mp hx
  exact ⟨a, ha.symm⟩

/-! ### The level below which `d` is treated as zero -/

/-- The code's test for "no between-class variation left" in a later vector:
`d` is at most `tol` times the `d` of the first vector plus an allowance `e`
for the rounding of the standardisation. -/
def Negligible (tol e d₁ d : K) : Prop := d ≤ tol * d₁ + e

theorem negligible_zero {tol e d₁ : K} (htol : 0 ≤ tol) (he : 0 ≤ e) (hd₁ : 0 ≤ d₁) :
    Negligible tol e d₁ 0 :=
  add_nonneg (mul_nonneg htol hd₁) he

/-- **The rule agrees with the exact one** (`d = 0`) whenever the exact `d` is
zero or above the level: it can differ only for `0 < d ≤ tol * d₁ + e`. -/
theorem negligible_iff_eq_zero {tol e d₁ d : K} (htol : 0 ≤ tol) (he : 0 ≤ e) (hd₁ : 0 ≤ d₁)
    (h : d = 0 ∨ tol * d₁ + e < d) : Negligible tol e d₁ d ↔ d = 0 := by
  rcases h with rfl | h
  · exact ⟨fun _ => rfl, fun _ => negligible_zero htol he hd₁⟩
  · constructor
    · intro hn; exact absurd hn (not_le.mpr h)
    · rintro rfl
      exact negligible_zero htol he hd₁

/-- **What the rule can drop**: when `d` is negligible, no vector of the unit
ball has between-class variation above the level in the deflated matrix. -/
theorem maha_le_of_negligible {A : Matrix p p K} {tol e d₁ d : K}
    (hd : ∀ x, maha A x ≤ d * (x ⬝ᵥ x)) (hd0 : 0 ≤ d)
    (h : Negligible tol e d₁ d) (x : p → K) (hx : x ⬝ᵥ x ≤ 1) :
    maha A x ≤ tol * d₁ + e :=
  calc maha A x ≤ d * (x ⬝ᵥ x) := hd x
    _ ≤ d * 1 := mul_le_mul_of_nonneg_left hx hd0
    _ = d := mul_one d
    _ ≤ tol * d₁ + e := h

end RR.Plda
