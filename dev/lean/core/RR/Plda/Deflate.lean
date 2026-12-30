import RR.Plda.Step

/-!
# Later discriminant vectors: deflation

For the vector number `k > 1`, `plda_solve` (src/plda.cpp) takes the vectors
`u₁ = B β₁, …, u_{k-1} = B β_{k-1}` (one number per class), makes them
mutually orthogonal by plane rotations, and forms

  `Pmat = 1 - Σ c, u_c u_c' / (u_c · u_c)`      (`proj U`),

skipping a `u_c` that is zero. The iteration of `Step.lean` then runs on
`B' Pmat B` (`deflated B U`) in place of `B' B`.

This file proves

* `proj_transpose`, `proj_idem`, `proj_mulVec_self`, `proj_mulVec_of_orth`:
  `Pmat` is the orthogonal projection onto the complement of the `u_c`;
* `proj_unique`, `proj_eq_of_span`: it is the only matrix that removes the
  `u_c` and keeps what is orthogonal to them, so it does not depend on which
  orthogonal vectors with the same span the rotations produce;
* `deflated_eq`, `deflated_one`: `B' Pmat B = B' B - Σ c, (B' u_c)(B' u_c)' / (u_c · u_c)`,
  and for the second vector `A - (A β₁)(A β₁)' / (β₁' A β₁)` with `A = B' B`:
  only the between-class matrix is needed, not `B`;
* `deflated_transpose`, `deflated_nonneg`, `deflated_le`: the deflated matrix
  is symmetric positive semidefinite (what `mm_ascent` needs) and below
  `B' B`;
* `deflated_prev`: a direction already found has criterion zero afterwards;
* `deflated_eq_zero_of_span`: when the vectors found so far already span
  everything `B` can produce (for example one predictor, or as many vectors
  as the between-class matrix has rank), nothing is left: the deflated matrix
  is zero.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Plda

open Finset Matrix
open RR.Lda (maha)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {p ι c c' : Type*} [Fintype p] [Fintype ι] [Fintype c] [Fintype c'] [DecidableEq ι]

/-- `Pmat`: one minus the projections on the vectors `U k`. A zero vector
contributes nothing (`0⁻¹ = 0`), as in the code. -/
def proj (U : c → ι → K) : Matrix ι ι K :=
  1 - ∑ k, (U k ⬝ᵥ U k)⁻¹ • vecMulVec (U k) (U k)

/-- The vectors are mutually orthogonal. -/
def Orth (U : c → ι → K) : Prop := ∀ k l, k ≠ l → U k ⬝ᵥ U l = 0

/-- The matrix the iteration runs on for a later vector: `B' Pmat B`. -/
def deflated (B : Matrix ι p K) (U : c → ι → K) : Matrix p p K := Bᵀ * proj U * B

theorem proj_mulVec (U : c → ι → K) (v : ι → K) :
    proj U *ᵥ v = v - ∑ k, ((U k ⬝ᵥ U k)⁻¹ * (U k ⬝ᵥ v)) • U k := by
  unfold proj
  rw [sub_mulVec, one_mulVec, sum_mulVec]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  funext i
  simp only [smul_mulVec, vecMulVec_mulVec, Pi.smul_apply, smul_eq_mul,
    MulOpposite.smul_eq_mul_unop, MulOpposite.unop_op]
  ring

theorem proj_transpose (U : c → ι → K) : (proj U)ᵀ = proj U := by
  unfold proj
  rw [transpose_sub, transpose_one, transpose_sum]
  simp [transpose_smul, transpose_vecMulVec]

/-- `Pmat` removes each of the vectors. -/
theorem proj_mulVec_self {U : c → ι → K} (hU : Orth U) (k : c) : proj U *ᵥ U k = 0 := by
  classical
  rw [proj_mulVec, Finset.sum_eq_single k]
  · by_cases h : U k ⬝ᵥ U k = 0
    · rw [dotProduct_self_eq_zero.mp h]; simp
    · rw [inv_mul_cancel₀ h, one_smul, sub_self]
  · intro l _ hl
    rw [hU l k hl, mul_zero, zero_smul]
  · intro h; exact absurd (Finset.mem_univ k) h

/-- `Pmat` keeps a vector orthogonal to all of them. -/
theorem proj_mulVec_of_orth (U : c → ι → K) {v : ι → K} (h : ∀ k, U k ⬝ᵥ v = 0) :
    proj U *ᵥ v = v := by
  rw [proj_mulVec]
  simp [h]

theorem proj_idem {U : c → ι → K} (hU : Orth U) : proj U * proj U = proj U := by
  conv_lhs => rhs; unfold proj
  rw [Matrix.mul_sub, Matrix.mul_one, Matrix.mul_sum]
  have : ∀ k, proj U * ((U k ⬝ᵥ U k)⁻¹ • vecMulVec (U k) (U k)) = 0 := fun k => by
    rw [Matrix.mul_smul, mul_vecMulVec, proj_mulVec_self hU]
    simp
  simp [this]

/-- What `Pmat` leaves of a vector is orthogonal to every `U k`. -/
theorem dot_proj {U : c → ι → K} (hU : Orth U) (k : c) (v : ι → K) :
    U k ⬝ᵥ proj U *ᵥ v = 0 := by
  rw [dotProduct_mulVec, ← mulVec_transpose, proj_transpose, proj_mulVec_self hU, zero_dotProduct]

/-- **`Pmat` is determined by what it does**: a matrix that sends every
`U k` to zero and keeps every vector orthogonal to all `U k` is `Pmat`. -/
theorem proj_unique {U : c → ι → K} (hU : Orth U) (Q : Matrix ι ι K)
    (h0 : ∀ k, Q *ᵥ U k = 0) (h1 : ∀ v, (∀ k, U k ⬝ᵥ v = 0) → Q *ᵥ v = v) : Q = proj U := by
  have key : ∀ v, Q *ᵥ v = proj U *ᵥ v := by
    intro v
    have hv : v = proj U *ᵥ v + ∑ k, ((U k ⬝ᵥ U k)⁻¹ * (U k ⬝ᵥ v)) • U k := by
      rw [proj_mulVec]; abel
    conv_lhs => rw [hv]
    rw [mulVec_add, mulVec_sum, h1 _ (fun k => dot_proj hU k v)]
    simp [mulVec_smul, h0]
  ext i j
  have := congrFun (key (Pi.single j 1)) i
  simpa using this

/-- So the result does not depend on which mutually orthogonal vectors with
the same span are used (the plane rotations of the code produce one such
set). -/
theorem proj_eq_of_span {U : c → ι → K} {V : c' → ι → K} (hU : Orth U) (hV : Orth V)
    (h1 : ∀ k, ∃ a : c' → K, U k = ∑ l, a l • V l)
    (h2 : ∀ l, ∃ a : c → K, V l = ∑ k, a k • U k) : proj V = proj U := by
  refine proj_unique hU _ (fun k => ?_) (fun v hv => ?_)
  · obtain ⟨a, ha⟩ := h1 k
    rw [ha, mulVec_sum]
    simp [mulVec_smul, proj_mulVec_self hV]
  · refine proj_mulVec_of_orth V fun l => ?_
    obtain ⟨a, ha⟩ := h2 l
    rw [ha, sum_dotProduct]
    simp [smul_dotProduct, hv]

theorem maha_conj (B : Matrix ι p K) (P : Matrix ι ι K) (x : p → K) :
    maha (Bᵀ * P * B) x = maha P (B *ᵥ x) := by
  unfold maha
  rw [← mulVec_mulVec, ← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]

theorem maha_proj {U : c → ι → K} (hU : Orth U) (v : ι → K) :
    maha (proj U) v = (proj U *ᵥ v) ⬝ᵥ (proj U *ᵥ v) := by
  unfold maha
  conv_lhs => rw [← proj_idem hU, ← mulVec_mulVec, dotProduct_mulVec, ← mulVec_transpose,
    proj_transpose]

theorem maha_proj_le (U : c → ι → K) (v : ι → K) : maha (proj U) v ≤ v ⬝ᵥ v := by
  unfold maha
  rw [proj_mulVec, dotProduct_sub, dotProduct_sum]
  have : 0 ≤ ∑ k, v ⬝ᵥ ((U k ⬝ᵥ U k)⁻¹ * (U k ⬝ᵥ v)) • U k := by
    refine Finset.sum_nonneg fun k _ => ?_
    rw [dotProduct_smul, dotProduct_comm v (U k), smul_eq_mul]
    have h : 0 ≤ (U k ⬝ᵥ U k)⁻¹ :=
      inv_nonneg.mpr (Finset.sum_nonneg fun j _ => mul_self_nonneg _)
    nlinarith [mul_nonneg h (mul_self_nonneg (U k ⬝ᵥ v))]
  linarith

/-! ### The deflated matrix -/

theorem deflated_transpose (B : Matrix ι p K) (U : c → ι → K) :
    (deflated B U)ᵀ = deflated B U := by
  unfold deflated
  rw [transpose_mul, transpose_mul, transpose_transpose, proj_transpose, Matrix.mul_assoc]

theorem deflated_nonneg (B : Matrix ι p K) {U : c → ι → K} (hU : Orth U) (x : p → K) :
    0 ≤ maha (deflated B U) x := by
  unfold deflated
  rw [maha_conj, maha_proj hU]
  exact Finset.sum_nonneg fun j _ => mul_self_nonneg _

/-- Deflation only removes between-class variation. -/
theorem deflated_le (B : Matrix ι p K) (U : c → ι → K) (x : p → K) :
    maha (deflated B U) x ≤ maha (Bᵀ * B) x := by
  have h := maha_proj_le U (B *ᵥ x)
  have e : maha (Bᵀ * B) x = (B *ᵥ x) ⬝ᵥ (B *ᵥ x) := by
    have := maha_conj B 1 x
    rw [Matrix.mul_one] at this
    rw [this]; simp [maha]
  unfold deflated
  rw [maha_conj, e]
  exact h

/-- **The deflated matrix in terms of products with `B'`** (nothing of size
`p × p` is formed by the code; this is the matrix its products amount to). -/
theorem deflated_eq (B : Matrix ι p K) (U : c → ι → K) :
    deflated B U
      = Bᵀ * B - ∑ k, (U k ⬝ᵥ U k)⁻¹ • vecMulVec (Bᵀ *ᵥ U k) (Bᵀ *ᵥ U k) := by
  unfold deflated proj
  rw [Matrix.mul_sub, Matrix.mul_one, Matrix.sub_mul, Matrix.mul_sum, Matrix.sum_mul]
  congr 1
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.mul_smul, Matrix.smul_mul, mul_vecMulVec, vecMulVec_mul, mulVec_transpose]

/-- **The second vector.** With `A = B' B` and first vector `β`, the
iteration runs on `A - (A β)(A β)' / (β' A β)`. -/
theorem deflated_one (B : Matrix ι p K) (β : p → K) :
    deflated B (fun _ : Unit => B *ᵥ β)
      = Bᵀ * B - (maha (Bᵀ * B) β)⁻¹ • vecMulVec ((Bᵀ * B) *ᵥ β) ((Bᵀ * B) *ᵥ β) := by
  rw [deflated_eq]
  have e : maha (Bᵀ * B) β = (B *ᵥ β) ⬝ᵥ (B *ᵥ β) := by
    have := maha_conj B 1 β
    rw [Matrix.mul_one] at this
    rw [this]; simp [maha]
  simp [e, mulVec_mulVec]

/-- A direction already found has no between-class variation left. -/
theorem deflated_prev (B : Matrix ι p K) {U : c → ι → K} (hU : Orth U) {β : p → K} {k : c}
    (h : B *ᵥ β = U k) : deflated B U *ᵥ β = 0 := by
  unfold deflated
  rw [← mulVec_mulVec, ← mulVec_mulVec, h, proj_mulVec_self hU, mulVec_zero]

/-- **Nothing left.** If every `B x` is a combination of the vectors found so
far, the deflated matrix is zero: in exact arithmetic the next discriminant
vector is zero (`d = 0` in `plda_discriminant`). This is the case when the
number of vectors already found equals the rank of `B`, for example with a
single predictor. -/
theorem deflated_eq_zero_of_span (B : Matrix ι p K) {U : c → ι → K} (hU : Orth U)
    (hspan : ∀ x, ∃ a : c → K, B *ᵥ x = ∑ k, a k • U k) : deflated B U = 0 := by
  have key : ∀ x, deflated B U *ᵥ x = 0 := by
    intro x
    obtain ⟨a, ha⟩ := hspan x
    unfold deflated
    rw [← mulVec_mulVec, ← mulVec_mulVec, ha, mulVec_sum]
    simp [mulVec_smul, proj_mulVec_self hU]
  classical
  ext i j
  have := congrFun (key (Pi.single j 1)) i
  simpa using this

end RR.Plda
