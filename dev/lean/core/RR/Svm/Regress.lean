import RR.Svm.Classify

/-!
# Support vector regression (epsilon-insensitive loss)

For a response `z` the solver is given two coordinates per row, `Sum.inl i`
(pulls the fit of row `i` up) and `Sum.inr i` (pulls it down):

* `sgn`, `svrQ K`, `svrP z ε`, `svrC C`: signs `1`/`-1` in the place of the
  classes, the matrix `sgn s * sgn t * K (row s) (row t)`, the linear term
  `ε - z i` / `ε + z i` and the limits. `svrQ_psd`.
* `beta a i = a (inl i) - a (inr i)`: the coefficients the fit stores; the
  fitted values are `K (beta a) + ρ`.
* `Tube`: with `r i = z i - fitted i`, `r i ≤ ε` where the upper coordinate is
  below its limit, `r i ≥ ε` where it is above zero, and the mirror image for
  the lower coordinate. `kkt_iff_tube`: this is the solver's optimality
  condition.
* `epsLoss ε r = max 0 (|r| - ε)` and
  `primalR K z ε C β b = β' K β / 2 + Σ C i * epsLoss ε (z i - (K β) i - b)`.
* `weak_duality_svr`, `strong_duality_svr`, `svr_primal_min`: the fit
  minimises `primalR`.
* `tube_inside`: a row strictly inside the tube has both coordinates zero (it
  is not a support vector); `tube_not_both`: for `ε > 0` no row has both
  coordinates positive.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset Matrix
open RR.Krls (PSD symm_dot)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*} [Fintype ι]

/-! ### Definitions -/

/-- `1` on the upper coordinates, `-1` on the lower ones. -/
def sgn : ι ⊕ ι → F := Sum.elim (fun _ => 1) (fun _ => -1)

/-- The row a coordinate belongs to. -/
def row : ι ⊕ ι → ι := Sum.elim id id

/-- The matrix of the regression problem. -/
def svrQ (K : Matrix ι ι F) : Matrix (ι ⊕ ι) (ι ⊕ ι) F := svcQ (K.submatrix row row) sgn

/-- Its linear term. -/
def svrP (z : ι → F) (ε : F) : ι ⊕ ι → F := Sum.elim (fun i => ε - z i) (fun i => ε + z i)

/-- Its upper limits. -/
def svrC (C : ι → F) : ι ⊕ ι → F := fun s => C (row s)

/-- Upper plus lower coordinate of each row. -/
def collapse (d : ι ⊕ ι → F) : ι → F := fun i => d (Sum.inl i) + d (Sum.inr i)

/-- The coefficients of the fit. -/
def beta (a : ι ⊕ ι → F) : ι → F := fun i => a (Sum.inl i) - a (Sum.inr i)

/-- The conditions of a solution, on the residuals `z i - (K β) i - ρ`. -/
def Tube (K : Matrix ι ι F) (z : ι → F) (ε : F) (C : ι → F) (a : ι ⊕ ι → F) (ρ : F) : Prop :=
  ∀ i, (a (Sum.inl i) < C i → z i - (K *ᵥ beta a) i - ρ ≤ ε)
     ∧ (0 < a (Sum.inl i) → ε ≤ z i - (K *ᵥ beta a) i - ρ)
     ∧ (a (Sum.inr i) < C i → -ε ≤ z i - (K *ᵥ beta a) i - ρ)
     ∧ (0 < a (Sum.inr i) → z i - (K *ᵥ beta a) i - ρ ≤ -ε)

/-- The epsilon-insensitive loss of a residual. -/
def epsLoss (ε r : F) : F := max 0 (|r| - ε)

/-- The regularised epsilon-insensitive loss. -/
def primalR (K : Matrix ι ι F) (z : ι → F) (ε : F) (C β : ι → F) (b : F) : F :=
  (β ⬝ᵥ K *ᵥ β) / 2 + ∑ i, C i * epsLoss ε (z i - (K *ᵥ β) i - b)

/-! ### The solver's problem in terms of the kernel matrix -/

theorem sgn_pm (s : ι ⊕ ι) : (sgn s : F) = 1 ∨ (sgn s : F) = -1 := by
  cases s <;> simp [sgn]

theorem sub_mulVec (K : Matrix ι ι F) (d : ι ⊕ ι → F) (s : ι ⊕ ι) :
    (K.submatrix row row *ᵥ d) s = (K *ᵥ collapse d) (row s) := by
  unfold Matrix.mulVec dotProduct collapse
  rw [Fintype.sum_sum_type]
  simp only [Matrix.submatrix_apply, row, Sum.elim_inl, Sum.elim_inr, id, mul_add]
  rw [sum_add_distrib]

theorem sub_quad (K : Matrix ι ι F) (d : ι ⊕ ι → F) :
    d ⬝ᵥ K.submatrix row row *ᵥ d = collapse d ⬝ᵥ K *ᵥ collapse d := by
  unfold dotProduct
  simp only [sub_mulVec]
  rw [Fintype.sum_sum_type]
  simp only [row, Sum.elim_inl, Sum.elim_inr, id, collapse, add_mul]
  rw [sum_add_distrib]

theorem sub_psd {K : Matrix ι ι F} (hK : PSD K) : PSD (K.submatrix row row) :=
  ⟨hK.1.submatrix row, fun d => by rw [sub_quad]; exact hK.2 _⟩

theorem svrQ_psd {K : Matrix ι ι F} (hK : PSD K) : PSD (svrQ K) := svcQ_psd (sub_psd hK) sgn

theorem collapse_coefs (a : ι ⊕ ι → F) : collapse (coefs sgn a) = beta a := by
  funext i; simp [collapse, coefs, sgn, beta]; ring

theorem svrQ_mulVec (K : Matrix ι ι F) (a : ι ⊕ ι → F) (s : ι ⊕ ι) :
    (svrQ K *ᵥ a) s = sgn s * (K *ᵥ beta a) (row s) := by
  unfold svrQ; rw [svcQ_mulVec, sub_mulVec, collapse_coefs]

theorem svrQ_quad (K : Matrix ι ι F) (a : ι ⊕ ι → F) :
    a ⬝ᵥ svrQ K *ᵥ a = beta a ⬝ᵥ K *ᵥ beta a := by
  unfold svrQ; rw [svcQ_quad, sub_quad, collapse_coefs]

/-- The solver's optimality conditions are the tube conditions. -/
theorem kkt_iff_tube (K : Matrix ι ι F) (z : ι → F) (ε : F) (C : ι → F) (a : ι ⊕ ι → F)
    (ρ : F) : KKT (svrQ K) (svrP z ε) sgn (svrC C) a ρ ↔ Tube K z ε C a ρ := by
  unfold KKT Tube
  have hl : ∀ i, grad (svrQ K) (svrP z ε) a (Sum.inl i) + ρ * sgn (Sum.inl i)
      = ε - (z i - (K *ᵥ beta a) i - ρ) := by
    intro i; unfold grad; rw [svrQ_mulVec]; simp [sgn, svrP, row]; ring
  have hr : ∀ i, grad (svrQ K) (svrP z ε) a (Sum.inr i) + ρ * sgn (Sum.inr i)
      = ε + (z i - (K *ᵥ beta a) i - ρ) := by
    intro i; unfold grad; rw [svrQ_mulVec]; simp [sgn, svrP, row]; ring
  constructor
  · intro h i
    have h1 := h (Sum.inl i)
    have h2 := h (Sum.inr i)
    rw [hl] at h1; rw [hr] at h2
    simp only [svrC, row, Sum.elim_inl, Sum.elim_inr, id] at h1 h2
    exact ⟨fun h' => by linarith [h1.1 h'], fun h' => by linarith [h1.2 h'],
      fun h' => by linarith [h2.1 h'], fun h' => by linarith [h2.2 h']⟩
  · intro h s
    cases s with
    | inl i =>
      rw [hl]; simp only [svrC, row, Sum.elim_inl, id]
      exact ⟨fun h' => by linarith [(h i).1 h'], fun h' => by linarith [(h i).2.1 h']⟩
    | inr i =>
      rw [hr]; simp only [svrC, row, Sum.elim_inr, id]
      exact ⟨fun h' => by linarith [(h i).2.2.1 h'], fun h' => by linarith [(h i).2.2.2 h']⟩

theorem dual_svr (K : Matrix ι ι F) (z : ι → F) (ε : F) (a : ι ⊕ ι → F) :
    dual (svrQ K) (svrP z ε) a = (beta a ⬝ᵥ K *ᵥ beta a) / 2
      + ε * ∑ i, (a (Sum.inl i) + a (Sum.inr i)) - ∑ i, beta a i * z i := by
  unfold dual; rw [svrQ_quad]
  have : svrP z ε ⬝ᵥ a
      = ε * ∑ i, (a (Sum.inl i) + a (Sum.inr i)) - ∑ i, beta a i * z i := by
    unfold dotProduct
    rw [Fintype.sum_sum_type, mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by simp [svrP, beta]; ring
  rw [this]; ring

theorem sum_beta {C : ι → F} {a : ι ⊕ ι → F} (ha : Feas sgn (svrC C) 0 a) :
    ∑ i, beta a i = 0 := by
  have := ha.2
  unfold dotProduct at this
  rw [Fintype.sum_sum_type] at this
  simp only [sgn, Sum.elim_inl, Sum.elim_inr, one_mul, neg_one_mul, sum_neg_distrib] at this
  unfold beta; rw [sum_sub_distrib]; linarith

/-! ### Duality -/

theorem epsLoss_nonneg (ε r : F) : 0 ≤ epsLoss ε r := le_max_left _ _

theorem epsLoss_ge (ε r : F) : |r| - ε ≤ epsLoss ε r := le_max_right _ _

/-- The sum both duality proofs expand. -/
theorem svr_sum {C : ι → F} {a : ι ⊕ ι → F} (ha : Feas sgn (svrC C) 0 a)
    (K : Matrix ι ι F) (z : ι → F) (ε : F) (β : ι → F) (b : F) :
    ∑ i, (a (Sum.inl i) * ((z i - (K *ᵥ β) i - b) - ε)
        + a (Sum.inr i) * (-(z i - (K *ᵥ β) i - b) - ε))
      = ∑ i, beta a i * z i - beta a ⬝ᵥ K *ᵥ β
        - ε * ∑ i, (a (Sum.inl i) + a (Sum.inr i)) := by
  have hb : b * ∑ i, beta a i = 0 := by rw [sum_beta ha, mul_zero]
  have : ∑ i, (a (Sum.inl i) * ((z i - (K *ᵥ β) i - b) - ε)
        + a (Sum.inr i) * (-(z i - (K *ᵥ β) i - b) - ε))
      = ∑ i, beta a i * z i - beta a ⬝ᵥ K *ᵥ β - b * ∑ i, beta a i
        - ε * ∑ i, (a (Sum.inl i) + a (Sum.inr i)) := by
    unfold dotProduct
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_sub_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by unfold beta; ring
  rw [this, hb, sub_zero]

/-- **Weak duality.** -/
theorem weak_duality_svr {K : Matrix ι ι F} (hK : PSD K) {z C : ι → F} {ε : F}
    (hε : 0 ≤ ε) {a : ι ⊕ ι → F} (ha : Feas sgn (svrC C) 0 a) (β : ι → F) (b : F) :
    -dual (svrQ K) (svrP z ε) a ≤ primalR K z ε C β b := by
  rw [dual_svr]; unfold primalR
  have hterm : ∀ i, a (Sum.inl i) * ((z i - (K *ᵥ β) i - b) - ε)
        + a (Sum.inr i) * (-(z i - (K *ᵥ β) i - b) - ε)
      ≤ C i * epsLoss ε (z i - (K *ᵥ β) i - b) := by
    intro i
    obtain ⟨hl0, hlC⟩ := ha.1 (Sum.inl i)
    obtain ⟨hr0, hrC⟩ := ha.1 (Sum.inr i)
    simp only [svrC, row, Sum.elim_inl, Sum.elim_inr, id] at hlC hrC
    set r := z i - (K *ᵥ β) i - b
    have h1 := epsLoss_nonneg ε r
    have h2 := epsLoss_ge ε r
    rcases le_total 0 r with hr | hr
    · rw [abs_of_nonneg hr] at h2
      nlinarith [mul_nonneg hr0 hr, mul_nonneg hr0 hε]
    · rw [abs_of_nonpos hr] at h2
      nlinarith [mul_nonneg hl0 (neg_nonneg.mpr hr), mul_nonneg hl0 hε]
  have hsum := sum_le_sum fun i (_ : i ∈ univ) => hterm i
  rw [svr_sum ha] at hsum
  have hq := hK.2 (β - beta a)
  rw [quad_sub hK.1] at hq
  linarith

theorem svr_term {C al ar r ε : F} (hε : 0 ≤ ε) (hl0 : 0 ≤ al) (hlC : al ≤ C)
    (hr0 : 0 ≤ ar) (hrC : ar ≤ C)
    (t1 : al < C → r ≤ ε) (t2 : 0 < al → ε ≤ r) (t3 : ar < C → -ε ≤ r) (t4 : 0 < ar → r ≤ -ε) :
    C * epsLoss ε r = al * (r - ε) + ar * (-r - ε) := by
  unfold epsLoss
  rcases hl0.eq_or_lt with hl | hl
  · rcases hr0.eq_or_lt with hr | hr
    · rw [← hl, ← hr, zero_mul, zero_mul, add_zero]
      rcases hlC.eq_or_lt with hc | hc
      · rw [← hc, ← hl, zero_mul]
      · have h1 := t1 hc
        have h3 := t3 (by rw [← hr]; rw [← hl] at hc; exact hc)
        have : |r| - ε ≤ 0 := by
          have := abs_le.mpr ⟨h3, h1⟩; linarith
        rw [max_eq_left this, mul_zero]
    · have h4 := t4 hr
      have hrn : r ≤ 0 := by linarith
      rw [abs_of_nonpos hrn, max_eq_right (by linarith), ← hl, zero_mul, zero_add]
      rcases hrC.eq_or_lt with hc | hc
      · rw [hc]
      · have h3 := t3 hc
        have : -r - ε = 0 := by linarith
        rw [this, mul_zero, mul_zero]
  · have h2 := t2 hl
    have hrp : 0 ≤ r := by linarith
    rw [abs_of_nonneg hrp, max_eq_right (by linarith)]
    have har : ar * (-r - ε) = 0 := by
      rcases hr0.eq_or_lt with hr | hr
      · rw [← hr, zero_mul]
      · have h4 := t4 hr
        have : -r - ε = 0 := by linarith
        rw [this, mul_zero]
    rw [har, add_zero]
    rcases hlC.eq_or_lt with hc | hc
    · rw [hc]
    · have h1 := t1 hc
      have : r - ε = 0 := by linarith
      rw [this, mul_zero, mul_zero]

/-- **Strong duality.** -/
theorem strong_duality_svr {K : Matrix ι ι F} {z C : ι → F} {ε ρ : F} (hε : 0 ≤ ε)
    {a : ι ⊕ ι → F} (ha : Feas sgn (svrC C) 0 a) (ht : Tube K z ε C a ρ) :
    primalR K z ε C (beta a) ρ = -dual (svrQ K) (svrP z ε) a := by
  rw [dual_svr]; unfold primalR
  have hterm : ∀ i, C i * epsLoss ε (z i - (K *ᵥ beta a) i - ρ)
      = a (Sum.inl i) * ((z i - (K *ᵥ beta a) i - ρ) - ε)
        + a (Sum.inr i) * (-(z i - (K *ᵥ beta a) i - ρ) - ε) := by
    intro i
    obtain ⟨hl0, hlC⟩ := ha.1 (Sum.inl i)
    obtain ⟨hr0, hrC⟩ := ha.1 (Sum.inr i)
    simp only [svrC, row, Sum.elim_inl, Sum.elim_inr, id] at hlC hrC
    obtain ⟨t1, t2, t3, t4⟩ := ht i
    exact svr_term hε hl0 hlC hr0 hrC t1 t2 t3 t4
  rw [sum_congr rfl fun i _ => hterm i, svr_sum ha]; ring

/-- **The fit minimises the regularised epsilon-insensitive loss.** -/
theorem svr_primal_min {K : Matrix ι ι F} (hK : PSD K) {z C : ι → F} {ε ρ : F} (hε : 0 ≤ ε)
    {a : ι ⊕ ι → F} (ha : Feas sgn (svrC C) 0 a) (ht : Tube K z ε C a ρ) (β : ι → F) (b : F) :
    primalR K z ε C (beta a) ρ ≤ primalR K z ε C β b := by
  rw [strong_duality_svr hε ha ht]; exact weak_duality_svr hK hε ha β b

/-! ### Which rows are support vectors -/

/-- A row whose residual is strictly inside the tube has both coordinates
zero. -/
theorem tube_inside {K : Matrix ι ι F} {z C : ι → F} {ε ρ : F} {a : ι ⊕ ι → F}
    (ha : Feas sgn (svrC C) 0 a) (ht : Tube K z ε C a ρ) {i : ι}
    (h : |z i - (K *ᵥ beta a) i - ρ| < ε) : a (Sum.inl i) = 0 ∧ a (Sum.inr i) = 0 := by
  obtain ⟨h1, h2⟩ := abs_lt.mp h
  obtain ⟨_, t2, _, t4⟩ := ht i
  constructor
  · by_contra hne
    have := t2 (lt_of_le_of_ne (ha.1 _).1 (Ne.symm hne)); linarith
  · by_contra hne
    have := t4 (lt_of_le_of_ne (ha.1 _).1 (Ne.symm hne)); linarith

/-- For `ε > 0` no row has both coordinates positive. -/
theorem tube_not_both {K : Matrix ι ι F} {z C : ι → F} {ε ρ : F} {a : ι ⊕ ι → F}
    (hε : 0 < ε) (ht : Tube K z ε C a ρ) (i : ι) :
    ¬ (0 < a (Sum.inl i) ∧ 0 < a (Sum.inr i)) := by
  rintro ⟨h1, h2⟩
  obtain ⟨_, t2, _, t4⟩ := ht i
  linarith [t2 h1, t4 h2]

end RR.Svm
