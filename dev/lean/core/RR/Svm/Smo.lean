import RR.Svm.Basic

/-!
# The steps of the solver (sequential minimal optimisation)

The solver changes two coordinates at a time: `i` from `up`, `j` from `low`,
along `dir y i j = y i e_i - y j e_j`, which keeps `y' a` fixed.

* `eta`, `bgap`: curvature and slope along the direction
  (`Q i i + Q j j - 2 y i y j Q i j` and `viol i - viol j`).
* `roomUp`, `roomLow`: how far the two coordinates can go before a limit.
* `stepLen`, `smo`: the step the code takes: `bgap / eta`, cut at the limits
  (the limits alone when `eta` is zero).
* `dual_line`: the objective along the direction is
  `dual a - t * bgap + t² * eta / 2`.
* `grad_step`: the gradient after a step, from the two rows of `Q` the code
  reads; `viol_step` for the quantity it compares.
* `smo_feas`: the step keeps the point feasible. `smo_lt`: it lowers the
  objective strictly when `viol i > viol j`. `smo_line_min`: no feasible point
  on the line does better (for a pair with `viol i ≥ viol j`). `gain_unclipped`: without limits the objective
  falls by `bgap² / (2 eta)`, the quantity by which the code chooses `j`.
* `isMin_kkt`: a minimiser satisfies the optimality conditions (otherwise a
  step would improve it), so with `kkt_isMin`: `isMin_iff_kkt`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset Matrix
open RR.Krls (PSD symm_dot mulVec_single')

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-! ### Definitions -/

/-- The direction of a step on the pair `(i, j)`. -/
def dir (y : ι → F) (i j : ι) : ι → F := Pi.single i (y i) - Pi.single j (y j)

/-- Curvature of the objective along `dir y i j`. -/
def eta (Q : Matrix ι ι F) (y : ι → F) (i j : ι) : F :=
  Q i i + Q j j - 2 * y i * y j * Q i j

/-- Minus the slope of the objective along `dir y i j`. -/
def bgap (Q : Matrix ι ι F) (p y a : ι → F) (i j : ι) : F :=
  viol Q p y a i - viol Q p y a j

/-- How far coordinate `i` can move in the direction `+y i`. -/
def roomUp (y C a : ι → F) (i : ι) : F := if y i = 1 then C i - a i else a i

/-- How far coordinate `j` can move in the direction `-y j`. -/
def roomLow (y C a : ι → F) (j : ι) : F := if y j = 1 then a j else C j - a j

/-- Length of the step: the unconstrained optimum `bgap / eta`, cut at the
limits of the two coordinates. -/
def stepLen (Q : Matrix ι ι F) (p y C a : ι → F) (i j : ι) : F :=
  if 0 < eta Q y i j then
    min (bgap Q p y a i j / eta Q y i j) (min (roomUp y C a i) (roomLow y C a j))
  else min (roomUp y C a i) (roomLow y C a j)

/-- One step of the solver on the pair `(i, j)`. -/
def smo (Q : Matrix ι ι F) (p y C a : ι → F) (i j : ι) : ι → F :=
  a + stepLen Q p y C a i j • dir y i j

/-! ### Algebra of a step -/

theorem dot_dir (v y : ι → F) (i j : ι) : v ⬝ᵥ dir y i j = v i * y i - v j * y j := by
  simp [dir, dotProduct_sub, dotProduct_single]

theorem mulVec_dir (Q : Matrix ι ι F) (y : ι → F) (i j k : ι) :
    (Q *ᵥ dir y i j) k = Q k i * y i - Q k j * y j := by
  simp [dir, Matrix.mulVec_sub, mulVec_single']; ring

theorem ysq {y : ι → F} (hy : ∀ i, y i = 1 ∨ y i = -1) (i : ι) : y i * y i = 1 := by
  rcases hy i with h | h <;> rw [h] <;> ring

theorem dir_quad {Q : Matrix ι ι F} (hQ : Q.IsSymm) {y : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (i j : ι) :
    dir y i j ⬝ᵥ Q *ᵥ dir y i j = eta Q y i j := by
  rw [dotProduct_comm, dot_dir, mulVec_dir, mulVec_dir]
  have hji : Q j i = Q i j := by
    have := congrFun (congrFun hQ.eq i) j; simpa [Matrix.transpose_apply] using this
  have h1 := ysq hy i
  have h2 := ysq hy j
  unfold eta; rw [hji]
  linear_combination Q i i * h1 + Q j j * h2

theorem y_dir {y : ι → F} (hy : ∀ i, y i = 1 ∨ y i = -1) (i j : ι) :
    y ⬝ᵥ dir y i j = 0 := by
  rw [dot_dir, ysq hy i, ysq hy j, sub_self]

theorem grad_dir (Q : Matrix ι ι F) (p y a : ι → F) (i j : ι) :
    grad Q p a ⬝ᵥ dir y i j = -bgap Q p y a i j := by
  rw [dot_dir]; unfold bgap viol; ring

/-- The objective along the direction of a step. -/
theorem dual_line {Q : Matrix ι ι F} (hQ : Q.IsSymm) {y : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (p a : ι → F) (i j : ι) (t : F) :
    dual Q p (a + t • dir y i j)
      = dual Q p a - t * bgap Q p y a i j + t ^ 2 * eta Q y i j / 2 := by
  rw [dual_add hQ, dotProduct_smul, grad_dir, Matrix.mulVec_smul, dotProduct_smul,
    smul_dotProduct, dir_quad hQ hy]
  simp only [smul_eq_mul]; ring

/-- The gradient after a step, from rows `i` and `j` of `Q`. -/
theorem grad_step {Q : Matrix ι ι F} (p y a : ι → F) (i j k : ι) (t : F) :
    grad Q p (a + t • dir y i j) k = grad Q p a k + t * (Q k i * y i - Q k j * y j) := by
  unfold grad
  rw [Matrix.mulVec_add, Matrix.mulVec_smul, Pi.add_apply, Pi.smul_apply, mulVec_dir]
  simp only [smul_eq_mul]; ring

/-- The curvature is never negative. -/
theorem eta_nonneg {Q : Matrix ι ι F} (hQ : PSD Q) {y : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (i j : ι) : 0 ≤ eta Q y i j := by
  rw [← dir_quad hQ.1 hy]; exact hQ.2 _

/-- Without limits, the best step lowers the objective by `bgap² / (2 eta)`. -/
theorem gain_unclipped {Q : Matrix ι ι F} (hQ : Q.IsSymm) {y : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (p a : ι → F) (i j : ι) (hη : 0 < eta Q y i j) :
    dual Q p (a + (bgap Q p y a i j / eta Q y i j) • dir y i j)
      = dual Q p a - bgap Q p y a i j ^ 2 / (2 * eta Q y i j) := by
  rw [dual_line hQ hy]; field_simp; ring

/-! ### Feasibility -/

theorem neg_one_ne_one : (-1 : F) ≠ 1 := by
  intro h; linarith [(zero_lt_one : (0 : F) < 1)]

theorem roomUp_pos {y C a : ι → F} {i : ι} (h : up y C a i) : 0 < roomUp y C a i := by
  unfold roomUp
  rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · rw [if_pos h1]; linarith
  · rw [if_neg (by rw [h1]; exact neg_one_ne_one)]; exact h2

theorem roomLow_pos {y C a : ι → F} {j : ι} (h : low y C a j) : 0 < roomLow y C a j := by
  unfold roomLow
  rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · rw [if_pos h1]; exact h2
  · rw [if_neg (by rw [h1]; exact neg_one_ne_one)]; linarith

/-- A step of length between zero and the two rooms keeps the point feasible. -/
theorem step_feas {y C a : ι → F} {Δ : F} (hy : ∀ i, y i = 1 ∨ y i = -1)
    (ha : Feas y C Δ a) {i j : ι} (hij : i ≠ j) {t : F} (h0 : 0 ≤ t)
    (hi : t ≤ roomUp y C a i) (hj : t ≤ roomLow y C a j) :
    Feas y C Δ (a + t • dir y i j) := by
  refine ⟨fun k => ?_, ?_⟩
  · have hk : (a + t • dir y i j) k
        = a k + t * ((if k = i then y i else 0) - (if k = j then y j else 0)) := by
      simp [dir, Pi.single_apply]
    rw [hk]
    obtain ⟨hk0, hkC⟩ := ha.1 k
    by_cases h1 : k = i
    · subst h1
      rw [if_pos rfl, if_neg hij]
      unfold roomUp at hi
      rcases hy k with h | h
      · rw [if_pos h] at hi; rw [h]; constructor <;> linarith
      · rw [if_neg (by rw [h]; exact neg_one_ne_one)] at hi; rw [h]; constructor <;> linarith
    · by_cases h2 : k = j
      · subst h2
        rw [if_neg h1, if_pos rfl]
        unfold roomLow at hj
        rcases hy k with h | h
        · rw [if_pos h] at hj; rw [h]; constructor <;> linarith
        · rw [if_neg (by rw [h]; exact neg_one_ne_one)] at hj; rw [h]; constructor <;> linarith
      · rw [if_neg h1, if_neg h2]; constructor <;> linarith
  · rw [dotProduct_add, dotProduct_smul, y_dir hy, ha.2]; simp

theorem stepLen_le_rooms (Q : Matrix ι ι F) (p y C a : ι → F) (i j : ι) :
    stepLen Q p y C a i j ≤ roomUp y C a i ∧ stepLen Q p y C a i j ≤ roomLow y C a j := by
  unfold stepLen
  split_ifs
  · exact ⟨(min_le_right _ _).trans (min_le_left _ _), (min_le_right _ _).trans (min_le_right _ _)⟩
  · exact ⟨min_le_left _ _, min_le_right _ _⟩

theorem stepLen_pos {Q : Matrix ι ι F} {p y C a : ι → F} {i j : ι}
    (hi : up y C a i) (hj : low y C a j) (hb : 0 < bgap Q p y a i j) :
    0 < stepLen Q p y C a i j := by
  unfold stepLen
  have h1 := roomUp_pos hi
  have h2 := roomLow_pos hj
  split_ifs with hη
  · exact lt_min (div_pos hb hη) (lt_min h1 h2)
  · exact lt_min h1 h2

/-- The step of the solver keeps the point feasible. -/
theorem smo_feas {Q : Matrix ι ι F} {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) {i j : ι} (hij : i ≠ j)
    (hi : up y C a i) (hj : low y C a j) (hb : 0 < bgap Q p y a i j) :
    Feas y C Δ (smo Q p y C a i j) :=
  step_feas hy ha hij (stepLen_pos hi hj hb).le (stepLen_le_rooms Q p y C a i j).1
    (stepLen_le_rooms Q p y C a i j).2

/-! ### Descent -/

/-- The step of the solver lowers the objective strictly on a violating pair. -/
theorem smo_lt {Q : Matrix ι ι F} (hQ : Q.IsSymm) {p y C a : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) {i j : ι}
    (hi : up y C a i) (hj : low y C a j) (hb : 0 < bgap Q p y a i j) :
    dual Q p (smo Q p y C a i j) < dual Q p a := by
  have ht := stepLen_pos (C := C) hi hj hb
  unfold smo
  rw [dual_line hQ hy]
  set t := stepLen Q p y C a i j with htdef
  by_cases hη : 0 < eta Q y i j
  · have hle : t ≤ bgap Q p y a i j / eta Q y i j := by
      rw [htdef]; unfold stepLen; rw [if_pos hη]; exact min_le_left _ _
    have hle' : t * eta Q y i j ≤ bgap Q p y a i j := (le_div_iff₀ hη).mp hle
    nlinarith
  · have hη' : eta Q y i j ≤ 0 := not_lt.mp hη
    nlinarith [sq_nonneg t]

/-- No feasible point on the line of the step has a smaller objective than the
point the step ends at. -/
theorem smo_line_min {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) {i j : ι} (hb : 0 ≤ bgap Q p y a i j) {s : F}
    (hsi : s ≤ roomUp y C a i) (hsj : s ≤ roomLow y C a j) :
    dual Q p (smo Q p y C a i j) ≤ dual Q p (a + s • dir y i j) := by
  unfold smo
  rw [dual_line hQ.1 hy, dual_line hQ.1 hy]
  have hη0 := eta_nonneg hQ hy i j
  set t := stepLen Q p y C a i j with htdef
  set b := bgap Q p y a i j
  set η := eta Q y i j
  set r := min (roomUp y C a i) (roomLow y C a j) with hr
  have hsr : s ≤ r := le_min hsi hsj
  by_cases hη : 0 < η
  · have ht : t = min (b / η) r := by rw [htdef]; unfold stepLen; rw [if_pos hη]
    rcases le_total (b / η) r with hc | hc
    · have ht' : t = b / η := by rw [ht, min_eq_left hc]
      have hb : b = t * η := by rw [ht']; field_simp
      rw [hb]; nlinarith [sq_nonneg (s - t)]
    · have ht' : t = r := by rw [ht, min_eq_right hc]
      have hrb : r * η ≤ b := (le_div_iff₀ hη).mp hc
      rw [ht']
      nlinarith [mul_nonneg (sub_nonneg.mpr hsr) (sub_nonneg.mpr hrb),
        mul_nonneg (mul_nonneg (sub_nonneg.mpr hsr) (sub_nonneg.mpr hsr)) hη.le]
  · have hηz : η = 0 := le_antisymm (not_lt.mp hη) hη0
    have ht : t = r := by rw [htdef]; unfold stepLen; rw [if_neg hη]
    rw [ht, hηz]
    nlinarith [mul_nonneg (sub_nonneg.mpr hsr) hb]

/-! ### Necessity of the optimality conditions -/

theorem bgap_self (Q : Matrix ι ι F) (p y a : ι → F) (i : ι) : bgap Q p y a i i = 0 := by
  unfold bgap; ring

/-- **Necessity.** A minimiser satisfies the optimality conditions for some
`ρ`: otherwise a step on a violating pair would lower the objective. -/
theorem isMin_kkt {Q : Matrix ι ι F} (hQ : Q.IsSymm) {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (h : IsMin Q p y C Δ a) : ∃ ρ, KKT Q p y C a ρ := by
  apply exists_rho hy
  intro i j hi hj
  by_contra hlt
  have hb : 0 < bgap Q p y a i j := by unfold bgap; linarith [not_le.mp hlt]
  have hij : i ≠ j := by
    rintro rfl; rw [bgap_self] at hb; exact lt_irrefl _ hb
  have h1 := h.2 _ (smo_feas (Q := Q) (p := p) hy h.1 hij hi hj hb)
  have h2 := smo_lt hQ hy hi hj hb
  exact absurd h1 (not_le.mpr h2)

/-- A feasible point is a minimiser exactly when some `ρ` satisfies the
optimality conditions. -/
theorem isMin_iff_kkt {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) :
    IsMin Q p y C Δ a ↔ ∃ ρ, KKT Q p y C a ρ :=
  ⟨isMin_kkt hQ.1 hy, fun ⟨ρ, hk⟩ => kkt_isMin hQ ha hk⟩

/-- The solver's stopping test with tolerance zero is exact: a feasible point
is a minimiser exactly when no pair in `up × low` is violating. -/
theorem isMin_iff_pairs {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) :
    IsMin Q p y C Δ a ↔
      ∀ i j, up y C a i → low y C a j → viol Q p y a i ≤ viol Q p y a j := by
  rw [isMin_iff_kkt hQ hy ha]
  constructor
  · rintro ⟨ρ, hk⟩ i j hi hj
    obtain ⟨hu, hl⟩ := (kkt_iff hy).mp hk
    exact (hu i hi).trans (hl j hj)
  · exact exists_rho hy

end RR.Svm
