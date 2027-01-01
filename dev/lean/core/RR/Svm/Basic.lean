import RR.Prelude
import RR.Krls.Basic

/-!
# Support vector machines: the problem the solver works on

Both `svm()` for classification and `svm()` for regression hand the same
problem to the solver in `src/svm.cpp`:

    minimise   a' Q a / 2 + p' a
    subject to 0 ≤ a i ≤ C i  for every i,   y' a = Δ,

with `Q` symmetric positive semidefinite and every `y i` equal to `1` or `-1`.
This file is about that problem alone; what `Q`, `p` and `y` are for a
classifier and for a regression is in `RR/Svm/Classify.lean` and
`RR/Svm/Regress.lean`, the steps of the solver in `RR/Svm/Smo.lean`.

* `dual Q p a`: the objective. `grad Q p a`: its gradient `Q a + p`, the vector
  `G` the code carries.
* `Feas y C Δ a`: the constraints. `IsMin`: feasible and no feasible point has
  a smaller objective.
* `KKT Q p y C a ρ`: `G i + ρ y i ≥ 0` where `a i` is below its upper limit,
  `≤ 0` where `a i` is above zero. `KKTeps`: the same up to `ε`.
* `dual_add`: exact change of the objective along any direction.
* `kkt_isMin`: a feasible point with a `ρ` satisfying `KKT` is a global
  minimiser. `kktEps_near`: with `KKTeps` it is within `ε * Σ C i` of the
  minimum.
* `up`, `low`, `viol`: the two index sets and the quantity `-y i * G i` of the
  solver's stopping rule. `kkt_iff`: `KKT` says `viol ≤ ρ` on `up` and
  `ρ ≤ viol` on `low`. `exists_rho`: such a `ρ` exists as soon as no pair
  `(i, j)` in `up × low` has `viol i > viol j`.
* `stop_near`: when the code stops (`viol i ≤ viol j + ε` for every such
  pair), the objective is within `ε * Σ C i` of its minimum.
* `rho_free`: at a solution, `ρ = viol i` for every `i` strictly between its
  limits, which is how the code computes the intercept; `rho_between`: without
  such an `i`, every value between the two extremes will do.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset Matrix
open RR.Krls (PSD symm_dot)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*} [Fintype ι]

/-! ### Definitions -/

/-- The objective of the solver: `a' Q a / 2 + p' a`. -/
def dual (Q : Matrix ι ι F) (p a : ι → F) : F := (a ⬝ᵥ Q *ᵥ a) / 2 + p ⬝ᵥ a

/-- Its gradient `Q a + p` (`G` in `src/svm.cpp`). -/
def grad (Q : Matrix ι ι F) (p a : ι → F) : ι → F := fun i => (Q *ᵥ a) i + p i

/-- The constraints: every `a i` between `0` and `C i`, and `y' a = Δ`. -/
def Feas (y C : ι → F) (Δ : F) (a : ι → F) : Prop :=
  (∀ i, 0 ≤ a i ∧ a i ≤ C i) ∧ y ⬝ᵥ a = Δ

/-- A feasible point that no feasible point improves on. -/
def IsMin (Q : Matrix ι ι F) (p y C : ι → F) (Δ : F) (a : ι → F) : Prop :=
  Feas y C Δ a ∧ ∀ a', Feas y C Δ a' → dual Q p a ≤ dual Q p a'

/-- The optimality conditions, up to a tolerance `ε`. -/
def KKTeps (Q : Matrix ι ι F) (p y C a : ι → F) (ρ ε : F) : Prop :=
  ∀ i, (a i < C i → -ε ≤ grad Q p a i + ρ * y i) ∧ (0 < a i → grad Q p a i + ρ * y i ≤ ε)

/-- The optimality conditions. -/
def KKT (Q : Matrix ι ι F) (p y C a : ι → F) (ρ : F) : Prop :=
  ∀ i, (a i < C i → 0 ≤ grad Q p a i + ρ * y i) ∧ (0 < a i → grad Q p a i + ρ * y i ≤ 0)

/-- Coordinates that may still move in the direction `+y i`. -/
def up (y C a : ι → F) (i : ι) : Prop := (y i = 1 ∧ a i < C i) ∨ (y i = -1 ∧ 0 < a i)

/-- Coordinates that may still move in the direction `-y i`. -/
def low (y C a : ι → F) (i : ι) : Prop := (y i = 1 ∧ 0 < a i) ∨ (y i = -1 ∧ a i < C i)

/-- `-y i * G i`, the quantity the solver compares across coordinates. -/
def viol (Q : Matrix ι ι F) (p y a : ι → F) (i : ι) : F := -(y i * grad Q p a i)

/-! ### Change of the objective -/

theorem grad_eq (Q : Matrix ι ι F) (p a : ι → F) : grad Q p a = Q *ᵥ a + p := rfl

/-- Exact change of the objective from `a` to `a + d`. -/
theorem dual_add {Q : Matrix ι ι F} (hQ : Q.IsSymm) (p a d : ι → F) :
    dual Q p (a + d) = dual Q p a + grad Q p a ⬝ᵥ d + (d ⬝ᵥ Q *ᵥ d) / 2 := by
  have h1 : (a + d) ⬝ᵥ Q *ᵥ (a + d)
      = a ⬝ᵥ Q *ᵥ a + 2 * (d ⬝ᵥ Q *ᵥ a) + d ⬝ᵥ Q *ᵥ d := by
    rw [Matrix.mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct, symm_dot hQ a d]
    ring
  have h2 : p ⬝ᵥ (a + d) = p ⬝ᵥ a + p ⬝ᵥ d := dotProduct_add _ _ _
  have h3 : (Q *ᵥ a + p) ⬝ᵥ d = d ⬝ᵥ Q *ᵥ a + p ⬝ᵥ d := by
    rw [add_dotProduct, dotProduct_comm (Q *ᵥ a) d]
  rw [grad_eq]
  unfold dual
  rw [h1, h2, h3]; ring

theorem kkt_kktEps {Q : Matrix ι ι F} {p y C a : ι → F} {ρ : F} :
    KKT Q p y C a ρ ↔ KKTeps Q p y C a ρ 0 := by
  unfold KKT KKTeps; simp

/-- **Near-optimality.** A feasible point that satisfies the optimality
conditions up to `ε` has an objective within `ε * Σ C i` of every feasible
point's. -/
theorem kktEps_near {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ ρ ε : F}
    (hε : 0 ≤ ε) (ha : Feas y C Δ a) (hk : KKTeps Q p y C a ρ ε)
    {a' : ι → F} (ha' : Feas y C Δ a') :
    dual Q p a ≤ dual Q p a' + ε * ∑ i, C i := by
  set d : ι → F := a' - a with hd
  have haa : a' = a + d := by rw [hd]; abel
  have hyd : y ⬝ᵥ d = 0 := by rw [hd, dotProduct_sub, ha.2, ha'.2, sub_self]
  have hsum : grad Q p a ⬝ᵥ d = ∑ i, (grad Q p a i + ρ * y i) * d i := by
    have : ∑ i, (grad Q p a i + ρ * y i) * d i = grad Q p a ⬝ᵥ d + ρ * (y ⬝ᵥ d) := by
      unfold dotProduct; rw [mul_sum, ← sum_add_distrib]
      exact sum_congr rfl fun i _ => by ring
    rw [this, hyd]; ring
  have hterm : ∀ i, -(ε * C i) ≤ (grad Q p a i + ρ * y i) * d i := by
    intro i
    have hdi : d i = a' i - a i := rfl
    obtain ⟨h0, hC⟩ := ha.1 i
    obtain ⟨h0', hC'⟩ := ha'.1 i
    rcases lt_trichotomy (d i) 0 with hneg | hz | hpos
    · have := (hk i).2 (by linarith)
      nlinarith
    · rw [hz, mul_zero]; nlinarith
    · have := (hk i).1 (by linarith)
      nlinarith
  have hlow : -(ε * ∑ i, C i) ≤ grad Q p a ⬝ᵥ d := by
    rw [hsum, mul_sum, ← sum_neg_distrib]
    exact sum_le_sum fun i _ => hterm i
  have hq := hQ.2 d
  rw [haa, dual_add hQ.1]; linarith

/-- **Sufficiency.** A feasible point with a `ρ` satisfying the optimality
conditions is a global minimiser. -/
theorem kkt_isMin {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ ρ : F}
    (ha : Feas y C Δ a) (hk : KKT Q p y C a ρ) : IsMin Q p y C Δ a :=
  ⟨ha, fun a' ha' => by
    have := kktEps_near hQ le_rfl ha (kkt_kktEps.mp hk) ha'
    simpa using this⟩

/-! ### The form the stopping rule uses -/

theorem kktEps_of_pairs {Q : Matrix ι ι F} {p y C a : ι → F} {ρ ε : F} (hε : 0 ≤ ε)
    (hy : ∀ i, y i = 1 ∨ y i = -1)
    (hu : ∀ i, up y C a i → viol Q p y a i - ε ≤ ρ)
    (hl : ∀ j, low y C a j → ρ ≤ viol Q p y a j) : KKTeps Q p y C a ρ ε := by
  intro i
  rcases hy i with h | h
  · refine ⟨fun hlt => ?_, fun hgt => ?_⟩
    · have := hu i (Or.inl ⟨h, hlt⟩); unfold viol at this; rw [h] at this ⊢; linarith
    · have := hl i (Or.inl ⟨h, hgt⟩); unfold viol at this; rw [h] at this ⊢; linarith
  · refine ⟨fun hlt => ?_, fun hgt => ?_⟩
    · have := hl i (Or.inr ⟨h, hlt⟩); unfold viol at this; rw [h] at this ⊢; linarith
    · have := hu i (Or.inr ⟨h, hgt⟩); unfold viol at this; rw [h] at this ⊢; linarith

/-- The optimality conditions say: `viol ≤ ρ` on `up`, `ρ ≤ viol` on `low`. -/
theorem kkt_iff {Q : Matrix ι ι F} {p y C a : ι → F} {ρ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) :
    KKT Q p y C a ρ ↔
      (∀ i, up y C a i → viol Q p y a i ≤ ρ) ∧ (∀ j, low y C a j → ρ ≤ viol Q p y a j) := by
  constructor
  · intro h
    refine ⟨fun i hi => ?_, fun j hj => ?_⟩
    · rcases hi with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · have := (h i).1 h2; unfold viol; rw [h1] at this ⊢; linarith
      · have := (h i).2 h2; unfold viol; rw [h1] at this ⊢; linarith
    · rcases hj with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · have := (h j).2 h2; unfold viol; rw [h1] at this ⊢; linarith
      · have := (h j).1 h2; unfold viol; rw [h1] at this ⊢; linarith
  · rintro ⟨hu, hl⟩
    exact kkt_kktEps.mpr (kktEps_of_pairs le_rfl hy (fun i hi => by simpa using hu i hi) hl)

/-- A number between two families of values, each of the first at most each of
the second. -/
theorem exists_between_sets (U L : ι → Prop) (f g : ι → F)
    (h : ∀ i j, U i → L j → f i ≤ g j) :
    ∃ ρ, (∀ i, U i → f i ≤ ρ) ∧ (∀ j, L j → ρ ≤ g j) := by
  classical
  by_cases hU : ∃ i, U i
  · obtain ⟨i0, hi0⟩ := hU
    obtain ⟨i1, hi1, hmax⟩ := Finset.exists_max_image (univ.filter U) f ⟨i0, by simp [hi0]⟩
    have hi1' : U i1 := (mem_filter.mp hi1).2
    exact ⟨f i1, fun i hi => hmax i (by simp [hi]), fun j hj => h i1 j hi1' hj⟩
  · by_cases hL : ∃ j, L j
    · obtain ⟨j0, hj0⟩ := hL
      obtain ⟨j1, hj1, hmin⟩ := Finset.exists_min_image (univ.filter L) g ⟨j0, by simp [hj0]⟩
      exact ⟨g j1, fun i hi => absurd ⟨i, hi⟩ hU, fun j hj => hmin j (by simp [hj])⟩
    · exact ⟨0, fun i hi => absurd ⟨i, hi⟩ hU, fun j hj => absurd ⟨j, hj⟩ hL⟩

/-- If no pair in `up × low` is violating, a `ρ` satisfying the optimality
conditions exists. -/
theorem exists_rho {Q : Matrix ι ι F} {p y C a : ι → F} (hy : ∀ i, y i = 1 ∨ y i = -1)
    (h : ∀ i j, up y C a i → low y C a j → viol Q p y a i ≤ viol Q p y a j) :
    ∃ ρ, KKT Q p y C a ρ := by
  obtain ⟨ρ, h1, h2⟩ := exists_between_sets (up y C a) (low y C a) _ _ h
  exact ⟨ρ, (kkt_iff hy).mpr ⟨h1, h2⟩⟩

/-- **The stopping rule.** When every pair in `up × low` has
`viol i ≤ viol j + ε`, which is when the solver stops, the objective is within
`ε * Σ C i` of its minimum over the feasible set. -/
theorem stop_near {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ ε : F}
    (hε : 0 ≤ ε) (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a)
    (h : ∀ i j, up y C a i → low y C a j → viol Q p y a i ≤ viol Q p y a j + ε)
    {a' : ι → F} (ha' : Feas y C Δ a') :
    dual Q p a ≤ dual Q p a' + ε * ∑ i, C i := by
  obtain ⟨ρ, h1, h2⟩ := exists_between_sets (up y C a) (low y C a)
    (fun i => viol Q p y a i - ε) (viol Q p y a) (fun i j hi hj => by linarith [h i j hi hj])
  exact kktEps_near hQ hε ha (kktEps_of_pairs hε hy h1 h2) ha'

/-! ### The intercept -/

/-- At a solution, `ρ` is `viol i` for every coordinate strictly between its
limits. The code averages these values. -/
theorem rho_free {Q : Matrix ι ι F} {p y C a : ι → F} {ρ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (hk : KKT Q p y C a ρ) {i : ι}
    (h0 : 0 < a i) (hC : a i < C i) : ρ = viol Q p y a i := by
  obtain ⟨hu, hl⟩ := (kkt_iff hy).mp hk
  rcases hy i with h | h
  · exact le_antisymm (hl i (Or.inl ⟨h, h0⟩)) (hu i (Or.inl ⟨h, hC⟩))
  · exact le_antisymm (hl i (Or.inr ⟨h, hC⟩)) (hu i (Or.inr ⟨h, h0⟩))

/-- The average of equal numbers: the code's intercept when some coordinates
are strictly between their limits. -/
theorem rho_free_mean {Q : Matrix ι ι F} {p y C a : ι → F} {ρ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (hk : KKT Q p y C a ρ) (s : Finset ι)
    (hs : s.Nonempty) (hfree : ∀ i ∈ s, 0 < a i ∧ a i < C i) :
    (∑ i ∈ s, viol Q p y a i) / (s.card : F) = ρ := by
  have hc : (s.card : F) ≠ 0 := by
    have : 0 < s.card := Finset.card_pos.mpr hs
    exact_mod_cast this.ne'
  rw [div_eq_iff hc, sum_congr rfl fun i hi => (rho_free hy hk (hfree i hi).1 (hfree i hi).2).symm,
    sum_const, nsmul_eq_mul]; ring

/-- Any value between the largest `viol` on `up` and the smallest on `low`
satisfies the optimality conditions: the code takes the midpoint when no
coordinate is strictly between its limits. -/
theorem rho_between {Q : Matrix ι ι F} {p y C a : ι → F} {m M ρ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1)
    (hm : ∀ i, up y C a i → viol Q p y a i ≤ m) (hM : ∀ j, low y C a j → M ≤ viol Q p y a j)
    (h1 : m ≤ ρ) (h2 : ρ ≤ M) : KKT Q p y C a ρ :=
  (kkt_iff hy).mpr ⟨fun i hi => (hm i hi).trans h1, fun j hj => h2.trans (hM j hj)⟩

end RR.Svm
