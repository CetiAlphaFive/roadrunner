import RR.Svm.Regress
import RR.Svm.Multi

/-!
# Which pair the solver works on, and when it stops

* `IsSelI`: `i` has the largest `viol` among `up`, the first such index on
  ties.
* `score τ`: `bgap² / eta` (with `τ` in the place of an `eta` that is not
  positive), the fall of the objective a step on `(i, k)` would give without
  limits (`gain_unclipped`), up to the factor `1/2`.
* `IsSelJ τ`: among the coordinates of `low` with `viol j < viol i`, `j` has
  the largest score, the first such index on ties.
* `sel_step`: a step on a selected pair keeps the point feasible and lowers
  the objective strictly.
* `sel_stop`: if `i` is selected and no coordinate of `low` has a smaller
  `viol`, the point is a global minimiser: with tolerance zero the solver
  stops only at a solution.

The instances at the end let Lean decide these conditions on the worked
examples of `RR/Svm/Golden.lean`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset Matrix
open RR.Krls (PSD)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι : Type*} [Fintype ι] [DecidableEq ι] [LinearOrder ι]

/-- `i` is the first coordinate of `up` with the largest `viol`. -/
def IsSelI (Q : Matrix ι ι F) (p y C a : ι → F) (i : ι) : Prop :=
  up y C a i ∧ ∀ k, up y C a k →
    (viol Q p y a k < viol Q p y a i ∨ (viol Q p y a k = viol Q p y a i ∧ i ≤ k))

/-- What the solver maximises over the second coordinate. -/
def score (τ : F) (Q : Matrix ι ι F) (p y a : ι → F) (i k : ι) : F :=
  bgap Q p y a i k ^ 2 / (if 0 < eta Q y i k then eta Q y i k else τ)

/-- `j` is the first coordinate of `low` below `i` with the largest score. -/
def IsSelJ (τ : F) (Q : Matrix ι ι F) (p y C a : ι → F) (i j : ι) : Prop :=
  low y C a j ∧ viol Q p y a j < viol Q p y a i ∧
    ∀ k, low y C a k → viol Q p y a k < viol Q p y a i →
      (score τ Q p y a i k < score τ Q p y a i j
        ∨ (score τ Q p y a i k = score τ Q p y a i j ∧ j ≤ k))

/-- A step on a selected pair is feasible and strictly downhill. -/
theorem sel_step {Q : Matrix ι ι F} (hQ : Q.IsSymm) {p y C a : ι → F} {Δ τ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) {i j : ι}
    (hi : IsSelI Q p y C a i) (hj : IsSelJ τ Q p y C a i j) :
    Feas y C Δ (smo Q p y C a i j) ∧ dual Q p (smo Q p y C a i j) < dual Q p a := by
  have hb : 0 < bgap Q p y a i j := by unfold bgap; linarith [hj.2.1]
  have hij : i ≠ j := by rintro rfl; exact lt_irrefl _ hj.2.1
  exact ⟨smo_feas hy ha hij hi.1 hj.1 hb, smo_lt hQ hy hi.1 hj.1 hb⟩

/-- With tolerance zero the solver stops only at a solution. -/
theorem sel_stop {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) {i : ι}
    (hi : IsSelI Q p y C a i)
    (hstop : ∀ j, low y C a j → viol Q p y a i ≤ viol Q p y a j) :
    IsMin Q p y C Δ a := by
  rw [isMin_iff_pairs hQ hy ha]
  intro k j hk hj
  have h1 : viol Q p y a k ≤ viol Q p y a i := by
    rcases hi.2 k hk with h | ⟨h, _⟩
    · exact h.le
    · exact h.le
  exact h1.trans (hstop j hj)

/-- Without any coordinate in `up` the point is a solution as well. -/
theorem no_up_stop {Q : Matrix ι ι F} (hQ : PSD Q) {p y C a : ι → F} {Δ : F}
    (hy : ∀ i, y i = 1 ∨ y i = -1) (ha : Feas y C Δ a) (h : ∀ i, ¬ up y C a i) :
    IsMin Q p y C Δ a := by
  rw [isMin_iff_pairs hQ hy ha]
  intro k j hk; exact absurd hk (h k)

/-! ### Decidability, for the worked examples -/

section
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

instance (y C a : ι → F) : DecidablePred (up y C a) := fun i => by unfold up; infer_instance
instance (y C a : ι → F) : DecidablePred (low y C a) := fun i => by unfold low; infer_instance
instance (y C : ι → F) (Δ : F) (a : ι → F) : Decidable (Feas y C Δ a) := by
  unfold Feas; infer_instance
instance (Q : Matrix ι ι F) (p y C a : ι → F) (ρ : F) : Decidable (KKT Q p y C a ρ) := by
  unfold KKT; infer_instance
instance (K : Matrix ι ι F) (y C a : ι → F) (ρ : F) : Decidable (Margin K y C a ρ) := by
  unfold Margin; infer_instance
instance (K : Matrix ι ι F) (z : ι → F) (ε : F) (C : ι → F) (a : ι ⊕ ι → F) (ρ : F) :
    Decidable (Tube K z ε C a ρ) := by unfold Tube; infer_instance
instance {k : ℕ} (v : Fin k → ℕ) (c : Fin k) : Decidable (IsPred v c) := by
  unfold IsPred; infer_instance
end

instance (Q : Matrix ι ι F) (p y C a : ι → F) (i : ι) : Decidable (IsSelI Q p y C a i) := by
  unfold IsSelI; infer_instance
instance (τ : F) (Q : Matrix ι ι F) (p y C a : ι → F) (i j : ι) :
    Decidable (IsSelJ τ Q p y C a i j) := by unfold IsSelJ; infer_instance

end RR.Svm
