import RR.Ols.Basic
import RR.Ols.Invariance
import RR.Enet.Basic

/-!
# Stacking: non-negative least squares and the weights `meep()` uses

`ensemble = "stack"` (`.meep_combine()` in R/meep.R) regresses the response on
the columns of the out-of-fold prediction matrix `Z` (one column per learner)
with coefficients that may not be negative,

  minimise `wrss w Z y β = Σ i, w i * (y i - Σ j, Z i j * β j)²` over `β ≥ 0`,

and then divides the solution by its sum. `w` are the case weights (all one
without `weights`); the code multiplies the rows by `sqrt(w)`, which is the
same thing (`wrss_sqrt`). There is no intercept. The objective is that of
`RR/Ols`; the problem is the elastic net of `RR/Enet` with no penalty and the
lower limit `0` on every coefficient (`isNNLS_iff_enet`), so optimality
conditions and uniqueness of the fitted values come from there.

This file proves

* `isNNLS_iff_kkt`: `β` is a solution exactly when `β ≥ 0`, the score
  `Z'W(y - Zβ)` is `≤ 0` everywhere and zero wherever `β j > 0`;
* `nnls_fit_unique`: all solutions have the same fitted values;
* `nnls_gap`, `lh_stop_gap`, `lh_stop_isNNLS`: how far any `β ≥ 0` is from
  optimal in terms of its score, and that the state in which the
  Lawson-Hanson loop of `.meep_nnls()` stops is optimal up to `2 * tol * Σ β'`;
* `lsOn_min`, `lh_enter_pos`, `stepBack_nonneg`, `stepBack_le`: the steps of
  that loop: the variable that enters gets a positive coefficient and lowers
  the objective; the step back stays non-negative and does not raise it;
* `nnls_le_single`, `nnls_le_nonneg`: the stack before normalisation is at
  least as good in sample as every single learner and every average;
* `isNNLS_smul`, `isNNLS_scale`, `isNNLS_colPerm`: scale and order;
* `normalize_*`, `stackW_*`: the weights after the code's normalisation are
  non-negative and add up to one, and are the solution for the response
  divided by the sum of the raw weights;
* `wavg_mem`, `applyW_*`: a prediction made with such weights lies between
  the smallest and the largest base prediction; `.meep_apply_weights()`;
* `isBest_unique`, `isBest_exists`: `ensemble = "best"` and its tie rule.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset
open RR.Ols (fit resid wrss score gram)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-! ### The problem and its optimality conditions -/

/-- No weight is negative. -/
def NonNeg (β : κ → K) : Prop := ∀ j, 0 ≤ β j

/-- `β` solves the non-negative least-squares problem. -/
def IsNNLS (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) : Prop :=
  NonNeg β ∧ ∀ β', NonNeg β' → wrss w Z y β ≤ wrss w Z y β'

/-- The optimality conditions: `β ≥ 0`, score `≤ 0`, and score zero where
`β j > 0`. `score w Z y β j = Σ i, w i * Z i j * (y i - fitted i)` is `grad[j]`
in `.meep_nnls()` (there `w` is already folded into `Z` and `y`). -/
def NNKKT (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) : Prop :=
  ∀ j, 0 ≤ β j ∧ score w Z y β j ≤ 0 ∧ score w Z y β j * β j = 0

theorem enet_obj_eq (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) :
    Enet.obj w Z y 0 0 β = 1 / 2 * wrss w Z y β := by
  simp [Enet.obj, Enet.pen]

theorem enet_dgrad_eq (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) (j : κ) :
    Enet.dgrad w Z y 0 β j = score w Z y β j := by
  simp [Enet.dgrad]

/-- Non-negative least squares is the elastic net of `RR/Enet` without a
penalty and with lower limit zero. -/
theorem isNNLS_iff_enet (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) :
    IsNNLS w Z y β ↔ Enet.IsMin (fun _ => Set.Ici (0 : K)) w Z y 0 0 β := by
  unfold IsNNLS Enet.IsMin Enet.Feasible NonNeg
  simp only [enet_obj_eq, Set.mem_Ici]
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, fun β' hβ' => by have := h2 β' hβ'; linarith⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, fun β' hβ' => by have := h2 β' hβ'; linarith⟩

theorem enet_kkt_iff (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) :
    (NonNeg β ∧ Enet.KKT (fun _ => Set.Ici (0 : K)) w Z y 0 0 β) ↔ NNKKT w Z y β := by
  unfold Enet.KKT Enet.KKTat NNKKT NonNeg
  simp only [enet_dgrad_eq, Set.mem_Ici, Pi.zero_apply, zero_mul]
  constructor
  · rintro ⟨h1, h2⟩ j
    have ha := h2 j (β j + 1) (by linarith [h1 j])
    have hb := h2 j 0 le_rfl
    have hs : score w Z y β j ≤ 0 := by linarith
    refine ⟨h1 j, hs, le_antisymm ?_ (by linarith)⟩
    exact mul_nonpos_of_nonpos_of_nonneg hs (h1 j)
  · intro h
    refine ⟨fun j => (h j).1, fun j b hb => ?_⟩
    obtain ⟨_, hs, hc⟩ := h j
    have : score w Z y β j * b ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hs hb
    linarith [mul_sub (score w Z y β j) b (β j)]

/-- **The optimality conditions characterise the solutions.** -/
theorem isNNLS_iff_kkt {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} : IsNNLS w Z y β ↔ NNKKT w Z y β := by
  rw [isNNLS_iff_enet, ← enet_kkt_iff]
  exact Enet.isMin_iff_kkt (p1 := 0) (p2 := 0) hw (fun _ => le_rfl) (fun _ => le_rfl)
    (fun _ => Set.ordConnected_Ici)

/-- **All solutions have the same fitted values** (positive weights), also
when two learners make the same predictions and the weights themselves are
not determined. -/
theorem nnls_fit_unique {w : ι → K} (hw : ∀ i, 0 < w i) {Z : ι → κ → K} {y : ι → K}
    {β β' : κ → K} (h : IsNNLS w Z y β) (h' : IsNNLS w Z y β') (i : ι) :
    fit Z β' i = fit Z β i :=
  Enet.fit_unique hw (fun _ => le_rfl) (fun _ => le_rfl) (fun _ => Set.ordConnected_Ici)
    ((isNNLS_iff_enet _ _ _ _).mp h) ((isNNLS_iff_enet _ _ _ _).mp h') i

theorem quad_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (Z : ι → κ → K) (d : κ → K) :
    0 ≤ ∑ i, w i * fit Z d i ^ 2 :=
  sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)

/-- **Distance from the optimum.** For any `β` and any competitor `β'` the
objective at `β` exceeds that at `β'` by at most twice
`Σ β' j * score j - Σ β j * score j`. -/
theorem nnls_gap {w : ι → K} (hw : ∀ i, 0 ≤ w i) (Z : ι → κ → K) (y : ι → K)
    (β β' : κ → K) :
    wrss w Z y β ≤ wrss w Z y β'
      + 2 * (∑ j, β' j * score w Z y β j - ∑ j, β j * score w Z y β j) := by
  have h := Ols.wrss_diff w Z y β β'
  have hq := quad_nonneg hw Z (β' - β)
  have hs : ∑ j, (β' - β) j * score w Z y β j
      = ∑ j, β' j * score w Z y β j - ∑ j, β j * score w Z y β j := by
    rw [← sum_sub_distrib]
    exact sum_congr rfl fun j _ => by rw [Pi.sub_apply]; ring
  rw [hs] at h
  linarith

/-- If the score is at most `tol` everywhere and zero wherever `β j ≠ 0`,
`β` is within `2 * tol * Σ β' j` of every competitor `β' ≥ 0`. -/
theorem nnls_gap_tol {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} {tol : K} (hs : ∀ j, score w Z y β j ≤ tol)
    (hc : ∀ j, β j * score w Z y β j = 0) {β' : κ → K} (hβ' : NonNeg β') :
    wrss w Z y β ≤ wrss w Z y β' + 2 * tol * ∑ j, β' j := by
  have h := nnls_gap hw Z y β β'
  have h0 : ∑ j, β j * score w Z y β j = 0 := sum_eq_zero fun j _ => hc j
  have h1 : ∑ j, β' j * score w Z y β j ≤ tol * ∑ j, β' j := by
    rw [mul_sum]
    exact sum_le_sum fun j _ => by
      rw [mul_comm tol]; exact mul_le_mul_of_nonneg_left (hs j) (hβ' j)
  rw [h0] at h
  linarith

/-! ### The Lawson-Hanson loop of `.meep_nnls()` -/

/-- `β` is zero outside the passive set `P`. -/
def SuppIn (P : Finset κ) (β : κ → K) : Prop := ∀ j, j ∉ P → β j = 0

/-- `β` is the least-squares solution on the columns in `P`
(`solve(AtA[idx, idx], Atb[idx])`, zero elsewhere): its score vanishes on `P`. -/
def LSOn (w : ι → K) (Z : ι → κ → K) (y : ι → K) (P : Finset κ) (β : κ → K) : Prop :=
  SuppIn P β ∧ ∀ j ∈ P, score w Z y β j = 0

/-- The state in which the outer loop stops: `β` is the least-squares
solution on its passive set `P`, positive there, and no column outside `P`
has a score above `tol` (`max(grad[!P]) > tol` fails, or `P` is everything). -/
structure LHStop (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (P : Finset κ)
    (β : κ → K) : Prop where
  ls : LSOn w Z y P β
  pos : ∀ j ∈ P, 0 < β j
  small : ∀ j, j ∉ P → score w Z y β j ≤ tol

theorem LHStop.nonNeg {tol : K} {w : ι → K} {Z : ι → κ → K} {y : ι → K} {P : Finset κ}
    {β : κ → K} (h : LHStop tol w Z y P β) : NonNeg β := fun j => by
  by_cases hj : j ∈ P
  · exact (h.pos j hj).le
  · exact (h.ls.1 j hj).ge

/-- **The stopping state is optimal up to the tolerance**: the objective is
within `2 * tol * Σ β' j` of that of any `β' ≥ 0`. -/
theorem lh_stop_gap {tol : K} (htol : 0 ≤ tol) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {Z : ι → κ → K} {y : ι → K} {P : Finset κ} {β : κ → K} (h : LHStop tol w Z y P β)
    {β' : κ → K} (hβ' : NonNeg β') :
    wrss w Z y β ≤ wrss w Z y β' + 2 * tol * ∑ j, β' j := by
  refine nnls_gap_tol hw (fun j => ?_) (fun j => ?_) hβ'
  · by_cases hj : j ∈ P
    · rw [h.ls.2 j hj]; exact htol
    · exact h.small j hj
  · by_cases hj : j ∈ P
    · rw [h.ls.2 j hj, mul_zero]
    · rw [h.ls.1 j hj, zero_mul]

/-- With tolerance zero the stopping state is an exact solution. -/
theorem lh_stop_isNNLS {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {β : κ → K} (h : LHStop 0 w Z y P β) : IsNNLS w Z y β :=
  ⟨h.nonNeg, fun β' hβ' => by have := lh_stop_gap le_rfl hw h hβ'; simpa using this⟩

/-! ### The relative stopping rule

`.meep_nnls()` does not compare the score of a column with a fixed number: a
fixed number has units. It stops when no column `j` outside the passive set
has a score above `tol * ‖z_j‖ * ‖y‖`, with `‖z_j‖² = Σ i, w i * Z i j ^ 2`
(`nz2`, the diagonal of `crossprod(A)`) and `‖y‖² = Σ i, w i * y i ^ 2`
(`ny2`), and it keeps a passive coefficient only when it is above
`tol * ‖y‖ / ‖z_j‖`. Both rules are stated here without square roots, so that
they make sense over any ordered field. -/

/-- `‖z_j‖²`: the weighted sum of squares of column `j`. -/
def nz2 (w : ι → K) (Z : ι → κ → K) (j : κ) : K := ∑ i, w i * Z i j ^ 2

/-- `‖y‖²`: the weighted sum of squares of the response. -/
def ny2 (w : ι → K) (y : ι → K) : K := ∑ i, w i * y i ^ 2

/-- The score of column `j` is at most `tol * ‖z_j‖ * ‖y‖` (written with
squares): `grad[j] > tol * nrm[j] * nb` fails in `.meep_nnls()`. -/
def RelSmall (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) (j : κ) : Prop :=
  score w Z y β j ≤ 0 ∨ score w Z y β j ^ 2 ≤ tol ^ 2 * (nz2 w Z j * ny2 w y)

/-- The coefficient of column `j` is above `tol * ‖y‖ / ‖z_j‖` (written with
squares): `z[j] > tol * nb / nrm[j]` in `.meep_nnls()`. -/
def RelPos (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) (j : κ) : Prop :=
  0 < β j ∧ tol ^ 2 * ny2 w y < β j ^ 2 * nz2 w Z j

/-- The state in which the outer loop of `.meep_nnls()` stops, with the
relative tolerance: least squares on the passive set, positive there, and
every column outside it has a score of at most `tol * ‖z_j‖ * ‖y‖`. -/
structure LHStopRel (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (P : Finset κ)
    (β : κ → K) : Prop where
  ls : LSOn w Z y P β
  pos : ∀ j ∈ P, 0 < β j
  small : ∀ j, j ∉ P → RelSmall tol w Z y β j

theorem LHStopRel.nonNeg {tol : K} {w : ι → K} {Z : ι → κ → K} {y : ι → K} {P : Finset κ}
    {β : κ → K} (h : LHStopRel tol w Z y P β) : NonNeg β := fun j => by
  by_cases hj : j ∈ P
  · exact (h.pos j hj).le
  · exact (h.ls.1 j hj).ge

/-- With bounds `c j` on `‖z_j‖` and `m` on `‖y‖`, a relatively small score is
at most `tol * c j * m`. -/
theorem RelSmall.le {tol : K} (htol : 0 ≤ tol) {w : ι → K} {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} {j : κ} (h : RelSmall tol w Z y β j) {c m : K} (hc : 0 ≤ c) (hm : 0 ≤ m)
    (hcz : nz2 w Z j ≤ c ^ 2) (hmy : ny2 w y ≤ m ^ 2)
    (hz0 : 0 ≤ nz2 w Z j) (hy0 : 0 ≤ ny2 w y) :
    score w Z y β j ≤ tol * c * m := by
  have hb : 0 ≤ tol * c * m := mul_nonneg (mul_nonneg htol hc) hm
  rcases h with h | h
  · exact h.trans hb
  · have h1 : nz2 w Z j * ny2 w y ≤ c ^ 2 * m ^ 2 := mul_le_mul hcz hmy hy0 (sq_nonneg c)
    have h2 : score w Z y β j ^ 2 ≤ (tol * c * m) ^ 2 := by
      calc score w Z y β j ^ 2 ≤ tol ^ 2 * (nz2 w Z j * ny2 w y) := h
        _ ≤ tol ^ 2 * (c ^ 2 * m ^ 2) := mul_le_mul_of_nonneg_left h1 (sq_nonneg tol)
        _ = (tol * c * m) ^ 2 := by ring
    exact le_of_sq_le_sq h2 hb

/-- **The relative stopping state is optimal up to the tolerance, in relative
form**: for `c j ≥ ‖z_j‖` and `m ≥ ‖y‖` the objective is within
`2 * tol * m * Σ β' j * c j` of that of any `β' ≥ 0`. Every term of the bound
has the units of the objective (response squared), whatever the units of the
response and of each column. -/
theorem lh_stop_rel_gap {tol : K} (htol : 0 ≤ tol) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {Z : ι → κ → K} {y : ι → K} {P : Finset κ} {β : κ → K} (h : LHStopRel tol w Z y P β)
    {c : κ → K} {m : K} (hc : ∀ j, 0 ≤ c j) (hm : 0 ≤ m)
    (hcz : ∀ j, nz2 w Z j ≤ c j ^ 2) (hmy : ny2 w y ≤ m ^ 2)
    {β' : κ → K} (hβ' : NonNeg β') :
    wrss w Z y β ≤ wrss w Z y β' + 2 * tol * m * ∑ j, β' j * c j := by
  have hz0 : ∀ j, 0 ≤ nz2 w Z j := fun j =>
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have hy0 : 0 ≤ ny2 w y := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have hs : ∀ j, score w Z y β j ≤ tol * c j * m := fun j => by
    by_cases hj : j ∈ P
    · rw [h.ls.2 j hj]; exact mul_nonneg (mul_nonneg htol (hc j)) hm
    · exact (h.small j hj).le htol (hc j) hm (hcz j) hmy (hz0 j) hy0
  have hg := nnls_gap hw Z y β β'
  have h0 : ∑ j, β j * score w Z y β j = 0 := sum_eq_zero fun j _ => by
    by_cases hj : j ∈ P
    · rw [h.ls.2 j hj, mul_zero]
    · rw [h.ls.1 j hj, zero_mul]
  have h1 : ∑ j, β' j * score w Z y β j ≤ tol * m * ∑ j, β' j * c j := by
    rw [mul_sum]
    exact sum_le_sum fun j _ => by
      have := mul_le_mul_of_nonneg_left (hs j) (hβ' j)
      calc β' j * score w Z y β j ≤ β' j * (tol * c j * m) := this
        _ = tol * m * (β' j * c j) := by ring
  rw [h0] at hg
  linarith

/-- Over the reals the bound reads `2 * tol * ‖y‖ * Σ β' j * ‖z_j‖`. -/
theorem lh_stop_rel_gap_real {ι κ : Type*} [Fintype ι] [Fintype κ] {tol : ℝ} (htol : 0 ≤ tol)
    {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → ℝ} {y : ι → ℝ} {P : Finset κ} {β : κ → ℝ}
    (h : LHStopRel tol w Z y P β) {β' : κ → ℝ} (hβ' : NonNeg β') :
    wrss w Z y β ≤ wrss w Z y β'
      + 2 * tol * Real.sqrt (ny2 w y) * ∑ j, β' j * Real.sqrt (nz2 w Z j) := by
  have hz0 : ∀ j, 0 ≤ nz2 w Z j := fun j =>
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have hy0 : 0 ≤ ny2 w y := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  exact lh_stop_rel_gap htol hw h (fun j => Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    (fun j => (Real.sq_sqrt (hz0 j)).ge) (Real.sq_sqrt hy0).ge hβ'

/-- With tolerance zero the relative stopping state is an exact solution. -/
theorem lh_stop_rel_isNNLS {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {β : κ → K} (h : LHStopRel 0 w Z y P β) : IsNNLS w Z y β :=
  ⟨h.nonNeg, fun β' hβ' => by
    have := lh_stop_rel_gap (c := fun j => nz2 w Z j + 1) (m := ny2 w y + 1) le_rfl hw h
      (fun j => by
        have : 0 ≤ nz2 w Z j := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
        linarith)
      (by have : 0 ≤ ny2 w y := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
          linarith)
      (fun j => by
        have : 0 ≤ nz2 w Z j := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
        nlinarith)
      (by have : 0 ≤ ny2 w y := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
          nlinarith)
      hβ'
    simpa using this⟩

/-! #### The relative rule does not depend on units

Column `j` of `Z` is multiplied by `a j > 0` and the response by `b > 0`
(for `meep()`: a change of units of the response multiplies it and every
out-of-fold column by the same number). The solution is multiplied by
`b / a j`, and so is every quantity the rule compares. -/

theorem fit_unit (Z : ι → κ → K) (β : κ → K) {a : κ → K} (ha : ∀ j, 0 < a j) (b : K) (i : ι) :
    fit (fun i j => a j * Z i j) (fun j => b / a j * β j) i = b * fit Z β i := by
  unfold fit
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by have := (ha j).ne'; field_simp

theorem score_unit (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) {a : κ → K}
    (ha : ∀ j, 0 < a j) (b : K) (j : κ) :
    score w (fun i j => a j * Z i j) (fun i => b * y i) (fun j => b / a j * β j) j
      = a j * b * score w Z y β j := by
  unfold score resid
  simp only [fit_unit Z β ha b]
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

theorem nz2_unit (w : ι → K) (Z : ι → κ → K) (a : κ → K) (j : κ) :
    nz2 w (fun i j => a j * Z i j) j = a j ^ 2 * nz2 w Z j := by
  unfold nz2; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

theorem ny2_unit (w : ι → K) (y : ι → K) (b : K) :
    ny2 w (fun i => b * y i) = b ^ 2 * ny2 w y := by
  unfold ny2; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

/-- **The relative test of the score does not depend on units.** -/
theorem relSmall_unit (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K)
    {a : κ → K} (ha : ∀ j, 0 < a j) {b : K} (hb : 0 < b) (j : κ) :
    RelSmall tol w (fun i j => a j * Z i j) (fun i => b * y i) (fun j => b / a j * β j) j
      ↔ RelSmall tol w Z y β j := by
  unfold RelSmall
  rw [score_unit w Z y β ha b, nz2_unit, ny2_unit]
  have hab : 0 < a j * b := mul_pos (ha j) hb
  have e : tol ^ 2 * (a j ^ 2 * nz2 w Z j * (b ^ 2 * ny2 w y))
      = (a j * b) ^ 2 * (tol ^ 2 * (nz2 w Z j * ny2 w y)) := by ring
  rw [e, mul_pow, mul_le_mul_iff_right₀ (pow_pos hab 2)]
  constructor
  · rintro (h | h)
    · exact Or.inl (nonpos_of_mul_nonpos_right h hab)
    · exact Or.inr h
  · rintro (h | h)
    · exact Or.inl (mul_nonpos_of_nonneg_of_nonpos hab.le h)
    · exact Or.inr h

/-- **The relative test of a coefficient does not depend on units.** -/
theorem relPos_unit (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K)
    {a : κ → K} (ha : ∀ j, 0 < a j) {b : K} (hb : 0 < b) (j : κ) :
    RelPos tol w (fun i j => a j * Z i j) (fun i => b * y i) (fun j => b / a j * β j) j
      ↔ RelPos tol w Z y β j := by
  unfold RelPos
  rw [nz2_unit, ny2_unit]
  have haj := ha j
  have hba : 0 < b / a j := div_pos hb haj
  have e1 : tol ^ 2 * (b ^ 2 * ny2 w y) = b ^ 2 * (tol ^ 2 * ny2 w y) := by ring
  have e2 : (b / a j * β j) ^ 2 * (a j ^ 2 * nz2 w Z j) = b ^ 2 * (β j ^ 2 * nz2 w Z j) := by
    have := haj.ne'; field_simp
  rw [e1, e2, mul_lt_mul_iff_right₀ (pow_pos hb 2), mul_pos_iff_of_pos_left hba]

/-- **The set of states in which the loop may stop is equivariant**: `β` is
a stopping state for `(Z, y)` exactly when `b / a j * β j` is one for the
columns multiplied by `a j` and the response by `b`, with the same passive
set and the same `tol`. With `a j = a` for all `j`: the solution is
multiplied by `b / a`; with `a = b`, the change of units of `meep()`, it is
unchanged. -/
theorem lhStopRel_unit (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (P : Finset κ)
    (β : κ → K) {a : κ → K} (ha : ∀ j, 0 < a j) {b : K} (hb : 0 < b) :
    LHStopRel tol w (fun i j => a j * Z i j) (fun i => b * y i) P (fun j => b / a j * β j)
      ↔ LHStopRel tol w Z y P β := by
  have hba : ∀ j, 0 < b / a j := fun j => div_pos hb (ha j)
  have hs : ∀ j, score w (fun i j => a j * Z i j) (fun i => b * y i) (fun j => b / a j * β j) j
      = 0 ↔ score w Z y β j = 0 := fun j => by
    rw [score_unit w Z y β ha b]
    constructor
    · intro h; rcases mul_eq_zero.mp h with h | h
      · exact absurd h (mul_pos (ha j) hb).ne'
      · exact h
    · intro h; rw [h, mul_zero]
  constructor
  · rintro ⟨⟨h1, h2⟩, h3, h4⟩
    refine ⟨⟨fun j hj => ?_, fun j hj => (hs j).mp (h2 j hj)⟩, fun j hj => ?_, fun j hj => ?_⟩
    · rcases mul_eq_zero.mp (h1 j hj) with h | h
      · exact absurd h (hba j).ne'
      · exact h
    · exact (mul_pos_iff_of_pos_left (hba j)).mp (h3 j hj)
    · exact (relSmall_unit tol w Z y β ha hb j).mp (h4 j hj)
  · rintro ⟨⟨h1, h2⟩, h3, h4⟩
    refine ⟨⟨fun j hj => ?_, fun j hj => (hs j).mpr (h2 j hj)⟩, fun j hj => ?_, fun j hj => ?_⟩
    · show b / a j * β j = 0
      rw [h1 j hj, mul_zero]
    · exact mul_pos (hba j) (h3 j hj)
    · exact (relSmall_unit tol w Z y β ha hb j).mpr (h4 j hj)

/-- The change of units of `meep()`: response and every column multiplied by
the same `a > 0`. The stopping states, and so the weights, are the same. -/
theorem lhStopRel_scale (tol : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (P : Finset κ)
    (β : κ → K) {a : K} (ha : 0 < a) :
    LHStopRel tol w (fun i j => a * Z i j) (fun i => a * y i) P β ↔ LHStopRel tol w Z y P β := by
  have h := lhStopRel_unit tol w Z y P β (a := fun _ => a) (fun _ => ha) ha
  have e : (fun j => a / a * β j) = β := by funext j; rw [div_self ha.ne', one_mul]
  rwa [e] at h

/-- Weighted Cauchy-Schwarz without square roots. -/
theorem wsum_mul_sq_le {w : ι → K} (hw : ∀ i, 0 ≤ w i) (f g : ι → K) :
    (∑ i, w i * f i * g i) ^ 2 ≤ (∑ i, w i * f i ^ 2) * ∑ i, w i * g i ^ 2 := by
  set A := ∑ i, w i * f i ^ 2
  set B := ∑ i, w i * g i ^ 2
  set C := ∑ i, w i * f i * g i
  have hA : 0 ≤ A := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have hB : 0 ≤ B := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have key : ∀ s t : K, 0 ≤ s ^ 2 * A - 2 * s * t * C + t ^ 2 * B := by
    intro s t
    have : s ^ 2 * A - 2 * s * t * C + t ^ 2 * B = ∑ i, w i * (s * f i - t * g i) ^ 2 := by
      simp only [A, B, C, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
      exact sum_congr rfl fun i _ => by ring
    rw [this]
    exact sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  by_cases hB0 : B = 0
  · rw [hB0]
    have hC : C = 0 := by
      by_contra hne
      have h3 := key 1 ((A + 1) / C)
      rw [hB0] at h3
      have e : 2 * 1 * ((A + 1) / C) * C = 2 * (A + 1) := by field_simp
      rw [e] at h3
      linarith
    rw [hC]; simp
  · have hBpos : 0 < B := lt_of_le_of_ne hB (Ne.symm hB0)
    have h := key B C
    have : 0 ≤ B * (A * B - C ^ 2) := by nlinarith
    have := nonneg_of_mul_nonneg_right this hBpos
    linarith

/-- A least-squares solution on `P` is at least as good as every vector
that is zero outside `P`. -/
theorem lsOn_min {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {z : κ → K} (hz : LSOn w Z y P z) {b : κ → K} (hb : SuppIn P b) :
    wrss w Z y z ≤ wrss w Z y b := by
  have h := Ols.wrss_diff w Z y z b
  have hq := quad_nonneg hw Z (b - z)
  have h0 : ∑ j, (b - z) j * score w Z y z j = 0 := sum_eq_zero fun j _ => by
    by_cases hj : j ∈ P
    · rw [hz.2 j hj, mul_zero]
    · rw [Pi.sub_apply, hb j hj, hz.1 j hj, sub_zero, zero_mul]
  rw [h0] at h
  linarith

variable [DecidableEq κ]

/-- **The entering variable.** If `β` is the least-squares solution on `P`
and column `j` outside `P` has a positive score, the least-squares solution
`z` on `P` with `j` added has a strictly smaller objective and a positive
coefficient for `j`. -/
theorem lh_enter_pos {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {β z : κ → K} (hβ : LSOn w Z y P β) {j : κ} (hj : j ∉ P)
    (hs : 0 < score w Z y β j) (hz : LSOn w Z y (insert j P) z) :
    wrss w Z y z < wrss w Z y β ∧ 0 < z j := by
  set s := score w Z y β j with hsdef
  -- a competitor: move along coordinate `j` from `β`
  set q := ∑ i, w i * fit Z (Pi.single j (1 : K)) i ^ 2 with hq
  have hq0 : 0 ≤ q := quad_nonneg hw Z _
  set t := s / (q + 1) with ht
  have hq1 : 0 < q + 1 := by linarith
  have ht0 : 0 < t := div_pos hs hq1
  set b : κ → K := β + t • Pi.single j (1 : K) with hbdef
  have hbS : SuppIn (insert j P) b := by
    intro k hk
    rw [mem_insert, not_or] at hk
    simp [hbdef, hβ.1 k hk.2, Pi.single_eq_of_ne hk.1]
  have hzb := lsOn_min hw hz hbS
  have hdb := Ols.wrss_diff w Z y β b
  have hbsub : b - β = t • Pi.single j (1 : K) := by rw [hbdef]; abel
  rw [hbsub] at hdb
  have h1 : ∑ k, (t • Pi.single j (1 : K)) k * score w Z y β k = t * s := by
    rw [sum_eq_single j]
    · simp [hsdef]
    · intro k _ hk; simp [Pi.single_eq_of_ne hk]
    · intro h; exact absurd (mem_univ j) h
  have h2 : ∑ i, w i * fit Z (t • Pi.single j (1 : K)) i ^ 2 = t ^ 2 * q := by
    rw [hq, mul_sum]
    exact sum_congr rfl fun i _ => by rw [Ols.fit_smul]; ring
  rw [h1, h2] at hdb
  have hts : t * (q + 1) = s := by rw [ht]; field_simp
  have hlt : wrss w Z y b < wrss w Z y β := by
    have : t ^ 2 * q < 2 * (t * s) := by
      have e : 2 * (t * s) - t ^ 2 * q = t ^ 2 * (q + 2) := by rw [← hts]; ring
      have : 0 < t ^ 2 * (q + 2) := mul_pos (pow_pos ht0 2) (by linarith)
      linarith
    linarith
  have hzlt : wrss w Z y z < wrss w Z y β := lt_of_le_of_lt hzb hlt
  refine ⟨hzlt, ?_⟩
  have hdz := Ols.wrss_diff w Z y β z
  have hqz := quad_nonneg hw Z (z - β)
  have h3 : ∑ k, (z - β) k * score w Z y β k = z j * s := by
    rw [sum_eq_single j]
    · simp [hsdef, hβ.1 j hj]
    · intro k _ hk
      by_cases hkP : k ∈ P
      · rw [hβ.2 k hkP, mul_zero]
      · have hk' : k ∉ insert j P := by rw [mem_insert, not_or]; exact ⟨hk, hkP⟩
        rw [Pi.sub_apply, hz.1 k hk', hβ.1 k hkP, sub_zero, zero_mul]
    · intro h; exact absurd (mem_univ j) h
  rw [h3] at hdz
  have : 0 < z j * s := by linarith
  by_contra hneg
  have : z j * s ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (not_lt.mp hneg) hs.le
  linarith

/-- **The two relative rules fit together.** If column `j` outside the
passive set fails the relative test of the score (so it enters), its
coefficient in the least-squares solution on the enlarged set passes the
relative test of a coefficient with the same `tol`: in exact arithmetic the
variable that enters is never thrown out again at once. With the absolute
tolerance this was false for a column of norm above one. -/
theorem lh_enter_rel {tol : K} {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {β z : κ → K} (hβ : LSOn w Z y P β) {j : κ} (hj : j ∉ P)
    (hs : ¬ RelSmall tol w Z y β j) (hz : LSOn w Z y (insert j P) z) :
    RelPos tol w Z y z j := by
  unfold RelSmall at hs
  rw [not_or, not_le, not_le] at hs
  obtain ⟨hs0, hs2⟩ := hs
  have hzj : 0 < z j := (lh_enter_pos hw hβ hj hs0 hz).2
  set s := score w Z y β j with hsdef
  set Q := ∑ i, w i * fit Z (z - β) i ^ 2 with hQ
  -- `z j * s = Q`
  have hd1 := Ols.wrss_diff w Z y β z
  have hd2 := Ols.wrss_diff w Z y z β
  have h3 : ∑ k, (z - β) k * score w Z y β k = z j * s := by
    rw [sum_eq_single j]
    · simp [hsdef, hβ.1 j hj]
    · intro k _ hk
      by_cases hkP : k ∈ P
      · rw [hβ.2 k hkP, mul_zero]
      · have hk' : k ∉ insert j P := by rw [mem_insert, not_or]; exact ⟨hk, hkP⟩
        rw [Pi.sub_apply, hz.1 k hk', hβ.1 k hkP, sub_zero, zero_mul]
    · intro h; exact absurd (mem_univ j) h
  have h4 : ∑ k, (β - z) k * score w Z y z k = 0 := sum_eq_zero fun k _ => by
    by_cases hk : k ∈ insert j P
    · rw [hz.2 k hk, mul_zero]
    · have hkP : k ∉ P := fun h => hk (mem_insert_of_mem h)
      rw [Pi.sub_apply, hz.1 k hk, hβ.1 k hkP, sub_zero, zero_mul]
  have h5 : ∑ i, w i * fit Z (β - z) i ^ 2 = Q := by
    rw [hQ]
    exact sum_congr rfl fun i _ => by rw [Ols.fit_sub, Ols.fit_sub]; ring
  rw [h3] at hd1
  rw [h4, h5] at hd2
  have hzs : z j * s = Q := by linarith
  -- `s = Σ w Z_ij fit (z - β)`, because the score of `z` vanishes at `j`
  have hsc : s = ∑ i, w i * Z i j * fit Z (z - β) i := by
    have h0 : score w Z y z j = 0 := hz.2 j (mem_insert_self j P)
    have : score w Z y z j = s - ∑ i, w i * Z i j * fit Z (z - β) i := by
      rw [hsdef]
      unfold score
      rw [← sum_sub_distrib]
      exact sum_congr rfl fun i _ => by rw [Ols.resid_sub Z y β z i]; ring
    linarith
  have hcs : s ^ 2 ≤ nz2 w Z j * Q := by
    rw [hsc]
    have := wsum_mul_sq_le hw (fun i => Z i j) (fun i => fit Z (z - β) i)
    simpa [nz2, hQ] using this
  have hn0 : 0 ≤ nz2 w Z j := sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  rw [← hzs] at hcs
  have hle : s ≤ nz2 w Z j * z j := by
    have : s * s ≤ s * (nz2 w Z j * z j) := by nlinarith
    exact le_of_mul_le_mul_left this hs0
  have hnpos : 0 < nz2 w Z j := by
    rcases hn0.lt_or_eq with h | h
    · exact h
    · rw [← h, zero_mul] at hle; exact absurd hs0 (not_lt.mpr hle)
  refine ⟨hzj, ?_⟩
  have h6 : s ^ 2 ≤ (nz2 w Z j * z j) ^ 2 := pow_le_pow_left₀ hs0.le hle 2
  have h7 : nz2 w Z j * (tol ^ 2 * ny2 w y) < nz2 w Z j * (z j ^ 2 * nz2 w Z j) := by
    calc nz2 w Z j * (tol ^ 2 * ny2 w y) = tol ^ 2 * (nz2 w Z j * ny2 w y) := by ring
      _ < s ^ 2 := hs2
      _ ≤ (nz2 w Z j * z j) ^ 2 := h6
      _ = nz2 w Z j * (z j ^ 2 * nz2 w Z j) := by ring
  exact lt_of_mul_lt_mul_left h7 hn0

/-- The point the inner loop steps back to: `w + alpha * (z - w)`. -/
def stepBack (α : K) (β z : κ → K) : κ → K := fun k => β k + α * (z k - β k)

/-- **The step back stays non-negative.** The code takes
`alpha = min over the passive k with z k ≤ tol of β k / (β k - z k)`; all that
is needed is `0 ≤ alpha ≤ 1` and `alpha ≤ β k / (β k - z k)` wherever
`z k < 0`. -/
theorem stepBack_nonneg {α : K} (h0 : 0 ≤ α) (h1 : α ≤ 1) {β z : κ → K} (hβ : NonNeg β)
    (hα : ∀ k, z k < 0 → α ≤ β k / (β k - z k)) : NonNeg (stepBack α β z) := by
  intro k
  unfold stepBack
  by_cases hz : z k < 0
  · have hpos : 0 < β k - z k := by linarith [hβ k]
    have := (le_div_iff₀ hpos).mp (hα k hz)
    nlinarith
  · have hz' : 0 ≤ z k := not_lt.mp hz
    have e : β k + α * (z k - β k) = (1 - α) * β k + α * z k := by ring
    rw [e]
    exact add_nonneg (mul_nonneg (by linarith) (hβ k)) (mul_nonneg h0 hz')

/-- **The step back does not raise the objective**: `z` is the least-squares
solution on the passive set, the current `β` is zero outside it, and the step
goes part of the way from `β` to `z`. -/
theorem stepBack_le {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {P : Finset κ} {β z : κ → K} (hz : LSOn w Z y P z) (hβ : SuppIn P β) {α : K}
    (h0 : 0 ≤ α) (h1 : α ≤ 1) : wrss w Z y (stepBack α β z) ≤ wrss w Z y β := by
  have hd := Ols.wrss_diff w Z y z (stepBack α β z)
  have hb := Ols.wrss_diff w Z y z β
  have hzero : ∀ b : κ → K, SuppIn P b → ∑ j, (b - z) j * score w Z y z j = 0 := by
    intro b hbS
    exact sum_eq_zero fun j _ => by
      by_cases hj : j ∈ P
      · rw [hz.2 j hj, mul_zero]
      · rw [Pi.sub_apply, hbS j hj, hz.1 j hj, sub_zero, zero_mul]
  have hS : SuppIn P (stepBack α β z) := fun j hj => by
    simp [stepBack, hβ j hj, hz.1 j hj]
  rw [hzero _ hS] at hd
  rw [hzero _ hβ] at hb
  have hfit : ∀ i, fit Z (stepBack α β z - z) i = (1 - α) * fit Z (β - z) i := by
    intro i
    unfold fit
    rw [mul_sum]
    exact sum_congr rfl fun j _ => by simp only [Pi.sub_apply, stepBack]; ring
  have hq : ∑ i, w i * fit Z (stepBack α β z - z) i ^ 2
      = (1 - α) ^ 2 * ∑ i, w i * fit Z (β - z) i ^ 2 := by
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by rw [hfit]; ring
  rw [hq] at hd
  have hQ := quad_nonneg hw Z (β - z)
  have h2 : (1 - α) ^ 2 ≤ 1 := by nlinarith
  nlinarith

/-! ### The stack against single learners -/

/-- **The stack before normalisation is at least as good, in sample, as
every non-negative combination of the learners.** -/
theorem nnls_le_nonneg {w : ι → K} {Z : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : IsNNLS w Z y β) {β' : κ → K} (hβ' : NonNeg β') : wrss w Z y β ≤ wrss w Z y β' :=
  h.2 β' hβ'

theorem fit_single (Z : ι → κ → K) (j : κ) (i : ι) : fit Z (Pi.single j (1 : K)) i = Z i j := by
  unfold fit
  rw [sum_eq_single j]
  · simp
  · intro k _ hk; simp [Pi.single_eq_of_ne hk]
  · intro h; exact absurd (mem_univ j) h

/-- In particular it is at least as good as every single learner: the
weighted sum of squared out-of-fold errors of the stack is at most that of
learner `j`. -/
theorem nnls_le_single {w : ι → K} {Z : ι → κ → K} {y : ι → K} {β : κ → K}
    (h : IsNNLS w Z y β) (j : κ) : wrss w Z y β ≤ ∑ i, w i * (y i - Z i j) ^ 2 := by
  have := h.2 (Pi.single j 1) (fun k => by
    by_cases hk : k = j
    · subst hk; simp
    · simp [Pi.single_eq_of_ne hk])
  refine this.trans (le_of_eq ?_)
  unfold wrss resid
  simp only [fit_single]

/-! ### Scale and order -/

theorem score_smul (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) (c : K) (j : κ) :
    score w Z (fun i => c * y i) (fun k => c * β k) j = c * score w Z y β j := by
  unfold score resid
  have hf : ∀ i, fit Z (fun k => c * β k) i = c * fit Z β i := fun i => Ols.fit_smul Z c β i
  simp only [hf]
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by ring

/-- Multiplying the response by `c ≥ 0` multiplies the solution by `c`. -/
theorem isNNLS_smul {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} (h : IsNNLS w Z y β) {c : K} (hc : 0 ≤ c) :
    IsNNLS w Z (fun i => c * y i) (fun k => c * β k) := by
  rw [isNNLS_iff_kkt hw] at h ⊢
  intro j
  obtain ⟨h1, h2, h3⟩ := h j
  rw [score_smul]
  refine ⟨mul_nonneg hc h1, mul_nonpos_of_nonneg_of_nonpos hc h2, ?_⟩
  calc c * score w Z y β j * (c * β j) = c * c * (score w Z y β j * β j) := by ring
    _ = 0 := by rw [h3, mul_zero]

theorem wrss_scale (a : K) (w : ι → K) (Z : ι → κ → K) (y : ι → K) (β : κ → K) :
    wrss w (fun i j => a * Z i j) (fun i => a * y i) β = a ^ 2 * wrss w Z y β := by
  unfold wrss resid fit
  rw [mul_sum]
  refine sum_congr rfl fun i _ => ?_
  have : ∑ j, a * Z i j * β j = a * ∑ j, Z i j * β j := by
    rw [mul_sum]; exact sum_congr rfl fun j _ => by ring
  rw [this]; ring

/-- **Units do not matter**: multiplying the response and every prediction
by the same `a ≠ 0` leaves the solutions unchanged. -/
theorem isNNLS_scale {a : K} (ha : a ≠ 0) (w : ι → K) (Z : ι → κ → K) (y : ι → K)
    (β : κ → K) : IsNNLS w (fun i j => a * Z i j) (fun i => a * y i) β ↔ IsNNLS w Z y β := by
  unfold IsNNLS
  simp only [wrss_scale]
  have ha2 : 0 < a ^ 2 := by positivity
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨h1, fun β' hβ' => le_of_mul_le_mul_left (h2 β' hβ') ha2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, fun β' hβ' => mul_le_mul_of_nonneg_left (h2 β' hβ') ha2.le⟩

/-- **The order of the learners does not matter** for the stacking weights:
reordering the columns reorders the solution. -/
theorem isNNLS_colPerm {κ' : Type*} [Fintype κ'] (σ : κ' ≃ κ) (w : ι → K) (Z : ι → κ → K)
    (y : ι → K) (β : κ → K) :
    IsNNLS w (fun i j => Z i (σ j)) y (fun j => β (σ j)) ↔ IsNNLS w Z y β := by
  have hw : ∀ b : κ → K, wrss w (fun i j => Z i (σ j)) y (fun j => b (σ j)) = wrss w Z y b := by
    intro b; unfold wrss resid; simp only [Ols.fit_colPerm]
  unfold IsNNLS NonNeg
  rw [hw]
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨fun j => by simpa using h1 (σ.symm j), fun β' hβ' => ?_⟩
    have := h2 (fun j => β' (σ j)) (fun j => hβ' (σ j))
    rwa [hw] at this
  · rintro ⟨h1, h2⟩
    refine ⟨fun j => h1 (σ j), fun β' hβ' => ?_⟩
    have := h2 (fun j => β' (σ.symm j)) (fun j => hβ' (σ.symm j))
    have e : wrss w (fun i j => Z i (σ j)) y β'
        = wrss w (fun i j => Z i (σ j)) y (fun j => (fun k => β' (σ.symm k)) (σ j)) := by simp
    rw [e]
    exact this.trans (le_of_eq (hw fun k => β' (σ.symm k)).symm)

/-- The code multiplies the rows by the square roots of the case weights:
that is the weighted objective. -/
theorem wrss_sqrt {s w : ι → K} (hs : ∀ i, s i ^ 2 = w i) (Z : ι → κ → K) (y : ι → K)
    (β : κ → K) :
    wrss (fun _ => 1) (fun i j => s i * Z i j) (fun i => s i * y i) β = wrss w Z y β := by
  unfold wrss resid fit
  refine sum_congr rfl fun i _ => ?_
  have : ∑ j, s i * Z i j * β j = s i * ∑ j, Z i j * β j := by
    rw [mul_sum]; exact sum_congr rfl fun j _ => by ring
  rw [this, ← hs i]; ring

/-! ### Normalisation -/

/-- Divide by the sum: `wa / sum(wa)`. -/
def normalize (β : κ → K) : κ → K := fun j => β j / ∑ k, β k

/-- Equal weights over a set of learners (the alive ones). -/
def equalW (A : Finset κ) : κ → K := fun j => if j ∈ A then 1 / (A.card : K) else 0

/-- The weights of `ensemble = "stack"` from the NNLS solution `β` on the
alive learners `A` (`β` is zero elsewhere): normalised, or equal weights when
the solution is all zero. -/
def stackW (A : Finset κ) (β : κ → K) : κ → K :=
  if ∑ k, β k ≤ 0 then equalW A else normalize β

theorem normalize_nonNeg {β : κ → K} (h : NonNeg β) : NonNeg (normalize β) :=
  fun j => div_nonneg (h j) (sum_nonneg fun k _ => h k)

theorem normalize_sum {β : κ → K} (h : ∑ k, β k ≠ 0) : ∑ j, normalize β j = 1 := by
  unfold normalize; rw [← sum_div, div_self h]

theorem equalW_nonNeg (A : Finset κ) : NonNeg (equalW A : κ → K) := fun j => by
  unfold equalW; split_ifs
  · positivity
  · exact le_rfl

theorem equalW_sum {A : Finset κ} (hA : A.Nonempty) : ∑ j, (equalW A : κ → K) j = 1 := by
  unfold equalW
  rw [sum_ite_mem, univ_inter, sum_const, nsmul_eq_mul]
  have : (A.card : K) ≠ 0 := Nat.cast_ne_zero.mpr hA.card_ne_zero
  field_simp

/-- **The stacking weights are non-negative and add up to one.** -/
theorem stackW_nonNeg (A : Finset κ) {β : κ → K} (h : NonNeg β) : NonNeg (stackW A β) := by
  unfold stackW; split_ifs
  · exact equalW_nonNeg A
  · exact normalize_nonNeg h

theorem stackW_sum {A : Finset κ} (hA : A.Nonempty) (β : κ → K) :
    ∑ j, stackW A β j = 1 := by
  unfold stackW; split_ifs with h
  · exact equalW_sum hA
  · exact normalize_sum (fun h0 => h h0.le)

/-- **What the normalised weights solve**: they are the non-negative
least-squares solution for the response divided by the sum `s` of the raw
weights, not for the response itself. -/
theorem normalize_isNNLS {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} (h : IsNNLS w Z y β) :
    IsNNLS w Z (fun i => y i / ∑ k, β k) (normalize β) := by
  have hs : 0 ≤ (∑ k, β k)⁻¹ := inv_nonneg.mpr (sum_nonneg fun k _ => h.1 k)
  have := isNNLS_smul hw h hs
  have e1 : (fun i => (∑ k, β k)⁻¹ * y i) = fun i => y i / ∑ k, β k := by
    funext i; rw [div_eq_inv_mul]
  have e2 : (fun k => (∑ k, β k)⁻¹ * β k) = normalize β := by
    funext k; unfold normalize; rw [div_eq_inv_mul]
  rwa [e1, e2] at this

/-- When the raw weights already add up to one, normalisation changes
nothing, and the guarantees of `nnls_le_single` hold for the weights used. -/
theorem normalize_of_sum_one {β : κ → K} (h : ∑ k, β k = 1) : normalize β = β := by
  funext j; unfold normalize; rw [h, div_one]

/-! ### Convex combinations -/

/-- A weighted average with non-negative weights lies between the smallest
and the largest of the values averaged. -/
theorem wavg_mem {s : Finset κ} {v a : κ → K} (hv : ∀ j ∈ s, 0 ≤ v j)
    (hpos : 0 < ∑ j ∈ s, v j) {lo hi : K} (ha : ∀ j ∈ s, lo ≤ a j ∧ a j ≤ hi) :
    lo ≤ ∑ j ∈ s, a j * (v j / ∑ k ∈ s, v k) ∧ ∑ j ∈ s, a j * (v j / ∑ k ∈ s, v k) ≤ hi := by
  have hone : ∑ j ∈ s, v j / ∑ k ∈ s, v k = 1 := by rw [← sum_div, div_self hpos.ne']
  have hnn : ∀ j ∈ s, 0 ≤ v j / ∑ k ∈ s, v k := fun j hj => div_nonneg (hv j hj) hpos.le
  constructor
  · calc lo = ∑ j ∈ s, lo * (v j / ∑ k ∈ s, v k) := by rw [← mul_sum, hone, mul_one]
      _ ≤ _ := sum_le_sum fun j hj => mul_le_mul_of_nonneg_right (ha j hj).1 (hnn j hj)
  · calc _ ≤ ∑ j ∈ s, hi * (v j / ∑ k ∈ s, v k) :=
          sum_le_sum fun j hj => mul_le_mul_of_nonneg_right (ha j hj).2 (hnn j hj)
      _ = hi := by rw [← mul_sum, hone, mul_one]

/-- **An ensemble with non-negative weights adding up to one predicts
between the smallest and the largest base prediction**; so probabilities
stay probabilities. -/
theorem fit_mem {v : κ → K} (hv : NonNeg v) (h1 : ∑ j, v j = 1) {a : κ → K} {lo hi : K}
    (ha : ∀ j, lo ≤ a j ∧ a j ≤ hi) :
    lo ≤ ∑ j, a j * v j ∧ ∑ j, a j * v j ≤ hi := by
  have := wavg_mem (s := univ) (v := v) (a := a) (fun j _ => hv j) (by rw [h1]; exact one_pos)
    (fun j _ => ha j)
  simpa [h1] using this

/-- The learners used for a row by `.meep_apply_weights()`: those with a
prediction (not `NA`) and a positive weight. -/
def used (row : κ → Option K) (v : κ → K) : Finset κ :=
  univ.filter fun j => (row j).isSome ∧ 0 < v j

/-- `.meep_apply_weights()` for one row of the out-of-fold matrix: the
weights are renormalised over the learners used; `none` (`NA`) when there is
none. -/
def applyW (row : κ → Option K) (v : κ → K) : Option K :=
  if (used row v).Nonempty then
    some (∑ j ∈ used row v, (row j).getD 0 * (v j / ∑ k ∈ used row v, v k))
  else none

/-- With every prediction present and non-negative weights adding up to one,
the ensemble prediction is the plain combination `Σ j, z j * v j`. -/
theorem applyW_full {v : κ → K} (hv : NonNeg v) (h1 : ∑ j, v j = 1) (z : κ → K) :
    applyW (fun j => some (z j)) v = some (∑ j, z j * v j) := by
  have hu : used (fun j => some (z j)) v = univ.filter fun j => 0 < v j := by
    unfold used; simp
  have hsum : ∀ f : κ → K, (∀ j, v j = 0 → f j = 0) →
      ∑ j ∈ univ.filter (fun j => 0 < v j), f j = ∑ j, f j := by
    intro f hf
    rw [sum_filter]
    exact sum_congr rfl fun j _ => by
      split_ifs with h
      · rfl
      · exact (hf j (le_antisymm (not_lt.mp h) (hv j))).symm
  have hS : ∑ k ∈ univ.filter (fun j => 0 < v j), v k = 1 := by
    rw [hsum v (fun j h => h), h1]
  have hne : (univ.filter fun j => 0 < v j).Nonempty := by
    by_contra h
    rw [not_nonempty_iff_eq_empty] at h
    rw [h, sum_empty] at hS
    exact zero_ne_one hS
  unfold applyW
  rw [hu, hS]
  simp only [hne, ite_true]
  simp only [Option.getD_some, div_one]
  rw [hsum (fun j => z j * v j) (fun j h => by simp [h])]

/-- **Every ensemble prediction lies between the smallest and the largest
base prediction used for it**, whatever is missing. -/
theorem applyW_mem {row : κ → Option K} {v : κ → K} {p lo hi : K}
    (h : applyW row v = some p) (hrow : ∀ j a, row j = some a → lo ≤ a ∧ a ≤ hi) :
    lo ≤ p ∧ p ≤ hi := by
  unfold applyW at h
  split_ifs at h with hne
  have hp := Option.some.inj h
  rw [← hp]
  have hvpos : ∀ j ∈ used row v, 0 < v j := fun j hj => (mem_filter.mp hj).2.2
  refine wavg_mem (fun j hj => (hvpos j hj).le) (sum_pos hvpos hne) (fun j hj => ?_)
  have hsome := (mem_filter.mp hj).2.1
  obtain ⟨a, ha⟩ := Option.isSome_iff_exists.mp hsome
  rw [ha]; exact hrow j a ha

/-! ### `ensemble = "average"` and `"best"` -/

/-- `ensemble = "average"`: equal weights over the alive learners. -/
def averageW (A : Finset κ) : κ → K := equalW A

/-- `ensemble = "best"` picks the first learner with the smallest
out-of-fold loss (`which.min`); a learner without any prediction has loss
`⊤`. -/
def IsBest [LinearOrder κ] (perf : κ → WithTop K) (j : κ) : Prop :=
  (∀ k, perf j ≤ perf k) ∧ ∀ k, k < j → perf j < perf k

/-- All weight on one learner. -/
def bestW (j : κ) : κ → K := Pi.single j 1

theorem isBest_unique [LinearOrder κ] {perf : κ → WithTop K} {j k : κ}
    (hj : IsBest perf j) (hk : IsBest perf k) : j = k := by
  rcases lt_trichotomy j k with h | h | h
  · exact absurd (hk.2 j h) (not_lt.mpr (hj.1 k))
  · exact h
  · exact absurd (hj.2 k h) (not_lt.mpr (hk.1 j))

theorem isBest_exists [LinearOrder κ] [Nonempty κ] (perf : κ → WithTop K) :
    ∃ j, IsBest perf j := by
  obtain ⟨m, -, hm⟩ := exists_min_image univ perf univ_nonempty
  set S := univ.filter fun k => perf k = perf m with hS
  have hne : S.Nonempty := ⟨m, by simp [hS]⟩
  refine ⟨S.min' hne, ?_, ?_⟩
  · have h1 : perf (S.min' hne) = perf m := (mem_filter.mp (S.min'_mem hne)).2
    intro k; rw [h1]; exact hm k (mem_univ k)
  · intro k hk
    have h1 : perf (S.min' hne) = perf m := (mem_filter.mp (S.min'_mem hne)).2
    rw [h1]
    refine lt_of_le_of_ne (hm k (mem_univ k)) fun he => ?_
    have : k ∈ S := by simp [hS, he]
    exact absurd (S.min'_le k this) (not_le.mpr hk)

theorem bestW_nonNeg (j : κ) : NonNeg (bestW j : κ → K) := fun k => by
  unfold bestW
  by_cases hk : k = j
  · subst hk; simp
  · simp [Pi.single_eq_of_ne hk]

theorem bestW_sum (j : κ) : ∑ k, (bestW j : κ → K) k = 1 := by
  unfold bestW; simp

/-! ### The loss reported per learner -/

/-- `.meep_loss()` for a gaussian nuisance: the weighted mean squared error. -/
def mse (w y p : ι → K) : K := (∑ i, w i * (y i - p i) ^ 2) / ∑ i, w i

/-- The loss of learner `j` is the stacking objective at the unit vector
divided by the total weight. -/
theorem mse_eq_wrss (w : ι → K) (Z : ι → κ → K) (y : ι → K) (j : κ) :
    mse w y (fun i => Z i j) = wrss w Z y (Pi.single j 1) / ∑ i, w i := by
  unfold mse wrss resid; simp only [fit_single]

/-- So with positive total weight the unnormalised stack has a mean squared
out-of-fold error no larger than the best learner's. -/
theorem nnls_mse_le {w : ι → K} (hw : 0 < ∑ i, w i) {Z : ι → κ → K} {y : ι → K}
    {β : κ → K} (h : IsNNLS w Z y β) (j : κ) :
    mse w y (fun i => fit Z β i) ≤ mse w y (fun i => Z i j) := by
  unfold mse
  exact div_le_div_of_nonneg_right (nnls_le_single h j) hw.le

end RR.Meep
