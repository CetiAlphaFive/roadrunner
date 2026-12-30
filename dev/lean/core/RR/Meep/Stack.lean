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
