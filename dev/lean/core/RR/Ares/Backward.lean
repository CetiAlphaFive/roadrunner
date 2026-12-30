import RR.Ols.Basic
import RR.Ares.Forward

/-!
# The backward pass of `ares()`: deleting terms and GCV

After the forward pass, `mars_fit_cpp` removes one term at a time, never the
intercept: at each size it removes the term whose removal raises the residual
sum of squares least (the first such term on a tie), records the residual sum
of squares and the GCV of every size, and returns the size with the smallest
GCV among the sizes of at most `nprune` terms; on a tie the larger model wins,
because sizes are visited from large to small and only a strictly smaller GCV
replaces the current best. One case comes first (`pickSizeTol`): sizes whose
residual sum of squares is at most a tolerance (in the code `1e-14` times the
total sum of squares, the residual sum of squares of the intercept alone) fit
the response exactly; if there are such sizes within the cap, the smallest of
them is returned, because their GCV values differ by rounding only and the
smallest has the same fit with the fewest terms.

  `GCV = RSS / (n * (1 - C / n)²)`,  `C = m + penalty * (m - 1) / 2`

for `m` terms including the intercept; it counts as infinite when
`1 - C / n ≤ 0` (`gcv` returns `none`).

This file defines these rules (`effParams`, `gcvDen`, `gcvVal`, `gcv`,
`pickSize`, `delIncs`, `backChoice`) and proves

* `del_rss`, `del_rss_dropCol`: the deletion shortcut quoted in the code: if
  `β` is the least-squares fit and `A = (X'WX)⁻¹`, the best fit without column
  `j` has residual sum of squares larger by exactly `β j ² / A j j`, and its
  coefficients are `β - (β j / A j j) A e_j`;
* `inv_diag_pos`: `A j j > 0`, so the shortcut is defined;
* `gcvVal_lt_iff`, `gcvVal_mono_rss`, `gcvVal_drop_lt`: GCV compares models of
  one size by their residual sum of squares, and a term whose removal costs
  nothing is always worth removing;
* `pickSize_spec`: the returned size has the smallest GCV among the sizes
  allowed, and is the first such size visited;
* `pickSizeTol_exact`, `pickSizeTol_rss_le`, `pickSizeTol_gcv_le`,
  `pickSizeTol_eq_pickSize`, `pickSizeTol_neg`: the rule for exactly fitted
  sizes returns a listed size within the cap whose residual sum of squares is
  within the tolerance of that of every size, the last (smallest) such size,
  with a GCV within `tol / (n (1 - C/n)²)` of every other; and where no size
  is fitted exactly it is `pickSize`;
* `argminFirst_le`: the term removed has the smallest increase.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ares

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-! ### GCV -/

/-- The effective number of parameters of a model with `m` terms (intercept
included): `m + penalty * (m - 1) / 2`. -/
def effParams (pen : K) (m : ℕ) : K := m + pen * ((m : K) - 1) / 2

/-- `1 - C / n`. -/
def gcvDen (n : ℕ) (pen : K) (m : ℕ) : K := 1 - effParams pen m / n

/-- `RSS / (n * (1 - C / n)²)`. -/
def gcvVal (n : ℕ) (pen : K) (m : ℕ) (rss : K) : K := rss / (n * gcvDen n pen m ^ 2)

/-- The GCV as the code computes it: `none` stands for infinity. -/
def gcv (n : ℕ) (pen : K) (m : ℕ) (rss : K) : Option K :=
  if 0 < gcvDen n pen m then some (gcvVal n pen m rss) else none

/-- The default penalty: 2 for an additive model, 3 with interactions. -/
def defaultPenalty (degree : ℕ) : K := if 1 < degree then 3 else 2

/-- Strict order on GCV values with `none` as infinity. -/
def optLt : Option K → Option K → Prop
  | some a, some b => a < b
  | some _, none => True
  | none, _ => False

instance : DecidableRel (optLt (K := K)) := fun a b => by
  cases a <;> cases b <;> unfold optLt <;> infer_instance

/-- The largest size that may be returned (`gcv_cap`). -/
def gcvCap (nprune M : ℕ) : ℕ := if 0 < nprune ∧ nprune < M then nprune else M

/-- The size selection: `l` lists (size, GCV) from the full model down to the
intercept; the best starts as (full size, infinity) and is replaced by a size
within the cap with a strictly smaller GCV. -/
def pickSize (cap M : ℕ) (l : List (ℕ × Option K)) : ℕ × Option K :=
  l.foldl (fun best c => if c.1 ≤ cap ∧ optLt c.2 best.2 then c else best) (M, none)

theorem effParams_lt {pen : K} (hpen : -2 < pen) {m m' : ℕ} (h : m < m') :
    effParams pen m < effParams pen m' := by
  unfold effParams
  have h' : (m : K) < m' := by exact_mod_cast h
  nlinarith

/-- More terms, smaller denominator. -/
theorem gcvDen_lt {n : ℕ} (hn : 0 < n) {pen : K} (hpen : -2 < pen) {m m' : ℕ} (h : m < m') :
    gcvDen n pen m' < gcvDen n pen m := by
  unfold gcvDen
  have hn' : (0 : K) < n := by exact_mod_cast hn
  exact sub_lt_sub_left (div_lt_div_of_pos_right (effParams_lt hpen h) hn') _

theorem gcvVal_nonneg (n : ℕ) (pen : K) (m : ℕ) {rss : K} (h : 0 ≤ rss) :
    0 ≤ gcvVal n pen m rss :=
  div_nonneg h (mul_nonneg (Nat.cast_nonneg n) (sq_nonneg _))

theorem gcvVal_pos {n : ℕ} (hn : 0 < n) {pen : K} {m : ℕ} (hd : gcvDen n pen m ≠ 0) {rss : K}
    (h : 0 < rss) : 0 < gcvVal n pen m rss :=
  div_pos h (mul_pos (by exact_mod_cast hn) (by positivity))

/-- For a fixed number of terms GCV is increasing in the residual sum of
squares: the best subset of a size by RSS is the best by GCV. -/
theorem gcvVal_mono_rss {n : ℕ} (hn : 0 < n) {pen : K} {m : ℕ} (hd : gcvDen n pen m ≠ 0)
    {rss rss' : K} : gcvVal n pen m rss < gcvVal n pen m rss' ↔ rss < rss' := by
  have hpos : (0 : K) < n * gcvDen n pen m ^ 2 := mul_pos (by exact_mod_cast hn) (by positivity)
  unfold gcvVal
  exact div_lt_div_iff_of_pos_right hpos

theorem gcvVal_smul (n : ℕ) (pen : K) (m : ℕ) (c rss : K) :
    gcvVal n pen m (c * rss) = c * gcvVal n pen m rss := by
  unfold gcvVal; ring

/-- Comparing two models by GCV, without the division. -/
theorem gcvVal_lt_iff {n : ℕ} (hn : 0 < n) {pen : K} {m m' : ℕ} (hd : gcvDen n pen m ≠ 0)
    (hd' : gcvDen n pen m' ≠ 0) (rss rss' : K) :
    gcvVal n pen m' rss' < gcvVal n pen m rss
      ↔ rss' * gcvDen n pen m ^ 2 < rss * gcvDen n pen m' ^ 2 := by
  have hn' : (0 : K) < n := by exact_mod_cast hn
  have h1 : (0 : K) < gcvDen n pen m ^ 2 := by positivity
  have h2 : (0 : K) < gcvDen n pen m' ^ 2 := by positivity
  unfold gcvVal
  rw [div_lt_div_iff₀ (mul_pos hn' h2) (mul_pos hn' h1)]
  constructor
  · intro h; nlinarith
  · intro h; nlinarith

/-- Removing terms without raising the residual sum of squares lowers GCV. -/
theorem gcvVal_drop_lt {n : ℕ} (hn : 0 < n) {pen : K} (hpen : -2 < pen) {m m' : ℕ}
    (h : m' < m) (hd : 0 < gcvDen n pen m) {rss : K} (hr : 0 < rss) :
    gcvVal n pen m' rss < gcvVal n pen m rss := by
  have hlt := gcvDen_lt hn hpen h
  rw [gcvVal_lt_iff hn hd.ne' (hd.trans hlt).ne']
  have : gcvDen n pen m ^ 2 < gcvDen n pen m' ^ 2 := by nlinarith
  exact mul_lt_mul_of_pos_left this hr

theorem optLt_irrefl (a : Option K) : ¬ optLt a a := by
  cases a <;> simp [optLt]

theorem optLt_trans {a b c : Option K} (h1 : optLt a b) (h2 : optLt b c) : optLt a c := by
  cases a <;> cases b <;> cases c <;> simp only [optLt] at *
  exact lt_trans h1 h2

theorem not_optLt_trans {a b c : Option K} (h1 : ¬ optLt a b) (h2 : ¬ optLt b c) :
    ¬ optLt a c := by
  cases a <;> cases b <;> cases c <;> simp only [optLt, not_true_eq_false, not_false_eq_true] at *
  exact not_lt.mpr (le_trans (not_lt.mp h2) (not_lt.mp h1))

/-- The fold of `pickSize` from any starting value. -/
theorem pickFold_spec (cap : ℕ) (l : List (ℕ × Option K)) (a : ℕ × Option K) :
    let r := l.foldl (fun best c => if c.1 ≤ cap ∧ optLt c.2 best.2 then c else best) a
    ¬ optLt a.2 r.2 ∧ (∀ c ∈ l, c.1 ≤ cap → ¬ optLt c.2 r.2) ∧
      (r = a ∨ ∃ l1 l2, l = l1 ++ r :: l2 ∧ r.1 ≤ cap ∧ optLt r.2 a.2
        ∧ ∀ c ∈ l1, c.1 ≤ cap → optLt r.2 c.2) := by
  induction l generalizing a with
  | nil => exact ⟨optLt_irrefl _, by simp, Or.inl rfl⟩
  | cons c l ih =>
    intro r
    by_cases h : c.1 ≤ cap ∧ optLt c.2 a.2
    · have e : r = l.foldl (fun best c => if c.1 ≤ cap ∧ optLt c.2 best.2 then c else best) c := by
        simp only [r, List.foldl_cons, h, and_self, ↓reduceIte]
      obtain ⟨h1, h2, h3⟩ := ih c
      rw [← e] at h1 h2 h3
      refine ⟨fun h' => h1 (optLt_trans h.2 h'), ?_, Or.inr ?_⟩
      · intro x hx hcap
        rcases List.mem_cons.mp hx with rfl | hx
        · exact h1
        · exact h2 x hx hcap
      · rcases h3 with h3 | ⟨l1, l2, hl, hcap, hrc, hall⟩
        · exact ⟨[], l, by rw [h3]; rfl, by rw [h3]; exact h.1, by rw [h3]; exact h.2, by simp⟩
        · refine ⟨c :: l1, l2, by rw [List.cons_append, ← hl], hcap, optLt_trans hrc h.2, ?_⟩
          intro x hx hxc
          rcases List.mem_cons.mp hx with rfl | hx
          · exact hrc
          · exact hall x hx hxc
    · have e : r = l.foldl (fun best c => if c.1 ≤ cap ∧ optLt c.2 best.2 then c else best) a := by
        simp only [r, List.foldl_cons, h, ↓reduceIte]
      obtain ⟨h1, h2, h3⟩ := ih a
      rw [← e] at h1 h2 h3
      refine ⟨h1, ?_, ?_⟩
      · intro x hx hcap
        rcases List.mem_cons.mp hx with rfl | hx
        · exact not_optLt_trans (fun h' => h ⟨hcap, h'⟩) h1
        · exact h2 x hx hcap
      · rcases h3 with h3 | ⟨l1, l2, hl, hcap, hra, hall⟩
        · exact Or.inl h3
        · refine Or.inr ⟨c :: l1, l2, by rw [List.cons_append, ← hl], hcap, hra, ?_⟩
          intro x hx hxc
          rcases List.mem_cons.mp hx with rfl | hx
          · by_contra hn
            exact not_optLt_trans hn (fun h' => h ⟨hxc, h'⟩) hra
          · exact hall x hx hxc

/-- The size returned has the smallest GCV among the listed sizes within the
cap; it is the starting value (no size within the cap has a finite GCV) or a
listed size within the cap that is strictly better than every earlier listed
size within the cap, so the larger model wins a tie. -/
theorem pickSize_spec (cap M : ℕ) (l : List (ℕ × Option K)) :
    (∀ c ∈ l, c.1 ≤ cap → ¬ optLt c.2 (pickSize cap M l).2) ∧
      (pickSize cap M l = (M, none) ∨ ∃ l1 l2, l = l1 ++ pickSize cap M l :: l2
        ∧ (pickSize cap M l).1 ≤ cap ∧ ∀ c ∈ l1, c.1 ≤ cap → optLt (pickSize cap M l).2 c.2) := by
  obtain ⟨_, h2, h3⟩ := pickFold_spec cap l (M, none)
  refine ⟨h2, ?_⟩
  rcases h3 with h3 | ⟨l1, l2, hl, hcap, _, hall⟩
  · exact Or.inl h3
  · exact Or.inr ⟨l1, l2, hl, hcap, hall⟩

/-! ### Exactly fitted sizes -/

/-- A size that may be returned and fits the response exactly: within the
cap, with a finite GCV, and a residual sum of squares of at most `tol`. -/
def isExact (n : ℕ) (pen tol : K) (cap : ℕ) (c : ℕ × K) : Bool :=
  decide (c.1 ≤ cap ∧ 0 < gcvDen n pen c.1 ∧ c.2 ≤ tol)

/-- The size selection of the code. `l` lists (size, residual sum of squares)
from the full model down to the intercept. If some size is fitted exactly
(`isExact`), the last such size listed, which is the smallest; otherwise the
size with the smallest GCV (`pickSize`). -/
def pickSizeTol (n : ℕ) (pen tol : K) (cap M : ℕ) (l : List (ℕ × K)) : ℕ × Option K :=
  match l.reverse.find? (isExact n pen tol cap) with
  | some c => (c.1, gcv n pen c.1 c.2)
  | none => pickSize cap M (l.map fun c => (c.1, gcv n pen c.1 c.2))

/-- The exact-fit case: the size returned is listed, within the cap, has a
finite GCV and a residual sum of squares of at most `tol`, and no size listed
after it (no smaller size) is fitted exactly. -/
theorem pickSizeTol_exact {n : ℕ} {pen tol : K} {cap M : ℕ} {l : List (ℕ × K)} {c : ℕ × K}
    (h : l.reverse.find? (isExact n pen tol cap) = some c) :
    pickSizeTol n pen tol cap M l = (c.1, some (gcvVal n pen c.1 c.2)) ∧
      c.1 ≤ cap ∧ 0 < gcvDen n pen c.1 ∧ c.2 ≤ tol ∧
      ∃ l1 l2, l = l1 ++ c :: l2 ∧ ∀ x ∈ l2, isExact n pen tol cap x = false := by
  obtain ⟨hc, as, bs, hl, has⟩ := List.find?_eq_some_iff_append.mp h
  have hc' : c.1 ≤ cap ∧ 0 < gcvDen n pen c.1 ∧ c.2 ≤ tol := by
    simpa [isExact] using hc
  refine ⟨?_, hc'.1, hc'.2.1, hc'.2.2, bs.reverse, as.reverse, ?_, ?_⟩
  · unfold pickSizeTol; rw [h]; simp only [gcv, hc'.2.1, ↓reduceIte]
  · have := congrArg List.reverse hl
    simpa using this
  · intro x hx
    have := has x (List.mem_reverse.mp hx)
    simpa using this

/-- Whenever some listed size is fitted exactly, the rule is in that case. -/
theorem pickSizeTol_exists {n : ℕ} {pen tol : K} {cap : ℕ} {l : List (ℕ × K)} {x : ℕ × K}
    (hx : x ∈ l) (he : isExact n pen tol cap x = true) :
    ∃ c, l.reverse.find? (isExact n pen tol cap) = some c := by
  cases h : l.reverse.find? (isExact n pen tol cap) with
  | some c => exact ⟨c, rfl⟩
  | none =>
    have := List.find?_eq_none.mp h x (List.mem_reverse.mpr hx)
    exact absurd he this

/-- In the exact-fit case the size returned fits as well as any size, up to
the tolerance: its residual sum of squares exceeds no other by more than
`tol` (residual sums of squares are not negative). -/
theorem pickSizeTol_rss_le {n : ℕ} {pen tol : K} {cap : ℕ} {l : List (ℕ × K)} {c : ℕ × K}
    (h : l.reverse.find? (isExact n pen tol cap) = some c) (hl : ∀ x ∈ l, 0 ≤ x.2) :
    ∀ x ∈ l, c.2 ≤ x.2 + tol := by
  intro x hx
  obtain ⟨_, _, _, hc, _⟩ := pickSizeTol_exact (M := 0) h
  linarith [hl x hx]

/-- In the exact-fit case the GCV of the size returned exceeds that of no
other size by more than `tol / (n (1 - C/n)²)`: nothing measurable is given
up by returning the smallest exactly fitted size. -/
theorem pickSizeTol_gcv_le {n : ℕ} {pen tol : K} {cap : ℕ} {l : List (ℕ × K)} {c : ℕ × K}
    (h : l.reverse.find? (isExact n pen tol cap) = some c) (hl : ∀ x ∈ l, 0 ≤ x.2) :
    ∀ x ∈ l, gcvVal n pen c.1 c.2 ≤ gcvVal n pen x.1 x.2 + tol / (n * gcvDen n pen c.1 ^ 2) := by
  intro x hx
  obtain ⟨_, _, hd, hc, _⟩ := pickSizeTol_exact (M := 0) h
  have h1 : gcvVal n pen c.1 c.2 ≤ tol / (n * gcvDen n pen c.1 ^ 2) := by
    unfold gcvVal
    exact div_le_div_of_nonneg_right hc (mul_nonneg (Nat.cast_nonneg n) (sq_nonneg _))
  linarith [gcvVal_nonneg n pen x.1 (hl x hx)]

/-- Where no size within the cap with a finite GCV has a residual sum of
squares within the tolerance, the rule is the GCV rule `pickSize`: nothing
changes for a response that is not fitted exactly. -/
theorem pickSizeTol_eq_pickSize {n : ℕ} {pen tol : K} {cap M : ℕ} {l : List (ℕ × K)}
    (h : ∀ x ∈ l, x.1 ≤ cap → 0 < gcvDen n pen x.1 → tol < x.2) :
    pickSizeTol n pen tol cap M l
      = pickSize cap M (l.map fun c => (c.1, gcv n pen c.1 c.2)) := by
  have hn : l.reverse.find? (isExact n pen tol cap) = none := by
    rw [List.find?_eq_none]
    intro x hx
    have hx' := List.mem_reverse.mp hx
    simp only [isExact, decide_eq_true_eq, not_and, not_le]
    exact fun h1 h2 => h x hx' h1 h2
  unfold pickSizeTol; rw [hn]

/-- In particular with a negative tolerance, residual sums of squares being
non-negative. (With tolerance 0 the two rules differ exactly when several
sizes have residual sum of squares 0, hence GCV 0: `pickSize` returns the
largest of them, `pickSizeTol` the smallest.) -/
theorem pickSizeTol_neg {n : ℕ} {pen tol : K} {cap M : ℕ} {l : List (ℕ × K)} (ht : tol < 0)
    (hl : ∀ x ∈ l, 0 ≤ x.2) :
    pickSizeTol n pen tol cap M l
      = pickSize cap M (l.map fun c => (c.1, gcv n pen c.1 c.2)) :=
  pickSizeTol_eq_pickSize fun x hx _ _ => lt_of_lt_of_le ht (hl x hx)

/-! ### Which term to remove -/

/-- The position and value of the first smallest entry of a list. -/
def argminFirst (l : List K) : Option (ℕ × K) :=
  firstBest (fun a b : ℕ × K => a.2 < b.2) ((List.range l.length).map fun i => (i, l.getD i 0))

theorem argminFirst_le {l : List K} {b : ℕ × K} (h : argminFirst l = some b) :
    ∀ x ∈ l, b.2 ≤ x := by
  intro x hx
  obtain ⟨i, hi, rfl⟩ := List.getElem_of_mem hx
  have hm : (i, l.getD i 0) ∈ (List.range l.length).map fun i => (i, l.getD i 0) :=
    List.mem_map.mpr ⟨i, List.mem_range.mpr hi, rfl⟩
  have := firstBest_best (lt := fun a b : ℕ × K => a.2 < b.2) (fun a => lt_irrefl _)
    (fun a b c => lt_trans) (fun a b c h1 h2 => not_lt.mpr (le_trans (not_lt.mp h2) (not_lt.mp h1)))
    h _ hm
  simp only [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi, Option.getD_some] at this
  exact not_lt.mp this

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The increase in the residual sum of squares from deleting term `j`, by the
shortcut `β j ² / A j j` with `A = (X'WX)⁻¹`. -/
def delInc (A : Matrix κ κ K) (β : κ → K) (j : κ) : K := β j ^ 2 / A j j

/-- The increases for terms `1, …, m - 1` (the intercept is term 0 and is
never removed). -/
def delIncs {m : ℕ} (A : Matrix (Fin m) (Fin m) K) (β : Fin m → K) : List K :=
  (List.finRange m).tail.map (delInc A β)

/-- The position (from 0, the intercept) of the term the backward step
removes: the first with the smallest increase. -/
def backChoice {m : ℕ} (A : Matrix (Fin m) (Fin m) K) (β : Fin m → K) : Option ℕ :=
  (argminFirst (delIncs A β)).map fun b => b.1 + 1

/-- The design matrix of terms given as a vector. -/
def designF {n p m : ℕ} (X : Fin n → Fin p → K) (ts : Fin m → Term (Fin p) K) :
    Fin n → Fin m → K := fun i j => (ts j).eval (X i)

/-! ### The deletion shortcut -/

/-- `Σ w (Xu)(Xv) = v · (X'WX) u`. -/
theorem bilin (w : ι → K) (X : ι → κ → K) (u v : κ → K) :
    ∑ i, w i * Ols.fit X u i * Ols.fit X v i = ∑ k, v k * (Ols.gram w X *ᵥ u) k := by
  have h := Ols.cross w X (0 : ι → K) u v
  rw [Ols.score_eq] at h
  have hx : Ols.xty w X (0 : ι → K) = 0 := by funext j; simp [Ols.xty]
  have hr : ∀ i, Ols.resid X (0 : ι → K) u i = - Ols.fit X u i := by intro i; simp [Ols.resid]
  simp only [hx, hr, zero_sub, Pi.neg_apply, mul_neg, neg_mul, sum_neg_distrib, neg_inj] at h
  exact h

/-- With the scores zero, the objective at `b` exceeds the minimum by the
weighted sum of squares of the change in fitted values. -/
theorem wrss_normal {w : ι → K} {X : ι → κ → K} {y : ι → K} {β : κ → K}
    (hβ : Ols.Normal w X y β) (b : κ → K) :
    Ols.wrss w X y b = Ols.wrss w X y β + ∑ i, w i * Ols.fit X (b - β) i ^ 2 := by
  rw [Ols.wrss_diff w X y β b]
  have : ∑ j, (b - β) j * Ols.score w X y β j = 0 :=
    sum_eq_zero fun j _ => by rw [hβ j, mul_zero]
  rw [this]; ring

variable [DecidableEq κ]

theorem ip_fit_invCol {w : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : Ols.gram w X * A = 1) (j : κ) (d : κ → K) :
    ∑ i, w i * Ols.fit X (fun k => A k j) i * Ols.fit X d i = d j := by
  rw [bilin]
  have hG : Ols.gram w X *ᵥ (fun k => A k j) = Pi.single j 1 := by
    funext k
    show ∑ l, Ols.gram w X k l * A l j = _
    rw [← Matrix.mul_apply, hA, Matrix.one_apply, Pi.single_apply]
  rw [hG]
  simp [Pi.single_apply]

/-- The diagonal of `(X'WX)⁻¹` is positive. -/
theorem inv_diag_pos {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : Ols.gram w X * A = 1) (j : κ) : 0 < A j j := by
  have h1 := ip_fit_invCol hA j (fun k => A k j)
  have h0 : ∀ i ∈ univ, 0 ≤ w i * Ols.fit X (fun k => A k j) i * Ols.fit X (fun k => A k j) i :=
    fun i _ => by rw [mul_assoc]; exact mul_nonneg (hw i).le (mul_self_nonneg _)
  have hnn : 0 ≤ A j j := h1 ▸ sum_nonneg h0
  refine lt_of_le_of_ne hnn fun hz => ?_
  have hfit : ∀ i, Ols.fit X (fun k => A k j) i = 0 := fun i => by
    have := (sum_eq_zero_iff_of_nonneg h0).mp (h1.trans hz.symm) i (mem_univ i)
    rw [mul_assoc] at this
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h (hw i).ne'
    · exact mul_self_eq_zero.mp h
  have h2 := ip_fit_invCol hA j (Pi.single j (1 : K))
  rw [sum_eq_zero fun i _ => by rw [hfit i]; ring] at h2
  simp at h2

/-- The deletion shortcut. Let `β` solve the normal equations and
`A = (X'WX)⁻¹`. Among coefficient vectors with a zero in position `j`, the
residual sum of squares is at least that of `β` plus `β j ² / A j j`, and
`β - (β j / A j j) A e_j` attains this. -/
theorem del_rss {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : Ols.gram w X * A = 1) {y : ι → K} {β : κ → K} (hβ : Ols.Normal w X y β) (j : κ)
    (hj : A j j ≠ 0) :
    (∀ b : κ → K, b j = 0 → Ols.wrss w X y β + delInc A β j ≤ Ols.wrss w X y b) ∧
      (β - (β j / A j j) • fun k => A k j) j = 0 ∧
      Ols.wrss w X y (β - (β j / A j j) • fun k => A k j)
        = Ols.wrss w X y β + delInc A β j := by
  have haa := ip_fit_invCol hA j (fun k => A k j)
  refine ⟨fun b hb => ?_, ?_, ?_⟩
  · rw [wrss_normal hβ b]
    have hd := ip_fit_invCol hA j (b - β)
    simp only [Pi.sub_apply, hb, zero_sub] at hd
    have hsq : 0 ≤ ∑ i, w i * (Ols.fit X (b - β) i
        + β j / A j j * Ols.fit X (fun k => A k j) i) ^ 2 :=
      sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
    have hexp : ∑ i, w i * (Ols.fit X (b - β) i + β j / A j j * Ols.fit X (fun k => A k j) i) ^ 2
        = ∑ i, w i * Ols.fit X (b - β) i ^ 2
          + 2 * (β j / A j j) * ∑ i, w i * Ols.fit X (fun k => A k j) i * Ols.fit X (b - β) i
          + (β j / A j j) ^ 2
            * ∑ i, w i * Ols.fit X (fun k => A k j) i * Ols.fit X (fun k => A k j) i := by
      rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]
      exact sum_congr rfl fun i _ => by ring
    rw [hexp, hd, haa] at hsq
    have e : ∑ i, w i * Ols.fit X (b - β) i ^ 2 + 2 * (β j / A j j) * -β j
        + (β j / A j j) ^ 2 * A j j = ∑ i, w i * Ols.fit X (b - β) i ^ 2 - delInc A β j := by
      unfold delInc; field_simp; ring
    rw [e] at hsq
    linarith
  · simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    field_simp; ring
  · rw [wrss_normal hβ]
    congr 1
    have hf : ∀ i, Ols.fit X (β - (β j / A j j) • (fun k => A k j) - β) i
        = -(β j / A j j) * Ols.fit X (fun k => A k j) i := fun i => by
      rw [show β - (β j / A j j) • (fun k => A k j) - β = (-(β j / A j j)) • fun k => A k j by
        funext k; simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring]
      exact Ols.fit_smul _ _ _ _
    calc ∑ i, w i * Ols.fit X (β - (β j / A j j) • (fun k => A k j) - β) i ^ 2
        = (β j / A j j) ^ 2
          * ∑ i, w i * Ols.fit X (fun k => A k j) i * Ols.fit X (fun k => A k j) i := by
          rw [mul_sum]; exact sum_congr rfl fun i _ => by rw [hf i]; ring
      _ = delInc A β j := by rw [haa]; unfold delInc; field_simp

/-- The design without column `j`. -/
def dropCol (X : ι → κ → K) (j : κ) : ι → {k : κ // k ≠ j} → K := fun i k => X i k

theorem fit_dropCol (X : ι → κ → K) (j : κ) {b : κ → K} (hb : b j = 0) (i : ι) :
    Ols.fit X b i = Ols.fit (dropCol X j) (fun k => b k) i := by
  unfold Ols.fit dropCol
  rw [← Fintype.sum_subtype_add_sum_subtype (fun k => k ≠ j) (fun k => X i k * b k)]
  have : ∑ k : {k : κ // ¬ k ≠ j}, X i k * b k = 0 :=
    Fintype.sum_eq_zero _ fun k => by rw [not_not.mp k.2, hb, mul_zero]
  rw [this, add_zero]

theorem wrss_dropCol (w : ι → K) (X : ι → κ → K) (y : ι → K) (j : κ) {b : κ → K} (hb : b j = 0) :
    Ols.wrss w X y b = Ols.wrss w (dropCol X j) y (fun k => b k) := by
  unfold Ols.wrss Ols.resid
  exact sum_congr rfl fun i _ => by rw [fit_dropCol X j hb]

/-- The least-squares fit on the design without column `j` has residual sum of
squares `RSS + β j ² / A j j`: the backward pass can rank the deletions
without refitting. -/
theorem del_rss_dropCol {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : Ols.gram w X * A = 1) {y : ι → K} {β : κ → K} (hβ : Ols.Normal w X y β) (j : κ)
    (hj : A j j ≠ 0) {β' : {k : κ // k ≠ j} → K} (h' : Ols.IsOLS w (dropCol X j) y β') :
    Ols.wrss w (dropCol X j) y β' = Ols.wrss w X y β + delInc A β j := by
  obtain ⟨h1, h2, h3⟩ := del_rss hw hA hβ j hj
  apply le_antisymm
  · rw [← h3, wrss_dropCol w X y j h2]
    exact h' _
  · let b : κ → K := fun k => if h : k ≠ j then β' ⟨k, h⟩ else 0
    have hb : b j = 0 := by simp [b]
    have := h1 b hb
    rw [wrss_dropCol w X y j hb] at this
    have e : (fun k : {k : κ // k ≠ j} => b k.1) = β' := by
      funext k; simp [b, k.2]
    rwa [e] at this

/-- Removing any term cannot lower the residual sum of squares. -/
theorem delInc_nonneg {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : Ols.gram w X * A = 1) (β : κ → K) (j : κ) : 0 ≤ delInc A β j :=
  div_nonneg (sq_nonneg _) (inv_diag_pos hw hA j).le

end RR.Ares
