import RR.Ares.Project

/-!
# The forward pass of `ares()`

The forward pass of `mars_fit_cpp` (src/ares.cpp), written as functions that
can be run on the rationals. A model state is the list of terms, an orthogonal
basis `Q` of their columns and the residual `r`. One step (`step`):

1. For every term already in the model whose degree is below `degree` (a
   "parent") and every predictor it does not use, list the candidate knots
   (`knots`): the rows where the parent is non-zero, sorted by the predictor;
   positions at least `endspan` from either end; consecutive knots at least
   `minspan` positions apart and at different values; the largest value only
   if there is no other knot. `endspan` is multiplied by `adjust.endspan` when
   the parent is not the intercept.
2. Score every (parent, predictor, knot) by the drop in the residual sum of
   squares from adding both hinges times the parent (`scanGain`).
3. Choose a candidate in two stages (`bandBest`, `pairWinners`). Within each
   (parent, predictor): the smallest knot whose score is within `knotTol` of
   the largest score of that pair. Among these winners: of those whose score
   is within `tieTol` of the largest, the one with the lower predictor index,
   then the smaller knot, then the earlier parent (`prefer`). "Within `tol` of
   the largest `M`" is `M - tol * |M| ≤ score` (`tieFloor`). With both
   tolerances 0, or whenever scores are either equal or further apart than
   the tolerances, this is the candidate with the largest score, ties by the
   same order (`better`, `firstBest`; `twoStage_eq_flat`). The tolerances are
   there because the code computes in floating point, where scores that are
   equal in exact arithmetic differ in their last digits. Stop if the chosen
   score is not positive, or is at most `exactTol` times the starting residual
   sum of squares.
4. With `auto.linpreds`, if the knot is the first or last candidate knot of
   its (parent, predictor) and the single column `parent * x` gains something
   and the pair is not clearly better (`useLinear`), add that linear term;
   otherwise add the two hinge terms. A column that lies in the span of the
   model is not added (`State.append`).
5. Stop if nothing was added, or if the residual sum of squares fell by less
   than `thresh` times the starting one (the step's terms are kept).

Before any of this the step stops if the residual sum of squares is at most
`exactTol` times the starting one: the response is fitted exactly and nothing
is left to explain. `stepRaw` is the step without the two `exactTol` tests.
In exact arithmetic they add nothing when `exactTol = 0` (`step_eq_stepRaw`,
`stepRaw_of_rss_zero`); they are there because in floating point a residual
sum of squares that is zero comes out as rounding error, of which a candidate
can remove a part (`step_exact`, `step_some`).

`forward` repeats the step while the model has fewer than `nk - 1` terms.

Not modelled: the Fast-MARS cache (`fast.k`), which rescores only some of the
candidates in a step. The functions here are the search with every candidate
rescored, which is what the code does for `fast.k = 0` and whenever at most
`fast.k` candidates are stale. The automatic `minspan` and `endspan` (formulas
with logarithms) are inputs here.

Proved here: `firstBest_mem`, `firstBest_best`, `firstBest_first` (the selection
rule returns a best candidate, the first among equals); `better` is a strict
total preference (`better_trans`, `not_better_trans`, `not_better_red`);
the rule with a tie band is well defined (`bandBest_isSome`, `bandBest_mem`),
does not depend on the order in which the candidates are listed
(`bandBest_eq_some_iff`, `bandBest_perm`), returns a score within the band of
the largest (`bandBest_floor`), is the exact rule when scores are equal or
separated by more than the band (`bandBest_eq_firstBest`, `twoStage_eq_flat`),
and the candidate a step chooses lowers the residual sum of squares by at
least `(1 - tieTol) (1 - knotTol)` times what any other candidate would
(`twoStage_red`, `chosen_rss`);
`knots_subset` (a knot is a data value); and `State.Valid` is kept by every
step (`init_valid`, `append_valid`, `step_valid`, `forward_valid`): `Q` stays
orthogonal, spans the columns of the terms, and `r` is the least-squares
residual, so by `Valid.exists_isOLS` the residual sum of squares the forward
pass tracks is the minimum over all coefficients of the current terms, and by
`Valid.scanGain_eq_rss` every candidate's score is the true drop in that
minimum.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ares

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-! ### The selection rule -/

/-- Walk the list and replace the current best only by a strictly better
element. -/
def foldBest {α : Type*} (lt : α → α → Prop) [DecidableRel lt] (a : α) (l : List α) : α :=
  l.foldl (fun b c => if lt c b then c else b) a

/-- The first element of the list that no other element beats. -/
def firstBest {α : Type*} (lt : α → α → Prop) [DecidableRel lt] : List α → Option α
  | [] => none
  | a :: l => some (foldBest lt a l)

section firstBest

variable {α : Type*} {lt : α → α → Prop} [DecidableRel lt]

theorem foldBest_spec (hirr : ∀ a, ¬ lt a a) (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) (l : List α) (a : α) :
    ¬ lt a (foldBest lt a l) ∧ (∀ c ∈ l, ¬ lt c (foldBest lt a l)) ∧
      (foldBest lt a l = a ∨ ∃ l1 l2, l = l1 ++ foldBest lt a l :: l2 ∧ lt (foldBest lt a l) a
        ∧ ∀ c ∈ l1, lt (foldBest lt a l) c) := by
  induction l generalizing a with
  | nil => exact ⟨hirr a, by simp, Or.inl rfl⟩
  | cons c l ih =>
    by_cases h : lt c a
    · have e : foldBest lt a (c :: l) = foldBest lt c l := by
        simp only [foldBest, List.foldl_cons, h, ↓reduceIte]
      rw [e]
      obtain ⟨h1, h2, h3⟩ := ih c
      refine ⟨fun h' => h1 (htr _ _ _ h h'), ?_, Or.inr ?_⟩
      · intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact h1
        · exact h2 x hx
      · rcases h3 with h3 | ⟨l1, l2, hl, hrc, hall⟩
        · exact ⟨[], l, by rw [h3]; rfl, by rw [h3]; exact h, by simp⟩
        · refine ⟨c :: l1, l2, by rw [List.cons_append, ← hl], htr _ _ _ hrc h, ?_⟩
          intro x hx
          rcases List.mem_cons.mp hx with rfl | hx
          · exact hrc
          · exact hall x hx
    · have e : foldBest lt a (c :: l) = foldBest lt a l := by
        simp only [foldBest, List.foldl_cons, h, ↓reduceIte]
      rw [e]
      obtain ⟨h1, h2, h3⟩ := ih a
      refine ⟨h1, ?_, ?_⟩
      · intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact hnt _ _ _ h h1
        · exact h2 x hx
      · rcases h3 with h3 | ⟨l1, l2, hl, hra, hall⟩
        · exact Or.inl h3
        · refine Or.inr ⟨c :: l1, l2, by rw [List.cons_append, ← hl], hra, ?_⟩
          intro x hx
          rcases List.mem_cons.mp hx with rfl | hx
          · by_contra hn; exact hnt _ _ _ hn h hra
          · exact hall x hx

theorem firstBest_eq_none {l : List α} : firstBest lt l = none ↔ l = [] := by
  cases l <;> simp [firstBest]

/-- The chosen element is in the list. -/
theorem firstBest_mem (hirr : ∀ a, ¬ lt a a) (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) {l : List α} {b : α}
    (h : firstBest lt l = some b) : b ∈ l := by
  cases l with
  | nil => simp [firstBest] at h
  | cons a l =>
    simp only [firstBest, Option.some.injEq] at h
    rcases (foldBest_spec hirr htr hnt l a).2.2 with h3 | ⟨l1, l2, hl, _, _⟩
    · rw [← h, h3]; exact List.mem_cons_self
    · have hm : foldBest lt a l ∈ l1 ++ foldBest lt a l :: l2 := by simp
      rw [← hl] at hm
      rw [← h]; exact List.mem_cons_of_mem _ hm

/-- Nothing in the list beats the chosen element. -/
theorem firstBest_best (hirr : ∀ a, ¬ lt a a) (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) {l : List α} {b : α}
    (h : firstBest lt l = some b) : ∀ c ∈ l, ¬ lt c b := by
  cases l with
  | nil => simp [firstBest] at h
  | cons a l =>
    simp only [firstBest, Option.some.injEq] at h
    obtain ⟨h1, h2, _⟩ := foldBest_spec hirr htr hnt l a
    intro c hc
    rw [← h]
    rcases List.mem_cons.mp hc with rfl | hc
    · exact h1
    · exact h2 c hc

/-- Ties go to the first: every element before the chosen one is strictly
worse. -/
theorem firstBest_first (hirr : ∀ a, ¬ lt a a) (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) {l : List α} {b : α}
    (h : firstBest lt l = some b) : ∃ l1 l2, l = l1 ++ b :: l2 ∧ ∀ c ∈ l1, lt b c := by
  cases l with
  | nil => simp [firstBest] at h
  | cons a l =>
    simp only [firstBest, Option.some.injEq] at h
    rcases (foldBest_spec hirr htr hnt l a).2.2 with h3 | ⟨l1, l2, hl, hra, hall⟩
    · exact ⟨[], l, by rw [← h, h3]; rfl, by simp⟩
    · rw [h] at hl hra hall
      refine ⟨a :: l1, l2, by rw [List.cons_append, ← hl], ?_⟩
      intro x hx
      rcases List.mem_cons.mp hx with rfl | hx
      · exact hra
      · exact hall x hx

end firstBest

/-! ### Candidates and their order -/

/-- A scored candidate: the drop in the residual sum of squares, the predictor,
the knot, the index of the parent term, and whether the knot is the first or
last candidate knot of its (parent, predictor). -/
structure Cand (p : ℕ) (K : Type*) where
  red : K
  var : Fin p
  cut : K
  parent : ℕ
  boundary : Bool
  deriving DecidableEq

/-- `a` is preferred to `b`: larger drop; on a tie the lower predictor, then
the smaller knot, then the earlier parent (`better` in src/ares.cpp, together
with the knot tie rule of `KnotScanner::run`). -/
def better {p : ℕ} (a b : Cand p K) : Prop :=
  b.red < a.red ∨ (a.red = b.red ∧ (a.var < b.var ∨ (a.var = b.var ∧
    (a.cut < b.cut ∨ (a.cut = b.cut ∧ a.parent < b.parent)))))

instance {p : ℕ} : DecidableRel (better (p := p) (K := K)) := fun a b => by
  unfold better; infer_instance

/-- The preference as a lexicographic key. -/
def Cand.key {p : ℕ} (a : Cand p K) : Kᵒᵈ ×ₗ (Fin p ×ₗ (K ×ₗ ℕ)) :=
  toLex (OrderDual.toDual a.red, toLex (a.var, toLex (a.cut, a.parent)))

theorem better_iff_key {p : ℕ} (a b : Cand p K) : better a b ↔ a.key < b.key := by
  simp only [better, Cand.key, Prod.Lex.toLex_lt_toLex, OrderDual.toDual_lt_toDual,
    EmbeddingLike.apply_eq_iff_eq]

theorem better_irrefl {p : ℕ} (a : Cand p K) : ¬ better a a := by
  rw [better_iff_key]; exact lt_irrefl _

theorem better_trans {p : ℕ} (a b c : Cand p K) (h1 : better a b) (h2 : better b c) :
    better a c := by
  rw [better_iff_key] at *; exact lt_trans h1 h2

theorem not_better_trans {p : ℕ} (a b c : Cand p K) (h1 : ¬ better a b) (h2 : ¬ better b c) :
    ¬ better a c := by
  rw [better_iff_key] at *; exact not_lt.mpr (le_trans (not_lt.mp h2) (not_lt.mp h1))

/-- A candidate that is not preferred does not have a larger drop. -/
theorem not_better_red {p : ℕ} {a b : Cand p K} (h : ¬ better a b) : a.red ≤ b.red := by
  by_contra hn
  exact h (Or.inl (not_le.mp hn))

/-! ### Ties: the rule with a band

In floating point two scores that are equal in exact arithmetic (the same
predictor in two units; every knot of a response that is exactly linear)
differ in their last digits. The code therefore treats a score as tied with
the largest one when it is within a relative tolerance of it, and chooses
among the tied candidates by rule. The rule is "largest score first, then the
preferred candidate within the band of it", which does not depend on the order
in which the candidates are scored. -/

/-- The lowest score that counts as tied with the largest score `M`. -/
def tieFloor (tol M : K) : K := M - tol * |M|

theorem tieFloor_le {tol : K} (h : 0 ≤ tol) (M : K) : tieFloor tol M ≤ M :=
  sub_le_self _ (mul_nonneg h (abs_nonneg M))

theorem tieFloor_zero (M : K) : tieFloor 0 M = M := by simp [tieFloor]

theorem tieFloor_of_nonneg (tol : K) {M : K} (hM : 0 ≤ M) : tieFloor tol M = (1 - tol) * M := by
  unfold tieFloor; rw [abs_of_nonneg hM]; ring

/-- The band is relative: it scales with the scores. -/
theorem tieFloor_mul {c : K} (hc : 0 ≤ c) (tol M : K) :
    tieFloor tol (c * M) = c * tieFloor tol M := by
  unfold tieFloor; rw [abs_mul, abs_of_nonneg hc]; ring

/-- The largest score of a list (0 for the empty list). -/
def maxRed {p : ℕ} : List (Cand p K) → K
  | [] => 0
  | a :: l => l.foldl (fun m c => max m c.red) a.red

theorem foldl_max_red_le {p : ℕ} (l : List (Cand p K)) (m : K) :
    m ≤ l.foldl (fun m c => max m c.red) m ∧
      ∀ c ∈ l, c.red ≤ l.foldl (fun m c => max m c.red) m := by
  induction l generalizing m with
  | nil => simp
  | cons a l ih =>
    obtain ⟨h1, h2⟩ := ih (max m a.red)
    refine ⟨le_trans (le_max_left _ _) h1, ?_⟩
    intro c hc
    rcases List.mem_cons.mp hc with rfl | hc
    · exact le_trans (le_max_right _ _) h1
    · exact h2 c hc

theorem foldl_max_red_mem {p : ℕ} (l : List (Cand p K)) (m : K) :
    l.foldl (fun m c => max m c.red) m = m ∨
      ∃ c ∈ l, c.red = l.foldl (fun m c => max m c.red) m := by
  induction l generalizing m with
  | nil => simp
  | cons a l ih =>
    rcases ih (max m a.red) with h | ⟨c, hc, h⟩
    · rcases max_cases m a.red with ⟨e, _⟩ | ⟨e, _⟩
      · left; rw [List.foldl_cons, h, e]
      · right; exact ⟨a, List.mem_cons_self, by rw [List.foldl_cons, h, e]⟩
    · right; exact ⟨c, List.mem_cons_of_mem _ hc, h⟩

/-- No score in the list is above `maxRed`. -/
theorem le_maxRed {p : ℕ} {l : List (Cand p K)} {c : Cand p K} (h : c ∈ l) :
    c.red ≤ maxRed l := by
  cases l with
  | nil => simp at h
  | cons a l =>
    rcases List.mem_cons.mp h with rfl | h
    · exact (foldl_max_red_le l _).1
    · exact (foldl_max_red_le l _).2 c h

/-- `maxRed` is the score of some candidate of the list. -/
theorem maxRed_mem {p : ℕ} {l : List (Cand p K)} (h : l ≠ []) : ∃ c ∈ l, c.red = maxRed l := by
  cases l with
  | nil => exact absurd rfl h
  | cons a l =>
    rcases foldl_max_red_mem l a.red with e | ⟨c, hc, e⟩
    · exact ⟨a, List.mem_cons_self, e.symm⟩
    · exact ⟨c, List.mem_cons_of_mem _ hc, e⟩

/-- The largest score does not depend on the order of the list. -/
theorem maxRed_perm {p : ℕ} {l l' : List (Cand p K)} (h : l.Perm l') : maxRed l = maxRed l' := by
  by_cases hl : l = []
  · subst hl; rw [List.nil_perm.mp h]
  · have hl' : l' ≠ [] := fun e => hl (by subst e; exact List.perm_nil.mp h)
    obtain ⟨c, hc, e⟩ := maxRed_mem hl
    obtain ⟨c', hc', e'⟩ := maxRed_mem hl'
    exact le_antisymm (e ▸ le_maxRed (h.mem_iff.mp hc)) (e' ▸ le_maxRed (h.mem_iff.mpr hc'))

/-- The choice among tied candidates: the lower predictor, then the smaller
knot, then the earlier parent (`preferred` in src/ares.cpp). This is `better`
without the score. -/
def prefer {p : ℕ} (a b : Cand p K) : Prop :=
  a.var < b.var ∨ (a.var = b.var ∧ (a.cut < b.cut ∨ (a.cut = b.cut ∧ a.parent < b.parent)))

instance {p : ℕ} : DecidableRel (prefer (p := p) (K := K)) := fun a b => by
  unfold prefer; infer_instance

/-- The order of `prefer` as a lexicographic key. -/
def Cand.pkey {p : ℕ} (a : Cand p K) : Fin p ×ₗ (K ×ₗ ℕ) :=
  toLex (a.var, toLex (a.cut, a.parent))

theorem prefer_iff_pkey {p : ℕ} (a b : Cand p K) : prefer a b ↔ a.pkey < b.pkey := by
  simp only [prefer, Cand.pkey, Prod.Lex.toLex_lt_toLex]

theorem prefer_irrefl {p : ℕ} (a : Cand p K) : ¬ prefer a a := by
  rw [prefer_iff_pkey]; exact lt_irrefl _

theorem prefer_trans {p : ℕ} (a b c : Cand p K) (h1 : prefer a b) (h2 : prefer b c) :
    prefer a c := by
  rw [prefer_iff_pkey] at *; exact lt_trans h1 h2

theorem not_prefer_trans {p : ℕ} (a b c : Cand p K) (h1 : ¬ prefer a b) (h2 : ¬ prefer b c) :
    ¬ prefer a c := by
  rw [prefer_iff_pkey] at *; exact not_lt.mpr (le_trans (not_lt.mp h2) (not_lt.mp h1))

/-- With equal scores `better` is `prefer`. -/
theorem better_of_red_eq {p : ℕ} {a b : Cand p K} (h : a.red = b.red) :
    better a b ↔ prefer a b := by
  unfold better prefer
  constructor
  · rintro (h' | ⟨_, h'⟩)
    · exact absurd h' (by rw [h]; exact lt_irrefl _)
    · exact h'
  · exact fun h' => Or.inr ⟨h, h'⟩

/-- The rule with a tie band: among the candidates whose score is within
`tol` of the largest score, the preferred one (the first such in the list if
several have the same predictor, knot and parent). -/
def bandBest {p : ℕ} (tol : K) (l : List (Cand p K)) : Option (Cand p K) :=
  firstBest prefer (l.filter fun c => decide (tieFloor tol (maxRed l) ≤ c.red))

section bandBest

variable {p : ℕ} {tol : K} {l : List (Cand p K)} {b : Cand p K}

/-- The chosen candidate is one of the list. -/
theorem bandBest_mem (h : bandBest tol l = some b) : b ∈ l :=
  (List.mem_filter.mp (firstBest_mem prefer_irrefl prefer_trans not_prefer_trans h)).1

/-- Its score is within the band of the largest score. -/
theorem bandBest_floor (h : bandBest tol l = some b) : tieFloor tol (maxRed l) ≤ b.red := by
  have := (List.mem_filter.mp (firstBest_mem prefer_irrefl prefer_trans not_prefer_trans h)).2
  exact of_decide_eq_true this

/-- No candidate within the band is preferred to it. -/
theorem bandBest_pref (h : bandBest tol l = some b) {c : Cand p K} (hc : c ∈ l)
    (hf : tieFloor tol (maxRed l) ≤ c.red) : ¬ prefer c b :=
  firstBest_best prefer_irrefl prefer_trans not_prefer_trans h c
    (List.mem_filter.mpr ⟨hc, decide_eq_true hf⟩)

/-- The rule is well defined: a non-empty list always has a choice. -/
theorem bandBest_isSome (htol : 0 ≤ tol) (hl : l ≠ []) : (bandBest tol l).isSome := by
  obtain ⟨c, hc, e⟩ := maxRed_mem hl
  have hm : c ∈ l.filter fun c => decide (tieFloor tol (maxRed l) ≤ c.red) :=
    List.mem_filter.mpr ⟨hc, decide_eq_true (e ▸ tieFloor_le htol _)⟩
  rw [Option.isSome_iff_ne_none]
  intro hn
  rw [bandBest, firstBest_eq_none] at hn
  rw [hn] at hm
  simp at hm

theorem bandBest_nil : bandBest tol ([] : List (Cand p K)) = none := rfl

/-- The choice is characterised by its properties, so it does not depend on
the order of the list: when no two candidates share predictor, knot and
parent (as in a step of the forward pass), `b` is chosen if and only if it is
in the list, within the band, and no candidate within the band is preferred
to it. -/
theorem bandBest_eq_some_iff
    (hinj : ∀ c ∈ l, ∀ c' ∈ l, ¬ prefer c c' → ¬ prefer c' c → c = c') :
    bandBest tol l = some b ↔
      b ∈ l ∧ tieFloor tol (maxRed l) ≤ b.red ∧
        ∀ c ∈ l, tieFloor tol (maxRed l) ≤ c.red → ¬ prefer c b := by
  constructor
  · exact fun h => ⟨bandBest_mem h, bandBest_floor h, fun c hc hf => bandBest_pref h hc hf⟩
  · rintro ⟨hb, hf, hall⟩
    cases h : bandBest tol l with
    | none =>
      rw [bandBest, firstBest_eq_none] at h
      have hm : b ∈ l.filter fun c => decide (tieFloor tol (maxRed l) ≤ c.red) :=
        List.mem_filter.mpr ⟨hb, decide_eq_true hf⟩
      rw [h] at hm
      simp at hm
    | some b' =>
      have e : b' = b := hinj b' (bandBest_mem h) b hb
        (hall b' (bandBest_mem h) (bandBest_floor h)) (bandBest_pref h hb hf)
      rw [e]

/-- Listing the candidates in another order gives the same choice. -/
theorem bandBest_perm {l' : List (Cand p K)} (hp : l.Perm l')
    (hinj : ∀ c ∈ l, ∀ c' ∈ l, ¬ prefer c c' → ¬ prefer c' c → c = c') :
    bandBest tol l = bandBest tol l' := by
  have hinj' : ∀ c ∈ l', ∀ c' ∈ l', ¬ prefer c c' → ¬ prefer c' c → c = c' :=
    fun c hc c' hc' => hinj c (hp.mem_iff.mpr hc) c' (hp.mem_iff.mpr hc')
  cases h : bandBest tol l with
  | none =>
    cases h' : bandBest tol l' with
    | none => rfl
    | some b' =>
      have := (bandBest_eq_some_iff hinj').mp h'
      rw [← maxRed_perm hp] at this
      have h2 := (bandBest_eq_some_iff hinj).mpr
        ⟨hp.mem_iff.mpr this.1, this.2.1, fun c hc => this.2.2 c (hp.mem_iff.mp hc)⟩
      rw [h] at h2
      simp at h2
  | some b =>
    have := (bandBest_eq_some_iff hinj).mp h
    rw [maxRed_perm hp] at this
    exact ((bandBest_eq_some_iff hinj').mpr
      ⟨hp.mem_iff.mp this.1, this.2.1, fun c hc => this.2.2 c (hp.mem_iff.mpr hc)⟩).symm

end bandBest

/-! The band rule against the exact rule. -/

theorem foldBest_better_top {p : ℕ} {M : K} (l : List (Cand p K)) (a : Cand p K) (ha : a.red = M)
    (hl : ∀ c ∈ l, c.red ≤ M) :
    foldBest better a l = foldBest prefer a (l.filter fun c => decide (c.red = M)) := by
  induction l generalizing a with
  | nil => rfl
  | cons c l ih =>
    have hc := hl c List.mem_cons_self
    have hl' : ∀ x ∈ l, x.red ≤ M := fun x hx => hl x (List.mem_cons_of_mem _ hx)
    by_cases e : c.red = M
    · have hb : better c a ↔ prefer c a := better_of_red_eq (e.trans ha.symm)
      rw [List.filter_cons_of_pos (by simpa using e)]
      by_cases h : prefer c a
      · have h' : better c a := hb.mpr h
        simp only [foldBest, List.foldl_cons, h, h', ↓reduceIte]
        exact ih c e hl'
      · have h' : ¬ better c a := fun x => h (hb.mp x)
        simp only [foldBest, List.foldl_cons, h, h', ↓reduceIte]
        exact ih a ha hl'
    · have h' : ¬ better c a := by
        intro hb
        have : c.red < a.red := lt_of_le_of_ne (ha ▸ hc) (ha ▸ e)
        rcases hb with hb | ⟨hb, _⟩
        · exact absurd hb (not_lt.mpr this.le)
        · exact absurd hb this.ne
      rw [List.filter_cons_of_neg (by simpa using e)]
      simp only [foldBest, List.foldl_cons, h', ↓reduceIte]
      exact ih a ha hl'

theorem foldBest_better_low {p : ℕ} {M : K} (l : List (Cand p K)) (a : Cand p K) (ha : a.red < M)
    (hl : ∀ c ∈ l, c.red ≤ M) (hex : ∃ c ∈ l, c.red = M) :
    some (foldBest better a l) = firstBest prefer (l.filter fun c => decide (c.red = M)) := by
  induction l generalizing a with
  | nil => obtain ⟨c, hc, _⟩ := hex; simp at hc
  | cons c l ih =>
    have hc := hl c List.mem_cons_self
    have hl' : ∀ x ∈ l, x.red ≤ M := fun x hx => hl x (List.mem_cons_of_mem _ hx)
    by_cases e : c.red = M
    · have h' : better c a := Or.inl (e ▸ ha)
      rw [List.filter_cons_of_pos (by simpa using e)]
      simp only [foldBest, List.foldl_cons, h', ↓reduceIte, firstBest]
      exact congrArg some (foldBest_better_top l c e hl')
    · have hex' : ∃ x ∈ l, x.red = M := by
        obtain ⟨x, hx, ex⟩ := hex
        rcases List.mem_cons.mp hx with rfl | hx
        · exact absurd ex e
        · exact ⟨x, hx, ex⟩
      rw [List.filter_cons_of_neg (by simpa using e)]
      have hcl : c.red < M := lt_of_le_of_ne hc e
      by_cases h : better c a
      · simp only [foldBest, List.foldl_cons, h, ↓reduceIte]
        exact ih c hcl hl' hex'
      · simp only [foldBest, List.foldl_cons, h, ↓reduceIte]
        exact ih a ha hl' hex'

/-- The exact rule picks, among the candidates with the largest score, the
preferred one. -/
theorem firstBest_better_eq {p : ℕ} (l : List (Cand p K)) :
    firstBest better l = firstBest prefer (l.filter fun c => decide (c.red = maxRed l)) := by
  cases l with
  | nil => rfl
  | cons a t =>
    have hle : ∀ c ∈ t, c.red ≤ maxRed (a :: t) := fun c hc => le_maxRed (List.mem_cons_of_mem _ hc)
    by_cases e : a.red = maxRed (a :: t)
    · rw [List.filter_cons_of_pos (by simpa using e)]
      simp only [firstBest]
      exact congrArg some (foldBest_better_top t a e hle)
    · rw [List.filter_cons_of_neg (by simpa using e)]
      simp only [firstBest]
      obtain ⟨c, hc, ec⟩ := maxRed_mem (l := a :: t) (by simp)
      refine foldBest_better_low t a (lt_of_le_of_ne (le_maxRed List.mem_cons_self) e) hle ?_
      rcases List.mem_cons.mp hc with rfl | hc
      · exact absurd ec e
      · exact ⟨c, hc, ec⟩

/-- Every score is either equal to the largest or below the band: no two
scores are close without being equal. -/
def Separated {p : ℕ} (tol : K) (l : List (Cand p K)) : Prop :=
  ∀ c ∈ l, c.red = maxRed l ∨ c.red < tieFloor tol (maxRed l)

/-- When the scores are exactly tied or separated by more than the band, the
band rule is the exact rule: the largest score, ties to the lower predictor,
then the smaller knot, then the earlier parent. In particular with `tol = 0`
(`separated_zero`). -/
theorem bandBest_eq_firstBest {p : ℕ} {tol : K} (htol : 0 ≤ tol) {l : List (Cand p K)}
    (hsep : Separated tol l) : bandBest tol l = firstBest better l := by
  rw [firstBest_better_eq, bandBest]
  congr 1
  apply List.filter_congr
  intro c hc
  have : tieFloor tol (maxRed l) ≤ c.red ↔ c.red = maxRed l := by
    constructor
    · intro h
      rcases hsep c hc with e | e
      · exact e
      · exact absurd h (not_le.mpr e)
    · intro e; rw [e]; exact tieFloor_le htol _
  simp only [this]

theorem separated_zero {p : ℕ} (l : List (Cand p K)) : Separated 0 l := by
  intro c hc
  rw [tieFloor_zero]
  exact (le_maxRed hc).eq_or_lt

/-! Choosing in two stages: a winner per group, then among the winners. -/

section twoStage

variable {α : Type*} {lt : α → α → Prop} [DecidableRel lt]

theorem foldBest_cons_eq (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) (hirr : ∀ a, ¬ lt a a) (g : List α) (b c : α) :
    foldBest lt b (c :: g) = if lt (foldBest lt c g) b then foldBest lt c g else b := by
  induction g generalizing b c with
  | nil => rfl
  | cons d g ih =>
    have step : ∀ x y : α, foldBest lt x (y :: g) = foldBest lt (if lt y x then y else x) g :=
      fun x y => by simp [foldBest]
    by_cases hcb : lt c b
    · have e1 : foldBest lt b (c :: d :: g) = foldBest lt c (d :: g) := by
        simp [foldBest, hcb]
      rw [e1]
      -- the winner of `c :: d :: g` beats `b`
      have hw : lt (foldBest lt c (d :: g)) b := by
        by_contra hn
        exact hnt _ _ _ (foldBest_spec hirr htr hnt (d :: g) c).1 hn hcb
      rw [ite_eq_left hw]
    · have e1 : foldBest lt b (c :: d :: g) = foldBest lt b (d :: g) := by
        simp [foldBest, hcb]
      rw [e1, ih b d]
      by_cases hdc : lt d c
      · have e2 : foldBest lt c (d :: g) = foldBest lt d g := by simp [foldBest, hdc]
        rw [e2]
      · have e2 : foldBest lt c (d :: g) = foldBest lt c g := by simp [foldBest, hdc]
        have e3 := ih c d
        rw [e2] at e3
        rw [e2, e3]
        by_cases hdw : lt (foldBest lt d g) c
        · rw [ite_eq_left hdw]
        · rw [ite_eq_right hdw, ite_eq_right hcb, ite_eq_right (hnt _ _ _ hdw hcb)]

theorem foldBest_flatten (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) (hirr : ∀ a, ¬ lt a a) (gs : List (List α))
    (a : α) : foldBest lt a gs.flatten = foldBest lt a (gs.filterMap (firstBest lt)) := by
  induction gs generalizing a with
  | nil => rfl
  | cons g gs ih =>
    cases g with
    | nil =>
      rw [List.flatten_cons, List.nil_append, List.filterMap_cons_none (by rfl)]
      exact ih a
    | cons c g =>
      have e1 : foldBest lt a ((c :: g) :: gs).flatten
          = foldBest lt (foldBest lt a (c :: g)) gs.flatten := by
        simp [foldBest, List.foldl_append]
      have e2 : foldBest lt a (((c :: g) :: gs).filterMap (firstBest lt))
          = foldBest lt (if lt (foldBest lt c g) a then foldBest lt c g else a)
              (gs.filterMap (firstBest lt)) := by
        rw [List.filterMap_cons_some (by rfl : firstBest lt (c :: g) = some (foldBest lt c g))]
        rfl
      rw [e1, e2, foldBest_cons_eq htr hnt hirr, ih]

/-- The first best of several lists put together is the first best of their
first bests. -/
theorem firstBest_flatten (htr : ∀ a b c, lt a b → lt b c → lt a c)
    (hnt : ∀ a b c, ¬ lt a b → ¬ lt b c → ¬ lt a c) (hirr : ∀ a, ¬ lt a a) (gs : List (List α)) :
    firstBest lt gs.flatten = firstBest lt (gs.filterMap (firstBest lt)) := by
  induction gs with
  | nil => rfl
  | cons g gs ih =>
    cases g with
    | nil =>
      rw [List.flatten_cons, List.nil_append, List.filterMap_cons_none (by rfl)]
      exact ih
    | cons c g =>
      have e1 : firstBest lt ((c :: g) :: gs).flatten
          = some (foldBest lt (foldBest lt c g) gs.flatten) := by
        simp [firstBest, foldBest, List.foldl_append]
      have e2 : firstBest lt (((c :: g) :: gs).filterMap (firstBest lt))
          = some (foldBest lt (foldBest lt c g) (gs.filterMap (firstBest lt))) := by
        rw [List.filterMap_cons_some (by rfl : firstBest lt (c :: g) = some (foldBest lt c g))]
        rfl
      rw [e1, e2, foldBest_flatten htr hnt hirr]

end twoStage

/-- The two stages of the code (a knot per (parent, predictor) with band
`tolK`, then among these with band `tolP`) give the exact rule on the list of
all candidates whenever, at both stages, scores are exactly tied or separated
by more than the band. -/
theorem twoStage_eq_flat {p : ℕ} {tolK tolP : K} (hK : 0 ≤ tolK) (hP : 0 ≤ tolP)
    (gs : List (List (Cand p K))) (hk : ∀ g ∈ gs, Separated tolK g)
    (hp : Separated tolP (gs.filterMap (bandBest tolK))) :
    bandBest tolP (gs.filterMap (bandBest tolK)) = firstBest better gs.flatten := by
  have e : gs.filterMap (bandBest tolK) = gs.filterMap (firstBest better) := by
    clear hp
    induction gs with
    | nil => rfl
    | cons g gs ih =>
      rw [List.filterMap_cons, List.filterMap_cons,
        bandBest_eq_firstBest hK (hk g List.mem_cons_self),
        ih fun g' hg' => hk g' (List.mem_cons_of_mem _ hg')]
  rw [bandBest_eq_firstBest hP hp, e]
  exact (firstBest_flatten better_trans not_better_trans better_irrefl gs).symm

/-- The score chosen in two stages is at least `(1 - tolP) (1 - tolK)` times
the score of any candidate. -/
theorem twoStage_red {p : ℕ} {tolK tolP : K} (hK : 0 ≤ tolK) (hK1 : tolK ≤ 1) (hP : 0 ≤ tolP)
    (hP1 : tolP ≤ 1) {gs : List (List (Cand p K))} {b : Cand p K}
    (hb : bandBest tolP (gs.filterMap (bandBest tolK)) = some b) {g : List (Cand p K)}
    (hg : g ∈ gs) {c : Cand p K} (hc : c ∈ g) (hc0 : 0 ≤ c.red) :
    (1 - tolP) * ((1 - tolK) * c.red) ≤ b.red := by
  have hne : g ≠ [] := List.ne_nil_of_mem hc
  obtain ⟨wg, hwg⟩ := Option.isSome_iff_exists.mp (bandBest_isSome hK hne)
  have hMg : 0 ≤ maxRed g := le_trans hc0 (le_maxRed hc)
  have h1 : (1 - tolK) * c.red ≤ wg.red := by
    have := bandBest_floor hwg
    rw [tieFloor_of_nonneg _ hMg] at this
    exact le_trans (mul_le_mul_of_nonneg_left (le_maxRed hc) (sub_nonneg.mpr hK1)) this
  have hw : wg ∈ gs.filterMap (bandBest tolK) := List.mem_filterMap.mpr ⟨g, hg, hwg⟩
  have h0 : 0 ≤ (1 - tolK) * c.red := mul_nonneg (sub_nonneg.mpr hK1) hc0
  have hM : 0 ≤ maxRed (gs.filterMap (bandBest tolK)) := le_trans (le_trans h0 h1) (le_maxRed hw)
  have h2 := bandBest_floor hb
  rw [tieFloor_of_nonneg _ hM] at h2
  exact le_trans (mul_le_mul_of_nonneg_left (le_trans h1 (le_maxRed hw)) (sub_nonneg.mpr hP1)) h2

/-! ### Candidate knots -/

/-- The loop over positions of `KnotScanner::run`: `xs` are the predictor
values of the eligible rows in ascending order, `xmax` the largest, the list
holds the positions still to visit and the option the last accepted one. -/
def knotLoop (xs : List K) (ms : ℕ) (xmax : K) : List ℕ → Option ℕ → List ℕ
  | [], _ => []
  | k :: ks, none => k :: knotLoop xs ms xmax ks (some k)
  | k :: ks, some l =>
    if k - l < ms then knotLoop xs ms xmax ks (some l)
    else if xs.getD k 0 = xs.getD l 0 then knotLoop xs ms xmax ks (some l)
    else if xs.getD k 0 = xmax then []
    else k :: knotLoop xs ms xmax ks (some k)

/-- The accepted positions for sorted values `xs`, end span `es`, minimum
span `ms`. There is none with fewer than `2 * es + 3` rows. -/
def knotPos (xs : List K) (es ms : ℕ) : List ℕ :=
  if xs.length < 2 * es + 3 then []
  else knotLoop xs ms (xs.getD (xs.length - 1) 0) (List.range' es (xs.length - 2 * es)) none

/-- The candidate knots: the values at the accepted positions. -/
def knots (xs : List K) (es ms : ℕ) : List K := (knotPos xs es ms).map (xs.getD · 0)

theorem knotLoop_subset (xs : List K) (ms : ℕ) (xmax : K) (ks : List ℕ) (last : Option ℕ) :
    ∀ k ∈ knotLoop xs ms xmax ks last, k ∈ ks := by
  induction ks generalizing last with
  | nil => simp [knotLoop]
  | cons k ks ih =>
    cases last with
    | none =>
      intro j hj
      simp only [knotLoop, List.mem_cons] at hj ⊢
      exact hj.imp id (ih _ j)
    | some l =>
      intro j hj
      simp only [knotLoop] at hj
      split_ifs at hj
      · exact List.mem_cons_of_mem _ (ih _ j hj)
      · exact List.mem_cons_of_mem _ (ih _ j hj)
      · simp at hj
      · rw [List.mem_cons] at hj ⊢
        exact hj.imp id (ih _ j)

/-- Every candidate knot is one of the data values. -/
theorem knots_subset (xs : List K) (es ms : ℕ) : ∀ t ∈ knots xs es ms, t ∈ xs := by
  intro t ht
  obtain ⟨k, hk, rfl⟩ := List.mem_map.mp ht
  unfold knotPos at hk
  split_ifs at hk with h
  · simp at hk
  · have hk' := knotLoop_subset _ _ _ _ _ k hk
    rw [List.mem_range'_1] at hk'
    have : k < xs.length := by omega
    simp only [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem this, Option.getD_some]
    exact List.getElem_mem this

/-- Insert into an ascending list. -/
def sortedInsert (a : K) : List K → List K
  | [] => [a]
  | b :: l => if a ≤ b then a :: b :: l else b :: sortedInsert a l

/-- Sort ascending. -/
def sortAsc (l : List K) : List K := l.foldr sortedInsert []

/-! ### The state and one step -/

/-- The settings of the forward pass: `nk` is the cap on the number of terms
after the code's adjustments (`nkCap`), `minspan` and `endspan` the values in
force (given, or the automatic ones). -/
structure Params (K : Type*) where
  degree : ℕ
  nk : ℕ
  thresh : K
  minspan : ℕ
  endspan : ℕ
  adjust : ℕ
  autoLin : Bool
  /-- Tie band for the knots of one (parent, predictor): `1e-9` in the code. -/
  knotTol : K
  /-- Tie band among the (parent, predictor) winners: `1e-6` in the code. -/
  tieTol : K
  /-- A sum of squares at most this fraction of the starting residual sum of
  squares counts as zero: `1e-14` in the code. -/
  exactTol : K

/-- `nk_cap` of `mars_fit_cpp`: at most `n - 1` terms, and room for at least
one pair when `n` allows it. -/
def nkCap (nk n : ℕ) : ℕ := if min nk (n - 1) < 3 then min 3 (n - 1) else min nk (n - 1)

/-- The state of the forward pass. -/
structure State (n p : ℕ) (K : Type*) where
  terms : List (Term (Fin p) K)
  Q : List (Fin n → K)
  r : Fin n → K

variable {n p : ℕ}

instance : DecidableEq (State n p K) := fun a b =>
  decidable_of_iff (a.terms = b.terms ∧ a.Q = b.Q ∧ a.r = b.r) (by
    cases a; cases b; simp)

/-- The column of a term: its value at every training row. -/
def col (X : Fin n → Fin p → K) (T : Term (Fin p) K) : Fin n → K := fun i => T.eval (X i)

/-- The design matrix of a list of terms. -/
def design (X : Fin n → Fin p → K) (terms : List (Term (Fin p) K)) :
    Fin n → Fin terms.length → K := fun i j => (terms.get j).eval (X i)

/-- The values of predictor `v` on the rows where the parent column is not
zero, in ascending order. -/
def eligVals (X : Fin n → Fin p → K) (par : Fin n → K) (v : Fin p) : List K :=
  sortAsc (((List.finRange n).filter fun i => par i ≠ 0).map fun i => X i v)

/-- All candidates of one (parent, predictor), scored. -/
def scanPair (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) (m : ℕ)
    (T : Term (Fin p) K) (v : Fin p) (es ms : ℕ) : List (Cand p K) :=
  (knots (eligVals X (col X T) v) es ms).map fun t =>
    { red := scanGain w S.Q S.r (fun i => col X T i * hingeP (X i v) t)
        (fun i => col X T i * hingeM (X i v) t)
      var := v
      cut := t
      parent := m
      boundary := decide (some t = (knots (eligVals X (col X T) v) es ms).head?
        ∨ some t = (knots (eligVals X (col X T) v) es ms).getLast?) }

/-- The candidates of a step, one list per (parent, predictor): parents in
model order, predictors in column order, knots ascending. -/
def pairGroups (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    List (List (Cand p K)) :=
  (List.range S.terms.length).flatMap fun m =>
    if (S.terms.getD m Term.one).degree < P.degree then
      ((List.finRange p).filter fun v => S.terms.getD m Term.one v = Factor.none).map fun v =>
        scanPair w X S m (S.terms.getD m Term.one) v
          (if 1 ≤ (S.terms.getD m Term.one).degree then P.adjust * P.endspan else P.endspan)
          P.minspan
    else []

/-- All candidates of a step. -/
def cands (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    List (Cand p K) :=
  (pairGroups P w X S).flatten

/-- The first stage of the choice: for each (parent, predictor) the smallest
knot whose score is within `knotTol` of the pair's largest (`KnotScanner::run`). -/
def pairWinners (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    List (Cand p K) :=
  (pairGroups P w X S).filterMap (bandBest P.knotTol)

/-- The candidate a step chooses: among the winners, the preferred one within
`tieTol` of the largest score. -/
def choose (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    Option (Cand p K) :=
  bandBest P.tieTol (pairWinners P w X S)

/-- Add a term: store the part of its column orthogonal to `Q` and update the
residual; a column in the span of `Q` leaves the state unchanged
(`qr_append_col`). -/
def State.append (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K)
    (T : Term (Fin p) K) : State n p K :=
  if ip w (perp w S.Q (col X T)) (perp w S.Q (col X T)) = 0 then S
  else
    { terms := S.terms ++ [T]
      Q := S.Q ++ [perp w S.Q (col X T)]
      r := S.r - (ip w (perp w S.Q (col X T)) S.r
            / ip w (perp w S.Q (col X T)) (perp w S.Q (col X T))) • perp w S.Q (col X T) }

/-- The relative tolerance `1e-9` of the `auto.linpreds` rule. -/
def linTol : K := 1 / 1000000000

/-- The `auto.linpreds` rule: replace the pair by the linear term when the
knot is an outermost candidate knot, the linear column gains something
(`gl > 0`), and the pair's extra gain is negligible or its F statistic is at
most 16. `red` is the pair's score, `rssS` the current residual sum of squares,
`M` the current number of terms. -/
def useLinear (autoLin boundary : Bool) (gl red rssS : K) (n M : ℕ) : Bool :=
  autoLin && boundary && decide (0 < gl) &&
    decide (red - gl ≤ linTol * rssS ∨ (red - gl) * ((n : K) - M - 2) ≤ 16 * max (rssS - red) 0)

/-- Add the terms of the chosen candidate. -/
def emit (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) (T : Term (Fin p) K)
    (v : Fin p) (cut : K) (lin : Bool) : State n p K :=
  if lin then S.append w X (Function.update T v (.lin 0))
  else (S.append w X (Function.update T v (.pos cut))).append w X (Function.update T v (.neg cut))

/-- One forward step without the tests for an exactly fitted response. `none`:
stop, nothing added. `some (S', go)`: the new state, and whether the pass goes
on (`go = false` when the relative improvement is below `thresh`). `rss0` is
the starting residual sum of squares. -/
def stepRaw (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (rss0 : K) (S : State n p K) :
    Option (State n p K × Bool) :=
  match choose P w X S with
  | none => none
  | some b =>
    if b.red ≤ 0 then none
    else if (emit w X S (S.terms.getD b.parent Term.one) b.var b.cut
        (useLinear P.autoLin b.boundary
          (gain1 w S.Q S.r fun i => col X (S.terms.getD b.parent Term.one) i * X i b.var)
          b.red (ip w S.r S.r) n S.terms.length)).terms.length = S.terms.length then none
    else
      some (emit w X S (S.terms.getD b.parent Term.one) b.var b.cut
        (useLinear P.autoLin b.boundary
          (gain1 w S.Q S.r fun i => col X (S.terms.getD b.parent Term.one) i * X i b.var)
          b.red (ip w S.r S.r) n S.terms.length),
        decide (P.thresh ≤ (ip w S.r S.r
          - ip w (emit w X S (S.terms.getD b.parent Term.one) b.var b.cut
              (useLinear P.autoLin b.boundary
                (gain1 w S.Q S.r fun i => col X (S.terms.getD b.parent Term.one) i * X i b.var)
                b.red (ip w S.r S.r) n S.terms.length)).r
            (emit w X S (S.terms.getD b.parent Term.one) b.var b.cut
              (useLinear P.autoLin b.boundary
                (gain1 w S.Q S.r fun i => col X (S.terms.getD b.parent Term.one) i * X i b.var)
                b.red (ip w S.r S.r) n S.terms.length)).r) / rss0))

/-- One forward step. Stop when the response is fitted exactly (the residual
sum of squares is at most `exactTol * rss0`) and when the chosen candidate
lowers it by at most that much; otherwise `stepRaw`. -/
def step (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (rss0 : K) (S : State n p K) :
    Option (State n p K × Bool) :=
  if ip w S.r S.r ≤ P.exactTol * rss0 then none
  else
    match choose P w X S with
    | none => none
    | some b => if b.red ≤ P.exactTol * rss0 then none else stepRaw P w X rss0 S

/-- A response that is fitted exactly gets no further term. -/
theorem step_exact {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} (h : ip w S.r S.r ≤ P.exactTol * rss0) : step P w X rss0 S = none := by
  unfold step; rw [ite_eq_left h]

/-- A candidate whose score is within the tolerance of zero is not added. -/
theorem step_no_gain {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} {b : Cand p K} (hb : choose P w X S = some b)
    (h : b.red ≤ P.exactTol * rss0) : step P w X rss0 S = none := by
  unfold step; split_ifs
  · rfl
  · rw [hb]; simp only [h, ↓reduceIte]

/-- A step that adds terms is a step of `stepRaw`, taken from a residual sum of
squares above the tolerance with a candidate whose score is above it. -/
theorem step_some {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} {a : State n p K × Bool} (h : step P w X rss0 S = some a) :
    stepRaw P w X rss0 S = some a ∧ P.exactTol * rss0 < ip w S.r S.r ∧
      ∃ b, choose P w X S = some b ∧ P.exactTol * rss0 < b.red := by
  unfold step at h
  split_ifs at h with h1
  cases hc : choose P w X S with
  | none => rw [hc] at h; simp at h
  | some b =>
    rw [hc] at h
    simp only at h
    split_ifs at h with h2
    exact ⟨h, not_le.mp h1, b, rfl, not_le.mp h2⟩

/-- Nothing changes where no sum of squares is near zero: if the residual sum
of squares is above the tolerance and the chosen score is not in `(0, tol]`,
the step is `stepRaw`. -/
theorem step_eq_stepRaw {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} (h1 : P.exactTol * rss0 < ip w S.r S.r)
    (h2 : ∀ b, choose P w X S = some b → b.red ≤ 0 ∨ P.exactTol * rss0 < b.red) :
    step P w X rss0 S = stepRaw P w X rss0 S := by
  unfold step
  rw [ite_eq_right (not_le.mpr h1)]
  cases hc : choose P w X S with
  | none => simp only [stepRaw, hc]
  | some b =>
    simp only
    rcases h2 b hc with h | h
    · have : stepRaw P w X rss0 S = none := by simp only [stepRaw, hc, h, ↓reduceIte]
      rw [this]; split_ifs <;> rfl
    · rw [ite_eq_right (not_le.mpr h)]

/-- The forward pass: repeat the step while the model has fewer than `nk - 1`
terms (the first argument bounds the number of steps; `nk` is enough). -/
def forward (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (rss0 : K) :
    ℕ → State n p K → State n p K
  | 0, S => S
  | f + 1, S =>
    if S.terms.length + 1 < P.nk then
      match step P w X rss0 S with
      | none => S
      | some (S', true) => forward P w X rss0 f S'
      | some (S', false) => S'
    else S

theorem forward_cont {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S S' : State n p K} (f : ℕ) (hl : S.terms.length + 1 < P.nk)
    (h : step P w X rss0 S = some (S', true)) :
    forward P w X rss0 (f + 1) S = forward P w X rss0 f S' := by
  simp only [forward, hl, ↓reduceIte, h]

theorem forward_last {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S S' : State n p K} (f : ℕ) (hl : S.terms.length + 1 < P.nk)
    (h : step P w X rss0 S = some (S', false)) : forward P w X rss0 (f + 1) S = S' := by
  simp only [forward, hl, ↓reduceIte, h]

theorem forward_stop {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} (f : ℕ) (hl : S.terms.length + 1 < P.nk)
    (h : step P w X rss0 S = none) : forward P w X rss0 (f + 1) S = S := by
  simp only [forward, hl, ↓reduceIte, h]

theorem forward_full {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {rss0 : K}
    {S : State n p K} (f : ℕ) (hl : ¬ S.terms.length + 1 < P.nk) :
    forward P w X rss0 f S = S := by
  cases f <;> simp only [forward, hl, ↓reduceIte]

/-- The starting state: the intercept alone. -/
def State.init (w y : Fin n → K) : State n p K :=
  { terms := [Term.one], Q := [fun _ => 1], r := perp w [fun _ => 1] y }

/-- The starting residual sum of squares, replaced by 1 when it is zero. -/
def rssStart (w y : Fin n → K) : K :=
  if ip w (perp w [fun _ => 1] y) (perp w [fun _ => 1] y) ≤ 0 then 1
  else ip w (perp w [fun _ => 1] y) (perp w [fun _ => 1] y)

/-- The terms found by the forward pass. -/
def forwardFit (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (y : Fin n → K) :
    State n p K :=
  forward P w X (rssStart w y) P.nk (State.init w y)

/-! ### The state stays a least-squares fit -/

/-- `Q` is orthogonal, spans the columns of the terms, has one column per
term, and `r` is the residual of `y`. -/
def State.Valid (w : Fin n → K) (X : Fin n → Fin p → K) (y : Fin n → K) (S : State n p K) :
    Prop :=
  Orth w S.Q ∧ span S.Q = span (S.terms.map (col X)) ∧ S.r = perp w S.Q y
    ∧ S.Q.length = S.terms.length

theorem init_valid [NeZero n] {w : Fin n → K} (hw : ∀ i, 0 < w i) (X : Fin n → Fin p → K)
    (y : Fin n → K) : (State.init w y : State n p K).Valid w X y := by
  refine ⟨⟨List.pairwise_singleton _ _, ?_⟩, ?_, rfl, rfl⟩
  · intro q hq h
    rw [List.mem_singleton.mp hq] at h
    have := congrFun (ip_self_eq_zero hw h) 0
    simp at this
  · have : col X (Term.one : Term (Fin p) K) = fun _ => 1 := by
      funext i; simp [col]
    simp [State.init, this]

theorem append_valid {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {S : State n p K} (hS : S.Valid w X y) (T : Term (Fin p) K) :
    (S.append w X T).Valid w X y := by
  obtain ⟨h1, h2, h3, h4⟩ := hS
  unfold State.append
  split_ifs with h
  · exact ⟨h1, h2, h3, h4⟩
  · refine ⟨orth_append h1 _ h, ?_, ?_, by simp [h4]⟩
    · have hp : push w S.Q (col X T) = S.Q ++ [perp w S.Q (col X T)] := by
        unfold push; rw [ite_eq_right h]
      show span (S.Q ++ [perp w S.Q (col X T)]) = span ((S.terms ++ [T]).map (col X))
      rw [← hp, span_push hw, h2, List.map_append, List.map_cons, List.map_nil, span_append]
    · show S.r - _ = perp w (S.Q ++ [perp w S.Q (col X T)]) y
      rw [perp_push_resid h1, h3]

theorem emit_valid {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {S : State n p K} (hS : S.Valid w X y) (T : Term (Fin p) K) (v : Fin p)
    (cut : K) (lin : Bool) : (emit w X S T v cut lin).Valid w X y := by
  unfold emit
  split_ifs
  · exact append_valid hw hS _
  · exact append_valid hw (append_valid hw hS _) _

/-- A step keeps the state valid. -/
theorem step_valid {P : Params K} {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {rss0 : K} {S S' : State n p K} {go : Bool} (hS : S.Valid w X y)
    (h : step P w X rss0 S = some (S', go)) : S'.Valid w X y := by
  replace h := (step_some h).1
  unfold stepRaw at h
  split at h
  · simp at h
  · split_ifs at h
    simp only [Option.some.injEq, Prod.mk.injEq] at h
    rw [← h.1]
    exact emit_valid hw hS _ _ _ _

theorem forward_valid {P : Params K} {w : Fin n → K} (hw : ∀ i, 0 < w i)
    {X : Fin n → Fin p → K} {y : Fin n → K} {rss0 : K} (f : ℕ) {S : State n p K}
    (hS : S.Valid w X y) : (forward P w X rss0 f S).Valid w X y := by
  induction f generalizing S with
  | zero => exact hS
  | succ f ih =>
    unfold forward
    split_ifs
    · split
      · exact hS
      · next h => exact ih (step_valid hw hS h)
      · next h => exact step_valid hw hS h
    · exact hS

/-- The model returned by the forward pass is a valid state. -/
theorem forwardFit_valid [NeZero n] (P : Params K) {w : Fin n → K} (hw : ∀ i, 0 < w i)
    (X : Fin n → Fin p → K) (y : Fin n → K) : (forwardFit P w X y).Valid w X y :=
  forward_valid hw _ (init_valid hw X y)

theorem State.Valid.resid_orth {w : Fin n → K} {X : Fin n → Fin p → K} {y : Fin n → K}
    {S : State n p K} (hS : S.Valid w X y) : ∀ q ∈ S.Q, ip w q S.r = 0 := fun q hq => by
  rw [hS.2.2.1]; exact ip_perp_of_mem hS.1 hq y

theorem State.Valid.rss_eq {w : Fin n → K} {X : Fin n → Fin p → K} {y : Fin n → K}
    {S : State n p K} (hS : S.Valid w X y) : ip w S.r S.r = rss w S.Q y := by
  rw [hS.2.2.1]; rfl

theorem mem_span_design (X : Fin n → Fin p → K) (terms : List (Term (Fin p) K)) {v : Fin n → K}
    (hv : v ∈ span (terms.map (col X))) :
    ∃ b : Fin terms.length → K, ∀ i, v i = Ols.fit (design X terms) b i := by
  induction hv using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨T, hT, rfl⟩ := List.mem_map.mp hx
    obtain ⟨j, rfl⟩ := List.get_of_mem hT
    refine ⟨Pi.single j 1, fun i => ?_⟩
    simp [Ols.fit, design, col, Pi.single_apply]
  | zero => exact ⟨0, fun i => by simp [Ols.fit]⟩
  | add x y _ _ hx hy =>
    obtain ⟨b1, h1⟩ := hx
    obtain ⟨b2, h2⟩ := hy
    exact ⟨b1 + b2, fun i => by rw [Ols.fit_add, Pi.add_apply, h1 i, h2 i]⟩
  | smul a x _ hx =>
    obtain ⟨b1, h1⟩ := hx
    exact ⟨a • b1, fun i => by rw [Ols.fit_smul, Pi.smul_apply, h1 i, smul_eq_mul]⟩

/-- In a valid state the tracked residual is the residual of a least-squares
fit on the design of the current terms, and its squared length is the minimum
of the weighted residual sum of squares over all coefficients. -/
theorem State.Valid.exists_isOLS {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {S : State n p K} (hS : S.Valid w X y) :
    ∃ β : Fin S.terms.length → K, Ols.IsOLS w (design X S.terms) y β
      ∧ Ols.wrss w (design X S.terms) y β = ip w S.r S.r
      ∧ Ols.resid (design X S.terms) y β = S.r := by
  obtain ⟨h1, h2, h3, _⟩ := hS
  have hX : ∀ j, (fun i => design X S.terms i j) ∈ span S.Q := fun j => by
    rw [h2]; exact mem_span (List.mem_map.mpr ⟨S.terms.get j, List.get_mem _ _, rfl⟩)
  have hQX : ∀ q ∈ S.Q, ∃ b : Fin S.terms.length → K, ∀ i, q i = Ols.fit (design X S.terms) b i :=
    fun q hq => mem_span_design X S.terms (h2 ▸ mem_span hq)
  obtain ⟨β, hβ1, hβ2, hβ3⟩ := RR.Ares.exists_isOLS (fun i => (hw i).le) h1 hX hQX y
  exact ⟨β, hβ1, by rw [hβ2, h3]; rfl, by rw [hβ3, h3]⟩

/-- In a valid state the score of a candidate pair of columns is the drop in
the residual sum of squares from adding both to the model. -/
theorem State.Valid.scanGain_eq_rss {w : Fin n → K} {X : Fin n → Fin p → K} {y : Fin n → K}
    {S : State n p K} (hS : S.Valid w X y) (cp cm : Fin n → K) :
    scanGain w S.Q S.r cp cm = rss w S.Q y - rss w (push w (push w S.Q cp) cm) y := by
  rw [scanGain_eq hS.1 hS.resid_orth, hS.2.2.1, pairGain_eq_rss hS.1]

/-- Adding a term never raises the residual sum of squares. -/
theorem append_rss_le {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {S : State n p K} (hS : S.Valid w X y) (T : Term (Fin p) K) :
    ip w (S.append w X T).r (S.append w X T).r ≤ ip w S.r S.r := by
  have hS' := append_valid hw hS T
  rw [hS'.rss_eq, hS.rss_eq]
  have hQ : (S.append w X T).Q = push w S.Q (col X T) := by
    unfold State.append push; split_ifs <;> rfl
  rw [hQ]
  exact rss_push_le (fun i => (hw i).le) hS.1 _ _

/-- The hinge column the knot scan scores is the column of the child term. -/
theorem col_update (X : Fin n → Fin p → K) (T : Term (Fin p) K) {v : Fin p}
    (hv : T v = .none) (f : Factor K) :
    col X (Function.update T v f) = fun i => col X T i * f.eval (X i v) := by
  funext i; exact Term.eval_update T hv f (X i)

/-! ### What the tie band costs -/

/-- When scores are exactly tied or separated by more than the bands, a step
chooses the candidate with the largest score, ties going to the lower
predictor, then the smaller knot, then the earlier parent. -/
theorem choose_eq_firstBest {P : Params K} (hK : 0 ≤ P.knotTol) (hT : 0 ≤ P.tieTol)
    (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K)
    (hk : ∀ g ∈ pairGroups P w X S, Separated P.knotTol g)
    (hp : Separated P.tieTol (pairWinners P w X S)) :
    choose P w X S = firstBest better (cands P w X S) :=
  twoStage_eq_flat hK hT _ hk hp

/-- With both bands 0 the choice is the exact rule. -/
theorem choose_eq_firstBest_zero {P : Params K} (hK : P.knotTol = 0) (hT : P.tieTol = 0)
    (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    choose P w X S = firstBest better (cands P w X S) := by
  apply choose_eq_firstBest (hK ▸ le_refl _) (hT ▸ le_refl _)
  · intro g _; rw [hK]; exact separated_zero g
  · rw [hT]; exact separated_zero _

theorem mem_scanPair {w : Fin n → K} {X : Fin n → Fin p → K} {S : State n p K} {m : ℕ}
    {T : Term (Fin p) K} {v : Fin p} {es ms : ℕ} {c : Cand p K}
    (hc : c ∈ scanPair w X S m T v es ms) :
    c.red = scanGain w S.Q S.r (fun i => col X T i * hingeP (X i v) c.cut)
        (fun i => col X T i * hingeM (X i v) c.cut) ∧ c.var = v ∧ c.parent = m := by
  obtain ⟨t, _, rfl⟩ := List.mem_map.mp hc
  exact ⟨rfl, rfl, rfl⟩

theorem mem_pairGroups {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {S : State n p K}
    {g : List (Cand p K)} (hg : g ∈ pairGroups P w X S) :
    ∃ m v es, g = scanPair w X S m (S.terms.getD m Term.one) v es P.minspan := by
  unfold pairGroups at hg
  obtain ⟨m, _, hm⟩ := List.mem_flatMap.mp hg
  by_cases hd : (S.terms.getD m Term.one).degree < P.degree
  · rw [ite_eq_left hd] at hm
    obtain ⟨v, _, rfl⟩ := List.mem_map.mp hm
    exact ⟨m, v, _, rfl⟩
  · rw [ite_eq_right hd] at hm
    simp at hm

/-- The columns of a candidate: its parent's column times the two hinges. -/
def Cand.colP (X : Fin n → Fin p → K) (S : State n p K) (c : Cand p K) : Fin n → K :=
  fun i => col X (S.terms.getD c.parent Term.one) i * hingeP (X i c.var) c.cut

def Cand.colM (X : Fin n → Fin p → K) (S : State n p K) (c : Cand p K) : Fin n → K :=
  fun i => col X (S.terms.getD c.parent Term.one) i * hingeM (X i c.var) c.cut

/-- The residual sum of squares after adding both columns of a candidate. -/
def Cand.rssAfter (w : Fin n → K) (X : Fin n → Fin p → K) (y : Fin n → K) (S : State n p K)
    (c : Cand p K) : K :=
  rss w (push w (push w S.Q (c.colP X S)) (c.colM X S)) y

/-- In a valid state the score of every candidate of a step is the drop in the
residual sum of squares from adding its two columns. -/
theorem cands_red_eq_rss {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K} {y : Fin n → K}
    {S : State n p K} (hS : S.Valid w X y) {c : Cand p K} (hc : c ∈ cands P w X S) :
    c.red = ip w S.r S.r - c.rssAfter w X y S := by
  obtain ⟨g, hg, hcg⟩ := List.mem_flatten.mp hc
  obtain ⟨m, v, es, rfl⟩ := mem_pairGroups hg
  obtain ⟨h1, h2, h3⟩ := mem_scanPair hcg
  rw [h1, hS.scanGain_eq_rss, hS.rss_eq]
  subst h2 h3
  rfl

theorem choose_mem_cands {P : Params K} {w : Fin n → K} {X : Fin n → Fin p → K}
    {S : State n p K} {b : Cand p K} (hb : choose P w X S = some b) : b ∈ cands P w X S := by
  obtain ⟨g, hg, hbg⟩ := List.mem_filterMap.mp (bandBest_mem hb)
  exact List.mem_flatten.mpr ⟨g, hg, bandBest_mem hbg⟩

/-- What the tie bands cost: the candidate a step chooses lowers the residual
sum of squares by at least `(1 - tieTol) (1 - knotTol)` times the drop of any
other candidate of the step, in particular of the best one. With the code's
`1e-6` and `1e-9` the chosen pair is within about a millionth of the best
possible drop. -/
theorem chosen_rss {P : Params K} (hK : 0 ≤ P.knotTol) (hK1 : P.knotTol ≤ 1) (hT : 0 ≤ P.tieTol)
    (hT1 : P.tieTol ≤ 1) {w : Fin n → K} (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K}
    {y : Fin n → K} {S : State n p K} (hS : S.Valid w X y) {b : Cand p K}
    (hb : choose P w X S = some b) {c : Cand p K} (hc : c ∈ cands P w X S) :
    (1 - P.tieTol) * ((1 - P.knotTol) * (ip w S.r S.r - c.rssAfter w X y S))
      ≤ ip w S.r S.r - b.rssAfter w X y S := by
  rw [← cands_red_eq_rss hS hc, ← cands_red_eq_rss hS (choose_mem_cands hb)]
  obtain ⟨g, hg, hcg⟩ := List.mem_flatten.mp hc
  refine twoStage_red hK hK1 hT hT1 hb hg hcg ?_
  rw [cands_red_eq_rss hS hc, hS.rss_eq, sub_nonneg, Cand.rssAfter]
  have hw' : ∀ i, 0 ≤ w i := fun i => (hw i).le
  exact le_trans (rss_push_le hw' (orth_push hS.1 _) _ _) (rss_push_le hw' hS.1 _ _)

/-- In exact arithmetic the test for an exactly fitted response is implied by
the test on the score: when the residual sum of squares is zero every
candidate has score zero and `stepRaw` stops as well. -/
theorem stepRaw_of_rss_zero {P : Params K} {w : Fin n → K} (hw : ∀ i, 0 < w i)
    {X : Fin n → Fin p → K} {rss0 : K} {S : State n p K} (h : ip w S.r S.r ≤ 0) :
    stepRaw P w X rss0 S = none := by
  have hr : S.r = 0 :=
    ip_self_eq_zero hw (le_antisymm h (ip_self_nonneg (fun i => (hw i).le) _))
  unfold stepRaw
  cases hc : choose P w X S with
  | none => rfl
  | some b =>
    have hb := choose_mem_cands hc
    obtain ⟨g, hg, hbg⟩ := List.mem_flatten.mp hb
    obtain ⟨m, v, es, rfl⟩ := mem_pairGroups hg
    obtain ⟨h1, _, _⟩ := mem_scanPair hbg
    have h0 : b.red = 0 := by
      rw [h1, hr]; unfold scanGain gs2
      simp
    simp only [h0, le_refl, ↓reduceIte]

/-- Hence with `exactTol = 0` the step is `stepRaw`: the tolerance is the only
difference between the two. -/
theorem step_eq_stepRaw_zero {P : Params K} (hP : P.exactTol = 0) {w : Fin n → K}
    (hw : ∀ i, 0 < w i) {X : Fin n → Fin p → K} {rss0 : K} {S : State n p K} :
    step P w X rss0 S = stepRaw P w X rss0 S := by
  by_cases h : ip w S.r S.r ≤ 0
  · rw [stepRaw_of_rss_zero hw h]
    exact step_exact (by rw [hP, zero_mul]; exact h)
  · refine step_eq_stepRaw (by rw [hP, zero_mul]; exact not_le.mp h) fun b _ => ?_
    rw [hP, zero_mul]
    exact le_or_gt _ _

end RR.Ares
