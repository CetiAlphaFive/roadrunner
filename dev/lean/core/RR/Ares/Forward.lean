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
3. Take the candidate with the largest score; ties go to the lower predictor
   index, then the smaller knot, then the earlier parent (`better`,
   `firstBest`). Stop if the best score is not positive.
4. With `auto.linpreds`, if the knot is the first or last candidate knot of
   its (parent, predictor) and the single column `parent * x` gains something
   and the pair is not clearly better (`useLinear`), add that linear term;
   otherwise add the two hinge terms. A column that lies in the span of the
   model is not added (`State.append`).
5. Stop if nothing was added, or if the residual sum of squares fell by less
   than `thresh` times the starting one (the step's terms are kept).

`forward` repeats the step while the model has fewer than `nk - 1` terms.

Not modelled: the Fast-MARS cache (`fast.k`), which rescores only some of the
candidates in a step. The functions here are the search with every candidate
rescored, which is what the code does for `fast.k = 0` and whenever at most
`fast.k` candidates are stale. The automatic `minspan` and `endspan` (formulas
with logarithms) are inputs here.

Proved here: `firstBest_mem`, `firstBest_best`, `firstBest_first` (the selection
rule returns a best candidate, the first among equals); `better` is a strict
total preference (`better_trans`, `not_better_trans`, `not_better_red`);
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

/-- All candidates of a step: parents in model order, predictors in column
order, knots ascending. -/
def cands (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (S : State n p K) :
    List (Cand p K) :=
  (List.range S.terms.length).flatMap fun m =>
    if (S.terms.getD m Term.one).degree < P.degree then
      ((List.finRange p).filter fun v => S.terms.getD m Term.one v = Factor.none).flatMap fun v =>
        scanPair w X S m (S.terms.getD m Term.one) v
          (if 1 ≤ (S.terms.getD m Term.one).degree then P.adjust * P.endspan else P.endspan)
          P.minspan
    else []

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

/-- One forward step. `none`: stop, nothing added. `some (S', go)`: the new
state, and whether the pass goes on (`go = false` when the relative
improvement is below `thresh`). `rss0` is the starting residual sum of
squares. -/
def step (P : Params K) (w : Fin n → K) (X : Fin n → Fin p → K) (rss0 : K) (S : State n p K) :
    Option (State n p K × Bool) :=
  match firstBest better (cands P w X S) with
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
  unfold step at h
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

end RR.Ares
