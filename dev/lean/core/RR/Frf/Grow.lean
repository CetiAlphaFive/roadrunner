import RR.Frf.Criterion

/-!
# `frf()`: the specification of one grown tree

A tree of the forest is grown by `TreeBuilder::process` (src/frf_grow.cpp).
Two things in it are random: the candidate predictors drawn at each node, and
the choice between candidates whose criteria tie (and between tied classes in
a leaf). The specification is therefore a **relation** `IsGrown`: "this tree
is one the engine may grow from this bag when these candidates are drawn",
and not a function. With no ties, exactly one tree satisfies it.

What the engine does at a node holding the in-bag rows `s` at depth `d`
(numeric predictors without missing values, the default exhaustive search):

* the node is a leaf when its in-bag size is at most `min.node.size`, when
  `max.depth` is positive and `d ≥ max.depth`, or when all its rows have the
  same response (`Stops`);
* otherwise, for every candidate predictor `j` the distinct values of `j`
  among the rows of the node are scanned in increasing order; a pair of
  adjacent values `lo < hi` gives the split "rows with `x j ≤ lo` left, the
  others right", admissible when both sides have in-bag size at least
  `min.bucket` (`Admissible`);
* with no admissible split the node is a leaf (`NoSplit`); a split is **not**
  required to improve the criterion (a decrease of zero is accepted);
* otherwise a split with the largest criterion is taken (`IsBest`; between
  ties, at random), and stored as the predictor and the value
  `lo + (hi - lo) / 2` (`Split.value`); a row goes left when `x j ≤ value`
  (`dec`).

The task (regression, classification, probability) enters only through the
criterion, the purity test and the leaf value (`Task`).

Main results

* `IsBest.all_thresholds`: the stored split beats every admissible split
  "`x j ≤ t`" of every candidate predictor at **every** threshold `t`, not
  only at the scanned ones;
* `IsGrown.leafOK_cell`, `IsGrown.cell_nonempty`: the leaf any point reaches
  holds the leaf value of the rows of the bag routed to it, and holds at
  least one row;
* `IsGrown.transfer`: a tree stays a grown tree when the task is replaced by
  one that orders the splits in the same way (used for affine changes of the
  response, class renaming, and the response of an out-of-bag row);
* `IsGrown.strictMono`, `route_strictMono`: strictly increasing
  transformations of the predictors move the thresholds and nothing else;
* `IsGrown.decSum_eq`, `sum_impVar`, `IsGrown.impVar_nonneg`: the criteria of
  the splits of a tree add up to the impurity of the root minus that of the
  leaves; the impurity importance of each predictor is non-negative.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Frf

open Finset RR.Cart

variable {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]
variable {ι : Type*} [DecidableEq ι] {J : Type*} [DecidableEq J] {V V' : Type*}

/-- A split as the search finds it: predictor `var` and two adjacent values
`lo < hi` of it in the node (`ch.a`, `ch.b`). -/
structure Split (J α : Type*) where
  var : J
  lo : α
  hi : α
  deriving DecidableEq

/-- The stored split value: `midpoint(lo, hi) = lo + (hi - lo) / 2`. -/
def Split.value (sp : Split J α) : α := sp.lo + (sp.hi - sp.lo) / 2

/-- The routing rule: left when `x[var] ≤ value`. -/
def dec (sp : Split J α) (x : J → α) : Bool := decide (x sp.var ≤ sp.value)

/-- `min.node.size`, `min.bucket`, `max.depth` (0: unlimited). -/
structure Params where
  minNode : ℕ
  minBucket : ℕ
  maxDepth : ℕ

/-- What distinguishes the kinds of forest: the split criterion of a node
split into two sets of rows, the purity test and the admissible leaf
values. -/
structure Task (ι V α : Type*) where
  crit : Finset ι → Finset ι → α
  pure : Finset ι → Prop
  leafOK : Finset ι → V → Prop
  [decPure : DecidablePred pure]
  [decLeaf : ∀ s, DecidablePred (leafOK s)]

attribute [instance] Task.decPure Task.decLeaf

/-- The rows of `s` with `x j ≤ v`. -/
def lowSide (X : ι → J → α) (s : Finset ι) (j : J) (v : α) : Finset ι :=
  s.filter fun i => X i j ≤ v

/-- The rows of `s` with `x j > v`. -/
def highSide (X : ι → J → α) (s : Finset ι) (j : J) (v : α) : Finset ι :=
  s.filter fun i => ¬ X i j ≤ v

theorem lowSide_subset (X : ι → J → α) (s : Finset ι) (j : J) (v : α) : lowSide X s j v ⊆ s :=
  Finset.filter_subset _ _

theorem highSide_subset (X : ι → J → α) (s : Finset ι) (j : J) (v : α) : highSide X s j v ⊆ s :=
  Finset.filter_subset _ _

theorem low_union_high (X : ι → J → α) (s : Finset ι) (j : J) (v : α) :
    lowSide X s j v ∪ highSide X s j v = s := Finset.filter_union_filter_not_eq _ s

theorem low_disjoint_high (X : ι → J → α) (s : Finset ι) (j : J) (v : α) :
    Disjoint (lowSide X s j v) (highSide X s j v) := Finset.disjoint_filter_filter_not s s _

theorem filter_dec (X : ι → J → α) (s : Finset ι) (sp : Split J α) :
    (s.filter fun i => dec sp (X i) = true) = lowSide X s sp.var sp.value := by
  simp [lowSide, dec]

theorem filter_not_dec (X : ι → J → α) (s : Finset ι) (sp : Split J α) :
    (s.filter fun i => ¬ dec sp (X i) = true) = highSide X s sp.var sp.value := by
  simp [highSide, dec]

/-- Both sides hold a row and have in-bag size at least `min.bucket`. -/
def Admissible (c : ι → ℕ) (P : Params) (L R : Finset ι) : Prop :=
  L.Nonempty ∧ R.Nonempty ∧ P.minBucket ≤ nb c L ∧ P.minBucket ≤ nb c R

instance (c : ι → ℕ) (P : Params) (L R : Finset ι) : Decidable (Admissible c P L R) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _ ∧ _))

/-- The node is not searched: the test at the top of `process`. -/
def Stops (T : Task ι V α) (c : ι → ℕ) (P : Params) (d : ℕ) (s : Finset ι) : Prop :=
  nb c s ≤ P.minNode ∨ (0 < P.maxDepth ∧ P.maxDepth ≤ d) ∨ T.pure s

instance (T : Task ι V α) (c : ι → ℕ) (P : Params) (d : ℕ) (s : Finset ι) :
    Decidable (Stops T c P d s) :=
  inferInstanceAs (Decidable (_ ∨ _ ∨ _))

/-- No candidate predictor has an admissible split (`cands_.empty()`). -/
def NoSplit (X : ι → J → α) (c : ι → ℕ) (P : Params) (J' : Finset J) (s : Finset ι) : Prop :=
  ∀ j ∈ J', ∀ i ∈ s, ¬ Admissible c P (lowSide X s j (X i j)) (highSide X s j (X i j))

instance (X : ι → J → α) (c : ι → ℕ) (P : Params) (J' : Finset J) (s : Finset ι) :
    Decidable (NoSplit X c P J' s) :=
  inferInstanceAs (Decidable (∀ j ∈ J', ∀ i ∈ s, _))

/-- `lo < hi` are values of the predictor among the rows of the node, with
no row of the node strictly between them. -/
def Adjacent (X : ι → J → α) (s : Finset ι) (sp : Split J α) : Prop :=
  (∃ i ∈ s, X i sp.var = sp.lo) ∧ (∃ i ∈ s, X i sp.var = sp.hi) ∧ sp.lo < sp.hi ∧
    ∀ i ∈ s, X i sp.var ≤ sp.lo ∨ sp.hi ≤ X i sp.var

instance (X : ι → J → α) (s : Finset ι) (sp : Split J α) : Decidable (Adjacent X s sp) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _ ∧ _))

/-- **Local optimality of a stored split**: it is on a candidate predictor,
between adjacent values of the node, admissible, and no admissible split of a
candidate predictor at a value of the node has a strictly larger criterion. -/
def IsBest (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params) (J' : Finset J)
    (s : Finset ι) (sp : Split J α) : Prop :=
  sp.var ∈ J' ∧ Adjacent X s sp ∧
    Admissible c P (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value) ∧
    ∀ j ∈ J', ∀ i ∈ s, Admissible c P (lowSide X s j (X i j)) (highSide X s j (X i j)) →
      T.crit (lowSide X s j (X i j)) (highSide X s j (X i j)) ≤
        T.crit (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value)

instance (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params) (J' : Finset J)
    (s : Finset ι) (sp : Split J α) : Decidable (IsBest T X c P J' s sp) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _ ∧ ∀ j ∈ J', ∀ i ∈ s, _))

/-- **The tree is one the engine may grow** on the rows `s` at depth `d`,
when `cand π` is the set of candidate predictors drawn at the node reached
from here by the path `π` (`true`: left). -/
def IsGrown (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params) :
    (List Bool → Finset J) → ℕ → Cart.Tree (Split J α) V → Finset ι → Prop
  | cand, d, .leaf v, s => (Stops T c P d s ∨ NoSplit X c P (cand []) s) ∧ T.leafOK s v
  | cand, d, .node sp l r, s =>
    ¬ Stops T c P d s ∧ IsBest T X c P (cand []) s sp ∧
      IsGrown T X c P (fun π => cand (true :: π)) (d + 1) l (lowSide X s sp.var sp.value) ∧
      IsGrown T X c P (fun π => cand (false :: π)) (d + 1) r (highSide X s sp.var sp.value)

instance IsGrown.decidable (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params) :
    ∀ (cand : List Bool → Finset J) (d : ℕ) (t : Cart.Tree (Split J α) V) (s : Finset ι),
      Decidable (IsGrown T X c P cand d t s)
  | cand, d, .leaf v, s =>
    inferInstanceAs (Decidable ((Stops T c P d s ∨ NoSplit X c P (cand []) s) ∧ T.leafOK s v))
  | cand, d, .node sp l r, s =>
    @instDecidableAnd _ _ inferInstance
      (@instDecidableAnd _ _ inferInstance
        (@instDecidableAnd _ _
          (IsGrown.decidable T X c P (fun π => cand (true :: π)) (d + 1) l _)
          (IsGrown.decidable T X c P (fun π => cand (false :: π)) (d + 1) r _)))

/-! ### The split value and the thresholds -/

theorem Split.lo_le_value {sp : Split J α} (h : sp.lo < sp.hi) : sp.lo ≤ sp.value := by
  unfold Split.value; linarith

theorem Split.value_lt_hi {sp : Split J α} (h : sp.lo < sp.hi) : sp.value < sp.hi := by
  unfold Split.value; linarith

theorem Adjacent.le_value_iff {X : ι → J → α} {s : Finset ι} {sp : Split J α}
    (h : Adjacent X s sp) {i : ι} (hi : i ∈ s) : X i sp.var ≤ sp.value ↔ X i sp.var ≤ sp.lo := by
  obtain ⟨_, _, hlt, hadj⟩ := h
  constructor
  · intro hv
    rcases hadj i hi with h1 | h1
    · exact h1
    · exact absurd (lt_of_lt_of_le (Split.value_lt_hi hlt) h1) (not_lt.2 hv)
  · exact fun h1 => h1.trans (Split.lo_le_value hlt)

/-- The midpoint and the lower value send the same rows of the node left. -/
theorem Adjacent.lowSide_value {X : ι → J → α} {s : Finset ι} {sp : Split J α}
    (h : Adjacent X s sp) : lowSide X s sp.var sp.value = lowSide X s sp.var sp.lo :=
  Finset.filter_congr fun i hi => h.le_value_iff hi

theorem Adjacent.highSide_value {X : ι → J → α} {s : Finset ι} {sp : Split J α}
    (h : Adjacent X s sp) : highSide X s sp.var sp.value = highSide X s sp.var sp.lo :=
  Finset.filter_congr fun i hi => not_congr (h.le_value_iff hi)

/-- A split at any threshold `t` that leaves a row on the low side is the
split at a value of the node. -/
theorem lowSide_eq_at_row (X : ι → J → α) (s : Finset ι) (j : J) (t : α)
    (h : (lowSide X s j t).Nonempty) :
    ∃ i ∈ s, lowSide X s j t = lowSide X s j (X i j) ∧
      highSide X s j t = highSide X s j (X i j) := by
  obtain ⟨i, hi, hmax⟩ := Finset.exists_max_image _ (fun i => X i j) h
  have hi' := Finset.mem_filter.1 hi
  have hiff : ∀ i' ∈ s, (X i' j ≤ t ↔ X i' j ≤ X i j) := fun i' hi's =>
    ⟨fun h1 => hmax i' (Finset.mem_filter.2 ⟨hi's, h1⟩), fun h1 => h1.trans hi'.2⟩
  refine ⟨i, hi'.1, Finset.filter_congr hiff, Finset.filter_congr fun i' hi's => ?_⟩
  rw [hiff i' hi's]

/-- **The stored split is the best over all thresholds**: every admissible
split "`x j ≤ t`" of a candidate predictor, at any `t`, has a criterion at
most that of the stored split. -/
theorem IsBest.all_thresholds {T : Task ι V α} {X : ι → J → α} {c : ι → ℕ} {P : Params}
    {J' : Finset J} {s : Finset ι} {sp : Split J α} (h : IsBest T X c P J' s sp)
    {j : J} (hj : j ∈ J') (t : α)
    (ha : Admissible c P (lowSide X s j t) (highSide X s j t)) :
    T.crit (lowSide X s j t) (highSide X s j t) ≤
      T.crit (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value) := by
  obtain ⟨i, hi, h1, h2⟩ := lowSide_eq_at_row X s j t ha.1
  rw [h1, h2] at ha ⊢
  exact h.2.2.2 j hj i hi ha

/-! ### Leaves -/

theorem cell_leaf (X : ι → J → α) (s : Finset ι) (v : V) :
    Cart.Tree.cell dec (Cart.Tree.leaf v : Cart.Tree (Split J α) V) X s [] = s := by
  simp [Cart.Tree.cell, Cart.Tree.route]

theorem cell_node_true (X : ι → J → α) (s : Finset ι) (sp : Split J α)
    (l r : Cart.Tree (Split J α) V) (π : List Bool) :
    Cart.Tree.cell dec (Cart.Tree.node sp l r) X s (true :: π) =
      Cart.Tree.cell dec l X (lowSide X s sp.var sp.value) π := by
  ext i
  simp only [Cart.Tree.cell, lowSide, Finset.mem_filter, Cart.Tree.route, dec]
  by_cases h : X i sp.var ≤ sp.value <;> simp [h]

theorem cell_node_false (X : ι → J → α) (s : Finset ι) (sp : Split J α)
    (l r : Cart.Tree (Split J α) V) (π : List Bool) :
    Cart.Tree.cell dec (Cart.Tree.node sp l r) X s (false :: π) =
      Cart.Tree.cell dec r X (highSide X s sp.var sp.value) π := by
  ext i
  simp only [Cart.Tree.cell, highSide, Finset.mem_filter, Cart.Tree.route, dec]
  by_cases h : X i sp.var ≤ sp.value <;> simp [h]

/-- The rows of the bag that share the leaf of the point `x`. -/
def leafRows (t : Cart.Tree (Split J α) V) (X : ι → J → α) (s : Finset ι) (x : J → α) : Finset ι :=
  Cart.Tree.cell dec t X s (t.route dec x)

theorem leafRows_subset (t : Cart.Tree (Split J α) V) (X : ι → J → α) (s : Finset ι) (x : J → α) :
    leafRows t X s x ⊆ s := Finset.filter_subset _ _

theorem mem_leafRows {t : Cart.Tree (Split J α) V} {X : ι → J → α} {s : Finset ι} {x : J → α}
    {i : ι} : i ∈ leafRows t X s x ↔ i ∈ s ∧ t.route dec (X i) = t.route dec x := by
  simp [leafRows, Cart.Tree.cell]

theorem leafRows_node (X : ι → J → α) (s : Finset ι) (sp : Split J α)
    (l r : Cart.Tree (Split J α) V) (x : J → α) :
    leafRows (Cart.Tree.node sp l r) X s x =
      if dec sp x = true then leafRows l X (lowSide X s sp.var sp.value) x
      else leafRows r X (highSide X s sp.var sp.value) x := by
  unfold leafRows
  by_cases h : dec sp x = true
  · simp only [Cart.Tree.route, h, ite_true]; exact cell_node_true X s sp l r _
  · simp only [Cart.Tree.route, h]; exact cell_node_false X s sp l r _

variable {T : Task ι V α} {X : ι → J → α} {c : ι → ℕ} {P : Params}

/-- **The value of the leaf a point reaches is a leaf value of the rows of
the bag routed to that leaf.** -/
theorem IsGrown.leafOK_cell : ∀ {cand : List Bool → Finset J} {d : ℕ}
    {t : Cart.Tree (Split J α) V} {s : Finset ι}, IsGrown T X c P cand d t s → ∀ x : J → α,
    T.leafOK (leafRows t X s x) (t.predict dec x)
  | cand, d, .leaf v, s, h, x => by
    simpa [leafRows, Cart.Tree.route, Cart.Tree.predict, Cart.Tree.cell] using h.2
  | cand, d, .node sp l r, s, h, x => by
    rw [leafRows_node]
    by_cases hd : dec sp x = true
    · simpa [Cart.Tree.predict, hd] using h.2.2.1.leafOK_cell x
    · simpa [Cart.Tree.predict, hd] using h.2.2.2.leafOK_cell x

/-- Every leaf of a grown tree holds a row of the bag. -/
theorem IsGrown.cell_nonempty : ∀ {cand : List Bool → Finset J} {d : ℕ}
    {t : Cart.Tree (Split J α) V} {s : Finset ι}, IsGrown T X c P cand d t s → s.Nonempty →
    ∀ x : J → α, (leafRows t X s x).Nonempty
  | cand, d, .leaf v, s, h, hs, x => by
    simpa [leafRows, Cart.Tree.route, Cart.Tree.cell] using hs
  | cand, d, .node sp l r, s, h, hs, x => by
    rw [leafRows_node]
    by_cases hd : dec sp x = true
    · simpa [hd] using h.2.2.1.cell_nonempty h.2.1.2.2.1.1 x
    · simpa [hd] using h.2.2.2.cell_nonempty h.2.1.2.2.1.2.1 x

/-! ### Replacing the task -/

@[simp] theorem route_mapV (g : V → V') (t : Cart.Tree (Split J α) V) (x : J → α) :
    (t.mapV g).route dec x = t.route dec x := by
  induction t with
  | leaf v => rfl
  | node sp l r hl hr => simp [Cart.Tree.mapV, Cart.Tree.route, hl, hr]

@[simp] theorem predict_mapV (g : V → V') (t : Cart.Tree (Split J α) V) (x : J → α) :
    (t.mapV g).predict dec x = g (t.predict dec x) := by
  induction t with
  | leaf v => rfl
  | node sp l r hl hr =>
    by_cases h : dec sp x = true <;> simp [Cart.Tree.mapV, Cart.Tree.predict, h, hl, hr]

@[simp] theorem mapV_id (t : Cart.Tree (Split J α) V) : t.mapV id = t := by
  induction t with
  | leaf v => rfl
  | node sp l r hl hr => simp [Cart.Tree.mapV, hl, hr]

/-- **A grown tree stays a grown tree under a change of task that keeps the
order of the splits.** If on the rows of the node the two criteria order
every pair of splits in the same way, the purity tests agree, and `g` turns
leaf values of the first task into leaf values of the second, then `g`
applied to the leaves of a tree grown for the first task gives a tree grown
for the second. -/
theorem IsGrown.transfer {T' : Task ι V' α} (g : V → V') :
    ∀ {cand : List Bool → Finset J} {d : ℕ} {t : Cart.Tree (Split J α) V} {s : Finset ι},
    s.Nonempty →
    (∀ L R L' R' : Finset ι, L ⊆ s → R ⊆ s → L' ⊆ s → R' ⊆ s → L.Nonempty → R.Nonempty →
      L'.Nonempty → R'.Nonempty → Disjoint L R → Disjoint L' R' →
      (T.crit L R ≤ T.crit L' R' ↔ T'.crit L R ≤ T'.crit L' R')) →
    (∀ u, u ⊆ s → u.Nonempty → (T.pure u ↔ T'.pure u)) →
    (∀ u, u ⊆ s → u.Nonempty → ∀ v, T.leafOK u v → T'.leafOK u (g v)) →
    IsGrown T X c P cand d t s → IsGrown T' X c P cand d (t.mapV g) s
  | cand, d, .leaf v, s, hs, hc, hp, hl, h => by
    refine ⟨?_, hl s subset_rfl hs v h.2⟩
    rcases h.1 with h1 | h1
    · left
      rcases h1 with h2 | h2 | h2
      · exact Or.inl h2
      · exact Or.inr (Or.inl h2)
      · exact Or.inr (Or.inr ((hp s subset_rfl hs).1 h2))
    · exact Or.inr h1
  | cand, d, .node sp l r, s, hs, hc, hp, hl, h => by
    obtain ⟨hst, hb, hgl, hgr⟩ := h
    have hLs := lowSide_subset X s sp.var sp.value
    have hRs := highSide_subset X s sp.var sp.value
    obtain ⟨hv, hadj, hadm, hopt⟩ := hb
    refine ⟨?_, ⟨hv, hadj, hadm, ?_⟩, ?_, ?_⟩
    · rintro (h2 | h2 | h2)
      · exact hst (Or.inl h2)
      · exact hst (Or.inr (Or.inl h2))
      · exact hst (Or.inr (Or.inr ((hp s subset_rfl hs).2 h2)))
    · intro j hj i hi ha
      exact (hc _ _ _ _ (lowSide_subset X s j _) (highSide_subset X s j _) hLs hRs ha.1 ha.2.1
        hadm.1 hadm.2.1 (low_disjoint_high X s j _) (low_disjoint_high X s _ _)).1
        (hopt j hj i hi ha)
    · exact IsGrown.transfer g hadm.1
        (fun L R L' R' h1 h2 h3 h4 => hc L R L' R' (h1.trans hLs) (h2.trans hLs) (h3.trans hLs)
          (h4.trans hLs))
        (fun u hu => hp u (hu.trans hLs)) (fun u hu => hl u (hu.trans hLs)) hgl
    · exact IsGrown.transfer g hadm.2.1
        (fun L R L' R' h1 h2 h3 h4 => hc L R L' R' (h1.trans hRs) (h2.trans hRs) (h3.trans hRs)
          (h4.trans hRs))
        (fun u hu => hp u (hu.trans hRs)) (fun u hu => hl u (hu.trans hRs)) hgr

/-! ### Strictly increasing transformations of the predictors -/

/-- The split found on transformed predictors: the same predictor, the
transformed pair of adjacent values (so a new midpoint). -/
def Split.map (f : J → α → α) (sp : Split J α) : Split J α :=
  ⟨sp.var, f sp.var sp.lo, f sp.var sp.hi⟩

theorem lowSide_map {f : J → α → α} (hf : ∀ j, StrictMono (f j)) (X : ι → J → α)
    (s : Finset ι) (j : J) (v : α) :
    lowSide (fun i j => f j (X i j)) s j (f j v) = lowSide X s j v :=
  Finset.filter_congr fun i _ => (hf j).le_iff_le

theorem highSide_map {f : J → α → α} (hf : ∀ j, StrictMono (f j)) (X : ι → J → α)
    (s : Finset ι) (j : J) (v : α) :
    highSide (fun i j => f j (X i j)) s j (f j v) = highSide X s j v :=
  Finset.filter_congr fun i _ => not_congr (hf j).le_iff_le

theorem Adjacent.map {f : J → α → α} (hf : ∀ j, StrictMono (f j)) {X : ι → J → α}
    {s : Finset ι} {sp : Split J α} (h : Adjacent X s sp) :
    Adjacent (fun i j => f j (X i j)) s (sp.map f) := by
  obtain ⟨⟨i, hi, h1⟩, ⟨i', hi', h2⟩, hlt, hadj⟩ := h
  refine ⟨⟨i, hi, by simp [Split.map, h1]⟩, ⟨i', hi', by simp [Split.map, h2]⟩, hf _ hlt, ?_⟩
  intro k hk
  rcases hadj k hk with h3 | h3
  · exact Or.inl ((hf _).le_iff_le.2 h3)
  · exact Or.inr ((hf _).le_iff_le.2 h3)

theorem Adjacent.lowSide_map_value {f : J → α → α} (hf : ∀ j, StrictMono (f j))
    {X : ι → J → α} {s : Finset ι} {sp : Split J α} (h : Adjacent X s sp) :
    lowSide (fun i j => f j (X i j)) s (sp.map f).var (sp.map f).value =
      lowSide X s sp.var sp.value := by
  rw [(h.map hf).lowSide_value, h.lowSide_value]
  exact lowSide_map hf X s sp.var sp.lo

theorem Adjacent.highSide_map_value {f : J → α → α} (hf : ∀ j, StrictMono (f j))
    {X : ι → J → α} {s : Finset ι} {sp : Split J α} (h : Adjacent X s sp) :
    highSide (fun i j => f j (X i j)) s (sp.map f).var (sp.map f).value =
      highSide X s sp.var sp.value := by
  rw [(h.map hf).highSide_value, h.highSide_value]
  exact highSide_map hf X s sp.var sp.lo

/-- **Invariance to strictly increasing transformations of the predictors**
(given the same candidates): the tree with the same predictors, the
transformed pairs of adjacent values and the same leaves is a grown tree of
the transformed data, and every node holds the same rows. -/
theorem IsGrown.strictMono {f : J → α → α} (hf : ∀ j, StrictMono (f j)) :
    ∀ {cand : List Bool → Finset J} {d : ℕ} {t : Cart.Tree (Split J α) V} {s : Finset ι},
    IsGrown T X c P cand d t s →
    IsGrown T (fun i j => f j (X i j)) c P cand d (t.mapS (Split.map f)) s
  | cand, d, .leaf v, s, h => by
    refine ⟨?_, h.2⟩
    rcases h.1 with h1 | h1
    · exact Or.inl h1
    · right
      intro j hj i hi
      rw [lowSide_map hf, highSide_map hf]
      exact h1 j hj i hi
  | cand, d, .node sp l r, s, h => by
    obtain ⟨hst, ⟨hv, hadj, hadm, hopt⟩, hgl, hgr⟩ := h
    have e1 := hadj.lowSide_map_value hf
    have e2 := hadj.highSide_map_value hf
    refine ⟨hst, ⟨hv, hadj.map hf, ?_, ?_⟩, ?_, ?_⟩
    · rw [e1, e2]; exact hadm
    · intro j hj i hi
      rw [e1, e2, lowSide_map hf, highSide_map hf]
      exact hopt j hj i hi
    · have := hgl.strictMono hf
      rwa [← e1] at this
    · have := hgr.strictMono hf
      rwa [← e2] at this

/-- Under the same transformation every row of the bag takes the same path. -/
theorem route_strictMono {f : J → α → α} (hf : ∀ j, StrictMono (f j)) :
    ∀ {cand : List Bool → Finset J} {d : ℕ} {t : Cart.Tree (Split J α) V} {s : Finset ι},
    IsGrown T X c P cand d t s → ∀ i ∈ s,
    (t.mapS (Split.map f)).route dec (fun j => f j (X i j)) = t.route dec (X i)
  | cand, d, .leaf v, s, h, i, hi => rfl
  | cand, d, .node sp l r, s, h, i, hi => by
    obtain ⟨hst, ⟨hv, hadj, hadm, hopt⟩, hgl, hgr⟩ := h
    have e1 := hadj.lowSide_map_value hf
    have hd : dec (sp.map f) (fun j => f j (X i j)) = dec sp (X i) := by
      have h1 : i ∈ lowSide (fun i j => f j (X i j)) s (sp.map f).var (sp.map f).value ↔
          i ∈ lowSide X s sp.var sp.value := by rw [e1]
      simp only [lowSide, Finset.mem_filter, hi, true_and] at h1
      simp only [dec]
      exact decide_eq_decide.2 h1
    simp only [Cart.Tree.mapS, Cart.Tree.route, hd]
    by_cases h2 : dec sp (X i) = true
    · have hm : i ∈ lowSide X s sp.var sp.value := by
        simpa [lowSide, hi, dec] using h2
      simp [h2, route_strictMono hf hgl i hm]
    · have hm : i ∈ highSide X s sp.var sp.value := by
        simpa [highSide, hi, dec] using h2
      simp [h2, route_strictMono hf hgr i hm]

/-! ### Impurity importance -/

/-- Sum of the criteria of the splits of a tree (the rows of each node being
those the splits send to it). -/
def decSum (T : Task ι V α) (X : ι → J → α) : Cart.Tree (Split J α) V → Finset ι → α
  | .leaf _, _ => 0
  | .node sp l r, s =>
    T.crit (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value) +
      decSum T X l (lowSide X s sp.var sp.value) + decSum T X r (highSide X s sp.var sp.value)

/-- The criteria of the splits of a tree, parent before children and left
before right (`splitStat` of `treeInfo()` with `node.stats = TRUE`). -/
def critList (T : Task ι V α) (X : ι → J → α) : Cart.Tree (Split J α) V → Finset ι → List α
  | .leaf _, _ => []
  | .node sp l r, s =>
    T.crit (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value) ::
      (critList T X l (lowSide X s sp.var sp.value) ++
        critList T X r (highSide X s sp.var sp.value))

/-- Impurity importance of predictor `j` in one tree: the sum of the criteria
of the splits on `j` (`out.decrease[node]`, summed per variable). -/
def impVar (T : Task ι V α) (X : ι → J → α) (j : J) :
    Cart.Tree (Split J α) V → Finset ι → α
  | .leaf _, _ => 0
  | .node sp l r, s =>
    (if sp.var = j then
        T.crit (lowSide X s sp.var sp.value) (highSide X s sp.var sp.value) else 0) +
      impVar T X j l (lowSide X s sp.var sp.value) + impVar T X j r (highSide X s sp.var sp.value)

/-- The importances of the predictors add up to the sum over all splits. -/
theorem sum_impVar [Fintype J] (T : Task ι V α) (X : ι → J → α)
    (t : Cart.Tree (Split J α) V) (s : Finset ι) : ∑ j, impVar T X j t s = decSum T X t s := by
  induction t generalizing s with
  | leaf v => simp [impVar, decSum]
  | node sp l r hl hr =>
    simp only [impVar, decSum, Finset.sum_add_distrib, hl, hr]
    simp

/-- **The criteria of the splits add up to the impurity of the root minus the
impurities of the leaves**, for any impurity `I` whose decrease the criterion
is. -/
theorem IsGrown.decSum_eq (I : Finset ι → α) :
    ∀ {cand : List Bool → Finset J} {d : ℕ} {t : Cart.Tree (Split J α) V} {s : Finset ι},
    (∀ L R : Finset ι, L ⊆ s → R ⊆ s → L.Nonempty → R.Nonempty → Disjoint L R →
      T.crit L R = I (L ∪ R) - I L - I R) →
    IsGrown T X c P cand d t s →
    decSum T X t s = I s - t.leafSum dec X (fun u _ => I u) s
  | cand, d, .leaf v, s, hI, h => by simp [decSum, Cart.Tree.leafSum]
  | cand, d, .node sp l r, s, hI, h => by
    obtain ⟨hst, ⟨hv, hadj, hadm, hopt⟩, hgl, hgr⟩ := h
    have hLs := lowSide_subset X s sp.var sp.value
    have hRs := highSide_subset X s sp.var sp.value
    have e := hI _ _ hLs hRs hadm.1 hadm.2.1 (low_disjoint_high X s sp.var sp.value)
    rw [low_union_high] at e
    have el := hgl.decSum_eq I (fun L R h1 h2 => hI L R (h1.trans hLs) (h2.trans hLs))
    have er := hgr.decSum_eq I (fun L R h1 h2 => hI L R (h1.trans hRs) (h2.trans hRs))
    simp only [decSum, Cart.Tree.leafSum, filter_dec, filter_not_dec, e, el, er]
    ring

/-- The impurity importance of a predictor in a grown tree is non-negative
when the criterion is non-negative on splits into two non-empty parts. -/
theorem IsGrown.impVar_nonneg (j : J) :
    ∀ {cand : List Bool → Finset J} {d : ℕ} {t : Cart.Tree (Split J α) V} {s : Finset ι},
    (∀ L R : Finset ι, L ⊆ s → R ⊆ s → L.Nonempty → R.Nonempty → Disjoint L R →
      0 ≤ T.crit L R) →
    IsGrown T X c P cand d t s → 0 ≤ impVar T X j t s
  | cand, d, .leaf v, s, hI, h => le_rfl
  | cand, d, .node sp l r, s, hI, h => by
    obtain ⟨hst, ⟨hv, hadj, hadm, hopt⟩, hgl, hgr⟩ := h
    have hLs := lowSide_subset X s sp.var sp.value
    have hRs := highSide_subset X s sp.var sp.value
    have e := hI _ _ hLs hRs hadm.1 hadm.2.1 (low_disjoint_high X s sp.var sp.value)
    have el := hgl.impVar_nonneg j (fun L R h1 h2 => hI L R (h1.trans hLs) (h2.trans hLs))
    have er := hgr.impVar_nonneg j (fun L R h1 h2 => hI L R (h1.trans hRs) (h2.trans hRs))
    simp only [impVar]
    split_ifs <;> linarith

end RR.Frf
