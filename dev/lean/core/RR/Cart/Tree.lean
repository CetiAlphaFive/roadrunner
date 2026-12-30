import RR.Prelude

/-!
# Binary decision trees

The definitions here are shared by every tree learner: a binary tree with a
split description of type `S` at each internal node and a value of type `V`
at each leaf, the routing of a point to a leaf, the prediction, and the
partition of a set of rows that a tree induces.

A tree does not know how its splits are evaluated: that is the function
`dec : S → X → Bool` (`true` sends the point to the left child). For
`cart()` a split of a numeric predictor is "`x j < cut`" or its negation
(`PredictWorker` in src/cart.cpp).

Main results

* `leafAt_route`: the path taken by a point ends at a leaf, whose value is
  the prediction;
* `inRegion_iff`: a point satisfies the conditions along a root-to-leaf path
  exactly when that is the path it takes, so every point lies in exactly one
  leaf region;
* `biUnion_cell`, `cell_disjoint`, `sum_card_cell`: the leaves partition any
  finite set of rows;
* `sum_predict`, `sum_predict_eq_leafSum`: a sum over the rows of a quantity
  that depends on the prediction is a sum over the leaves of sums over the
  rows of each leaf (in particular, the training risk of a tree is the sum
  of the risks of its leaves).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Cart

open Finset

/-- A binary tree: a value at each leaf, a split description at each internal
node. -/
inductive Tree (S : Type*) (V : Type*) where
  | leaf (v : V) : Tree S V
  | node (s : S) (l r : Tree S V) : Tree S V
  deriving DecidableEq

namespace Tree

variable {S V X ι M S' V' : Type*}

/-- Number of leaves. -/
def numLeaves : Tree S V → ℕ
  | leaf _ => 1
  | node _ l r => l.numLeaves + r.numLeaves

/-- Number of internal nodes (splits). -/
def numSplits : Tree S V → ℕ
  | leaf _ => 0
  | node _ l r => l.numSplits + r.numSplits + 1

/-- Depth: 0 for a single leaf. -/
def depth : Tree S V → ℕ
  | leaf _ => 0
  | node _ l r => max l.depth r.depth + 1

/-- The leaf values, left to right. -/
def leaves : Tree S V → List V
  | leaf v => [v]
  | node _ l r => l.leaves ++ r.leaves

/-- The same tree with the split descriptions replaced. -/
def mapS (f : S → S') : Tree S V → Tree S' V
  | leaf v => leaf v
  | node s l r => node (f s) (l.mapS f) (r.mapS f)

/-- The same tree with the leaf values replaced. -/
def mapV (f : V → V') : Tree S V → Tree S V'
  | leaf v => leaf (f v)
  | node s l r => node s (l.mapV f) (r.mapV f)

/-- The value of the leaf a point is routed to. -/
def predict (dec : S → X → Bool) : Tree S V → X → V
  | leaf v, _ => v
  | node s l r, x => if dec s x then l.predict dec x else r.predict dec x

/-- The path a point takes from the root: `true` for each step to a left
child, `false` for each step to a right child. -/
def route (dec : S → X → Bool) : Tree S V → X → List Bool
  | leaf _, _ => []
  | node s l r, x => if dec s x then true :: l.route dec x else false :: r.route dec x

/-- The leaf value at the end of a path, if the path ends at a leaf. -/
def leafAt : Tree S V → List Bool → Option V
  | leaf v, [] => some v
  | leaf _, _ :: _ => none
  | node _ _ _, [] => none
  | node _ l _, true :: π => l.leafAt π
  | node _ _ r, false :: π => r.leafAt π

/-- The root-to-leaf paths, left to right. -/
def leafPaths : Tree S V → List (List Bool)
  | leaf _ => [[]]
  | node _ l r => l.leafPaths.map (true :: ·) ++ r.leafPaths.map (false :: ·)

/-- `x` satisfies every split condition along the path `π`, and `π` ends at a
leaf: `x` lies in the region of that leaf. -/
def InRegion (dec : S → X → Bool) : Tree S V → List Bool → X → Prop
  | leaf _, [], _ => True
  | leaf _, _ :: _, _ => False
  | node _ _ _, [], _ => False
  | node s l _, true :: π, x => dec s x = true ∧ l.InRegion dec π x
  | node s _ r, false :: π, x => dec s x = false ∧ r.InRegion dec π x

theorem numLeaves_eq (t : Tree S V) : t.numLeaves = t.numSplits + 1 := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr => simp [numLeaves, numSplits, hl, hr]; ring

theorem numLeaves_pos (t : Tree S V) : 0 < t.numLeaves := by
  rw [numLeaves_eq]; exact Nat.succ_pos _

theorem length_leaves (t : Tree S V) : t.leaves.length = t.numLeaves := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr => simp [leaves, numLeaves, hl, hr]

theorem length_leafPaths (t : Tree S V) : t.leafPaths.length = t.numLeaves := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr => simp [leafPaths, numLeaves, hl, hr]

@[simp] theorem numLeaves_mapS (f : S → S') (t : Tree S V) :
    (t.mapS f).numLeaves = t.numLeaves := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr => simp [mapS, numLeaves, hl, hr]

/-- The path a point takes ends at a leaf, and the value there is the
prediction. -/
theorem leafAt_route (dec : S → X → Bool) (t : Tree S V) (x : X) :
    t.leafAt (t.route dec x) = some (t.predict dec x) := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr =>
    by_cases h : dec s x = true <;> simp [route, predict, leafAt, h, hl, hr]

theorem mem_leafPaths {t : Tree S V} {π : List Bool} :
    π ∈ t.leafPaths ↔ (t.leafAt π).isSome = true := by
  induction t generalizing π with
  | leaf v => cases π <;> simp [leafPaths, leafAt]
  | node s l r hl hr =>
    rcases π with _ | ⟨b, π⟩
    · simp [leafPaths, leafAt]
    · cases b <;> simp [leafPaths, leafAt, hl, hr]

/-- The path a point takes is one of the root-to-leaf paths. -/
theorem route_mem_leafPaths (dec : S → X → Bool) (t : Tree S V) (x : X) :
    t.route dec x ∈ t.leafPaths := by
  rw [mem_leafPaths, leafAt_route]; rfl

theorem leafPaths_nodup (t : Tree S V) : t.leafPaths.Nodup := by
  induction t with
  | leaf v => simp [leafPaths]
  | node s l r hl hr =>
    simp only [leafPaths]
    refine List.Nodup.append (hl.map (fun a b h => by simpa using h))
      (hr.map (fun a b h => by simpa using h)) ?_
    intro a ha hb
    simp only [List.mem_map] at ha hb
    obtain ⟨_, _, rfl⟩ := ha
    obtain ⟨_, _, h⟩ := hb
    simp at h

/-- **Every point lies in exactly one leaf region**: `x` satisfies the
conditions along a root-to-leaf path exactly when that path is the one it
takes. -/
theorem inRegion_iff (dec : S → X → Bool) (t : Tree S V) (π : List Bool) (x : X) :
    t.InRegion dec π x ↔ π = t.route dec x := by
  induction t generalizing π with
  | leaf v => cases π <;> simp [InRegion, route]
  | node s l r hl hr =>
    rcases π with _ | ⟨b, π⟩
    · by_cases h : dec s x = true <;> simp [InRegion, route, h]
    · cases b <;> by_cases h : dec s x = true <;> simp [InRegion, route, h, hl, hr]

theorem inRegion_route (dec : S → X → Bool) (t : Tree S V) (x : X) :
    t.InRegion dec (t.route dec x) x := (inRegion_iff dec t _ x).2 rfl

theorem existsUnique_inRegion (dec : S → X → Bool) (t : Tree S V) (x : X) :
    ∃! π, t.InRegion dec π x :=
  ⟨_, inRegion_route dec t x, fun _ h => (inRegion_iff dec t _ x).1 h⟩

/-! ### The partition of a set of rows -/

variable [DecidableEq ι]

/-- The rows of `s` that reach the leaf at the end of path `π`; `x i` is the
point of row `i`. -/
def cell (dec : S → X → Bool) (t : Tree S V) (x : ι → X) (s : Finset ι) (π : List Bool) :
    Finset ι :=
  s.filter fun i => t.route dec (x i) = π

theorem mem_cell {dec : S → X → Bool} {t : Tree S V} {x : ι → X} {s : Finset ι}
    {π : List Bool} {i : ι} :
    i ∈ cell dec t x s π ↔ i ∈ s ∧ t.InRegion dec π (x i) := by
  simp [cell, inRegion_iff, eq_comm]

/-- Different leaves hold different rows. -/
theorem cell_disjoint (dec : S → X → Bool) (t : Tree S V) (x : ι → X) (s : Finset ι)
    {π π' : List Bool} (h : π ≠ π') :
    Disjoint (cell dec t x s π) (cell dec t x s π') := by
  rw [Finset.disjoint_left]
  intro i hi hi'
  simp only [cell, mem_filter] at hi hi'
  exact h (hi.2.symm.trans hi'.2)

/-- Every row is in some leaf. -/
theorem biUnion_cell (dec : S → X → Bool) (t : Tree S V) (x : ι → X) (s : Finset ι) :
    t.leafPaths.toFinset.biUnion (cell dec t x s) = s := by
  ext i
  simp only [mem_biUnion, List.mem_toFinset, cell, mem_filter]
  exact ⟨fun ⟨_, _, h, _⟩ => h, fun h => ⟨_, route_mem_leafPaths dec t (x i), h, rfl⟩⟩

/-- A sum over the rows is the sum over the leaves of the sums over the rows
of each leaf. -/
theorem sum_cell [AddCommMonoid M] (dec : S → X → Bool) (t : Tree S V) (x : ι → X)
    (s : Finset ι) (f : ι → M) :
    ∑ π ∈ t.leafPaths.toFinset, ∑ i ∈ cell dec t x s π, f i = ∑ i ∈ s, f i :=
  Finset.sum_fiberwise_of_maps_to
    (fun i _ => List.mem_toFinset.2 (route_mem_leafPaths dec t (x i))) f

/-- The leaf sizes add up to the number of rows. -/
theorem sum_card_cell (dec : S → X → Bool) (t : Tree S V) (x : ι → X) (s : Finset ι) :
    ∑ π ∈ t.leafPaths.toFinset, (cell dec t x s π).card = s.card := by
  simpa using sum_cell dec t x s (fun _ => (1 : ℕ))

/-- **A sum of per-row losses of the predictions is a sum over the leaves**:
within the leaf at the end of `π` every row gets the same value `v`, the one
with `t.leafAt π = some v`. -/
theorem sum_predict [AddCommMonoid M] (dec : S → X → Bool) (t : Tree S V) (x : ι → X)
    (s : Finset ι) (f : ι → V → M) :
    ∑ i ∈ s, f i (t.predict dec (x i)) =
      ∑ π ∈ t.leafPaths.toFinset, ∑ i ∈ cell dec t x s π,
        (t.leafAt π).elim 0 (f i) := by
  rw [← sum_cell dec t x s]
  refine Finset.sum_congr rfl fun π _ => Finset.sum_congr rfl fun i hi => ?_
  simp only [cell, mem_filter] at hi
  rw [← hi.2, leafAt_route]; rfl

/-- The sum over the leaves of a quantity `g rows value` computed from the
rows of the leaf and its value, the rows being split at each node by the
node's rule. -/
def leafSum [AddCommMonoid M] (dec : S → X → Bool) (x : ι → X) (g : Finset ι → V → M) :
    Tree S V → Finset ι → M
  | leaf v, s => g s v
  | node sp l r, s =>
    l.leafSum dec x g (s.filter fun i => dec sp (x i) = true) +
      r.leafSum dec x g (s.filter fun i => ¬ dec sp (x i) = true)

/-- The same statement in recursive form: the total loss of the predictions
is the sum over the leaves of the loss within each leaf. -/
theorem sum_predict_eq_leafSum [AddCommMonoid M] (dec : S → X → Bool) (t : Tree S V)
    (x : ι → X) (s : Finset ι) (f : ι → V → M) :
    ∑ i ∈ s, f i (t.predict dec (x i)) =
      t.leafSum dec x (fun s' v => ∑ i ∈ s', f i v) s := by
  induction t generalizing s with
  | leaf v => rfl
  | node sp l r hl hr =>
    simp only [leafSum, ← hl, ← hr]
    rw [← Finset.sum_filter_add_sum_filter_not s (fun i => dec sp (x i) = true)]
    congr 1 <;> refine Finset.sum_congr rfl fun i hi => ?_ <;>
      simp only [mem_filter] at hi <;> simp [predict, hi.2]

end Tree

end RR.Cart
