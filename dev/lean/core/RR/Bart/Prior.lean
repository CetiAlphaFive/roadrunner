import RR.Bart.Model

/-!
# BART: the prior of a tree, the target of the sampler, and the counts of a move

**Which cuts a node may use.** Predictor `v` has cut points `0 .. ncut v - 1`.
A node may use the cuts `lo v ≤ c < hi v` (`Box`): at the root `lo = 0`,
`hi = ncut v`; the left child of a rule `(v, c)` has `hi v = c` and the right
child `lo v = c + 1` (`bart_ranges`, `bart_var_range`). A predictor is
*available* in a node when it has a cut left, and `navail` counts them. This
depends on the rules above the node only, never on the rows.

**The prior** of a tree (`Setup.prior`), as the code uses it in every
acceptance ratio:

* a node at depth `d` that can be split (`Growable`: some predictor available
  and `d < max.depth`) is split with probability `q d` and stays a leaf with
  probability `1 - q d`; in the package `q d = base * (1 + d)^(-power)`, kept
  abstract here so that the algebra is exact. A leaf that cannot be split has
  factor 1;
* the rule of a split is uniform: the predictor among the `navail` available
  ones, then the cut among that predictor's `hi - lo` cuts (`rulePrior`).

**The likelihood** of a tree (`Setup.lik`) is the product over its leaves of
the marginal likelihood `m` of the rows in the leaf. `m` is any function of
the set of rows here; in the sampler it is `marg` of the leaf's sums
(RR/Bart/Leaf.lean). **The target** is prior x likelihood (`Setup.target`).

**Local changes.** `replaceAt t π u` puts the subtree `u` at the end of path
`π`. Prior and likelihood change only by the factors of the replaced subtree
(`prior_replaceAt`, `lik_replaceAt`), which gives the ratio of the target
between a tree and the tree with one more split (`target_grow`).

**Counts.** `numGrow`: leaves that can be split; `numNog`: parents of two
leaves. `numNog_grow` and `numGrow_grow` are the code's formulas for these
counts after a move (`nW_new`, `nG_new`), and `navail_left`, `navail_right`
its formulas for the children (`nav_l`, `nav_r`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset RR.Cart

/-- The cuts each predictor still has in a node: `lo v ≤ c < hi v`. -/
structure Box where
  lo : ℕ → ℕ
  hi : ℕ → ℕ

namespace Box

/-- The root: every cut of every predictor. -/
def root (ncut : ℕ → ℕ) : Box := ⟨fun _ => 0, ncut⟩

/-- The left child of a rule: `hi = min(hi, cut)`. -/
def left (b : Box) (ρ : Rule) : Box := ⟨b.lo, Function.update b.hi ρ.1 (min (b.hi ρ.1) ρ.2)⟩

/-- The right child of a rule: `lo = max(lo, cut + 1)`. -/
def right (b : Box) (ρ : Rule) : Box :=
  ⟨Function.update b.lo ρ.1 (max (b.lo ρ.1) (ρ.2 + 1)), b.hi⟩

/-- Number of cuts of predictor `v` in the node. -/
def ncuts (b : Box) (v : ℕ) : ℕ := b.hi v - b.lo v

/-- Number of predictors (of `p`) with a cut left in the node. -/
def navail (p : ℕ) (b : Box) : ℕ := ((range p).filter fun v => b.lo v < b.hi v).card

/-- A rule the node may use. -/
def Valid (p : ℕ) (b : Box) (ρ : Rule) : Prop := ρ.1 < p ∧ b.lo ρ.1 ≤ ρ.2 ∧ ρ.2 < b.hi ρ.1

theorem navail_pos_of_valid {p : ℕ} {b : Box} {ρ : Rule} (h : b.Valid p ρ) : 0 < b.navail p := by
  unfold navail
  rw [card_pos]
  exact ⟨ρ.1, mem_filter.2 ⟨mem_range.2 h.1, lt_of_le_of_lt h.2.1 h.2.2⟩⟩

theorem ncuts_pos_of_valid {p : ℕ} {b : Box} {ρ : Rule} (h : b.Valid p ρ) : 0 < b.ncuts ρ.1 := by
  unfold ncuts
  have := h.2.1; have := h.2.2
  omega

/-- **`nav_l` of the code**: the left child has one predictor fewer exactly
when the cut is the first one of its predictor. -/
theorem navail_left {p : ℕ} {b : Box} {ρ : Rule} (h : b.Valid p ρ) :
    (b.left ρ).navail p = b.navail p - (if ρ.2 = b.lo ρ.1 then 1 else 0) := by
  obtain ⟨hv, hlo, hhi⟩ := h
  unfold navail left
  have hmin : min (b.hi ρ.1) ρ.2 = ρ.2 := min_eq_right hhi.le
  split_ifs with hc
  · have : ((range p).filter fun v => b.lo v < Function.update b.hi ρ.1 (min (b.hi ρ.1) ρ.2) v)
        = ((range p).filter fun v => b.lo v < b.hi v).erase ρ.1 := by
      ext u
      simp only [mem_filter, mem_range, mem_erase]
      by_cases hu : u = ρ.1
      · subst hu
        simp [hc]
      · simp [hu]
    rw [this, card_erase_of_mem]
    exact mem_filter.2 ⟨mem_range.2 hv, lt_of_le_of_lt hlo hhi⟩
  · have : ((range p).filter fun v => b.lo v < Function.update b.hi ρ.1 (min (b.hi ρ.1) ρ.2) v)
        = ((range p).filter fun v => b.lo v < b.hi v) := by
      ext u
      simp only [mem_filter, mem_range]
      by_cases hu : u = ρ.1
      · subst hu
        simp only [Function.update_self, hmin, and_congr_right_iff]
        intro _
        have : b.lo ρ.1 < ρ.2 := lt_of_le_of_ne hlo (Ne.symm hc)
        exact ⟨fun _ => lt_of_le_of_lt hlo hhi, fun _ => this⟩
      · simp [Function.update_of_ne hu]
    rw [this, Nat.sub_zero]

/-- **`nav_r` of the code**: the right child has one predictor fewer exactly
when the cut is the last one of its predictor. -/
theorem navail_right {p : ℕ} {b : Box} {ρ : Rule} (h : b.Valid p ρ) :
    (b.right ρ).navail p = b.navail p - (if ρ.2 + 1 = b.hi ρ.1 then 1 else 0) := by
  obtain ⟨hv, hlo, hhi⟩ := h
  unfold navail right
  have hmax : max (b.lo ρ.1) (ρ.2 + 1) = ρ.2 + 1 := max_eq_right (by omega)
  split_ifs with hc
  · have : ((range p).filter fun v => Function.update b.lo ρ.1 (max (b.lo ρ.1) (ρ.2 + 1)) v < b.hi v)
        = ((range p).filter fun v => b.lo v < b.hi v).erase ρ.1 := by
      ext u
      simp only [mem_filter, mem_range, mem_erase]
      by_cases hu : u = ρ.1
      · subst hu
        simp [hc]
      · simp [hu]
    rw [this, card_erase_of_mem]
    exact mem_filter.2 ⟨mem_range.2 hv, lt_of_le_of_lt hlo hhi⟩
  · have : ((range p).filter fun v => Function.update b.lo ρ.1 (max (b.lo ρ.1) (ρ.2 + 1)) v < b.hi v)
        = ((range p).filter fun v => b.lo v < b.hi v) := by
      ext u
      simp only [mem_filter, mem_range]
      by_cases hu : u = ρ.1
      · subst hu
        simp only [Function.update_self, hmax, and_congr_right_iff]
        intro _
        have : ρ.2 + 1 < b.hi ρ.1 := lt_of_le_of_ne (by omega) hc
        exact ⟨fun _ => lt_of_le_of_lt hlo hhi, fun _ => this⟩
      · simp [Function.update_of_ne hu]
    rw [this, Nat.sub_zero]

end Box

/-! ### Subtrees along a path (`true` = left, as in `RR.Cart.Tree`) -/

section paths

variable {V : Type*}

/-- The subtree at the end of a path. -/
def subAt : BTree V → List Bool → Option (BTree V)
  | t, [] => some t
  | .leaf _, _ :: _ => none
  | .node _ l _, true :: π => subAt l π
  | .node _ _ r, false :: π => subAt r π

/-- The tree with the subtree at the end of a path replaced by `u`. -/
def replaceAt : BTree V → List Bool → BTree V → BTree V
  | _, [], u => u
  | .leaf v, _ :: _, _ => .leaf v
  | .node ρ l r, true :: π, u => .node ρ (replaceAt l π u) r
  | .node ρ l r, false :: π, u => .node ρ l (replaceAt r π u)

/-- The cuts available at the end of a path. -/
def boxAt : BTree V → List Bool → Box → Box
  | .node ρ l _, true :: π, b => boxAt l π (b.left ρ)
  | .node ρ _ r, false :: π, b => boxAt r π (b.right ρ)
  | .node _ _ _, [], b => b
  | .leaf _, _, b => b

/-- Parent of two leaves. -/
def isNog : BTree V → Bool
  | .node _ (.leaf _) (.leaf _) => true
  | _ => false

/-- Number of parents of two leaves (`nW`). -/
def numNog : BTree V → ℕ
  | .leaf _ => 0
  | .node ρ l r => (if isNog (.node ρ l r) then 1 else 0) + numNog l + numNog r

/-- Whether the parent of the node at the end of a path is a parent of two
leaves (`par >= 0 && t.is_nog(par)`). -/
def parentNog : BTree V → List Bool → Bool
  | .leaf _, _ => false
  | .node _ _ _, [] => false
  | .node ρ l r, [_] => isNog (.node ρ l r)
  | .node _ l _, true :: c :: π => parentNog l (c :: π)
  | .node _ _ r, false :: c :: π => parentNog r (c :: π)

theorem numNog_node (ρ : Rule) (l r : BTree V) :
    numNog (Cart.Tree.node ρ l r) = (if isNog (Cart.Tree.node ρ l r) then 1 else 0) + numNog l + numNog r :=
  rfl

theorem isNog_right_node (ρ : Rule) (l : BTree V) (ρ2 : Rule) (a b : BTree V) :
    isNog (Cart.Tree.node ρ l (Cart.Tree.node ρ2 a b)) = false := by cases l <;> rfl

theorem isNog_left_node (ρ : Rule) (ρ2 : Rule) (a b : BTree V) (r : BTree V) :
    isNog (Cart.Tree.node ρ (Cart.Tree.node ρ2 a b) r) = false := by cases r <;> rfl

theorem subAt_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V} (h : subAt t π = some u0)
    (u : BTree V) : subAt (replaceAt t π u) π = some u := by
  induction t generalizing π with
  | leaf v =>
    cases π with
    | nil => simp [replaceAt, subAt]
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil => simp [replaceAt, subAt]
    | cons c π' =>
      cases c
      · simp only [subAt] at h ⊢; simp only [replaceAt, subAt]; exact hr h
      · simp only [subAt] at h ⊢; simp only [replaceAt, subAt]; exact hl h

/-- Replacing a subtree and putting it back gives the tree: a grow followed
by the prune of the new node (and the other way round) is the identity. -/
theorem replaceAt_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V}
    (h : subAt t π = some u0) (u : BTree V) : replaceAt (replaceAt t π u) π u0 = t := by
  induction t generalizing π with
  | leaf v =>
    cases π with
    | nil => simp only [subAt, Option.some.injEq] at h; simp [replaceAt, h]
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil => simp only [subAt, Option.some.injEq] at h; simp [replaceAt, h]
    | cons c π' =>
      cases c
      · simp only [subAt] at h; simp only [replaceAt, hr h]
      · simp only [subAt] at h; simp only [replaceAt, hl h]

theorem boxAt_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V} (h : subAt t π = some u0)
    (u : BTree V) (b : Box) : boxAt (replaceAt t π u) π b = boxAt t π b := by
  induction t generalizing π b with
  | leaf v =>
    cases π with
    | nil => cases u <;> rfl
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil => cases u <;> rfl
    | cons c π' =>
      cases c
      · simp only [subAt] at h; simp only [replaceAt, boxAt]; exact hr h _
      · simp only [subAt] at h; simp only [replaceAt, boxAt]; exact hl h _

theorem numNog_eq_zero_iff (t : BTree V) : numNog t = 0 ↔ ∃ v, t = .leaf v := by
  constructor
  · intro h
    induction t with
    | leaf v => exact ⟨v, rfl⟩
    | node ρ l r hl hr =>
      exfalso
      simp only [numNog, Nat.add_eq_zero_iff] at h
      obtain ⟨⟨h1, h2⟩, h3⟩ := h
      obtain ⟨a, rfl⟩ := hl h2
      obtain ⟨b, rfl⟩ := hr h3
      simp [isNog] at h1
  · rintro ⟨v, rfl⟩; rfl

/-- A tree with a parent of two leaves at the end of a path has at least one. -/
theorem numNog_pos_of_subAt {t : BTree V} {π : List Bool} {ρ : Rule} {a b : V}
    (h : subAt t π = some (.node ρ (.leaf a) (.leaf b))) : 0 < numNog t := by
  induction t generalizing π with
  | leaf v =>
    cases π with
    | nil => simp [subAt] at h
    | cons c π' => simp [subAt] at h
  | node ρ' l r hl hr =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      rw [h]; simp [numNog, isNog]
    | cons c π' =>
      cases c
      · simp only [subAt] at h; have := hr h; simp only [numNog]; omega
      · simp only [subAt] at h; have := hl h; simp only [numNog]; omega

/-- **`nW_new` of the code**: growing a leaf adds one parent of two leaves,
and removes one when the leaf's parent was such a parent. -/
theorem numNog_grow {t : BTree V} {π : List Bool} {v : V} (h : subAt t π = some (.leaf v))
    (ρ : Rule) (a b : V) :
    numNog (replaceAt t π (.node ρ (.leaf a) (.leaf b))) + (if parentNog t π then 1 else 0)
      = numNog t + 1 := by
  induction t generalizing π with
  | leaf v' =>
    cases π with
    | nil => simp [replaceAt, numNog, isNog, parentNog]
    | cons c π' => simp [subAt] at h
  | node ρ' l r hl hr =>
    cases π with
    | nil => simp [subAt] at h
    | cons c π' =>
      cases π' with
      | nil =>
        cases c
        · simp only [subAt, Option.some.injEq] at h
          subst h
          cases l <;> simp [replaceAt, numNog, isNog, parentNog]
        · simp only [subAt, Option.some.injEq] at h
          subst h
          cases r <;> simp [replaceAt, numNog, isNog, parentNog]
          omega
      | cons c' π'' =>
        cases c
        · simp only [subAt] at h
          have ih := hr h
          cases r with
          | leaf w => simp [subAt] at h
          | node ρ'' rl rr =>
            obtain ⟨ρ3, a3, b3, hrep⟩ : ∃ ρ3 a3 b3,
                replaceAt (Cart.Tree.node ρ'' rl rr) (c' :: π'') (.node ρ (.leaf a) (.leaf b))
                  = Cart.Tree.node ρ3 a3 b3 := by
              cases c' <;> exact ⟨_, _, _, rfl⟩
            have hstep : replaceAt (Cart.Tree.node ρ' l (Cart.Tree.node ρ'' rl rr)) (false :: c' :: π'')
                (.node ρ (.leaf a) (.leaf b))
                = Cart.Tree.node ρ' l (replaceAt (Cart.Tree.node ρ'' rl rr) (c' :: π'')
                    (.node ρ (.leaf a) (.leaf b))) := rfl
            have hp : parentNog (Cart.Tree.node ρ' l (Cart.Tree.node ρ'' rl rr)) (false :: c' :: π'')
                = parentNog (Cart.Tree.node ρ'' rl rr) (c' :: π'') := rfl
            rw [hstep, hp, numNog_node, numNog_node ρ' l, isNog_right_node, hrep,
              isNog_right_node, ← hrep]
            omega
        · simp only [subAt] at h
          have ih := hl h
          cases l with
          | leaf w => simp [subAt] at h
          | node ρ'' ll lr =>
            obtain ⟨ρ3, a3, b3, hrep⟩ : ∃ ρ3 a3 b3,
                replaceAt (Cart.Tree.node ρ'' ll lr) (c' :: π'') (.node ρ (.leaf a) (.leaf b))
                  = Cart.Tree.node ρ3 a3 b3 := by
              cases c' <;> exact ⟨_, _, _, rfl⟩
            have hstep : replaceAt (Cart.Tree.node ρ' (Cart.Tree.node ρ'' ll lr) r) (true :: c' :: π'')
                (.node ρ (.leaf a) (.leaf b))
                = Cart.Tree.node ρ' (replaceAt (Cart.Tree.node ρ'' ll lr) (c' :: π'')
                    (.node ρ (.leaf a) (.leaf b))) r := rfl
            have hp : parentNog (Cart.Tree.node ρ' (Cart.Tree.node ρ'' ll lr) r) (true :: c' :: π'')
                = parentNog (Cart.Tree.node ρ'' ll lr) (c' :: π'') := rfl
            rw [hstep, hp, numNog_node, numNog_node ρ' _ r, isNog_left_node, hrep,
              isNog_left_node, ← hrep]
            omega

/-- A leaf at the end of a path is the whole tree exactly when the path is
empty: the tree is "root only" (`nW == 0`) exactly then. -/
theorem numNog_eq_zero_iff_nil {t : BTree V} {π : List Bool} {v : V}
    (h : subAt t π = some (.leaf v)) : numNog t = 0 ↔ π = [] := by
  rw [numNog_eq_zero_iff]
  constructor
  · rintro ⟨w, rfl⟩
    cases π with
    | nil => rfl
    | cons c π' => simp [subAt] at h
  · rintro rfl
    simp only [subAt, Option.some.injEq] at h
    exact ⟨v, h⟩

end paths

/-! ### Prior, likelihood, target -/

/-- What the target of the sampler is made of. -/
structure Setup (K : Type*) (ι : Type*) where
  /-- prior probability that a node at depth `d` is split, `base * (1 + d)^(-power)` -/
  q : ℕ → K
  /-- number of predictors -/
  p : ℕ
  /-- `max.depth` -/
  maxDepth : ℕ
  /-- the bins of every row -/
  x : ι → ℕ → ℕ
  /-- marginal likelihood of a leaf that holds the given rows -/
  m : Finset ι → K

namespace Setup

variable {K : Type*} [Field K] {ι : Type*} {V : Type*} (S : Setup K ι)

/-- A node that can be split: a predictor has a cut left and the depth is
below `max.depth` (`bart_growable`). -/
def Growable (b : Box) (d : ℕ) : Prop := 0 < b.navail S.p ∧ d < S.maxDepth

instance (b : Box) (d : ℕ) : Decidable (S.Growable b d) :=
  inferInstanceAs (Decidable (0 < b.navail S.p ∧ d < S.maxDepth))

/-- Prior factor of a leaf: `1 - q d` when it can be split, else 1
(`bart_lleaf`). -/
def leafPrior (b : Box) (d : ℕ) : K := if S.Growable b d then 1 - S.q d else 1

/-- Prior probability of a rule: uniform over the available predictors, then
over the cuts of the predictor. -/
def rulePrior (b : Box) (ρ : Rule) : K := 1 / (b.navail S.p : K) * (1 / (b.ncuts ρ.1 : K))

/-- **The prior of a tree** below a node with available cuts `b` at depth `d`. -/
def prior : BTree V → Box → ℕ → K
  | .leaf _, b, d => S.leafPrior b d
  | .node ρ l r, b, d =>
    S.q d * S.rulePrior b ρ * prior l (b.left ρ) (d + 1) * prior r (b.right ρ) (d + 1)

/-- The rows a rule sends left. -/
def rowsL (ρ : Rule) (s : Finset ι) : Finset ι := s.filter fun i => goesLeft ρ (S.x i) = true

/-- The rows a rule sends right. -/
def rowsR (ρ : Rule) (s : Finset ι) : Finset ι := s.filter fun i => ¬ goesLeft ρ (S.x i) = true

/-- **The likelihood of a tree** on the rows `s`, leaf values integrated out:
the product of the marginal likelihoods of its leaves. -/
def lik : BTree V → Finset ι → K
  | .leaf _, s => S.m s
  | .node ρ l r, s => lik l (S.rowsL ρ s) * lik r (S.rowsR ρ s)

/-- The sum over the leaves of a quantity `f` of the rows in the leaf. -/
def sumLeaves (f : Finset ι → K) : BTree V → Finset ι → K
  | .leaf _, s => f s
  | .node ρ l r, s => sumLeaves f l (S.rowsL ρ s) + sumLeaves f r (S.rowsR ρ s)

/-- The rows that reach the end of a path. -/
def rowsAt : BTree V → List Bool → Finset ι → Finset ι
  | .node ρ l _, true :: π, s => rowsAt l π (S.rowsL ρ s)
  | .node ρ _ r, false :: π, s => rowsAt r π (S.rowsR ρ s)
  | .node _ _ _, [], s => s
  | .leaf _, _, s => s

/-- **The target of the sampler for one tree**, up to a constant: prior times
likelihood, from the root (`ncut v` cuts of predictor `v`, all rows `s`). -/
def target (ncut : ℕ → ℕ) (s : Finset ι) (t : BTree V) : K :=
  S.prior t (Box.root ncut) 0 * S.lik t s

/-- Number of leaves that can be split (`nG`). -/
def numGrow : BTree V → Box → ℕ → ℕ
  | .leaf _, b, d => if S.Growable b d then 1 else 0
  | .node ρ l r, b, d => numGrow l (b.left ρ) (d + 1) + numGrow r (b.right ρ) (d + 1)

theorem rowsL_union_rowsR [DecidableEq ι] (ρ : Rule) (s : Finset ι) :
    S.rowsL ρ s ∪ S.rowsR ρ s = s := filter_union_filter_not_eq _ s

theorem rowsL_disjoint_rowsR (ρ : Rule) (s : Finset ι) :
    Disjoint (S.rowsL ρ s) (S.rowsR ρ s) := disjoint_filter_filter_not _ _ _

theorem rowsAt_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V} (h : subAt t π = some u0)
    (u : BTree V) (s : Finset ι) : S.rowsAt (replaceAt t π u) π s = S.rowsAt t π s := by
  induction t generalizing π s with
  | leaf v =>
    cases π with
    | nil => cases u <;> rfl
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil => cases u <;> rfl
    | cons c π' =>
      cases c
      · simp only [subAt] at h; simp only [replaceAt, rowsAt]; exact hr h _
      · simp only [subAt] at h; simp only [replaceAt, rowsAt]; exact hl h _

/-- **The prior changes only by the factors of the replaced subtree.** -/
theorem prior_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V} (h : subAt t π = some u0)
    (u : BTree V) (b : Box) (d : ℕ) :
    S.prior (replaceAt t π u) b d * S.prior u0 (boxAt t π b) (d + π.length)
      = S.prior t b d * S.prior u (boxAt t π b) (d + π.length) := by
  induction t generalizing π b d with
  | leaf v =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, boxAt, List.length_nil, Nat.add_zero]
      exact mul_comm _ _
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, boxAt, List.length_nil, Nat.add_zero]
      exact mul_comm _ _
    | cons c π' =>
      have e : d + (c :: π').length = d + 1 + π'.length := by simp; omega
      rw [e]
      cases c
      · simp only [subAt] at h
        have ih := hr h (b.right ρ) (d + 1)
        simp only [replaceAt, boxAt, prior]
        linear_combination (S.q d * S.rulePrior b ρ * S.prior l (b.left ρ) (d + 1)) * ih
      · simp only [subAt] at h
        have ih := hl h (b.left ρ) (d + 1)
        simp only [replaceAt, boxAt, prior]
        linear_combination (S.q d * S.rulePrior b ρ * S.prior r (b.right ρ) (d + 1)) * ih

/-- **The likelihood changes only by the factors of the replaced subtree.** -/
theorem lik_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V} (h : subAt t π = some u0)
    (u : BTree V) (s : Finset ι) :
    S.lik (replaceAt t π u) s * S.lik u0 (S.rowsAt t π s)
      = S.lik t s * S.lik u (S.rowsAt t π s) := by
  induction t generalizing π s with
  | leaf v =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, rowsAt]
      exact mul_comm _ _
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, rowsAt]
      exact mul_comm _ _
    | cons c π' =>
      cases c
      · simp only [subAt] at h
        have ih := hr h (S.rowsR ρ s)
        simp only [replaceAt, rowsAt, lik]
        linear_combination (S.lik l (S.rowsL ρ s)) * ih
      · simp only [subAt] at h
        have ih := hl h (S.rowsL ρ s)
        simp only [replaceAt, rowsAt, lik]
        linear_combination (S.lik r (S.rowsR ρ s)) * ih

/-- The count of leaves that can be split changes only by the replaced subtree. -/
theorem numGrow_replaceAt {t : BTree V} {π : List Bool} {u0 : BTree V}
    (h : subAt t π = some u0) (u : BTree V) (b : Box) (d : ℕ) :
    S.numGrow (replaceAt t π u) b d + S.numGrow u0 (boxAt t π b) (d + π.length)
      = S.numGrow t b d + S.numGrow u (boxAt t π b) (d + π.length) := by
  induction t generalizing π b d with
  | leaf v =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, boxAt, List.length_nil, Nat.add_zero]
      exact Nat.add_comm _ _
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil =>
      simp only [subAt, Option.some.injEq] at h
      subst h
      simp only [replaceAt, boxAt, List.length_nil, Nat.add_zero]
      exact Nat.add_comm _ _
    | cons c π' =>
      have e : d + (c :: π').length = d + 1 + π'.length := by simp; omega
      rw [e]
      cases c
      · simp only [subAt] at h
        have ih := hr h (b.right ρ) (d + 1)
        simp only [replaceAt, boxAt, numGrow]
        omega
      · simp only [subAt] at h
        have ih := hl h (b.left ρ) (d + 1)
        simp only [replaceAt, boxAt, numGrow]
        omega

/-- A tree with a splittable leaf at the end of a path has `nG ≥ 1`. -/
theorem numGrow_pos {t : BTree V} {π : List Bool} {v : V} (h : subAt t π = some (.leaf v))
    (b : Box) (d : ℕ) (hg : S.Growable (boxAt t π b) (d + π.length)) : 0 < S.numGrow t b d := by
  induction t generalizing π b d with
  | leaf w =>
    cases π with
    | nil => simp only [boxAt, List.length_nil, Nat.add_zero] at hg; simp [numGrow, hg]
    | cons c π' => simp [subAt] at h
  | node ρ l r hl hr =>
    cases π with
    | nil => simp [subAt] at h
    | cons c π' =>
      have e : d + (c :: π').length = d + 1 + π'.length := by simp; omega
      rw [e] at hg
      cases c
      · simp only [subAt] at h
        simp only [boxAt] at hg
        have := hr h _ _ hg
        simp only [numGrow]; omega
      · simp only [subAt] at h
        simp only [boxAt] at hg
        have := hl h _ _ hg
        simp only [numGrow]; omega

/-- **`nG_new` of the code**: growing a splittable leaf removes it from the
count and adds each child that can be split; read backwards, a prune gives
`nG - [left can be split] - [right can be split] + 1`. -/
theorem numGrow_grow {t : BTree V} {π : List Bool} {v : V} (h : subAt t π = some (.leaf v))
    (ρ : Rule) (a c : V) (b : Box) (d : ℕ)
    (hg : S.Growable (boxAt t π b) (d + π.length)) :
    S.numGrow t b d
      = S.numGrow (replaceAt t π (.node ρ (.leaf a) (.leaf c))) b d
        - (if S.Growable ((boxAt t π b).left ρ) (d + π.length + 1) then 1 else 0)
        - (if S.Growable ((boxAt t π b).right ρ) (d + π.length + 1) then 1 else 0) + 1 := by
  have := S.numGrow_replaceAt h (.node ρ (.leaf a) (.leaf c)) b d
  have e1 : S.numGrow (Cart.Tree.leaf v : BTree V) (boxAt t π b) (d + π.length) = 1 := by
    simp [numGrow, hg]
  have e2 : S.numGrow (Cart.Tree.node ρ (.leaf a) (.leaf c) : BTree V) (boxAt t π b)
      (d + π.length)
      = (if S.Growable ((boxAt t π b).left ρ) (d + π.length + 1) then 1 else 0)
        + (if S.Growable ((boxAt t π b).right ρ) (d + π.length + 1) then 1 else 0) := rfl
  rw [e1, e2] at this
  have hpos := S.numGrow_pos h b d hg
  split_ifs at this ⊢ <;> omega

/-- The weight of a rule in a node with cuts `b`, depth `d` and rows `s`:
the prior probability that both children stay leaves times the marginal
likelihoods of the two children. -/
def splitW (b : Box) (d : ℕ) (s : Finset ι) (ρ : Rule) : K :=
  S.leafPrior (b.left ρ) (d + 1) * S.leafPrior (b.right ρ) (d + 1)
    * (S.m (S.rowsL ρ s) * S.m (S.rowsR ρ s))

/-- **The target of a tree with one more split.** With a leaf at the end of
`π` in `t`, cuts `b`, depth `d` and rows `s` there:
`target(t with the leaf split by ρ) * (leafPrior * m s)
   = target(t) * (q d * rulePrior ρ * splitW ρ)`. -/
theorem target_grow {t : BTree V} {π : List Bool} {v : V} (h : subAt t π = some (.leaf v))
    (ncut : ℕ → ℕ) (s0 : Finset ι) (ρ : Rule) (a c : V) :
    S.target ncut s0 (replaceAt t π (.node ρ (.leaf a) (.leaf c)))
        * (S.leafPrior (boxAt t π (Box.root ncut)) π.length * S.m (S.rowsAt t π s0))
      = S.target ncut s0 t
        * (S.q π.length * S.rulePrior (boxAt t π (Box.root ncut)) ρ
            * S.splitW (boxAt t π (Box.root ncut)) π.length (S.rowsAt t π s0) ρ) := by
  have hp := S.prior_replaceAt h (.node ρ (.leaf a) (.leaf c)) (Box.root ncut) 0
  have hl := S.lik_replaceAt h (.node ρ (.leaf a) (.leaf c)) s0
  simp only [prior, lik, Nat.zero_add] at hp hl
  unfold target splitW
  linear_combination
    (S.lik (replaceAt t π (.node ρ (.leaf a) (.leaf c))) s0 * S.m (S.rowsAt t π s0)) * hp
    + (S.prior t (Box.root ncut) 0 * (S.q π.length * S.rulePrior (boxAt t π (Box.root ncut)) ρ
        * S.leafPrior ((boxAt t π (Box.root ncut)).left ρ) (π.length + 1)
        * S.leafPrior ((boxAt t π (Box.root ncut)).right ρ) (π.length + 1))) * hl

end Setup

end RR.Bart
