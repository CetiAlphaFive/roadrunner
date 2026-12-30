import RR.Cart.Tree

/-!
# Cost-complexity pruning

A tree is pruned by turning some of its internal nodes into leaves. The
theory needs, for a tree `Tree S V`,

* `rl v`: the risk of a leaf with value `v`;
* `rn s`: the risk an internal node with description `s` would have as a leaf;
* `col s`: the leaf value such a node gets when it is collapsed.

For `cart()` the risk is the number of training rows misclassified
(`RR.Cart.risk`), and both `S` and `V` carry the rows of the node.

The cost of a tree at complexity `a` is `R_a(T) = R(T) + a · (number of
leaves)`. `cart()` uses `a = cp · R(root)` (`e.alpha` in `cart_fit_cpp`).

Textbook pruning (`prune`)

* `prune_optimal`: `prune a t` minimises `R_a` among all prunings of `t`;
* `prune_smallest`: it is a pruning of every other minimiser;
* `prune_nested`: for `a ≤ b`, `prune b t` is a pruning of `prune a t`;
* `weakest_link_le_iff`: collapsing a node whose weakest-link quantity
  `g = (R(node) - R(subtree)) / (leaves - 1)` is at most `a` does not
  increase `R_a`.

What the code does (`codeSub`, `codePrune`; the end of `Engine::grow` in
src/cart.cpp, which follows `partition()` of rpart): after both children of
a node have been grown and pruned, the node's complexity is the risk decrease
per split of its subtree, where a child whose own complexity is smaller is
counted as a leaf, and the node is collapsed unless that complexity exceeds
`a`. **This is not always the textbook minimiser** (a worked example is in
`Golden.lean`). What is proved about it:

* `codeLoop_fixed`: the two passes written out in `codeLoop` are the fixed
  point of the code's `while (changed)` loop;
* `codePrune_isPruning`: the result is a pruning of the grown tree;
* `codeSub_spec`: the complexity of a kept node is the risk decrease per
  split of a real pruning of its subtree, and it is greater than `a`;
* `codePrune_cost_le`: the result costs no more than the root alone, and no
  more than the pruning its complexity was computed from;
* `codePrune_isPruning_prune`: the result is a pruning of the textbook
  minimiser `prune a t`: the code never keeps a split the textbook rule
  removes, it may remove more;
* `codePrune_mapS`: the pruning does not look at the split descriptions;
* `codePrune_of_own_le`: a node whose own risk is at most `a` always ends up
  a leaf, which is why `grow` does not try to split it.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Cart

namespace Tree

variable {S V : Type*} {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]

/-- The risk of the root of `t` taken as a leaf. -/
def own (rn : S → α) (rl : V → α) : Tree S V → α
  | leaf v => rl v
  | node s _ _ => rn s

/-- The risk of a tree: the sum of the risks of its leaves. -/
def risk (rl : V → α) : Tree S V → α
  | leaf v => rl v
  | node _ l r => l.risk rl + r.risk rl

/-- Cost complexity `R_a(T) = R(T) + a · |leaves of T|`. -/
def cost (rl : V → α) (a : α) (t : Tree S V) : α := t.risk rl + a * t.numLeaves

/-- The root of `t` collapsed to a leaf. -/
def rootLeaf (col : S → V) : Tree S V → Tree S V
  | leaf v => leaf v
  | node s _ _ => leaf (col s)

/-- `IsPruning col t' t`: `t'` is `t` with some internal nodes collapsed to
leaves. -/
inductive IsPruning (col : S → V) : Tree S V → Tree S V → Prop
  | leaf (v : V) : IsPruning col (leaf v) (leaf v)
  | collapse (s : S) (l r : Tree S V) : IsPruning col (leaf (col s)) (node s l r)
  | node (s : S) {l' l r' r : Tree S V} :
      IsPruning col l' l → IsPruning col r' r → IsPruning col (node s l' r') (node s l r)

/-- The textbook cost-complexity pruning at `a`, bottom-up: a node is
collapsed when it costs no more as a leaf than its optimally pruned subtree
(ties go to the smaller tree). -/
def prune (rn : S → α) (rl : V → α) (col : S → V) (a : α) : Tree S V → Tree S V
  | leaf v => leaf v
  | node s l r =>
    if rn s + a ≤ (prune rn rl col a l).cost rl a + (prune rn rl col a r).cost rl a then
      leaf (col s)
    else node s (prune rn rl col a l) (prune rn rl col a r)

/-- The weakest-link quantity of a subtree: risk decrease per extra leaf. -/
def weakestLink (rn : S → α) (rl : V → α) (t : Tree S V) : α :=
  (t.own rn rl - t.risk rl) / ((t.numLeaves : α) - 1)

variable {rn : S → α} {rl : V → α} {col : S → V} {a b : α}

theorem cost_leaf (v : V) : (leaf v : Tree S V).cost rl a = rl v + a := by
  simp [cost, risk, numLeaves]

theorem cost_node (s : S) (l r : Tree S V) :
    (node s l r).cost rl a = l.cost rl a + r.cost rl a := by
  simp [cost, risk, numLeaves]; ring

theorem cost_rootLeaf (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V) :
    (t.rootLeaf col).cost rl a = t.own rn rl + a := by
  cases t <;> simp [rootLeaf, cost_leaf, own, hcol]

theorem IsPruning.refl (t : Tree S V) : IsPruning col t t := by
  induction t with
  | leaf v => exact .leaf v
  | node s l r hl hr => exact .node s hl hr

theorem isPruning_rootLeaf (t : Tree S V) : IsPruning col (t.rootLeaf col) t := by
  cases t
  · exact .leaf _
  · exact .collapse _ _ _

theorem IsPruning.rootLeaf_eq {t' t : Tree S V} (h : IsPruning col t' t) :
    t'.rootLeaf col = t.rootLeaf col := by
  cases h <;> rfl

theorem IsPruning.trans {t₁ t₂ t₃ : Tree S V} (h₁ : IsPruning col t₁ t₂)
    (h₂ : IsPruning col t₂ t₃) : IsPruning col t₁ t₃ := by
  induction h₂ generalizing t₁ with
  | leaf v => exact h₁
  | collapse s l r => cases h₁; exact .collapse s l r
  | node s hl hr ihl ihr =>
    cases h₁ with
    | collapse => exact .collapse _ _ _
    | node _ hl' hr' => exact .node s (ihl hl') (ihr hr')

theorem IsPruning.own_eq {t' t : Tree S V} (hcol : ∀ s, rl (col s) = rn s)
    (h : IsPruning col t' t) : t'.own rn rl = t.own rn rl := by
  cases h <;> simp [own, hcol]

theorem prune_isPruning (t : Tree S V) : IsPruning col (prune rn rl col a t) t := by
  induction t with
  | leaf v => exact .leaf v
  | node s l r hl hr =>
    simp only [prune]
    split_ifs
    · exact .collapse s l r
    · exact .node s hl hr

/-- The pruned tree costs no more than its root alone. -/
theorem cost_prune_le_own (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V) :
    (prune rn rl col a t).cost rl a ≤ t.own rn rl + a := by
  cases t with
  | leaf v => simp [prune, cost_leaf, own]
  | node s l r =>
    simp only [prune, own]
    split_ifs with h
    · simp [cost_leaf, hcol]
    · rw [cost_node]; exact (not_le.1 h).le

/-- **`prune a t` minimises the cost complexity `R_a` among the prunings of
`t`.** -/
theorem prune_optimal (hcol : ∀ s, rl (col s) = rn s) {t' t : Tree S V}
    (h : IsPruning col t' t) : (prune rn rl col a t).cost rl a ≤ t'.cost rl a := by
  induction h with
  | leaf v => simp [prune]
  | collapse s l r =>
    have := cost_prune_le_own (a := a) hcol (node s l r)
    simpa [cost_leaf, hcol, own] using this
  | node s hl hr ihl ihr =>
    simp only [prune]
    split_ifs with h
    · rw [cost_leaf, hcol, cost_node]; linarith
    · rw [cost_node, cost_node]; linarith

/-- **`prune a t` is the smallest minimiser**: it is a pruning of every
pruning of `t` that costs as little. -/
theorem prune_smallest (hcol : ∀ s, rl (col s) = rn s) {t' t : Tree S V}
    (h : IsPruning col t' t) (hc : t'.cost rl a ≤ (prune rn rl col a t).cost rl a) :
    IsPruning col (prune rn rl col a t) t' := by
  induction h with
  | leaf v => exact .leaf v
  | collapse s l r =>
    simp only [prune] at hc ⊢
    split_ifs with h
    · exact .leaf _
    · rw [ite_eq_right h, cost_leaf, hcol, cost_node] at hc
      exact absurd hc h
  | @node s l' l r' r hl hr ihl ihr =>
    simp only [prune] at hc ⊢
    split_ifs with h
    · exact .collapse _ _ _
    · rw [ite_eq_right h, cost_node, cost_node] at hc
      have h1 := prune_optimal (rn := rn) (a := a) hcol hl
      have h2 := prune_optimal (rn := rn) (a := a) hcol hr
      exact .node s (ihl (by linarith)) (ihr (by linarith))

/-- **Nested prunings**: a larger complexity parameter gives a pruning of the
tree obtained with a smaller one. -/
theorem prune_nested (hcol : ∀ s, rl (col s) = rn s) (hab : a ≤ b) (t : Tree S V) :
    IsPruning col (prune rn rl col b t) (prune rn rl col a t) := by
  induction t with
  | leaf v => exact .leaf v
  | node s l r hl hr =>
    simp only [prune]
    by_cases hb : rn s + b ≤ (prune rn rl col b l).cost rl b + (prune rn rl col b r).cost rl b
    · rw [ite_eq_left hb]
      split_ifs
      · exact .leaf _
      · exact .collapse _ _ _
    · rw [ite_eq_right hb]
      have ha : ¬ rn s + a ≤ (prune rn rl col a l).cost rl a + (prune rn rl col a r).cost rl a := by
        intro ha
        apply hb
        have h1 := prune_optimal (rn := rn) (a := a) hcol (prune_isPruning (rn := rn) (rl := rl)
          (col := col) (a := b) l)
        have h2 := prune_optimal (rn := rn) (a := a) hcol (prune_isPruning (rn := rn) (rl := rl)
          (col := col) (a := b) r)
        have n1 : (1 : α) ≤ (prune rn rl col b l).numLeaves := by
          exact_mod_cast numLeaves_pos _
        have n2 : (1 : α) ≤ (prune rn rl col b r).numLeaves := by
          exact_mod_cast numLeaves_pos _
        simp only [cost] at *
        nlinarith [mul_nonneg (sub_nonneg.2 hab)
          (by linarith : (0 : α) ≤ (prune rn rl col b l).numLeaves +
            (prune rn rl col b r).numLeaves - 1)]
      rw [ite_eq_right ha]
      exact .node s hl hr

/-- **Weakest link**: for a tree with more than one leaf, the quantity
`g = (R(root) - R(T)) / (|T| - 1)` is at most `a` exactly when collapsing the
tree to its root does not increase the cost complexity `R_a`. -/
theorem weakestLink_le_iff (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V)
    (h : 1 < t.numLeaves) :
    weakestLink rn rl t ≤ a ↔ (t.rootLeaf col).cost rl a ≤ t.cost rl a := by
  have h' : (0 : α) < (t.numLeaves : α) - 1 := by
    have : (1 : α) < t.numLeaves := by exact_mod_cast h
    linarith
  rw [cost_rootLeaf hcol, weakestLink, div_le_iff₀ h', cost]
  constructor <;> intro h <;> linarith

/-! ### The pruning the code does while it grows the tree -/

/-- What `grow` returns for a subtree (`struct Sub`): the node's own risk,
the risk and number of splits counted for its complexity, and that
complexity. -/
structure Sub (α : Type*) where
  risk : α
  subRisk : α
  nsplit : ℕ
  cplx : α

/-- `Sub::leaf`. -/
def Sub.leaf (r : α) : Sub α := ⟨r, r, 0, 0⟩

/-- The state of the loop at the end of `grow`: the risk and the number of
splits counted for each child, and whether the child is already counted as a
leaf. -/
structure LoopState (α : Type*) where
  r0 : α
  r1 : α
  n0 : ℕ
  n1 : ℕ
  d0 : Bool
  d1 : Bool

/-- The candidate complexity `tc`: risk decrease per split. -/
def LoopState.tc (risk : α) (st : LoopState α) : α :=
  (risk - st.r0 - st.r1) / ((st.n0 : α) + st.n1 + 1)

/-- One visit of the left child in the loop: if it is not yet counted as a
leaf and its complexity is below `tc`, count it as a leaf. -/
def LoopState.step0 (risk own0 cc0 : α) (st : LoopState α) : LoopState α :=
  if st.d0 = true ∨ ¬ cc0 < st.tc risk then st else { st with r0 := own0, n0 := 0, d0 := true }

/-- One visit of the right child. -/
def LoopState.step1 (risk own1 cc1 : α) (st : LoopState α) : LoopState α :=
  if st.d1 = true ∨ ¬ cc1 < st.tc risk then st else { st with r1 := own1, n1 := 0, d1 := true }

/-- The loop `for (bool changed = true; changed;) for (i in 0, 1) ...`: two
passes over the children reach its fixed point (`codeLoop_fixed`). -/
def codeLoop (risk : α) (sl sr : Sub α) : LoopState α :=
  let init : LoopState α :=
    ⟨sl.subRisk, sr.subRisk, sl.nsplit, sr.nsplit, decide (sl.nsplit = 0), decide (sr.nsplit = 0)⟩
  ((((init.step0 risk sl.risk sl.cplx).step1 risk sr.risk sr.cplx).step0 risk sl.risk sl.cplx).step1
    risk sr.risk sr.cplx)

/-- The end of `Engine::grow`: the pruned subtree and its `Sub`. -/
def codeSub (rn : S → α) (rl : V → α) (col : S → V) (a : α) : Tree S V → Tree S V × Sub α
  | leaf v => (leaf v, Sub.leaf (rl v))
  | node s l r =>
    let st := codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2
    if a < st.tc (rn s) then
      (node s (codeSub rn rl col a l).1 (codeSub rn rl col a r).1,
        ⟨rn s, st.r0 + st.r1, st.n0 + st.n1 + 1, st.tc (rn s)⟩)
    else (leaf (col s), Sub.leaf (rn s))

/-- The tree `cart()` returns from the fully grown tree `t`. -/
def codePrune (rn : S → α) (rl : V → α) (col : S → V) (a : α) (t : Tree S V) : Tree S V :=
  (codeSub rn rl col a t).1

/-- The written-out passes are a fixed point of both visits, so running the
code's loop any longer changes nothing. -/
theorem codeLoop_fixed (risk : α) (sl sr : Sub α) :
    (codeLoop risk sl sr).step0 risk sl.risk sl.cplx = codeLoop risk sl sr ∧
      (codeLoop risk sl sr).step1 risk sr.risk sr.cplx = codeLoop risk sl sr := by
  simp only [codeLoop, LoopState.step0, LoopState.step1]
  constructor <;> split_ifs <;> simp_all

/-- After the loop each child is counted either as its own counted subtree
or as a leaf. -/
theorem codeLoop_cases (risk : α) (sl sr : Sub α) :
    (((codeLoop risk sl sr).r0 = sl.subRisk ∧ (codeLoop risk sl sr).n0 = sl.nsplit) ∨
        ((codeLoop risk sl sr).r0 = sl.risk ∧ (codeLoop risk sl sr).n0 = 0)) ∧
      (((codeLoop risk sl sr).r1 = sr.subRisk ∧ (codeLoop risk sl sr).n1 = sr.nsplit) ∨
        ((codeLoop risk sl sr).r1 = sr.risk ∧ (codeLoop risk sl sr).n1 = 0)) := by
  simp only [codeLoop, LoopState.step0, LoopState.step1]
  constructor <;> split_ifs <;> simp

theorem codePrune_isPruning (t : Tree S V) : IsPruning col (codePrune rn rl col a t) t := by
  unfold codePrune
  induction t with
  | leaf v => exact .leaf v
  | node s l r hl hr =>
    simp only [codeSub]
    split_ifs
    · exact .node s hl hr
    · exact .collapse s l r

/-- **What the code's complexity is.** For the pair `(K, sb) = codeSub a t`:
the node's own risk is recorded; there is a pruning `C` of `t` with the
counted risk and number of splits, which costs at least as much as the
returned tree `K`; if no split is counted `K` is the root alone; and if
splits are counted, the complexity is the risk decrease per split of `C` and
exceeds `a`. -/
theorem codeSub_spec (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V) :
    (codeSub rn rl col a t).2.risk = t.own rn rl ∧
      (∃ C, IsPruning col C t ∧ C.risk rl = (codeSub rn rl col a t).2.subRisk ∧
        C.numSplits = (codeSub rn rl col a t).2.nsplit ∧
        (codeSub rn rl col a t).1.cost rl a ≤ C.cost rl a) ∧
      ((codeSub rn rl col a t).2.nsplit = 0 →
        (codeSub rn rl col a t).1 = t.rootLeaf col ∧
          (codeSub rn rl col a t).2.subRisk = t.own rn rl) ∧
      (0 < (codeSub rn rl col a t).2.nsplit →
        (codeSub rn rl col a t).2.cplx =
            (t.own rn rl - (codeSub rn rl col a t).2.subRisk) /
              (codeSub rn rl col a t).2.nsplit ∧
          a < (codeSub rn rl col a t).2.cplx) := by
  induction t with
  | leaf v =>
    refine ⟨rfl, ⟨leaf v, .leaf v, rfl, rfl, le_refl _⟩, fun _ => ⟨rfl, rfl⟩, fun h => ?_⟩
    simp [codeSub, Sub.leaf] at h
  | node s l r hl hr =>
    obtain ⟨hl1, ⟨Cl, hCl, hClr, hCln, hClc⟩, hl3, hl4⟩ := hl
    obtain ⟨hr1, ⟨Cr, hCr, hCrr, hCrn, hCrc⟩, hr3, hr4⟩ := hr
    -- each returned child costs no more than the child's root alone
    have key : ∀ (t : Tree S V) (C : Tree S V),
        C.risk rl = (codeSub rn rl col a t).2.subRisk →
        C.numSplits = (codeSub rn rl col a t).2.nsplit →
        (codeSub rn rl col a t).1.cost rl a ≤ C.cost rl a →
        ((codeSub rn rl col a t).2.nsplit = 0 →
          (codeSub rn rl col a t).1 = t.rootLeaf col ∧
            (codeSub rn rl col a t).2.subRisk = t.own rn rl) →
        (0 < (codeSub rn rl col a t).2.nsplit →
          (codeSub rn rl col a t).2.cplx =
              (t.own rn rl - (codeSub rn rl col a t).2.subRisk) /
                (codeSub rn rl col a t).2.nsplit ∧
            a < (codeSub rn rl col a t).2.cplx) →
        (codeSub rn rl col a t).1.cost rl a ≤ t.own rn rl + a := by
      intro t C h1 h2 h3 h4 h5
      rcases Nat.eq_zero_or_pos (codeSub rn rl col a t).2.nsplit with h0 | h0
      · rw [(h4 h0).1, cost_rootLeaf hcol]
      · obtain ⟨e, lt⟩ := h5 h0
        have hpos : (0 : α) < (codeSub rn rl col a t).2.nsplit := by exact_mod_cast h0
        rw [e, lt_div_iff₀ hpos] at lt
        refine h3.trans ?_
        rw [cost, numLeaves_eq, h1, h2]
        push_cast
        linarith
    have kl := key l Cl hClr hCln hClc hl3 hl4
    have kr := key r Cr hCrr hCrn hCrc hr3 hr4
    obtain ⟨c0, c1⟩ := codeLoop_cases (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2
    -- the pruning that the loop state counts
    obtain ⟨Dl, hDl, hDlr, hDln, hDlc⟩ : ∃ D, IsPruning col D l ∧
        D.risk rl = (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r0 ∧
        D.numSplits = (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n0 ∧
        (codeSub rn rl col a l).1.cost rl a ≤ D.cost rl a := by
      rcases c0 with ⟨e1, e2⟩ | ⟨e1, e2⟩
      · exact ⟨Cl, hCl, by rw [hClr, e1], by rw [hCln, e2], hClc⟩
      · refine ⟨l.rootLeaf col, isPruning_rootLeaf l, ?_, ?_, ?_⟩
        · rw [e1, hl1]; cases l <;> simp [rootLeaf, risk, own, hcol]
        · rw [e2]; cases l <;> rfl
        · rw [cost_rootLeaf hcol]; exact kl
    obtain ⟨Dr, hDr, hDrr, hDrn, hDrc⟩ : ∃ D, IsPruning col D r ∧
        D.risk rl = (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r1 ∧
        D.numSplits = (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n1 ∧
        (codeSub rn rl col a r).1.cost rl a ≤ D.cost rl a := by
      rcases c1 with ⟨e1, e2⟩ | ⟨e1, e2⟩
      · exact ⟨Cr, hCr, by rw [hCrr, e1], by rw [hCrn, e2], hCrc⟩
      · refine ⟨r.rootLeaf col, isPruning_rootLeaf r, ?_, ?_, ?_⟩
        · rw [e1, hr1]; cases r <;> simp [rootLeaf, risk, own, hcol]
        · rw [e2]; cases r <;> rfl
        · rw [cost_rootLeaf hcol]; exact kr
    simp only [codeSub]
    split_ifs with h
    · refine ⟨rfl, ⟨node s Dl Dr, .node s hDl hDr, ?_, ?_, ?_⟩, ?_, ?_⟩
      · simp [risk, hDlr, hDrr]
      · simp [numSplits, hDln, hDrn]
      · rw [cost_node, cost_node]; linarith
      · intro h0; simp at h0
      · intro _
        refine ⟨?_, h⟩
        simp only [LoopState.tc, own]
        push_cast
        ring
    · refine ⟨rfl, ⟨leaf (col s), .collapse s l r, ?_, rfl, le_refl _⟩, fun _ => ⟨rfl, rfl⟩, ?_⟩
      · simp [risk, Sub.leaf, hcol]
      · intro h0; simp [Sub.leaf] at h0

/-- **The tree the code returns costs no more than the root alone.** -/
theorem codePrune_cost_le (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V) :
    (codePrune rn rl col a t).cost rl a ≤ t.own rn rl + a := by
  obtain ⟨_, ⟨C, hC, hCr, hCn, hCc⟩, h3, h4⟩ := codeSub_spec (a := a) hcol t
  rcases Nat.eq_zero_or_pos (codeSub rn rl col a t).2.nsplit with h0 | h0
  · rw [codePrune, (h3 h0).1, cost_rootLeaf hcol]
  · obtain ⟨e, lt⟩ := h4 h0
    have hpos : (0 : α) < (codeSub rn rl col a t).2.nsplit := by exact_mod_cast h0
    rw [e, lt_div_iff₀ hpos] at lt
    refine hCc.trans ?_
    rw [cost, numLeaves_eq, hCr, hCn]
    push_cast
    linarith

/-- **The code never keeps a split that textbook pruning removes**: the tree
it returns is a pruning of the smallest minimiser of `R_a`. (It can be a
strictly smaller tree: see the worked example `exC` in `Golden.lean`.) -/
theorem codePrune_isPruning_prune (hcol : ∀ s, rl (col s) = rn s) (t : Tree S V) :
    IsPruning col (codePrune rn rl col a t) (prune rn rl col a t) := by
  induction t with
  | leaf v => exact .leaf v
  | node s l r hl hr =>
    obtain ⟨_, ⟨C, hC, hCr, hCn, hCc⟩, h3, h4⟩ := codeSub_spec (a := a) hcol (node s l r)
    unfold codePrune at *
    simp only [codeSub] at hCr hCn h4 ⊢
    simp only [prune]
    split_ifs at hCr hCn h4 ⊢ with h h'
    · -- the code keeps the node: a pruning with the node kept beats the leaf
      exfalso
      obtain ⟨e, lt⟩ := h4 (Nat.succ_pos _)
      cases hC with
      | collapse => simp [numSplits] at hCn
      | @node _ Cl _ Cr _ hl' hr' =>
        have h1 := prune_optimal (rn := rn) (a := a) hcol hl'
        have h2 := prune_optimal (rn := rn) (a := a) hcol hr'
        have hpos : (0 : α) < ((codeLoop (rn s) (codeSub rn rl col a l).2
            (codeSub rn rl col a r).2).n0 + (codeLoop (rn s) (codeSub rn rl col a l).2
            (codeSub rn rl col a r).2).n1 + 1 : ℕ) := by exact_mod_cast Nat.succ_pos _
        simp only [own] at e
        rw [e, lt_div_iff₀ hpos] at lt
        have hc : (node s Cl Cr).cost rl a < rn s + a := by
          rw [cost, numLeaves_eq, hCr, hCn]
          push_cast at lt ⊢
          linarith
        rw [cost_node] at hc
        linarith
    · exact .node s hl hr
    · exact .leaf _
    · exact .collapse _ _ _

/-- Renaming the split descriptions commutes with the code's pruning. -/
theorem codeSub_mapS {S' : Type*} (e : S → S') (rn' : S' → α) (col' : S' → V) (t : Tree S V) :
    codeSub rn' rl col' a (t.mapS e) =
      ((codeSub (rn' ∘ e) rl (col' ∘ e) a t).1.mapS e, (codeSub (rn' ∘ e) rl (col' ∘ e) a t).2) := by
  induction t with
  | leaf v => rfl
  | node s l r hl hr =>
    simp only [mapS, codeSub, hl, hr, Function.comp]
    split_ifs <;> rfl

theorem codePrune_mapS {S' : Type*} (e : S → S') (rn' : S' → α) (col' : S' → V) (t : Tree S V) :
    codePrune rn' rl col' a (t.mapS e) = (codePrune (rn' ∘ e) rl (col' ∘ e) a t).mapS e := by
  simp [codePrune, codeSub_mapS]

/-- A node whose own risk is at most `a` is always collapsed (risks being
non-negative), so not splitting it in the first place gives the same tree. -/
theorem codePrune_of_own_le (hrn : ∀ s, 0 ≤ rn s) (hrl : ∀ v, 0 ≤ rl v) (t : Tree S V)
    (h : t.own rn rl ≤ a) : codePrune rn rl col a t = t.rootLeaf col := by
  have nonneg : ∀ t : Tree S V, 0 ≤ (codeSub rn rl col a t).2.subRisk ∧
      0 ≤ (codeSub rn rl col a t).2.risk := by
    intro t
    induction t with
    | leaf v => exact ⟨hrl v, hrl v⟩
    | node s l r hl hr =>
      obtain ⟨c0, c1⟩ := codeLoop_cases (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2
      simp only [codeSub]
      split_ifs
      · refine ⟨?_, hrn s⟩
        have h0 : 0 ≤ (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r0 := by
          rcases c0 with ⟨e, _⟩ | ⟨e, _⟩ <;> rw [e]
          · exact hl.1
          · exact hl.2
        have h1 : 0 ≤ (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r1 := by
          rcases c1 with ⟨e, _⟩ | ⟨e, _⟩ <;> rw [e]
          · exact hr.1
          · exact hr.2
        exact add_nonneg h0 h1
      · exact ⟨hrn s, hrn s⟩
  cases t with
  | leaf v => rfl
  | node s l r =>
    obtain ⟨c0, c1⟩ := codeLoop_cases (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2
    have h0 : 0 ≤ (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r0 := by
      rcases c0 with ⟨e, _⟩ | ⟨e, _⟩ <;> rw [e]
      · exact (nonneg l).1
      · exact (nonneg l).2
    have h1 : 0 ≤ (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).r1 := by
      rcases c1 with ⟨e, _⟩ | ⟨e, _⟩ <;> rw [e]
      · exact (nonneg r).1
      · exact (nonneg r).2
    simp only [codePrune, codeSub, rootLeaf]
    rw [ite_eq_right]
    simp only [own] at h
    rw [not_lt, LoopState.tc]
    have hd : (0 : α) < ((codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n0 : α) +
        (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n1 + 1 := by positivity
    rw [div_le_iff₀ hd]
    have ha : 0 ≤ a := (hrn s).trans h
    nlinarith [mul_nonneg ha (by positivity :
      (0 : α) ≤ ((codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n0 : α) +
        (codeLoop (rn s) (codeSub rn rl col a l).2 (codeSub rn rl col a r).2).n1)]

end Tree

end RR.Cart
