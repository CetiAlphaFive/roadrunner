import RR.Cart.Impurity
import RR.Cart.Prune

/-!
# Growing a classification tree as `cart()` does

`cart()` (R/cart.R, `Engine::grow` in src/cart.cpp) grows a classification
tree by the rules of `rpart(method = "class")`: Gini splits, no observation
weights, priors equal to the class frequencies, unit losses. This file states
those rules.

* A node holds a set of rows `s`. Its class counts are `cnt y s`, its
  predicted class `label y s` is the first class with the largest count, and
  its risk `risk y s` is the number of rows not of that class.
* A node is not split if it has fewer than `minsplit` rows, fewer than
  `2 * minbucket` rows, is at depth `maxdepth`, or its risk is zero or at most
  `alpha = cp * risk(root)`.
* Otherwise the candidate splits are listed in a fixed order
  (`gen s`, for numeric predictors `numCands X s`: predictors in column order
  and, within a predictor, cut points in increasing order, each the midpoint
  of two adjacent distinct values present in the node); those leaving fewer
  than `minbucket` rows on a side are dropped; the split with the largest
  `score` is chosen, **the first one in the list among equals** (`firstMax`).
  The node becomes a leaf if there is no candidate or the Gini improvement of
  the chosen split is not positive.
* The low side of the chosen cut goes to the left child when its mean class
  index is strictly smaller than that of the high side, otherwise to the
  right child (`Split.candLeft`).

`growWith` takes the candidate generator as an argument, so that the same
definition serves other kinds of predictors and other tree learners. Only
numeric predictors are specified here (`numCands`).

Main results

* `risk_le_miscount`, `miscount_label`: the majority class minimises the
  number of misclassified rows of a leaf, and the minimum is `risk`;
* `risk_union`: a split never increases the risk;
* `improveAt_eq_giniImprove`, `improveAt_nonneg`: the improvement of the
  node table is the Gini improvement of `Impurity.lean`, never negative;
* `firstMax_mem`, `firstMax_max`, `firstMax_first`: the chosen split has the
  largest score, and every candidate listed before it is strictly worse;
* `mem_numCands`: on the rows of the node, "below the midpoint" and "at most
  the lower value" are the same set, so the cut that is stored reproduces the
  partition that was scored;
* `wellRouted_growWith_numCands`: in the grown tree every node's children
  hold exactly the rows the node's rule sends left and right
  (`mem_predict_of_wellRouted`: each training row is routed to the leaf that
  holds it);
* `training_errors`: the risk of a tree whose rows are routed this way is
  the number of training rows its predictions misclassify;
* `growWith_numCands_strictMono`: applying a strictly increasing function to
  each predictor does not change the tree (same variables, same rows in every
  node, same directions; only the cut values move).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Cart

open Finset

/-! ### The first largest element of a list -/

section FirstMax

variable {β γ : Type*} {α : Type*} [LinearOrder α]

/-- The first element of the list with the largest value of `f`
(`cmp_score(...) > 0` replaces the incumbent only when strictly better). -/
def firstMax (f : β → α) : List β → Option β
  | [] => none
  | b :: l =>
    match firstMax f l with
    | none => some b
    | some c => if f b < f c then some c else some b

theorem firstMax_eq_none {f : β → α} {l : List β} : firstMax f l = none ↔ l = [] := by
  cases l with
  | nil => simp [firstMax]
  | cons b l =>
    simp only [firstMax]
    cases firstMax f l with
    | none => simp
    | some c => simp only; split_ifs <;> simp

theorem firstMax_mem {f : β → α} {l : List β} {b : β} (h : firstMax f l = some b) : b ∈ l := by
  induction l generalizing b with
  | nil => simp [firstMax] at h
  | cons a l ih =>
    simp only [firstMax] at h
    cases hl : firstMax f l with
    | none => rw [hl] at h; simp at h; simp [h]
    | some c =>
      rw [hl] at h
      simp only at h
      split_ifs at h
      · simp at h; subst h; exact List.mem_cons_of_mem _ (ih hl)
      · simp at h; simp [h]

/-- The chosen element has the largest value. -/
theorem firstMax_max {f : β → α} {l : List β} {b : β} (h : firstMax f l = some b) :
    ∀ c ∈ l, f c ≤ f b := by
  induction l generalizing b with
  | nil => simp
  | cons a l ih =>
    simp only [firstMax] at h
    cases hl : firstMax f l with
    | none =>
      rw [hl] at h; simp at h; subst h
      rw [firstMax_eq_none.1 hl]; simp
    | some c =>
      rw [hl] at h
      simp only at h
      intro d hd
      split_ifs at h with hlt
      · simp at h; subst h
        rcases List.mem_cons.1 hd with rfl | hd
        · exact hlt.le
        · exact ih hl d hd
      · simp at h; subst h
        rcases List.mem_cons.1 hd with rfl | hd
        · exact le_refl _
        · exact (ih hl d hd).trans (not_lt.1 hlt)

/-- Every element listed before the chosen one has a strictly smaller value:
ties go to the earliest. -/
theorem firstMax_first {f : β → α} {l : List β} {b : β} (h : firstMax f l = some b) :
    ∃ l₁ l₂, l = l₁ ++ b :: l₂ ∧ ∀ c ∈ l₁, f c < f b := by
  induction l generalizing b with
  | nil => simp [firstMax] at h
  | cons a l ih =>
    simp only [firstMax] at h
    cases hl : firstMax f l with
    | none => rw [hl] at h; simp at h; subst h; exact ⟨[], l, rfl, by simp⟩
    | some c =>
      rw [hl] at h
      simp only at h
      split_ifs at h with hlt
      · simp at h; subst h
        obtain ⟨l₁, l₂, e, hlt'⟩ := ih hl
        refine ⟨a :: l₁, l₂, by rw [e]; rfl, ?_⟩
        intro d hd
        rcases List.mem_cons.1 hd with rfl | hd
        · exact hlt
        · exact hlt' d hd
      · simp at h; subst h; exact ⟨[], l, rfl, by simp⟩

theorem firstMax_map (g : γ → β) (f : β → α) (l : List γ) :
    firstMax f (l.map g) = (firstMax (f ∘ g) l).map g := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    simp only [List.map_cons, firstMax, ih]
    cases firstMax (f ∘ g) l with
    | none => rfl
    | some c => simp only [Option.map_some, Function.comp]; split_ifs <;> rfl

end FirstMax

/-! ### Class counts, the predicted class and the risk of a node -/

section Counts

variable {ι : Type*} [DecidableEq ι] {K : ℕ}

/-- Number of rows of `s` in class `k` (`counts`). -/
def cnt (y : ι → Fin K) (s : Finset ι) (k : Fin K) : ℕ := (s.filter fun i => y i = k).card

/-- Sum of the squared class counts. -/
def sqCnt (y : ι → Fin K) (s : Finset ι) : ℕ := ∑ k, cnt y s k ^ 2

/-- The largest class count. -/
def maxCnt (y : ι → Fin K) (s : Finset ι) : ℕ := Finset.univ.sup (cnt y s)

/-- The risk of a node: the rows not in its largest class (`loss`). -/
def risk (y : ι → Fin K) (s : Finset ι) : ℕ := s.card - maxCnt y s

/-- The predicted class of a node: the first class with the largest count
(`yval`). -/
def label (y : ι → Fin K) (s : Finset ι) : Option (Fin K) :=
  (List.finRange K).find? fun k => cnt y s k = maxCnt y s

/-- Class proportions of a node (`prob`). -/
def prob (y : ι → Fin K) (s : Finset ι) (k : Fin K) : ℚ := cnt y s k / s.card

/-- Number of rows of `s` misclassified when the node predicts class `k`. -/
def miscount (y : ι → Fin K) (s : Finset ι) (k : Fin K) : ℕ := (s.filter fun i => y i ≠ k).card

/-- Sum over the rows of the class index counted from one (`wc`), used only
to decide which child is the left one. -/
def idxSum (y : ι → Fin K) (s : Finset ι) : ℕ := ∑ i ∈ s, ((y i : ℕ) + 1)

variable {y : ι → Fin K} {s L R C D : Finset ι} {k : Fin K}

theorem sum_cnt (y : ι → Fin K) (s : Finset ι) : ∑ k, cnt y s k = s.card :=
  (Finset.card_eq_sum_card_fiberwise (fun i _ => Finset.mem_univ (y i))).symm

theorem cnt_union (y : ι → Fin K) (hd : Disjoint L R) (k : Fin K) :
    cnt y (L ∪ R) k = cnt y L k + cnt y R k := by
  unfold cnt
  rw [Finset.filter_union, Finset.card_union_of_disjoint (Finset.disjoint_filter_filter hd)]

theorem cnt_le_maxCnt (y : ι → Fin K) (s : Finset ι) (k : Fin K) : cnt y s k ≤ maxCnt y s :=
  Finset.le_sup (f := cnt y s) (Finset.mem_univ k)

theorem maxCnt_le_card (y : ι → Fin K) (s : Finset ι) : maxCnt y s ≤ s.card :=
  Finset.sup_le fun k _ => Finset.card_filter_le _ _

theorem miscount_add_cnt (y : ι → Fin K) (s : Finset ι) (k : Fin K) :
    miscount y s k + cnt y s k = s.card := by
  unfold miscount cnt
  rw [add_comm]
  exact Finset.card_filter_add_card_filter_not (s := s) (fun i => y i = k)

/-- **No class misclassifies fewer rows of a node than its risk.** -/
theorem risk_le_miscount (y : ι → Fin K) (s : Finset ι) (k : Fin K) :
    risk y s ≤ miscount y s k := by
  have h1 := miscount_add_cnt y s k
  have h2 := cnt_le_maxCnt y s k
  unfold risk
  omega

theorem label_spec (h : label y s = some k) : cnt y s k = maxCnt y s := by
  have := List.find?_some h
  simpa using this

/-- **The predicted class attains the risk**: the majority class minimises
the number of misclassified rows. -/
theorem miscount_label (h : label y s = some k) : miscount y s k = risk y s := by
  have h1 := miscount_add_cnt y s k
  have h2 := label_spec h
  unfold risk
  omega

theorem label_isSome (y : ι → Fin K) (hs : s.Nonempty) : ∃ k, label y s = some k := by
  obtain ⟨i, _⟩ := hs
  obtain ⟨k, _, hk⟩ := Finset.exists_mem_eq_sup Finset.univ ⟨y i, Finset.mem_univ _⟩ (cnt y s)
  have : ((List.finRange K).find? fun k => cnt y s k = maxCnt y s).isSome = true := by
    rw [List.find?_isSome]
    exact ⟨k, List.mem_finRange k, by simp [maxCnt, hk]⟩
  exact Option.isSome_iff_exists.1 this

/-- **A split never increases the risk**: the two children together
misclassify at most as many rows as their parent. -/
theorem risk_union (y : ι → Fin K) (hd : Disjoint L R) :
    risk y L + risk y R ≤ risk y (L ∪ R) := by
  have h : maxCnt y (L ∪ R) ≤ maxCnt y L + maxCnt y R :=
    Finset.sup_le fun k _ => by
      rw [cnt_union y hd]
      exact add_le_add (cnt_le_maxCnt y L k) (cnt_le_maxCnt y R k)
  have h1 := maxCnt_le_card y L
  have h2 := maxCnt_le_card y R
  have h3 := Finset.card_union_of_disjoint hd
  unfold risk
  omega

/-- The score of the split of a node into `C` and `D`:
`Σ k, cnt C k² / |C| + Σ k, cnt D k² / |D|` (`make_score`). -/
def score (y : ι → Fin K) (C D : Finset ι) : ℚ := sqCnt y C / C.card + sqCnt y D / D.card

/-- The Gini improvement of the split of the node `s` into `C` and the rest
(`improve`): the score minus `Σ k, cnt s k² / |s|`. -/
def improveAt (y : ι → Fin K) (s C : Finset ι) : ℚ :=
  score y C (s \ C) - sqCnt y s / s.card

theorem tot_cnt (y : ι → Fin K) (s : Finset ι) : tot (fun k => (cnt y s k : ℚ)) = s.card := by
  unfold tot
  rw [← sum_cnt y s]
  push_cast
  rfl

theorem sq_cnt (y : ι → Fin K) (s : Finset ι) : sq (fun k => (cnt y s k : ℚ)) = sqCnt y s := by
  unfold sq sqCnt
  push_cast
  rfl

theorem score_eq_giniScore (y : ι → Fin K) (C D : Finset ι) :
    score y C D = giniScore (fun k => (cnt y C k : ℚ)) (fun k => (cnt y D k : ℚ)) := by
  unfold score giniScore
  rw [tot_cnt, tot_cnt, sq_cnt, sq_cnt]

/-- The improvement of the node table is the Gini improvement
`n I(node) - nL I(left) - nR I(right)` of the class counts. -/
theorem improveAt_eq_giniImprove (y : ι → Fin K) (h : C ⊆ s) :
    improveAt y s C =
      giniImprove (fun k => (cnt y C k : ℚ)) (fun k => (cnt y (s \ C) k : ℚ)) := by
  have hs : (fun k => (cnt y s k : ℚ)) =
      (fun k => (cnt y C k : ℚ)) + (fun k => (cnt y (s \ C) k : ℚ)) := by
    funext k
    have := cnt_union y (Finset.disjoint_sdiff (s := C) (t := s)) k
    rw [Finset.union_sdiff_of_subset h] at this
    simp [this]
  rw [giniImprove_eq_score, ← hs, ← tot_add, ← hs, tot_cnt, sq_cnt, improveAt, score_eq_giniScore]

/-- The improvement of a split with two non-empty sides is never negative. -/
theorem improveAt_nonneg (y : ι → Fin K) (h : C ⊆ s) (hC : C.Nonempty) (hD : (s \ C).Nonempty) :
    0 ≤ improveAt y s C := by
  rw [improveAt_eq_giniImprove y h]
  refine giniImprove_nonneg _ _ ?_ ?_
  · rw [tot_cnt]; exact_mod_cast hC.card_pos
  · rw [tot_cnt]; exact_mod_cast hD.card_pos

end Counts

/-! ### Growing the tree -/

/-- The stopping parameters (`control`). -/
structure Params where
  minsplit : ℕ
  minbucket : ℕ
  maxdepth : ℕ

/-- What is stored at an internal node: a description `lab` of the chosen
candidate (for a numeric predictor, the column and the cut), whether the
candidate side is the left child, and the rows of the node. -/
structure Split (σ ι : Type*) where
  lab : σ
  candLeft : Bool
  rows : Finset ι
  deriving DecidableEq

/-- The same split with its description replaced. -/
def Split.mapLab {σ τ ι : Type*} (e : σ → τ) (sp : Split σ ι) : Split τ ι :=
  ⟨e sp.lab, sp.candLeft, sp.rows⟩

/-- A classification tree with the training rows of every node. -/
abbrev RowTree (σ ι : Type*) := Tree (Split σ ι) (Finset ι)

section Grow

variable {ι σ σ' τ X : Type*} [DecidableEq ι] {K : ℕ}

/-- The rows at the root of a tree. -/
def rootRows : RowTree σ ι → Finset ι
  | .leaf v => v
  | .node sp _ _ => sp.rows

/-- The node is not searched for a split (the test at the top of
`Engine::grow`, apart from the depth). -/
def stops (y : ι → Fin K) (P : Params) (alpha : ℚ) (s : Finset ι) : Bool :=
  decide (s.card < P.minsplit ∨ s.card < 2 * P.minbucket ∨ risk y s = 0 ∨ (risk y s : ℚ) ≤ alpha)

/-- The split chosen at a node: among the candidates that leave at least
`minbucket` rows on each side, the first with the largest score. -/
def chosen (gen : Finset ι → List (σ × Finset ι)) (y : ι → Fin K) (P : Params) (s : Finset ι) :
    Option (σ × Finset ι) :=
  firstMax (fun c => score y c.2 (s \ c.2))
    ((gen s).filter fun c => decide (P.minbucket ≤ c.2.card ∧ P.minbucket ≤ (s \ c.2).card))

/-- The candidate side goes left iff its mean class index is strictly
smaller than the other side's (compared without a division, as the code
does). -/
def candGoesLeft (y : ι → Fin K) (s C : Finset ι) : Bool :=
  decide (idxSum y C * (s \ C).card < idxSum y (s \ C) * C.card)

/-- **The tree `Engine::grow` builds before any pruning**, for the candidate
generator `gen`; the first number is how many more levels may be added
(`maxdepth` minus the depth of the node). -/
def growWith (gen : Finset ι → List (σ × Finset ι)) (y : ι → Fin K) (P : Params) (alpha : ℚ) :
    ℕ → Finset ι → RowTree σ ι
  | 0, s => .leaf s
  | d + 1, s =>
    if stops y P alpha s then .leaf s
    else
      match chosen gen y P s with
      | none => .leaf s
      | some c =>
        if improveAt y s c.2 ≤ 0 then .leaf s
        else
          .node ⟨c.1, candGoesLeft y s c.2, s⟩
            (growWith gen y P alpha d (if candGoesLeft y s c.2 then c.2 else s \ c.2))
            (growWith gen y P alpha d (if candGoesLeft y s c.2 then s \ c.2 else c.2))

theorem rootRows_growWith (gen : Finset ι → List (σ × Finset ι)) (y : ι → Fin K) (P : Params)
    (alpha : ℚ) (d : ℕ) (s : Finset ι) : rootRows (growWith gen y P alpha d s) = s := by
  cases d with
  | zero => rfl
  | succ d =>
    simp only [growWith]
    split_ifs
    · rfl
    · cases chosen gen y P s with
      | none => rfl
      | some c => simp only; split_ifs <;> rfl

theorem chosen_map (gen : Finset ι → List (σ × Finset ι)) (e : σ → τ) (y : ι → Fin K)
    (P : Params) (s : Finset ι) :
    (chosen gen y P s).map (Prod.map e id) =
      firstMax (fun c : τ × Finset ι => score y c.2 (s \ c.2))
        (((gen s).map (Prod.map e id)).filter
          fun c => decide (P.minbucket ≤ c.2.card ∧ P.minbucket ≤ (s \ c.2).card)) := by
  unfold chosen
  rw [List.filter_map, firstMax_map]
  rfl

/-- The tree depends on the candidate descriptions only through what is kept
of them: two generators that list the same row sets in the same order give
the same tree up to the descriptions. -/
theorem growWith_mapLab (gen : Finset ι → List (σ × Finset ι))
    (gen' : Finset ι → List (σ' × Finset ι)) (e : σ → τ) (e' : σ' → τ)
    (h : ∀ s, (gen' s).map (Prod.map e' id) = (gen s).map (Prod.map e id))
    (y : ι → Fin K) (P : Params) (alpha : ℚ) (d : ℕ) (s : Finset ι) :
    (growWith gen' y P alpha d s).mapS (Split.mapLab e') =
      (growWith gen y P alpha d s).mapS (Split.mapLab e) := by
  induction d generalizing s with
  | zero => rfl
  | succ d ih =>
    have hc : (chosen gen' y P s).map (Prod.map e' id) = (chosen gen y P s).map (Prod.map e id) := by
      rw [chosen_map, chosen_map, h]
    simp only [growWith]
    split_ifs with hs
    · rfl
    · rcases h1 : chosen gen' y P s with _ | c' <;> rcases h2 : chosen gen y P s with _ | c <;>
        rw [h1, h2] at hc
      · rfl
      · simp at hc
      · simp at hc
      · simp only [Option.map_some, Option.some.injEq, Prod.ext_iff, Prod.map_fst, Prod.map_snd,
          id] at hc
        obtain ⟨hc1, hc2⟩ := hc
        simp only [hc2]
        by_cases hi : improveAt y s c.2 ≤ 0
        · simp [hi, Tree.mapS]
        · simp only [hi, ite_false, Tree.mapS, Split.mapLab, ih, hc1]

/-- `WellRouted dec x t`: at every internal node the left child holds
exactly the rows of the node that the node's rule sends left, and the right
child the others. -/
def WellRouted (dec : Split σ ι → X → Bool) (x : ι → X) : RowTree σ ι → Prop
  | .leaf _ => True
  | .node sp l r =>
    rootRows l = sp.rows.filter (fun i => dec sp (x i) = true) ∧
      rootRows r = sp.rows.filter (fun i => ¬ dec sp (x i) = true) ∧
      WellRouted dec x l ∧ WellRouted dec x r

variable {dec : Split σ ι → X → Bool} {x : ι → X}

/-- Each training row is routed to the leaf that holds it. -/
theorem mem_predict_of_wellRouted {t : RowTree σ ι} (h : WellRouted dec x t) {i : ι}
    (hi : i ∈ rootRows t) : i ∈ t.predict dec (x i) := by
  induction t with
  | leaf v => exact hi
  | node sp l r hl hr =>
    obtain ⟨h1, h2, h3, h4⟩ := h
    simp only [Tree.predict]
    split_ifs with hd
    · exact hl h3 (by rw [h1]; exact Finset.mem_filter.2 ⟨hi, hd⟩)
    · exact hr h4 (by rw [h2]; exact Finset.mem_filter.2 ⟨hi, hd⟩)

/-- For such a tree, a sum over the leaves of a quantity computed from the
rows routed to each leaf is the sum over the stored row sets. -/
theorem leafSum_of_wellRouted {M : Type*} [AddCommMonoid M] {t : RowTree σ ι}
    (h : WellRouted dec x t) (g : Finset ι → Finset ι → M) :
    t.leafSum dec x g (rootRows t) = (t.leaves.map fun v => g v v).sum := by
  induction t with
  | leaf v => simp [Tree.leafSum, Tree.leaves, rootRows]
  | node sp l r hl hr =>
    obtain ⟨h1, h2, h3, h4⟩ := h
    simp only [Tree.leafSum, Tree.leaves, rootRows, List.map_append, List.sum_append]
    rw [← h1, ← h2, hl h3, hr h4]

/-- Pruning keeps the rows of the root and the routing property. -/
theorem Tree.IsPruning.wellRouted {t' t : RowTree σ ι} (hp : Tree.IsPruning Split.rows t' t)
    (h : WellRouted dec x t) : rootRows t' = rootRows t ∧ WellRouted dec x t' := by
  induction hp with
  | leaf v => exact ⟨rfl, trivial⟩
  | collapse s l r => exact ⟨rfl, trivial⟩
  | node s hl hr ihl ihr =>
    obtain ⟨h1, h2, h3, h4⟩ := h
    exact ⟨rfl, by rw [(ihl h3).1, h1], by rw [(ihr h4).1, h2], (ihl h3).2, (ihr h4).2⟩

/-- The risk of a tree (as a rational number): the sum over its leaves of the
number of rows each misclassifies. -/
def treeRisk (y : ι → Fin K) (t : RowTree σ ι) : ℚ := t.risk fun v => (risk y v : ℚ)

/-- **Splitting never increases the training risk**: a tree misclassifies at
most as many rows as its root alone. -/
theorem treeRisk_le {t : RowTree σ ι} (h : WellRouted dec x t) (y : ι → Fin K) :
    treeRisk y t ≤ risk y (rootRows t) := by
  induction t with
  | leaf v => exact le_refl _
  | node sp l r hl hr =>
    obtain ⟨h1, h2, h3, h4⟩ := h
    have e : sp.rows = rootRows l ∪ rootRows r := by
      rw [h1, h2]; exact (Finset.filter_union_filter_not_eq _ _).symm
    have hd : Disjoint (rootRows l) (rootRows r) := by
      rw [h1, h2]; exact Finset.disjoint_filter_filter_not _ _ _
    have hu := risk_union y hd
    have hl' := hl h3
    have hr' := hr h4
    have e' : risk y (rootRows (Tree.node sp l r)) = risk y (rootRows l ∪ rootRows r) :=
      congrArg (risk y) e
    have hu' : ((risk y (rootRows l) + risk y (rootRows r) : ℕ) : ℚ) ≤
        (risk y (rootRows l ∪ rootRows r) : ℕ) := by exact_mod_cast hu
    push_cast at hu'
    have t : treeRisk y (Tree.node sp l r) = treeRisk y l + treeRisk y r := rfl
    rw [t, e']
    linarith

/-- **The risk of a tree is its number of training errors**: the rows whose
class differs from the predicted class of the leaf they are routed to. -/
theorem training_errors {t : RowTree σ ι} (h : WellRouted dec x t) (y : ι → Fin K) :
    (((rootRows t).filter fun i => label y (t.predict dec (x i)) ≠ some (y i)).card : ℚ) =
      treeRisk y t := by
  have leaf : ∀ v : Finset ι,
      ∑ i ∈ v, (if label y v = some (y i) then (0 : ℚ) else 1) = risk y v := by
    intro v
    rcases v.eq_empty_or_nonempty with rfl | hv
    · simp [risk]
    · obtain ⟨k, hk⟩ := label_isSome y hv
      rw [← miscount_label hk, miscount, Finset.card_filter, hk]
      push_cast
      refine Finset.sum_congr rfl fun i _ => ?_
      by_cases e : y i = k
      · simp [e]
      · simp [e, Ne.symm e]
  have hsum : ∀ t : RowTree σ ι,
      (t.leaves.map fun v => ∑ i ∈ v, (if label y v = some (y i) then (0 : ℚ) else 1)).sum =
        treeRisk y t := by
    intro t
    induction t with
    | leaf v => simp [Tree.leaves, treeRisk, Tree.risk, leaf]
    | node sp l r hl hr =>
      simp only [Tree.leaves, List.map_append, List.sum_append, hl, hr]; rfl
  rw [← hsum t, ← leafSum_of_wellRouted h
    (fun s' v => ∑ i ∈ s', (if label y v = some (y i) then (0 : ℚ) else 1)),
    ← Tree.sum_predict_eq_leafSum, Finset.card_filter]
  push_cast
  exact Finset.sum_congr rfl fun i _ => by split_ifs <;> simp_all

end Grow

/-! ### Numeric predictors -/

section Numeric

variable {n p K : ℕ} {F F' : Type*}

/-- The distinct values of predictor `j` among the rows `s`, in increasing
order. -/
def thresholds [LinearOrder F] (X : Fin n → Fin p → F) (s : Finset (Fin n)) (j : Fin p) : List F :=
  ((((List.finRange n).filter (· ∈ s)).map (X · j)).dedup).insertionSort (· ≤ ·)

/-- **The candidate splits of a node on numeric predictors, in the order the
code compares them**: predictors in column order; within a predictor one
candidate for each pair `v < w` of adjacent distinct values, in increasing
order, described by the column and the cut `(v + w) / 2`, with candidate side
the rows with value at most `v`. -/
def numCands [Field F] [LinearOrder F] (X : Fin n → Fin p → F) (s : Finset (Fin n)) :
    List ((Fin p × F) × Finset (Fin n)) :=
  (List.finRange p).flatMap fun j =>
    ((thresholds X s j).zip (thresholds X s j).tail).map fun vw =>
      ((j, (vw.1 + vw.2) / 2), s.filter fun i => X i j ≤ vw.1)

/-- The rule of a numeric split (`PredictWorker`): a point goes left iff
"`x j < cut`" agrees with the direction of the split. -/
def numDec [LT F] [DecidableLT F] (sp : Split (Fin p × F) (Fin n)) (x : Fin p → F) : Bool :=
  decide (x sp.lab.1 < sp.lab.2) == sp.candLeft

theorem mem_thresholds [LinearOrder F] {X : Fin n → Fin p → F} {s : Finset (Fin n)} {j : Fin p}
    {v : F} : v ∈ thresholds X s j ↔ ∃ i ∈ s, X i j = v := by
  simp [thresholds, List.mem_insertionSort]

theorem thresholds_pairwise [LinearOrder F] (X : Fin n → Fin p → F) (s : Finset (Fin n))
    (j : Fin p) : (thresholds X s j).Pairwise (· < ·) := by
  have h1 : (thresholds X s j).Pairwise (· ≤ ·) := List.pairwise_insertionSort _ _
  have h2 : (thresholds X s j).Nodup :=
    (List.perm_insertionSort _ _).nodup_iff.2 (List.nodup_dedup _)
  exact (h1.and h2).imp fun h => lt_of_le_of_ne h.1 h.2

/-- Adjacent entries of an increasing list: nothing in the list lies strictly
between them. -/
theorem adjacent_of_mem_zip_tail [LinearOrder F] {l : List F} (hl : l.Pairwise (· < ·)) {v w : F}
    (h : (v, w) ∈ l.zip l.tail) : v < w ∧ ∀ u ∈ l, u ≤ v ∨ w ≤ u := by
  induction l with
  | nil => simp at h
  | cons a l ih =>
    cases l with
    | nil => simp at h
    | cons b rest =>
      rw [List.pairwise_cons] at hl
      simp only [List.tail_cons, List.zip_cons_cons, List.mem_cons, Prod.mk.injEq] at h
      rcases h with ⟨rfl, rfl⟩ | h
      · refine ⟨hl.1 w (by simp), ?_⟩
        intro u hu
        rcases List.mem_cons.1 hu with rfl | hu
        · exact Or.inl (le_refl _)
        · rcases List.mem_cons.1 hu with rfl | hu'
          · exact Or.inr (le_refl _)
          · exact Or.inr ((List.pairwise_cons.1 hl.2).1 u hu').le
      · obtain ⟨hvw, hall⟩ := ih hl.2 h
        refine ⟨hvw, ?_⟩
        intro u hu
        rcases List.mem_cons.1 hu with rfl | hu
        · exact Or.inl (hl.1 v (List.of_mem_zip h).1).le
        · exact hall u hu

variable [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- **The stored cut reproduces the scored partition**: for a candidate of
`numCands`, the candidate side is exactly the rows of the node whose value is
below the midpoint cut. -/
theorem mem_numCands {X : Fin n → Fin p → F} {s : Finset (Fin n)}
    {c : (Fin p × F) × Finset (Fin n)} (h : c ∈ numCands X s) :
    c.2 = s.filter fun i => X i c.1.1 < c.1.2 := by
  simp only [numCands, List.mem_flatMap, List.mem_map] at h
  obtain ⟨j, _, ⟨v, w⟩, hvw, rfl⟩ := h
  obtain ⟨hlt, hall⟩ := adjacent_of_mem_zip_tail (thresholds_pairwise X s j) hvw
  refine Finset.filter_congr fun i hi => ?_
  rcases hall (X i j) (mem_thresholds.2 ⟨i, hi, rfl⟩) with h | h
  · simp only [h, true_iff]; linarith
  · simp only [not_le.2 (lt_of_lt_of_le hlt h), false_iff, not_lt]; linarith

theorem numCands_subset {X : Fin n → Fin p → F} {s : Finset (Fin n)}
    {c : (Fin p × F) × Finset (Fin n)} (h : c ∈ numCands X s) : c.2 ⊆ s := by
  rw [mem_numCands h]; exact Finset.filter_subset _ _

/-- **In the grown tree the children of every node hold exactly the rows the
node's rule sends left and right.** -/
theorem wellRouted_growWith_numCands (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params)
    (alpha : ℚ) (d : ℕ) (s : Finset (Fin n)) :
    WellRouted numDec X (growWith (numCands X) y P alpha d s) := by
  induction d generalizing s with
  | zero => trivial
  | succ d ih =>
    simp only [growWith]
    split_ifs
    · trivial
    · rcases hc : chosen (numCands X) y P s with _ | c
      · trivial
      · simp only
        by_cases hi : improveAt y s c.2 ≤ 0
        · rw [ite_eq_left hi]; trivial
        · rw [ite_eq_right hi]
          have hm : c ∈ numCands X s := (List.mem_filter.1 (firstMax_mem hc)).1
          have e := mem_numCands hm
          refine ⟨?_, ?_, ih _, ih _⟩ <;> rw [rootRows_growWith] <;>
            cases hg : candGoesLeft y s c.2 <;>
            simp only [numDec, Bool.false_eq_true, ite_false, ite_true] <;> ext i <;> rw [e] <;>
            simp only [Finset.mem_sdiff, Finset.mem_filter, beq_false, beq_true, Bool.not_eq_true',
              decide_eq_true_eq, decide_eq_false_iff_not] <;> tauto

variable [Field F'] [LinearOrder F'] [IsStrictOrderedRing F']

theorem thresholds_strictMono (X : Fin n → Fin p → F) (f : Fin p → F → F')
    (hf : ∀ j, StrictMono (f j)) (s : Finset (Fin n)) (j : Fin p) :
    thresholds (fun i j => f j (X i j)) s j = (thresholds X s j).map (f j) := by
  unfold thresholds
  rw [List.map_insertionSort (r := (· ≤ ·)) (s := (· ≤ ·)) (f j) _
    (fun a _ b _ => ((hf j).le_iff_le).symm),
    ← List.dedup_map_of_injective (hf j).injective, List.map_map]
  rfl

/-- The candidates after a strictly increasing transformation of each
predictor are the same row sets for the same columns, in the same order. -/
theorem numCands_strictMono (X : Fin n → Fin p → F) (f : Fin p → F → F')
    (hf : ∀ j, StrictMono (f j)) (s : Finset (Fin n)) :
    (numCands (fun i j => f j (X i j)) s).map (Prod.map Prod.fst id) =
      (numCands X s).map (Prod.map Prod.fst id) := by
  unfold numCands
  simp only [List.map_flatMap, List.map_map]
  congr 1
  funext j
  rw [thresholds_strictMono X f hf s j, ← List.map_tail, List.zip_map, List.map_map]
  refine List.map_congr_left fun vw _ => ?_
  simp only [Function.comp, Prod.map, id, Prod.mk.injEq, true_and]
  exact Finset.filter_congr fun i _ => (hf j).le_iff_le

/-- **Monotone invariance.** Applying a strictly increasing function to each
predictor gives the same grown tree up to the cut values: the same split
variables, the same rows in every node and the same directions. -/
theorem growWith_numCands_strictMono (X : Fin n → Fin p → F) (f : Fin p → F → F')
    (hf : ∀ j, StrictMono (f j)) (y : Fin n → Fin K) (P : Params) (alpha : ℚ) (d : ℕ)
    (s : Finset (Fin n)) :
    (growWith (numCands fun i j => f j (X i j)) y P alpha d s).mapS (Split.mapLab Prod.fst) =
      (growWith (numCands X) y P alpha d s).mapS (Split.mapLab Prod.fst) :=
  growWith_mapLab _ _ _ _ (numCands_strictMono X f hf) y P alpha d s

end Numeric

end RR.Cart
