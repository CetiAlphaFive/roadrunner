import RR.Frf.Grow

/-!
# `frf()`: the three kinds of forest and their aggregation

Tree `t` of a forest is grown on its own bag `c t` (in-bag counts per row;
the matrix `inbag.counts` of a fit with `keep.inbag = TRUE`). The root of the
tree holds the rows with a positive count (`bag`).

* `regTask`: regression. Criterion `regCrit`, a node is pure when its
  responses are all equal, a leaf predicts the in-bag mean.
* `clsTask`: classification. Criterion `giniCrit`, a node is pure when it
  holds one class, a leaf predicts a class with the largest in-bag count
  (drawn at random among several).
* `probTask`: probability forest. The same criterion and purity test; a leaf
  keeps the in-bag class proportions.

The forest aggregates as the engine does (src/frf_frf.cpp):

* regression: the mean of the tree predictions (`forestPred`);
* classification: a class with the most tree votes (`votes`, `IsTop`);
* probability: the mean over the trees of the leaf proportions
  (`forestProb`);
* out of bag: the same over the trees whose bag does not hold the row
  (`oobTrees`, `oobPred`, `oobVotes`, `oobProb`); a row every bag holds has
  no out-of-bag prediction.

Main results

* `forestPred_eq_weights`, `forestW_nonneg`, `sum_forestW`: **a regression
  forest is a weighted nearest-neighbour method**: its prediction is
  `Σ i, w i x · y i` with weights that depend on the response only through
  the trees, are non-negative and add up to one;
  `forestPred_ge`, `forestPred_le`: predictions stay within the range of the
  training responses;
* `forestProb_eq_weights`, `forestProb_nonneg`, `sum_forestProb`: the
  probability forest uses the same weights on the class indicators; its
  predictions are non-negative and add up to one;
* `sum_votes`: every tree casts one vote;
* `leafW_oob`, `IsTree.of_oob_reg`, `IsTree.of_oob_cls`, `IsTree.of_oob_prob`:
  **out-of-bag predictions are honest**: a tree whose bag does not hold a row
  is still a grown tree, with the same leaves, when the response of that row
  is changed, and the row has weight zero in it;
* `IsTree.affine`, `forestPred_affine`: `a y + b` (`a ≠ 0`) gives the same
  trees with leaf values `a v + b`;
* `IsTree.relabel`: renaming the classes renames the leaves;
* `IsTree.strictMono`, `predict_strictMono`, `route_map_affine`,
  `dec_map_not_invariant`: strictly increasing transformations of the
  predictors keep the tree and the predictions of the rows of its bag, and
  increasing affine ones keep the prediction of every point; but a point
  that is not in the bag can change sides under a non-affine one, because
  the stored threshold is a midpoint;
* `IsTree.decSum_eq_sse`, `IsTree.impVar_nonneg_reg`,
  `IsTree.impVar_nonneg_cls`: impurity importance.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Frf

open Finset RR.Cart

variable {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {J : Type*} [DecidableEq J]
variable {κ : Type*} [Fintype κ] [DecidableEq κ] {V V' : Type*}
variable {τ : Type*} [Fintype τ]

/-- The rows a tree is grown on: those with a positive in-bag count. -/
def bag (c : ι → ℕ) : Finset ι := univ.filter fun i => 0 < c i

theorem mem_bag {c : ι → ℕ} {i : ι} : i ∈ bag c ↔ 0 < c i := by simp [bag]

/-- Regression. -/
def regTask (c : ι → ℕ) (y : ι → α) : Task ι α α where
  crit := regCrit c y
  pure := Pure y
  leafOK := fun s v => v = wmean (wt c) y s

/-- Classification. -/
def clsTask (c : ι → ℕ) (y : ι → κ) : Task ι κ α where
  crit := giniCrit c y
  pure := Pure y
  leafOK := fun s k => IsTop (cnt c y s) k

/-- Probability forest. -/
def probTask (c : ι → ℕ) (y : ι → κ) : Task ι (κ → α) α where
  crit := giniCrit c y
  pure := Pure y
  leafOK := fun s v => v = prop c y s

/-- **A tree the engine may grow from the bag `c`**, the candidates of the
node at path `π` being `cand π`. -/
def IsTree (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params)
    (cand : List Bool → Finset J) (t : Cart.Tree (Split J α) V) : Prop :=
  IsGrown T X c P cand 0 t (bag c)

instance (T : Task ι V α) (X : ι → J → α) (c : ι → ℕ) (P : Params)
    (cand : List Bool → Finset J) (t : Cart.Tree (Split J α) V) :
    Decidable (IsTree T X c P cand t) :=
  inferInstanceAs (Decidable (IsGrown T X c P cand 0 t (bag c)))

theorem nb_pos_of_subset_bag {c : ι → ℕ} {s : Finset ι} (hs : s ⊆ bag c) (hne : s.Nonempty) :
    0 < nb c s := nb_pos c hne fun i hi => mem_bag.1 (hs hi)

/-! ### One tree as a weighted average -/

/-- The weight of training row `i` in the prediction of one tree at `x`: its
in-bag count over the in-bag size of the leaf of `x`, when the row is in that
leaf. -/
def leafW (c : ι → ℕ) (t : Cart.Tree (Split J α) V) (X : ι → J → α) (x : J → α) (i : ι) : α :=
  if t.route dec (X i) = t.route dec x then
    (c i : α) / (nb c (leafRows t X (bag c) x) : α) else 0

theorem leafW_nonneg (c : ι → ℕ) (t : Cart.Tree (Split J α) V) (X : ι → J → α) (x : J → α)
    (i : ι) : (0 : α) ≤ leafW c t X x i := by
  unfold leafW
  split_ifs
  · exact div_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _)
  · exact le_rfl

/-- A row that is not in the bag of a tree has weight zero in it. -/
theorem leafW_oob {c : ι → ℕ} (t : Cart.Tree (Split J α) V) (X : ι → J → α) (x : J → α)
    {i : ι} (h : c i = 0) : (leafW c t X x i : α) = 0 := by
  unfold leafW
  split_ifs <;> simp [h]

/-- The weights reproduce the in-bag mean of the leaf, for any response. -/
theorem sum_leafW_mul (c : ι → ℕ) (t : Cart.Tree (Split J α) V) (X : ι → J → α) (x : J → α)
    (z : ι → α) :
    ∑ i, leafW c t X x i * z i = wmean (wt c) z (leafRows t X (bag c) x) := by
  unfold wmean wysum
  rw [wsum_wt, Finset.sum_div]
  simp only [leafW]
  generalize (nb c (leafRows t X (bag c) x) : α) = N
  have h : leafRows t X (bag c) x =
      univ.filter fun i => 0 < c i ∧ t.route dec (X i) = t.route dec x := by
    ext i
    simp [mem_leafRows, mem_bag]
  rw [h, Finset.sum_filter]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h1 : t.route dec (X i) = t.route dec x
  · by_cases h2 : 0 < c i
    · simp only [h1, h2, ite_true, and_self, wt]; ring
    · have h3 : c i = 0 := Nat.eq_zero_of_not_pos h2
      simp [h1, h3]
  · simp [h1]

theorem wmean_one (c : ι → ℕ) (s : Finset ι) (h : 0 < nb c s) :
    wmean (wt c) (fun _ => (1 : α)) s = 1 := by
  unfold wmean wysum
  simp only [mul_one]
  rw [← wsum, wsum_wt]
  exact div_self (by exact_mod_cast h.ne')

theorem le_wmean (c : ι → ℕ) (y : ι → α) (s : Finset ι) (a : α) (h : 0 < nb c s)
    (ha : ∀ i ∈ s, a ≤ y i) : a ≤ wmean (wt c) y s := by
  have hW : (0 : α) < wsum (wt c : ι → α) s := by rw [wsum_wt]; exact_mod_cast h
  unfold wmean
  rw [le_div_iff₀ hW, wsum, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => by
    rw [mul_comm]; exact mul_le_mul_of_nonneg_left (ha i hi) (Nat.cast_nonneg _)

theorem wmean_le (c : ι → ℕ) (y : ι → α) (s : Finset ι) (b : α) (h : 0 < nb c s)
    (hb : ∀ i ∈ s, y i ≤ b) : wmean (wt c) y s ≤ b := by
  have hW : (0 : α) < wsum (wt c : ι → α) s := by rw [wsum_wt]; exact_mod_cast h
  unfold wmean
  rw [div_le_iff₀ hW, wsum, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => by
    rw [mul_comm]; exact mul_le_mul_of_nonneg_right (hb i hi) (Nat.cast_nonneg _)

section OneTree

variable {T : Task ι V α} {X : ι → J → α} {c : ι → ℕ} {P : Params}
  {cand : List Bool → Finset J}

/-- Every leaf of a grown tree has a positive in-bag size. -/
theorem IsTree.nb_leaf_pos {t : Cart.Tree (Split J α) V} (h : IsTree T X c P cand t)
    (hb : (bag c).Nonempty) (x : J → α) : 0 < nb c (leafRows t X (bag c) x) :=
  nb_pos_of_subset_bag (leafRows_subset _ _ _ _) (IsGrown.cell_nonempty h hb x)

/-- The weights of one tree add up to one. -/
theorem IsTree.sum_leafW {t : Cart.Tree (Split J α) V} (h : IsTree T X c P cand t)
    (hb : (bag c).Nonempty) (x : J → α) : ∑ i, (leafW c t X x i : α) = 1 := by
  have := sum_leafW_mul c t X x (fun _ => (1 : α))
  simp only [mul_one] at this
  rw [this, wmean_one c _ (h.nb_leaf_pos hb x)]

/-- A regression tree predicts the in-bag mean of the leaf. -/
theorem IsTree.predict_reg {y : ι → α} {t : Cart.Tree (Split J α) α}
    (h : IsTree (regTask c y) X c P cand t) (x : J → α) :
    t.predict dec x = wmean (wt c) y (leafRows t X (bag c) x) :=
  IsGrown.leafOK_cell h x

/-- A classification tree predicts a class with the largest in-bag count in
the leaf. -/
theorem IsTree.predict_cls {y : ι → κ} {t : Cart.Tree (Split J α) κ}
    (h : IsTree (clsTask c y) X c P cand t) (x : J → α) :
    IsTop (cnt c y (leafRows t X (bag c) x)) (t.predict dec x) :=
  IsGrown.leafOK_cell h x

/-- A probability tree predicts the in-bag class proportions of the leaf. -/
theorem IsTree.predict_prob {y : ι → κ} {t : Cart.Tree (Split J α) (κ → α)}
    (h : IsTree (probTask c y) X c P cand t) (x : J → α) :
    t.predict dec x = prop c y (leafRows t X (bag c) x) :=
  IsGrown.leafOK_cell h x

/-- A regression tree's prediction as a weighted sum of the responses. -/
theorem IsTree.predict_eq_weights {y : ι → α} {t : Cart.Tree (Split J α) α}
    (h : IsTree (regTask c y) X c P cand t) (x : J → α) :
    t.predict dec x = ∑ i, leafW c t X x i * y i := by
  rw [sum_leafW_mul, h.predict_reg]

/-- A probability tree's prediction as the same weighted sum of the class
indicators. -/
theorem IsTree.prob_eq_weights {y : ι → κ} {t : Cart.Tree (Split J α) (κ → α)}
    (h : IsTree (probTask c y) X c P cand t) (x : J → α) (k : κ) :
    t.predict dec x k = ∑ i, leafW c t X x i * ind y k i := by
  rw [sum_leafW_mul, h.predict_prob, prop_eq_wmean]

/-- Replacing the task by one that agrees with it on the rows of the bag. -/
theorem IsTree.congr_task {T' : Task ι V α} {t : Cart.Tree (Split J α) V}
    (hb : (bag c).Nonempty)
    (hc : ∀ L R : Finset ι, L ⊆ bag c → R ⊆ bag c → T.crit L R = T'.crit L R)
    (hp : ∀ u, u ⊆ bag c → (T.pure u ↔ T'.pure u))
    (hl : ∀ u, u ⊆ bag c → ∀ v, T.leafOK u v → T'.leafOK u v)
    (h : IsTree T X c P cand t) : IsTree T' X c P cand t := by
  have := IsGrown.transfer (T' := T') id hb
    (fun L R L' R' h1 h2 h3 h4 _ _ _ _ _ _ => by rw [hc L R h1 h2, hc L' R' h3 h4])
    (fun u hu _ => hp u hu) (fun u hu _ v hv => hl u hu v hv) h
  simpa [IsTree] using this

end OneTree

/-! ### Out-of-bag honesty -/

theorem wmean_congr (w : ι → α) {y y' : ι → α} {s : Finset ι} (h : ∀ i ∈ s, y i = y' i) :
    wmean w y s = wmean w y' s := by
  unfold wmean wysum
  rw [Finset.sum_congr rfl fun i hi => by rw [h i hi]]

theorem regCrit_congr (c : ι → ℕ) {y y' : ι → α} {L R : Finset ι}
    (h : ∀ i ∈ L ∪ R, y i = y' i) : regCrit c y L R = regCrit c y' L R := by
  unfold regCrit
  rw [wmean_congr _ h]
  unfold csum
  rw [Finset.sum_congr rfl fun i hi => by rw [h i (Finset.mem_union_left _ hi)],
    Finset.sum_congr (s₁ := R) rfl fun i hi => by rw [h i (Finset.mem_union_right _ hi)]]

theorem cnt_congr (c : ι → ℕ) {y y' : ι → κ} {s : Finset ι} (h : ∀ i ∈ s, y i = y' i) :
    cnt c y s = cnt c y' s := by
  funext k
  unfold cnt
  rw [Finset.filter_congr fun i hi => by rw [h i hi]]

theorem giniCrit_congr (c : ι → ℕ) {y y' : ι → κ} {L R : Finset ι}
    (h : ∀ i ∈ L ∪ R, y i = y' i) : (giniCrit c y L R : α) = giniCrit c y' L R := by
  unfold giniCrit
  rw [cnt_congr c h, cnt_congr c fun i hi => h i (Finset.mem_union_left _ hi),
    cnt_congr c fun i hi => h i (Finset.mem_union_right _ hi)]

theorem pure_congr {β : Type*} {y y' : ι → β} {s : Finset ι} (h : ∀ i ∈ s, y i = y' i) :
    Pure y s ↔ Pure y' s := by
  unfold Pure
  constructor
  · intro hp i hi i' hi'; rw [← h i hi, ← h i' hi']; exact hp i hi i' hi'
  · intro hp i hi i' hi'; rw [h i hi, h i' hi']; exact hp i hi i' hi'

section Honest

variable {X : ι → J → α} {c : ι → ℕ} {P : Params} {cand : List Bool → Finset J}

/-- A regression tree depends on the response only through the rows of its
bag. -/
theorem IsTree.congr_reg {y y' : ι → α} {t : Cart.Tree (Split J α) α}
    (hb : (bag c).Nonempty) (hy : ∀ i ∈ bag c, y i = y' i)
    (h : IsTree (regTask c y) X c P cand t) : IsTree (regTask c y') X c P cand t :=
  h.congr_task hb
    (fun L R hL hR => regCrit_congr c fun i hi =>
      hy i ((Finset.union_subset hL hR) hi))
    (fun u hu => pure_congr fun i hi => hy i (hu hi))
    (fun u hu v hv => by
      change v = wmean (wt c) y' u
      rw [← wmean_congr _ fun i hi => hy i (hu hi)]; exact hv)

theorem IsTree.congr_cls {y y' : ι → κ} {t : Cart.Tree (Split J α) κ}
    (hb : (bag c).Nonempty) (hy : ∀ i ∈ bag c, y i = y' i)
    (h : IsTree (clsTask (α := α) c y) X c P cand t) : IsTree (clsTask c y') X c P cand t :=
  h.congr_task hb
    (fun L R hL hR => giniCrit_congr c fun i hi =>
      hy i ((Finset.union_subset hL hR) hi))
    (fun u hu => pure_congr fun i hi => hy i (hu hi))
    (fun u hu v hv => by
      change IsTop (cnt c y' u) v
      rw [← cnt_congr c fun i hi => hy i (hu hi)]; exact hv)

theorem IsTree.congr_prob {y y' : ι → κ} {t : Cart.Tree (Split J α) (κ → α)}
    (hb : (bag c).Nonempty) (hy : ∀ i ∈ bag c, y i = y' i)
    (h : IsTree (probTask c y) X c P cand t) : IsTree (probTask c y') X c P cand t :=
  h.congr_task hb
    (fun L R hL hR => giniCrit_congr c fun i hi =>
      hy i ((Finset.union_subset hL hR) hi))
    (fun u hu => pure_congr fun i hi => hy i (hu hi))
    (fun u hu v hv => by
      change v = prop c y' u
      unfold prop
      rw [← cnt_congr c fun i hi => hy i (hu hi)]; exact hv)

/-- **Out-of-bag honesty, regression**: a tree whose bag does not hold row
`i` is a grown tree, with the same splits and leaf values, for any other
response of row `i`. -/
theorem IsTree.of_oob_reg {y y' : ι → α} {t : Cart.Tree (Split J α) α} {i : ι}
    (hb : (bag c).Nonempty) (hi : c i = 0) (hy : ∀ i', i' ≠ i → y i' = y' i')
    (h : IsTree (regTask c y) X c P cand t) : IsTree (regTask c y') X c P cand t :=
  h.congr_reg hb fun i' hi' => hy i' fun e => by
    rw [e] at hi'; exact absurd (mem_bag.1 hi') (by omega)

/-- Out-of-bag honesty, classification. -/
theorem IsTree.of_oob_cls {y y' : ι → κ} {t : Cart.Tree (Split J α) κ} {i : ι}
    (hb : (bag c).Nonempty) (hi : c i = 0) (hy : ∀ i', i' ≠ i → y i' = y' i')
    (h : IsTree (clsTask (α := α) c y) X c P cand t) : IsTree (clsTask c y') X c P cand t :=
  h.congr_cls hb fun i' hi' => hy i' fun e => by
    rw [e] at hi'; exact absurd (mem_bag.1 hi') (by omega)

/-- Out-of-bag honesty, probability forest. -/
theorem IsTree.of_oob_prob {y y' : ι → κ} {t : Cart.Tree (Split J α) (κ → α)} {i : ι}
    (hb : (bag c).Nonempty) (hi : c i = 0) (hy : ∀ i', i' ≠ i → y i' = y' i')
    (h : IsTree (probTask c y) X c P cand t) : IsTree (probTask c y') X c P cand t :=
  h.congr_prob hb fun i' hi' => hy i' fun e => by
    rw [e] at hi'; exact absurd (mem_bag.1 hi') (by omega)

end Honest

/-! ### The forest -/

/-- Regression forest: the mean of the tree predictions. -/
def forestPred (F : τ → Cart.Tree (Split J α) α) (x : J → α) : α :=
  (∑ t, (F t).predict dec x) / (Fintype.card τ : α)

/-- The forest weight of training row `i` at `x`: the mean over the trees of
the tree weights (`get_forest_weights()` with new data). -/
def forestW (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) V) (X : ι → J → α) (x : J → α)
    (i : ι) : α :=
  (∑ t, leafW (c t) (F t) X x i) / (Fintype.card τ : α)

theorem forestW_nonneg (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) V) (X : ι → J → α)
    (x : J → α) (i : ι) : (0 : α) ≤ forestW c F X x i :=
  div_nonneg (Finset.sum_nonneg fun t _ => leafW_nonneg _ _ _ _ _) (Nat.cast_nonneg _)

section Forest

variable {X : ι → J → α} {c : τ → ι → ℕ} {P : Params} {cand : τ → List Bool → Finset J}

theorem card_ne_zero [Nonempty τ] : (Fintype.card τ : α) ≠ 0 := by
  exact_mod_cast Fintype.card_ne_zero

/-- **The forest weights add up to one.** -/
theorem sum_forestW [Nonempty τ] {T : τ → Task ι V α} {F : τ → Cart.Tree (Split J α) V}
    (h : ∀ t, IsTree (T t) X (c t) P (cand t) (F t)) (hb : ∀ t, (bag (c t)).Nonempty)
    (x : J → α) : ∑ i, (forestW c F X x i : α) = 1 := by
  unfold forestW
  rw [← Finset.sum_div, Finset.sum_comm]
  simp only [(h _).sum_leafW (hb _) x, Finset.sum_const, Finset.card_univ, nsmul_eq_mul,
    mul_one]
  exact div_self card_ne_zero

/-- **A regression forest is a weighted average of the training responses.** -/
theorem forestPred_eq_weights {y : ι → α} {F : τ → Cart.Tree (Split J α) α}
    (h : ∀ t, IsTree (regTask (c t) y) X (c t) P (cand t) (F t)) (x : J → α) :
    forestPred F x = ∑ i, forestW c F X x i * y i := by
  unfold forestPred forestW
  simp only [(h _).predict_eq_weights x, div_mul_eq_mul_div, Finset.sum_mul]
  rw [← Finset.sum_div, Finset.sum_comm]

/-- Predictions are at least the smallest training response. -/
theorem forestPred_ge [Nonempty τ] {y : ι → α} {F : τ → Cart.Tree (Split J α) α}
    (h : ∀ t, IsTree (regTask (c t) y) X (c t) P (cand t) (F t))
    (hb : ∀ t, (bag (c t)).Nonempty) (a : α) (ha : ∀ i, a ≤ y i) (x : J → α) :
    a ≤ forestPred F x := by
  have hT : (0 : α) < (Fintype.card τ : α) := by exact_mod_cast Fintype.card_pos
  unfold forestPred
  rw [le_div_iff₀ hT]
  calc a * (Fintype.card τ : α) = ∑ _t : τ, a := by simp [mul_comm]
    _ ≤ ∑ t, (F t).predict dec x := Finset.sum_le_sum fun t _ => by
        rw [(h t).predict_reg x]
        exact le_wmean _ _ _ _ ((h t).nb_leaf_pos (hb t) x) fun i _ => ha i

/-- Predictions are at most the largest training response. -/
theorem forestPred_le [Nonempty τ] {y : ι → α} {F : τ → Cart.Tree (Split J α) α}
    (h : ∀ t, IsTree (regTask (c t) y) X (c t) P (cand t) (F t))
    (hb : ∀ t, (bag (c t)).Nonempty) (b : α) (hy : ∀ i, y i ≤ b) (x : J → α) :
    forestPred F x ≤ b := by
  have hT : (0 : α) < (Fintype.card τ : α) := by exact_mod_cast Fintype.card_pos
  unfold forestPred
  rw [div_le_iff₀ hT]
  calc ∑ t, (F t).predict dec x ≤ ∑ _t : τ, b := Finset.sum_le_sum fun t _ => by
        rw [(h t).predict_reg x]
        exact wmean_le _ _ _ _ ((h t).nb_leaf_pos (hb t) x) fun i _ => hy i
    _ = b * (Fintype.card τ : α) := by simp [mul_comm]

end Forest

/-- Number of trees voting for class `k` at `x`. -/
def votes (F : τ → Cart.Tree (Split J α) κ) (x : J → α) (k : κ) : ℕ :=
  (univ.filter fun t => (F t).predict dec x = k).card

/-- Every tree casts exactly one vote. The forest's class is a class `k`
with `IsTop (votes F x) k`; the vote fractions `votes / trees` therefore add
up to one. -/
theorem sum_votes (F : τ → Cart.Tree (Split J α) κ) (x : J → α) :
    ∑ k, votes F x k = Fintype.card τ := by
  unfold votes
  rw [← Finset.card_univ]
  exact (Finset.card_eq_sum_card_fiberwise fun t _ => Finset.mem_univ _).symm

/-- Probability forest: the mean over the trees of the leaf proportions. -/
def forestProb (F : τ → Cart.Tree (Split J α) (κ → α)) (x : J → α) (k : κ) : α :=
  (∑ t, (F t).predict dec x k) / (Fintype.card τ : α)

section ProbForest

variable {X : ι → J → α} {c : τ → ι → ℕ} {P : Params} {cand : τ → List Bool → Finset J}
  {y : ι → κ} {F : τ → Cart.Tree (Split J α) (κ → α)}

/-- **A probability forest is the same weighted average, of the class
indicators.** -/
theorem forestProb_eq_weights
    (h : ∀ t, IsTree (probTask (c t) y) X (c t) P (cand t) (F t)) (x : J → α) (k : κ) :
    forestProb F x k = ∑ i, forestW c F X x i * ind y k i := by
  unfold forestProb forestW
  simp only [(h _).prob_eq_weights x k, div_mul_eq_mul_div, Finset.sum_mul]
  rw [← Finset.sum_div, Finset.sum_comm]

theorem forestProb_nonneg
    (h : ∀ t, IsTree (probTask (c t) y) X (c t) P (cand t) (F t)) (x : J → α) (k : κ) :
    0 ≤ forestProb F x k := by
  unfold forestProb
  refine div_nonneg (Finset.sum_nonneg fun t _ => ?_) (Nat.cast_nonneg _)
  rw [(h t).predict_prob x]
  exact prop_nonneg _ _ _ _

/-- **The predicted probabilities add up to one.** -/
theorem sum_forestProb [Nonempty τ]
    (h : ∀ t, IsTree (probTask (c t) y) X (c t) P (cand t) (F t))
    (hb : ∀ t, (bag (c t)).Nonempty) (x : J → α) : ∑ k, forestProb F x k = 1 := by
  unfold forestProb
  rw [← Finset.sum_div, Finset.sum_comm]
  have h1 : ∀ t, ∑ k, (F t).predict dec x k = 1 := fun t => by
    rw [(h t).predict_prob x]
    exact sum_prop _ _ _ ((h t).nb_leaf_pos (hb t) x)
  simp only [h1, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one]
  exact div_self card_ne_zero

end ProbForest

/-! ### Out of bag -/

/-- The trees whose bag does not hold row `i`. -/
def oobTrees (c : τ → ι → ℕ) (i : ι) : Finset τ := univ.filter fun t => c t i = 0

/-- Out-of-bag prediction of a regression forest for training row `i`: the
mean over the trees that do not hold the row; none (`NA`) when every tree
holds it. -/
def oobPred (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) α) (X : ι → J → α) (i : ι) :
    Option α :=
  if (oobTrees c i).Nonempty then
    some ((∑ t ∈ oobTrees c i, (F t).predict dec (X i)) / ((oobTrees c i).card : α))
  else none

/-- Out-of-bag votes of a classification forest for training row `i`. The
out-of-bag class is a top class of these votes; `probabilities` of the fit
are the votes over the number of out-of-bag trees. -/
def oobVotes (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) κ) (X : ι → J → α) (i : ι)
    (k : κ) : ℕ :=
  ((oobTrees c i).filter fun t => (F t).predict dec (X i) = k).card

theorem sum_oobVotes (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) κ) (X : ι → J → α)
    (i : ι) : ∑ k, oobVotes c F X i k = (oobTrees c i).card :=
  (Finset.card_eq_sum_card_fiberwise fun t _ => Finset.mem_univ _).symm

/-- Out-of-bag probabilities of a probability forest for training row `i`. -/
def oobProb (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) (κ → α)) (X : ι → J → α) (i : ι) :
    Option (κ → α) :=
  if (oobTrees c i).Nonempty then
    some fun k => (∑ t ∈ oobTrees c i, (F t).predict dec (X i) k) / ((oobTrees c i).card : α)
  else none

/-- The rows with an out-of-bag prediction. -/
def oobRows (c : τ → ι → ℕ) : Finset ι := univ.filter fun i => (oobTrees c i).Nonempty

/-- `prediction.error` of a regression fit: the mean squared out-of-bag error
over the rows that have an out-of-bag prediction. -/
def oobMSE (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) α) (X : ι → J → α) (y : ι → α) : α :=
  (∑ i ∈ oobRows c, ((oobPred c F X i).getD 0 - y i) ^ 2) / ((oobRows c).card : α)

/-- `prediction.error` of a classification fit whose out-of-bag classes are
`pred`: the share of the rows with an out-of-bag prediction that are
misclassified. -/
def oobMis (c : τ → ι → ℕ) (pred : ι → κ) (y : ι → κ) : α :=
  (((oobRows c).filter fun i => pred i ≠ y i).card : α) / ((oobRows c).card : α)

/-- `prediction.error` of a probability forest: the mean of
`(1 - p(true class))²` over the rows with an out-of-bag prediction. -/
def oobProbErr (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) (κ → α)) (X : ι → J → α)
    (y : ι → κ) : α :=
  (∑ i ∈ oobRows c, (1 - (oobProb c F X i).getD 0 (y i)) ^ 2) / ((oobRows c).card : α)

/-- A row has weight zero in every tree used for its out-of-bag prediction:
the out-of-bag prediction is a weighted average of the **other** rows'
responses. -/
theorem leafW_oobTrees {c : τ → ι → ℕ} (F : τ → Cart.Tree (Split J α) V) (X : ι → J → α)
    (x : J → α) {i : ι} {t : τ} (ht : t ∈ oobTrees c i) : (leafW (c t) (F t) X x i : α) = 0 :=
  leafW_oob _ _ _ (by simpa [oobTrees] using ht)

/-! ### Changes of the response -/

section Response

variable {X : ι → J → α} {c : ι → ℕ} {P : Params} {cand : List Bool → Finset J}

/-- **Affine changes of the response**: for `a ≠ 0` the trees of `a y + b`
are the trees of `y` with leaf values `a v + b` (given the same candidates). -/
theorem IsTree.affine {y : ι → α} {t : Cart.Tree (Split J α) α} (a b : α) (ha : a ≠ 0)
    (hb : (bag c).Nonempty) (h : IsTree (regTask c y) X c P cand t) :
    IsTree (regTask c fun i => a * y i + b) X c P cand (t.mapV fun v => a * v + b) := by
  have ha2 : 0 < a ^ 2 := by positivity
  refine IsGrown.transfer (T' := regTask c fun i => a * y i + b) (fun v => a * v + b) hb ?_ ?_ ?_ h
  · intro L R L' R' hL hR hL' hR' nL nR nL' nR' hd hd'
    change regCrit c y L R ≤ regCrit c y L' R' ↔
      regCrit c (fun i => a * y i + b) L R ≤ regCrit c (fun i => a * y i + b) L' R'
    rw [regCrit_affine c y a b hd (nb_pos_of_subset_bag hL nL) (nb_pos_of_subset_bag hR nR),
      regCrit_affine c y a b hd' (nb_pos_of_subset_bag hL' nL') (nb_pos_of_subset_bag hR' nR'),
      mul_le_mul_iff_right₀ ha2]
  · intro u hu hne
    change Pure y u ↔ Pure (fun i => a * y i + b) u
    unfold Pure
    refine forall₂_congr fun i _ => forall₂_congr fun i' _ => ?_
    constructor
    · intro e; simp only [e]
    · intro e; exact mul_left_cancel₀ ha (add_right_cancel e)
  · intro u hu hne v hv
    change a * v + b = wmean (wt c) (fun i => a * y i + b) u
    have hW : wsum (wt c : ι → α) u ≠ 0 := by
      rw [wsum_wt]; exact_mod_cast (nb_pos_of_subset_bag hu hne).ne'
    rw [wmean_affine _ _ _ _ _ hW]
    change v = wmean (wt c) y u at hv
    rw [hv]

/-- **Renaming the classes** renames the leaves (given the same candidates
and the same choices between ties). -/
theorem IsTree.relabel {y : ι → κ} {t : Cart.Tree (Split J α) κ} (σ : κ ≃ κ)
    (hb : (bag c).Nonempty) (h : IsTree (clsTask (α := α) c y) X c P cand t) :
    IsTree (clsTask (α := α) c fun i => σ (y i)) X c P cand (t.mapV σ) := by
  refine IsGrown.transfer (T' := clsTask (α := α) c fun i => σ (y i)) σ hb ?_ ?_ ?_ h
  · intro L R L' R' _ _ _ _ _ _ _ _ _ _
    change (giniCrit c y L R : α) ≤ giniCrit c y L' R' ↔
      (giniCrit c (fun i => σ (y i)) L R : α) ≤ giniCrit c (fun i => σ (y i)) L' R'
    rw [giniCrit_relabel, giniCrit_relabel]
  · intro u hu hne
    change Pure y u ↔ Pure (fun i => σ (y i)) u
    unfold Pure
    exact forall₂_congr fun i _ => forall₂_congr fun i' _ => σ.injective.eq_iff.symm
  · intro u hu hne k hk
    change IsTop (cnt c (fun i => σ (y i)) u) (σ k)
    intro k'
    have := hk (σ.symm k')
    rwa [← cnt_relabel c y σ u, ← cnt_relabel c y σ u k, Equiv.apply_symm_apply] at this

end Response

/-- The forest prediction follows an affine change of the leaf values. -/
theorem forestPred_affine [Nonempty τ] (F : τ → Cart.Tree (Split J α) α) (a b : α) (x : J → α) :
    forestPred (fun t => (F t).mapV fun v => a * v + b) x = a * forestPred F x + b := by
  unfold forestPred
  simp only [predict_mapV, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, nsmul_eq_mul]
  have := card_ne_zero (α := α) (τ := τ)
  field_simp

/-! ### Transformations of the predictors -/

section Predictors

variable {T : Task ι V α} {X : ι → J → α} {c : ι → ℕ} {P : Params}
  {cand : List Bool → Finset J}

/-- **Strictly increasing transformations of the predictors** (given the
same candidates): the same tree with the thresholds recomputed. -/
theorem IsTree.strictMono {f : J → α → α} (hf : ∀ j, StrictMono (f j))
    {t : Cart.Tree (Split J α) V} (h : IsTree T X c P cand t) :
    IsTree T (fun i j => f j (X i j)) c P cand (t.mapS (Split.map f)) :=
  IsGrown.strictMono hf h

theorem leafAt_mapS {S S' : Type*} (g : S → S') (t : Cart.Tree S V) (π : List Bool) :
    (t.mapS g).leafAt π = t.leafAt π := by
  induction t generalizing π with
  | leaf v => cases π <;> rfl
  | node s l r hl hr =>
    rcases π with _ | ⟨b, π⟩
    · rfl
    · cases b <;> simp [Cart.Tree.mapS, Cart.Tree.leafAt, hl, hr]

/-- Every row of the bag keeps its prediction by the tree. -/
theorem predict_strictMono {f : J → α → α} (hf : ∀ j, StrictMono (f j))
    {t : Cart.Tree (Split J α) V} (h : IsTree T X c P cand t) {i : ι} (hi : i ∈ bag c) :
    (t.mapS (Split.map f)).predict dec (fun j => f j (X i j)) = t.predict dec (X i) := by
  have h1 := Cart.Tree.leafAt_route dec (t.mapS (Split.map f)) (fun j => f j (X i j))
  rw [route_strictMono hf h i hi, leafAt_mapS, Cart.Tree.leafAt_route] at h1
  exact (Option.some.inj h1).symm

end Predictors

/-- The midpoint commutes with increasing affine maps, so under
`v ↦ a j * v + b j` with `a j > 0` **every** point is routed as before. -/
theorem dec_map_affine (a b : J → α) (ha : ∀ j, 0 < a j) (sp : Split J α) (x : J → α) :
    dec (sp.map fun j v => a j * v + b j) (fun j => a j * x j + b j) = dec sp x := by
  unfold dec Split.map Split.value
  refine decide_eq_decide.2 ?_
  have h := ha sp.var
  constructor
  · intro h1
    by_contra h2
    push Not at h2
    nlinarith
  · intro h1
    nlinarith

theorem route_map_affine (a b : J → α) (ha : ∀ j, 0 < a j) (t : Cart.Tree (Split J α) V)
    (x : J → α) :
    (t.mapS (Split.map fun j v => a j * v + b j)).route dec (fun j => a j * x j + b j) =
      t.route dec x := by
  induction t with
  | leaf v => rfl
  | node sp l r hl hr => simp [Cart.Tree.mapS, Cart.Tree.route, dec_map_affine a b ha, hl, hr]

/-- **A point outside the bag can change sides under a strictly increasing
transformation that is not affine**: the node holds the values 0 and 2, the
split value is 1 and the point 3/2 goes right; after cubing, the node holds
0 and 8, the split value is 4 and the point 27/8 goes left. So out-of-bag
predictions and predictions of new points are invariant to increasing affine
transformations of a predictor only. -/
theorem dec_map_not_invariant :
    dec (⟨(), 0, 2⟩ : Split Unit ℚ) (fun _ => 3 / 2) = false ∧
      dec ((⟨(), 0, 2⟩ : Split Unit ℚ).map fun _ v => v ^ 3) (fun _ => (3 / 2) ^ 3) = true ∧
      StrictMono fun v : ℚ => v ^ 3 := by
  refine ⟨by decide +kernel, by decide +kernel, ?_⟩
  exact fun a b hab => Odd.strictMono_pow (by decide) hab

/-! ### Impurity importance -/

section Importance

variable {X : ι → J → α} {c : ι → ℕ} {P : Params} {cand : List Bool → Finset J}

/-- **Regression: the criteria of the splits of a tree add up to the in-bag
sum of squares of the root minus that of the leaves.** -/
theorem IsTree.decSum_eq_sse {y : ι → α} {t : Cart.Tree (Split J α) α}
    (h : IsTree (regTask c y) X c P cand t) :
    decSum (regTask c y) X t (bag c) =
      nodeSSE (wt c) y (bag c) - t.leafSum dec X (fun u _ => nodeSSE (wt c) y u) (bag c) :=
  IsGrown.decSum_eq (fun u => nodeSSE (wt c) y u)
    (fun L R hL hR nL nR hd =>
      regCrit_eq_decrease c y hd (nb_pos_of_subset_bag hL nL) (nb_pos_of_subset_bag hR nR)) h

/-- Regression: the impurity importance of a predictor is non-negative. -/
theorem IsTree.impVar_nonneg_reg {y : ι → α} {t : Cart.Tree (Split J α) α}
    (h : IsTree (regTask c y) X c P cand t) (j : J) :
    0 ≤ impVar (regTask c y) X j t (bag c) :=
  IsGrown.impVar_nonneg j (fun L R _ _ _ _ _ => regCrit_nonneg c y L R) h

/-- Classification and probability forests: the same. -/
theorem IsTree.impVar_nonneg_cls {y : ι → κ} {t : Cart.Tree (Split J α) κ}
    (h : IsTree (clsTask (α := α) c y) X c P cand t) (j : J) :
    0 ≤ impVar (clsTask (α := α) c y) X j t (bag c) :=
  IsGrown.impVar_nonneg j (fun L R hL hR nL nR hd =>
    giniCrit_nonneg c y hd (nb_pos_of_subset_bag hL nL) (nb_pos_of_subset_bag hR nR)) h

end Importance

/-- `variable.importance` with `importance = "impurity"`: the importances of
the trees, added up and divided by the number of trees. -/
def forestImp (T : τ → Task ι V α) (c : τ → ι → ℕ) (F : τ → Cart.Tree (Split J α) V)
    (X : ι → J → α) (j : J) : α :=
  (∑ t, impVar (T t) X j (F t) (bag (c t))) / (Fintype.card τ : α)

end RR.Frf
