import RR.Cart.Impurity

/-!
# `frf()`: the split criteria and the leaf values

A tree of a forest is grown on a bag: row `i` of the training data is held
`c i` times (`c i = 0`: the row is out of bag). Every statistic of a node is
a sum over the node's rows weighted by these in-bag counts
(`gather_payload` in src/frf_grow.cpp).

Regression. The engine centres the response at the node's in-bag mean `μ`
and scores a split of the node into `L` and `R` by

    (Σ_L c (y - μ))² / N_L + (Σ_R c (y - μ))² / N_R            (`regCrit`)

(`scan_sorted_reg`: `SL * SL / nl + SR * SR / nr` on the centred payload).

Classification and probability forests. With `N_k` the in-bag count of class
`k` the score is

    Σ_k L_k² / N_L + Σ_k R_k² / N_R - Σ_k N_k² / N             (`giniCrit`)

(`scan_sorted_cls`: `l2 / nl + r2 / nr - parent`).

Main results

* `regCrit_eq_decrease`: the regression score **is** the decrease of the
  in-bag sum of squares, `SSE(node) - SSE(L) - SSE(R)`; `regCrit_eq_means`:
  it equals `N_L N_R / N · (mean_L - mean_R)²`; `regCrit_nonneg`;
* `giniCrit_eq_improve`: the classification score is the decrease of
  `N · Gini` (`RR.Cart.giniImprove`); `giniCrit_nonneg`;
* `giniCrit_eq_sum_regCrit`: the Gini score is the sum over the classes of
  the regression score of the class indicator, so a classification tree is
  grown as a multi-response regression tree on the indicators;
* `regCrit_affine`, `giniCrit_relabel`: the effect of an affine change of the
  response and of renaming the classes;
* `prop_eq_wmean`, `sum_prop`, `prop_nonneg`: the class proportions of a leaf
  are the in-bag means of the indicators, non-negative, and add up to one;
* `isTop_miscount`: the majority class minimises the in-bag misclassified
  count of a leaf.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Frf

open Finset RR.Cart

variable {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]
variable {ι : Type*} [DecidableEq ι]

/-! ### In-bag sizes -/

/-- In-bag size of a set of rows: the node size `N` of the engine. -/
def nb (c : ι → ℕ) (s : Finset ι) : ℕ := ∑ i ∈ s, c i

/-- The in-bag counts as weights in the field. -/
def wt (c : ι → ℕ) : ι → α := fun i => (c i : α)

theorem wsum_wt (c : ι → ℕ) (s : Finset ι) : wsum (wt c : ι → α) s = (nb c s : α) := by
  simp [wsum, wt, nb]

theorem nb_union (c : ι → ℕ) {L R : Finset ι} (h : Disjoint L R) :
    nb c (L ∪ R) = nb c L + nb c R := Finset.sum_union h

theorem nb_pos (c : ι → ℕ) {s : Finset ι} (hs : s.Nonempty) (hc : ∀ i ∈ s, 0 < c i) :
    0 < nb c s := Finset.sum_pos hc hs

theorem nb_mono (c : ι → ℕ) {s u : Finset ι} (h : s ⊆ u) : nb c s ≤ nb c u :=
  Finset.sum_le_sum_of_subset h

/-- All rows of the set have the same response: the engine's test for a pure
node (`ymin_ == ymax_`, or at most one class with a positive count). -/
def Pure {β : Type*} (y : ι → β) (s : Finset ι) : Prop := ∀ i ∈ s, ∀ i' ∈ s, y i = y i'

instance {β : Type*} [DecidableEq β] (y : ι → β) (s : Finset ι) : Decidable (Pure y s) := by
  unfold Pure; infer_instance

/-! ### Regression -/

/-- The centred in-bag sum `Σ c (y - μ)` over a set of rows (`SL`, `SR`). -/
def csum (c : ι → ℕ) (y : ι → α) (μ : α) (s : Finset ι) : α := ∑ i ∈ s, (c i : α) * (y i - μ)

theorem csum_eq (c : ι → ℕ) (y : ι → α) (μ : α) (s : Finset ι) :
    csum c y μ s = wysum (wt c) y s - μ * (nb c s : α) := by
  unfold csum wysum wt nb
  push_cast
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- **The regression split criterion of the engine**: the response is centred
at the in-bag mean of the node `L ∪ R`. -/
def regCrit (c : ι → ℕ) (y : ι → α) (L R : Finset ι) : α :=
  csum c y (wmean (wt c) y (L ∪ R)) L ^ 2 / (nb c L : α) +
    csum c y (wmean (wt c) y (L ∪ R)) R ^ 2 / (nb c R : α)

/-- The criterion from uncentred sums: `S_L²/N_L + S_R²/N_R - S²/N`. -/
theorem regCrit_raw (c : ι → ℕ) (y : ι → α) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) :
    regCrit c y L R =
      wysum (wt c) y L ^ 2 / (nb c L : α) + wysum (wt c) y R ^ 2 / (nb c R : α) -
        (wysum (wt c) y L + wysum (wt c) y R) ^ 2 / ((nb c L : α) + (nb c R : α)) := by
  have hS : wysum (wt c) y (L ∪ R) = wysum (wt c) y L + wysum (wt c) y R := Finset.sum_union hd
  have h1 : (0 : α) < (nb c L : α) := by exact_mod_cast hL
  have h2 : (0 : α) < (nb c R : α) := by exact_mod_cast hR
  have h3 : (0 : α) < (nb c L : α) + (nb c R : α) := add_pos h1 h2
  unfold regCrit
  rw [csum_eq, csum_eq]
  unfold wmean
  rw [wsum_wt, nb_union c hd, hS]
  push_cast
  generalize wysum (wt c) y L = a
  generalize wysum (wt c) y R = b
  generalize (nb c L : α) = m at *
  generalize (nb c R : α) = n at *
  have := h1.ne'
  have := h2.ne'
  have := h3.ne'
  field_simp
  ring

/-- **The regression criterion is the decrease of the in-bag sum of squares**
by the split. -/
theorem regCrit_eq_decrease (c : ι → ℕ) (y : ι → α) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) :
    regCrit c y L R =
      nodeSSE (wt c) y (L ∪ R) - nodeSSE (wt c) y L - nodeSSE (wt c) y R := by
  have h1 : (0 : α) < wsum (wt c : ι → α) L := by rw [wsum_wt]; exact_mod_cast hL
  have h2 : (0 : α) < wsum (wt c : ι → α) R := by rw [wsum_wt]; exact_mod_cast hR
  rw [regCrit_raw c y hd hL hR, sse_decrease_scan (wt c) y L R hd h1 h2, wsum_wt, wsum_wt]

/-- The criterion in closed form: `N_L N_R / N · (mean_L - mean_R)²`. -/
theorem regCrit_eq_means (c : ι → ℕ) (y : ι → α) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) :
    regCrit c y L R =
      (nb c L : α) * (nb c R : α) / ((nb c L : α) + (nb c R : α)) *
        (wmean (wt c) y L - wmean (wt c) y R) ^ 2 := by
  have h1 : (0 : α) < wsum (wt c : ι → α) L := by rw [wsum_wt]; exact_mod_cast hL
  have h2 : (0 : α) < wsum (wt c : ι → α) R := by rw [wsum_wt]; exact_mod_cast hR
  rw [regCrit_eq_decrease c y hd hL hR, sse_decrease (wt c) y L R hd h1 h2, wsum_wt, wsum_wt]

/-- The criterion is a sum of two squares over positive sizes: never
negative (no assumption needed). -/
theorem regCrit_nonneg (c : ι → ℕ) (y : ι → α) (L R : Finset ι) : 0 ≤ regCrit c y L R :=
  add_nonneg (div_nonneg (sq_nonneg _) (Nat.cast_nonneg _))
    (div_nonneg (sq_nonneg _) (Nat.cast_nonneg _))

theorem wysum_affine (c : ι → ℕ) (y : ι → α) (a b : α) (s : Finset ι) :
    wysum (wt c) (fun i => a * y i + b) s = a * wysum (wt c) y s + b * (nb c s : α) := by
  unfold wysum wt nb
  push_cast
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- An affine change `a y + b` of the response multiplies the criterion of
every split by `a²`. -/
theorem regCrit_affine (c : ι → ℕ) (y : ι → α) (a b : α) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) :
    regCrit c (fun i => a * y i + b) L R = a ^ 2 * regCrit c y L R := by
  have h1 : (0 : α) < (nb c L : α) := by exact_mod_cast hL
  have h2 : (0 : α) < (nb c R : α) := by exact_mod_cast hR
  have h3 : (0 : α) < (nb c L : α) + (nb c R : α) := add_pos h1 h2
  rw [regCrit_raw c _ hd hL hR, regCrit_raw c y hd hL hR, wysum_affine, wysum_affine]
  generalize wysum (wt c) y L = sL
  generalize wysum (wt c) y R = sR
  generalize (nb c L : α) = m at *
  generalize (nb c R : α) = n at *
  have := h1.ne'
  have := h2.ne'
  have := h3.ne'
  field_simp
  ring

/-! ### Classification -/

section Classes

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

/-- In-bag count of class `k` among the rows `s` (`Nk_[k]`). -/
def cnt (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) : ℕ := ∑ i ∈ s with y i = k, c i

theorem sum_cnt (c : ι → ℕ) (y : ι → κ) (s : Finset ι) : ∑ k, cnt c y s k = nb c s := by
  unfold cnt nb
  exact Finset.sum_fiberwise s y c

theorem cnt_union (c : ι → ℕ) (y : ι → κ) {L R : Finset ι} (hd : Disjoint L R) (k : κ) :
    cnt c y (L ∪ R) k = cnt c y L k + cnt c y R k := by
  unfold cnt
  rw [Finset.filter_union, Finset.sum_union (Finset.disjoint_filter_filter hd)]

theorem cnt_le_nb (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) : cnt c y s k ≤ nb c s :=
  Finset.sum_le_sum_of_subset (Finset.filter_subset _ _)

/-- The indicator of class `k` as a numeric response. -/
def ind (y : ι → κ) (k : κ) : ι → α := fun i => if y i = k then 1 else 0

theorem wysum_ind (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) :
    wysum (wt c) (ind y k : ι → α) s = (cnt c y s k : α) := by
  unfold wysum wt ind cnt
  push_cast
  rw [Finset.sum_filter]
  exact Finset.sum_congr rfl fun i _ => by split_ifs <;> simp

/-- **The classification split criterion of the engine** (Gini, count form). -/
def giniCrit (c : ι → ℕ) (y : ι → κ) (L R : Finset ι) : α :=
  (∑ k, (cnt c y L k : α) ^ 2) / (nb c L : α) + (∑ k, (cnt c y R k : α) ^ 2) / (nb c R : α) -
    (∑ k, (cnt c y (L ∪ R) k : α) ^ 2) / (nb c (L ∪ R) : α)

theorem tot_cnt (c : ι → ℕ) (y : ι → κ) (s : Finset ι) :
    tot (fun k => (cnt c y s k : α)) = (nb c s : α) := by
  unfold tot
  rw [← sum_cnt c y s]
  push_cast
  rfl

/-- **The classification criterion is the decrease of `N · Gini`** by the
split. -/
theorem giniCrit_eq_improve (c : ι → ℕ) (y : ι → κ) {L R : Finset ι} (hd : Disjoint L R) :
    (giniCrit c y L R : α) =
      giniImprove (fun k => (cnt c y L k : α)) (fun k => (cnt c y R k : α)) := by
  rw [giniImprove_eq_score]
  unfold giniCrit giniScore
  rw [tot_cnt, tot_cnt, nb_union c hd]
  unfold Cart.sq
  have h : ∀ k, (cnt c y (L ∪ R) k : α) =
      ((fun k => (cnt c y L k : α)) + fun k => (cnt c y R k : α)) k := by
    intro k
    rw [cnt_union c y hd k]
    simp
  simp only [h]
  push_cast
  rfl

/-- A split never increases the Gini impurity of the bag. -/
theorem giniCrit_nonneg (c : ι → ℕ) (y : ι → κ) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) : (0 : α) ≤ giniCrit c y L R := by
  rw [giniCrit_eq_improve c y hd]
  refine giniImprove_nonneg _ _ ?_ ?_
  · rw [tot_cnt]; exact_mod_cast hL
  · rw [tot_cnt]; exact_mod_cast hR

/-- **The Gini criterion is the sum over the classes of the regression
criterion of the class indicator.** -/
theorem giniCrit_eq_sum_regCrit (c : ι → ℕ) (y : ι → κ) {L R : Finset ι} (hd : Disjoint L R)
    (hL : 0 < nb c L) (hR : 0 < nb c R) :
    (giniCrit c y L R : α) = ∑ k, regCrit c (ind y k : ι → α) L R := by
  have h : ∀ k, regCrit c (ind y k : ι → α) L R =
      (cnt c y L k : α) ^ 2 / (nb c L : α) + (cnt c y R k : α) ^ 2 / (nb c R : α) -
        (cnt c y (L ∪ R) k : α) ^ 2 / (nb c (L ∪ R) : α) := by
    intro k
    rw [regCrit_raw c _ hd hL hR, wysum_ind, wysum_ind, cnt_union c y hd, nb_union c hd]
    push_cast
    rfl
  simp only [h]
  unfold giniCrit
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_div, Finset.sum_div,
    Finset.sum_div]

theorem cnt_relabel (c : ι → ℕ) (y : ι → κ) (σ : κ ≃ κ) (s : Finset ι) (k : κ) :
    cnt c (fun i => σ (y i)) s (σ k) = cnt c y s k := by
  unfold cnt
  congr 1
  ext i
  simp

/-- Renaming the classes leaves the criterion of every split unchanged. -/
theorem giniCrit_relabel (c : ι → ℕ) (y : ι → κ) (σ : κ ≃ κ) (L R : Finset ι) :
    (giniCrit c (fun i => σ (y i)) L R : α) = giniCrit c y L R := by
  have h : ∀ s : Finset ι, ∑ k, (cnt c (fun i => σ (y i)) s k : α) ^ 2 =
      ∑ k, (cnt c y s k : α) ^ 2 := by
    intro s
    rw [← Equiv.sum_comp σ]
    exact Finset.sum_congr rfl fun k _ => by rw [cnt_relabel]
  unfold giniCrit
  rw [h, h, h]

/-! ### Leaf values -/

/-- `k` has the largest count: a class the engine may give to a leaf, or the
forest to a row. Among several such classes the engine draws one at random
(`make_leaf`, `vote_argmax`). -/
def IsTop {β : Type*} [LE β] (f : κ → β) (k : κ) : Prop := ∀ k', f k' ≤ f k

instance {β : Type*} [LE β] [DecidableRel (α := β) (· ≤ ·)] (f : κ → β) (k : κ) :
    Decidable (IsTop f k) := by
  unfold IsTop; infer_instance

/-- A top class of a leaf minimises the in-bag count of misclassified rows. -/
theorem isTop_miscount (c : ι → ℕ) (y : ι → κ) (s : Finset ι) {k : κ}
    (h : IsTop (cnt c y s) k) (k' : κ) : nb c s - cnt c y s k ≤ nb c s - cnt c y s k' :=
  Nat.sub_le_sub_left (h k') _

/-- When one class has strictly the largest count, it is the only top class. -/
theorem isTop_unique {β : Type*} [PartialOrder β] {f : κ → β} {k k' : κ}
    (h : ∀ j, j ≠ k → f j < f k) (hk' : IsTop f k') : k' = k := by
  by_contra hne
  exact absurd (hk' k) (not_le_of_gt (h k' hne))

/-- In-bag class proportions of a leaf: the value of a probability leaf
(`pk[k] = Nk_[k] / N_`). -/
def prop (c : ι → ℕ) (y : ι → κ) (s : Finset ι) : κ → α :=
  fun k => (cnt c y s k : α) / (nb c s : α)

/-- A class proportion is the in-bag mean of the class indicator: a
probability leaf is a regression leaf for each indicator. -/
theorem prop_eq_wmean (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) :
    (prop c y s k : α) = wmean (wt c) (ind y k) s := by
  unfold prop wmean
  rw [wysum_ind, wsum_wt]

theorem prop_nonneg (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) : (0 : α) ≤ prop c y s k :=
  div_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _)

theorem prop_le_one (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (k : κ) : (prop c y s k : α) ≤ 1 :=
  div_le_one_of_le₀ (by exact_mod_cast cnt_le_nb c y s k) (Nat.cast_nonneg _)

/-- The class proportions of a leaf with a row in the bag add up to one. -/
theorem sum_prop (c : ι → ℕ) (y : ι → κ) (s : Finset ι) (h : 0 < nb c s) :
    ∑ k, (prop c y s k : α) = 1 := by
  unfold prop
  rw [← Finset.sum_div, ← Nat.cast_sum, sum_cnt]
  exact div_self (by exact_mod_cast h.ne')

end Classes

end RR.Frf
