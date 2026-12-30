import RR.Prelude

/-!
# Boosted trees: borders, bins and symmetric trees

`boosted_trees()` (R/boosted_trees.R, src/boost.cpp) is gradient boosting on
symmetric (oblivious) trees. This file holds the parts that do not involve
the response.

* A numeric predictor is cut by `borders`, an increasing list of numbers. The
  bin of a value is the number of borders strictly below it (`binOf`;
  `bin_of` in the code, a `lower_bound`), and a missing value is in bin 0
  (`binOf?`). While a tree is grown a split reads `bin > k`; at prediction it
  reads `x > border k`. They are the same test (`lt_binOf_iff`).
* When a predictor has at most `border_count + 1` distinct values (and none
  missing) the borders are all the midpoints of neighbouring distinct values
  (`mids`). The bin of a training value is then its rank among the distinct
  values (`binOf_mids`), so the bins of the training rows do not change under
  any strictly increasing transformation (`binOf_mids_map`).
* A symmetric tree of depth `d` is `d` tests and `2^d` leaf values; the leaf
  of a row is the number whose bit `k` is the outcome of test `k`
  (`leafNo`, `OTree`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Boost

open Finset

/-! ### Borders and bins -/

section bins

variable {K : Type*} [LinearOrder K] {m : ℕ}

/-- The bin of a value: the number of borders strictly below it (`bin_of`). -/
def binOf (b : Fin m → K) (x : K) : ℕ := (univ.filter fun k => b k < x).card

/-- A missing value is in bin 0. -/
def binOf? (b : Fin m → K) : Option K → ℕ
  | none => 0
  | some x => binOf b x

theorem binOf_le (b : Fin m → K) (x : K) : binOf b x ≤ m := by
  unfold binOf
  calc _ ≤ (univ : Finset (Fin m)).card := card_le_card (filter_subset _ _)
    _ = m := by simp

/-- **The split used while a tree is grown, `bin > k`, is the split used at
prediction, `x > border k`** (the borders being in increasing order). -/
theorem lt_binOf_iff {b : Fin m → K} (hb : Monotone b) (x : K) (k : Fin m) :
    (k : ℕ) < binOf b x ↔ b k < x := by
  unfold binOf
  constructor
  · intro h
    by_contra hk
    have hsub : (univ.filter fun k' => b k' < x) ⊆ Finset.Iio k := by
      intro k' hk'
      rw [mem_filter] at hk'
      rw [Finset.mem_Iio]
      by_contra hle
      exact hk (lt_of_le_of_lt (hb (not_lt.mp hle)) hk'.2)
    have := card_le_card hsub
    rw [Fin.card_Iio] at this
    omega
  · intro h
    have hsub : Finset.Iic k ⊆ (univ.filter fun k' => b k' < x) := by
      intro k' hk'
      rw [Finset.mem_Iic] at hk'
      rw [mem_filter]
      exact ⟨mem_univ _, lt_of_le_of_lt (hb hk') h⟩
    have := card_le_card hsub
    rw [Fin.card_Iic] at this
    omega

/-- A missing value fails every split (`NaN > border` is false). -/
theorem not_lt_binOf?_none (b : Fin m → K) (k : ℕ) : ¬ k < binOf? b none := by
  simp [binOf?]

/-- Two sets of borders that separate a value in the same way give the same
bin. -/
theorem binOf_congr {K' : Type*} [LinearOrder K'] (b : Fin m → K) (b' : Fin m → K') (x : K)
    (x' : K') (h : ∀ k, b k < x ↔ b' k < x') : binOf b x = binOf b' x' := by
  unfold binOf
  congr 1
  ext k
  simp [h k]

/-- Borders and values transformed by the same strictly increasing function
give the same bins. -/
theorem binOf_map {K' : Type*} [LinearOrder K'] {f : K → K'} (hf : StrictMono f) (b : Fin m → K)
    (x : K) : binOf (fun k => f (b k)) (f x) = binOf b x :=
  binOf_congr _ _ _ _ fun k => hf.lt_iff_lt

end bins

section mids

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {m : ℕ}

/-- The borders of a predictor whose distinct values are `v 0 < ... < v m`:
the midpoints of neighbours (`make_borders` when the distinct values are at
most `border_count + 1` and none is missing). -/
def mids (v : Fin (m + 1) → K) (k : Fin m) : K := (v k.castSucc + v k.succ) / 2

theorem mids_gt {v : Fin (m + 1) → K} (hv : StrictMono v) (k : Fin m) : v k.castSucc < mids v k := by
  have := hv (Fin.castSucc_lt_succ (i := k))
  unfold mids
  linarith

theorem mids_lt {v : Fin (m + 1) → K} (hv : StrictMono v) (k : Fin m) : mids v k < v k.succ := by
  have := hv (Fin.castSucc_lt_succ (i := k))
  unfold mids
  linarith

/-- A midpoint border is below a distinct value exactly when it is one of the
borders before it. -/
theorem mids_lt_iff {v : Fin (m + 1) → K} (hv : StrictMono v) (k : Fin m) (j : Fin (m + 1)) :
    mids v k < v j ↔ (k : ℕ) < j := by
  constructor
  · intro h
    by_contra hkj
    have hle : j ≤ k.castSucc := by
      rw [Fin.le_def]; simp only [Fin.val_castSucc]; omega
    exact absurd (lt_of_le_of_lt (hv.monotone hle) (mids_gt hv k)) (not_lt.mpr h.le)
  · intro h
    have hle : k.succ ≤ j := by
      rw [Fin.le_def]; simp only [Fin.val_succ]; omega
    exact lt_of_lt_of_le (mids_lt hv k) (hv.monotone hle)

theorem mids_strictMono {v : Fin (m + 1) → K} (hv : StrictMono v) : StrictMono (mids v) := by
  intro k k' h
  have h1 : mids v k < v k'.castSucc := (mids_lt_iff hv k k'.castSucc).mpr (by simpa using h)
  exact h1.trans (mids_gt hv k')

/-- **With midpoint borders the bin of a training value is its rank among
the distinct values.** -/
theorem binOf_mids {v : Fin (m + 1) → K} (hv : StrictMono v) (j : Fin (m + 1)) :
    binOf (mids v) (v j) = j := by
  have hle := binOf_le (mids v) (v j)
  have key : ∀ k : Fin m, (k : ℕ) < binOf (mids v) (v j) ↔ (k : ℕ) < j := fun k =>
    (lt_binOf_iff (mids_strictMono hv).monotone _ k).trans (mids_lt_iff hv k j)
  have hj := j.isLt
  rcases lt_trichotomy (binOf (mids v) (v j)) (j : ℕ) with h | h | h
  · exact absurd ((key ⟨binOf (mids v) (v j), by omega⟩).mpr h) (lt_irrefl _)
  · exact h
  · exact absurd ((key ⟨j, by omega⟩).mp h) (lt_irrefl _)

/-- **The bins of the training rows are unchanged by a strictly increasing
transformation of the predictor** (the borders being made again from the
transformed values, all midpoints kept). -/
theorem binOf_mids_map {K' : Type*} [Field K'] [LinearOrder K'] [IsStrictOrderedRing K']
    {f : K → K'} (hf : StrictMono f) {v : Fin (m + 1) → K} (hv : StrictMono v) (j : Fin (m + 1)) :
    binOf (mids fun i => f (v i)) (f (v j)) = binOf (mids v) (v j) := by
  rw [binOf_mids hv, binOf_mids (v := fun i => f (v i)) (hf.comp hv)]

/-- Midpoint borders move with an affine transformation. -/
theorem mids_affine (v : Fin (m + 1) → K) (a c : K) (k : Fin m) :
    mids (fun i => a * v i + c) k = a * mids v k + c := by
  unfold mids
  ring

/-- **The bin of any value, new rows included, is unchanged by an increasing
affine transformation of the predictor.** -/
theorem binOf_mids_affine (v : Fin (m + 1) → K) {a : K} (ha : 0 < a) (c x : K) :
    binOf (mids fun i => a * v i + c) (a * x + c) = binOf (mids v) x := by
  refine binOf_congr _ _ _ _ fun k => ?_
  rw [mids_affine]
  constructor
  · intro h; exact lt_of_mul_lt_mul_left (by linarith) ha.le
  · intro h; have := mul_lt_mul_of_pos_left h ha; linarith

end mids

/-- **At a new row a strictly increasing transformation that is not affine
can change the bin**: distinct training values 0 and 2 (border 1), new value
3/2 (bin 1); after cubing the border is 4 and the value 27/8 (bin 0). -/
theorem binOf_mids_not_invariant :
    binOf (mids (![0, 2] : Fin 2 → ℚ)) (3 / 2) = 1 ∧
      binOf (mids (fun i => (![0, 2] : Fin 2 → ℚ) i ^ 3)) ((3 / 2) ^ 3) = 0 := by
  decide +kernel

/-! ### Midpoint borders as lists -/

section midsL

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The midpoints of neighbours in a list. -/
def midsL : List K → List K
  | a :: b :: l => (a + b) / 2 :: midsL (b :: l)
  | _ => []

theorem midsL_length : ∀ v : List K, (midsL v).length = v.length - 1
  | [] => rfl
  | [_] => rfl
  | a :: b :: l => by simp [midsL, midsL_length (b :: l)]

/-- Border `k` is the midpoint of distinct values `k` and `k + 1`. -/
theorem getD_midsL : ∀ (v : List K) (k : ℕ), k + 1 < v.length →
    (midsL v).getD k 0 = (v.getD k 0 + v.getD (k + 1) 0) / 2
  | [], k, h => by simp at h
  | [_], k, h => by simp at h
  | a :: b :: l, 0, _ => by simp [midsL]
  | a :: b :: l, k + 1, h => by
    have := getD_midsL (b :: l) k (by simpa using h)
    simpa [midsL] using this

/-- `bs` are the borders the code makes for a predictor with values `col`
when its distinct values `v` are at most `border_count + 1` and none is
missing: every midpoint of neighbouring distinct values. -/
abbrev IsMidBorders {ι : Type*} (col : ι → K) (v bs : List K) : Prop :=
  v.Pairwise (· < ·) ∧ (∀ i, col i ∈ v) ∧ (∀ u ∈ v, ∃ i, col i = u) ∧ bs = midsL v

/-- Midpoint borders are in increasing order. -/
theorem midsL_pairwise : ∀ v : List K, v.Pairwise (· < ·) → (midsL v).Pairwise (· < ·)
  | [], _ => by simp [midsL]
  | [_], _ => by simp [midsL]
  | a :: b :: l, h => by
    have hbl : (b :: l).Pairwise (· < ·) := (List.pairwise_cons.mp h).2
    have ih := midsL_pairwise (b :: l) hbl
    have hab : a < b := (List.pairwise_cons.mp h).1 b (by simp)
    have hlow : ∀ (l' : List K) (c : K), (c :: l').Pairwise (· < ·) → ∀ u ∈ midsL (c :: l'), c < u := by
      intro l'
      induction l' with
      | nil => intro c _ u hu; simp [midsL] at hu
      | cons d l' ih' =>
        intro c hc u hu
        have hcd : c < d := (List.pairwise_cons.mp hc).1 d (by simp)
        simp only [midsL, List.mem_cons] at hu
        rcases hu with rfl | hu
        · linarith
        · exact hcd.trans (ih' d (List.pairwise_cons.mp hc).2 u hu)
    simp only [midsL, List.pairwise_cons]
    exact ⟨fun u hu => by have := hlow l b hbl u hu; linarith, ih⟩

end midsL

/-! ### Symmetric trees -/

/-- The number of a leaf from the outcomes of the tests, the first test being
the lowest bit (`leaf |= bit << level`). -/
def leafNo : List Bool → ℕ
  | [] => 0
  | b :: bs => b.toNat + 2 * leafNo bs

/-- A tree of depth `d` has `2^d` leaves. -/
theorem leafNo_lt (bs : List Bool) : leafNo bs < 2 ^ bs.length := by
  induction bs with
  | nil => simp [leafNo]
  | cons b bs ih =>
    have : b.toNat ≤ 1 := Bool.toNat_le b
    simp only [leafNo, List.length_cons, pow_succ]
    omega

/-- Bit `k` of the leaf number is the outcome of test `k`. -/
theorem testBit_leafNo (bs : List Bool) (k : ℕ) (hk : k < bs.length) :
    (leafNo bs).testBit k = bs[k] := by
  induction bs generalizing k with
  | nil => simp at hk
  | cons b bs ih =>
    cases k with
    | zero =>
      cases b <;> simp [leafNo, Nat.testBit_zero]
    | succ k =>
      have hk' : k < bs.length := by simpa using hk
      have h2 : (b.toNat + 2 * leafNo bs) / 2 = leafNo bs := by
        have : b.toNat ≤ 1 := Bool.toNat_le b
        omega
      simp only [leafNo, Nat.testBit_succ, h2, List.getElem_cons_succ]
      exact ih k hk'

/-- Rows are in the same leaf exactly when every test gives them the same
outcome. -/
theorem leafNo_inj {bs bs' : List Bool} (hl : bs.length = bs'.length)
    (h : leafNo bs = leafNo bs') : bs = bs' := by
  apply List.ext_getElem hl
  intro k h1 h2
  rw [← testBit_leafNo bs k h1, ← testBit_leafNo bs' k h2, h]

/-- A symmetric tree: its tests, one per level, and its leaf values by leaf
number (`tree_depth`, `splits`, `leaf_values` of the fit). -/
structure OTree (σ V : Type*) where
  splits : List σ
  leaf : List V
deriving DecidableEq, Repr

section tree

variable {σ ρ V : Type*}

/-- The outcomes of a list of tests on a row. -/
def bitsOf (test : σ → ρ → Bool) (ss : List σ) (x : ρ) : List Bool := ss.map fun s => test s x

@[simp] theorem bitsOf_length (test : σ → ρ → Bool) (ss : List σ) (x : ρ) :
    (bitsOf test ss x).length = ss.length := by simp [bitsOf]

/-- The leaf of a row. -/
def OTree.leafOf (test : σ → ρ → Bool) (t : OTree σ V) (x : ρ) : ℕ := leafNo (bitsOf test t.splits x)

/-- The value of a tree at a row. -/
def OTree.eval [Zero V] (test : σ → ρ → Bool) (t : OTree σ V) (x : ρ) : V :=
  t.leaf.getD (t.leafOf test x) 0

theorem OTree.leafOf_lt (test : σ → ρ → Bool) (t : OTree σ V) (x : ρ) :
    t.leafOf test x < 2 ^ t.splits.length := by
  have := leafNo_lt (bitsOf test t.splits x)
  simpa [OTree.leafOf] using this

/-- Two rows share a leaf exactly when every test of the tree agrees on
them. -/
theorem OTree.leafOf_eq_iff (test : σ → ρ → Bool) (t : OTree σ V) (x x' : ρ) :
    t.leafOf test x = t.leafOf test x' ↔ ∀ s ∈ t.splits, test s x = test s x' := by
  constructor
  · intro h
    have := leafNo_inj (by simp) h
    simpa [bitsOf] using this
  · intro h
    unfold OTree.leafOf bitsOf
    congr 1
    exact List.map_congr_left h

/-- The leaves partition any set of rows. -/
theorem OTree.sum_card_leaf {ι : Type*} (test : σ → ι → Bool) (t : OTree σ V) (s : Finset ι) :
    ∑ l ∈ range (2 ^ t.splits.length), (s.filter fun i => t.leafOf test i = l).card = s.card := by
  rw [← Finset.card_eq_sum_card_fiberwise]
  intro i _
  exact Finset.mem_range.mpr (t.leafOf_lt test i)

/-- The model's value at a row: the starting value plus the values of the
trees (`boost_predict_cpp`; `predict(type = "link")`). -/
def predict [AddCommMonoid V] (test : σ → ρ → Bool) (bias : V) (trees : List (OTree σ V)) (x : ρ) : V :=
  bias + (trees.map fun t => t.eval test x).sum

theorem predict_nil [AddCommMonoid V] (test : σ → ρ → Bool) (bias : V) (x : ρ) :
    predict test bias [] x = bias := by simp [predict]

/-- Adding a tree adds its value. -/
theorem predict_append [AddCommMonoid V] (test : σ → ρ → Bool) (bias : V)
    (ts : List (OTree σ V)) (t : OTree σ V) (x : ρ) :
    predict test bias (ts ++ [t]) x = predict test bias ts x + t.eval test x := by
  simp [predict, add_assoc]

/-- The model's value depends on a row only through the outcomes of the
tests. -/
theorem predict_congr [AddCommMonoid V] {ρ' : Type*} (test : σ → ρ → Bool) (test' : σ → ρ' → Bool)
    (bias : V) (trees : List (OTree σ V)) (x : ρ) (x' : ρ') (h : ∀ s, test s x = test' s x') :
    predict test bias trees x = predict test' bias trees x' := by
  have : (fun s => test s x) = fun s => test' s x' := funext h
  simp only [predict, OTree.eval, OTree.leafOf, bitsOf, this]

end tree

/-! ### Numeric splits -/

/-- A split on a numeric predictor: predictor `j` above its border `k`. -/
structure NumSplit (p : ℕ) where
  j : Fin p
  k : ℕ
deriving DecidableEq, Repr

section numsplit

variable {K : Type*} [LinearOrder K] {p : ℕ}

/-- The test at prediction: `x j > border k`; a missing value fails it. -/
def NumSplit.above [Zero K] (bd : Fin p → List K) (s : NumSplit p) (x : Fin p → Option K) : Bool :=
  match x s.j with
  | none => false
  | some v => decide ((bd s.j).getD s.k 0 < v)

/-- The test on binned data: `bin > k`. -/
def NumSplit.binAbove (s : NumSplit p) (bin : Fin p → ℕ) : Bool := decide (s.k < bin s.j)

/-- The candidate splits in the order the code tries them: predictors in
column order, borders from the lowest. -/
def numCands (nb : Fin p → ℕ) : List (NumSplit p) :=
  (List.finRange p).flatMap fun j => (List.range (nb j)).map fun k => ⟨j, k⟩

/-- **The two tests agree** on every row, missing values included, for the
borders the split can name. -/
theorem NumSplit.binAbove_eq_above [Zero K] (bd : Fin p → List K)
    (hb : ∀ j, (bd j).Pairwise (· ≤ ·)) (s : NumSplit p) (hs : s.k < (bd s.j).length)
    (x : Fin p → Option K) :
    s.binAbove (fun j => binOf? (fun k : Fin (bd j).length => (bd j)[k]) (x j)) = s.above bd x := by
  unfold NumSplit.binAbove NumSplit.above
  cases hx : x s.j with
  | none => simp [hx, binOf?]
  | some v =>
    have hmono : Monotone fun k : Fin (bd s.j).length => (bd s.j)[k] := by
      intro a b hab
      rcases eq_or_lt_of_le hab with h | h
      · subst h; exact le_rfl
      · exact List.pairwise_iff_getElem.mp (hb s.j) a b a.isLt b.isLt h
    have := lt_binOf_iff hmono v ⟨s.k, hs⟩
    have hg : (bd s.j).getD s.k 0 = (bd s.j)[s.k] := by simp [List.getD, hs]
    simp only [hx, binOf?, hg]
    exact decide_eq_decide.mpr this

end numsplit

end RR.Boost
