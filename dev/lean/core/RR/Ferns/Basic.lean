import RR.Prelude

/-!
# Random ferns: tests, leaves, counts and leaf scores

`ferns()` (R/ferns.R, src/ferns.cpp) is a randomised learner. Everything here
is a function of the random draws the code makes: the tests of each fern
(which predictor, which threshold or level subset) and the number of times
each training row was drawn into the fern's bootstrap bag. Given those, the
fit is deterministic, and this file says what it is.

* A predictor row (`Row`) has, for each column, either a number or a level
  code (levels are numbered from 1, as R does), and either may be missing.
* A test (`Test`) is "`x j < t`" or "the level of `x j` is in the set coded
  by the bit mask `m`" (`add_bits`). A missing value fails every test, and a
  threshold test with no threshold (`NaN` in the code: a predictor with no
  observed value) is failed by every row.
* The thresholds the code can draw are the midpoint of two observed values of
  a real column (`midThr`) and one observed value of an integer column; the
  masks are `1 .. 2^(L-1) - 1` for a factor of `L` levels (`IsDrawn`).
* The leaf of a row in a fern of depth `D` is the number whose bit `d` is the
  outcome of test `d` (`leafIdx`).
* With `b i` the number of times row `i` is in the bag, `cnt` is the bag
  count of a class in a leaf, `leafTot` of a leaf, `clsTot` of a class and
  `bagTot` the size of the bag (`cnt`, `tot`, `ny` and `n` in `FernFit`).
* The leaf score is `log((1 + c) / (t + C)) - log((1 + m) / (n + C))`
  (`score`). The logarithm is not rational, so the facts are proved about the
  exact ratio `((1 + c) / (t + C)) / ((1 + m) / (n + C))` (`ratio`), whose
  logarithm the score is (`score_eq_log_ratio`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ferns

open Finset

/-! ### Rows and tests -/

/-- A row of predictors: the number in each numeric column and the level code
(from 1) in each factor column; `none` is a missing value. A column is used
through one of the two only. -/
structure Row (P : Type*) (K : Type*) where
  num : P → Option K
  lev : P → Option ℕ

/-- A binary test on predictor `j`: a threshold `t` (`none`: the code's `NaN`
threshold of a predictor with no observed value), or a level subset as a bit
mask (bit `c - 1` set when level `c` is in the subset). -/
inductive Test (P : Type*) (K : Type*) where
  | thr (j : P) (t : Option K)
  | sub (j : P) (mask : ℕ)

variable {P K : Type*}

section eval

variable [LinearOrder K]

/-- The outcome of a test on a row (`add_bits`): `x j < t`, or "level in the
subset". A missing value gives `false`. -/
def Test.eval : Test P K → Row P K → Bool
  | .thr j (some t), x =>
    match x.num j with
    | some v => decide (v < t)
    | none => false
  | .thr _ none, _ => false
  | .sub j m, x =>
    match x.lev j with
    | some c => m.testBit (c - 1)
    | none => false

/-- A missing number fails every threshold test. -/
theorem eval_thr_missing (j : P) (t : Option K) (x : Row P K) (h : x.num j = none) :
    (Test.thr j t).eval x = false := by
  cases t <;> simp [Test.eval, h]

/-- Every row fails a threshold test without a threshold. -/
theorem eval_thr_none (j : P) (x : Row P K) : (Test.thr j (none : Option K)).eval x = false := rfl

/-- An observed number passes exactly when it is below the threshold. -/
theorem eval_thr_some (j : P) (t v : K) (x : Row P K) (h : x.num j = some v) :
    (Test.thr j (some t)).eval x = true ↔ v < t := by
  simp [Test.eval, h]

/-- A missing level fails every subset test. -/
theorem eval_sub_missing (j : P) (m : ℕ) (x : Row P K) (h : x.lev j = none) :
    (Test.sub j m : Test P K).eval x = false := by
  simp [Test.eval, h]

/-- The masks the code draws are below `2^(L-1)`, so the last level `L` is
never in the subset: a missing level is routed with the last level. -/
theorem eval_sub_last (j : P) (m L : ℕ) (x : Row P K) (hm : m < 2 ^ (L - 1))
    (h : x.lev j = some L) : (Test.sub j m : Test P K).eval x = false := by
  simp [Test.eval, h, Nat.testBit_lt_two_pow hm]

/-- The complementary mask `2^L - 1 - m` gives the opposite outcome on every
observed level `1 .. L`: the two code the same two-way partition of the
levels, and the code draws only the one without the last level. -/
theorem eval_sub_compl (j : P) (m L c : ℕ) (x : Row P K) (hm : m < 2 ^ L)
    (hc1 : 1 ≤ c) (hcL : c ≤ L) (h : x.lev j = some c) :
    (Test.sub j (2 ^ L - (m + 1)) : Test P K).eval x = !(Test.sub j m : Test P K).eval x := by
  have hlt : c - 1 < L := by omega
  simp [Test.eval, h, Nat.testBit_two_pow_sub_succ hm, hlt]

end eval

/-- The threshold of a test on a real column: the midpoint of the values of
two drawn rows (`0.5 * x[a] + 0.5 * x[b]`). The code draws the two rows among
those where the column is observed. -/
def midThr [Field K] (a b : Option K) : Option K :=
  match a, b with
  | some a, some b => some ((a + b) / 2)
  | _, _ => none

/-- How a column is tested: `real` by the midpoint of two rows, `int` by the
value of one row, `subset L` by a subset of `L` levels (`kind` 0, 1, 2). -/
inductive Kind where
  | real
  | int
  | subset (L : ℕ)

/-- The tests the code can draw for training rows `X` (`FernFit`, step 1):
on a real column the midpoint of the values of two rows where it is observed,
on an integer column the value of one such row (no threshold when the column
is never observed), on a factor of `L` levels a mask from `1` to
`2^(L-1) - 1` (`0` when `L < 2`). -/
def IsDrawn [Field K] {ι : Type*} (X : ι → Row P K) (kind : P → Kind) : Test P K → Prop
  | .thr j t =>
    match kind j with
    | .real =>
      (∃ a b, ((X a).num j).isSome ∧ ((X b).num j).isSome ∧
          t = midThr ((X a).num j) ((X b).num j)) ∨
        ((∀ i, (X i).num j = none) ∧ t = none)
    | .int =>
      (∃ a, ((X a).num j).isSome ∧ t = (X a).num j) ∨ ((∀ i, (X i).num j = none) ∧ t = none)
    | .subset _ => False
  | .sub j m =>
    match kind j with
    | .subset L => (1 ≤ m ∧ m < 2 ^ (L - 1)) ∨ (L < 2 ∧ m = 0)
    | _ => False

instance [Field K] [DecidableEq K] {ι : Type*} [Fintype ι] (X : ι → Row P K) (kind : P → Kind)
    (t : Test P K) : Decidable (IsDrawn X kind t) := by
  cases t <;> simp only [IsDrawn] <;> split <;> infer_instance

/-! ### The leaf of a row -/

section leaf

variable [LinearOrder K] {D : ℕ}

/-- The leaf of a row in a fern: bit `d` is the outcome of test `d`
(`leaf |= bit << d`). -/
def leafIdx (f : Fin D → Test P K) (x : Row P K) : ℕ := Nat.ofBits fun d => (f d).eval x

/-- A fern of depth `D` has `2^D` leaves. -/
theorem leafIdx_lt (f : Fin D → Test P K) (x : Row P K) : leafIdx f x < 2 ^ D :=
  Nat.ofBits_lt_two_pow _

/-- Bit `d` of the leaf index is the outcome of test `d`. -/
theorem testBit_leafIdx (f : Fin D → Test P K) (x : Row P K) (d : Fin D) :
    (leafIdx f x).testBit d = (f d).eval x := by
  unfold leafIdx
  rw [Nat.testBit_ofBits_lt _ _ d.isLt]

/-- Two rows are in the same leaf exactly when every test gives them the same
outcome. -/
theorem leafIdx_eq_iff (f : Fin D → Test P K) (x x' : Row P K) :
    leafIdx f x = leafIdx f x' ↔ ∀ d, (f d).eval x = (f d).eval x' := by
  constructor
  · intro h d
    rw [← testBit_leafIdx, ← testBit_leafIdx, h]
  · intro h
    unfold leafIdx
    congr 1
    funext d
    exact h d

/-- The leaves partition any set of rows: the sizes of the leaves add up. -/
theorem sum_card_leaf {ι : Type*} (s : Finset ι) (f : Fin D → Test P K) (X : ι → Row P K) :
    ∑ l ∈ range (2 ^ D), (s.filter fun i => leafIdx f (X i) = l).card = s.card := by
  rw [← Finset.card_eq_sum_card_fiberwise]
  intro i _
  exact Finset.mem_range.mpr (leafIdx_lt f (X i))

end leaf

/-! ### Bag counts -/

section counts

variable {ι κ Λ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ] [DecidableEq Λ]

/-- Bag count of class `k` in leaf `l`: `b i` is the number of times row `i`
was drawn (`cnt[leaf * C + class]`). -/
def cnt (lf : ι → Λ) (y : ι → κ) (b : ι → ℕ) (l : Λ) (k : κ) : ℕ :=
  ∑ i, if lf i = l ∧ y i = k then b i else 0

/-- Bag count of leaf `l` (`tot`). -/
def leafTot (lf : ι → Λ) (b : ι → ℕ) (l : Λ) : ℕ := ∑ i, if lf i = l then b i else 0

/-- Bag count of class `k` (`ny`). -/
def clsTot (y : ι → κ) (b : ι → ℕ) (k : κ) : ℕ := ∑ i, if y i = k then b i else 0

/-- Size of the bag. The code draws exactly as many rows as there are
training rows, and uses that number. -/
def bagTot (b : ι → ℕ) : ℕ := ∑ i, b i

/-- The code's `tot`: the class counts of a leaf add up to the leaf count. -/
theorem sum_cnt_class (lf : ι → Λ) (y : ι → κ) (b : ι → ℕ) (l : Λ) :
    ∑ k, cnt lf y b l k = leafTot lf b l := by
  unfold cnt leafTot
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : lf i = l <;> simp [h]

/-- The code's `ny`: the counts of a class over the leaves add up to the bag
count of the class (for any set of leaves that holds every row). -/
theorem sum_cnt_leaf (lf : ι → Λ) (y : ι → κ) (b : ι → ℕ) (s : Finset Λ) (hs : ∀ i, lf i ∈ s)
    (k : κ) : ∑ l ∈ s, cnt lf y b l k = clsTot y b k := by
  unfold cnt clsTot
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : y i = k <;> simp [h, hs i]

theorem sum_leafTot (lf : ι → Λ) (b : ι → ℕ) (s : Finset Λ) (hs : ∀ i, lf i ∈ s) :
    ∑ l ∈ s, leafTot lf b l = bagTot b := by
  unfold leafTot bagTot
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp [hs i]

theorem sum_clsTot (y : ι → κ) (b : ι → ℕ) : ∑ k, clsTot y b k = bagTot b := by
  unfold clsTot bagTot
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp

theorem cnt_le_leafTot (lf : ι → Λ) (y : ι → κ) (b : ι → ℕ) (l : Λ) (k : κ) :
    cnt lf y b l k ≤ leafTot lf b l := by
  rw [← sum_cnt_class lf y b l]
  exact Finset.single_le_sum (f := fun k => cnt lf y b l k) (fun _ _ => Nat.zero_le _)
    (Finset.mem_univ k)

/-- A leaf with no bag row has no row of any class. -/
theorem cnt_eq_zero_of_leafTot (lf : ι → Λ) (y : ι → κ) (b : ι → ℕ) (l : Λ) (k : κ)
    (h : leafTot lf b l = 0) : cnt lf y b l k = 0 :=
  Nat.le_zero.mp (h ▸ cnt_le_leafTot lf y b l k)

/-- **Out of bag means unseen.** A row that the bag does not hold has no
effect on the counts: its predictors (hence its leaf) and its class can be
changed freely. -/
theorem cnt_of_oob (lf lf' : ι → Λ) (y y' : ι → κ) (b : ι → ℕ) (i₀ : ι) (hb : b i₀ = 0)
    (hlf : ∀ i, i ≠ i₀ → lf' i = lf i) (hy : ∀ i, i ≠ i₀ → y' i = y i) (l : Λ) (k : κ) :
    cnt lf' y' b l k = cnt lf y b l k := by
  unfold cnt
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : i = i₀
  · subst h; simp [hb]
  · rw [hlf i h, hy i h]

theorem leafTot_of_oob (lf lf' : ι → Λ) (b : ι → ℕ) (i₀ : ι) (hb : b i₀ = 0)
    (hlf : ∀ i, i ≠ i₀ → lf' i = lf i) (l : Λ) : leafTot lf' b l = leafTot lf b l := by
  unfold leafTot
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : i = i₀
  · subst h; simp [hb]
  · rw [hlf i h]

theorem clsTot_of_oob (y y' : ι → κ) (b : ι → ℕ) (i₀ : ι) (hb : b i₀ = 0)
    (hy : ∀ i, i ≠ i₀ → y' i = y i) (k : κ) : clsTot y' b k = clsTot y b k := by
  unfold clsTot
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases h : i = i₀
  · subst h; simp [hb]
  · rw [hy i h]

/-- **Repeated rows and multiplicities.** The counts depend on the data only
through the total multiplicity of each distinct row: if the rows `ι'` are
copies of the rows `ι` (row `i'` is a copy of `σ i'`) and the multiplicities
of the copies of each row add up to its multiplicity, the counts are the
same. With `σ` a bijection this is: reordering the rows together with their
multiplicities changes nothing. -/
theorem cnt_comp {ι' : Type*} [Fintype ι'] [DecidableEq ι] (σ : ι' → ι) (lf : ι → Λ)
    (y : ι → κ) (b : ι → ℕ) (b' : ι' → ℕ)
    (h : ∀ i, (∑ i' with σ i' = i, b' i') = b i) (l : Λ) (k : κ) :
    cnt (lf ∘ σ) (y ∘ σ) b' l k = cnt lf y b l k := by
  unfold cnt
  rw [← Finset.sum_fiberwise (s := univ) (g := σ)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← h i]
  by_cases hp : lf i = l ∧ y i = k
  · rw [ite_eq_left hp]
    refine Finset.sum_congr rfl fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp [hi'.2, hp]
  · rw [ite_eq_right hp]
    refine Finset.sum_eq_zero fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp only [Function.comp, hi'.2]
    rw [ite_eq_right hp]

theorem leafTot_comp {ι' : Type*} [Fintype ι'] [DecidableEq ι] (σ : ι' → ι) (lf : ι → Λ)
    (b : ι → ℕ) (b' : ι' → ℕ) (h : ∀ i, (∑ i' with σ i' = i, b' i') = b i) (l : Λ) :
    leafTot (lf ∘ σ) b' l = leafTot lf b l := by
  unfold leafTot
  rw [← Finset.sum_fiberwise (s := univ) (g := σ)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← h i]
  by_cases hp : lf i = l
  · rw [ite_eq_left hp]
    refine Finset.sum_congr rfl fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp [hi'.2, hp]
  · rw [ite_eq_right hp]
    refine Finset.sum_eq_zero fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp only [Function.comp, hi'.2]
    rw [ite_eq_right hp]

theorem clsTot_comp {ι' : Type*} [Fintype ι'] [DecidableEq ι] (σ : ι' → ι) (y : ι → κ)
    (b : ι → ℕ) (b' : ι' → ℕ) (h : ∀ i, (∑ i' with σ i' = i, b' i') = b i) (k : κ) :
    clsTot (y ∘ σ) b' k = clsTot y b k := by
  unfold clsTot
  rw [← Finset.sum_fiberwise (s := univ) (g := σ)]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← h i]
  by_cases hp : y i = k
  · rw [ite_eq_left hp]
    refine Finset.sum_congr rfl fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp [hi'.2, hp]
  · rw [ite_eq_right hp]
    refine Finset.sum_eq_zero fun i' hi' => ?_
    rw [Finset.mem_filter] at hi'
    simp only [Function.comp, hi'.2]
    rw [ite_eq_right hp]

theorem bagTot_comp {ι' : Type*} [Fintype ι'] [DecidableEq ι] (σ : ι' → ι)
    (b : ι → ℕ) (b' : ι' → ℕ) (h : ∀ i, (∑ i' with σ i' = i, b' i') = b i) :
    bagTot b' = bagTot b := by
  unfold bagTot
  rw [← Finset.sum_fiberwise (s := univ) (g := σ)]
  exact Finset.sum_congr rfl fun i _ => h i

/-- Renaming the classes renames the counts. -/
theorem cnt_relabel {κ' : Type*} [Fintype κ'] [DecidableEq κ'] (π : κ ≃ κ') (lf : ι → Λ)
    (y : ι → κ) (b : ι → ℕ) (l : Λ) (k : κ) :
    cnt lf (π ∘ y) b l (π k) = cnt lf y b l k := by
  simp [cnt]

theorem clsTot_relabel {κ' : Type*} [Fintype κ'] [DecidableEq κ'] (π : κ ≃ κ')
    (y : ι → κ) (b : ι → ℕ) (k : κ) : clsTot (π ∘ y) b (π k) = clsTot y b k := by
  simp [clsTot]

end counts

/-! ### The smoothed shares and their ratio -/

section ratio

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- A share smoothed by one pseudo-row per class: `(1 + c) / (t + C)` for a
count `c` out of `t` with `C` classes. -/
def smooth (C c t : ℕ) : F := (1 + (c : F)) / ((t : F) + C)

/-- The exact ratio whose logarithm is the leaf score: the smoothed share of a
class in a leaf (count `c` of `t`) over its smoothed share in the bag (count
`m` of `n`). -/
def ratio (C c t m n : ℕ) : F := smooth C c t / smooth C m n

theorem smooth_pos (C c t : ℕ) (hC : 0 < C) : (0 : F) < smooth C c t := by
  unfold smooth
  have : (0 : F) < C := by exact_mod_cast hC
  positivity

theorem ratio_pos (C c t m n : ℕ) (hC : 0 < C) : (0 : F) < ratio C c t m n :=
  div_pos (smooth_pos C c t hC) (smooth_pos C m n hC)

/-- The smoothed shares of the classes add up to one. With the class counts
of a leaf this is the leaf's class distribution, with those of the bag the
class shares of the sample. -/
theorem sum_smooth {κ : Type*} [Fintype κ] [Nonempty κ] (c : κ → ℕ) :
    ∑ k, (smooth (Fintype.card κ) (c k) (∑ k, c k) : F) = 1 := by
  unfold smooth
  rw [← Finset.sum_div, Finset.sum_add_distrib]
  have hC : (0 : F) < (Fintype.card κ : F) := by exact_mod_cast Fintype.card_pos
  have hpos : (0 : F) < ((∑ k, c k : ℕ) : F) + (Fintype.card κ : F) := by positivity
  rw [div_eq_one_iff_eq hpos.ne']
  simp [add_comm]

/-- An empty leaf has the uniform distribution. -/
theorem smooth_empty (C : ℕ) : (smooth C 0 0 : F) = 1 / C := by simp [smooth]

/-- The smoothed share is a weighted mean of the observed share `c / t` and
the uniform share `1 / C`, with weights `t / (t + C)` and `C / (t + C)`: the
posterior mean of a class probability under a uniform Dirichlet prior. -/
theorem smooth_eq_mix (C c t : ℕ) (hC : 0 < C) (ht : 0 < t) :
    (smooth C c t : F) = (t : F) / (t + C) * ((c : F) / t) + (C : F) / (t + C) * (1 / C) := by
  have hC' : (0 : F) < C := by exact_mod_cast hC
  have ht' : (0 : F) < t := by exact_mod_cast ht
  unfold smooth
  field_simp
  ring

/-- With counts that are part of the total, the smoothed share is a
probability strictly between 0 and 1 when there are at least two classes. -/
theorem smooth_lt_one (C c t : ℕ) (hC : 2 ≤ C) (hct : c ≤ t) : (smooth C c t : F) < 1 := by
  unfold smooth
  have h1 : (c : F) ≤ t := by exact_mod_cast hct
  have h2 : (2 : F) ≤ C := by exact_mod_cast hC
  have hpos : (0 : F) < (t : F) + C := by
    have : (0 : F) ≤ t := Nat.cast_nonneg t
    linarith
  rw [div_lt_one hpos]
  linarith

/-- The ratio in whole numbers, as it can be compared without division. -/
theorem ratio_eq (C c t m n : ℕ) (hC : 0 < C) :
    (ratio C c t m n : F) = ((1 + c : F) * (n + C)) / ((t + C) * (1 + m)) := by
  have hC' : (0 : F) < C := by exact_mod_cast hC
  have h1 : (0 : F) ≤ t := Nat.cast_nonneg t
  have h2 : (0 : F) ≤ n := Nat.cast_nonneg n
  have h3 : (0 : F) ≤ m := Nat.cast_nonneg m
  have h4 : (t : F) + C ≠ 0 := by positivity
  have h5 : (n : F) + C ≠ 0 := by positivity
  have h6 : (1 : F) + m ≠ 0 := by positivity
  unfold ratio smooth
  field_simp

/-- An empty leaf: the ratio is the uniform share over the class share. -/
theorem ratio_empty (C m n : ℕ) : (ratio C 0 0 m n : F) = (1 / C) / smooth C m n := by
  simp [ratio, smooth]

/-- The ratio is above one exactly when the class is more frequent (after
smoothing) in the leaf than in the bag. -/
theorem one_lt_ratio_iff (C c t m n : ℕ) (hC : 0 < C) :
    (1 : F) < ratio C c t m n ↔ (smooth C m n : F) < smooth C c t := by
  unfold ratio
  rw [one_lt_div (smooth_pos C m n hC)]

/-- Within a leaf, classes are ordered by ratio as by `(1 + c) / (1 + m)`:
the leaf total and the bag size cancel. -/
theorem ratio_le_ratio_iff (C c c' t m m' n : ℕ) (hC : 0 < C) :
    (ratio C c t m n : F) ≤ ratio C c' t m' n ↔
      (1 + c : F) * (1 + m') ≤ (1 + c') * (1 + m) := by
  have hC' : (0 : F) < C := by exact_mod_cast hC
  have h1 : (0 : F) ≤ t := Nat.cast_nonneg t
  have h2 : (0 : F) ≤ n := Nat.cast_nonneg n
  have h3 : (0 : F) ≤ m := Nat.cast_nonneg m
  have h3' : (0 : F) ≤ m' := Nat.cast_nonneg m'
  have h4 : (0 : F) < (t : F) + C := by positivity
  have h5 : (0 : F) < (n : F) + C := by positivity
  have h6 : (0 : F) < (1 : F) + m := by positivity
  have h6' : (0 : F) < (1 : F) + m' := by positivity
  rw [ratio_eq C c t m n hC, ratio_eq C c' t m' n hC, div_le_div_iff₀ (by positivity) (by positivity)]
  constructor
  · intro h
    have hk : (0 : F) < (n + C) * (t + C) := by positivity
    refine le_of_mul_le_mul_right ?_ hk
    nlinarith [h]
  · intro h
    have hk : (0 : F) ≤ (n + C) * (t + C) := by positivity
    nlinarith [mul_le_mul_of_nonneg_right h hk]

end ratio

/-! ### The leaf score -/

/-- The leaf score as the code computes it (`(logt[1 + c] - logt[t + C]) -
(logt[1 + m] - logt[n + C])`). -/
noncomputable def score (C c t m n : ℕ) : ℝ :=
  (Real.log (1 + (c : ℝ)) - Real.log ((t : ℝ) + C)) -
    (Real.log (1 + (m : ℝ)) - Real.log ((n : ℝ) + C))

/-- The score as documented: the log smoothed leaf share minus the log
smoothed class share. -/
theorem score_eq_sub (C c t m n : ℕ) (hC : 0 < C) :
    score C c t m n = Real.log (smooth C c t) - Real.log (smooth C m n) := by
  have hC' : (0 : ℝ) < C := by exact_mod_cast hC
  have h1 : (0 : ℝ) ≤ t := Nat.cast_nonneg t
  have h2 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have h3 : (0 : ℝ) ≤ m := Nat.cast_nonneg m
  have h3' : (0 : ℝ) ≤ c := Nat.cast_nonneg c
  unfold score smooth
  rw [Real.log_div (by positivity) (by positivity), Real.log_div (by positivity) (by positivity)]

/-- The score is the logarithm of the exact ratio. -/
theorem score_eq_log_ratio (C c t m n : ℕ) (hC : 0 < C) :
    score C c t m n = Real.log (ratio C c t m n) := by
  rw [score_eq_sub C c t m n hC]
  unfold ratio
  rw [Real.log_div (smooth_pos C c t hC).ne' (smooth_pos C m n hC).ne']

theorem exp_score (C c t m n : ℕ) (hC : 0 < C) :
    Real.exp (score C c t m n) = ratio C c t m n := by
  rw [score_eq_log_ratio C c t m n hC, Real.exp_log (ratio_pos C c t m n hC)]

/-- The rational ratio, read as a real number, is the real ratio. -/
theorem ratio_cast (C c t m n : ℕ) : ((ratio C c t m n : ℚ) : ℝ) = ratio C c t m n := by
  simp [ratio, smooth]

/-- Scores are ordered as the exact (rational) ratios. -/
theorem score_le_score_iff (C c t m n c' t' m' n' : ℕ) (hC : 0 < C) :
    score C c t m n ≤ score C c' t' m' n' ↔
      (ratio C c t m n : ℚ) ≤ ratio C c' t' m' n' := by
  rw [score_eq_log_ratio _ _ _ _ _ hC, score_eq_log_ratio _ _ _ _ _ hC,
    Real.log_le_log_iff (ratio_pos _ _ _ _ _ hC) (ratio_pos _ _ _ _ _ hC),
    ← ratio_cast, ← ratio_cast, Rat.cast_le]

/-- A positive score means the class is over-represented in the leaf. -/
theorem score_pos_iff (C c t m n : ℕ) (hC : 0 < C) :
    0 < score C c t m n ↔ (smooth C m n : ℚ) < smooth C c t := by
  rw [score_eq_log_ratio _ _ _ _ _ hC, Real.log_pos_iff (ratio_pos _ _ _ _ _ hC).le,
    ← ratio_cast, ← Rat.cast_one, Rat.cast_lt, one_lt_ratio_iff _ _ _ _ _ hC]

end RR.Ferns
