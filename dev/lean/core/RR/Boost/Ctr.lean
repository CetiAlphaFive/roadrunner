import RR.Boost.Basic

/-!
# Boosted trees: target statistics of categorical predictors

A categorical predictor with more than `one_hot_max_size` levels (or a
combination of predictors; here simply a function `cat` from rows to joint
values) enters the trees through numbers computed from the response.

* Each row has a class `cls i`: its response for a binary response, "above
  the median" for a numeric one.
* The rows are taken in the order of a permutation; `pos i` is the place of
  row `i` (`has_time = TRUE`: its row number).
* **While trees are grown** the statistic of a row is
  `(countInClass + prior) / (totalCount + 1)` over the rows **before** it in
  the permutation that share its value (`ordTS`; `build` in the code), with
  priors 0, 1/2 and 1.
* **At prediction** the same formula is taken over all training rows
  (`fullTS`); a value that was not in the training data has both counts 0.
* The counter statistic is `count / (largest count + 1)` over all training
  rows, in training and at prediction alike (`counter`); it does not use the
  response.
* A statistic `s` is cut into bins `floor(s * nb)`, `nb = 15`, and a split
  reads `bin > k`, that is `s ≥ (k + 1) / nb` (`ctrBin`, `lt_ctrBin_iff`).
  (The code adds `1e-6` before taking the floor, to be safe against rounding;
  the specification is the exact floor.)

The point of the ordering is `ordTS_update_self`: a row's own class never
enters its own statistic.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Boost

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [Fintype ι] {C : Type*} [DecidableEq C]

/-- `(countInClass + prior) / (totalCount + 1)`. -/
def ts (prior : K) (c1 ct : ℕ) : K := ((c1 : K) + prior) / ((ct : K) + 1)

/-- The rows before row `i` in the permutation with the same value. -/
def cntBefore (pos : ι → ℕ) (cat : ι → C) (i : ι) : ℕ :=
  (univ.filter fun j => pos j < pos i ∧ cat j = cat i).card

/-- Those of them in the upper class. -/
def clsBefore (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool) (i : ι) : ℕ :=
  (univ.filter fun j => pos j < pos i ∧ cat j = cat i ∧ cls j = true).card

/-- The ordered target statistic of a training row. -/
def ordTS (prior : K) (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool) (i : ι) : K :=
  ts prior (clsBefore pos cat cls i) (cntBefore pos cat i)

/-- The training rows with value `c` (`tot`). -/
def tot (cat : ι → C) (c : C) : ℕ := (univ.filter fun j => cat j = c).card

/-- Those of them in the upper class (`cnt1`). -/
def cnt1 (cat : ι → C) (cls : ι → Bool) (c : C) : ℕ :=
  (univ.filter fun j => cat j = c ∧ cls j = true).card

/-- The target statistic of a new row with value `c`. -/
def fullTS (prior : K) (cat : ι → C) (cls : ι → Bool) (c : C) : K :=
  ts prior (cnt1 cat cls c) (tot cat c)

/-- The largest number of training rows with one value (`maxtot`). -/
def maxTot (cat : ι → C) : ℕ := univ.sup fun i => tot cat (cat i)

/-- The counter statistic of value `c`. -/
def counter (cat : ι → C) (c : C) : K := (tot cat c : K) / ((maxTot cat : K) + 1)

/-- The bin of a statistic. -/
def ctrBin [FloorSemiring K] (nb : ℕ) (s : K) : ℕ := ⌊s * nb⌋₊

/-! ### The formula -/

theorem ts_nonneg {prior : K} (h0 : 0 ≤ prior) (c1 ct : ℕ) : 0 ≤ ts prior c1 ct := by
  unfold ts; positivity

/-- **A target statistic is between 0 and 1** for a prior between 0 and 1. -/
theorem ts_le_one {prior : K} (h1 : prior ≤ 1) {c1 ct : ℕ} (h : c1 ≤ ct) : ts prior c1 ct ≤ 1 := by
  unfold ts
  rw [div_le_one (by positivity)]
  have : (c1 : K) ≤ ct := by exact_mod_cast h
  linarith

/-- Without earlier rows (or for a value never seen) the statistic is the
prior. -/
theorem ts_zero (prior : K) : ts prior 0 0 = prior := by simp [ts]

/-- The statistic is the mean of the classes seen so far, shrunk towards the
prior as if the prior were one more row. -/
theorem ts_eq_mix (prior : K) (c1 ct : ℕ) (h : 0 < ct) :
    ts prior c1 ct = (ct : K) / (ct + 1) * ((c1 : K) / ct) + 1 / ((ct : K) + 1) * prior := by
  have : (ct : K) ≠ 0 := by exact_mod_cast h.ne'
  unfold ts
  field_simp

/-- The statistic increases with the prior, so the three statistics of a row
are in the order of their priors 0, 1/2, 1. -/
theorem ts_mono_prior {p p' : K} (h : p ≤ p') (c1 ct : ℕ) : ts p c1 ct ≤ ts p' c1 ct := by
  unfold ts
  exact div_le_div_of_nonneg_right (by linarith) (by positivity)

/-! ### Ordered statistics -/

theorem clsBefore_le (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool) (i : ι) :
    clsBefore pos cat cls i ≤ cntBefore pos cat i := by
  unfold clsBefore cntBefore
  refine card_le_card fun j hj => ?_
  simp only [mem_filter, mem_univ, true_and] at hj ⊢
  exact ⟨hj.1, hj.2.1⟩

theorem ordTS_mem {prior : K} (h0 : 0 ≤ prior) (h1 : prior ≤ 1) (pos : ι → ℕ) (cat : ι → C)
    (cls : ι → Bool) (i : ι) :
    0 ≤ ordTS prior pos cat cls i ∧ ordTS prior pos cat cls i ≤ 1 :=
  ⟨ts_nonneg h0 _ _, ts_le_one h1 (clsBefore_le pos cat cls i)⟩

/-- **An ordered statistic uses only the rows before its own**: it is the
same for any two data sets that agree on the earlier rows with the same
value. -/
theorem ordTS_congr (prior : K) (pos : ι → ℕ) (cat : ι → C) (cls cls' : ι → Bool) (i : ι)
    (h : ∀ j, pos j < pos i → cls' j = cls j) :
    ordTS prior pos cat cls' i = ordTS prior pos cat cls i := by
  unfold ordTS clsBefore
  congr 2
  ext j
  simp only [mem_filter, mem_univ, true_and]
  constructor
  · rintro ⟨h1, h2, h3⟩; exact ⟨h1, h2, by rw [← h j h1]; exact h3⟩
  · rintro ⟨h1, h2, h3⟩; exact ⟨h1, h2, by rw [h j h1]; exact h3⟩

/-- **No target leakage: changing a row's own response does not change its
own statistic.** -/
theorem ordTS_update_self [DecidableEq ι] (prior : K) (pos : ι → ℕ) (cat : ι → C)
    (cls : ι → Bool) (i : ι) (b : Bool) :
    ordTS prior pos cat (Function.update cls i b) i = ordTS prior pos cat cls i := by
  refine ordTS_congr prior pos cat cls _ i fun j hj => ?_
  rw [Function.update_of_ne]
  rintro rfl
  exact lt_irrefl _ hj

/-- Nor does the response of any later row. -/
theorem ordTS_update_later [DecidableEq ι] (prior : K) (pos : ι → ℕ) (cat : ι → C)
    (cls : ι → Bool) (i j : ι) (hij : pos i ≤ pos j) (b : Bool) :
    ordTS prior pos cat (Function.update cls j b) i = ordTS prior pos cat cls i := by
  refine ordTS_congr prior pos cat cls _ i fun k hk => ?_
  rw [Function.update_of_ne]
  rintro rfl
  omega

/-- The first row of each value in the permutation gets the prior. -/
theorem ordTS_first (prior : K) (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool) (i : ι)
    (h : ∀ j, cat j = cat i → pos i ≤ pos j) : ordTS prior pos cat cls i = prior := by
  have h0 : cntBefore pos cat i = 0 := by
    unfold cntBefore
    rw [card_eq_zero, filter_eq_empty_iff]
    rintro j - ⟨h1, h2⟩
    have := h j h2
    omega
  have h1 := clsBefore_le pos cat cls i
  unfold ordTS
  rw [h0] at h1 ⊢
  rw [Nat.le_zero.mp h1, ts_zero]

/-- A row is not counted for itself: fewer rows are before it than there are
rows with its value. -/
theorem cntBefore_lt_tot (pos : ι → ℕ) (cat : ι → C) (i : ι) : cntBefore pos cat i < tot cat (cat i) := by
  unfold cntBefore tot
  refine card_lt_card (ssubset_iff_of_subset (fun j hj => ?_) |>.mpr ⟨i, ?_, ?_⟩)
  · simp only [mem_filter, mem_univ, true_and] at hj ⊢; exact hj.2
  · simp
  · simp

/-- The ordered statistics are the same when the rows are renamed together
with their places. -/
theorem ordTS_comp_equiv {ι' : Type*} [Fintype ι'] (e : ι' ≃ ι) (prior : K) (pos : ι → ℕ)
    (cat : ι → C) (cls : ι → Bool) (i : ι') :
    ordTS prior (pos ∘ e) (cat ∘ e) (cls ∘ e) i = ordTS prior pos cat cls (e i) := by
  unfold ordTS clsBefore cntBefore
  congr 2
  · refine card_bij (fun j _ => e j) (fun j hj => by simpa using hj) (fun _ _ _ _ h => e.injective h)
      fun j hj => ⟨e.symm j, by simpa using hj, by simp⟩
  · refine card_bij (fun j _ => e j) (fun j hj => by simpa using hj) (fun _ _ _ _ h => e.injective h)
      fun j hj => ⟨e.symm j, by simpa using hj, by simp⟩

/-! ### Statistics at prediction -/

theorem cnt1_le_tot (cat : ι → C) (cls : ι → Bool) (c : C) : cnt1 cat cls c ≤ tot cat c := by
  unfold cnt1 tot
  refine card_le_card fun j hj => ?_
  simp only [mem_filter, mem_univ, true_and] at hj ⊢
  exact hj.1

theorem fullTS_mem {prior : K} (h0 : 0 ≤ prior) (h1 : prior ≤ 1) (cat : ι → C) (cls : ι → Bool)
    (c : C) : 0 ≤ fullTS prior cat cls c ∧ fullTS prior cat cls c ≤ 1 :=
  ⟨ts_nonneg h0 _ _, ts_le_one h1 (cnt1_le_tot cat cls c)⟩

/-- A value that was not in the training data gets the prior. -/
theorem fullTS_unseen (prior : K) (cat : ι → C) (cls : ι → Bool) (c : C) (h : ∀ j, cat j ≠ c) :
    fullTS prior cat cls c = prior := by
  have h0 : tot cat c = 0 := by
    unfold tot
    rw [card_eq_zero, filter_eq_empty_iff]
    exact fun j _ => h j
  have h1 := cnt1_le_tot cat cls c
  unfold fullTS
  rw [h0] at h1 ⊢
  rw [Nat.le_zero.mp h1, ts_zero]

/-- **The statistic a training row is predicted with is not the one it was
trained with**: the prediction counts the row itself and the rows after it.
For the last row of the permutation the two differ by the row itself
only. -/
theorem tot_eq_cntBefore_add (pos : ι → ℕ) (hpos : Function.Injective pos) (cat : ι → C) (i : ι)
    (hlast : ∀ j, pos j ≤ pos i) : tot cat (cat i) = cntBefore pos cat i + 1 := by
  classical
  unfold tot cntBefore
  have : (univ.filter fun j => cat j = cat i)
      = insert i (univ.filter fun j => pos j < pos i ∧ cat j = cat i) := by
    ext j
    simp only [mem_filter, mem_univ, true_and, mem_insert]
    constructor
    · intro h
      by_cases hj : j = i
      · exact Or.inl hj
      · exact Or.inr ⟨lt_of_le_of_ne (hlast j) fun h' => hj (hpos h'), h⟩
    · rintro (rfl | h)
      · rfl
      · exact h.2
  rw [this, card_insert_of_notMem (by simp)]

theorem tot_le_maxTot (cat : ι → C) (i : ι) : tot cat (cat i) ≤ maxTot cat :=
  Finset.le_sup (f := fun i => tot cat (cat i)) (mem_univ i)

theorem counter_nonneg (cat : ι → C) (c : C) : (0 : K) ≤ counter cat c := by
  unfold counter; positivity

/-- **The counter statistic is in `[0, 1)`.** -/
theorem counter_lt_one (cat : ι → C) (c : C) : (counter cat c : K) < 1 := by
  unfold counter
  rw [div_lt_one (by positivity)]
  have : tot cat c ≤ maxTot cat := by
    by_cases h : ∃ i, cat i = c
    · obtain ⟨i, rfl⟩ := h
      exact tot_le_maxTot cat i
    · have h0 : tot cat c = 0 := by
        unfold tot
        rw [card_eq_zero, filter_eq_empty_iff]
        exact fun j _ hj => h ⟨j, hj⟩
      omega
  have : (tot cat c : K) ≤ maxTot cat := by exact_mod_cast this
  linarith

/-- A value never seen has counter 0. -/
theorem counter_unseen (cat : ι → C) (c : C) (h : ∀ j, cat j ≠ c) : (counter cat c : K) = 0 := by
  have h0 : tot cat c = 0 := by
    unfold tot
    rw [card_eq_zero, filter_eq_empty_iff]
    exact fun j _ => h j
  simp [counter, h0]

/-! ### Bins of a statistic -/

/-- **A split on a statistic, `bin > k`, reads `s ≥ (k + 1) / nb`.** -/
theorem lt_ctrBin_iff [FloorSemiring K] {nb : ℕ} (hnb : 0 < nb) {s : K} (hs : 0 ≤ s) (k : ℕ) :
    k < ctrBin nb s ↔ ((k : K) + 1) / nb ≤ s := by
  have hn : (0 : K) < nb := by exact_mod_cast hnb
  unfold ctrBin
  rw [Nat.lt_iff_add_one_le, Nat.le_floor_iff (by positivity), div_le_iff₀ hn]
  push_cast
  rfl

/-- A statistic in `[0, 1]` has a bin in `0 .. nb`. -/
theorem ctrBin_le [FloorSemiring K] (nb : ℕ) {s : K} (hs : 0 ≤ s) (h1 : s ≤ 1) : ctrBin nb s ≤ nb := by
  unfold ctrBin
  have : s * nb ≤ nb := by
    have : (0 : K) ≤ nb := by positivity
    nlinarith
  exact Nat.floor_le_of_le this

/-! ### Splits on statistics -/

/-- The class of a row for a numeric response: above the median `med`. For a
binary response it is the response. -/
def upperCls (med : K) (y : ι → K) (i : ι) : Bool := decide (med < y i)

/-- A split on a statistic of one categorical predictor: `kind` 0, 1, 2 are
the target statistics with priors 0, 1/2, 1 and `kind` 3 is the counter; the
split reads `bin > k`. -/
structure CtrSplit where
  kind : Fin 4
  k : ℕ
deriving DecidableEq, Repr

/-- The priors (`kPrior`). -/
def ctrPrior : Fin 4 → K := ![0, 1 / 2, 1, 0]

/-- The statistic of a training row while trees are grown. -/
def trainStat (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool) (kind : Fin 4) (i : ι) : K :=
  if kind = 3 then counter cat (cat i) else ordTS (ctrPrior kind) pos cat cls i

/-- The statistic of a row with value `c` at prediction. -/
def newStat (cat : ι → C) (cls : ι → Bool) (kind : Fin 4) (c : C) : K :=
  if kind = 3 then counter cat c else fullTS (ctrPrior kind) cat cls c

/-- The split on a training row. -/
def CtrSplit.onTrain [FloorSemiring K] (nb : ℕ) (pos : ι → ℕ) (cat : ι → C) (cls : ι → Bool)
    (s : CtrSplit) (i : ι) : Bool :=
  decide (s.k < ctrBin nb (trainStat (K := K) pos cat cls s.kind i))

/-- The split on a new row with value `c`. -/
def CtrSplit.onNew [FloorSemiring K] (nb : ℕ) (cat : ι → C) (cls : ι → Bool) (s : CtrSplit) (c : C) :
    Bool :=
  decide (s.k < ctrBin nb (newStat (K := K) cat cls s.kind c))

/-- The candidate splits of one categorical predictor in the order the code
tries them: the three priors, then the counter, borders from the lowest. -/
def ctrCands (nb : ℕ) : List CtrSplit :=
  (List.finRange 4).flatMap fun kind => (List.range nb).map fun k => ⟨kind, k⟩

/-- The counter split is the same in training and at prediction; the
target-statistic splits are not (`tot_eq_cntBefore_add`). -/
theorem CtrSplit.onTrain_counter [FloorSemiring K] (nb : ℕ) (pos : ι → ℕ) (cat : ι → C)
    (cls : ι → Bool) (k : ℕ) (i : ι) :
    CtrSplit.onTrain (K := K) nb pos cat cls ⟨3, k⟩ i = CtrSplit.onNew (K := K) nb cat cls ⟨3, k⟩ (cat i) := by
  simp [CtrSplit.onTrain, CtrSplit.onNew, trainStat, newStat]

/-- **A training row's own response does not change how any statistic split
sends it.** -/
theorem CtrSplit.onTrain_update_self [FloorSemiring K] [DecidableEq ι] (nb : ℕ) (pos : ι → ℕ)
    (cat : ι → C) (cls : ι → Bool) (s : CtrSplit) (i : ι) (b : Bool) :
    s.onTrain (K := K) nb pos cat (Function.update cls i b) i = s.onTrain (K := K) nb pos cat cls i := by
  unfold CtrSplit.onTrain trainStat
  rw [ordTS_update_self]

end RR.Boost
