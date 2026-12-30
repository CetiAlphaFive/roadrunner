import RR.Ferns.Basic
import RR.Lda.Score

/-!
# Random ferns: the ensemble, its predictions and out-of-bag scores

A fern (`Fern`) is its `D` tests and its bag (how many times each training
row was drawn). The fit of an ensemble `E` on rows `X` with classes `y` is
defined from these alone.

* `Fern.ratioAt`, `Fern.scoreAt`: the exact ratio and the score of each class
  in the leaf a row falls in (`fit$leaf_scores`).
* `predScore`: the score of a new row, the **mean** of its leaf scores over
  all ferns (`ferns_predict_cpp`); `predRatio`: the product of the ratios.
* `oobScore`: the out-of-bag score of a training row, the **sum** of its leaf
  scores over the ferns whose bag does not hold it (`fit$oob_scores`);
  `oobN` the number of those ferns (`fit$oob_n`); `oobRatio` the product of
  the ratios. A row that every bag holds has `oobN = 0`; the code then
  reports `NA` scores and an `NA` class (`IsOobClass` is false for every
  class).
* The predicted class is the first class with the largest score
  (`RR.Lda.IsPred`).

Main results

* `isPred_predScore_iff`, `isPred_oobScore_iff`: the class with the largest
  mean (or summed) score is the class with the largest product of exact
  ratios, with the same rule for ties. The product is a rational number, so
  the predicted class can be computed exactly; it is the naive-Bayes rule
  that treats the ferns as independent.
* `oobScore_of_y`, `oobScore_of_X`: the out-of-bag score of a row does not
  depend on the row's own class, and depends on the row's own predictors only
  through the leaves it falls in.
* `margin_le_margin_iff`, `isPred_margin`: the margins that
  `predict(type = "prob")` calibrates (a class's score minus the largest
  other score) order the classes as the scores do.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ferns

open Finset RR.Lda

/-! ### Sums of logarithms and products -/

section argmax

variable {Φ κ : Type*} [Fintype κ] [LinearOrder κ]

/-- The first largest sum of log ratios is the first largest product of
ratios. -/
theorem isPred_sum_log_iff (T : Finset Φ) (R : Φ → κ → ℝ) (hR : ∀ f k, 0 < R f k) (g : κ) :
    IsPred (fun k => ∑ f ∈ T, Real.log (R f k)) g ↔ IsPred (fun k => ∏ f ∈ T, R f k) g := by
  have hlog : ∀ k, ∑ f ∈ T, Real.log (R f k) = Real.log (∏ f ∈ T, R f k) := fun k =>
    (Real.log_prod (fun f _ => (hR f k).ne')).symm
  have hpos : ∀ k, 0 < ∏ f ∈ T, R f k := fun k => Finset.prod_pos fun f _ => hR f k
  refine isPred_congr (fun a b => ?_) g
  rw [hlog, hlog, Real.log_le_log_iff (hpos a) (hpos b)]

/-- The same with rational ratios: the predicted class is decided by exact
arithmetic. -/
theorem isPred_sum_log_rat_iff (T : Finset Φ) (R : Φ → κ → ℚ) (hR : ∀ f k, 0 < R f k) (g : κ) :
    IsPred (fun k => ∑ f ∈ T, Real.log (R f k : ℝ)) g ↔ IsPred (fun k => ∏ f ∈ T, R f k) g := by
  rw [isPred_sum_log_iff T (fun f k => (R f k : ℝ)) (fun f k => by exact_mod_cast hR f k)]
  refine isPred_congr (fun a b => ?_) g
  rw [← Rat.cast_prod, ← Rat.cast_prod, Rat.cast_le]

/-- Dividing every score by the same positive number keeps the predicted
class: means and sums over the same ferns agree. -/
theorem isPred_div_pos (s : κ → ℝ) (a : ℝ) (ha : 0 < a) (g : κ) :
    IsPred (fun k => s k / a) g ↔ IsPred s g :=
  isPred_congr (fun _ _ => div_le_div_iff_of_pos_right ha) g

end argmax

/-! ### The ensemble -/

/-- A fern: its tests and its bootstrap bag (the number of times each
training row was drawn). -/
structure Fern (D : ℕ) (P K ι : Type*) where
  tests : Fin D → Test P K
  bag : ι → ℕ

section ensemble

variable {D : ℕ} {P K ι κ Φ : Type*} [LinearOrder K] [Fintype ι] [Fintype κ] [DecidableEq κ]
  [Fintype Φ]

/-- The leaf of a row. -/
def Fern.leafOf (f : Fern D P K ι) (x : Row P K) : ℕ := leafIdx f.tests x

section ratioAt

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- The exact ratio of class `k` in leaf `l` of a fern trained on `X`, `y`. -/
def Fern.leafRatio (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ) (k : κ) : F :=
  ratio (Fintype.card κ) (cnt (fun i => f.leafOf (X i)) y f.bag l k)
    (leafTot (fun i => f.leafOf (X i)) f.bag l) (clsTot y f.bag k) (bagTot f.bag)

/-- The exact ratio of class `k` in the leaf the row `x` falls in. -/
def Fern.ratioAt (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (x : Row P K) (k : κ) : F :=
  f.leafRatio X y (f.leafOf x) k

/-- Product over all ferns of the ratios of a new row. -/
def predRatio (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (x : Row P K) (k : κ) : F :=
  ∏ f, (E f).ratioAt X y x k

end ratioAt

/-- The leaf score of class `k` in leaf `l` (`fit$leaf_scores[k, l, f]`). -/
noncomputable def Fern.leafScore (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ)
    (k : κ) : ℝ :=
  score (Fintype.card κ) (cnt (fun i => f.leafOf (X i)) y f.bag l k)
    (leafTot (fun i => f.leafOf (X i)) f.bag l) (clsTot y f.bag k) (bagTot f.bag)

/-- The leaf score of class `k` in the leaf the row `x` falls in. -/
noncomputable def Fern.scoreAt (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (x : Row P K)
    (k : κ) : ℝ :=
  f.leafScore X y (f.leafOf x) k

/-- Score of a new row: the mean of its leaf scores over all ferns
(`predict(type = "scores")`). -/
noncomputable def predScore (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (x : Row P K)
    (k : κ) : ℝ :=
  (∑ f, (E f).scoreAt X y x k) / Fintype.card Φ

/-- The ferns for which training row `i` is out of bag. -/
def oobSet (E : Φ → Fern D P K ι) (i : ι) : Finset Φ := univ.filter fun f => (E f).bag i = 0

/-- Number of ferns for which row `i` is out of bag (`fit$oob_n`). -/
def oobN (E : Φ → Fern D P K ι) (i : ι) : ℕ := (oobSet E i).card

/-- Out-of-bag score of training row `i`: the sum of its leaf scores over the
ferns that did not draw it (`fit$oob_scores`, where `oobN` is not 0). -/
noncomputable def oobScore (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι)
    (k : κ) : ℝ :=
  ∑ f ∈ oobSet E i, (E f).scoreAt X y (X i) k

/-- Product of the ratios of training row `i` over the ferns that did not
draw it. -/
def oobRatio {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
    (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι) (k : κ) : F :=
  ∏ f ∈ oobSet E i, (E f).ratioAt X y (X i) k

/-- `g` is the out-of-bag class of row `i` (`fit$oob_class`): the row is out
of bag for at least one fern and `g` is the first class with the largest
out-of-bag score. For a row never out of bag the code reports `NA`. -/
def IsOobClass [LinearOrder κ] (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι)
    (g : κ) : Prop :=
  0 < oobN E i ∧ IsPred (oobScore E X y i) g

/-- Out-of-bag error (`fit$oob_error`): the share of wrong out-of-bag classes
among the rows that have one. `pred i = none` for a row never out of bag. -/
def oobError {F : Type*} [Field F] (pred : ι → Option κ) (y : ι → κ) : F :=
  ((univ.filter fun i => (pred i).isSome ∧ pred i ≠ some (y i)).card : F) /
    ((univ.filter fun i => (pred i).isSome).card : F)

variable [Nonempty κ]

theorem Fern.leafScore_eq_log (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ) (k : κ) :
    f.leafScore X y l k = Real.log ((f.leafRatio X y l k : ℚ) : ℝ) := by
  unfold Fern.leafScore Fern.leafRatio
  rw [score_eq_log_ratio _ _ _ _ _ Fintype.card_pos, ratio_cast]

theorem Fern.scoreAt_eq_log (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (x : Row P K)
    (k : κ) : f.scoreAt X y x k = Real.log ((f.ratioAt X y x k : ℚ) : ℝ) :=
  f.leafScore_eq_log X y _ k

theorem Fern.leafRatio_pos {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
    (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ) (k : κ) :
    (0 : F) < f.leafRatio X y l k :=
  ratio_pos _ _ _ _ _ Fintype.card_pos

/-- In every leaf the smoothed class shares add up to one. -/
theorem Fern.sum_leaf_share {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
    (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ) :
    ∑ k, (smooth (Fintype.card κ) (cnt (fun i => f.leafOf (X i)) y f.bag l k)
      (leafTot (fun i => f.leafOf (X i)) f.bag l) : F) = 1 := by
  rw [← sum_cnt_class (fun i => f.leafOf (X i)) y f.bag l]
  exact sum_smooth _

/-- The smoothed class shares of the bag add up to one. -/
theorem Fern.sum_bag_share {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
    (f : Fern D P K ι) (y : ι → κ) :
    ∑ k, (smooth (Fintype.card κ) (clsTot y f.bag k) (bagTot f.bag) : F) = 1 := by
  rw [← sum_clsTot y f.bag]
  exact sum_smooth _

/-- A leaf that no bag row falls in: every class has ratio "uniform share
over smoothed class share", so the rarest class of the bag scores highest. -/
theorem Fern.leafRatio_empty {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
    (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (l : ℕ) (k : κ)
    (h : leafTot (fun i => f.leafOf (X i)) f.bag l = 0) :
    (f.leafRatio X y l k : F) =
      (1 / (Fintype.card κ : F)) / smooth (Fintype.card κ) (clsTot y f.bag k) (bagTot f.bag) := by
  unfold Fern.leafRatio
  rw [cnt_eq_zero_of_leafTot _ _ _ _ _ h, h, ratio_empty]

/-- The mean score times the number of ferns is the log of the product of
the ratios. -/
theorem exp_predScore [Nonempty Φ] (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ)
    (x : Row P K) (k : κ) :
    Real.exp (Fintype.card Φ * predScore E X y x k) = ((predRatio E X y x k : ℚ) : ℝ) := by
  have hc : (Fintype.card Φ : ℝ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  unfold predScore predRatio
  rw [mul_div_cancel₀ _ hc, Real.exp_sum, Rat.cast_prod]
  refine Finset.prod_congr rfl fun f _ => ?_
  rw [Fern.scoreAt_eq_log, Real.exp_log]
  exact_mod_cast Fern.leafRatio_pos (F := ℚ) (E f) X y _ k

variable [LinearOrder κ]

/-- **The predicted class of a new row** (first largest mean score) is the
first class with the largest product of exact ratios over the ferns. -/
theorem isPred_predScore_iff [Nonempty Φ] (E : Φ → Fern D P K ι) (X : ι → Row P K)
    (y : ι → κ) (x : Row P K) (g : κ) :
    IsPred (predScore E X y x) g ↔ IsPred (predRatio (F := ℚ) E X y x) g := by
  have hc : (0 : ℝ) < Fintype.card Φ := by exact_mod_cast Fintype.card_pos
  unfold predScore
  rw [isPred_div_pos _ _ hc]
  simp only [Fern.scoreAt_eq_log]
  exact isPred_sum_log_rat_iff univ (fun f k => (E f).ratioAt X y x k)
    (fun f k => Fern.leafRatio_pos (E f) X y _ k) g

/-- **The out-of-bag class of a training row** is the first class with the
largest product of exact ratios over the ferns that did not draw the row. -/
theorem isPred_oobScore_iff (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι)
    (g : κ) : IsPred (oobScore E X y i) g ↔ IsPred (oobRatio (F := ℚ) E X y i) g := by
  unfold oobScore
  simp only [Fern.scoreAt_eq_log]
  exact isPred_sum_log_rat_iff (oobSet E i) (fun f k => (E f).ratioAt X y (X i) k)
    (fun f k => Fern.leafRatio_pos (E f) X y _ k) g

/-- The out-of-bag sum and the out-of-bag mean (the scale of new-row scores,
which `predict(type = "prob")` uses) give the same class. -/
theorem isPred_oobScore_div (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι)
    (h : 0 < oobN E i) (g : κ) :
    IsPred (fun k => oobScore E X y i k / oobN E i) g ↔ IsPred (oobScore E X y i) g :=
  isPred_div_pos _ _ (by exact_mod_cast h) g

omit [Nonempty κ] [LinearOrder κ] in
/-- A row never out of bag has an empty out-of-bag sum. -/
theorem oobScore_of_never (E : Φ → Fern D P K ι) (X : ι → Row P K) (y : ι → κ) (i : ι)
    (h : oobN E i = 0) (k : κ) : oobScore E X y i k = 0 := by
  unfold oobScore
  rw [Finset.card_eq_zero.mp h, Finset.sum_empty]

omit [Nonempty κ] [LinearOrder κ] in
/-- **Out-of-bag scores are honest about the class.** The out-of-bag score
of row `i` is the same whatever class row `i` itself has. -/
theorem oobScore_of_y (E : Φ → Fern D P K ι) (X : ι → Row P K) (y y' : ι → κ) (i : ι)
    (hy : ∀ i', i' ≠ i → y' i' = y i') (k : κ) : oobScore E X y' i k = oobScore E X y i k := by
  unfold oobScore
  refine Finset.sum_congr rfl fun f hf => ?_
  have hb : (E f).bag i = 0 := (Finset.mem_filter.mp hf).2
  unfold Fern.scoreAt Fern.leafScore
  rw [cnt_of_oob _ _ y y' _ i hb (fun _ _ => rfl) hy, clsTot_of_oob y y' _ i hb hy]

omit [Nonempty κ] [LinearOrder κ] in
/-- **Out-of-bag scores are honest about the predictors.** The leaf tables
behind the out-of-bag score of row `i` are those of the fit on the other
rows: replacing the predictors of row `i` by any others in the training data
(keeping its place in the leaves it is scored in) changes nothing. -/
theorem oobScore_of_X (E : Φ → Fern D P K ι) (X X' : ι → Row P K) (y : ι → κ) (i : ι)
    (hX : ∀ i', i' ≠ i → X' i' = X i') (k : κ) :
    ∑ f ∈ oobSet E i, (E f).scoreAt X' y (X i) k = oobScore E X y i k := by
  unfold oobScore
  refine Finset.sum_congr rfl fun f hf => ?_
  have hb : (E f).bag i = 0 := (Finset.mem_filter.mp hf).2
  have hl : ∀ i', i' ≠ i → (E f).leafOf (X' i') = (E f).leafOf (X i') := fun i' h => by
    rw [hX i' h]
  unfold Fern.scoreAt Fern.leafScore
  rw [cnt_of_oob _ _ y y _ i hb hl (fun _ _ => rfl), leafTot_of_oob _ _ _ i hb hl]

end ensemble

/-! ### Probabilities: margins and rescaling -/

section prob

variable {κ : Type*} [Fintype κ] [DecidableEq κ] [Nontrivial κ]
variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

theorem erase_nonempty (k : κ) : (univ.erase k : Finset κ).Nonempty := by
  obtain ⟨h, hh⟩ := exists_ne k
  exact ⟨h, Finset.mem_erase.mpr ⟨hh, Finset.mem_univ h⟩⟩

/-- The margin of class `k`: its score minus the largest score of the other
classes (`.ferns_margin`). With more than two classes `predict(type =
"prob")` calibrates each class's margin against that class. -/
def margin (s : κ → F) (k : κ) : F := s k - (univ.erase k).sup' (erase_nonempty k) s

/-- The margins order the classes exactly as the scores do. -/
theorem margin_le_margin_iff (s : κ → F) (a b : κ) : margin s a ≤ margin s b ↔ s a ≤ s b := by
  have key : ∀ a b : κ, s a ≤ s b →
      (univ.erase b).sup' (erase_nonempty b) s ≤ (univ.erase a).sup' (erase_nonempty a) s := by
    intro a b hab
    refine Finset.sup'_le _ _ fun h hh => ?_
    by_cases hha : h = a
    · subst hha
      by_cases hhb : h = b
      · exact absurd hhb (Finset.mem_erase.mp hh).1
      · exact hab.trans (Finset.le_sup' s (Finset.mem_erase.mpr ⟨Ne.symm hhb, Finset.mem_univ b⟩))
    · exact Finset.le_sup' s (Finset.mem_erase.mpr ⟨hha, Finset.mem_univ h⟩)
  unfold margin
  constructor
  · intro h
    by_contra hlt
    have hlt := lt_of_not_ge hlt
    have := key b a hlt.le
    linarith
  · intro h
    have := key a b h
    linarith

/-- The class with the first largest margin is the predicted class. -/
theorem isPred_margin [LinearOrder κ] (s : κ → F) (g : κ) :
    RR.Lda.IsPred (margin s) g ↔ RR.Lda.IsPred s g :=
  RR.Lda.isPred_congr (margin_le_margin_iff s) g

/-- A class has a non-negative margin exactly when no class scores higher. -/
theorem margin_nonneg_iff (s : κ → F) (k : κ) : 0 ≤ margin s k ↔ ∀ h, s h ≤ s k := by
  unfold margin
  rw [sub_nonneg, Finset.sup'_le_iff]
  constructor
  · intro h j
    by_cases hj : j = k
    · rw [hj]
    · exact h j (Finset.mem_erase.mpr ⟨hj, Finset.mem_univ j⟩)
  · intro h j _
    exact h j

omit [DecidableEq κ] [Nontrivial κ] [LinearOrder F] [IsStrictOrderedRing F] in
/-- The calibrated values of the classes, divided by their sum
(`prob / rowSums(prob)`), add up to one. -/
theorem sum_rescaled (p : κ → F) (h : ∑ k, p k ≠ 0) : ∑ k, p k / ∑ j, p j = 1 := by
  rw [← Finset.sum_div, div_self h]

end prob

end RR.Ferns
