import RR.Boost.Score

/-!
# Boosted trees: the fit, given that nothing is drawn

With `bootstrap_type = "No"`, `random_strength = 0`, `rsm = 1` and
`boosting_type = "Plain"`, and with no predictor that needs target statistics
(or with `has_time = TRUE`, when the permutation is the row order), nothing in
a fit is random. This file defines that fit as a function and proves what
does not change it.

One tree (`growTree`), given weights `w`, gradients `g` and curvatures `h` of
the rows and the list of candidate splits in the order the code tries them:

* level by level, every candidate is scored on the partition it would give
  together with the splits chosen so far (`skey`): `num` for
  `score_function = "L2"`, `num² / den` for `"Cosine"` (the order of the
  code's `num / sqrt(den)`);
* only candidates that divide some leaf count: some leaf must have rows of
  positive weight on both sides (`divides`; `div` in the code);
* the first candidate with the largest score is taken (`firstBest`: the code
  keeps a candidate only when it is strictly better than the best so far);
* a tree stops early when no candidate divides a leaf, otherwise at `depth`
  levels (`growSplits`);
* leaf `l` gets `eta * G / (H + lam)` (`leafVals`; empty leaves get 0).

The model (`boost`): starting from `F`, each tree is grown on the gradients
at the current values and added; boosting stops early when a tree has no
split.

Proved: what `firstBest` returns (`firstBest_spec`), the value of a tree on a
training row (`eval_growTree`), that the training loss of squared error never
increases over the trees for `0 ≤ eta ≤ 2` (`sqLoss_boost_le`), that the
first `m` trees are the fit with `m` iterations (`boost_take`), and four
invariances: an affine change of the response for squared error
(`boost_affine`), a common factor on the weights (`boost_weight_scale`), the
order of the rows (`boost_comp_equiv`) and candidates that repeat earlier
ones, such as a duplicated column placed after the original
(`boost_append_dup`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Boost

open Finset

/-! ### The first best candidate -/

section pick

variable {K : Type*} [LinearOrder K] {τ : Type*}

/-- One step of the search: the candidate replaces the best so far when it is
valid and strictly better (`if (sc > best.score)`). -/
def better (key : τ → K) (valid : τ → Bool) (best : Option τ) (c : τ) : Option τ :=
  if valid c then
    match best with
    | none => some c
    | some b => if key b < key c then some c else some b
  else best

/-- The first valid candidate with the largest key; `none` when no candidate
is valid. -/
def firstBest (key : τ → K) (valid : τ → Bool) (cands : List τ) : Option τ :=
  cands.foldl (better key valid) none

theorem foldl_better_some (key : τ → K) (valid : τ → Bool) (l : List τ) (b0 b : τ)
    (h : l.foldl (better key valid) (some b0) = some b) :
    (b = b0 ∧ ∀ c ∈ l, valid c = true → key c ≤ key b0) ∨
      (key b0 < key b ∧ ∃ pre post, l = pre ++ b :: post ∧ valid b = true ∧
        (∀ c ∈ pre, valid c = true → key c < key b) ∧
        ∀ c ∈ post, valid c = true → key c ≤ key b) := by
  induction l generalizing b0 with
  | nil =>
    simp only [List.foldl_nil, Option.some.injEq] at h
    exact Or.inl ⟨h.symm, by simp⟩
  | cons c l ih =>
    simp only [List.foldl_cons] at h
    by_cases hc : valid c = true ∧ key b0 < key c
    · have hb : better key valid (some b0) c = some c := by simp [better, hc.1, hc.2]
      rw [hb] at h
      rcases ih c h with ⟨rfl, hall⟩ | ⟨hlt, pre, post, rfl, hv, hpre, hpost⟩
      · exact Or.inr ⟨hc.2, [], l, rfl, hc.1, by simp, hall⟩
      · refine Or.inr ⟨hc.2.trans hlt, c :: pre, post, rfl, hv, ?_, hpost⟩
        intro c' hc' hv'
        rcases List.mem_cons.mp hc' with rfl | hc'
        · exact hlt
        · exact hpre c' hc' hv'
    · have hb : better key valid (some b0) c = some b0 := by
        unfold better
        by_cases hv : valid c = true
        · have : ¬ key b0 < key c := fun h' => hc ⟨hv, h'⟩
          simp [hv, this]
        · simp [hv]
      rw [hb] at h
      have hcle : valid c = true → key c ≤ key b0 := fun hv => not_lt.mp fun h' => hc ⟨hv, h'⟩
      rcases ih b0 h with ⟨rfl, hall⟩ | ⟨hlt, pre, post, rfl, hv, hpre, hpost⟩
      · refine Or.inl ⟨rfl, ?_⟩
        intro c' hc' hv'
        rcases List.mem_cons.mp hc' with rfl | hc'
        · exact hcle hv'
        · exact hall c' hc' hv'
      · refine Or.inr ⟨hlt, c :: pre, post, rfl, hv, ?_, hpost⟩
        intro c' hc' hv'
        rcases List.mem_cons.mp hc' with rfl | hc'
        · exact lt_of_le_of_lt (hcle hv') hlt
        · exact hpre c' hc' hv'

theorem foldl_better_none (key : τ → K) (valid : τ → Bool) (l : List τ)
    (h : ∀ c ∈ l, valid c = false) : l.foldl (better key valid) none = none := by
  induction l with
  | nil => rfl
  | cons c l ih =>
    have hc : valid c = false := h c (by simp)
    simp only [List.foldl_cons, better, hc, Bool.false_eq_true, ↓reduceIte]
    exact ih fun c' hc' => h c' (by simp [hc'])

/-- **What the search returns**: a valid candidate, strictly better than
every valid candidate before it and at least as good as every valid candidate
after it. -/
theorem firstBest_spec (key : τ → K) (valid : τ → Bool) (cands : List τ) (b : τ)
    (h : firstBest key valid cands = some b) :
    ∃ pre post, cands = pre ++ b :: post ∧ valid b = true ∧
      (∀ c ∈ pre, valid c = true → key c < key b) ∧
      ∀ c ∈ post, valid c = true → key c ≤ key b := by
  unfold firstBest at h
  induction cands with
  | nil => simp at h
  | cons c l ih =>
    simp only [List.foldl_cons] at h
    by_cases hc : valid c = true
    · have hb : better key valid none c = some c := by simp [better, hc]
      rw [hb] at h
      rcases foldl_better_some key valid l c b h with ⟨rfl, hall⟩ | ⟨hlt, pre, post, rfl, hv, hpre, hpost⟩
      · exact ⟨[], l, rfl, hc, by simp, hall⟩
      · refine ⟨c :: pre, post, rfl, hv, ?_, hpost⟩
        intro c' hc' hv'
        rcases List.mem_cons.mp hc' with rfl | hc'
        · exact hlt
        · exact hpre c' hc' hv'
    · have hb : better key valid none c = none := by simp [better, hc]
      rw [hb] at h
      obtain ⟨pre, post, rfl, hv, hpre, hpost⟩ := ih h
      refine ⟨c :: pre, post, rfl, hv, ?_, hpost⟩
      intro c' hc' hv'
      rcases List.mem_cons.mp hc' with rfl | hc'
      · exact absurd hv' hc
      · exact hpre c' hc' hv'

/-- The search returns nothing exactly when no candidate is valid. -/
theorem firstBest_eq_none_iff (key : τ → K) (valid : τ → Bool) (cands : List τ) :
    firstBest key valid cands = none ↔ ∀ c ∈ cands, valid c = false := by
  constructor
  · intro h c hc
    by_contra hv
    have hv : valid c = true := by simpa using hv
    obtain ⟨pre, post, rfl⟩ := List.append_of_mem hc
    unfold firstBest at h
    rw [List.foldl_append, List.foldl_cons] at h
    have : ∃ b, better key valid (pre.foldl (better key valid) none) c = some b := by
      generalize pre.foldl (better key valid) none = r
      cases r with
      | none => exact ⟨c, by simp [better, hv]⟩
      | some b => by_cases hk : key b < key c <;> simp [better, hv, hk]
    obtain ⟨b, hb⟩ := this
    rw [hb] at h
    have : ∀ (l : List τ) (b : τ), ∃ b', l.foldl (better key valid) (some b) = some b' := by
      intro l
      induction l with
      | nil => exact fun b => ⟨b, rfl⟩
      | cons c l ih =>
        intro b
        simp only [List.foldl_cons]
        have : ∃ b', better key valid (some b) c = some b' := by
          unfold better
          by_cases hv : valid c = true
          · by_cases hk : key b < key c <;> simp [hv, hk]
          · simp [hv]
        obtain ⟨b', hb'⟩ := this
        rw [hb']
        exact ih b'
    obtain ⟨b', hb'⟩ := this post b
    rw [hb'] at h
    exact Option.some_ne_none _ h
  · exact foldl_better_none key valid cands

/-- Candidates that repeat earlier ones (same validity, same key) never win:
appending them changes nothing. -/
theorem firstBest_append_dup (key : τ → K) (valid : τ → Bool) (cands dups : List τ)
    (h : ∀ s ∈ dups, ∃ s' ∈ cands, valid s' = valid s ∧ key s' = key s) :
    firstBest key valid (cands ++ dups) = firstBest key valid cands := by
  unfold firstBest
  rw [List.foldl_append]
  have hstable : ∀ (r : Option τ) (l : List τ), (∀ s ∈ l, better key valid r s = r) →
      l.foldl (better key valid) r = r := by
    intro r l
    induction l with
    | nil => intro _; rfl
    | cons c l ih =>
      intro hl
      rw [List.foldl_cons, hl c (by simp)]
      exact ih fun s hs => hl s (by simp [hs])
  apply hstable
  intro s hs
  obtain ⟨s', hs', hv, hk⟩ := h s hs
  cases hr : cands.foldl (better key valid) none with
  | none =>
    have := (firstBest_eq_none_iff key valid cands).mp hr s' hs'
    simp [better, ← hv, this]
  | some b =>
    obtain ⟨pre, post, rfl, hvb, hpre, hpost⟩ := firstBest_spec key valid cands b hr
    unfold better
    by_cases hvs : valid s = true
    · have hle : key s ≤ key b := by
        rw [← hk]
        rcases List.mem_append.mp hs' with h1 | h1
        · exact (hpre s' h1 (hv ▸ hvs)).le
        · rcases List.mem_cons.mp h1 with rfl | h1
          · exact le_rfl
          · exact hpost s' h1 (hv ▸ hvs)
      simp [hvs, not_lt.mpr hle]
    · simp [hvs]

end pick

/-! ### One tree -/

section grow

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [Fintype ι] {σ : Type*}

/-- The settings of a fit: `learning_rate`, the penalty `lam`
(`l2_leaf_reg` times the mean weight, `lamOf`), `depth`, and whether
`score_function` is `"Cosine"`. -/
structure Cfg (K : Type*) where
  eta : K
  lam : K
  depth : ℕ
  cosine : Bool

/-- The number a candidate partition is ranked by. -/
def key {Λ : Type*} [DecidableEq Λ] (cosine : Bool) (lam : K) (lf : ι → Λ) (w g : ι → K) : K :=
  if cosine then cosKey lam lf w g else num lam lf w g

/-- A test divides the partition `lf` when some leaf has rows of positive
weight on both sides of it. -/
def divides {Λ : Type*} [DecidableEq Λ] (lf : ι → Λ) (w : ι → K) (t : ι → Bool) : Bool :=
  decide (∃ i i', lf i = lf i' ∧ t i = false ∧ t i' = true ∧ 0 < w i ∧ 0 < w i')

/-- The key of candidate `s` after the splits `pre`. -/
def skey (c : Cfg K) (test : σ → ι → Bool) (w g : ι → K) (pre : List σ) (s : σ) : K :=
  key c.cosine c.lam (bitsOf test (pre ++ [s])) w g

/-- Whether candidate `s` divides a leaf of the splits `pre`. -/
def sdiv (test : σ → ι → Bool) (w : ι → K) (pre : List σ) (s : σ) : Bool :=
  divides (bitsOf test pre) w (test s)

/-- The split of the next level. -/
def chooseSplit (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g : ι → K) (pre : List σ) :
    Option σ :=
  firstBest (skey c test w g pre) (sdiv test w pre) cands

/-- The splits of a tree: up to `d` more levels after `pre`. -/
def growSplits (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g : ι → K) :
    ℕ → List σ → List σ
  | 0, pre => pre
  | d + 1, pre =>
    match chooseSplit c test cands w g pre with
    | none => pre
    | some s => growSplits c test cands w g d (pre ++ [s])

/-- The leaf of a training row under the splits `ss`. -/
def leafAt (test : σ → ι → Bool) (ss : List σ) (i : ι) : ℕ := leafNo (bitsOf test ss i)

/-- The leaf values: `eta * G / (H + lam)` for every leaf number. -/
def leafVals (c : Cfg K) (test : σ → ι → Bool) (w g h : ι → K) (ss : List σ) : List K :=
  (List.range (2 ^ ss.length)).map fun l => c.eta * newton c.lam (leafAt test ss) w g h l

/-- One tree. -/
def growTree (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g h : ι → K) : OTree σ K :=
  ⟨growSplits c test cands w g c.depth [],
    leafVals c test w g h (growSplits c test cands w g c.depth [])⟩

/-- The sum of the trees at a training row. -/
def treeSum (test : σ → ι → Bool) (trees : List (OTree σ K)) (i : ι) : K :=
  (trees.map fun t => t.eval test i).sum

/-- The trees of a fit with at most `m` iterations from the values `F`:
`grad` and `hess` give a row's gradient and curvature from its value and its
response. -/
def boost (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w y : ι → K) (grad hess : K → K → K) :
    ℕ → (ι → K) → List (OTree σ K)
  | 0, _ => []
  | m + 1, F =>
    if (growTree c test cands w (fun i => grad (F i) (y i)) (fun i => hess (F i) (y i))).splits.isEmpty
    then []
    else
      growTree c test cands w (fun i => grad (F i) (y i)) (fun i => hess (F i) (y i)) ::
        boost c test cands w y grad hess m fun i =>
          F i + (growTree c test cands w (fun i => grad (F i) (y i))
            (fun i => hess (F i) (y i))).eval test i

/-- Gradient and curvature of squared error as the code has them. -/
def sqGrad (F y : K) : K := y - F
def sqHess (_F _y : K) : K := 1

/-! #### What a chosen split is -/

/-- **The split of a level** divides a leaf, is strictly better than every
dividing candidate before it and at least as good as every one after it. -/
theorem chooseSplit_spec (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g : ι → K)
    (pre : List σ) (s : σ) (h : chooseSplit c test cands w g pre = some s) :
    ∃ before after, cands = before ++ s :: after ∧ sdiv test w pre s = true ∧
      (∀ s' ∈ before, sdiv test w pre s' = true → skey c test w g pre s' < skey c test w g pre s) ∧
      ∀ s' ∈ after, sdiv test w pre s' = true → skey c test w g pre s' ≤ skey c test w g pre s :=
  firstBest_spec _ _ cands s h

/-- A level has no split exactly when no candidate divides a leaf. -/
theorem chooseSplit_eq_none_iff (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g : ι → K)
    (pre : List σ) :
    chooseSplit c test cands w g pre = none ↔ ∀ s ∈ cands, sdiv test w pre s = false :=
  firstBest_eq_none_iff _ _ cands

/-- A tree has at most `depth` levels. -/
theorem growSplits_length_le (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g : ι → K)
    (d : ℕ) (pre : List σ) : (growSplits c test cands w g d pre).length ≤ pre.length + d := by
  induction d generalizing pre with
  | zero => simp [growSplits]
  | succ d ih =>
    unfold growSplits
    cases chooseSplit c test cands w g pre with
    | none => simp
    | some s =>
      have := ih (pre ++ [s])
      simp only [List.length_append, List.length_cons, List.length_nil] at this
      simp only
      omega

/-! #### Values on the training rows -/

theorem getD_map_range (f : ℕ → K) {n l : ℕ} (h : l < n) : ((List.range n).map f).getD l 0 = f l := by
  simp [List.getD_eq_getElem?_getD, List.getElem?_range h]

/-- **The value of a tree at a training row** is `eta * G / (H + lam)` of the
row's leaf. -/
theorem eval_growTree (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g h : ι → K) (i : ι) :
    (growTree c test cands w g h).eval test i
      = c.eta * newton c.lam (leafAt test (growTree c test cands w g h).splits) w g h
          (leafAt test (growTree c test cands w g h).splits i) := by
  unfold OTree.eval OTree.leafOf
  have hlt := leafNo_lt (bitsOf test (growTree c test cands w g h).splits i)
  rw [bitsOf_length] at hlt
  simp only [growTree, leafVals] at hlt ⊢
  rw [getD_map_range _ hlt]
  rfl

/-- **A tree never increases the weighted squared error of the training rows
when `0 ≤ eta ≤ 2`.** -/
theorem sqLoss_growTree_le (c : Cfg K) (hl : 0 ≤ c.lam) (h0 : 0 ≤ c.eta) (h2 : c.eta ≤ 2)
    (test : σ → ι → Bool) (cands : List σ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (y F : ι → K) :
    ∑ i, w i * (y i - (F i + (growTree c test cands w (fun i => sqGrad (F i) (y i))
        (fun i => sqHess (F i) (y i))).eval test i)) ^ 2 ≤ ∑ i, w i * (y i - F i) ^ 2 := by
  have h := sqLoss_step_le_self hl h0 h2
    (leafAt test (growTree c test cands w (fun i => sqGrad (F i) (y i))
      (fun i => sqHess (F i) (y i))).splits) hw fun i => y i - F i
  refine le_trans (le_of_eq ?_) h
  refine sum_congr rfl fun i _ => ?_
  rw [eval_growTree]
  simp only [sqHess, newton_one, sqGrad]
  ring

/-- The exact change: `2 eta num - eta² den` on the partition of the tree. -/
theorem sqLoss_growTree (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w y F : ι → K) :
    ∑ i, w i * (y i - (F i + (growTree c test cands w (fun i => sqGrad (F i) (y i))
        (fun i => sqHess (F i) (y i))).eval test i)) ^ 2
      = ∑ i, w i * (y i - F i) ^ 2
        - (2 * c.eta * num c.lam (leafAt test (growTree c test cands w
              (fun i => sqGrad (F i) (y i)) (fun i => sqHess (F i) (y i))).splits) w (fun i => y i - F i)
          - c.eta ^ 2 * den c.lam (leafAt test (growTree c test cands w
              (fun i => sqGrad (F i) (y i)) (fun i => sqHess (F i) (y i))).splits) w
              (fun i => y i - F i)) := by
  rw [← sqLoss_step]
  refine sum_congr rfl fun i _ => ?_
  rw [eval_growTree]
  simp only [sqHess, newton_one, sqGrad]
  ring

/-- **Over a whole fit the training loss of squared error never increases**
(`0 ≤ eta ≤ 2`, any penalty, any depth, either score function). -/
theorem sqLoss_boost_le (c : Cfg K) (hl : 0 ≤ c.lam) (h0 : 0 ≤ c.eta) (h2 : c.eta ≤ 2)
    (test : σ → ι → Bool) (cands : List σ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (y : ι → K) (m : ℕ)
    (F : ι → K) :
    ∑ i, w i * (y i - (F i + treeSum test (boost c test cands w y sqGrad sqHess m F) i)) ^ 2
      ≤ ∑ i, w i * (y i - F i) ^ 2 := by
  induction m generalizing F with
  | zero => simp [boost, treeSum]
  | succ m ih =>
    unfold boost
    split_ifs with he
    · simp [treeSum]
    · refine le_trans (le_of_eq ?_) ((ih _).trans (sqLoss_growTree_le c hl h0 h2 test cands hw y F))
      refine sum_congr rfl fun i _ => ?_
      simp only [treeSum, List.map_cons, List.sum_cons]
      ring

/-- **The first `m` trees of a longer fit are the fit with `m` iterations**
(all other settings, the learning rate included, being the same): what
`predict(ntree_end = m)` uses. -/
theorem boost_take (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w y : ι → K)
    (grad hess : K → K → K) (m k : ℕ) (F : ι → K) :
    (boost c test cands w y grad hess (m + k) F).take m = boost c test cands w y grad hess m F := by
  induction m generalizing F with
  | zero => simp [boost]
  | succ m ih =>
    rw [show m + 1 + k = (m + k) + 1 by omega]
    unfold boost
    split_ifs with he
    · simp
    · rw [List.take_succ_cons, ih]

/-! ### Invariances -/

/-- Two data sets on which every candidate has the same validity and the
keys are in the same order choose the same split. -/
theorem chooseSplit_congr {ι' : Type*} [Fintype ι'] (c c' : Cfg K) (test : σ → ι → Bool)
    (test' : σ → ι' → Bool) (cands : List σ) (w g : ι → K) (w' g' : ι' → K) (pre : List σ)
    (hk : ∀ s s', skey c test w g pre s < skey c test w g pre s'
      ↔ skey c' test' w' g' pre s < skey c' test' w' g' pre s')
    (hv : ∀ s, sdiv test w pre s = sdiv test' w' pre s) :
    chooseSplit c test cands w g pre = chooseSplit c' test' cands w' g' pre := by
  unfold chooseSplit firstBest
  congr 1
  funext best s
  unfold better
  rw [hv s]
  cases best with
  | none => rfl
  | some b => simp only [hk b s]

theorem growSplits_congr {ι' : Type*} [Fintype ι'] (c c' : Cfg K) (test : σ → ι → Bool)
    (test' : σ → ι' → Bool) (cands : List σ) (w g : ι → K) (w' g' : ι' → K)
    (hk : ∀ pre s s', skey c test w g pre s < skey c test w g pre s'
      ↔ skey c' test' w' g' pre s < skey c' test' w' g' pre s')
    (hv : ∀ pre s, sdiv test w pre s = sdiv test' w' pre s) (d : ℕ) (pre : List σ) :
    growSplits c test cands w g d pre = growSplits c' test' cands w' g' d pre := by
  induction d generalizing pre with
  | zero => rfl
  | succ d ih =>
    unfold growSplits
    rw [chooseSplit_congr c c' test test' cands w g w' g' pre (hk pre) (hv pre)]
    cases chooseSplit c' test' cands w' g' pre with
    | none => rfl
    | some s => exact ih _

/-- Multiplying the leaf values of a tree. -/
def OTree.scale (a : K) (t : OTree σ K) : OTree σ K := ⟨t.splits, t.leaf.map (a * ·)⟩

theorem OTree.eval_scale {ρ : Type*} (test : σ → ρ → Bool) (a : K) (t : OTree σ K) (x : ρ) :
    (t.scale a).eval test x = a * t.eval test x := by
  unfold OTree.eval OTree.scale OTree.leafOf
  simp only [List.getD_eq_getElem?_getD, List.getElem?_map]
  cases t.leaf[leafNo (bitsOf test t.splits x)]? <;> simp

section affine

variable {Λ : Type*} [DecidableEq Λ]

theorem step_smul (lam a : K) (lf : ι → Λ) (w g : ι → K) (l : Λ) :
    step lam lf w (fun i => a * g i) l = a * step lam lf w g l := by
  unfold step
  have : (fun i => w i * (a * g i)) = fun i => a * (w i * g i) := funext fun i => by ring
  rw [this, leafSum_smul]
  ring

theorem num_smul (lam a : K) (lf : ι → Λ) (w g : ι → K) :
    num lam lf w (fun i => a * g i) = a ^ 2 * num lam lf w g := by
  unfold num
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by rw [step_smul]; ring

theorem den_smul (lam a : K) (lf : ι → Λ) (w g : ι → K) :
    den lam lf w (fun i => a * g i) = a ^ 2 * den lam lf w g := by
  unfold den
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by rw [step_smul]; ring

/-- Multiplying the gradients by `a ≠ 0` multiplies both scores by `a²`. -/
theorem key_smul (cosine : Bool) (lam : K) {a : K} (ha : a ≠ 0) (lf : ι → Λ) (w g : ι → K) :
    key cosine lam lf w (fun i => a * g i) = a ^ 2 * key cosine lam lf w g := by
  unfold key cosKey
  rw [num_smul, den_smul]
  cases cosine
  · simp
  · simp only [↓reduceIte]
    by_cases hd : den lam lf w g = 0
    · simp [hd]
    · field_simp

theorem newton_smul (lam a : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) :
    newton lam lf w (fun i => a * g i) h l = a * newton lam lf w g h l := by
  unfold newton
  have : (fun i => w i * (a * g i)) = fun i => a * (w i * g i) := funext fun i => by ring
  rw [this, leafSum_smul]
  ring

end affine

/-- A tree grown on gradients multiplied by `a ≠ 0` has the same splits and
`a` times the leaf values. -/
theorem growTree_smul (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w g h : ι → K) {a : K}
    (ha : a ≠ 0) :
    growTree c test cands w (fun i => a * g i) h = (growTree c test cands w g h).scale a := by
  have hs : ∀ d pre, growSplits c test cands w (fun i => a * g i) d pre
      = growSplits c test cands w g d pre := by
    refine growSplits_congr c c test test cands w _ w g (fun pre s s' => ?_) (fun _ _ => rfl)
    unfold skey
    rw [key_smul _ _ ha, key_smul _ _ ha]
    exact mul_lt_mul_iff_right₀ (by positivity)
  unfold growTree OTree.scale
  rw [hs]
  congr 1
  unfold leafVals
  rw [List.map_map]
  refine List.map_congr_left fun l _ => ?_
  simp only [Function.comp, newton_smul]
  ring

/-- **Squared error: an affine change of the response.** Replacing `y` by
`a y + b` (`a ≠ 0`) and the starting values `F` by `a F + b` gives the same
splits in every tree and leaf values multiplied by `a`. -/
theorem boost_affine (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w y : ι → K) {a : K}
    (ha : a ≠ 0) (b : K) (m : ℕ) (F : ι → K) :
    boost c test cands w (fun i => a * y i + b) sqGrad sqHess m (fun i => a * F i + b)
      = (boost c test cands w y sqGrad sqHess m F).map (OTree.scale a) := by
  induction m generalizing F with
  | zero => rfl
  | succ m ih =>
    have hg : (fun i => sqGrad (a * F i + b) (a * y i + b)) = fun i => a * sqGrad (F i) (y i) :=
      funext fun i => by unfold sqGrad; ring
    have ht : growTree c test cands w (fun i => sqGrad (a * F i + b) (a * y i + b))
        (fun i => sqHess (a * F i + b) (a * y i + b))
        = (growTree c test cands w (fun i => sqGrad (F i) (y i))
            (fun i => sqHess (F i) (y i))).scale a := by
      rw [hg]; exact growTree_smul c test cands w _ _ ha
    unfold boost
    rw [ht]
    have hsp : ((growTree c test cands w (fun i => sqGrad (F i) (y i))
        (fun i => sqHess (F i) (y i))).scale a).splits
        = (growTree c test cands w (fun i => sqGrad (F i) (y i))
            (fun i => sqHess (F i) (y i))).splits := rfl
    rw [hsp]
    split_ifs with he
    · rfl
    · rw [List.map_cons]
      congr 1
      rw [← ih]
      congr 1
      funext i
      rw [OTree.eval_scale]
      ring

/-- The model after the affine change: `a` times the old model plus `b`, at
every row, training or new. -/
theorem predict_affine {ρ : Type*} (test : σ → ρ → Bool) (a b bias : K) (trees : List (OTree σ K))
    (x : ρ) :
    predict test (a * bias + b) (trees.map (OTree.scale a)) x = a * predict test bias trees x + b := by
  unfold predict
  have : ((trees.map (OTree.scale a)).map fun t => t.eval test x).sum
      = a * (trees.map fun t => t.eval test x).sum := by
    induction trees with
    | nil => simp
    | cons t ts ih =>
      simp only [List.map_cons, List.sum_cons, ih, OTree.eval_scale]
      ring
  rw [this]
  ring

section scale

variable {Λ : Type*} [DecidableEq Λ]

theorem step_weight_scale {k : K} (hk : k ≠ 0) (lam : K) (lf : ι → Λ) (w g : ι → K) (l : Λ) :
    step (k * lam) lf (fun i => k * w i) g l = step lam lf w g l := by
  unfold step
  have : (fun i => k * w i * g i) = fun i => k * (w i * g i) := funext fun i => by ring
  rw [this, leafSum_smul, leafSum_smul, ← mul_add, mul_div_mul_left _ _ hk]

theorem key_weight_scale (cosine : Bool) {k : K} (hk : k ≠ 0) (lam : K) (lf : ι → Λ) (w g : ι → K) :
    key cosine (k * lam) lf (fun i => k * w i) g = k * key cosine lam lf w g := by
  have hn : num (k * lam) lf (fun i => k * w i) g = k * num lam lf w g := by
    unfold num
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by rw [step_weight_scale hk]; ring
  have hd : den (k * lam) lf (fun i => k * w i) g = k * den lam lf w g := by
    unfold den
    rw [mul_sum]
    exact sum_congr rfl fun i _ => by rw [step_weight_scale hk]; ring
  unfold key cosKey
  rw [hn, hd]
  cases cosine
  · simp
  · simp only [↓reduceIte]
    by_cases h0 : den lam lf w g = 0
    · simp [h0]
    · field_simp

theorem newton_weight_scale {k : K} (hk : k ≠ 0) (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) :
    newton (k * lam) lf (fun i => k * w i) g h l = newton lam lf w g h l := by
  unfold newton
  have e1 : (fun i => k * w i * g i) = fun i => k * (w i * g i) := funext fun i => by ring
  have e2 : (fun i => k * w i * h i) = fun i => k * (w i * h i) := funext fun i => by ring
  rw [e1, e2, leafSum_smul, leafSum_smul, ← mul_add, mul_div_mul_left _ _ hk]

theorem divides_weight_scale {k : K} (hk : 0 < k) (lf : ι → Λ) (w : ι → K) (t : ι → Bool) :
    divides lf (fun i => k * w i) t = divides lf w t := by
  unfold divides
  simp only [mul_pos_iff_of_pos_left hk]

end scale

/-- The penalty follows the weights: `lamOf l2 (k w) = k * lamOf l2 w`. -/
theorem lamOf_scale (l2 k : K) (w : ι → K) : lamOf l2 (fun i => k * w i) = k * lamOf l2 w := by
  unfold lamOf
  rw [← mul_sum]
  ring

/-- **A common factor on the weights changes nothing**: with all weights
multiplied by `k > 0` (and with them the penalty, which the code takes as
`l2_leaf_reg` times the mean weight) the trees are the same. -/
theorem boost_weight_scale (c : Cfg K) (test : σ → ι → Bool) (cands : List σ) (w y : ι → K)
    (grad hess : K → K → K) {k : K} (hk : 0 < k) (m : ℕ) (F : ι → K) :
    boost ⟨c.eta, k * c.lam, c.depth, c.cosine⟩ test cands (fun i => k * w i) y grad hess m F
      = boost c test cands w y grad hess m F := by
  have ht : ∀ g h : ι → K, growTree ⟨c.eta, k * c.lam, c.depth, c.cosine⟩ test cands
      (fun i => k * w i) g h = growTree c test cands w g h := by
    intro g h
    have hs : ∀ d pre, growSplits ⟨c.eta, k * c.lam, c.depth, c.cosine⟩ test cands
        (fun i => k * w i) g d pre = growSplits c test cands w g d pre := by
      refine growSplits_congr _ c test test cands _ g w g (fun pre s s' => ?_) (fun pre s => ?_)
      · unfold skey
        simp only [key_weight_scale _ hk.ne']
        exact mul_lt_mul_iff_right₀ hk
      · exact divides_weight_scale hk _ _ _
    unfold growTree
    simp only [hs]
    congr 1
    unfold leafVals
    refine List.map_congr_left fun l _ => ?_
    simp only [newton_weight_scale hk.ne']
  induction m generalizing F with
  | zero => rfl
  | succ m ih =>
    unfold boost
    simp only [ht, ih]

section equiv

variable {ι' : Type*} [Fintype ι'] {Λ : Type*} [DecidableEq Λ]

theorem leafSum_comp_equiv (e : ι' ≃ ι) (lf : ι → Λ) (f : ι → K) (l : Λ) :
    leafSum (fun i => lf (e i)) (fun i => f (e i)) l = leafSum lf f l :=
  Equiv.sum_comp e fun i => if lf i = l then f i else 0

theorem step_comp_equiv (e : ι' ≃ ι) (lam : K) (lf : ι → Λ) (w g : ι → K) (l : Λ) :
    step lam (fun i => lf (e i)) (fun i => w (e i)) (fun i => g (e i)) l = step lam lf w g l := by
  unfold step
  rw [leafSum_comp_equiv e lf (fun i => w i * g i), leafSum_comp_equiv e lf w]

theorem key_comp_equiv (e : ι' ≃ ι) (cosine : Bool) (lam : K) (lf : ι → Λ) (w g : ι → K) :
    key cosine lam (fun i => lf (e i)) (fun i => w (e i)) (fun i => g (e i)) = key cosine lam lf w g := by
  have hn : num lam (fun i => lf (e i)) (fun i => w (e i)) (fun i => g (e i)) = num lam lf w g := by
    unfold num
    simp only [step_comp_equiv]
    exact Equiv.sum_comp e fun i => w i * g i * step lam lf w g (lf i)
  have hd : den lam (fun i => lf (e i)) (fun i => w (e i)) (fun i => g (e i)) = den lam lf w g := by
    unfold den
    simp only [step_comp_equiv]
    exact Equiv.sum_comp e fun i => w i * step lam lf w g (lf i) ^ 2
  unfold key cosKey
  rw [hn, hd]

theorem newton_comp_equiv (e : ι' ≃ ι) (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) :
    newton lam (fun i => lf (e i)) (fun i => w (e i)) (fun i => g (e i)) (fun i => h (e i)) l
      = newton lam lf w g h l := by
  unfold newton
  rw [leafSum_comp_equiv e lf (fun i => w i * g i), leafSum_comp_equiv e lf (fun i => w i * h i)]

theorem divides_comp_equiv (e : ι' ≃ ι) (lf : ι → Λ) (w : ι → K) (t : ι → Bool) :
    divides (fun i => lf (e i)) (fun i => w (e i)) (fun i => t (e i)) = divides lf w t := by
  unfold divides
  refine decide_eq_decide.mpr ⟨?_, ?_⟩
  · rintro ⟨i, i', h⟩; exact ⟨e i, e i', h⟩
  · rintro ⟨i, i', h⟩; exact ⟨e.symm i, e.symm i', by simpa using h⟩

end equiv

/-- A tree does not depend on the order of the rows. -/
theorem growTree_comp_equiv {ι' : Type*} [Fintype ι'] (e : ι' ≃ ι) (c : Cfg K) (test : σ → ι → Bool)
    (cands : List σ) (w g h : ι → K) :
    growTree c (fun s i => test s (e i)) cands (fun i => w (e i)) (fun i => g (e i))
      (fun i => h (e i)) = growTree c test cands w g h := by
  have hs : ∀ d pre, growSplits c (fun s i => test s (e i)) cands (fun i => w (e i))
      (fun i => g (e i)) d pre = growSplits c test cands w g d pre := by
    refine growSplits_congr c c _ test cands _ _ w g (fun pre s s' => ?_) (fun pre s => ?_)
    · unfold skey
      rw [show bitsOf (fun s i => test s (e i)) (pre ++ [s]) = fun i => bitsOf test (pre ++ [s]) (e i)
          from rfl,
        show bitsOf (fun s i => test s (e i)) (pre ++ [s']) = fun i => bitsOf test (pre ++ [s']) (e i)
          from rfl, key_comp_equiv, key_comp_equiv]
    · exact divides_comp_equiv e (bitsOf test pre) w (test s)
  unfold growTree
  simp only [hs]
  congr 1
  unfold leafVals
  refine List.map_congr_left fun l _ => ?_
  rw [show leafAt (fun s i => test s (e i)) (growSplits c test cands w g c.depth [])
      = fun i => leafAt test (growSplits c test cands w g c.depth []) (e i) from rfl,
    newton_comp_equiv]

/-- **The order of the rows does not matter**: the fit of the rows in another
order (predictors, weights, responses and starting values moved together) has
the same trees. -/
theorem boost_comp_equiv {ι' : Type*} [Fintype ι'] (e : ι' ≃ ι) (c : Cfg K) (test : σ → ι → Bool)
    (cands : List σ) (w y : ι → K) (grad hess : K → K → K) (m : ℕ) (F : ι → K) :
    boost c (fun s i => test s (e i)) cands (fun i => w (e i)) (fun i => y (e i)) grad hess m
      (fun i => F (e i)) = boost c test cands w y grad hess m F := by
  induction m generalizing F with
  | zero => rfl
  | succ m ih =>
    unfold boost
    rw [growTree_comp_equiv e c test cands w (fun i => grad (F i) (y i)) (fun i => hess (F i) (y i))]
    split_ifs with he
    · rfl
    · congr 1
      exact ih fun i => F i + (growTree c test cands w (fun i => grad (F i) (y i))
        (fun i => hess (F i) (y i))).eval test i

/-- **Candidates that repeat earlier candidates change nothing**: if every
candidate in `dups` has the same test on the training rows as some candidate
in `cands`, the fit with candidates `cands ++ dups` is the fit with `cands`.
A copy of a numeric column placed after the original is such a set. -/
theorem boost_append_dup (c : Cfg K) (test : σ → ι → Bool) (cands dups : List σ) (w y : ι → K)
    (grad hess : K → K → K) (hd : ∀ s ∈ dups, ∃ s' ∈ cands, test s' = test s) (m : ℕ) (F : ι → K) :
    boost c test (cands ++ dups) w y grad hess m F = boost c test cands w y grad hess m F := by
  have hc : ∀ (g : ι → K) pre, chooseSplit c test (cands ++ dups) w g pre
      = chooseSplit c test cands w g pre := by
    intro g pre
    refine firstBest_append_dup _ _ cands dups fun s hs => ?_
    obtain ⟨s', hs', ht⟩ := hd s hs
    refine ⟨s', hs', ?_, ?_⟩
    · unfold sdiv; rw [ht]
    · unfold skey bitsOf
      simp only [List.map_append, List.map_cons, List.map_nil, ht]
  have hs : ∀ (g : ι → K) d pre, growSplits c test (cands ++ dups) w g d pre
      = growSplits c test cands w g d pre := by
    intro g d
    induction d with
    | zero => intro pre; rfl
    | succ d ih =>
      intro pre
      unfold growSplits
      rw [hc]
      cases chooseSplit c test cands w g pre with
      | none => rfl
      | some s => exact ih _
  have ht : ∀ g h : ι → K, growTree c test (cands ++ dups) w g h = growTree c test cands w g h := by
    intro g h
    unfold growTree
    simp only [hs]
  induction m generalizing F with
  | zero => rfl
  | succ m ih =>
    unfold boost
    simp only [ht, ih]

end grow

end RR.Boost
