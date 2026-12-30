import RR.Bart.Prior

/-!
# BART: the Metropolis-Hastings moves

One step of the sampler changes one tree by one of the moves below and
accepts the change with probability `min(1, a)`. The step leaves the target
(prior x marginal likelihood, `Setup.target`) invariant when
`a * target(T) * P(propose T' from T) = target(T') * P(propose T from T')`
(`detailed_balance`). This file states, for every move, the acceptance ratio
`a` **as src/bart.cpp computes it** and proves that equation for it, with the
target of RR/Bart/Prior.lean and the proposal probabilities the code uses.

Notation for a move at the node at the end of path `π` of the tree `t` in
which that node is a leaf: `B` the cuts available there, `d = π.length` its
depth, `R` its rows; `t'` is `t` with the leaf split by a rule. `nG` counts
the leaves that can be split, `nW` the parents of two leaves, `navail` the
predictors with a cut left in the node, `C(v)` the cuts of predictor `v`
there.

Classical proposals (`proposal = "uniform"`, `bart_mh_tree_uniform`)

* **grow**: a splittable leaf (uniform), a predictor (uniform among the
  available), a cut (uniform). Ratio `growRatio` with `W = splitW`
  (`grow_uniform_mh`).
* **prune**: a parent of two leaves (uniform). Ratio `pruneRatio`, the
  reciprocal (`growRatio_mul_pruneRatio`, `grow_prune_code`).
* **change**: a parent of two leaves gets a new rule drawn as in grow. Ratio
  `splitW(new) / splitW(old)` (`change_uniform_mh`).

Likelihood proposals (`proposal = "likelihood"`, `bart_mh_tree_scored`). Every
cut `c` of the chosen predictor `v` has the weight `cutW (v, c)`: `splitW`
when both children hold at least `min.leaf` rows and 0 otherwise; the cut is
drawn with probability `cutW / cutSum v`.

* **grow**: ratio `growRatio` with `W = cutSum v / C(v)`, the same for every
  cut that can be drawn (`grow_scored_mh`).
* **prune**: the reciprocal, with `cutSum` of the node's own predictor.
* **cut**: redraw the cut of a parent of two leaves in proportion to the
  weights; always accepted (`cut_gibbs`).
* **switch**: another predictor `v'` (uniform) and a cut drawn in proportion;
  ratio `(cutSum v' / C(v')) / (cutSum v / C(v))` (`switch_mh`).

In all of them the leaf at `π` must be splittable in `t`, `0 < q d < 1`, and
the marginal likelihoods are positive; a proposal with a child below
`min.leaf` rows is rejected by the code (classical) or has weight 0, so the
chain stays on trees whose leaves all hold `min.leaf` rows, and the target
is the one above restricted to those trees.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset RR.Cart

section algebra

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- **Acceptance ratio of a grow move**, as the code computes it (`exp(la)`):
`[p_prune / nW_new] / [p_fwd / nG] * odds(d) * W / m(leaf)`, where
`odds(d) = q d / (1 - q d)` and `W` is the weight of the proposed rule
(classical) or the average weight of the cuts of the predictor (likelihood
proposals). -/
def growRatio (pPrune pFwd nG nWnew qd W mP : K) : K :=
  pPrune / nWnew / pFwd * nG * (qd / (1 - qd)) * (W / mP)

/-- **Acceptance ratio of a prune move**, as the code computes it:
`[p_rev / nG_new] / [p_prune / nW] / odds(d) * m(merged leaf) / W`. -/
def pruneRatio (pRev pPrune nGnew nW qd W mP : K) : K :=
  pRev / nGnew / pPrune * nW * ((1 - qd) / qd) * (mP / W)

/-- **Grow and prune are reciprocal**: the ratio of the grow from `T` to `T'`
times the ratio of the prune from `T'` to `T` is one, when the two are
computed from the same counts and weights. -/
theorem growRatio_mul_pruneRatio {pPrune pFwd nG nW qd W mP : K} (h1 : pPrune ≠ 0)
    (h2 : pFwd ≠ 0) (h3 : nG ≠ 0) (h4 : nW ≠ 0) (h5 : qd ≠ 0) (h6 : 1 - qd ≠ 0) (h7 : W ≠ 0)
    (h8 : mP ≠ 0) :
    growRatio pPrune pFwd nG nW qd W mP * pruneRatio pFwd pPrune nG nW qd W mP = 1 := by
  unfold growRatio pruneRatio
  field_simp

theorem pruneRatio_eq_inv {pPrune pFwd nG nW qd W mP : K} (h1 : pPrune ≠ 0)
    (h2 : pFwd ≠ 0) (h3 : nG ≠ 0) (h4 : nW ≠ 0) (h5 : qd ≠ 0) (h6 : 1 - qd ≠ 0) (h7 : W ≠ 0)
    (h8 : mP ≠ 0) :
    pruneRatio pFwd pPrune nG nW qd W mP = 1 / growRatio pPrune pFwd nG nW qd W mP :=
  eq_one_div_of_mul_eq_one_right (growRatio_mul_pruneRatio h1 h2 h3 h4 h5 h6 h7 h8)

/-- **Detailed balance from the ratio.** If
`a * target(x) * P(x → y) = target(y) * P(y → x)` with `a > 0`, then
accepting `x → y` with probability `min(1, a)` and `y → x` with probability
`min(1, 1/a)` balances the two flows. -/
theorem detailed_balance {a px qxy py qyx : K} (ha : 0 < a) (h : a * (px * qxy) = py * qyx) :
    px * qxy * min 1 a = py * qyx * min 1 (1 / a) := by
  rcases le_total a 1 with h1 | h1
  · have : 1 ≤ 1 / a := by rw [le_div_iff₀ ha]; linarith
    rw [min_eq_right h1, min_eq_left this, ← h]
    ring
  · have : 1 / a ≤ 1 := by rw [div_le_iff₀ ha]; linarith
    rw [min_eq_left h1, min_eq_right this, ← h]
    field_simp

/-- The algebra of a grow: from the ratio of the targets (`hloc`) and the
way the rule is proposed (`hW`). -/
theorem grow_mh_alg {T T' qd rp W mP pPrune pFwd nG nW' Wc rpf : K}
    (hloc : T' * ((1 - qd) * mP) = T * (qd * rp * W)) (hW : Wc * rpf = rp * W)
    (h1 : 1 - qd ≠ 0) (hm : mP ≠ 0) (hf : pFwd ≠ 0) (hG : nG ≠ 0) (hN : nW' ≠ 0) :
    growRatio pPrune pFwd nG nW' qd Wc mP * (T * (pFwd * (1 / nG) * rpf))
      = T' * (pPrune * (1 / nW')) := by
  have hT : T' = T * (qd * rp * W) / ((1 - qd) * mP) :=
    eq_div_of_mul_eq (mul_ne_zero h1 hm) hloc
  have e : growRatio pPrune pFwd nG nW' qd Wc mP * (T * (pFwd * (1 / nG) * rpf))
      = pPrune / nW' * (qd / (1 - qd) / mP) * T * (Wc * rpf) := by
    unfold growRatio; field_simp
  rw [e, hW, hT]
  field_simp

/-- Acceptance ratio of the switch move:
`[S(v') / C(v')] / [S(v) / C(v)]`. -/
def switchRatio (S1 C1 S2 C2 : K) : K := (S2 / C2) / (S1 / C1)

/-- Acceptance ratio of the classical change move: the ratio of the weights
of the new and the old rule. -/
def changeRatio (W W' : K) : K := W' / W

/-- Probability of proposing a grow: 1 for a tree that is a single leaf
(`root_only`), `p_grow` otherwise. -/
def pFwd {V : Type*} (pGrow : K) (t : BTree V) : K := if numNog t = 0 then 1 else pGrow

end algebra

namespace Setup

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} {V : Type*} (S : Setup K ι)

/-- Both children of a rule hold at least `minLeaf` of the rows. -/
def SizeOK (minLeaf : ℕ) (s : Finset ι) (ρ : Rule) : Prop :=
  minLeaf ≤ (S.rowsL ρ s).card ∧ minLeaf ≤ (S.rowsR ρ s).card

instance (minLeaf : ℕ) (s : Finset ι) (ρ : Rule) : Decidable (S.SizeOK minLeaf s ρ) :=
  inferInstanceAs (Decidable (minLeaf ≤ (S.rowsL ρ s).card ∧ minLeaf ≤ (S.rowsR ρ s).card))

/-- **The weight of a cut** in the scored sampler (`BartCuts::score`):
`m(left) * m(right) * P(left stays a leaf) * P(right stays a leaf)`, or 0
when a child would hold fewer than `min.leaf` rows. -/
def cutW (minLeaf : ℕ) (b : Box) (d : ℕ) (s : Finset ι) (ρ : Rule) : K :=
  if S.SizeOK minLeaf s ρ then S.splitW b d s ρ else 0

/-- The sum of the weights of the cuts of predictor `v` in a node (`S(v)`;
`exp(logsum)`). -/
def cutSum (minLeaf : ℕ) (b : Box) (d : ℕ) (s : Finset ι) (v : ℕ) : K :=
  ∑ c ∈ Finset.Ico (b.lo v) (b.hi v), S.cutW minLeaf b d s (v, c)

/-- **The prior factor of the left child as the code computes it**
(`pf` in `BartCuts::score`, `gl` in the classical moves): the child cannot be
split when the depth limit is reached, or when the cut is the first of its
predictor and no other predictor is available. -/
theorem leafPrior_left {b : Box} {ρ : Rule} (hv : b.Valid S.p ρ) (d : ℕ) :
    S.leafPrior (b.left ρ) (d + 1)
      = if d + 1 < S.maxDepth then
          (if ρ.2 = b.lo ρ.1 then (if 1 < b.navail S.p then 1 - S.q (d + 1) else 1)
            else 1 - S.q (d + 1))
        else 1 := by
  have hpos := Box.navail_pos_of_valid hv
  have key : S.Growable (b.left ρ) (d + 1)
      ↔ (d + 1 < S.maxDepth ∧ (ρ.2 = b.lo ρ.1 → 1 < b.navail S.p)) := by
    unfold Growable
    rw [Box.navail_left hv]
    by_cases hc : ρ.2 = b.lo ρ.1
    · simp only [hc, ite_true, forall_true_left]
      constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨by omega, by omega⟩
    · simp only [hc, ite_false, Nat.sub_zero, false_imp_iff, and_true]
      exact ⟨fun hh => hh.2, fun hh => ⟨hpos, hh⟩⟩
  unfold leafPrior
  by_cases hd : d + 1 < S.maxDepth <;> by_cases hc : ρ.2 = b.lo ρ.1 <;>
    by_cases hn : 1 < b.navail S.p <;> simp [key, hd, hc, hn]

/-- The same for the right child: the last cut of the predictor uses it up. -/
theorem leafPrior_right {b : Box} {ρ : Rule} (hv : b.Valid S.p ρ) (d : ℕ) :
    S.leafPrior (b.right ρ) (d + 1)
      = if d + 1 < S.maxDepth then
          (if ρ.2 + 1 = b.hi ρ.1 then (if 1 < b.navail S.p then 1 - S.q (d + 1) else 1)
            else 1 - S.q (d + 1))
        else 1 := by
  have hpos := Box.navail_pos_of_valid hv
  have key : S.Growable (b.right ρ) (d + 1)
      ↔ (d + 1 < S.maxDepth ∧ (ρ.2 + 1 = b.hi ρ.1 → 1 < b.navail S.p)) := by
    unfold Growable
    rw [Box.navail_right hv]
    by_cases hc : ρ.2 + 1 = b.hi ρ.1
    · simp only [hc, ite_true, forall_true_left]
      constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨by omega, by omega⟩
    · simp only [hc, ite_false, Nat.sub_zero, false_imp_iff, and_true]
      exact ⟨fun hh => hh.2, fun hh => ⟨hpos, hh⟩⟩
  unfold leafPrior
  by_cases hd : d + 1 < S.maxDepth <;> by_cases hc : ρ.2 + 1 = b.hi ρ.1 <;>
    by_cases hn : 1 < b.navail S.p <;> simp [key, hd, hc, hn]

section moves

variable {t : BTree V} {π : List Bool} {v0 : V} (h : subAt t π = some (.leaf v0))
variable (ncut : ℕ → ℕ) (s0 : Finset ι)
variable {B : Box} (hB : B = boxAt t π (Box.root ncut))
variable {R : Finset ι} (hR : R = S.rowsAt t π s0)
variable (hg : S.Growable B π.length)
variable (hq1 : 1 - S.q π.length ≠ 0) (hm : S.m R ≠ 0)

include h hB hR hg hq1 hm

/-- The ratio of the targets of the tree with one more split and the tree,
in the form the moves use. -/
theorem target_split (ρ : Rule) (a c : V) :
    S.target ncut s0 (replaceAt t π (.node ρ (.leaf a) (.leaf c)))
        * ((1 - S.q π.length) * S.m R)
      = S.target ncut s0 t * (S.q π.length * S.rulePrior B ρ * S.splitW B π.length R ρ) := by
  have := S.target_grow h ncut s0 ρ a c
  rw [← hB, ← hR] at this
  rw [← this]
  unfold leafPrior
  simp only [hg, ite_true]

/-- **Classical grow.** With the code's ratio `a = growRatio .. splitW ..`,
`a * target(t) * P(propose t' from t) = target(t') * P(propose t from t')`:
the proposal picks the leaf among `nG`, the predictor and the cut from the
prior of a rule; the reverse proposal picks the new node among the `nW`
parents of two leaves of `t'`. -/
theorem grow_uniform_mh (pGrow pPrune : K) (hpf : pFwd pGrow t ≠ 0) (ρ : Rule) (a c : V) :
    growRatio pPrune (pFwd pGrow t) (S.numGrow t (Box.root ncut) 0)
        (numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c)))) (S.q π.length)
        (S.splitW B π.length R ρ) (S.m R)
      * (S.target ncut s0 t
          * (pFwd pGrow t * (1 / (S.numGrow t (Box.root ncut) 0 : K)) * S.rulePrior B ρ))
      = S.target ncut s0 (replaceAt t π (.node ρ (.leaf a) (.leaf c)))
          * (pPrune * (1 / (numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c))) : K))) := by
  have hG : (S.numGrow t (Box.root ncut) 0 : K) ≠ 0 := by
    have := S.numGrow_pos h (Box.root ncut) 0 (by rw [Nat.zero_add, ← hB]; exact hg)
    exact_mod_cast this.ne'
  have hN : (numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c))) : K) ≠ 0 := by
    have := numNog_pos_of_subAt (subAt_replaceAt h (.node ρ (.leaf a) (.leaf c)))
    exact_mod_cast this.ne'
  exact grow_mh_alg (S.target_split h ncut s0 hB hR hg hq1 hm ρ a c) (mul_comm _ _) hq1 hm hpf hG hN

/-- **Likelihood grow.** The cut `c` of predictor `v` is proposed with
probability `cutW / cutSum`, the predictor with probability `1 / navail`. The
code's ratio uses the average weight `cutSum / C(v)` and does not depend on
the cut drawn. It satisfies the same equation for every cut that can be
drawn (both children hold `min.leaf` rows). -/
theorem grow_scored_mh (pGrow pPrune : K) (hpf : pFwd pGrow t ≠ 0) (minLeaf : ℕ) (v c : ℕ)
    (hok : S.SizeOK minLeaf R (v, c)) (hsum : S.cutSum minLeaf B π.length R v ≠ 0)
    (hC : (B.ncuts v : K) ≠ 0) (hnav : (B.navail S.p : K) ≠ 0) (a a' : V) :
    growRatio pPrune (pFwd pGrow t) (S.numGrow t (Box.root ncut) 0)
        (numNog (replaceAt t π (.node (v, c) (.leaf a) (.leaf a')))) (S.q π.length)
        (S.cutSum minLeaf B π.length R v / (B.ncuts v : K)) (S.m R)
      * (S.target ncut s0 t
          * (pFwd pGrow t * (1 / (S.numGrow t (Box.root ncut) 0 : K))
              * (1 / (B.navail S.p : K)
                  * (S.cutW minLeaf B π.length R (v, c) / S.cutSum minLeaf B π.length R v))))
      = S.target ncut s0 (replaceAt t π (.node (v, c) (.leaf a) (.leaf a')))
          * (pPrune * (1 / (numNog (replaceAt t π (.node (v, c) (.leaf a) (.leaf a'))) : K))) := by
  have hG : (S.numGrow t (Box.root ncut) 0 : K) ≠ 0 := by
    have := S.numGrow_pos h (Box.root ncut) 0 (by rw [Nat.zero_add, ← hB]; exact hg)
    exact_mod_cast this.ne'
  have hN : (numNog (replaceAt t π (.node (v, c) (.leaf a) (.leaf a'))) : K) ≠ 0 := by
    have := numNog_pos_of_subAt (subAt_replaceAt h (.node (v, c) (.leaf a) (.leaf a')))
    exact_mod_cast this.ne'
  refine grow_mh_alg (S.target_split h ncut s0 hB hR hg hq1 hm (v, c) a a') ?_ hq1 hm hpf hG hN
  unfold cutW rulePrior
  simp only [hok, ite_true]
  field_simp

/-- **The cut move is a Gibbs step.** Among the trees that differ only in the
cut of the rule at `π` (same predictor), the target is proportional to the
weight of the cut. Drawing the new cut with probability `cutW / cutSum`,
whatever the current one, therefore leaves the target invariant, and the
code accepts it always. -/
theorem cut_gibbs (minLeaf : ℕ) (v c c' : ℕ) (hok : S.SizeOK minLeaf R (v, c))
    (hok' : S.SizeOK minLeaf R (v, c')) (a a' e e' : V) :
    S.target ncut s0 (replaceAt t π (.node (v, c) (.leaf a) (.leaf a')))
        * S.cutW minLeaf B π.length R (v, c')
      = S.target ncut s0 (replaceAt t π (.node (v, c') (.leaf e) (.leaf e')))
        * S.cutW minLeaf B π.length R (v, c) := by
  have h1 := S.target_split h ncut s0 hB hR hg hq1 hm (v, c) a a'
  have h2 := S.target_split h ncut s0 hB hR hg hq1 hm (v, c') e e'
  have hL : (1 - S.q π.length) * S.m R ≠ 0 := mul_ne_zero hq1 hm
  unfold cutW
  simp only [hok, hok', ite_true]
  apply mul_right_cancel₀ hL
  have hrp : S.rulePrior B (v, c) = S.rulePrior B (v, c') := rfl
  rw [hrp] at h1
  linear_combination (S.splitW B π.length R (v, c')) * h1 - (S.splitW B π.length R (v, c)) * h2

/-- **Switch.** From the rule `(v, c)` to `(v', c')`: the predictor `v'` is
drawn with probability `1 / navail` and the cut with probability
`cutW / cutSum v'`; the reverse proposal has the same form. The code's ratio
`[S(v') / C(v')] / [S(v) / C(v)]` satisfies the Metropolis-Hastings
equation. -/
theorem switch_mh (minLeaf : ℕ) (v c v' c' : ℕ) (hok : S.SizeOK minLeaf R (v, c))
    (hok' : S.SizeOK minLeaf R (v', c')) (hsum : S.cutSum minLeaf B π.length R v ≠ 0)
    (hsum' : S.cutSum minLeaf B π.length R v' ≠ 0) (hC : (B.ncuts v : K) ≠ 0)
    (hC' : (B.ncuts v' : K) ≠ 0) (hnav : (B.navail S.p : K) ≠ 0) (a a' e e' : V) :
    switchRatio (S.cutSum minLeaf B π.length R v) (B.ncuts v)
        (S.cutSum minLeaf B π.length R v') (B.ncuts v')
      * (S.target ncut s0 (replaceAt t π (.node (v, c) (.leaf a) (.leaf a')))
          * (1 / (B.navail S.p : K)
              * (S.cutW minLeaf B π.length R (v', c') / S.cutSum minLeaf B π.length R v')))
      = S.target ncut s0 (replaceAt t π (.node (v', c') (.leaf e) (.leaf e')))
          * (1 / (B.navail S.p : K)
              * (S.cutW minLeaf B π.length R (v, c) / S.cutSum minLeaf B π.length R v)) := by
  have h1 := S.target_split h ncut s0 hB hR hg hq1 hm (v, c) a a'
  have h2 := S.target_split h ncut s0 hB hR hg hq1 hm (v', c') e e'
  have hL : (1 - S.q π.length) * S.m R ≠ 0 := mul_ne_zero hq1 hm
  rw [eq_div_of_mul_eq hL h1, eq_div_of_mul_eq hL h2]
  unfold cutW switchRatio rulePrior
  simp only [hok, hok', ite_true]
  field_simp

/-- **Classical change.** The new rule is drawn from the prior of a rule;
the code's ratio is the ratio of the weights of the new and the old rule
(`splitW`: the marginal likelihoods of the children times the prior that
they stay leaves). -/
theorem change_uniform_mh (ρ ρ' : Rule) (hW : S.splitW B π.length R ρ ≠ 0) (a a' e e' : V) :
    changeRatio (S.splitW B π.length R ρ) (S.splitW B π.length R ρ')
      * (S.target ncut s0 (replaceAt t π (.node ρ (.leaf a) (.leaf a'))) * S.rulePrior B ρ')
      = S.target ncut s0 (replaceAt t π (.node ρ' (.leaf e) (.leaf e'))) * S.rulePrior B ρ := by
  have h1 := S.target_split h ncut s0 hB hR hg hq1 hm ρ a a'
  have h2 := S.target_split h ncut s0 hB hR hg hq1 hm ρ' e e'
  have hL : (1 - S.q π.length) * S.m R ≠ 0 := mul_ne_zero hq1 hm
  rw [eq_div_of_mul_eq hL h1, eq_div_of_mul_eq hL h2]
  unfold changeRatio
  field_simp

omit hR hq1 hm in
/-- **Grow and prune are reciprocal, with the counts as the code computes
them.** The grow from `t` uses `nG` of `t` and `nW_new = nW + 1 - [the leaf's
parent is a parent of two leaves]`; the prune of the new node of `t'` uses
`nW` of `t'`, `nG_new = nG - [left can be split] - [right can be split] + 1`
and `p_rev = 1` when the node is the root. For the same weight `W` and
marginal likelihood `mP` of the node the two ratios multiply to one. -/
theorem grow_prune_code (pGrow pPrune : K) (hpg : pGrow ≠ 0) (hpp : pPrune ≠ 0) (ρ : Rule)
    (a c : V) {W mP : K} (hW : W ≠ 0) (hmP : mP ≠ 0) (hq0 : S.q π.length ≠ 0)
    (hq1' : 1 - S.q π.length ≠ 0) :
    growRatio pPrune (pFwd pGrow t) (S.numGrow t (Box.root ncut) 0)
        ((numNog t + 1 - (if parentNog t π then 1 else 0) : ℕ) : K) (S.q π.length) W mP
      * pruneRatio (if π = [] then 1 else pGrow) pPrune
          ((S.numGrow (replaceAt t π (.node ρ (.leaf a) (.leaf c))) (Box.root ncut) 0
              - (if S.Growable (B.left ρ) (π.length + 1) then 1 else 0)
              - (if S.Growable (B.right ρ) (π.length + 1) then 1 else 0) + 1 : ℕ) : K)
          (numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c)))) (S.q π.length) W mP
      = 1 := by
  have hg' : S.Growable (boxAt t π (Box.root ncut)) (0 + π.length) := by
    rw [Nat.zero_add, ← hB]; exact hg
  have e1 := S.numGrow_grow h ρ a c (Box.root ncut) 0 hg'
  rw [Nat.zero_add, ← hB] at e1
  have e2 := numNog_grow h ρ a c
  have e3 : numNog t + 1 - (if parentNog t π then 1 else 0)
      = numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c))) := by omega
  have e4 : pFwd pGrow t = if π = [] then 1 else pGrow := by
    unfold pFwd
    simp only [numNog_eq_zero_iff_nil h]
  rw [← e1, e3, e4]
  have hG : (S.numGrow t (Box.root ncut) 0 : K) ≠ 0 := by
    have := S.numGrow_pos h (Box.root ncut) 0 hg'
    exact_mod_cast this.ne'
  have hN : (numNog (replaceAt t π (.node ρ (.leaf a) (.leaf c))) : K) ≠ 0 := by
    have := numNog_pos_of_subAt (subAt_replaceAt h (.node ρ (.leaf a) (.leaf c)))
    exact_mod_cast this.ne'
  have hf : (if π = [] then (1 : K) else pGrow) ≠ 0 := by split_ifs <;> simp [hpg]
  exact growRatio_mul_pruneRatio hpp hf hG hN hq0 hq1' hW hmP

omit hB hR hg hq1 hm in
/-- The prune of the new node sees the node the grow saw: the same available
cuts and the same rows, which are the rows of its two leaves together. -/
theorem prune_sees_same_node [DecidableEq ι] (ρ : Rule) (a c : V) :
    boxAt (replaceAt t π (.node ρ (.leaf a) (.leaf c))) π (Box.root ncut)
        = boxAt t π (Box.root ncut)
      ∧ S.rowsAt (replaceAt t π (.node ρ (.leaf a) (.leaf c))) π s0 = S.rowsAt t π s0
      ∧ S.rowsL ρ (S.rowsAt t π s0) ∪ S.rowsR ρ (S.rowsAt t π s0) = S.rowsAt t π s0 :=
  ⟨boxAt_replaceAt h _ _, S.rowsAt_replaceAt h _ _, S.rowsL_union_rowsR _ _⟩

end moves

end Setup

end RR.Bart
