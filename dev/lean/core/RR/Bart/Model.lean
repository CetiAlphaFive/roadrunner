import RR.Cart.Tree
import RR.Boost.Basic
import RR.Bart.Leaf
import RR.Bart.Scale

/-!
# BART: the sum of trees and the state of the sampler

* **Bins and rules.** A predictor is binned beforehand: the bin of a value is
  the number of cut points strictly below it (`RR.Boost.binOf`, `.bart_bin`).
  A rule `(v, c)` sends a row left when its bin of predictor `v` is at most
  `c` (`goesLeft`), which is `x ≤ cut c` (`goesLeft_iff`). Rows are functions
  `ℕ → ℕ` from predictor to bin here.
* **A tree** is `RR.Cart.Tree` with a rule at every internal node and a value
  at every leaf (`BTree`); **a draw** is a list of trees and its value at a row
  is the sum of the leaf values the row reaches (`forestFit`), mapped back to
  the response by `fromScaled` (gaussian) or to a probability by the normal
  distribution function (binomial; not in the Lean).
* **Backfitting.** The sampler keeps the residual `e = y - (sum of all
  trees)`. The partial residual of tree `j`, `y - (sum of the other trees)`,
  is `e + (value of tree j)` (`partialResid_eq`), so the residual sum a leaf of
  tree `j` needs is the leaf's sum of `w e` plus its value times its weight
  (`leafSr_eq`, the lambda `leaf_sr` in src/bart.cpp). When tree `j` gets new
  leaf values the residual of a row changes by (old value) - (new value)
  (`resid_update`, the pending update `d2`).
* **Invariants** of the state: `MinLeafOK` (every leaf holds at least
  `min.leaf` rows), `StatsOK` (the cached count and weight of a leaf are the
  sums over its rows) and `ResidOK` (the cached residual is `y` minus the sum
  of the trees). `sum_fit_eq_leaves` writes a weighted sum of a tree's values
  over the rows as a sum over its leaves.
* **Probit.** `latent_sign`: the latent variable drawn for a row with `y = 1`
  is above `-offset` and the one for `y = 0` is below.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset RR.Cart

/-- A rule: predictor and cut (both numbered from 0). -/
abbrev Rule := ℕ × ℕ

/-- A tree of the sampler: rules at the internal nodes, values at the leaves. -/
abbrev BTree (V : Type*) := Tree Rule V

/-- A row (its bins by predictor) goes left when its bin is at most the cut. -/
def goesLeft (ρ : Rule) (x : ℕ → ℕ) : Bool := decide (x ρ.1 ≤ ρ.2)

section field

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [DecidableEq ι]

/-- **A rule on bins is a rule on values**: with increasing cut points,
"bin ≤ c" is "x ≤ cut c". -/
theorem goesLeft_iff {m : ℕ} {cuts : Fin m → K} (hb : Monotone cuts) (x : K) (c : Fin m) :
    RR.Boost.binOf cuts x ≤ c ↔ x ≤ cuts c := by
  rw [← not_lt, RR.Boost.lt_binOf_iff hb, not_lt]

/-- Value of a tree at a row. -/
def treeFit (t : BTree K) (x : ℕ → ℕ) : K := t.predict goesLeft x

/-- Value of a draw (a list of trees) at a row, on the sampler's scale. -/
def forestFit (ts : List (BTree K)) (x : ℕ → ℕ) : K := (ts.map fun t => treeFit t x).sum

/-- A posterior draw of the regression function at a row (gaussian):
`shift + scale * (sum of the leaf values)`. -/
def respDraw (shift scale : K) (ts : List (BTree K)) (x : ℕ → ℕ) : K :=
  fromScaled shift scale (forestFit ts x)

/-- The point prediction: the mean of the draws. -/
def postMean (shift scale : K) (draws : List (List (BTree K))) (x : ℕ → ℕ) : K :=
  (draws.map fun ts => respDraw shift scale ts x).sum / draws.length

theorem forestFit_cons (t : BTree K) (ts : List (BTree K)) (x : ℕ → ℕ) :
    forestFit (t :: ts) x = treeFit t x + forestFit ts x := by
  simp [forestFit]

theorem forestFit_append (ts us : List (BTree K)) (x : ℕ → ℕ) :
    forestFit (ts ++ us) x = forestFit ts x + forestFit us x := by
  simp [forestFit]

/-- The order of the trees in a draw does not matter. -/
theorem forestFit_perm {ts us : List (BTree K)} (h : ts.Perm us) (x : ℕ → ℕ) :
    forestFit ts x = forestFit us x := (h.map _).sum_eq

/-- A draw depends on a row only through the outcomes of the rules. -/
theorem treeFit_congr (t : BTree K) {x x' : ℕ → ℕ}
    (h : ∀ ρ, goesLeft ρ x = goesLeft ρ x') : treeFit t x = treeFit t x' := by
  unfold treeFit
  induction t with
  | leaf v => rfl
  | node ρ l r hl hr => simp only [Tree.predict, h ρ, hl, hr]

/-- **A weighted sum of a tree's values over the rows is a sum over its
leaves** of (value) x (weight of the leaf). -/
theorem sum_fit_eq_leaves (t : BTree K) (x : ι → ℕ → ℕ) (w : ι → K) (s : Finset ι) :
    ∑ i ∈ s, w i * treeFit t (x i) = t.leafSum goesLeft x (fun s' mu => sw w s' * mu) s := by
  unfold treeFit
  rw [Tree.sum_predict_eq_leafSum goesLeft t x s (fun i v => w i * v)]
  congr 1
  funext s' mu
  unfold sw
  rw [sum_mul]

/-! ### Residuals -/

variable {τ : Type*} [DecidableEq τ]

/-- The residual the sampler keeps: `y` minus the sum of all trees. `g t i` is
the value of tree `t` at row `i`. -/
def resid (y : ι → K) (g : τ → ι → K) (T : Finset τ) (i : ι) : K := y i - ∑ t ∈ T, g t i

/-- The partial residual of tree `j`: `y` minus the sum of the other trees. -/
def partialResid (y : ι → K) (g : τ → ι → K) (T : Finset τ) (j : τ) (i : ι) : K :=
  y i - ∑ t ∈ T.erase j, g t i

/-- The partial residual is the residual plus the tree's own value. -/
theorem partialResid_eq (y : ι → K) (g : τ → ι → K) {T : Finset τ} {j : τ} (hj : j ∈ T)
    (i : ι) : partialResid y g T j i = resid y g T i + g j i := by
  unfold partialResid resid
  rw [← add_sum_erase T (fun t => g t i) hj]
  ring

/-- **The residual sum of a leaf, as the code computes it**: the leaf's sum
of `w e` plus (its value) x (its weight) is the weighted sum of the partial
residuals of its rows. -/
theorem leafSr_eq (y w : ι → K) (g : τ → ι → K) {T : Finset τ} {j : τ} (hj : j ∈ T)
    (s : Finset ι) (mu : K) (hmu : ∀ i ∈ s, g j i = mu) :
    sr w (resid y g T) s + mu * sw w s = sr w (partialResid y g T j) s := by
  unfold sr sw
  rw [mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun i hi => ?_
  rw [partialResid_eq y g hj, hmu i hi]
  ring

/-- **The residual update**: when tree `j` changes from `g j` to `g'`, the
residual of a row changes by (old value) - (new value). -/
theorem resid_update (y : ι → K) (g : τ → ι → K) {T : Finset τ} {j : τ} (hj : j ∈ T)
    (g' : ι → K) (i : ι) :
    resid y (Function.update g j g') T i = resid y g T i + (g j i - g' i) := by
  unfold resid
  rw [← add_sum_erase T (fun t => g t i) hj,
    ← add_sum_erase T (fun t => Function.update g j g' t i) hj]
  have : ∑ t ∈ T.erase j, Function.update g j g' t i = ∑ t ∈ T.erase j, g t i :=
    sum_congr rfl fun t ht => by rw [Function.update_of_ne (ne_of_mem_erase ht)]
  rw [this, Function.update_self]
  ring

/-- The partial residual of tree `j` does not depend on tree `j`: the leaf
values of a tree are drawn given the other trees only. -/
theorem partialResid_update (y : ι → K) (g : τ → ι → K) (T : Finset τ) (j : τ)
    (g' : ι → K) (i : ι) :
    partialResid y (Function.update g j g') T j i = partialResid y g T j i := by
  unfold partialResid
  congr 1
  exact sum_congr rfl fun t ht => by rw [Function.update_of_ne (ne_of_mem_erase ht)]

/-! ### Invariants of the state -/

/-- Every leaf of the tree holds at least `minLeaf` of the rows `s`. -/
def MinLeafOK (minLeaf : ℕ) (t : BTree K) (x : ι → ℕ → ℕ) (s : Finset ι) : Prop :=
  ∀ π ∈ t.leafPaths, minLeaf ≤ (Tree.cell goesLeft t x s π).card

/-- The cached row count `cnt` and weight `csw` of every leaf (by its path)
are the sums over the rows routed to it. -/
def StatsOK (t : BTree K) (x : ι → ℕ → ℕ) (w : ι → K) (s : Finset ι)
    (cnt : List Bool → ℕ) (csw : List Bool → K) : Prop :=
  ∀ π ∈ t.leafPaths,
    cnt π = (Tree.cell goesLeft t x s π).card ∧ csw π = sw w (Tree.cell goesLeft t x s π)

/-- The cached residual is the response minus the sum of the trees. -/
def ResidOK (y : ι → K) (x : ι → ℕ → ℕ) (ts : List (BTree K)) (e : ι → K) : Prop :=
  ∀ i, e i = y i - forestFit ts (x i)

/-- The leaf sizes add up to the number of rows. -/
theorem sum_card_leaves (t : BTree K) (x : ι → ℕ → ℕ) (s : Finset ι) :
    ∑ π ∈ t.leafPaths.toFinset, (Tree.cell goesLeft t x s π).card = s.card :=
  Tree.sum_card_cell goesLeft t x s

/-- With `min.leaf ≥ 1` a tree has at most `n / min.leaf` leaves. -/
theorem numLeaves_le_of_minLeafOK {minLeaf : ℕ} {t : BTree K} {x : ι → ℕ → ℕ}
    {s : Finset ι} (h : MinLeafOK minLeaf t x s) : t.numLeaves * minLeaf ≤ s.card := by
  rw [← sum_card_leaves t x s, ← Tree.length_leafPaths,
    ← List.toFinset_card_of_nodup (Tree.leafPaths_nodup t), ← smul_eq_mul, ← sum_const]
  exact sum_le_sum fun π hπ => h π (List.mem_toFinset.1 hπ)

end field

/-! ### Probit: the latent variable -/

/-- `bart_draw_latent`: with `f` the current fit, `b = -offset` and `t` a
standard normal draw conditioned to be above `b - f` (for `y = 1`) or above
`f - b` (for `y = 0`), the new latent value is `f + t`, respectively `f - t`. -/
def latent {K : Type*} [Field K] (y1 : Bool) (f t : K) : K := if y1 then f + t else f - t

/-- **Sign consistency**: the latent variable is above `b = -offset` exactly
for the rows with `y = 1`, given that the truncated draw `t` is above its
bound. -/
theorem latent_sign {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (y1 : Bool) (f b t : K) (ht : (if y1 then b - f else f - b) < t) :
    (b < latent y1 f t ↔ y1 = true) := by
  unfold latent
  cases y1 <;> simp at ht ⊢ <;> linarith

end RR.Bart
