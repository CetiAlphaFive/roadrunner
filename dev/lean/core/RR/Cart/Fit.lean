import RR.Cart.Grow

/-!
# `cart()`: the fitted tree and its predictions

`fit X y P cp` is the tree `cart(x, y, cp, minsplit, minbucket, maxdepth)`
returns for numeric predictors `X` and classes `y` (`cart_fit_cpp` in
src/cart.cpp): the tree grown by `growWith` on the candidates `numCands`, with
`alpha = cp * risk(root)`, pruned as it grows by `Tree.codePrune`.

* `fit_isPruning`, `fit_wellRouted`, `rootRows_fit`: the result is a pruning
  of the grown tree, holds all the rows, and every node's children hold the
  rows its rule sends left and right;
* `fit_training_errors`: its risk is the number of training rows it
  misclassifies;
* `fit_cost_le`: `R(fit) + alpha · (leaves - 1) ≤ R(root)`: every kept split
  pays for itself on average;
* `fit_isPruning_prune`: the result is a pruning of the textbook
  cost-complexity minimiser of the grown tree (it can be smaller);
* `fit_strictMono`: a strictly increasing transformation of each predictor
  changes only the cut values.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Cart

open Finset

variable {n p K : ℕ} {F F' ι σ : Type*} [DecidableEq ι]

/-- Risk of an internal node taken as a leaf, as a rational number. -/
def nodeRisk (y : ι → Fin K) (sp : Split σ ι) : ℚ := risk y sp.rows

/-- Risk of a leaf, as a rational number. -/
def leafRisk (y : ι → Fin K) (v : Finset ι) : ℚ := risk y v

/-- The scaled complexity parameter `alpha = cp * risk(root)`. -/
def alphaOf (y : Fin n → Fin K) (cp : ℚ) : ℚ := cp * risk y Finset.univ

/-- The pruning `cart()` applies to a grown tree. -/
def pruneRows (y : ι → Fin K) (a : ℚ) (t : RowTree σ ι) : RowTree σ ι :=
  Tree.codePrune (nodeRisk y) (leafRisk y) Split.rows a t

/-- Textbook cost-complexity pruning of a grown tree, for comparison. -/
def pruneOpt (y : ι → Fin K) (a : ℚ) (t : RowTree σ ι) : RowTree σ ι :=
  Tree.prune (nodeRisk y) (leafRisk y) Split.rows a t

/-- Cost complexity `R(T) + a · |leaves|` of a tree of rows. -/
def treeCost (y : ι → Fin K) (a : ℚ) (t : RowTree σ ι) : ℚ := t.cost (leafRisk y) a

/-- One row per node in depth-first order, as in `fit$frame`: the number of
rows, the number misclassified, the predicted class, and for an internal node
the Gini improvement of its split. -/
def nodeTable (y : ι → Fin K) : RowTree σ ι → List (ℕ × ℕ × Option (Fin K) × Option ℚ)
  | .leaf v => [(v.card, risk y v, label y v, none)]
  | .node sp l r =>
    (sp.rows.card, risk y sp.rows, label y sp.rows, some (improveAt y sp.rows (rootRows l))) ::
      (nodeTable y l ++ nodeTable y r)

/-- The pruning does not look at the split descriptions. -/
theorem pruneRows_mapLab {τ : Type*} (e : σ → τ) (y : ι → Fin K) (a : ℚ) (t : RowTree σ ι) :
    (pruneRows y a t).mapS (Split.mapLab e) = pruneRows y a (t.mapS (Split.mapLab e)) := by
  unfold pruneRows
  rw [Tree.codePrune_mapS]
  rfl

section Numeric

variable [Field F] [LinearOrder F]

/-- The grown tree before pruning. -/
def grown (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    RowTree (Fin p × F) (Fin n) :=
  growWith (numCands X) y P (alphaOf y cp) P.maxdepth Finset.univ

/-- **The tree `cart()` returns.** -/
def fit (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    RowTree (Fin p × F) (Fin n) :=
  pruneRows y (alphaOf y cp) (grown X y P cp)

/-- The leaf (its training rows) a new point is routed to. -/
def predictRows (t : RowTree (Fin p × F) (Fin n)) (x : Fin p → F) : Finset (Fin n) :=
  t.predict numDec x

/-- `predict(type = "class")`: the majority class of the leaf. -/
def predictClass (y : Fin n → Fin K) (t : RowTree (Fin p × F) (Fin n)) (x : Fin p → F) :
    Option (Fin K) :=
  label y (predictRows t x)

/-- `predict(type = "prob")`: the class proportions of the leaf. -/
def predictProb (y : Fin n → Fin K) (t : RowTree (Fin p × F) (Fin n)) (x : Fin p → F)
    (k : Fin K) : ℚ :=
  prob y (predictRows t x) k

theorem fit_isPruning (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    Tree.IsPruning Split.rows (fit X y P cp) (grown X y P cp) :=
  Tree.codePrune_isPruning _

/-- **The code never keeps a split that textbook pruning removes.** -/
theorem fit_isPruning_prune (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    Tree.IsPruning Split.rows (fit X y P cp) (pruneOpt y (alphaOf y cp) (grown X y P cp)) :=
  Tree.codePrune_isPruning_prune (rn := nodeRisk y) (rl := leafRisk y) (col := Split.rows)
    (fun _ => rfl) _

theorem rootRows_grown (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    rootRows (grown X y P cp) = Finset.univ :=
  rootRows_growWith _ _ _ _ _ _

variable [IsStrictOrderedRing F]

theorem fit_wellRouted (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    WellRouted numDec X (fit X y P cp) :=
  ((fit_isPruning X y P cp).wellRouted (wellRouted_growWith_numCands X y P _ _ _)).2

theorem rootRows_fit (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    rootRows (fit X y P cp) = Finset.univ := by
  rw [((fit_isPruning X y P cp).wellRouted (wellRouted_growWith_numCands X y P _ _ _)).1,
    rootRows_grown]

/-- **The risk of the fitted tree is its number of training errors.** -/
theorem fit_training_errors (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    ((Finset.univ.filter fun i => predictClass y (fit X y P cp) (X i) ≠ some (y i)).card : ℚ) =
      treeRisk y (fit X y P cp) := by
  have h := training_errors (fit_wellRouted X y P cp) y
  rw [rootRows_fit] at h
  exact h

/-- **Every kept split pays for itself on average**: the training errors of
the fitted tree plus `alpha` per split are at most the errors of the root. -/
theorem fit_cost_le (X : Fin n → Fin p → F) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    treeRisk y (fit X y P cp) + alphaOf y cp * (fit X y P cp).numSplits ≤
      risk y (Finset.univ : Finset (Fin n)) := by
  have h := Tree.codePrune_cost_le (rn := nodeRisk y) (rl := leafRisk y) (col := Split.rows)
    (a := alphaOf y cp) (fun _ => rfl) (grown X y P cp)
  have ho : (grown X y P cp).own (nodeRisk y) (leafRisk y) =
      risk y (Finset.univ : Finset (Fin n)) := by
    rw [← rootRows_grown X y P cp]
    cases grown X y P cp <;> rfl
  rw [ho] at h
  have e : (pruneRows y (alphaOf y cp) (grown X y P cp)).cost (leafRisk y) (alphaOf y cp) =
      treeRisk y (fit X y P cp) + alphaOf y cp * ((fit X y P cp).numSplits + 1) := by
    rw [Tree.cost, Tree.numLeaves_eq]; push_cast; rfl
  unfold pruneRows at e
  rw [e] at h
  linarith

variable [Field F'] [LinearOrder F'] [IsStrictOrderedRing F']

/-- **Monotone invariance of the fit.** After a strictly increasing
transformation of each predictor the fitted tree has the same split
variables, the same rows in every node and the same directions, so the same
fitted classes and probabilities for the training rows. -/
theorem fit_strictMono (X : Fin n → Fin p → F) (f : Fin p → F → F')
    (hf : ∀ j, StrictMono (f j)) (y : Fin n → Fin K) (P : Params) (cp : ℚ) :
    (fit (fun i j => f j (X i j)) y P cp).mapS (Split.mapLab Prod.fst) =
      (fit X y P cp).mapS (Split.mapLab Prod.fst) := by
  have h := growWith_numCands_strictMono X f hf y P (alphaOf y cp) P.maxdepth Finset.univ
  unfold fit grown
  rw [pruneRows_mapLab, pruneRows_mapLab, h]

end Numeric

end RR.Cart
