# `cart()` in Lean

A formal specification of the classification tree `cart()` grows and prunes
(R/cart.R, src/cart.cpp), in `RR/Cart/` (namespace `RR.Cart`), together with
the general tree definitions later tree learners can reuse. Predictor values
live in an arbitrary linearly ordered field; scores, risks and complexities
are exact rational numbers, as the code compares them in integer arithmetic.

## The problem, as the code poses it

`cart()` is a classification tree only: there is no regression tree, no
observation weights, no entropy criterion and no cross-validation in the
code. It follows `rpart(method = "class")` with Gini splits, priors equal to
the class frequencies and unit losses.

* A node holds a set of rows. Its predicted class is the first class (in
  level order) with the largest count; its risk is the number of its rows
  outside that class.
* A node is not split when it has fewer than `minsplit` rows, fewer than
  `2 * minbucket` rows, is at depth `maxdepth` (root = 0), or its risk is zero
  or at most `alpha = cp * risk(root)`.
* Otherwise every numeric predictor is scanned in column order. The cut
  points of a predictor are the midpoints `(v + w) / 2` of adjacent distinct
  values `v < w` present in the node, in increasing order; rows with value
  `< cut` (equivalently `<= v`) are the low side. Cuts leaving fewer than
  `minbucket` rows on a side are skipped. The cut with the largest score
  `Σ k, nL k² / nL + Σ k, nR k² / nR` wins; **between equal scores the first
  one scanned wins** (earlier column, then smaller cut). Scores are compared
  exactly.
* If there is no admissible cut, or the Gini improvement of the winner is not
  positive, the node is a leaf.
* The low side becomes the left child when its mean class index is strictly
  smaller than the high side's; otherwise (also when the two are equal) it
  becomes the right child.
* Pruning happens while the tree grows, by rpart's rule: after both children
  are finished, the node's complexity is the risk decrease per split of its
  subtree, where a child whose own complexity is smaller is counted as a leaf
  (repeated until nothing changes), and the node is collapsed unless the
  complexity is greater than `alpha`.
* A new point goes left at a node when "`x j < cut`" agrees with the node's
  direction; the prediction is the class proportions and majority class of
  the leaf it reaches.

## What is defined

General (`Tree.lean`, `Prune.lean`, `Impurity.lean`): reusable by other tree
learners.

| Lean | Meaning |
|---|---|
| `Tree S V` | binary tree: a split description `S` at each internal node, a value `V` at each leaf |
| `Tree.predict dec t x`, `Tree.route dec t x` | the leaf value a point reaches and the path to it; `dec s x = true` sends `x` left |
| `Tree.leafAt`, `Tree.leafPaths`, `Tree.InRegion`, `Tree.cell`, `Tree.leafSum` | the leaf at the end of a path, all root-to-leaf paths, the region of a leaf, the rows that reach a leaf, a sum over leaves |
| `Tree.numLeaves`, `numSplits`, `depth`, `leaves`, `mapS`, `mapV` | the usual counts and maps |
| `Tree.risk rl`, `Tree.own rn rl`, `Tree.cost rl a` | sum of leaf risks; the root's risk as a leaf; `R_a(T) = R(T) + a · leaves` |
| `Tree.IsPruning col t' t`, `Tree.rootLeaf` | `t'` is `t` with some internal nodes collapsed |
| `Tree.prune rn rl col a` | textbook cost-complexity pruning (the smallest minimiser of `R_a`) |
| `Tree.weakestLink` | `(R(root) - R(T)) / (leaves - 1)` |
| `Tree.Sub`, `LoopState`, `codeLoop`, `codeSub`, `codePrune` | the pruning `Engine::grow` does: `struct Sub`, the `while (changed)` loop, the collapse test |
| `wsum`, `wysum`, `wmean`, `sse`, `nodeSSE` | weighted regression leaf: total weight, mean, sum of squares (not used by `cart()`) |
| `tot`, `sq`, `gini`, `giniN`, `giniScore`, `giniImprove` | Gini quantities from class counts |

`cart()` itself (`Grow.lean`, `Fit.lean`):

| Lean | Meaning | In the package |
|---|---|---|
| `cnt y s k`, `sqCnt`, `maxCnt` | class counts of a node, their sum of squares and maximum | `counts`; `tot`, `sqt` in `grow` |
| `label y s`, `risk y s`, `prob y s` | predicted class, rows misclassified, class proportions | `yval`, `loss`, `prob` |
| `score y C D`, `improveAt y s C` | score of a split; Gini improvement | `make_score`; `improve` |
| `firstMax f l` | first element of a list with the largest `f` | `cmp_score(...) > 0` replaces the incumbent |
| `Params`, `stops` | `minsplit`, `minbucket`, `maxdepth`; the test at the top of `grow` | `control` |
| `thresholds X s j`, `numCands X s` | distinct values of a predictor in a node; the candidate cuts in scan order | `search_sorted`, the column loop in `grow` |
| `chosen gen y P s` | the admissible candidate with the first largest score | `best[bj]` |
| `candGoesLeft y s C`, `idxSum` | the direction rule | `cand_left`, `wc` |
| `Split`, `RowTree`, `growWith gen y P alpha d s` | the tree before pruning, with the rows of every node; `gen` lists the candidates | `Engine::grow` without its last part |
| `numDec`, `WellRouted` | the rule "`x j < cut` agrees with the direction"; children hold the rows the rule sends them | `PredictWorker` |
| `alphaOf`, `grown`, `pruneRows`, `fit X y P cp` | `cp * risk(root)`; the grown tree; the code's pruning; the returned tree | `cart_fit_cpp` |
| `nodeTable`, `predictRows`, `predictClass`, `predictProb` | the node table and the predictions | `fit$frame`, `predict.cart()` |
| `pruneOpt`, `treeRisk`, `treeCost` | textbook pruning and costs of a tree of rows, for comparison | |

## What is proved

Trees (`Tree.lean`)

| Theorem | Statement |
|---|---|
| `leafAt_route`, `route_mem_leafPaths` | the path a point takes ends at a leaf whose value is the prediction |
| `inRegion_iff`, `existsUnique_inRegion` | a point satisfies the conditions along a root-to-leaf path exactly when it takes that path: every point is in exactly one leaf |
| `cell_disjoint`, `biUnion_cell`, `sum_card_cell`, `sum_cell` | the leaves partition any set of rows |
| `sum_predict`, `sum_predict_eq_leafSum` | a total loss of the predictions is the sum over the leaves of the loss within each leaf |
| `numLeaves_eq`, `leafPaths_nodup`, `length_leafPaths` | leaves = splits + 1; the paths are distinct |

Split criteria (`Impurity.lean`)

| Theorem | Statement |
|---|---|
| `split_gain` | `a²/nL + b²/nR - (a+b)²/(nL+nR) = nL nR/(nL+nR) · (a/nL - b/nR)²` |
| `sse_eq`, `wmean_minimises` | the weighted mean minimises the weighted sum of squares of a leaf |
| `sse_decrease_scan`, `sse_decrease`, `sse_decrease_nonneg` | the decrease by a split in running-sums form and as `WL WR/(WL+WR) · (meanL - meanR)²`; never negative |
| `sse_affine`, `wmean_affine` | shifting and scaling the response |
| `giniN_eq`, `giniImprove_eq_score` | `n - Σ c k²/n` is `n` times the impurity; the improvement is the score minus a constant of the node |
| `giniImprove_eq`, `giniImprove_nonneg`, `giniImprove_eq_zero_iff` | improvement = `nL nR/n · Σ k, (pL k - pR k)²`; never negative; zero exactly when both sides have the same class proportions |
| `giniScore_lt_iff`, `giniImprove_pos_iff` | the division-free comparisons of `cmp_score` and of the positivity test in `grow` |
| `sq_update_add`, `sq_update_sub` | the running updates `sql += 2 cl[c] + 1`, `sqr -= 2 (tot[c] - cl[c]) - 1` |

Pruning (`Prune.lean`)

| Theorem | Statement |
|---|---|
| `prune_optimal`, `prune_smallest` | textbook pruning minimises `R_a` over all prunings and is a pruning of every other minimiser |
| `prune_nested` | for `a ≤ b`, `prune b t` is a pruning of `prune a t` |
| `weakestLink_le_iff` | `g ≤ a` exactly when collapsing to the root does not increase `R_a` |
| `codeLoop_fixed` | the two written-out passes are the fixed point of the code's loop |
| `codePrune_isPruning`, `codeSub_spec` | the code's result is a pruning; a kept node's complexity is the risk decrease per split of a real pruning of its subtree and exceeds `a` |
| `codePrune_cost_le` | the code's tree costs no more than the root alone |
| `codePrune_isPruning_prune` | **the code's tree is a pruning of the textbook minimiser**: it never keeps a split textbook pruning removes |
| `codePrune_of_own_le` | a node with risk at most `a` always ends a leaf, so not splitting it (the `risk <= alpha` rule) changes nothing |
| `codePrune_mapS` | the pruning ignores the split descriptions |

Growing and the fit (`Grow.lean`, `Fit.lean`)

| Theorem | Statement |
|---|---|
| `firstMax_mem`, `firstMax_max`, `firstMax_first` | the chosen candidate has the largest score and everything listed before it is strictly worse |
| `risk_le_miscount`, `miscount_label` | the majority class minimises the misclassified rows of a leaf; the minimum is `risk` |
| `risk_union`, `treeRisk_le` | a split never increases the risk; a tree has at most the risk of its root |
| `improveAt_eq_giniImprove`, `improveAt_nonneg` | the `improve` column is the Gini improvement of the counts |
| `thresholds_pairwise`, `mem_thresholds`, `mem_numCands` | the cut points are increasing and are the values present; "below the midpoint" and "at most the lower value" are the same rows of the node |
| `wellRouted_growWith_numCands`, `fit_wellRouted`, `mem_predict_of_wellRouted` | every node's children hold the rows its rule sends them; a training row is routed to the leaf that holds it |
| `training_errors`, `fit_training_errors` | the risk of the tree is the number of training rows its predictions misclassify |
| `fit_cost_le` | `R(fit) + alpha · splits ≤ R(root)` |
| `fit_isPruning`, `fit_isPruning_prune` | the fit is a pruning of the grown tree and of its textbook minimiser |
| `growWith_mapLab`, `numCands_strictMono`, `growWith_numCands_strictMono`, `fit_strictMono` | a strictly increasing transformation of each predictor changes only the cut values: same variables, same rows in every node, same directions |

Worked examples (`Golden.lean`, written by `golden/cart.py`): `exA` (12 rows,
two classes; three root splits tie and the first wins, `exA.root_tie`), `exB`
(16 rows, three classes, three predictors, `minbucket = 2`, `maxdepth = 3`)
and `exC` (8 rows). For each and for several `cp` the fitted tree (variables,
cuts, directions, rows of every node), its node table with exact Gini
improvements, and the predictions at new points are proved from the
definitions.

## Found while doing this

**`cart()` does not always return the minimiser of `R(T) + cp · R(root) ·
leaves`.** In `exC` at `cp = 3/16` the grown tree has 5 splits and no
training error against 3 errors at the root, so it lowers the risk by
`3/5 = 0.6` per split, more than `alpha = 9/16`; textbook pruning keeps all
of it (cost `27/8`). The code returns the root alone (cost `57/16`), because
a subtree that was counted as a leaf when a node's complexity was computed is
not counted again higher up, where it would have paid. `rpart` does exactly
the same on this data (its `cptable` reports `CP = 1/6` for the root where
the true value is `1/5`), so `cart()` agrees with `rpart` and with the rule
written in its documentation; only the sentence "a split survives only if its
subtree lowers the risk by more than `cp * R(root)` per split" is not exact.
Proved: `exC.code_not_optimal`; in general the code's tree is always a
pruning of the textbook one (`codePrune_isPruning_prune`).

## Not proved, only tested

`tests/testthat/test-lean-cart.R` checks these.

* That the C++ computes the definitions. The sorted scan with running sums,
  the in-place partition of the sorted columns and the node bookkeeping are
  not modelled; the tests require `cart()` to give the tree of an R copy of
  the Lean definitions (variables, cuts, directions, counts, improvements,
  leaf of every row, predictions) on random data with tied values, repeated
  rows and all controls.
* Row order does not matter, and doubling every row (with `minsplit` and
  `minbucket` doubled) doubles the counts and keeps the tree. The
  specification works on sets of rows, but no permutation theorem is stated.
* That nested values of `cp` give nested trees for the code's pruning (proved
  for textbook pruning, `prune_nested`). A random search over 3 000 small data
  sets found no counterexample; the test file does not check it.
* Floating point: `alpha = cp * risk(root)` and the complexities are doubles
  in the code and exact rationals here. The tests use dyadic `cp`. Scores are
  compared exactly by the code up to 2 000 000 rows; beyond that near-equal
  scores are treated as ties, which is not modelled.

## Out of scope

* Ordered and unordered factor predictors (the ordering of levels by class
  proportion with two classes, the Gray-code walk over subsets with more, a
  new point stopping at a node whose split does not cover its level).
  `growWith` takes the candidate list as an argument, so these can be added
  as further generators.
* Missing values (`na.action`), the formula interface, empty class levels,
  printing and `summary()`.
* Regression trees, observation weights, entropy, surrogate splits and
  cross-validation of `cp`: the code has none. The regression identities in
  `Impurity.lean` are for later learners.
* Threads and the equality of the parallel and serial paths.
* Statistical properties of the tree.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/cart.py     # regenerates RR/Cart/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
