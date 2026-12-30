# `frf()` in Lean

A formal specification of the default random forests of `frf()` (R/frf.R,
R/frf_predict.R, R/frf_introspect.R; the engine in src/frf_grow.cpp,
src/frf_frf.cpp, src/frf/aggregate.h), in `RR/Frf/` (namespace `RR.Frf`):
regression, classification and probability forests on numeric predictors
without missing values, their predictions, forest weights, out-of-bag output
and impurity importance. It reuses the tree type, routing and leaf partition
of `RR/Cart/Tree.lean` and the split-gain identities of
`RR/Cart/Impurity.lean`.

`frf()` is a randomised learner. The specification is **deterministic given
the random draws**: the in-bag counts of every tree (how many times each row
was drawn) and the candidate predictors drawn at every node. One more thing
is random in the engine, the choice between exactly tied splits and between
tied classes, so a grown tree is specified by a **relation** (`IsGrown`,
`IsTree`: "a tree the engine may grow from these draws"), not by a function.
When nothing ties, one tree satisfies it. How the draws are generated is not
modelled. Predictor values, responses and criteria live in any linearly
ordered field, so everything runs on the rationals.

The engine sources are copied from the frf package and were only read.

## The method, as the code computes it

For one tree, with `c i` the in-bag count of row `i`:

* The root holds the rows with `c i > 0`. Every statistic of a node is a sum
  over its rows weighted by `c`; the size `N` of a node is its in-bag size.
* A node is a leaf when `N ≤ min.node.size`, when `max.depth` is given and
  the node is at that depth (root = 0), or when all its rows have the same
  response (regression: `ymin == ymax`; classification: one class).
  Defaults: `min.node.size` 5 (regression), 1 (classification), 10
  (probability); `min.bucket` 1; no depth limit.
* Otherwise `mtry` candidate predictors are drawn. For each, the distinct
  values among the rows of the node are scanned in increasing order; each
  pair of adjacent values `lo < hi` is the split "`x ≤ lo` left, the others
  right", admissible when both sides have in-bag size at least `min.bucket`.
* The criterion of a split is, for regression,
  `(Σ_L c (y - μ))² / N_L + (Σ_R c (y - μ))² / N_R` with `μ` the in-bag mean
  of the node, and for classification and probability forests
  `Σ_k L_k² / N_L + Σ_k R_k² / N_R - Σ_k N_k² / N` on in-bag class counts.
* With no admissible split the node is a leaf. Otherwise a split with the
  largest criterion is taken; **between ties the engine draws one at
  random**. A split is not required to improve the criterion: a decrease of
  zero is accepted.
* The stored split value is `lo + (hi - lo) / 2`; a row goes left when
  `x ≤ value`.
* A leaf predicts the in-bag mean (regression), a class with the largest
  in-bag count, drawn at random among several (classification), or the in-bag
  class proportions (probability forest).
* The forest predicts the mean of the tree predictions (regression), a class
  with the most tree votes, drawn at random among several (classification),
  or the mean of the leaf proportions and its largest class (probability).
* Out of bag, row `i` is predicted in the same way from the trees with
  `c i = 0` only. A row that every bag holds gets `NA` and is left out of the
  error. `prediction.error` is the mean squared error (regression), the
  share misclassified (classification) or the mean of `(1 - p(true))²`
  (probability) over the rows with an out-of-bag prediction; `probabilities`
  of a classification fit are the out-of-bag vote fractions.
* `importance = "impurity"`: the criteria of the splits on each predictor,
  added over the forest and divided by the number of trees.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `nb c s`, `wt c`, `Pure y s` | in-bag size of a set of rows; counts as weights; all responses equal | `N_`; `w_`; `pure` in `process` |
| `csum`, `regCrit c y L R` | centred in-bag sum; the regression criterion | `SL`, `SR`; `scan_sorted_reg` |
| `cnt c y s k`, `giniCrit c y L R`, `ind y k` | in-bag class counts; the classification criterion; class indicator | `Nk_`; `scan_sorted_cls` |
| `IsTop f k` | `k` has the largest count or vote | `make_leaf`, `vote_argmax` (random among ties) |
| `prop c y s` | in-bag class proportions | `lprob`, `forest$leaf_prob` |
| `Split` (`var`, `lo`, `hi`), `Split.value`, `dec` | a split; the stored value; "left when `x ≤ value`" | `Candidate`, `midpoint`, `forest$value`, the descent |
| `Params` | `min.node.size`, `min.bucket`, `max.depth` (0: none) | |
| `Task` | criterion, purity test, admissible leaf values | |
| `lowSide`, `highSide`, `Admissible`, `Stops`, `NoSplit`, `Adjacent` | the two sides of a split; the `min.bucket` rule; the stop test; no admissible candidate; `lo`, `hi` adjacent values of the node | `partition`; `NL >= mb && NR >= mb`; the top of `process`; `cands_.empty()` |
| `IsBest` | the stored split is on a candidate, admissible, and no admissible split of a candidate has a larger criterion | `consider`, the tied set |
| `IsGrown T X c P cand d t s`, `IsTree` | the tree is one the engine may grow on the rows `s` at depth `d` (`IsTree`: from the bag) | `TreeBuilder::process`, the stored forest |
| `regTask`, `clsTask`, `probTask`, `bag c` | the three kinds of forest; the rows of a bag | |
| `leafRows`, `leafW`, `forestW` | the bag rows in the leaf of a point; the weight of a training row in one tree and in the forest | `get_forest_weights()` |
| `forestPred`, `votes`, `forestProb` | the forest's prediction | `predict.frf()` |
| `oobTrees`, `oobPred`, `oobVotes`, `oobProb`, `oobRows` | out of bag | `fit$predictions`, `fit$probabilities` |
| `oobMSE`, `oobMis`, `oobProbErr` | the three `prediction.error` formulas | R/frf.R |
| `critList`, `decSum`, `impVar`, `forestImp` | the criteria of the splits of a tree; their sum; per predictor; over the forest | `treeInfo()$splitStat`; `variable.importance` |
| `Split.map` | the split found on transformed predictors | |

## What is proved

Criteria and leaves (`Criterion.lean`)

| Theorem | Statement |
|---|---|
| `regCrit_eq_decrease` | **the regression criterion is the decrease of the in-bag sum of squares**, `SSE(node) - SSE(L) - SSE(R)`, so the engine maximises the impurity decrease |
| `regCrit_raw`, `regCrit_eq_means`, `regCrit_nonneg` | it equals `S_L²/N_L + S_R²/N_R - S²/N` on uncentred sums and `N_L N_R / N · (mean_L - mean_R)²`; never negative |
| `giniCrit_eq_improve`, `giniCrit_nonneg` | the classification criterion is the decrease of `N · Gini`; never negative |
| `giniCrit_eq_sum_regCrit` | **the Gini criterion is the sum over the classes of the regression criterion of the class indicator**: a classification tree is a multi-response regression tree on the indicators |
| `regCrit_affine`, `giniCrit_relabel` | `a y + b` multiplies every criterion by `a²`; renaming classes changes none |
| `prop_eq_wmean`, `prop_nonneg`, `prop_le_one`, `sum_prop` | leaf proportions are in-bag means of the indicators, in `[0, 1]`, adding up to one |
| `isTop_miscount`, `isTop_unique` | a top class minimises the in-bag misclassified count of a leaf; with a strict maximum it is the only one |
| `sum_cnt`, `cnt_union`, `nb_union` | the counts add up as the scan assumes |

One tree (`Grow.lean`)

| Theorem | Statement |
|---|---|
| `Split.lo_le_value`, `Split.value_lt_hi`, `Adjacent.lowSide_value` | the midpoint lies in `[lo, hi)`, so it sends the same rows of the node left as `lo` |
| `IsBest.all_thresholds` | **the stored split is the best over every threshold**: any admissible split "`x j ≤ t`" of a candidate predictor at any `t` has a criterion at most the stored one (`lowSide_eq_at_row`: it is a split at a value of the node) |
| `IsGrown.leafOK_cell`, `IsGrown.cell_nonempty` | the leaf a point reaches carries the leaf value of the bag rows routed to it, and holds at least one |
| `IsGrown.transfer` | a tree stays a grown tree when the task is replaced by one that orders the splits in the same way and has the same purity test, the leaves being mapped |
| `IsGrown.strictMono`, `route_strictMono` | **strictly increasing transformations of the predictors**: the tree with the same predictors, the transformed `lo`, `hi` (so a new midpoint) and the same leaves is a grown tree of the transformed data; every row of the bag keeps its path |
| `IsGrown.decSum_eq`, `sum_impVar`, `IsGrown.impVar_nonneg` | the criteria of the splits add up to the impurity of the root minus that of the leaves; the importances of the predictors add up to that sum and are non-negative |

The forest (`Forest.lean`)

| Theorem | Statement |
|---|---|
| `IsTree.predict_reg`, `predict_cls`, `predict_prob` | a tree predicts the in-bag mean, a top class, the in-bag proportions of the leaf of the point |
| `forestPred_eq_weights`, `forestW_nonneg`, `sum_forestW` | **a regression forest is a weighted nearest-neighbour method**: `prediction(x) = Σ i, w i (x) · y i` with `w i (x)` the mean over the trees of `c i · 1[same leaf] / N(leaf)`; the weights are non-negative and add up to one |
| `forestPred_ge`, `forestPred_le` | predictions lie between the smallest and largest training response |
| `forestProb_eq_weights`, `forestProb_nonneg`, `sum_forestProb` | a probability forest is the same weighted average of the class indicators; its predictions are non-negative and add up to one |
| `sum_votes`, `sum_oobVotes` | every tree casts one vote, so vote fractions add up to one |
| `IsTree.of_oob_reg`, `of_oob_cls`, `of_oob_prob`, `leafW_oob`, `leafW_oobTrees` | **out-of-bag predictions are honest**: a tree whose bag does not hold a row is still a grown tree, with the same splits and leaves, when that row's response is changed, and the row has weight zero in it |
| `IsTree.affine`, `forestPred_affine` | for `a ≠ 0` the trees of `a y + b` are the trees of `y` with leaves `a v + b`; the forest prediction becomes `a · prediction + b` |
| `IsTree.relabel` | renaming the classes renames the leaves |
| `IsTree.strictMono`, `predict_strictMono` | under strictly increasing transformations of the predictors every row of a tree's bag keeps its prediction by that tree |
| `dec_map_affine`, `route_map_affine` | under increasing affine transformations every point, in the bag or not, keeps its path |
| `dec_map_not_invariant` | **a point outside the bag can change sides under a non-affine increasing transformation** (node values 0 and 2, point 3/2, `v ↦ v³`) |
| `IsTree.decSum_eq_sse`, `impVar_nonneg_reg`, `impVar_nonneg_cls` | regression: the criteria of a tree add up to the in-bag sum of squares of the root minus that of the leaves; impurity importance is non-negative |

Worked examples (`Golden.lean`, written by `golden/frf.py`), all with given
bags and `mtry = p`:

* `exR`: 8 rows, one regression tree on all rows, 6 leaves.
* `exF`: the same data, three trees with bags holding rows up to three times,
  `min.bucket = 2`, `max.depth = 2`; one row is in every bag.
* `exC`: 9 rows, 3 classes, three trees, grown as a classification forest and
  as a probability forest (the same splits).
* `exT`, `exX`: exact ties at the root; both trees are proved to be trees the
  engine may grow. In `exX` (exclusive or) the root split has criterion 0.

For each: the trees satisfy `IsTree`; the criteria of all splits; tree and
forest predictions at new points (some exactly on a split value); forest
weights; out-of-bag predictions, votes, probabilities and the three errors;
impurity importance.

## Found while doing this

Nothing wrong: the engine agrees with its documentation on every point
checked. Things worth knowing before changing it:

* **Out-of-bag and new-point predictions are not invariant to non-affine
  monotone transformations of a predictor**, because the stored threshold is
  the midpoint of two data values and a point that was not in the tree's bag
  can lie between them (`dec_map_not_invariant`; the test reproduces it with
  three rows: the out-of-bag prediction of the third row changes from 1 to 0
  when `x` is cubed). The partition of each tree's own bag, and so every
  leaf value, is invariant.
* **A split is made even when it does not improve the criterion.** On
  exclusive-or data every root split has decrease 0 and the engine still
  splits (`exX`); this is what lets a forest fit such data. `cart()` in this
  package requires a positive improvement.
* **Ties are broken at random, not by order.** Among tied splits and tied
  classes the engine draws from a stream keyed by the seed, the tree and the
  node, so two seeds can give different trees from the same bags (`exT`).
  In floating point "tied" means within `1e-12` (relative) of the best.
* A classification tree is the regression tree of the class indicators with
  the criteria added (`giniCrit_eq_sum_regCrit`); probability and
  classification forests have the same splits when their settings agree
  (only the default `min.node.size` differs).

## Not proved, only tested

`tests/testthat/test-lean-frf.R` checks these.

* **That the C++ computes the definitions.** The bags can be given
  (`inbag =`) or read back (`keep.inbag = TRUE`), the candidates of every
  node are in the fit's `.debug` record, and the stored forest is read from
  `fit$forest`. An R copy of `IsGrown` must accept every stored tree
  (regression, classification, probability; bootstrap and subsampling;
  `mtry < p`; tied predictor values; `min.node.size`, `min.bucket`,
  `max.depth`; the defaults), and the stored `splitStat` must be the
  criterion. R copies of the aggregation definitions must reproduce
  `predict()`, `predict.all`, `get_forest_weights()`, the out-of-bag
  predictions, probabilities and errors, `r.squared = 1 - error / var(y)` and
  the impurity importance. The sorted scans, the counting paths, the
  breadth-first node order and the pruning of hopeless candidates
  (`reg_cannot_win`) are not modelled.
* **Uniqueness**: that without ties exactly one tree satisfies `IsGrown`. The
  examples `exR`, `exF`, `exC` are required to come out the same for several
  seeds; for `exT` and `exX` both admissible trees must occur over 40 seeds.
* That the draws do not depend on the response (used by the tests of
  out-of-bag honesty, affine responses and class renaming with fixed bags and
  seed).
* In-bag counts act as repeated rows: a tree grown with counts equals the
  tree grown on the rows written out. The specification depends on the rows
  only through count-weighted sums, but no theorem is stated.
* Floating point. The criteria are doubles: candidates within `1e-12 · SS`
  (regression) or `1e-12 · N` (classification) of the best count as tied,
  and the midpoint has a guard (`m >= hi ? lo : m`) for adjacent doubles.
  Neither is modelled; the examples are exact in doubles.

## Out of scope

* The random number generator and the distribution of the draws (bootstrap,
  subsampling, class-wise sampling, `case.weights`, `mtry`).
* Missing values (`na.action = "na.learn"`, the stored direction of a
  missing value) and factor predictors (unordered partitions, ordered
  factors, `respect.unordered.factors`).
* `max.bins`, `splitrule = "extratrees"`, `"maxstat"`, `"beta"`,
  `"poisson"`, `"hellinger"`, `class.weights`, class-wise `min.node.size`
  and `min.bucket`, `alpha`, `imbalance.penalty`, `split.select.weights`,
  `always.split.variables`, regularization, `holdout`.
* Honest trees, `sample.weights`, clusters, little-bags variance, debiased
  error, tuning; `probability_frf()` and the other grf-style fitters;
  quantile and survival forests; local linear correction; boosting;
  `frf_many()`.
* Permutation and corrected impurity importance, `importance_pvalues()`.
* `deforest()`, `merge_forests()`, tree plots, the formula interface.
* Threads and the equality of results across thread counts.
* Statistical properties (consistency, the quality of the out-of-bag error).

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/frf.py     # regenerates RR/Frf/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
