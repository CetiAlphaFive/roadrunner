# `boosted_trees()` in Lean

A formal specification of the gradient boosting learner `boosted_trees()`
(R/boosted_trees.R, src/boost.cpp, src/boost_kernels.h), in `RR/Boost/`
(namespace `RR.Boost`).

`boosted_trees()` is randomised by default: it samples rows for every tree,
adds noise to the split scores, and orders the rows by random permutations
for the target statistics. The specification covers **the fit in which
nothing is drawn**, and the tests tie the C++ to it under exactly these
settings:

    bootstrap_type = "No", random_strength = 0, rsm = 1, boosting_type = "Plain"

and, when a categorical predictor enters through target statistics,

    has_time = TRUE, max_ctr_complexity = 1

(the permutation is then the row order, and no combinations are built). With
numeric predictors and categorical predictors split by level only, the first
line is enough. Everything about scores, leaf values, borders, target
statistics and prediction below is what the code computes in every mode; what
the random modes add (which rows and candidates enter, the noise) is not
modelled. Predictor values, weights and responses live in any linearly
ordered field, so everything except the logistic loss and the square root of
the cosine score runs on exact rational numbers.

## The method, as the code computes it

* **Borders and bins.** A numeric predictor is cut by increasing borders. Its
  bin is the number of borders strictly below the value; a missing value is
  in bin 0. If the predictor has at most `border_count + 1` distinct values
  and none missing, the borders are all midpoints of neighbouring distinct
  values. (Otherwise they are chosen by greedy bisection, and a missing
  value adds one border below everything; this is tested, not in the Lean.)
* **A tree** has one split per level, shared by all nodes of the level. The
  leaf of a row is the number whose bit `k` is the outcome of split `k`. A
  numeric split is `bin > k` while the tree is grown and `x > border k` at
  prediction.
* **Gradients.** The code keeps the negative gradient: `g = y - F`, `h = 1`
  for squared error; `g = y - p`, `h = p (1 - p)`, `p = 1 / (1 + exp(-F))`
  for the logistic loss.
* **The penalty** is `lam = l2_leaf_reg * (mean weight)`.
* **Split score.** With `S` the sum of `w g` and `W` the sum of `w` in a
  leaf, and `a = S / (W + lam)`: `num = Σ S a` and `den = Σ W a²` over the
  leaves the candidate would give. `"L2"` maximises `num`; `"Cosine"` (the
  default) maximises `num / sqrt(den)`. The curvatures `h` are not used
  here, also for the logistic loss. A candidate counts only if it divides
  some leaf (rows of positive weight on both sides). The first candidate
  with the largest score wins: numeric predictors in column order, then
  one-level splits, then statistics; borders from the lowest. A tree stops
  early when no candidate divides a leaf; boosting stops when a tree has no
  split.
* **Leaf values**: one Newton step, `learning_rate * G / (H + lam)` with `G`
  the leaf's sum of `w g` and `H` its sum of `w h`. An empty leaf gets 0.
* **The model** starts from the weighted mean of `y` for squared error and
  from 0 for the logistic loss (not from the log-odds), and adds the trees.
* **Target statistics.** A row's class is its response (binary) or "above
  the median of `y`" (numeric; the plain median, weights ignored). While
  trees are grown the statistic of a row is
  `(countInClass + prior) / (totalCount + 1)` over the rows before it in the
  permutation with the same value, priors 0, 1/2, 1; at prediction the counts
  are over all training rows. The counter is `count / (largest count + 1)`
  over all training rows, in both places. A statistic `s` is used through
  `floor(15 s)`, and a split reads `bin > k`, that is `s ≥ (k + 1) / 15`.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `binOf`, `binOf?` | the bin of a value; of a possibly missing value | `bin_of` |
| `mids`, `midsL`, `IsMidBorders` | midpoint borders | `make_borders` (few distinct values) |
| `leafNo`, `OTree`, `OTree.leafOf`, `OTree.eval` | leaf number from the outcomes; a symmetric tree; its leaf and value at a row | `leaf \|= bit << level`; `tree_depth`, `splits`, `leaf_values` |
| `predict` | starting value plus the trees | `boost_predict_cpp`, `predict(type = "link")` |
| `NumSplit`, `NumSplit.above`, `NumSplit.binAbove`, `numCands` | a numeric split, its two forms, the candidates in order | `Split` type 0 |
| `leafSum`, `lamOf`, `step`, `num`, `den`, `cosKey`, `cosScore` | leaf sums, the penalty, `S/(W+lam)`, the two sums of a score, `num²/den`, `num/sqrt(den)` | `LevelWorker` (`cn`, `cd`, `pick`) |
| `obj` | penalised weighted squared error of the gradients for given leaf values | |
| `newton`, `model` | `G/(H+lam)`; the second-order model of the loss in a leaf | `sg[l] / (sh[l] + lambda)` |
| `logGrad`, `logHess`, `logLoss` | gradient, curvature and training loss of the logistic loss | `gradient_rows`, `metric` |
| `better`, `firstBest` | the search for the first best valid candidate | `if (sc > best.score)` |
| `Cfg`, `key`, `divides`, `skey`, `sdiv`, `chooseSplit`, `growSplits`, `leafVals`, `growTree`, `boost` | **the fit**: settings, score and validity of a candidate, the split of a level, the splits and leaf values of a tree, the trees | `Fitter::fit` |
| `sqGrad`, `sqHess` | `y - F`, `1` | |
| `ts`, `cntBefore`, `clsBefore`, `ordTS` | the formula; ordered counts; the ordered statistic | `build` |
| `tot`, `cnt1`, `maxTot`, `fullTS`, `counter` | the model's tables; statistics at prediction; the counter | `build_tables`, `ev_bins` |
| `ctrBin`, `CtrSplit`, `trainStat`, `newStat`, `CtrSplit.onTrain`, `CtrSplit.onNew`, `ctrCands`, `upperCls` | bins and splits of statistics in training and at prediction; the class of a row | `ctr_bin`, `ts_bins`, `Split` type 2 |

## What is proved

Borders, bins, trees (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `lt_binOf_iff`, `NumSplit.binAbove_eq_above` | **`bin > k` is `x > border k`**: the split used while growing is the split used at prediction, missing values included |
| `binOf_mids` | with midpoint borders the bin of a training value is its rank among the distinct values |
| `binOf_mids_map` | **the bins of the training rows do not change under a strictly increasing transformation of a predictor** |
| `binOf_mids_affine`, `binOf_mids_not_invariant` | at new rows the bin is unchanged by increasing affine maps, and can change under other increasing maps (values 0, 2; new value 3/2; cube) |
| `leafNo_lt`, `testBit_leafNo`, `leafNo_inj`, `OTree.leafOf_eq_iff`, `OTree.sum_card_leaf` | `2^d` leaves; bit `k` is split `k`; rows share a leaf exactly when all splits agree; the leaves partition the rows |
| `predict_append`, `predict_congr` | adding a tree adds its value; the model depends on a row only through the split outcomes |

Scores and steps (`Score.lean`)

| Theorem | Statement |
|---|---|
| `num_eq_sum_leaves`, `den_eq_sum_leaves` | `num` and `den` are the sums over leaves the code accumulates |
| `obj_eq`, `step_minimises`, `obj_drop` | **the L2 score is the decrease of the penalised weighted squared error of the gradients from no tree to the best leaf values, and `S/(W+lam)` are those values** |
| `sqLoss_step`, `sqLoss_step_le`, `sqLoss_step_exact` | **squared error: a step changes the training loss by exactly `-(2 eta num - eta² den)`**; never an increase for `0 ≤ eta ≤ 2` and any penalty; equal to the L2 score for `eta = 1`, no penalty |
| `linesearch_le`, `linesearch_eq` | **the cosine score squared, `num²/den`, is the largest decrease any step size could reach along the tree's steps** |
| `cosScore_eq_sqrt`, `cosScore_lt_iff` | `num/sqrt(den)` orders candidates as the rational number `num²/den` |
| `den_le_num`, `den_eq_num`, `cosKey_lam_zero` | `den ≤ num`; without penalty they are equal and both score functions rank alike |
| `num_mono_refine`, `num_not_mono_of_lam` | without penalty a finer partition never scores lower; **with a penalty it can** (two rows: together 4/3, apart 1) |
| `model_newton`, `newton_minimises`, `model_min` | the leaf value is the minimiser of the second-order model; the minimum is `-G²/(2(H+lam))` |
| `bias_minimises` | the starting value for squared error is the best constant (reuses `RR.Cart.wmean_minimises`) |

The logistic loss (`Logit.lean`, real numbers)

| Theorem | Statement |
|---|---|
| `hasDerivAt_rowLoss`, `hasDerivAt_sigmoid`, `sigmoid_eq` | the code's `g` and `h` are minus the first and the second derivative of the loss |
| `sigmoid_var_le`, `softplus_upper_quarter`, `logLoss_upper` | curvature at most 1/4; moving the rows by `δ` changes the loss by at most `-Σ w g δ + Σ w δ²/8` |
| `logLoss_newton_le` | **the code's step does not increase the training loss when `eta W ≤ 8 (H + lam)` in every leaf** |
| `logGrad_zero`, `logHess_zero` | the first tree has gradients `y - 1/2` and curvatures `1/4` |
| `half_lt_sigmoid_iff` | the predicted class is the second level exactly when the link is positive |

The fit (`Fit.lean`)

| Theorem | Statement |
|---|---|
| `firstBest_spec`, `firstBest_eq_none_iff`, `chooseSplit_spec` | the split of a level divides a leaf, beats every dividing candidate before it and is not beaten by any after it; there is none exactly when no candidate divides a leaf |
| `growSplits_length_le`, `eval_growTree` | at most `depth` levels; the value of a tree at a training row |
| `sqLoss_growTree`, `sqLoss_boost_le` | **squared error: the training loss never increases over the trees of a fit** (`0 ≤ learning_rate ≤ 2`) |
| `boost_take` | **the first `m` trees are the fit with `m` iterations** (same learning rate) |
| `boost_affine`, `predict_affine` | **squared error: `y → a y + b` (`a ≠ 0`) keeps every split and multiplies leaf values by `a`** |
| `boost_weight_scale`, `lamOf_scale` | a common factor on the weights changes nothing |
| `boost_comp_equiv` | the order of the rows does not matter |
| `boost_append_dup` | candidates that repeat earlier ones (a copy of a column placed after it) change nothing |

Target statistics (`Ctr.lean`)

| Theorem | Statement |
|---|---|
| `ordTS_congr`, `ordTS_update_self`, `ordTS_update_later`, `CtrSplit.onTrain_update_self` | **no target leakage: a row's ordered statistic, and so how any statistic split sends it, does not depend on its own response or on any later row's** |
| `ts_nonneg`, `ts_le_one`, `ordTS_mem`, `fullTS_mem`, `ts_eq_mix`, `ts_mono_prior` | statistics are in `[0, 1]`; the formula is the class mean shrunk towards the prior as one more row |
| `ordTS_first`, `fullTS_unseen`, `counter_unseen` | the first row of a value gets the prior; so does a value never seen; its counter is 0 |
| `cntBefore_lt_tot`, `tot_eq_cntBefore_add` | a row is not counted for itself; training and prediction statistics differ |
| `counter_lt_one`, `CtrSplit.onTrain_counter` | the counter is in `[0, 1)` and is the same in training and at prediction |
| `lt_ctrBin_iff`, `ctrBin_le` | `bin > k` is `s ≥ (k + 1)/nb`; bins are `0 .. nb` |
| `ordTS_comp_equiv` | renaming rows together with their places changes nothing |

Worked examples (`Golden.lean`, written by `golden/boost.py`), each proved
from the definitions and reproduced by the package:

* `exA`: 8 rows, 2 predictors, squared error, Cosine, depth 2, 3 trees.
* `exB`: 9 rows, 3 predictors, weights (one zero), L2, 2 trees; one leaf is
  empty and gets 0.
* `exL`: the first tree of a `Logloss` fit.
* `exS`: `depth = 3` but trees of depth 1 (nothing left to divide).
* `exC`: a numeric and a 3-level categorical predictor with `has_time`: the
  ordered statistics of every row (also under another permutation), the
  tables, a tree that splits on a target statistic and on the counter, and
  predictions for new rows (unseen level, missing number).

## Found while doing this

Nothing wrong: the code agrees with its documentation on every point
checked. Things worth knowing, none of them stated in the help page:

* **Predicting the training rows does not return the values the fit saw**
  when a split uses a target statistic: training uses ordered counts,
  prediction counts over all rows (`exC.fitted` against `exC.back`). With
  numeric and one-level splits the two agree.
* **The split score ignores the curvature**: for `Logloss` the structure is
  chosen by a weighted least-squares fit to the gradients; only the leaf
  values are Newton steps.
* **`Logloss` starts from 0**, not from the log-odds of the response.
* **The penalty is `l2_leaf_reg` times the mean weight**, so rescaling all
  weights changes nothing (`boost_weight_scale`).
* **A Newton step on the logistic loss can raise the training loss**; there
  is no step-size guard. It does not happen at ordinary settings; with
  `learning_rate = 3` and `l2_leaf_reg = 1e-6` on 40 rows the loss went
  27.7, 2.9, 5.5, 9.1 over the first trees. `logLoss_newton_le` gives a
  sufficient condition.
* With a penalty the L2 score of a deeper level can be lower than that of
  the level above (`num_not_mono_of_lam`). The code never compares levels, so
  nothing follows from it.
* A constant response still gives trees: every score is 0, the first
  dividing candidate is taken, and all leaf values are 0.
* `l2_leaf_reg = 0` is refused by the R function; the theorems that mention
  no penalty are about the formulas.
* The comment at the top of src/boost.cpp describes a statistic split as
  "above `k / ctr_borders`"; exactly, split `k` is `s ≥ (k + 1)/15`.

## Not proved, only tested

`tests/testthat/test-lean-boost.R` checks these, single-threaded and with the
settings listed at the top.

* **That the C++ computes the definitions.** An R copy of the definitions
  (same names, prefix `lf_`) is run next to the fit on random data with ties,
  missing values, weights (zeros included), both losses, both score
  functions, depths 1 to 4, one-level and target-statistic predictors. At
  every level the fit's split must divide a leaf and have the best score up
  to rounding, and must be the copy's first best whenever the best score is
  clear of the others; depths, leaf values, the model's tables and
  predictions (new levels, missing values, `ntree_end`) must agree.
* **The greedy borders** for more than `border_count + 1` distinct values and
  the extra border for missing values: an R transcription of
  `make_borders()` must give the fit's borders. The Lean covers midpoints
  only.
* **The model-size penalty** (`model_size_reg`): the score of a statistic
  whose table the model does not hold yet is multiplied by
  `(1 + u/U)^(-model_size_reg)`. In the R copy, not in the Lean.
* **The `1e-6` added before the floor** of a statistic's bin is in the R
  copy; the Lean has the exact floor. The tests check that they agree on the
  test data.
* The invariances and the loss decrease at the level of the C++ are checked
  to rounding error; no-leakage is checked on the R copy.
* Exact ties between different candidates are broken by "first wins" in the
  Lean; in floating point a tie can go either way unless the candidates are
  computed by the same arithmetic. The worked examples have no such tie
  (`golden/boost.py` checks), and the random tests allow either choice.
* Floating point throughout.

## Out of scope

* Row sampling (`MVS`, `Bernoulli`, `Bayesian`), `random_strength`, `rsm`,
  the hash-based random numbers and the random permutations
  (`has_time = FALSE`). With permutations, trees are chosen on one
  permutation's statistics and leaf values come from another's; only the
  one-permutation case is specified.
* `boosting_type = "Ordered"` and `ordered_fitted`.
* Combinations of categorical predictors (`max_ctr_complexity > 1`).
* `eval_set`, early stopping, `use_best_model`, the automatic learning rate,
  `importance`, `tune`, the formula interface, encoding of new data.
* Threads, histograms, the vectorised kernels, and the claim that a fit is
  the same for every thread count.
* Agreement with CatBoost, and statistical properties.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/boost.py     # regenerates RR/Boost/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
