# `ferns()` in Lean

A formal specification of the random ferns classifier `ferns()` (R/ferns.R,
src/ferns.cpp), in `RR/Ferns/` (namespace `RR.Ferns`).

`ferns()` is a randomised learner. The specification is **deterministic given
the random draws**: it takes as inputs the tests of every fern (which
predictor, which threshold or level subset) and its bootstrap bag (how many
times each training row was drawn), and defines everything else as a function
of them. How the draws are generated (the xoshiro256** streams, the bounded
draw) is not modelled. Predictor values live in any linearly ordered field,
counts are natural numbers, the ratios behind the scores are exact rational
numbers, and the real numbers are used only for the logarithm.

## The method, as the code computes it

* A fern is `depth` binary tests. On a real (double) column the test is
  `x < t` with `t = 0.5 * x[a] + 0.5 * x[b]` for two drawn rows; on an integer,
  logical or threshold-split ordered column it is `x < x[a]` for one drawn
  row; on a factor it is "the level is in the subset", the subset being a bit
  mask from `1` to `2^(L-1) - 1` for `L` levels. Rows are drawn among those
  where the column is observed.
* A missing value fails every test. A column with no observed value gets a
  test without a threshold, which every row fails.
* The leaf of a row is the number whose bit `d` is the outcome of test `d`.
* With `c` the bag count of a class in a leaf, `t` the bag count of the leaf,
  `m` the bag count of the class, `n` the bag size (always the number of
  rows) and `C` the number of classes, the leaf score is
  `(log(1 + c) - log(t + C)) - (log(1 + m) - log(n + C))`.
* The score of a new row is the **mean** of its leaf scores over all ferns.
  The out-of-bag score of a training row is the **sum** over the ferns whose
  bag does not hold the row; a row that every bag holds gets `NA` scores, an
  `NA` class, and is left out of the out-of-bag error.
* The predicted class is the first class (in level order) with the largest
  score.
* `predict(type = "prob")` does not exponentiate the scores: it calibrates
  them on the out-of-bag scores (two classes: the score difference; more:
  each class's score minus the largest other score, then rows rescaled to sum
  to one).

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `Row`, `Test` (`thr j t`, `sub j mask`), `Test.eval` | a predictor row with possibly missing numbers and level codes; a test; its outcome | `add_bits` |
| `midThr`, `Kind`, `IsDrawn` | the midpoint threshold; how a column is tested; the tests the code can draw | step 1 of `FernFit` |
| `leafIdx` | the leaf of a row | `leaf \|= bit << d` |
| `cnt`, `leafTot`, `clsTot`, `bagTot` | bag counts of a class in a leaf, of a leaf, of a class, of the bag | `cnt`, `tot`, `ny`, `n`; `leaf_counts` |
| `smooth C c t` | `(1 + c) / (t + C)` | |
| `ratio C c t m n` | `smooth C c t / smooth C m n`, the exact ratio | `exp` of a leaf score |
| `score C c t m n` | the leaf score in the code's form | `sk[l * C + c]` |
| `Fern`, `Fern.leafOf`, `Fern.leafRatio`, `Fern.leafScore`, `Fern.ratioAt`, `Fern.scoreAt` | a fern (tests and bag); its leaf tables on training data | `fit$splits`, `inbag`, `fit$leaf_scores` |
| `predScore`, `predRatio` | mean score of a new row; product of its ratios | `ferns_predict_cpp` |
| `oobSet`, `oobN`, `oobScore`, `oobRatio`, `IsOobClass`, `oobError` | out of bag: the ferns, their number, the summed score, the product of ratios, the class, the error | `fit$oob_n`, `oob_scores`, `oob_class`, `oob_error` |
| `RR.Lda.IsPred` (reused) | first class with the largest score | the `> bv` loops |
| `margin` | a class's score minus the largest other score | `.ferns_margin` |
| `Row.mapNum`, `Test.mapThr` | transforming numeric columns and thresholds | |

## What is proved

Tests and leaves (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `eval_thr_missing`, `eval_sub_missing`, `eval_thr_none` | a missing value fails every test; a test without a threshold is failed by every row |
| `eval_sub_last` | the masks the code draws never contain the last level, so a missing level is routed with the last level |
| `eval_sub_compl` | a mask and its complement give opposite outcomes on every observed level: each two-way partition has one code |
| `leafIdx_lt`, `testBit_leafIdx`, `leafIdx_eq_iff` | a fern of depth `D` has `2^D` leaves; bit `d` is the outcome of test `d`; two rows share a leaf exactly when every test agrees on them |
| `sum_card_leaf` | the leaves partition any set of rows |

Counts and scores (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `sum_cnt_class`, `sum_cnt_leaf`, `sum_leafTot`, `sum_clsTot` | the counts add up as the code assumes (`tot`, `ny`, the bag size) |
| `cnt_of_oob`, `leafTot_of_oob`, `clsTot_of_oob` | a row that is not in the bag has no effect on the counts |
| `cnt_comp` (and `leafTot_comp`, `clsTot_comp`, `bagTot_comp`) | the counts depend on the rows only through the total multiplicity of each: reordering rows with their multiplicities, or writing a row drawn twice as two rows drawn once, changes nothing |
| `cnt_relabel`, `clsTot_relabel` | renaming classes renames the counts |
| `smooth_pos`, `smooth_lt_one`, `ratio_pos` | the smoothed shares are strictly between 0 and 1; the ratio is positive, so every score is finite |
| `sum_smooth` | the smoothed shares of the classes add up to one (in a leaf, and in the bag) |
| `smooth_empty`, `ratio_empty` | an empty leaf has the uniform share `1/C`; its ratio is `(1/C) / ((1 + m)/(n + C))` |
| `smooth_eq_mix` | the smoothed share is the weighted mean of the observed share and `1/C` with weights `t/(t+C)` and `C/(t+C)`: the posterior mean under a uniform Dirichlet prior |
| `ratio_eq`, `ratio_le_ratio_iff`, `one_lt_ratio_iff` | the ratio in whole numbers; within a leaf classes are ordered by `(1 + c)/(1 + m)`; the ratio exceeds one exactly when the class is over-represented in the leaf |
| `score_eq_sub`, `score_eq_log_ratio`, `exp_score` | the code's score is the documented difference of logs, and the log of the exact ratio |
| `score_le_score_iff`, `score_pos_iff` | scores are ordered as the rational ratios; a score is positive exactly when the class is over-represented |

The ensemble (`Ensemble.lean`)

| Theorem | Statement |
|---|---|
| `Fern.sum_leaf_share`, `Fern.sum_bag_share`, `Fern.leafRatio_empty` | the facts above for the leaf tables of a fern |
| `exp_predScore` | `exp(ferns × mean score)` is the product of the ratios |
| `isPred_predScore_iff` | **the predicted class of a new row is the first class with the largest product of exact ratios over the ferns** (the naive-Bayes rule that treats ferns as independent) |
| `isPred_oobScore_iff`, `isPred_oobScore_div`, `oobScore_of_never` | the same for the out-of-bag class, over the ferns that did not draw the row; the sum and the mean give the same class; a row never out of bag has an empty sum |
| `oobScore_of_y`, `oobScore_of_X` | **out-of-bag scores are honest**: the out-of-bag score of a row does not depend on the row's own class, and the leaf tables behind it do not depend on the row's own predictors |
| `margin_le_margin_iff`, `isPred_margin`, `margin_nonneg_iff` | the margins order the classes as the scores do; a margin is non-negative exactly for a top class |
| `sum_rescaled` | values divided by their sum add up to one |

Invariances (`Invariance.lean`), all "given the same draws"

| Theorem | Statement |
|---|---|
| `eval_mapThr`, `leafIdx_mapThr` | if numeric columns and thresholds are transformed by the same strictly increasing functions, every row stays in its leaf |
| `intThr_map` | for the integer test the threshold drawn from the transformed data with the same row is the transformed threshold: **the integer test is invariant** |
| `midThr_map_affine`, `midThr_self` | the midpoint threshold commutes with affine maps (and is the value itself when the same value is drawn twice): the midpoint test is invariant under increasing affine maps |
| `midTest_not_invariant` | **the midpoint test is not invariant under strictly increasing maps**: drawn values 0 and 2, row value 3/2, map `v ↦ v³` |
| `midTest_outside` | for any strictly increasing map the outcome can change only for rows whose value is strictly between the two drawn values |
| `leafRatio_relabel`, `isPred_relabel_of_unique` | renaming classes renames the ratios, and the predicted class when the top score is unique (between tied classes the first in level order wins, which renaming can change) |
| `Fern.leafRatio_comp` | a fern's leaf tables are unchanged by reordering the rows together with the bag, and by replacing multiplicities with repeated rows |

Worked examples (`Golden.lean`, written by `golden/ferns.py`):

* `exA`: 10 rows, 3 classes, a real, an integer and a 4-level factor column,
  each with a missing value; 4 ferns of depth 2 whose tests and bags are the
  draws the package makes for `seed = 23`; one row is never out of bag.
* `exT`: 6 rows, 3 classes, 2 hand-chosen ferns of depth 1; two classes tie
  exactly and the first is predicted.

For both: every test is one the code can draw; the leaf of every row; all bag
counts and exact ratios; the product of ratios and the class of new rows
(with missing values); out-of-bag counts, products, classes and error.

## Found while doing this

Nothing wrong: the code agrees with its documentation on every point checked.
Three things worth knowing, all documented or implied by the formula:

* **Not invariant to monotone transformations of real columns**, unlike
  trees: the midpoint of two transformed values is not the transformed
  midpoint (`midTest_not_invariant`). Integer columns are invariant.
* **Empty leaves favour rare classes.** A leaf with no bag row scores class
  `y` as `log((1/C) / ((1 + n_y)/(n + C)))`, positive for every class rarer
  than `1/C` (`Fern.leafRatio_empty`).
* Out-of-bag scores are sums and new-row scores are means; the classes are
  unaffected (`isPred_oobScore_div`).

## Not proved, only tested

`tests/testthat/test-lean-ferns.R` checks these.

* **That the C++ computes the definitions.** The engine cannot be handed a
  bag, so the tie is made through the draws a fit reports: the internal
  `.ferns_fit(keep_inbag = TRUE)` returns the bags (`inbag`) and counts
  (`leaf_counts`) next to `splits`; the exported `ferns()` does not return
  them. An R copy of the Lean definitions, fed these draws, must give the
  fit's counts, leaf scores, out-of-bag scores, counts, classes and error,
  and its predictions, on random data with ties, missing values, every kind
  of column, both `ordered` modes, a matrix and a never-observed column. The
  prediction entry point `ferns_predict_cpp` takes tests and scores directly
  and is tested with hand-made ones (all three kinds of test, extreme
  integers and thresholds, exact ties).
* **Example `exA` depends on the random stream.** The test requires
  `seed = 23` to give the recorded draws. If the generator or the order of
  draws is ever changed on purpose, re-record the draws in `golden/ferns.py`;
  the other tests do not depend on the stream.
* The unsigned-key comparison of integer tests (`int_key`) and the 31-bit
  shift that routes a missing level: tested against `x < t`, not modelled.
* Out-of-bag honesty and class renaming at the C++ level use the fact that
  the draws of a seed do not depend on `y` (asserted in the tests).
  Row-order and repeated-row invariance are checked on the R copy only.
* That the draws are uniform, that a bag has exactly `n` draws (asserted),
  and that a fit does not depend on the number of threads.
* Floating point: scores are differences of `log` values in doubles; the
  ratios here are exact. Two classes whose exact products tie may be
  separated by rounding in the code, and the reverse, except when they are
  computed from identical counts (as in `exT`).

## Out of scope

* The random number generator and the distribution of the draws.
* The calibration behind `type = "prob"` (Platt scaling with Newton steps,
  isotonic regression): only the margins and the final rescaling are
  specified. As documented, the most probable class can differ from the
  predicted class.
* Matching of `newdata` columns and factor levels, the formula interface,
  `tune`, printing and `summary()`.
* Threads, the buffered out-of-bag path, and the vectorised loops.
* Statistical properties (consistency, the quality of the out-of-bag error).
* `ferns()` has no importance measure.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/ferns.py     # regenerates RR/Ferns/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
