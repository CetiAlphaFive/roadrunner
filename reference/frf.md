# Random forests for classification, regression, probability, quantile and survival

Grows a random forest following Breiman (2001), with the interface and
options of the ranger package: classification (factor, character or
logical response), regression (numeric response), probability forests
(`probability = TRUE`), quantile regression forests (`quantreg = TRUE`)
and survival forests (a right-censored `Surv` response). Predictors may
be numeric, logical, factor, ordered factor or character columns, and
may contain missing values. The options of grf's regression forest
(honest trees, sample weights, clusters, little-bag variance estimates
and parameter tuning) are available as arguments and are off by default.

## Usage

``` r
frf(
  formula = NULL,
  data = NULL,
  x = NULL,
  y = NULL,
  num.trees = 500,
  mtry = NULL,
  min.node.size = NULL,
  min.bucket = 1,
  max.depth = NULL,
  replace = TRUE,
  sample.fraction = NULL,
  max.bins = NULL,
  num.threads = NULL,
  seed = NULL,
  oob.error = TRUE,
  keep.inbag = FALSE,
  verbose = FALSE,
  na.action = "na.learn",
  respect.unordered.factors = "partition",
  importance = "none",
  scale.permutation.importance = FALSE,
  honesty = FALSE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0,
  imbalance.penalty = 0,
  poisson.mtry = FALSE,
  sample.weights = NULL,
  clusters = NULL,
  equalize.cluster.weights = FALSE,
  ci.group.size = 1,
  tune.parameters = "none",
  tune.num.trees = 50,
  tune.num.reps = 100,
  tune.num.draws = 1000,
  write.forest = TRUE,
  splitrule = NULL,
  num.random.splits = 1,
  minprop = 0.1,
  poisson.tau = 1,
  probability = FALSE,
  keep.data = FALSE,
  quantreg = FALSE,
  case.weights = NULL,
  class.weights = NULL,
  split.select.weights = NULL,
  always.split.variables = NULL,
  regularization.factor = 1,
  regularization.usedepth = FALSE,
  inbag = NULL,
  holdout = FALSE,
  node.stats = FALSE,
  classification = NULL,
  dependent.variable.name = NULL,
  status.variable.name = NULL,
  save.memory = FALSE,
  time.interest = NULL,
  local.importance = FALSE,
  compute.oob.predictions = NULL,
  .debug = FALSE,
  tune = NULL
)

# S3 method for class 'frf'
print(x, ...)
```

## Arguments

- formula:

  A formula such as `y ~ .` or `y ~ a + b`; used with `data`.
  Transformations (`log(x)`, `I(x^2)`, `poly(x, 2)`, `factor(a)`),
  numeric interactions (`a:b`, `a*b`, the product, named `"a:b"` as
  ranger) and a transformed response (`log(y) ~ .`) go through
  `model.frame`; `predict` applies the same terms to new data.

- data:

  A data frame for the formula interface.

- x:

  Predictors: a numeric (or logical) matrix, or a data frame whose
  columns are numeric, logical, factor, ordered factor or character
  (factor and character columns need a data frame), or a sparse `Matrix`
  (densified; needs the Matrix package). Missing values (`NA`, `NaN`)
  are allowed, see `na.action`; infinite values are an error. For
  `print`, a `"frf"` object.

- y:

  Response: a factor (classification), numeric vector (regression) or a
  right-censored `Surv` object (survival; also `Surv(time, status) ~ .`
  in `formula`). A survival forest is ranger's: splitrules `"logrank"`
  (default), `"extratrees"`, `"C"` and `"C_ignore_ties"` (the two C
  rules need `respect.unordered.factors = "ignore"` or `"order"` when
  there are unordered factor predictors); its fit and predictions hold
  `chf`, `survival` and `unique.death.times`, and `prediction.error` is
  one minus Harrell's C. See
  [`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md).

- num.trees:

  Number of trees.

- mtry:

  Variables drawn at each split. Default `floor(sqrt(p))`, and at least
  2 when `x` has two or more columns, for classification; the larger of
  `ceiling(sqrt(p))` and `floor(p/3)` for regression.

- min.node.size:

  Nodes of at most this size (in-bag draws) are not split. Default 1 for
  classification, 5 for regression, 10 for a probability forest. For
  classification it may be a vector with one value per class (in level
  order), as in ranger: a node is then not split if some class has fewer
  in-bag draws in it than its value.

- min.bucket:

  Minimal size of each child of a split. For classification and
  probability forests, a vector of one whole number \>= 0 per class
  (level order): a split is admissible only if each child holds at least
  that many in-bag observations of every class (ranger's class-wise
  `min.bucket`).

- max.depth:

  Maximal tree depth; `NULL` or a value \<= 0 for unlimited.

- replace:

  Sample with replacement (bootstrap)?

- sample.fraction:

  Fraction of observations drawn per tree. Default 1 with replacement,
  0.632 without. For classification and probability forests, a vector of
  one value in \[0, 1\] per class (level order): class k contributes
  `round(sample.fraction[k] * n)` draws from its own observations, n
  being the total number of observations (ranger's class-wise sampling).

- max.bins:

  `NULL` (exact mode, the default) or a whole number B \>= 2: columns
  with more than B distinct values are binned into at most B
  rank-quantile bins.

- num.threads:

  Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
  when that is set and every core otherwise. The forest, its out-of-bag
  output and its importance do not depend on it.

- seed:

  Random seed: a whole number, or a 64-bit seed as `"0x"` followed by 16
  hex digits. With `NULL` a seed is drawn from R's RNG, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) gives reproducible
  forests.

- oob.error:

  Compute out-of-bag predictions and error?

- keep.inbag:

  Keep the n x num.trees matrix of in-bag counts?

- verbose:

  Print progress messages?

- na.action:

  Missing values: `"na.learn"` (default) keeps rows with missing
  predictors and learns where they go at each split (missing
  incorporated in attributes, MIA); a missing response is then an error.
  `"na.omit"` drops every row with a missing value in the response or a
  used predictor; `"na.fail"` stops on any missing value.

- respect.unordered.factors:

  `"partition"` (default): an unordered factor or character predictor
  splits its levels into two groups (see Details). `"ignore"`: it is
  treated like an ordered factor, by its level index. `"order"`
  (ranger's): its levels are ordered once, before growing, by the mean
  response (classification with more than two classes: the first
  principal component of the class proportions; survival: the median
  survival time) and it is then an ordered factor; a level unseen in
  training is missing at predict. `TRUE` means `"order"` and `FALSE`
  `"ignore"`.

- importance:

  Variable importance: `"none"` (default), `"impurity"`,
  `"impurity_corrected"` (ranger's; alias `"impurity_unbiased"`) or
  `"permutation"` (see Details). `"impurity_corrected"` (Nembrini et
  al. 2018) grows the trees on the predictors and a row-permuted copy of
  them (one permutation per forest, from the seed), drawing `mtry` from
  the 2p columns, and reports each predictor's impurity decrease minus
  its copy's. A split on a copy is stored as a split on the predictor at
  the copy's threshold, so the forest's predictions differ from a plain
  fit's ([`predict()`](https://rdrr.io/r/stats/predict.html) warns, as
  ranger). Not with `regularization.factor`.

- scale.permutation.importance:

  Divide the permutation importance by its standard error over trees (as
  randomForest's scaled measure)?

- honesty:

  Grow honest trees (Wager and Athey, as in grf; see Details)?

- honesty.fraction:

  With `honesty`, the share of each tree's distinct in-bag rows used to
  choose the splits, in (0, 1); the rest estimate the leaf values.

- honesty.prune.leaves:

  With `honesty`, remove the splits that leave a leaf with no estimation
  row (as grf)? Otherwise such a leaf is kept and gives no prediction.

- alpha:

  grf's minimum child fraction, in \[0, 0.25): a split is allowed only
  if each child has at least `max(min.bucket, ceiling(alpha * N))` of
  the node's size N. With `splitrule = "maxstat"` it is instead ranger's
  significance threshold in \[0, 1\] (0.5 when not given): a node splits
  only if the Benjamini-Hochberg adjusted p-value of its best variable
  is at most `alpha`.

- imbalance.penalty:

  grf's penalty \\\lambda \ge 0\\: splits are chosen by \\decrease -
  \lambda (1/N_L + 1/N_R)\\ (in the criterion's units), and with
  \\\lambda \> 0\\ a node splits only if that is positive.

- poisson.mtry:

  As grf: draw the number of variables tried at each node as
  `max(1, min(Poisson(mtry), p))`.

- sample.weights:

  `NULL` or one weight \\\ge 0\\ per row (grf's sample weights): they
  enter the split criterion and the leaf estimates (the forest
  prediction is grf's ratio of weighted averages), not the sampling;
  node-size rules stay on counts.

- clusters:

  `NULL` or one cluster label per row. Trees then sample clusters (and
  at most `spc` rows of each), honesty splits clusters, and a row is out
  of bag only when its cluster is not in the tree's sample.

- equalize.cluster.weights:

  With `clusters`: `TRUE` draws as many rows from each cluster as the
  smallest cluster has (needs `sample.weights = NULL`); `FALSE` takes
  whole clusters.

- ci.group.size:

  Trees per group for the little-bags variance (grf): with `G >= 2`,
  groups of G trees share a half-sample, `num.trees` is rounded up to a
  multiple of G, and `variance.estimates` are returned (needs
  `replace = FALSE` and `sample.fraction <= 0.5`).

- tune.parameters:

  `"none"` (default), `"all"` or a subset of `"sample.fraction"`,
  `"mtry"`, `"min.node.size"`, `"honesty.fraction"`,
  `"honesty.prune.leaves"`, `"alpha"`, `"imbalance.penalty"`: tune these
  by grf's method (small forests on a random design scored by their
  out-of-bag debiased error, a Gaussian-process surrogate, a retrained
  check against the given values). The design comes from the seed; R's
  random number state is not used.

- tune.num.trees:

  Trees of each small tuning forest (grf's `regression_forest` default,
  50). When `tune.parameters` is used and `replace` is not given, the
  forest switches to grf's subsampling (`replace = FALSE`,
  `sample.fraction = 0.5` unless given), with a message.

- tune.num.reps:

  Number of small tuning forests.

- tune.num.draws:

  Number of candidate draws scored by the surrogate.

- write.forest:

  Store the forest? With `FALSE` (as ranger's) the fit keeps the
  out-of-bag output, error and importance but `forest` is `NULL`, so
  `predict` works only without new data. Saves time and memory when only
  out-of-bag output is wanted.

- splitrule:

  `NULL`, `"variance"` (regression) or `"gini"` (classification): the
  exhaustive search. `"extratrees"`: extremely randomized trees (Geurts,
  Ernst and Wehenkel 2006, as ranger), with `num.random.splits` random
  thresholds (numeric) or random partitions (factors) per variable
  tried. Geurts' original is `replace = FALSE, sample.fraction = 1`. As
  ranger: `"maxstat"` (regression and survival; maximally selected rank
  statistics, Wright et al. 2017, with `alpha` and `minprop`), `"beta"`
  (regression with y in \[0, 1\]; beta log-likelihood), `"poisson"`
  (regression with y \>= 0; Poisson deviance, with `poisson.tau`) and
  `"hellinger"` (binary classification; Hellinger distance). These four
  refuse missing values in x (`na.action = "na.omit"` works),
  `sample.weights`, `class.weights`, `imbalance.penalty`, tuning and
  regularization; maxstat, beta and poisson split factors only with
  `respect.unordered.factors = "ignore"`.

- num.random.splits:

  An integer \>= 1: the random splits per variable with
  `splitrule = "extratrees"`; ignored otherwise.

- minprop:

  For `splitrule = "maxstat"`: the lower quantile of the covariate
  distribution considered for splitting, in \[0, 0.5\].

- poisson.tau:

  For `splitrule = "poisson"`: a positive number; a leaf whose responses
  are all 0 predicts \\(1 - a)\\ times its parent's mean, with \\a = N
  \mu_P / (N \mu_P + \tau)\\ (ranger).

- probability:

  `TRUE` grows a probability forest (Malley et al. 2012, as ranger's
  `probability = TRUE`; a factor response only): the trees are grown as
  for classification, each leaf keeps its in-bag class proportions, and
  the forest averages those proportions over the trees instead of
  counting votes. Then `probabilities` (out of bag) and
  `predict(type = "prob")` are the averaged proportions, `predictions`
  their argmax, and `prediction.error` is ranger's
  `mean((1 - p_true)^2)` over the out-of-bag rows. Permutation
  importance uses the same measure.

- keep.data:

  Store the training data in the fit, as `X.orig` (the predictors as
  given) and `Y.orig` (the response), for the rows trained on (after
  `na.omit`). Needed by the local linear correction of
  [`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)
  (`linear.correction.variables`),
  [`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md),
  the leaf samples of
  [`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
  and the out-of-bag predictions of
  [`merge_forests()`](https://cetialphafive.github.io/roadrunner/reference/merge_forests.md).
  Nothing else changes.

- quantreg:

  Prepare quantile prediction as in quantile regression forests
  (Meinshausen 2006), as ranger: regression only. Each leaf keeps the
  response of one training row drawn at random among those that fall in
  it (with `honesty = TRUE`, among the tree's estimation rows), in
  `forest$qvalue`; quantiles are then predicted with
  `predict(type = "quantiles")`. With `keep.inbag = TRUE` the out-of-bag
  values are prepared too (`random.node.values.oob`: per row, the same
  number of values, each the response of another training row in its
  leaf of a tree where it is out of bag), so that
  `predict(type = "quantiles")` without data gives out-of-bag quantiles;
  that needs at least 10 trees where every row is out of bag. Not with
  `sample.weights`.

- case.weights:

  `NULL` or one weight \\\ge 0\\ per row: the probability of drawing the
  row into a tree's sample (with or without replacement, as ranger).
  They do not enter the split criterion or the leaves (`sample.weights`
  do). All equal is the same as `NULL`.

- class.weights:

  `NULL` or one weight \\\ge 0\\ per class, in level order: the Gini
  criterion weights each class's squared count (ranger), and a
  classification leaf predicts the class with the largest weighted
  count. Probability leaves keep the unweighted proportions.

- split.select.weights:

  `NULL`, a vector of one weight in \[0, 1\] per predictor, or a list of
  one such vector per tree: the variables of each node are drawn with
  these probabilities (successively, without replacement).

- always.split.variables:

  `NULL` or predictor names searched at every node in addition to the
  `mtry` drawn ones.

- regularization.factor:

  1 (off), or 1 or p values in \[0, 1\]: a variable not yet used
  anywhere in the forest has its split criterion multiplied by its
  factor (Deng and Runger 2012, as ranger: for classification the Gini
  score, for regression the decrease). Trees are then grown one after
  another.

- regularization.usedepth:

  `TRUE` uses the factor to the power depth + 1.

- inbag:

  `NULL` or a list of `num.trees` vectors of in-bag counts (one per row)
  that replace the trees' random samples.

- holdout:

  `TRUE` (with `case.weights`): the rows with case weight 0 are the
  out-of-bag rows of every tree.

- node.stats:

  `TRUE` stores per node the sample size, the split's decrease and the
  node's prediction (`forest$node_size`, `node_stat`, `node_pred`, and
  `node_prob` for probability forests).

- classification:

  `TRUE` with a numeric response grows a classification forest on its
  distinct values; predictions are then those numeric values (as
  ranger).

- dependent.variable.name:

  With `data` (and no formula): the response column; every other column
  is a predictor.

- status.variable.name:

  With `dependent.variable.name` (the time column): the status column (1
  = event, 0 = censored) of a survival forest.

- save.memory:

  Accepted for ranger compatibility (`TRUE` or `FALSE`); it has no
  effect, as frf's memory use does not depend on it, and is not stored.

- time.interest:

  Survival forests only: `NULL` (the unique event times), a positive
  integer k (a grid of at most k of them) or a vector of times; the
  times at which the cumulative hazard is estimated (ranger's).

- local.importance:

  With `importance = "permutation"`, also return
  `variable.importance.local`, an n x p matrix: for each training row
  and predictor, the sum over the trees where the row is out of bag of
  the change in its error when the predictor is permuted (the same
  permutations as the forest-level measure), divided by `num.trees` (as
  ranger). The forest-level values are unchanged.

- compute.oob.predictions:

  grf's name for `oob.error`; `NULL` (default) leaves `oob.error` as
  given.

- .debug:

  For internal use.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

- ...:

  Ignored.

## Value

An object of class `"frf"`, a list with, among others,
`num.independent.variables`, `dependent.variable.name` (formula or
`dependent.variable.name` interface), `r.squared` (regression, out of
bag), `confusion.matrix` (classification without `probability`, out of
bag; as ranger), `has.missing.values`, `tunable.params` (as grf),
`excess.error` (next to `debiased.error`), `predictions` (out-of-bag),
`probabilities` (classification: the out-of-bag vote fractions, or
averaged leaf proportions with `probability = TRUE`, a matrix with one
column per class in level order; each row is over the trees for which
the row is out of bag and that give it a prediction, and a row with none
is `NA`; `NULL` for regression), `prediction.error`, `forest`,
`col_types` (the type of each predictor, `"numeric"`, `"factor"` or
`"ordinal"`), `xlevels` (the training levels of the factor and ordinal
predictors) and `na.action` (the indices of the rows dropped by
`"na.omit"`, of class `"omit"`, or `NULL`), `importance.mode`, and with
importance `variable.importance` (named by predictor) and, for
`"permutation"`, `importance.sd` (and `variable.importance.local` with
`local.importance = TRUE`), and `honesty`, `honesty.fraction`,
`honesty.prune.leaves`. Regression fits with `replace = FALSE` also
return `debiased.error` (grf's per-row out-of-bag debiased squared
error); with `ci.group.size >= 2`, `variance.estimates`; with tuning,
`tuning.output` (`status`, `params`, `error`, `grid`). `sample.weights`,
`clusters`, `equalize.cluster.weights` and `ci.group.size` are stored.
Sample weights, clusters, `ci.group.size > 1` and tuning are for
regression forests; clusters, `ci.group.size > 1` and tuning need
`replace = FALSE`.

## Details

A forest grown with a given `seed` is identical for any `num.threads`.

The forest is that of the frf package (its engine is included in
roadrunner): a fit is identical to `frf::frf()`'s for the same
arguments.

With `na.action = "na.learn"`, a split on a variable with missing values
in the node is chosen among the thresholds with the missing rows sent
left, the same thresholds with them sent right, and the split of the
missing rows from the others. Every split stores the direction of a
missing value; where the node had no missing value of the split
variable, it is the larger child (left on equal sizes). `predict` sends
a missing value that way, for every forest.

An ordered factor is split like a numeric column of its level indices.
An unordered factor (or character) predictor is split into two groups of
levels. For regression and two classes the levels in the node are sorted
by their mean response (or the share of the second class) and every
split of that order is tried, which contains the best partition. With
three or more classes, every partition is tried when the node holds at
most 12 levels (missing values count as one more level); beyond that,
the levels are ordered by the first principal component of their class
proportions (Coppersmith, Hong and Hosking, 1999). A level absent from
the node goes to the larger child. In `predict`, levels are matched by
name; a value that is not a training level is treated as missing.

`importance = "impurity"` gives the mean decrease in impurity
(randomForest's `MeanDecreaseGini` / `IncNodePurity`): the split
criterion's decrease summed over the nodes splitting on each variable,
divided by the number of trees. It is biased toward variables with many
distinct values. `importance = "permutation"` gives Breiman's out-of-bag
mean decrease in accuracy (`importance(type = 1)` in randomForest): in
each tree, each variable is permuted among the tree's out-of-bag rows,
and the increase in misclassification rate (classification) or squared
error (regression) of that tree is averaged over the trees that have an
out-of-bag row. `importance.sd` is its standard deviation over those
trees; with `scale.permutation.importance = TRUE` the importance is
divided by `importance.sd / sqrt(T)`, or 0 where the standard deviation
is 0. Both are identical for any number of threads.

With `honesty = TRUE`, each tree's distinct in-bag rows are split at
random into a splitting half (`ceiling(honesty.fraction * d)` of the d
rows) and an estimation half. The tree is grown on the splitting rows
only; the estimation rows then fall down the tree and give each leaf its
value (mean or majority class). A leaf no estimation row reaches is
empty: with `honesty.prune.leaves = TRUE` its parent's split is removed
(the sibling subtree takes its place), else it is kept and a row landing
there gets no prediction from that tree. Out-of-bag and `predict`
results average (or vote) over the trees that give a prediction; a row
with none is `NA`. grf subsamples
(`replace = FALSE, sample.fraction = 0.5`); with the bootstrap, the
copies of a row stay in one half. Honest leaves are less biased by the
split search, at the cost of fewer rows per leaf. The impurity
importance counts the splits of the final (pruned) trees; the
permutation importance leaves out a tree's out-of-bag rows that it does
not predict.

## Options

`options(frf.max.bitset.bytes = b)` bounds the memory used by the stored
partitions of factor splits (one bit per level per factor node), counted
while the forest grows. A fit that would exceed it stops with an error
instead of exhausting memory. The default is 2 GiB; the largest allowed
value is 8 GiB, the storage format's limit. This matters only for
factors with very many levels (tens of thousands).

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5–32.
[doi:10.1023/A:1010933404324](https://doi.org/10.1023/A%3A1010933404324)

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

Wager, S. and Athey, S. (2018). Estimation and inference of
heterogeneous treatment effects using random forests. *Journal of the
American Statistical Association*, 113(523), 1228–1242.
[doi:10.1080/01621459.2017.1319839](https://doi.org/10.1080/01621459.2017.1319839)

Coppersmith, D., Hong, S. J. and Hosking, J. R. M. (1999). Partitioning
nominal attributes in decision trees. *Data Mining and Knowledge
Discovery*, 3(2), 197–217.
[doi:10.1023/A:1009869804967](https://doi.org/10.1023/A%3A1009869804967)

Geurts, P., Ernst, D. and Wehenkel, L. (2006). Extremely randomized
trees. *Machine Learning*, 63(1), 3–42.
[doi:10.1007/s10994-006-6226-1](https://doi.org/10.1007/s10994-006-6226-1)

Malley, J. D., Kruppa, J., Dasgupta, A., Malley, K. G. and Ziegler, A.
(2012). Probability machines: consistent probability estimation using
nonparametric learning machines. *Methods of Information in Medicine*,
51(1), 74–81.
[doi:10.3414/ME00-01-0052](https://doi.org/10.3414/ME00-01-0052)

Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine
Learning Research*, 7, 983–999.

Nembrini, S., König, I. R. and Wright, M. N. (2018). The revival of the
Gini importance? *Bioinformatics*, 34(21), 3711–3718.
[doi:10.1093/bioinformatics/bty373](https://doi.org/10.1093/bioinformatics/bty373)

Wright, M. N., Dankowski, T. and Ziegler, A. (2017). Unbiased split
variable selection for random survival forests using maximally selected
rank statistics. *Statistics in Medicine*, 36(8), 1272–1284.
[doi:10.1002/sim.7212](https://doi.org/10.1002/sim.7212)

Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008).
Random survival forests. *The Annals of Applied Statistics*, 2(3),
841–860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)

Deng, H. and Runger, G. (2012). Feature selection via regularized trees.
*The 2012 International Joint Conference on Neural Networks (IJCNN)*,
IEEE.

## See also

[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md),
[`importance()`](https://cetialphafive.github.io/roadrunner/reference/importance.md),
[`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md),
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md),
[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md),
[`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md),
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md),
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)

## Examples

``` r
# Classification
f <- frf(Species ~ ., data = iris, num.trees = 50, num.threads = 1, seed = 1)
f
#> frf random forest
#> 
#> Type:                             Classification 
#> Number of trees:                  50 
#> Sample size:                      150 
#> Number of independent variables:  4 
#> Mtry:                             2 
#> Minimal node size:                1 
#> Minimal bucket size:              1 
#> Replace:                          TRUE 
#> Sample fraction:                  1 
#> Variable importance mode:         none 
#> OOB prediction error:             0.0466667 
head(predict(f, iris, type = "prob")$predictions)
#>      setosa versicolor virginica
#> [1,]      1          0         0
#> [2,]      1          0         0
#> [3,]      1          0         0
#> [4,]      1          0         0
#> [5,]      1          0         0
#> [6,]      1          0         0

# Regression with permutation importance
r <- frf(mpg ~ ., data = mtcars, num.trees = 50, importance = "permutation",
         num.threads = 1, seed = 1)
r$prediction.error
#> [1] 5.214217
sort(importance(r), decreasing = TRUE)
#>         disp           wt           hp          cyl         qsec         carb 
#> 12.715885389  9.557593934  8.535386018  4.303672033  0.641643141  0.474740204 
#>         drat         gear           am           vs 
#>  0.381018048  0.077929205 -0.005894667 -0.039040000 

# Probability forest
p <- frf(Species ~ ., data = iris, probability = TRUE, num.trees = 50,
         num.threads = 1, seed = 1)
head(p$probabilities)
#>      setosa versicolor virginica
#> [1,]      1          0         0
#> [2,]      1          0         0
#> [3,]      1          0         0
#> [4,]      1          0         0
#> [5,]      1          0         0
#> [6,]      1          0         0

# The same seed gives the same forest with any number of threads
r2 <- frf(mpg ~ ., data = mtcars, num.trees = 50, importance = "permutation",
          num.threads = 2, seed = 1)
identical(r$predictions, r2$predictions)
#> [1] TRUE

# Survival forest
if (requireNamespace("survival", quietly = TRUE)) {
  s <- frf(survival::Surv(time, status) ~ ., data = survival::veteran,
           num.trees = 50, num.threads = 1, seed = 1)
  s
}
#> frf random forest
#> 
#> Type:                             Survival 
#> Number of trees:                  50 
#> Sample size:                      137 
#> Number of independent variables:  6 
#> Mtry:                             3 
#> Minimal node size:                3 
#> Minimal bucket size:              3 
#> Replace:                          TRUE 
#> Sample fraction:                  1 
#> Variable importance mode:         none 
#> Splitrule:                        logrank 
#> Number of unique death times:     97 
#> OOB prediction error (1-C):       0.325988 
```
