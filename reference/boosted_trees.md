# Boosted trees with native categorical predictors

Gradient boosting on symmetric (oblivious) decision trees in the manner
of CatBoost (Prokhorenkova et al. 2018; Dorogush et al. 2018).
Categorical predictors are used as they are: each is turned into ordered
target statistics, computed for a row from the rows before it in a
random permutation so that a row's own response never enters its own
statistic, and combinations of categorical predictors are built while a
tree is grown.

## Usage

``` r
boosted_trees(x, ...)

# S3 method for class 'formula'
boosted_trees(
  x,
  data = NULL,
  subset = NULL,
  na.action = NULL,
  weights = NULL,
  ...
)

# Default S3 method
boosted_trees(
  x,
  y,
  loss_function = NULL,
  iterations = 1000L,
  learning_rate = NULL,
  depth = 6L,
  l2_leaf_reg = 3,
  random_strength = 1,
  bootstrap_type = c("MVS", "Bernoulli", "Bayesian", "No"),
  subsample = NULL,
  bagging_temperature = 1,
  rsm = 1,
  border_count = 254L,
  one_hot_max_size = 2L,
  max_ctr_complexity = NULL,
  permutation_count = 4L,
  has_time = FALSE,
  boosting_type = c("Plain", "Ordered"),
  model_size_reg = 0.5,
  score_function = c("Cosine", "L2"),
  cat_features = NULL,
  weights = NULL,
  eval_set = NULL,
  early_stopping_rounds = NULL,
  use_best_model = TRUE,
  seed = NULL,
  nthreads = 0L,
  tune = NULL,
  ...
)
```

## Arguments

- x:

  A data frame or numeric matrix of predictors, or a formula.

- ...:

  Passed to the default method.

- data, subset, na.action:

  For the formula method. Missing predictor values are kept (a missing
  number is below every border, a missing level is a level of its own);
  rows with a missing response are dropped.

- weights:

  Optional non-negative row weights.

- y:

  The response: numeric for squared error; a factor, logical or
  character vector with two values (or a 0/1 numeric vector together
  with `loss_function = "Logloss"`) for binary classification.

- loss_function:

  `"RMSE"` or `"Logloss"`; chosen from `y` when `NULL`.

- iterations:

  Number of trees.

- learning_rate:

  Step size. `NULL` sets it from the number of rows and of iterations as
  CatBoost does (smaller for more iterations, larger for more rows, at
  most 0.5; another rule applies with an `eval_set`), and to 0.03 when
  `l2_leaf_reg` is given.

- depth:

  Depth of the trees (1 to 16).

- l2_leaf_reg:

  L2 penalty on the leaf values.

- random_strength:

  Amount of randomness in the choice of splits; 0 for none.

- bootstrap_type:

  Row sampling per tree: `"MVS"` (minimal variance sampling, the
  default), `"Bernoulli"`, `"Bayesian"` or `"No"`. It affects the choice
  of splits; leaf values use every row.

- subsample:

  Sampling rate for `"MVS"` and `"Bernoulli"`. `NULL`: 0.8 for MVS, 0.66
  for Bernoulli, and 1 below 100 rows.

- bagging_temperature:

  Exponent of the weights of the Bayesian bootstrap.

- rsm:

  Share of the numeric predictors tried at each level.

- border_count:

  Largest number of borders of a numeric predictor (1 to 254).

- one_hot_max_size:

  Categorical predictors with at most this many levels are split by
  level instead of by target statistics.

- max_ctr_complexity:

  Largest number of categorical predictors in a combination. `NULL`: 4
  from 200 iterations on and 1 (no combinations) below, as CatBoost
  does.

- permutation_count:

  Number of random permutations for the ordered statistics: one for leaf
  values, the others for tree structures.

- has_time:

  `TRUE` when the rows are in time order: the ordered statistics then
  follow the rows' own order instead of random permutations.

- boosting_type:

  `"Plain"` or `"Ordered"`. Ordered boosting chooses each tree on
  gradients that a row's own response has not shaped: a row's gradient
  comes from a model fitted only on the rows before it in a random
  permutation (one model per segment of 1, 2, 4, ... rows), and a split
  is scored by how well the leaf means of earlier rows predict the later
  rows' gradients. The leaf values kept in the model are those of plain
  boosting. Slower than `"Plain"`; it can help on small data.

- model_size_reg:

  Penalty on bringing a new table of target statistics into the model:
  the score of a split on a statistic whose table the model does not
  hold yet is multiplied by `(1 + u / U)^(-model_size_reg)`, `u` being
  the number of values of the predictor or combination and `U` the
  largest such number among the candidates. `0` for none.

- score_function:

  `"Cosine"` or `"L2"`.

- cat_features:

  Names or indices of further columns to treat as categorical.

- eval_set:

  Optional `list(x, y)` (and optionally `weights`) on which the loss is
  tracked after every tree. With `tune` it takes the place of
  cross-validation: the settings and the number of trees that do best on
  it are chosen, and the fit does not learn from it.

- early_stopping_rounds:

  With an `eval_set`, stop when the loss on it has not improved for this
  many trees.

- use_best_model:

  With an `eval_set`, keep the trees up to the best iteration.

- seed:

  Whole number; a fit with a given seed is the same for every thread
  count. `NULL` draws one from R's random number generator.

- nthreads:

  Number of threads. `0` takes `getOption("roadrunner.nthreads")` when
  that is set and every available thread otherwise.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

## Value

An object of class `"boosted_trees"`: the trees (`model`), the
`importance` of each predictor (the change of the prediction when its
splits are undone, scaled to sum to 100), `learning_rate`,
`best_iteration`, the loss on the evaluation set per tree
(`eval_metric`) and what is needed to encode new data. With
`boosting_type = "Ordered"`, also `ordered_fitted`: for each training
row, the prediction (on the scale of `predict(type = "response")`) of
the models that were fitted without its response, averaged over the
permutations that chose the trees, after all trees. They are not
held-out predictions: the tree structures were chosen on all rows, and a
row early in a permutation gets its value from models fitted on few
rows.

## Categorical predictors

Factor, character and logical columns of a data frame are categorical
(and any column named in `cat_features`). A categorical predictor with
at most `one_hot_max_size` levels is split one level against the rest.
Any other is replaced by target statistics
`(countInClass + prior) / (totalCount + 1)`, with priors 0, 0.5 and 1,
where the class of a row is its response for a binary response and
"above the median" for a numeric one, and by the counter statistic
`count / (largest count + 1)`, which does not use the response. From the
second level of a tree on, the predictors the tree has already used are
combined with every categorical predictor, and the statistics of the
combination are candidates too: the combination behind each statistic
the tree has split on, and its numeric splits taken together, up to
`max_ctr_complexity` categorical predictors in a combination. A
statistic whose table the model does not hold yet is penalised
(`model_size_reg`). A level that was not in the training data, and a
missing value that was not, count as a value never seen.

## Differences from CatBoost

The defaults are those of CatBoost 1.2.10 on CPU. With
`has_time = TRUE`, `random_strength = 0` and `bootstrap_type = "No"` a
fit reproduces CatBoost's, up to ties between equivalent splits. Three
steps that its documentation does not specify are done as described
here: the random part of a split score is normal with standard deviation
`random_strength` times the root mean square gradient, divided by
`1 + learning_rate * (trees so far)`; minimal variance sampling uses the
squared mean absolute gradient as its regulariser; and the borders of a
numeric predictor maximise the sum of the logarithms of the bucket sizes
by greedy bisection. A fit is therefore not identical to CatBoost's with
the same seed.

With `boosting_type = "Ordered"` under the same conditions a fit follows
CatBoost's for its first trees and can drift from it later; held-out
error is at parity.

## References

Prokhorenkova, L., Gusev, G., Vorobev, A., Dorogush, A. V. and Gulin, A.
(2018). CatBoost: unbiased boosting with categorical features.
*NeurIPS*.

Dorogush, A. V., Ershov, V. and Gulin, A. (2018). CatBoost: gradient
boosting with categorical features support. arXiv:1810.11363.

Ibragimov, B. and Gusev, G. (2019). Minimal variance sampling in
stochastic gradient boosting. *NeurIPS*.

## Examples

``` r
set.seed(1)
n <- 500
d <- data.frame(x = rnorm(n), g = factor(sample(letters[1:8], n, TRUE)))
y <- d$x + 2 * (d$g %in% c("a", "b")) + rnorm(n)
fit <- boosted_trees(d, y, iterations = 100, seed = 1, nthreads = 1)
fit$importance
#>        x        g 
#> 40.21502 59.78498 
head(predict(fit, d))
#> [1] -0.8150309 -0.1045812 -1.2707329  1.7158713  0.2754311 -1.4338799
```
