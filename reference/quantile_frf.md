# Quantile forest (grf)

grf's quantile forest (Athey, Tibshirani and Wager 2019; grf's
`quantile_forest`): trees split on the response relabelled per node into
the classes between its sample quantiles at `quantiles`, with grf's
probability-forest criterion; conditional quantiles are the weighted
empirical quantiles of the training responses under the forest weights
([`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)).

## Usage

``` r
quantile_frf(
  X,
  Y,
  num.trees = 2000,
  quantiles = c(0.1, 0.5, 0.9),
  regression.splitting = FALSE,
  clusters = NULL,
  equalize.cluster.weights = FALSE,
  sample.fraction = 0.5,
  mtry = NULL,
  min.node.size = 5,
  honesty = TRUE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0.05,
  imbalance.penalty = 0,
  compute.oob.predictions = FALSE,
  poisson.mtry = TRUE,
  max.depth = NULL,
  max.bins = NULL,
  na.action = "na.learn",
  respect.unordered.factors = "partition",
  num.threads = NULL,
  seed = NULL
)

# S3 method for class 'quantile_frf'
predict(object, newdata = NULL, quantiles = NULL, num.threads = NULL, ...)

# S3 method for class 'quantile_frf'
print(x, ...)
```

## Arguments

- X:

  Predictors: a numeric matrix or a data frame (factors as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)).
  Missing values are allowed (`na.action`).

- Y:

  The response, a finite numeric vector.

- num.trees:

  Number of trees.

- quantiles:

  Quantiles (in (0, 1)) used for the relabelling, and the default
  quantiles of `predict`. They are used sorted and without duplicates
  for the splits.

- regression.splitting:

  `TRUE`: split with grf's regression criterion instead of the quantile
  relabelling.

- clusters, equalize.cluster.weights:

  Clusters of rows, sampled as units (as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)).

- sample.fraction:

  Fraction of the rows (or clusters) drawn without replacement for each
  tree.

- mtry:

  Variables tried per split; `NULL` is grf's
  `min(ceiling(sqrt(p) + 20), p)`.

- min.node.size:

  A node with at most this many rows is not split.

- honesty, honesty.fraction, honesty.prune.leaves:

  Honest trees (grf).

- alpha:

  Each child must keep at least `ceiling(alpha * n)` of the node's n
  rows.

- imbalance.penalty:

  grf's penalty on unbalanced splits.

- compute.oob.predictions:

  Store the out-of-bag quantile predictions at `quantiles` as
  `predictions`.

- poisson.mtry:

  Draw the number of variables per node from a Poisson distribution with
  mean `mtry`, as grf.

- max.depth, max.bins, na.action, respect.unordered.factors:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- num.threads:

  Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
  when that is set and every core otherwise. Results do not depend on
  it.

- seed:

  Seed; `NULL` draws one from R's random number generator.

- object, x:

  A `"quantile_frf"` fit.

- newdata:

  New predictors; `NULL` gives out-of-bag predictions.

- ...:

  Unused (`predict` warns, naming any argument given here).

## Value

`quantile_frf` returns an object of class `"quantile_frf"`. `predict`
returns `list(predictions = )`, a matrix with one row per observation
and one column per quantile (in the order given). A row without forest
weights (out of bag in no tree) is `NA`.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine
Learning Research*, 7, 983–999.

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
set.seed(1)
X <- matrix(rnorm(300 * 3), 300, 3)
Y <- X[, 1] + (1 + abs(X[, 2])) * rnorm(300)
q <- quantile_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
predict(q, X[1:3, ])$predictions
#>           [,1]       [,2]     [,3]
#> [1,] -3.545367 -1.3009823 1.734051
#> [2,] -1.948201  0.5814765 2.640000
#> [3,] -3.560095 -1.3009823 3.295011
head(predict(q, quantiles = 0.5)$predictions)  # out of bag
#>            [,1]
#> [1,] -1.0025414
#> [2,]  0.3241531
#> [3,] -1.6642066
#> [4,]  0.6815396
#> [5,]  0.5351483
#> [6,] -0.5775807
```
