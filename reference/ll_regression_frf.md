# Local linear regression forest

grf's `ll_regression_forest` (Friedberg et al., 2020): a regression
forest whose predictions are local ridge regressions weighted by the
forest weights. Optionally the trees split on the residuals of node-wise
ridge regressions.

## Usage

``` r
ll_regression_frf(
  X,
  Y,
  enable.ll.split = FALSE,
  ll.split.weight.penalty = FALSE,
  ll.split.lambda = 0.1,
  ll.split.variables = NULL,
  ll.split.cutoff = NULL,
  num.trees = 2000,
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
  ci.group.size = 2,
  tune.parameters = "none",
  tune.num.trees = 50,
  tune.num.reps = 100,
  tune.num.draws = 1000,
  poisson.mtry = TRUE,
  max.depth = NULL,
  max.bins = NULL,
  respect.unordered.factors = "partition",
  num.threads = NULL,
  seed = NULL
)

# S3 method for class 'll_regression_frf'
predict(
  object,
  newdata = NULL,
  linear.correction.variables = NULL,
  ll.lambda = NULL,
  ll.weight.penalty = FALSE,
  num.threads = NULL,
  estimate.variance = FALSE,
  ...
)

# S3 method for class 'll_regression_frf'
print(x, ...)
```

## Arguments

- X:

  Predictors without missing values (a matrix or data frame).

- Y:

  A finite numeric outcome.

- enable.ll.split:

  Split on the residuals of a ridge regression of Y on the split
  variables, fitted in each node.

- ll.split.weight.penalty:

  Use the covariance ridge penalty in the splits.

- ll.split.lambda:

  The ridge penalty of the splits.

- ll.split.variables:

  The split regression's predictors (column numbers; `NULL` for all).
  They must be numeric.

- ll.split.cutoff:

  Nodes with fewer rows use one overall ridge fit instead; `NULL` is
  `floor(sqrt(nrow(X)))`.

- num.trees, clusters, equalize.cluster.weights, sample.fraction, mtry,
  min.node.size, honesty:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md);
  `mtry = NULL` is grf's default.

- honesty.fraction, honesty.prune.leaves, alpha, imbalance.penalty,
  ci.group.size, tune.parameters:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).
  Tuning needs `enable.ll.split = FALSE`.

- tune.num.trees, tune.num.reps, tune.num.draws, poisson.mtry,
  max.depth, max.bins:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- respect.unordered.factors, num.threads, seed:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- object, x:

  An `"ll_regression_frf"` fit.

- newdata:

  `NULL` for out-of-bag predictions, or new predictors.

- linear.correction.variables, ll.lambda, ll.weight.penalty:

  As in
  [`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md);
  `NULL` variables means all numeric predictors.

- estimate.variance:

  Also return variance estimates (needs `ci.group.size >= 2`).

- ...:

  Unused (`predict` warns, naming any argument given here).

## Value

`ll_regression_frf` returns an object of class `"ll_regression_frf"`.
`predict` returns a data frame with `predictions`, optionally
`variance.estimates`, and `ll.lambda`, the penalty used.

## Details

frf reads `ll.split.variables` as column numbers of `X`, as grf
documents them. grf 2.6.1 passes them to its C++ code without converting
them to zero-based indices (as it does for `linear.correction.variables`
at prediction), so each number selects the next column there; with
`enable.ll.split = TRUE` and explicit `ll.split.variables` the two
packages can therefore grow different trees.

## References

Friedberg, R., Tibshirani, J., Athey, S. and Wager, S. (2021). Local
linear forests. *Journal of Computational and Graphical Statistics*,
30(2), 503–517.
[doi:10.1080/10618600.2020.1831930](https://doi.org/10.1080/10618600.2020.1831930)

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
set.seed(1)
n <- 400
X <- matrix(runif(n * 3), n, 3)
Y <- 3 * X[, 1] + X[, 2] + rnorm(n)
l <- ll_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
predict(l, X[1:3, ], estimate.variance = TRUE)
#>   predictions variance.estimates ll.lambda
#> 1    1.765593         0.03700145      0.05
#> 2    1.700025         0.07669758      0.05
#> 3    2.554730         0.17793457      0.05
```
