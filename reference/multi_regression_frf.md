# Multi-output regression forest

Grows a regression forest for several outcomes at once, as grf's
`multi_regression_forest`: each split maximises the sum over the
outcomes of the usual regression criterion, and the leaves keep each
outcome's mean.

## Usage

``` r
multi_regression_frf(
  X,
  Y,
  num.trees = 2000,
  sample.weights = NULL,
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
  compute.oob.predictions = TRUE,
  poisson.mtry = TRUE,
  max.depth = NULL,
  max.bins = NULL,
  na.action = "na.learn",
  respect.unordered.factors = "partition",
  num.threads = NULL,
  seed = NULL
)

# S3 method for class 'multi_regression_frf'
predict(object, newdata = NULL, num.threads = NULL, drop = FALSE, ...)

# S3 method for class 'multi_regression_frf'
print(x, ...)
```

## Arguments

- X:

  Predictors, as `x` in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- Y:

  The outcomes: a numeric vector, or a matrix or data frame of finite
  outcomes.

- num.trees, sample.weights, clusters, equalize.cluster.weights,
  sample.fraction, mtry, min.node.size:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md);
  `mtry = NULL` is grf's default.

- honesty, honesty.fraction, honesty.prune.leaves, alpha,
  imbalance.penalty, poisson.mtry, max.depth:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- compute.oob.predictions:

  Store the out-of-bag predictions.

- max.bins, na.action, respect.unordered.factors, num.threads, seed:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- object, x:

  A `"multi_regression_frf"` fit.

- newdata:

  `NULL` for out-of-bag predictions, or new predictors.

- drop:

  Drop a singleton outcome dimension.

- ...:

  Unused (`predict` warns, naming any argument given here).

## Value

`multi_regression_frf` returns an object of class
`"multi_regression_frf"` with the out-of-bag predictions in
`predictions`. `predict` returns `list(predictions = )`, an n x outcomes
matrix with the column names of `Y` (`"Y1"`, ... when it has none); `NA`
for a row without an out-of-bag tree.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
set.seed(1)
n <- 300
X <- matrix(runif(n * 3), n, 3)
Y <- cbind(a = X[, 1] + rnorm(n), b = X[, 2]^2 + rnorm(n))
m <- multi_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
predict(m, X[1:3, ])
#> $predictions
#>              a          b
#> [1,] 0.3899014 0.61559966
#> [2,] 0.2656842 0.02289643
#> [3,] 0.3593162 0.32092760
#> 
```
