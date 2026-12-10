# Boosted regression forest

grf's `boosted_regression_forest`: a sequence of grf-style regression
forests, each fitted to the out-of-bag residuals of the previous ones.
Steps are added while a small forest's debiased out-of-bag error
improves enough.

## Usage

``` r
boosted_regression_frf(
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
  ci.group.size = 2,
  tune.parameters = "none",
  tune.num.trees = 10,
  tune.num.reps = 100,
  tune.num.draws = 1000,
  boost.steps = NULL,
  boost.error.reduction = 0.97,
  boost.max.steps = 5,
  boost.trees.tune = 10,
  num.threads = NULL,
  seed = NULL
)

# S3 method for class 'boosted_regression_frf'
predict(
  object,
  newdata = NULL,
  boost.predict.steps = NULL,
  num.threads = NULL,
  ...
)

# S3 method for class 'boosted_regression_frf'
print(x, ...)
```

## Arguments

- X, Y:

  Predictors and a numeric outcome, as `x` and `y` in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- num.trees, sample.weights, clusters, equalize.cluster.weights,
  sample.fraction, mtry, min.node.size:

  Of each forest, as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md);
  `mtry = NULL` is grf's default.

- honesty, honesty.fraction, honesty.prune.leaves, alpha,
  imbalance.penalty, ci.group.size:

  Of each forest, as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- tune.parameters, tune.num.trees, tune.num.reps, tune.num.draws,
  num.threads, seed:

  Of each forest, as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).
  Tuning applies to the first forest; the later ones reuse its
  parameters. Every forest uses the same seed.

- boost.steps:

  A fixed number of forests, or `NULL` to choose it.

- boost.error.reduction:

  A step is added only if a small forest's debiased error is at most
  this fraction of the current one.

- boost.max.steps:

  The most forests when `boost.steps = NULL`.

- boost.trees.tune:

  Trees of the small forest that decides each step.

- object, x:

  A `"boosted_regression_frf"` fit.

- newdata:

  `NULL` for the out-of-bag predictions, or new predictors.

- boost.predict.steps:

  Use only the first forests (new data only).

- ...:

  Unused (`predict` warns, naming any argument given here).

## Value

A list of class `"boosted_regression_frf"` with `forests` (the
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
fits), `error` (each step's mean debiased error) and `predictions` (out
of bag). `predict` returns `data.frame(predictions)`.

## References

Ghosal, I. and Hooker, G. (2021). Boosting random forests to reduce
bias; one-step boosted forest and its variance estimate. *Journal of
Computational and Graphical Statistics*, 30(2), 493–502.
[doi:10.1080/10618600.2020.1820345](https://doi.org/10.1080/10618600.2020.1820345)

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`ll_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)

## Examples

``` r
set.seed(1)
n <- 300
X <- matrix(runif(n * 3), n, 3)
Y <- 3 * X[, 1] + X[, 2]^2 + rnorm(n)
b <- boosted_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
predict(b, X[1:3, ])
#>   predictions
#> 1    1.095146
#> 2    1.084690
#> 3    1.996332
```
