# Probability forest (grf)

grf's `probability_forest`: `frf(probability = TRUE)` with grf's
defaults (honest trees, subsamples of half the rows, Poisson-drawn
`mtry`, `alpha = 0.05`, confidence-interval groups of two trees), sample
weights in the Gini criterion and the leaves, clusters, and per-class
variance estimates. As in grf, a node holding a single class is still
split (at the first admissible split) down to `min.node.size`; the
ranger-style `frf(probability = TRUE)` stops at such nodes.

## Usage

``` r
probability_frf(
  X,
  Y,
  num.trees = 2000,
  sample.weights = NULL,
  clusters = NULL,
  equalize.cluster.weights = FALSE,
  sample.fraction = 0.5,
  mtry = min(ceiling(sqrt(ncol(X)) + 20), ncol(X)),
  min.node.size = 5,
  honesty = TRUE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0.05,
  imbalance.penalty = 0,
  ci.group.size = 2,
  compute.oob.predictions = TRUE,
  num.threads = NULL,
  seed = NULL,
  ...
)

# S3 method for class 'probability_frf'
predict(
  object,
  newdata = NULL,
  num.threads = NULL,
  estimate.variance = FALSE,
  ...
)
```

## Arguments

- X:

  Predictors (a matrix or data frame, as `frf`'s `x`).

- Y:

  The class labels, a factor.

- num.trees, sample.weights, clusters, equalize.cluster.weights,
  sample.fraction, mtry, min.node.size:

  As in grf's `probability_forest`; see
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- honesty, honesty.fraction, honesty.prune.leaves, alpha,
  imbalance.penalty, ci.group.size, num.threads, seed:

  As in grf's `probability_forest`; see
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).

- compute.oob.predictions:

  `TRUE` stores the out-of-bag estimates.

- ...:

  Passed to
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  (e.g. `max.bins`, `na.action`).

- object:

  A `probability_frf` fit.

- newdata:

  New predictors, or `NULL` for the out-of-bag estimates.

- estimate.variance:

  `TRUE` adds the per-class variance estimates (needs
  `ci.group.size >= 2`).

## Value

`probability_frf` returns an object of class
`c("probability_frf", "frf")`: an `frf` fit whose `predictions` is the n
x K matrix of out-of-bag class probabilities (grf's shape), with
`variance.estimates` (n x K) and `class.predictions` (frf's factor).
`predict` returns `list(predictions, variance.estimates)`, each n x K.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

Malley, J. D., Kruppa, J., Dasgupta, A., Malley, K. G. and Ziegler, A.
(2012). Probability machines: consistent probability estimation using
nonparametric learning machines. *Methods of Information in Medicine*,
51(1), 74–81.
[doi:10.3414/ME00-01-0052](https://doi.org/10.3414/ME00-01-0052)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
set.seed(1)
X <- matrix(runif(400), 100)
Y <- factor(X[, 1] + runif(100) > 1)
pf <- probability_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
predict(pf, X[1:3, ], estimate.variance = TRUE)
#> $predictions
#>          FALSE      TRUE
#> [1,] 0.6609069 0.3390931
#> [2,] 0.6504459 0.3495541
#> [3,] 0.5021856 0.4978144
#> 
#> $variance.estimates
#>            FALSE        TRUE
#> [1,] 0.005784065 0.005784065
#> [2,] 0.007211067 0.007211067
#> [3,] 0.008153679 0.008153679
#> 
```
