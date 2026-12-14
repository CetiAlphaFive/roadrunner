# Survival forest (grf)

grf's survival forest (grf's `survival_forest`): trees split with the
logrank statistic (grf's exact or accelerated rule, each child keeping
at least `ceiling(alpha * n)` of the node's failures); the survival
curve of an observation is the Kaplan-Meier or Nelson-Aalen estimate of
the training data under the forest weights
([`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md))
times the sample weights, on the grid `failure.times`.

## Usage

``` r
survival_frf(
  X,
  Y,
  D,
  failure.times = NULL,
  num.trees = 1000,
  sample.weights = NULL,
  clusters = NULL,
  equalize.cluster.weights = FALSE,
  sample.fraction = 0.5,
  mtry = NULL,
  min.node.size = 15,
  honesty = TRUE,
  honesty.fraction = 0.5,
  honesty.prune.leaves = TRUE,
  alpha = 0.05,
  prediction.type = c("Kaplan-Meier", "Nelson-Aalen"),
  compute.oob.predictions = TRUE,
  fast.logrank = FALSE,
  poisson.mtry = TRUE,
  max.depth = NULL,
  max.bins = NULL,
  na.action = "na.learn",
  respect.unordered.factors = "partition",
  num.threads = NULL,
  seed = NULL
)

# S3 method for class 'survival_frf'
predict(
  object,
  newdata = NULL,
  failure.times = NULL,
  prediction.times = c("curve", "time"),
  prediction.type = c("Kaplan-Meier", "Nelson-Aalen"),
  num.threads = NULL,
  ...
)

# S3 method for class 'survival_frf'
print(x, ...)
```

## Arguments

- X:

  Predictors: a numeric matrix or a data frame (factors as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)).
  Missing values are allowed (`na.action`).

- Y:

  Event or censoring times, non-negative.

- D:

  Event indicator: 1 = event (failure), 0 = censored.

- failure.times:

  The grid of the curves: `NULL` (the unique event times) or an
  increasing vector.

- num.trees:

  Number of trees.

- sample.weights:

  Weights of the training rows in the curves (not in the splits).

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

  Each child must keep at least `max(ceiling(alpha * n), 1)` of the
  node's failures (n: the node's rows).

- prediction.type:

  Kaplan-Meier or Nelson-Aalen curves (the fit's default type for
  `predict`).

- compute.oob.predictions:

  Store the out-of-bag curves as `predictions`.

- fast.logrank:

  Use grf's accelerated logrank approximation.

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

  A `"survival_frf"` fit.

- newdata:

  New predictors; `NULL` gives out-of-bag predictions.

- prediction.times:

  `"curve"`: each row's curve at every time of `failure.times`;
  `"time"`: row i at `failure.times[i]` only.

- ...:

  Unused (`predict` warns, naming any argument given here).

## Value

`survival_frf` returns an object of class `"survival_frf"` with, among
others, `predictions` (the out-of-bag curves, one row per observation
and one column per failure time) and `failure.times`. `predict` returns
`list(predictions, failure.times)`; times before the first failure time
are 1, and a row without forest weights is `NA`.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008).
Random survival forests. *The Annals of Applied Statistics*, 2(3),
841–860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md)

## Examples

``` r
set.seed(1)
n <- 300
X <- matrix(rnorm(n * 3), n, 3)
tm <- rexp(n, exp(X[, 1]))
cens <- rexp(n, 0.5)
Y <- pmin(tm, cens)
D <- as.integer(tm <= cens)
s <- survival_frf(X, Y, D, num.trees = 50, num.threads = 1, seed = 1)
p <- predict(s, X[1:3, ], failure.times = c(0.5, 1, 2))
p$predictions
#>           [,1]      [,2]      [,3]
#> [1,] 0.7995147 0.6288350 0.4958268
#> [2,] 0.4997322 0.2820397 0.1689779
#> [3,] 0.7806331 0.6338919 0.4408997
```
