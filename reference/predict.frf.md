# Predict with an frf forest

Predictions from an `"frf"` forest, for new data or out of bag: class
labels, class probabilities, regression means, survival curves, terminal
node ids, per-tree predictions, quantiles (with `quantreg = TRUE`),
standard errors (infinitesimal jackknife or jackknife-after-bootstrap),
grf's little-bag variance estimates and grf's local linear correction.

## Usage

``` r
# S3 method for class 'frf'
predict(
  object,
  data,
  type = c("response", "prob", "terminalNodes", "quantiles", "se"),
  num.threads = NULL,
  ...,
  estimate.variance = FALSE,
  predict.all = FALSE,
  num.trees = object$num.trees,
  quantiles = c(0.1, 0.5, 0.9),
  what = NULL,
  linear.correction.variables = NULL,
  ll.lambda = NULL,
  ll.weight.penalty = FALSE,
  se.method = c("infjack", "jack"),
  newdata = NULL,
  seed = NULL,
  verbose = TRUE
)

# S3 method for class 'frf.prediction'
print(x, ...)
```

## Arguments

- object:

  A `"frf"` object.

- data:

  New data: a matrix or data frame with the training predictors. Missing
  values (`NA`, `NaN`) follow each split's stored direction; infinite
  values are allowed. Columns are matched by name; a predictor missing
  from named data is an error. Data without column names (or named data
  when the fit was trained on an unnamed matrix) are matched by position
  and must have one column per predictor. Factor, ordered and character
  columns are matched to the training levels by name, and a value that
  is not a training level counts as missing; a numeric column for an
  ordered predictor is its level index. If `data` is missing, the
  out-of-bag predictions stored by the fit are returned (as grf's
  `predict` without new data): `predictions` (or the vote fractions with
  `type = "prob"`), `probabilities`, and with `estimate.variance = TRUE`
  the out-of-bag variance estimates. This needs a fit with
  `oob.error = TRUE`.

- type:

  `"response"` (class or mean), `"prob"` (vote fractions, or the
  averaged leaf proportions of a probability forest; classification
  only) or `"terminalNodes"` (as ranger: an n x `num.trees` integer
  matrix of each row's leaf in each tree, 0-based node ids as in
  [`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md))
  or `"quantiles"` (quantile regression forest, for a fit with
  `quantreg = TRUE`; without `data`, out of bag, which needs
  `keep.inbag = TRUE` in the fit) or `"se"` (standard errors, as ranger:
  regression, or per class for a probability forest; needs `data` and
  `keep.inbag = TRUE` in the fit; the result has `predictions`, the mean
  of the tree predictions, and `se`).

- num.threads:

  Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
  when that is set and every core otherwise.

- ...:

  Unused: `predict` warns, naming any argument given here.

- estimate.variance:

  Also return `variance.estimates` (grf's little-bags variance; needs a
  regression forest grown with `ci.group.size >= 2`).

- predict.all:

  `TRUE` returns one prediction per tree (ranger): an n x `num.trees`
  matrix of the leaf values, or for classification of the 1-based class
  indices; `NA` where the leaf is empty (honesty). For a probability
  forest, an n x classes x `num.trees` array of the leaf class
  proportions. For a survival forest, `chf` and `survival` are n x times
  x `num.trees` arrays of the trees' leaf curves (ranger).

- num.trees:

  Predict with the first `num.trees` trees only (ranger); the same as
  `predict(deforest(object, (num.trees + 1):object$num.trees), data)`.

- quantiles:

  With `type = "quantiles"`: the probabilities, in \[0, 1\]. Each is R's
  type-7 `quantile` of the row's leaf values over the trees.

- what:

  With `type = "quantiles"`: `NULL`, or a function applied to each row's
  leaf values (a numeric vector) in place of `quantile`; it must return
  a numeric vector of the same length for every row, and the result has
  one row per observation.

- linear.correction.variables:

  `NULL` (no correction), or the predictors (column numbers) of grf's
  local linear correction: each prediction is then the intercept of a
  ridge regression of the training outcome on these predictors, centred
  at the test point and weighted by the forest weights
  ([`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)).
  Needs a regression forest grown with `keep.data = TRUE` and without
  sample weights; the variables must be numeric. The result also carries
  `ll.lambda`.

- ll.lambda:

  The ridge penalty; `NULL` chooses it from grf's path by the out-of-bag
  error of the corrected predictions.

- ll.weight.penalty:

  Scale the penalty by each variable's weighted second moment (grf's
  covariance penalty) instead of the average diagonal.

- se.method:

  For `type = "se"`: `"infjack"` (the infinitesimal jackknife for
  bagging with Wager, Hastie and Efron's Monte Carlo bias correction and
  empirical Bayes calibration, whose half-forest draw comes from the
  fit's seed) or `"jack"` (the bias-corrected jackknife-after-bootstrap;
  regression only).

- newdata:

  grf's name for `data`; give one of the two.

- seed, verbose:

  ranger's arguments, accepted and unused (frf's class ties are already
  deterministic, and it prints no progress).

- x:

  A `"frf.prediction"` object.

## Value

An object of class `"frf.prediction"`. For a survival forest (ranger's)
it holds `unique.death.times`, `chf` (the cumulative hazard, one row per
observation and one column per time: the mean of the trees' leaf
Nelson-Aalen curves) and `survival` (`exp(-chf)`). Otherwise it has
elements `predictions` and, for classification, `probabilities` (the
vote fractions, or for a forest grown with `probability = TRUE` the leaf
class proportions averaged over the trees, whatever `type`). For an
honest forest (`honesty = TRUE`) a tree whose leaf for the row is empty
gives no prediction: the mean, vote and vote fractions are over the
other trees, and a row no tree predicts is `NA`. A forest grown with
sample weights predicts grf's ratio of weighted averages over the trees.
Every prediction object carries `num.trees`,
`num.independent.variables`, `num.samples`, `treetype` and `type`.
Without `data`, a regression fit that stores grf's `debiased.error` and
`excess.error` (`replace = FALSE`) returns them too.

## References

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

Wager, S., Hastie, T. and Efron, B. (2014). Confidence intervals for
random forests: the jackknife and the infinitesimal jackknife. *Journal
of Machine Learning Research*, 15, 1625–1651.

Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine
Learning Research*, 7, 983–999.

Friedberg, R., Tibshirani, J., Athey, S. and Wager, S. (2021). Local
linear forests. *Journal of Computational and Graphical Statistics*,
30(2), 503–517.
[doi:10.1080/10618600.2020.1831930](https://doi.org/10.1080/10618600.2020.1831930)

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`as.data.frame.frf.prediction()`](https://cetialphafive.github.io/roadrunner/reference/as.data.frame.frf.prediction.md),
[`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md),
[`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1)
predict(f, mtcars)$predictions
#>  [1] 20.70107 20.70107 23.95297 20.08980 17.51570 18.22273 14.52957 23.48753
#>  [9] 22.71260 18.94693 18.88463 16.39606 16.35239 15.98289 11.72222 11.39407
#> [17] 13.59520 29.87738 30.25151 30.69544 22.38773 15.91070 16.32837 14.50380
#> [25] 17.69337 29.33487 26.14697 27.38177 16.86903 20.28790 15.26293 22.14233
head(predict(f)$predictions)  # out of bag
#> [1] 19.97500 20.36858 24.99647 18.59794 16.06889 18.23714
predict(f, mtcars[1:3, ], type = "terminalNodes")$predictions[, 1:5]
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]   19   13    5   16   12
#> [2,]   19   13    5   16   12
#> [3,]    7   16    3   15    6
rowMeans(predict(f, mtcars[1:3, ], predict.all = TRUE)$predictions)
#> [1] 20.70107 20.70107 23.95297
predict(f, mtcars[1:3, ], num.trees = 10)$predictions
#> [1] 20.61667 20.61667 25.82583
q <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1,
         quantreg = TRUE)
predict(q, mtcars[1:3, ], type = "quantiles")$predictions
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> [1,]         19.06          21.0         21.63
#> [2,]         19.06          21.0         21.63
#> [3,]         21.40          22.8         32.40
predict(q, mtcars[1:3, ], type = "quantiles", what = function(v) sd(v))$predictions
#>          [,1]
#> [1,] 1.687056
#> [2,] 1.687056
#> [3,] 4.329184
fl <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1,
          keep.data = TRUE)
predict(fl, mtcars[1:3, ], linear.correction.variables = c(3, 4), ll.lambda = 0.1)
#> frf prediction
#> 
#> Type:                             Regression 
#> Sample size:                      3 
#> Number of trees:                  50 
```
