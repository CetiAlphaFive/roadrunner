# Predict with a random ferns fit

Predict with a random ferns fit

## Usage

``` r
# S3 method for class 'ferns'
predict(
  object,
  newdata = NULL,
  type = c("class", "scores", "prob"),
  calibration = c("logistic", "isotonic"),
  ...
)
```

## Arguments

- object:

  A `"ferns"` fit.

- newdata:

  Predictors for new rows: a data frame (or, for a fit on a matrix, a
  matrix) with the training columns. Columns are matched by name when
  the fit has column names. Factor levels are matched by label; a level
  not seen in training is an error. Missing values are allowed and fail
  every test (see
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)).
  `NULL` (the default) returns the out-of-bag predictions for the
  training rows, computed during the fit.

- type:

  `"class"` for a factor of predicted classes, `"scores"` for an `n` x
  `C` matrix of class scores with columns in class order, or `"prob"`
  for an `n` x `C` matrix of class probabilities. For new rows the
  scores are means over all ferns; out-of-bag scores are sums over the
  ferns for which the row was out of bag (`NA` for a row never out of
  bag). See
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md).

- calibration:

  For `type = "prob"`, how scores become probabilities: `"logistic"`
  (the default) or `"isotonic"`. See the Probabilities section.

- ...:

  Ignored.

## Value

A factor of classes, or a numeric matrix of scores or of probabilities.

## Details

Prediction for new rows runs on the number of threads of the fit
(`object$nthreads_used`); the result does not depend on it.

## Probabilities

Fern scores are log ratios, not probabilities, and exponentiating them
treats the ferns as independent, which gives probabilities very close to
0 and 1. `type = "prob"` calibrates the scores instead, on the
out-of-bag scores of the training rows (divided by the number of ferns
behind each, to put them on the scale of new-row scores), which come
from ferns that did not see the row. Nothing is added to the fit: the
calibration is computed from `oob_scores`, `oob_n` and `y` when
[`predict()`](https://rdrr.io/r/stats/predict.html) is called.

With two classes the difference of the two scores is calibrated against
the class. With more, each class's score minus the largest of the others
is calibrated against that class and the rows are rescaled to sum to
one. `"logistic"` fits a logistic curve with an intercept and a slope
(Platt 1999); `"isotonic"` fits a non-decreasing step function (Zadrozny
and Elkan 2002), which follows the data more closely, needs more rows,
and is interpolated linearly between its steps. Both stay strictly
between 0 and 1, and neither reverses the order of the scores: the
logistic slope is held at zero or above, so out-of-bag scores that point
the wrong way give the class share for every row, not a reversed curve.

The scores remove each class's share of the sample and the calibration
puts it back, so with unbalanced classes the most probable class can
differ from `type = "class"`, which is the class with the largest score.
Out-of-bag scores use about a third of the ferns and are noisier than
new-row scores, which makes the probabilities for new rows slightly
conservative. With no `newdata` the out-of-bag rows are calibrated on
themselves, which matters little for `"logistic"` (two parameters) and
more for `"isotonic"`; rows never out of bag get `NA`.

## References

Platt, J. (1999). Probabilistic outputs for support vector machines and
comparisons to regularized likelihood methods. In *Advances in Large
Margin Classifiers*, 61-74. MIT Press.

Zadrozny, B. and Elkan, C. (2002). Transforming classifier scores into
accurate multiclass probability estimates. *Proceedings of KDD*,
694-699.

## Examples

``` r
fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
table(predict(fit), iris$Species)              # out of bag
#>             
#>              setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         45         4
#>   virginica       0          5        46
predict(fit, iris[1:3, ], type = "scores")
#>         setosa versicolor virginica
#> [1,] 1.0123675  -2.174003 -2.462309
#> [2,] 0.9141055  -1.776352 -2.170959
#> [3,] 0.9922989  -2.038320 -2.271821
predict(fit, iris[c(1, 51, 101), ], type = "prob")
#>           setosa   versicolor    virginica
#> [1,] 0.999242636 0.0005244819 0.0002328825
#> [2,] 0.014307211 0.7612763109 0.2244164785
#> [3,] 0.006740926 0.0207173702 0.9725417036
```
