# Predictions from a support vector machine

Predictions from a support vector machine

## Usage

``` r
# S3 method for class 'svm_rr'
predict(
  object,
  newdata,
  type = c("response", "decision", "votes", "prob"),
  ...
)
```

## Arguments

- object:

  A fit from
  [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md).

- newdata:

  New predictors, in the form used for fitting.

- type:

  `"response"` (default): the predicted class (a factor) or the
  predicted value. `"decision"`: the decision values, one column per
  pair of classes (positive values favour the first class of the pair).
  `"votes"`: the number of pairs each class wins. `"prob"`: class
  probabilities, for a two-class fit with `probability = TRUE`.

- ...:

  Unused.

## Value

A factor, a numeric vector or a matrix, by `type`. Rows of `newdata`
with a missing value get `NA` unless the fit stored fill values
(`na.action = "impute"` with missing values at training).

## Examples

``` r
fit <- svm(Species ~ ., data = iris, nthreads = 1)
head(predict(fit, iris, type = "decision"))
#>      setosa/versicolor setosa/virginica versicolor/virginica
#> [1,]          1.196247         1.091361            0.6702824
#> [2,]          1.064734         1.055887            0.8476551
#> [3,]          1.181203         1.074188            0.6432460
#> [4,]          1.111137         1.052714            0.6774303
#> [5,]          1.185497         1.093931            0.5581349
#> [6,]          1.081077         1.094094            0.5534007
```
