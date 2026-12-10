# Predict with a random ferns fit

Predict with a random ferns fit

## Usage

``` r
# S3 method for class 'ferns'
predict(object, newdata = NULL, type = c("class", "scores"), ...)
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

  `"class"` for a factor of predicted classes, or `"scores"` for an `n`
  x `C` matrix of class scores with columns in class order. For new rows
  the scores are means over all ferns; out-of-bag scores are sums over
  the ferns for which the row was out of bag (`NA` for a row never out
  of bag). See
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md).

- ...:

  Ignored.

## Value

A factor of classes, or a numeric matrix of scores.

## Details

Prediction for new rows runs on the number of threads of the fit
(`object$nthreads_used`); the result does not depend on it.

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
```
