# Predict from a classification tree

Drops each row of `newdata` down the tree. An observation whose level of
an unordered factor did not occur in a node's training data (so the
node's split does not place it) stops at that node and gets that node's
prediction, as in rpart. Levels never seen in training are an error.

## Usage

``` r
# S3 method for class 'cart'
predict(object, newdata, type = c("prob", "class"), ...)
```

## Arguments

- object:

  A `"cart"` fit.

- newdata:

  A data frame (or, for a matrix fit, a matrix) with the predictor
  columns, matched by name (by position for a matrix without column
  names). If missing, the predictions for the training rows are
  returned.

- type:

  `"prob"` (default): an `n x K` matrix of class probabilities, columns
  in level order; `"class"`: a factor of predicted classes.

- ...:

  Ignored.

## Value

A matrix (`type = "prob"`) or a factor (`type = "class"`).

## Details

Missing values in `newdata`: if the fit stored imputation values
(`na.action = "impute"` with missing values in training) they are filled
in; otherwise the rows with missing values get `NA` predictions. Either
way a warning is given.

## Examples

``` r
fit <- cart(Species ~ ., data = iris)
predict(fit, iris[c(1, 51, 101), ])
#>      setosa versicolor  virginica
#> [1,]      1 0.00000000 0.00000000
#> [2,]      0 0.90740741 0.09259259
#> [3,]      0 0.02173913 0.97826087
predict(fit, iris[c(1, 51, 101), ], type = "class")
#> [1] setosa     versicolor virginica 
#> Levels: setosa versicolor virginica
```
