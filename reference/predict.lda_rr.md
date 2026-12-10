# Predict from a discriminant analysis fit

Posterior class probabilities or predicted classes from an
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
or
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
fit.

## Usage

``` r
# S3 method for class 'lda_rr'
predict(object, newdata, type = c("posterior", "class"), ...)

# S3 method for class 'qda_rr'
predict(object, newdata, type = c("posterior", "class"), ...)
```

## Arguments

- object:

  An `"lda_rr"` or `"qda_rr"` fit.

- newdata:

  A numeric matrix or data frame with the predictors used in the fit (by
  name for formula fits and data-frame fits with factor columns,
  otherwise by position). Missing values are filled with the column
  medians stored at fit time; a fit without stored medians returns `NA`
  for incomplete rows. An unseen factor level is an error.

- type:

  `"posterior"` (default) for the matrix of posterior probabilities, or
  `"class"` for the class with the largest posterior (the first such
  class in level order at an exact tie).

- ...:

  Unused.

## Value

For `type = "posterior"` a matrix with one row per row of `newdata` and
one column per class (in level order); for `type = "class"` a factor
with the levels of the training labels.

## Examples

``` r
fit <- lda(Species ~ ., data = iris)
head(predict(fit, iris))
#>      setosa   versicolor    virginica
#> [1,]      1 3.896358e-22 2.611168e-42
#> [2,]      1 7.217970e-18 5.042143e-37
#> [3,]      1 1.463849e-19 4.675932e-39
#> [4,]      1 1.268536e-16 3.566610e-35
#> [5,]      1 1.637387e-22 1.082605e-42
#> [6,]      1 3.883282e-21 4.566540e-40
head(predict(fit, iris, type = "class"))
#> [1] setosa setosa setosa setosa setosa setosa
#> Levels: setosa versicolor virginica
qfit <- qda(Species ~ ., data = iris)
head(predict(qfit, iris))
#>      setosa   versicolor    virginica
#> [1,]      1 4.918517e-26 2.981541e-41
#> [2,]      1 7.655808e-19 1.311032e-34
#> [3,]      1 1.552279e-21 3.380440e-36
#> [4,]      1 8.300396e-19 8.541858e-32
#> [5,]      1 3.365614e-27 2.010147e-41
#> [6,]      1 1.472533e-26 1.271928e-40
```
