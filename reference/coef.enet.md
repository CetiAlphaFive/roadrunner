# Coefficients of an `enet` fit

Coefficients of an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
coef(object, s = NULL, gamma = NULL, exact = FALSE, ...)
```

## Arguments

- object:

  An `"enet"` object.

- s:

  `"lambda.min"` (default), `"lambda.1se"`, or one or more `lambda`
  values (interpolated linearly between path values). For a fit without
  cross-validation the default is every `lambda` of the path.

- gamma:

  For a fit with `relax = TRUE`, the share of the penalised fit in the
  mix with the unpenalised refit; see
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md).

- exact, ...:

  As in
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md):
  `exact = TRUE` refits at the given `s`, with the training data passed
  again.

## Value

A named vector, intercept first, on the original scale of the
predictors; a matrix with one column per value for several `s`. A fit
with several classes or responses gives a matrix with one column for
each, and for several `s` a list of matrices, one per class or response.
The intercept of a Cox model is zero.

## Examples

``` r
set.seed(3)
x <- matrix(rnorm(100 * 4), 100, 4)
fit <- enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1)
coef(fit)
#> (Intercept)          V1          V2          V3          V4 
#>   0.1602283   0.4115007   0.0000000   0.0000000   0.0000000 
```
