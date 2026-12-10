# Coefficients of an `enet` fit

Coefficients of an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
coef(object, s = c("lambda.min", "lambda.1se"), ...)
```

## Arguments

- object:

  An `"enet"` object.

- s:

  `"lambda.min"` (default), `"lambda.1se"`, or one or more `lambda`
  values (interpolated linearly between path values).

- ...:

  Unused.

## Value

A named vector, intercept first, on the original scale of the
predictors; a matrix with one column per value for several numeric `s`.

## Examples

``` r
set.seed(3)
x <- matrix(rnorm(100 * 4), 100, 4)
fit <- enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1)
coef(fit)
#> (Intercept)          V1          V2          V3          V4 
#>   0.1602283   0.4115007   0.0000000   0.0000000   0.0000000 
```
