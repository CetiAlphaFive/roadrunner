# Time points of a survival forest

ranger's `timepoints`: the times at which an
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
survival forest, or its prediction, estimates the cumulative hazard
(`unique.death.times`).

## Usage

``` r
timepoints(x, ...)

# S3 method for class 'frf'
timepoints(x, ...)

# S3 method for class 'frf.prediction'
timepoints(x, ...)
```

## Arguments

- x:

  A survival `"frf"` fit or its prediction.

- ...:

  Ignored.

## Value

The vector of time points.

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md),
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)

## Examples

``` r
set.seed(1)
n <- 200
x <- data.frame(a = rnorm(n), b = rnorm(n))
tm <- rexp(n, exp(x$a))
cens <- rexp(n, 0.5)
y <- structure(cbind(time = pmin(tm, cens), status = as.numeric(tm <= cens)),
               type = "right", class = "Surv")
f <- frf(x = x, y = y, num.trees = 50, num.threads = 1, seed = 1)
head(timepoints(f))
#> [1] 0.0004059628 0.0038929038 0.0100258812 0.0107582495 0.0153702951
#> [6] 0.0165340622
p <- predict(f, x[1:2, ])
dim(p$survival)
#> [1]   2 138
```
