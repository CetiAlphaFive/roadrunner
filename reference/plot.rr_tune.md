# Plot a search

The first panel shows the metric of each trial and the best so far; the
others show it against each setting. Hollow points are trials that were
stopped early.

## Usage

``` r
# S3 method for class 'rr_tune'
plot(x, ...)
```

## Arguments

- x:

  A result of
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  or the `$tuning` element of a tuned fit.

- ...:

  Unused.

## Value

`x`, invisibly.

## Examples

``` r
x <- matrix(rnorm(200 * 3), 200)
tn <- rr_tune("cart", x, factor(x[, 1] > 0), trials = 12, seed = 1)
plot(tn)
```
