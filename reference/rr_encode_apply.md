# Replay a stored factor encoding on new data

Applies an `encoding_info` recipe produced by
[`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
to new data, reproducing the training-time columns in the same order.
The result is length-preserving; an out-of-vocabulary factor level
triggers an error. Means encoding uses the full-sample level means
stored at fit time (predict has no folds).

## Usage

``` r
rr_encode_apply(newdata, encoding_info, prefix = "encode")
```

## Arguments

- newdata:

  A data frame containing at least the original columns.

- encoding_info:

  The recipe returned by
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).

- prefix:

  Label used in error / warning messages.

## Value

A list with `x`, the encoded numeric matrix for `newdata`.

## See also

[`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)

## Examples

``` r
df  <- data.frame(z = rnorm(20),
                  g = factor(sample(c("a", "b", "c"), 20, TRUE)))
enc <- rr_encode_factors(df, mode = "means")
new <- data.frame(z = rnorm(3),
                  g = factor(c("a", "b", "c"), levels = c("a", "b", "c")))
rr_encode_apply(new, enc$encoding_info)$x
#>             z   g_mean_z
#> 1 -0.69778164  0.7082566
#> 2  1.47519067  0.1210886
#> 3 -0.04422838 -0.3551784
```
