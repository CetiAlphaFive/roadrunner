# Prediction data frames and tuning output

`as.data.frame` converts an `"frf.prediction"` to a data frame (as
ranger's `as.data.frame.ranger.prediction`), and `print` shows the
tuning output stored in `fit$tuning.output` (as grf's
`print.tuning_output`).

## Usage

``` r
# S3 method for class 'frf.prediction'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'frf_tuning_output'
print(x, tuning.quantiles = seq(0, 1, 0.2), ...)
```

## Arguments

- x:

  A `"frf.prediction"`, or a tuning output.

- row.names, optional:

  Unused (the generic's arguments).

- ...:

  Unused.

- tuning.quantiles:

  Quantiles of each tuned parameter by which the average error is shown.

## Value

`as.data.frame`: for survival, one column `time=<t>` per time of the
survival curves; for `type = "prob"`, one column per class; otherwise a
column `prediction`; plus `se` when present. `print`: `x`, invisibly.

## See also

[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
f <- frf(mpg ~ ., mtcars, num.trees = 50, num.threads = 1, seed = 1)
head(as.data.frame(predict(f, mtcars)))
#>   prediction
#> 1   20.70107
#> 2   20.70107
#> 3   23.95297
#> 4   20.08980
#> 5   17.51570
#> 6   18.22273
```
