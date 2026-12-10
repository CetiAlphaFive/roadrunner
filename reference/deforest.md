# Remove trees from a forest

ranger's `deforest`: returns the fit with some of its trees removed.
Methods exist for every forest type of the package.

## Usage

``` r
deforest(object, which.trees = NULL, ...)

# S3 method for class 'frf'
deforest(object, which.trees = NULL, warn = TRUE, ...)

# S3 method for class 'quantile_frf'
deforest(object, which.trees = NULL, warn = TRUE, ...)

# S3 method for class 'survival_frf'
deforest(object, which.trees = NULL, warn = TRUE, ...)

# S3 method for class 'deforest.frf'
print(x, ...)

# S3 method for class 'deforest.quantile_frf'
print(x, ...)

# S3 method for class 'deforest.survival_frf'
print(x, ...)

# S3 method for class 'multi_regression_frf'
deforest(object, which.trees = NULL, warn = TRUE, ...)

# S3 method for class 'll_regression_frf'
deforest(object, which.trees = NULL, warn = TRUE, ...)

# S3 method for class 'deforest.multi_regression_frf'
print(x, ...)

# S3 method for class 'deforest.ll_regression_frf'
print(x, ...)
```

## Arguments

- object, x:

  An `"frf"`, `"quantile_frf"`, `"survival_frf"`,
  `"multi_regression_frf"` or `"ll_regression_frf"` fit.

- which.trees:

  The numbers of the trees to remove (`NULL`: none). At least one tree
  must remain.

- ...:

  Ignored.

- warn:

  Warn that the out-of-bag components are no longer available.

## Value

The fit with the remaining trees, of class `c("deforest.frf", ...)`. As
in ranger, the out-of-bag predictions, errors and variable importance
are `NA`. CI groups (`ci.group.size`) survive only if each is wholly
kept or wholly removed; otherwise `ci.group.size` becomes 1. A
multi-output regression fit's
[`predict()`](https://rdrr.io/r/stats/predict.html) without new data
recomputes the out-of-bag estimates over the remaining trees (class
`"deforest.<class>"`).

## See also

[`merge_forests()`](https://cetialphafive.github.io/roadrunner/reference/merge_forests.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 20, num.threads = 1, seed = 1)
d <- deforest(f, 11:20, warn = FALSE)
identical(predict(d, mtcars)$predictions, predict(f, mtcars, num.trees = 10)$predictions)
#> [1] TRUE
```
