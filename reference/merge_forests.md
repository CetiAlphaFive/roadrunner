# Merge forests

grf's `merge_forests`: one forest from the trees of several forests
grown on the same data.

## Usage

``` r
merge_forests(forest_list, compute.oob.predictions = TRUE)
```

## Arguments

- forest_list:

  A list of fits of one class (`"frf"`, `"quantile_frf"`,
  `"multi_regression_frf"` or `"ll_regression_frf"`), grown on the same
  data with the same sampling options (`replace`, `sample.fraction`,
  honesty, `ci.group.size`, clusters).

- compute.oob.predictions:

  Recompute the out-of-bag predictions and errors of the merged forest
  (an `"frf"` fit needs `keep.data = TRUE`); with `FALSE` they are
  `NULL`.

## Value

The first fit with all the trees, in list order. The trees keep their
own seeds, so the out-of-bag values and
[`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)
use each tree's own sample. Variable importance is `NA`.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`deforest()`](https://cetialphafive.github.io/roadrunner/reference/deforest.md),
[`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)

## Examples

``` r
f1 <- frf(mpg ~ ., data = mtcars, num.trees = 20, keep.data = TRUE, num.threads = 1, seed = 1)
f2 <- frf(mpg ~ ., data = mtcars, num.trees = 30, keep.data = TRUE, num.threads = 1, seed = 2)
m <- merge_forests(list(f1, f2))
m$num.trees
#> [1] 50
m$prediction.error
#> [1] 6.189307
```
