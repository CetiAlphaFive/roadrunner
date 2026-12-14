# Forest weights

The forest's kernel weights (grf's `get_forest_weights`): for each test
row, the weight of each training row, from the training rows that share
its leaves.

## Usage

``` r
get_forest_weights(forest, newdata = NULL, num.threads = NULL)
```

## Arguments

- forest:

  An `"frf"` fit grown with `keep.data = TRUE`, or a
  `"multi_regression_frf"` or `"ll_regression_frf"` fit.

- newdata:

  Test rows (as `predict`'s `data`). `NULL`: the training rows, out of
  bag (each row uses only the trees that did not draw it).

- num.threads:

  Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
  when that is set and every core otherwise.

## Value

A sparse `Matrix::dgCMatrix`, test rows x training rows (the rows
trained on). Needs the Matrix package.

## Details

For test row i, a tree whose leaf for i holds estimation rows L (the
in-bag rows, or with honesty the estimation half) gives row j in L the
weight \\w_j / \sum\_{L} w\\, with \\w_j\\ its in-bag count. The weights
are averaged over those trees (out of bag: the trees where i is out of
bag); a row with no such tree has no weights. Each row sums to one. For
an unweighted regression forest `W %*% y` is the prediction (or the
out-of-bag prediction). Sample weights do not enter the weights, as in
grf. The trees' samples are regenerated from the seed. The result is the
same for any number of threads.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`merge_forests()`](https://cetialphafive.github.io/roadrunner/reference/merge_forests.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
if (requireNamespace("Matrix", quietly = TRUE)) {
  f <- frf(mpg ~ ., data = mtcars, num.trees = 50, keep.data = TRUE, num.threads = 1,
           seed = 1)
  W <- get_forest_weights(f, mtcars[1:3, ])
  as.vector(W %*% mtcars$mpg)
  predict(f, mtcars[1:3, ])$predictions
}
#> [1] 20.70107 20.70107 23.95297
```
