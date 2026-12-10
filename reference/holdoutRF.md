# Hold-out random forests

ranger's `holdoutRF`: two forests, each grown on a random half of the
data, whose permutation importance is measured on the other half
(Janitza et al. 2018). The average is the hold-out variable importance,
for
[`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md)
with `method = "janitza"`.

## Usage

``` r
holdoutRF(...)
```

## Arguments

- ...:

  Arguments to
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  except `case.weights`, `holdout`, `importance` and `replace`, which
  holdoutRF sets.

## Value

An object of class `"holdoutRF"`: a list with the two forests `rf1` and
`rf2`, `variable.importance` (their mean), `treetype` and
`importance.mode`.

## Details

Each row goes to one half with probability 1/2. The halves and the two
forests' seeds are derived from `seed` (in `...`; drawn from R's random
numbers when `NULL`), so the result is reproducible. Each forest is
`frf(..., importance = "permutation", case.weights = w, replace = FALSE, holdout = TRUE)`
with `w` the indicator of its half.

## References

Janitza, S., Celik, E. and Boulesteix, A.-L. (2018). A computationally
fast variable importance test for random forests for high-dimensional
data. *Advances in Data Analysis and Classification*, 12(4), 885–915.
[doi:10.1007/s11634-016-0276-4](https://doi.org/10.1007/s11634-016-0276-4)

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

## See also

[`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
h <- holdoutRF(Species ~ ., data = iris, num.trees = 50, num.threads = 1, seed = 1)
h$variable.importance
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>  0.029262821  0.003910256  0.306485043  0.326581197 
```
