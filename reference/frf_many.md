# Many forests on the same predictors, one per label vector

Fits one classification or probability forest for each of several label
vectors on the same predictors and returns the out-of-bag class
probabilities of each. The work that depends on the predictors only is
done once, the fits run side by side on threads (each fit on one
thread), and no forest is stored. This is the fast way to refit a forest
on permuted or resampled labels.

## Usage

``` r
frf_many(
  x,
  y,
  seeds = NULL,
  num.trees = 500,
  mtry = NULL,
  min.node.size = NULL,
  min.bucket = 1,
  max.depth = NULL,
  replace = TRUE,
  sample.fraction = NULL,
  max.bins = NULL,
  splitrule = NULL,
  num.random.splits = 1,
  probability = TRUE,
  na.action = "na.learn",
  respect.unordered.factors = "partition",
  num.threads = NULL
)
```

## Arguments

- x:

  Predictors, as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md):
  a numeric matrix, or a data frame whose columns are numeric, logical,
  factor, ordered factor or character. Missing values are handled as
  `na.action` says.

- y:

  The label vectors, without missing values: a data frame or list of
  factors that all have the same levels (character and logical vectors
  are converted with [`factor()`](https://rdrr.io/r/base/factor.html)),
  a single factor, or a matrix with one column per fit, whose classes
  are the sorted distinct values of the whole matrix.

- seeds:

  One whole number per fit, the `seed` of that fit. With `NULL` they are
  drawn from R's random number generator, one after the other, as
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  draws its own seed.

- num.trees, mtry, min.node.size, max.depth, replace, max.bins,
  num.random.splits:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  with the same defaults.

- min.bucket, sample.fraction:

  As in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  a single value each (the class-wise forms are not supported).

- splitrule:

  `NULL` or `"gini"` (the default rule), or `"extratrees"`.

- probability:

  `TRUE` (default) for probability forests, whose out-of-bag
  probabilities average the class proportions of the leaves; `FALSE` for
  classification forests, whose out-of-bag probabilities are vote
  fractions.

- na.action:

  `"na.learn"` (default), `"na.omit"` or `"na.fail"`, as in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  applied to the missing values of `x`. With `"na.omit"` the result has
  a row for each kept row of `x` and the dropped rows are in its
  `"na.action"` attribute.

- respect.unordered.factors:

  `"partition"` (default) or `"ignore"`. `"order"` orders the levels by
  the labels, so it differs between fits and is not supported.

- num.threads:

  Number of threads; `NULL` (default) uses
  `getOption("roadrunner.nthreads")` when that is set and every core
  otherwise. The result does not depend on it.

## Value

An array of out-of-bag class probabilities with one row per observation,
one column per class (in level order) and one slice per label vector. A
row that was never out of bag in a fit is `NA` in that slice.

## Details

Fit `b` is the forest
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
grows from the same arguments: `frf_many(x, y, seeds, ...)[, , b]` is
identical to
`frf(x = x, y = y[[b]], seed = seeds[b], probability = TRUE, ...)$probabilities`,
for every `num.threads`.

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(200 * 4), 200, dimnames = list(NULL, paste0("x", 1:4)))
labels <- factor(ifelse(x[, 1] + rnorm(200) > 0, "a", "b"))
# the data and three permutations of the labels
y <- data.frame(labels, sample(labels), sample(labels), sample(labels))
p <- frf_many(x, y, seeds = 1:4, num.trees = 50, num.threads = 2)
dim(p)
#> [1] 200   2   4
one <- frf(x = x, y = y[[2]], seed = 2, num.trees = 50, probability = TRUE,
           num.threads = 1)
identical(unname(p[, , 2]), unname(one$probabilities))
#> [1] TRUE
```
