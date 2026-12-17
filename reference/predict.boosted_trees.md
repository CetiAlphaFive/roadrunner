# Predictions of boosted trees

Predictions of boosted trees

## Usage

``` r
# S3 method for class 'boosted_trees'
predict(
  object,
  newdata,
  type = c("response", "link", "class"),
  ntree_end = NULL,
  nthreads = 0L,
  ...
)
```

## Arguments

- object:

  A fit of
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md).

- newdata:

  Data with the predictors of the fit (columns are matched by name).

- type:

  `"response"`: the value for a numeric response and the probability of
  the second level for a binary one. `"link"`: the raw sum of the trees.
  `"class"`: the more probable level.

- ntree_end:

  Use the first this many trees (default: all).

- nthreads:

  Number of threads, as in
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md).

- ...:

  Unused.

## Value

A numeric vector, or a factor for `type = "class"`.
