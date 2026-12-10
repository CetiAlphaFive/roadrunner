# Case-specific random forests

ranger's `csrf` (Xu et al. 2016): for each test row, a forest whose rows
are drawn with probability proportional to how often they share a
terminal node with that row in a first forest.

## Usage

``` r
csrf(
  formula,
  training_data,
  test_data,
  params1 = list(),
  params2 = list(),
  verbose = FALSE
)
```

## Arguments

- formula:

  The model formula.

- training_data, test_data:

  Data frames.

- params1:

  A list of further
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  arguments for the first (proximity) forest.

- params2:

  A list of further
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  arguments for the case-specific forests.

- verbose:

  Print progress.

## Value

The predictions for `test_data`: a numeric vector for regression, a
factor for classification.

## Details

The case weights of test row i are `c / sum(c)`, where `c[j]` counts the
trees of the first forest in which training row j falls in the same
terminal node as row i. The random numbers come from `seed` in `params1`
and `params2` (or, without it, from R's).

## References

Xu, R., Nettleton, D. and Nordman, D. J. (2016). Case-specific random
forests. *Journal of Computational and Graphical Statistics*, 25(1),
49–65.
[doi:10.1080/10618600.2014.983641](https://doi.org/10.1080/10618600.2014.983641)

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
csrf(mpg ~ ., mtcars[1:25, ], mtcars[26:28, ],
     params1 = list(num.trees = 20, num.threads = 1, seed = 1),
     params2 = list(num.trees = 10, num.threads = 1, seed = 2))
#> [1] 32.26591 29.55571 26.17567
```
