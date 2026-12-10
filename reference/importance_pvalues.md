# P-values for variable importance

ranger's `importance_pvalues`: p-values for the variable importance of
an `"frf"` fit, by the method of Janitza et al. (2018) or of Altmann et
al. (2010).

## Usage

``` r
importance_pvalues(
  x,
  method = c("janitza", "altmann"),
  num.permutations = 100,
  formula = NULL,
  data = NULL,
  ...
)
```

## Arguments

- x:

  An `"frf"` fit grown with `importance`, or a
  [`holdoutRF()`](https://cetialphafive.github.io/roadrunner/reference/holdoutRF.md)
  fit.

- method:

  `"janitza"` (fast; the null distribution is built from the
  non-positive importances) or `"altmann"` (refits on permuted
  responses).

- num.permutations:

  Altmann: the number of permutations.

- formula, data:

  Altmann: the formula and data the fit was grown with.

- ...:

  Altmann: further arguments to
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  for the refits (not `seed`).

## Value

A matrix with one row per predictor and columns `importance` and
`pvalue`.

## Details

Janitza: with `m1` the negative importances and `m2` the zeros, the null
sample is `c(m1, -m1, m2)`, and a predictor's p-value is the share of
the null sample that is not smaller than its importance. The method
needs an importance that is unbiased under the null: the corrected
impurity importance (`importance = "impurity_corrected"` in
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md))
or the hold-out permutation importance of
[`holdoutRF()`](https://cetialphafive.github.io/roadrunner/reference/holdoutRF.md).
As in ranger, impurity importance is an error, permutation importance of
a single forest gives a warning, and so does a forest that is not a
classification forest.

Altmann: the response is permuted and the forest refitted
`num.permutations` times with the fit's `num.trees`, `mtry`,
`min.node.size`, `replace` and importance mode. The p-value is
`(#{null >= importance} + 1) / (num.permutations + 1)`. The permutations
and the refits' seeds derive from the fit's seed, so the result is
reproducible and does not use R's random numbers.

## References

Janitza, S., Celik, E. and Boulesteix, A.-L. (2018). A computationally
fast variable importance test for random forests for high-dimensional
data. *Advances in Data Analysis and Classification*, 12(4), 885–915.
[doi:10.1007/s11634-016-0276-4](https://doi.org/10.1007/s11634-016-0276-4)

Altmann, A., Toloşi, L., Sander, O. and Lengauer, T. (2010). Permutation
importance: a corrected feature importance measure. *Bioinformatics*,
26(10), 1340–1347.
[doi:10.1093/bioinformatics/btq134](https://doi.org/10.1093/bioinformatics/btq134)

Nembrini, S., König, I. R. and Wright, M. N. (2018). The revival of the
Gini importance? *Bioinformatics*, 34(21), 3711–3718.
[doi:10.1093/bioinformatics/bty373](https://doi.org/10.1093/bioinformatics/bty373)

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

## See also

[`holdoutRF()`](https://cetialphafive.github.io/roadrunner/reference/holdoutRF.md),
[`importance()`](https://cetialphafive.github.io/roadrunner/reference/importance.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)

## Examples

``` r
# Janitza: hold-out permutation importance, with noise predictors added
set.seed(1)
d <- data.frame(iris, noise = matrix(rnorm(150 * 6), 150))
h <- holdoutRF(Species ~ ., data = d, num.trees = 50, num.threads = 1, seed = 1)
importance_pvalues(h, "janitza")
#> Warning: Only few negative importance values found, inaccurate p-values. Consider the 'altmann' approach.
#>                 importance pvalue
#> Sepal.Length  6.332265e-02   0.00
#> Sepal.Width   2.423077e-02   0.00
#> Petal.Length  2.213355e-01   0.00
#> Petal.Width   2.841774e-01   0.00
#> noise.1       1.356838e-03   0.00
#> noise.2       5.128205e-04   0.25
#> noise.3       5.128205e-04   0.25
#> noise.4       3.846154e-04   0.25
#> noise.5      -1.100427e-03   1.00
#> noise.6      -8.547009e-05   0.75

# Altmann: permutations of the response
f <- frf(Species ~ ., data = iris, num.trees = 50, importance = "permutation",
         num.threads = 1, seed = 1)
importance_pvalues(f, "altmann", num.permutations = 10, formula = Species ~ .,
                   data = iris, num.threads = 1)
#>              importance     pvalue
#> Sepal.Length 0.05130503 0.09090909
#> Sepal.Width  0.01386163 0.18181818
#> Petal.Length 0.30319068 0.09090909
#> Petal.Width  0.28814507 0.09090909
```
