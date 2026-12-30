# Highly adaptive lasso

`hal()` fits the highly adaptive lasso of Benkeser and van der Laan
(2016): a lasso over a large set of simple basis functions made from the
data. With `smoothness = 0` a basis function is an indicator
`x1 >= u1 & x2 >= u2 ...` and the fit is piecewise constant; with
`smoothness = 1` it is a product of ramps
`pmax(x1 - u1, 0) * pmax(x2 - u2, 0) ...` and the fit is piecewise
(multi)linear. The knots `u` are taken from the data. The lasso is
fitted by
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
which also chooses the penalty by cross-validation.

## Usage

``` r
hal(x, ...)

# S3 method for class 'formula'
hal(x, data = NULL, ...)

# Default S3 method
hal(
  x,
  y,
  max_degree = NULL,
  smoothness = 1L,
  num_knots = NULL,
  scale = TRUE,
  family = NULL,
  nfolds = 10L,
  foldid = NULL,
  lambda = NULL,
  nlambda = 100L,
  lambda.min.ratio = 1e-04,
  weights = NULL,
  seed = NULL,
  nthreads = 0L,
  na.action = c("impute", "omit"),
  ...
)
```

## Arguments

- x:

  A numeric matrix or a data frame of predictors, or a formula.

- ...:

  Other arguments of
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  for example `offset`, `thresh` or `type.measure`. `alpha` and
  `standardize` are fixed.

- data:

  A data frame, for the formula method.

- y:

  The response, as for
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md):
  numeric, a factor, a 0/1 vector, counts, or a `Surv` object.

- max_degree:

  The largest number of predictors in one basis function. The default is
  3 with fewer than 20 predictors and 2 otherwise (and never more than
  the number of predictors).

- smoothness:

  0 for indicator basis functions, 1 (the default) for ramps.

- num_knots:

  The number of quantiles used as knots per predictor, one number per
  degree. The default is `c(50, 25, 12)` for `smoothness = 1` and
  `c(200, 100, 50)` for `smoothness = 0`. A shorter vector is extended
  by halving.

- scale:

  Rescale each predictor before making the basis (see Details). Only
  matters for `smoothness = 1`.

- family:

  The outcome type, as for
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md);
  chosen from `y` when `NULL`.

- nfolds, foldid, lambda, nlambda, lambda.min.ratio, weights, seed,
  nthreads:

  Passed to
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md).
  `nfolds = 0` fits the path without cross-validation.

- na.action:

  `"impute"` (missing values are replaced by the column median, or the
  most common level) or `"omit"`.

## Value

An object of class `"hal"`: a list with the lasso fit (`fit`, of class
`"enet"`), the basis (`basis`), and what
[`predict()`](https://rdrr.io/r/stats/predict.html) needs.

## Details

**Basis.** For every set of at most `max_degree` predictors, each of the
predictors is rounded down to a grid of `num_knots` of its quantiles,
and every distinct rounded row of the data is a knot. Basis functions
that are zero on all rows, that are constant, or that equal an earlier
basis function on the training rows are left out; none of this changes
the fit.

**Units.** With `smoothness = 1` the basis depends on the units of the
predictors, so by default (`scale = TRUE`) each predictor is first
divided by `sqrt(12)` times its standard deviation, the width of a
uniform variable with that standard deviation, so that most of its
values span about one unit. This is the same as giving each basis
function its own penalty weight. Because a ramp is then mostly below 1,
products of several ramps are small and interactions are penalised more
than main effects. On 90 real datasets this was more accurate than
dividing by the standard deviation alone, and much more accurate than
not scaling. With `smoothness = 0` the units do not matter.

**Checked against a formal specification.** The definitions of the
basis, the lasso problem and the conditions for its optimum are written
in the Lean proof assistant in `dev/lean/hal` of the source repository,
with machine-checked proofs of the facts used here (see the README
there). The package's tests compare `hal()` with that specification.

## References

Benkeser, D. and van der Laan, M. (2016). The highly adaptive lasso
estimator. *IEEE International Conference on Data Science and Advanced
Analytics*, 689-696.

## See also

[`predict.hal()`](https://cetialphafive.github.io/roadrunner/reference/predict.hal.md),
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)

## Examples

``` r
set.seed(1)
x <- matrix(runif(600), 200, 3)
y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
fit <- hal(x, y, seed = 1, nthreads = 1)
fit
#> Highly adaptive lasso (gaussian)
#> 200 rows, 3 predictors; smoothness 1, interactions of up to 3 predictors
#> 844 basis functions (147 of degree 1, 518 of degree 2, 179 of degree 3)
#> 10-fold cross-validation over 100 lambda values (mean squared error)
#> 
#>        Lambda Measure        SE Nonzero
#> min 0.0000907 0.01495 0.0012006      68
#> 1se 0.0004841 0.01614 0.0008709      26
head(predict(fit, x))
#> [1]  1.22545017  0.71253332  0.07445973 -0.29472370  1.15127080 -0.21899206
```
