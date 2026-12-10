# Linear discriminant analysis

Fisher's linear discriminant analysis with plug-in (moment) estimates of
the class means and the pooled within-class covariance matrix (Venables
& Ripley 2002, ch. 12; Ripley 1996). Each class is modelled as Gaussian
with its own mean and a common covariance matrix; posterior class
probabilities follow from Bayes' rule with the given prior.

## Usage

``` r
lda(x, ...)

# Default S3 method
lda(
  x,
  y,
  prior = NULL,
  tol = 1e-04,
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  nthreads = 0L,
  ...
)

# S3 method for class 'formula'
lda(formula, data = NULL, ...)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors, or a model formula for
  the formula method.

- ...:

  Passed to the default method from the formula method; otherwise
  ignored.

- y:

  The class labels: a factor, or a vector coerced to one, of length
  `nrow(x)`. Missing labels are an error.

- prior:

  Prior class probabilities in the order of the levels of `y`; `NULL`
  (default) uses the class proportions.

- tol:

  Tolerance for singularity: predictors with within-class standard
  deviation below `tol` stop the fit, and directions with standardised
  within-class standard deviation at most `tol` are dropped. Default
  `1e-4`.

- na.action:

  How missing predictor values are handled. `"impute"` (default)
  replaces a missing numeric value with its column median and a missing
  factor, character or logical value with the column's most frequent
  level; `"omit"` drops the incomplete rows. Either way a warning is
  given. A fit that imputed stores a fill value for every predictor and
  [`predict()`](https://rdrr.io/r/stats/predict.html) reapplies them to
  `newdata`; after any other fit a row of `newdata` with a missing value
  gets an `NA` prediction. `NaN` and infinite values are an error, and
  so is a missing response.

- encoding:

  How factor and character columns of a data-frame `x` become numeric
  predictors: `"onehot"` (default) uses the indicator columns of
  `model.matrix(~ ., x)` without the intercept; `"means"`, `"integer"`
  and `"auto"` are passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).
  The recipe is replayed by
  [`predict()`](https://rdrr.io/r/stats/predict.html). Ignored for a
  numeric matrix and for the formula method.

- encoding_spec:

  Optional per-column encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
  as `spec`.

- nthreads:

  Number of threads for large fits and for
  [`predict()`](https://rdrr.io/r/stats/predict.html). `0` (default)
  takes `getOption("roadrunner.nthreads")` when set, else
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  Results do not depend on it.

- formula:

  A model formula `class ~ predictors`.

- data:

  A data frame (or environment) holding the formula variables.

## Value

An object of class `"lda_rr"`: a list with

- `prior`, `counts`: the prior and the number of rows of each class;

- `means`: the class means (classes by predictors);

- `scaling`: the discriminant directions (predictors by dimensions),
  normalised so that the within-class covariance is spherical;

- `svd`: the ratios of between- to within-class standard deviations
  along the discriminant directions;

- `xbar`, `zmeans`: the prior-weighted mean and the class means in
  discriminant coordinates;

- `rank`: the number of within-class directions kept;

- `classes`, `lev`: the classes with rows and all levels of `y`;

- `N`, `tol`, `nthreads`, `call` and the encoding and missing-value
  recipes replayed by
  [`predict.lda_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md).

## Details

The fit follows the steps of the classical algorithm:

1.  The class means are removed from every row and each predictor is
    scaled by its within-class standard deviation (divisor `n - 1`). A
    predictor whose within-class standard deviation is below `tol` is
    constant within classes, and the fit stops with an error naming it.

2.  The scaled, centred data, divided by `sqrt(n - K)`, are decomposed;
    its singular values are the square roots of the eigenvalues of the
    pooled within-class correlation matrix. Directions whose singular
    value is at most `tol` (combinations of unit-variance predictors
    with variance below `tol^2`) are dropped with a warning that the
    predictors are collinear.

3.  The class means, centred at their prior-weighted average and
    weighted by `sqrt(n * prior / (K - 1))`, are projected onto the
    remaining directions and decomposed again. Discriminant directions
    whose singular value is at most `tol` times the largest are dropped;
    the rest form the `scaling` matrix, which makes the within-class
    covariance spherical.

4.  A new row `x` with discriminant scores `z` is assigned the posterior
    probability proportional to `prior[g] * exp(-||z - z_g||^2 / 2)`,
    where `z_g` are the class-mean scores.

Without dropped directions the posterior equals the Gaussian posterior
with the full pooled covariance matrix. The prior also sets the weights
of the between-class step, so it rotates the discriminant directions
within their span.

A factor level of `y` with no rows is dropped with a warning; predicted
classes still carry every level of `y`. The default `prior` is the
vector of class proportions. A supplied `prior` is given in the order of
the levels of `y` (names are ignored), one entry per level, non-negative
and summing to 1 (to five decimal places); it is used as given, and
entries of dropped levels are removed without renormalising.

All arithmetic is done by plain loops in a fixed order (no BLAS), so a
fit and its predictions are bitwise reproducible and do not depend on
`nthreads`. A large fit spreads the column updates of its Householder
steps over `nthreads` threads; `nthreads` is also stored on the fit and
used by
[`predict.lda_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md),
which splits the rows into blocks.

## References

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th ed., ch. 12. Springer.

Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
Cambridge University Press.

## See also

[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md),
[`predict.lda_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md)

## Examples

``` r
fit <- lda(Species ~ ., data = iris)
fit
#> Linear discriminant analysis (plug-in estimates)
#>   Rows: 150, predictors: 4, classes: 3
#>   Prior: setosa 0.3333, versicolor 0.3333, virginica 0.3333
#>   Discriminants: 2 (share of trace: 0.9912, 0.0088)
head(predict(fit, iris))
#>      setosa   versicolor    virginica
#> [1,]      1 3.896358e-22 2.611168e-42
#> [2,]      1 7.217970e-18 5.042143e-37
#> [3,]      1 1.463849e-19 4.675932e-39
#> [4,]      1 1.268536e-16 3.566610e-35
#> [5,]      1 1.637387e-22 1.082605e-42
#> [6,]      1 3.883282e-21 4.566540e-40
table(predict(fit, iris, type = "class"), iris$Species)
#>             
#>              setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         48         1
#>   virginica       0          2        49

# x / y interface with an explicit prior
fit2 <- lda(as.matrix(iris[, 1:4]), iris$Species, prior = c(0.5, 0.25, 0.25))
```
