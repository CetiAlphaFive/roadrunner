# Ordinary and weighted least squares

Fits a linear regression model by ordinary least squares, or by weighted
least squares when `weights` are supplied. For a well-conditioned design
the solver forms the normal equations in C++ and corrects their solution
with one refinement step; any other design is solved by a Householder QR
factorisation (LAPACK). A rank-deficient design matrix is rejected with
a clear error by default; with `singular.ok = TRUE` the aliased columns
are dropped as [`stats::lm()`](https://rdrr.io/r/stats/lm.html) does
(see `singular.ok`).

## Usage

``` r
ols(x, ...)

# S3 method for class 'formula'
ols(
  x,
  data = NULL,
  subset = NULL,
  na.action = c("impute", "omit"),
  weights = NULL,
  ...,
  y = NULL
)

# Default S3 method
ols(
  x,
  y,
  weights = NULL,
  intercept = TRUE,
  n.boot = 0L,
  seed = NULL,
  varmod = c("none", "const", "lm"),
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  nthreads = 0L,
  singular.ok = FALSE,
  ...
)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors, or a model formula when
  calling the formula method.

- ...:

  Currently ignored.

- data:

  A data frame. Used only by the formula method.

- subset:

  Optional row-subsetting vector for the formula method (integer indices
  or logical), passed through to
  [`stats::model.frame()`](https://rdrr.io/r/stats/model.frame.html).
  Ignored by the default method.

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

- weights:

  Optional non-negative numeric vector of length `nrow(x)` for weighted
  least squares. Default `NULL` (unweighted). Negative, `NA`, `NaN`, or
  `Inf` weights are rejected; zero weights are rejected (drop the row
  instead).

- y:

  A numeric response vector with length `nrow(x)`.

- intercept:

  Logical; include an intercept term. Default `TRUE`. Honoured by the
  default method; the formula method follows the formula's own intercept
  specification.

- n.boot:

  Number of bootstrap replicate fits for bagging. Default `0` (no
  bagging). When `> 0`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) averages over the
  replicates plus the central fit and (with `se.fit = TRUE`) returns a
  per-prediction bag standard deviation.

- seed:

  Optional integer seed for the bagging bootstrap draws. Pass an integer
  for reproducible bagging; `NULL` (default) uses the current RNG state.
  The user's RNG stream is restored on exit when a seed is supplied.

- varmod:

  Residual variance model used by
  [`predict()`](https://rdrr.io/r/stats/predict.html) for prediction
  intervals.

  - `"none"` (default): the closed-form prediction interval uses the
    fitted residual standard error directly.

  - `"const"`: stores a single residual SD.

  - `"lm"`: fits a small linear model of `|resid|` on the fitted values
    to allow simple yhat-dependent heteroscedasticity. Shares the
    [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
    variance-model helper.

- encoding:

  Factor-encoding scheme for data-frame `x` in the default method:
  `"onehot"` (default; treatment-contrast indicators, byte-identical to
  prior behaviour), `"means"`, `"integer"`, or `"auto"`. Ignored for
  numeric-matrix `x` and the formula interface.

- encoding_spec:

  Optional pre-built encoding recipe (from a prior fit) applied in place
  of inferring one from `x`. Default `NULL`.

- nthreads:

  Number of threads for the fit. `0` (the default) uses
  `getOption("roadrunner.nthreads")` when that is set and every
  available thread otherwise; `1` = serial. Threads are used when there
  are enough rows to gain from them, and the result is identical for
  every value.

- singular.ok:

  Logical, as in [`stats::lm()`](https://rdrr.io/r/stats/lm.html).
  `FALSE` (default): a rank-deficient design is an error. `TRUE`: the
  model is fitted on a maximal set of linearly independent columns
  chosen by a pivoted QR (LINPACK, tolerance `1e-7`, so a column that is
  a combination of earlier columns is the one dropped and the intercept
  is never dropped before later columns); the dropped columns get `NA`
  coefficients, [`predict()`](https://rdrr.io/r/stats/predict.html) uses
  the fitted columns only, and the fit gains `$aliased` (a named logical
  over all columns) and `$dropped`. `$X`, `$XtXinv`, `$vcov` and
  `$hatvalues` then refer to the fitted columns, `$p` to all columns,
  and `$rank` and `$df.residual` to the rank. A full-rank design gives
  the same fit either way.

## Value

An object of class `"ols"`: a list with the fitted `coefficients`,
`fitted.values`, `residuals`, `sigma2` and `sigma`, `df.residual`, the
classical variance-covariance matrix `vcov`, the numerical `rank`,
`hatvalues`, `(X'WX)^-1` as `XtXinv`, the design matrix `X` and response
`y`, echoed `weights`, the `call`, and (when requested) `$varmod` and
`$boot` fields, and `$aliased` (all `FALSE` unless `singular.ok = TRUE`
dropped columns).

## Details

A factor level with no training row (declared but unused, or absent
after `subset`) gets no coefficient;
[`predict()`](https://rdrr.io/r/stats/predict.html) puts a new row
carrying it at the reference level and warns once, naming the column and
the level.

Two interfaces are provided. The formula method takes a model formula
and a data frame. The default method takes a numeric predictor matrix
`x` and a numeric response vector `y`.

Optional bagging (`n.boot > 0`) refits the model on bootstrap-weight
resamples; [`predict()`](https://rdrr.io/r/stats/predict.html) then
returns the bag mean. Bagging is a serial loop and is byte-identical
across thread counts.

## References

MacKinnon, J. G. and White, H. (1985). Some
heteroskedasticity-consistent covariance matrix estimators with improved
finite sample properties. *Journal of Econometrics* 29(3):305-325.

## Examples

``` r
fit <- ols(mpg ~ wt + hp, data = mtcars)
print(fit)
#> Call:
#> ols.formula(x = mpg ~ wt + hp, data = mtcars)
#> 
#> linear model (OLS)
#> 
#> Coefficients:
#> (Intercept)           wt           hp  
#>    37.22727     -3.87783     -0.03177  
#> 
#>   Residual SE: 2.593 on 29 degrees of freedom
predict(fit, mtcars[1:3, ])
#>     Mazda RX4 Mazda RX4 Wag    Datsun 710 
#>      23.57233      22.58348      25.27582 
```
