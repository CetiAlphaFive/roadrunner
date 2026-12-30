# Binary logistic regression

Fits a binary logistic regression model by iteratively reweighted least
squares (Fisher scoring). The IRLS step is a weighted economy-QR solve
in C++ (Armadillo/LAPACK), mirroring the
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
engine. The response must be binary; it may be supplied as a 0/1 numeric
vector, a logical vector, or a two-level factor.

## Usage

``` r
logreg(x, ...)

# S3 method for class 'formula'
logreg(
  x,
  data = NULL,
  subset = NULL,
  na.action = c("impute", "omit"),
  weights = NULL,
  ...,
  y = NULL
)

# Default S3 method
logreg(
  x,
  y,
  weights = NULL,
  intercept = TRUE,
  n.boot = 0L,
  seed = NULL,
  maxit = 25L,
  tol = 1e-08,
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

  Optional non-negative numeric vector of length `nrow(x)` of prior
  weights for weighted logistic regression. Default `NULL` (unweighted).
  Negative, `NA`, `NaN`, or `Inf` weights are rejected; zero weights are
  rejected (drop the row instead).

- y:

  A binary response of length `nrow(x)`: a 0/1 numeric vector, a logical
  vector, or a factor with exactly two levels (the second level is
  treated as the "success" class).

- intercept:

  Logical; include an intercept term. Default `TRUE`. Honoured by the
  default method; the formula method follows the formula's own intercept
  specification.

- n.boot:

  Number of bootstrap replicate fits for bagging. Default `0` (no
  bagging). When `> 0`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) averages the
  fitted probabilities over the replicates plus the central fit.

- seed:

  Optional integer seed for the bagging bootstrap draws. Pass an integer
  for reproducible bagging; `NULL` (default) uses the current RNG state.
  The user's RNG stream is restored on exit when a seed is supplied.

- maxit:

  Maximum number of IRLS iterations. Default `25`.

- tol:

  Convergence tolerance on the relative change in deviance between IRLS
  iterations. Default `1e-8`.

- encoding:

  Categorical-encoding strategy for factor / character columns of a
  data-frame `x` (default-method only): `"onehot"` (default, current
  behavior), `"means"`, `"integer"`, or `"auto"`. Ignored for
  numeric-matrix and formula input.

- encoding_spec:

  Optional pre-built encoding recipe passed to the encoder; `NULL`
  (default) builds one from the data.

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
  chosen by a pivoted QR of the prior-weighted design (LINPACK,
  tolerance `1e-7`; a column that is a combination of earlier columns is
  the one dropped); the dropped columns get `NA` coefficients,
  [`predict()`](https://rdrr.io/r/stats/predict.html) uses the fitted
  columns only, and the fit gains `$aliased` (a named logical over all
  columns) and `$dropped`. `$X`, `$XtWXinv`, `$vcov` and `$hatvalues`
  then refer to the fitted columns, `$p` to all columns, and `$rank`,
  `$df.residual` and `$aic` to the rank. A full-rank design gives the
  same fit either way.

## Value

An object of class `"logreg"`: a list with the fitted `coefficients`,
`fitted.values` (probabilities), `linear.predictors`, deviance and
working `residuals`, `deviance`, `null.deviance`, `aic`, `df.residual`,
`df.null`, the classical variance-covariance matrix `vcov`, the IRLS
`iter` count and `converged` flag, `separation` (`"none"`, `"complete"`
or `"quasi"`, see the section on separation), the numerical `rank`,
`hatvalues`, `(X'WX)^-1` as `XtWXinv`, the design matrix `X` and the
(numeric 0/1) response `y`, echoed `weights`, the `call`, (when
requested) a `$boot` field, and `$aliased` (all `FALSE` unless
`singular.ok = TRUE` dropped columns). `working.weights` are the weights
of the last scoring step taken, one step before the final probabilities
(as in [`stats::glm()`](https://rdrr.io/r/stats/glm.html)); `hatvalues`
and `vcov` use the final ones.

## Details

A factor level with no training row (declared but unused, or absent
after `subset`) gets no coefficient;
[`predict()`](https://rdrr.io/r/stats/predict.html) puts a new row
carrying it at the reference level and warns once, naming the column and
the level.

Two interfaces are provided. The formula method takes a model formula
and a data frame. The default method takes a numeric predictor matrix
`x` and a binary response `y`.

Optional bagging (`n.boot > 0`) refits the model on bootstrap-weight
resamples; [`predict()`](https://rdrr.io/r/stats/predict.html) then
returns the bag-mean probability. Bagging is a serial loop and is
byte-identical across thread counts.

When the IRLS iteration fails to converge within `maxit` steps the fit
is returned with `converged = FALSE` and a warning is emitted.

## Separation

When a combination of the predictors splits the two classes (complete
separation), or splits them apart from rows that lie exactly on the
boundary (quasi-complete separation), no maximum-likelihood estimate
exists: the deviance keeps falling as the coefficients grow. The
iteration still stops, because the deviance changes less and less, and
may report `converged = TRUE`; the coefficients and standard errors it
returns are large numbers that depend on `maxit` and `tol`, not
estimates. `logreg()` tests the point it returns, stores the result in
`$separation` and gives one warning when it is not `"none"`:

- `"complete"`: the returned coefficients put every training row on the
  side of its own class. This proves that no estimate exists, so it
  cannot be reported for data that have one.

- `"quasi"`: the next scoring step would still change the linear
  predictor of some row by 0.5 or more towards its own class, and would
  move no row towards the wrong class by more than a millionth of that.
  This is a numerical test with a tolerance, not a proof; at an estimate
  the step is zero, so a fit that has converged to one is not flagged.

The returned numbers are the same as without the test, and `converged`
keeps its meaning (the stopping rule was met), as in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html). (The warning of
[`glm()`](https://rdrr.io/r/stats/glm.html), "fitted probabilities
numerically 0 or 1 occurred", is a looser sign of the same thing: it is
also given for data with strong signal that have an estimate.) Remedies
are to drop or merge the separating predictor or level, or a penalised
fit
([`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
with `family = "binomial"`). The bootstrap replicates of `n.boot` are
not tested one by one; a resample can be separated when the full data
are not.

## References

McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models*, 2nd
ed. Chapman and Hall.

MacKinnon, J. G. and White, H. (1985). Some
heteroskedasticity-consistent covariance matrix estimators with improved
finite sample properties. *Journal of Econometrics* 29(3):305-325.

## Examples

``` r
df <- data.frame(y = as.integer(mtcars$am), mtcars[c("wt", "hp")])
fit <- logreg(y ~ wt + hp, data = df)
print(fit)
#> Call:
#> logreg.formula(x = y ~ wt + hp, data = df)
#> 
#> binary logistic regression
#> 
#> Coefficients:
#> (Intercept)           wt           hp  
#>    18.86630     -8.08348      0.03626  
#> 
#>   Null deviance:    43.23 on 31 degrees of freedom
#>   Residual deviance:10.06 on 29 degrees of freedom
#>   AIC: 16.06 
#>   IRLS iterations: 8 (converged) 
predict(fit, df[1:3, ], type = "response")
#>     Mazda RX4 Mazda RX4 Wag    Datsun 710 
#>     0.8423355     0.4047825     0.9702408 
```
