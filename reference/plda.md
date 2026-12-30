# Penalized linear discriminant analysis

Penalized Fisher's linear discriminant (Witten & Tibshirani 2011) with
L1 or fused-lasso penalties, multi-class support, and built-in
cross-validation.

## Usage

``` r
plda(x, ...)

# Default S3 method
plda(
  x,
  y,
  K = NULL,
  lambda = NULL,
  penalty = c("L1", "fused"),
  lambda2 = NULL,
  autotune = NULL,
  nfold = 5L,
  lambda_grid = NULL,
  maxit = 100L,
  tol = 1e-06,
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  nthreads = 0L,
  cluster = NULL,
  tune = NULL,
  ...
)

# S3 method for class 'formula'
plda(formula, data = NULL, ...)
```

## Arguments

- x:

  Numeric predictor matrix or a data frame (factor / character columns
  are expanded to a numeric model matrix via `model.matrix(~ ., x)`,
  with the intercept column dropped), or a formula for the formula
  interface.

- ...:

  Passed to methods.

- y:

  Factor (or coercible) class label of length `nrow(x)`.

- K:

  Number of discriminant vectors (`<= G-1`). If supplied, `K` is fixed;
  if `NULL` (default), `K` is chosen by cross-validation along with
  `lambda`. When you supply `lambda`, `NULL` means `G-1`. The class
  means span at most `min(ncol(x), G-1)` dimensions (fewer when
  predictors are constant or repeat each other); a vector asked for
  beyond that is zero (a zero column of `discrim`) and changes no
  prediction.

- lambda:

  Magnitude penalty. If you supply it, it is used as given; if `NULL`
  (default), it is chosen by cross-validation.

- penalty:

  `"L1"` (default) or `"fused"`.

- lambda2:

  Fused-lasso difference penalty (used when `penalty = "fused"`).

- autotune:

  Deprecated: leave it out. `TRUE` cross-validates also when `lambda` is
  supplied.

- nfold:

  CV folds.

- lambda_grid:

  Optional CV grid. The default is 12 values, evenly spaced on the log
  scale, from 0.02 to 2. At 2 (and for any `lambda` above it) every
  coefficient is zero and the largest class is predicted.

- maxit:

  MM solver maximum iterations.

- tol:

  MM solver convergence tolerance.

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

  How factor / character columns in a data-frame `x` are converted to
  numeric predictors: `"onehot"` (default) reproduces the legacy
  `model.matrix(~ ., x)` indicator expansion exactly; `"means"`,
  `"integer"`, and `"auto"` defer to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).
  The recipe is stored on the fit and replayed at
  [`predict()`](https://rdrr.io/r/stats/predict.html). Ignored for a
  numeric matrix `x` or the formula interface.

- encoding_spec:

  Optional explicit encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
  as `spec`; when supplied the default `"onehot"` model-matrix path is
  bypassed.

- nthreads:

  Integer. Number of worker threads. `0` (the default, taken from
  `getOption("roadrunner.nthreads")` when set) uses
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  The predictors are standardised on the threads and, in
  cross-validation, the penalty values of a fold run side by side. The
  fit is byte-identical for every `nthreads`.

- cluster:

  Optional vector that names a cluster for each row (no missing values),
  for the cross-validation of `lambda` and `K`: whole clusters are dealt
  into the `nfold` folds, so that the rows of a cluster are never split
  between the fitting and the held-out part of a fold. Use it when rows
  of a cluster are dependent (repeated measurements, duplicated rows):
  with folds drawn over the rows the held-out error is then too low and
  too small a penalty is chosen. The folds hold equally many clusters,
  up to one, and are not stratified by class (it is an error when a fold
  holds every row of a class); with fewer clusters than `nfold` every
  cluster is a fold. The folds used are returned in `$cv$foldid`.
  Ignored when `lambda` is supplied. `NULL` (default): folds are drawn
  over the rows, within each class.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  passes its `cluster` here.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

- formula:

  A model formula; response on the left, predictors on the right.

- data:

  A data frame (or environment) containing the formula variables.

## Value

An object of S3 class `"plda"`. The sign of a discriminant vector (a
column of `discrim`) is fixed by its starting direction, whose entry
largest in size is made positive.
