# Predict from an `enet` fit

Predict from an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
predict(
  object,
  newdata = NULL,
  s = NULL,
  type = c("response", "link", "class", "survival", "coefficients", "nonzero"),
  gamma = NULL,
  newoffset = NULL,
  times = NULL,
  newstrata = NULL,
  exact = FALSE,
  ...
)
```

## Arguments

- object:

  An `"enet"` object.

- newdata:

  A numeric or sparse matrix (columns in the order used for fitting) or
  a data frame (for fits from a data frame or a formula).

- s:

  Where on the path to predict: `"lambda.min"` (default; note that
  [`predict()`](https://rdrr.io/r/stats/predict.html) for `cv.glmnet`
  defaults to `"lambda.1se"`), `"lambda.1se"`, or one or more `lambda`
  values. A value between two path values is interpolated linearly in
  `lambda`; beyond the ends of the path the end solution is used (see
  `exact`). For a fit without cross-validation the default is every
  `lambda` of the path.

- type:

  - `"response"` (default): the mean response. Probabilities of the
    second class (binomial) or of every class (multinomial), expected
    counts (poisson), relative risks (cox), means otherwise;

    - `"link"`: the linear predictor;

    - `"class"`: the predicted class (binomial and multinomial);

    - `"survival"`: survival probabilities (cox) at `times`, from the
      baseline hazard of the training data; for `s = "lambda.min"` and
      `"lambda.1se"`;

    - `"coefficients"`: as
      [`coef.enet()`](https://cetialphafive.github.io/roadrunner/reference/coef.enet.md);

    - `"nonzero"`: the names of the predictors with a nonzero
      coefficient.

    The last two do not need `newdata`.

- gamma:

  For a fit with `relax = TRUE`, how much of the penalised fit to mix
  into the unpenalised refit: 1 is the penalised fit, 0 the refit. The
  default is the cross-validated choice that goes with `s`, and 1 for a
  numeric `s`.

- newoffset:

  Offset for the new rows, needed when the fit had one (except by an
  [`offset()`](https://rdrr.io/r/stats/offset.html) term, which is
  evaluated in `newdata`).

- times:

  For `type = "survival"`, the times; default all event times.

- newstrata:

  For `type = "survival"` and a stratified fit, the stratum of each new
  row (found in `newdata` for a fit with a `strata()` term).

- exact:

  For a numeric `s`: `TRUE` refits the model at these `lambda` values
  rather than interpolating. The training data must then be passed again
  as `x`, `y` and, if used, `weights`, `offset` and `strata`.

- ...:

  The training data for `exact = TRUE`; otherwise unused.

## Value

A vector with one element per row of `newdata` (a factor for
`type = "class"`); with several `s`, a matrix with one column per value.
Fits with several classes or responses give a matrix with one column for
each, and with several `s` an array whose third dimension is `s`
(`"class"` as above). Survival probabilities have one column per time.
Rows with missing predictors that cannot be imputed give `NA`.

## Examples

``` r
set.seed(2)
x <- matrix(rnorm(150 * 5), 150, 5)
y <- rbinom(150, 1, plogis(x[, 1]))
fit <- enet(x, y, seed = 1, nthreads = 1)
predict(fit, x[1:3, ], type = "link")
#> [1] -0.97870844  0.07269446  1.15567002
predict(fit, x[1:3, ], s = fit$lambda[c(5, 10)])
#>      s=0.330470 s=0.207545
#> [1,]  0.4489222  0.4050335
#> [2,]  0.4924487  0.4990076
#> [3,]  0.5489736  0.6200136
predict(fit, type = "nonzero")
#> [1] "V1" "V2" "V4" "V5"
```
