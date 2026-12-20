# Predictions from a `bart` fit

Evaluates the stored posterior draws of the regression function at new
rows.

## Usage

``` r
# S3 method for class 'bart_rr'
predict(
  object,
  newdata = NULL,
  type = c("response", "link", "draws"),
  interval = c("none", "credible", "prediction"),
  level = 0.95,
  nthreads = 0L,
  ...
)
```

## Arguments

- object:

  An object of class `"bart_rr"`, as returned by
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  with `keep.trees = TRUE`.

- newdata:

  A numeric matrix or data frame with the predictors used in the fit.
  With `newdata = NULL` and `type = "response"` the fitted values stored
  with the fit are returned. For a fit made with
  `na.action = "na.learn"`, missing values are allowed in any column and
  are routed by the stored rules; a column that had no missing value in
  training gives a warning (see
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)).

- type:

  `"response"` (default): the posterior mean of the regression function,
  or of the probability that `y = 1` for a binomial fit. `"link"`: for a
  binomial fit, the posterior mean on the probit scale. `"draws"`: a
  matrix with one row per posterior draw and one column per row of
  `newdata`.

- interval:

  `"none"` (default), `"credible"` for an interval for the regression
  function, or `"prediction"` (gaussian fits) for an interval for a new
  observation, which adds the residual noise of each draw. The noise is
  drawn with R's random number generator.

- level:

  Coverage of the interval. Default `0.95`.

- nthreads:

  Number of threads; `0` (the default) = all available, as in
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md),
  `1` = serial. The result does not depend on it.

- ...:

  Unused.

## Value

A numeric vector; with an interval, a matrix with columns `fit`, `lwr`
and `upr`; with `type = "draws"`, a draws-by-rows matrix. Rows of
`newdata` with missing values that cannot be filled give `NA` (never so
for a fit with `na.action = "na.learn"`).

## See also

[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
