# Predict from an `enet` fit

Predict from an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
predict(
  object,
  newdata,
  s = c("lambda.min", "lambda.1se"),
  type = c("response", "link", "class"),
  ...
)
```

## Arguments

- object:

  An `"enet"` object.

- newdata:

  A numeric matrix (columns in the order used for fitting) or a data
  frame (for fits from a data frame or a formula).

- s:

  Where on the path to predict: `"lambda.min"` (default; note that
  [`predict()`](https://rdrr.io/r/stats/predict.html) for `cv.glmnet`
  defaults to `"lambda.1se"`), `"lambda.1se"`, or one or more `lambda`
  values. A value between two path values is interpolated linearly in
  `lambda`; beyond the ends of the path the end solution is used.

- type:

  `"response"` (default) for probabilities of the second class, `"link"`
  for log-odds, or `"class"` for the predicted class. For a gaussian fit
  `"response"` and `"link"` both return the linear predictor and
  `"class"` is an error.

- ...:

  Unused.

## Value

A vector with one element per row of `newdata` (a factor for
`type = "class"` when `y` was a factor or logical); with several numeric
`s`, a matrix with one column per value. Rows with missing predictors
that cannot be imputed give `NA`.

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
```
