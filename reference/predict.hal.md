# Predictions from a highly adaptive lasso fit

[`coef()`](https://rdrr.io/r/stats/coef.html) gives the intercept and
the non-zero coefficients at one value of `s`, named by their basis
function with the knots in the units of the data.

## Usage

``` r
# S3 method for class 'hal'
predict(
  object,
  newdata = NULL,
  s = NULL,
  type = c("response", "link", "class"),
  ...
)

# S3 method for class 'hal'
coef(object, s = NULL, ...)
```

## Arguments

- object:

  A fit from
  [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md).

- newdata:

  A matrix or data frame with the predictors of the fit.

- s:

  The penalty: `"lambda.min"` (the default for a cross-validated fit),
  `"lambda.1se"`, or numbers.

- type:

  `"response"`, `"link"` or `"class"`, as for
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md).

- ...:

  Other arguments of
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md).

## Value

As
[`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md):
a vector, or a matrix with a column per value of `s`.
