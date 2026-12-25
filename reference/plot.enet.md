# Plot an `enet` fit

The cross-validation curve, or the coefficients along the path.

## Usage

``` r
# S3 method for class 'enet'
plot(
  x,
  which = c("cv", "path"),
  xvar = c("lambda", "norm", "dev"),
  label = FALSE,
  response = NULL,
  ...
)
```

## Arguments

- x:

  An `"enet"` object.

- which:

  `"cv"`, the cross-validated measure with one standard error either way
  (the default for a cross-validated fit), or `"path"`, one line per
  coefficient. For a relaxed fit `"cv"` draws one curve per `gamma`.

- xvar:

  For the path: `"lambda"` (default), `"norm"` (the sum of the absolute
  coefficients) or `"dev"` (the fraction of deviance explained).

- label:

  Logical; name the coefficients that are largest at the end of the
  path.

- response:

  For several classes or responses, which one's coefficients to draw
  (name or number); by default all, one plot after the other.

- ...:

  Further graphical parameters.

## Value

`x`, invisibly.

## Examples

``` r
fit <- lasso(mpg ~ ., data = mtcars, seed = 1, nthreads = 1)
plot(fit)

plot(fit, "path", label = TRUE)
```
