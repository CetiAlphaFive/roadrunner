# The weights of a neural network

The weights of a neural network

## Usage

``` r
# S3 method for class 'mlp'
coef(object, standardized = FALSE, ...)
```

## Arguments

- object:

  A fit from
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md).

- standardized:

  `FALSE` (the default) gives the network in the units of the data:
  applied to the raw predictors it returns what `predict(type = "link")`
  returns (for a continuous outcome, the prediction). `TRUE` gives the
  weights as they were trained, on the standardised predictors and
  outcome.

- ...:

  Not used.

## Value

A list with `weights` (one matrix per layer, a row per unit and a column
per input) and `biases` (one vector per layer).
