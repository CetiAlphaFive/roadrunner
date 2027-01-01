# Predictions from a neural network

Predictions from a neural network

## Usage

``` r
# S3 method for class 'mlp'
predict(
  object,
  newdata = NULL,
  type = c("response", "link", "class"),
  nthreads = 0L,
  ...
)
```

## Arguments

- object:

  A fit from
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md).

- newdata:

  A matrix or data frame with the predictors of the fit.

- type:

  `"response"`: the predicted value, or the probability of the second
  class, or a matrix of class probabilities for several classes.
  `"link"`: the output of the network (log-odds, or class scores).
  `"class"`: the most probable class.

- nthreads:

  The number of threads, as for
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md).

- ...:

  Not used.

## Value

A vector, or for `"response"` and `"link"` with several classes a matrix
with one column per class.
