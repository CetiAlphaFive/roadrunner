# Assess an `enet` fit on new data

`enet_assess()` computes every measure that applies to the outcome,
`enet_confusion()` a table of predicted against true classes and
`enet_roc()` the points of the ROC curve.

## Usage

``` r
enet_assess(
  object,
  newdata,
  newy,
  weights = NULL,
  s = NULL,
  gamma = NULL,
  newoffset = NULL,
  strata = NULL
)

enet_confusion(
  object,
  newdata,
  newy,
  weights = NULL,
  s = NULL,
  gamma = NULL,
  newoffset = NULL
)

enet_roc(
  object,
  newdata,
  newy,
  weights = NULL,
  s = NULL,
  gamma = NULL,
  newoffset = NULL
)
```

## Arguments

- object:

  An `"enet"` object.

- newdata:

  New predictors, as for
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md).

- newy:

  Their response, in the form `y` had for the fit.

- weights:

  Optional positive observation weights.

- s, gamma, newoffset:

  Passed to
  [`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md).

- strata:

  For a stratified Cox model, the stratum of each new row.

## Value

`enet_assess()`: a data frame with one row per `s` and columns among
`deviance`, `mse`, `mae`, `class` (misclassification error), `auc` and
`C` (concordance). Definitions are those of
[`glmnet::assess.glmnet()`](https://glmnet.stanford.edu/reference/assess.glmnet.html):
means over the observations, the squared and absolute errors of a class
prediction summed over the classes; the deviance of a Cox model is that
of the partial likelihood of the new data. `enet_confusion()`: a table
(a list of tables for several `s`). `enet_roc()`: a data frame with the
columns `FPR`, `TPR` and `threshold` (a list for several `s`).

## Examples

``` r
set.seed(6)
x <- matrix(rnorm(300 * 5), 300, 5)
y <- rbinom(300, 1, plogis(x[, 1]))
fit <- lasso(x[1:200, ], y[1:200], seed = 1, nthreads = 1)
enet_assess(fit, x[201:300, ], y[201:300])
#>            deviance      mse       mae class       auc
#> lambda.min  1.23928 0.436718 0.8493377  0.36 0.7063301
enet_confusion(fit, x[201:300, ], y[201:300])
#>          True
#> Predicted  0  1
#>         0 35 23
#>         1 13 29
head(enet_roc(fit, x[201:300, ], y[201:300]))
#>   FPR        TPR threshold
#> 1   0 0.01923077 0.8898999
#> 2   0 0.03846154 0.8858147
#> 3   0 0.05769231 0.8505158
#> 4   0 0.07692308 0.8467370
#> 5   0 0.09615385 0.8385408
#> 6   0 0.11538462 0.8159301
```
