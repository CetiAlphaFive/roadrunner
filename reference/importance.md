# Variable importance and prediction accessors

ranger's accessors: `importance` extracts the variable importance of a
fit, and `predictions` the predictions of a fit (out of bag) or of a
prediction object.

## Usage

``` r
importance(x, ...)

# S3 method for class 'frf'
importance(x, ...)

predictions(x, ...)

# S3 method for class 'frf'
predictions(x, ...)

# S3 method for class 'frf.prediction'
predictions(x, ...)
```

## Arguments

- x:

  An `"frf"` fit, or a prediction.

- ...:

  Ignored.

## Value

`importance`: `x$variable.importance` (an error if the fit has none).
`predictions`: `x$predictions` (out of bag for a fit).

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 20, importance = "impurity", num.threads = 1,
         seed = 1)
importance(f)
#>         cyl        disp          hp        drat          wt        qsec 
#>  96.0652396 303.9286978 182.2872179  33.8792711 454.7495536  21.8296638 
#>          vs          am        gear        carb 
#>   0.4141875  11.8467646   1.9951685  28.3286397 
head(predictions(f))
#> [1] 20.82200 21.19786 26.09348 19.96600 16.32500 16.99685
```
