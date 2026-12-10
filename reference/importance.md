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
#>       cyl      disp        hp      drat        wt      qsec        vs        am 
#>  49.92096 312.23224 173.46118  91.61165 265.41249  16.14297  48.20454  62.90883 
#>      gear      carb 
#>  44.32457  60.06678 
head(predictions(f))
#> [1] 20.36733 20.86857 26.49848 17.43000 16.42333 16.78611
```
