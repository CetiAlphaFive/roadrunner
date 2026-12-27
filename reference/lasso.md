# Ridge and lasso regression

`ridge()` is
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
with `alpha = 0`: every coefficient is shrunk and none is dropped.
`lasso()` is
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
with `alpha = 1`: coefficients are shrunk and many are exactly zero.
Everything else, the outcome types, the cross-validated penalty and the
methods, is as described for
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md).

## Usage

``` r
lasso(x, ...)

ridge(x, ...)
```

## Arguments

- x, ...:

  Passed to
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md):
  a matrix, sparse matrix or data frame and the response `y`, or a
  formula and `data`, then any argument of
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  except `alpha`.

## Value

An object of class `"enet"`.

## Details

The survival package has a function `ridge()` too; when it is attached
after roadrunner, write `roadrunner::ridge()`.

## See also

[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
[`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md),
[`plot.enet()`](https://cetialphafive.github.io/roadrunner/reference/plot.enet.md)

## Examples

``` r
fit <- lasso(mpg ~ ., data = mtcars, seed = 1, nthreads = 1)
coef(fit, s = "lambda.1se")
#>  (Intercept)          cyl         disp           hp         drat           wt 
#> 31.772353163 -0.797945627  0.000000000 -0.001987629  0.000000000 -2.005712730 
#>         qsec           vs           am         gear         carb 
#>  0.000000000  0.000000000  0.000000000  0.000000000  0.000000000 

# ridge regression that leaves the weight of the car unpenalised
ridge(mpg ~ ., data = mtcars, penalty.factor = c(wt = 0), seed = 1,
      nthreads = 1)
#> Ridge linear regression, alpha = 0
#> 5-fold cross-validation over 100 lambda values (mean squared error)
#> 
#>     Lambda Index Measure    SE Nonzero
#> min  2.324    70   9.442 2.509      10
#> 1se 72.640    33  11.890 3.867      10
```
