# Summarise an `enet` fit

Summarise an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
summary(object, ...)

# S3 method for class 'summary.enet'
print(x, ...)
```

## Arguments

- object:

  An `"enet"` object.

- ...:

  Unused.

- x:

  A `"summary.enet"` object.

## Value

An object of class `"summary.enet"` holding the coefficients at
`lambda.min` and `lambda.1se` (for several classes or responses, a list
with one matrix for each) and the cross-validation summary.

## Examples

``` r
set.seed(5)
x <- matrix(rnorm(100 * 4), 100, 4)
summary(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#> Elastic-net logistic regression, alpha = 0.5, 100 observations
#> 5-fold cross-validation over 63 lambda values
#>   lambda.min = 0.05373  (CV deviance 1.18, SE 0.04744, deviance explained 0.196)
#>   lambda.1se = 0.1641  (CV deviance 1.222, SE 0.01192, deviance explained 0.143)
#> 
#> Nonzero coefficients:
#>             lambda.min lambda.1se
#> (Intercept)   -0.02269    -0.0164
#> V1             0.99566     0.5646
#> V3             0.03669     0.0000
#> V4             0.01469     0.0000
```
