# Print an `enet` fit

Print an `enet` fit

## Usage

``` r
# S3 method for class 'enet'
print(x, ...)
```

## Arguments

- x:

  An `"enet"` object.

- ...:

  Unused.

## Value

`x`, invisibly.

## Examples

``` r
set.seed(4)
x <- matrix(rnorm(100 * 4), 100, 4)
print(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#> Elastic-net logistic regression, alpha = 0.5
#> 5-fold cross-validation over 54 lambda values (binomial deviance)
#> 
#>      Lambda Index Measure      SE Nonzero
#> min 0.02778    28   1.292 0.05757       2
#> 1se 0.19597     7   1.343 0.02430       1
```
