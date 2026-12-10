# Summarise a random ferns fit

Summarise a random ferns fit

## Usage

``` r
# S3 method for class 'ferns'
summary(object, ...)

# S3 method for class 'summary.ferns'
print(x, ...)
```

## Arguments

- object:

  A `"ferns"` fit.

- ...:

  Ignored.

- x:

  A `"summary.ferns"` object.

## Value

An object of class `"summary.ferns"` with the out-of-bag confusion
matrix (`confusion`), per-class out-of-bag error (`class_error`), class
counts and the fit settings.

## Examples

``` r
fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
summary(fit)
#> Random ferns: 200 ferns of depth 5 on 4 predictors
#> Rows per class:
#> 
#>     setosa versicolor  virginica 
#>         50         50         50 
#> 
#> OOB error: 6.00%
#> OOB error by class:
#>     setosa versicolor  virginica 
#>       0.00       0.10       0.08 
#> 
#> OOB confusion matrix:
#>             true
#> predicted    setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         45         4
#>   virginica       0          5        46
```
