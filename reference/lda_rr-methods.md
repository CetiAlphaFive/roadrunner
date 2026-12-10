# Print and summarise discriminant analysis fits

Print and summarise discriminant analysis fits

## Usage

``` r
# S3 method for class 'lda_rr'
print(x, ...)

# S3 method for class 'qda_rr'
print(x, ...)

# S3 method for class 'lda_rr'
summary(object, ...)

# S3 method for class 'qda_rr'
summary(object, ...)

# S3 method for class 'summary.lda_rr'
print(x, ...)

# S3 method for class 'summary.qda_rr'
print(x, ...)
```

## Arguments

- x:

  An `"lda_rr"`, `"qda_rr"`, `"summary.lda_rr"` or `"summary.qda_rr"`
  object.

- ...:

  Unused.

- object:

  An `"lda_rr"` or `"qda_rr"` fit.

## Value

`print` methods return `x` invisibly; `summary` methods return an object
of class `"summary.lda_rr"` or `"summary.qda_rr"` holding the class
counts, priors and means, and for `lda` the discriminant dimensions with
their share of the between-class variance.

## Examples

``` r
fit <- lda(Species ~ ., data = iris)
print(fit)
#> Linear discriminant analysis (plug-in estimates)
#>   Rows: 150, predictors: 4, classes: 3
#>   Prior: setosa 0.3333, versicolor 0.3333, virginica 0.3333
#>   Discriminants: 2 (share of trace: 0.9912, 0.0088)
summary(fit)
#> Linear discriminant analysis summary
#>   Rows: 150 
#> 
#> Class counts:
#>     setosa versicolor  virginica 
#>         50         50         50 
#> 
#> Prior:
#>     setosa versicolor  virginica 
#>     0.3333     0.3333     0.3333 
#> 
#> Class means:
#>            Sepal.Length Sepal.Width Petal.Length Petal.Width
#> setosa            5.006       3.428        1.462       0.246
#> versicolor        5.936       2.770        4.260       1.326
#> virginica         6.588       2.974        5.552       2.026
#> 
#> Discriminant dimensions:
#>                    LD1      LD2
#> svd            48.6426 4.579983
#> share of trace  0.9912 0.008787
summary(qda(Species ~ ., data = iris))
#> Quadratic discriminant analysis summary
#>   Rows: 150 
#> 
#> Class counts:
#>     setosa versicolor  virginica 
#>         50         50         50 
#> 
#> Prior:
#>     setosa versicolor  virginica 
#>     0.3333     0.3333     0.3333 
#> 
#> Class means:
#>            Sepal.Length Sepal.Width Petal.Length Petal.Width
#> setosa            5.006       3.428        1.462       0.246
#> versicolor        5.936       2.770        4.260       1.326
#> virginica         6.588       2.974        5.552       2.026
#> 
#> Half log-determinant of each class covariance:
#>     setosa versicolor  virginica 
#>     -6.534     -5.437     -4.464 
```
