# Summarise a classification tree

Summarise a classification tree

## Usage

``` r
# S3 method for class 'cart'
summary(object, ...)

# S3 method for class 'summary.cart'
print(x, ...)
```

## Arguments

- object:

  A `"cart"` fit.

- ...:

  Ignored.

- x:

  A `"summary.cart"` object.

## Value

An object of class `"summary.cart"`: the call, the number of
observations, the class counts at the root, the controls, the numbers of
splits and leaves, the depth, the training misclassification rate, and a
table of the split variables (number of splits and total Gini
improvement).

## Examples

``` r
summary(cart(Species ~ ., data = iris))
#> Classification tree (CART)
#> Call: cart(formula = Species ~ ., data = iris)
#> Observations: 150
#> Class counts: setosa = 50, versicolor = 50, virginica = 50
#> Controls: cp = 0.01, minsplit = 20, minbucket = 7, maxdepth = 30
#> Splits: 2, leaves: 3, depth: 2
#> Training misclassification rate: 0.04
#> 
#> Split variables:
#>      variable splits improve
#>  Petal.Length      1   50.00
#>   Petal.Width      1   38.97
```
