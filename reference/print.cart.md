# Print a classification tree

One line per node, indented by depth: node number, the rule that leads
to it, the number of training observations, the number misclassified,
the predicted class and the class probabilities; `*` marks a leaf.

## Usage

``` r
# S3 method for class 'cart'
print(x, digits = 3L, ...)
```

## Arguments

- x:

  A `"cart"` fit.

- digits:

  Significant digits for the probabilities.

- ...:

  Ignored.

## Value

`x`, invisibly.

## Examples

``` r
cart(Species ~ ., data = iris)
#> Classification tree (CART): 150 observations, 3 classes, 3 leaves
#> cp = 0.01, minsplit = 20, minbucket = 7, maxdepth = 30
#> 
#> node) rule, n, misclassified, class, (class probabilities); * = leaf
#> 
#> 1) root 150 100 setosa (0.333 0.333 0.333)
#>   2) Petal.Length < 2.45 50 0 setosa (1.000 0.000 0.000) *
#>   3) Petal.Length >= 2.45 100 50 versicolor (0.000 0.500 0.500)
#>     6) Petal.Width < 1.75 54 5 versicolor (0.000 0.907 0.093) *
#>     7) Petal.Width >= 1.75 46 1 virginica (0.000 0.022 0.978) *
```
