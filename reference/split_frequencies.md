# Split frequencies and split-count variable importance

grf's split-count summaries of a forest: `split_frequencies` counts the
splits on each predictor at each depth, and `variable_importance` turns
these counts into grf's depth-weighted importance measure.

## Usage

``` r
split_frequencies(forest, max.depth = 4)

variable_importance(forest, decay.exponent = 2, max.depth = 4)
```

## Arguments

- forest:

  An `"frf"` fit.

- max.depth:

  The depths counted (the root has depth 1 here).

- decay.exponent:

  Depth d gets weight \\d^{-decay.exponent}\\.

## Value

`split_frequencies`: a `max.depth` x p matrix; entry \[d, j\] counts the
splits on predictor j at depth d over all trees. `variable_importance`:
a p x 1 matrix, grf's weighted average over depths of each predictor's
share of the splits. Both are named by predictor (grf's are unnamed).

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148–1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`importance()`](https://cetialphafive.github.io/roadrunner/reference/importance.md),
[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1)
split_frequencies(f, 2)
#>      cyl disp hp drat wt qsec vs am gear carb
#> [1,]   9   14 12    0 13    1  0  0    0    1
#> [2,]   7   37 17    8 13   10  0  1    1    1
variable_importance(f)
#>             [,1]
#> cyl  0.144598959
#> disp 0.285413340
#> hp   0.224794539
#> drat 0.030116986
#> wt   0.231840224
#> qsec 0.050341921
#> vs   0.001210059
#> am   0.004102636
#> gear 0.003936631
#> carb 0.023644705
```
