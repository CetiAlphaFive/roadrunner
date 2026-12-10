# Hierarchical shrinkage

ranger's `hshrink` (Agarwal et al. 2022): shrinks each leaf's prediction
toward its ancestors' predictions, more strongly where a node holds few
samples.

## Usage

``` r
hshrink(rf, lambda)
```

## Arguments

- rf:

  A regression or probability `"frf"` fit grown with
  `node.stats = TRUE`.

- lambda:

  The shrinkage parameter, \\\ge 0\\.

## Value

The shrunk fit.

## Details

A leaf on the root-to-leaf path \\v_0, \dots, v_d\\ gets \\\hat y(v_0) +
\sum\_{k=1}^d (\hat y(v_k) - \hat y(v\_{k-1})) / (1 + \lambda /
n(v\_{k-1}))\\, with \\\hat y\\ the node's mean (or class proportions)
and \\n\\ its in-bag sample count. Unlike ranger, which changes the
forest in place, `hshrink` returns the shrunk fit and leaves its
argument unchanged: write `rf <- hshrink(rf, lambda)`. The shrinkage
always starts from the unshrunk node values, so calling it again with
another `lambda` replaces the earlier shrinkage. Out-of-bag predictions
stored in the fit are not updated. The first call of a session says so
once, with a message.

## References

Agarwal, A., Tan, Y. S., Ronen, O., Singh, C. and Yu, B. (2022).
Hierarchical shrinkage: improving the accuracy and interpretability of
tree-based methods. *Proceedings of the 39th International Conference on
Machine Learning*, PMLR 162, 111–135.

Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
random forests for high dimensional data in C++ and R. *Journal of
Statistical Software*, 77(1), 1–17.
[doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)

## See also

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
rf <- frf(Species ~ ., iris, probability = TRUE, node.stats = TRUE, num.trees = 20,
          num.threads = 1, seed = 1)
rf_shrunk <- hshrink(rf, lambda = 5)
#> frf: hshrink() returns the shrunk fit and does not change its argument in place (ranger does); write rf <- hshrink(rf, lambda)
predict(rf, iris[c(1, 51, 101), ])$probabilities
#>      setosa versicolor virginica
#> [1,]      1          0         0
#> [2,]      0          1         0
#> [3,]      0          0         1
predict(rf_shrunk, iris[c(1, 51, 101), ])$probabilities
#>          setosa versicolor  virginica
#> [1,] 0.97477244 0.01431273 0.01091482
#> [2,] 0.01297487 0.95883621 0.02818892
#> [3,] 0.01067385 0.02067891 0.96864724
```
