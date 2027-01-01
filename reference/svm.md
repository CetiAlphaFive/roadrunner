# Support vector machines

Support vector classification (two or more classes) and
epsilon-insensitive support vector regression with a linear, polynomial
or Gaussian (radial basis function) kernel (Boser, Guyon and Vapnik
1992; Cortes and Vapnik 1995; Drucker et al. 1997). The problem solved
and the meaning of the arguments are those of 'LIBSVM' (Chang and Lin
2011), so a fit agrees with
[`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html) at the same
settings up to the solver's tolerance.

## Usage

``` r
svm(x, ...)

# Default S3 method
svm(
  x,
  y,
  kernel = c("rbf", "linear", "polynomial"),
  cost = 1,
  gamma = NULL,
  degree = 3L,
  coef0 = 0,
  epsilon = 0.1,
  class.weights = NULL,
  weights = NULL,
  scale = TRUE,
  tol = 0.001,
  max.iter = 0,
  shrinking = TRUE,
  cache = 256,
  na.action = c("impute", "omit"),
  nthreads = 0L,
  probability = FALSE,
  tune = NULL,
  ...
)

# S3 method for class 'formula'
svm(formula, data = NULL, ...)

# S3 method for class 'svm_rr'
fitted(object, ...)
```

## Arguments

- x:

  A numeric matrix or a data frame of predictors (factor columns of a
  data frame become indicator columns), or a formula.

- ...:

  Passed from the formula method to the default method.

- y:

  The response: a factor (or character or logical vector) for
  classification, a numeric vector for regression.

- kernel:

  `"rbf"` (default), `"linear"` or `"polynomial"`.

- cost:

  The cost `C` of a unit of loss. Larger values fit the training data
  more closely.

- gamma:

  Kernel parameter of the `"rbf"` and `"polynomial"` kernels. Default
  `1 / ncol(x)` (after factor columns are expanded).

- degree, coef0:

  Degree and constant of the polynomial kernel.

- epsilon:

  Half-width of the tube within which a residual costs nothing
  (regression only). With `scale = TRUE` it is in units of the standard
  deviation of `y`.

- class.weights:

  Optional named numeric vector: a factor for the cost of the rows of
  each class (classes not named get 1). `"balanced"` uses
  `n / (k * n_class)`.

- weights:

  Optional non-negative observation weights; the cost of row `i` is
  multiplied by `weights[i]`. Rows with weight zero are left out.

- scale:

  If `TRUE` (default) every predictor is centred and scaled to standard
  deviation one, and so is `y` for regression; predictions are returned
  on the original scale. Constant predictors are centred only.

- tol:

  Tolerance of the stopping rule.

- max.iter:

  Largest number of steps for one machine; `0` (default) means
  `max(1e7, 100 * n)`. A warning is given when it is reached.

- shrinking:

  If `TRUE` (default) the solver sets aside, for a while, coefficients
  that sit at a limit and are far from violating the optimality
  conditions (Joachims 1999). The stopping rule is always checked on all
  coefficients, so the accuracy of the fit is the same.

- cache:

  Megabytes for the cache of kernel rows.

- na.action:

  `"impute"` (default; medians, most frequent levels) or `"omit"` for
  missing predictor values.

- nthreads:

  Number of threads. `0` (the default, taken from
  `getOption("roadrunner.nthreads")` when set) uses all cores.

- probability:

  If `TRUE`, a fit with two classes also learns a curve that turns the
  decision value into a class probability, for `predict(type = "prob")`
  (Platt 2000, in the stable form of Lin, Lin and Weng 2007, as in
  LIBSVM). The curve is fitted to decision values from five machines,
  each trained without a fifth of the rows of each class (rows are dealt
  to the fifths in their order, so nothing is random), which costs about
  four more fits. The predicted class stays the vote, so it can differ
  from the class with the larger probability. Not for three or more
  classes yet.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md):
  `cost`, `gamma` and, for regression, `epsilon`. An argument you supply
  keeps your value.

- formula:

  A model formula `y ~ predictors`.

- data:

  A data frame (or environment) holding the formula variables.

- object:

  A fit from `svm()`.

## Value

An object of class `svm_rr` with, among others, `type`
(`"classification"` or `"regression"`), `SV` (the scaled support
vectors), `index` (their rows in the training data), `coefs` (one column
per machine), `intercept`, `nSV`, `iterations`, `objective` (the value
of the dual objective of each machine), `converged`, `fitted` and, for
classification, `levels` and `pairs`. With `probability = TRUE`, `prob`
holds the curve: `a` and `b` of
`P(first class) = 1 / (1 + exp(-(a f + b)))` for decision value `f`
(`A = -a` and `B = -b` are LIBSVM's `probA` and `probB`).

## Details

**What is fitted.** With `K` the kernel matrix of the (scaled) training
rows, classification with two classes coded `y = 1` and `y = -1`
minimises the regularised hinge loss
`b' K b / 2 + sum(C_i * max(0, 1 - y_i * ((K b)_i + b0)))` and
regression minimises
`b' K b / 2 + sum(C_i * max(0, abs(y_i - (K b)_i - b0) - epsilon))`,
where `C_i` is `cost` times the class weight times the observation
weight of row `i`. Rows with a nonzero coefficient are the support
vectors. With more than two classes one machine is fitted for every pair
of classes and a new row gets the class that wins the most pairs (the
first such class in the order of the levels on a tie).

**Kernels.** `"rbf"`: `exp(-gamma * sum((u - v)^2))`; `"polynomial"`:
`(gamma * sum(u * v) + coef0)^degree`; `"linear"`: `sum(u * v)`.

**Solver.** The dual problem is solved by sequential minimal
optimisation with second-order selection of the working pair (Platt
1999; Fan, Chen and Lin 2005): each step moves two coefficients to the
exact minimum along their feasible line. It stops when the largest
violation of the optimality conditions is at most `tol`; the objective
is then within `tol * sum(C_i)` of its minimum. Rows of the kernel
matrix are computed when first needed, by several threads for large
data, and kept in a cache of `cache` megabytes. The machines of the
pairs of classes are fitted in parallel. A fit does not depend on
`nthreads`.

**Verified core.** The statements above (optimality conditions, the
step, the stopping rule, that the fit minimises the loss given, the
intercept, the vote) are proved in Lean; see
`dev/lean/core/README-svm.md` in the source repository. The package
tests require this code to reproduce worked examples whose exact answers
Lean proves.

## References

Boser, B. E., Guyon, I. M. and Vapnik, V. N. (1992). A training
algorithm for optimal margin classifiers. *Proceedings of the Fifth
Annual Workshop on Computational Learning Theory*, 144-152.
[doi:10.1145/130385.130401](https://doi.org/10.1145/130385.130401)

Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
Learning* 20, 273-297.
[doi:10.1007/BF00994018](https://doi.org/10.1007/BF00994018)

Drucker, H., Burges, C. J. C., Kaufman, L., Smola, A. and Vapnik, V.
(1997). Support vector regression machines. *Advances in Neural
Information Processing Systems* 9, 155-161.

Lin, H.-T., Lin, C.-J. and Weng, R. C. (2007). A note on Platt's
probabilistic outputs for support vector machines. *Machine Learning*
68, 267-276.

Platt, J. C. (2000). Probabilistic outputs for support vector machines
and comparisons to regularized likelihood methods. In *Advances in Large
Margin Classifiers*, 61-74. MIT Press.

Platt, J. C. (1999). Fast training of support vector machines using
sequential minimal optimization. In *Advances in Kernel Methods: Support
Vector Learning*, 185-208. MIT Press.

Joachims, T. (1999). Making large-scale SVM learning practical. In
*Advances in Kernel Methods: Support Vector Learning*, 169-184. MIT
Press.

Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
using second order information for training support vector machines.
*Journal of Machine Learning Research* 6, 1889-1918.

Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector
machines. *ACM Transactions on Intelligent Systems and Technology* 2(3),
27.
[doi:10.1145/1961189.1961199](https://doi.org/10.1145/1961189.1961199)

## Examples

``` r
fit <- svm(Species ~ ., data = iris, nthreads = 1)
fit
#> Support vector machine (classification)
#>   Kernel: rbf, gamma 0.25; cost 1
#>   Rows: 150, predictors: 4, classes: 3
#>   Support vectors: 51 (per pair: 11, 11, 39)
#>   Steps: 113
table(predict(fit, iris), iris$Species)
#>             
#>              setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         48         2
#>   virginica       0          2        48

# regression
rfit <- svm(mpg ~ wt + hp, data = mtcars, cost = 4, nthreads = 1)
head(predict(rfit, mtcars))
#> [1] 21.40373 20.40211 24.62178 19.59836 17.35609 19.50221
```
