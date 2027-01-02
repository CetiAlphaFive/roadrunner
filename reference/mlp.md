# Feed-forward neural network

Fits a fully connected feed-forward network (a multilayer perceptron)
for a continuous, binary or multi-class outcome. It is meant for tabular
data: one or a few hidden layers, as in
[`nnet::nnet()`](https://rdrr.io/pkg/nnet/man/nnet.html) or
scikit-learn's `MLPRegressor` and `MLPClassifier`.

## Usage

``` r
mlp(x, ...)

# S3 method for class 'formula'
mlp(x, data = NULL, ...)

# Default S3 method
mlp(
  x,
  y,
  hidden = 100L,
  activation = c("relu", "tanh", "logistic", "identity"),
  family = NULL,
  alpha = NULL,
  solver = c("auto", "lbfgs", "adam"),
  max_iter = 200L,
  tol = NULL,
  batch_size = 200L,
  learning_rate = 0.001,
  beta1 = 0.9,
  beta2 = 0.999,
  epsilon = 1e-08,
  n_iter_no_change = 10L,
  shuffle = TRUE,
  memory = 10L,
  standardize = TRUE,
  weights = NULL,
  init = NULL,
  seed = NULL,
  nthreads = 0L,
  na.action = c("impute", "omit"),
  tune = NULL,
  ...
)
```

## Arguments

- x:

  A numeric matrix or a data frame of predictors (factors are expanded
  to indicator columns), or a formula.

- ...:

  For the formula method, arguments of the default method.

- data:

  A data frame, for the formula method.

- y:

  The response: numeric, a factor, a logical or a 0/1 vector.

- hidden:

  The widths of the hidden layers, for example `100` or `c(64, 32)`.
  `integer(0)` gives a linear model.

- activation:

  The hidden activation: `"relu"`, `"tanh"`, `"logistic"` or
  `"identity"`.

- family:

  `"gaussian"`, `"binomial"` or `"multinomial"`; chosen from `y` when
  `NULL`.

- alpha:

  The L2 penalty on the weights. The default, `NULL`, is `1` for
  `"lbfgs"`. In a study of 815 prediction tasks from real datasets
  (January 2027) that gave clearly lower test error than scikit-learn's
  `1e-4` on four tasks in five, because a network of 100 units fits
  small tables too closely; the gain fades above a few thousand rows,
  where the penalty, which is divided by the number of rows, matters
  little. For `"adam"` the default is `batch_size / n` (at most 1) for
  `n` rows: Adam, as in scikit-learn, applies the penalty once per
  batch, which makes a given `alpha` act `n / batch_size` times as
  strongly, and the default undoes that. `alpha = 1e-4` gives the
  earlier default.

- solver:

  `"lbfgs"` or `"adam"`. The default, `"auto"`, is `"lbfgs"` up to
  20,000 rows and `"adam"` above.

- max_iter:

  The largest number of L-BFGS iterations, or of passes over the data
  (epochs) for Adam.

- tol:

  The stopping tolerance. L-BFGS stops when an iteration lowers the
  objective by less than `tol` relative to its size (default `1e-7`).
  Adam stops when the mean objective of an epoch has not improved by
  `tol` (default `1e-4`) for more than `n_iter_no_change` epochs in a
  row.

- batch_size, learning_rate, beta1, beta2, epsilon, n_iter_no_change,
  shuffle:

  Settings of Adam, with scikit-learn's defaults. `batch_size` is never
  more than the number of rows.

- memory:

  The number of past steps L-BFGS keeps.

- standardize:

  Centre and scale the predictors (and a continuous outcome) before
  fitting.

- weights:

  Non-negative row weights.

- init:

  Starting values, as a list with `weights` and `biases` in the layout
  of
  [`coef.mlp()`](https://cetialphafive.github.io/roadrunner/reference/coef.mlp.md)
  with `standardized = TRUE`. For tests and warm starts.

- seed:

  A seed for the starting weights and the order of the rows in Adam.
  `NULL` uses R's generator as it is.

- nthreads:

  The number of threads; 0 takes `getOption("roadrunner.nthreads")` or
  all cores.

- na.action:

  `"impute"` (missing values are replaced by the column median, or the
  most common level) or `"omit"`.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md):
  the width of one hidden layer, `alpha` and the activation. An argument
  you supply keeps your value.

## Value

An object of class `"mlp"`: a list with the fitted `weights` and
`biases` (in the standardised units the network was trained in), the
final objective `loss`, its history `loss_curve`, `iterations`,
`converged` (`FALSE` when the fit stopped at `max_iter`; there is no
warning, and [`print()`](https://rdrr.io/r/base/print.html) says so),
and what [`predict()`](https://rdrr.io/r/stats/predict.html) needs.

## Details

**The model.** Each hidden layer computes `activation(W a + b)` from the
layer below; the output layer is linear. The output is the prediction
for a continuous outcome, the log-odds for a binary one and one score
per class (turned into probabilities by the softmax) for several
classes.

**What is minimised.** The weighted mean over the rows of half the
squared error, or of minus the log-likelihood for classes, plus
`alpha / (2 * sum(weights))` times the sum of all squared weights
(biases are not penalised). This is scikit-learn's objective, so `alpha`
means the same. The default is not scikit-learn's: see `alpha`.

**Solvers.** `"lbfgs"` uses all rows at every step (limited-memory BFGS
with a backtracking line search). It needs no learning rate, every step
lowers the objective, and it is usually the faster and more accurate
choice up to some tens of thousands of rows. `"adam"` takes many small
steps on mini-batches (Kingma and Ba 2015) and scales to large data.

**Standardising.** With `standardize = TRUE` the predictors, and a
continuous outcome, are centred and scaled to unit variance before
fitting, and the fit is returned in the original units (see
[`coef.mlp()`](https://cetialphafive.github.io/roadrunner/reference/coef.mlp.md)).
Networks train poorly on unscaled data.

**Reproducibility.** The starting weights are drawn with R's random
number generator (Glorot and Bengio's uniform rule), so
[`set.seed()`](https://rdrr.io/r/base/Random.html) or `seed` fixes the
fit. The fit does not depend on the number of threads.

**Checked against a formal specification.** The forward pass,
back-propagation, the objective, the L-BFGS direction and the Adam step
are defined in the Lean proof assistant in `dev/lean/core/RR/Mlp` of the
source repository, with machine-checked proofs, among others that
back-propagation returns the gradient of the objective and that every
L-BFGS direction points downhill (see `README-mlp.md` there). The
package's tests compare `mlp()` with that specification.

## References

Kingma, D. P. and Ba, J. (2015). Adam: a method for stochastic
optimization. *ICLR*.

Liu, D. C. and Nocedal, J. (1989). On the limited memory BFGS method for
large scale optimization. *Mathematical Programming* 45, 503-528.

Glorot, X. and Bengio, Y. (2010). Understanding the difficulty of
training deep feedforward neural networks. *AISTATS*.

## See also

[`predict.mlp()`](https://cetialphafive.github.io/roadrunner/reference/predict.mlp.md),
[`coef.mlp()`](https://cetialphafive.github.io/roadrunner/reference/coef.mlp.md)

## Examples

``` r
set.seed(1)
x <- matrix(runif(600), 200, 3)
y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
fit <- mlp(x, y, hidden = 16, seed = 1, nthreads = 1)
fit
#> Neural network (gaussian)
#> 200 rows, 3 predictors
#> Hidden layers: 16 (relu); 81 parameters, alpha = 1
#> Solver lbfgs: 76 iterations, converged; objective 0.043344
head(predict(fit, x))
#> [1]  1.1889168  0.6261332  0.1853369 -0.2749086  1.1475225 -0.2302933
```
