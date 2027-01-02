# Tune the settings of a learner

Searches for the settings of a roadrunner learner, or of any other model
given as a pair of functions, that predict held-out rows best. Offers
grid and random search, model-based search (TPE, Gaussian process,
random forest) and Hyperband, all on one engine written in C++; see
[`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
for the methods.

## Usage

``` r
rr_tune(
  learner,
  x,
  y,
  args = list(),
  weights = NULL,
  cluster = NULL,
  control = NULL,
  ...,
  fit = TRUE
)
```

## Arguments

- learner:

  Name of a learner: `"boosted_trees"`, `"frf"`, `"bart"`, `"ares"`,
  `"krls"`, `"bgam"`, `"enet"`, `"plda"`, `"cart"`, `"ferns"`, `"mlp"`
  or `"svm"`. Or your own model: a list with functions
  `fit(x, y, weights, ...)`, which gets the settings as further
  arguments, and `predict(object, newdata)`, which returns numbers,
  probabilities of the second class, or a matrix of class probabilities;
  it needs a `space`.

- x:

  Predictors: a data frame or matrix, as the learner takes them.

- y:

  Response, without missing values.

- args:

  Named list of arguments for the learner that stay fixed, such as
  `list(family = "binomial")`.

- weights:

  Observation weights, used by the fits and by the loss.

- cluster:

  Vector that names a cluster for each row. Rows of a cluster are never
  split between training and held-out rows. `krls` (squared-error loss)
  is also given the clusters of the rows of every fit, and chooses its
  `lambda` by leaving whole clusters out (its `cluster` argument).

- control:

  The options of the search, from
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md).

- ...:

  Options of the search by name, in place of `control`:
  `rr_tune("ares", x, y, method = "random", trials = 60)`.

- fit:

  Fit the learner to all rows with the settings found?

## Value

A list of class `"rr_tune"`:

- best:

  the settings found, a named list;

- value, default_value:

  the metric for them and for the defaults (the first trial);

- metric:

  its name;

- trials:

  a data frame with one row per trial: its settings, `value`, `loss`
  (what was minimised), `folds` (how many it was scored on), `status`
  (`"done"`, `"dropped"` by racing or Hyperband, or `"failed"`) and
  `seconds`;

- errors:

  the messages of failed trials;

- kept_defaults:

  `TRUE` when `ares` kept its defaults by the rule above;

- fit:

  the final fit, when `fit = TRUE`;

- validation:

  the row numbers of the validation set, a list with one vector for each
  repeat, when they were held out of `x`;

- learner, args, space, method, folds, seed, seconds:

  how it was run.

[`predict()`](https://rdrr.io/r/stats/predict.html) on it predicts from
the final fit, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
course of the search and the effect of each setting.

## Details

Every fitter with settings to tune also takes the search as its `tune`
argument: `boosted_trees(x, y, tune = TRUE)` returns the fit with the
settings found, with the search in `$tuning`. The rule is the same
everywhere: **an argument you supply keeps your value, and the settings
you leave alone are tuned.**
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
tunes all its learners with `tune.control`.

## What is tuned

`rr_tune_space(learner, x, y)` shows the default space for your data.
Some settings are not searched but found within each trial, at no extra
cost: the number of rounds of `boosted_trees` (from the loss after each
round on the held-out rows, up to `iterations`, 2000 if not given) and
of `bgam`, and `lambda` of `enet` and `krls`. If you supply one of them
it stays as given.

`ares` compares a grid of 36 settings, which costs little because
settings that share a `degree` share a forward pass. It keeps its
defaults when the best trial would not beat them without its best fold.
`krls` searches the kernel width and whether each column gets a width of
its own, and takes the widest kernel within 1% of the best. `enet`
searches `alpha`, and whether to relax the fit, to add squares and to
add interactions, each of which it does only for a loss at least 5%
lower. `squares = FALSE` and `interactions = FALSE` keep them out.
Interactions are not tried when they would make more than 5,000 columns
or 20 million values. The search uses `thresh = 1e-5` unless you give
`thresh`. With three or more classes a relaxed fit refits at most one
coefficient per 10 rows (`maxp`), unless you give `relax` or `maxp`.

`mlp` searches the width of one hidden layer, `alpha` and the activation
(relu or tanh). `svm` searches `cost`, the kernel's `gamma` and, for a
numeric response, `epsilon`. Its classes are scored by the error rate,
since a support vector machine gives no probabilities; with two classes
and `probability = TRUE` (or a metric that needs probabilities) they are
scored by the probabilities of
[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)'s
fitted curve, which costs about four more fits for each fit.

During the search `frf` grows at most 250 trees and `bart` keeps at most
300 draws. The final fit uses the numbers you asked for, or the
defaults.

## How good is the reported loss

The loss of the best trial is the smallest of many, so it is a little
too good. To judge the tuned model, use rows the search has not seen.

## See also

[`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md),
[`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md),
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300 * 5), 300, dimnames = list(NULL, letters[1:5]))
y <- x[, 1] * x[, 2] + sin(2 * x[, 3]) + rnorm(300, sd = 0.3)
tn <- rr_tune("ares", x, y, trials = 15, seed = 1)
tn
#> Tuned ares(): 15 trials (gp), 0.1 s
#>   rmse: 0.89379 (defaults: 1.2236), 5-fold cross-validation
#>   degree = 2
#>   penalty = 1
#>   nk = 42
tn$best
#> $degree
#> [1] 2
#> 
#> $penalty
#> [1] 1
#> 
#> $nk
#> [1] 42
#> 
head(predict(tn, x))
#> [1] -0.29148823  0.24476112  0.64067893  0.30175167 -0.07233183 -0.83405902

# the same from the fitter; degree stays at 2
fit <- ares(x, y, degree = 2, tune = rr_tune_control(trials = 10, seed = 1))
fit$tuning$best
#> $penalty
#> [1] 1
#> 
#> $nk
#> [1] 21
#> 

# a validation set in place of cross-validation: a fifth of the rows
rr_tune("ares", x, y, trials = 15, validation = 0.2, seed = 1)
#> Tuned ares(): 15 trials (gp), 0 s
#>   rmse: 0.31653 (defaults: 1.448), a validation set of 60 rows
#>   degree = 2
#>   penalty = 3
#>   nk = 42

# a model of your own
nn <- list(fit = function(x, y, weights, k) list(x = x, y = y, k = k),
           predict = function(object, newdata) apply(newdata, 1, function(r)
             mean(object$y[order(colSums((t(object$x) - r)^2))[seq_len(object$k)]])))
rr_tune(nn, x, y, space = list(k = rr_int(1, 50, log = TRUE)), trials = 8, seed = 1)$best
#> $k
#> [1] 3
#> 
```
