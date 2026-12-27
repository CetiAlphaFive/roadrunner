# How to tune

Collects the options of a search. Use it as the `tune` argument of a
fitter (`boosted_trees(x, y, tune = rr_tune_control(trials = 100))`), as
`tune.control` in
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md),
or give the same options to
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
directly.

## Usage

``` r
rr_tune_control(
  method = c("auto", "gp", "forest", "tpe", "hyperband", "random", "sobol", "grid"),
  trials = 40L,
  folds = 5L,
  repeats = 1L,
  metric = "auto",
  space = NULL,
  race = TRUE,
  batch = 4L,
  initial = NULL,
  grid.levels = 3L,
  time.limit = Inf,
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- method:

  Search method, see below.

- trials:

  Number of settings to try, the defaults included.

- folds:

  Number of cross-validation folds, or a vector with one fold label per
  row. Not used by
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  and
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md),
  which are scored on their out-of-bag rows, nor by a squared-error
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  which has a formula for its leave-one-out error (all three use folds
  when `cluster` or a vector of folds is given).

- repeats:

  Repeat the cross-validation this many times with new folds. Steadier
  on small data, and as many times slower.

- metric:

  What to minimise. `"auto"` is squared error (reported as `rmse`) for a
  numeric response, and for classes the log loss, or the Brier score for
  learners whose probabilities can be exactly 0 or 1 (`frf`, `cart`), or
  the error rate (`ferns`). Others: `"mae"`; `"logloss"`, `"brier"`,
  `"error"`, `"auc"` (one minus the area is minimised, the area is
  reported; two classes only); `"poisson"` and `"gamma"` (deviances). A
  function `f(y, pred, weights)` that returns a number to minimise also
  works; for two classes `y` is 0/1 and `pred` the probability of the
  second, for more `y` holds class numbers and `pred` a matrix of
  probabilities.

- space:

  A search space that replaces the learner's default one: a named list,
  see
  [`rr_num()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  and
  [`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md).
  For
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md),
  a list of such lists by learner:
  `list(ares = list(degree = 1:2), frf = list(mtry = 1:4))`; a learner
  not named keeps its default space.

- race:

  Drop poor settings after a few folds?

- batch:

  Number of settings proposed at a time. Larger batches use many cores
  better and learn a little less from each trial. The result depends on
  it, but not on the number of threads.

- initial:

  Number of evenly spread settings to try before a model takes over.
  Default: 10 or a quarter of `trials`, whichever is smaller, but at
  least 4.

- grid.levels:

  Values per numeric setting for `method = "grid"`: one number, or a
  named vector with one for each setting (the others get 3).

- time.limit:

  Stop starting new trials after this many seconds. A search that stops
  this way depends on the speed of the machine.

- seed:

  A whole number that fixes the folds, the search and the learner's own
  random numbers; `NULL` draws one from R's generator.

- verbose:

  Print progress?

## Value

A list of class `"rr_tune_control"`.

## Search methods

- `"grid"`: every combination of `grid.levels` values per numeric
  setting and all the choices. `trials` is not used.

- `"random"`: random points of the space. `"sobol"`: points spread
  evenly over it.

- `"tpe"`: the tree-structured Parzen estimator (Bergstra et al. 2011)
  in the multivariate form Optuna uses: settings are drawn where good
  trials are dense relative to poor ones.

- `"gp"`: Bayesian optimisation with a Gaussian process and expected
  improvement. The model is refitted after each batch.

- `"forest"`: Bayesian optimisation with a random forest as the model,
  as in SMAC (Hutter, Hoos and Leyton-Brown 2011).

- `"hyperband"`: many settings are tried on a small share of the rows
  and the best third move on to three times as many (Li et al. 2018).
  New settings are proposed by TPE once there are enough trials, which
  is the BOHB method (Falkner, Klein and Hutter 2018). `trials` then
  counts full-size evaluations' worth of work. Meant for large data.

- `"auto"` (default): `"gp"`; `"grid"` when there are no more than
  `trials` combinations in all.

The first trial is always the learner's own default settings, so a
search can only replace them with something that did better on the same
held-out rows.

## Racing

With `race = TRUE` a setting is first scored on two folds. If its loss
there is so far above that of the best setting so far that the remaining
folds are unlikely to make up for it, those folds are skipped. The
spread of the fold-by-fold differences seen so far in the search decides
what is unlikely. Dropped settings are kept in the table of trials with
an estimated loss and can never be chosen.

## References

Bergstra, J., Bardenet, R., Bengio, Y. and Kegl, B. (2011). Algorithms
for hyper-parameter optimization. *NeurIPS 24*.

Falkner, S., Klein, A. and Hutter, F. (2018). BOHB: robust and efficient
hyperparameter optimization at scale. *ICML*.

Hutter, F., Hoos, H. H. and Leyton-Brown, K. (2011). Sequential
model-based optimization for general algorithm configuration. *LION 5*.

Li, L., Jamieson, K., DeSalvo, G., Rostamizadeh, A. and Talwalkar, A.
(2018). Hyperband: a novel bandit-based approach to hyperparameter
optimization. *JMLR* 18(185).

## See also

[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)

## Examples

``` r
rr_tune_control("tpe", trials = 100, metric = "auc")
#> Tuning: method "tpe", 100 trials, 5 folds, metric "auc"
```
