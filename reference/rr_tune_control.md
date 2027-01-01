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
  validation = NULL,
  refit = NULL,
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

  Repeat the cross-validation this many times with new folds, or draw
  this many validation sets when `validation` is a share. Steadier on
  small data, and as many times slower.

- validation:

  Score settings on one validation set in place of cross-validation: a
  share of the rows such as `0.2`, drawn at random (`TRUE` for 0.2); a
  logical vector, `TRUE` for the rows to hold out; or a set of its own,
  `list(x, y)`, optionally with `weights`. See *Validation set*.

- refit:

  After a search with a `validation` set, should the final fit learn
  from its rows too? Default: yes for rows held out of `x`, no for a set
  given as a list.

- metric:

  What to minimise. `"auto"` is squared error (reported as `rmse`) for a
  numeric response, and for classes the log loss, or the Brier score for
  learners whose probabilities can be exactly 0 or 1 (`frf`, `cart`), or
  the error rate (`ferns`, `svm`). Others: `"mae"`; `"logloss"`,
  `"brier"`, `"error"`, `"auc"` (one minus the area is minimised, the
  area is reported; two classes only); `"poisson"` and `"gamma"`
  (deviances). A function `f(y, pred, weights)` that returns a number to
  minimise also works; for two classes `y` is 0/1 and `pred` the
  probability of the second, for more `y` holds class numbers and `pred`
  a matrix of probabilities.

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

## Validation set

With `validation` each setting is fitted once instead of once per fold,
which is several times faster, but the choice rests on fewer rows. It
suits large data; on small data cross-validation is the safer choice.
The held-out rows also choose the number of rounds of `boosted_trees`
and `bgam` and the `lambda` of `enet`; `frf`, `ferns` and `krls` are
scored on them in place of their out-of-bag or leave-one-out error.

- `validation = 0.2` draws the rows at random, with classes and low and
  high responses in proportion and the rows of a `cluster` together. The
  final fit uses all rows. This is the default of CatBoost's
  `grid_search()`.

- A logical vector chooses the rows, for instance the latest ones of a
  time series.

- `validation = list(x_valid, y_valid)` is a set of its own, which the
  final fit does not see, unless `refit = TRUE`.
  `boosted_trees(x, y, eval_set = list(x_valid, y_valid), tune = TRUE)`
  is the same.

`repeats = 3` with a share draws three validation sets and averages over
them.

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
