# Fast cross-fitted causal ensemble

`meep()` produces honest, cross-fitted (out-of-fold) nuisance estimates
for use in Double Machine Learning (DML) and causal-forest workflows.
For an outcome `y`, an optional `treatment`, and covariates `X`, it
cross-fits an ensemble of the package's base learners – by default
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
(MARS),
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
(Kernel Regularized Least Squares),
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
and
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
(penalized LDA), with
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
(P-spline boosting) available opt-in – and returns the out-of-fold
predictions \\\hat E\[Y\mid X\]\\ and (when `treatment` is supplied)
\\\hat E\[D\mid X\]\\, plus the residuals \\Y-\hat Y\\ and \\D-\hat D\\.

## Usage

``` r
meep(
  X,
  y,
  treatment = NULL,
  folds = 5L,
  learners = c("ares", "krls", "ols", "logreg", "plda"),
  extra.learners = NULL,
  ensemble = c("stack", "average", "best"),
  arm_models = c("auto", "always", "never"),
  family = NULL,
  treatment_family = NULL,
  tune = c("once", "per_fold", "none"),
  na.action = c("impute", "omit"),
  encoding = c("per_learner", "onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  calibrate = c("isotonic", "none"),
  calibrate_bounds = c(0.001, 1 - 0.001),
  cluster = NULL,
  weights = NULL,
  seed = NULL,
  nthreads = NULL,
  ares_args = list(),
  krls_args = list(),
  ols_args = list(),
  logreg_args = list(),
  bgam_args = list(),
  plda_args = list(),
  forest_args = list(),
  bart_args = list(),
  verbose = FALSE,
  frf_args = list(),
  boosted_trees_args = list(),
  enet_args = list(),
  tabpfn_args = list(),
  mlp_args = list(),
  svm_args = list(),
  nuisances = NULL,
  final_fit = c("lazy", "eager"),
  tune.control = NULL,
  ...
)
```

## Arguments

- X:

  An n-by-p numeric matrix or data.frame of covariates. Factor columns
  in a data.frame are expanded by the base fitters, except for `frf`,
  `boosted_trees` and `tabpfn`, which take them (and missing values) as
  they are.

- y:

  Length-n outcome vector.

- treatment:

  Optional length-n treatment / exposure vector. `NULL` gives an
  outcome-only fit (no `d_hat_oof`, no arm models).

- folds:

  Either a single integer `K` (number of folds), or a length-n integer
  vector of fold ids that is honored verbatim. Given together with
  `cluster`, a fold vector must keep every cluster in one fold (see
  `cluster`).

- learners:

  Character subset of
  `c("ares", "krls", "ols", "logreg", "plda", "bgam", "frf", "bart", "boosted_trees", "enet", "lasso", "ridge", "mlp", "svm", "tabpfn")`
  (see *Learners by name*), or a named list of adapter closures
  (extensibility hook). The default is
  `c("ares", "krls", "ols", "logreg", "plda")`; `"bgam"` is opt-in.
  `ares` and `krls` are family-agnostic and apply to every nuisance.
  `"ols"`, `"logreg"`, and `"plda"` are applied *per nuisance by
  family*: gaussian (continuous) targets get `ols`, binomial (binary)
  targets get `logreg` and `plda`. So gaussian nuisances draw on
  `{ares, krls, ols}` and binomial nuisances on
  `{ares, krls, logreg, plda}`. `ols`/`logreg` are unregularized linear
  learners with no hyperparameters (so `tune` is a no-op for them – a
  plain refit per fold); `plda` is the penalized-LDA classifier and is
  classification-only. `plda` has no observation-weight support: passing
  `weights` while `"plda"` is among the (built-in) `learners` is an
  error. A learner that does not apply to a nuisance is skipped, leaving
  an all-`NA` OOF column that the ensemble excludes; it is not counted
  as a fold failure. Narrowing `learners` to names that are all
  family-incompatible with a nuisance (for example `learners = "ols"`
  with a binary outcome) is an error. Custom list-learners are never
  family-filtered.

- extra.learners:

  `NULL` (default, off). A character vector subset of
  `c("forest", "BART")` adding external-package learners to the stack:
  `"forest"` = random forest via the suggested ranger package, `"BART"`
  = Bayesian Additive Regression Trees via the suggested dbarts package.
  These packages are **not** dependencies of roadrunner; if an extra
  learner is requested but its package is not installed, `meep()` errors
  with an install hint. Both are family-agnostic (gaussian + binomial)
  and use package defaults – `tune` is a no-op for them (a plain refit
  per fold, no tuning / freeze), exactly like `ols`/`logreg`. Tokens are
  case-insensitive (`"BART"`, `"bart"` both resolve to the same
  learner). Cannot be combined with a custom list of `learners`.

- ensemble:

  How to combine learners: `"stack"` (non-negative least squares on the
  OOF matrix, the coefficients then divided by their sum; see *What is
  honest, and the stacking weights*), `"average"` (equal weights), or
  `"best"` (pick the single lowest-OOF-loss learner). If a learner fails
  on some folds and `"stack"` gives every learner that predicted a row
  zero weight, those out-of-fold values are `NA` and `meep()` warns
  (only when a learner fit failed for that nuisance; rows dropped by
  `na.action = "omit"` do not warn); `"average"` fills them from the
  other learners.

- arm_models:

  `"auto"` fits arm-specific outcome models (\\\mu_0\\, \\\mu_1\\) only
  when the treatment is binary; `"always"` forces them; `"never"`
  suppresses them.

- family:

  Outcome family, `"gaussian"` or `"binomial"`. `NULL` auto-detects.

- treatment_family:

  Treatment family, `"gaussian"` or `"binomial"`. `NULL` auto-detects.

- tune:

  One of `"once"`, `"per_fold"`, `"none"`. See *Tuning*.

- na.action:

  Missing-value strategy for the predictors `X`, threaded into the
  learners that fill or drop (`ares`, `krls`, `ols`, `logreg`, `bgam`,
  `plda`, `enet`); not into `frf`, `boosted_trees`, `tabpfn`, which take
  missing values natively, nor into `bart`, which uses its own
  `"na.learn"` unless `na.action = "omit"` is given here or `bart_args`
  says otherwise (see *Missing values and factors*, including the
  `"omit"` rule). One of `"impute"` (default; median fill) or `"omit"`
  (drop rows with non-finite predictors). A per-learner `*_args` entry
  (e.g. `ols_args = list(na.action = "omit")`) overrides this value for
  that learner. The external `extra.learners` (`"forest"`, `"BART"`) are
  **not** passed `na.action`. For the expand-first learners (`ols`,
  `logreg`, `bgam`, `plda`), `NA`s in factor / character predictor
  columns are imputed on the expanded indicator scale under `"impute"`;
  use `"omit"` to drop such rows.

- encoding:

  Factor / categorical encoding for the predictors `X`, threaded into
  the learners that expand factors (`ares`, `krls`, `ols`, `logreg`,
  `bgam`, `plda`, `bart`, `enet`); not into `frf`, `boosted_trees`,
  `tabpfn`. `bart` expands factors by default and keeps them as factors
  with `bart_args = list(encoding = "native")`. One of `"per_learner"`
  (default), `"onehot"`, `"means"`, `"integer"`, or `"auto"`.
  `"per_learner"` picks a sensible default per learner and per factor
  column: a binary factor is one-hot (0/1) everywhere; a multi-level
  (\>=3) factor uses sufrep `"means"` for the flexible learners
  (`krls`/`ares`/`bgam`) and `"onehot"` for the linear ones
  (`ols`/`logreg`/`plda`), falling back to `"onehot"` when `X` has no
  numeric covariate. This intentionally lets learners encode factors
  differently, which decorrelates the stacked ensemble. Any other value
  forces that single mode on all built-in learners. A per-learner
  `*_args` entry (e.g. `ols_args = list(encoding = "means")`) overrides
  this for that learner. The external `extra.learners` (`"forest"`,
  `"BART"`) are **not** passed `encoding`.

- encoding_spec:

  Optional explicit encoding specification threaded into the built-in
  learners alongside `encoding` (`NULL` by default). A per-learner
  `*_args` entry overrides it; the external `extra.learners` are not
  passed `encoding_spec`.

- calibrate:

  One of `"isotonic"` (default) or `"none"`. `"isotonic"` post-processes
  each cross-fitted *binomial* nuisance (the propensity \\\hat E\[D\mid
  X\]\\ and any binary-outcome nuisance) through pooled isotonic
  calibration – causal isotonic calibration of van der Laan, Carone,
  Luedtke and van der Laan (2023). This improves propensity calibration
  and the coverage of downstream DML / AIPW intervals at no extra
  fitting cost. The map is monotone, so it does **not** change the ROC /
  AUC of the nuisance – only the probability scale. `"none"` disables
  calibration. See *Propensity calibration*.

- calibrate_bounds:

  Numeric length-2; calibrated probabilities are truncated to this range
  (default `c(0.001, 0.999)`). Truncation is mandatory: isotonic
  regression emits exactly 0 / 1 in its end blocks, which would let an
  inverse-propensity weight blow up.

- cluster:

  Optional length-n grouping vector. Folds are assigned at the cluster
  level so each cluster lands entirely within one fold. When `folds` is
  a vector, it is checked instead: it must be constant within every
  cluster, and `meep()` stops, naming a cluster, when it is not
  (otherwise rows of a cluster would train the model that predicts the
  others). The clusters are also passed to the tuning by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  (`ares` and `krls` by default, every tuned learner with
  `tune.control`), which keeps them together in its own folds, and to
  the cross-validation that `bgam`, `plda`, `enet`, `lasso` and `ridge`
  run inside their own fit (of `mstop`, of `lambda` and `K`, of
  `lambda`): there too whole clusters are dealt into the folds, among
  the rows the learner is fitted on, in every fold, for `tune = "once"`
  and in the fits that
  [`predict()`](https://rdrr.io/r/stats/predict.html) uses. `krls`
  chooses its `lambda` by leaving whole clusters out instead of single
  rows (its `cluster` argument), in the same fits and in those that
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  makes for it; not for a binomial nuisance (its logistic loss chooses
  `lambda` by a leave-one-out deviance over the rows, unless `krls_args`
  has `lambda.method = "cv"`), nor with `lambda.method = "gcv"` or
  `"mll"` in `krls_args`. A learner's own `cluster` or `foldid` in its
  `*_args` is not needed. With too few clusters among the rows of a fit
  for that (fewer than two, three for `enet`), or when `plda` would have
  to validate on every row of a class, that learner fails there and is
  reported in `fold_failures`.

- weights:

  Optional length-n case weights, forwarded to every base fit and into
  the NNLS stacking objective. Not supported by `plda` or `tabpfn`, nor
  by `bart` for a binomial nuisance (an error before any fitting).

- seed:

  Optional integer seed for fold construction. It is also the seed of
  every fit of `frf`, `bart`, `boosted_trees`, `enet`, `tabpfn` and of
  custom adapters that name a `seed` argument; see *Seeds and threads*.

- nthreads:

  Number of threads for the learners, or `NULL` (default) to leave each
  learner at its own default. A single integer is passed as `nthreads`
  to every built-in learner (`0` = all available threads) and as
  `num.threads` to the forest and to `frf`; it also reaches `bart`,
  `boosted_trees`, `enet` and adapters that name an `nthreads` argument
  (not `tabpfn`). An `nthreads` given in a learner's own argument list
  takes precedence. The built-in learners return the same fit for every
  thread count, so the ensemble does too (not promised for `tabpfn`,
  `forest`, `BART`).

- ares_args:

  A named list of extra arguments spliced into every
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  call.

- krls_args:

  A named list of extra arguments spliced into every
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  call.

- ols_args:

  A named list of extra arguments spliced into every
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  call (only relevant when `"ols"` is among `learners`).

- logreg_args:

  A named list of extra arguments spliced into every
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  call (only relevant when `"logreg"` is among `learners`).

- bgam_args:

  A named list of extra arguments spliced into every
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  call (only relevant when `"bgam"` is among `learners`).

- plda_args:

  A named list of extra arguments spliced into every
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  call (only relevant when `"plda"` is among `learners`; plda is
  binomial-only).

- forest_args:

  A named list of extra arguments spliced into every
  [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  call (only relevant when `"forest"` is among `extra.learners`). By
  default the forest uses all available cores (`num.threads = 0`);
  override with `forest_args = list(num.threads = k)`. The adapter-set
  `x`/`y`/`probability` arguments are not overridable.

- bart_args:

  A named list of extra arguments spliced into every
  [`dbarts::bart()`](https://rdrr.io/pkg/dbarts/man/bart.html) call when
  `"BART"` is among `extra.learners` (a key the adapter also sets, e.g.
  `keeptrees`, `verbose`, takes the user value), or into every
  roadrunner
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  call when `"bart"` is among `learners` (the adapter owns `x`, `y`,
  `family`, `weights`). For roadrunner's
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md):
  `na.action` (default `"na.learn"`, see *Missing values and factors*)
  and `encoding = "native"` (native factors, opt-in) are the two entries
  that change how missing values and factors are handled.

- verbose:

  Logical; if `TRUE`, print progress per nuisance / fold.

- frf_args:

  A named list of extra arguments spliced into every
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  call (when `"frf"` is among `learners`). The adapter owns `x`, `y`,
  `probability` and `sample.weights`; every other key, including `seed`,
  `num.threads` and `na.action`, takes the user value.

- boosted_trees_args:

  A named list of extra arguments spliced into every
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  call. The adapter owns `x`, `y`, `loss_function` and `weights`.

- enet_args:

  A named list of extra arguments spliced into every
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  call of `"enet"`, `"lasso"` and `"ridge"` (binomial and gaussian
  nuisances). The adapter owns `x`, `y`, `family` and `weights`, and for
  `"lasso"` and `"ridge"` also `alpha` (1 and 0); an `alpha` given here
  applies to `"enet"` only.

- tabpfn_args:

  A named list of extra arguments spliced into the
  [`tabpfn::tab_pfn()`](https://tabpfn.tidymodels.org/reference/tab_pfn.html)
  call (the adapter owns `x` and `y`). When it has no `control` element
  and `seed` is set,
  `control = tabpfn::control_tab_pfn(random_state = seed)` is added.
  TabPFN is slow per fit, accepts no weights, and has CPU row limits
  (5,000 rows on CPU for version v3.5 unless
  `ignore_pretraining_limits = TRUE`).

- mlp_args:

  A named list of extra arguments spliced into every
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  call. The adapter owns `x`, `y`, `family` and `weights`.

- svm_args:

  A named list of extra arguments spliced into every
  [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
  call. The adapter owns `x`, `y`, `weights` and `probability`.

- nuisances:

  `NULL` (default: the legacy rule) or a character vector drawn from
  `c("outcome", "treatment", "mu0", "mu1")`; see *Choosing nuisances*.

- final_fit:

  `"lazy"` (default) or `"eager"`; see *Eager final fit*.

- tune.control:

  `TRUE`, the name of a search method, or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md),
  to tune `ares`, `krls`, `plda`, `bgam`, `frf`, `bart`,
  `boosted_trees`, `enet`, `mlp` and `svm` with
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  see *Tuning*. `NULL` (default): only `ares` and `krls` that way.

- ...:

  Currently unused; reserved.

## Value

An object of S3 class `"meep"`: a list with `y_hat_oof`, `d_hat_oof`,
`mu0_hat_oof`, `mu1_hat_oof`, `y_resid`, `d_resid`, `folds`,
`oof_matrix` (per-nuisance n-by-L matrices), `ensemble_weights`,
`learner_cv_perf`, `learners`, `family`, `treatment_family`, `tune`,
`calibrate`, `calibrate_bounds`, `calibrators` (a named list of stored
isotonic calibrators, one per nuisance, `NULL` for nuisances that were
not calibrated), `ensemble`, `n`, `p`, `frozen_hyperparams`, `tuning`
(with `tune = "once"`: the
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
results by family and learner), `fold_failures`, `cluster`, `weights`,
`seed`, and `call`, plus `nuisances` (the fitted nuisance names, in fit
order), `final_fit` and `learner_info` (per learner, whether it took
missing values and factors natively; for `bart` it records what the call
did). `y_hat_oof`, `d_hat_oof`, `mu0_hat_oof`, `mu1_hat_oof`, `y_resid`
and `d_resid` are `NULL` for a nuisance that was not fitted.

## Details

`meep()` does **not** estimate a treatment effect. The honest OOF
predictions are meant to be handed to a downstream DML estimator or to
[`grf::causal_forest()`](https://rdrr.io/pkg/grf/man/causal_forest.html)
(see Examples). Because each column of the OOF prediction matrix already
comes from a model that never saw the row it predicts, the stacking
ensemble (`ensemble = "stack"`) can fit non-negative least squares
directly on that matrix without a second layer of nesting – leakage is
already purged column-wise. What that does and does not give is in *What
is honest, and the stacking weights*.

## What is honest, and the stacking weights

Each **column** of an out-of-fold matrix is honest: with `tune = "none"`
or `"per_fold"`, a learner's prediction for a row does not change when
the responses, weights or predictors of the rows of that row's fold are
changed (with `cluster`: of any row of its cluster).

- `tune = "once"` (the default) chooses the settings from **all** rows,
  the row being predicted included, and then uses them in every fold. A
  row's response can therefore reach its own out-of-fold prediction
  through the settings chosen, and the statement above no longer holds
  exactly. Use `"per_fold"` or `"none"` when it must.

- The **combination** is fitted on all rows. The weights of
  `ensemble = "stack"`, the choice of `ensemble = "best"` and the
  isotonic calibration are computed from the whole out-of-fold matrix
  and every response, so `y_hat_oof` for a row depends on that row's own
  response through these few numbers, although every column is honest.

- The guard against absurd predictions (see *Graceful degradation*)
  compares with the largest absolute response over all rows, so it also
  looks at the responses of the fold being predicted.

The stacking weights are the non-negative least-squares coefficients of
the response on the out-of-fold columns (no intercept, squared error
also for a binomial nuisance), **divided by their sum**. Before that
division the stack fits the out-of-fold data at least as well as every
single learner and every average of learners. After it that need not be
so: a learner that predicts twice the response gets the coefficient 1/2
and then the weight 1, and the stack is worse in sample than another
learner that would have done better alone. `$learner_cv_perf` shows each
learner's loss for comparison. The weights do not depend on the units of
the response (multiplying a continuous `y` or `treatment` by a positive
number leaves them unchanged up to rounding, as far as the learners
themselves follow the change of units), but they do change when a
constant is added to it.

## Family auto-detection

When `family` is `NULL`, a binary `y` (exactly two distinct values)
triggers `ares(family = "binomial")` and `krls(loss = "logistic")`;
otherwise the gaussian path is used. The same logic applies to
`treatment_family`: a binary treatment is modelled as a propensity score
via logistic regression, a continuous treatment via gaussian regression.
A treatment with three or more distinct values is rejected (multi-valued
/ continuous-treatment IRM is out of scope).

The family also governs which default learners are fitted for each
nuisance. `ares` and `krls` are family-agnostic and always apply. `ols`
is fitted only for gaussian (continuous) nuisances; `logreg` and `plda`
are classification learners fitted only for binomial (binary) nuisances.
Because the Y-model and the D-model can differ in family, applicability
is resolved *per nuisance*: a gaussian outcome with a binary treatment
fits `ols` for `outcome`/`mu0`/`mu1` and `logreg`/`plda` for
`treatment`. A learner that does not apply to a nuisance is simply
skipped – its OOF column stays all-`NA` and it is *not* recorded as a
fold failure.

## Tuning (`tune`)

- `"once"` (default) – tune each learner on the full data, freeze the
  resulting hyperparameters, and refit those frozen settings within
  every fold. Standard DML practice: fit honesty (cross-fitting) is what
  protects inference; freezing hyperparameters is a deliberate, second-
  order compromise. The settings are chosen from all rows, so with
  `"once"` an out-of-fold prediction is not strictly independent of the
  responses of its own fold (see *What is honest, and the stacking
  weights*).

- `"per_fold"` – tune independently inside every fold, on the training
  rows of that fold only. Purist option; slower.

- `"none"` – the fast path. Call
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  and
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  with their own default arguments (plus anything passed via `ares_args`
  / `krls_args`). Nothing is tuned; `bgam` runs `mstop_max` (300) steps
  unless `bgam_args` has `mstop`.

By default `ares` and `krls` are tuned by
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
and `bgam` and `plda` choose `mstop` and `lambda` by cross-validation,
as they do on their own (with `cluster`, in folds of whole clusters);
the others are not tuned. With `tune.control` every learner that has
settings is tuned by
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
also `frf`, `bart`, `boosted_trees`, `enet`, `mlp` and `svm`: once per
family of nuisance on all rows (`"once"`), or separately in every fold
(`"per_fold"`). Arguments in a learner's `*_args` stay fixed, `cluster`
and `weights` are respected, and the searches are returned in `$tuning`
(with `"once"`). Example:
`meep(X, y, treatment, learners = c("frf", "boosted_trees"), tune.control = rr_tune_control(trials = 30))`.
`rr_tune_control(validation = 0.2)` tunes on a random fifth of the rows
in place of cross-validation.

## Propensity calibration

With `calibrate = "isotonic"` (the default), every cross-fitted
*binomial* nuisance – the propensity score and any binary-outcome
nuisance – is recalibrated by a pooled isotonic regression of the
response on the already-cross-fitted combined (stacked) prediction
(causal isotonic calibration; van der Laan, Carone, Luedtke & van der
Laan 2023). The calibration is *pooled* on the out-of-fold predictions –
isotonic regression is low-complexity, so no extra cross-fitting layer
is needed – and only the combined `*_hat_oof` vector is calibrated; the
per-learner `oof_matrix` columns stay on their raw scale. Because the
calibration map is monotone non-decreasing, the ranking of the
propensity (and hence its ROC / AUC) is preserved; only the probability
scale changes. Calibrated probabilities are truncated to
`calibrate_bounds` so that the 0 / 1 end blocks of the isotonic fit
cannot produce exploding inverse-propensity weights. The recalibrated
propensity flows automatically into `d_resid` (and the recalibrated
outcome probability into `y_resid`). This still holds with the new
arguments: a binary arm model (`mu0`, `mu1`) is recalibrated too, and
`calibrate = "none"` turns it off.

## External learners

`extra.learners` opts external-package models into the stack without
making those packages dependencies of roadrunner. `"forest"` uses ranger
and `"BART"` uses dbarts; both live in `Suggests`, so you must install
them yourself (`install.packages("ranger")` /
`install.packages("dbarts")`). Requesting an extra learner whose package
is absent is a clear error, not a silent skip. The external learners are
family-agnostic (they serve gaussian and binomial nuisances alike) and
run with package defaults plus any `forest_args` / `bart_args`; `tune`
does not apply to them (no tuning, no hyperparameter freezing – a plain
refit per fold). Their cross-fitted OOF columns join the same NNLS
stacking / average / best ensemble as the built-in learners.

## What stays the same

Defaults are unchanged. `nuisances = NULL`, `final_fit = "lazy"` and the
default `learners` behave as before, and 20 calls checked against
0.0.0.9085 were equal or within the release's own run-to-run noise
(largest difference 1.8e-14). Two kinds of call change on purpose: (1) a
`learners` vector that includes `"frf"`, `"bart"`, `"boosted_trees"`,
`"enet"`, `"lasso"`, `"ridge"` or `"tabpfn"` now fits that learner; on
0.0.0.9085 such a name was silently ignored when another name in the
vector was valid; (2) a custom adapter whose `fit` or `predict` names a
`seed` or `nthreads` argument now receives meep's `seed` / `nthreads`
when you pass them. A user-supplied list of adapters is otherwise
treated exactly as before, whatever its element names (checked: 20
adapter-name by family by alone/mixed cells and 8 legacy-name cells were
identical to the release with deterministic adapters). The 20 calls
covered default learners, binary and continuous treatment, outcome-only
fits, ensemble rules, tuning settings, weights, clusters, user folds,
`arm_models`, `nthreads`, data frames with factors and missing values,
`extra.learners`, a custom adapter and calibration bounds. The release
is not bit-for-bit repeatable on some fields. One caveat that is older
than this version: with a `folds` vector, `seed` did not govern the
tuning of `ares` and `krls`; it now seeds R's random number generator
before they run, so two identical calls agree (with a single `folds`
number, `seed` already did).

## Choosing nuisances

`nuisances = NULL` (default) fits what `meep()` always fitted: the
pooled outcome model, the treatment model when `treatment` is given, and
the arm models `mu0` / `mu1` according to `arm_models`. A character
vector drawn from `c("outcome", "treatment", "mu0", "mu1")` fits exactly
those, always in that order. `nuisances = c("mu0", "mu1")` fits the arm
models only (no pooled outcome model, no treatment model), which is what
a doubly robust learner with a known propensity needs: `treatment` may
be supplied without `"treatment"` in `nuisances`; it is validated as
usual and defines the arms, but no propensity model is fitted. Arm
models need a binary `treatment` and are an error with
`arm_models = "never"`; `"treatment"` needs a non-`NULL` `treatment`. A
nuisance that is not fitted has no entry in `oof_matrix`,
`ensemble_weights`, `calibrators` or `learner_cv_perf`, and its
`*_hat_oof` (and `y_resid` / `d_resid`) are `NULL`. The fitted names are
returned in `$nuisances`. With `tune = "once"`, hyperparameters are
frozen only for the families of the nuisances that are fitted.

## Learners by name

Besides `"ares"`, `"krls"`, `"ols"`, `"logreg"`, `"plda"` and `"bgam"`,
`learners` accepts `"frf"`
([`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)),
`"bart"`
([`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)),
`"boosted_trees"`
([`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)),
`"enet"`, `"lasso"` and `"ridge"`
([`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
with its default `alpha`, `alpha = 1` and `alpha = 0`), `"mlp"`
([`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md),
a neural network), `"svm"`
([`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md),
a support vector machine: regression for a continuous nuisance, and for
a binary one the two-class machine with `probability = TRUE`, which
costs five more fits each time) and `"tabpfn"` (the CRAN package tabpfn;
it needs a Python environment with the TabPFN model, see
[`?tabpfn::tab_pfn`](https://tabpfn.tidymodels.org/reference/tab_pfn.html),
and is slow per fit, has no observation weights and CPU row limits –
5,000 rows on CPU for TabPFN v3.5 unless
`ignore_pretraining_limits = TRUE` in `tabpfn_args`). These names match
exactly (no partial matching). `frf`, `bart` and `boosted_trees` serve
gaussian and binary nuisances, as do `enet`, `lasso`, `ridge`
(elastic-net linear or logistic regression) and `tabpfn`. `lasso` and
`ridge` are `enet` with `alpha` fixed at 1 and 0, so that one stack can
hold both (a stack column is keyed by learner name); they share
`enet_args`, which may not set `alpha` for them, while `enet` keeps
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)'s
0.5 or `enet_args$alpha`. `tune` does not apply to the new names: they
are plain refits per fold. Observation weights: `bart` accepts them for
a gaussian nuisance only, `tabpfn` not at all (both are checked before
any fitting).
[`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
returns this table, and the capabilities it lists (families, weights,
native missing values / factors, seed, thread invariance, tuning,
required package) are the ones `meep()` dispatches on.
`learners = "bart"` is roadrunner's own
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md);
`extra.learners = "BART"` is the dbarts sampler. They are different
models, and requesting both is an error (both would produce a column
named `bart`). `bart` with `weights` is an error for a binary nuisance
(gaussian is fine). `tabpfn` is an optional dependency: it needs the R
package tabpfn (in `Suggests`) and a working Python environment, takes
no weights, and is slow on a CPU.

The capabilities are, in short: `frf`, `boosted_trees` and `tabpfn` take
missing values and factors natively; `bart` takes missing values
natively by default (its `na.action = "na.learn"`) and expands factors
unless `bart_args = list(encoding = "native")`; `enet`, `lasso` and
`ridge`, like the six original learners, gets missing values filled and
factors expanded first (see *Missing values and factors*). Weights are
not accepted by `plda` or `tabpfn`, and by `bart` only for a gaussian
nuisance. The full table is
[`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md).

## Missing values and factors

`frf`, `boosted_trees` and `tabpfn` take missing values and factor
columns natively. They are called **without** `na.action`, `encoding`
and `encoding_spec` and receive `X` exactly as supplied (in
cross-fitting, the eager final fit and the lazy refit in
[`predict()`](https://rdrr.io/r/stats/predict.html)); a level absent
from the training rows of an arm stays a known level. Every other
built-in learner (`ares`, `krls`, `ols`, `logreg`, `plda`, `bgam`, and
the new `bart`, `enet`, `lasso` and `ridge`) keeps receiving `na.action`
/ `encoding` / `encoding_spec`, fills or drops missing values, and
expands factors, exactly as before; a set of learners can mix both
kinds. `bart` is the exception for missing values (next paragraph). The
external `extra.learners` are never passed these arguments. With
`na.action = "omit"` a non-native learner returns `NA` for rows with
missing predictors, while a native one would use them, which would
silently change the stacking sample. So this is an error:
`na.action = "omit"` given explicitly, `X` with missing values, and at
least one of `frf`, `boosted_trees`, `tabpfn` requested together with at
least one non-native learner (`bart` counts as native in this rule
whenever it uses missing values natively, see below).

`bart`
([`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md))
takes missing values natively by default: `meep()` passes
`na.action = "na.learn"`, also when `X` has no missing value, where the
fit is draw for draw the same as with `"impute"`, so complete-data
numbers do not move (identical to 0.0.0.9086 on the complete-data calls
checked; calls with `encoding = "means"` agree to about 1e-14 only, as
that path is not reproducible bit for bit on either version). Native
missing values cost a few percent of RMSE when values are missing
completely at random and gain under informative missingness (see
`NEWS.md` for the simulation and its limits).
`bart_args = list(na.action = "impute")` gives the old behaviour (median
fill), and so does an explicit `na.action = "omit"` in `meep()`, where
`bart` stays non-native and drops rows with non-finite predictors. A
`meep()`-level `na.action = "impute"` does not make `bart` impute:
`bart` takes the values natively, and only
`bart_args = list(na.action = "impute")` gives the median fill. Two
cases keep the old path instead of `"na.learn"`: `bart_args$numcut`
above 254 (`"na.learn"` allows at most 254 cut points); and a
categorical column with missing values together with a `meep()`-level
`encoding` of `"means"`, `"integer"` or `"auto"` or an `encoding_spec`
that is not all `"onehot"` (ordered factor columns are fine). An
`encoding_spec` that is all `"onehot"` in `bart_args` is dropped when
`"na.learn"` is used (it describes bart's own one-hot). When such a call
has missing values in `X` and the user did not ask for the old path,
`meep()` gives one [`message()`](https://rdrr.io/r/base/message.html)
naming the reason and that `bart` will median-impute. A held-out fold or
new data with missing values in a column that had none in training gives
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)'s
own warning. Factors are one-hot expanded by default;
`bart_args = list(encoding = "native")` hands them to
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
as factors (character columns become factors with the levels of the
whole `X`, so every fold sees the same levels). Native factors are an
option to try for a factor with many levels, not a replacement: in small
pilots they were better at 30 levels and worse at 12 levels or on pure
noise (see `NEWS.md`). A level at
[`predict()`](https://rdrr.io/r/stats/predict.html) that
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
never saw makes
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
stop; `meep()` turns that into a "prediction failed" warning naming
`bart` and returns `NA` predictions for the whole call. The
`learner_info` entry of `bart` records what the call did.

A row of `newdata` carrying a factor level with no training row is
predicted at the reference level; `meep()` and
[`predict()`](https://rdrr.io/r/stats/predict.html) summarise such rows
from `ols` and `logreg` in a single warning per call.

Custom adapter lists may declare `na_native` / `factor_native` fields,
which only feed this rule and the stored `learner_info`; `meep()` never
alters `X` for an adapter.

A character column of a data-frame `X` is turned into a factor whose
levels are those of the whole `X` before any fold or arm is fitted (and,
in [`predict()`](https://rdrr.io/r/stats/predict.html), new character
values are aligned to those levels), so a level that is absent from one
training fold or treatment arm no longer stops the learners that expand
factors; a value not seen in training stays visible and the learner
reports it: the encoder learners return `NA` for the whole
[`predict()`](https://rdrr.io/r/stats/predict.html) call, with a
"prediction failed" warning, whereas `frf` and `boosted_trees` return
finite values. This applies to the built-in learners, not to a custom
list of adapters, which always receive `X` as given. `tabpfn` still
receives the column as character. The rank-deficiency failure of `ols`
and `logreg` for a factor level with no training row is not changed.

## Seeds and threads

When `seed` is not `NULL`, it is the seed of every fit of a learner that
has one – `frf`, `bart`, `boosted_trees`, `enet`, `lasso`, `ridge`,
`tabpfn` (as `random_state`) and any custom adapter whose `fit` names a
`seed` argument – in every nuisance, every fold, the eager final fit and
the lazy refit. A fit then depends on its training rows, the arguments
and the seed, not on the nuisance, the fold, the other learners or the
thread count. The same `seed` is passed to every fit (every fold, every
nuisance), which is what makes an arms-only forest equal a hand-written
fold loop. A `seed` in a learner's own `*_args` wins. `nthreads` reaches
`frf` (as `num.threads`, also in `predict`), `boosted_trees`, `enet`,
`lasso`, `ridge`, `bart` and any adapter whose `fit` / `predict` names
an `nthreads` argument. `frf`, `bart` (with a seed), `boosted_trees`,
`enet`, `lasso` and `ridge` return the same fit for every thread count;
no such promise is made for `tabpfn`, `forest` and `BART`. For `ares`
and `krls`, `seed` seeds R's random number generator (when `folds` is a
single number this happens while the folds are built, with a `folds`
vector right after it is read), so their tuning and internal CV repeat.

## Errors

A learner's own error message is recorded in `$fold_failures`. When
every applicable learner fails a fold, the error lists each learner's
message. After `final_fit = "eager"`, or when a learner given by name or
with a declaration is used,
[`predict()`](https://rdrr.io/r/stats/predict.html) turns a refit or
prediction error into a warning naming the nuisance, the learner and the
message.

## Eager final fit

`final_fit = "lazy"` (default) refits each learner on the full training
rows the first time [`predict()`](https://rdrr.io/r/stats/predict.html)
needs it. `final_fit = "eager"` fits those models (for every learner
with a positive ensemble weight) when `meep()` runs and stores them, so
[`predict()`](https://rdrr.io/r/stats/predict.html) on new data does not
refit; the numbers are the same as the lazy refit. A failed final fit is
logged in `$fold_failures` (`fold = NA`) and
[`predict()`](https://rdrr.io/r/stats/predict.html) warns.

## Graceful degradation

If a learner errors on a fold (for example, a constant nuisance in a
fold subset), its column for that fold becomes `NA`, the ensemble
weights are renormalized over the surviving learners on a per-row basis,
and the event is logged in `$fold_failures`. If *every* learner fails a
fold, `meep()` stops.

Nothing a learner returns can abort the stacking step. An out-of-fold
prediction that is non-finite, or absurdly large (more than 1e6 times
the largest absolute response over all rows of the nuisance, at least
1e6), is set to `NA` and the learner is named in `$fold_failures`
(reason beginning "predict:"), so a misbehaving learner is visible
rather than quietly down-weighted. If the non-negative least-squares
solve of `ensemble = "stack"` still fails, `meep()` warns, uses equal
weights over the surviving learners for that nuisance, and logs an entry
with `learner = "(stack)"`.

## Learners that cannot serve a nuisance

A learner you name in `learners` that cannot serve a nuisance's family
(`ols` on a binary target, `logreg` or `plda` on a continuous one) is
left out of that nuisance's stack with weight 0. `meep()` says so once,
in a warning that names the learner and the nuisance(s). The warning is
not given when `learners` is left at its default, when `learners` is a
list of adapters, or when the usual pair is present (`ols` with `logreg`
or `plda`, which cover each other's family). If no named learner can
serve a nuisance, `meep()` stops. `ols` and `logreg` fit with
`singular.ok = TRUE` inside `meep()` (aliased columns are dropped, as
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) does, instead of losing
the learner on that fold); a `singular.ok` in `ols_args` or
`logreg_args` wins.

## DoubleML recipe

To use these nuisances with the DoubleML package, pass `y_hat_oof` /
`d_hat_oof` as `external_predictions` and reuse `fit$folds` as the
sample split so the cross-fitting partition matches.

## See also

[`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md),
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md),
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md),
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md),
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 800; p <- 5
X <- matrix(runif(n * p), n, p)
m  <- 0.4 * X[, 1] + 0.3 * sin(3 * X[, 2])
D  <- m + rnorm(n, sd = 0.3)
g  <- X[, 1]^2 + 0.5 * X[, 3]
Y  <- 1.0 * D + g + rnorm(n, sd = 0.5)        # true ATE = 1.0
fit <- meep(X, Y, treatment = D, folds = 5, seed = 42)
fit
#> meep(): cross-fitted causal ensemble
#> Call: meep(X = X, y = Y, treatment = D, folds = 5, seed = 42)
#> 
#>   n = 800,  p = 5
#>   folds: 5-fold cross-fitting
#>   learners: ares, krls, ols, logreg, plda
#>   outcome family: gaussian  |  treatment family: gaussian
#>   ensemble: stack  |  tune: once
#> 
#> Ensemble weights:
#>   outcome  : ares=0.000  krls=0.309  ols=0.691  logreg=0.000  plda=0.000
#>   treatment: ares=0.370  krls=0.630  ols=0.000  logreg=0.000  plda=0.000
#> 
#> OOF loss (per nuisance, ensemble):
#>   outcome  : mse = 0.3784
#>   treatment: mse = 0.09265
# Hand the honest OOF nuisances to a causal forest:
# grf::causal_forest(X, Y, D, Y.hat = fit$y_hat_oof, W.hat = fit$d_hat_oof)
# }

# \donttest{
# Arm models only, with a known propensity (no outcome / treatment model):
set.seed(2)
n <- 400; p <- 4
X <- matrix(runif(n * p), n, p)
D <- rbinom(n, 1, 0.5)
Y <- X[, 1] + D * (1 + X[, 2]) + rnorm(n, sd = 0.3)
arms <- meep(X, Y, treatment = D, learners = "frf",
             nuisances = c("mu0", "mu1"), folds = 5, seed = 1)
arms$nuisances
#> [1] "mu0" "mu1"
head(arms$mu1_hat_oof)
#> [1] 1.739631 2.172906 1.852633 1.421719 2.877481 2.670880

# Two learners by name, stacked:
both <- meep(X, Y, treatment = D, learners = c("frf", "bart"),
             folds = 5, seed = 1)
both$ensemble_weights$outcome
#>       frf      bart 
#> 0.1105443 0.8894557 
# }
```
