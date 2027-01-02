# Changelog

## roadrunner 0.0.0.9120

- **[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  has a stronger default penalty**: `alpha = 1` in place of
  scikit-learn’s `1e-4`. With hardly any penalty a network of 100 units
  fits a small table too closely. On 815 prediction tasks from real
  datasets (150 to 40,000 rows, three 70/30 splits each), on the 791
  with up to 20,000 training rows `alpha = 1` lowered the test error by
  39% in the geometric mean (by half up to 500 training rows, by about a
  fifth from 3,500 to 20,000), by more than 5% on 79% of the tasks, and
  raised it by more than 5% on 6%, most of those tasks where the outcome
  is an exact function of the predictors and the error stays near zero.
  A penalty that grows with the number of rows was no better than the
  constant. Small fits take about a fifth longer.
- With `solver = "adam"` (the default above 20,000 rows) the default is
  `batch_size / n`: Adam, as in scikit-learn, applies the penalty once
  per batch, so a given `alpha` acts `n / batch_size` times as strongly,
  and `alpha = 1` was clearly worse there. On the 24 tasks with more
  than 20,000 training rows the new default is level with the old one.
- `alpha = 1e-4` gives the earlier fits.
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  searches `alpha` from a thousandth of the default to 30 times it
  (before: `1e-6` to `1`), and starts from the default.
- The
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  page of the website says which default its results were made with; its
  charts and the tuning table have not been rerun yet.

## roadrunner 0.0.0.9119

- [`predict()`](https://rdrr.io/r/stats/predict.html) for
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  and
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  fits is 5 to 18 times as fast on plain numeric columns, and now ahead
  of [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html). Fitting either with a
  formula on small data is faster too.
- Multinomial
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  with a few columns is two to four times as fast, with the same
  solution.

## roadrunner 0.0.0.9118

- [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  fits and predicts faster, with the same accuracy. The network sees up
  to sixteen rows at a time, the tanh and logistic functions are
  computed on several units at once, the solvers’ loops over the
  parameters are vectorized, and the predictors are standardized while
  they are copied. The solvers take the same steps as before up to
  rounding, and a fit is still the same for any number of threads.

## roadrunner 0.0.0.9117

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  fit no longer cuts off long learner names such as `boosted_trees`
  under the R-squared bars.

## roadrunner 0.0.0.9116

### `meep()`: new default learners, every learner available, no outside packages

- **New default learners: `enet`, `ares`, `bgam`, `frf` and
  `boosted_trees`** (before: `ares`, `krls`, `ols`, `logreg` and
  `plda`). Chosen from 126 stacking runs on seven simulated surfaces and
  35 real datasets, scored on held-out rows. Forest, boosting and `enet`
  alone had 12% more error than the five; leaving any one of the five
  out raised the average error, by 1% (`frf`) to 8% (`enet`); adding any
  other single learner changed it by 1% or less. Scripts and results:
  `dev/bench/meep_defaults`.
  - On the 72 runs where the old default could be fitted too, it had 7%
    more error on average (95% interval: 0 to 14%). The new one was
    better by over 5% in 46% of them and worse by over 5% in 21%, mostly
    small data with a linear signal spread over many columns, or a very
    smooth one.
  - In simulated effect estimates (four designs, 400 rows) the new
    default was best or close to it in each. With effects that come in
    steps the 95% interval held the truth in 84% of data sets, against
    50% with the old default. Forest, boosting and `enet` alone managed
    77% with a smooth signal and a binary treatment, against 94%.
  - It is much faster where the old one was slow (one thread, five
    folds, medians): 2.4 seconds against 21 for a binary outcome with up
    to 600 rows, and 3.8 against 61 for a continuous one with 700 to
    1,500. For a continuous outcome with up to 600 rows it is a little
    slower, 2.0 seconds against 1.5.
  - `weights` now work with the default learners. Before, `plda` in the
    default made any call with `weights` an error.
  - Results of calls that leave `learners` at its default change.
    `learners = c("ares", "krls", "ols", "logreg", "plda")` gives the
    old set.
- **Five more learners**: `"lda"`, `"qda"`, `"cart"`, `"ferns"` (binary
  nuisances) and `"hal"` (both kinds, slow beyond about ten predictors
  and a few hundred rows), with `lda_args`, `qda_args`, `cart_args`,
  `ferns_args` and `hal_args`. With `tune.control`, `cart` and `ferns`
  are tuned. Every learner of the package that predicts a mean or a
  class probability can now be used by name;
  [`?meep`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  says which cannot, and why.
- **ranger and dbarts are gone** from the package: `extra.learners` and
  `forest_args` are removed (an error that points to `"frf"` and
  `"bart"`, the package’s own forest and BART), and both left
  `Suggests`.
  [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  loses its `channel` column. `tabpfn` stays as the one optional outside
  learner.
- The tests that compared
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  with ranger now compare it with ranger’s recorded numbers, and about
  30 tests of `bart` in
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  that were skipped without dbarts, although they never used it, always
  run.

## roadrunner 0.0.0.9115

### Faster `svm()`

- **[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)**
  fits and predicts faster, with the same accuracy. On ten data sets not
  used to tune it (1,000 to 20,000 rows; all three kernels;
  classification and regression), fits of 3,000 rows or more take
  between a quarter and two-thirds of the time they did, on one thread
  and on eight; [`predict()`](https://rdrr.io/r/stats/predict.html) is
  up to three times faster.
  - With 1,000 coordinates or more the solver starts with pair steps
    inside small blocks of the worst violators (Joachims 1999) and
    computes the kernel rows a block needs together. Each is still a
    step of the Lean specification on a violating pair, and the solver
    of the specification finishes from there with its own stopping rule
    on every coefficient. A new test checks the steps one by one.
    `shrinking = FALSE` takes the same steps as before.
  - Predictions go through the support vectors eight rows at a time.
  - A fit can differ from before within `tol`, as a fit on reordered
    rows does. It is still identical for every number of threads.

## roadrunner 0.0.0.9114

### `krls()`: a penalty at which the fit was rounding error

- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  could choose a penalty of about 1e-13** when the data have few
  distinct rows (11 among 200 in the case found). The true leave-one-out
  error is flat there, but the computed one is rounding error and looked
  lower, so the search ran on to it. The fit was then off by up to 0.24
  standard deviations of `y`. The search, and the default grid of
  `lambda.method = "cv"`, now start no lower than `sqrt(eps)` times the
  largest eigenvalue when the kernel matrix is singular to that
  precision. Of 2,589 random fits the one affected is corrected; 364
  others move, by at most 6e-4 standard deviations and mostly by less
  than 1e-6, because the search starts from another point. A `lambda` or
  `L` you supply is used as given. Found by the weekly check on random
  data.

## roadrunner 0.0.0.9113

### `mlp()` and `svm()` in `meep()` and `rr_tune()`

- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)**
  takes `"mlp"` and `"svm"` as learners, for continuous and binary
  nuisances, with observation weights, `mlp_args` and `svm_args`. Both
  are opt-in.
  [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  lists them.
- **[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)**
  tunes both, and both gained `tune =`. `mlp`: the width of one hidden
  layer, `alpha` and the activation. `svm`: `cost`, `gamma` and, for
  regression, `epsilon`; classes are scored by the error rate, or by
  probabilities with `probability = TRUE`. With `tune.control`,
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  tunes them like its other learners.
- **`svm(probability = TRUE)`**: class probabilities for two classes, by
  `predict(type = "prob")`. A curve turns the decision value into a
  probability (Platt 2000, in the stable form of Lin, Lin and Weng 2007,
  as in LIBSVM), fitted to decision values from five machines that each
  leave out a fifth of the rows. The rows are dealt to the fifths in
  their order, so nothing is random. This is what
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  uses for a binary nuisance. It costs about four more fits. On
  simulated data the held-out log loss equals that of
  `e1071::svm(probability = TRUE)` (0.477 against 0.477 over six runs of
  1,500 rows) at a third of the time.
- **Specified in Lean first** (`dev/lean/core/RR/Svm/Platt.lean`).
  Proved: the probability is strictly between 0 and 1 and keeps the
  order of the decision values; the loss the code sums is the
  cross-entropy; and where both derivatives of the loss vanish no other
  curve has a lower loss. Tested, not proved: that the Newton iteration
  gets there (`tests/testthat/test-lean-svm-platt.R`, also against
  [`glm()`](https://rdrr.io/r/stats/glm.html)).
- Not yet: probabilities for three or more classes.

## roadrunner 0.0.0.9112

### New learner: `mlp()`, a neural network

- **[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)**
  fits a feed-forward network (multilayer perceptron) for tabular data:
  a continuous, binary or multi-class outcome, any number of hidden
  layers, ReLU, tanh, logistic or identity activation, an L2 penalty,
  row weights, factors and missing values handled as in the other
  learners. [`predict()`](https://rdrr.io/r/stats/predict.html) gives
  values, probabilities, classes or the raw outputs;
  [`coef()`](https://rdrr.io/r/stats/coef.html) gives the weights in the
  units of the data.
- **Two solvers.** L-BFGS (all rows at every step; the default up to
  20,000 rows) and Adam (mini-batches, scikit-learn’s defaults and
  stopping rule). The objective is scikit-learn’s, so `alpha` means the
  same. A seeded fit is the same on any number of threads, and on the
  default and the AVX2 build of the engine.
- **Specified in Lean before it was written** (`dev/lean/core/RR/Mlp`,
  144 theorems). Proved, among others: back-propagation returns the
  gradient of the objective (for the ReLU, wherever no hidden unit is
  exactly zero); the L-BFGS two-loop recursion multiplies by the BFGS
  matrix, that matrix is positive definite, so every direction points
  downhill and every accepted step lowers the objective; standardising
  the data is a change of the first and last layer.
  `tests/testthat/test-lean-mlp.R` requires the engine to agree with R
  copies of the Lean definitions, including both training loops
  iteration by iteration.
- **Speed and accuracy**, one thread on a cloud machine, one hidden
  layer of 100 units, 10 predictors, 200 iterations (Friedman’s
  function; test error in brackets): 10,000 rows with L-BFGS 0.8 s
  (0.35) against 1.6 s (0.38) for scikit-learn and 20 s (0.35) for
  `nnet`; 50,000 rows with Adam 0.8 s (0.24) against 1.9 s (0.24) for
  scikit-learn. These are cloud timings; the README benchmarks come from
  another machine and do not include
  [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  yet.
- Not yet: `mlp` as a learner in
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  and
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  early stopping on held-out rows, more than one continuous outcome.

## roadrunner 0.0.0.9111

### Support vector machines: `svm()`

- **[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)**
  fits support vector machines for classification (two or more classes,
  by one-against-one voting) and for regression (epsilon-insensitive
  loss), with linear, polynomial and Gaussian kernels, per-class and
  per-observation weights, a formula interface and the usual handling of
  factors and missing values. The problem, the stopping rule and the
  meaning of the arguments are those of LIBSVM (Chang and Lin 2011), so
  a fit can be compared directly with
  [`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html); the code is
  new.
- **The solver is exact**: sequential minimal optimisation with
  second-order pair selection (Fan, Chen and Lin 2005), shrinking
  (Joachims 1999) and a cache of kernel rows, written on the package’s
  vector routines. Fits do not depend on the number of threads, the
  cache size or the vector build, and shrinking does not change the
  solution beyond the tolerance.
- **Checked against a Lean core**
  ([`dev/lean/core/README-svm.md`](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/lean/core/README-svm.md)).
  Proved: the optimality conditions are necessary and sufficient, the
  stopping rule bounds how far the fit is from them, every solver step
  stays feasible and strictly lowers the objective, the fitted machine
  minimises the regularised hinge loss (and the epsilon-insensitive loss
  for regression) with no duality gap, and the vote has exactly one
  winner. Four worked examples are solved in exact fractions, and the
  C++ solver is required to follow an R copy of the Lean definitions
  step for step.
- **Speed**, on 4 cloud cores at default settings with a Gaussian
  kernel, against
  [`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html) (same support
  vectors, same predicted classes) and
  [`kernlab::ksvm()`](https://rdrr.io/pkg/kernlab/man/ksvm.html). On one
  thread: 4 times faster than both at 2,000 rows and 10 predictors; 11
  times faster than e1071 and 4 to 7 times faster than kernlab at 5,000
  rows and 50 predictors; 5 to 9 times faster than e1071 and 3 to 8
  times faster than kernlab at 10,000 rows and 20 predictors. With four
  threads the larger fits are 11 to 20 times faster than e1071.

## roadrunner 0.0.0.9110

### More checks of the answers

No fit changes. New checks, described in
[`dev/trust`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/trust),
most of them run every week:

- **[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  against NIST’s certified answers** for eleven regression problems made
  to trip up software. Ten are reproduced, the hardest of them to 6 to 8
  digits where double precision runs out; the eleventh is singular to
  working precision and refused, and solved once its predictor is
  centred and scaled.
- **[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)**
  passes simulation-based calibration in 18 designs: both families, both
  proposals, native factors and learned missing values.
- **The C++ code** runs the test suite and random data under GCC’s
  address and undefined-behaviour checkers. They found one harmless
  slip, now fixed: [`predict()`](https://rdrr.io/r/stats/predict.html)
  for a
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  fit with no rows formed a reference to empty memory.
- **The Lean proofs** are rebuilt automatically, and every theorem is
  traced to Lean’s three standard axioms.
- **The slow tests and every reference package** now run automatically
  as well.

## roadrunner 0.0.0.9109

### Faster survival and quantile forests, `ares()` and sparse `enet()`

- **Survival forests**
  ([`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
  and
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  with a survival outcome) **and
  [`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)**
  search their splits faster. The thresholds of a predictor are visited
  on radix-sorted codes; the two sums of the logrank statistic are
  followed from row to row in `O(log K)` for `K` event times, and the
  full statistic, which costs `O(K)`, is computed only where it can
  reach the best split so far. Quantile forests keep their class counts
  as integers. The forests are the same as before, bit for bit.
  Predictors with missing values take the search used before.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)**
  keeps the sums of the knot search between forward steps, so a pair of
  a term and a predictor that is scanned again only adds the basis
  columns that are new. The sums take at most about 256 MB; pairs beyond
  that are scanned from the start. Fits are the same as before, bit for
  bit.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  [`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
  and
  [`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
  with a sparse `x` and a continuous outcome** solve designs of up to
  1,024 columns on their cross products (256 before) when at least
  `p / 8` cells per column are nonzero, and form the products row by
  row. Above 256 columns coefficients can differ from before within the
  convergence tolerance.

## roadrunner 0.0.0.9108

### Three more fixes from the Lean specifications

The items left open in 0.0.0.9107. As before, the Lean definition and
worked examples were settled first, then the code.

- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  with `cluster`: the cross-validation inside `bgam`, `plda` and `enet`
  now keeps clusters whole.**
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  kept every cluster in one of its own folds, but
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  (choosing `mstop`),
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  (choosing `lambda` and `K`) and
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  / `lasso` / `ridge` (choosing `lambda`) then drew the folds of their
  own cross-validation over the rows they were given, so rows of one
  cluster sat on both sides of an inner fold. The out-of-fold
  predictions stayed honest, but with dependent rows in a cluster the
  inner held-out loss was too low and the most flexible setting won
  (with exact copies in a cluster `bgam` always ran to `mstop_max`).
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  now hands the clusters of the rows of every fit (each fold,
  `tune = "once"` on all rows, the final and
  [`predict()`](https://rdrr.io/r/stats/predict.html) fits) to these
  learners, which deal whole clusters into their folds with the
  construction of
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)’s
  own folds. Results of
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  change only when `cluster` is given and one of these learners is used;
  without `cluster` they are identical. In a simulation with clusters of
  near-copies the squared error on new clusters fell from 0.76 to 0.67
  for `bgam` and the Brier score from 0.226 to 0.212 for `plda`; with
  loosely related rows in a cluster the differences were within noise
  for `bgam` and smaller for `plda`. A learner that cannot be validated
  this way in some fit (fewer than two clusters among its rows, three
  for `enet`; for `plda`, a fold holding every row of a class) fails
  there and is listed in `fold_failures`.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  and
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  have a `cluster` argument.** With it the folds of their
  cross-validation are dealt over whole clusters (equally many per fold,
  up to one; every cluster a fold when there are fewer clusters than
  `nfold`) and returned in `$cv$foldid`. They are not stratified by
  class;
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  stops when a fold would hold every row of a class. `cluster = NULL`
  (the default) gives the same folds and the same fit as before, bit for
  bit. With `tune`, give the clusters to
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  instead (an error says so); in
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  give `cluster` or `foldid`, not both.
- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  has a `cluster` argument: `lambda` is chosen by leaving whole clusters
  out.**
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  chooses `lambda` by its leave-one-out error, computed without
  refitting. With dependent rows in a cluster (repeated measurements,
  copies) the other rows of a cluster inform the held-out prediction of
  each row, the error is too low and too small a `lambda` is chosen;
  inside `meep(cluster = )` this was the leak just closed for `bgam`,
  `plda` and `enet`. With `cluster` every row is predicted by the fit
  without its whole cluster, again without refitting: for the rows `B`
  of a cluster the residuals are `(G^-1[B, B])^-1 c[B]`, with
  `G = K + lambda I` and `c` the coefficients (proved in Lean, with the
  weighted form and the form of the Nystrom route; the leave-one-out
  formula is the cluster of one row). `Looe` is then the
  leave-cluster-out sum. It works with `weights`, `approx = "nystrom"`
  and `ard = "cheap"`; `lambda.method = "cv"` deals whole clusters into
  its folds; `"gcv"` and `"mll"`, which leave no rows out, and the
  logistic loss with `lambda.method = "loo"` give an error with
  `cluster`; fewer than two clusters is an error.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  passes the clusters of the rows of every fit, and
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  hands them to every `krls` fit it makes (before, it used them only for
  the folds of the search for the kernel width). `cluster = NULL` (the
  default), and one row per cluster, give the same fit as before, bit
  for bit; results of
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  and
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  change only with clusters and `krls`. In a simulation with 40 clusters
  of 5 near-copies and a shared cluster effect, the root mean squared
  error on new clusters fell from 1.13 to 0.76
  ([`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  alone) and from 0.88 to 0.77 (tuned by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md));
  with loosely related rows in a cluster from 0.72 to 0.67 and from 0.87
  to 0.69; without a cluster effect the differences were within noise
  (0.359 and 0.360). One evaluation of the loss costs about
  `n * sum(size^2)` operations over the clusters instead of `n^2`: at
  `n = 1500` a fit without `vcov` and `derivative` took 0.73 s without
  clusters, 1.08 s with clusters of 5, 4.8 s with clusters of 100 and 33
  s with two clusters of 750. Not covered: a binomial nuisance in
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md),
  for which `krls` uses the logistic loss and still chooses `lambda`
  over the rows (set `lambda.method = "cv"` in `krls_args` for folds of
  whole clusters).
- **`krls(approx = "nystrom")` no longer ignores `n.boot`, `varmod`,
  `trace` or `derivative`.** The Nystrom route returned before these
  were looked at. `n.boot` now bags Nystrom fits: every replicate is the
  fit to a bootstrap sample of the rows with the `sigma`, `lambda` and
  landmarks of the central fit (the landmarks are not drawn again, so
  `landmark_seed` fixes them and `seed.cv` the samples), and
  [`predict()`](https://rdrr.io/r/stats/predict.html) averages them as
  on the exact route. `varmod = "const"` gives the residual standard
  deviation for `predict(interval = "pint")`, and
  `predict(se.fit = TRUE)` returns standard errors from `vcov_alpha`
  (both gave an error that named the wrong missing piece). `trace > 1`
  prints the chosen `lambda`. The route has no marginal effects:
  `derivative = TRUE` given explicitly is now an error, and left at its
  default it is documented as unused there. In
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a Nystrom fit,
  `type = "class"` returned the numeric prediction and the column names
  of a `newdata` matrix were not looked at (columns in another order
  gave wrong predictions without a message); both now behave as on the
  exact route. The fit has `Looe`, as documented. Fits and predictions
  of calls that use none of these are identical to before; `Looe` is one
  more element of the fit.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  no longer adds or keeps a term on a response it already fits
  exactly.** When the model reproduces the response (`y` exactly linear
  in a predictor, an exact hinge function, very few rows), the residual
  sum of squares is rounding error, around `1e-30` of the total, and it
  was tested against zero as it came out. The forward pass added one
  more term or pair, because some candidate “lowered” `4e-29` to
  `3.9e-29`, and the backward pass chose among the sizes that fit
  exactly by GCV values that differ in the last digit: `y = 1 + x / 2`
  on 8 rows came back as intercept, `x` and a hinge at 4, and the terms
  could change with the order of the rows. A sum of squares now counts
  as zero when it is at most `1e-14` of the total sum of squares of `y`
  about its mean (rounding stayed below `1e-17` and the smallest
  residual sum of squares with anything left to fit was `6e-13` in 400
  test fits): the forward pass stops there, a candidate that lowers the
  residual sum of squares by no more than that is not added, and of the
  sizes that fit exactly the smallest is returned. `y = a + b * x` gives
  one linear term (one hinge pair with `auto.linpreds = FALSE`) and an
  exact hinge gives that hinge, for any order of the rows and number of
  threads; where the knots coincide these are the terms of `earth`. Fits
  of responses that are not reproduced are unchanged: 2,335 of 2,336
  comparison fits are bit-identical. The one that differs is a 0/1
  response on a predictor with 19 distinct values (`cars`), where the
  forward pass had added a twelfth term whose improvement was `1e-16` of
  the total; it has the same selected terms and coefficients.
  `rss.per.subset` and `gcv.per.subset` are reported as computed.

## roadrunner 0.0.0.9107

### Fixes found by the Lean specifications

`dev/lean/core` now holds a Lean specification of every learner (what is
proved and what is only tested is in its `README` files;
`tests/testthat/test-lean-*.R` tie the code to it). Writing them turned
up the faults below. Each fix was made against the specification: the
Lean definition and worked examples were settled first, then the code.

- **[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  now detects separation.** On quasi-separated data (a predictor that
  splits the classes apart from tied rows, or a factor level in which
  every response is the same) the fit was returned as `converged = TRUE`
  without a warning, with coefficients such as (-74.8, 18.7) and
  standard errors near 1e4, although no maximum-likelihood estimate
  exists; with complete separation the same happened once `maxit` was
  large enough. The fit now has `$separation` (`"none"`, `"complete"` or
  `"quasi"`) and gives one warning when it is not `"none"`. `"complete"`
  means the returned coefficients classify every row, which proves that
  no estimate exists. `"quasi"` means the next scoring step is still
  large and moves no row towards the wrong class beyond rounding; that
  is a numerical test, and it cannot fire at an estimate, where the step
  is zero. Coefficients, standard errors, `converged` and every other
  number are unchanged; a fit that reaches `maxit` on separated data
  gives one warning that says both. Bootstrap replicates (`n.boot`) are
  not tested one by one.
- **[`?predict.logreg`](https://cetialphafive.github.io/roadrunner/reference/predict.logreg.md)
  named the wrong default.** It said `type = "response"` is the default;
  the code has always defaulted to `"link"` (log-odds), as
  [`predict.glm()`](https://rdrr.io/r/stats/predict.glm.html) does. The
  documentation is corrected; the code is unchanged.
  [`?logreg`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  now also says that `$working.weights` are those of the last step
  taken, as in [`glm()`](https://rdrr.io/r/stats/glm.html).
- **[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  with one predictor now gives zero at `lambda = 2`.** The documentation
  says that at the top of the default grid every coefficient is zero and
  the largest class is predicted. With a single predictor (or one
  predictor alone separating the classes) the quantity the solver
  compares with its threshold equals the threshold exactly, and rounding
  decided: in 116 of 300 random data sets the coefficient came back as 1
  and every class was predicted. For `lambda >= 2` the discriminant
  vectors are now zero by rule, for both penalties, without running the
  solver. Fits with `lambda < 2` are unchanged.
- **[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  no longer repeats a direction when `K` is above the rank of the class
  means.** The class means span at most `min(ncol(x), G - 1)`
  dimensions. A vector asked for beyond that should be zero, but
  rounding left a quantity that is zero in exact arithmetic near 1e-31,
  and the extra vector repeated an earlier one: that direction was
  counted twice in the distances and predictions changed (with one
  predictor, three classes and the default `K = 2`, in 34 of 40 data
  sets). Such vectors are now zero columns of `discrim`: by rule beyond
  `min(ncol(x), G - 1)`, and below that (constant or repeated
  predictors, classes with equal means) when the quantity is at most
  1e-20 of its value for the first vector plus an allowance for rounding
  in the centring. `$K` stays as asked. Fits with `K` within the rank
  are identical bit for bit. Cross-validation over `K` no longer sees
  the repeated direction as a different model, so on data with fewer
  predictors than `G - 1` the chosen `lambda` and `K` can change (in 41
  of 132 such random problems; in those 41 the error on fresh data fell
  from 0.508 to 0.482 on average).
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  with weights: the smoothing penalty is calibrated on the weighted
  data.** With the default `lambda_method = "df"` the penalty of each
  base-learner was found from the unweighted matrix `B'B` also when the
  fit had `weights`, although the steps use `B'WB`. `df_target` then was
  not the degrees of freedom of the smoother a weighted fit applies (far
  fewer for a predictor the weights depend on), and whole-number weights
  did not give the fit of the data with rows repeated. The calibration
  now uses `B'WB`, as `mboost` does: with `mboost`’s `df = trace(S)`
  option, weighted fits of the two packages now agree to rounding with
  the same selection path (before: correlation 0.96 on data with
  precision weights). Whole-number weights now give the fit, the
  selection path and the loss path of the repeated rows when `mstop` is
  given, and a bagged replicate is the fit on its bootstrap sample.
  Unweighted fits are identical bit for bit; weighted fits with
  `lambda_method = "df"` change. On simulated data (40 data sets each,
  error against the true function on fresh rows) with precision weights
  that depend on a predictor the error fell by a factor of 2.4 (n = 200)
  and 5 (n = 1000) with `mstop` chosen by cross-validation; with
  frequency weights and with inverse-probability weights it was
  unchanged within noise under cross-validation. At a fixed `mstop` the
  change can go either way, because the fit moves along the path at a
  different pace: with inverse-probability weights the error was 4 to
  11% higher at `mstop = 100` and 2 to 9% lower at `mstop = 300` and
  `1000`. `lambda_method = "fixed"` is unchanged: `lambda_fixed` applies
  to weights rescaled to mean one, as documented now.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  with weights: a linear base-learner is centred by the weighted mean.**
  A predictor in `unpenalized` (or a near-constant one) enters as one
  column, the predictor minus its mean, without an intercept of its own.
  The mean was the unweighted one also in a weighted fit, so each step
  along that column moved the weighted mean of the residuals, and a fit
  made only of linear base-learners could not reach the weighted
  least-squares fit however long it ran (in an example with strongly
  varying weights the fitted values were off by up to 8.8 and the
  weighted residual sum of squares was 13 times that of
  `lm(weights = )`). The centre is now the weighted mean, stored in
  `$base_learners[[j]]$center` and used by
  [`predict()`](https://rdrr.io/r/stats/predict.html). Unweighted fits
  are unchanged.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md):
  `$loss_path` is the weighted loss.** With `weights` it was still the
  unweighted mean squared error (or mean deviance), which is not what
  the iterations minimise and could rise from one iteration to the next
  (6.46, 6.13, 6.54 in a small example with two heavy rows, where the
  weighted loss goes 0.59, 0.49, 0.38). It is now
  `sum(w * loss) / sum(w)`, which never increases;
  [`summary()`](https://rdrr.io/r/base/summary.html) and the loss panel
  of [`plot()`](https://rdrr.io/r/graphics/plot.default.html) show it.
  Without weights it is unchanged, and nothing else in the fit depends
  on it.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md):
  a repeated predictor no longer wins a tie in long weighted runs.** Two
  identical predictors have equal gains and the lower index is kept. In
  gaussian fits with weights and enough iterations for the engine to
  update its right-hand sides through stored cross-products, the two
  copies were served by products rounded in different orders, their
  gains differed in the last bits, and the second copy was sometimes
  kept: the selection path and the split of the coefficients depended on
  `mstop`. The cross-products are now formed so that both copies get the
  same numbers. Fitted values of weighted gaussian fits on that route
  change in the last bits (at most 4e-15 in 960 random fits, with no
  change of the selection path unless a column is repeated); everything
  else is identical.
- **`krls(approx = "nystrom")` no longer ignores `lambda`, `L`, `U`,
  `tol`, `lambda.method = "cv"` and `eigtrunc`.** All six were dropped
  without a message: a supplied `lambda` was replaced by the searched
  one, and the documentation said `L`/`U`/`tol` give an error, which
  they did not. A supplied `lambda` is now used as given (the fit is
  ridge regression on the Nystrom features with that penalty, as
  specified), `L` and `U` bound the leave-one-out search and `tol` stops
  it, as on the exact route, and `lambda.method = "cv"` and `eigtrunc`,
  which that route does not have, are errors. Calls that supply none of
  them give the same fit bit for bit.
- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  weights now enter the standardisation, so they are case weights.**
  With `weights`, the columns of `X` and `y` were centred and scaled by
  their unweighted means and standard deviations, and only the squared
  error was weighted. A fit with weights `c(3, 1, ...)` was therefore
  not the fit to the data with the first row repeated three times, for
  any `lambda` and `sigma`. The means and standard deviations are now
  the weighted ones (`sum(w * x) / n` and
  `sqrt(sum(w * (x - m)^2) / (n - 1))` for the weights `w` rescaled to
  mean one), also for `loss = "logistic"`, bagging and `ard = "cheap"`.
  With whole-number weights the fit now equals the fit to the repeated
  rows exactly once `lambda` and `sigma` are converted
  ([`?krls`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  *Weights*: the weights are rescaled to mean one and both fits divide
  by their own `n - 1`); the default `sigma` and the leave-one-out
  choice of `lambda` still count each row once. **Every fit with unequal
  weights changes**; unweighted fits and fits with equal weights do not.
  A weighted fit stores its means and standard deviations in `$std`,
  which [`predict()`](https://rdrr.io/r/stats/predict.html) uses; fits
  saved by earlier versions predict as before. In simulations at the
  default settings the test error fell where the weights are precision
  weights related to the predictors (by 5% to 21%); in the other
  settings tried it moved by between 2% down and 5% up.
- **[`?krls`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  now says what `Looe` is with weights**: `sd(y)` times the sum over
  rows of the weight (rescaled to mean one) times the squared
  leave-one-out residual of that row, with `sd(y)` the weighted standard
  deviation `y` is standardised with. The formula is unchanged; its
  value changes with the standardisation above.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  decides ties between candidate terms by rule, not by rounding.** The
  forward pass is documented to prefer, among candidates that lower the
  residual sum of squares equally, the predictor that comes first, then
  the smaller knot, then the earlier parent term. Candidates that are
  equal in exact arithmetic differ in their last digits when computed,
  and the scores were compared as they were: with a predictor in the
  data twice in different units (`x` and `0.3 * x + 0.1`) the first
  hinge went to the second copy in 20 of 40 data sets, and a response
  exactly linear in a predictor got a hinge pair at an arbitrary knot
  instead of a linear term. A score now counts as tied with the largest
  when it is within a relative band of it: `1e-9` between the knots of
  one predictor under one parent, `1e-6` between the resulting
  candidates; within a band the rule above decides. The choice is
  “largest score first, then the preferred candidate within its band”,
  which does not depend on the order of evaluation, so fits remain
  identical for any `nthreads`. The term chosen lowers the residual sum
  of squares by at least `1 - 1e-6` times what the best candidate would
  (proved in Lean). Fits without such near ties are unchanged bit for
  bit: all of 1,464 fits compared with the previous build (random data
  with `degree` 1 to 3, weights, `fast.k` 20 and 0, `auto.linpreds` on
  and off, binomial, and 22 R data sets). The backward pass was checked
  for the same fault and has none in practice; it is unchanged.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md):
  the fit can depend on the origin of a predictor, and the documentation
  now says so.** A comment in the source said MARS does not change when
  a predictor is shifted. That is true for hinges and for `degree = 1`,
  but with `auto.linpreds = TRUE` and `degree >= 2` a linear term is the
  predictor itself, measured from 0, and as part of an interaction its
  products with other terms change with the origin (`earth` behaves the
  same way). Two ways of removing the dependence were tried (measuring a
  linear factor in an interaction from the smallest value of its
  predictor, or from its mean) and both fitted worse on a benchmark of
  10 simulated and 17 real data sets (test error 8% and 6% higher on the
  simulated sets, about 1% on the real ones), so the code is unchanged.
  [`?ares`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  (Details) states when the origin matters; the Lean specification
  proves it by a worked example.
- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  the stacking weights no longer depend on the units of the response.**
  The non-negative least-squares solver behind `ensemble = "stack"`
  compared each learner’s score with a fixed `1e-10`. For a response in
  small units every score is below that, the solver returned all zeros,
  and
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  fell back to equal weights: multiplying `y` by `1e-6` changed the
  weights of one fit from (0.23, 0.77) to (0, 1). Both tolerances of the
  solver are now relative (a learner enters while its score exceeds
  `1e-10 * ||z_j|| * ||y||`; a coefficient counts as positive above
  `1e-10 * ||y|| / ||z_j||`), so multiplying the response and the
  predictions by a positive number leaves the weights unchanged: bit for
  bit when the number is a power of two, to rounding otherwise. The same
  holds for the units of `weights`. For a response of ordinary size the
  weights are as before: identical on all 18,077 random stacking
  problems compared, except when two learners make nearly the same
  predictions (differing by about `1e-9`), where the weights are not
  determined and the fitted values agree to `1.4e-7`.
- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  checks a `folds` vector against `cluster`.** `cluster` is documented
  to keep each cluster in one fold, but with a fold vector it was not
  looked at:
  `meep(X, y, folds = rep_len(1:3, 30), cluster = rep(1:10, each = 3))`
  put every cluster in three folds without a word, so rows of a cluster
  trained the model that predicted the others. A fold vector given
  together with `cluster` must now be constant within every cluster;
  otherwise
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  stops and names a split cluster. Folds that keep clusters together are
  used as given, and `folds = K` with `cluster` is unchanged.
- **[`?meep`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  says what is honest and what is not.** A new section states that each
  out-of-fold column is honest; that `tune = "once"` chooses settings
  from all rows, so this no longer holds exactly; that the stacking
  weights, the choice of `"best"` and the calibration are fitted on all
  rows, so a row’s stacked prediction depends on its own response
  through them; that dividing the stacking coefficients by their sum can
  leave the stack worse in sample than the best single learner; and that
  the cross-validation `bgam` and `plda` run inside their own fit does
  not know the clusters (the tuning by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  does). Documentation only.

## roadrunner 0.0.0.9106

### New: `hal()`, the highly adaptive lasso, with a specification checked in Lean

- **[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)**
  fits a lasso over indicator (`smoothness = 0`) or ramp
  (`smoothness = 1`, the default) functions of the predictors and their
  interactions, with knots taken from the data (Benkeser and van der
  Laan 2016). It is the method of the `hal9001` package, which left CRAN
  in December 2026. The basis is built in C++ and the lasso is
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  so the penalty is cross-validated in the same call and the outcome can
  be continuous, binary or counts.
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`coef()`](https://rdrr.io/r/stats/coef.html) are provided;
  [`coef()`](https://rdrr.io/r/stats/coef.html) names the basis
  functions that were kept, with knots in the units of the data.

- **Rescaled predictors.** With `smoothness = 1` the basis depends on
  the units of the predictors, which `hal9001` leaves as they are.
  [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
  divides each predictor by `sqrt(12)` times its standard deviation
  first (`scale = TRUE`). On 90 real regression datasets (up to 400
  training rows and 8 columns) the test error was more than 5% lower
  than `hal9001`’s in 64 and more than 5% higher in 4, in about a third
  of the time on one thread. The rule was chosen on these same datasets
  from four candidates, so expect a little less elsewhere.

- **A formal specification.** `dev/lean/hal` defines the basis, the
  lasso problem and the HAL fit in the Lean proof assistant, and proves:
  the KKT conditions are sufficient for the optimum; a bound on the
  distance from the optimum when they hold only approximately; the
  soft-threshold update is the exact minimiser in one coefficient, and a
  fixed point of coordinate descent is a global optimum; leaving out
  duplicate columns loses nothing; zero-order HAL does not depend on
  units and first-order HAL only through a penalty weight; with one
  predictor the zero-order basis reproduces any values on the data with
  penalty equal to their total variation. Three worked examples have
  their basis matrix, optimal coefficients and predictions proved
  exactly.

- **What ties the code to the proofs is testing, not proof.**
  `tests/testthat/test-hal.R` requires
  [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
  to reproduce the three proved examples, the C++ basis matrix to equal
  a line-by-line copy of the Lean definition entry for entry, and the
  error terms of the approximate-KKT theorem to be tiny at the fit. The
  proofs are for squared error; rounding, the choice of knots,
  cross-validation and the other outcome types are not covered by them.

- **Speed.** After the first version,
  [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
  was made about 5 times as fast (geometric mean over the 16 timings
  below), and uses less memory. Predictions agree with the first version
  to about 3e-13, and do not depend on the number of threads. Seconds
  for one call before and after, simulated data, median of 3 runs on an
  Intel i7-10700K:

  | rows x predictors, `max_degree` | `smoothness` | 1 thread | 8 threads |
  |----|----|----|----|
  | 500 x 4, 3 | 1 | 1.01, now 0.62 | 0.61, now 0.14 |
  | 500 x 4, 3 | 0 | 1.17, now 0.78 | 0.74, now 0.18 |
  | 1000 x 6, 3 | 1 | 9.12, now 2.51 | 6.79, now 0.99 |
  | 1000 x 6, 3 | 0 | 10.55, now 3.45 | 7.96, now 0.85 |
  | 2000 x 8, 2 | 1 | 15.38, now 4.11 | 11.82, now 2.17 |
  | 2000 x 8, 2 | 0 | 39.60, now 8.83 | 30.68, now 2.31 |
  | 5000 x 5, 2 | 1 | 13.97, now 2.21 | 9.37, now 0.78 |
  | 5000 x 5, 2 | 0 | 200.51, now 40.92 | 143.42, now 8.75 |

- Not yet there: tuning through
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  use as a
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  learner, smoothness above 1, and sparse input.

## roadrunner 0.0.0.9105

### `enet()` with squares and interactions

- **`squares = TRUE` adds the square of every predictor to
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  [`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
  and
  [`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md),
  and `interactions = TRUE` the product of every pair.** The penalty
  drops the ones that do not help. Both are off by default, so a plain
  fit still agrees with glmnet.
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html) and the other methods
  handle the added columns by themselves.
- **`tune` tries both by default.** `squares = FALSE` or
  `interactions = FALSE` turns one off. Each is used only for a loss at
  least 5% lower. Interactions are not tried when they would make more
  than 5,000 columns or 20 million values.
- The added columns have twice the penalty of the predictors, which
  lowered the error a little more on 452 datasets.
- Predictions hold the added columns to the range of the training data,
  an idea from the hal9001 package, which bounds its predictions.
  Without it, one dataset had 42 times the error of a plain fit.

Test errors against the default settings, better and worse by more than
5%, one thread:

| datasets | `tune`, now | `tune`, 0.0.0.9104 |
|----|----|----|
| 98 not used in the design, mostly with several classes | 37 better, 4 worse, 1260 s | 15 better, 4 worse, 1258 s |
| 85 more, used in the design | 37 better, 3 worse, 204 s | 10 better, 0 worse, 46 s |

The error was 13% lower than that of the defaults on the 98 and 17%
lower on the 85 (0.0.0.9104: 7% and 6%).

- Tuning
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  searches with `thresh = 1e-5`, and with three or more classes refits
  relaxed models only up to one coefficient per 10 rows (`maxp`), unless
  you set these yourself. This makes outcomes with several classes much
  faster.

## roadrunner 0.0.0.9104

### One system for tuning: `autotune` is deprecated

- **`autotune = TRUE` in
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  and
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  gives a warning and runs `tune`**, with `nfold`, `ncross` and
  `seed.cv` for its folds. Old code keeps running, but the settings
  found can differ. `autotune.grid` still gives the values to compare;
  `autotune.speed`, `autotune.warmstart` and `autotune.nthreads` are
  ignored. The result is in `$tuning`, and a short copy in `$autotune`.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  and
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)**
  choose `mstop` and `lambda` by cross-validation unless you supply
  them, as before. Their `autotune` argument is no longer needed and
  gives a warning.
- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)**
  tunes `ares` and `krls` with
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  by default, and returns the searches in `$tuning`. On 17 real datasets
  the test error was 12% lower on average (more than 5% lower in 8, more
  than 5% higher in none), in about the same total time.

### Better tuning of `ares()`, `krls()` and `enet()`

Test errors on datasets not used in the design, better and worse by more
than 5% than the default settings:

|  | datasets | `tune`, now | `tune`, 0.0.0.9103 | `autotune`, 0.0.0.9103 |
|----|----|----|----|----|
| [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md) | 86 | 31 better, 9 worse, 23 s | 31 better, 12 worse, 100 s | 22 better, 14 worse, 44 s |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | 49 | 17 better, 2 worse, 1544 s | 16 better, 2 worse, 878 s | 11 better, 13 worse, 1885 s |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | 100 | 14 better, 0 worse, 307 s | 9 better, 0 worse, 199 s |  |

- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)**
  compares a grid of 36 settings. Those with the same `degree` share one
  forward pass, which gives the same scores as separate fits. The
  defaults are kept when the gain of the best trial comes from a single
  fold.
- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)**
  also tries a kernel width for each column (`ard = "cheap"`). On 335
  regression datasets, some of them used in the design, this was better
  than the defaults in 154 and worse in 23, against 116 and 22 with one
  width for all columns. It takes longer. A polynomial kernel now has
  its `poly_c` tuned.
- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  could memorise pure noise when tuned**: a very narrow kernel predicts
  the mean for new rows, so it scored as well as a wide one. Of the
  trials within 1% of the best, the widest kernel is now used.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)**
  also tries the relaxed fit, and uses it when its loss is at least 5%
  lower.
- `ard.alpha = 0` in
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  means one width for all columns, without a second fit.
- `meep(tune = "per_fold")` now chooses `mstop` of `bgam` in every fold.
  It used `mstop_max` before.

## roadrunner 0.0.0.9103

### Tuning on a validation set

- **[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  the `tune` arguments and
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  can compare settings on a validation set** in place of
  cross-validation, as CatBoost does. `validation = 0.2` in
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  holds out a random fifth of the rows, `validation = <logical vector>`
  the rows you mark, and `validation = list(x, y)` is a set of its own.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  takes a share. With `repeats`, a share is drawn several times and the
  losses are averaged.
- **`refit`** says whether the final fit also learns from the validation
  rows. It does when they are part of `x`, and does not when they are a
  set of their own.
- **`boosted_trees(x, y, eval_set = list(xv, yv), tune = TRUE)`** tunes
  the settings and the number of trees on `eval_set`.
- **Cross-validation stays the default.** With 40 trials on 248 pairs of
  learner and small real dataset, a validation set of 20% took 3.4 times
  less computing time in total. Its test error was more than 5% lower
  than with cross-validation in 24 pairs and more than 5% higher in 36.
  On 68 pairs with 5,600 training rows the two were within 5% of each
  other in all but two, and the validation set was about 5 times faster
  for
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  and
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
  and 2.5 times for
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md).
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  gains no time, because its default is to score on the out-of-bag rows
  of a single forest.
- The `foldid` argument of
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  can also be a logical vector that marks a validation set.

## roadrunner 0.0.0.9102

### A general tuning interface

- **[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)**
  searches for the settings of any learner that predict held-out rows
  best. It covers
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md),
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md),
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md),
  [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
  and
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md),
  and models of your own given as a pair of functions.
- **Every one of these fitters has a `tune` argument**:
  `frf(x, y, tune = TRUE)` returns the tuned fit, with the search in
  `$tuning`. Arguments you supply keep your value and the others are
  tuned. The existing `autotune` arguments work as before.
- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  has `tune.control`**, which tunes all its learners this way, also
  `frf`, `bart`, `boosted_trees` and `enet`, which it could not tune
  until now. `tune = "once"` and `"per_fold"` say when, as before.
- **Search methods**: grid, random, Sobol’ points, the tree-structured
  Parzen estimator, Bayesian optimisation with a Gaussian process (the
  default) or a random forest, and Hyperband with model-based proposals.
  They are written in C++ in the package, without new dependencies.
- **Savings**: poor settings are dropped after two or three folds; the
  number of boosting rounds and the penalties of
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  and
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  are found within each trial; forests are scored on out-of-bag rows;
  and the fits of
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  and
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  run side by side.
- The first trial is always the default settings. A search gives the
  same result for the same seed whatever the number of threads, and is
  repeatable.
- [`rr_num()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md),
  [`rr_int()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  and
  [`rr_cat()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  describe a search space of your own,
  [`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md)
  shows the default one, and
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  holds the options (metric, folds, number of trials, time limit and so
  on).
- **What it gains**: on 60 real datasets kept out of the design work,
  329 pairs of learner and dataset, 40 trials with the Gaussian process
  lowered the test error by more than 5% in 31% of the pairs and raised
  it by more than 5% in 5%. The typical (median) change is small, about
  1%. It found a better cross-validated loss than random search with the
  same number of trials in 79% of the pairs; the difference in test
  error is smaller.
- [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  has a new argument `foldid` for its cross-validation.

## roadrunner 0.0.0.9101

### Fixes from a second stress test, on 1,578 new real datasets

About half of the datasets (from 292 CRAN packages) were used to compare
every fitter with its reference package, and the other half to check
that changes that should not matter, such as the order of the rows or
the units of a column, do not. Nothing crashed R.

- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  depended on the order of the rows.** Rounding error decided whether a
  redundant hinge entered the model, so shuffled data could give clearly
  different predictions. Redundant terms are now recognised reliably,
  and the running residual sum of squares no longer loses its digits
  when predictors are nearly collinear. Fits change slightly. On 549
  datasets the typical test error and the time are about the same as
  before.
- **`ares(family = "binomial")` could stop after one variable.** With
  `auto.linpreds = TRUE`, the default there, a V shape in a column with
  few values (such as -1, 0, 1) was replaced by a straight line, and the
  search then ended. The straight line is now used only when it fits
  about as well. On 360 two-class datasets the average test error went
  from 18.6% to 18.3% (earth: 18.4%); where the search used to stop,
  errors of up to 50% went to 0.
- **[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  tried too few variables per split on data with few predictors.** With
  5 or fewer it tried one for regression, which splits almost at random.
  The default `mtry` for regression is now the larger of
  `ceiling(sqrt(p))` and `floor(p/3)`; for classification, also in
  [`frf_many()`](https://cetialphafive.github.io/roadrunner/reference/frf_many.md),
  it stays `floor(sqrt(p))` but is at least 2. On real datasets with 3
  to 5 predictors the out-of-bag squared error of regression forests
  fell by about a third, with 6 to 8 by 15%, and with 9 to 15 by 4%.
  With 16 or more nothing changes.
- **`bgam(weights = )` depended on the overall size of the weights**:
  weights with a small mean gave a much weaker fit. They are now
  rescaled to mean 1, and boosting starts from the weighted mean.
- **[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  depended on the units of a column that is constant within every
  class**, and could then misclassify nearly everything although that
  column separates the classes.

### Fixes where a fitter was far worse than its reference package

Every dataset where a fitter lost clearly to its reference package was
tried on five new splits, and the cause of the gaps that held up was
traced. These were bugs or poor defaults:

- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  shrank straight lines.** With repeated boundary knots, the difference
  penalty did not leave linear effects alone, so a plain `y = 3 * x` was
  never fully learned. The penalty now takes the knot distances into
  account, and the knots are evenly spaced over the range of each
  predictor instead of at its quantiles, which coincide in columns with
  few distinct values. Outside the training range a component now
  continues as a straight line, as in mboost and mgcv, instead of
  staying flat. The cap on `mstop_max` for fewer than 100 rows is gone.
- **`bgam(family = "binomial")` aimed at the wrong solution, and
  slowly.** Each step weighted the residuals by `mu * (1 - mu)`, which
  is not the gradient of the likelihood. It now takes the gradient step
  with a fixed bound on the curvature: the deviance cannot rise, and a
  step costs less because no matrix is rebuilt.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  could not use some columns.** The rule that keeps knots away from the
  ends of the data also applied to 0/1 columns, so one with few ones (or
  zeros) could not enter the model, and columns with few distinct values
  lost knots.
- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  defaults now follow earth for every family**: `fast.k = 20` (was 10),
  `auto.linpreds = TRUE` and `adjust.endspan = 2` (until now for
  binomial only). Pass the old values to get them back.
- **[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  had too few cut points on small data.** A predictor with 21 to 100
  distinct values got only the midpoints between them; it now gets
  `numcut` evenly spaced cut points, as larger data and dbarts do.
  Predictions between training rows change more gradually.
- **`plda(lambda = )` and `bgam(mstop = )` were ignored** unless
  `autotune = FALSE` was given too. A value you supply is now used.
- **[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  searched the wrong range of `lambda`.** The default grid depended on
  the class means, which have no bearing on it, and often stopped short
  of sparse models. It now runs to the value at which every coefficient
  is zero, so data without signal give the largest class.

## roadrunner 0.0.0.9100

### Fixes from a stress test on 56 real datasets

Every fitter was run on real data from 56 fields, as downloaded and
after light cleaning. Nothing crashed R, and results did not depend on
the number of threads. The runs found the bugs below; all are fixed.

Predictions that were wrong without a warning:

- [`scale()`](https://rdrr.io/r/base/scale.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html) and spline terms in a
  formula were recomputed from the new data in
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  and
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md).
  They now use the training values, as
  [`lm()`](https://rdrr.io/r/stats/lm.html) does.
- New data with the columns in another order was read by position by
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md),
  [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
  and
  [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md),
  and as a matrix also by
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  and
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md).
  Columns are now matched by name; without names, by position.
- An ordered factor given as text at
  [`predict()`](https://rdrr.io/r/stats/predict.html) got the wrong
  coding in
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  and
  [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md).
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  accepted new data that lacked columns, and dropped a failing learner
  without saying so.
- [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  lost predictors in very small units, or far from zero such as times in
  seconds since 1970, and gave poor fits to outcomes with a very large
  mean or scale. The fit no longer depends on the units.
- [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  returned a constant on about 17 rows or fewer, because no knot was
  eligible.

Fits and predictions that failed:

- Ordered factors in a data frame could be fitted but not predicted
  ([`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)).
- A factor with a single level, a constant column beside a factor
  ([`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)),
  all-logical data, dates, and new data with no rows now work in the
  fitters that refused them.
  [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md),
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  and the
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  family still ask for dates to be converted.
- `encoding = "means"`, which
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  uses for factors with many levels, failed on a blank level, a date
  column, or a level whose numeric values were all missing.
- [`ll_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
  could not predict by default when it was fitted with factors.
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  takes a two-valued text outcome.

Speed and messages:

- [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  is much faster with many yes/no predictors (500 rows, 100 columns: 57
  seconds before, under one second now), with the same result.
- Errors about a column now name it, and long lists of names or levels
  are cut to the first ten.

## roadrunner 0.0.0.9099

### `ridge()`, `lasso()` and a much broader `enet()`

[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
and
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
are
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
with `alpha` fixed at 0 and 1. All three now cover the model types and
options of `glmnet()` and `cv.glmnet()` (5.2), with two exceptions:
observation weights of zero are refused (leave those rows out), and
there is no `survfit()` method (use `predict(type = "survival")`). With
the same folds, penalties and tight convergence, coefficients and
cross-validation curves agree with glmnet. New:

- **Outcomes**: counts (`"poisson"`), three or more classes
  (`"multinomial"`, ungrouped or grouped), survival times (`"cox"`:
  right censored or start-stop, strata, Efron or Breslow ties), several
  responses (`"mgaussian"`), counts of two classes, and any
  [`glm()`](https://rdrr.io/r/stats/glm.html) family object.
- **Penalties**: `penalty.factor` (0 leaves a predictor unpenalised),
  `exclude`, `lower.limits`, `upper.limits`, `dfmax`, `pmax`,
  `lambda.min.ratio`. Penalties can be named by variable; the name of a
  factor covers all its columns.
- **Fits**: `offset`, sparse matrices, `relax = TRUE`, and `nfolds = 0`
  for a path without cross-validation.
- **Cross-validation**: `type.measure` (`"mse"`, `"mae"`, `"deviance"`,
  `"class"`, `"auc"`, `"C"`), `keep`, `grouped`, `alignment`.
- **After the fit**:
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html);
  [`predict()`](https://rdrr.io/r/stats/predict.html) types
  `"coefficients"` and `"nonzero"` and `exact = TRUE`;
  [`enet_assess()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md),
  [`enet_confusion()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md)
  and
  [`enet_roc()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md).

Beyond glmnet:

- Several `alpha` values are compared on the same folds and the best is
  kept.
- `penalty.factor = "adaptive"` fits the adaptive lasso, with the
  weights worked out afresh in each training fold.
- `predict(type = "survival")` gives survival probabilities.
- Folds and the common [`glm()`](https://rdrr.io/r/stats/glm.html)
  families run in parallel, and results do not depend on the number of
  threads.
- Newton steps that overshoot are halved, and relaxed fits are solved
  directly instead of by coordinate descent.
- Folds are balanced on the classes or events; formulas, factors and
  missing values are handled as before.

Seconds for one 5-fold cross-validated lasso (4-core cloud machine;
medians of 3), against `cv.glmnet()`:

| Rows x columns | Outcome                | glmnet | 1 thread      | 4 threads      |
|----------------|------------------------|--------|---------------|----------------|
| 10000 x 50     | least squares          | 0.198  | 0.009 (22.0x) | 0.007 (28.3x)  |
| 10000 x 50     | logistic               | 0.564  | 0.222 (2.5x)  | 0.095 (5.9x)   |
| 10000 x 50     | counts                 | 0.427  | 0.256 (1.7x)  | 0.092 (4.6x)   |
| 10000 x 50     | three classes          | 8.300  | 4.030 (2.1x)  | 0.874 (9.5x)   |
| 10000 x 50     | three classes, grouped | 4.941  | 1.272 (3.9x)  | 0.444 (11.1x)  |
| 10000 x 50     | three responses        | 2.678  | 0.071 (37.7x) | 0.021 (127.5x) |
| 10000 x 50     | survival               | 1.862  | 0.517 (3.6x)  | 0.212 (8.8x)   |
| 300 x 2000     | least squares          | 0.434  | 0.258 (1.7x)  | 0.114 (3.8x)   |
| 300 x 2000     | logistic               | 0.415  | 0.224 (1.9x)  | 0.090 (4.6x)   |
| 300 x 2000     | counts                 | 0.459  | 0.247 (1.9x)  | 0.103 (4.5x)   |
| 300 x 2000     | three classes          | 2.253  | 0.966 (2.3x)  | 0.307 (7.3x)   |
| 300 x 2000     | three classes, grouped | 5.815  | 1.641 (3.5x)  | 0.346 (16.8x)  |
| 300 x 2000     | three responses        | 2.585  | 1.645 (1.6x)  | 0.374 (6.9x)   |
| 300 x 2000     | survival               | 102.0  | 2.654 (38.4x) | 1.151 (88.6x)  |

On a sparse 10,000 x 1,000 matrix
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
was also faster for every outcome, except logistic on one thread (0.934
against 0.838 seconds). Survival ties default to Efron’s method;
glmnet’s default is Breslow’s.

Changes to existing behaviour:

- `family` is chosen from `y` when it is not given. It used to be
  `"binomial"`, so a numeric `y` with other values than 0 and 1 was an
  error and is now least squares; a factor with three or more levels is
  now multinomial.
- An unknown argument gives a warning instead of being ignored.
- Existing binomial and gaussian fits are bit-for-bit those of
  0.0.0.9098.

## roadrunner 0.0.0.9098

### Faster least-squares `enet()` and `boosted_trees()`

Seconds per fit from `dev/bench/readme_bench.R` (20,000 rows, 8-core
i7-10700K; medians of 4):

| Fit | Threads | 0.0.0.9097 | 0.0.0.9098 | compared with |
|----|----|----|----|----|
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md), least squares, 5-fold CV | 1 | 0.0275 | 0.0056 | glmnet 0.150 |
|  | 8 | 0.0149 | 0.0030 | glmnet 0.147 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), numeric | 1 | 1.66 | 1.55 | LightGBM 1.77 |
|  | 8 | 0.562 | 0.542 | LightGBM 0.575 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), 4 factors | 1 | 3.37 | 3.23 | LightGBM 1.85 |
|  | 8 | 1.23 | 1.16 | LightGBM 0.910 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), 4 factors, binary | 1 | 3.68 | 3.55 | LightGBM 2.04 |
|  | 8 | 1.22 | 1.15 | LightGBM 0.930 |

- `enet(family = "gaussian")` forms the predictors’ cross products once
  per fold, for the full-data path, the fold paths and the held-out
  errors. It goes back to the rows where that would lose digits, with
  more than 256 predictors, and with few rows per fold and predictor.
  Results can differ from 0.0.0.9097 by rounding only.
- [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  scores four split points at a time and keeps combinations made only of
  factors in memory between trees (up to 16). Fits are identical to
  0.0.0.9097.

## roadrunner 0.0.0.9097

### Faster `boosted_trees()` and least-squares `enet()`

Seconds per fit from `dev/bench/readme_bench.R` (20,000 rows, 4-core
cloud machine; medians of 3):

| Fit | Threads | 0.0.0.9096 | 0.0.0.9097 | compared with |
|----|----|----|----|----|
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md), least squares, 5-fold CV | 1 | 0.222 | 0.033 | glmnet 0.321 |
|  | 4 | 0.120 | 0.019 | glmnet 0.233 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), numeric | 1 | 3.15 | 2.09 | LightGBM 2.55 |
|  | 4 | 1.28 | 0.92 | LightGBM 1.04 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), 4 factors | 1 | 8.19 | 4.16 | LightGBM 2.56 |
|  | 4 | 2.71 | 1.81 | LightGBM 1.72 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md), 4 factors, binary | 1 | 8.40 | 4.73 | LightGBM 2.77, XGBoost 8.04 |
|  | 4 | 2.67 | 1.90 | LightGBM 1.65, XGBoost 3.12 |

- [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  keeps the rows in the order of each permutation, gets the tables of
  the larger child of every leaf by subtraction for the factors’
  statistics too, and uses AVX2 where the processor has it. The two
  builds give the same bits, and a fit is still the same for every
  thread count. Test error on the benchmark data is unchanged.
- With factors, LightGBM is still faster. By default
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  also tries combinations of factors, which LightGBM does not, and has
  the lower test error there (MSE 1.50 against 1.87).
- `enet(family = "gaussian")` with up to 256 predictors, and no more
  predictors than rows, solves the whole path on the predictors’ cross
  products. On the benchmark data the coefficients moved by less than
  1e-14.

## roadrunner 0.0.0.9096

### `krls()` is no longer slower with a tuned math library

Version 0.0.0.9081 moved the exact and logistic fits from LAPACK to the
package’s own threaded code. That was much faster with R’s reference
BLAS and slower with MKL. The package’s code now holds its own against
MKL, so there is no switch between the two and the results still do not
depend on the library’s threading.

| 4 cores, 10 predictors | 0.0.0.9080 | 0.0.0.9094 | 0.0.0.9096 |
|----|----|----|----|
| MKL: [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 2,000 rows | 1.0 s | 2.3 s | 1.1 s |
| MKL: [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 5,000 rows | 14.4 s | 29.4 s | 12.8 s |
| MKL: `krls(loss = "logistic")`, 2,000 rows | 11.4 s | 18.1 s | 5.4 s |
| reference BLAS: [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 2,000 rows |  | 2.2 s | 1.2 s |
| reference BLAS: [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 5,000 rows |  | 30.6 s | 14.7 s |
| reference BLAS: `krls(loss = "logistic")`, 2,000 rows |  | 82 s | 68 s |

- The matrix products, the Cholesky factor, the leverages of a logistic
  fit and the back-transformation of the eigenvectors work on blocks
  that fit in the cache, and use AVX2 or AVX-512 where the processor has
  them (chosen at run time; not on Windows, where the compiler does not
  support it safely).
- The eigenvectors of the tridiagonal matrix, the last step of the
  decomposition that ran on one thread, are computed on threads from
  1,000 rows on.
- A fit is the same for every thread count, as before, and the package’s
  own kernels give the same bits for every instruction set. Compared
  with 0.0.0.9094 a fit can differ in the last digits (under 1e-12
  relative in the fits compared).

## roadrunner 0.0.0.9095

### Speed

- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  takes about half the time (200,000 rows, 20 predictors, formula
  interface, one thread: 85 ms to 41 ms, with
  [`lm()`](https://rdrr.io/r/stats/lm.html) at 226 ms on the same
  machine). The passes over the rows use vector kernels that handle
  several columns at once, the check for non-finite predictors is one
  fast pass, and the design matrix is no longer copied on the way to the
  engine. Every number returned was
  [`identical()`](https://rdrr.io/r/base/identical.html) to 0.0.0.9094
  on the fits compared (weighted, bagged, without an intercept, one and
  four threads).
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  shares the cross-product kernel and is unchanged in the same sense.
- [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  takes about half the time on one thread (20,000 rows, 50 predictors,
  5-fold cross-validation: 938 ms to 508 ms, with `cv.glmnet()` 5.2 at
  1,097 ms). Coordinate descent updates four coefficients per pass over
  the rows instead of one, through the cross products of the four
  columns; the iterates are those of one-at-a-time descent, so the
  number of passes is the same. The logistic function and the logarithm
  of the deviance are now vectorised. In a build with
  `-O3 -march=native` the gain is smaller (667 ms to 459 ms).
  Coefficients and the CV curve moved by less than 1e-14 on the
  benchmark data.
- The kernels come in a default and an AVX2 build, chosen when the
  package is loaded. Both give the same bits, as does every thread
  count. The AVX2 build is not used on Windows (a GCC stack-alignment
  bug), so the gain is smaller there.

## roadrunner 0.0.0.9094

### New

- `enet(family = "gaussian")` fits the elastic net for a continuous
  outcome, in C++ like the binomial path, with glmnet’s gaussian
  conventions: weights rescaled to sum one, standardised predictors, an
  unpenalised intercept, `lambda_max` from the gradient at the weighted
  mean, a log-linear sequence of 100 values to `lambda_max` times 1e-4
  (1e-2 with more columns than rows) with warm starts and the strong
  rule, and the path stopped once the gain in R^2 is below 1e-5 of R^2
  (after five values) or R^2 passes 0.999. Cross-validation follows
  `cv.glmnet(lambda = fit$lambda)`: the full-data path first, then the
  training folds on exactly those lambdas, scored by the weighted
  squared error (`cvm`, `cvsd`, `lambda.min`, `lambda.1se`). On the
  scale of `y` the penalty is
  `lambda * (alpha * |b|_1 + (1 - alpha) / (2 sd(y)) * |b|_2^2)`, which
  is what glmnet minimises after it scales `y`. At `alpha = 0` the first
  lambda is solved exactly, not recorded as the null model; glmnet’s own
  first ridge solution is essentially null (its coefficients are near
  1e-36 against about 2e-3 here), so path comparisons with glmnet skip
  index 1 at `alpha = 0`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) returns the linear
  predictor for `type = "response"` and `"link"`; `print`, `summary`,
  `dev.ratio` (R^2) and `nulldev` follow the gaussian wording. With the
  same `foldid` and `thresh = 1e-14` it matches
  [`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html)
  and `cv.glmnet()` to 1e-6 in the CV curve and 1e-8 to 1e-5 in
  coefficients (path lengths and lambdas agree exactly) for `alpha` in
  0, 0.5, 1, with and without weights, without an intercept and without
  standardising. Results are identical for any `nthreads`. Binomial
  results are unchanged (identical to 0.0.0.9093 on the fits compared,
  with `MKL_CBWR=COMPATIBLE`); the fit gains a `family` element, and an
  object fitted before this version is treated as binomial. A numeric
  `y` that is not 0/1 now gets a message pointing to
  `family = "gaussian"`.
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  learner names `"lasso"` and `"ridge"` are `enet` with `alpha` fixed at
  1 and 0, so one stack can hold a lasso and a ridge (a stack column is
  keyed by learner name, so one `enet` could not appear twice); `"enet"`
  stays (alpha 0.5 or `enet_args$alpha`). All three serve gaussian and
  binary nuisances, take weights, share `enet_args` (`alpha` is owned by
  the name for lasso and ridge) and are listed by
  [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  (15 rows now). They pass through
  `UtopiaPlanitia::dr_learner(learners = ...)` unchanged. `enet` used to
  be binomial-only, so a gaussian nuisance skipped it at weight 0.
- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  and
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  gain `singular.ok = FALSE`. With `TRUE` a rank-deficient design is
  fitted on a maximal set of independent columns chosen by a pivoted QR
  (LINPACK, tolerance 1e-7, as
  [`lm()`](https://rdrr.io/r/stats/lm.html)): the dropped columns get
  `NA` coefficients, predictions,
  [`summary()`](https://rdrr.io/r/base/summary.html) and bagging use the
  fitted columns, and the fit gains `$aliased` and `$dropped`. The
  default still stops, and a full-rank design gives the same fit either
  way. The error message now suggests `singular.ok = TRUE`.

### Fixes

- [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  no longer returns a rank-deficient selected basis. With default
  arguments the forward pass could admit both mirror hinges of a second
  knot on a variable that already had a pair (four hinges and the
  intercept are exactly linearly dependent), and the least-squares fit
  then returned coefficients near 1e12 and predictions near 1e14 without
  a message (seen on a slider-like integer predictor with a predictor in
  the tens of thousands; about 3% of simulated designs of that kind).
  The final basis is now checked with a pivoted QR (tolerance 1e-7);
  dependent columns are dropped from `$bx`, `$selected.terms` and
  `$coefficients`, and the coefficients refitted on the rest. A
  full-rank basis is returned unchanged, bit for bit (66 simulated fits
  identical to 0.0.0.9093). `$rss`, `$gcv` and the `$path.*` fields are
  not recomputed after a drop, and the bootstrap and cross-validation
  sub-fits are not guarded.

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  the stacking step can no longer abort the call. A learner whose
  out-of-fold column held a few extreme values (around 1e10) made the
  non-negative least-squares solve stop with “system is computationally
  singular”, outside every per-learner handler, and the whole
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  died. The solve now falls back to a column-scaled ridge and then a
  pseudo-inverse, and if it still fails
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  warns, uses equal weights over the surviving learners for that
  nuisance and logs `learner = "(stack)"` in `$fold_failures`. Rows with
  an infinite out-of-fold value are left out of the stack. Weights are
  unchanged whenever the first solve worked.
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  itself is unchanged: on simulated data it never produced the extreme
  column, so the trigger inferred from the logged condition numbers is
  not confirmed.

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  an out-of-fold prediction that is non-finite, or larger than 1e6 times
  the largest absolute response (at least 1), is set to `NA` and
  recorded in `$fold_failures` with the learner’s name (“predict: … set
  to NA”), instead of reaching the stack. A learner whose predictions
  are all non-finite fails the fold. The hyperparameter pick runs inside
  the same handler as the fit.

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  `ols` and `logreg` fit with `singular.ok = TRUE`, so exact aliases
  (dummies that sum to one inside one arm) and a constant column in a
  training fold no longer remove them from the fold (“rank-deficient
  model matrix”). A `singular.ok` in `ols_args` / `logreg_args` wins.

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  naming a learner that cannot serve a nuisance’s family (for example
  `learners = c("frf", "ols")` with a binary treatment) now warns once,
  naming the learner and nuisance(s), instead of leaving it in the stack
  at weight 0. No warning when `learners` is left at its default or is a
  list of adapters, or when `ols` is stacked with `logreg` or `plda`
  (each covers the other’s family). If no named learner can serve a
  nuisance the existing error stays.

## roadrunner 0.0.0.9093

### Fixes

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  with `tabpfn` among the learners no longer runs a GPU out of memory
  over folds and nuisances. Each fitted TabPFN model keeps its own copy
  of the weights on the GPU (0.82 GiB per fit for TabPFN v3.5), but R
  holds only a small pointer to it, so the garbage collector did not run
  and every out-of-fold model stayed alive until the call ended.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  now drops each out-of-fold TabPFN model once its predictions are taken
  and returns its memory to the device
  ([`gc()`](https://rdrr.io/r/base/gc.html) and
  `torch.cuda.empty_cache()`; nothing happens without Python and CUDA,
  and other learners are not touched). On 100 simulated rows with 3
  folds the peak GPU memory was 9.02 GiB before and 0.86 GiB after; a
  `dr_learner(learners = "tabpfn")` call on 300 rows through
  UtopiaPlanitia, which died at 21.9 GiB, now completes. Results do not
  change: on the CPU every tabpfn, stack, default-learner and bart
  result checked was
  [`identical()`](https://rdrr.io/r/base/identical.html) to 0.0.0.9091;
  on the GPU results differ from the CPU by up to 4e-3 (GPU arithmetic),
  and were identical between two GPU runs. Still held on the GPU: the
  final fits of `final_fit = "eager"` (0.82 GiB per fit; 3.27 GiB for
  the four fits of a binary-treatment call) and, after
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a lazy object,
  the refitted model cached for each nuisance predicted. Not covered: a
  custom adapter that wraps TabPFN under another learner name, and
  several GPUs.
- The summary warning for a factor level with no training rows counted
  predictions but called them rows. It now reads “meep: ols made 18
  out-of-fold prediction(s) at the reference level (nuisance(s) outcome,
  mu0, mu1): factor level(s) with no rows in the training fold or arm”,
  and in [`predict()`](https://rdrr.io/r/stats/predict.html) “new-data
  prediction(s)”. The counts are unchanged.

## roadrunner 0.0.0.9092

A bug sweep. Nothing here changes a result that was reproducible before,
with the exceptions named under the first item; an identity check of 62
call cells against 0.0.0.9089 (run with `MKL_CBWR=COMPATIBLE`, every
returned number compared with
[`identical()`](https://rdrr.io/r/base/identical.html)) found a
difference in exactly the two cells that the first item describes.

### Fixes

- `meep(seed = )` with a user-supplied fold vector is now reproducible
  when `ares` or `krls` is among the learners. Before, the seed reached
  the folds and the other learners but not the autotune and internal
  cross-validation of `ares` and `krls`, so two identical calls differed
  (largest difference in out-of-fold predictions 1.86 with
  `tune = "once"`, 1.63 with `"per_fold"`). Now the call sets the
  generator from `seed`, as scalar `folds` already did, so it also
  changes `.Random.seed` afterwards. Only calls with a fold vector, a
  `seed` and `ares` or `krls` change; they were not reproducible before.
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
  an unknown learner name in `learners` is an error even when other
  names are valid. It used to be dropped silently
  (`learners = c("ols", "kruls")` fitted `ols` alone). Unique prefixes
  that worked (`"kr"`, `"ar"`) work as before.
- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  and
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  (x/y and formula interfaces) and
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  fit when a factor level has no training rows (a declared level with no
  data, a level absent after `subset`, or a level present in one fold or
  treatment arm only). They used to stop with “rank-deficient model
  matrix”. The empty level gets no coefficient, as in
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html); fitted values and
  predictions on the observed levels agree with
  [`lm()`](https://rdrr.io/r/stats/lm.html)/[`glm()`](https://rdrr.io/r/stats/glm.html)
  to 1e-8 (`ols`) and 1e-6 (`logreg`) in the cases checked. A new row
  that carries such a level is predicted at the reference level (base R
  gives `NA`), and now with a warning, once per
  [`predict()`](https://rdrr.io/r/stats/predict.html) call:
  “\<ols\|logreg\>: k row(s) have a level of ‘col’ (”lvl”) with no
  training rows; predicted at the reference level”.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  gives one summary warning per
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  or [`predict()`](https://rdrr.io/r/stats/predict.html) call: “meep:
  predicted k out-of-fold row(s) at the reference level for nuisance(s)
  …: factor level(s) with no rows in the training fold or arm” (new-data
  rows: “… new-data row(s) … no rows in the training rows”). Not
  covered: a level that is empty in only one cell of a factor-by-factor
  interaction.
- `meep(extra.learners = "BART")` (dbarts) with missing predictor values
  now records a clear failure, “extra.learner”BART” (dbarts) cannot use
  missing predictor values; use learners = “bart” (roadrunner’s own,
  which can), or complete the data.” Before, a numeric or matrix `NA`
  gave an R length error and a factor `NA` crashed the R session
  (segmentation fault). Complete data gives the same results as before.

### Tests

- “byte-identical across thread counts” in `test-meep-linear.R` and
  `test-bug-001-bag-refit-indices.R` failed on machines using MKL (the
  first in 4 of 10 runs, the second in 10 of 10; 0 of 10 for each after
  the change). Cause: MKL’s BLAS results are not bit-stable from run to
  run. The stacking weights differ by up to 2.9e-14 between identical
  fits, because non-negative least squares on strongly correlated
  columns amplifies a 1-ulp difference in an `ares` out-of-fold column;
  and the bag-refit test used perfectly separable data (no finite
  maximum likelihood, coefficients in the thousands), where the last bit
  decides the iteration. The weights are now compared to 1e-12 (the
  out-of-fold predictions are still compared exactly), and the bag-refit
  test uses non-separable data with a coefficient tolerance of 1e-8,
  plus a negative control: refitting on another bag’s indices moves the
  coefficients by at least 16, so the test still fails if the refit used
  the wrong rows. A real thread bug changes the out-of-fold predictions,
  which stay exact.
- New `test-bug-sweep.R` covers the four fixes above.

### Diagnosed and left alone

- On machines using MKL, results are reproducible only to about 1e-14
  (stacking weights about 3e-14) unless `MKL_CBWR=COMPATIBLE` is set
  before R starts; the cause is MKL, not roadrunner. The tests pass on
  GitHub’s reference BLAS.
- Unknown arguments in `meep(...)` are ignored without a message, and a
  unique prefix of a real argument (`fold =`, `tre =`) matches it. Not
  changed.
- The binomial `bart` difference with an unused factor level could not
  be reproduced (6 repeats each at 1 and 4 threads, with and without
  `MKL_CBWR`: largest difference 0).

## roadrunner 0.0.0.9091

### `meep()`: the `bart` learner takes missing values natively

- `learners = "bart"` now passes missing predictor values to
  `bart(na.action = "na.learn")` instead of median-filling them, and
  [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  reports `na_native = TRUE` for it, so code that reads the table (for
  example `dr_learner()` in UtopiaPlanitia) no longer imputes for bart.
  With no missing value in `X` the numbers are those of 0.0.0.9086
  (checked on a battery of complete-data calls; one caveat below); every
  other learner and
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  itself are unchanged (direct
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  predictions identical to 0.0.0.9088).
  `bart_args = list(na.action = "impute")` restores the previous
  behaviour (median fill); an explicit `na.action = "omit"` does too.
  Native missing values are not free: under completely random
  missingness they cost a few percent (see the evidence below). A
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)-level
  `na.action = "impute"` does not make bart impute (bart takes the
  values natively; `bart_args = list(na.action = "impute")` does). Two
  cases keep the old path rather than fail: `bart_args$numcut` above
  254; and a categorical column with missing values together with a
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)-level
  `encoding` of `"means"`, `"integer"` or `"auto"` or an `encoding_spec`
  that is not all `"onehot"`. Ordered factor columns are fine. Each such
  call, when `X` has missing values and the old path was not asked for,
  gives one [`message()`](https://rdrr.io/r/base/message.html) naming
  the reason. An all-`"onehot"` `encoding_spec` in `bart_args` is
  dropped when `na.learn` is used. A held-out fold or new data with
  missing values in a column that had none in training gives
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)’s
  own warning. `learner_info$bart` records which path a call took. The
  caveat on identity: calls that use `encoding = "means"` are not
  reproducible run to run at the 1e-14 level on either build (this
  predates 0.0.0.9089), so for them 0.0.0.9086 and this version agree to
  that tolerance, not bit for bit.
- `bart_args = list(encoding = "native")` uses bart’s native factors in
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  (characters are turned into factors with the levels of the whole `X`).
  An unseen factor level at
  [`predict()`](https://rdrr.io/r/stats/predict.html) under native
  factors gives `NA` predictions for the call and a warning naming
  `bart`. One-hot stays the default and `factor_native` stays `FALSE`
  for bart: in a small planner pilot through
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  (400 rows, 200 trees, 6 replicates; not repeated by the independent
  tester) native was worse than one-hot at 12 levels (RMSE ratio 1.11,
  worse in 5 of 6) and on pure noise (1.08) and better at 30 levels
  (0.95); with 50 trees at 12 levels 0.93. Pilots only, not a guarantee.
- Missing-value evidence (independent test, one run of 8 replicates, 500
  rows, 50 trees, 300 draws, one of three predictors 25% missing): the
  RMSE ratio of native to impute averaged 1.039 (range 1.011 to 1.074;
  native better in 0 of 8) when values were missing completely at
  random, and 0.930 (0.871 to 0.976; native better in 8 of 8) when
  missingness depended on the signal. So native missing values cost a
  few percent under completely random missingness and gain about 7%
  under informative missingness. One small simulation, one design each;
  not a guarantee. `bart_args = list(na.action = "impute")` restores the
  previous behaviour.

## roadrunner 0.0.0.9090

### `meep()`: character columns with a level missing from a fold or arm

- A character column of `X` (data frame) now behaves like a factor with
  the levels of the whole `X`. Before, a character column with a level
  absent from a training fold or a treatment arm made every learner that
  expands factors through
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  fail with “out-of-vocabulary factor level”: the call stopped for the
  default learners, `bgam`, `bart` and `enet`, and a mixed stack such as
  `c("frf", "bart")` completed with fold failures and `NA` out-of-fold
  rows and no warning. This was already so in 0.0.0.9085 for the
  learners that existed there. Now these calls complete, and give the
  same numbers as the same data with a factor column. In
  [`predict()`](https://rdrr.io/r/stats/predict.html), character new
  data is aligned to the same levels; a value not seen in training makes
  the encoder learners return `NA` for the whole
  [`predict()`](https://rdrr.io/r/stats/predict.html) call (with the
  “prediction failed” warning when the fit is eager or the learner is
  one of the by-name learners; the six original learners return `NA`
  silently, as before), while `frf` and `boosted_trees` return finite
  values. Custom adapter lists and `tabpfn` still receive the column as
  character.
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  now warns when pooled out-of-fold values are `NA` and a learner fit
  failed for that nuisance: “nuisance ‘’: out-of-fold row(s) have no
  prediction (NA). Learner fit(s) failed for this nuisance (learner(s)
  ‘’, fold(s) ) and the ensemble weights leave no other learner for
  those rows.” `ensemble = "average"` fills such rows from the other
  learners. Rows dropped by `na.action = "omit"` do not trigger it.
- No call that worked changes. A tester battery of 99 calls against
  0.0.0.9086, the development build of the same meep code before this
  fix (character and factor data, matrix and numeric data, all-NA and
  one-value columns, `na.action = "omit"`, eager and lazy) found 92
  identical, including the warnings raised; the other 7 were the calls
  that stopped before. A reviewer compared 33 character-column calls
  under two collations and found them equal wherever that build runs.
  The new test file (84 expectations in quick mode, 178 in full) fails
  on that build (11 failures). Not covered: `tabpfn` and the `BART`
  (dbarts) extra were not run. The rank-deficiency fold failure of `ols`
  and `logreg` when a factor level has no training row remains.

### `bart()`: `predict()` with ordered factors

- [`predict()`](https://rdrr.io/r/stats/predict.html) on new data failed
  with “subscript out of bounds” for any ordered factor column on the
  default one-hot path (the default interface, `encoding = "onehot"`).
  The failure was already present in 0.0.0.9085. Now the column is
  rebuilt as an ordered factor at predict, so the polynomial contrasts
  match the fit.
- On the formula interface,
  [`predict()`](https://rdrr.io/r/stats/predict.html) returned silently
  different numbers when a column that was an ordered factor in training
  (three or more levels) was supplied in new data as an unordered factor
  or as character. Now such a column is rebuilt as ordered with the
  training levels, and the predictions equal those for ordered new data.
  A level not seen in training is an error, as before.
- Fits are unchanged. A tester compared 136 cells (data frame, formula
  and matrix inputs; one-hot, means, integer, auto and native encodings;
  `na.action` impute, omit and na.learn; gaussian and binomial; weights;
  ordered columns of 2, 3 and 6 levels) against 0.0.0.9088: all fits
  (fitted values, sigma, trees) were identical, and the only predictions
  that differ are those that failed or were wrong before.
  `encoding = "native"` is unaffected. Not run: full-mode tests and
  `R CMD check` for this part.
- Models fitted before this version do not carry the stored ordering and
  keep the old behaviour; refit them to benefit. Formula fits now store
  one extra element, `xordered`.

## roadrunner 0.0.0.9089

### `meep()`: choose the nuisances, name more learners, keep missing values and factors

- Defaults are unchanged. `nuisances = NULL`, `final_fit = "lazy"` and
  the default `learners` behave as before, and 20 calls checked against
  0.0.0.9085 (default learners, weights, clusters, user folds, factors
  and missing values, `extra.learners`, a custom adapter and more) were
  equal or within the release’s own run-to-run noise (largest difference
  1.8e-14). Two kinds of call change on purpose: (1) a `learners` vector
  that includes `"frf"`, `"bart"`, `"boosted_trees"`, `"enet"` or
  `"tabpfn"` now fits that learner; on 0.0.0.9085 such a name was
  silently ignored when another name in the vector was valid;
  2.  a custom adapter whose `fit` or `predict` names a `seed` or
      `nthreads` argument now receives meep’s `seed` / `nthreads` when
      you pass them. A user-supplied list of adapters is otherwise
      treated exactly as before, whatever its element names (checked: 20
      adapter-name by family by alone/mixed cells and 8 legacy-name
      cells identical to the release with deterministic adapters).
      `seed` still does not govern the autotune of `ares` and `krls` (as
      before).
- New argument `nuisances` chooses which cross-fitted nuisances are
  fitted, from `"outcome"`, `"treatment"`, `"mu0"`, `"mu1"`.
  `nuisances = c("mu0", "mu1")` fits the arm models only (no pooled
  outcome model, no treatment model), which is what a doubly robust
  learner with a known propensity needs. A nuisance that is not fitted
  has no entry in `oof_matrix`, `ensemble_weights`, `calibrators` or
  `learner_cv_perf`, and its `*_hat_oof` (and `y_resid`, `d_resid`) are
  `NULL`. The fitted names are in `$nuisances`. Arms only with `frf`, on
  3000 rows, 10 covariates, 500 trees, 5 folds, one thread (loaded
  machine): 1.98 s for
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md),
  1.93 s for a hand-written fold loop, 6.23 s for
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  with all four nuisances. The arm predictions equal the hand-written
  loop’s exactly.
- `learners` now accepts `"frf"`, `"bart"` (roadrunner’s own
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)),
  `"boosted_trees"`, `"enet"` and `"tabpfn"`, with the new arguments
  `frf_args`, `boosted_trees_args`, `enet_args`, `tabpfn_args` (and
  `bart_args` for `"bart"`). `frf`, `bart` and `boosted_trees` serve
  gaussian and binary nuisances; `enet` binary ones; `tabpfn` both.
  `tune` does not apply to them. `bart` with `weights` on a binary
  nuisance is an error; `tabpfn` takes no weights. `"bart"` in
  `learners` and `"BART"` (dbarts) in `extra.learners` are different
  models and cannot be combined. `calibrate = "isotonic"` (the default)
  still recalibrates binary arm models.
- `tabpfn` is an optional dependency (`Suggests`): it needs the R
  package `tabpfn` and a working Python environment, is slow on a CPU,
  and is not covered by the same-result-at-any-thread-count promise.
- `frf`, `boosted_trees` and `tabpfn` receive missing values and factor
  columns as they are; `na.action` and `encoding` are not passed to
  them. The six original learners, `bart` and `enet` keep filling
  missing values and expanding factors. `na.action = "omit"` with
  missing values in `X` and a mix of native and non-native learners is
  an error.
- When every learner fails a fold, the error now carries each learner’s
  own message. An unknown learner name now names the offending token and
  lists the valid names.
- `learners = "enet"` on a continuous target now gives an error that
  says `enet` needs a binary target and lists learners for continuous
  ones.
- The same `seed` is passed to every fit of the new learners (every
  fold, every nuisance), which is what makes an arms-only forest equal a
  hand-written fold loop.
- With a `seed`, every fit of `frf`, `bart`, `boosted_trees`, `enet` and
  `tabpfn` (and of custom adapters that name a `seed` argument) uses it,
  in every fold and in the final fit. `nthreads` reaches them too. Their
  fits depend on the training rows and the seed, not on the thread count
  (not promised for `tabpfn`).
- New argument `final_fit = "eager"` fits the final models when
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  runs, so [`predict()`](https://rdrr.io/r/stats/predict.html) on new
  data does not refit.
- New function
  [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  lists the learner names and what each can take (families, weights,
  missing values, factors, seed, thread invariance).

## roadrunner 0.0.0.9088

### `bart()`: native categorical predictors

- New value `encoding = "native"` for
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  on a data frame: an unordered factor with three or more declared
  levels is kept as one attribute, and a split on it divides its levels
  into two groups (no indicator columns). The prior is uniform over the
  divisions of the levels still available at the node (up to swapping
  the two groups) and, when the factor has missing values, over the side
  the missing rows take, so a split on a factor with `m` available
  levels costs the prior about `(m - 1) log(2)` nats. Up to 8 available
  levels every division is scored by its marginal likelihood and one is
  drawn in proportion (`proposal = "likelihood"`). With more levels the
  divisions along the order of the levels by their average residual are
  scored and the division is drawn from a mixture of those scores and
  the prior; the acceptance probability carries the exact proposal
  probabilities of the forward and the reverse move, so the target is
  the same posterior under the uniform prior. Both samplers, both
  families, weights, chains and threads are covered, and a fit is the
  same for every number of threads.
- Levels: a factor may have at most 255 declared levels (an error names
  the factor otherwise); levels are the declared ones, used or not.
  Two-level factors and logical columns are 0/1 columns, a one-level
  factor is a constant, an ordered factor is a column of its level
  numbers (split by level order, not by subsets) and a character column
  is turned into a factor first. A fit with no unordered factor of three
  or more levels is the `"onehot"` fit of the same data when every
  factor has two levels, to the last bit.
- `proposal = "auto"` uses `"likelihood"` when the fit has a native
  factor (otherwise as before). `encoding_spec` cannot be combined with
  `"native"`.
- `na.action = "na.learn"` works with it: a missing factor value is
  routed by a learned side, with no extra indicator columns for the
  factor’s own levels. With `"impute"`/`"omit"` the usual fill by the
  most frequent level is done first.
- [`predict()`](https://rdrr.io/r/stats/predict.html) takes a data frame
  with the original columns. A level that was not declared in training
  is an error (in an `"na.learn"` fit, set it to `NA` to route it like a
  missing value); a declared level that had no training rows follows the
  side the sampler gave it.
- Formula method: any main-effect term whose value is a factor or
  character vector, including `factor(g)`, `as.character(g)` and `I(f)`,
  is one native categorical attribute;
  [`predict()`](https://rdrr.io/r/stats/predict.html) rebuilds it from
  new data and aligns levels with training. A factor inside an
  interaction (`:`, `*`, `%in%`) is an error pointing to
  `encoding = "onehot"`. A transformation that gives a numeric column is
  expanded by
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) as
  before. A character column is treated as `factor(as.character(x))`
  (levels: sorted unique strings).
- Missing factor values in
  [`predict()`](https://rdrr.io/r/stats/predict.html) from a default
  `na.action = "impute"` fit are filled as for numeric columns in that
  mode; the finite prediction with a warning for a column without
  missing values in training applies to `"na.learn"` fits.
- The fit gains `native` (names, types, declared levels, which columns
  are categorical) and, with `keep.trees = TRUE`, `trees$cix`,
  `trees$catbits` and `trees$catw`; `varcount` has one column per
  original variable. Target statistics are not offered.
- The default stays `encoding = "onehot"`. Calls that do not say
  `encoding = "native"`, and every call on a matrix, give the same
  results to the last bit as 0.0.0.9087 (34 scenarios compared across
  the two builds in separate R processes, 0 differences), and a fit
  without a native factor gains no element. A fit with a native factor
  cannot be read by an older version. Another package can test for the
  capability with
  `"native" %in% eval(formals(roadrunner:::bart.default)$encoding)`.
- Limits: at most 255 declared levels (use
  [`droplevels()`](https://rdrr.io/r/base/droplevels.html)); a level not
  declared in training is an error in
  [`predict()`](https://rdrr.io/r/stats/predict.html); interactions of a
  factor are an error in a formula; a missing factor value is handled
  natively only with `na.action = "na.learn"`.
- When it helps, and when it does not. It is an option to try for
  factors with many levels, not a new default. Held-out RMSE against the
  noiseless truth, native over one-hot, in small simulated designs (not
  a guarantee): the effect is a grouping of levels into three groups, 12
  levels, 400 rows, 10 replicates: 0.74 with 10 trees and 0.93 with 50
  trees; 30 levels (five groups), 600 rows, 8 replicates: 0.64 and 0.72.
  One-hot adequate (3 levels, 300 rows, 20 replicates): 0.90 and 1.00.
  Pure noise (10 replicates): 1.15 with 6 levels and 1.24 with 20
  levels, so native costs a little when the factor does nothing. The
  advantage shrinks as trees are added and can reverse at about a dozen
  levels with the default number of trees: in an informal check by the
  author of the change (12 levels, 400 rows, 100 trees, 6 seeds) the
  RMSE was 0.300 for native and 0.277 for one-hot.
- This version is stacked on 0.0.0.9087 (`na.action = "na.learn"`); the
  version and NEWS lines need a trivial rebase if that pull request
  changes.

## roadrunner 0.0.0.9087

### `bart()`: missing predictor values (MIA)

- New value `na.action = "na.learn"`:
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  keeps every row with a missing predictor value and learns where
  missing values go (“missingness incorporated in attributes”; Kapelner
  and Bleich, arXiv:1306.0618, for BART), as
  `frf(na.action = "na.learn")` does. The rule of a split on a predictor
  with missing values also sends missing rows left or right (a fair-coin
  label in the prior, learned by the sampler), and each distinct pattern
  of missingness gets one indicator attribute (“is missing”) that a tree
  can split on. Splits on the indicators are counted in the new
  `varcount.na`; the fit also stores `mia` and, with
  `keep.trees = TRUE`, `trees$mdir`. Both samplers
  (`proposal = "uniform"` and `"likelihood"`), gaussian and binomial
  fits and weights are covered. No warning is given at fit time, rows
  are never dropped, and cut points come from observed values only. The
  default stays `"impute"`.
- [`predict()`](https://rdrr.io/r/stats/predict.html) on such a fit
  takes missing values in any column of `newdata`, as a matrix or a data
  frame, and sends them by the stored rule. A column that had no missing
  value in training has no learned direction: its missing values go, at
  every split on it, to the child with more training rows (left on a
  tie), with a warning.
- `numcut` is at most 254 with `na.action = "na.learn"` (the code 255
  marks a missing value). A categorical predictor with missing values in
  a data frame needs `encoding = "onehot"` (it is an error with
  `"means"` or `"integer"`); its missing value is missing in every
  indicator column of the factor. With `"na.learn"`, NaN and infinite
  values are errors.
- Compatibility: calls with `na.action = "impute"` or `"omit"` and every
  call on complete data give the same results to the last bit as
  0.0.0.9085 (checked on 43 objects in separate R processes), and
  `"na.learn"` on complete data gives the same draws as `"impute"`. A
  fit made with `"na.learn"` stores extra tree information and cannot be
  read by an older roadrunner; fits made by older versions still predict
  identically.
- Evidence, from small simulated designs only (400 to 600 training rows,
  20 or 30 replicates; not a guarantee): the ratio of held-out RMSE,
  `"na.learn"` over `"impute"`, was 1.01 with values missing completely
  at random. When missingness carried signal it was 0.15 (gaussian),
  0.36 (binomial) and 0.68 for a milder continuous design.

## roadrunner 0.0.0.9085

### `boosted_trees()`: ordered boosting

- New argument `boosting_type = c("Plain", "Ordered")`. Ordered boosting
  (Prokhorenkova et al. 2018) chooses each tree on gradients from models
  fitted only on the rows before a row in a random permutation, one
  model per segment of 1, 2, 4, … rows, and scores a split by how well
  the leaf means of earlier rows predict the later rows’ gradients. The
  leaf values kept are those of plain boosting. With its random parts
  switched off it reproduces CatBoost’s ordered fits over the first
  trees; held-out error is at parity with CatBoost’s. It takes 1.5 to
  2.5 times as long as `"Plain"`, which stays the default. Plain fits
  are unchanged to the last bit.
- An ordered fit also returns `ordered_fitted`: each training row’s
  prediction from the models fitted without its response, averaged over
  the permutations.
- Fitting is faster with several threads: about 28% less time at 10
  threads on 50,000 to 100,000 rows (mean over three cases, 0.72 s to
  0.51 s), from one pool of worker threads kept for the whole fit and
  more of each tree’s passes run in parallel. Fits are unchanged to the
  last bit and the same for every thread count; one-thread fits take the
  same time as before.
- The help for missing values no longer refers to an argument the
  function does not have.

## roadrunner 0.0.0.9084

### `boosted_trees()`: faster prediction

- [`predict()`](https://rdrr.io/r/stats/predict.html) on a
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  fit is about 34 times faster at 10 threads and 37 times faster on one
  thread (100,000 rows, 300 trees, with and without categorical
  predictors). Predictions are unchanged to the last bit, and the same
  for every thread count. Rows are processed in blocks, tree by tree;
  each split condition is evaluated once per block; the target
  statistics of categorical predictors are read from tables built once
  per call; factor columns are coded through their levels instead of
  their strings, and the data are no longer copied into matrices first.

## roadrunner 0.0.0.9083

### New: `boosted_trees()`, gradient boosting with native categorical predictors

- [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  fits gradient-boosted symmetric (oblivious) trees in the manner of
  CatBoost, written from the CatBoost papers and public documentation,
  with CatBoost’s defaults: 1,000 trees of depth 6, the learning rate
  set from the number of rows and iterations, `l2_leaf_reg = 3`, minimal
  variance sampling, the cosine score, 254 borders per numeric
  predictor.
- **Categorical predictors are used as they are.** Factor, character and
  logical columns are replaced by ordered target statistics (priors 0,
  0.5 and 1) and a counter statistic. A row’s statistic is computed from
  the rows before it in a random permutation, so its own response never
  enters it; `permutation_count` permutations each keep their own
  running model, one of them supplying the leaf values. Predictors with
  at most `one_hot_max_size` levels are split by level. While a tree is
  grown, what it has already split on is combined with every categorical
  predictor (`max_ctr_complexity`). New levels and missing values at
  prediction time are handled as values never seen.
- Squared error (`"RMSE"`) and binary classification (`"Logloss"`); row
  weights; missing numeric values (below every value); an evaluation set
  with early stopping; predictor importance;
  [`predict()`](https://rdrr.io/r/stats/predict.html) on the response,
  link or class scale.
- **Checked against CatBoost 1.2.10.** With the random parts off
  (`random_strength = 0`, `bootstrap_type = "No"`, and `has_time = TRUE`
  when there are target statistics) a fit reproduces CatBoost’s
  predictions to its single precision, up to ties between equivalent
  splits: numeric predictors, one-hot predictors, target statistics,
  combinations and the model-size penalty (`model_size_reg`). With the
  random parts on, the two differ as two seeds do. At the defaults, on
  three test problems with 3,000 rows, the held-out error for squared
  error was 0.435, 0.818 and 0.248 against CatBoost’s 0.424, 0.823 and
  0.238, and lower than CatBoost’s on all three for a binary response.
- The defaults that CatBoost sets from the data are set the same way:
  the learning rate from the rows and iterations (0.03 when
  `l2_leaf_reg` is given, another rule with an evaluation set),
  combinations from 200 iterations on.
- **Speed.** On an 8-core x86 machine at the defaults (1,000 trees),
  against CatBoost 1.2.10 timed the same way,
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  fit 1.1 to 2.3 times faster on one thread and 1.0 to 1.8 times faster
  on eight on 20,000 rows, with and without categorical predictors; on
  100,000 rows with four categorical predictors CatBoost was faster on
  eight threads (12.5 s against 16.6 s). The fitting engine was made
  faster again after that comparison, without changing any fit: on ten
  threads of an ARM machine the mean fit time over three test problems
  (3,000 to 100,000 rows, with and without categorical predictors) fell
  from 1.41 s to 0.71 s, and on one thread from 2.95 s to 2.23 s.
- A seeded fit is the same for every thread count.

## roadrunner 0.0.0.9082

- New
  [`frf_many()`](https://cetialphafive.github.io/roadrunner/reference/frf_many.md):
  one classification or probability forest per label vector on the same
  predictors, returning the out-of-bag class probabilities of each as an
  array. The predictors are prepared once, the fits run side by side on
  threads and no forest is stored, which suits refitting a forest on
  permuted labels. Each slice is identical to
  `frf(x, y, seed)$probabilities` for that label vector and seed, at any
  thread count.

## roadrunner 0.0.0.9081

### A more accurate and much faster `krls()`

- **The penalty search started too high.** The lower end of the search
  for `lambda` is the smallest penalty that keeps the effective degrees
  of freedom under a cut-off set by the eigenvalues. It was found by
  multiplying by ten until that held, which left it up to ten times too
  large, and the leave-one-out search often ends at that end. It is now
  the exact value. A default
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  fit therefore chooses a smaller penalty than before in many cases and
  predicts better: on Friedman’s function with 10 predictors, held-out
  error went from 2.02 to 1.58 at 1,000 rows (KRLS 1.7-1 gets 1.71) and
  from 2.24 to 1.52 at 5,000 rows.
- **The exact fit no longer waits on single-threaded library routines.**
  The symmetric eigen-decomposition (reduction to tridiagonal form and
  transformation of the eigenvectors back), the two n x n variance
  matrices and the leave-one-out search now run on the package’s own
  threaded code; LAPACK is still used for the tridiagonal eigenproblem,
  by the method of multiple relatively robust representations from 1,000
  rows on, with divide and conquer as the fallback. A fit is the same
  for every thread count and agrees with the previous engine to about
  1e-13 at the same penalty.
- **`krls(loss = "logistic")`** takes each Newton step with one Cholesky
  factorisation. The step `(K W K + lambda I) c = K W z` is solved in
  the equivalent form `(S K^2 S + lambda I) v = S z`, `c = K S v`, with
  `S = diag(sqrt(W))`: `K^2` is formed once for all steps and all
  penalties of a grid, where `K W K` was formed at every step, and the
  leverages come from the same factor. The fit is the same minimum (see
  the fix below) and is identical for every thread count.
- **Tuning the kernel width of a logistic fit runs in one threaded
  call.** `krls(loss = "logistic", autotune = TRUE)` evaluated every
  fold and width one after the other, with threads only across the
  twelve penalties of each. All (fold, width) cells now run side by
  side, each with the same arithmetic as before, so the chosen width and
  penalty do not depend on the thread count.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  on a binary outcome spends nearly all its time here.

Fit times with R’s reference BLAS and LAPACK on ten threads, 10
predictors. With a tuned, threaded BLAS the picture differs: on eight
cores with MKL,
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
on a binary outcome is still faster (18 s to 8 s), but an exact
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
fit from about 2,000 rows (5,000 rows: 7.7 s to 12.9 s) and a logistic
fit at 2,000 rows (6 s to 18 s) are slower than before, because the
library’s own factorisations beat the package’s there.

|  | 0.0.0.9080 | 0.0.0.9081 |
|----|----|----|
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 500 rows | 0.14 s | 0.05 s |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 2,000 rows | 8.3 s | 0.8 s |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md), 5,000 rows | 129 s | 7.7 s |
| `krls(loss = "logistic")`, 500 rows | 0.92 s | 0.36 s |
| [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md), binary outcome, 500 rows | 85 s | 5.8 s |

### `krls(loss = "logistic")` now reaches its minimum

- **Fits at larger penalties stopped early.** The solver takes Newton
  steps for the binomial deviance plus `lambda * sum(coeffs^2)`, but
  decided whether a step was an improvement with a different penalty
  term. At moderate and large `lambda` it therefore rejected good steps
  and stopped after one to three iterations, with fitted probabilities
  up to 0.25 away from the minimum it reports. It now checks the
  function it minimises. Fits at small `lambda` are unchanged; the
  others change, and so can the `lambda` the leave-one-out search picks.
  Held-out accuracy on the test problems is the same within noise. The
  help page now states the penalty.

### `bart()` uses threads inside a chain from 4,096 rows

The passes over the rows of a chain ran on threads from 8,192 rows; they
now do from 4,096 (the chunks are still 2,048 rows or more). 5,000 rows,
one chain, ten threads: 1.6 s to 1.15 s. A seeded fit with 4,096 to
8,191 rows differs from the previous version in the last digits, and is
the same for every thread count.

### Forests read `options(roadrunner.nthreads)`

- [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  the other forest fitters and their
  [`predict()`](https://rdrr.io/r/stats/predict.html) methods now take
  their thread count from `options(roadrunner.nthreads = )` when
  `num.threads` is not given, as every other fitter does. Without the
  option they use every core, as before, and a value given in the call
  still wins. Results do not depend on the thread count.

## roadrunner 0.0.0.9080

- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  and
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  now use every available thread by default (`nthreads = 0`), as the
  other fitters do; [`predict()`](https://rdrr.io/r/stats/predict.html)
  for a
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  fit does too. The default was one thread. A fit is the same for every
  thread count, so only the speed changes. Pass `nthreads = 1` for a
  serial fit, or set `options(roadrunner.nthreads = )` to cap every
  fitter at once, which these four now read as well. When many fits run
  at the same time in separate R processes, give each one
  `nthreads = 1`.

## roadrunner 0.0.0.9079

### Threads in the fitters that did not use them

Every change below keeps the rule the package follows: a fit is the same
for every thread count.

- [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  has an `nthreads` argument. The fit is Fisher scoring on sums over
  fixed chunks of rows, added in order; a design too ill-conditioned for
  that (collinear columns, separated classes) is fitted by QR as before.
  200,000 rows and 20 predictors: 0.51 s before, 0.17 s on one thread,
  0.06 s on eight. Coefficients agree with the previous version to
  1e-12.
- [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  with 8,192 rows or more runs the passes over the rows of a chain on
  the threads, so one chain scales too, and several chains share the
  threads. One chain on 100,000 rows: 2.9 s on one thread, 0.7 s on
  eight. The sums of such a fit are grouped by chunk of rows, so it
  differs from the previous version in the last digits.
- [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md):
  cross-validation no longer repeats, for every penalty value, work that
  depends on the fold only, and no p x p matrix is formed. 5,000 rows,
  2,000 predictors, three classes: 6.0 s before, 0.17 s on one thread,
  0.04 s on eight. Cross-validation curves, chosen penalties and
  predictions are unchanged.
- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  and
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  with `n.boot`: the replicates are fitted side by side. Coefficients
  are identical to before.
- `krls(loss = "logistic")`: the penalty values of the search are fitted
  side by side, each with the linear algebra library on one thread. A
  tuned fit on 300 rows: 13.5 s on one thread, 3.6 s on eight;
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  on a binary response gains with it.
- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  has an `nthreads` argument, passed to every learner
  ([`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
  [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  and
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  otherwise run on one thread inside it).

### Changes you may notice

- [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md):
  the sign of a discriminant vector used to be whatever the singular
  value routine returned. It is now fixed (the entry of the starting
  direction that is largest in size is positive), so some vectors, and
  the scores on them, change sign. Predictions do not change.
- [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md):
  the default `sigest` is computed by the package’s own least-squares
  engine, which for a well-conditioned design does not depend on the
  linear algebra library or its thread count. Seeded fits of every size
  change in the last digits.
- [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md):
  the rank test of the QR route is relative to each column’s own length,
  as in [`glm.fit()`](https://rdrr.io/r/stats/glm.html), so predictors
  in very different units are no longer reported as rank deficient.

## roadrunner 0.0.0.9078

[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
fits and predicts about 1.2 times faster. A fit with a given seed
returns exactly what it did before.

## roadrunner 0.0.0.9077

### New: `bart()`, Bayesian additive regression trees

[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
fits the sum-of-trees model of Chipman, George and McCulloch (2010) for
a numeric response and, by probit regression, for a binary one, and
returns posterior draws:
[`predict()`](https://rdrr.io/r/stats/predict.html) gives the posterior
mean, credible and prediction intervals, or the draws themselves. The
model, the priors and the defaults are those of
[`dbarts::bart()`](https://rdrr.io/pkg/dbarts/man/bart.html) (200 trees,
1,000 draws after 100 burn-in sweeps, `k = 2`, 100 cut points per
predictor).

- A sweep makes one pass over the rows per tree, with no branch that
  depends on the data.
- `proposal = "likelihood"` replaces the blind proposal of a cut point:
  every cut point of the chosen predictor is scored by its marginal
  likelihood in the same pass and one is drawn in proportion, with the
  matching acceptance probability. The posterior is the same; each move
  costs a fixed amount more, and the chain moves through the posterior
  faster, which matters on large data. `"uniform"` is the classical
  proposal, and the default, `"auto"`, uses `"likelihood"` from 4,000
  rows up.
- `n.chains` chains run side by side with `nthreads`. Each chain has its
  own random stream, so a seeded fit is identical for every thread
  count.
- Missing values and factors follow the rules the other fitters share
  (`na.action`, `encoding`).
- The fit has class `"bart_rr"`, so its methods do not collide with
  those dbarts registers for class `"bart"`.

## roadrunner 0.0.0.9076

### Faster `bgam()`

The boosting engine was rewritten around the banded structure of the
spline basis (a row of the design matrix has `degree + 1` adjacent
nonzero entries). On one thread a fit of 200 steps on 5,000 rows and 6
predictors takes about a twentieth of the time it did, and a default
fit, which chooses `mstop` by 5-fold cross-validation over up to 300
steps, takes well under a second where it took tens of seconds.

- Cross-validation makes one run per fold and scores the held-out rows
  as it goes. It used to refit each fold from scratch for every grid
  point.
- Gaussian fits update the quantities each step needs through stored
  cross-products of the bases, so a step no longer passes over the rows
  once per predictor.
- With `nthreads` other than 1, the cross-validation folds run side by
  side, and the scan over predictors uses threads when the data are
  large enough to gain from it. Results are identical for every thread
  count, as before.
- [`predict()`](https://rdrr.io/r/stats/predict.html) builds dense
  design matrices only when standard errors are requested.

Fits agree with the previous version to rounding (about 1e-10), with the
same selection path and the same `mstop`.

Two fixes change results:

- A linear term (a predictor named in `unpenalized`, or a near-constant
  one) was centred by the mean of the rows passed to
  [`predict()`](https://rdrr.io/r/stats/predict.html), so its
  contribution depended on which rows were predicted together and was 0
  for a single row. It is now centred by the training mean, which is
  stored with the fit as `base_learners[[j]]$center`.
- With `autotune = TRUE` and `weights`, the cross-validation ignored the
  weights. The fold fits now use them and the held-out loss is a
  weighted mean, so `mstop` can differ for weighted fits.

### Faster `ols()`

For a well-conditioned design
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
now solves the normal equations and corrects the solution with one
refinement step, in three passes over the rows; any other design is
fitted by QR as before. On 200,000 rows and 20 predictors the matrix
interface takes about a quarter of the time it did, and less than
[`lm.fit()`](https://rdrr.io/r/stats/lmfit.html).

- New argument `nthreads` (default 1). The result is identical for every
  thread count.
- Fix: the rank test compared each pivot with the largest pivot, so a
  design whose columns are in very different units could be rejected as
  rank deficient. Each pivot is now compared with its own column’s
  length, as in [`lm()`](https://rdrr.io/r/stats/lm.html).

## roadrunner 0.0.0.9075

### Class probabilities from `ferns()`

[`predict()`](https://rdrr.io/r/stats/predict.html) for a
[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
fit gains `type = "prob"`. Fern scores are log ratios, and turning them
into probabilities directly gives values pressed against 0 and 1, so the
scores are calibrated on the out-of-bag scores of the training rows:
`calibration = "logistic"` (the default) fits a logistic curve whose
slope is held at zero or above, `"isotonic"` a non-decreasing step
function; neither reverses the order of the scores. The fit is unchanged
and nothing is added to it; `type = "class"` and `type = "scores"`
return what they did.

## roadrunner 0.0.0.9074

### Missing values and factors follow one set of rules

[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md),
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md),
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
and
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
share `na.action = c("impute", "omit")`, and now behave the same way
through the formula and the data-frame interface.
([`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
and
[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
use missing values and factors natively and are unchanged.)

- `"impute"` fills a missing numeric value with its column median and a
  missing factor, character or logical value with the column’s most
  frequent level. Before, a missing factor value was filled indicator
  column by indicator column, which gave the most frequent level only
  when that level covered more than half the rows, and the reference
  level otherwise. Fits on data with missing factor values therefore
  change.
- A fit that imputed anything stores a fill value for every predictor,
  so [`predict()`](https://rdrr.io/r/stats/predict.html) fills any
  missing value in `newdata`. After any other fit, a row of `newdata`
  with a missing value gets an `NA` prediction. No fitter stops with an
  error for a missing value in `newdata` any more.
- `"omit"` drops rows with a missing factor value under every
  `encoding`, including `"means"`.
- [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  and
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  accept a data frame with missing factor values;
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  formula fits predict on `newdata` with missing numeric values;
  [`predict()`](https://rdrr.io/r/stats/predict.html) works on a data
  frame for a
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  fit on a data frame with factor columns.

Fits and predictions on data without missing factor values are identical
to those of 0.0.0.9073.

## roadrunner 0.0.0.9073

### Faster classifiers

[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md),
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md),
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
and
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
fit and predict faster. Their interfaces are unchanged and so are their
results: fits and predictions are identical to those of 0.0.0.9072, for
any number of threads.

- [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
  and
  [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md):
  a formula fit with its predictions is about 2 to 3 times faster on a
  few hundred to a few thousand rows, and a matrix fit about 1.3 times.
  Large fits now use `nthreads` as well as
  [`predict()`](https://rdrr.io/r/stats/predict.html).
- [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md):
  a formula fit with its predictions is about twice as fast on a few
  hundred rows and 1.2 to 1.4 times faster on a few thousand;
  [`predict()`](https://rdrr.io/r/stats/predict.html) alone is 2 to 3
  times faster.
- [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md):
  fits are 1.2 to 1.35 times faster at every size tried, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) up to 3 times
  faster on wide paths.
- [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md):
  fits are 1.1 to 1.2 times faster on a few hundred to a few thousand
  rows, and predictions for new rows now use `nthreads` at small sizes
  too.

Small problems run on one thread whatever `nthreads` is, so asking for
more threads is never slower than asking for one.

On Windows,
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md),
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
and
[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
now give the same result for any number of threads there too: worker
threads take over the floating-point settings of the calling thread,
which the C library’s [`exp()`](https://rdrr.io/r/base/Log.html) and
`pow()` depend on in the last bit.

## roadrunner 0.0.0.9072

### `ferns()` — random ferns

[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
fits random ferns classifiers (Özuysal et al. 2010) in the
general-purpose form of Kursa (2014): random threshold and level-subset
tests, bootstrap samples, and smoothed log-ratio leaf scores on the
score scale of the rFerns package. Out-of-bag scores and errors are
computed during the fit, and
[`predict()`](https://rdrr.io/r/stats/predict.html) returns classes or
scores for new rows or out of bag. Numeric, integer, factor and ordered
predictors are used directly, with no encoding step. Ordered factors are
split by random level subsets, as rFerns does, or by thresholds on the
level order with `ordered = "threshold"`. A missing predictor value
fails every test, and thresholds are drawn from the observed values, so
missing data need no imputation; a missing class is an error. A fit with
a given seed is identical for any number of threads.

### `enet()` — elastic-net logistic regression

[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
fits the elastic-net penalised logistic regression path by coordinate
descent (Friedman, Hastie and Tibshirani 2010) with sequential strong
rules (Tibshirani et al. 2012) and chooses `lambda` by K-fold
cross-validation of the binomial deviance. It follows
`glmnet::cv.glmnet(family = "binomial")`: the same `lambda` sequence and
stopping rules, the same per-fold paths and CV curve, and the same
`lambda.min` and `lambda.1se`; given the same `foldid` and a tight
convergence threshold the two agree to about 1e-7 in predicted
probabilities. The full-data path and the folds are fitted in parallel,
and a fit is identical for any number of threads; with `seed = NULL` the
folds come from R’s random number stream, so
[`set.seed()`](https://rdrr.io/r/base/Random.html) reproduces a fit.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns
probabilities, log-odds or classes at `lambda.min` (the default),
`lambda.1se` or any `lambda`, and
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) methods come with it.
Matrix, data-frame and formula interfaces, observation weights, and the
package’s `na.action` and `encoding` handling.

### `cart()` — classification trees

[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
grows a single classification tree (CART; Breiman, Friedman, Olshen and
Stone 1984) with the rules of `rpart(method = "class")`: Gini splits
with the class frequencies as priors, the complexity parameter `cp`,
`minsplit`, `minbucket` and `maxdepth`. On complete data it grows the
same tree as rpart with the same controls, apart from rare exact ties
between equally good splits. Numeric, ordered and unordered factor
predictors are split natively (level subsets for factors). Missing
predictor values are imputed or the rows omitted (`na.action`);
surrogate splits are not implemented.
[`predict()`](https://rdrr.io/r/stats/predict.html) gives class
probabilities or classes, [`print()`](https://rdrr.io/r/base/print.html)
the tree and [`summary()`](https://rdrr.io/r/base/summary.html) the
split variables. The tree is identical for any number of threads, and a
fit takes a fraction of rpart’s time.

### `lda()` and `qda()` — discriminant analysis

[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
and
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
fit linear and quadratic discriminant analysis with plug-in estimates
(Venables and Ripley 2002), with x / y and formula interfaces and
[`predict()`](https://rdrr.io/r/stats/predict.html) returning posterior
probabilities or classes. Posteriors equal
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) /
[`MASS::qda()`](https://rdrr.io/pkg/MASS/man/qda.html) to about 1e-14
(1e-12 for nearly collinear predictors), with MASS’s outcomes on
constant, collinear and too-small inputs. The engine is plain C++
without BLAS, so fits and predictions are bitwise reproducible and do
not depend on `nthreads`, and they are several times faster than MASS at
n = 300 to 5000. The fit classes are `"lda_rr"` and `"qda_rr"`.

## roadrunner 0.0.0.9071

### `frf()` — random forests

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
grows random forests (Breiman 2001) with the interface and options of
the ranger package (Wright and Ziegler 2017) and of grf’s regression and
probability forests (Athey, Tibshirani and Wager 2019): classification,
regression, probability, quantile regression and survival forests;
extremely randomized trees and ranger’s other split rules; honest trees,
sample weights, clusters, little-bag variance estimates and parameter
tuning; impurity, corrected impurity and permutation importance;
class-wise sampling and ranger’s other options. Predictors may be
numeric, factor, ordered or character and may contain missing values,
which are learned at each split. A forest grown with a given seed is
identical for any number of threads.

It runs the engine of the frf package, included in the package, and a
fit is identical to `frf::frf()`’s for the same arguments. The forest
keeps frf’s and ranger’s interface (`num.threads`,
`na.action = "na.learn"`, ranger’s field names), so code written for
those packages only needs the package name changed.
[`predict()`](https://rdrr.io/r/stats/predict.html) covers all of frf’s
prediction types (class, probability, terminal nodes, per-tree
predictions, quantiles, standard errors, little-bag variance, local
linear correction);
[`importance()`](https://cetialphafive.github.io/roadrunner/reference/importance.md),
[`predictions()`](https://cetialphafive.github.io/roadrunner/reference/importance.md),
[`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md)
and [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) for
predictions come along.

grf’s other forest types come with it, each identical to frf’s:
[`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md),
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md),
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md),
[`multi_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/multi_regression_frf.md)
(several outcomes at once),
[`ll_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
(local linear forests, Friedberg et al. 2021) and
[`boosted_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/boosted_regression_frf.md)
(boosted forests, Ghosal and Hooker 2021), each with
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`print()`](https://rdrr.io/r/base/print.html) methods.
[`deforest()`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
removes trees from the multi-output and local linear forests.

The tools for looking inside a forest come from frf too, with identical
results: forest weights
([`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md));
single trees
([`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`get_leaf_node()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md),
[`getTerminalNodeIDs()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md));
split counts and grf’s split-count importance
([`split_frequencies()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md),
[`variable_importance()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md));
[`deforest()`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
and
[`merge_forests()`](https://cetialphafive.github.io/roadrunner/reference/merge_forests.md);
tree plots and Graphviz export
([`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a tree,
[`plot_treeinfo()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md),
[`export_graphviz()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md));
importance p-values by the methods of Janitza et al. and Altmann et
al. ([`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md));
and ranger’s
[`holdoutRF()`](https://cetialphafive.github.io/roadrunner/reference/holdoutRF.md),
[`csrf()`](https://cetialphafive.github.io/roadrunner/reference/csrf.md)
and
[`hshrink()`](https://cetialphafive.github.io/roadrunner/reference/hshrink.md).

### Licence

roadrunner is now licensed under GPL-3 (it was MIT). Some of the random
forest code derives from the ranger and grf packages, both GPL-3; we
thank their authors.

### Bug fixes

- [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  with `nthreads` other than 1 no longer crashes or drops bootstrap
  replicates. The threaded predictor scan read its basis matrices
  through the R API from worker threads, which corrupted R’s protect
  stack: fits failed with “R_Reprotect: only -6 protected items” or a
  segfault, and with `n.boot > 0` failed replicates were silently left
  out of `$boot$fits`. Results for a given seed are unchanged and
  identical for any `nthreads`.

## roadrunner 0.0.0.9063

### `meep()` — isotonic propensity calibration (on by default)

Cross-fitted binomial nuisances (the propensity score, and any
binary-outcome nuisance) are now post-processed through pooled isotonic
calibration (causal isotonic calibration; van der Laan, Carone, Luedtke
& van der Laan 2023). The calibration map is monotone, so it leaves the
learner’s ranking — and hence ROC/AUC — unchanged while putting the
probabilities on a properly calibrated scale, which improves the
finite-sample coverage of downstream DML / AIPW estimators. Controlled
by the new `calibrate` argument (`"isotonic"` default, `"none"` to
disable) with truncation via `calibrate_bounds`. The fitted calibrators
are stored and re-applied by
[`predict.meep()`](https://cetialphafive.github.io/roadrunner/reference/predict.meep.md)
on new data.

### Other recent `meep()` additions

- [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  is now a default learner for binomial nuisances; default learners are
  selected automatically per nuisance family.
- `extra.learners` adds optional external learners to the stack —
  `"forest"` (ranger) and `"BART"` (dbarts) — kept in `Suggests`, not
  dependencies.
- [`plot.meep()`](https://cetialphafive.github.io/roadrunner/reference/plot.meep.md)
  gives quick per-learner / stack diagnostics: ROC curves for binary
  nuisances, OOF R² and observed-vs-predicted for continuous ones.

## roadrunner 0.0.0.9059

### `bgam()` — component-wise P-spline gradient boosting

[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
fits a smooth, strictly additive model via component-wise functional
gradient boosting (Bühlmann & Yu 2003; Schmid & Hothorn 2008). At each
of `mstop` iterations the algorithm selects the single penalised
B-spline base-learner — one per predictor — that most reduces the
current loss, adds a shrinkage-scaled ridge update for that component
only, and repeats. The result is a smooth GAM with built-in variable
selection: predictors that are never selected retain a zero coefficient
vector and their selection frequency (`$selection_frequency`) serves as
a natural importance metric.
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
fills the smooth-additive-model-with-variable-selection gap in the
roadrunner lineup that neither
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
(piecewise-linear, interaction-capable) nor
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
(global kernel, no variable selection) covers natively. It scales as O(n
· p · K) per iteration and is particularly effective at n = 1000+, p
moderately large, smooth signal settings.

**Supported families:** `"gaussian"` (squared-error loss) and
`"binomial"` (logistic / binomial deviance, binary response).

**Key arguments:** `mstop` (boosting iterations), `nu` (shrinkage,
default `0.1`), `nknots` (interior knots per predictor, default `20`),
`degree` (B-spline degree, default `3`), `dpen` (penalty order, default
`2`), `df_target` (target effective df per base-learner, default `4`),
`unpenalized` (predictors entered as linear instead of spline),
`weights` (per-observation weights), `n.boot` (bagging replicates),
`autotune` (k-fold CV mstop selection, default `TRUE`).

**[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
integration:** `bgam` is an opt-in learner; activate via
`meep(X, y, treatment = D, learners = c("ares", "krls", "bgam"))`. Pass
extra arguments through `bgam_args = list(...)`. `bgam` is
family-agnostic: gaussian path for continuous nuisances, logistic path
for propensity scores. Hyperparameters frozen by `tune = "once"`:
`mstop`, `nu`, `nknots`, `degree`, `dpen`.

**Parity oracle:**
[`mboost::gamboost()`](https://rdrr.io/pkg/mboost/man/gamboost.html)
(Hofner et al. 2014). `mboost` is listed under `Suggests` and is never a
hard dependency; parity tests guard with
`skip_if_not_installed("mboost")`. Loss trajectories agree to
`cor > 0.99` at matched mstop and nu; eta-scale predictions agree to
`cor > 0.85` for gaussian and `cor > 0.80` for binomial (implementations
diverge on knot placement and lambda calibration — see test-spec for
rationale).

**Trimmed simulation** (`inst/sims/results/bgam-trimmed-0.0.0.9059.md`):
4-cell × 50-rep Gaussian DGP (`y = sin(2πx1) + 0.5·x2² + N(0, 0.5²)`)
shows bgam tracks ares within Monte Carlo SE on the small-n / high-p
cell where the additive smooth signal is best exploited, and both
learners reduce misspecified OLS RMSE by 30–60%. Full 16-cell × 200-rep
run (with heteroskedastic and binomial DGPs) is deferred to a follow-up.

#### Documentation

New man pages added: `bgam.Rd`, `predict.bgam.Rd`, `print.bgam.Rd`,
`summary.bgam.Rd`, `plot.bgam.Rd`.

A dedicated `vignettes/bgam.Rmd` is deferred; the plan is to add it
alongside the full simulation study in the follow-up release.

## roadrunner 0.0.0.9058

### `meep()` krls learner: curve-fitter defaults

[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
now invokes its `krls` learner with `vcov = FALSE` and
`derivative = FALSE` by default. The meep ensemble only consumes the
out-of-fold prediction matrix from each nuisance fit; the SE block
(coefficient + fitted-value covariance) and the marginal-effects block
(pointwise + average derivatives + variance of average derivatives) were
computed on every fold of every nuisance and then discarded.

Per-fit cost share at n = 1500 (v9057 single-fit profile): vcov block
~15% (skipped under vcov = FALSE) derivative block ~23% (skipped under
derivative = FALSE)

End-to-end measurement (`meep(learners = "krls", folds = 5)`, 12
threads, Friedman-1-like DGP with binary treatment):

n = 800 : 9.5s -\> 9.1s 1.04x (4% saved) n = 1500 : 53.6s -\> 51.7s
1.04x (4% saved)

OOF prediction matrices are bit-identical between the two paths
(`max|delta| == 0` on both `y_hat_oof` and `d_hat_oof`); the overall
meep speedup is modest because meep wall is autotune-dominated (per-cell
eig in the inner CV), but the saved work is real, the krls fits in
`fit$folds[[k]]$models$krls` are now `~2 * n^2 + n * p` doubles lighter,
and any downstream uncertainty quantification for DML / CF nuisance fits
should be derived from the residuals / OOF predictions rather than the
individual fit-level SEs.

Opt back in for vcov + derivative via `krls_args`:

``` R
meep(X, y, treatment = D, learners = "krls",
     krls_args = list(vcov = TRUE, derivative = TRUE))
```

The `ares` / `ols` / `logreg` learner specs are unchanged.

132 meep tests pass; lint clean.

## roadrunner 0.0.0.9057

### `krls()` single-fit: closed-form spectral vcov

The unweighted (`weights = NULL`) `krls(..., vcov = TRUE)` path now
computes coefficient and fitted-value covariances directly from the
eigen-decomposition that was already produced for the lambda search,
using the spectral identity `K = V diag(d) V^T`:

``` R
vcovmatc    = V diag(w)        V^T = tcrossprod(V scaled by sqrt(w))
vcovmatyhat = V diag(d^2 * w)  V^T = tcrossprod(V scaled by d sqrt(w))
```

where `w = sigma2 / (d + lambda)^2`. This replaces two R-level `O(n^3)`
dgemm calls (`V %*% (t(V) * w)` and `crossprod(K, vcovmatc %*% K)`) with
two `O(n^3 / 2)` dsyrk calls via `tcrossprod`; no K matrix is touched on
this path. Outputs match the v9056 formulation to within ~1e-15 (machine
epsilon) and are symmetric by construction.

Measurements (16-core MKL, Friedman-1, 12 threads,
`inst/sims/v0.26-krls-speed-baseline.R` cells, cumulative vs v9055):

| cell            | v9055  | v9057  | speedup |
|-----------------|--------|--------|---------|
| n=400 gcv       | 0.033s | 0.026s | 1.27x   |
| n=1500 gcv      | 0.403s | 0.353s | 1.14x   |
| n=1500 default  | 0.534s | 0.498s | 1.07x   |
| n=400 autotune  | 1.456s | 0.758s | 1.92x   |
| n=800 autotune  | 8.235s | 5.526s | 1.49x   |
| n=1500 autotune | 50.87s | 37.92s | 1.34x   |

Geometric-mean speedup across all 9 baseline cells: **+20.7%** vs v9055.

The weighted (`!is.null(weights)`) path retains the v9056 two-gemm
formulation because the spectral simplification assumes `V` diagonalises
the kernel used in the K-times-K reduction; in the weighted path `V`
diagonalises `K_w = D K D` (not `K`), and the residual `V^T D^-1 V`
terms do not collapse. The non-Gaussian / logistic / Nystrom paths are
unaffected.

`AUDIT-D` thread-determinism is preserved (`nthreads = 1` and
`nthreads = 4` produce bit-identical `K`, `coeffs`, `fitted`, `vcov.c`,
`vcov.fitted`, `avgderivatives`). 639 krls tests pass with
`ARES_FULL_TESTS = 1`; lint clean.

## roadrunner 0.0.0.9056

### `krls()` autotune: progressive sigma-grid pruning

`krls(..., autotune = TRUE)` now drops clearly-losing sigmas from the
inner cross-validation as soon as evidence accumulates. After
`prune_warmup` folds (default 2), any sigma whose mean held-out MSE
exceeds `prune_factor` x the running best (default 1.5) is removed from
the remaining fold evaluations, unless it sits within
`prune_keep_neighbors` grid positions of the running best (default 1,
prevents collateral damage near the minimum on flat MSE landscapes).

Measured on a 16-core MKL box (Friedman-1, `autotune.speed = "fast"`, 12
worker threads), comparing v0.0.0.9056 vs v0.0.0.9055 over the
`inst/sims/v0.26-krls-speed-baseline.R` grid:

| cell            | v9055  | v9056  | speedup |
|-----------------|--------|--------|---------|
| n=400 autotune  | 1.46s  | 0.80s  | 1.82x   |
| n=800 autotune  | 8.23s  | 5.50s  | 1.50x   |
| n=1500 autotune | 50.87s | 38.23s | 1.33x   |

Selected `sigma`, `lambda`, `coeffs`, and held-out RMSE are
bit-identical to v9055 on every cell tested. The pruning gate is
`use_inner_cpp`-only (Gaussian + ls + unweighted + no user bracket), so
the legacy serial fallback and non-Gaussian / weighted / logistic paths
are unchanged.

New options (all with safe defaults):

- `roadrunner.krls.autotune.prune_factor` (default `1.5`). Set to `Inf`
  to disable pruning entirely and recover v9055 behaviour byte-for-byte.
- `roadrunner.krls.autotune.prune_warmup` (default `2L`). Minimum folds
  populated before pruning may activate.
- `roadrunner.krls.autotune.prune_keep_neighbors` (default `1L`). Window
  around the running-best sigma that is protected from pruning.

`fit$autotune` gains `prune_factor`, `prune_warmup`,
`prune_keep_neighbors`, `prune_active`, `pruned_n`, and `prune_log` for
inspection.

### New: KRLS speed-tracking sim

`inst/sims/v0.26-krls-speed-baseline.R` patterned on the existing ares
baseline; cells: `(n, p) x setup`,
`setup in {default, gcv, autotune_fast}`. Captures wall, OOS RMSE, and a
fit digest as the byte-identity oracle.

## roadrunner 0.0.0.9055

### Tier A audit bug fixes (8 fixes)

This release closes eight bugs identified by the 2026-05-22 audit. Full
plan:
`docs/superpowers/audits/2026-05-22-package-audit/01-tier-A-fix-plan.md`.

- **BUG-014** (`ares`): `pmethod = "cv"` crashed with
  `"subscript out of bounds"` when a small fold’s forward pass collapsed
  to an intercept-only model (`M_full == 1`). The C++ engine populates
  `$path.subsets` / `$path.coefs` only when `M > 1`, so those lists were
  empty for the M=1 case. The CV loop now guards the index against list
  length and scores the intercept-only prediction directly from
  `$coefficients`, letting the fold contribute a valid size-1 MSE.
- **BUG-015** (`predict.ares`): when the fit carried `$factor_info` (or
  a `$terms`),
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) ran
  through [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)
  with the global `na.action` (default `na.omit`), silently dropping
  `newdata` rows that had `NA` in numeric columns. The returned vector
  was shorter than `nrow(newdata)`, violating the predict-length
  contract. Both branches now build the model frame with
  `na.action = na.pass` so NAs flow through to the downstream
  median-impute / NA-row-mask path.
- **BUG-016** (`krls`): `predict(weighted_krls_fit, type = "variance")`
  returned ~0 across all rows. The fit stashed `(V, dvals)` from the
  *weighted* kernel `K_w = D K D` (`D = diag(sqrt(w))`), but the
  predict-side helper built `K_star` from the *unweighted* kernel. The
  helper now column-scales `K_star` by `sqrt(w_tr)` before the
  quad-form, implementing
  `V[f*] = K**(unwt) - K* D (K_w + lam I)^-1 D K*'`.
- **BUG-017** (`krls`): `predict(bagged_krls_fit, newdata = NULL)`
  returned `$fitted` – the central fit – instead of the bag mean across
  replicates. The non-NULL branch already does the bagging, so the
  NULL-newdata fast-path was inconsistent with the predict-on-newdata
  behaviour. The fix routes bagged NULL-newdata calls through the
  non-NULL branch (with `newdata = object$X`).
- **BUG-018** (`meep`): `predict.meep(nuisance = "mu0" | "mu1")`
  returned all-NA for any weighted
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  fit. The arm-restricted refit inside `predict.meep` passed
  `object$weights` (length n) without slicing to the treatment-arm
  subset, so the base learner errored `length(weights) != length(y)`,
  the error was swallowed, and the prediction collapsed to NA. Weights
  are now sliced to the arm rows.
- **BUG-019** (`meep`): a factor or character outcome with three or more
  levels was silently coerced to integer codes and fit as a regression.
  Multi-class outcomes are out of scope;
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  now rejects them upfront with a clear message, mirroring the
  treatment-validation pattern.
- **BUG-020** (`logreg`): `null.deviance` disagreed with
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) for no-intercept
  formulas (`y ~ 0 + x`). The C++ engine always used the weighted mean
  of y as the null mu, but the canonical null model under no intercept
  is `eta = 0 -> mu = 0.5`. The engine now takes a `has_intercept` flag
  (R-side detected as `"(Intercept)" %in% colnames(X)` or
  `intercept = TRUE`), and uses `mu0 = 0.5` when false.
- **BUG-021** (`plda`): when `nfold > min(table(y))`, the stratified
  fold builder placed each class only into folds `1..length(class)`, so
  some folds received zero test observations and biased the CV error
  toward 0 (selecting the wrong lambda).
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  now rejects upfront with a clear message recommending the largest
  valid nfold.

## roadrunner 0.0.0.9054

### meep() — ols() and logreg() are now default learners

[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)’s
default `learners` is now `c("ares", "krls", "ols", "logreg")`
(previously `c("ares", "krls")`). The two linear learners are applied
*per nuisance by family*: `ols` is fitted only for gaussian (continuous)
nuisances and `logreg` only for binomial (binary) ones, while `ares` and
`krls` remain family-agnostic and apply everywhere.

- Because the Y-model and the D-model can differ in family,
  applicability is resolved per nuisance. A gaussian outcome with a
  binary treatment fits `ols` for `outcome`/`mu0`/`mu1` and `logreg` for
  `treatment`.
- A learner that does not apply to a nuisance is skipped cleanly: its
  OOF column stays all-`NA` (the ensemble already excludes all-`NA`
  columns) and it is *not* recorded as a fold failure.
- Narrowing `learners` to names that are all family-incompatible with a
  nuisance (for example `learners = "ols"` with a binary outcome) is now
  an error naming the nuisance, its family, and the cause.
- Custom list-learners are never family-filtered.

**This changes default
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
output**: the default OOF prediction matrices now carry `ols`/`logreg`
columns and the ensemble weights are recomputed over the larger learner
set.

## roadrunner 0.0.0.9053

### ols() and logreg() — unregularized linear fitters

Two new user-facing functions,
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md):
fast, low-dependency unregularized linear fitters with C++
(Rcpp/Armadillo) engines, classical and HC robust standard errors, and
the package’s standard base-R-style API.

- **`ols(x, y, weights, n.boot, varmod, ...)`** — ordinary and weighted
  least squares via a weighted economy-QR solve. Matrix and formula
  interfaces. Returns an S3 object of class `"ols"`. A rank-deficient
  design matrix is rejected with a clear error rather than silently
  dropping columns.
- **`logreg(x, y, weights, n.boot, ...)`** — binary logistic regression
  by iteratively reweighted least squares (Fisher scoring). Matrix and
  formula interfaces; accepts a 0/1 numeric, logical, or
  two-level-factor response. Returns an S3 object of class `"logreg"`.
  Non-convergence (the signature of quasi-complete separation) is
  reported with a warning.
- **Robust SEs** — classical and HC0–HC3 sandwich covariances; surfaced
  in [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) via a `robust`
  argument.
- **Bagging** — `n.boot > 0` refits on bootstrap-weight resamples;
  bagged [`predict()`](https://rdrr.io/r/stats/predict.html) returns the
  bag mean. Serial loop, deterministic across thread counts.
- **Prediction intervals** —
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  supports `varmod = "const" | "lm"` for heteroskedastic gaussian
  prediction intervals (shared
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  variance-model helper).
- **S3 methods** — `predict`, `print`, `summary`, `plot` for both
  classes.
- **[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  integration** — `"ols"` and `"logreg"` are opt-in
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  learners (`ols` = gaussian, `logreg` = binomial). The default
  `learners` stays `c("ares", "krls")`. Having no hyperparameters,
  `tune` is a no-op for them: every cross-fitting fold is a plain refit.

## roadrunner 0.0.0.9052

### plda() — Penalized Linear Discriminant Analysis

New user-facing function
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md):
penalized Fisher’s linear discriminant analysis (Witten & Tibshirani
2011) with L1 and fused-lasso penalties, multi-class support, built-in
CV autotune, and parallel CV fold execution.

- **`plda(x, y, K, lambda, penalty, autotune, ...)`** — matrix and
  formula interfaces. Returns an S3 object of class `"plda"` carrying
  the discriminant matrix, class means, within-class standard
  deviations, and (when `autotune = TRUE`) the full CV result.
- **Penalties** — `penalty = "L1"` (default) applies coordinate-wise
  soft thresholding; `penalty = "fused"` adds a fused-lasso difference
  penalty (Condat 2013 total-variation prox) controlled by `lambda2`.
- **Multi-class** — supports `G >= 2` classes; `K` discriminant vectors
  up to `G - 1`.
- **Autotune** — `autotune = TRUE` (default) cross-validates `lambda`
  and `K` over a log-spaced grid; parallel CV fold loop via TBB with the
  roadrunner determinism invariant (byte-identical results for any
  `nthreads`).
- **S3 methods** — `predict.plda` (class, posterior, projection),
  `print.plda`, `summary.plda`, `plot.plda` (2-D discriminant
  projection).

## roadrunner 0.0.0.9051

### meep() — Phase Q-DML: cross-fitted causal ensemble

New user-facing function
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
a pure-R orchestration layer over the package’s
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
(MARS) and
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
(Kernel Regularized Least Squares) fitters that produces honest,
cross-fitted (out-of-fold) nuisance estimates for Double Machine
Learning and causal-forest workflows.
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
does not estimate a treatment effect itself — it returns the
cross-fitted predictions and residuals, which are meant to be handed
downstream to
[`grf::causal_forest()`](https://rdrr.io/pkg/grf/man/causal_forest.html)
(via `Y.hat` / `W.hat`) or to a DML estimator.

- **`meep(X, y, treatment = NULL, ...)`** — a grf-style matrix/vector
  interface. Returns an S3 object of class `"meep"` carrying
  `y_hat_oof`, `d_hat_oof`, `mu0_hat_oof`/`mu1_hat_oof`, `y_resid`,
  `d_resid`, the `folds` vector, the per-nuisance OOF prediction
  matrices, the ensemble weights, and per learner-by-nuisance OOF
  performance.
- **Stacking ensemble** — `ensemble = "stack"` fits non-negative least
  squares on the honest OOF prediction matrix (leakage is already purged
  column-wise, so no second nesting layer is needed). `"average"` and
  `"best"` are cheaper fallbacks. The NNLS solver is hand-rolled
  (Lawson–Hanson active-set) — no new package dependencies.
- **`tune = c("once", "per_fold", "none")`** — `"once"` (default)
  autotunes each learner on the full data, freezes the hyperparameters,
  and refits per fold; `"per_fold"` autotunes inside every fold;
  `"none"` is the fast path that calls
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  /
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  with their own defaults and never invokes autotune.
- **Family auto-detection** — a binary outcome routes to
  `ares(family = "binomial")` + `krls(loss = "logistic")`; a binary
  treatment is modelled as a propensity score. Multi-valued treatments
  are rejected with a clear error.
- **Cluster-robust folds** — the `cluster` argument keeps whole clusters
  within a fold.
- **Graceful degradation** — a learner that errors on a fold is dropped
  for those rows, the ensemble weights are renormalized over the
  survivors per row, and the event is logged in `$fold_failures`.
- [`predict.meep()`](https://cetialphafive.github.io/roadrunner/reference/predict.meep.md),
  `print.meep()`, and `summary.meep()` (with an overlap diagnostic for
  binary treatments) S3 methods.
- `grf` added to `Suggests` for the gated integration test.

## roadrunner 0.0.0.9050

### krls() — Phase Q5: true logistic-loss IRLS path (B1)

Closes the biggest functional gap vs `lukesonnet/krls2`: real logistic
ridge regression in the kernel basis, optimised via IRLS on penalised
binomial deviance. Default `loss = "ls"` remains byte-identical to
v0.0.0.9049 (back-compat snapshot in `test-krls-ard-kernel.R` continues
to pass to ULP tolerance, and `loss = "ls"` fits are byte-equal to v9049
to `tolerance = 0`).

- **`loss = c("ls", "logistic")`** new argument on
  [`krls.default()`](https://cetialphafive.github.io/roadrunner/reference/krls.md).
  Default `"ls"` is the existing kernel ridge LS path. `"logistic"`
  optimises `minimise -2 sum(y log p + (1-y) log(1-p)) + lambda c' K c`
  where `p = plogis(K c)`, via a Cholesky-backed Newton step in
  coefficient space (option ii in the spec): each iter solves
  `(K W K + lambda I) c = K W z` with `W = p(1-p)` and working response
  `z = eta + (y - p) / W`. ~5-10 iters typical at default tolerance
  `1e-6`; cap 50. Step-halving (up to 5 per iter) on penalised-deviance
  increase. Numerical guards: W floored at `1e-8`, eta clipped to
  `[-30, 30]`, perfect-separation detection (`||c||_inf > 1e6` OR
  penalised dev `< 1e-10`) warns and returns the last finite iterate.

- **Compose rules.** `loss = "logistic"` requires binary y in `{0, 1}`.
  Combinations that don’t make sense (or are deferred) error early:

  - `+ approx = "nystrom"` — deferred (large-n use case).
  - `+ lambda.method = "gcv"` — Wahba 2-D extension; deferred.
  - `+ lambda.method = "mll"` — Laplace approx; deferred to Q9.
  - `+ varmod != "none"` — residual variance model is LS-specific.
  - `predict(type = "variance")` — Q6 will derive the IRLS-aware
    posterior variance; current Q5 errors.

  Composes fine with: `whichkernel = "linear"`/`"poly*"`,
  `ard = "cheap"`, `autotune = TRUE` (deviance scoring; force R fallback
  because the Gaussian-specialised C++ inner is LS-specific),
  `n.boot > 0` (bagged averaging on the LINK scale, sigmoid at end for
  Jensen), `lambda.method = "loo"` (closed-form CT-2008), and
  `lambda.method = "cv"` (fold-deviance scoring), `derivative = TRUE`
  (link-scale marginal effects by default), `weights` (case weights
  baked into IRLS `W = w * p(1-p)`).

- **CT-2008 closed-form LOO under logistic.** Cawley & Talbot 2008
  leave-one-out approximation, computed in coefficient space from a
  single `H = K (K W K + lambda I)^{-1} K` solve. The diagonal `H_diag`
  is stashed on the fit (one extra n x n solve per converged IRLS).
  `cv_loo_dev` replaces `Looe` under logistic.

- **Predict gains `type = "class"`** (hard 0/1 prediction). For logistic
  fits: `type = "link"` returns eta; `type = "response"` and
  `type = "prob"` return calibrated probabilities; `type = "class"`
  returns `as.integer(p > 0.5)`. For binary LS fits, `type = "class"`
  uses the existing plogis-on-LS shortcut.

- **Print / summary.** Logistic fits print a
  `"loss: logistic (IRLS, k iter, converged)"` line, use McFadden
  pseudo-R-squared in place of LS R-squared, and append a
  `"(link scale)"` suffix on the average marginal effects header.

### Internal

- New C++ exports: `krls_irls_logistic_cpp` (IRLS solver returning
  coeffs, eta, p, W, deviance, iter, converged, H_diag),
  `krls_logistic_loo_loss_cpp` (CT-2008 closed-form LOO deviance).
- New R helpers: `.krls_logistic_lambdasearch`,
  `.krls_logistic_fit_block`, `.krls_bag_logistic`.
- `.krls_autotune_scalar()` accepts `is_logistic = FALSE`; when TRUE,
  per-cell IRLS fits + deviance scoring replace the LS solve.
- `.krls_run_cheap_ard()` accepts `loss` and forwards through the pass-1
  isotropic fit so ARD under logistic works end-to-end.
- [`slim_krls()`](https://cetialphafive.github.io/roadrunner/reference/slim_krls.md)
  strips `eta_fitted` and `H_diag` along with the existing heavy
  intermediates. `slim_krls(keep_predict = FALSE)` retains `loss`,
  `deviance`, `converged`, `iter`, `cv_loo_dev` for the inspection-grade
  summary.
- `var.avgderivatives` under logistic is `NA` (full IRLS-aware
  derivation deferred to Q6) with a one-shot warning.

### Tests

- `test-krls-logistic.R` (~250 LoC, 13 tests): binary-y validation; IRLS
  convergence (\< 20 iter); glmnet deviance match
  (`skip_if_not_installed("glmnet")`); Brier improvement vs LS+plogis;
  CT-2008 LOO matches explicit refit (n = 20 toy, tol 5e-3); CV under
  logistic; autotune + logistic; bagging + logistic; predict type
  consistency; link-scale marginal effects; compose rejections (Nystrom,
  GCV, MLL, varmod); ARD cheap + logistic on sparse signal lifts AUC;
  back-compat — `loss = "ls"` is byte-identical to v9049 to
  `tolerance = 0`.

## roadrunner 0.0.0.9049

### krls() — Phase Q2: polynomial kernels + GP variance + MLL

Three bundled feature items implemented behind a single polymorphic C++
kernel dispatch. Gaussian default fits are byte-identical to
v0.0.0.9048; non-Gaussian kernels open up `K_ij = x_i' x_j` (linear) and
`K_ij = (x_i' x_j + poly_c)^d` for `d` in 1..4 (polynomial).

- **A1 — `whichkernel = c("gaussian", "linear", "poly1..4")` +
  `poly_c`.** Default `"gaussian"` is unchanged. `"linear"` is the
  inner-product kernel; `"poly1..4"` are inhomogeneous polynomial
  kernels with offset `poly_c` (default `1.0`). Non-Gaussian kernels are
  incompatible with `approx = "nystrom"`, `ard != "none"`, and vector
  `sigma` — all error at fit time with clear messages. Marginal effects
  are computed via a closed-form dgemm route (`D = d * H * X` with
  `H = (X X' + c)^(d-1)` for poly, constant per column for linear).
  `var.avgderivatives` is currently `NA` for non-Gaussian kernels (full
  derivation deferred to Phase Q6); a one-shot warning surfaces this at
  fit time. Autotune dispatches: Gaussian sweeps `sigma` (9-pt anchor,
  existing); poly sweeps `poly_c` (default
  `c(0, 0.25, 0.5, 1, 2, 4, 8)`); linear collapses to lambda-only
  (errors if user supplies `autotune.grid`). Non- Gaussian autotune runs
  through the R fallback at the scalar autotune helper rather than the
  Gaussian-specialised `krls_autotune_inner_cpp` — expect a 5-10x
  wall-clock regression vs Gaussian autotune at matching grid sizes;
  this is acceptable for Q2 scope. The fit list gains `$whichkernel`,
  `$kernel_type`, `$poly_c`.

- **A6 — `predict(..., type = "variance")`.** New `type` value returns
  the GP posterior variance `K** - K* (K + lambda I)^{-1} K*'` per row
  of `newdata` via the new `krls_posterior_var_cpp` helper. Closed-form
  computation in the eigen-basis of the fit’s kernel: reuses cached
  `dvals` + `V` (now stashed on the fit at v9049). New `unscale` arg
  (default `FALSE`): when `TRUE`, multiplies the returned variance by
  `var(y_train)` so it sits on the raw y scale. Incompatible with
  `approx = "nystrom"` (would require the m-length Phi spectrum —
  deferred). Bagged fits average per- replicate posterior variances.
  Matches a brute-force `Kss - diag(K* (K + lI)^{-1} K*')` reference to
  `tol = 1e-8` on n=50. FP-floored at 0.

- **A11 — `lambda.method = "mll"`.** Closed-form Type-II marginal
  log-likelihood as the lambda-selection objective. Pure-R loss
  `.krls_mll_loss(dvals, Vty, lambda, n)` reuses the same eigen- basis
  cache as LOO/GCV. Incompatible with `approx = "nystrom"`. Composes
  with autotune over sigma (Gaussian) and with non-Gaussian
  `whichkernel`. Sigma-by-MLL selection is deferred to Q8.

### Internal

- New C++ exports: `krls_posterior_var_cpp` (closed-form GP variance in
  eigen-basis). Existing kernel exports (`krls_kernel_cpp`,
  `krls_kernel_pred_cpp`, `krls_deriv_cpp`, `krls_avg_deriv_var_cpp`)
  gain optional `kernel_type` + `kernel_c` arguments with default
  `(0, 1.0)` (Gaussian, back-compat).
- New R helpers: `.krls_mll_loss()`, `.krls_predict_variance()`.
- `.krls_autotune_scalar()` accepts `kernel_type` + `poly_c`; when
  non-Gaussian, forces the R-side per-cell fallback (the
  Gaussian-specialised C++ inner is preserved untouched).
- [`slim_krls()`](https://cetialphafive.github.io/roadrunner/reference/slim_krls.md)
  strips the new `dvals` field along with the existing heavy
  intermediates. `slim_krls(keep_predict=FALSE)` retains `$whichkernel`,
  `$kernel_type`, `$poly_c` for the inspection-grade summary.
- [`predict.krls_rr()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  accepts new `type = "variance"` and `unscale` arguments; legacy fits
  (no `kernel_type`/`poly_c` field) default to Gaussian via fallback at
  predict time.

### Tests

- `test-krls-kernels-poly.R` (~150 LoC, 17 tests + 2 slow): linear
  kernel byte-equal vs hand-built `XX'`; poly2 byte-equal vs
  `(XX'+c)^2`; linear deriv constant per column; poly2 deriv matches
  finite difference to `tol = 1e-4`; validation gates; autotune poly_c
  sweep; bagging + linear; Gaussian back-compat seal.
- `test-krls-posterior-var.R` (~120 LoC, 8 tests + 1 slow): closed- form
  matches brute force to `tol = 1e-8`; training-point var =
  `1 - diag(H)`; monotonic increase with distance from training (1D
  toy); `unscale` arg; Nystrom errors; bagged averages; poly2 posterior
  var diagonal; FP floor at 0.
- `test-krls-mll.R` (~95 LoC, 6 tests + 1 slow): closed-form matches
  hand-computed grid argmin; MLL ≠ LOO chosen lambda on real data;
  Nystrom + MLL errors; composes with autotune; composes with poly2.

### krls() — Phase Q1 parity batch

Four small parity items, all R-side (no C++ changes), batched together
to avoid four trivial release cycles.

- **A3 — `Neffective` (effective df).** Fits now carry `$Neffective`,
  the trace of the smoother hat matrix `H = K (K + lambda I)^{-1}`.
  Computed in the eigen-basis as `sum(d / (d + lambda))`, where `d` are
  the kernel eigenvalues used for the solve. The Nystrom path uses the
  m-length `Phi' Phi` spectrum so the formula generalises to
  `sum(Sigma2 / (Sigma2 + lambda))`. `summary(fit)` prints an
  `"Effective df: <value>"` line near the existing `R^2` line.
  `Neffective -> 0` as `lambda -> Inf` and `-> n` (or the rank of `K`)
  as `lambda -> 0`.
- **A7 — `subset` on
  [`krls.default()`](https://cetialphafive.github.io/roadrunner/reference/krls.md).**
  The matrix / data-frame default method now accepts `subset = NULL` (a
  no-op, back-compatible) or a logical / integer vector selecting rows
  of `X`. `y` and `weights` are sliced in lockstep before any downstream
  processing. Mirrors the formula method’s `subset` semantics.
- **A8 — `predict(..., type = "prob")` for binary fits.**
  [`predict.krls_rr()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  gains a `type = c("response", "link", "prob")` argument. `"response"`
  (default) preserves the prior behaviour byte-for-byte. `"prob"` is
  valid only when the fit is binary (`y` has exactly two unique values,
  tracked on the fit via the new `$binary_y` field) and returns
  `plogis(yhat)`. The docstring is explicit: this is a calibration
  shortcut, **not** a true posterior probability; the underlying fit
  remains least-squares loss. `"link"` is a synonym for `"response"`
  reserved for the future logistic-loss extension.
- **A9 —
  [`slim_krls()`](https://cetialphafive.github.io/roadrunner/reference/slim_krls.md)
  /
  [`unslim_krls()`](https://cetialphafive.github.io/roadrunner/reference/unslim_krls.md).**
  New exported helpers for cheap serialisation.
  `slim_krls(fit, keep_predict = TRUE)` (default) strips the heavy `K`,
  `V`, `Vsq`, `Vty`, `vcov.c`, `vcov.fitted` intermediates while
  preserving everything
  [`predict()`](https://rdrr.io/r/stats/predict.html) needs; saved size
  typically drops by \>50% at `n >= 200`.
  `slim_krls(fit, keep_predict = FALSE)` strips further to an
  inspection-grade summary (`coeffs`, `R2`, `Looe`, marginal effects,
  sigma, lambda, `Neffective`);
  [`predict()`](https://rdrr.io/r/stats/predict.html) then errors with a
  clear message.
  [`unslim_krls()`](https://cetialphafive.github.io/roadrunner/reference/unslim_krls.md)
  is a no-op placeholder — refit
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  with the stored `$call` to rebuild the dropped fields.

## roadrunner 0.0.0.9047

### krls() — autotune unification + auto-ARD dispatch

- `autotune = TRUE` becomes a hands-free dispatcher. New argument
  `autotune.speed = c("balanced", "quality", "fast")` (default
  `"balanced"`) picks between the v0.0.0.9046 scalar sigma sweep and an
  ARD-dispatched path that routes through the cheap-tier ARD
  orchestrator:
  - `"fast"` keeps the v0.0.0.9046 scalar sigma grid behaviour
    byte-identically.
  - `"balanced"` (default) dispatches through cheap-tier ARD when
    `ncol(X) >= 20` or `ncol(X) >= nrow(X) / 10` (heuristic for high-p /
    sparse-signal regimes); otherwise scalar sigma only.
  - `"quality"` always dispatches through ARD and sweeps a 6-cell grid
    over `ard.alpha in {0.5, 1, 2}` x `ard.imp in {"avgderiv", "vsq"}`,
    picking the winner by inner K-fold CV.
- New argument `autotune.warmstart = TRUE` runs a cheap probe on a 15%
  subsample (capped at 200 rows) to test whether ARD dispatch
  outperforms the isotropic baseline; if the ARD probe does not improve
  held-out MSE by \>2%, the ARD branch is dropped. Skipped when
  `n < 200` or `autotune.speed = "fast"`.
- The prior hard rejection of `ard != "none" + autotune = TRUE` is
  lifted. When the user pins `ard = "cheap"` explicitly under
  `autotune = TRUE`, autotune routes through ARD regardless of
  `autotune.speed`.
- `print.krls_rr()` now reports the autotune dispatch decision +
  selected `(alpha, imp)` for ARD-dispatched fits, and the chosen sigma
  for scalar fits.
- `$autotune` output schema gains `$speed`, `$warmstart`,
  `$ard_dispatched`, `$ard_decision_rule`, `$winner_sigma`,
  `$winner_alpha`, `$winner_imp`. `$winner` is preserved on the ARD path
  as the back-compat sentinel `NA_real_`.

#### Behaviour change

> **Behaviour change at v0.0.0.9047:** `krls(autotune = TRUE)` now
> dispatches through cheap-tier ARD on high-p / sparse-signal data
> (`ncol(X) >= 20` or `ncol(X) >= nrow(X) / 10`) by default. To restore
> exact v0.0.0.9046 behaviour, pass `autotune.speed = "fast"`. On low-p
> dense data the default `"balanced"` mode is byte-identical to
> v0.0.0.9046.

#### Out of scope (P2c / P3 / P5)

- Gradient-based / marginal-likelihood ARD optimisation.
- HSIC pre-screen for high-p feature selection.
- Vector-sigma autotune sweep (requires C++ rewrite of
  `krls_autotune_inner_cpp`).
- Nystrom + autotune-ARD composition.
- Multi-objective tuning (R^2 + sparsity).
- `ssf_grid` beyond `c(1.0)`; multi-threaded ARD cell grid.

## roadrunner 0.0.0.9046

### krls() — automatic two-pass ARD selector (cheap tier)

- New argument `ard = "cheap"` enables a two-pass automatic ARD
  pipeline: pass 1 fits isotropic KRLS at the scale-aware sigma anchor;
  pass 2 refits with per-feature lengthscales derived from pass-1
  marginal- effect importances via
  `s_k = sigma_iso * (median(imp) / imp_k)^alpha`, clipped to
  `[sigma_iso / cap, sigma_iso * cap]`.
- New args `ard.alpha = 1.0` (mapping exponent), `ard.cap = 100`
  (symmetric multiplicative ceiling), `ard.imp = c("avgderiv", "vsq")`
  (importance source).
- Default `ard = "none"` is byte-identical to v0.0.0.9045.
- Composes with bagging (`n.boot`), CV (`lambda.method = "cv"`), GCV,
  weights, and varmod. Rejects autotune + ARD and Nystrom + ARD at fit
  time (same constraints as manual vector sigma in P2a).
- Compute cost: ~3-5x scalar isotropic. Pass 1 is a throwaway fit; its
  `varmod` / `binary` / `n.boot` are forced off, but `vcov` stays on
  because the engine couples it to `derivative = TRUE` (which we need
  for importance extraction). The pass-1 outputs are discarded after the
  per-feature importance vector is read off.
- Empirical lift: on grf::generate_causal_data aw3 with n_train=750,
  p=100 (sparse signal, mostly noise dimensions), test R^2 rises from
  0.13 (isotropic) to 0.33 (ard=‘cheap’), comparable to ranger (0.34) on
  the same data.

#### Out of scope (P2c / P3 / P5)

- Gradient-based / marginal-likelihood ARD optimisation.
- HSIC pre-screen for high-p feature selection.
- Autotune over per-feature sigma.
- Nystrom + ARD composition.

## roadrunner 0.0.0.9045

### krls() — per-feature Gaussian bandwidth (manual ARD)

- `krls(..., sigma = c(s1, ..., sp))` now accepts a length-`ncol(X)`
  vector of strictly positive lengthscales. Gaussian kernel becomes K_ij
  = exp(-sum_k (x_ik - x_jk)^2 / sigma_k).
- Scalar sigma path is byte-identical to v0.0.0.9044 fits (FP
  determinism preserved via constant-vector fast detection in kernel
  worker).
- Marginal effects, vcov of average effects, and predict() all scale
  per-feature by 2/sigma_k and 4/sigma_k^2 respectively.
- `autotune = TRUE` + vector sigma errors at fit time; auto-selection of
  ARD lengthscales deferred to Phase 2b/2c.
- `approx = "nystrom"` + vector sigma errors at fit time; ARD + Nystrom
  is P5 stretch goal.

#### Out of scope (P2b/P2c/P3)

- Cheap two-pass ARD selector.
- Gradient-based ARD optimisation.
- HSIC pre-screen.
- Autotune sweep over ARD vectors.

## roadrunner 0.0.0.9044

### krls() — GCV lambda selection

- `krls(..., lambda.method = "gcv")` selects the ridge penalty by
  minimising the closed-form generalised cross-validation criterion
  (Craven & Wahba 1979) on the existing eigendecomposition of `K`.
  Brings parity with `KRLS` v1.5-0+.
- Closed form: no extra kernel evaluation or refit; cost is one
  golden-section search over the same `[L, U]` bracket used by LOO.
- Denominator `(1 - trH/n)^2` is floored at `1e-8` to remain finite in
  the interpolation limit `lambda -> 0`.
- `lambda.method = "loo"` remains the default. `"loo"` and `"cv"` paths
  are byte-identical to v0.0.0.9043 on a fixed-seed problem.

#### Out of scope (Phase 2/3)

- ARD-kernel option (per-feature sigma).
- HSIC pre-screen for high-p feature selection.
- Autotune-dispatch routing through GCV (autotune still calls inner CV
  regardless of `lambda.method`).

## roadrunner 0.0.0.9043

### krls() speedup — Phase 2 (Nystrom low-rank approximation)

- New optional argument `approx = "nystrom"` enables the Nystrom
  low-rank approximation. Replaces O(n^3) eigendecomposition on the full
  kernel with O(m^3) + O(n m^2) where m = `nystrom_m` (default
  `ceiling(sqrt(n) * 3)`, e.g. n=2000 -\> m=135, n=5000 -\> m=213).
- Five new optional args: `approx`, `nystrom_m`, `landmarks`,
  `landmark_method`, `landmark_seed`, `nystrom_eps`.
- Default exact path is byte-identical to v0.0.0.9042 — opt-in only.
- New exported helper `get_landmarks(fit)` returns landmark coordinates
  (original or standardized X scale).
- Determinism: at fixed `landmark_seed` (+ `seed.cv` when autotune),
  Nystrom fits are byte-identical across `autotune.nthreads`.

#### Empirical wall-clock speedup (EMP-PHASE2, R=5 reps, paired seeds)

| n    | p   | approx  | autotune | wall (s) | speedup | paired RMSE delta (median) |
|------|-----|---------|----------|----------|---------|----------------------------|
| 2000 | 10  | exact   | FALSE    | 0.52     | 1.0x    | \-                         |
| 2000 | 10  | nystrom | FALSE    | 0.056    | 9.27x   | -0.02%                     |
| 5000 | 10  | exact   | FALSE    | 10.08    | 1.0x    | \-                         |
| 5000 | 10  | nystrom | FALSE    | 0.329    | 30.64x  | +4.81%                     |

Paired RMSE delta is the per-rep
`(RMSE_nystrom - RMSE_exact) / RMSE_exact` on identical (X, y) draws
(paired seed schedule keyed on `(n, rep)`); n=2000 range \[-3.4%,
+5.4%\], n=5000 range \[+4.0%, +8.9%\]. Both well within the +10% target
on the additive smooth DGP.

#### API compatibility

- Zero breaking changes.
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  without `approx` defaults to `"exact"` and behaves identically to
  v0.0.0.9042.
- `predict.krls_rr` auto-detects Nystrom fits via `fit$approx` and uses
  the cheap cross-kernel path.

#### Out of scope (Phase 3)

- Leverage-score landmark selection.
- Auto-engage Nystrom at large n.
- Sparse kernel truncation.
- Bagging + Nystrom integration.

## roadrunner 0.0.0.9042

### krls() speedup — Phase 1 (shared distance + parallel autotune)

- `krls(..., autotune = TRUE)` is now parallelised over the sigma grid
  via RcppParallel/TBB. The pairwise squared-distance matrix is computed
  once per CV fold and reused across every sigma candidate.
- New optional argument `autotune.nthreads` (default
  `getOption("roadrunner.nthreads", parallel::detectCores(logical=FALSE))`).
  Pass `autotune.nthreads = 1` for strictly sequential execution.
- Determinism contract preserved: fits are byte-identical across
  `autotune.nthreads` values at fixed seed and inputs (each worker
  writes to a unique slot in the output vectors, so no reduction is
  involved).

#### Empirical wall-clock speedup (REQ-001 minimal grid, R=5)

| n    | p   | nthreads | time  | speedup vs v0.0.0.9041 |
|------|-----|----------|-------|------------------------|
| 500  | 10  | 1        | (TBD) | 1.0x (sequential)      |
| 500  | 10  | 4        | (TBD) | (filled by Task 9)     |
| 1500 | 20  | 1        | (TBD) | 1.0x (sequential)      |
| 1500 | 20  | 4        | (TBD) | (filled by Task 9)     |

#### API compatibility

- Zero breaking changes. `krls(..., autotune = TRUE)` returns the same
  S3 object with the same fields. `autotune_info` gains `nthreads_used`
  and `sigma_grid_sorted` slots.
- `predict.krls_rr`, `summary.krls_rr`, `print.krls_rr` unchanged.

#### Out of scope (Phase 2)

- Nystrom approximation (`approx = "nystrom"`, `nystrom_m`,
  `landmarks`).
- Predict()-side speedups.
- Multi-response / sparse kernel paths.

## roadrunner 0.0.0.9041

### `krls()` — scale-aware sigma anchor refined to geomean_p (REQ-20260518-003)

The default sigma anchor formula in `.krls_sigma_anchor()` is updated
from the raw median heuristic (`median(d2)`, introduced in v0.0.0.9040)
to the *geomean_p* formula: `sqrt(median(d2) * p)` where `d2` are
pairwise squared Euclidean distances on the standardised training matrix
and `p = ncol(X)`.

**Why**: a 15-DGP head-to-head vs
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) at
`n=500, p=10` (iter-0, REQ-20260518-003) showed the v0.0.0.9040 median
anchor over-smoothed locally nonlinear signals, producing 8 losses and 0
ties in favour of KRLS. An anchor sweep over 6 candidate formulae
(iter-1) identified geomean_p as the clear winner (14/15 DGPs).
Verification with the patched anchor (iter-2) confirmed: **roadrunner
wins 12/15 DGPs, KRLS wins 0/15, 3 ties**.

**Delta table — iter-0 (median) vs iter-2 (geomean_p) mean MSE ratio (rr
/ KRLS)**:

| DGP              | iter-0 ratio | iter-2 ratio | delta  |
|------------------|--------------|--------------|--------|
| additive         | 1.327        | 0.896        | -0.431 |
| exp-decay        | 1.681        | 0.887        | -0.795 |
| friedman1        | 1.126        | 0.959        | -0.167 |
| friedman3        | 1.084        | 0.957        | -0.127 |
| interaction      | 1.471        | 0.895        | -0.576 |
| mixture          | 1.140        | 0.992 (tie)  | -0.148 |
| poly2            | 1.286        | 0.871        | -0.415 |
| tanh-interaction | 1.485        | 0.952        | -0.533 |
| friedman2        | 0.984 (tie)  | 0.936        | -0.049 |
| sin-sum          | 1.011 (tie)  | 0.982 (tie)  | -0.029 |
| linear           | 0.872        | 0.919        | +0.047 |
| sparse           | 0.865        | 0.917        | +0.052 |
| heterosked       | 0.859        | 0.920        | +0.062 |
| monotone         | 0.960        | 0.925        | -0.035 |
| noise            | 1.000 (tie)  | 1.000 (tie)  | 0.000  |

At `n=500, p=10` on standardised N(0,1) data the geomean_p anchor gives
`sigma ~ 13.5`, splitting the difference between the raw median (~18–19)
and KRLS’s fixed `sigma = p = 10`. The formula is still data-adaptive:
on non-standardised or non-unit-variance inputs it will differ sensibly
from both extremes.

This is a **one-line R change** (`R/krls.R`, `.krls_sigma_anchor()`);
the C++ engine and all other logic are unchanged. At a fixed
`(sigma, lambda)` fits remain byte-identical to all prior versions. To
restore the v0.0.0.9040 median anchor, pass
`sigma = stats::median(as.numeric(stats::dist(scale(X)))^2)`.

## roadrunner 0.0.0.9040

### `krls()` — four overfitting fixes (REQ-20260518-002)

Addresses overfitting confirmed by diagnostic sweeps in
REQ-20260518-001. All four changes are R-level only; the C++ engine is
unchanged, so at a fixed `(sigma, lambda)` fits remain byte-identical to
earlier versions.

Empirical improvement on signal DGPs (`n=500, p=10`, `tune=none`, `R=10`
replications; overfit ratio = `test_MSE / train_MSE`):

| DGP         | Before (pre-fix) | After (post-fix) | Improvement |
|-------------|------------------|------------------|-------------|
| additive    | 3.35             | 1.58             | 53%         |
| interaction | 4.38             | 2.10             | 52%         |
| sparse      | 2.61             | 1.26             | 52%         |
| linear      | 2.70             | 1.37             | 49%         |
| noise       | 1.06             | 1.04             | —           |

All improvement is attributable to Fix 1 (sigma default) and Fix 2
(lambda tolerance); Fixes 3 and 4 further stabilise autotune sigma
selection.

**Breaking defaults** (old values restorable by explicit arguments):

- **Default `sigma` changed** from `ncol(X)` to the median pairwise
  squared Euclidean distance on the standardised predictors (the ‘median
  heuristic’). At `n=500, p=10` the oracle sigma is ~20 and the median
  heuristic anchors near that neighbourhood; `sigma = ncol(X)` was 10
  (2x under-smoothed). Restore old behaviour with `sigma = ncol(X)`.

- **Default lambda tolerance changed** from `1e-3 * n` (n-dependent,
  coarse at moderate n) to `1e-6` (fixed, 6-digit precision). The LOO
  golden-section was empirically selecting lambda ~4x the argmin at
  `sigma=20, n=500` under the old tolerance. The L-bracket climb now
  uses multiplicative steps (x10 per step) instead of additive steps
  (0.05 per step) for scale-robustness. Restore old behaviour with
  `tol = 1e-3 * nrow(X)`.

- **Autotune sigma grid changed** from
  `ncol(X) * c(0.25, 0.5, 1, 2, 4, 8)` (6 points fixed at `d`) to
  `sigma_anchor * c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16, 32)` (9 points
  centred on the median heuristic anchor). Restore old behaviour with
  `autotune.grid = ncol(X) * c(0.25, 0.5, 1, 2, 4, 8)`.

- **Autotune CV stabilised**: default folds raised from 5 to 10; default
  cross-partition repeats raised from 1 to 2 (via the `ncross` argument,
  whose default changes from `1L` to `NULL`); sigma selection now
  applies the 1-SE rule (largest sigma within 1 SE of minimum CV-MSE,
  biasing toward wider kernels when evidence is weak). The `autotune`
  component of the fit gains new fields: `ncross`, `mse_per_fold`,
  `se_mse`, `cv.1se`, `sigma_1se`. Restore old fold count with
  `nfold = 5`; restore old repeat count with `ncross = 1`.

## roadrunner 0.0.0.9033

### New feature: `krls()` – Kernel Regularized Least Squares

- Adds
  [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
  a from-scratch implementation of the Hainmueller and Hazlett (2014)
  KRLS estimator under the roadrunner roof. The algorithm mirrors
  [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) exactly
  (standardisation, Gaussian kernel, eigen-basis closed-form solve,
  golden-section LOO lambda search, marginal effects, binary
  first-difference handling); at matched `(sigma, lambda)` fits agree
  with [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) to
  within floating-point precision (`< 1e-12` on coefficients, fitted
  values, pointwise and average marginal effects, and prediction SEs).
- Engine is C++ (`src/krls.cpp`) on top of `RcppArmadillo` (added to
  `LinkingTo` + `Imports`) and `RcppParallel`. The Gaussian kernel and
  the test-vs-train kernel are built in parallel with a TBB worker.
  Eigendecomposition is dispatched to LAPACK via `arma::eig_sym` with
  the divide-and-conquer driver. Marginal effects are computed via the
  identity `dy/dx_k = -(2/sigma)*(X_k*(K c) - K diag(c) X)_k`, which
  avoids the explicit `n x n` distance matrix and reduces the average-
  marginal-effect variance from `O(n^3)` to `O(n^2)` per variable via a
  row-sum trick.
- Measured speed-up over
  [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) on simulated
  benchmarks (`derivative = TRUE`, `vcov = TRUE`) at
  `nthreads = default`: `n=200 p=3` ~2x; `n=500 p=3` ~5-6x; `n=500 p=10`
  ~10x; `n=1000 p=3` ~6x; `n=1000 p=10` ~10x. Coefficient max-abs error
  vs [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) is
  `< 2e-13` on every cell.
- S3 class is `c("krls_rr", "krls")` so
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`print()`](https://rdrr.io/r/base/print.html), and
  [`summary()`](https://rdrr.io/r/base/summary.html) dispatch
  unambiguously to roadrunner methods even when `KRLS` is loaded in the
  same session. `inherits(fit, "krls")` is preserved for
  downstream-compat checks.
- Tests: `tests/testthat/test-krls.R` (parity vs
  [`KRLS::krls`](https://rdrr.io/pkg/KRLS/man/krls.html) for
  coefficients, fitted values, Looe, marginal effects, prediction SEs,
  binary first-differences; structural input-validation; predict
  recovers fitted values; sensible R^2). 11 tests, 28 assertions, all
  green.

## roadrunner 0.0.0.9032

### Bug fixes (statsclaw 2026-05-13 audit triage, BUG-008..BUG-013)

- **BUG-013 (usability, low)**:
  [`print.ares()`](https://cetialphafive.github.io/roadrunner/reference/print.ares.md)
  and
  [`summary.ares()`](https://cetialphafive.github.io/roadrunner/reference/summary.ares.md)
  used to be silent about bagging (`n.boot > 0`) and autotune state, so
  a bagged or autotuned fit printed identically to a plain fit. Fix: add
  one-line `Bagging: n.boot = N replicate(s)` and
  `Autotune: degree=D penalty=P nk=K fast.k=F warmstart=T/F` blocks to
  both printers when the corresponding components are present.
  `summary.ares` also carries `$boot` and `$autotune` through to its
  print method. Regression test:
  `tests/testthat/test-bug-013-print-bag-autotune.R`.

- **BUG-011 (correctness, medium)**:
  [`ares.formula()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  silently dropped `subset = ...` (it fell into `...` and went nowhere)
  and silently absorbed `offset(...)` terms as ordinary predictors. Both
  produced wrong fits with zero indication. Fix: (a) add explicit
  `subset` arg to `ares.formula` and pass it through to `model.frame`
  via the lm()-style
  [`match.call()`](https://rdrr.io/r/base/match.call.html) construction
  (so NSE inside model.frame doesn’t trip over the `subset` symbol
  resolving to the base R function); (b) detect
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms via
  `attr(terms, "offset")` before `model.frame` runs and
  [`stop()`](https://rdrr.io/r/base/stop.html) with an actionable
  message. Offset pass-through to the post-hoc GLM refit was punted to a
  later release (touches predict + bag + autotune compose paths).
  Regression test:
  `tests/testthat/test-bug-011-formula-subset-offset.R`.

- **BUG-008 (correctness, high)**:
  [`predict()`](https://rdrr.io/r/stats/predict.html) used to return
  finite WRONG values for newdata rows containing `NA` when training
  used `na.action = "omit"`. The pre-existing warning promised “the
  affected rows will return NA predictions” but the code never imposed
  `NA` – `NaN > 0` in the C++ hinge evaluates to `FALSE`, collapsing
  each affected hinge to 0 and yielding a deterministic but wrong
  prediction. Fix: detect NA rows in `xnew` before the C++ basis pass,
  zero-fill the NaN cells, and re-impose `NA` on those rows after the
  linear-predictor compute (including bag mean, bag SE, and the
  `interval = "pint"` matrix path). Regression test:
  `tests/testthat/test-bug-008-predict-na-rows.R`.

- **BUG-009 (correctness, high)**: bagged `predict(..., type = "link")`
  for non-gaussian families used to return `g(mean(g^{-1}(eta_b)))`,
  i.e. the link applied to the response-scale bag mean. By Jensen’s
  inequality this is not `mean(eta_b)`, and the simulator audit showed
  divergences of hundreds of log-odds units for binomial bags at
  moderate signal – making `type = "link"` numerically unreliable for
  any downstream use. Fix: collect per-replicate linear predictors
  `etas` and response-scale predictions `resps` separately;
  `type = "link"` returns `rowMeans(etas)`, `type = "response"` returns
  `rowMeans(resps)` (unchanged from the prior behaviour). Bag SE is
  computed on whichever scale was returned. Regression test:
  `tests/testthat/test-bug-009-bagged-link-jensen.R`.

- **BUG-012 (correctness, medium)**: formula-path fits with derived
  terms (`I(x^2)`, `poly(x, 2)`, `log(x + 10)`, `scale(x)`,
  `splines::bs(x)`, …) used to fit successfully but
  [`predict()`](https://rdrr.io/r/stats/predict.html) would fail with
  “newdata is missing columns: I(x^2)” because `predict.ares` looked for
  the *expanded* column name as a literal column of newdata, not
  re-evaluating the original `terms` object on newdata. Fix: when
  `object$terms` is non-null (formula path), use
  `model.matrix(delete.response(terms), newdata, xlev = object$xlevels)`
  to rebuild the design with derived terms re-evaluated. Falls back to
  the prior column-lookup path when no `terms` object is stored (matrix
  interface). `ares.formula` now also stashes `xlevels` on the fit.
  Regression test:
  `tests/testthat/test-bug-012-predict-derived-terms.R`.

- **BUG-010 (robustness, medium)**: sister to BUG-004. `NA` values in
  factor / character newdata columns used to fall through the OOV
  detector (which only handled non-NA character values), then
  `model.matrix(~ ., newdata)`’s default `na.action = na.omit` silently
  dropped those rows – `length(predict(fit, newdata))` was less than
  `nrow(newdata)`. Fix: detect NA in factor / character newdata columns
  up front; error with a clear message naming the column(s), mirroring
  BUG-004’s OOV path. Regression test:
  `tests/testthat/test-bug-010-predict-factor-na.R`.

## roadrunner 0.0.0.9031

### Performance

- Autotune now reuses the Householder R / Qty computed during the shared
  forward pass instead of recomputing them inside each
  `mars_backward_only_cpp` call. Saves the O(n\*M^2) initial Householder
  pass at every per-cell backward replay; the cached R / Qty are
  byte-identical to the recomputed values, so selected basis,
  coefficients, and GCV are unchanged. Measured speedup on the v0.26
  speed baseline (`inst/sims/v0.26-speed-baseline.R`, 24-cell grid x 5
  reps, nthreads=4): geometric-mean 1.23x across the grid; on the
  autotune cells specifically 1.05-1.15x (gaussian highdim p=20: 1.09x;
  gamma n=1000 p=10: 1.11x; binomial n=1500 p=20: 1.15x). Determinism
  invariant (`nthreads=1 == nthreads=N`) preserved. Internal C++ entries
  gain optional `compute_forward_qr` (mars_fit_cpp) and `R_in` /
  `Qty_in` (mars_backward_only_cpp) parameters; the public R API is
  unchanged.

## roadrunner 0.0.0.9030

### New features

- `plot(fit)` now produces a 4-panel diagnostic display in a 2x2 grid,
  modelled on
  [`stats::plot.lm()`](https://rdrr.io/r/stats/plot.lm.html): residuals
  vs fitted, normal Q-Q of standardized residuals, scale-location, and
  residuals vs leverage with Cook’s-distance contours. Panels 4 (Cook’s
  distance) and 6 (Cook’s vs leverage) are also available via `which`.
  For binomial / poisson / gamma fits, the residual-vs-fitted panel uses
  deviance residuals and the hat matrix uses canonical-link IRLS working
  weights. The training observation weights are now stored on the fitted
  object (`$weights`).

## roadrunner 0.0.0.9029

### Bug fixes

Triage of 2026-05-11 adversarial audit (`audit-2026-05-11/`):

- BUG-001 (high): bagged GLM refits for
  `family = "binomial" | "poisson" | "gamma"` now reuse the same
  bootstrap indices used to select the basis. The unseeded path used to
  redraw indices from the live RNG, so the post-hoc GLM coefficients
  were fitted on a different bootstrap sample than the basis.
- BUG-002: `predict(bagged_fit)` (with `newdata = NULL`) now returns the
  bag mean, matching `predict(bagged_fit, x_train)`. The training `x` is
  stored on the fit (`out$x`) to support this.
- BUG-003: `varmod = "lm"` prediction intervals now warn and floor at a
  meaningful lower bound (rather than `1e-12`) when extrapolation makes
  the predicted MAD non-positive. In-sample PIs are unchanged.
- BUG-004: [`predict()`](https://rdrr.io/r/stats/predict.html) errors
  loudly on out-of-vocabulary factor or character levels in `newdata`,
  instead of silently dropping the affected rows.
- BUG-005: `weights` must now be strictly positive. Zero-weight rows
  used to bias `GCV` downward and produce over-fitting; drop the rows
  from `x`/`y` instead.
- BUG-006: documented honestly that `varmod = "lm"` captures only
  yhat-dependent residual scale, not x-driven heteroscedasticity.
- BUG-007: `family = "poisson"` rejects `all(y == 0)` (degenerate GLM
  fit); all families reject constant `y` (only the intercept can be
  fit).

## roadrunner 0.0.0.9028

### Package

- Renamed from `ares` to `roadrunner`. The MARS fitter remains available
  as
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
  with the `"ares"` S3 class and methods unchanged. Update
  [`library(ares)`](https://rdrr.io/r/base/library.html) calls to
  [`library(roadrunner)`](https://cetialphafive.github.io/roadrunner/).

### `ares()`

- `family` accepts `"gaussian"` (default), `"binomial"`, `"poisson"`,
  and `"gamma"`. The forward + backward MARS pass runs on the numeric
  response; the selected basis is then refit with
  [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html) for
  non-gaussian families.
  [`predict()`](https://rdrr.io/r/stats/predict.html) gains
  `type = c("response", "link")`.
- `weights` argument for observation weights. Composes with CV pruning,
  autotune, and bagging.
- `pmethod = "cv"` (and the convenience trigger `nfold > 0`) performs
  K-fold cross-validated subset-size selection. Optional `ncross`
  repetitions, quantile-based stratification, and the 1-SE rule via
  `cv.1se = TRUE`.
- `autotune = TRUE` runs an inner-CV grid search over
  `(degree, penalty, nk, fast.k)`. `autotune.speed` chooses among
  `"balanced"` (default), `"quality"`, and `"fast"`. A 20 % subsample
  warm-start short-circuits the full grid when the best-per-degree gap
  is decisive.
- `n.boot > 0` fits row-bootstrap replicates of the central model.
  [`predict()`](https://rdrr.io/r/stats/predict.html) averages across
  replicates; `se.fit = TRUE` attaches the per-row bag standard
  deviation.
- `varmod = "const" | "lm"` (gaussian only) stores a residual variance
  model at fit time, enabling `predict(interval = "pint")` for
  approximate prediction intervals.
- `na.action = c("impute", "omit")` handles missing values in `x`.
  Default `"impute"` median-imputes numeric columns and stores the
  medians for reapplication at predict time.
- Factor and character columns in a data-frame `x` are expanded via
  `model.matrix` and replayed on new data.

### Engine

- Fits are parallel-deterministic: at a fixed `seed.cv`, results are
  byte-identical across thread counts.
- Default `auto.linpreds = TRUE` and `adjust.endspan = 2L` for
  `family = "binomial"` (matches `earth`’s binomial defaults). Other
  families keep the gaussian-conservative defaults.

### Compatibility

- Requires R (\>= 4.1.0).
- Depends only on `Rcpp` and `RcppParallel`. `earth`, `bench`, and
  `testthat` are Suggests only.
