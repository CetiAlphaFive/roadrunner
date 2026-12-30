# `meep()` in Lean

A formal specification of what `meep()` (R/meep.R) does around its base
learners, in `RR/Meep/` (namespace `RR.Meep`): how folds are dealt, which
rows train the model that predicts a row, how the out-of-fold predictions of
the learners are combined (`ensemble = "stack"`, `"average"`, `"best"`), the
calibration of binomial nuisances, and the residuals returned. The base
learners themselves are specified in the other files of this project; here a
learner is **any** function from training rows and data to a prediction
function. The stacking problem is non-negative least squares, which is the
elastic net of `RR/Enet/` without a penalty and with lower limit zero, on the
least-squares objective of `RR/Ols/`; optimality conditions and uniqueness
are taken from there. Everything except the binomial deviance is stated over
an arbitrary linearly ordered field and runs on the rationals.

`meep()` is randomised only through the fold order and its learners. The
specification is deterministic given the shuffled order (`Folds.lean`) and
for learners that are functions of their training data (for a randomised
learner: given its draws; `meep()` passes the same `seed` to every fit).

## The method, as the code computes it

For every nuisance (outcome; treatment; the arm models `mu0`, `mu1`):

* **Folds.** With `folds = K`, `build_folds()` shuffles the rows and deals the
  labels `1..K` round-robin along the shuffled order; with `cluster`, it does
  that to the distinct clusters and every row gets the fold of its cluster.
  A `folds` vector of length `n` is used as given (any labels); given
  together with `cluster` it must be constant within every cluster
  (`RespectsClusters`), or `meep()` stops and names a cluster.
* **Cross-fitting.** For fold `k` and each learner: fit on the rows outside
  fold `k` (arm models: those of them in the arm), with their responses and
  case weights; predict the rows of fold `k`. With fewer than two training
  rows the fold's predictions are `NA`. A prediction larger in absolute value
  than `1e6 * max(1, max |response|)` becomes `NA`. This gives the
  out-of-fold matrix `Z` (`oof_matrix`), one column per learner.
* **Loss per learner** (`learner_cv_perf`): weighted mean squared error, or
  for a binomial nuisance the weighted mean deviance with probabilities
  clipped to `[1e-12, 1 - 1e-12]`.
* **Weights.** `"stack"`: minimise `Σ i, w i * (y i - Σ j, Z i j * β j)²` over
  `β ≥ 0` (no intercept; squared error also for binomial nuisances; rows with
  all learners present) by the Lawson-Hanson active-set loop of
  `.meep_nnls()` with the relative tolerance `1e-10` (a learner enters
  while its score exceeds `1e-10 * ‖z_j‖ * ‖y‖`; a coefficient counts as
  positive above `1e-10 * ‖y‖ / ‖z_j‖`), then divide `β` by its sum; if the
  sum is zero, equal weights. `"average"`: equal weights over the learners
  that predicted anything. `"best"`: weight one on the first learner with the
  smallest loss.
* **Ensemble prediction** of row `i`: `Σ j, Z i j * v j`, with the weights
  renormalised over the learners that have a prediction for the row and a
  positive weight.
* **Calibration** (binomial nuisances, on by default): the ensemble
  prediction `p` is replaced by `g(p)` truncated to `calibrate_bounds`, `g`
  the step function of the isotonic regression of the response on `p` over
  all rows.
* **Residuals**: `y_resid = y - y_hat_oof`, `d_resid = d - d_hat_oof`.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `dealFold K pos i`, `clusterFold K cpos cl i` | fold of row `i` (from zero): its position in the shuffled order, modulo `K`; with clusters, that of its cluster | `build_folds()` |
| `Learner ι D α P`, `Learner.Local` | a learner: training rows and data to a prediction function; "uses the data of its training rows only" | `spec$fit(X[tr, ], resp[tr], fam, weights[tr], hp)`, `spec$predict` |
| `trainRows f rows k` | eligible rows outside fold `k` | `tr <- which(fold_id != k)`, `intersect(tr, arm_rows)` |
| `oof`, `oofMat` | out-of-fold prediction of a row (`none` with fewer than two training rows); the matrix | the fold loop of `meep()`, `oof_matrix` |
| `RespectsClusters cl f` | folds keep clusters together | `cluster`; `.meep_check_fold_clusters()` for a fold vector |
| `RespectsClustersOn s cl g` | folds keep clusters together among the rows `s` | the rows a learner is given |
| `subFold K s cl cpos i` | inner fold of row `i` of `s` (from zero): the position of its cluster in the shuffled order of the clusters present in `s`, modulo `K` | `.rr_cluster_folds()` in `bgam(cluster = )`, `plda(cluster = )` and meep's `enet` adapter |
| `cvLearner Ls g x sel`, `SelLocal` | a learner that chooses its setting from its own inner validation predictions; the choice looks at the rows given only | `bgam()` choosing `mstop`, `plda()` `lambda` and `K`, `enet()` `lambda` |
| `recallL` | a learner that hands back the data of its training rows (for `oof_cluster_leak`) | |
| `tunedOof` | settings chosen on all rows, then used in every fold | `tune = "once"` |
| `sanitize lim p` | `NA` beyond the limit | `abs_limit` |
| `residual y yhat` | `y - yhat` | `y_resid`, `d_resid` |
| `NonNeg`, `IsNNLS w Z y β`, `NNKKT` | the stacking problem, its solutions, its optimality conditions | `ensemble = "stack"`, `.meep_combine()` |
| `SuppIn`, `LSOn`, `stepBack` | zero outside the passive set; least squares on it; the step back | `.meep_nnls()` |
| `nz2 w Z j`, `ny2 w y` | `‖z_j‖² = Σ i, w i * Z i j ^ 2`, `‖y‖² = Σ i, w i * y i ^ 2` | `nrm^2` (the diagonal of `crossprod(A)`), `nb^2` |
| `RelSmall tol w Z y β j` | the score of column `j` is at most `tol * ‖z_j‖ * ‖y‖` (written with squares, so over any ordered field) | `grad > tol_grad` fails |
| `RelPos tol w Z y β j` | the coefficient of column `j` is above `tol * ‖y‖ / ‖z_j‖` | `z > tol_coef` |
| `LHStopRel tol w Z y P β` | the state in which the loop stops: least squares on `P`, positive there, `RelSmall` elsewhere | the exit of the `while` loop |
| `LHStop tol w Z y P β` | the same with an absolute `tol` (what the code did before; kept to state what was wrong with it) | |
| `normalize`, `equalW`, `stackW A β` | divide by the sum; equal weights; the weights used | `wa / s`, the fallbacks of `.meep_combine()` |
| `used`, `applyW row v` | learners used for a row; the ensemble prediction with renormalised weights | `.meep_apply_weights()` |
| `averageW`, `IsBest perf j`, `bestW` | `"average"`; first learner with the smallest loss; all weight on it | `.meep_combine()`, `which.min` |
| `mse`, `clipP`, `devTerm`, `deviance` | the two losses | `.meep_loss()` |
| `IsIso y f`, `stepFun`, `clampB`, `calibrate` | an isotonic regression; the step function; truncation; the calibrated value | `.meep_isotonic_calibrator()`, `.meep_apply_calibrator()` |
| `meanL`, `originL`, `olsL` | three learners in closed form, to run the examples | test adapters; `ols()` |

## What is proved

Folds (`Folds.lean`)

| Theorem | Statement |
|---|---|
| `card_dealFold` | fold `k` has `n / K` rows, plus one if `k < n mod K` |
| `dealFold_balanced`, `dealFold_nonempty` | fold sizes differ by at most one; no fold is empty when `K ≤ n` |
| `clusterFold_respects`, `card_clusterFold` | with clusters every cluster lies in one fold, and the folds hold equally many clusters up to one (not rows) |

Cross-validation inside a learner (`Inner.lean`): the learner is given the rows `s` and splits them into inner folds

| Theorem | Statement |
|---|---|
| `subFold_respects` | dealing the clusters present among the rows `s` keeps every cluster of `s` in one inner fold |
| `subFold_card_clusters`, `card_subFold`, `subFold_nonempty` | the number dealt is the number of clusters present in `s`; inner fold `k` holds `m / K` of them, plus one if `k < m mod K`; with `K ≤ m` no inner fold is without a row |
| `inner_honest_cluster` | **inner honesty**: with inner folds that keep the clusters of `s` together, the inner validation prediction of a row of `s` does not depend on any row of its cluster |
| `nested_inner_honest`, `nested_subFold_honest` | nested cross-fitting: for the learner called for outer fold `k`, it depends neither on the rows of its own cluster nor on the rows of outer fold `k`; so for the folds the code deals |
| `inner_cluster_leak` | the condition is needed: with two rows of a cluster in different inner folds there is a `Local` learner whose inner validation prediction of one changes with the data of the other alone |
| `cvLearner_local`, `nested_oof_honest_cluster` | a learner that chooses its setting from its inner validation predictions (`SelLocal`) uses its training rows only, whatever its inner folds; so the outer out-of-fold prediction of the composed procedure is honest for clusters |
| `cluster_folds_respect`, `trainRows_cluster`, `lco_inner_honest`, `nested_lco_honest`, `loo_inner_leak` (`InnerKrls.lean`) | `krls()`'s inner validation: with the clusters as inner folds (`krls(cluster = )`, leave-cluster-out) the validation prediction of a row is made by the fit on the rows of other clusters and depends on no row of its cluster, nor on the outer fold; with the rows as inner folds (leave-one-out) there is a `Local` learner for which it changes with another row of the cluster alone |

Cross-fitting (`Crossfit.lean`), for any fold assignment and any learners with `Local`

| Theorem | Statement |
|---|---|
| `oof_honest` | **honesty of a column**: the out-of-fold prediction of row `i` does not change when the data of the rows of `i`'s fold (responses, predictors other than `i`'s own, weights, arm membership) are changed in any way; in particular it does not depend on `y i` |
| `oofMat_honest` | the same for every column of the matrix |
| `oof_honest_cluster` | with folds that keep clusters together, it does not depend on any row of `i`'s cluster |
| `respectsClusters_iff` | folds keep clusters together exactly when no row has a row of its own cluster among the training rows of its fold: what `meep()` checks for a fold vector given with `cluster` |
| `oof_cluster_leak` | the condition is needed: when two rows of a cluster are in different folds there is a `Local` learner whose out-of-fold prediction of one changes with the data of the other alone |
| `tunedOof_honest`, `tuned_not_honest` | with `tune = "once"` this holds only as far as the chosen settings do not change; an explicit example where a row's response reaches its own out-of-fold prediction through the settings |
| `oof_relabel`, `oof_rowEquiv`, `oof_equivariant` | fold labels do not matter; the order of the rows does not (for a learner that ignores it); a change of the data that a learner passes through to its predictions (units of the response) passes through to the matrix |
| `sanitize_eq` | the guard does nothing to a prediction within the limit |
| `slope_iff`, `slope_eq` | the least-squares slope of one residual on another is `Σ dres * yres / Σ dres²` |

Stacking (`Stack.lean`)

| Theorem | Statement |
|---|---|
| `isNNLS_iff_enet` | the problem is `RR.Enet.IsMin` with no penalty and limits `[0, ∞)` |
| `isNNLS_iff_kkt` | `β` is a solution exactly when `β ≥ 0`, every score `Σ i, w i * Z i j * residual i` is `≤ 0`, and it is zero where `β j > 0` |
| `nnls_fit_unique` | all solutions have the same fitted values, also when the weights are not unique (two learners that agree) |
| `nnls_gap`, `nnls_gap_tol` | any `β` is within `2 * (Σ β' j * score j - Σ β j * score j)` of any competitor `β'` |
| `lh_stop_gap`, `lh_stop_isNNLS` | the state in which the loop stops (least squares on the passive set, positive there, no score above `tol` elsewhere) is within `2 * tol * Σ β' j` of every `β' ≥ 0`; exact for `tol = 0` |
| `lh_stop_rel_gap`, `lh_stop_rel_gap_real`, `lh_stop_rel_isNNLS` | **the relative rule**: the state `LHStopRel` is within `2 * tol * ‖y‖ * Σ β' j * ‖z_j‖` of every `β' ≥ 0` (over any ordered field with bounds `c j ≥ ‖z_j‖`, `m ≥ ‖y‖`; over `ℝ` with the square roots); every term has the units of the objective; exact for `tol = 0` |
| `relSmall_unit`, `relPos_unit`, `lhStopRel_unit`, `lhStopRel_scale` | **units do not matter**: with column `j` multiplied by `a j > 0` and the response by `b > 0`, `β` passes each test exactly when `b / a j * β j` does for the new data, with the same `tol` and passive set; so the set of states in which the loop may stop is equivariant, and for a common factor (the case of `meep()`) it is the same set |
| `lh_enter_rel`, `wsum_mul_sq_le` | the two relative tests fit together: a column that fails `RelSmall` and enters has a coefficient that passes `RelPos` in the new least-squares solution (weighted Cauchy-Schwarz without square roots), so it is not thrown out again at once; false for an absolute tolerance |
| `lsOn_min`, `lh_enter_pos` | the variable that enters (positive score) lowers the objective strictly and gets a positive coefficient in the new least-squares solution |
| `stepBack_nonneg`, `stepBack_le` | the step back stays non-negative and does not raise the objective |
| `nnls_le_nonneg`, `nnls_le_single`, `nnls_mse_le` | **before normalisation** the stack has an in-sample out-of-fold squared error no larger than every single learner, and than every non-negative combination |
| `isNNLS_smul`, `isNNLS_scale`, `isNNLS_colPerm`, `wrss_sqrt` | scaling the response scales the solution; a common change of units of response and predictions changes nothing; the order of the learners does not matter; multiplying rows by `sqrt(weights)` is the weighted objective |
| `stackW_nonNeg`, `stackW_sum` | the weights used are non-negative and add up to one |
| `normalize_isNNLS`, `normalize_of_sum_one` | **after normalisation** the weights are the solution for the response divided by the sum of the raw weights; nothing changes when that sum is one |
| `wavg_mem`, `fit_mem`, `applyW_mem`, `applyW_full` | every ensemble prediction lies between the smallest and the largest base prediction used for the row (so probabilities stay in `[0, 1]`); with nothing missing it is `Σ j, Z i j * v j` |
| `isBest_unique`, `isBest_exists`, `bestW_sum` | the `"best"` learner exists and is determined by the tie rule |

Calibration (`Calibrate.lean`)

| Theorem | Statement |
|---|---|
| `isIso_unique` | the isotonic regression is unique |
| `stepFun_mono`, `calibrate_mono`, `clampB_mem` | the calibration map never reverses the order of two predictions, and its values lie within the bounds |
| `clipP_mem`, `devTerm_nonneg` | the clipped probability lies in `[eps, 1 - eps]`; the deviance is non-negative |

Worked examples (`Golden.lean`, generated by `golden/meep.py`; learners of `Simple.lean`, each proved `Local`)

| Example | Content |
|---|---|
| `exA` | nine rows, three folds, outcome and continuous treatment, learners `ols`, mean, least squares through the origin: the matrix is `oof` of the definitions (`oof_ols`, `oof_mean`, `oof_origin`); its first column is the least-squares fit on the training rows of each fold (`isOLS`, via `RR.Ols`); raw weights solve the problem (`isNNLS`; a weight at zero in both nuisances); normalised weights, predictions, residuals, losses, best learner; the residual-on-residual slope (`theta`); `honest` |
| `exW` | the same with case weights |
| `exB` | a hand-made matrix with case weights; `at_bound`: a learner at zero with a strictly negative score |
| `exC`, `normalised_can_be_worse` | a learner that predicts twice the response gets raw weight `1/2` and normalised weight `1`: the normalised stack has squared error `2`, the other learner alone `1` |
| `exD` | all raw weights zero: equal weights |
| `exE`, `stack_not_honest` | same out-of-fold matrix, response changed in one row: that row's stacked prediction changes |
| `exF` | adding a constant to the response and to every prediction changes the weights |
| `exG`, `exH`, `exI` | dealing folds; a row with a missing prediction; an isotonic regression (`isIso`) and calibrated values |
| `exJ` | a problem and the same in units a million times smaller, `tol = 1e-10`: the solution `(1, 0)` is a stopping state of the relative rule in both (`stop`, `s.stop`), the zero vector in neither (`zero_not_stop`); with the absolute rule the zero vector is a stopping state in the small units and not in the original ones (`absolute_depends_on_units`) |
| `exK` | six rows in three clusters: a fold vector that keeps them together (`good_respects`), one that does not (`bad_splits`), and the row that leaks (`bad_leak`) |
| `exL` | twelve rows in six clusters, two outer folds; the learner called for one outer fold is given seven rows of four clusters and deals them into two inner folds along the order R draws with seed 0 (`inner_eq`, `inner_respects`, `inner_counts`, `honest`); folds dealt over the seven rows split a cluster (`rowFold_splits`, `rowFold_leak`). `bgam()`, `plda()` and `.rr_cluster_folds()` must return these folds |

## What the theorems say about honesty

Each **column** of the out-of-fold matrix is honest (`oofMat_honest`): this
is what the documentation means by "leakage is already purged column-wise".
Three things are not covered by that, and the Lean states each:

* the **stacked combination** is fitted on all rows, including row `i`'s own
  response, so `y_hat_oof[i]` is not independent of `y[i]`
  (`stack_not_honest`); the same holds for `"best"` and for the calibration
  map. The dependence is through `L - 1` free numbers (one monotone function
  for calibration);
* with `tune = "once"` (the default) the settings are chosen on all rows
  (`tuned_not_honest`); the documentation says so;
* the guard `abs_limit` uses the largest absolute response of all rows, so it
  can turn a prediction into `NA` depending on a row's own response; only
  for predictions a million times larger than the response (`sanitize_eq`).

## Findings

Two faults were found while writing this specification; both are fixed, and
the checks that were skipped now run.

1. **The stacking weights depended on the units of the response** (fixed).
   `.meep_nnls()` compared the score with an absolute `tol = 1e-10`. For a
   response of small scale the loop stopped early or never started:
   `.meep_nnls(cbind(1:3, 1) * 1e-6, (1:3) * 1e-6)` returned `c(0, 0)`, the
   exact solution is `c(1, 0)` (`isNNLS_scale`), and `meep()` then used equal
   weights (`exJ.absolute_depends_on_units`). Both tolerances are now
   relative (`RelSmall`, `RelPos`). The set of stopping states is equivariant
   (`lhStopRel_unit`), the bound on the distance from the optimum is in the
   units of the objective (`lh_stop_rel_gap`), and the entering variable
   passes the test of a coefficient (`lh_enter_rel`). Tested: a factor that is
   a power of two multiplies the output of `.meep_nnls()` by `b / a` bit for
   bit and leaves the weights of `.meep_combine()` identical; any other
   factor to rounding; `meep()` with responses from `1e-12` to `1e9` times
   the original (`test-lean-meep.R`, `test-bug-055-meep-stack-units.R`).
   Results for data of order one: identical bit for bit on 18,077 of 18,077
   random problems without nearly identical columns; with two columns that
   differ by `1e-9` the weights are not determined and can come out
   differently, with fitted values equal to `1.4e-7` and an objective within
   `1e-10 * ‖y‖²`. Not scale-free and left alone: products of numbers below
   about `1e-154` underflow in `crossprod()`; the guard `abs_limit` has a
   floor of `1e6` in the units of the response.
2. **A `folds` vector was not checked against `cluster`** (fixed). The
   documentation of `cluster` says each cluster lands in one fold; with a
   fold vector that split clusters `meep()` cross-fitted across them without
   a warning, and `oof_honest_cluster` did not apply. `meep()` now checks
   `RespectsClusters` (`.meep_check_fold_clusters()`, `respectsClusters_iff`)
   and stops with the name of a split cluster; `oof_cluster_leak` shows the
   condition cannot be dropped. A fold vector that keeps clusters together
   is used as given, and `cluster` goes on to the tuning as before
   (`test-bug-056-meep-folds-cluster.R`).
2a. **The cross-validation inside `bgam`, `plda` and `enet` did not know the
   clusters** (fixed; left open by the previous item). Without
   `tune.control`, `bgam()` chooses `mstop`, `plda()` `lambda` and `K`, and
   `enet()` / `lasso` / `ridge` `lambda` by a cross-validation of their own,
   on the rows `meep()` gives them, and they drew its folds over the rows.
   The outer out-of-fold predictions were honest all the same
   (`nested_oof_honest_cluster`: a learner with inner cross-validation still
   uses its training rows only), but a row of a cluster trained the inner
   model that predicted another row of it (`inner_cluster_leak`,
   `exL.rowFold_leak`), so with dependent rows the inner loss was too low and
   the choice went to the most flexible setting. Now `meep()` passes the
   clusters of the rows of every fit (`.meep_inner_cluster()`: the folds,
   `tune = "once"` on all rows, the final and `predict()` fits); `bgam()` and
   `plda()` have a `cluster` argument and deal whole clusters into their
   folds with `.rr_cluster_folds()`, which calls `build_folds()` on the
   clusters present (`subFold`); `enet()` gets a `foldid` built the same way.
   Then `subFold_respects`, `card_subFold` and `nested_inner_honest` hold:
   the inner validation prediction of a row depends neither on its own
   cluster nor on the outer fold (`test-bug-057-meep-inner-cluster.R`, golden
   `exL`). `rr_tune()` is untouched. Not modelled: the inner folds are not
   stratified by class with clusters (`plda()` stops when a fold holds every
   row of a class); with fewer clusters than `nfold` every cluster is a fold.
   Other learners, checked and left alone. **`krls`, closed in the same
   version**: every `krls()` fit chose its `lambda` by leave-one-row-out (the
   default `lambda.method = "loo"`), also inside `meep()` and inside the
   trials of `rr_tune()`, which gave the clusters only to the search for the
   kernel width (`loo_inner_leak` in `InnerKrls.lean`: the rows as inner
   folds split every cluster). `krls()` now has `cluster` and leaves whole
   clusters out, by a closed form proved in `RR/Krls/Block.lean`
   (`lco_honest`); `meep()` passes the clusters of the rows of every fit and
   `rr_tune()` does the same for the fits it makes (`lco_inner_honest`,
   `nested_lco_honest`; `test-bug-059-krls-cluster.R`). Left as it was: a
   binomial nuisance, for which `krls` uses the logistic loss and chooses
   `lambda` by a leave-one-out deviance over the rows (the user can set
   `lambda.method = "cv"` in `krls_args`, whose folds then keep clusters
   whole); and `lambda.method = "gcv"` or `"mll"`, which leave no rows out.
   `ares` prunes by GCV (no resampling); its
   `pmethod = "cv"` has row-level folds and no fold or cluster argument, and
   runs only when the user asks for it in `ares_args`. `frf` draws its bootstrap samples (and
   honesty halves) over the rows, which choose nothing in `meep()`, and its
   `clusters` argument is for regression forests only; `boosted_trees`
   validates only on an `eval_set` the user supplies; `bart`, `ols`, `logreg`
   and `tabpfn` do not resample for a choice. Also left alone: with
   `tune = "per_fold"` and no `tune.control`, the final and `predict()` fits
   of `bgam` run `mstop_max` steps while its fold fits cross-validate `mstop`.
3. Not a bug, by design: **normalising the weights can make the stack worse
   in sample than the best single learner** (`normalised_can_be_worse`), and
   the weights are **not invariant to adding a constant** to the response
   (`exF.shift`), because the least-squares problem has neither an intercept
   nor a sum-to-one constraint. `?meep` (section *What is honest, and the
   stacking weights*) now says both, and what honesty does not cover.

## What is not proved, only tested

Lean does not read the R code. The link is `tests/testthat/test-lean-meep.R`:

* `meep()` with a fold vector, `tune = "none"` and three deterministic
  adapters (the package's `ols()`, a mean, a regression through the origin)
  must reproduce `exA` and `exW`: out-of-fold matrices, weights, ensemble
  predictions, residuals, losses, `"best"` and `"average"`; the built-in
  `"ols"` learner gives the first column. `.meep_nnls()`, `.meep_combine()`,
  `.meep_apply_weights()` and the calibrator functions reproduce `exB`-`exI`.
* R copies of `trainRows`, `oof`, `oofMat`, `dealFold`, `clusterFold`,
  `NNKKT`, `LHStop`, `stackW`, `equalW`, `applyW`, `IsBest`, `mse`,
  `deviance`, `stepFun`, `calibrate`, `sanitize` agree with the code on
  random data with ties, case weights, arbitrary fold labels, arm models,
  missing predictions and learners without any prediction;
  `build_folds()` is `dealFold` / `clusterFold` of the order that
  `sample.int()` draws.
* Numerically: honesty of every column (responses, weights and predictors of
  a fold changed), with clusters; that the stacked prediction does move; row
  order, fold labels, units; the optimality conditions, `LHStop`, the gap
  bounds and uniqueness of the fitted values at the output of
  `.meep_nnls()` (also with identical columns); `LHStopRel`, `RelPos` and
  `lh_stop_rel_gap_real` at its output for problems in units from `1e-9` to
  `1e9`, with a column of zeros, and with per-column factors; exact
  equivariance for powers of two; the check of a fold vector against
  clusters against `RespectsClusters` on random folds; the entering variable and
  the step back; the stack against every single learner; convexity of the
  ensemble prediction; integer weights against repeated rows; the
  calibration map is monotone and within bounds, and `isoreg`'s fit is no
  worse than random non-decreasing vectors.

## Out of scope

* The base learners (their own files), `tune.control` and the tuning
  searches, `tune = "per_fold"` (honest by `oof_honest` when the tuner uses
  the training rows only; not tested here), hyperparameter freezing.
* How the shuffled order is drawn; that the Lawson-Hanson loop terminates,
  its iteration cap, the ridge and pseudo-inverse fallback for a singular
  passive block (it works on the system scaled to unit diagonal, so it does
  not depend on units either; tested, not proved), and floating-point
  rounding.
* The pool-adjacent-violators algorithm of `isoreg` (only what it must
  return, `IsIso`), ties among the predictions in the calibration, the rule
  that calibration needs ten rows and both classes.
* The fallback of `"best"` for rows its learner did not predict, warnings,
  `fold_failures`, learners skipped for a family, the equal-weight fallbacks
  when stacking fails or fewer than two rows are complete.
* Family detection, the recoding of a binary response, factor encoding,
  missing values in `X`, `nuisances`, `final_fit`, `predict.meep()` (refits
  on all rows and applies the same weights and calibrator), printing and
  plotting, external learners, threads.
* The statistical theory of double machine learning: Neyman orthogonality,
  rates, the partialling-out estimator beyond the algebra of `slope_eq`.
* Lean's `x / 0` is `0`; `normalize` is used only when the sum is positive
  (`stackW`), and `mse` needs a positive total weight.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/meep.py    # regenerates RR/Meep/Golden.lean and tests/testthat/data/lean-meep-golden.R
```
