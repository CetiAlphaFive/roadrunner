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
  A `folds` vector of length `n` is used as given (any labels).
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
  `.meep_nnls()` with tolerance `1e-10`, then divide `β` by its sum; if the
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
| `RespectsClusters cl f` | folds keep clusters together | `cluster` |
| `tunedOof` | settings chosen on all rows, then used in every fold | `tune = "once"` |
| `sanitize lim p` | `NA` beyond the limit | `abs_limit` |
| `residual y yhat` | `y - yhat` | `y_resid`, `d_resid` |
| `NonNeg`, `IsNNLS w Z y β`, `NNKKT` | the stacking problem, its solutions, its optimality conditions | `ensemble = "stack"`, `.meep_combine()` |
| `SuppIn`, `LSOn`, `LHStop tol w Z y P β`, `stepBack` | zero outside the passive set; least squares on it; the state in which the loop stops; the step back | `.meep_nnls()` |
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

Cross-fitting (`Crossfit.lean`), for any fold assignment and any learners with `Local`

| Theorem | Statement |
|---|---|
| `oof_honest` | **honesty of a column**: the out-of-fold prediction of row `i` does not change when the data of the rows of `i`'s fold (responses, predictors other than `i`'s own, weights, arm membership) are changed in any way; in particular it does not depend on `y i` |
| `oofMat_honest` | the same for every column of the matrix |
| `oof_honest_cluster` | with folds that keep clusters together, it does not depend on any row of `i`'s cluster |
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

Reported, not fixed (the two checks are marked `skip("known issue: ...")` in
the test file):

1. **The stacking weights depend on the units of the response.**
   `.meep_nnls()` compares the score with an absolute `tol = 1e-10`. For a
   response of small scale the loop stops early or never starts:
   `.meep_nnls(cbind(1:3, 1) * 1e-6, (1:3) * 1e-6)` returns `c(0, 0)`, the
   exact solution is `c(1, 0)` (`isNNLS_scale`), and `meep()` then uses equal
   weights. `lh_stop_gap` shows what the tolerance guarantees: an objective
   within `2 * tol * Σ β'` of the optimum, which is no guarantee when the
   objective itself is of order `1e-12`.
2. **A `folds` vector is not checked against `cluster`.** The documentation
   of `cluster` says each cluster lands in one fold; with a fold vector that
   splits clusters `meep()` cross-fits across them without a warning, and
   `oof_honest_cluster` does not apply.
3. Not a bug, by design: **normalising the weights can make the stack worse
   in sample than the best single learner** (`normalised_can_be_worse`), and
   the weights are **not invariant to adding a constant** to the response
   (`exF.shift`), because the least-squares problem has neither an intercept
   nor a sum-to-one constraint. The documentation claims neither property.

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
  `.meep_nnls()` (also with identical columns); the entering variable and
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
  passive block, and floating-point rounding (the passive test is `> tol`,
  not `> 0`).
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
