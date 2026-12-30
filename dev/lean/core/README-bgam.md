# `bgam()` in Lean

A formal specification of what `bgam()` computes (component-wise gradient
boosting with one penalised B-spline base-learner per predictor, gaussian and
binomial) and proofs of the mathematics the code relies on, in `RR/Bgam/`
(namespace `RR.Bgam`). The basis, the penalty and the boosting step are stated
over any linearly ordered field, so they hold for the real numbers and the
definitions can be run exactly on the rationals. The binomial loss uses the
real numbers.

## The algorithm, as the code runs it

1. **Knots.** For a predictor with range `[lo, hi]`: `degree + 1` copies of
   `lo`, `nknots` evenly spaced interior knots, `degree + 1` copies of `hi`
   (a clamped knot vector). The base-learner has `K = nknots + degree + 1`
   columns.
2. **Design matrix.** Row `i` holds the `K` B-splines at `x i`, by the
   Cox-de Boor recursion started from the knot span of `x i` (for `x i = hi`:
   the last span that is not empty); a term with a zero knot distance is
   dropped. The base-learners are not centred and there is no separate
   intercept column: every row sums to one. Outside `[lo, hi]` the row is the
   row at the nearest end plus the distance times `± degree / (knot distance)`
   in the two outermost columns, so a component goes on as a straight line.
3. **Penalty.** `P = D'D`, where `D` takes the coefficients of a spline to the
   coefficients of its `dpen`-th derivative (differences of neighbours, each
   divided by the knot distance it spans over the current degree), on knots
   rescaled so that the interior knots are one unit apart. This is *not* the
   plain difference penalty: with repeated boundary knots the plain one would
   shrink a straight line.
4. **lambda.** With `lambda_method = "fixed"` it is given. Otherwise `lambda_j`
   is found by `uniroot()` on `[1e-6, 1e8]` so that the trace of the smoother
   matrix `B (B'B + lambda P)⁻¹ B'` equals `df_target`. The trace is that of
   the *unweighted* matrix also when the fit has weights, and is evaluated as
   `Σ mu / (mu + lambda (1 - mu))` from a joint diagonalisation of `B'B` and
   `P`.
5. **Start.** `F = F0`: the (weighted) mean of `y` for gaussian, the logit of
   the (weighted) mean, clamped to `[0.001, 0.999]`, for binomial; 0 without
   intercept. Weights are rescaled to mean one.
6. **A step.** Pseudo-residuals `u = y - F` (gaussian) or
   `u = 4 (y - 1 / (1 + exp(-F)))` (binomial; `y` is coded 0/1 and `F` is the
   log-odds, not half of it as in mboost). Every base-learner is fitted to
   `u`: `β_j = (B_j' W B_j + lambda_j P_j)⁻¹ B_j' W u`, `W` the observation
   weights only. The one with the largest `2 β'r - β'Gβ` (`r = B'Wu`,
   `G = B'WB`) is kept, the lowest index on equal values, and
   `coefficients_j += nu * β_j`, `F += nu * B_j β_j`.
7. **Linear base-learners** (near-constant predictors and `unpenalized`): one
   column, the predictor minus its unweighted training mean, penalty zero.
8. **Prediction.** `F0 + Σ_j B_j(x_j) coefficients_j`; `1 / (1 + exp(-F))` on
   the response scale for binomial.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `wl`, `wr`, `bsp t s d j x` | the two weights and the Cox-de Boor recursion started from span `s` | the loop over `d` in `bgam_bspline_basis_cpp()` |
| `spanIdx t nk x` | the knot span of a point | `std::upper_bound(...) - 1`, `last_span` |
| `clampX`, `extra`, `basis t nk deg x j` | the point moved into the knots; the linear continuation; entry `j` of the row for `x` | `bgam_bspline_basis_cpp()`, `$base_learners[[j]]$B_train` |
| `knots lo hi nknots deg`, `Clamped t nk deg` | the knot vector; the properties of it that are used | `full_knots` in `bgam.default()`, `$base_learners[[j]]$knots` |
| `gsum`, `greville t d j` | the mean of the `d` inner knots of B-spline `j` | |
| `rescale`, `dstep`, `dop τ deg l v`, `pen`, `penMat`, `penMatrix` | rescaled knots; `l` rounds of scaled differences; `Σ (D b)²`; the entries of `P` | `bgam_knot_penalty_cpp()` |
| `design t nk deg K x` | the design matrix of a spline base-learner | `B_list[[j]]` |
| `quad`, `pobj`, `NormalP`, `blCoef` | `b'Mb`; the penalised weighted least-squares objective; its normal equations; `Ai (B'Wu)` | the Cholesky solve in `BgamScan` |
| `gain w B u β` | `2 β'r - β'Gβ` | `gain` in `BgamScan` |
| `IsBest g j`, `select g` | largest gain, lowest index on ties; the scan as a fold | `BgamScan::consider()` |
| `State`, `State.init`, `State.step`, `State.run`, `predict` | fitted values and accumulated coefficients; the update; the model | the update in `bgam_boost_core()`; `bgam_predict_cpp()` |
| `binResid y F` | `4 (y - sigmoid F)` | the binomial pseudo-residuals |
| `dfPencil mu lam` | `Σ mu / (mu + lam (1 - mu))` | `df_fn` in `.bgam_lambda_from_df()`, `bgam_pencil_cpp()` |

`RR.Ols.gram`, `xty`, `fit`, `wrss` (for `B'WB`, `B'Wu`, `B β`, `Σ w (u - Bβ)²`),
`RR.Krls.PSD`, `RR.Boost.logLoss`, `logLoss_upper`, `firstBest` and
`RR.Enet.sigmoid` are reused from the earlier learners.

## What is proved

The B-spline basis (`Bspline.lean`, `Basis.lean`); every statement is for
every degree

| Theorem | Statement |
|---|---|
| `bsp_of_lt`, `bsp_of_gt` | a row has at most `d + 1` nonzero entries, in columns `s - d .. s` (the banded storage of the engine) |
| `bsp_nonneg` | entries are `≥ 0` for a point in its span |
| `bsp_sum_succ` | de Boor's recurrence: a spline of degree `d + 1` is the spline of degree `d` with mixed coefficients |
| `bsp_sum` | **partition of unity**: the entries of a row sum to one |
| `bsp_greville`, `greville_diff` | with the Greville abscissae as coefficients the spline is `x` |
| `spanIdx_spec`, `Clamped.span` | the span the code picks contains the point, is not empty, and all its basis functions are columns of the matrix |
| `basis_sum`, `basis_nonneg`, `basis_le_one` | rows of the design matrix sum to one for every `x`, also outside the range; inside, entries are in `[0, 1]` |
| `basis_greville`, `line_basis` | the coefficients `a + b * greville` give the component `a + b x` for every `x`, inside the range or not |
| `basis_below`, `basis_above` | outside the range a row is the row at the boundary plus the distance times a fixed slope vector: components are continuous at the boundary and straight beyond it |
| `bsp_affine`, `basis_affine`, `knots_affine`, `basis_knots_affine` | replacing a predictor by `a x + b`, `a > 0`, leaves its design matrix unchanged |
| `knots_clamped`, `knots_mono`, `knots_zero`, `knots_last`, `knots_span_pos` | the knot vector of `bgam.default()` has the properties used (`lo < hi`, `degree ≥ 1`); the "too many tied knots" error cannot occur for it |

The penalty (`Penalty.lean`)

| Theorem | Statement |
|---|---|
| `dop_add`, `dop_smul`, `dop_sum`, `dop_congr`, `dop_expand` | `D` is linear and entry `i` of `D b` uses `b i .. b (i + l)` only |
| `pen_eq_quad`, `penMat_mulVec`, `penMat_symm`, `pen_nonneg`, `penMatrix_psd` (in `Fit.lean`) | `Σ (D b)² = b'Pb`; `P` is symmetric positive semidefinite |
| `dop_const` | constants are not penalised (`dpen ≥ 1`) |
| `dop_greville`, `dop_greville_zero`, `dop_line` | one round of differences of the Greville abscissae is constant one, so two or more rounds annihilate the coefficients of a straight line |
| `dop_knots_line`, `pen_line`, `penMat_line` | for the knots and penalty of `bgam()` and `dpen ≥ 2`: `P β = 0` and `β'Pβ = 0` for the coefficients `β` of `a + b x` |
| `rescale_affine`, `greville_affine` | the penalty does not depend on the units of the predictor |

The base-learner fit and the boosting step (`Fit.lean`)

| Theorem | Statement |
|---|---|
| `normalP_blCoef`, `normalP_unique` | `Ai (B'Wu)` solves `(B'WB + lam P) β = B'Wu` and is the only solution |
| `pobj_gap`, `pobj_isMin` | at that `β` every other vector is worse by exactly `Σ w (B d)² + lam d'Pd`; so the fit minimises the penalised weighted least squares (`w ≥ 0`, `lam ≥ 0`) |
| `gain_eq`, `gain_normal`, `gain_nonneg`, `gain_le` | **the gain is the drop of the weighted residual sum of squares** under the unshrunk fit, so the scan keeps the base-learner with the smallest residual sum of squares; at the fit it is `β'Gβ + 2 lam β'Pβ`, between 0 and `Σ w u²` |
| `wrss_step`, `step_drop`, `sqLoss_step` | **exact change of the gaussian training loss** under `F += nu * B β`: it falls by `nu (2 - nu) β'Gβ + 2 nu lam β'Pβ` |
| `step_drop_nonneg` | so the weighted squared-error loss never increases for `0 ≤ nu ≤ 2` (the code allows `0 < nu ≤ 1`) |
| `select_isBest`, `IsBest.unique`, `isBest_scale` | the scan returns the largest gain and, among equal gains, the lowest index |
| `step_acc_self`, `step_acc_of_ne`, `step_fitted`, `run_fitted`, `init_fitted`, `run_acc_of_not_mem` | a step changes the coefficients of the chosen base-learner only, by `nu * β`; after any number of steps the fitted values the loop carries are `F0 + Σ_j B_j coefficients_j`: **storing only the coefficients is exact**; a predictor never chosen keeps zero coefficients |
| `selFreq_sum` | the selection frequencies sum to one |
| `normalP_of_exact`, `line_fit` | **a linear effect is not shrunk** (`dpen ≥ 2`): if the residuals are `a + b x i`, the spline base-learner of that predictor returns exactly the coefficients of that line, for every `lam` and every weights |
| `normalP_smul`, `gain_smul` | an affine change `a y + c` of a gaussian response multiplies residuals, coefficients and fitted components by `a` and all gains by `a²`: same selections |
| `gram_rowEquiv`, `xty_rowEquiv`, `normalP_rowEquiv`, `gain_rowEquiv` | the order of the rows does not matter |
| `normalP_weightScale` | `(c w, c lam)` and `(w, lam)` give the same fit. Hence repeated rows equal integer weights only after `lam` is divided by the mean weight (the code rescales weights to mean one) |

The binomial family (`Logit.lean`)

| Theorem | Statement |
|---|---|
| `logLoss_step` | after a step along the base-learner fitted to `4 (y - mu)`, the weighted negative log-likelihood is at most its old value minus `nu/4 ((1 - nu/2) β'Gβ + lam β'Pβ)` |
| `logLoss_step_le` | **so a binomial step never increases it for `0 ≤ nu ≤ 2`**, whichever base-learner is chosen (the claim in the comment of `bgam_boost_core()`) |
| `deviance_eq_logLoss` | the deviance at the fitted probabilities is twice that loss for a 0/1 response |

Degrees of freedom (`Df.lean`)

| Theorem | Statement |
|---|---|
| `trace_smoother` | the trace of `B Ai B'` is `tr(Ai B'B)` |
| `trace_eq_dfPencil` | if `V'GV = diag(mu)` and `V'(G + P)V = 1` then `tr((G + lam P)⁻¹ G) = Σ mu / (mu + lam (1 - mu))`: the formula the calibration evaluates |
| `dfPencil_anti`, `dfPencil_strictAnti`, `dfPencil_inj` | for `mu` in `[0, 1]` the degrees of freedom fall as `lam` grows, strictly once some `mu` is strictly inside: **the `lam` with a given `df` is unique**, so the root search is well posed |
| `dfPencil_zero`, `dfTerm_one` | without penalty they are the number of nonzero `mu`; an unpenalised direction (`mu = 1`) counts one for every `lam` |

Worked examples (`Golden.lean`, generated by `golden/bgam.py`), all with
`lambda_method = "fixed"` and ten rows

* `exA`: gaussian, three quadratic splines (`nknots = 2`, `dpen = 2`) of which
  the third repeats the first, `nu = 1/2`, three steps (selected: 2, 2, 1; the
  third step is a tie between 1 and 3).
* `exB`: gaussian with weights, a piecewise-linear spline (`dpen = 1`) and an
  unpenalised linear base-learner, `nu = 1`, two steps (selected: 2, 1).
* `exC`: binomial, the first step.
* `exD`: `dfPencil` for a given spectrum, and uniqueness of `lam`.

For each of `exA` to `exC` Lean proves the knots, the design matrices at the
training rows and at new points (inside, below and above the range), the
penalty matrices, and for every step the residuals, the coefficients of every
base-learner (normal equations and optimality), the gains, the selection
(`IsBest` and `select`), the fitted values, the loss, the stored coefficients
and the predictions.

## What the tests check (`tests/testthat/test-lean-bgam.R`)

* `bgam()` and its engine reproduce the worked examples.
* R copies of `bsp`, `spanIdx`, `basis`, `knots`, `dop`, `penMat` agree with
  `bgam_bspline_basis_cpp()` and `bgam_knot_penalty_cpp()` for degrees 1 to 5,
  every penalty order, points on knots, at both ends and outside.
* An R copy of the loop (`spec_boost`) reproduces the selection path,
  coefficients and fitted values of `bgam()` on random data with tied values,
  weights, a linear base-learner, both families and calibrated `lambda`.
* The proved properties hold numerically at the fit: rows summing to one, the
  reproduced and unpenalised line, the normal equations, the gap identity, the
  exact loss drop, monotone weighted loss (also at `nu = 1`), predictions from
  the stored coefficients, the invariances, the trace formula and the
  calibration `tr(S) = df_target`.

## Not proved, only tested

* That the slope used outside the range is the derivative of the basis at the
  boundary (the extrapolation is the tangent). Proved instead: it is
  continuous, straight, sums to one and reproduces straight lines exactly.
* Continuity of the basis at interior knots (the two spans meeting at a knot
  give the same value).
* A decreasing affine map of a predictor reverses the columns of its design
  matrix and leaves the fit unchanged.
* That `bgam_pencil_cpp()` returns the joint spectrum (a Cholesky factor and
  Jacobi rotations in floating point), that its values lie in `[0, 1]`, and
  that `uniroot()` finds the root; `trace_eq_dfPencil` assumes the
  diagonalisation.
* Monotonicity of `tr(S)` in `lam` directly from the matrices (it follows from
  the two theorems above once the diagonalisation exists).
* The whole-run statements for the binomial family beyond one step: each step
  is covered by `logLoss_step_le`, the numbers of later steps are not rational.
* Invariance of the fit under a reordering of the predictors when gains tie.

## Out of scope

Cross-validation of `mstop` and its early-stop rule, bagging, `tune`, missing
values and factor encoding, standard errors (`se.fit`), `plot`/`summary`,
threading, the Cholesky retry with a ridge on the diagonal, the cross-product
shortcut for the right-hand sides (`gram`), and floating-point rounding.

## Things to know about the code

* **Ties and the cross-product route.** For long gaussian runs (when the band
  widths of all base-learners add up to at most `mstop`) the engine updates
  `B_j'Wu` through stored blocks `B_k'WB_j` instead of recomputing it. Two
  identical predictors then get right-hand sides that differ in the last bits,
  and the higher index can win what is an exact tie. The fitted values agree to
  rounding; the selection path and the split of the coefficients between the
  two do not. The test of this is skipped as a known issue.
* **`$loss_path` ignores the weights**: it is the unweighted mean squared error
  (or mean deviance) of the training rows, while the steps minimise the
  weighted loss. With weights it can therefore go up from one step to the
  next; the weighted loss cannot.
* The penalty is the derivative-based one on clamped knots, although the
  documentation calls it a difference penalty; with `dpen = 1` a straight line
  *is* shrunk.
* `lambda` is calibrated on the unweighted Gram matrix also when the fit has
  weights, so `df_target` is the trace of the smoother of the unweighted
  problem.
