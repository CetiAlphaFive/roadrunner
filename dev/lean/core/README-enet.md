# `enet()`, `ridge()` and `lasso()` in Lean

A formal specification of the elastic-net problem that `enet()` solves and of
the coordinate-descent update it solves it with, in `RR/Enet/` (namespace
`RR.Enet`). `ridge()` and `lasso()` are `enet()` with `alpha = 0` and
`alpha = 1`. Everything for the squared-error loss is stated over an arbitrary
linearly ordered field, so it holds for the real numbers and the definitions
can be run exactly on the rationals; the binomial part uses the real numbers.
The least-squares part (`fit`, `wrss`, `score`, `gram`) is that of `RR/Ols/`.

## The problem, as the code poses it

`X` is always the full design. The intercept is a column of ones in it with no
penalty, and so is any predictor with penalty factor zero; this is why the
theorems need no separate statement for the intercept. `w` are the observation
weights divided by their sum (glmnet's `1/(2N)`). The objective is

    obj w X y p1 p2 β = 1/2 * Σ i, w i * (y i - Σ j, X i j * β j)²
                        + Σ j, (p1 j * |β j| + p2 j / 2 * β j ^ 2)

with a lasso weight `p1 j` and a ridge weight `p2 j` for every coefficient,
minimised over `β` with every `β j` in a set `S j` (the coefficient limits).
For `enet(alpha, lambda, penalty.factor = v)` the code works on standardised
predictors, where

    p1 j = alpha * lambda * v j                 (enetP1)
    p2 j = (1 - alpha) * lambda / sy * v j      (enetP2)

`v` are the penalty factors rescaled to add up to the number of columns, and
`sy` is the weighted standard deviation of `y` for `family = "gaussian"`
(glmnet's convention; about zero instead of the mean without an intercept) and
`1` for the other families. On the original scale of the predictors, where the
coefficients are reported, `p1 j` is multiplied by the column's scale `s j`
and `p2 j` by `s j ^ 2` (`obj_unstd`).

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `pen p1 p2 β`, `obj w X y p1 p2 β` | penalty and objective, above | what `enet()` minimises |
| `dgrad w X y p2 β j` | `score j - p2 j * β j`; `RR.Ols.score` is `Σ i, w i * X i j * residual i` | `g_` in `src/enet_path.h` (the score) |
| `Feasible S β`, `IsMin S w X y p1 p2 β` | within the limits; a global optimum within them | the fit |
| `KKT`, `KKTat`, `KKT0` | the optimality conditions: as a variational inequality (any limits), and in the usual form `|gradient| ≤ p1 j`, `gradient * β j = p1 j * |β j|` (no limits) | `kkt_violated()`, `kkt_violated_cov()` |
| `CoordMin` | no change of a single coefficient lowers the objective | |
| `curv w X p2 d` | `1/2 * Σ w (X d)² + Σ p2 j / 2 * d j²` | |
| `box lo hi`, `clip lo hi b` | the values between two limits (`none`: no limit); clipping to them | `lower.limits`, `upper.limits` |
| `soft p u`, `update1 lo hi p c u` | soft threshold; soft threshold, divide by `c`, clip | `update()` |
| `cdNew`, `cdStep` | one coordinate-descent update of coefficient `j`, with `u = score j + gram j j * β j` and `c = gram j j + p2 j` | `cycle()`, `cycle_cov()`, `cycle_sparse()` |
| `enetP1`, `enetP2` | the penalty weights from `alpha`, `lambda`, `sy` and the penalty factors | `solve_gauss()`, `solve()` |
| `wmean`, `wvar` | weighted mean and variance (weights adding up to one) | `moments()`: centres and squared scales |
| `addIcpt X`, `stdDesign c s X` | a design with the column of ones; the standardised design | `build_design()` |
| `unstd c s γ`, `toStd`, `scaleP`, `stdBox` | coefficients, penalty weights and limits moved between the standardised and the original scale | `store()`, `column_settings()` |
| `sigmoid`, `softplus`, `nll`, `objL`, `prob`, `gradL`, `KKTL` | the penalised logistic objective, fitted probabilities, gradient, optimality conditions | `family = "binomial"` |
| `irlsW w p`, `irlsZ η y p` | Newton weights `w p (1 - p)` and working response `η + (y - p) / (p (1 - p))` | `residual()`: `w_`, and `q_ = w (y - p)` |

## What is proved

Optimality (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `obj_diff`, `obj_update` | exact difference of the objective at two coefficient vectors, and along one coordinate |
| `kkt_lower`, `isMin_of_kkt` | the KKT conditions are sufficient for a global optimum; every competitor within the limits is worse by at least `curv` of the difference |
| `vi_of_coordMin`, `kktAt_of_coordMin`, `kkt_of_isMin` | they are necessary (limits that are intervals) |
| `isMin_iff_kkt`, `isMin_iff_coordMin`, `isMin_iff_kkt0` | global optimum = KKT conditions = no single coefficient can be improved; without limits, = the usual conditions |
| `kktAt_of_interior`, `kktAt_of_upper`, `kktAt_of_lower`, `kkt_univ_iff` | the usual form of the conditions, and the two cases of a coefficient on a limit |
| `fit_unique` | all minimisers have the same fitted values (positive weights), also for the lasso with more columns than rows |
| `coef_unique` | a coefficient with a positive ridge weight is the same in all minimisers: with `alpha < 1` the solution is unique |
| `kkt_gap` | approximate KKT conditions give an approximate optimum: the objective at `β` exceeds that of any `β'` by at most `Σ max(|gradient j| - p1 j, 0) * |β' j| + Σ (p1 j * |β j| - gradient j * β j)` |

Coordinate descent (`Coord.lean`)

| Theorem | Statement |
|---|---|
| `update1_vi`, `update1_min`, `update1_none` | `update()` returns the exact minimiser of `c/2 b² - u b + p |b|` within limits `lo ≤ 0 ≤ hi`; without limits it is `soft p u / c` |
| `cd_exact` | a step is the exact minimiser over its coefficient; any other allowed value is worse by at least `c/2 * (b - new)²` |
| `cd_decrease` | a step lowers the objective by at least `c/2 * change²`, so by at least half of `gram j j * change²`, the quantity the code compares with `thresh * nulldev` |
| `cd_fixed_iff`, `isMin_iff_cd_fixed` | a step leaves a coefficient unchanged exactly when its KKT condition holds; the fixed points of coordinate descent are exactly the global optima |
| `score_update`, `dgrad_update_of_ne` | the cross-product route: after a change `d` of coefficient `j`, gradient entry `k` changes by `-d * gram k j` |
| `wrss_cov` | `refresh_cov()`: the residual sum of squares is `Σ w y² - Σ β j * (xty j + score j)` |
| `screen_isMin` | a solution on a subset `E` of the columns whose other columns pass the check `|gradient| ≤ p1 j` is a solution of the full problem: the KKT check is what makes the strong rule and the ever-active set safe |
| `not_isMin_of_violation` | a zero coefficient that fails the check means the point is not optimal (no limits) |

Ridge, the null model, `lambda_max` (`Path.lean`)

| Theorem | Statement |
|---|---|
| `ridge_isMin_iff`, `ridge_isMin_iff_normal`, `ridge_isMin_iff_eq` | with `alpha = 0` the optimum is the solution of `(X'WX + diag(p2)) β = X'Wy`, that is `A X'Wy` for the inverse `A` |
| `ridge_obj_eq_aug`, `ridge_isMin_iff_isOLS` | ridge regression is least squares (`RR.Ols.IsOLS`) on the data plus one row per coefficient with weight `p2 j` |
| `null_isMin_iff` | the model with all penalised coefficients zero is optimal exactly when every gradient entry is at most `alpha * lambda * v j` |
| `lamMax_spec` | that is, exactly for `lambda ≥ max_j |g j| / v j / alpha`, the first value of a generated sequence |

Scale and order (`Scale.lean`)

| Theorem | Statement |
|---|---|
| `fit_unstd`, `obj_unstd`, `isMin_unstd` | standardisation is a change of variables: `γ` solves the standardised problem exactly when the reported `unstd c s γ` solves the problem on the original predictors with `p1 * s`, `p2 * s²`, limits divided by `s`; fitted values agree |
| `obj_colScale`, `isMin_colScale` | the same without an intercept |
| `obj_yScale`, `isMin_yScale` | multiplying `y`, the lasso weights and the solution by `a` multiplies the objective by `a²` with the ridge weights unchanged |
| `obj_div_sy`, `isMin_div_sy`, `enet_yScale` | hence the code's problem is the textbook elastic net for `y / sy` at `lambda / sy`, and `enet(a * y, lambda = a * lambda)` is `a` times `enet(y, lambda)` |
| `obj_weightScale`, `obj_rowEquiv`, `obj_fiber`, `obj_colPerm` | only the proportions of the weights matter; the order of rows and columns does not; repeated rows are summed weights |

Binomial family (`Logistic.lean`)

| Theorem | Statement |
|---|---|
| `softplus_tangent`, `nll_lower` | `log(1 + exp ·)` lies above its tangents: the logistic loss is convex |
| `logistic_isMin_of_kkt` | the KKT conditions with gradient `Σ w x (y - p)` are sufficient for a global optimum of the penalised logistic objective |
| `irls_score` | the weighted least-squares problem of a Newton step has, at the current coefficients, the gradient of the log-likelihood |
| `irls_fixed_point_isMin` | coefficients that solve their own Newton-step problem are a global optimum |

Worked examples (`Golden.lean`, generated by `golden/enet.py`)

| Example | Data |
|---|---|
| `exA` | lasso, 6 rows, 3 predictors as given, one coefficient zero; also the null model, `lambda_max = 10/3` (`exA.lamMax`) and one cycle of updates with its objective values |
| `exB` | `alpha = 1/2`, weights, standardised predictors, penalty factors 1, 2, 3 |
| `exC` | `alpha = 1/2`, no intercept, standardised (the scale is still the centred standard deviation) |
| `exD` | lasso, standardised, one coefficient on its upper limit `1/2` and one on its lower limit `0` |
| `exE` | ridge, with the inverse of `X'WX + diag(p2)` and the closed form |

For each: the scales are the weighted standard deviations (`s_sq`, `sy_sq`),
`p1` and `p2` are the formulas above (`p1_eq`, `p2_eq`), no update moves `β`
(`cd_fixed`), `β` is the global optimum (`isMin`), and the fitted values,
`wrss` and objective are as stated.

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-enet.R`:

* `enet()` (dense and sparse `x`), `lasso()` and `ridge()` must reproduce the
  five worked examples: coefficients, which of them are zero, fitted values and
  `dev.ratio`; the generated `lambda` sequence of `exA` must start at `10/3`
  with the null model, and a `lambda` 1% below it must bring in a predictor.
* R copies of `obj`, `dgrad`, `update1`, `cdNew`, `enetP1`, `enetP2`, `wvar`,
  `stdDesign` and `unstd` reproduce the examples, and coordinate descent run
  with them on the standardised problem gives the coefficients of the C++ on
  random data with ties, repeated rows, weights, penalty factors (also zero),
  limits, with and without intercept and standardisation.
* At the fits of all three solver routes (cross products, row-wise for more
  columns than rows, sparse) and along a short `lambda` path: the right-hand
  side of `kkt_gap` is negligible, every update leaves the fit unchanged
  (`cd_fixed_iff`), `fit_unstd` and `obj_unstd` hold, zero coefficients pass
  the KKT check, and `dev.ratio` is `1 - wrss / sy²`.
* The consequences of `kkt_lower`, `cd_exact`, `cd_decrease`, `enet_yScale`,
  `obj_weightScale`, `obj_rowEquiv`, `obj_fiber`, `obj_colPerm`, `obj_unstd`
  (standardising by hand), `ridge_isMin_iff_eq`, `ridge_isMin_iff_isOLS`
  (against `ols()` on the augmented data), `null_isMin_iff` and `lamMax_spec`
  are checked numerically.
* Binomial fits satisfy `KKTL`, the Newton-step problem at the fit has the
  gradient of `irls_score` and leaves the fit unchanged, and nearby
  coefficient vectors are no better.

The tests use `thresh = 1e-26`. The code stops when `gram j j * change²` falls
below `thresh` times the null deviance, so the coefficients are accurate to
about the square root of `thresh` (see `cd_decrease`). With the default `1e-7`
the worked examples are reproduced with relative errors between `1e-9` and
`1e-3` (`exC` is the worst).

## Out of scope

* That coordinate descent converges, and how fast; the stopping rule; the
  order of the cycles (full cycles and cycles over the nonzero coefficients);
  `maxit`. What is proved is that every step is exact and goes downhill, and
  that the only points where it can stop moving are the global optima.
* The strong rule itself (which columns it discards) and the blocks of four
  columns in `cycle()`; only the safety net behind them (`screen_isMin`) and
  the gradient bookkeeping are specified.
* The `lambda` sequence after its first value, the early-stopping rules of the
  path, `dfmax`, `pmax`, and the floor `max(alpha, 0.001)` in `lambda_max`
  (`lamMax_spec` needs `alpha > 0`).
* Floating-point rounding, including the guards on which cross products are
  taken from shared sums (`kCancel`).
* Binomial: convergence of the Newton loop, step halving, probabilities
  snapped to 0 or 1 within `1e-9`, the deviance and `dev.ratio`, offsets,
  two-column responses, necessity of the KKT conditions and uniqueness.
* Poisson, Cox, multinomial (grouped or not), `mgaussian` and general `glm`
  families.
* Cross-validation, `lambda.min` and `lambda.1se`, the choice of `alpha`,
  relaxed fits, the adaptive lasso, squares and interactions, tuning, factor
  encoding, missing values, the formula interface, prediction methods other
  than the linear predictor, threading.
* Columns the code leaves out (constant, excluded, infinite penalty factor):
  they simply are not columns of `X`; that they get a zero is tested.
* Lean's `x / 0` is `0`. The theorems about scales assume `s j ≠ 0` (or
  `> 0`), `sy > 0` and positive curvature `gram j j + p2 j`, as the code
  ensures by dropping constant columns and refusing a constant `y`.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/enet.py    # regenerates RR/Enet/Golden.lean and tests/testthat/data/lean-enet-golden.R
```
