# `logreg()` in Lean

A formal specification of the logistic regression that `logreg()` fits and of
the Fisher-scoring step it fits it with, in `RR/Logreg/` (namespace
`RR.Logreg`). The logistic loss, its convexity and the working weights and
response come from `RR/Enet/Logistic.lean` (`RR.Enet.sigmoid`, `softplus`,
`nll`, `prob`, `gradL`, `irlsW`, `irlsZ`, `nll_lower`), the least-squares
part from `RR/Ols/`. The step, the information matrix, leverages and
covariance matrices are stated over an arbitrary linearly ordered field, so
they can be run exactly on the rationals; the deviance and the
maximum-likelihood estimate need the real numbers (`exp`, `log`).

## The problem, as the code poses it

`X` is always the full design; the intercept is a column of ones in it. `w`
are the prior weights (ones when none are given), used as they are. `y` is 0
or 1. The code minimises the deviance

    deviance w y μ = Σ i, w i * 2 * (y i * log (y i / μ i) + (1 - y i) * log ((1 - y i) / (1 - μ i)))

at `μ i = sigmoid (Σ j, X i j * β j)`, which for a 0/1 response is
`2 * nll w X y β` with `nll = Σ i, w i * (log (1 + exp η i) - y i * η i)`
(`deviance_eq`). It starts at `β = 0` and repeats

    β ← β + (X'WX)⁻¹ X'(w (y - μ)),      W = w μ (1 - μ),

with `μ` clamped to `[1e-10, 1 - 1e-10]`, until
`|dev - dev_old| / (|dev| + 0.1) < tol` or `maxit` steps. There is no
step-halving, damping, ridge term or Firth-type correction in the code, and
none in the specification. The point returned is then tested for separation
(`$separation`, below).

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `unitDev y μ`, `deviance w y μ` | the deviance with the code's two branches | `dev_resid_sq()`, `$deviance` |
| `clamp eps μ` | `min (max μ eps) (1 - eps)` | the clamp on `mu`, `eps = 1e-10` |
| `RR.Enet.nll`, `prob`, `gradL` | minus the log-likelihood, fitted probabilities, score `X'(w (y - μ))` | `$fitted.values`; `delta` before the solve |
| `IsMLE w X y β` | `β` minimises `nll` (the deviance) | the fit |
| `wmean w y`, `nullDeviance w y μ₀`, `ones` | weighted mean of `y`; deviance at a constant probability; the intercept-only design | `mu0`, `$null.deviance` |
| `scoreAt w X y p`, `info w p X` | score and Fisher information `X' diag(w p (1 - p)) X` at any probabilities `p` | `factor()` in `logreg_scoring()` |
| `newton A w X y p β` | one step, `A` the inverse of the information | the loop body of `logreg_scoring()`; in `logreg_fit_qr()` the same step as a least-squares solve |
| `Stop tol devNew devOld` | the stopping rule | both loops |
| `hatv A w p X` | leverages `W i * x i' A x i` | `$hatvalues` |
| `vcovHC t A w X y p` | `A (X' diag((w (y - p))² c) X) A`, `c` from `RR.Ols.hcFactor` | `logreg_vcov_cpp()`; the classical `$vcov` is `A` |
| `varLink V x`, `seResp V x μ` | `x' V x`; `sqrt(x' V x) * μ (1 - μ)` | `predict(se.fit = TRUE)` |
| `QuasiSep X y d`, `CompleteSep X y d` | `d` separates the classes weakly (with one row strictly) / strictly | `$separation == "complete"` is `CompleteSep X y β` at the returned `β` |
| `margin X y d`, `SepRule τ c X y d` | `(2 y i - 1) * (X d) i`; some row has margin `≥ c` and no row a margin below `-τ` times that | `logreg_separation()`: `$separation == "quasi"` is `SepRule 1e-6 (1/2)` for `d` the next scoring step |
| `rowOdds o N`, `rowProb o N` | odds and probability of a row when `β j = log (o j)` and the design `N` has whole-number entries | the worked examples |

## What is proved

The estimate (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `deviance_eq`, `deviance_le_of_isMLE` | for a 0/1 response the deviance is `2 * nll`; a minimiser of one minimises the other |
| `isMLE_of_score`, `score_of_isMLE`, `isMLE_iff_score` | `β` is a maximum-likelihood estimate exactly when the score `X'(w (y - μ))` is zero (weights `≥ 0`) |
| `nll_gap` | approximately zero score, approximately optimal: if every score entry is at most `ε` in size, `nll β ≤ nll b + ε * Σ j, |b j - β j|` for every `b` |
| `softplus_upper`, `nll_upper`, `nll_coord` | the loss lies below its tangent plus `Σ w (x · (β' - β))²` (the companion of `nll_lower`) |
| `nll_descent` | a score entry `g ≠ 0` means the loss can be lowered by at least `g² / (4 Σ w x²)` by moving that coefficient alone |
| `softplus_tangent_strict`, `fit_eq_of_isMLE`, `coef_unique` | strict convexity; all estimates have the same linear predictor (positive weights), and with independent columns there is only one |
| `sum_resid_eq_zero` | with an intercept, `Σ w (y - μ) = 0` at the fit |
| `null_isMLE`, `nullDeviance_eq` | the intercept-only estimate is the logit of the weighted mean of `y`, and the reported null deviance is its deviance |
| `nll_le_null`, `prob_zero` | a model with an intercept never has a larger deviance than the null model; at `β = 0` every probability is `1/2` (the starting point, and the null model without an intercept) |
| `clamp_mem`, `clamp_eq_self`, `clamp_var_pos` | the clamp keeps `μ` in `[eps, 1 - eps]`, does nothing inside, and keeps `μ (1 - μ) > 0` |
| `lt_sigmoid_iff`, `half_lt_prob_iff` | `predict(type = "class")`: `μ > c` exactly when the linear predictor exceeds `log (c / (1 - c))`; for `c = 1/2`, when it is positive |

The step, leverages, covariance (`Newton.lean`), for any current probabilities `p`

| Theorem | Statement |
|---|---|
| `newton_normal`, `newton_eq_wls`, `newton_isOLS` | the step `β + A X'(w (y - p))` is the weighted least-squares fit (`RR.Ols.olsCoef`, `RR.Ols.IsOLS`) with weights `w p (1 - p)` on the working response `η + (y - p) / (p (1 - p))`: the scoring route and the QR route compute the same thing |
| `newton_fixed_iff`, `newton_sub` | the step leaves `β` unchanged exactly when the score is zero; the step is `A` times the score |
| `newton_fixed_iff_isMLE` | with the unclamped probabilities: the fixed points of the iteration are exactly the maximum-likelihood estimates |
| `first_step` | the first step from zero is `4 (X'WX)⁻¹ X'W (y - 1/2)` with the prior weights |
| `info_det_ne_zero` | positive weights and independent columns: the information matrix is nonsingular at every `β` |
| `hatv_nonneg`, `hatv_le_one`, `hatv_sum` | leverages lie in `[0, 1]` and add up to the number of columns |
| `vcovHC_diag_nonneg`, `sandwich_info` | robust variances are never negative; with the squared score residuals replaced by the working weights the sandwich is the classical matrix |
| `varLink_nonneg` | `x' A x ≥ 0` |

Invariances and separation (`Invariance.lean`)

| Theorem | Statement |
|---|---|
| `nll_rowEquiv` | the order of the rows does not matter |
| `nll_fiber`, `isMLE_fiber` | repeated rows are summed weights (a bootstrap resample is a weighted fit) |
| `isMLE_reparam`, `isMLE_colScale`, `isMLE_colPerm` | replacing the design `X` by `X M` with `M` invertible (rescaled, reordered, recentred columns) turns the estimate `β` into `M⁻¹ β` |
| `nll_weightScale`, `isMLE_weightScale` | multiplying all weights by `c > 0` multiplies the deviance by `c` and leaves the estimate alone |
| `nll_swap`, `isMLE_swap`, `prob_neg` | exchanging the two classes changes the sign of every coefficient and turns `μ` into `1 - μ` |
| `nll_add_lt`, `not_isMLE_of_quasiSep` | under complete or quasi-complete separation, adding the separating direction to any `β` lowers the deviance: no maximum-likelihood estimate exists |
| `nll_pos`, `exists_nll_lt_of_completeSep` | under complete separation the deviance is positive everywhere and falls below any positive number along the separating direction |

Detecting separation (`Separation.lean`)

`logreg()` tests the point it returns and stores `"none"`, `"complete"` or
`"quasi"` in `$separation`, with one warning unless it is `"none"`. The
numbers returned are not changed, and `converged` still says only that the
stopping rule was met.

| Theorem | Statement |
|---|---|
| `not_isMLE_of_completeSep` | `"complete"` is a certificate: if the returned coefficients put every row strictly on its own side, no estimate exists. So it cannot be reported for data that have an estimate |
| `completeSep_of_nll_lt` | and it is found once the iteration has gone far enough: a deviance below `2 log 2` times the smallest weight forces it (under complete separation the deviance goes to zero, `exists_nll_lt_of_completeSep`) |
| `quasiSep_of_sepRule`, `sepRule_of_quasiSep`, `not_isMLE_of_sepRule` | with tolerance `τ = 0` the rule is `QuasiSep`, and a certificate |
| `sepRule_iff_max`, `SepRule.mono` | the rule can be evaluated with the largest margin, as the code does; a larger tolerance or smaller threshold only fires more often |
| `sepRule_not_certificate` | with any tolerance `τ > 0` the rule is **not** a certificate: there are four weighted rows with the estimate zero and a direction that passes. The code needs `τ > 0` (it uses `1e-6`) because rounding leaves the rows on the separating hyperplane with tiny margins of either sign, so `"quasi"` is a heuristic |
| `not_sepRule_zero`, `not_sepRule_newton_of_isMLE` | what protects it: the code applies the rule to the next scoring step, and at an estimate that step is zero, so the rule cannot fire there whatever the tolerance |

Exact estimates (`Exact.lean`) and worked examples (`Golden.lean`, generated by `golden/logreg.py`)

The estimate of a logistic regression is rarely a rational number, so the
examples cannot state it as a fraction. They use designs of non-negative whole
numbers and data for which the estimate is the logarithm of rationals,
`β j = log (o j)`. Then the odds of a row are `∏ j, o j ^ N i j`, the fitted
probabilities are rational, and the score equations are equalities between
rational numbers that Lean checks by computation. `isMLE_logRational` turns
such a check into a statement about real numbers (`log o` is a
maximum-likelihood estimate) and `unique_logRational` adds that it is the only
one. For `exB` the weights were chosen by solving the score equations, which
are linear in the weights; it is not a saturated model.

| Example | Data |
|---|---|
| `exA` | 7 rows, intercept and one indicator, no weights; `β = (log 1/2, log 6)` |
| `exB` | 10 rows, intercept and two predictors, weights, repeated rows with equal and with different responses; `β = (log 1/2, log 2, log 1/3)` |
| `exC` | 8 rows, no intercept, three group indicators, weights; `β = (log 2, log 1/3, 0)` |
| `exQ` | quasi-complete separation (`x = 4` occurs in both classes): `QuasiSep`, not `CompleteSep`, `SepRule 0 (1/2)`, no estimate |
| `exS` | complete separation: `CompleteSep`, `SepRule 0 (1/2)`, no estimate |
| `exT` | rows `x = 0, 500000, 500001, 1000001`, responses `0, 1, 0, 1`, weights `1, 1000001, 1000001, 1`: the estimate is zero (`isMLE`), so nothing separates (`not_quasiSep`), yet `d = (-1000001, 2)` passes `SepRule (1/1000000) (1/2)` and not `SepRule 0 (1/2)` |

For `exA`, `exB`, `exC`: the fitted probabilities (`prob_eq`, `fitted`), zero
score (`score`), `isMLE`, `unique`, the information matrix and its inverse
(`info_eq`, `inv`), leverages (`hat_eq`), HC0 to HC3 (`vcovHC*_eq`), the first
step from zero (`first_step`), the weighted mean of `y` (`wmean_eq`), and odds
and probabilities at three new rows.

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-logreg.R`:

* `logreg()` must reproduce the three worked examples: coefficients `log o`
  (to `1e-10` with `tol = 1e-14`, to `1e-6` with the defaults), fitted
  probabilities, deviance, null deviance, AIC, `vcov`, hat values, HC0 to HC3,
  predictions on the link, probability and class scale, and with `maxit = 1`
  the first step `β1` exactly.
* `logreg_fit_cpp()` must agree with the iteration written out in R from
  line-by-line copies of the Lean definitions (`clamp`, `prob`, `scoreAt`,
  `info`, `newton`, `deviance`, `Stop`): same iteration count, same
  convergence flag, same coefficients, deviance, working weights, `XtWXinv`
  and leverages, on random data with ties, repeated rows and weights, on a
  well-conditioned design (the scoring route) and an ill-conditioned one (the
  QR route), and on the two separated examples, where the clamp is active.
  `logreg_vcov_cpp()` must agree with `vcovHC`.
* At the fit the score is zero to rounding, the step does not move the
  coefficients, and no nearby point is better by more than the bound of
  `nll_gap`.
* `nll_lower`, `nll_upper`, `nll_descent`, `newton_eq_wls` (against
  `lm.wfit`), `first_step`, the null model, `isMLE_fiber` (also against
  `logreg_boot_cpp()`), the row, column, weight and class invariances, the
  leverage facts and the standard errors of predictions are checked
  numerically.
* On `exQ` and `exS` the separating direction lowers the loss from random
  points and from the point the code returns.
* Separation: `logreg()` reports `"complete"` on `exS` (at the default
  `maxit`, where it also says that the limit was reached, and with
  `maxit = 100`, where the stopping rule is met after 28 steps) and `"quasi"`
  on `exQ` (returned as converged after 21 steps), with one warning each; the
  code `logreg_fit_cpp()` returns is the rule, written out from the Lean
  definitions, applied to what the engine returns, on separated and on random
  data at several stages of the iteration; nothing is flagged on `exA`, `exB`,
  `exC`, on `exT` (where the code finds the estimate zero), or on data with
  strong signal and overlapping classes; `"quasi"` is reported when the rows
  on the boundary have an ordinary fit of their own, with weights, for a
  factor level with a single class, with `singular.ok = TRUE` and with
  bagging (one warning). `sepRule_iff_max`, `SepRule.mono` and
  `completeSep_of_nll_lt` are checked numerically.
* `predict()` defaults to the link scale, and `?predict.logreg` says so.

## Out of scope

* Convergence of the iteration and its speed. The code takes full steps
  without step-halving; nothing proved here says a step lowers the deviance.
  What is proved is where the iteration can stop moving (`newton_fixed_iff`).
* The converse of the separation theorems (without separation an estimate
  exists).
* The fixed point of the iteration when the clamp is active: it is a zero of
  `scoreAt` at the clamped probabilities, not of the score. This only happens
  with fitted probabilities within `1e-10` of 0 or 1.
* That the detection is complete. Proved: `"complete"` is never wrong, and is
  reached when the deviance gets small. Not proved: that the iteration gets
  there within `maxit`, and anything about when `"quasi"` fires beyond the
  statements above. It is a numerical test (tolerance `1e-6`, threshold
  `1/2` on the size of the step) that rests on the behaviour of the scoring
  iteration under separation: the step stays of order one along the
  separating direction and dies out on the rows on the boundary. With a
  loose `tol` the iteration can stop before the boundary rows have settled to
  within the tolerance, and the fit is then not flagged. Data that are almost
  separated but have an estimate could be flagged as `"quasi"` if the
  iteration stops at `maxit` while still far from it. In the tests the flag
  agrees with an exhaustive search for a separating line on 400 small random
  data sets (and did on 8000 fits when the rule was chosen).
* What the code returns under separation: the numbers depend on `maxit` and
  `tol` and are recorded by the tests, not specified (`exS`: 28 steps with
  `maxit = 100`; `exQ`: 21 steps, deviance `4 log 2`). `converged` only says
  that the stopping rule was met. Bootstrap replicates are not tested.
* That the information matrix is the second derivative of `nll` (no calculus
  is used; convexity is proved through tangent inequalities), and the
  statistics: consistency, the distribution of the estimates, consistency of
  the robust covariance matrices.
* Floating-point rounding, the Cholesky and QR factorisations, the rule that
  sends a design to the QR route (scaled pivot below 0.01) and the rank test
  (`1e-7`). In exact arithmetic both routes take the same step.
* `$working.weights` are those of the last step taken, one step before the
  final probabilities, as in `glm()`; `$hatvalues` and `$vcov` use the final
  ones (documented in `?logreg`).
* Which columns `singular.ok = TRUE` drops, bagging beyond a single replicate
  (the bag mean of probabilities), factor encoding, missing values, the
  formula interface, `summary()`, threading.
* HC2 and HC3 when a leverage equals 1: Lean's `1 / 0` is `0`, the C++ gives
  `Inf`. The worked examples have all leverages below 1.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/logreg.py  # regenerates RR/Logreg/Golden.lean and tests/testthat/data/lean-logreg-golden.R
```
