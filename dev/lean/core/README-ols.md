# `ols()` in Lean

A formal specification of the weighted least-squares fit that `ols()`
computes, in `RR/Ols/` (namespace `RR.Ols`). Everything is stated over an
arbitrary linearly ordered field, so it holds for the real numbers and the
definitions can be run exactly on the rationals.

`X` is always the full design matrix. The intercept is a column of ones in it
(`ols.default()` prepends that column; nothing is centred), so it needs no
separate treatment. `A` stands for `(X'WX)⁻¹`: theorems that need it take the
hypothesis `gram w X * A = 1`.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `fit X β i` | `Σ j, X i j * β j`: fitted value, and prediction for a new row | `$fitted.values`, `predict.ols()` |
| `resid X y β i` | `y i - fit X β i` | `$residuals` |
| `wrss w X y β` | `Σ i, w i * resid²`: the objective | `$rss` |
| `IsOLS w X y β` | `β` minimises `wrss` | the fit |
| `gram w X`, `xty w X y` | `X'WX` and `X'Wy` | pass 1 of `ols_coef_chol()` in `src/ols.cpp` |
| `score w X y β` | `X'W(y - Xβ)` | pass 2 of `ols_coef_chol()` (`g`) |
| `Normal w X y β` | the normal equations, `score = 0` | |
| `olsCoef A w X y` | `A X'Wy` | `$coefficients` |
| `sigma2 w X y β` | `wrss / (n - p)` | `$sigma2` |
| `hat A w X i` | leverage `w i * x i' A x i` | `$hatvalues` |
| `vcov A w X y β` | `sigma2 * A` | `$vcov` |
| `sandwich A v X` | `A (X' diag(v) X) A` | `ols_vcov_cpp()` |
| `hcFactor`, `vcovHC t A w X y β` | the HC0, HC1, HC2, HC3 covariance matrices, with meat weights `(w i * r i)² * c i` | `ols_vcov_cpp()`, `summary(robust = )`, `predict(robust = )` |
| `ColIndep X` | the columns of `X` are linearly independent | |

## What is proved

Optimality (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `wrss_diff` | exact difference of the objective at two coefficient vectors |
| `isOLS_of_normal`, `normal_of_isOLS`, `isOLS_iff_normal` | with non-negative weights, `β` is a minimiser exactly when it solves the normal equations |
| `fit_eq_of_isOLS` | all minimisers have the same fitted values (positive weights), also for a rank-deficient design |
| `coef_unique`, `gram_det_ne_zero` | with independent columns and positive weights the minimiser is unique and `X'WX` is nonsingular |
| `normal_iff_eq_olsCoef`, `isOLS_iff_eq_olsCoef` | the minimiser is `(X'WX)⁻¹ X'Wy` |
| `refine_normal` | the refinement step of `ols_coef_chol()` (solve `X'WX δ = X'W(y - Xβ₀)`, move to `β₀ + δ`) lands on the normal equations from any `β₀` |
| `wrss_refine`, `wrss_gap` | the objective at any `β` exceeds the minimum by exactly `s'(X'WX)⁻¹s`, where `s` is the score at `β`; this bounds the loss of a fit that solves the normal equations only approximately |
| `sum_resid_eq_zero`, `fit_orthogonal`, `pythagoras` | with an intercept the weighted residuals sum to zero; residuals are orthogonal to the fitted values; `Σ w y² = Σ w ŷ² + wrss` |

Invariances (`Invariance.lean`)

| Theorem | Statement |
|---|---|
| `wrss_rowEquiv` | the order of the rows does not matter |
| `wrss_fiber`, `isOLS_fiber`, `fiber_weight` | repeating rows is the same as adding up their weights; this is how `ols_boot_cpp()` fits a bootstrap resample |
| `fit_colScale`, `normal_colScale`, `isOLS_colScale` | multiplying a column by `c ≠ 0` divides its coefficient by `c` and leaves the fitted values unchanged |
| `normal_colPerm`, `isOLS_colPerm` | reordering columns reorders the coefficients |
| `wrss_weightScale`, `normal_weightScale`, `isOLS_weightScale` | multiplying all weights by a constant leaves the coefficients unchanged and multiplies `wrss` by it |
| `normal_affine`, `isOLS_affine` | replacing `y` by `a y + Xγ` changes the coefficients to `a β + γ` |
| `fit_extend`, `fit_of_span`, `isOLS_extend` | rank deficiency: if every column is a combination of the kept columns, a minimiser on the kept columns with zeros for the rest is a minimiser for the full design (what `singular.ok = TRUE` returns, with `NA` where this has zero) |

Leverage, covariance and the Cholesky route (`Leverage.lean`)

| Theorem | Statement |
|---|---|
| `hat_nonneg`, `hat_le_one`, `hat_sum` | leverages lie in `[0, 1]` and add up to the number of columns |
| `loo_resid` | leave-one-out without refitting: the residual of row `i` from a fit with row `i` removed, times `1 - h i`, is the residual of the full fit |
| `inv_transpose` | `(X'WX)⁻¹` is symmetric |
| `sandwich_const` | when the meat weights are `s * w`, the sandwich is the classical `s * (X'WX)⁻¹` |
| `sandwich_diag`, `sandwich_diag_nonneg`, `vcovHC_diag_nonneg` | the diagonal of each of HC0 to HC3 is non-negative, so the robust standard errors are defined |
| `chol_solve` | two triangular solves with `L`, where `X'WX = L L'`, solve the normal equations |
| `chol_inv` | `(L L')⁻¹ = L⁻ᵀ L⁻¹` (how `$XtXinv` is formed) |
| `chol_hat` | if `L z = x` then `z'z = x'(X'WX)⁻¹x` (how the hat diagonal is formed) |
| `chol_unscale` | a factor of the Gram matrix with columns scaled to unit length, scaled back, is a factor of `X'WX` |

Worked examples (`Golden.lean`, generated by `golden/ols.py`)

| Example | Data |
|---|---|
| `exA` | 5 rows, intercept and one predictor, no weights |
| `exB` | 6 rows, intercept and two predictors, weights, tied values and a repeated predictor row |
| `exC` | 5 rows, two predictors and no intercept, weights, a repeated row |
| `exD` | 6 rows, weights: the full-rank part (columns 0, 1, 3) of a four-column design whose column 2 is `2 * column 1 + 3 * column 0` |

For each: `X'WX` and its inverse (`gram_eq`, `inv`), the coefficients are the
minimiser and equal the closed form (`normal`, `isOLS`, `coef_eq`), fitted
values, residuals, `wrss`, `sigma2`, leverages, the classical and the four
robust covariance matrices, and predictions at new rows, all exactly. For the
rank-deficient design, `exD.isOLS_full` proves through `isOLS_extend` that the
kept-column fit with a zero for the aliased column minimises over all four
columns, and `exD.isOLS_alt`, `exD.fit_alt` exhibit a second minimiser with the
same fitted values.

## What is not proved, only tested

Lean does not read the C++ or R code, so nothing here is a proof about the
code itself. The link is `tests/testthat/test-lean-ols.R`:

* `ols()` must reproduce the four worked examples (coefficients, fitted
  values, residuals, `rss`, `sigma2`, hat values, `XtXinv`, `vcov`, HC0 to HC3,
  predictions), and `singular.ok = TRUE` must drop the aliased column of the
  rank-deficient design and return the `exD` fit.
* `ols_fit_cpp()` and `ols_vcov_cpp()` must agree with line-by-line R copies of
  `fit`, `resid`, `wrss`, `sigma2`, `gram`, `olsCoef`, `hat` and `vcovHC` on
  random data with ties, repeated rows and weights, on a well-conditioned
  design (the normal-equations route) and an ill-conditioned one (the QR
  route).
* At the fit, the score is zero to rounding and the bound of `wrss_gap` is
  negligible, so by that theorem the fit is within a negligible distance of
  the exact minimum.
* The consequences of `wrss_diff`, `refine_normal`, `wrss_refine`,
  `isOLS_fiber` (also against `ols_boot_cpp()`), the row, column, weight and
  response invariances, `hat_nonneg`, `hat_le_one`, `hat_sum`, `loo_resid`
  (against real refits without the row), `sandwich_const`,
  `vcovHC_diag_nonneg` and the four Cholesky identities are checked
  numerically.

## Out of scope

* Floating-point rounding, and with it the rules that choose between the two
  solver routes (smallest scaled Cholesky pivot above 0.01, refinement step
  below `1e-10` of the solution) and the rank test (`1e-7`). In exact
  arithmetic both routes give the same answer, which is what is specified.
* The Householder QR factorisation itself, and the existence of a Cholesky
  factor (the `chol_*` theorems take the factor as given).
* Which columns `singular.ok = TRUE` drops (a pivoted QR in R). `isOLS_extend`
  covers any choice of kept columns that span the rest; that the kept columns
  are the earliest independent ones is only tested on `exD`.
* The statistics: unbiasedness, the distribution of the estimates, consistency
  of the robust covariance matrices, confidence and prediction intervals.
* Bagging beyond a single replicate, the variance models (`varmod`), factor
  encoding, missing-value handling, the formula interface, threading.
* HC2 and HC3 when a leverage equals 1: Lean's `1 / 0` is `0`, the C++ gives
  `Inf`. The theorems that mention these factors (`vcovHC_diag_nonneg`) hold
  under Lean's convention; the worked examples have all leverages below 1.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/ols.py     # regenerates RR/Ols/Golden.lean and tests/testthat/data/lean-ols-golden.R
```
