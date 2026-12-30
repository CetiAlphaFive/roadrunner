# `krls()` in Lean

A formal specification of the problem `krls()` solves by default (kernel
regularised least squares, squared-error loss) and of the closed forms it
solves it with, in `RR/Krls/` (namespace `RR.Krls`). The algebra is stated for
an arbitrary symmetric positive semidefinite kernel matrix over any linearly
ordered field, so it holds for the real numbers and the definitions can be run
exactly on the rationals. The Gaussian kernel and the derivative statements use
the real numbers.

## The problem, as the code poses it

1. Every column of `X` and the response `y` are centred and divided by their
   standard deviation (`sd()`, divisor `n - 1`). There is no intercept: the
   centring of `y` takes its place. Weights play no part in this step.
2. The kernel matrix `K` is built from the standardised rows. The default is
   the Gaussian kernel `exp(-‖a - b‖² / sigma)` (the divisor is `sigma`, not
   `2 sigma²`), with `sigma = sqrt(m * p)` by default, `m` the median squared
   distance between standardised rows (of 500 sampled rows when `n > 500`) and
   `p` the number of columns. `sigma` may be a vector, one width per column.
   The other kernels are `a'b` (`"linear"`) and `(a'b + poly_c) ^ d`
   (`"poly1"` to `"poly4"`).
3. The coefficients `c` (one per observation, `$coeffs`) solve
   `(K + lambda I) c = ys`. They minimise

       obj w K y lam c = Σ i, w i * (y i - (K c) i)² + lam * c' K c

   with `w = 1`. The penalty is `lambda` times `c' K c`, with no factor `1/2`
   or `1/n` anywhere. With `weights` (rescaled to mean one) the code solves
   `(D K D + lambda I) cs = D ys` for `D = diag(sqrt(w))` and reports
   `c = D cs`, which minimises the same objective with those weights.
4. `lambda`, when not given, is chosen by a golden-section search on the sum of
   squared leave-one-out residuals, computed without refitting as
   `Σ i, (c i / Gi i i)²` with `Gi = (K + lambda I)⁻¹`. `$Looe` is that sum
   times `sd(y)`.
5. `K` is decomposed once, `K = Q diag(d) Q'`; everything above is a sum over
   the eigenvalues, for every `lambda` tried.
6. A prediction is `mean(y) + sd(y) * Σ j, k(xs, Xs j) * c j` with `xs` the new
   row standardised by the training means and standard deviations.
   `$derivatives` are the partial derivatives of that function at the training
   rows.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `PSD K`, `PD K` | symmetric with `d' K d ≥ 0` (`> 0` for `d ≠ 0`) | |
| `obj w K y lam c`, `curv w K lam d` | the objective above; what a change `d` of the coefficients adds to it at the solution | what `krls()` minimises |
| `Stat w K y lam c` | `w i * (y i - (K c) i) = lam * c i` for all `i` | the linear system the code solves |
| `IsMin` | a global minimiser of `obj` | the fit |
| `coef Gi y` | `Gi y`, `Gi = (K + lam I)⁻¹` | `$coeffs`, `krls_solve_cpp()` |
| `looLoss Gi y`, `looCoef Gi y i` | `Σ i, (c i / Gi i i)²`; the fit without observation `i` | `Le`, `krls_loo_loss_cpp()`; `$Looe / sd(y)` |
| `postVar Gi kss ks` | `k(x,x) - k(x)' Gi k(x)` | `predict(type = "variance")`, `krls_posterior_var_cpp()` |
| `eigM Q a` | `Q diag(a) Q'` | `krls_vdvt_cpp()` |
| `eigCoef`, `eigGinvDiag`, `eigLooLoss` | coefficients, diagonal of `Gi` and leave-one-out loss as sums over the eigenvalues | `krls_solve_cpp()`, `krls_loo_loss_cpp()` |
| `effDf d lam`, `gcvLoss` | `Σ d / (d + lam)`; the GCV criterion | `$Neffective`; `krls_gcv_loss_cpp()` |
| `dot`, `sqdist` | inner product, squared distance | `krls_pairwise_sqdist_cpp()` |
| `linKer`, `polyKer c deg`, `gaussKer σ` | the kernels | `krls_kernel_cpp()`, `krls_kernel_pred_cpp()` |
| `kmat ker X`, `predS ker X c x` | kernel matrix; fitted function on the standardised scale | `$K`; `predict()` |
| `stdX μ s`, `stdY my sy`, `pred` | standardising; the prediction on the original scale | `krls.default()`, `predict.krls_rr()` |
| `gaussGrad`, `polyGrad`, `derivMat σ X K c` | gradient of the fitted function (standardised scale); the same at the training rows from `K` | `krls_deriv_cpp()`, `$derivatives` |
| `avgDeriv`, `derivU`, `varAvgDeriv` | average marginal effect; the vector `u` and the variance formula of the code | `$avgderivatives`, `krls_avg_deriv_var_cpp()` |
| `ridgeCoef B Φ y` | ridge coefficients `(Φ'Φ + lam I)⁻¹ Φ' y` on features `Φ` | `beta_coef` in `krls_nystrom_fit_cpp()` |
| `nysPhi C U r`, `nysAlpha U r β` | Nystrom features `C U diag(r)`; reported coefficients `U diag(r) β` | `Phi`, `alpha` in `krls_nystrom_fit_cpp()` |

## What is proved

The problem and its solution (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `obj_diff`, `obj_gap` | exact difference of the objective at two coefficient vectors; at a stationary point every other vector is worse by exactly `curv` of the difference |
| `isMin_of_stat`, `coef_isMin` | for `K` positive semidefinite, `w ≥ 0`, `lam ≥ 0`, a stationary point is a global minimiser; so `(K + lam I)⁻¹ y` minimises `‖y - K c‖² + lam c' K c` |
| `stat_one_iff`, `stat_iff`, `stat_coef`, `stat_one_iff_eq_coef` | stationarity is the linear system `(K + lam I) c = y` (with weights `(W K + lam I) c = W y`), whose only solution is `Gi y` |
| `fit_unique`, `coef_unique` | all minimisers have the code's fitted values (`lam > 0`); with `K` positive definite the minimiser is unique |
| `obj_near`, `curv_gi`, `curv_gi_le` | approximate solutions are nearly optimal: if `(K + lam I) c = y + e`, the objective exceeds its minimum by `e' K Gi e ≤ e' e` |
| `stat_twist`, `twist_inv`, `twist_inv_diag` | the `D K D` route for weights gives a stationary point of the weighted objective; `D T D⁻¹` is the inverse of `W K + lam I` when `T` is that of `D K D + lam I`, with the same diagonal |
| `hat_eq`, `fit_eq`, `resid_eq` | the smoother matrix `K Gi` is `1 - lam Gi`; residuals are `lam` times the coefficients |
| `loo_resid` | **the leave-one-out shortcut**: if `b` is the fit with observation `i` given weight zero, then `w i * (y i - (K b) i) * Hi i i = c i`, `Hi = (W K + lam I)⁻¹` (`lam ≠ 0`); without weights the residual is `c i / Gi i i` |
| `looCoef_stat`, `loo_resid_coef` | the fit without observation `i` exists and is `c - (c i / Gi i i) Gi e_i`; its residual at `i` is `c i / Gi i i` |
| `loo_hat` | the same number as residual over `1 - S i i` for the smoother matrix `S` |
| `ginv_diag_pos`, `PSD.add_smul_one` | `Gi i i > 0`, so the division is safe |
| `postVar_nonneg` | the posterior variance is `≥ 0` when the kernel matrix of the training rows plus the new point is positive semidefinite; the code's floor at zero only absorbs rounding |
| `PSD.mulVec_eq_zero`, `psd_of_factor` | `d' K d = 0` only if `K d = 0`; `Q diag(d) Q'` with `d ≥ 0` is positive semidefinite |

The eigen route (`Eigen.lean`), for `K = Q diag(d) Q'`, `Q Q' = 1`

| Theorem | Statement |
|---|---|
| `eig_inv`, `eig_coef`, `eig_coef_stat` | `Q diag(1 / (d + lam)) Q'` is `(K + lam I)⁻¹`; the code's coefficients `Q ((Q'y) / (d + lam))` are `Gi y` |
| `eig_ginv_diag`, `eig_looLoss` | the diagonal of `Gi` is `Σ k, Q i k² / (d k + lam)`; `krls_loo_loss_cpp()` computes `looLoss` |
| `eig_hat`, `eig_trace`, `eig_effDf` | the smoother matrix is `Q diag(d / (d + lam)) Q'` and its trace is `Σ d / (d + lam)` |
| `eig_vcov_c`, `eig_vcov_fitted` | `s2 Gi Gi = Q diag(s2 / (d + lam)²) Q'` and `K V K = Q diag(d² s2 / (d + lam)²) Q'`: the two matrices the code builds without touching `K` |
| `eig_rss` | the residual sum of squares is `Σ (lam / (d + lam))² (Q'y)²`, the numerator of the GCV criterion |
| `eig_psd`, `eig_quad` | non-negative eigenvalues give a positive semidefinite `K`; `u' Q diag(a) Q' u = Σ a (Q'u)²` |

Kernels, scales, marginal effects (`Kernel.lean`)

| Theorem | Statement |
|---|---|
| `sqdist_eq` | `‖a - b‖² = ‖a‖² + ‖b‖² - 2 a'b` |
| `linK_psd`, `poly1_psd` | the linear kernel matrix, and that of `poly1` for `poly_c ≥ 0`, are positive semidefinite |
| `gaussKer_symm`, `gaussKer_self`, `gaussKer_pos`, `gaussKer_le_one`, `gaussKer_lt_one`, `gaussKer_const` | the Gaussian kernel is symmetric, one on the diagonal, in `(0, 1]`, below one for distinct rows; with one width it is `exp(-‖a - b‖² / sigma)` |
| `predS_train` | predictions at the training rows are `K c` |
| `stdX_affine`, `sqdist_colAffine`, `dot_colAffine` | replacing column `k` by `a k * x + b k` (`a k ≠ 0`) changes the standardised column at most in sign, so all distances and inner products, hence every kernel matrix, are unchanged |
| `pred_y_affine` | replacing `y` by `a y + b` (`a ≠ 0`) replaces every prediction `p` by `a p + b` (fixed `lambda` and kernel) |
| `obj_rowEquiv`, `obj_fiber`, `predS_fiber` | the order of the rows does not matter; repeated rows are the same as distinct rows with summed weights and summed coefficients |
| `gauss_hasDerivAt`, `poly_hasDerivAt`, `lin_slope` | **the reported marginal effects are the partial derivatives of the fitted function**, for each kernel |
| `hasDerivAt_unstd` | on the original scale the derivative is `sd(y) / sd(x k)` times the standardised one |
| `derivMat_code`, `gaussGrad_train` | the form `X i k * (K c) i - (K diag(c) X) i k` the code evaluates |
| `avgDeriv_linear`, `varAvgDeriv_eq` | the average marginal effect is `a'c` with `a = 2 / (sigma n) * u`, and the reported variance is `a' Vc a` |

Features and the Nystrom route (`Nystrom.lean`)

| Theorem | Statement |
|---|---|
| `push_through` | `(Φ'Φ + lam I)⁻¹ Φ' = Φ' (ΦΦ' + lam I)⁻¹` |
| `ridge_dual`, `ridge_fit_dual`, `ridge_hat` | ridge regression on features `Φ` is kernel ridge with kernel matrix `ΦΦ'`: `β = Φ'c`, same fitted values, same smoother matrix. With `Φ` the standardised predictors: `krls(whichkernel = "linear")` is ridge regression |
| `ridge_loo` | the leave-one-out residuals `(y i - fit i) / (1 - S i i)` of `nystrom_loo_loss()` are `c i / Gi i i` of that kernel ridge problem |
| `nys_kernel`, `nys_winv`, `nys_psd` | the kernel matrix of the Nystrom features is `C W⁻¹ C'` (with `W` after the eigenvalue floor), positive semidefinite |
| `nys_fit`, `nys_alpha_dual`, `nys_pred` | fitted values are `C α`; `α = W⁻¹ C' c`; a prediction `k(x, Z) α` is the kernel ridge prediction with the approximate kernel `k(x, Z) W⁻¹ k(Z, x i)` |

Worked examples (`Golden.lean`, generated by `golden/krls.py`)

| Example | Data |
|---|---|
| `exA` | a `4 x 4` kernel matrix given by its eigendecomposition (unit diagonal, entries in `(0, 1]`), `lam = 1/2`: inverse, coefficients, optimality, the four leave-one-out residuals each proved equal to the residual of the fit without that observation, `looLoss` by both routes, effective degrees of freedom, GCV, both covariance matrices, Gaussian marginal effects with averages and variances |
| `exB` | `krls(whichkernel = "poly2", lambda = 1/2)` from raw data, 5 rows, 2 columns: means, standard deviations, kernel matrix with an `L D L'` factorisation (so it is positive semidefinite), coefficients, optimality, fitted values, predictions at 3 new rows, `Looe`, marginal effects, posterior variances, covariance of the coefficients |
| `exC` | `krls(whichkernel = "linear", weights =, lambda = 1)` with two identical rows: weighted stationarity, optimality, the fit without each observation, the weighted shortcut, `Looe`, slopes, predictions |
| `exD` | the Nystrom algebra for a given `C`, orthogonal `U` and `D`: features, `β`, `α`, fitted values, and agreement with kernel ridge on `C W⁻¹ C'` |

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-krls.R`:

* The engine (`krls_eig_cpp()`, `krls_solve_cpp()`, `krls_loo_loss_cpp()`,
  `krls_gcv_loss_cpp()`, `krls_vdvt_cpp()`, `krls_deriv_cpp()`,
  `krls_avg_deriv_var_cpp()`) must reproduce `exA`, and run on the data
  without observation `i` it must miss observation `i` by `c i / Gi i i`.
  `krls()` must reproduce `exB` and `exC` from the raw data, including
  `predict()` and `predict(type = "variance")`. `exD` is checked against the R
  copies of the definitions only (no function takes `C` and `W`).
* R copies of the definitions agree with `krls()` on random data with tied
  values and identical rows: standardisation, the default `sigma`, the kernel
  matrix for all six kernels and a vector `sigma`, coefficients, fitted
  values, `Looe`, the eigen route, `Neffective`, both covariance matrices,
  predictions, `se.fit`, posterior variance, marginal effects (also against
  numerical slopes of `predict()`), their averages and variances.
* The leave-one-out shortcut against refits by the engine, with and without
  weights; with weights `Looe` is `sd(y) * Σ w i * r i²`.
* The gap identity `obj_gap` for random changes, `obj_near`, the weighted
  stationarity condition, non-uniqueness of `c` with a singular (linear)
  kernel matrix.
* Linear-kernel `krls()` against the ridge closed form.
* `approx = "nystrom"`: `$coeffs`, fitted values and predictions equal the
  definitions and kernel ridge on `C W⁻¹ C'`; `Neffective` and `vcov_alpha`
  (`s2 A B Φ'Φ B A'`, `A = U diag(r)`) equal their formulas.
* Invariance to row order, to `a y + b` (also `a < 0`), to `a k x + b k`, and
  the repeated-rows statement of `obj_fiber`.

Things that are true but not proved here:

* The Gaussian kernel matrix, and those of `poly2` to `poly4` (for
  `poly_c ≥ 0`), are positive semidefinite. The optimality theorems take this
  as a hypothesis; `exB` proves it for its own matrix.
* The singular value decomposition the Nystrom route uses to solve its ridge
  problem, and the `nystrom_eps` floor.
* That `vcov.c` is the covariance of the coefficients under a noise model;
  only the algebra of the formulas is proved.

## Out of scope

* The golden-section search for `lambda`: its bracket (`L` from the effective
  degrees of freedom, `U`), its stopping rule (`|S1 - S2| ≤ tol`), and whether
  it finds the global minimum of the leave-one-out loss (it need not: the loss
  is not unimodal in general). What is proved is that the loss it evaluates is
  the true leave-one-out error.
* `lambda.method = "cv"` and `"mll"`, `cv.1se`; for `"gcv"` only the criterion
  is specified (`gcvLoss`, `eig_rss`), without the floor `1e-8`.
* `eigtrunc`, `loss = "logistic"`, `ard = "cheap"`, `tune`, `autotune`,
  bagging (`n.boot`), `varmod` and prediction intervals, `type = "prob"` and
  `"class"`, the formula interface, factor encoding, missing values.
* First differences for two-valued columns (`binary = TRUE`) and their
  variances: tested against `predict()`, not specified.
* The sampling of 500 rows for the default `sigma` when `n > 500`; the choice
  of Nystrom landmarks; the Nystrom `lambda` search.
* `R2`; `var.avgderivatives` for non-Gaussian kernels (the code returns `NA`).
* Floating-point rounding, the eigenvalue solver itself, threading.
* Lean's `x / 0` is `0`. The theorems assume what the code ensures: non-constant
  columns and `y` (`s k ≠ 0`, `sy ≠ 0`), `lam > 0`.

## Notes on the code

* With `weights`, the means, standard deviations and the default `sigma` are
  still unweighted. So `weights = c(3, 1, ...)` is not the same as repeating
  the first row three times, although at the level of the kernel matrix it is
  (`obj_fiber`).
* With `approx = "nystrom"` the arguments `lambda`, `L`, `U`, `tol`,
  `lambda.method = "cv"` and `eigtrunc` are ignored without a message, while
  the documentation says `L`/`U`/`tol` give an error. The test for it is
  skipped as a known issue.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/krls.py    # regenerates RR/Krls/Golden.lean and tests/testthat/data/lean-krls-golden.R
```
