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
   centring of `y` takes its place. With `weights` (rescaled to mean one,
   `w`) the centre is the weighted mean `Σ w x / n` and the scale the weighted
   standard deviation `sqrt(Σ w (x - m)² / (n - 1))`; equal weights give
   `mean()` and `sd()`.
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
   times `sd(y)`. With weights the loss is `Σ i, w i * r i²`, `r i` the
   residual of row `i` in the fit without it, and `sd(y)` is the weighted
   standard deviation of step 1. With `cluster` the residual of a row is
   taken in the fit without its whole cluster: for the rows `B` of a cluster
   the residuals are `(Gi[B, B])⁻¹ c[B]`, again without refitting, and the
   search and `$Looe` use the sum of their squares (times the weights, with
   weights).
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
| `dropW w S`, `onSet S e` | the weights with those of the rows in `S` set to zero (the fit without `S`); a vector set to zero outside `S` | |
| `IsBlockResid Gi y S e`, `lcoCoef Gi y S e` | `Σ k ∈ S, Gi j k * e k = c j` for `j ∈ S`; the fit without the rows in `S`, `c - Gi e_S` | `krls_lco_cpp()` |
| `clusterOf cl j`, `IsLcoResid Gi y cl e`, `lcoLoss e` | the rows of the cluster of row `j`; `e` solves the block system of every cluster; `Σ e i²` | `krls(cluster = )`: `.krls_lco_resid()`, `.krls_lco_loss()`; `$Looe / sd(y)` |
| `eigGinvBlock Q d lam j k` | `Σ m, Q j m * Q k m / (d m + lam)`, an entry of `Gi` | the block `krls_lco_cpp()` builds |
| `wnorm w` | the weights divided by their mean | `$weights` |
| `wmean w x`, `wss w x`, `wvar w x` | weighted mean; weighted sum of squares about it; the weighted variance `Σ wnorm i * (x i - m)² / (n - 1)` | `.krls_wscale()`; `$std` of a weighted fit |
| `fiberSum g v` | sums of `v` over the copies of each distinct row | |
| `Fit ker w X y lam μ s my sy c` | the whole fit: weighted means and standard deviations, weighted stationarity on the standardised data | `krls(X, y, weights = w, lambda = lam)` |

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

Leaving a cluster of rows out (`Block.lean`)

| Theorem | Statement |
|---|---|
| `lco_resid` | **the leave-cluster-out shortcut**, with weights: if `b` is the fit with the observations in `S` given weight zero, then `Σ k ∈ S, Hi j k * (w k * (y k - (K b) k)) = c j` for every `j ∈ S`, `Hi = (W K + lam I)⁻¹` (`lam ≠ 0`). Without weights the residuals are `(Gi_SS)⁻¹ c_S` |
| `loo_of_lco`, `dropW_singleton` | the leave-one-out shortcut `loo_resid` is the block of one row |
| `lcoCoef_stat`, `lco_resid_coef` | the fit without the rows in `S` exists and is `c - Gi e_S`, with `e` the solution of the block system; its residuals on `S` are `e` |
| `isBlockResid_singleton`, `lcoCoef_singleton` | for one row the system is `Gi i i * e i = c i` and the fit is `looCoef` |
| `PD.inv`, `block_unique` | the inverse of a positive definite matrix is positive definite, so the block system has one solution on `S` |
| `lco_honest`, `lco_unique` | **what `krls(cluster = )` minimises is the leave-cluster-out error**: if `e` solves the block system of every cluster, `e j` is the residual of row `j` in the fit without the cluster of `j`, and there is only one such `e` |
| `lco_eq_loo`, `lcoLoss_eq_looLoss` | with one row per cluster the residuals are `c i / Gi i i` and the loss is `looLoss` |
| `eig_ginv_block` | the entries of `Gi` as sums over the eigenvalues |
| `stat_twist_drop`, `lco_twist`, `lco_twist_sq` | with weights the code solves the block system of `(D K D + lam I)⁻¹` and `D y`; the solution is `sqrt(w j)` times the residual of row `j` in the weighted fit without the block, so its square is `w j * residual²` |
| `lco_hat`, `ridge_lco` | the smoother-matrix form of the Nystrom route, `Σ k ∈ S, (1 - H) j k * e k = y j - fit j`, has the same solutions as the block system of kernel ridge on `Φ Φ'` (`lam ≠ 0`) |

In `RR/Meep/InnerKrls.lean` the two rules are read as cross-validation inside
the learner (`oof` of `RR/Meep/Crossfit.lean`, with the rows or the clusters
as folds): `lco_inner_honest` and `nested_lco_honest` say that the
leave-cluster-out prediction of a row depends on no row of its cluster (nor,
inside `meep()`, on the outer fold); `loo_inner_leak` that leave-one-out does
not have that property.

Weights and repeated rows (`Weights.lean`)

| Theorem | Statement |
|---|---|
| `wmean_code`, `wvar_code` | the forms the code evaluates, `Σ wnorm x / n` and `Σ wnorm (x - m)² / (n - 1)`, are `wmean` and `wvar` |
| `wnorm_smul`, `wmean_smul`, `wvar_smul` | multiplying all weights by the same non-zero number changes none of them |
| `wmean_one`, `wvar_one` | with equal weights they are the mean and the variance with divisor `n - 1` |
| `wmean_fiber`, `wss_fiber`, `wvar_fiber` | data in which row `i` appears `cnt i` times (`N` rows, `n` distinct) have the mean of the distinct rows weighted by `cnt`, and their variance with divisor `N - 1` is the weighted variance times `N (n - 1) / (n (N - 1))`, the same factor for every column |
| `fit_fiber` | **repeated rows are weights, for the whole of `krls()`**: from the unweighted fit to the repeated data (kernel `ker'`, penalty `lam'`), the distinct rows with weights `cnt`, a kernel `ker` with `ker' (a / r) (b / r) = t * ker a b` (`r² = N (n - 1) / (n (N - 1))`) and penalty `lam' n / (N t)` have a `Fit` with the same means, standard deviations divided by `r`, coefficients `t r` times the summed coefficients of the copies, and the same prediction at every point |
| `gaussKer_rescale`, `linKer_rescale`, `polyKer_rescale` | the kernels that absorb `r`: Gaussian with `sigma` times `r²` (`t = 1`); linear (`t = 1 / r²`); polynomial with `poly_c` times `r²` (`t = 1 / (r²) ^ deg`) |

Two conversions appear in `fit_fiber` because the code rescales the weights to
mean one (so `lambda` is multiplied by `n / N`) and uses the divisor `n - 1`
with the number of rows it is given (so all standard deviations differ by the
one factor `r`, which the width of the kernel absorbs). A rule without them
would have to depend on the scale of the weights, which the documentation
rules out ("normalised to mean 1"); with `Σ w - 1` as divisor it would also
fail for weights that sum to one or less.

Worked examples (`Golden.lean`, generated by `golden/krls.py`)

| Example | Data |
|---|---|
| `exA` | a `4 x 4` kernel matrix given by its eigendecomposition (unit diagonal, entries in `(0, 1]`), `lam = 1/2`: inverse, coefficients, optimality, the four leave-one-out residuals each proved equal to the residual of the fit without that observation, `looLoss` by both routes, effective degrees of freedom, GCV, both covariance matrices, Gaussian marginal effects with averages and variances |
| `exB` | `krls(whichkernel = "poly2", lambda = 1/2)` from raw data, 5 rows, 2 columns: means, standard deviations, kernel matrix with an `L D L'` factorisation (so it is positive semidefinite), coefficients, optimality, fitted values, predictions at 3 new rows, `Looe`, marginal effects, posterior variances, covariance of the coefficients |
| `exC` | `krls(whichkernel = "linear", weights =, lambda = 1)` with two identical rows: the weighted means and standard deviations (which differ from the unweighted ones), the whole `Fit`, weighted stationarity, optimality, the fit without each observation, the weighted shortcut, `Looe`, slopes, predictions |
| `exD` | the Nystrom algebra for a given `C`, orthogonal `U` and `D`: features, `β`, `α`, fitted values, and agreement with kernel ridge on `C W⁻¹ C'` |
| `exE` | `exA`'s kernel matrix with rows `{0, 2}` and `{1, 3}` as clusters: the residuals from the two block systems, the two fits without a cluster (stationary with weight zero on it, equal to `lcoCoef`), their residuals, the blocks by the eigen route, the loss `125/16` (the leave-one-out loss is `2644/529`) |
| `exF` | `exC` (weights, two identical rows) with the identical rows in one cluster: the weighted fits without each cluster, their residuals, the weighted shortcut `lco_resid`, the loss `Σ w r²` |
| `exG` | `exD` (the Nystrom algebra) with clusters `{0, 1}`, `{2, 3}`, `{4}`: the residuals from the smoother-matrix form, proved to solve the block system of kernel ridge on `C W⁻¹ C'`, and the loss |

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
  weights; with weights `Looe` is `sd(y) * Σ w i * r i²`, `sd(y)` the weighted
  standard deviation.
* Leaving clusters out (`test-lean-krls.R`, `test-bug-059-krls-cluster.R`):
  the engine reproduces `exE` and, through `krls(weights =, cluster = )`,
  `exF`; the R copies reproduce `exG`. On random data the block formula equals
  real refits without each cluster, with and without weights and on the
  Nystrom route (kernel ridge on `C W⁻¹ C'`); `$Looe` is `sd(y)` times the sum
  of their squares (times the weights); the `lambda` chosen is no worse than a
  grid for that loss; one row per cluster gives the fit without `cluster` bit
  for bit; with exact copies in a cluster leave-one-out chooses a penalty
  more than twenty times smaller. `lambda.method = "cv"` deals whole clusters
  into its folds; `meep()` and `rr_tune()` hand every `krls` fit the clusters
  of its rows.
* Weights: `$std` of a weighted fit equals `wmean` and `sqrt(wvar)`; the fit,
  `predict()`, `se.fit` and the marginal effects use them; the scale of the
  weights does not matter; equal weights give the unweighted fit;
  `wvar_fiber` on repeated data; `fit_fiber` through `krls()` for the
  Gaussian, linear and `poly2` kernels (coefficients, fitted values,
  predictions, marginal effects), and that it fails with unweighted scales.
* The gap identity `obj_gap` for random changes, `obj_near`, the weighted
  stationarity condition, non-uniqueness of `c` with a singular (linear)
  kernel matrix.
* Linear-kernel `krls()` against the ridge closed form.
* `approx = "nystrom"`, with the penalty searched and with a supplied one
  (used as given), at fixed landmark rows: `$coeffs`, fitted values and
  predictions equal the definitions and kernel ridge on `C W⁻¹ C'`;
  `Neffective` and `vcov_alpha` (`s2 A B Φ'Φ B A'`, `A = U diag(r)`) equal
  their formulas; the loss its search evaluates is `looLoss` of that problem.
  `L`, `U` bound the search and `tol` stops it; within `[L, U]` the result is
  no worse than a grid; `lambda.method = "cv"`, `"gcv"`, `"mll"`, `eigtrunc`
  and `weights` are errors.
* The rest of the Nystrom route (`test-bug-058-krls-nystrom-args.R`): a
  bootstrap replicate of `n.boot` is kernel ridge on `C W⁻¹ C'` of the drawn
  rows, with the landmarks of the central fit; `predict()` averages the
  central fit and the replicates; `varmod`, `se.fit`
  (`sd(y)² k(x, Z) vcov_alpha k(Z, x)`) and prediction intervals equal their
  formulas, and with every row a landmark they equal the exact route's;
  `$Looe` is `sd(y)` times `looLoss` of that kernel ridge problem;
  `type = "class"`, the column names of `newdata` and `trace` work as on the
  exact route; `derivative = TRUE`, `ard`, a vector `sigma`, other kernels,
  the logistic loss and `type = "variance"` are errors.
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
  degrees of freedom, with a floor when `K` is singular, `U`), its stopping rule (`|S1 - S2| ≤ tol`), and whether
  it finds the global minimum of the leave-one-out loss (it need not: the loss
  is not unimodal in general). What is proved is that the loss it evaluates is
  the true leave-one-out error.
* `lambda.method = "cv"` and `"mll"`, `cv.1se`; for `"gcv"` only the criterion
  is specified (`gcvLoss`, `eig_rss`), without the floor `1e-8`.
* `eigtrunc`, `loss = "logistic"`, `ard = "cheap"`, `tune`, `autotune`,
  bagging (`n.boot`), `varmod` and prediction intervals, `type = "prob"` and
  `"class"`, the formula interface, factor encoding, missing values. (Bagging,
  `varmod`, `se.fit` and intervals on the Nystrom route are tested against
  their formulas, not specified in Lean.)
* With `cluster`: the folds of `lambda.method = "cv"` (they are dealt by
  `.rr_cluster_folds()`, specified in `RR/Meep/Inner.lean`); the logistic
  loss, whose leave-one-out deviance has no leave-cluster-out form here
  (`cluster` is an error with it unless `lambda.method = "cv"`). On the
  Nystrom route the landmarks are held fixed when a cluster is left out: a
  landmark that is a row of the cluster stays a landmark.
* First differences for two-valued columns (`binary = TRUE`) and their
  variances: tested against `predict()`, not specified.
* The sampling of 500 rows for the default `sigma` when `n > 500`; the choice
  of Nystrom landmarks; the Nystrom `lambda` search.
* `R2`; `var.avgderivatives` for non-Gaussian kernels (the code returns `NA`).
* Floating-point rounding, the eigenvalue solver itself, threading.
* Lean's `x / 0` is `0`. The theorems assume what the code ensures: non-constant
  columns and `y` (`s k ≠ 0`, `sy ≠ 0`), `lam > 0`.

## Notes on the code

* Fixed in 0.0.0.9107: with `weights` the means and standard deviations were
  unweighted, so no choice of `lambda` and `sigma` made `weights = c(3, 1, ...)`
  the fit to the data with the first row repeated three times. They are now
  `wmean` and `wvar`, and `fit_fiber` holds. A weighted fit stores them in
  `$std`; a fit without `$std` (unweighted, or saved by an older version)
  recomputes `mean()` and `sd()` from its stored data as before.
* Fixed in 0.0.0.9107: with `approx = "nystrom"` the arguments `lambda`, `L`,
  `U`, `tol`, `lambda.method = "cv"` and `eigtrunc` were ignored without a
  message. `lambda` is now used as given, `L`, `U`, `tol` are used by the
  search, and the other two are errors.
* Still true, and documented: the default `sigma` (a median over pairs of
  rows) and the leave-one-out choice of `lambda` count each row once whatever
  its weight, so at the defaults a weighted fit and the fit to repeated rows
  agree only approximately. `R2` is computed without the weights. First
  differences for two-valued columns are averaged without the weights.
* Fixed in 0.0.0.9108: `approx = "nystrom"` returned before `n.boot`,
  `varmod`, `trace` and `derivative` were looked at, and `predict()` on such a
  fit ignored `type = "class"` and the column names of `newdata`. `n.boot`
  now bags Nystrom fits (the landmarks of the central fit; only the rows are
  redrawn, so `landmark_seed` and `seed.cv` keep their meanings), `varmod`,
  `se.fit`, `interval = "pint"`, `type = "class"`, the column names and
  `trace` work as on the exact route, and `derivative = TRUE` given
  explicitly is an error: the route has no marginal effects, and left at its
  default the argument (and `binary`) is not used. The fit now has `$Looe`.
  Arguments of the Nystrom route, one by one, are in the table below.
* New in 0.0.0.9108: `cluster`. Before, inside `meep(cluster = )`, `krls`
  chose `lambda` by leave-one-row-out, so the other rows of a cluster informed
  the held-out prediction of a row (`RR.Meep.loo_inner_leak`). `meep()` and
  `rr_tune()` now pass the clusters of the rows of every fit. Not for a
  binomial nuisance (logistic loss), where the choice of `lambda` is still
  over the rows.
* `exD` cannot be run through `krls()`: a Gaussian kernel matrix of data has
  irrational entries. The package is tied to it through the R copies of the
  definitions, at a supplied `lambda` as well.

## The arguments of `krls()` with `approx = "nystrom"`

| Argument | On the Nystrom route |
|---|---|
| `X`, `y`, `data`, `subset`, `na.action`, `encoding`, `encoding_spec` | as on the exact route (handled before the routes part) |
| `sigma` | scalar or default: used; a vector: error |
| `lambda`, `L`, `U`, `tol` | used (0.0.0.9107) |
| `lambda.method` | `"loo"`; `"cv"`, `"gcv"`, `"mll"`: error |
| `lambda.grid`, `nfold`, `ncross`, `stratify`, `cv.1se` | belong to `lambda.method = "cv"`, which is an error; without it they are unused on both routes |
| `seed.cv` | the bootstrap samples of `n.boot`, as on the exact route |
| `eigtrunc`, `weights` | error |
| `vcov` | `vcov_alpha`, the covariance of the `m` coefficients; `se.fit` and intervals in `predict()` use it |
| `derivative` | explicit `TRUE`: error; default: not used (no marginal effects) |
| `binary` | concerns marginal effects only; not used, as on the exact route with `derivative = FALSE` |
| `varmod`, `n.boot` | used (0.0.0.9108) |
| `cluster` | used: whole clusters are left out (0.0.0.9108) |
| `ard = "cheap"`, `whichkernel` other than `"gaussian"`, `loss = "logistic"` | error (`ard.alpha`, `ard.cap`, `ard.imp`, `poly_c` belong to them) |
| `nystrom_m`, `landmarks`, `landmark_method`, `landmark_seed`, `nystrom_eps` | used |
| `tune`, `autotune` | the search by `rr_tune()`, as on the exact route (scored on folds, not by `Looe`) |
| `trace` | `> 1` prints the chosen `lambda` (0.0.0.9108); the golden-section progress of `> 2` is for the exact route |
| `nthreads`, `print.level` | as on the exact route |
| `predict()`: `se.fit`, `interval`, `level` | used (0.0.0.9108) |
| `predict()`: `type` | `"response"`, `"link"`, `"prob"`, `"class"` (0.0.0.9108); `"variance"` (and so `unscale`): error |
| `predict()`: column names of `newdata` | checked and put in the training order (0.0.0.9108) |

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/krls.py    # regenerates RR/Krls/Golden.lean and tests/testthat/data/lean-krls-golden.R
```
