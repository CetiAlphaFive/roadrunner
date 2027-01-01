# krls -- Kernel Regularized Least Squares.
#
# File layout:
#   1. krls()              -- S3 generic dispatch.
#   2. krls.formula()      -- formula -> matrix dispatch (mirrors ares.formula).
#   3. krls.default()      -- main fitter, mirrors KRLS::krls (Hainmueller and
#                             Hazlett 2014) numerically.  Returns an S3
#                             object of class c("krls_rr", "krls").
#   4. predict.krls_rr()   -- predictions on new data, optional fit SEs.
#                             Handles formula-side terms / factor expansion.
#   5. print.krls_rr()     -- compact one-screen summary.
#   6. summary.krls_rr()   -- richer summary with quartiles of marginal
#                             effects (mirrors KRLS::summary.krls layout).
#   7. .krls_lambdasearch  -- golden-section LOO lambda selector.
#   8. .krls_fd_binary     -- replace binary-column derivatives with
#                             finite-difference contrasts (mirrors
#                             KRLS::fdskrls).
#
# Conventions:
#   - Functions prefixed with `.` are internal helpers (not exported).
#   - The C++ engine is reached via Rcpp exports: krls_kernel_cpp,
#     krls_kernel_pred_cpp, krls_eig_cpp, krls_solve_cpp,
#     krls_loo_loss_cpp, krls_deriv_cpp, krls_avg_deriv_var_cpp,
#     krls_vsq_cpp (see src/krls.cpp).
#   - Output field names follow KRLS::krls (`coeffs`, `Looe`, `fitted`,
#     `sigma`, `lambda`, `R2`, `derivatives`, `avgderivatives`,
#     `var.avgderivatives`, `vcov.c`, `vcov.fitted`, `binaryindicator`)
#     so downstream code that consumed KRLS output works unchanged.
#
# Naming note: KRLS exports its own krls() with class "krls".  Loading
# both packages masks one or the other depending on attach order.  Use
# `roadrunner::krls()` or `KRLS::krls()` to disambiguate.

#' Kernel Regularized Least Squares
#'
#' Fits a Kernel Regularized Least Squares model with Gaussian kernel,
#' selecting the ridge penalty by leave-one-out cross-validation via the
#' closed-form identity of Hainmueller and Hazlett (2014).  Marginal
#' effects and their variances are computed by default and returned on
#' the original `(X, y)` scale.
#'
#' Three call styles are supported (mirrors `ares()`):
#'
#'   * `krls(X, y, ...)`  -- matrix / numeric interface (back-compatible).
#'   * `krls(y ~ x1 + x2 + ..., data = df, ...)` -- formula interface
#'     with factor expansion and derived terms (`I(x^2)`, `poly(x, 2)`,
#'     etc).
#'   * `krls(df, y, ...)` where `df` is a data frame with numeric +
#'     factor / character columns -- expands categorical columns via
#'     `model.matrix(~ ., df)` (treatment contrasts, intercept dropped).
#'
#' The numerical pipeline mirrors `KRLS::krls()` exactly:
#'
#' 1. `X` and `y` are standardised (column-centred, unit sd).
#' 2. The Gaussian kernel `K_ij = exp(-||x_i - x_j||^2 / sigma)` is built
#'    in parallel C++.
#' 3. `K` is eigendecomposed.  All subsequent solves use the
#'    eigen-basis closed forms, never inverting `K + lambda I` directly.
#' 4. `lambda` is selected by golden-section search on the closed-form
#'    LOO error sum, with the same `(L, U, tol)` bracket as `KRLS::krls`.
#' 5. Marginal effects use the closed-form identity
#'    `dy/dx_k = -(2/sigma) * (X_k * (K c) - K diag(c) X)_k`, computed
#'    without forming the `n x n` distance matrix.
#' 6. Output is unstandardised back to the original `(X, y)` scale.
#'
#' At a fixed `(sigma, lambda)`, fits agree with `KRLS::krls()` to
#' floating-point precision (typically `< 1e-12` on coefficients,
#' fitted values, and marginal effects for `n <= 1000`).  Wall-clock
#' time is roughly `6-10x` faster than `KRLS::krls()` at `n >= 500`
#' when marginal effects and variance estimates are requested.
#'
#' Memory scales as `O(n^2)`: the kernel and its squared eigenvector
#' matrix are both stored.  Expect about `0.4 * n^2 / 1e6` MB of
#' peak working memory (e.g. ~400MB at `n = 1000`, ~10GB at `n = 5000`).
#'
#' @param X A numeric matrix or data frame of predictors (`n x p`).
#'   Constant columns are rejected. Factor / character columns in a
#'   data frame are expanded via `model.matrix(~ ., x)` (treatment
#'   contrasts, intercept dropped). Missing values are handled via
#'   `na.action` (see below).
#' @param y A numeric response vector or single-column matrix.  Constant
#'   `y` is rejected.
#' @param data Used only by the formula method. A data frame containing
#'   the variables referenced by the formula.
#' @param subset Optional integer or logical vector restricting which
#'   rows of `data` / `X` are used for the fit. Mirrors the
#'   formula-method behaviour. When `X` is supplied directly
#'   (matrix or data frame), `subset` slices `X`, `y`, and `weights`
#'   immediately after input validation; `NULL` (default) is a no-op
#'   and back-compatible.
#' @param sigma Gaussian-kernel bandwidth.  Default `NULL`, which sets
#'   sigma via the geomean_p formula: `sqrt(median(d2) * p)` where `d2`
#'   are pairwise squared Euclidean distances on the standardised
#'   predictors and `p = ncol(X)`. May be supplied as a strictly positive
#'   scalar OR (since v0.0.0.9045) as a length-`ncol(X)` vector of
#'   per-feature lengthscales (manual ARD): the Gaussian kernel becomes
#'   `K_ij = exp(-sum_k (x_ik - x_jk)^2 / sigma_k)`. Vector form is
#'   incompatible with `approx = "nystrom"`, which gives an error. For per-feature `sigma`,
#'   lengthscales apply on the column-standardised predictor matrix
#'   used internally (a value of `1` corresponds to one unit of
#'   `sd(X[, k])`).
#' @param lambda Optional ridge penalty.  If `NULL` (default), selected
#'   by golden-section search on the LOO error. A supplied value is used as
#'   given, also with `approx = "nystrom"`.
#' @param derivative Logical.  If `TRUE` (default), compute pointwise
#'   marginal effects and their average per variable.  Requires `vcov`.
#'   `approx = "nystrom"` has no marginal effects: left at its default the
#'   argument is not used there (the fit has no `derivatives`), and
#'   `derivative = TRUE` given explicitly is an error.
#' @param binary Logical.  If `TRUE` (default), columns of `X` with
#'   exactly two unique values are treated as binary and their marginal
#'   effects are replaced by predicted-Y first differences (matches
#'   `KRLS::fdskrls`). Used only when marginal effects are computed.
#' @param vcov Logical.  If `TRUE` (default), compute the coefficient
#'   covariance and the variance of average marginal effects.
#' @param weights Optional vector of observation weights (length `n`,
#'   strictly positive). Internally normalised to mean 1, so their scale
#'   does not matter. They are case weights: the columns of `X` and `y` are
#'   centred and scaled by their weighted means and weighted standard
#'   deviations, and the fit minimises the weighted squared error (weighted
#'   KRLS via a `D K D` transform where `D = diag(sqrt(w))`). Whole-number
#'   weights act as numbers of copies of the rows, up to a conversion of
#'   `lambda` and `sigma`; see *Weights* in Details.
#'   `weights = rep(1, n)` is byte-identical to the unweighted path, and so
#'   are any equal weights up to rounding. Not available with
#'   `approx = "nystrom"`.
#' @param L,U Optional lower / upper bracket for the lambda search.  If
#'   `NULL`, defaults follow `KRLS::krls()`, except that `L` is at least
#'   `1.5e-8` times the largest eigenvalue of a singular kernel matrix (one
#'   with repeated rows, say): below that the fit is rounding error. With `approx = "nystrom"` they
#'   bound its leave-one-out search in the same way.
#' @param tol Tolerance for the lambda golden section.  Default `1e-6`
#'   (fixed, independent of `n`; was `1e-3 * n` in earlier versions).
#'   A fixed small tolerance gives 6-digit lambda precision regardless
#'   of sample size. Also the tolerance of the search of
#'   `approx = "nystrom"`.
#' @param eigtrunc Optional eigenvalue truncation cutoff in `(0, 1]`.
#'   When set, eigenvalues below `eigtrunc * max(d)` are dropped from
#'   the solve.  `NULL` (default) keeps all eigenvalues. Not available
#'   with `approx = "nystrom"` (an error).
#' @param lambda.method Lambda-selection rule. `"loo"` (default) uses
#'   the closed-form leave-one-out golden-section search; `"cv"`
#'   uses K-fold CV over a grid (`nfold > 0` required). `"gcv"` uses
#'   the closed-form generalised cross-validation criterion (Craven &
#'   Wahba 1979) using the same eigendecomposition; recommended when
#'   `n` is large or LOO behaves unstably. `"mll"` (since v0.0.0.9049)
#'   selects lambda by minimising the negative Type-II marginal log-
#'   likelihood in the same eigenbasis. `approx = "nystrom"` chooses
#'   lambda by leave-one-out error only: `"cv"`, `"gcv"` and `"mll"` give an
#'   error with it.
#' @param whichkernel Kernel choice. `"gaussian"` (default) preserves
#'   the full back-compatible Gaussian RBF kernel. `"linear"` uses the
#'   inner-product kernel `K_ij = x_i' x_j`. `"poly1"`, `"poly2"`,
#'   `"poly3"`, `"poly4"` use `K_ij = (x_i' x_j + poly_c)^d` with
#'   `d = 1..4`. Non-Gaussian kernels are incompatible with
#'   `approx = "nystrom"`, with `ard != "none"`, and with vector
#'   `sigma`; all error at fit time. `var.avgderivatives` is not
#'   defined for non-Gaussian kernels in this version (returns `NA`
#'   with a one-shot warning).
#' @param poly_c Polynomial kernel offset constant. Default `1.0`.
#'   Used only when `whichkernel` starts with `"poly"`.
#' @param lambda.grid Optional numeric vector of lambda candidates for
#'   `lambda.method = "cv"`. `NULL` (default) auto-generates a
#'   log-spaced grid in `[L, U]`.
#' @param nfold Number of CV folds for `lambda.method = "cv"`. `0` (default) disables CV.
#' @param ncross Number of CV repetitions (each builds a fresh fold
#'   partition). Default `NULL`, which means `1`.
#' @param stratify If `TRUE` (default), CV folds are quantile-
#'   stratified on `y`.
#' @param seed.cv Optional integer seed for the CV fold partition, and for
#'   the bootstrap samples of `n.boot`. R's random-number stream is left as
#'   it was.
#' @param cv.1se If `TRUE`, applies the one-standard-error rule when
#'   picking lambda under CV (smallest model within 1 SE of the
#'   minimum mean CV-MSE). Default `FALSE`.
#' @param autotune,autotune.grid,autotune.nthreads,autotune.speed,autotune.warmstart
#'   Deprecated: use `tune = TRUE`. `autotune = TRUE` gives a warning and runs that search,
#'   with `nfold` (5 if not given), `ncross` and `seed.cv` for its folds. `autotune.grid`
#'   still gives the values of `sigma` (of `poly_c` for a polynomial kernel) to compare;
#'   the other three are ignored.
#' @param varmod Residual variance model used to construct prediction
#'   intervals via `predict(..., interval = "pint")`. `"none"`
#'   (default) disables PIs; `"const"` uses a homoscedastic
#'   `sigma_hat` estimated from the training residuals: the square root of
#'   their sum of squares over `n` minus the effective degrees of freedom
#'   (`Neffective`). Also with `approx = "nystrom"`.
#' @param n.boot Number of bootstrap replicates for bagging. `0`
#'   (default) disables bagging. When `n.boot > 0`, prediction
#'   averages the fit and `n.boot` replicate fits, each to a bootstrap sample
#'   of the rows (drawn with `seed.cv`) with the `sigma` and `lambda` of the
#'   fit. With `approx = "nystrom"` every replicate is a Nystrom fit on the
#'   landmarks of the central fit (the same points; they are not drawn
#'   again), so `landmark_seed` fixes the landmarks and `seed.cv` the samples.
#' @param na.action How to handle missing values in the predictors, in
#'   both the formula and the matrix / data-frame interface. `"impute"`
#'   (default) fills a missing numeric value with the column's training
#'   median and a missing factor, character or logical value with the
#'   column's most frequent level (ties go to the first level); categorical
#'   values are filled before the factor columns are expanded. If anything
#'   was filled, the fit stores a fill value for every predictor
#'   (`$na.medians`, `$na.modes`) and `predict()` fills missing values in
#'   `newdata` the same way. `"omit"` drops the rows with any missing
#'   predictor, together with their `y` and `weights`. A fit that stored no
#'   fill values returns `NA`, with a warning, for each `newdata` row that
#'   has a missing value. Missing `y` is always an error.
#' @param encoding Factor/character encoding for a data.frame `X`.
#'   `"onehot"` (default) reproduces the legacy one-hot expansion
#'   byte-for-byte; `"means"`, `"integer"`, and `"auto"` route through
#'   the shared `rr_encode_factors()` encoder. Ignored for numeric-matrix
#'   and formula input.
#' @param encoding_spec Optional encoding recipe passed to
#'   `rr_encode_factors()`. When non-`NULL`, the encoder path is used even
#'   if `encoding = "onehot"`.
#' @param trace Integer. `0` is silent, `> 0` enables progress
#'   diagnostics (currently: prints chosen lambda when `> 1`,
#'   golden-section progress when `> 2`, the latter on the exact route
#'   only). Replaces `print.level`.
#' @param nthreads Integer. Number of threads to use for the C++ kernel
#'   build / decomposition. `0` (default) means use
#'   `RcppParallel::defaultNumThreads()`.
#' @param print.level Deprecated alias for `trace`. Prefer `trace`.
#' @param approx Either `"exact"` (default) or `"nystrom"`. The exact
#'   path runs the original O(n^3) eigendecomposition on the full kernel.
#'   `"nystrom"` replaces it with a low-rank Nystrom approximation
#'   anchored at `nystrom_m` landmarks, giving O(m^3) + O(n m^2) cost.
#'   At default `nystrom_m = ceiling(sqrt(n) * 3)` test RMSE is typically
#'   within +10% of exact on smooth DGPs.
#' @param nystrom_m Integer. Number of landmarks when `approx = "nystrom"`.
#'   Default `NULL` resolves to `ceiling(sqrt(n) * 3)` (e.g. n=2000 -> m=135,
#'   n=5000 -> m=213). Tuned empirically to keep test-set RMSE within +10%
#'   of exact on smooth DGPs.
#'   Ignored when `landmarks` is supplied explicitly.
#' @param landmarks NULL (default; auto-draw via `landmark_method`), an
#'   integer vector of row indices into X, or an m x d numeric matrix of
#'   landmark coordinates in the original X scale (auto-standardized
#'   internally using the training centers/scales).
#' @param landmark_method Either `"random"` (default; uniform subsample of
#'   training rows) or `"kmeans"` (Hartigan-Wong centers on standardized X;
#'   not bit-stable across R versions). Ignored when `landmarks` is supplied.
#' @param landmark_seed Optional integer seed for the local landmark draw.
#'   When supplied, uses `.with_seed()` to avoid disturbing the caller's
#'   global RNG state. Required for byte-identical fits across consecutive
#'   `krls(approx="nystrom")` calls.
#' @param nystrom_eps Numeric. Relative ridge floor applied to the
#'   landmark-kernel eigenvalues: `D_reg = max(D, nystrom_eps * max(D))`.
#'   Defaults to `1e-9`. Stabilizes the m x m eigendecomposition when
#'   landmarks are near-collinear; the fit object's
#'   `nystrom_diagnostics$floored_count` reports how many eigenvalues hit
#'   this floor (useful for tuning m).
#' @param ard Automatic ARD (per-feature lengthscale) selector. `"none"`
#'   (default) disables ARD selection; supply a scalar or length-`ncol(X)`
#'   vector `sigma` manually. `"cheap"` enables a two-pass orchestrator:
#'   pass 1 fits an isotropic anchor `krls()` at `sigma_anchor`, derives
#'   per-feature importance from the average marginal effects (or row-mean-
#'   square gradient, see `ard.imp`), and pass 2 refits with
#'   `s_k = sigma_iso * (median(imp) / imp_k)^ard.alpha` clipped to
#'   `[sigma_iso / ard.cap, sigma_iso * ard.cap]`. Incompatible with
#'   `approx = "nystrom"` and with a user-supplied vector `sigma`; both
#'   error at fit time.
#' @param ard.alpha Mapping exponent on the importance ratio. `0` reduces
#'   to isotropic; recommended range `[0.5, 2.0]`. Default `1.0`.
#' @param ard.cap Symmetric multiplicative ceiling on per-feature
#'   bandwidth: `s_k` is clipped to `[sigma_iso / ard.cap, sigma_iso *
#'   ard.cap]`. Prevents eigendecomposition collapse on near-zero
#'   importance features. Default `100`.
#' @param ard.imp Importance source for the cheap-tier mapping. `"avgderiv"`
#'   (default) uses `|avgderivatives[k]|`; `"vsq"` uses
#'   `mean(derivatives[, k]^2)`, a slightly more robust signal.
#' @param loss Loss function. `"ls"` (default) is kernel ridge least
#'   squares (the path through v0.0.0.9049). `"logistic"` minimises the
#'   binomial deviance plus `lambda * sum(coeffs^2)`, a ridge penalty on the
#'   kernel coefficients, by iteratively reweighted least squares (since
#'   v0.0.0.9050). Requires `y` strictly in `{0, 1}`. Incompatible with
#'   `approx = "nystrom"`, `lambda.method` in `c("gcv", "mll")`,
#'   `varmod != "none"`, and `predict(type = "variance")` — all error
#'   at fit / predict time.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param cluster Optional vector that names a cluster for each row (no
#'   missing values; with `subset`, one value per row of `X`, like `weights`).
#'   `lambda` is then chosen by the leave-cluster-out error instead of the
#'   leave-one-out error: every row is predicted by the fit without all rows
#'   of its cluster. Use it when rows of a cluster are dependent (repeated
#'   measurements, duplicated rows): the other rows of its cluster otherwise
#'   inform the held-out prediction of a row, the error is too low and too
#'   small a `lambda` is chosen. No refit is made; see *Clusters* in Details
#'   for the formula and its cost. `Looe` is then the leave-cluster-out sum.
#'   With `lambda.method = "cv"` whole clusters are dealt into the folds
#'   (also for `loss = "logistic"`, where this is the only use of `cluster`);
#'   `"gcv"` and `"mll"` leave no rows out and give an error with it.
#'   Available with `weights`, `approx = "nystrom"` and `ard = "cheap"`. At
#'   least two clusters are needed; one row per cluster is the default
#'   behaviour exactly. With `tune` the clusters are given to [rr_tune()],
#'   which keeps them together in its folds and hands every fit the clusters
#'   of its rows. `NULL` (default): rows are left out one at a time.
#'   [meep()] passes its `cluster` here.
#' @param ... Currently unused (caught for forward compatibility).
#'
#' @details
#' **Scale-aware sigma default (geomean_p anchor, v0.0.0.9041)**
#'
#' When `sigma = NULL`, roadrunner sets the Gaussian-kernel bandwidth using the
#' *geomean_p* formula: let `d2_ij = ||Xs_i - Xs_j||^2` be the pairwise squared
#' Euclidean distances on the standardised predictor matrix `Xs`; then
#' `sigma = sqrt(median({d2_ij : i < j}) * ncol(Xs))`.  This is the geometric
#' mean of the raw median heuristic and `p = ncol(X)`, and empirically lands in
#' the sweet spot between the two extremes.  At `n=500, p=10` on standardised
#' N(0,1) data it yields `sigma ~ 13.5`, versus `~ 18-19` for the raw median
#' and `10` for `KRLS::krls()`'s fixed default.
#'
#' **Why geomean_p**: a 15-DGP head-to-head vs `KRLS::krls()` (REQ-20260518-003,
#' iter-2) with the geomean_p anchor shows roadrunner **wins 12/15 DGPs, loses
#' 0/15, ties 3/15**.  The raw median anchor (v0.0.0.9040) won only 4/15 DGPs
#' because it over-smoothed locally nonlinear signals (exp-decay, interaction,
#' tanh-interaction, poly2) by selecting sigma ~2x too wide.  The geomean_p
#' anchor preserves scale-awareness (adapts to the actual data distribution,
#' unlike the hard-coded `sigma = p`) while avoiding over-smoothing.
#'
#' For `n > 500` the pairwise distance matrix is `O(n^2)`; to keep the default
#' cheap, a 500-row subsample is drawn with a fixed seed (`set.seed(2718)`) so
#' the result is deterministic within a session.
#'
#' **Tuning**
#'
#' `tune = TRUE` searches `sigma` and, when the data have more than one column, `ard.alpha`
#' among 0 (one width for all columns), 0.5 and 1 (a width for each column, `ard = "cheap"`);
#' `poly_c` for a polynomial kernel. Trials are scored by leave-one-out error. Of the
#' trials within 1% of the best, the one with the widest kernel is used: with little signal,
#' a very narrow kernel scores as well as any while it reproduces the training rows.
#'
#' **Clusters**
#'
#' With `cluster`, the loss the search for `lambda` minimises is the sum over
#' all rows of the squared residual of the row in the fit without its whole
#' cluster. Write `G = K + lambda I` and `c = G^-1 y` (the coefficients). For
#' the rows `B` of a cluster those residuals are `(G^-1[B, B])^-1 c[B]`: the
#' block of `G^-1` for the cluster, solved against its coefficients. For a
#' cluster of one row this is `c[i] / G^-1[i, i]`, the leave-one-out residual.
#' The blocks come from the eigendecomposition the fit already has, so one
#' evaluation costs about `n * sum(size^2)` operations over the clusters,
#' against `n^2` for leave-one-out: little more for small clusters, and up to
#' `n^3 / 4` when a cluster holds half the rows. With `weights` each squared
#' residual is multiplied by the weight of its row, as in `Looe` without
#' clusters. With `approx = "nystrom"` the fit left out of is kernel ridge on
#' the Nystrom kernel matrix, with the landmarks held fixed (a landmark that
#' is a row of the left-out cluster stays a landmark).
#'
#' `cluster` does not change the fit at a given `lambda` and `sigma`; it
#' changes which `lambda` is chosen, and `Looe`. The default `sigma` does not
#' depend on it.
#'
#' **Weights**
#'
#' With `weights`, write `w` for the weights divided by their mean. Each column
#' of `X`, and `y`, is centred at its weighted mean `m = sum(w * x) / n` and
#' divided by its weighted standard deviation
#' `sqrt(sum(w * (x - m)^2) / (n - 1))`; the coefficients then minimise
#' `sum(w * (ys - K c)^2) + lambda * sum(c * K c)` on the standardised data.
#' Multiplying all weights by a constant changes nothing, and equal weights
#' give the unweighted fit.
#'
#' Whole-number weights are numbers of copies. Let the data with row `i`
#' repeated `weights[i]` times have `N` rows, and
#' `kappa = N * (n - 1) / (n * (N - 1))`. The unweighted fit to the repeated
#' data with `sigma = s` and `lambda = l` and the weighted fit to the distinct
#' rows with `sigma = s * kappa` and `lambda = l * n / N` have the same
#' predictions and marginal effects. (For `whichkernel = "linear"` and
#' `"poly1"` to `"poly4"`, of degree `d`: `poly_c * kappa` and
#' `lambda = l * n / N * kappa^d`.) The conversion is there because the weights
#' are rescaled to mean one and both fits use the divisor `n - 1`, of their
#' own number of rows, in the standard deviations. The default `sigma` and the
#' leave-one-out choice of `lambda` count each row once, whatever its weight
#' (the left-out unit is a row with its whole weight), so at the defaults the
#' two fits agree only approximately.
#'
#' `Looe` is then `sd(y)` times the sum of `w[i]` times the squared
#' leave-one-out residual of row `i` on the standardised scale, with `sd(y)`
#' the weighted standard deviation. `R2` is computed without the weights.
#' Fits with unequal `weights` made before v0.0.0.9107 standardised without
#' the weights.
#'
#' @note
#' At a fixed `(sigma, lambda)` unweighted fits remain byte-identical to all earlier
#' versions of roadrunner KRLS.  The four defaults changed in v0.0.0.9040
#' (`sigma`, `tol` and two of tuning) only affect results
#' when those arguments are left at `NULL` / at their default.  Restore any
#' old default explicitly: `sigma = ncol(X)`, `tol = 1e-3 * nrow(X)`.
#'
#' The sigma anchor formula was refined in v0.0.0.9041 from the raw median
#' (`median(d2)`) to the geomean_p formula (`sqrt(median(d2) * p)`).  To
#' restore the v0.0.0.9040 median anchor, pass
#' `sigma = stats::median(as.numeric(stats::dist(scale(X)))^2)`.
#'
#' `approx = "nystrom"` is currently incompatible with observation
#' `weights`, with `eigtrunc`, with `lambda.method` other than `"loo"`, with
#' `ard = "cheap"`, a vector `sigma`, a kernel other than the Gaussian,
#' `loss = "logistic"`, an explicit `derivative = TRUE` and
#' `predict(type = "variance")`.
#' Each errors with a clear message. A supplied `lambda` is used
#' as given, and `L`, `U`, `tol` bound and stop its leave-one-out search as
#' on the exact route. `n.boot`, `varmod`, `cluster`, and in `predict()`
#' `se.fit`, `interval = "pint"` and every other `type`, work as on the exact
#' route. `vcov = TRUE` gives `vcov_alpha`, the covariance
#' of the m coefficients of the landmarks, not of n kernel
#' coefficients. The fit has `Looe` but no `K`, `derivatives`, `vcov.c` or
#' `vcov.fitted`.
#'
#' Since v0.0.0.9043 `krls()` supports an opt-in Nystrom low-rank
#' approximation via `approx = "nystrom"`. Replacing the full n x n
#' eigendecomposition with an m x m one (m = `nystrom_m`, default
#' `ceiling(sqrt(n) * 3)`) gives ~5x speedup at n=2000 and ~10x at
#' n=5000 with RMSE typically within +10% of the exact fit on smooth
#' DGPs. Landmarks default to a uniform random subsample of training
#' rows; pass `landmark_method = "kmeans"` for centroidal landmarks.
#' Fits are byte-identical at fixed `landmark_seed` and `seed.cv`.
#'
#' @return An object of S3 class `c("krls_rr", "krls")` with components
#'   mirroring `KRLS::krls()`: `K`, `coeffs`, `Looe`, `fitted`, `X`,
#'   `y`, `sigma`, `lambda`, `R2`, `derivatives`, `avgderivatives`,
#'   `var.avgderivatives`, `vcov.c`, `vcov.fitted`, `binaryindicator`.
#'   Fits also carry `call`, `factor_info` (data-frame input),
#'   `na.action`, `na.medians` and `na.modes`, and formula-method fits
#'   `terms` and `xlevels`, for downstream `predict()`, `update()`, and
#'   `model.matrix()` support.
#'
#'   `Looe` follows the `KRLS::krls()` scale convention: it is the sum
#'   of squared leave-one-out residuals on the *standardised* `y` scale
#'   multiplied by `sd(y)`, so its units are `[y^2 / sd_y] = [y]`.  This
#'   is preserved for downstream compatibility with code that consumed
#'   `KRLS::krls()` output; it is **not** the LOO MSE in raw-`y`
#'   squared units. With `weights` each squared residual is multiplied by
#'   its weight (rescaled to mean one) and `sd(y)` is the weighted standard
#'   deviation; see *Weights* in Details. With `cluster` the residuals are
#'   those of every row in the fit without its whole cluster (and the fit
#'   has `loo_unit = "cluster"`); see *Clusters* in Details.
#'
#' @references Hainmueller, J. and C. Hazlett (2014).  "Kernel
#'   Regularized Least Squares: Reducing Misspecification Bias with a
#'   Flexible and Interpretable Machine Learning Approach."  *Political
#'   Analysis* 22(2):143--168.
#'
#' @examples
#' set.seed(1)
#' n <- 100
#' X <- matrix(rnorm(n * 3), n, 3)
#' colnames(X) <- c("age", "income", "score")
#' y <- sin(X[, 1]) + 0.5 * X[, 2]^2 - 0.3 * X[, 3] +
#'   rnorm(n, sd = 0.2)
#'
#' fit <- krls(X, y)
#' fit
#' fit$avgderivatives           # average marginal effect per variable
#' summary(fit)
#'
#' ## Formula interface with mixed numeric + factor predictors.
#' df <- data.frame(age = X[, 1], income = X[, 2],
#'                  region = factor(sample(c("N", "S"), n, replace = TRUE)),
#'                  y = y)
#' fit_f <- krls(y ~ age + income + region, data = df)
#'
#' ## Predictions on new data with pointwise SEs.
#' Xnew <- matrix(rnorm(20 * 3), 20, 3)
#' colnames(Xnew) <- colnames(X)
#' pr <- predict(fit, Xnew, se.fit = TRUE)
#' head(pr$fit)
#' head(pr$se.fit)
#'
#' @export
krls <- function(X, ...) UseMethod("krls")

#' @rdname krls
#' @export
krls.formula <- function(X, data = NULL, subset = NULL, ..., y = NULL) {
  formula <- X
  if (is.null(data)) data <- environment(formula)
  cl <- match.call()

  # Reject offset() terms: KRLS has no GLM offset concept; absorbing into
  # the design silently would be wrong.
  pre_tt <- stats::terms(formula, data = data)
  if (length(attr(pre_tt, "offset"))) {
    stop("krls: offset() terms are not supported in the formula. ",
         "Subtract the offset from y before calling krls() if needed.",
         call. = FALSE)
  }

  # Build model frame with na.pass so krls.default applies its own
  # na.action. Subset is honoured via the lm()-style match.call() trick
  # so NSE resolves it against the caller's environment.
  mfcall <- match.call(expand.dots = FALSE)
  mfcall$y <- NULL
  mfcall[[1L]] <- quote(stats::model.frame)
  names(mfcall)[names(mfcall) == "X"] <- "formula"
  mfcall$`...` <- NULL
  mfcall$na.action <- quote(stats::na.pass)
  mf <- eval(mfcall, parent.frame())
  yv <- stats::model.response(mf)
  if (is.null(yv))
    stop("krls: response variable is missing from formula/data.")
  # Missing categorical values are handled in the model frame, before the
  # model matrix is built: filled with the most frequent level ("impute") or
  # marked for removal ("omit"). Missing numeric values go to krls.default.
  na_act <- match.arg(list(...)$na.action, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, cols = .rr_mf_predictors(mf), na.action = na_act,
                        prefix = "krls")
  mf <- nf$df
  mm <- .rr_model_matrix(attr(mf, "terms"), mf)
  has_int <- "(Intercept)" %in% colnames(mm)
  if (has_int) mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if (length(nf$na_rows) && ncol(mm)) mm[nf$na_rows, 1L] <- NA_real_
  if (nf$force) attr(mm, "rr_na_force") <- TRUE

  out <- krls.default(X = mm, y = as.numeric(yv), ...)
  out$na.modes <- nf$modes
  out$call <- cl
  tt <- attr(mf, "terms")   # with "predvars": poly(), scale(), ... keep their basis
  out$terms <- tt
  out$xlevels <- stats::.getXlevels(tt, mf)
  out
}

#' @rdname krls
#' @export
krls.default <- function(X, y,
                         sigma = NULL, lambda = NULL,
                         derivative = TRUE, binary = TRUE, vcov = TRUE,
                         weights = NULL, subset = NULL,
                         L = NULL, U = NULL, tol = NULL, eigtrunc = NULL,
                         lambda.method = c("loo", "gcv", "cv", "mll"),
                         lambda.grid = NULL,
                         nfold = 0L, ncross = NULL, stratify = TRUE,
                         seed.cv = NULL, cv.1se = FALSE,
                         autotune = FALSE, autotune.grid = NULL,
                         autotune.nthreads = NULL,
                         autotune.speed = c("balanced", "quality", "fast"),
                         autotune.warmstart = TRUE,
                         varmod = c("none", "const"),
                         n.boot = 0L,
                         na.action = c("impute", "omit"),
                         encoding = c("onehot", "means", "integer", "auto"),
                         encoding_spec = NULL,
                         approx = c("exact", "nystrom"),
                         nystrom_m = NULL,
                         landmarks = NULL,
                         landmark_method = c("random", "kmeans"),
                         landmark_seed = NULL,
                         nystrom_eps = 1e-9,
                         ard       = c("none", "cheap"),
                         ard.alpha = 1.0,
                         ard.cap   = 100,
                         ard.imp   = c("avgderiv", "vsq"),
                         whichkernel = c("gaussian", "linear",
                                          "poly1", "poly2", "poly3", "poly4"),
                         poly_c = 1.0,
                         loss = c("ls", "logistic"),
                         trace = NULL, nthreads = 0L,
                         print.level = NULL, tune = NULL, cluster = NULL, ...) {
  ## Marginal effects are not computed on the Nystrom route: asking for them
  ## there is an error (below); left at its default the argument is not used.
  derivative_given <- !missing(derivative)
  if (isTRUE(autotune) && !.tune_given(tune)) {
    tune <- .autotune_as_tune("krls", nfold, ncross, seed.cv)
    if (!is.null(autotune.grid))
      tune[c("space", "method")] <- list(.krls_grid_space(autotune.grid, match.arg(whichkernel)), "grid")
    if (!is.null(subset)) {
      X <- X[subset, , drop = FALSE]
      y <- if (is.null(dim(y))) y[subset] else y[subset, , drop = FALSE]
      if (!is.null(weights)) weights <- weights[subset]
      if (!is.null(cluster)) cluster <- cluster[subset]
      subset <- NULL
    }
  }
  if (.tune_given(tune)) {
    ## The search gets the clusters: it keeps them together in its folds and
    ## hands every fit the clusters of its rows (.tune_args()).
    if (!is.null(cluster)) {
      tune <- .tune_as_control(tune, "krls")
      if (is.null(tune$cluster)) tune$cluster <- cluster
      cluster <- NULL
    }
    return(.tune_from_fitter("krls", tune, match.call(), environment(), X, y, "X"))
  }
  # Set by krls.formula when a categorical value was imputed in the model
  # frame: the medians of every column are stored as well.
  na_force <- isTRUE(attr(X, "rr_na_force"))
  if (na_force) attr(X, "rr_na_force") <- NULL
  cl <- match.call()
  na.action <- match.arg(na.action)
  encoding <- match.arg(encoding)
  lambda.method <- match.arg(lambda.method)
  varmod <- match.arg(varmod)
  loss <- match.arg(loss)
  is_logistic <- identical(loss, "logistic")
  approx <- match.arg(approx)
  landmark_method <- match.arg(landmark_method)
  nystrom_eps <- .validate_nystrom_eps(nystrom_eps)
  ard <- match.arg(ard)
  ard.imp <- match.arg(ard.imp)
  whichkernel <- match.arg(whichkernel)

  ## Phase Q2 (v0.0.0.9049): map kernel name -> integer code for C++.
  ##   0 = Gaussian (default; back-compat byte-identical)
  ##   1 = Linear
  ##   2 = poly1, 3 = poly2, 4 = poly3, 5 = poly4
  kernel_type <- switch(whichkernel,
                        "gaussian" = 0L, "linear" = 1L,
                        "poly1" = 2L, "poly2" = 3L,
                        "poly3" = 4L, "poly4" = 5L)
  if (!is.numeric(poly_c) || length(poly_c) != 1L ||
      !is.finite(poly_c)) {
    stop("krls: poly_c must be a single finite numeric (got ",
         deparse(poly_c), ").", call. = FALSE)
  }
  poly_c <- as.numeric(poly_c)

  if (lambda.method == "gcv" && approx == "nystrom") {
    stop("krls: lambda.method = 'gcv' is not supported with approx = 'nystrom'.")
  }

  ## --- Phase Q2 validation gates -----------------------------------
  ## Non-Gaussian kernels are incompatible with ARD, vector sigma,
  ## Nystrom and MLL+Nystrom.
  if (whichkernel != "gaussian") {
    if (identical(approx, "nystrom"))
      stop("krls: approx = 'nystrom' is incompatible with whichkernel = '",
           whichkernel, "'. Use approx = 'exact'.", call. = FALSE)
    if (!identical(ard, "none"))
      stop("krls: ard = '", ard, "' is incompatible with whichkernel = '",
           whichkernel, "' (ARD is Gaussian-specific). Use ard = 'none'.",
           call. = FALSE)
    if (!is.null(sigma) && length(sigma) > 1L)
      stop("krls: vector sigma (per-feature lengthscales) is incompatible ",
           "with whichkernel = '", whichkernel,
           "' (Gaussian-only). Pass a scalar sigma or whichkernel = 'gaussian'.",
           call. = FALSE)
  }
  if (lambda.method == "mll" && identical(approx, "nystrom")) {
    stop("krls: lambda.method = 'mll' is not supported with approx = 'nystrom'.",
         call. = FALSE)
  }
  if (identical(approx, "nystrom")) {
    if (lambda.method == "cv")
      stop("krls: lambda.method = 'cv' is not available with approx = 'nystrom' ",
           "(its lambda is chosen by leave-one-out error, or supplied). ",
           "Use lambda.method = 'loo' or approx = 'exact'.", call. = FALSE)
    if (!is.null(eigtrunc))
      stop("krls: eigtrunc is not available with approx = 'nystrom'. ",
           "Use approx = 'exact'.", call. = FALSE)
  }

  ## --- Phase Q5 (v0.0.0.9050): logistic-loss compose-rule gates -----
  ## These fire ONLY when loss = "logistic" so the default loss = "ls"
  ## path is byte-identical to v9049.
  if (is_logistic) {
    if (identical(approx, "nystrom")) {
      stop("krls: loss = 'logistic' is not supported with approx = 'nystrom' ",
           "(deferred to a future phase). Use approx = 'exact'.",
           call. = FALSE)
    }
    if (identical(lambda.method, "gcv")) {
      stop("krls: loss = 'logistic' + lambda.method = 'gcv' is not supported ",
           "(Wahba 2-D extension deferred). Use 'loo' or 'cv'.",
           call. = FALSE)
    }
    if (identical(lambda.method, "mll")) {
      stop("krls: loss = 'logistic' + lambda.method = 'mll' is not supported ",
           "(Laplace approximation deferred to Q9). Use 'loo' or 'cv'.",
           call. = FALSE)
    }
    if (!identical(varmod, "none")) {
      stop("krls: loss = 'logistic' + varmod != 'none' is not meaningful ",
           "(residual variance model is LS-specific). Set varmod = 'none'.",
           call. = FALSE)
    }
  }

  ## --- Phase 2b/2.5: ARD composition guards (must run before pass 1) -
  # alpha = 0 gives every column the same width
  if (identical(ard.alpha, 0) || identical(ard.alpha, 0L)) ard <- "none"
  if (ard != "none") {
    if (identical(approx, "nystrom"))
      stop("krls: ard = '", ard, "' is incompatible with approx = 'nystrom'; ",
           "use approx = 'exact'.", call. = FALSE)
    if (!is.numeric(ard.alpha) || length(ard.alpha) != 1L ||
        !is.finite(ard.alpha) || ard.alpha < 0)
      stop("krls: ard.alpha must be a single finite non-negative number ",
           "(got ", deparse(ard.alpha), ").", call. = FALSE)
    if (!is.numeric(ard.cap) || length(ard.cap) != 1L ||
        !is.finite(ard.cap) || ard.cap <= 1)
      stop("krls: ard.cap must be a single finite number > 1 ",
           "(got ", deparse(ard.cap), ").", call. = FALSE)
  }

  ## --- print.level / trace harmonisation ---------------------------
  # Phase 8: `trace` is the canonical name (matches ares).  `print.level`
  # is kept as a deprecated alias for back-compat; we warn once if the
  # user supplies it AND it would shadow an explicit `trace`.
  if (!is.null(print.level)) {
    if (is.null(trace)) {
      trace <- print.level
    } else if (!identical(as.integer(trace), as.integer(print.level))) {
      warning("krls: both `trace` and `print.level` supplied; using `trace`.",
              " (`print.level` is deprecated; prefer `trace`.)",
              call. = FALSE)
    } else {
      warning("krls: `print.level` is deprecated; use `trace` instead.",
              call. = FALSE)
    }
  }
  if (is.null(trace)) trace <- 0L
  trace <- as.integer(trace)

  ## --- argument validation -----------------------------------------
  if (is.null(X) || is.null(y)) stop("X and y are required")
  if (is.factor(y) || is.character(y)) {
    stop("y must be numeric (got ",
         if (is.factor(y)) "factor" else "character", ")")
  }
  if (is.factor(X) || is.character(X)) {
    stop("X must be numeric (got ",
         if (is.factor(X)) "factor" else "character", ")")
  }

  ## --- subset (Phase Q1 / A7) --------------------------------------
  ## Mirrors the formula method's `subset` behaviour for the
  ## matrix/data.frame default method. Slice X, y, and weights up
  ## front so all downstream code (NA imputation, weight norm,
  ## standardisation, kernel) sees the same row set.
  if (!is.null(subset)) {
    if (is.logical(subset)) {
      n_X <- if (is.data.frame(X)) nrow(X) else NROW(X)
      if (length(subset) != n_X) {
        stop("krls: logical `subset` must have length nrow(X) (got ",
             length(subset), ", expected ", n_X, ").", call. = FALSE)
      }
      if (anyNA(subset))
        stop("krls: `subset` must not contain NA.", call. = FALSE)
      keep <- which(subset)
    } else if (is.numeric(subset)) {
      if (anyNA(subset) || any(!is.finite(subset)) ||
          any(subset != as.integer(subset))) {
        stop("krls: integer `subset` must be finite, non-NA, and integer-valued.",
             call. = FALSE)
      }
      keep <- as.integer(subset)
      n_X <- if (is.data.frame(X)) nrow(X) else NROW(X)
      if (any(keep < 1L) || any(keep > n_X)) {
        stop("krls: `subset` indices out of bounds (must be in 1:",
             n_X, ").", call. = FALSE)
      }
    } else {
      stop("krls: `subset` must be a logical or integer vector (got ",
           class(subset)[1L], ").", call. = FALSE)
    }
    if (is.data.frame(X)) {
      X <- X[keep, , drop = FALSE]
    } else {
      X <- X[keep, , drop = FALSE]
    }
    y <- if (is.matrix(y)) y[keep, , drop = FALSE] else y[keep]
    if (!is.null(weights)) weights <- weights[keep]
    if (!is.null(cluster)) {
      if (length(cluster) != n_X)
        stop("krls: cluster must have one value per row and no missing values.",
             call. = FALSE)
      cluster <- cluster[keep]
    }
  }

  ## --- data.frame factor / character expansion ---------------------
  ## Missing categorical values are filled with the most frequent level
  ## (or their rows marked for removal under na.action = "omit"), then
  ## factor / character columns are expanded with model.matrix (onehot) or
  ## encoded by rr_encode_factors(). Every row is kept; missing numeric
  ## values are handled by `.rr_na_action_x` below. See .rr_df_design().
  factor_info <- NULL
  encoding_info <- NULL
  na_modes <- NULL
  if (is.data.frame(X)) {
    dd <- .rr_df_design(X, na.action = na.action, encoding = encoding,
                        encoding_spec = encoding_spec, prefix = "krls")
    X <- dd$x
    factor_info <- dd$factor_info
    encoding_info <- dd$encoding_info
    na_modes <- dd$modes
    na_force <- na_force || dd$force
  }

  X <- as.matrix(X)
  y <- as.matrix(y)
  if (ncol(y) != 1L) {
    stop("y must be a vector or single-column matrix (got ", ncol(y),
         " columns)")
  }
  storage.mode(X) <- "double"
  storage.mode(y) <- "double"
  if (!is.numeric(X)) stop("X must be numeric")
  if (!is.numeric(y)) stop("y must be numeric")
  if (anyNA(y))      stop("krls: y contains missing data")

  ## --- na.action on numeric matrix ---------------------------------
  na_res <- .rr_na_action_x(X, y = y, weights = weights,
                            na.action = na.action, prefix = "krls",
                            min_rows = 3L, force_medians = na_force)
  ## --- cluster: codes 1..G, one per row kept -------------------------
  ## `cl_g` stays NULL without `cluster`, and when every row is a cluster of
  ## its own (leaving a cluster out is then leaving a row out).
  cl_g <- NULL
  if (!is.null(cluster)) {
    if (length(cluster) != nrow(X) || anyNA(cluster))
      stop("krls: cluster must have one value per row and no missing values.",
           call. = FALSE)
    if (!is.null(na_res$keep)) cluster <- cluster[na_res$keep]
    cl_g <- match(cluster, unique(cluster))
    n_cl <- max(cl_g)
    if (n_cl < 2L)
      stop("krls: `cluster` needs at least two clusters (got ", n_cl, "): the fit ",
           "without the only cluster has no rows.", call. = FALSE)
    if (n_cl == length(cl_g)) cl_g <- NULL
  }
  if (!is.null(cl_g)) {
    if (is_logistic && !(is.null(lambda) && lambda.method == "cv"))
      stop("krls: with loss = 'logistic', `cluster` is used by lambda.method = 'cv' ",
           "only (folds of whole clusters); its leave-one-out deviance has no ",
           "leave-cluster-out form.", call. = FALSE)
    if (is.null(lambda) && lambda.method %in% c("gcv", "mll"))
      stop("krls: lambda.method = '", lambda.method, "' leaves no rows out, so it ",
           "cannot use `cluster`. Use lambda.method = 'loo' or 'cv'.", call. = FALSE)
  }
  X <- na_res$x
  y <- as.matrix(na_res$y)
  weights <- na_res$weights
  na_medians <- na_res$na.medians

  if (var(as.vector(y)) == 0) stop("y is a constant (does not vary)")
  ## Phase Q5: logistic loss requires y in {0, 1}.
  if (is_logistic) {
    yvec <- as.numeric(y)
    uniq <- sort(unique(yvec))
    is_binary01 <- length(uniq) == 2L &&
      isTRUE(all.equal(uniq, c(0, 1), tolerance = 0)) &&
      all(yvec %in% c(0, 1))
    if (!isTRUE(is_binary01)) {
      stop("krls: loss = 'logistic' requires y to be binary with values ",
           "exactly in {0, 1}. Got values: ",
           paste(utils::head(uniq, 5), collapse = ", "),
           if (length(uniq) > 5L) ", ..." else "", ".",
           call. = FALSE)
    }
  }
  stopifnot(is.logical(derivative), is.logical(vcov), is.logical(binary))
  if (derivative && !vcov) {
    stop("derivative = TRUE requires vcov = TRUE")
  }
  n <- nrow(X); d <- ncol(X)
  if (n != nrow(y)) stop("nrow(X) not equal to length of y")

  ## --- weights validation (Phase 2) -------------------------------
  w_norm <- NULL
  if (!is.null(weights)) {
    if (!is.numeric(weights))
      stop("krls: weights must be numeric.")
    if (length(weights) != n)
      stop("krls: length(weights) (", length(weights),
           ") must equal nrow(X) (", n, ").")
    if (any(!is.finite(weights)))
      stop("krls: weights contain NA / NaN / Inf; all weights must be finite.")
    if (any(weights <= 0))
      stop("krls: weights must be strictly positive.")
    wm <- mean(weights)
    if (wm <= 0)
      stop("krls: weights mean is zero; cannot normalise.")
    w_norm <- as.numeric(weights) / wm
  }

  if (!is.null(eigtrunc)) {
    stopifnot(is.numeric(eigtrunc), length(eigtrunc) == 1)
    if (eigtrunc < 0 || eigtrunc > 1) {
      stop("eigtrunc must be in [0, 1]")
    }
    if (eigtrunc == 0) {
      eigtrunc <- NULL
      warning("eigtrunc = 0 is equivalent to NULL; ignoring")
    }
  }
  ## the sigma default is set AFTER standardisation (it needs Xs)
  ## Capture whether the user supplied these args so we know whether to
  ## compute sigma_anchor.
  sigma_user_null     <- is.null(sigma)
  ## Phase 2a (v0.0.0.9045): sigma accepts NULL, a positive scalar, OR a
  ## length-ncol(X) positive vector (manual ARD lengthscales). Vector
  ## form must be finite and strictly positive elementwise.
  if (!is.null(sigma)) {
    if (!is.numeric(sigma))
      stop("krls: sigma must be NULL, a positive scalar, or a length-",
           "ncol(X) positive vector (got non-numeric).", call. = FALSE)
    if (anyNA(sigma) || any(!is.finite(sigma)))
      stop("krls: sigma must be finite (no NA / NaN / Inf).", call. = FALSE)
    if (any(sigma <= 0))
      stop("krls: sigma must be strictly positive (every element > 0).",
           call. = FALSE)
    if (length(sigma) != 1L && length(sigma) != ncol(X))
      stop("krls: sigma must have length 1 or ncol(X) (got length ",
           length(sigma), ", ncol(X) = ", ncol(X), ").", call. = FALSE)
    ## Reject ARD + Nystrom up front (Phase 2a scope).
    if (length(sigma) > 1L && identical(approx, "nystrom"))
      stop("krls: approx = 'nystrom' does not yet support per-feature sigma ",
           "(ARD); use approx = 'exact'.", call. = FALSE)
    ## Phase 2b: cheap-tier ARD owns sigma_vec; reject user-vector + cheap.
    if (length(sigma) > 1L && ard != "none")
      stop("krls: ard = 'cheap' selects sigma_vec internally; ",
           "do not also pass a vector sigma.", call. = FALSE)
  }
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(d))

  ## --- nthreads (Phase 8) -----------------------------------------
  nthreads <- as.integer(nthreads)
  if (is.na(nthreads) || nthreads < 0L) nthreads <- 0L
  nthreads_eff <- if (nthreads <= 0L)
    RcppParallel::defaultNumThreads() else nthreads
  RcppParallel::setThreadOptions(numThreads = nthreads_eff)

  ## --- standardise -------------------------------------------------
  X.init     <- X
  ## With weights that are not all equal the means and standard deviations
  ## are the weighted ones (.krls_wscale); otherwise mean() and sd() as before.
  std_w <- if (!is.null(w_norm) && any(weights != weights[1L]))
    .krls_wscale(X.init, y, w_norm)
  X.init.sd  <- if (is.null(std_w)) apply(X.init, 2L, sd) else std_w$X_sds
  if (any(X.init.sd == 0)) {
    const <- which(X.init.sd == 0)
    stop("at least one column in X is a constant, please remove the constant(s): ",
         .rr_name_list((colnames(X) %||% paste("column", seq_len(ncol(X))))[const]))
  }
  y.init      <- y
  ## Phase Q5: under logistic, y stays on {0, 1}. Set sentinel mean/sd
  ## so existing predict plumbing doesn't have to special-case.
  if (is_logistic) {
    y.init.sd   <- 1.0
    y.init.mean <- 0.0
  } else {
    y.init.sd   <- if (is.null(std_w)) apply(y.init, 2L, sd) else std_w$y_sd
    y.init.mean <- if (is.null(std_w)) mean(y.init) else std_w$y_mean
  }
  Xs <- scale(X.init, center = if (is.null(std_w)) TRUE else std_w$X_means,
              scale = X.init.sd)
  if (is_logistic) {
    ys <- as.numeric(y.init)
  } else {
    ys <- scale(y.init, center = y.init.mean, scale = y.init.sd)
    ys <- as.numeric(ys)
  }
  ## drop attributes for clean C++ handoff
  Xs <- matrix(Xs, n, d, dimnames = list(NULL, colnames(X)))

  ## --- scale-aware sigma anchor (Fix 1 + Fix 4) --------------------
  ## Compute sigma_anchor (median pairwise sq. dist on Xs) when the user
  ## did not supply sigma.
  ## Phase Q2: skip the anchor entirely for non-Gaussian kernels; the
  ## bandwidth is meaningless for linear/poly. Assign a sentinel scalar
  ## so the rest of the plumbing (sigma_vec broadcast, fit list) stays
  ## happy without exercising the kernel-distance code path.
  sigma_anchor <- NULL
  if (whichkernel == "gaussian") {
    if (sigma_user_null) sigma <- sigma_anchor <- .krls_sigma_anchor(Xs)
  } else {
    ## Non-Gaussian: sigma is unused by the kernel build. Use a benign
    ## scalar 1.0 sentinel so the sigma_vec broadcast path below works.
    sigma <- 1.0
    sigma_user_null <- FALSE
  }
  ## (non-NULL sigma already validated above)

  ## --- Phase 2b: cheap-tier ARD orchestrator -----------------------
  ## When ard != "none", run a pass-1 isotropic anchor fit, derive
  ## per-feature importances, map to sigma_vec, and replace `sigma` so
  ## the rest of krls.default() proceeds as a vector-sigma path.
  ## Pass 1 forces ard = "none" to prevent infinite recursion.
  ard_state <- list(kind = "none", alpha = NA_real_, cap = NA_real_,
                    imp = NA_character_, pass1_sigma = NA_real_,
                    pass1_importance = NULL)

  if (ard == "cheap") {
    pass1_sig <- if (sigma_user_null) as.numeric(sigma_anchor)
                 else as.numeric(sigma)[1L]

    cheap_res <- .krls_run_cheap_ard(
      X.init = X.init, y.init = y.init,
      pass1_sig = pass1_sig,
      ard.alpha = ard.alpha, ard.cap = ard.cap, ard.imp = ard.imp,
      w_norm = w_norm,
      na.action = na.action, trace = trace, nthreads = nthreads,
      loss = loss, cluster = if (!is_logistic) cl_g
    )
    sigma <- cheap_res$sigma_vec
    sigma_user_null <- FALSE
    ard_state <- cheap_res$ard_state
  }

  ## --- Phase 2a: broadcast sigma to length-p sigma_vec --------------
  ## sigma may be NULL-resolved scalar, user scalar, or user length-p
  ## vector at this point. Always materialise length-p sigma_vec for the
  ## C++ engine. sigma_kind == "scalar" iff all elements are equal
  ## (bit-exact); the v0.0.0.9044 FP path is preserved by the kernel
  ## worker's constant-vector fast branch.
  if (length(sigma) == 1L) {
    sigma_vec    <- rep(as.numeric(sigma), d)
    sigma_kind   <- "scalar"
    sigma_scalar <- as.numeric(sigma)[1L]
  } else {
    sigma_vec    <- as.numeric(sigma)
    ## Tolerate user passing a "scalar broadcast as length-p" (all-equal).
    if (all(sigma_vec == sigma_vec[1L])) {
      sigma_kind   <- "scalar"
      sigma_scalar <- sigma_vec[1L]
    } else {
      sigma_kind   <- "ard"
      sigma_scalar <- NA_real_
    }
  }
  names(sigma_vec) <- colnames(X)

  ## --- weighted-LS transform (Phase 2) ------------------------------
  # Solve a *weighted* KRLS by applying D = diag(sqrt(w)) on both sides
  # of K. The closed-form fit on D K D with target D ys recovers the
  # weighted normal equations
  #   (K W K + lambda K) c = K W y   <=>   (K + lambda K^-1) c = W y
  # in the standardised space. Coefficients are returned in the
  # original (un-D-twisted) basis: c_final = D c_solve so that
  # K %*% c_final == K_w %*% c_solve and yhat is on the un-weighted
  # scale (n x 1 prediction on the training X). When weights = rep(1, n)
  # this collapses byte-identically to the unweighted path (sqw is the
  # vector of ones; D is the identity).
  if (!is.null(w_norm)) {
    sqw <- sqrt(w_norm)
  } else {
    sqw <- NULL
  }

  ## --- Nystrom routing (Phase 2 T4) ---------------------------------
  if (identical(approx, "nystrom")) {
    if (!is.null(w_norm)) {
      stop("krls: approx = 'nystrom' does not yet support `weights`.",
           call. = FALSE)
    }
    if (derivative_given && isTRUE(derivative))
      stop("krls: marginal effects (derivative = TRUE) are not available with ",
           "approx = 'nystrom'. Leave `derivative` out or use approx = 'exact'.",
           call. = FALSE)
    X_means_loc <- colMeans(X.init)
    X_sds_loc   <- X.init.sd
    lm <- .resolve_landmarks(landmarks, landmark_method, nystrom_m,
                             Xs, X_centers = X_means_loc,
                             X_scales = X_sds_loc,
                             landmark_seed = landmark_seed)
    Z_std <- lm$matrix

    lambda_args_nys <- list(
      tol = 1e-6, L0 = .Machine$double.eps,
      L_step = 10.0, U_start_from_n = TRUE
    )
    ## A supplied `lambda` is used as given; `L`, `U`, `tol` replace the
    ## bounds and the stopping tolerance of the leave-one-out search (as on
    ## the exact route). With none of them the list is as before.
    if (!is.null(lambda)) {
      stopifnot(is.numeric(lambda), length(lambda) == 1, lambda > 0)
      lambda_args_nys$lambda <- as.numeric(lambda)
    } else {
      if (!is.null(tol)) {
        stopifnot(is.numeric(tol), length(tol) == 1, tol > 0)
        lambda_args_nys$tol <- as.numeric(tol)
      }
      if (!is.null(L)) {
        stopifnot(is.numeric(L), length(L) == 1, L >= 0)
        lambda_args_nys$L <- as.numeric(L)
      }
      if (!is.null(U)) {
        stopifnot(is.numeric(U), length(U) == 1, U > 0)
        lambda_args_nys$U <- as.numeric(U)
      }
    }
    ## With `cluster` the search (and `Looe`) leave whole clusters out.
    if (!is.null(cl_g)) lambda_args_nys$cluster <- as.integer(cl_g)

    nys <- krls_nystrom_fit_cpp(
      Xs, Z_std, ys, sigma, lambda_args_nys,
      nystrom_eps, compute_vcov = isTRUE(vcov)
    )

    yfitted_nys <- as.numeric(nys$fitted_std) * as.numeric(y.init.sd) +
                     y.init.mean

    fit <- list(
      coeffs    = nys$coeffs,
      fitted    = yfitted_nys,
      X         = X.init,
      y         = y.init,
      sigma     = sigma,
      lambda    = nys$lambda,
      X_means   = X_means_loc,
      X_sds     = X_sds_loc,
      y_mean    = y.init.mean,
      y_sd      = as.numeric(y.init.sd),
      whichkernel = whichkernel,
      kernel_type = kernel_type,
      poly_c      = poly_c,
      approx    = "nystrom",
      landmarks = Z_std,
      landmark_indices = lm$indices,
      landmark_method  = lm$method_used,
      nystrom_m        = nys$nystrom_m,
      nystrom_eps      = nystrom_eps,
      W_eigen          = nys$W_eigen,
      Dinvsqrt         = nys$Dinvsqrt,
      Sigma2           = nys$Sigma2,
      vcov_alpha       = if (isTRUE(vcov)) nys$vcov_alpha else NULL,
      nystrom_diagnostics = list(
        floored_count = nys$floored_count,
        D_min_raw     = nys$D_min_raw,
        D_max_raw     = nys$D_max_raw
      )
    )

    fit$R2 <- 1 - sum((as.numeric(y.init) - yfitted_nys)^2) /
                  sum((as.numeric(y.init) - mean(as.numeric(y.init)))^2)
    ## As on the exact route: the sum of squared leave-one-out (with `cluster`,
    ## leave-cluster-out) residuals of the standardised y, times sd(y).
    fit$Looe <- nys$loo_loss * as.numeric(y.init.sd)
    if (!is.null(cl_g)) fit$loo_unit <- "cluster"
    if (trace > 1)
      cat("Lambda that minimizes Loo-Loss is:", round(nys$lambda, 5), "\n", sep = "")

    ## Phase Q1 / A3: Nystrom effective df from Phi spectrum.
    fit$Neffective <- if (!is.null(nys$Sigma2))
      sum(as.numeric(nys$Sigma2) / (as.numeric(nys$Sigma2) + nys$lambda))
      else NA_real_
    ## Phase Q1 / A8: track binary y for predict(type = "prob").
    fit$binary_y     <- length(unique(as.numeric(y.init))) == 2L

    fit$call         <- cl
    fit$na.action    <- na.action
    fit$na.medians   <- na_medians
    fit$na.modes     <- na_modes
    fit$factor_info  <- factor_info
    fit$encoding_info <- encoding_info

    ## Residual variance model, as on the exact route: the effective degrees
    ## of freedom are the trace of the smoother matrix (`Neffective`).
    if (varmod != "none") {
      df_eff_nys <- max(n - fit$Neffective, 1)
      fit$varmod <- list(
        type      = varmod,
        sigma_hat = sqrt(sum((as.numeric(y.init) - yfitted_nys)^2) / df_eff_nys),
        effdf     = fit$Neffective,
        df        = df_eff_nys
      )
    }

    ## Bagging, as on the exact route: every replicate is the fit to a
    ## bootstrap sample of the rows with the sigma and lambda of the central
    ## fit, standardised by its own means and standard deviations. The
    ## landmarks are those of the central fit (the same points of X-space), so
    ## nothing but the rows is drawn: `landmark_seed` fixes the landmarks and
    ## `seed.cv` the samples.
    n_boot <- as.integer(n.boot)
    if (is.na(n_boot) || n_boot < 0L) n_boot <- 0L
    if (n_boot > 0L) {
      if (!is.null(seed.cv)) {
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
          old_seed_b <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
          on.exit(assign(".Random.seed", old_seed_b, envir = globalenv()), add = TRUE)
        } else {
          on.exit(rm(list = ".Random.seed", envir = globalenv()), add = TRUE)
        }
        set.seed(as.integer(seed.cv) + 31337L)
      }
      Z_raw <- sweep(sweep(Z_std, 2L, X_sds_loc, `*`), 2L, X_means_loc, `+`)
      args_b <- list(tol = 1e-6, L0 = .Machine$double.eps, L_step = 10.0,
                     U_start_from_n = TRUE, lambda = as.numeric(nys$lambda))
      boot_reps <- vector("list", n_boot)
      idx_list  <- vector("list", n_boot)
      for (b in seq_len(n_boot)) {
        idx <- sample.int(n, n, replace = TRUE)
        idx_list[[b]] <- idx
        X_b <- X.init[idx, , drop = FALSE]
        y_b <- as.numeric(y.init)[idx]
        mu_b <- colMeans(X_b)
        sd_b <- apply(X_b, 2L, sd)
        if (any(sd_b == 0))
          stop("at least one column in X is a constant, please remove the constant(s): ",
               .rr_name_list(colnames(X)[sd_b == 0]))
        if (var(y_b) == 0) stop("y is a constant (does not vary)")
        ym_b <- mean(y_b)
        ys_sd_b <- sd(y_b)
        Xs_b <- matrix(scale(X_b, center = mu_b, scale = sd_b), n, d)
        Z_b  <- matrix(scale(Z_raw, center = mu_b, scale = sd_b), nrow(Z_raw), d)
        f_b <- krls_nystrom_fit_cpp(Xs_b, Z_b, (y_b - ym_b) / ys_sd_b, sigma, args_b,
                                    nystrom_eps, compute_vcov = FALSE)
        boot_reps[[b]] <- list(coeffs = f_b$coeffs, landmarks = Z_b,
                               X_means = mu_b, X_sds = sd_b,
                               y_mean = ym_b, y_sd = ys_sd_b,
                               sigma = sigma, lambda = f_b$lambda)
      }
      fit$boot <- list(replicates = boot_reps, n.boot = n_boot, idx = idx_list)
    }

    class(fit) <- c("krls_rr", "krls")
    return(fit)
  }

  ## --- kernel + eigendecomposition ---------------------------------
  ## Phase Q2: polymorphic dispatch via (kernel_type, poly_c). When
  ## kernel_type == 0 the C++ worker takes the byte-identical Gaussian
  ## fast path (constant-sigma or ARD per-feature divide); other types
  ## skip sigma_vec entirely and use the inner-product code path.
  K <- krls_kernel_cpp(Xs, sigma_vec, kernel_type, poly_c)
  if (is_logistic) {
    ## Phase Q5: logistic-loss IRLS branch. Eig of K is NOT needed for
    ## IRLS (only for bracketing lambda in .krls_logistic_lambdasearch).
    ## Plumbs through the post-solve assembly below via the `is_logistic`
    ## flag (LS-only branches like vcov / sigma2 / varmod are skipped).
    out <- .krls_logistic_fit_block(
      K = K, ys = ys, y.init = y.init, X.init = X.init, Xs = Xs,
      sigma_scalar = sigma_scalar, sigma_vec = sigma_vec,
      sigma_kind = sigma_kind, whichkernel = whichkernel,
      kernel_type = kernel_type, poly_c = poly_c,
      lambda = lambda, lambda.method = lambda.method,
      lambda.grid = lambda.grid,
      nfold = nfold, ncross = ncross, stratify = stratify,
      seed.cv = seed.cv, cv.1se = cv.1se,
      vcov = vcov, derivative = derivative, binary = binary,
      w_norm = w_norm,
      ard_state = ard_state,
      n = n, d = d, trace = trace, na.action = na.action,
      na.medians = na_medians, factor_info = factor_info,
      encoding_info = encoding_info, cl = cl,
      y = y, nthreads = nthreads_eff,
      X.init.sd = X.init.sd, cluster = cl_g
    )
    out$na.modes <- na_modes
    if (!is.null(std_w)) out$std <- std_w
    ## Bagging (logistic) below the main return path; reuse same loop.
    n_boot <- as.integer(n.boot)
    if (is.na(n_boot) || n_boot < 0L) n_boot <- 0L
    if (n_boot > 0L) {
      out <- .krls_bag_logistic(out, X = X, y = y, w_norm = w_norm,
                                n_boot = n_boot,
                                whichkernel = whichkernel, poly_c = poly_c,
                                kernel_type = kernel_type,
                                na.action = na.action, seed.cv = seed.cv,
                                nthreads = nthreads)
    }
    return(out)
  }
  if (!is.null(sqw)) {
    # Twist the kernel: K_w = D K D
    K_w <- K * tcrossprod(sqw)
    eo <- krls_eig_cpp(K_w)
    dvals <- as.numeric(eo$values)
    V     <- eo$vectors
    ys_w  <- sqw * ys
    Vty   <- as.numeric(crossprod(V, ys_w))
    yty   <- sum(ys_w^2)
  } else {
    eo <- krls_eig_cpp(K)
    dvals <- as.numeric(eo$values)
    V     <- eo$vectors
    Vty   <- as.numeric(crossprod(V, ys))
    yty   <- sum(ys^2)
  }

  ## --- eigentruncation handling (optional) -------------------------
  if (!is.null(eigtrunc)) {
    lastkeeper <- max(which(dvals >= eigtrunc * dvals[1L]))
    lastkeeper <- max(1L, lastkeeper)
    if (lastkeeper < length(dvals)) {
      dvals <- dvals[seq_len(lastkeeper)]
      V     <- V[, seq_len(lastkeeper), drop = FALSE]
      Vty   <- Vty[seq_len(lastkeeper)]
    }
  }

  ## --- lambda selection --------------------------------------------
  # Phase 3: lambda.method = c('loo', 'gcv', 'cv'). LOO is the
  # back-compat default and uses the closed-form Hainmueller-Hazlett
  # identity. GCV uses the closed-form Craven-Wahba criterion on the
  # same eigenbasis. CV does K-fold (or repeated K-fold) over an
  # explicit lambda.grid and picks argmin held-out MSE (or 1-SE),
  # optionally seeded for reproducibility.
  cv_diag <- NULL
  ## With `cluster`: the rows in the order of their clusters, for the
  ## leave-cluster-out residuals (krls_lco_cpp()).
  lco <- if (!is.null(cl_g)) .krls_lco_prep(V, cl_g)
  if (is.null(lambda)) {
    if (lambda.method %in% c("loo", "gcv", "mll")) {
      lambda <- .krls_lambdasearch(dvals = dvals, V = V,
                                   Vty = Vty, n_y = nrow(y),
                                   yty = yty,
                                   L = L, U = U, tol = tol,
                                   method = lambda.method,
                                   noisy = isTRUE(trace > 2),
                                   lco = lco)
      if (trace > 1) {
        label <- switch(lambda.method,
                        loo = "Loo-Loss", gcv = "GCV", mll = "MLL")
        cat("Lambda that minimizes ", label, " is:",
            round(lambda, 5), "\n", sep = "")
      }
    } else {
      # CV path. Default nfold = 5 if user asked lambda.method='cv' but
      # didn't specify nfold. nfold = nrow(X) reproduces LOO via CV.
      nfold_int <- as.integer(nfold)
      if (is.na(nfold_int) || nfold_int <= 0L) nfold_int <- 5L
      if (nfold_int > nrow(X))
        stop("krls: nfold (", nfold_int, ") exceeds nrow(X) (",
             nrow(X), ").")
      ncross_int <- if (is.null(ncross)) 1L else as.integer(ncross)
      if (is.na(ncross_int) || ncross_int < 1L) ncross_int <- 1L

      # Default lambda.grid: 30 log-spaced points within the standard
      # (L, U) bracket from the closed-form search (which is itself
      # derived from the eigenvalues so the grid is data-adaptive).
      if (is.null(lambda.grid)) {
        # Reuse the same L/U bracket the golden search would use.
        U_grid <- if (is.null(U)) {
          Uloc <- nrow(y)
          while (sum(dvals / (dvals + Uloc)) < 1) Uloc <- Uloc - 1
          Uloc
        } else U
        L_grid <- if (is.null(L)) {
          q  <- which.min(abs(dvals - (max(dvals) / 1000)))
          .krls_lower_penalty(dvals, q)
        } else max(L, .Machine$double.eps)
        if (U_grid <= L_grid) {
          U_grid <- max(L_grid * 10, L_grid + 1)
        }
        lambda.grid <- exp(seq(log(max(L_grid, .Machine$double.eps)),
                               log(U_grid), length.out = 30L))
      } else {
        stopifnot(is.numeric(lambda.grid),
                  length(lambda.grid) >= 1L,
                  all(lambda.grid > 0))
        lambda.grid <- sort(unique(as.numeric(lambda.grid)))
      }

      # RNG protection so CV only consumes the user's RNG when
      # seed.cv = NULL.
      if (!is.null(seed.cv)) {
        if (exists(".Random.seed", envir = globalenv(),
                   inherits = FALSE)) {
          old_seed <- get(".Random.seed", envir = globalenv(),
                          inherits = FALSE)
          on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
                  add = TRUE)
        } else {
          on.exit(rm(list = ".Random.seed", envir = globalenv()),
                  add = TRUE)
        }
        set.seed(as.integer(seed.cv))
      }

      n_cv <- nrow(X)
      # Stratification for continuous y: use quantile bins (10 bins or
      # fewer if n < 50).  For a small-y, fall back to plain shuffle.
      build_folds <- function(n_pts, k, strat) {
        if (isTRUE(strat) && n_pts >= 20L) {
          nb <- min(10L, max(2L, floor(n_pts / 5)))
          bins <- cut(as.numeric(y), breaks = nb, include.lowest = TRUE,
                      labels = FALSE)
          # Distribute each bin's indices round-robin across folds.
          fid <- integer(n_pts)
          for (b in seq_len(nb)) {
            idx_b <- which(bins == b)
            if (length(idx_b) == 0L) next
            idx_b <- sample(idx_b)  # shuffle within bin
            fid[idx_b] <- rep_len(seq_len(k), length(idx_b))
          }
          # Any unassigned (NA bin) get round-robin too.
          if (any(fid == 0L)) {
            miss <- which(fid == 0L)
            fid[miss] <- rep_len(seq_len(k), length(miss))
          }
          fid
        } else {
          rep_len(seq_len(k), n_pts)[sample.int(n_pts)]
        }
      }

      mse_mat <- matrix(NA_real_, nrow = length(lambda.grid),
                        ncol = nfold_int * ncross_int)
      col_idx <- 1L
      for (cc in seq_len(ncross_int)) {
        ## with `cluster`, whole clusters are dealt into the folds
        fid <- if (is.null(cl_g)) build_folds(n_cv, nfold_int, stratify)
               else .rr_cluster_folds(cl_g, nfold_int, "krls")
        for (k in seq_len(nfold_int)) {
          test_i  <- which(fid == k)
          train_i <- which(fid != k)
          if (length(test_i) == 0L || length(train_i) < 3L) next
          Xs_tr <- Xs[train_i, , drop = FALSE]
          ys_tr <- ys[train_i]
          Xs_te <- Xs[test_i,  , drop = FALSE]
          ys_te <- ys[test_i]
          # Fold-local kernel + eigendecomp (the shared piece across
          # all lambda candidates per fold).
          K_tr <- krls_kernel_cpp(Xs_tr, sigma_vec, kernel_type, poly_c)
          K_te <- krls_kernel_pred_cpp(Xs_te, Xs_tr, sigma_vec,
                                       kernel_type, poly_c)
          if (!is.null(w_norm)) {
            sqw_tr <- sqrt(w_norm[train_i])
            K_tr_use <- K_tr * tcrossprod(sqw_tr)
            ys_tr_use <- sqw_tr * ys_tr
          } else {
            sqw_tr <- NULL
            K_tr_use <- K_tr
            ys_tr_use <- ys_tr
          }
          eo_k <- krls_eig_cpp(K_tr_use)
          dvals_k <- as.numeric(eo_k$values)
          V_k     <- eo_k$vectors
          Vty_k   <- as.numeric(crossprod(V_k, ys_tr_use))
          for (li in seq_along(lambda.grid)) {
            lam_l <- lambda.grid[li]
            sol_k <- krls_solve_cpp(dvals_k, V_k, Vty_k, lam_l)
            c_solve <- as.numeric(sol_k$coeffs)
            c_fold  <- if (!is.null(sqw_tr)) sqw_tr * c_solve else c_solve
            yhat_te <- as.numeric(K_te %*% c_fold)
            err_v   <- (ys_te - yhat_te)
            if (!is.null(w_norm)) {
              w_te <- w_norm[test_i]
              mse_mat[li, col_idx] <-
                sum(w_te * err_v^2) / max(sum(w_te), .Machine$double.eps)
            } else {
              mse_mat[li, col_idx] <- mean(err_v^2)
            }
          }
          col_idx <- col_idx + 1L
        }
      }
      # Average across folds / repeats. Use min().
      mean_mse <- rowMeans(mse_mat, na.rm = TRUE)
      if (all(is.na(mean_mse)))
        stop("krls: lambda.method='cv' produced no usable folds; ",
             "check nfold / stratify.")
      best_i <- which.min(mean_mse)
      lambda <- lambda.grid[best_i]
      if (isTRUE(cv.1se)) {
        # 1-SE rule: pick the largest lambda whose mean is within 1 SE
        # of the best. SE = sd across folds / sqrt(n_folds).
        sd_mse <- apply(mse_mat, 1L, function(z) sd(z, na.rm = TRUE))
        nfok <- rowSums(!is.na(mse_mat))
        se_mse <- sd_mse / sqrt(pmax(nfok, 1L))
        thresh <- mean_mse[best_i] + se_mse[best_i]
        cand <- which(mean_mse <= thresh)
        if (length(cand)) lambda <- max(lambda.grid[cand])
      }
      cv_diag <- list(
        method      = "cv",
        nfold       = nfold_int,
        ncross      = ncross_int,
        stratify    = isTRUE(stratify),
        seed.cv     = seed.cv,
        lambda.grid = lambda.grid,
        mean_mse    = mean_mse,
        mse_per_fold = mse_mat,
        best_idx    = best_i,
        cv.1se      = isTRUE(cv.1se)
      )
      if (trace > 1) {
        cat("CV lambda (", nfold_int, "-fold x ", ncross_int, " cross):",
            round(lambda, 6), "\n", sep = "")
      }
    }
  } else {
    stopifnot(is.numeric(lambda), length(lambda) == 1, lambda > 0)
  }

  ## --- solve for c, LOOe, diag(G^{-1}) -----------------------------
  sol     <- krls_solve_cpp(dvals, V, Vty, lambda)
  coeffs_solve <- as.numeric(sol$coeffs)
  Le      <- sol$Le
  if (!is.null(lco)) {
    ## leave-cluster-out: the sum of the squared residuals of every row in
    ## the fit without its cluster (times its weight, with weights)
    Le <- .krls_lco_loss(dvals, lco, Vty, lambda)
    rm(lco)
  }
  if (!is.null(sqw)) {
    # Un-twist coefficients: c_final = D c_solve so K c_final has the
    # right meaning on the original (un-D-scaled) input.
    coeffs <- sqw * coeffs_solve
    yfit_s <- as.numeric(K %*% coeffs)
  } else {
    coeffs <- coeffs_solve
    yfit_s  <- as.numeric(K %*% coeffs)
  }

  ## --- coefficient covariance --------------------------------------
  vcov.c <- NULL
  vcov.fitted <- NULL
  if (!is.null(sqw)) {
    # Weighted residual variance: sum w * (ys - yfit_s)^2 / sum(w).
    sigma2 <- as.numeric(sum(w_norm * (ys - yfit_s)^2) / sum(w_norm))
  } else {
    sigma2 <- as.numeric((1 / n) * crossprod(ys - yfit_s))
  }
  if (isTRUE(vcov)) {
    w <- sigma2 / (dvals + lambda)^2
    if (!is.null(sqw)) {
      ## Weighted path: keep the original two-gemm formulation. The
      ## closed-form simplification below assumes V is the eigenbasis of
      ## the kernel used in the K-times-K reduction (true only when
      ## sqw == NULL; in the weighted path V diagonalises K_w = D K D,
      ## not K, and the V^T D^-1 V terms do not collapse).
      vcovmatc_solve <- V %*% (t(V) * w)
      vcovmatc       <- vcovmatc_solve * tcrossprod(sqw)
      vcovmatyhat    <- crossprod(K, vcovmatc %*% K)
    } else {
      ## Unweighted closed form (v0.0.0.9057). Using K = V diag(d) V^T:
      ##   vcovmatc    = V diag(w)        V^T = tcrossprod(V * sqrt(w))
      ##   vcovmatyhat = V diag(d^2 * w)  V^T = tcrossprod(V * (d sqrt(w)))
      ## Replaces two O(n^3) gemms involving K with two O(n^3 / 2) dsyrk
      ## calls; no K is touched on this path. Result is symmetric by
      ## construction.
      vcovmatc    <- krls_vdvt_cpp(V, w)
      vcovmatyhat <- krls_vdvt_cpp(V, dvals^2 * w)
    }
  }

  ## --- derivatives --------------------------------------------------
  derivmat <- avgderiv <- varavgderivmat <- NULL
  if (isTRUE(derivative)) {
    derivmat_s <- krls_deriv_cpp(Xs, K, coeffs, sigma_vec,
                                  kernel_type, poly_c)
    if (!is.null(sqw)) {
      avgderiv_s <- matrix(
        colSums(derivmat_s * w_norm) / sum(w_norm),
        nrow = 1L)
    } else {
      avgderiv_s <- matrix(colMeans(derivmat_s), nrow = 1L)
    }
    varavg_s   <- krls_avg_deriv_var_cpp(Xs, K, V, dvals, sigma_vec, lambda,
                                          sigma2, kernel_type, poly_c)
    ## Phase Q2: var.avgderivatives for non-Gaussian kernels returns NA
    ## (full derivation deferred to Q6). Emit a one-shot warning.
    if (kernel_type != 0L && all(is.na(as.numeric(varavg_s)))) {
      warning("krls: var.avgderivatives is not implemented for ",
              "whichkernel = '", whichkernel,
              "' (returned NA). Full derivation is deferred to Phase Q6.",
              call. = FALSE)
    }
    colnames(derivmat_s)  <- colnames(X)
    colnames(avgderiv_s)  <- colnames(X)
    scale_vec <- as.numeric(y.init.sd) / X.init.sd
    derivmat  <- sweep(derivmat_s, 2L, scale_vec, "*")
    if (!is.null(sqw)) {
      avgderiv  <- matrix(
        colSums(derivmat * w_norm) / sum(w_norm),
        nrow = 1L,
        dimnames = list(NULL, colnames(X)))
    } else {
      avgderiv  <- matrix(colMeans(derivmat), nrow = 1L,
                          dimnames = list(NULL, colnames(X)))
    }
    varavgderivmat <- matrix(scale_vec^2 * as.numeric(varavg_s),
                             nrow = 1L,
                             dimnames = list(NULL, colnames(X)))
  }

  ## --- unstandardise fitted, vcov ----------------------------------
  yfitted <- yfit_s * as.numeric(y.init.sd) + y.init.mean
  if (isTRUE(vcov)) {
    vcov.c      <- (as.numeric(y.init.sd)^2) * vcovmatc
    vcov.fitted <- (as.numeric(y.init.sd)^2) * vcovmatyhat
  }

  Looe <- Le * as.numeric(y.init.sd)
  ## R2 stays the unweighted one: unweighted variance of the residuals over
  ## the unweighted variance of y.
  R2   <- 1 - (var(as.numeric(y.init - yfitted)) /
               (if (is.null(std_w)) as.numeric(y.init.sd)^2
                else stats::var(as.numeric(y.init))))

  # --- residual variance model (Phase 6) ---------------------------
  # Effective degrees of freedom for the smoother: trace of the hat
  # matrix H = K (K + lambda I)^{-1} = V diag(d/(d+lambda)) V'.
  # tr(H) = sum_i d_i / (d_i + lambda).
  varmod_info <- NULL
  if (varmod != "none") {
    effdf <- sum(dvals / (dvals + lambda))
    resid_raw <- as.numeric(y.init) - yfitted
    if (!is.null(w_norm)) {
      rss_w <- sum(w_norm * resid_raw^2)
      df_eff <- max(sum(w_norm) - effdf, 1)
      sigma_hat <- sqrt(rss_w / df_eff)
    } else {
      rss <- sum(resid_raw^2)
      df_eff <- max(n - effdf, 1)
      sigma_hat <- sqrt(rss / df_eff)
    }
    varmod_info <- list(
      type      = varmod,
      sigma_hat = sigma_hat,
      effdf     = effdf,
      df        = df_eff
    )
  }

  binaryindicator <- matrix(FALSE, 1L, d,
                            dimnames = list(NULL, colnames(X)))

  ## Phase Q1 / A3: effective degrees of freedom = tr(H) where
  ## H = K (K + lambda I)^{-1}. In the eigen-basis this is
  ## sum(d / (d + lambda)).
  Neffective <- sum(dvals / (dvals + lambda))

  ## Phase Q1 / A8: track whether y is binary (exactly 2 unique values).
  ## Used by predict(..., type = "prob") to gate the calibration shortcut.
  binary_y <- length(unique(as.numeric(y.init))) == 2L

  out <- list(K = K, coeffs = coeffs, Looe = Looe, fitted = yfitted,
              X = X.init, y = y.init,
              sigma = sigma_scalar, lambda = lambda, R2 = R2,
              Neffective = Neffective,
              sigma_vec  = sigma_vec,
              sigma_kind = sigma_kind,
              whichkernel = whichkernel,
              kernel_type = kernel_type,
              poly_c      = poly_c,
              derivatives = derivmat,
              avgderivatives = avgderiv,
              var.avgderivatives = varavgderivmat,
              vcov.c = vcov.c, vcov.fitted = vcov.fitted,
              binaryindicator = binaryindicator,
              binary_y = binary_y)
  ## Phase Q2: store dvals + V + Vty for predict-side posterior variance
  ## reuse (avoids re-decomposing K at predict time). These are O(n^2)
  ## like K; slim_krls(keep_predict=TRUE) strips them.
  out$dvals <- dvals
  out$V     <- V
  out$Vty   <- Vty

  # Bookkeeping for formula method / predict() / update()
  out$call <- cl
  out$na.action <- na.action
  out$na.medians <- na_medians
  out$na.modes <- na_modes
  out$factor_info <- factor_info
  out$encoding_info <- encoding_info
  out$weights <- if (!is.null(w_norm)) w_norm else NULL
  ## Weighted fits carry the means and standard deviations they were
  ## standardised with; predict() uses them (.krls_scales).
  if (!is.null(std_w)) out$std <- std_w
  if (!is.null(cv_diag)) out$cv <- cv_diag
  if (!is.null(varmod_info)) out$varmod <- varmod_info
  if (!is.null(cl_g)) out$loo_unit <- "cluster"

  ## Phase 2b: cheap-tier ARD bookkeeping. `ard_kind == "none"` means
  ## the fit was scalar or manual-ARD (P2a path). The pass-1 stash is
  ## present iff the cheap orchestrator ran.
  out$ard_kind         <- ard_state$kind
  out$ard_alpha        <- ard_state$alpha
  out$ard_cap          <- ard_state$cap
  out$ard_imp          <- ard_state$imp
  out$pass1_sigma      <- ard_state$pass1_sigma
  out$pass1_importance <- ard_state$pass1_importance

  class(out) <- c("krls_rr", "krls")

  if (isTRUE(derivative) && isTRUE(binary)) {
    out <- .krls_fd_binary(out)
  }

  # --- bagging (Phase 5) -------------------------------------------
  # Bootstrap n_boot row samples; for each, refit krls inheriting the
  # central fit's sigma + lambda (so we don't re-run CV /
  # LOO search per replicate). Store the minimum predict-ready state
  # per replicate.
  n_boot <- as.integer(n.boot)
  if (is.na(n_boot) || n_boot < 0L) n_boot <- 0L
  if (n_boot > 0L) {
    ## Phase 2a (v0.0.0.9045): pass the per-feature sigma_vec to each
    ## replicate refit. When the central fit is scalar, sigma_vec is
    ## bit-exact constant and the inner krls.default() will treat it
    ## as scalar via the constant-vector fast path; ARD fits carry their
    ## per-feature lengthscales verbatim into every replicate.
    sig_b   <- out$sigma_vec
    lam_b   <- out$lambda
    n_full  <- nrow(X)
    if (!is.null(seed.cv)) {
      if (exists(".Random.seed", envir = globalenv(),
                 inherits = FALSE)) {
        old_seed_b <- get(".Random.seed", envir = globalenv(),
                           inherits = FALSE)
        on.exit(assign(".Random.seed", old_seed_b,
                       envir = globalenv()), add = TRUE)
      } else {
        on.exit(rm(list = ".Random.seed", envir = globalenv()),
                add = TRUE)
      }
      set.seed(as.integer(seed.cv) + 31337L)
    }
    boot_reps <- vector("list", n_boot)
    idx_list  <- vector("list", n_boot)
    for (b in seq_len(n_boot)) {
      idx <- sample.int(n_full, n_full, replace = TRUE)
      idx_list[[b]] <- idx
      X_b <- X[idx, , drop = FALSE]
      y_b <- as.numeric(y)[idx]
      w_b <- if (!is.null(w_norm)) {
        wb <- w_norm[idx]
        wb / mean(wb)
      } else NULL
      # Fit on the bootstrap sample with the inherited (sigma, lambda).
      # Derivatives / vcov are dropped to keep memory bounded.
      ## Phase Q2: propagate whichkernel + poly_c so non-Gaussian fits
      ## bag correctly. For non-Gaussian we pass sigma = NULL (it's
      ## ignored by the kernel) and the same poly_c as the central fit.
      f_b <- krls.default(
        X = X_b, y = y_b,
        sigma = if (kernel_type == 0L) sig_b else NULL,
        lambda = lam_b,
        derivative = FALSE, binary = FALSE, vcov = FALSE,
        weights = w_b,
        lambda.method = "loo",
        varmod = "none",
        n.boot = 0L,
        na.action = na.action,
        whichkernel = whichkernel,
        poly_c = poly_c,
        loss = loss,
        trace = 0L, nthreads = nthreads
      )
      # Strip heavy fields; keep what predict needs:
      #   - X (training rows in raw scale, used to rebuild Xs_b in predict),
      #   - y (for mean/sd),
      #   - coeffs, sigma, lambda.
      boot_reps[[b]] <- list(
        X         = f_b$X,
        y         = f_b$y,
        coeffs    = f_b$coeffs,
        sigma     = f_b$sigma,
        sigma_vec = f_b$sigma_vec,
        lambda    = f_b$lambda
      )
      if (!is.null(f_b$std)) boot_reps[[b]]$std <- f_b$std
    }
    out$boot <- list(replicates = boot_reps, n.boot = n_boot,
                     idx = idx_list)
  }

  if (trace > 0 && isTRUE(derivative)) {
    av <- setNames(as.vector(out$avgderivatives),
                   colnames(out$avgderivatives))
    cat("\n Average Marginal Effects:\n \n"); print(av)
    cat("\n Quartiles of Marginal Effects:\n \n")
    print(apply(out$derivatives, 2L, quantile,
                probs = c(0.25, 0.5, 0.75)))
  }
  out
}

#' @rdname krls
#' @param object A fitted `"krls"` object.
#' @param newdata A numeric matrix or data frame with the same columns
#'   as the training `X` (or matching the training formula).  `NULL`
#'   returns `object$fitted`. A matrix with column names must have the
#'   training names; its columns are put in the training order.
#' @param se.fit Logical.  If `TRUE`, return pointwise standard errors
#'   of the predictions.  Requires the fit was created with
#'   `vcov = TRUE`. For a fit with `approx = "nystrom"` they come from
#'   `vcov_alpha`, the covariance of its coefficients:
#'   `sd(y)^2 k(x, Z) vcov_alpha k(Z, x)` with `Z` the landmarks.
#' @param interval Prediction-interval mode. `"none"` (default)
#'   returns point predictions only; `"pint"` returns lower/upper
#'   bounds at confidence level `level`, requires the fit was
#'   created with `varmod = "const"` (or other non-`"none"`
#'   `varmod`).
#' @param level Confidence level for `interval = "pint"`. Default
#'   `0.95`.
#' @param type Prediction type. `"response"` (default) returns
#'   predictions on the original `y` scale. `"link"` is currently a
#'   synonym for `"response"` (KRLS has no GLM link; reserved for
#'   future logistic-loss extension). `"prob"` is valid only for
#'   binary fits (`y` has exactly two unique values) and returns
#'   `plogis(yhat)`. This is a calibration shortcut: the underlying
#'   fit is still least-squares loss, not logistic loss; values are
#'   clamped to `[0, 1]` but are not true posterior probabilities.
#'   `"class"` returns 0 or 1: whether that value (the fitted probability
#'   for `loss = "logistic"`) exceeds 0.5.
#'   `"variance"` (since v0.0.0.9049) returns the GP posterior
#'   variance `K** - K* (K + lambda I)^{-1} K*'` per row of `newdata`.
#'   Not supported for `approx = "nystrom"`.
#' @param unscale Logical. Only used when `type = "variance"`. If
#'   `TRUE`, multiplies the returned variance by `var(y_train)` so it
#'   sits on the original y scale; if `FALSE` (default), returns the
#'   standardised-scale variance.
#' @export
predict.krls_rr <- function(object, newdata = NULL, se.fit = FALSE,
                              interval = c("none", "pint"),
                              level = 0.95,
                              type = c("response", "link", "prob",
                                       "variance", "class"),
                              unscale = FALSE,
                              ...) {
  interval <- match.arg(interval)
  type     <- match.arg(type)
  if (!inherits(object, "krls")) {
    stop("object is not of class 'krls'")
  }
  is_logistic_obj <- identical(object$loss, "logistic")
  ## Phase Q5: variance + logistic = deferred (Q6).
  if (identical(type, "variance") && is_logistic_obj) {
    stop("krls: type = 'variance' is not supported for loss = 'logistic' ",
         "fits (deferred to a future phase). Refit with loss = 'ls'.",
         call. = FALSE)
  }
  ## Phase Q5: class predictions need a binary fit (either logistic or
  ## binary-y LS path).
  if (identical(type, "class")) {
    if (!isTRUE(object$binary_y) && !is_logistic_obj) {
      stop("krls: type = 'class' requires a binary fit (loss = 'logistic' ",
           "or LS with binary y).", call. = FALSE)
    }
    if (identical(interval, "pint")) {
      stop("krls: type = 'class' is not compatible with interval = 'pint'.",
           call. = FALSE)
    }
  }
  ## Phase Q1 / A9: slimmed-fit guard.
  if (isTRUE(object$slimmed) && !isTRUE(object$slim_keep_predict)) {
    stop("predict(): this fit was slimmed; refit to enable predict.",
         call. = FALSE)
  }
  is_nystrom_obj <- identical(object$approx, "nystrom")
  if (isTRUE(se.fit) &&
      is.null(if (is_nystrom_obj) object$vcov_alpha else object$vcov.c)) {
    stop("refit with krls(..., vcov = TRUE) to compute standard errors")
  }
  if (!is.logical(unscale) || length(unscale) != 1L || is.na(unscale)) {
    stop("krls: `unscale` must be a single TRUE/FALSE.", call. = FALSE)
  }
  ## Phase Q2: type = "variance" guard. Posterior variance is not
  ## defined for Nystrom (would require the m-length spectrum, deferred);
  ## errors with a clear message at predict time. Also incompatible with
  ## se.fit + pint (use either GP variance or se.fit/pint, not both).
  if (identical(type, "variance")) {
    if (identical(object$approx, "nystrom")) {
      stop("krls: type = 'variance' is not supported for Nystrom fits.",
           " Refit with approx = 'exact' to get GP posterior variance.",
           call. = FALSE)
    }
    if (identical(interval, "pint")) {
      stop("krls: type = 'variance' is not compatible with interval = 'pint'.",
           call. = FALSE)
    }
  }
  ## Phase Q1 / A8: validate type = "prob" requires binary fit.
  if (identical(type, "prob")) {
    is_bin <- isTRUE(object$binary_y)
    if (!is_bin) {
      ## Fallback for older fits without `binary_y`: check y directly.
      if (!is.null(object$y)) {
        is_bin <- length(unique(as.numeric(object$y))) == 2L
      }
    }
    if (!isTRUE(is_bin)) {
      stop("krls: type = 'prob' requires a binary fit (y must have ",
           "exactly two unique values).", call. = FALSE)
    }
    if (identical(interval, "pint")) {
      stop("krls: type = 'prob' is not compatible with interval = 'pint'.",
           call. = FALSE)
    }
  }
  if (interval == "pint") {
    if (is.null(object$varmod) || is.null(object$varmod$sigma_hat))
      stop("krls: interval='pint' requires the fit was built with",
           " varmod = 'const'. Refit krls() with varmod = 'const' and",
           " try again.", call. = FALSE)
    if (is.null(if (is_nystrom_obj) object$vcov_alpha else object$vcov.c))
      stop("krls: interval='pint' requires vcov = TRUE at fit time.",
           call. = FALSE)
  }

  # --- Nystrom predict branch (Phase 2 T4) ---------------------------
  if (identical(object$approx, "nystrom")) {
    need_se <- isTRUE(se.fit) || interval == "pint"
    has_boot <- !is.null(object$boot) && length(object$boot$replicates) > 0L
    ## Standard errors, intervals and the bag mean are computed from the
    ## training rows themselves, as for any other rows.
    if (is.null(newdata) && (need_se || has_boot)) newdata <- object$X
    if (is.null(newdata)) {
      fit_out <- as.numeric(object$fitted)
      if (identical(type, "prob")) fit_out <- stats::plogis(fit_out)
      if (identical(type, "class")) fit_out <- as.integer(stats::plogis(fit_out) > 0.5)
      return(list(fit = matrix(fit_out, ncol = 1L),
                  se.fit = NULL, vcov.fit = NULL,
                  newdata = NULL, newdataK = NULL))
    }
    xnew <- .krls_build_design(object, newdata)
    storage.mode(xnew) <- "double"
    if (ncol(object$X) != ncol(xnew)) {
      stop("ncol(newdata) (", ncol(xnew),
           ") differs from ncol(X) from fitted krls object (",
           ncol(object$X), ")")
    }
    ## Column names of a bare matrix, as on the exact route: they must be the
    ## training names, and the columns are put in the training order.
    if (is.null(object$factor_info) && is.null(object$terms)) {
      cn_train <- colnames(object$X)
      cn_new   <- colnames(xnew)
      if (!is.null(cn_train) && !is.null(cn_new)) {
        if (!setequal(cn_train, cn_new)) {
          stop("colnames(newdata) do not match colnames(X) from fit: ",
               "training = c(", paste(shQuote(cn_train), collapse = ", "),
               "), newdata = c(", paste(shQuote(cn_new), collapse = ", "),
               ")")
        }
        if (!identical(cn_train, cn_new)) {
          xnew <- xnew[, cn_train, drop = FALSE]
        }
      }
    }
    imp <- .rr_na_impute_newdata(xnew, object$na.medians, prefix = "krls")
    xnew <- imp$x
    na_rows_mask <- imp$na_rows_mask
    Xn_std <- scale(xnew, center = object$X_means, scale = object$X_sds)
    attr(Xn_std, "scaled:center") <- NULL
    attr(Xn_std, "scaled:scale")  <- NULL
    Xn_std <- matrix(as.numeric(Xn_std), nrow(xnew), ncol(xnew))
    yhat_std <- as.numeric(krls_nystrom_predict_cpp(
      Xn_std, object$landmarks, as.numeric(object$coeffs), object$sigma
    ))
    yhat <- yhat_std * object$y_sd + object$y_mean

    ## Standard errors: k(x, Z) vcov_alpha k(Z, x), the covariance of the
    ## reported coefficients carried to the prediction, on the scale of y
    ## (the same construction as `Knew vcov.c Knew'` on the exact route).
    se.fit.out <- vcov.fit <- NULL
    if (need_se) {
      Kz <- exp(-krls_pairwise_sqdist_cpp(Xn_std, object$landmarks) / object$sigma)
      vcov.fit <- object$y_sd^2 * tcrossprod(Kz %*% object$vcov_alpha, Kz)
      se.fit.out <- matrix(sqrt(pmax(diag(vcov.fit), 0)), ncol = 1L)
    }

    ## Bag mean: the central prediction and those of the replicates, each
    ## with its own means, standard deviations and landmark coordinates.
    bag_sd <- NULL
    if (has_boot) {
      reps <- object$boot$replicates
      preds <- matrix(NA_real_, nrow = length(yhat), ncol = length(reps) + 1L)
      preds[, 1L] <- yhat
      for (b in seq_along(reps)) {
        Rb <- reps[[b]]
        Xn_b <- matrix(scale(xnew, center = Rb$X_means, scale = Rb$X_sds),
                       nrow(xnew), ncol(xnew))
        preds[, b + 1L] <- as.numeric(krls_nystrom_predict_cpp(
          Xn_b, Rb$landmarks, as.numeric(Rb$coeffs), Rb$sigma)) * Rb$y_sd + Rb$y_mean
      }
      yhat   <- rowMeans(preds, na.rm = TRUE)
      bag_sd <- apply(preds, 1L, function(z) sd(z, na.rm = TRUE))
    }

    if (interval == "pint") {
      sh <- object$varmod$sigma_hat
      tq <- qt(1 - (1 - level) / 2, df = max(object$varmod$df, 1))
      half <- tq * sqrt(as.numeric(se.fit.out)^2 + sh^2)
      pi_mat <- cbind(fit = as.numeric(yhat),
                      lwr = as.numeric(yhat) - half,
                      upr = as.numeric(yhat) + half)
      if (any(na_rows_mask)) pi_mat[na_rows_mask, ] <- NA_real_
      return(pi_mat)
    }
    if (identical(type, "prob")) yhat <- stats::plogis(as.numeric(yhat))
    if (identical(type, "class")) yhat <- as.integer(stats::plogis(as.numeric(yhat)) > 0.5)
    if (any(na_rows_mask)) {
      yhat[na_rows_mask] <- NA_real_
      if (!is.null(se.fit.out)) se.fit.out[na_rows_mask] <- NA_real_
    }
    out_nys <- list(fit = matrix(yhat, ncol = 1L),
                    se.fit = if (isTRUE(se.fit)) se.fit.out,
                    vcov.fit = if (isTRUE(se.fit)) vcov.fit,
                    newdata = Xn_std, newdataK = NULL)
    if (has_boot) out_nys$bag_sd <- bag_sd
    return(out_nys)
  }

  # BUG-017 (v0.0.0.9055): for bagged fits, the NULL-newdata fast-path
  # used to return $fitted (the central fit) instead of the bag mean.
  # The non-NULL branch already averages central + per-replicate
  # predictions, so route bagged NULL-newdata calls through that branch
  # by setting newdata = object$X (the training design). Skip when
  # interval = "pint" (handled separately by the PI-from-fitted path).
  if (is.null(newdata) && !is.null(object$boot) &&
      !is.null(object$boot$replicates) &&
      length(object$boot$replicates) > 0L &&
      !identical(interval, "pint")) {
    newdata <- object$X
  }

  if (is.null(newdata)) {
    # For the NULL newdata fast-path, build the PI from $fitted +
    # the stored vcov.fitted (on training points).
    if (interval == "pint") {
      vh <- object$vcov.fitted
      se_t <- if (is.null(vh)) NA_real_ else sqrt(diag(vh))
      sh <- object$varmod$sigma_hat
      df <- object$varmod$df
      tq <- qt(1 - (1 - level) / 2, df = max(df, 1))
      half <- tq * sqrt(se_t^2 + sh^2)
      pi_mat <- cbind(fit = as.numeric(object$fitted),
                      lwr = as.numeric(object$fitted) - half,
                      upr = as.numeric(object$fitted) + half)
      return(pi_mat)
    }
    ## Phase Q5: logistic returns prob ($fitted) for response/prob,
    ## eta ($eta_fitted) for link, and {0,1} for class.
    if (is_logistic_obj) {
      if (identical(type, "link")) {
        fit_out <- as.numeric(object$eta_fitted)
      } else if (identical(type, "class")) {
        fit_out <- as.integer(as.numeric(object$fitted) > 0.5)
      } else {
        ## "response" or "prob" both return fitted probabilities.
        fit_out <- as.numeric(object$fitted)
      }
      return(list(fit = matrix(fit_out, ncol = 1L),
                  se.fit = NULL, vcov.fit = NULL,
                  newdata = NULL, newdataK = NULL))
    }
    fit_out <- as.numeric(object$fitted)
    if (identical(type, "prob")) fit_out <- stats::plogis(fit_out)
    if (identical(type, "class")) fit_out <- as.integer(stats::plogis(fit_out) > 0.5)
    return(list(fit = matrix(fit_out, ncol = 1L),
                se.fit = NULL, vcov.fit = NULL,
                newdata = NULL, newdataK = NULL))
  }

  # Build the design matrix to score against.
  xnew <- .krls_build_design(object, newdata)

  storage.mode(xnew) <- "double"
  if (ncol(object$X) != ncol(xnew)) {
    stop("ncol(newdata) (", ncol(xnew),
         ") differs from ncol(X) from fitted krls object (",
         ncol(object$X), ")")
  }

  # Column-name handling for the bare-matrix path (only applies when
  # no factor_info / terms drove the rebuild above).
  if (is.null(object$factor_info) && is.null(object$terms)) {
    cn_train <- colnames(object$X)
    cn_new   <- colnames(xnew)
    if (!is.null(cn_train) && !is.null(cn_new)) {
      if (!setequal(cn_train, cn_new)) {
        stop("colnames(newdata) do not match colnames(X) from fit: ",
             "training = c(", paste(shQuote(cn_train), collapse = ", "),
             "), newdata = c(", paste(shQuote(cn_new), collapse = ", "),
             ")")
      }
      if (!identical(cn_train, cn_new)) {
        xnew <- xnew[, cn_train, drop = FALSE]
      }
    }
  }

  # Fill missing values in newdata with the stored medians (by position, so
  # after the columns are in the training order), or mark those rows for NA
  # predictions when the fit stored no medians.
  imp <- .rr_na_impute_newdata(xnew, object$na.medians, prefix = "krls")
  xnew <- imp$x
  na_rows_mask <- imp$na_rows_mask

  if (nrow(object$X) < 2L) {
    stop("object$X has fewer than 2 rows; sd cannot be recomputed")
  }
  sc     <- .krls_scales(object)
  Xmeans <- sc$X_means
  Xsd    <- sc$X_sds
  if (any(!is.finite(Xsd)) || any(Xsd == 0)) {
    stop("at least one stored X column has zero or non-finite sd; ",
         "object$X may have been mutated after fit")
  }
  Xs     <- scale(object$X, center = Xmeans, scale = Xsd)
  Xs     <- matrix(Xs, nrow(object$X), ncol(object$X))
  Xn     <- scale(xnew, center = Xmeans, scale = Xsd)
  Xn     <- matrix(Xn, nrow(xnew), ncol(xnew))

  ## Phase 2a (v0.0.0.9045): predict uses sigma_vec (length p). Legacy
  ## fits (.rds saved under <= v0.0.0.9044) carry only scalar `sigma`;
  ## reconstruct sigma_vec by broadcasting.
  pred_sigma_vec <- if (!is.null(object$sigma_vec)) {
    object$sigma_vec
  } else {
    rep(as.numeric(object$sigma), ncol(object$X))
  }
  ## Phase Q2: legacy fits (pre-v9049) carry no whichkernel/kernel_type;
  ## default to Gaussian for back-compat.
  obj_kernel_type <- if (!is.null(object$kernel_type)) as.integer(object$kernel_type) else 0L
  obj_poly_c      <- if (!is.null(object$poly_c)) as.numeric(object$poly_c) else 1.0
  Knew   <- krls_kernel_pred_cpp(Xn, Xs, pred_sigma_vec,
                                  obj_kernel_type, obj_poly_c)
  yhat   <- Knew %*% object$coeffs

  vcov.fit <- se.fit.out <- NULL
  need_se <- isTRUE(se.fit) || interval == "pint"
  if (need_se && !is_logistic_obj) {
    vcov.c.raw  <- object$vcov.c *
      (if (is.null(object$std)) as.vector(1 / var(as.vector(object$y)))
       else 1 / sc$y_sd^2)
    vcov.fitted <- tcrossprod(Knew %*% vcov.c.raw, Knew)
    sd_y2       <- sc$y_sd^2
    vcov.fit    <- sd_y2 * vcov.fitted
    se.fit.out  <- matrix(sqrt(diag(vcov.fit)), ncol = 1L)
  } else if (need_se && is_logistic_obj) {
    ## Logistic vcov.c is already the link-scale sandwich; no y-sd factor.
    if (!is.null(object$vcov.c)) {
      vcov.fit <- tcrossprod(Knew %*% object$vcov.c, Knew)
      se.fit.out <- matrix(sqrt(pmax(diag(vcov.fit), 0)), ncol = 1L)
    }
  }
  ## Phase Q5: skip y-standardisation un-do under logistic (yhat IS eta).
  if (!is_logistic_obj) {
    sd_y_train <- sc$y_sd
    mean_y_train <- sc$y_mean
    yhat <- (yhat * sd_y_train) + mean_y_train
  }

  # --- Bagging mean (Phase 5) --------------------------------------
  # If the fit carries bootstrap replicates, average the central
  # prediction with the per-replicate predictions on the same newdata.
  ## Phase Q5: under logistic, average on the LINK scale (Jensen),
  ## sigmoid at the end if the caller wants probabilities.
  bag_sd <- NULL
  if (!is.null(object$boot) && !is.null(object$boot$replicates)) {
    reps <- object$boot$replicates
    nrep <- length(reps)
    if (nrep > 0L) {
      preds <- matrix(NA_real_, nrow = length(yhat), ncol = nrep + 1L)
      preds[, 1L] <- as.numeric(yhat)
      for (b in seq_along(reps)) {
        Rb <- reps[[b]]
        if (is.null(Rb)) next
        sc_b     <- .krls_scales(Rb)
        Xmeans_b <- sc_b$X_means
        Xsd_b    <- sc_b$X_sds
        # Skip replicates with degenerate X (zero sd).
        if (any(!is.finite(Xsd_b)) || any(Xsd_b == 0)) next
        Xs_b <- scale(Rb$X, center = Xmeans_b, scale = Xsd_b)
        Xs_b <- matrix(Xs_b, nrow(Rb$X), ncol(Rb$X))
        Xn_b <- scale(xnew, center = Xmeans_b, scale = Xsd_b)
        Xn_b <- matrix(Xn_b, nrow(xnew), ncol(xnew))
        sig_b_vec <- if (!is.null(Rb$sigma_vec)) {
          Rb$sigma_vec
        } else {
          rep(as.numeric(Rb$sigma), ncol(Rb$X))
        }
        Kn_b <- krls_kernel_pred_cpp(Xn_b, Xs_b, sig_b_vec,
                                      obj_kernel_type, obj_poly_c)
        yhat_b <- as.numeric(Kn_b %*% Rb$coeffs)
        if (!is_logistic_obj) {
          sd_yb  <- sc_b$y_sd
          yhat_b <- yhat_b * sd_yb + sc_b$y_mean
        } else {
          ## Bag on the LINK scale; sigmoid later for prob/response.
          yhat_b <- pmin(pmax(yhat_b, -30), 30)
        }
        preds[, b + 1L] <- yhat_b
      }
      bag_mean <- rowMeans(preds, na.rm = TRUE)
      bag_sd   <- apply(preds, 1L,
                        function(z) sd(z, na.rm = TRUE))
      yhat <- matrix(bag_mean, ncol = 1L)
    }
  }

  if (interval == "pint") {
    sh <- object$varmod$sigma_hat
    df <- object$varmod$df
    tq <- qt(1 - (1 - level) / 2, df = max(df, 1))
    se_t <- as.numeric(se.fit.out)
    half <- tq * sqrt(se_t^2 + sh^2)
    pi_mat <- cbind(fit = as.numeric(yhat),
                    lwr = as.numeric(yhat) - half,
                    upr = as.numeric(yhat) + half)
    if (any(na_rows_mask)) pi_mat[na_rows_mask, ] <- NA_real_
    return(pi_mat)
  }
  ## Phase Q2: GP posterior variance branch.
  if (identical(type, "variance")) {
    var_obj <- .krls_predict_variance(object, Xs, Xn,
                                       kernel_type = obj_kernel_type,
                                       poly_c      = obj_poly_c,
                                       pred_sigma_vec = pred_sigma_vec,
                                       unscale = unscale)
    if (any(na_rows_mask)) var_obj[na_rows_mask] <- NA_real_
    return(var_obj)
  }
  ## Phase Q5: logistic predict transforms.
  if (is_logistic_obj) {
    eta_out <- pmin(pmax(as.numeric(yhat), -30), 30)
    if (identical(type, "link")) {
      yhat <- matrix(eta_out, ncol = 1L)
    } else if (identical(type, "class")) {
      yhat <- matrix(as.integer(stats::plogis(eta_out) > 0.5), ncol = 1L)
    } else {
      ## "response" or "prob": probabilities.
      yhat <- matrix(stats::plogis(eta_out), ncol = 1L)
    }
    if (any(na_rows_mask)) {
      yhat[na_rows_mask] <- NA_real_
      if (!is.null(se.fit.out)) se.fit.out[na_rows_mask] <- NA_real_
    }
    return(list(fit = yhat, se.fit = se.fit.out, vcov.fit = vcov.fit,
                newdata = Xn, newdataK = Knew,
                bag_sd = bag_sd))
  }
  ## Phase Q1 / A8: probability transform for binary LS fits.
  if (identical(type, "prob")) {
    yhat <- matrix(stats::plogis(as.numeric(yhat)), ncol = 1L)
  }
  if (identical(type, "class")) {
    ## Binary LS class predictions via plogis-on-LS shortcut.
    yhat <- matrix(as.integer(stats::plogis(as.numeric(yhat)) > 0.5), ncol = 1L)
  }
  if (any(na_rows_mask)) {
    yhat[na_rows_mask] <- NA_real_
    if (!is.null(se.fit.out)) se.fit.out[na_rows_mask] <- NA_real_
  }
  list(fit = yhat, se.fit = se.fit.out, vcov.fit = vcov.fit,
       newdata = Xn, newdataK = Knew,
       bag_sd = bag_sd)
}

## Phase Q2 (v0.0.0.9049): posterior-variance helper.
##
## Computes the GP posterior variance for new points in standardised
## space (or unscaled to raw y units when `unscale = TRUE`). When the
## fit was built with vcov = TRUE we have V + dvals stashed; otherwise
## we re-decompose the stored K. Bagged fits average the per-replicate
## posterior variances (each contribution rescaled by its own
## training y_sd^2 when `unscale = TRUE`). Returns a length-m numeric
## vector (one variance per row of Xn).
.krls_predict_variance <- function(object, Xs, Xn,
                                    kernel_type, poly_c,
                                    pred_sigma_vec, unscale) {
  V_obj <- object$V
  d_obj <- object$dvals
  if (is.null(V_obj) || is.null(d_obj)) {
    K_obj <- object$K
    if (is.null(K_obj)) {
      stop("krls: type = 'variance' requires either ($V, $dvals) ",
           "or $K on the fit. Refit krls() with the current version.",
           call. = FALSE)
    }
    eo <- krls_eig_cpp(K_obj)
    d_obj <- as.numeric(eo$values)
    V_obj <- eo$vectors
  }
  Xs_mat <- as.matrix(Xs)
  Xn_mat <- as.matrix(Xn)

  # BUG-016 (v0.0.0.9055): weighted-GP posterior variance must scale
  # K_star by D = diag(sqrt(w_tr)) before the quad form, because the
  # stored (V, dvals) come from the weighted kernel K_w = D K D, not K.
  # The identity is V[f*] = K**(unwt) - K* D (K_w + lam I)^-1 D K*'.
  # In the eigenbasis of K_w this is
  #   V[f*] = K**(unwt) - rowSums( (K* D V)^2 * (1/(d+lam)) ).
  # Without the D, K* and (V, d) live in different bases and (for the
  # Gaussian kernel where diag(K**) = 1) the quad-form contribution
  # blows up and the posterior variance is silently clamped to 0.
  one_var <- function(Xs_b, Xn_b, V_b, d_b, lam_b, sig_vec_b,
                      w_tr_b = NULL) {
    if (is.null(w_tr_b)) {
      v <- as.numeric(krls_posterior_var_cpp(
        Xn_b, Xs_b, V_b, as.numeric(d_b),
        as.numeric(lam_b),
        as.integer(kernel_type), as.numeric(sig_vec_b),
        as.numeric(poly_c)))
    } else {
      # K_star (m x n) and the unweighted K** diagonal both come from
      # the unweighted kernel evaluations.
      Kstar <- krls_kernel_pred_cpp(Xn_b, Xs_b,
                                    as.numeric(sig_vec_b),
                                    as.integer(kernel_type),
                                    as.numeric(poly_c))
      sw <- sqrt(as.numeric(w_tr_b))
      # Column-scale K_star by sqrt(w_tr).
      KsD <- sweep(Kstar, 2L, sw, `*`)
      M <- KsD %*% V_b                  # m x n
      inv_dl <- 1.0 / (as.numeric(d_b) + as.numeric(lam_b))
      quad <- as.numeric((M * M) %*% inv_dl)
      # Unweighted K** diagonal.
      m_n <- nrow(Xn_b)
      if (kernel_type == 0L) {
        kss <- rep(1.0, m_n)
      } else if (kernel_type == 1L) {
        kss <- as.numeric(rowSums(Xn_b * Xn_b))
      } else {
        deg <- kernel_type - 1L
        base <- as.numeric(rowSums(Xn_b * Xn_b)) + as.numeric(poly_c)
        kss <- base ^ deg
      }
      v <- kss - quad
    }
    v[v < 0] <- 0
    v
  }

  w_tr_central <- if (!is.null(object$weights)) as.numeric(object$weights) else NULL
  sc_c <- .krls_scales(object)
  sd_y_central <- sc_c$y_sd
  central_var <- one_var(Xs_mat, Xn_mat, V_obj, d_obj,
                          object$lambda, pred_sigma_vec,
                          w_tr_b = w_tr_central)
  if (isTRUE(unscale)) central_var <- central_var * (sd_y_central^2)

  if (!is.null(object$boot) && !is.null(object$boot$replicates)) {
    reps <- object$boot$replicates
    if (length(reps) > 0L) {
      acc <- central_var
      n_used <- 1L
      ## Need the original-scale newdata to re-standardise per replicate;
      ## we have Xs (training std space), Xn (newdata std space), and
      ## the central object$X_means / X_sds (via colMeans / apply on the
      ## stored object$X). Reconstruct raw newdata = Xn * Xsd + Xmeans.
      Xmeans_c <- sc_c$X_means
      Xsd_c    <- sc_c$X_sds
      X_new_raw <- sweep(sweep(Xn_mat, 2L, Xsd_c, `*`), 2L, Xmeans_c, `+`)
      for (b in seq_along(reps)) {
        Rb <- reps[[b]]
        sc_b     <- .krls_scales(Rb)
        Xmeans_b <- sc_b$X_means
        Xsd_b    <- sc_b$X_sds
        if (any(!is.finite(Xsd_b)) || any(Xsd_b == 0)) next
        Xs_b <- matrix(scale(Rb$X, center = Xmeans_b, scale = Xsd_b),
                       nrow(Rb$X), ncol(Rb$X))
        Xn_b <- matrix(scale(X_new_raw, center = Xmeans_b, scale = Xsd_b),
                       nrow(Xn_mat), ncol(Xn_mat))
        sig_b_vec <- if (!is.null(Rb$sigma_vec)) Rb$sigma_vec
                     else rep(as.numeric(Rb$sigma), ncol(Rb$X))
        # BUG-016 (v0.0.0.9055): if the replicate carries weights, eigen
        # of its weighted K = D K D; pass w_b so the variance helper
        # rescales K_star by sqrt(w_b) before the contraction.
        w_b <- if (!is.null(Rb$weights)) as.numeric(Rb$weights) else NULL
        K_b <- if (is.null(w_b)) {
          krls_kernel_cpp(Xs_b, sig_b_vec, kernel_type, poly_c)
        } else {
          K_unwt <- krls_kernel_cpp(Xs_b, sig_b_vec, kernel_type, poly_c)
          sw_b <- sqrt(w_b)
          sweep(sweep(K_unwt, 1L, sw_b, `*`), 2L, sw_b, `*`)
        }
        eo_b <- krls_eig_cpp(K_b)
        v_b <- one_var(Xs_b, Xn_b, eo_b$vectors, eo_b$values,
                        Rb$lambda, sig_b_vec, w_tr_b = w_b)
        if (isTRUE(unscale)) {
          sd_yb <- sc_b$y_sd
          v_b <- v_b * (sd_yb^2)
        }
        acc <- acc + v_b
        n_used <- n_used + 1L
      }
      return(acc / n_used)
    }
  }
  central_var
}

## -----------------------------------------------------------------
## Helpers (not exported).
## -----------------------------------------------------------------

# Build a numeric design matrix from `newdata`, honouring the fit's
# stored factor / terms / column metadata (shared with predict.ares, see
# .rr_df_design_new and .rr_formula_design_new in R/ares.R). Missing
# categorical values are filled with the stored levels (`$na.modes`) or, when
# the fit stored none, give an all-NA row; missing numeric values stay NA for
# `.rr_na_impute_newdata`. An unseen factor level is an error.
.krls_build_design <- function(object, newdata) {
  if (is.data.frame(newdata) &&
      (!is.null(object$factor_info) || !is.null(object$encoding_info)))
    return(.rr_df_design_new(object, newdata, prefix = "krls"))
  if (is.data.frame(newdata)) {
    if (!is.null(object$terms))
      return(.rr_formula_design_new(object, newdata,
                                    cols = colnames(object$X),
                                    prefix = "krls"))
    # Plain df, no factor_info, no terms: coerce to matrix. Logical columns
    # are filled with the stored levels, if any.
    if (!is.null(object$na.modes))
      newdata <- .rr_na_fill_cat_new(newdata, object$na.modes,
                                     cols = intersect(names(object$na.modes),
                                                      names(newdata)))$df
    return(.rr_num_matrix(.rr_by_name(newdata, colnames(object$X), "krls"), "krls", "newdata"))
  }
  as.matrix(newdata)   # predict.krls_rr() matches the names of a matrix itself
}

## Weighted means and standard deviations for the standardisation, for
## weights `w` with mean one: m = sum(w * x) / n and
## s = sqrt(sum(w * (x - m)^2) / (n - 1)) (`wmean`, `wvar` in
## dev/lean/core/RR/Krls/Weights.lean). They do not depend on the scale of the
## weights and equal mean() and sd() for equal weights.
.krls_wscale <- function(X, y, w) {
  n <- nrow(X)
  wstat <- function(v) {
    m <- sum(w * v) / n
    c(m, sqrt(sum(w * (v - m)^2) / (n - 1)))
  }
  sx <- apply(X, 2L, wstat)
  sy <- wstat(as.numeric(y))
  list(X_means = sx[1L, ], X_sds = sx[2L, ], y_mean = sy[1L], y_sd = sy[2L])
}

## The means and standard deviations a fit (or a bagging replicate) was
## standardised with: stored for a weighted fit, recomputed from the stored
## X and y otherwise.
.krls_scales <- function(object) {
  if (!is.null(object$std)) return(object$std)
  list(X_means = colMeans(object$X), X_sds = apply(object$X, 2L, sd),
       y_mean = if (!is.null(object$y)) mean(object$y),
       y_sd = if (!is.null(object$y)) as.numeric(apply(object$y, 2L, sd)))
}

## Fix 1: Scale-aware sigma default.
## Returns the median pairwise squared Euclidean distance on the
## standardised predictor matrix Xs (already mean-0, unit-sd per column).
## For n > 500 a 500-row subsample is used for speed (deterministic seed
## 2718 so the result is reproducible within a call).  Floored to
## .Machine$double.eps to prevent degenerate (flat) kernels.
.krls_sigma_anchor <- function(Xs) {
  n <- nrow(Xs)
  if (n > 500L) {
    set.seed(2718L)
    idx <- sample.int(n, 500L)
    Xs_sub <- Xs[idx, , drop = FALSE]
  } else {
    Xs_sub <- Xs
  }
  d2 <- as.numeric(stats::dist(Xs_sub))^2
  max(sqrt(stats::median(d2) * ncol(Xs)), .Machine$double.eps)
}

## Phase Q2 (v0.0.0.9049): Type-II marginal log-likelihood loss.
## In the eigen-basis of K, K + lambda I = V diag(d + lambda) V', so
##   y' (K + lambda I)^{-1} y = sum_i Vty_i^2 / (d_i + lambda)
##   log det(K + lambda I)    = sum_i log(d_i + lambda)
## NLL(lambda) up to additive constants:
##   NLL(lambda) = (1/2) * ( sum Vty^2 / (d + lambda)
##                          + sum log(d + lambda)
##                          + n log(2 * pi) )
## We omit the constant and the 1/2 factor: argmin is preserved.
.krls_mll_loss <- function(dvals, Vty, lambda, n_y) {
  dl <- dvals + lambda
  quad <- sum((Vty ^ 2) / dl)
  ldet <- sum(log(dl))
  quad + ldet
}

## Fix 2: Tighter LOO lambda bracket and tolerance.
## tol: changed from 1e-3 * n (n-dependent) to 1e-6 (fixed, 6-digit precision).
## L bracket: changed from linear 0.05-step climb to log-scale x10 climb for
## robustness across a wide range of eigenvalue scales.
## The smallest penalty L whose effective degrees of freedom, sum(d / (d + L)),
## do not exceed q: the lower end of the penalty search.
##
## It is not let below sqrt(eps) times the largest eigenvalue when K is singular
## to that precision. The coefficients are (y - fit) / L: where repeated rows
## keep y - fit away from zero they grow without bound as L falls, and K c and
## the leave-one-out loss are then rounding error (of relative size eps / L).
## With few distinct rows the degrees of freedom stay below q however small L is.
.krls_lower_penalty <- function(dvals, q) {
  dof <- function(L) sum(dvals / (dvals + L))
  L <- .Machine$double.eps
  while (dof(L) > q) L <- L * 10
  if (L > .Machine$double.eps) {
    ## geometric bisection with sqrt(), which rounds the same on every
    ## platform (exp() and log() need not)
    lo <- L / 10
    hi <- L
    for (it in seq_len(60L)) {
      mid <- sqrt(lo * hi)
      if (dof(mid) > q) lo <- mid else hi <- mid
      if (hi <= lo * (1 + 1e-10)) break
    }
    L <- hi
  }
  floor <- sqrt(.Machine$double.eps) * max(dvals)
  if (min(dvals) < floor) max(L, floor) else L
}

## Leave-cluster-out (krls(cluster = )). `.krls_lco_prep()` puts the rows of
## the eigenvectors in the order of their clusters (codes 1..G) and transposes,
## so that a cluster is a run of columns; `.krls_lco_resid()` returns, in the
## original order of the rows, the residual of every row in the fit without
## its cluster, by the block shortcut (G^-1_BB)^-1 c_B (Lean: `lco_resid`,
## `lco_honest` in RR/Krls/Block.lean; with weights the quantities are those
## of D K D and the result is sqrt(w) times the residual, `lco_twist`);
## `.krls_lco_loss()` is the sum of their squares, what the search minimises.
.krls_lco_prep <- function(V, g) {
  ord <- order(g)
  list(Vt = t(V[ord, , drop = FALSE]), ord = ord,
       starts = as.integer(c(0L, cumsum(tabulate(g)))))
}
.krls_lco_resid <- function(dvals, lco, Vty, lambda) {
  e <- numeric(length(lco$ord))
  e[lco$ord] <- as.numeric(krls_lco_cpp(dvals, lco$Vt, Vty, lambda, lco$starts))
  e
}
.krls_lco_loss <- function(dvals, lco, Vty, lambda) {
  l <- sum(krls_lco_cpp(dvals, lco$Vt, Vty, lambda, lco$starts)^2)
  if (is.finite(l)) l else .Machine$double.xmax
}

.krls_lambdasearch <- function(dvals, V, Vty, n_y,
                               L = NULL, U = NULL, tol = NULL,
                               method = "loo", yty = NULL,
                               noisy = FALSE, lco = NULL) {
  stopifnot(method %in% c("loo", "gcv", "mll"))
  if (method == "gcv") {
    stopifnot(is.numeric(yty), length(yty) == 1L, yty >= 0)
  }
  n <- n_y
  loss_fn <- switch(method,
    loo = if (is.null(lco)) function(lam) krls_loo_loss_cpp(dvals, V, Vty, lam)
          else function(lam) .krls_lco_loss(dvals, lco, Vty, lam),
    gcv = function(lam) krls_gcv_loss_cpp(dvals, Vty, yty, n, lam),
    mll = function(lam) .krls_mll_loss(dvals, Vty, lam, n))
  if (is.null(tol)) {
    tol <- 1e-6              ## Fix 2a: was 1e-3 * n
  } else {
    stopifnot(is.numeric(tol), length(tol) == 1, tol > 0)
  }
  if (is.null(U)) {
    U <- n
    while (sum(dvals / (dvals + U)) < 1) U <- U - 1
  } else {
    stopifnot(is.numeric(U), length(U) == 1, U > 0)
  }
  if (is.null(L)) {
    q  <- which.min(abs(dvals - (max(dvals) / 1000)))
    ## The lower end is the smallest penalty whose effective degrees of
    ## freedom, sum(d / (d + L)), do not exceed q. They fall as L grows, so
    ## climb by factors of ten to bracket that penalty and then bisect.
    ## (Stopping at the power of ten left L up to ten times too large, and
    ## the search, which often ends at L, with it.)
    L <- .krls_lower_penalty(dvals, q)
  } else {
    stopifnot(is.numeric(L), length(L) == 1, L >= 0)
  }
  gr <- 0.381966
  X1 <- L + gr * (U - L)
  X2 <- U - gr * (U - L)
  S1 <- loss_fn(X1)
  S2 <- loss_fn(X2)
  if (noisy) {
    cat("L:", L, "X1:", X1, "X2:", X2, "U:", U, "S1:", S1, "S2:", S2, "\n")
  }
  while (abs(S1 - S2) > tol) {
    if (S1 < S2) {
      U  <- X2; X2 <- X1
      X1 <- L + gr * (U - L)
      S2 <- S1
      S1 <- loss_fn(X1)
    } else {
      L  <- X1; X1 <- X2
      X2 <- U - gr * (U - L)
      S1 <- S2
      S2 <- loss_fn(X2)
    }
    if (noisy) {
      cat("L:", L, "X1:", X1, "X2:", X2, "U:", U,
          "S1:", S1, "S2:", S2, "\n")
    }
  }
  if (S1 < S2) X1 else X2
}

## Phase Q5 (v0.0.0.9050): logistic-loss lambda search.
##
## Wraps krls_irls_logistic_cpp at a grid of lambda candidates and picks
## the lambda that minimises the CT-2008 closed-form LOO deviance. The
## eigenvalues of K are used only to bracket the search range
## (`L = max(d) * 1e-6`, `U = max(d) * 10`). IRLS is solved in
## coefficient space; eig of K does NOT amortise IRLS (option ii in
## spec).
##
## Returns list(lambda = winner, fit = IRLS fit at winner, grid, dev_grid).
.krls_logistic_lambdasearch <- function(K, y, w_obs = NULL,
                                        L = NULL, U = NULL,
                                        n_grid = 12L,
                                        tol = 1e-6, max_iter = 50L,
                                        max_halve = 5L, nthreads = 1L) {
  n <- length(y)
  if (is.null(L) || is.null(U)) {
    dvals <- tryCatch(as.numeric(krls_eigvals_cpp(K)),
                      error = function(e) NULL)
    if (is.null(dvals) || length(dvals) == 0L) {
      dmax <- as.numeric(max(diag(K)))
    } else {
      dmax <- max(dvals)
    }
    if (!is.finite(dmax) || dmax <= 0) dmax <- 1.0
    if (is.null(L)) L <- max(dmax * 1e-6, 1e-10)
    if (is.null(U)) U <- max(dmax * 10, L * 100)
  }
  if (U <= L) U <- L * 10
  grid <- as.numeric(krls_logistic_lambda_grid_cpp(L, U, as.integer(n_grid)))
  dev_grid <- rep(NA_real_, length(grid))
  fits <- vector("list", length(grid))
  ## The penalties are independent fits: the engine runs them side by side
  ## and returns, for each, the fit and its closed-form LOO deviance (NULL
  ## for a fit that failed). A fit that ran into separation is kept, as
  ## before.
  res <- tryCatch(
    krls_logistic_grid_cpp(K, as.numeric(y), grid, w_obs = w_obs, tol = tol,
                           max_iter = as.integer(max_iter),
                           max_halve = as.integer(max_halve),
                           nthreads = as.integer(nthreads)),
    error = function(e) NULL)
  for (i in seq_along(grid)) {
    fit_i <- if (is.null(res)) NULL else res[[i]]
    if (is.null(fit_i)) next
    if (is.null(fit_i$H_diag) || any(!is.finite(fit_i$H_diag))) next
    dev_i <- fit_i$loo
    if (!is.finite(dev_i)) next
    fit_i$loo   <- NULL
    dev_grid[i] <- dev_i
    fits[[i]]   <- fit_i
  }
  if (all(is.na(dev_grid))) {
    stop("krls(loss='logistic'): lambda search produced no finite LOO ",
         "deviance. Try a different sigma or larger lambda grid.",
         call. = FALSE)
  }
  best <- which.min(dev_grid)
  list(lambda = grid[best], fit = fits[[best]], grid = grid,
       dev_grid = dev_grid, best_idx = best)
}

## Phase Q5: logistic-loss main fit block. Owns lambda search (LOO or
## CV), IRLS fit, and post-fit assembly. Returns a krls_rr fit object
## ready to be returned (or fed into the bagging loop).
.krls_logistic_fit_block <- function(K, ys, y.init, X.init, Xs,
                                     sigma_scalar, sigma_vec, sigma_kind,
                                     whichkernel, kernel_type, poly_c,
                                     lambda, lambda.method, lambda.grid,
                                     nfold, ncross, stratify, seed.cv,
                                     cv.1se, vcov, derivative, binary,
                                     w_norm, ard_state,
                                     n, d, trace, na.action, na.medians,
                                     factor_info, encoding_info, cl, y,
                                     nthreads = 1L, X.init.sd = NULL,
                                     cluster = NULL) {
  yvec <- as.numeric(y.init)
  w_obs_pass <- if (!is.null(w_norm)) as.numeric(w_norm) else NULL

  cv_diag <- NULL
  irls_fit <- NULL
  if (is.null(lambda)) {
    if (identical(lambda.method, "cv")) {
      ## --- Fold-deviance CV for logistic --------------------------
      nfold_int <- as.integer(nfold)
      if (is.na(nfold_int) || nfold_int <= 0L) nfold_int <- 5L
      if (nfold_int > n)
        stop("krls: nfold (", nfold_int, ") exceeds nrow(X) (",
             n, ").")
      ncross_int <- if (is.null(ncross)) 1L else as.integer(ncross)
      if (is.na(ncross_int) || ncross_int < 1L) ncross_int <- 1L

      ## Default grid: 12 log-spaced from a kernel-driven bracket.
      if (is.null(lambda.grid)) {
        dmax <- max(as.numeric(krls_eigvals_cpp(K)))
        if (!is.finite(dmax) || dmax <= 0) dmax <- 1.0
        lambda.grid <- exp(seq(log(max(dmax * 1e-6, 1e-10)),
                                log(max(dmax * 10, 1e-6)),
                                length.out = 12L))
      } else {
        stopifnot(is.numeric(lambda.grid),
                  length(lambda.grid) >= 1L,
                  all(lambda.grid > 0))
        lambda.grid <- sort(unique(as.numeric(lambda.grid)))
      }

      ## RNG protection
      if (!is.null(seed.cv)) {
        if (exists(".Random.seed", envir = globalenv(),
                   inherits = FALSE)) {
          old_seed_l <- get(".Random.seed", envir = globalenv(),
                             inherits = FALSE)
          on.exit(assign(".Random.seed", old_seed_l,
                          envir = globalenv()), add = TRUE)
        } else {
          on.exit(rm(list = ".Random.seed", envir = globalenv()),
                  add = TRUE)
        }
        set.seed(as.integer(seed.cv))
      }

      ## Build folds. For binary y prefer per-class stratification.
      build_folds_log <- function(n_pts, k, strat) {
        if (isTRUE(strat) && n_pts >= 20L) {
          fid <- integer(n_pts)
          for (cls in c(0, 1)) {
            idx_cls <- which(yvec == cls)
            if (length(idx_cls) == 0L) next
            idx_cls <- sample(idx_cls)
            fid[idx_cls] <- rep_len(seq_len(k), length(idx_cls))
          }
          if (any(fid == 0L)) {
            miss <- which(fid == 0L)
            fid[miss] <- rep_len(seq_len(k), length(miss))
          }
          fid
        } else {
          rep_len(seq_len(k), n_pts)[sample.int(n_pts)]
        }
      }

      dev_mat <- matrix(NA_real_, nrow = length(lambda.grid),
                        ncol = nfold_int * ncross_int)
      col_idx <- 1L
      for (cc in seq_len(ncross_int)) {
        ## with `cluster`, whole clusters are dealt into the folds
        fid <- if (is.null(cluster)) build_folds_log(n, nfold_int, stratify)
               else .rr_cluster_folds(cluster, nfold_int, "krls")
        for (kk in seq_len(nfold_int)) {
          test_i  <- which(fid == kk)
          train_i <- which(fid != kk)
          if (length(test_i) == 0L || length(train_i) < 3L) {
            col_idx <- col_idx + 1L; next
          }
          Xs_tr <- Xs[train_i, , drop = FALSE]
          ys_tr <- yvec[train_i]
          Xs_te <- Xs[test_i,  , drop = FALSE]
          ys_te <- yvec[test_i]
          K_tr <- krls_kernel_cpp(Xs_tr, sigma_vec, kernel_type, poly_c)
          K_te <- krls_kernel_pred_cpp(Xs_te, Xs_tr, sigma_vec,
                                        kernel_type, poly_c)
          w_tr <- if (!is.null(w_norm)) {
            ww <- w_norm[train_i]; m <- mean(ww); if (m > 0) ww / m else ww
          } else NULL
          ## The penalties of the fold, fitted side by side.
          fits_l <- tryCatch(
            krls_logistic_grid_cpp(K_tr, ys_tr, as.numeric(lambda.grid),
                                   w_obs = w_tr,
                                   nthreads = as.integer(nthreads)),
            error = function(e) NULL)
          for (li in seq_along(lambda.grid)) {
            fit_l <- if (is.null(fits_l)) NULL else fits_l[[li]]
            if (is.null(fit_l)) next
            eta_te <- as.numeric(K_te %*% as.numeric(fit_l$coeffs))
            eta_te <- pmin(pmax(eta_te, -30), 30)
            p_te   <- stats::plogis(eta_te)
            eps    <- 1e-15
            p_te   <- pmin(pmax(p_te, eps), 1 - eps)
            if (!is.null(w_norm)) {
              w_te <- w_norm[test_i]
              dev_l <- -2 * sum(w_te * (ys_te * log(p_te) +
                                         (1 - ys_te) * log(1 - p_te))) /
                       max(sum(w_te), .Machine$double.eps)
            } else {
              dev_l <- -2 * mean(ys_te * log(p_te) +
                                  (1 - ys_te) * log(1 - p_te))
            }
            dev_mat[li, col_idx] <- dev_l
          }
          col_idx <- col_idx + 1L
        }
      }
      mean_dev <- rowMeans(dev_mat, na.rm = TRUE)
      if (all(is.na(mean_dev)))
        stop("krls(loss='logistic'): CV produced no usable folds.")
      best_i <- which.min(mean_dev)
      lambda <- lambda.grid[best_i]
      if (isTRUE(cv.1se)) {
        sd_dev <- apply(dev_mat, 1L, function(z) sd(z, na.rm = TRUE))
        nfok   <- rowSums(!is.na(dev_mat))
        se_dev <- sd_dev / sqrt(pmax(nfok, 1L))
        thresh <- mean_dev[best_i] + se_dev[best_i]
        cand <- which(mean_dev <= thresh)
        if (length(cand)) lambda <- max(lambda.grid[cand])
      }
      cv_diag <- list(
        method = "cv", nfold = nfold_int, ncross = ncross_int,
        stratify = isTRUE(stratify), seed.cv = seed.cv,
        lambda.grid = lambda.grid, mean_mse = mean_dev,
        mean_dev = mean_dev, mse_per_fold = dev_mat,
        best_idx = best_i, cv.1se = isTRUE(cv.1se)
      )
      if (trace > 1) {
        cat("CV lambda (", nfold_int, "-fold x ", ncross_int, " cross):",
            round(lambda, 6), "  dev=", round(mean_dev[best_i], 4),
            "\n", sep = "")
      }
      ## Final IRLS at chosen lambda on the full data
      irls_fit <- suppressWarnings(
        krls_irls_logistic_cpp(K, yvec, lambda = lambda,
                               w_obs = w_obs_pass))
    } else {
      ## lambda.method = "loo": CT-2008 closed-form via .krls_logistic_lambdasearch
      lam_res <- .krls_logistic_lambdasearch(K, yvec, w_obs = w_obs_pass,
                                             nthreads = nthreads)
      lambda  <- lam_res$lambda
      irls_fit <- lam_res$fit
      if (trace > 1) {
        cat("Lambda that minimizes Logistic LOO dev is:",
            round(lambda, 6), "\n", sep = "")
      }
    }
  } else {
    stopifnot(is.numeric(lambda), length(lambda) == 1, lambda > 0)
    irls_fit <- suppressWarnings(
      krls_irls_logistic_cpp(K, yvec, lambda = lambda,
                             w_obs = w_obs_pass))
  }

  coeffs   <- as.numeric(irls_fit$coeffs)
  eta_full <- as.numeric(irls_fit$eta)
  p_full   <- as.numeric(irls_fit$p)
  W_full   <- as.numeric(irls_fit$W)
  H_diag   <- as.numeric(irls_fit$H_diag)
  dev_full <- as.numeric(irls_fit$deviance)
  iter_done <- as.integer(irls_fit$iter)
  converged <- isTRUE(irls_fit$converged)

  ## CT-2008 LOO deviance
  loo_dev <- if (all(is.finite(H_diag))) {
    krls_logistic_loo_loss_cpp(eta_full, yvec, p_full, W_full, H_diag)
  } else NA_real_

  ## Null model deviance: probability = mean(y) constant; use weighted
  ## mean when weights supplied.
  if (!is.null(w_norm)) {
    pbar <- sum(w_norm * yvec) / max(sum(w_norm), .Machine$double.eps)
    pbar <- min(max(pbar, 1e-15), 1 - 1e-15)
    dev_null <- -2 * sum(w_norm * (yvec * log(pbar) +
                                    (1 - yvec) * log(1 - pbar)))
  } else {
    pbar <- mean(yvec)
    pbar <- min(max(pbar, 1e-15), 1 - 1e-15)
    dev_null <- -2 * sum(yvec * log(pbar) + (1 - yvec) * log(1 - pbar))
  }
  dev_full_unpen <- {
    eps <- 1e-15
    pf <- pmin(pmax(p_full, eps), 1 - eps)
    if (!is.null(w_norm)) {
      -2 * sum(w_norm * (yvec * log(pf) + (1 - yvec) * log(1 - pf)))
    } else {
      -2 * sum(yvec * log(pf) + (1 - yvec) * log(1 - pf))
    }
  }
  R2_mcfadden <- if (dev_null > 0) 1 - dev_full_unpen / dev_null
                  else NA_real_

  ## vcov.c sandwich (only when vcov = TRUE)
  vcov.c <- NULL
  vcov.fitted <- NULL
  if (isTRUE(vcov)) {
    ## (K W K + lambda I)^{-1} K W K (K W K + lambda I)^{-1}
    KW  <- K * matrix(W_full, n, n, byrow = TRUE)
    A   <- KW %*% K + lambda * diag(n)
    KWK <- KW %*% K
    Ainv_K <- tryCatch(solve(A, K), error = function(e) NULL)
    if (is.null(Ainv_K)) {
      vcov.c <- matrix(NA_real_, n, n)
    } else {
      sandwich <- tryCatch({
        A_inv <- solve(A)
        A_inv %*% KWK %*% A_inv
      }, error = function(e) matrix(NA_real_, n, n))
      vcov.c <- sandwich
      ## vcov of yhat (link-scale): K vcov(c) K
      vcov.fitted <- K %*% vcov.c %*% K
    }
  }

  ## Derivatives on the LINK scale by default. (R5 spec.)
  derivmat <- avgderiv <- varavgderivmat <- NULL
  if (isTRUE(derivative)) {
    derivmat_s <- krls_deriv_cpp(Xs, K, coeffs, sigma_vec,
                                  kernel_type, poly_c)
    colnames(derivmat_s) <- colnames(X.init)
    ## Un-standardise X scale: divide by sd(X) since y is on link scale
    ## (no y.init.sd factor under logistic).
    if (is.null(X.init.sd)) X.init.sd <- apply(X.init, 2L, sd)
    scale_vec <- 1.0 / X.init.sd
    derivmat <- sweep(derivmat_s, 2L, scale_vec, "*")
    avgderiv <- matrix(colMeans(derivmat), nrow = 1L,
                       dimnames = list(NULL, colnames(X.init)))
    ## var.avgderivatives: deferred to Q6 (one-shot warning).
    varavgderivmat <- matrix(NA_real_, nrow = 1L, ncol = d,
                             dimnames = list(NULL, colnames(X.init)))
    warning("krls(loss='logistic'): var.avgderivatives is deferred to ",
            "a future phase (returned NA). Use n.boot > 0 for ",
            "bagged uncertainty on link-scale marginal effects.",
            call. = FALSE)
  }

  binaryindicator <- matrix(FALSE, 1L, d,
                            dimnames = list(NULL, colnames(X.init)))

  ## Fitted = probabilities (response scale, documented as different
  ## from LS which is the y-scale prediction).
  yfitted <- p_full

  out <- list(K = K, coeffs = coeffs,
              fitted = yfitted,
              eta_fitted = eta_full,
              X = X.init, y = y.init,
              sigma = sigma_scalar, lambda = lambda,
              R2 = R2_mcfadden,
              Neffective = sum(H_diag),   # tr(H) under IRLS
              sigma_vec  = sigma_vec,
              sigma_kind = sigma_kind,
              whichkernel = whichkernel,
              kernel_type = kernel_type,
              poly_c      = poly_c,
              derivatives = derivmat,
              avgderivatives = avgderiv,
              var.avgderivatives = varavgderivmat,
              vcov.c = vcov.c, vcov.fitted = vcov.fitted,
              binaryindicator = binaryindicator,
              binary_y = TRUE,
              loss = "logistic",
              deviance = dev_full_unpen,
              converged = converged,
              iter = iter_done,
              H_diag = H_diag,
              loo_dev = loo_dev)
  ## Replace LS Looe with CT-2008 loo_dev for downstream printers.
  out$Looe <- loo_dev
  ## Phase Q2: stash dvals + V + Vty for legacy posterior-variance
  ## predict; under logistic posterior variance is deferred, but
  ## predict guards on type = "variance" already error out.
  out$dvals <- NULL
  out$V     <- NULL
  out$Vty   <- NULL

  out$call <- cl
  out$na.action <- na.action
  out$na.medians <- na.medians
  out$factor_info <- factor_info
  out$encoding_info <- encoding_info
  out$weights <- if (!is.null(w_norm)) w_norm else NULL
  if (!is.null(cv_diag)) out$cv <- cv_diag

  out$ard_kind         <- ard_state$kind
  out$ard_alpha        <- ard_state$alpha
  out$ard_cap          <- ard_state$cap
  out$ard_imp          <- ard_state$imp
  out$pass1_sigma      <- ard_state$pass1_sigma
  out$pass1_importance <- ard_state$pass1_importance

  class(out) <- c("krls_rr", "krls")
  out
}

## Phase Q5: bagging loop for logistic fits. Mirrors the LS bag loop
## but forces loss = "logistic" on each replicate refit. Averaging
## on the link scale happens in predict; we just store replicate fits.
.krls_bag_logistic <- function(out, X, y, w_norm, n_boot,
                               whichkernel, poly_c, kernel_type,
                               na.action, seed.cv, nthreads) {
  sig_b <- out$sigma_vec
  lam_b <- out$lambda
  n_full <- nrow(X)
  if (!is.null(seed.cv)) {
    if (exists(".Random.seed", envir = globalenv(),
               inherits = FALSE)) {
      old_seed_b <- get(".Random.seed", envir = globalenv(),
                         inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed_b,
                     envir = globalenv()), add = TRUE)
    } else {
      on.exit(rm(list = ".Random.seed", envir = globalenv()),
              add = TRUE)
    }
    set.seed(as.integer(seed.cv) + 31337L)
  }
  boot_reps <- vector("list", n_boot)
  idx_list  <- vector("list", n_boot)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n_full, n_full, replace = TRUE)
    idx_list[[b]] <- idx
    X_b <- X[idx, , drop = FALSE]
    y_b <- as.numeric(y)[idx]
    ## Reject replicate if y_b lost a class (all 0 or all 1).
    if (length(unique(y_b)) < 2L) next
    w_b <- if (!is.null(w_norm)) {
      wb <- w_norm[idx]; wb / mean(wb)
    } else NULL
    f_b <- tryCatch(
      krls.default(
        X = X_b, y = y_b,
        sigma = if (kernel_type == 0L) sig_b else NULL,
        lambda = lam_b,
        derivative = FALSE, binary = FALSE, vcov = FALSE,
        weights = w_b,
        lambda.method = "loo",
        varmod = "none",
        n.boot = 0L,
        na.action = na.action,
        whichkernel = whichkernel,
        poly_c = poly_c,
        loss = "logistic",
        trace = 0L, nthreads = nthreads
      ),
      error = function(e) NULL,
      warning = function(w) suppressWarnings(
        krls.default(
          X = X_b, y = y_b,
          sigma = if (kernel_type == 0L) sig_b else NULL,
          lambda = lam_b,
          derivative = FALSE, binary = FALSE, vcov = FALSE,
          weights = w_b,
          lambda.method = "loo",
          varmod = "none",
          n.boot = 0L,
          na.action = na.action,
          whichkernel = whichkernel,
          poly_c = poly_c,
          loss = "logistic",
          trace = 0L, nthreads = nthreads
        )))
    if (is.null(f_b)) next
    boot_reps[[b]] <- list(
      X         = f_b$X,
      y         = f_b$y,
      coeffs    = f_b$coeffs,
      sigma     = f_b$sigma,
      sigma_vec = f_b$sigma_vec,
      lambda    = f_b$lambda,
      loss      = "logistic"
    )
    if (!is.null(f_b$std)) boot_reps[[b]]$std <- f_b$std
  }
  out$boot <- list(replicates = boot_reps, n.boot = n_boot,
                   idx = idx_list)
  out
}

# First differences of the fitted values for the columns of X with two values:
# every row predicted at the column's maximum minus at its minimum, the mean of
# these and its variance. With K1 and K0 the kernels of those two sets of rows,
# the mean is g'c for g = (K1 - K0)'1 / n, and its variance is g'Vg.
.krls_fd_binary <- function(object) {
  n <- nrow(object$X)
  lu <- function(x) length(unique(x))
  binidx <- which(apply(object$X, 2L, lu) == 2L)
  if (length(binidx) == 0L) return(object)
  X <- object$X[, binidx, drop = FALSE]
  sd_y <- if (is.null(object$std)) stats::sd(as.numeric(object$y)) else object$std$y_sd
  hi <- X == rep(apply(X, 2L, max), each = n)          # at the maximum
  diffs <- g <- matrix(NA_real_, n, length(binidx))
  # Gaussian kernel: moving row i to the other value multiplies K[i, j] by
  # exp(-e) where row j keeps the old value and by exp(e) where it has the new
  # one, so everything follows from two matrix products with K.
  e <- rep(Inf, length(binidx))
  if (identical(as.integer(object$kernel_type), 0L)) {
    z <- if (is.null(object$std)) apply(X, 2L, function(v) diff(range(v)) / stats::sd(v))
         else apply(X, 2L, function(v) diff(range(v))) / object$std$X_sds[binidx]
    e <- z^2 / object$sigma_vec[binidx]
  }
  fast <- which(e < 300)                               # exp(e) stays finite
  if (length(fast)) {
    H <- hi[, fast, drop = FALSE] + 0
    up <- rep(expm1(e[fast]), each = n)                # exp(e) - 1
    dn <- rep(-expm1(-e[fast]), each = n)              # 1 - exp(-e)
    cf <- as.numeric(object$coeffs)
    Kh <- object$K %*% cbind(H * cf, (1 - H) * cf, H, 1 - H)
    m <- length(fast)
    blk <- function(k) Kh[, (k - 1L) * m + seq_len(m), drop = FALSE]
    # K1 - K0 for a row at the maximum is K - K0, for one at the minimum K1 - K
    diffs[, fast] <- H * (blk(1L) * dn - blk(2L) * up) +
      (1 - H) * (blk(1L) * up - blk(2L) * dn)
    g[, fast] <- (H * (blk(3L) * dn + blk(4L) * up) -
      (1 - H) * (blk(3L) * up + blk(4L) * dn)) / n
  }
  for (i in setdiff(seq_along(binidx), fast)) {        # any other kernel
    X1 <- X0 <- object$X
    X1[, binidx[i]] <- max(X[, i])
    X0[, binidx[i]] <- min(X[, i])
    dK <- predict.krls_rr(object, newdata = X1)$newdataK -
      predict.krls_rr(object, newdata = X0)$newdataK
    diffs[, i] <- as.numeric(dK %*% object$coeffs)
    g[, i] <- colMeans(dK)
  }
  object$derivatives[, binidx]    <- diffs * sd_y
  object$avgderivatives[, binidx] <- colMeans(diffs) * sd_y
  object$var.avgderivatives[, binidx] <- 2 * colSums(g * (object$vcov.c %*% g))
  object$binaryindicator[, binidx] <- TRUE
  object
}

## Phase 2b: cheap-tier ARD helpers ----------------------------------
## .krls_ard_importance() pulls a length-p importance vector off the
## pass-1 isotropic fit, using the requested metric. Falls back to
## avgderivatives when derivatives are unavailable (defensive; pass 1
## forces derivative = TRUE).
.krls_ard_importance <- function(fit_iso, imp_method) {
  if (identical(imp_method, "vsq") && !is.null(fit_iso$derivatives)) {
    imp <- colMeans(fit_iso$derivatives ^ 2)
  } else {
    imp <- abs(as.numeric(fit_iso$avgderivatives))
  }
  imp <- pmax(imp, .Machine$double.eps)
  names(imp) <- colnames(fit_iso$X)
  imp
}

## .krls_ard_resolve_sigma() maps a length-p importance vector to a
## length-p sigma_vec, symmetrically clipped at [sigma_iso/cap,
## sigma_iso*cap].
.krls_ard_resolve_sigma <- function(sigma_iso, imp_vec, alpha, cap) {
  ratio <- stats::median(imp_vec) / imp_vec
  s_vec <- sigma_iso * (ratio ^ alpha)
  s_vec <- pmin(s_vec, sigma_iso * cap)
  s_vec <- pmax(s_vec, sigma_iso / cap)
  names(s_vec) <- names(imp_vec)
  s_vec
}

## Phase 2.5 (v0.0.0.9047) helpers -----------------------------------

## .krls_run_cheap_ard() runs the pass-1 isotropic anchor fit, extracts
## per-feature importance, and resolves sigma_vec via the cheap mapping.
##
## Returns list(sigma_vec, ard_state). Behaviour preserves v0.0.0.9046
## byte-identically when called with the same args the inline block used.
.krls_run_cheap_ard <- function(X.init, y.init, pass1_sig,
                                ard.alpha, ard.cap, ard.imp,
                                w_norm = NULL, na.action,
                                trace = 0L, nthreads = 0L,
                                loss = "ls", cluster = NULL) {
  fit_iso <- tryCatch(
    krls.default(
      X = X.init, y = y.init,
      sigma = pass1_sig, lambda = NULL,
      derivative = TRUE, binary = FALSE, vcov = TRUE,
      weights = if (!is.null(w_norm)) w_norm else NULL,
      lambda.method = "loo",
      varmod = "none",
      n.boot = 0L,
      na.action = na.action,
      approx = "exact",
      ard = "none",
      loss = loss,
      trace = max(trace - 1L, 0L),
      nthreads = nthreads,
      cluster = cluster
    ),
    error = function(e)
      stop("krls(ard='cheap'): pass-1 isotropic fit failed: ",
           conditionMessage(e), call. = FALSE)
  )
  imp_vec <- .krls_ard_importance(fit_iso, ard.imp)
  sigma_vec_resolved <- .krls_ard_resolve_sigma(
    pass1_sig, imp_vec, ard.alpha, ard.cap)
  ard_state <- list(
    kind             = "cheap",
    alpha            = as.numeric(ard.alpha),
    cap              = as.numeric(ard.cap),
    imp              = ard.imp,
    pass1_sigma      = pass1_sig,
    pass1_importance = imp_vec
  )
  rm(fit_iso)
  list(sigma_vec = sigma_vec_resolved, ard_state = ard_state)
}

#' @export
print.krls_rr <- function(x, ...) {
  cat("Kernel Regularized Least Squares (KRLS)\n")
  cat("  n =", nrow(x$X), "  p =", ncol(x$X), "\n")
  ## Phase Q5: logistic-loss indicator.
  if (identical(x$loss, "logistic")) {
    cat("  loss: logistic (IRLS, ", as.integer(x$iter),
        " iter, ",
        if (isTRUE(x$converged)) "converged" else "NOT converged",
        ")\n", sep = "")
  }
  if (identical(x$sigma_kind, "ard") && !is.null(x$sigma_vec)) {
    sv <- as.numeric(x$sigma_vec)
    cat("  sigma_vec: median=", signif(stats::median(sv), 4),
        " min=", signif(min(sv), 4),
        " max=", signif(max(sv), 4),
        " (ARD, length ", length(sv), ")\n",
        "  lambda =", signif(x$lambda, 4),
        "  R^2 =", signif(x$R2, 4), "\n", sep = "")
    if (identical(x$ard_kind, "cheap")) {
      cat("  ARD (cheap): imp=", x$ard_imp,
          "  alpha=", signif(x$ard_alpha, 4),
          "  cap=", signif(x$ard_cap, 4),
          "  pass1_sigma=", signif(x$pass1_sigma, 4),
          "\n", sep = "")
    }
  } else {
    r2_label <- if (identical(x$loss, "logistic")) "McFadden R^2" else "R^2"
    cat("  sigma =", signif(x$sigma, 4),
        "  lambda =", signif(x$lambda, 4),
        "  ", r2_label, " =", signif(x$R2, 4), "\n")
  }
  if (!is.null(x$weights)) {
    cat("  weighted: yes (mean(w)=1 normalisation)\n")
  }
  .tune_line(x$tuning)
  if (!is.null(x$cv)) {
    cat("  CV: ", x$cv$nfold, "-fold x ", x$cv$ncross,
        " cross  (grid: ", length(x$cv$lambda.grid), " lambda)",
        if (isTRUE(x$cv$cv.1se)) "  [1-SE rule]" else "",
        "\n", sep = "")
  }
  if (!is.null(x$boot)) {
    cat("  Bagging: n.boot = ", x$boot$n.boot, " replicate(s)\n",
        sep = "")
  }
  if (!is.null(x$avgderivatives)) {
    suff <- if (identical(x$loss, "logistic")) " (link scale)" else ""
    cat("\nAverage Marginal Effects", suff, ":\n", sep = "")
    print(setNames(as.vector(x$avgderivatives),
                   colnames(x$avgderivatives)))
  }
  invisible(x)
}

#' @export
summary.krls_rr <- function(object, ...) {
  out <- list()
  out$call_info <- c(n = nrow(object$X), p = ncol(object$X),
                     sigma = object$sigma, lambda = object$lambda,
                     R2 = object$R2)
  ## Phase Q1 / A3: expose Neffective on summary objects.
  out$Neffective <- object$Neffective
  out$weighted <- !is.null(object$weights)
  out$tuning <- object$tuning
  out$cv <- object$cv
  out$boot_n <- if (!is.null(object$boot)) object$boot$n.boot else NULL
  ## Phase 2a: stash sigma_vec when ARD so the printer can display
  ## min/median/max and (when p > 6) top/bottom-3 features by sigma.
  out$sigma_kind <- object$sigma_kind
  out$sigma_vec  <- object$sigma_vec
  ## Phase 2b: stash cheap-tier ARD knobs for the summary printer.
  out$ard_kind    <- object$ard_kind
  out$ard_alpha   <- object$ard_alpha
  out$ard_cap     <- object$ard_cap
  out$ard_imp     <- object$ard_imp
  out$pass1_sigma <- object$pass1_sigma
  ## Phase Q5: pass logistic-aware fields through to the summary printer.
  out$loss      <- object$loss
  out$iter      <- object$iter
  out$converged <- object$converged
  out$deviance  <- object$deviance
  if (!is.null(object$avgderivatives)) {
    se <- sqrt(as.numeric(object$var.avgderivatives))
    avg <- as.numeric(object$avgderivatives)
    tval <- avg / se
    pval <- 2 * pt(-abs(tval), df = nrow(object$X) - 1L)
    coefs <- cbind(Estimate   = avg,
                   `Std. Err` = se,
                   `t value`  = tval,
                   `Pr(>|t|)` = pval)
    rownames(coefs) <- colnames(object$avgderivatives)
    out$avg_eff <- coefs
    quart <- apply(object$derivatives, 2L, quantile,
                   probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    out$quartiles <- quart
  }
  class(out) <- "summary.krls_rr"
  out
}

#' @export
print.summary.krls_rr <- function(x, ...) {
  cat("Kernel Regularized Least Squares (KRLS)\n")
  if (identical(x$loss, "logistic")) {
    cat("  loss: logistic (IRLS, ", as.integer(x$iter),
        " iter, ",
        if (isTRUE(x$converged)) "converged" else "NOT converged",
        ")\n", sep = "")
  }
  ci <- x$call_info
  r2_label <- if (identical(x$loss, "logistic")) "McFadden R^2" else "R^2"
  if (identical(x$sigma_kind, "ard") && !is.null(x$sigma_vec)) {
    sv <- as.numeric(x$sigma_vec)
    cat(sprintf("  n = %d  p = %d  lambda = %s  R^2 = %s\n",
                as.integer(ci["n"]), as.integer(ci["p"]),
                signif(ci["lambda"], 4),
                signif(ci["R2"], 4)))
    cat(sprintf("  sigma_vec (ARD, length %d): min = %s  median = %s  max = %s\n",
                length(sv),
                signif(min(sv), 4),
                signif(stats::median(sv), 4),
                signif(max(sv), 4)))
    if (length(sv) > 6L) {
      ord_lo <- order(sv)[1:3]
      ord_hi <- order(sv, decreasing = TRUE)[1:3]
      nm <- if (!is.null(names(sv))) names(sv) else paste0("x", seq_along(sv))
      cat("  bottom-3: ",
          paste(sprintf("%s=%s", nm[ord_lo], signif(sv[ord_lo], 4)),
                collapse = ", "), "\n")
      cat("  top-3:    ",
          paste(sprintf("%s=%s", nm[ord_hi], signif(sv[ord_hi], 4)),
                collapse = ", "), "\n")
    }
    if (identical(x$ard_kind, "cheap")) {
      cat("  ARD (cheap): imp=", x$ard_imp,
          "  alpha=", signif(x$ard_alpha, 4),
          "  cap=", signif(x$ard_cap, 4),
          "  pass1_sigma=", signif(x$pass1_sigma, 4),
          "\n", sep = "")
    }
  } else {
    cat(sprintf("  n = %d  p = %d  sigma = %s  lambda = %s  R^2 = %s\n",
                as.integer(ci["n"]), as.integer(ci["p"]),
                signif(ci["sigma"], 4),
                signif(ci["lambda"], 4),
                signif(ci["R2"], 4)))
  }
  ## Phase Q1 / A3: effective degrees of freedom line.
  if (!is.null(x$Neffective)) {
    neff_str <- if (is.na(x$Neffective)) "NA"
                else format(signif(as.numeric(x$Neffective), 4))
    cat("  Effective df: ", neff_str, "\n", sep = "")
  }
  if (isTRUE(x$weighted)) {
    cat("  weighted: yes (mean(w)=1 normalisation)\n")
  }
  .tune_line(x$tuning)
  if (!is.null(x$cv)) {
    cat("  CV: ", x$cv$nfold, "-fold x ", x$cv$ncross,
        " cross\n", sep = "")
  }
  if (!is.null(x$boot_n)) {
    cat("  Bagging: n.boot = ", x$boot_n, "\n", sep = "")
  }
  if (!is.null(x$avg_eff)) {
    cat("\nAverage Marginal Effects:\n")
    printCoefmat(x$avg_eff, P.values = TRUE, has.Pvalue = TRUE)
    cat("\nQuartiles of Pointwise Marginal Effects:\n")
    print(x$quartiles)
  }
  invisible(x)
}

#' Diagnostic plot for KRLS fits
#'
#' Four-panel diagnostic display (residuals vs fitted, Q-Q on
#' standardised residuals, scale-location, residuals vs leverage with
#' Cook contours) in a 2x2 grid by default. Panels 4 (Cook's distance)
#' and 6 (Cook vs leverage) are available via `which = 1:6`. Modelled
#' on `stats::plot.lm()` and `plot.ares()`.
#'
#' Leverage uses the KRLS hat matrix
#' \deqn{H = K (K + \lambda I)^{-1} = V \mathrm{diag}(d/(d+\lambda)) V'}
#' so `h_i = sum_k V[i,k]^2 * d_k / (d_k + lambda)`. The effective
#' degrees of freedom is `sum(d/(d+lambda))`. Residual dispersion is
#' `sqrt(RSS / (n - effdf))` (or `out$varmod$sigma_hat` when present).
#'
#' @param x A fitted `krls_rr` object.
#' @param which Which panels to draw; integer subset of `1:6`. Defaults
#'   to `c(1L, 2L, 3L, 5L)`.
#' @param caption Panel titles (length 6).
#' @param sub.caption Optional sub-caption shown across the figure.
#' @param main Per-panel title.
#' @param ask Activate interactive panel paging.
#' @param id.n Number of extreme points to label per panel.
#' @param labels.id Optional vector of point labels.
#' @param cex.id Label cex.
#' @param qqline Draw the Q-Q line.
#' @param cook.levels Cook's-distance contour levels.
#' @param add.smooth Add LOESS smoother overlay.
#' @param label.pos Label position codes.
#' @param panel Per-panel display function (defaults to LOESS smoother).
#' @param ... Passed to underlying `plot` calls.
#' @return Invisibly returns `x`.
#' @export
plot.krls_rr <- function(x,
                         which = c(1L, 2L, 3L, 5L),
                         caption = list("Residuals vs Fitted", "Normal Q-Q",
                                        "Scale-Location",
                                        "Cook's distance",
                                        "Residuals vs Leverage",
                                        expression("Cook's dist vs Leverage  " *
                                                   h[ii] / (1 - h[ii]))),
                         panel = if (add.smooth) graphics::panel.smooth
                                 else graphics::points,
                         sub.caption = NULL, main = "",
                         ask = prod(graphics::par("mfcol")) <
                                 length(which) &&
                               grDevices::dev.interactive(),
                         ...,
                         id.n = 3L,
                         labels.id = NULL,
                         cex.id = 0.75,
                         qqline = TRUE,
                         cook.levels = c(0.5, 1.0),
                         add.smooth = getOption("add.smooth", TRUE),
                         label.pos = c(4, 2)) {
  if (!inherits(x, "krls"))
    stop("plot.krls_rr: 'x' must be a 'krls' object.")
  which <- as.integer(which)
  if (any(!which %in% 1:6))
    stop("plot.krls_rr: `which` must be a subset of 1:6.")
  show <- rep(FALSE, 6L); show[which] <- TRUE

  yhat <- as.numeric(x$fitted)
  yv   <- as.numeric(x$y)
  rraw <- yv - yhat
  n <- length(yhat)
  if (n == 0L) stop("plot.krls_rr: fit has zero observations.")
  w <- if (!is.null(x$weights)) as.numeric(x$weights) else rep(1, n)

  # Hat matrix from K's eigen-decomp. We re-decompose K here (cheap
  # for n < 2000; large-n users can pre-compute via the fit's stored
  # K if they want to skip plot).
  K <- x$K
  if (is.null(K))
    stop("plot.krls_rr: fit has no stored K matrix; cannot compute leverages.")
  eo <- krls_eig_cpp(K)
  dvals <- as.numeric(eo$values)
  V     <- eo$vectors
  lam   <- x$lambda
  shrink <- dvals / (dvals + lam)
  # Hat diag: h_i = sum_k V[i,k]^2 * shrink_k
  h <- as.numeric((V * V) %*% shrink)
  h <- pmin(pmax(h, 0), 1 - .Machine$double.eps)

  effdf <- sum(shrink)
  rdf <- max(n - effdf, 1)
  sigma_hat <- if (!is.null(x$varmod) && !is.null(x$varmod$sigma_hat))
    x$varmod$sigma_hat
  else sqrt(sum(w * rraw^2) / rdf)

  rstd <- rraw * sqrt(w) / (sigma_hat * sqrt(1 - h))
  rstd[!is.finite(rstd)] <- NA_real_

  cook <- (rstd^2 / max(effdf, 1)) * h / (1 - h)
  cook[!is.finite(cook)] <- NA_real_

  if (is.null(labels.id)) labels.id <- as.character(seq_len(n))
  extrm <- function(v, k = id.n) {
    if (k < 1L) return(integer(0))
    finite <- which(is.finite(v))
    if (!length(finite)) return(integer(0))
    ord <- finite[order(-abs(v[finite]))]
    ord[seq_len(min(k, length(ord)))]
  }

  one_fig <- all(graphics::par("mfcol") == c(1L, 1L))
  if (one_fig && length(which) > 1L) {
    op <- graphics::par(mfrow = c(2L, 2L), oma = c(0, 0, 2, 0),
                        mar = c(4, 4, 2, 1))
    on.exit(graphics::par(op), add = TRUE)
  } else if (ask) {
    op <- graphics::par(ask = TRUE)
    on.exit(graphics::par(op), add = TRUE)
  }

  if (is.null(sub.caption)) {
    cl <- if (!is.null(x$call))
      paste(deparse(x$call, width.cutoff = 75L), collapse = " ")
    else "krls fit"
    sub.caption <- if (nchar(cl) > 90L)
      paste0(substring(cl, 1L, 87L), "...") else cl
  }

  if (show[1L]) {
    ylim <- range(rraw, na.rm = TRUE)
    if (id.n > 0L) ylim <- grDevices::extendrange(r = ylim, f = 0.08)
    graphics::plot(yhat, rraw, xlab = "Fitted values",
                   ylab = "Residuals",
                   main = main, ylim = ylim, type = "n", ...)
    panel(yhat, rraw, ...)
    graphics::abline(h = 0, lty = 3, col = "gray")
    idx <- extrm(rraw)
    if (length(idx))
      graphics::text(yhat[idx], rraw[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[1L]], side = 3, line = 0.25, cex = 0.85)
  }
  if (show[2L]) {
    qq <- stats::qqnorm(rstd, main = main,
                        ylab = "Standardized residuals", ...)
    if (qqline) stats::qqline(rstd, lty = 3, col = "gray")
    idx <- extrm(rstd)
    if (length(idx))
      graphics::text(qq$x[idx], qq$y[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[2L]], side = 3, line = 0.25, cex = 0.85)
  }
  if (show[3L]) {
    sqrtabs <- sqrt(abs(rstd))
    graphics::plot(yhat, sqrtabs, xlab = "Fitted values",
                   ylab = expression(sqrt(abs(`Standardized residuals`))),
                   main = main, type = "n", ...)
    panel(yhat, sqrtabs, ...)
    idx <- extrm(sqrtabs)
    if (length(idx))
      graphics::text(yhat[idx], sqrtabs[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[3L]], side = 3, line = 0.25, cex = 0.85)
  }
  if (show[4L]) {
    ylim <- c(0, max(cook, na.rm = TRUE) * 1.075)
    graphics::plot(seq_len(n), cook, type = "h", main = main,
                   xlab = "Obs. number", ylab = "Cook's distance",
                   ylim = ylim, ...)
    idx <- extrm(cook)
    if (length(idx))
      graphics::text(idx, cook[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[4L]], side = 3, line = 0.25, cex = 0.85)
  }
  if (show[5L]) {
    xlim <- c(0, max(h, na.rm = TRUE) * 1.05)
    ylim <- range(rstd, na.rm = TRUE, finite = TRUE)
    if (!all(is.finite(ylim))) ylim <- c(-3, 3)
    graphics::plot(h, rstd, xlim = xlim, ylim = ylim, xlab = "Leverage",
                   ylab = "Standardized residuals", main = main,
                   type = "n", ...)
    panel(h, rstd, ...)
    graphics::abline(h = 0, v = 0, lty = 3, col = "gray")
    if (length(cook.levels)) {
      hh <- seq.int(0.001, max(h, na.rm = TRUE), length.out = 101L)
      hh <- hh[hh < 1 & hh > 0]
      for (cl_lvl in cook.levels) {
        rr <- sqrt(cl_lvl * max(effdf, 1) * (1 - hh) / hh)
        graphics::lines(hh, rr, lty = 2, col = "red")
        graphics::lines(hh, -rr, lty = 2, col = "red")
      }
    }
    idx <- extrm(cook)
    if (length(idx))
      graphics::text(h[idx], rstd[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[5L]], side = 3, line = 0.25, cex = 0.85)
  }
  if (show[6L]) {
    hsc <- h / (1 - h)
    graphics::plot(hsc, cook,
                   xlab = expression(h[ii] / (1 - h[ii])),
                   ylab = "Cook's distance", main = main, type = "n", ...)
    panel(hsc, cook, ...)
    idx <- extrm(cook)
    if (length(idx))
      graphics::text(hsc[idx], cook[idx], labels = labels.id[idx],
                     cex = cex.id, pos = label.pos[1L])
    graphics::mtext(caption[[6L]], side = 3, line = 0.25, cex = 0.85)
  }

  if (!is.null(sub.caption) && length(which) > 1L && one_fig)
    graphics::mtext(sub.caption, outer = TRUE, cex = 0.9, line = 0.5)

  invisible(x)
}

## ============================================================
## Phase Q1 / A9 -- slim_krls() / unslim_krls() helpers.
##
## Strip heavy fields off a fit so saveRDS / serialisation is
## cheap. Two modes:
##
##   keep_predict = TRUE  (default): keeps everything predict()
##     needs (coeffs, sigma, lambda, X, scaling stats, factor
##     bookkeeping, Nystrom landmarks). Drops only the O(n^2)
##     and O(n*m) intermediates (K, V, Vty, vcov.c).
##   keep_predict = FALSE: keeps only inspection-grade summary
##     fields (coeffs, R2, Looe, avgderivatives,
##     var.avgderivatives, sigma, sigma_vec, lambda,
##     Neffective). Predict refuses to run on this fit.
##
## unslim_krls() is currently a no-op; re-fitting is required to
## rebuild the dropped fields.
## ============================================================

#' Strip heavy fields off a KRLS fit
#'
#' Removes large `n x n` (or `n x m`) intermediates from a fitted
#' `krls_rr` object so it serialises (`saveRDS`) much smaller.
#' Two modes:
#'
#' * `keep_predict = TRUE` (default): keeps everything
#'   `predict.krls_rr()` needs (coeffs, sigma / sigma_vec, lambda,
#'   the standardisation stats, factor bookkeeping, and Nystrom
#'   landmarks where applicable). Drops the `K`, eigenvector
#'   matrices `V` / `Vsq`, projected response `Vty`, and
#'   `vcov.c`.
#' * `keep_predict = FALSE`: keeps only inspection-grade summary
#'   fields (`coeffs`, `R2`, `Looe`, `avgderivatives`,
#'   `var.avgderivatives`, `sigma`, `sigma_vec`, `lambda`,
#'   `Neffective`). `predict()` will refuse to run.
#'
#' The returned object carries the flag `$slimmed = TRUE`.
#' `unslim_krls()` is a no-op (heavy intermediates can only be
#' rebuilt by refitting).
#'
#' @param fit A `krls_rr` fit.
#' @param keep_predict Logical. If `TRUE` (default), keep enough
#'   state for `predict()` to run.
#' @return A `krls_rr` object with heavy fields removed and
#'   `$slimmed = TRUE`.
#' @keywords internal
slim_krls <- function(fit, keep_predict = TRUE) {
  if (!inherits(fit, "krls_rr")) {
    stop("slim_krls: `fit` must be a `krls_rr` object.", call. = FALSE)
  }
  stopifnot(is.logical(keep_predict), length(keep_predict) == 1L,
            !is.na(keep_predict))

  ## Fields that are always safe to strip (heavy O(n^2) or O(n*m)
  ## intermediates that predict does not need for point predictions).
  ## NB: Phase Q2 adds `dvals` + `V` + `Vty` for posterior-variance
  ## predict. These are stripped here because predict.krls_rr's variance
  ## helper falls back to re-decomposing $K when ($V, $dvals) are
  ## missing — but $K is also stripped, so variance predict will fail
  ## on a slimmed fit (refit required). Document this in the man page.
  always_strip <- c("K", "V", "Vsq", "Vty", "vcov.c", "vcov.fitted",
                    "dvals",
                    ## Phase Q5: heavy logistic state (length-n vectors).
                    "eta_fitted", "H_diag")
  for (nm in always_strip) fit[[nm]] <- NULL

  ## When keep_predict = FALSE, also strip predict-only state.
  ## Keep only an inspection-grade summary set.
  if (!isTRUE(keep_predict)) {
    summary_keep <- c("coeffs", "R2", "Looe",
                      "avgderivatives", "var.avgderivatives",
                      "sigma", "sigma_vec", "sigma_kind",
                      "lambda", "Neffective",
                      "binary_y", "binaryindicator",
                      "ard_kind", "ard_alpha", "ard_cap", "ard_imp",
                      "whichkernel", "kernel_type", "poly_c",
                      "call", "approx",
                      ## Phase Q5: logistic-aware summary fields.
                      "loss", "deviance", "converged", "iter",
                      "loo_dev")
    cls <- class(fit)
    new_fit <- fit[intersect(names(fit), summary_keep)]
    class(new_fit) <- cls
    fit <- new_fit
  }

  fit$slimmed           <- TRUE
  fit$slim_keep_predict <- isTRUE(keep_predict)
  fit
}

#' Undo `slim_krls()` (placeholder)
#'
#' Heavy fields (`K`, `V`, `Vsq`, `Vty`, `vcov.c`,
#' `vcov.fitted`) cannot be reconstructed without `X` and `y` and
#' the original hyperparameters. This function therefore re-fits
#' is *not* attempted; it simply returns the input unchanged and
#' (optionally) prints a hint to refit. Reserved for a future
#' release where re-construction from cached state may become
#' available.
#'
#' @param fit A `krls_rr` fit previously passed through
#'   `slim_krls()`.
#' @return `fit`, unchanged. Refit `krls()` with the original
#'   call to rebuild the dropped fields.
#' @keywords internal
unslim_krls <- function(fit) {
  if (!inherits(fit, "krls_rr")) {
    stop("unslim_krls: `fit` must be a `krls_rr` object.", call. = FALSE)
  }
  if (!isTRUE(fit$slimmed)) {
    return(fit)
  }
  warning("unslim_krls: heavy fields cannot be reconstructed without ",
          "the original X / y; refit krls() with the original call ",
          "(stored on $call) to restore them.", call. = FALSE)
  fit
}

# The deprecated `autotune.grid` as a search space.
.krls_grid_space <- function(grid, kernel) {
  if (!is.numeric(grid) || !length(grid) || !all(is.finite(grid)))
    stop("krls: autotune.grid must hold finite numbers.", call. = FALSE)
  if (kernel == "linear")
    stop("krls: whichkernel = 'linear' has no kernel setting to search; do not supply ",
         "autotune.grid.", call. = FALSE)
  if (kernel == "gaussian" && any(grid <= 0))
    stop("krls: autotune.grid (values of sigma) must be positive.", call. = FALSE)
  if (any(grid < 0)) stop("krls: autotune.grid (values of poly_c) must be >= 0.", call. = FALSE)
  grid <- sort(unique(as.numeric(grid)))
  if (length(grid) < 2L)
    stop("krls: autotune.grid needs at least two values; use `sigma` or `poly_c` for one.", call. = FALSE)
  stats::setNames(list(rr_cat(grid)), if (kernel == "gaussian") "sigma" else "poly_c")
}
