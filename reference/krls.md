# Kernel Regularized Least Squares

Fits a Kernel Regularized Least Squares model with Gaussian kernel,
selecting the ridge penalty by leave-one-out cross-validation via the
closed-form identity of Hainmueller and Hazlett (2014). Marginal effects
and their variances are computed by default and returned on the original
`(X, y)` scale.

## Usage

``` r
krls(X, ...)

# S3 method for class 'formula'
krls(X, data = NULL, subset = NULL, ..., y = NULL)

# Default S3 method
krls(
  X,
  y,
  sigma = NULL,
  lambda = NULL,
  derivative = TRUE,
  binary = TRUE,
  vcov = TRUE,
  weights = NULL,
  subset = NULL,
  L = NULL,
  U = NULL,
  tol = NULL,
  eigtrunc = NULL,
  lambda.method = c("loo", "gcv", "cv", "mll"),
  lambda.grid = NULL,
  nfold = 0L,
  ncross = NULL,
  stratify = TRUE,
  seed.cv = NULL,
  cv.1se = FALSE,
  autotune = FALSE,
  autotune.grid = NULL,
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
  nystrom_eps = 1e-09,
  ard = c("none", "cheap"),
  ard.alpha = 1,
  ard.cap = 100,
  ard.imp = c("avgderiv", "vsq"),
  whichkernel = c("gaussian", "linear", "poly1", "poly2", "poly3", "poly4"),
  poly_c = 1,
  loss = c("ls", "logistic"),
  trace = NULL,
  nthreads = 0L,
  print.level = NULL,
  tune = NULL,
  ...
)

# S3 method for class 'krls_rr'
predict(
  object,
  newdata = NULL,
  se.fit = FALSE,
  interval = c("none", "pint"),
  level = 0.95,
  type = c("response", "link", "prob", "variance", "class"),
  unscale = FALSE,
  ...
)
```

## Arguments

- X:

  A numeric matrix or data frame of predictors (`n x p`). Constant
  columns are rejected. Factor / character columns in a data frame are
  expanded via `model.matrix(~ ., x)` (treatment contrasts, intercept
  dropped). Missing values are handled via `na.action` (see below).

- ...:

  Currently unused (caught for forward compatibility).

- data:

  Used only by the formula method. A data frame containing the variables
  referenced by the formula.

- subset:

  Optional integer or logical vector restricting which rows of `data` /
  `X` are used for the fit. Mirrors the formula-method behaviour. When
  `X` is supplied directly (matrix or data frame), `subset` slices `X`,
  `y`, and `weights` immediately after input validation; `NULL`
  (default) is a no-op and back-compatible.

- y:

  A numeric response vector or single-column matrix. Constant `y` is
  rejected.

- sigma:

  Gaussian-kernel bandwidth. Default `NULL`, which sets sigma via the
  geomean_p formula: `sqrt(median(d2) * p)` where `d2` are pairwise
  squared Euclidean distances on the standardised predictors and
  `p = ncol(X)`. May be supplied as a strictly positive scalar OR (since
  v0.0.0.9045) as a length-`ncol(X)` vector of per-feature lengthscales
  (manual ARD): the Gaussian kernel becomes
  `K_ij = exp(-sum_k (x_ik - x_jk)^2 / sigma_k)`. Vector form is
  incompatible with `autotune = TRUE` and with `approx = "nystrom"` in
  this version; both error at fit time. For per-feature `sigma`,
  lengthscales apply on the column-standardised predictor matrix used
  internally (a value of `1` corresponds to one unit of `sd(X[, k])`).

- lambda:

  Optional ridge penalty. If `NULL` (default), selected by
  golden-section search on the LOO error.

- derivative:

  Logical. If `TRUE` (default), compute pointwise marginal effects and
  their average per variable. Requires `vcov`.

- binary:

  Logical. If `TRUE` (default), columns of `X` with exactly two unique
  values are treated as binary and their marginal effects are replaced
  by predicted-Y first differences (matches
  [`KRLS::fdskrls`](https://rdrr.io/pkg/KRLS/man/fdskrls.html)).

- vcov:

  Logical. If `TRUE` (default), compute the coefficient covariance and
  the variance of average marginal effects.

- weights:

  Optional vector of observation weights (length `n`, strictly
  positive). Internally normalised to mean 1. Implements weighted KRLS
  via a `D K D` transform where `D = diag(sqrt(w))`.
  `weights = rep(1, n)` is byte-identical to the unweighted path.

- L, U:

  Optional lower / upper bracket for the lambda search. If `NULL`,
  defaults follow
  [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html).

- tol:

  Tolerance for the lambda golden section. Default `1e-6` (fixed,
  independent of `n`; was `1e-3 * n` in earlier versions). A fixed small
  tolerance gives 6-digit lambda precision regardless of sample size.

- eigtrunc:

  Optional eigenvalue truncation cutoff in `(0, 1]`. When set,
  eigenvalues below `eigtrunc * max(d)` are dropped from the solve.
  `NULL` (default) keeps all eigenvalues.

- lambda.method:

  Lambda-selection rule. `"loo"` (default) uses the closed-form
  leave-one-out golden-section search; `"cv"` uses K-fold CV over a grid
  (`nfold > 0` required). `"gcv"` uses the closed-form generalised
  cross-validation criterion (Craven & Wahba 1979) using the same
  eigendecomposition; recommended when `n` is large or LOO behaves
  unstably. `"mll"` (since v0.0.0.9049) selects lambda by minimising the
  negative Type-II marginal log- likelihood in the same eigenbasis.
  Incompatible with `approx = "nystrom"`.

- lambda.grid:

  Optional numeric vector of lambda candidates for
  `lambda.method = "cv"`. `NULL` (default) auto-generates a log-spaced
  grid in `[L, U]`.

- nfold:

  Number of CV folds for `lambda.method = "cv"` or for `autotune`. `0`
  (default) disables CV.

- ncross:

  Number of CV repetitions (each builds a fresh fold partition). Default
  `NULL`, which resolves to `2` for the autotune sigma search
  (repeated-CV stabilisation) and `1` for `lambda.method = 'cv'`.
  Explicit integer values are honoured in both paths.

- stratify:

  If `TRUE` (default), CV folds are quantile- stratified on `y`.

- seed.cv:

  Optional integer seed for the CV fold partition.

- cv.1se:

  If `TRUE`, applies the one-standard-error rule when picking lambda
  under CV (smallest model within 1 SE of the minimum mean CV-MSE).
  Default `FALSE`.

- autotune:

  If `TRUE`, runs an inner repeated-CV grid search over `sigma`
  (default: 9-point multiplicative grid centred on the median-heuristic
  sigma anchor, from `anchor * 0.125` to `anchor * 32`) and refits the
  winner on the full data using the one-standard-error rule (selects the
  largest sigma within 1 SE of the minimum CV-MSE). Default `FALSE`.

- autotune.grid:

  Optional numeric vector of `sigma` candidates for autotune. `NULL`
  (default) uses the 9-point anchor-centred grid
  `sigma_anchor * c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16, 32)` where
  `sigma_anchor` is the geomean_p anchor (`sqrt(median(d2) * p)` on the
  standardised predictors).

- autotune.nthreads:

  Integer. Number of worker threads used to evaluate the autotune
  `sigma` grid in parallel. `NULL` (default) reads from
  `getOption("roadrunner.krls.autotune.nthreads")`, and falls back to
  `1L` if unset. Capped at `length(autotune.grid)`. Only used when
  `autotune = TRUE`.

- autotune.speed:

  Speed/quality knob for autotune dispatch. Only used when
  `autotune = TRUE`. One of:

  - `"fast"`: scalar sigma grid only (v0.0.0.9046 behaviour exactly).

  - `"balanced"` (default): dispatches through cheap-tier ARD when
    `ncol(X) >= 20` or `ncol(X) >= nrow(X) / 10` (heuristic for high-p /
    sparse-signal regimes); otherwise scalar sigma only.

  - `"quality"`: always dispatches through ARD and sweeps a 6-cell grid
    over `ard.alpha in {0.5, 1, 2}` x `ard.imp in {"avgderiv", "vsq"}`;
    picks the winner by inner CV. On low-p dense data `"balanced"` is
    byte-equivalent to `"fast"`.

- autotune.warmstart:

  If `TRUE` (default), autotune first pre-fits on a 15% subsample
  (capped at 200 rows) and runs one ARD probe; if the probe does not
  improve held-out MSE over the isotropic baseline by more than 2%, the
  ARD dispatch branch is dropped and autotune collapses to scalar sigma
  only. Skipped when `n < 200` or `autotune.speed = "fast"`.

- varmod:

  Residual variance model used to construct prediction intervals via
  `predict(..., interval = "pint")`. `"none"` (default) disables PIs;
  `"const"` uses a homoscedastic `sigma_hat` estimated from the training
  residuals.

- n.boot:

  Number of bootstrap replicates for bagging. `0` (default) disables
  bagging. When `n.boot > 0`, prediction averages across `n.boot`
  replicate fits.

- na.action:

  How to handle missing values in the predictors, in both the formula
  and the matrix / data-frame interface. `"impute"` (default) fills a
  missing numeric value with the column's training median and a missing
  factor, character or logical value with the column's most frequent
  level (ties go to the first level); categorical values are filled
  before the factor columns are expanded. If anything was filled, the
  fit stores a fill value for every predictor (`$na.medians`,
  `$na.modes`) and [`predict()`](https://rdrr.io/r/stats/predict.html)
  fills missing values in `newdata` the same way. `"omit"` drops the
  rows with any missing predictor, together with their `y` and
  `weights`. A fit that stored no fill values returns `NA`, with a
  warning, for each `newdata` row that has a missing value. Missing `y`
  is always an error.

- encoding:

  Factor/character encoding for a data.frame `X`. `"onehot"` (default)
  reproduces the legacy one-hot expansion byte-for-byte; `"means"`,
  `"integer"`, and `"auto"` route through the shared
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
  encoder. Ignored for numeric-matrix and formula input.

- encoding_spec:

  Optional encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).
  When non-`NULL`, the encoder path is used even if
  `encoding = "onehot"`.

- approx:

  Either `"exact"` (default) or `"nystrom"`. The exact path runs the
  original O(n^3) eigendecomposition on the full kernel. `"nystrom"`
  replaces it with a low-rank Nystrom approximation anchored at
  `nystrom_m` landmarks, giving O(m^3) + O(n m^2) cost. At default
  `nystrom_m = ceiling(sqrt(n) * 3)` test RMSE is typically within +10%
  of exact on smooth DGPs.

- nystrom_m:

  Integer. Number of landmarks when `approx = "nystrom"`. Default `NULL`
  resolves to `ceiling(sqrt(n) * 3)` (e.g. n=2000 -\> m=135, n=5000 -\>
  m=213). Tuned empirically to keep test-set RMSE within +10% of exact
  on smooth DGPs. Ignored when `landmarks` is supplied explicitly.

- landmarks:

  NULL (default; auto-draw via `landmark_method`), an integer vector of
  row indices into X, or an m x d numeric matrix of landmark coordinates
  in the original X scale (auto-standardized internally using the
  training centers/scales).

- landmark_method:

  Either `"random"` (default; uniform subsample of training rows) or
  `"kmeans"` (Hartigan-Wong centers on standardized X; not bit-stable
  across R versions). Ignored when `landmarks` is supplied.

- landmark_seed:

  Optional integer seed for the local landmark draw. When supplied, uses
  `.with_seed()` to avoid disturbing the caller's global RNG state.
  Required for byte-identical fits across consecutive
  `krls(approx="nystrom")` calls.

- nystrom_eps:

  Numeric. Relative ridge floor applied to the landmark-kernel
  eigenvalues: `D_reg = max(D, nystrom_eps * max(D))`. Defaults to
  `1e-9`. Stabilizes the m x m eigendecomposition when landmarks are
  near-collinear; the fit object's `nystrom_diagnostics$floored_count`
  reports how many eigenvalues hit this floor (useful for tuning m).

- ard:

  Automatic ARD (per-feature lengthscale) selector. `"none"` (default)
  disables ARD selection; supply a scalar or length-`ncol(X)` vector
  `sigma` manually. `"cheap"` enables a two-pass orchestrator: pass 1
  fits an isotropic anchor `krls()` at `sigma_anchor`, derives
  per-feature importance from the average marginal effects (or row-mean-
  square gradient, see `ard.imp`), and pass 2 refits with
  `s_k = sigma_iso * (median(imp) / imp_k)^ard.alpha` clipped to
  `[sigma_iso / ard.cap, sigma_iso * ard.cap]`. Incompatible with
  `approx = "nystrom"` and with a user-supplied vector `sigma`; both
  error at fit time. When `autotune = TRUE` and the user supplies
  `ard = "cheap"` explicitly, autotune routes through ARD regardless of
  `autotune.speed`.

- ard.alpha:

  Mapping exponent on the importance ratio. `0` reduces to isotropic;
  recommended range `[0.5, 2.0]`. Default `1.0`.

- ard.cap:

  Symmetric multiplicative ceiling on per-feature bandwidth: `s_k` is
  clipped to `[sigma_iso / ard.cap, sigma_iso * ard.cap]`. Prevents
  eigendecomposition collapse on near-zero importance features. Default
  `100`.

- ard.imp:

  Importance source for the cheap-tier mapping. `"avgderiv"` (default)
  uses `|avgderivatives[k]|`; `"vsq"` uses `mean(derivatives[, k]^2)`, a
  slightly more robust signal.

- whichkernel:

  Kernel choice. `"gaussian"` (default) preserves the full
  back-compatible Gaussian RBF kernel. `"linear"` uses the inner-product
  kernel `K_ij = x_i' x_j`. `"poly1"`, `"poly2"`, `"poly3"`, `"poly4"`
  use `K_ij = (x_i' x_j + poly_c)^d` with `d = 1..4`. Non-Gaussian
  kernels are incompatible with `approx = "nystrom"`, with
  `ard != "none"`, and with vector `sigma`; all error at fit time.
  `var.avgderivatives` is not defined for non-Gaussian kernels in this
  version (returns `NA` with a one-shot warning).

- poly_c:

  Polynomial kernel offset constant. Default `1.0`. Used only when
  `whichkernel` starts with `"poly"`.

- loss:

  Loss function. `"ls"` (default) is kernel ridge least squares (the
  path through v0.0.0.9049). `"logistic"` minimises the binomial
  deviance plus `lambda * sum(coeffs^2)`, a ridge penalty on the kernel
  coefficients, by iteratively reweighted least squares (since
  v0.0.0.9050). Requires `y` strictly in `{0, 1}`. Incompatible with
  `approx = "nystrom"`, `lambda.method` in `c("gcv", "mll")`,
  `varmod != "none"`, and `predict(type = "variance")` — all error at
  fit / predict time.

- trace:

  Integer. `0` is silent, `> 0` enables progress diagnostics (currently:
  prints chosen lambda when `> 1`, golden-section progress when `> 2`).
  Replaces `print.level`.

- nthreads:

  Integer. Number of threads to use for the C++ kernel build /
  decomposition. `0` (default) means use
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).

- print.level:

  Deprecated alias for `trace`. Prefer `trace`.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

- object:

  A fitted `"krls"` object.

- newdata:

  A numeric matrix or data frame with the same columns as the training
  `X` (or matching the training formula). `NULL` returns
  `object$fitted`.

- se.fit:

  Logical. If `TRUE`, return pointwise standard errors of the
  predictions. Requires the fit was created with `vcov = TRUE`.

- interval:

  Prediction-interval mode. `"none"` (default) returns point predictions
  only; `"pint"` returns lower/upper bounds at confidence level `level`,
  requires the fit was created with `varmod = "const"` (or other
  non-`"none"` `varmod`).

- level:

  Confidence level for `interval = "pint"`. Default `0.95`.

- type:

  Prediction type. `"response"` (default) returns predictions on the
  original `y` scale. `"link"` is currently a synonym for `"response"`
  (KRLS has no GLM link; reserved for future logistic-loss extension).
  `"prob"` is valid only for binary fits (`y` has exactly two unique
  values) and returns `plogis(yhat)`. This is a calibration shortcut:
  the underlying fit is still least-squares loss, not logistic loss;
  values are clamped to `[0, 1]` but are not true posterior
  probabilities. `"variance"` (since v0.0.0.9049) returns the GP
  posterior variance `K** - K* (K + lambda I)^{-1} K*'` per row of
  `newdata`. Not supported for `approx = "nystrom"`.

- unscale:

  Logical. Only used when `type = "variance"`. If `TRUE`, multiplies the
  returned variance by `var(y_train)` so it sits on the original y
  scale; if `FALSE` (default), returns the standardised-scale variance.

## Value

An object of S3 class `c("krls_rr", "krls")` with components mirroring
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html): `K`, `coeffs`,
`Looe`, `fitted`, `X`, `y`, `sigma`, `lambda`, `R2`, `derivatives`,
`avgderivatives`, `var.avgderivatives`, `vcov.c`, `vcov.fitted`,
`binaryindicator`. Fits also carry `call`, `factor_info` (data-frame
input), `na.action`, `na.medians` and `na.modes`, and formula-method
fits `terms` and `xlevels`, for downstream
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`update()`](https://rdrr.io/r/stats/update.html), and
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) support.

`Looe` follows the
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) scale
convention: it is the sum of squared leave-one-out residuals on the
*standardised* `y` scale multiplied by `sd(y)`, so its units are
`[y^2 / sd_y] = [y]`. This is preserved for downstream compatibility
with code that consumed
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) output; it is
**not** the LOO MSE in raw-`y` squared units.

## Details

Three call styles are supported (mirrors
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)):

- `krls(X, y, ...)` – matrix / numeric interface (back-compatible).

- `krls(y ~ x1 + x2 + ..., data = df, ...)` – formula interface with
  factor expansion and derived terms (`I(x^2)`, `poly(x, 2)`, etc).

- `krls(df, y, ...)` where `df` is a data frame with numeric + factor /
  character columns – expands categorical columns via
  `model.matrix(~ ., df)` (treatment contrasts, intercept dropped).

The numerical pipeline mirrors
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) exactly:

1.  `X` and `y` are standardised (column-centred, unit sd).

2.  The Gaussian kernel `K_ij = exp(-||x_i - x_j||^2 / sigma)` is built
    in parallel C++.

3.  `K` is eigendecomposed. All subsequent solves use the eigen-basis
    closed forms, never inverting `K + lambda I` directly.

4.  `lambda` is selected by golden-section search on the closed-form LOO
    error sum, with the same `(L, U, tol)` bracket as
    [`KRLS::krls`](https://rdrr.io/pkg/KRLS/man/krls.html).

5.  Marginal effects use the closed-form identity
    `dy/dx_k = -(2/sigma) * (X_k * (K c) - K diag(c) X)_k`, computed
    without forming the `n x n` distance matrix.

6.  Output is unstandardised back to the original `(X, y)` scale.

At a fixed `(sigma, lambda)`, fits agree with
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) to
floating-point precision (typically `< 1e-12` on coefficients, fitted
values, and marginal effects for `n <= 1000`). Wall-clock time is
roughly `6-10x` faster than
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) at `n >= 500`
when marginal effects and variance estimates are requested.

Memory scales as `O(n^2)`: the kernel and its squared eigenvector matrix
are both stored. Expect about `0.4 * n^2 / 1e6` MB of peak working
memory (e.g. ~400MB at `n = 1000`, ~10GB at `n = 5000`).

**Scale-aware sigma default (geomean_p anchor, v0.0.0.9041)**

When `sigma = NULL`, roadrunner sets the Gaussian-kernel bandwidth using
the *geomean_p* formula: let `d2_ij = ||Xs_i - Xs_j||^2` be the pairwise
squared Euclidean distances on the standardised predictor matrix `Xs`;
then `sigma = sqrt(median({d2_ij : i < j}) * ncol(Xs))`. This is the
geometric mean of the raw median heuristic and `p = ncol(X)`, and
empirically lands in the sweet spot between the two extremes. At
`n=500, p=10` on standardised N(0,1) data it yields `sigma ~ 13.5`,
versus `~ 18-19` for the raw median and `10` for
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html)'s fixed
default.

**Why geomean_p**: a 15-DGP head-to-head vs
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html)
(REQ-20260518-003, iter-2) with the geomean_p anchor shows roadrunner
**wins 12/15 DGPs, loses 0/15, ties 3/15**. The raw median anchor
(v0.0.0.9040) won only 4/15 DGPs because it over-smoothed locally
nonlinear signals (exp-decay, interaction, tanh-interaction, poly2) by
selecting sigma ~2x too wide. The geomean_p anchor preserves
scale-awareness (adapts to the actual data distribution, unlike the
hard-coded `sigma = p`) while avoiding over-smoothing.

For `n > 500` the pairwise distance matrix is `O(n^2)`; to keep the
default cheap, a 500-row subsample is drawn with a fixed seed
(`set.seed(2718)`) so the result is deterministic within a session.

**Autotune can return the default width**

The autotune grid is centred on the default `sigma`. When the
cross-validated loss is lowest at the grid centre, the 1-SE rule selects
the default, and the fit is identical to the one without autotune. This
is expected where the default is already well chosen, and is not a
failure of autotune. Autotune changes the fit when a different width
predicts better, most clearly on sparse or near-linear signals, where a
much wider kernel wins.

Since v0.0.0.9042 the autotune inner loop is parallelised over sigma
candidates using `RcppParallel` (TBB). The pairwise squared-distance
matrix is computed once per CV fold and reused across every sigma in the
grid (`exp(-D / sigma)` is then a cheap elementwise op). Determinism is
preserved: each worker writes to a unique slot in the output vectors, so
the result is byte-identical regardless of `autotune.nthreads`. Pass
`autotune.nthreads = 1` to force strictly sequential execution.

## Note

At a fixed `(sigma, lambda)` fits remain byte-identical to all earlier
versions of roadrunner KRLS. The four defaults changed in v0.0.0.9040
(`sigma`, `tol`, autotune nfold/ncross, autotune grid) only affect
results when those arguments are left at `NULL` / at their default.
Restore any old default explicitly: `sigma = ncol(X)`,
`tol = 1e-3 * nrow(X)`, `nfold = 5`, `ncross = 1`,
`autotune.grid = ncol(X) * c(0.25, 0.5, 1, 2, 4, 8)`.

The sigma anchor formula was refined in v0.0.0.9041 from the raw median
(`median(d2)`) to the geomean_p formula (`sqrt(median(d2) * p)`). To
restore the v0.0.0.9040 median anchor, pass
`sigma = stats::median(as.numeric(stats::dist(scale(X)))^2)`.

Phase 1 speedup (v0.0.0.9042): parallel autotune assumes single-threaded
BLAS for the small kernel operations inside the parallel region. If you
have set a high process-global BLAS thread count (e.g. via
`RhpcBLASctl::blas_set_num_threads(8)`), consider resetting to 1 around
`krls(..., autotune = TRUE)` calls to avoid oversubscription. The
BLAS-heavy distance computation runs OUTSIDE the parallel region and
benefits from multi-threaded BLAS.

`approx = "nystrom"` is currently incompatible with observation
`weights` and with user-supplied lambda-search bracket `L`/`U`/`tol`.
Both error with a clear message at fit time. `vcov = TRUE` is supported
in the single-fit Nystrom path but the resulting `vcov` is for the
m-length dual coefficients, not the n-length kernel coefficients. Phase
3 may extend these.

Since v0.0.0.9043 `krls()` supports an opt-in Nystrom low-rank
approximation via `approx = "nystrom"`. Replacing the full n x n
eigendecomposition with an m x m one (m = `nystrom_m`, default
`ceiling(sqrt(n) * 3)`) gives ~5x speedup at n=2000 and ~10x at n=5000
with RMSE typically within +10% of the exact fit on smooth DGPs.
Landmarks default to a uniform random subsample of training rows; pass
`landmark_method = "kmeans"` for centroidal landmarks. Fits are
byte-identical at fixed `landmark_seed` and `seed.cv`.

## References

Hainmueller, J. and C. Hazlett (2014). "Kernel Regularized Least
Squares: Reducing Misspecification Bias with a Flexible and
Interpretable Machine Learning Approach." *Political Analysis*
22(2):143–168.

## Examples

``` r
set.seed(1)
n <- 100
X <- matrix(rnorm(n * 3), n, 3)
colnames(X) <- c("age", "income", "score")
y <- sin(X[, 1]) + 0.5 * X[, 2]^2 - 0.3 * X[, 3] +
  rnorm(n, sd = 0.2)

fit <- krls(X, y)
fit
#> Kernel Regularized Least Squares (KRLS)
#>   n = 100   p = 3 
#>   sigma = 3.813   lambda = 0.0334    R^2  = 0.9752 
#> 
#> Average Marginal Effects:
#>         age      income       score 
#>  0.63884014 -0.09647939 -0.29149574 
fit$avgderivatives           # average marginal effect per variable
#>            age      income      score
#> [1,] 0.6388401 -0.09647939 -0.2914957
summary(fit)
#> Kernel Regularized Least Squares (KRLS)
#>   n = 100  p = 3  sigma = 3.813  lambda = 0.0334  R^2 = 0.9752
#>   Effective df: 38
#> 
#> Average Marginal Effects:
#>         Estimate  Std. Err  t value  Pr(>|t|)    
#> age     0.638840  0.023402  27.2980 < 2.2e-16 ***
#> income -0.096479  0.020016  -4.8202 5.185e-06 ***
#> score  -0.291496  0.019748 -14.7611 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Quartiles of Pointwise Marginal Effects:
#>           age     income      score
#> 25% 0.4754746 -0.6008473 -0.3891834
#> 50% 0.7702698 -0.1837754 -0.2939748
#> 75% 0.8639875  0.5092312 -0.2253649

## Formula interface with mixed numeric + factor predictors.
df <- data.frame(age = X[, 1], income = X[, 2],
                 region = factor(sample(c("N", "S"), n, replace = TRUE)),
                 y = y)
fit_f <- krls(y ~ age + income + region, data = df)

## Predictions on new data with pointwise SEs.
Xnew <- matrix(rnorm(20 * 3), 20, 3)
colnames(Xnew) <- colnames(X)
pr <- predict(fit, Xnew, se.fit = TRUE)
head(pr$fit)
#>            [,1]
#> [1,]  1.5848851
#> [2,]  0.1478878
#> [3,] -0.2889895
#> [4,] -1.0200798
#> [5,] -0.1713794
#> [6,]  1.1831310
head(pr$se.fit)
#>            [,1]
#> [1,] 0.07969493
#> [2,] 0.17351787
#> [3,] 0.08553042
#> [4,] 0.09601494
#> [5,] 0.16210436
#> [6,] 0.13080313
```
