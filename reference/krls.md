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
  cluster = NULL,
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
  incompatible with `approx = "nystrom"`, which gives an error. For
  per-feature `sigma`, lengthscales apply on the column-standardised
  predictor matrix used internally (a value of `1` corresponds to one
  unit of `sd(X[, k])`).

- lambda:

  Optional ridge penalty. If `NULL` (default), selected by
  golden-section search on the LOO error. A supplied value is used as
  given, also with `approx = "nystrom"`.

- derivative:

  Logical. If `TRUE` (default), compute pointwise marginal effects and
  their average per variable. Requires `vcov`. `approx = "nystrom"` has
  no marginal effects: left at its default the argument is not used
  there (the fit has no `derivatives`), and `derivative = TRUE` given
  explicitly is an error.

- binary:

  Logical. If `TRUE` (default), columns of `X` with exactly two unique
  values are treated as binary and their marginal effects are replaced
  by predicted-Y first differences (matches
  [`KRLS::fdskrls`](https://rdrr.io/pkg/KRLS/man/fdskrls.html)). Used
  only when marginal effects are computed.

- vcov:

  Logical. If `TRUE` (default), compute the coefficient covariance and
  the variance of average marginal effects.

- weights:

  Optional vector of observation weights (length `n`, strictly
  positive). Internally normalised to mean 1, so their scale does not
  matter. They are case weights: the columns of `X` and `y` are centred
  and scaled by their weighted means and weighted standard deviations,
  and the fit minimises the weighted squared error (weighted KRLS via a
  `D K D` transform where `D = diag(sqrt(w))`). Whole-number weights act
  as numbers of copies of the rows, up to a conversion of `lambda` and
  `sigma`; see *Weights* in Details. `weights = rep(1, n)` is
  byte-identical to the unweighted path, and so are any equal weights up
  to rounding. Not available with `approx = "nystrom"`.

- L, U:

  Optional lower / upper bracket for the lambda search. If `NULL`,
  defaults follow
  [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html), except that
  `L` is at least `1.5e-8` times the largest eigenvalue of a singular
  kernel matrix (one with repeated rows, say): below that the fit is
  rounding error. With `approx = "nystrom"` they bound its leave-one-out
  search in the same way.

- tol:

  Tolerance for the lambda golden section. Default `1e-6` (fixed,
  independent of `n`; was `1e-3 * n` in earlier versions). A fixed small
  tolerance gives 6-digit lambda precision regardless of sample size.
  Also the tolerance of the search of `approx = "nystrom"`.

- eigtrunc:

  Optional eigenvalue truncation cutoff in `(0, 1]`. When set,
  eigenvalues below `eigtrunc * max(d)` are dropped from the solve.
  `NULL` (default) keeps all eigenvalues. Not available with
  `approx = "nystrom"` (an error).

- lambda.method:

  Lambda-selection rule. `"loo"` (default) uses the closed-form
  leave-one-out golden-section search; `"cv"` uses K-fold CV over a grid
  (`nfold > 0` required). `"gcv"` uses the closed-form generalised
  cross-validation criterion (Craven & Wahba 1979) using the same
  eigendecomposition; recommended when `n` is large or LOO behaves
  unstably. `"mll"` (since v0.0.0.9049) selects lambda by minimising the
  negative Type-II marginal log- likelihood in the same eigenbasis.
  `approx = "nystrom"` chooses lambda by leave-one-out error only:
  `"cv"`, `"gcv"` and `"mll"` give an error with it.

- lambda.grid:

  Optional numeric vector of lambda candidates for
  `lambda.method = "cv"`. `NULL` (default) auto-generates a log-spaced
  grid in `[L, U]`.

- nfold:

  Number of CV folds for `lambda.method = "cv"`. `0` (default) disables
  CV.

- ncross:

  Number of CV repetitions (each builds a fresh fold partition). Default
  `NULL`, which means `1`.

- stratify:

  If `TRUE` (default), CV folds are quantile- stratified on `y`.

- seed.cv:

  Optional integer seed for the CV fold partition, and for the bootstrap
  samples of `n.boot`. R's random-number stream is left as it was.

- cv.1se:

  If `TRUE`, applies the one-standard-error rule when picking lambda
  under CV (smallest model within 1 SE of the minimum mean CV-MSE).
  Default `FALSE`.

- autotune, autotune.grid, autotune.nthreads, autotune.speed,
  autotune.warmstart:

  Deprecated: use `tune = TRUE`. `autotune = TRUE` gives a warning and
  runs that search, with `nfold` (5 if not given), `ncross` and
  `seed.cv` for its folds. `autotune.grid` still gives the values of
  `sigma` (of `poly_c` for a polynomial kernel) to compare; the other
  three are ignored.

- varmod:

  Residual variance model used to construct prediction intervals via
  `predict(..., interval = "pint")`. `"none"` (default) disables PIs;
  `"const"` uses a homoscedastic `sigma_hat` estimated from the training
  residuals: the square root of their sum of squares over `n` minus the
  effective degrees of freedom (`Neffective`). Also with
  `approx = "nystrom"`.

- n.boot:

  Number of bootstrap replicates for bagging. `0` (default) disables
  bagging. When `n.boot > 0`, prediction averages the fit and `n.boot`
  replicate fits, each to a bootstrap sample of the rows (drawn with
  `seed.cv`) with the `sigma` and `lambda` of the fit. With
  `approx = "nystrom"` every replicate is a Nystrom fit on the landmarks
  of the central fit (the same points; they are not drawn again), so
  `landmark_seed` fixes the landmarks and `seed.cv` the samples.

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
  error at fit time.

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
  prints chosen lambda when `> 1`, golden-section progress when `> 2`,
  the latter on the exact route only). Replaces `print.level`.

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

- cluster:

  Optional vector that names a cluster for each row (no missing values;
  with `subset`, one value per row of `X`, like `weights`). `lambda` is
  then chosen by the leave-cluster-out error instead of the
  leave-one-out error: every row is predicted by the fit without all
  rows of its cluster. Use it when rows of a cluster are dependent
  (repeated measurements, duplicated rows): the other rows of its
  cluster otherwise inform the held-out prediction of a row, the error
  is too low and too small a `lambda` is chosen. No refit is made; see
  *Clusters* in Details for the formula and its cost. `Looe` is then the
  leave-cluster-out sum. With `lambda.method = "cv"` whole clusters are
  dealt into the folds (also for `loss = "logistic"`, where this is the
  only use of `cluster`); `"gcv"` and `"mll"` leave no rows out and give
  an error with it. Available with `weights`, `approx = "nystrom"` and
  `ard = "cheap"`. At least two clusters are needed; one row per cluster
  is the default behaviour exactly. With `tune` the clusters are given
  to
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  which keeps them together in its folds and hands every fit the
  clusters of its rows. `NULL` (default): rows are left out one at a
  time.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  passes its `cluster` here.

- object:

  A fitted `"krls"` object.

- newdata:

  A numeric matrix or data frame with the same columns as the training
  `X` (or matching the training formula). `NULL` returns
  `object$fitted`. A matrix with column names must have the training
  names; its columns are put in the training order.

- se.fit:

  Logical. If `TRUE`, return pointwise standard errors of the
  predictions. Requires the fit was created with `vcov = TRUE`. For a
  fit with `approx = "nystrom"` they come from `vcov_alpha`, the
  covariance of its coefficients: `sd(y)^2 k(x, Z) vcov_alpha k(Z, x)`
  with `Z` the landmarks.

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
  probabilities. `"class"` returns 0 or 1: whether that value (the
  fitted probability for `loss = "logistic"`) exceeds 0.5. `"variance"`
  (since v0.0.0.9049) returns the GP posterior variance
  `K** - K* (K + lambda I)^{-1} K*'` per row of `newdata`. Not supported
  for `approx = "nystrom"`.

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
**not** the LOO MSE in raw-`y` squared units. With `weights` each
squared residual is multiplied by its weight (rescaled to mean one) and
`sd(y)` is the weighted standard deviation; see *Weights* in Details.
With `cluster` the residuals are those of every row in the fit without
its whole cluster (and the fit has `loo_unit = "cluster"`); see
*Clusters* in Details.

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

**Tuning**

`tune = TRUE` searches `sigma` and, when the data have more than one
column, `ard.alpha` among 0 (one width for all columns), 0.5 and 1 (a
width for each column, `ard = "cheap"`); `poly_c` for a polynomial
kernel. Trials are scored by leave-one-out error. Of the trials within
1% of the best, the one with the widest kernel is used: with little
signal, a very narrow kernel scores as well as any while it reproduces
the training rows.

**Clusters**

With `cluster`, the loss the search for `lambda` minimises is the sum
over all rows of the squared residual of the row in the fit without its
whole cluster. Write `G = K + lambda I` and `c = G^-1 y` (the
coefficients). For the rows `B` of a cluster those residuals are
`(G^-1[B, B])^-1 c[B]`: the block of `G^-1` for the cluster, solved
against its coefficients. For a cluster of one row this is
`c[i] / G^-1[i, i]`, the leave-one-out residual. The blocks come from
the eigendecomposition the fit already has, so one evaluation costs
about `n * sum(size^2)` operations over the clusters, against `n^2` for
leave-one-out: little more for small clusters, and up to `n^3 / 4` when
a cluster holds half the rows. With `weights` each squared residual is
multiplied by the weight of its row, as in `Looe` without clusters. With
`approx = "nystrom"` the fit left out of is kernel ridge on the Nystrom
kernel matrix, with the landmarks held fixed (a landmark that is a row
of the left-out cluster stays a landmark).

`cluster` does not change the fit at a given `lambda` and `sigma`; it
changes which `lambda` is chosen, and `Looe`. The default `sigma` does
not depend on it.

**Weights**

With `weights`, write `w` for the weights divided by their mean. Each
column of `X`, and `y`, is centred at its weighted mean
`m = sum(w * x) / n` and divided by its weighted standard deviation
`sqrt(sum(w * (x - m)^2) / (n - 1))`; the coefficients then minimise
`sum(w * (ys - K c)^2) + lambda * sum(c * K c)` on the standardised
data. Multiplying all weights by a constant changes nothing, and equal
weights give the unweighted fit.

Whole-number weights are numbers of copies. Let the data with row `i`
repeated `weights[i]` times have `N` rows, and
`kappa = N * (n - 1) / (n * (N - 1))`. The unweighted fit to the
repeated data with `sigma = s` and `lambda = l` and the weighted fit to
the distinct rows with `sigma = s * kappa` and `lambda = l * n / N` have
the same predictions and marginal effects. (For `whichkernel = "linear"`
and `"poly1"` to `"poly4"`, of degree `d`: `poly_c * kappa` and
`lambda = l * n / N * kappa^d`.) The conversion is there because the
weights are rescaled to mean one and both fits use the divisor `n - 1`,
of their own number of rows, in the standard deviations. The default
`sigma` and the leave-one-out choice of `lambda` count each row once,
whatever its weight (the left-out unit is a row with its whole weight),
so at the defaults the two fits agree only approximately.

`Looe` is then `sd(y)` times the sum of `w[i]` times the squared
leave-one-out residual of row `i` on the standardised scale, with
`sd(y)` the weighted standard deviation. `R2` is computed without the
weights. Fits with unequal `weights` made before v0.0.0.9107
standardised without the weights.

## Note

At a fixed `(sigma, lambda)` unweighted fits remain byte-identical to
all earlier versions of roadrunner KRLS. The four defaults changed in
v0.0.0.9040 (`sigma`, `tol` and two of tuning) only affect results when
those arguments are left at `NULL` / at their default. Restore any old
default explicitly: `sigma = ncol(X)`, `tol = 1e-3 * nrow(X)`.

The sigma anchor formula was refined in v0.0.0.9041 from the raw median
(`median(d2)`) to the geomean_p formula (`sqrt(median(d2) * p)`). To
restore the v0.0.0.9040 median anchor, pass
`sigma = stats::median(as.numeric(stats::dist(scale(X)))^2)`.

`approx = "nystrom"` is currently incompatible with observation
`weights`, with `eigtrunc`, with `lambda.method` other than `"loo"`,
with `ard = "cheap"`, a vector `sigma`, a kernel other than the
Gaussian, `loss = "logistic"`, an explicit `derivative = TRUE` and
`predict(type = "variance")`. Each errors with a clear message. A
supplied `lambda` is used as given, and `L`, `U`, `tol` bound and stop
its leave-one-out search as on the exact route. `n.boot`, `varmod`,
`cluster`, and in [`predict()`](https://rdrr.io/r/stats/predict.html)
`se.fit`, `interval = "pint"` and every other `type`, work as on the
exact route. `vcov = TRUE` gives `vcov_alpha`, the covariance of the m
coefficients of the landmarks, not of n kernel coefficients. The fit has
`Looe` but no `K`, `derivatives`, `vcov.c` or `vcov.fitted`.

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
