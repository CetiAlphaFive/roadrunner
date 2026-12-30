# Component-wise P-spline gradient boosting

Fits a smooth, strictly additive model via component-wise functional
gradient boosting with penalised B-spline (P-spline) base-learners, one
per predictor column. At each of `mstop` boosting iterations the
algorithm selects the single base-learner that most reduces the current
loss (squared error for gaussian, binomial deviance for binomial),
updates only that component by a shrinkage-scaled Cholesky-backed ridge
solve, and repeats. The result is a smooth GAM with implicit variable
selection: predictors that are never selected retain a zero coefficient
vector, and `$selection_frequency` (fraction of iterations each
predictor was chosen) serves as a natural importance metric.

## Usage

``` r
bgam(x, ...)

# S3 method for class 'formula'
bgam(
  x,
  data = NULL,
  subset = NULL,
  na.action = c("impute", "omit"),
  weights = NULL,
  ...,
  y = NULL
)

# Default S3 method
bgam(
  x,
  y,
  family = c("gaussian", "binomial"),
  nu = 0.1,
  mstop = NULL,
  autotune = NULL,
  mstop_max = 300L,
  nfold = 5L,
  seed.cv = NULL,
  nknots = 20L,
  degree = 3L,
  dpen = 2L,
  df_target = 4,
  lambda_method = c("df", "fixed"),
  lambda_fixed = NULL,
  unpenalized = NULL,
  intercept = TRUE,
  weights = NULL,
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  n.boot = 0L,
  seed = NULL,
  nthreads = 0L,
  foldid = NULL,
  cluster = NULL,
  tune = NULL,
  ...
)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors (default method), or a
  model formula (formula method).

- ...:

  Passed to the default method from the formula method; otherwise
  currently unused.

- data:

  A data frame (formula method only).

- subset:

  Optional integer or logical row-subsetting vector passed to
  [`stats::model.frame()`](https://rdrr.io/r/stats/model.frame.html)
  (formula method only).

- na.action:

  How missing predictor values are handled. `"impute"` (default)
  replaces a missing numeric value with its column median and a missing
  factor, character or logical value with the column's most frequent
  level; `"omit"` drops the incomplete rows. Either way a warning is
  given. A fit that imputed stores a fill value for every predictor and
  [`predict()`](https://rdrr.io/r/stats/predict.html) reapplies them to
  `newdata`; after any other fit a row of `newdata` with a missing value
  gets an `NA` prediction. `NaN` and infinite values are an error, and
  so is a missing response.

- weights:

  Optional strictly positive numeric weight vector of length `nrow(x)`.
  Weights scale the pseudo-residual sum of squares used to fit and to
  select base-learners, and every other statistic of the fit is the
  weighted one: the starting value, the centre of a linear base-learner,
  the Gram matrix `lambda_j` is calibrated on, `$loss_path`. The
  cross-validation fits use the weights too, and the held-out loss is a
  weighted mean. Only the relative sizes of the weights matter: they are
  rescaled to mean one. With `lambda_method = "df"` and `mstop` given,
  whole-number weights give the fit of the data with each row repeated
  that many times; with `lambda_method = "fixed"` they do after
  `lambda_fixed` is divided by the mean weight. Default `NULL`
  (unweighted).

- y:

  Response vector of length `nrow(x)`. For `family = "binomial"`, must
  be binary: 0/1 numeric, `logical`, or a two-level `factor` (second
  level = 1).

- family:

  Response family: `"gaussian"` (default, squared-error loss) or
  `"binomial"` (logistic / binomial deviance, binary response).

- nu:

  Boosting shrinkage / learning rate. Must be in `(0, 1]`. Smaller
  values require more iterations but produce smoother solution paths.
  Default `0.1`.

- mstop:

  Number of boosting iterations to run. If you supply it, it is used as
  given. If `NULL` (default), it is chosen by k-fold cross-validation
  over the grid `seq(10, mstop_max, by = 10)` using MSE (gaussian) or
  binomial deviance (binomial) as the criterion. A successive-halving
  early-stop rule terminates the grid scan once CV loss rises more than
  2% of its range above the running best.

- autotune:

  Deprecated: leave it out. `TRUE` cross-validates also when `mstop` is
  supplied; `FALSE` runs `mstop_max` iterations when it is not.

- mstop_max:

  Maximum iterations for the CV grid. Default `300L`.

- nfold:

  Number of CV folds. Default `5L`.

- seed.cv:

  Integer seed for CV fold construction. Default `NULL`. Binomial CV
  folds are stratified by response class.

- nknots:

  Number of interior B-spline knots per predictor. Knots are spaced
  evenly over the range of the predictor column. Default `20L`, giving
  `K_j = nknots + degree + 1 = 24` columns per base-learner at defaults.

- degree:

  B-spline polynomial degree (1 to 5). Default `3L` (cubic B-splines).

- dpen:

  Order of the difference penalty (1 to `degree`). Default `2L`
  (second-order penalty, analogous to a thin-plate-spline roughness
  penalty; Eilers & Marx 1996).

- df_target:

  Target effective degrees of freedom per base-learner, i.e.
  `tr(S_j(lambda_j))`. Must be `> 1`. Default `4`. The ridge penalty
  `lambda_j` is calibrated per predictor via
  [`stats::uniroot`](https://rdrr.io/r/stats/uniroot.html). With
  `weights`, `S_j` is the smoother of the weighted fit,
  `B_j (B_j'WB_j + lambda_j P_j)^-1 B_j'W`.

- lambda_method:

  `"df"` (default): calibrate `lambda_j` from `df_target` per predictor.
  `"fixed"`: supply `lambda_j` directly via `lambda_fixed`.

- lambda_fixed:

  Numeric scalar or length-p vector of lambda values. Required when
  `lambda_method = "fixed"`; ignored otherwise. With `weights` it is
  applied to weights rescaled to mean one.

- unpenalized:

  Optional character vector of predictor column names to enter as linear
  (unpenalised, no-spline) base-learners. Useful for known-linear
  covariates or binary dummies. The column is centred by its training
  mean (the weighted mean when `weights` are given).

- intercept:

  If `TRUE` (default), initialise the additive predictor at `mean(y)`
  (gaussian) or `logit(clamp(mean(y), 0.001, 0.999))` (binomial). If
  `FALSE`, initialise at 0.

- encoding:

  Categorical-encoding strategy for data-frame `x` (default method
  only): one of `"onehot"` (default, current behavior), `"means"`,
  `"integer"`, or `"auto"`. The default `"onehot"` with
  `encoding_spec = NULL` preserves existing one-hot expansion exactly;
  any other mode (or a non-`NULL` `encoding_spec`) routes through
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).

- encoding_spec:

  Optional pre-built encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).
  Default `NULL`.

- n.boot:

  Number of bootstrap replicates for bagging. Default `0L` (no bagging).
  When `> 0`, [`predict()`](https://rdrr.io/r/stats/predict.html)
  returns the bag mean across the central fit and surviving replicates.
  Hyperparameters are frozen at the central-fit values; no
  cross-validation per replicate.

- seed:

  Optional integer RNG seed for the bagging loop. Default `NULL`.

- nthreads:

  Number of threads. `0` (the default) uses
  `getOption("roadrunner.nthreads")` when that is set and every
  available thread otherwise; `1` = serial execution. Threads run the
  cross-validation folds side by side and, when the data are large
  enough to gain from it, the scan over predictors in each boosting
  iteration. Results are byte-identical across all `nthreads` values.

- foldid:

  Optional fold numbers, one per row, for the cross-validation of
  `mstop`, or a logical vector with `TRUE` for the rows of one
  validation set that chooses it, in place of `nfold` and `seed.cv`.

- cluster:

  Optional vector that names a cluster for each row (no missing values),
  for the cross-validation of `mstop`: whole clusters are dealt into the
  `nfold` folds, so that the rows of a cluster are never split between
  the fitting and the held-out part of a fold. Use it when rows of a
  cluster are dependent (repeated measurements, duplicated rows): with
  folds drawn over the rows the held-out loss is then too low and too
  many steps are chosen. The folds hold equally many clusters, up to
  one, and are not stratified by class; with fewer clusters than `nfold`
  every cluster is a fold. The folds used are returned in `$cv$foldid`.
  Not together with `foldid`; ignored when `mstop` is supplied. `NULL`
  (default): folds are drawn over the rows.
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  passes its `cluster` here.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

## Value

An S3 object of class `"bgam"`, a named list with the following key
fields (full contract: 25+ fields):

- `coefficients`:

  List of p accumulated (nu-scaled) beta vectors, one per predictor.
  Zero-vector if the predictor was never selected.

- `fitted.values`:

  Fitted values on the response scale (probabilities for binomial;
  identical to `linear.predictors` for gaussian). For bagged fits, this
  is the bag mean.

- `linear.predictors`:

  Fitted values on the link scale.

- `residuals`:

  Residuals on the response scale (gaussian: `y - fitted`; binomial:
  deviance residuals).

- `selection_path`:

  Integer vector of length `mstop`, 1-based predictor index selected at
  each iteration.

- `selection_frequency`:

  Named numeric vector of length p; fraction of iterations each
  predictor was selected. Sums to 1.

- `loss_path`:

  Numeric vector of length `mstop`; training loss after each iteration:
  the mean squared error (gaussian) or the mean binomial deviance of the
  training rows, weighted by `weights` when they are given
  (`sum(w * loss) / sum(w)`). This is the loss the iterations minimise,
  and it never increases.

- `mstop`:

  Integer; iterations run (equals `mstop_opt` when cross-validation
  chose it).

- `cv`:

  List with `$grid`, `$cv_loss`, `$mstop_opt` when `mstop` was not
  supplied; `NULL` otherwise.

- `boot`:

  List with `$n.boot` and `$fits` when `n.boot > 0`; `NULL` otherwise.

- `base_learners`:

  List of p per-predictor lists, each containing `$knots`, `$K`,
  `$degree`, `$dpen`, `$lambda`, `$range`, `$chol`, `$B_train`, and for
  a linear base-learner `$center` (the training mean of the predictor,
  weighted when `weights` are given).

See also: `predict.bgam`, `print.bgam`, `summary.bgam`, `plot.bgam`.

## Details

Each base-learner is a cubic (or general degree-`d`) B-spline with
`nknots` interior knots spaced evenly over the range of the predictor,
penalised by a `dpen`-th order difference-penalty matrix \\D^T D\\
scaled by a ridge parameter \\\lambda_j\\ calibrated so the effective
degrees of freedom of the base-learner equals `df_target`. The penalty
leaves straight lines alone (with `dpen = 2`), so a linear effect is not
shrunk. Outside the training range each component continues as a
straight line. Near-constant predictors fall back automatically to
unpenalised linear base-learners (with a warning).

`bgam()` complements the rest of the roadrunner lineup: it is more
interpretable than
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
(explicit additive components, no kernel matrix), handles non-linearity
without manual basis specification unlike
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
and targets smooth monotonic / additive signals where
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)'s
piecewise-linear hinge functions may be less efficient. The complexity
per fit is O(n \* p \* K) per iteration (K ~ `nknots + degree + 1`),
making it practical for large-n, moderately large-p settings where
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
becomes memory-bound.

The formula method builds a standard model frame (factors expanded via
`model.matrix`, formula's `-1` disables the intercept initialisation),
stores `$terms` and `$xlevels` for
[`predict()`](https://rdrr.io/r/stats/predict.html), and dispatches to
the default method. The default method takes a numeric matrix directly.

## References

Buehlmann, P. and Yu, B. (2003). Boosting with the L2 loss: Regression
and classification. *Journal of the American Statistical Association*,
98(462):324–339.
[doi:10.1198/016214503000125](https://doi.org/10.1198/016214503000125)

Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
B-splines and penalties. *Statistical Science*, 11(2):89–121.
[doi:10.1214/ss/1038425655](https://doi.org/10.1214/ss/1038425655)

Hofner, B., Mayr, A., Robinzonov, N. and Schmid, M. (2014). Model-based
boosting in R: A hands-on tutorial using the R package mboost.
*Computational Statistics*, 29(1–2):3–35.
[doi:10.1007/s00180-012-0382-5](https://doi.org/10.1007/s00180-012-0382-5)

Schmid, M. and Hothorn, T. (2008). Boosting additive models using
component-wise P-splines. *Computational Statistics and Data Analysis*,
53(2):298–311.
[doi:10.1016/j.csda.2008.09.009](https://doi.org/10.1016/j.csda.2008.09.009)

## Examples

``` r
set.seed(1)
n <- 200
x <- matrix(rnorm(n * 4), n, 4)
y <- sin(x[, 1]) + 0.5 * x[, 2]^2 + rnorm(n, sd = 0.5)

# Fit with fixed mstop (fast, no CV)
fit <- bgam(x, y, mstop = 100, nthreads = 1)
print(fit)
#> Call:
#> bgam.default(x = x, y = y, mstop = 100, nthreads = 1)
#> 
#> bgam fit:  family = gaussian 
#>   n = 200   p (predictors) = 4 
#>   mstop = 100   nu = 0.1 
#>   nknots = 20   degree = 3   dpen = 2   df_target = 4 
#> 
#> Top-5 predictors by selection frequency:
#>    V2           : 0.45 
#>    V1           : 0.4 
#>    V3           : 0.09 
#>    V4           : 0.06 
#> 
#> Residual sigma: 0.5262 
predict(fit, x[1:3, ])
#> [1] -0.4705419  1.7800944  0.6288321

# Formula interface
df <- data.frame(y = y, x)
fit2 <- bgam(y ~ ., data = df, mstop = 50)
head(fit2$selection_frequency)
#>   X1   X2   X3   X4 
#> 0.46 0.54 0.00 0.00 
```
