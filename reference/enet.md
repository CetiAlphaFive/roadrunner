# Elastic-net regression with a cross-validated lambda

Fits the elastic-net penalised logistic regression path of Friedman,
Hastie and Tibshirani (2010) and chooses the penalty `lambda` by K-fold
cross-validation of the binomial deviance (`family = "binomial"`, the
default) or of the squared error (`family = "gaussian"`, see below). The
binomial model minimises, over the intercept \\\beta_0\\ and
coefficients \\\beta\\, \$\$-\frac{1}{\sum_i w_i}\sum_i w_i
\ell_i(\beta_0, \beta) +
\lambda\left\[\frac{1-\alpha}{2}\\\beta\\\_2^2 +
\alpha\\\beta\\\_1\right\],\$\$ where \\\ell_i\\ is the binomial
log-likelihood of observation \\i\\ and, with `standardize = TRUE`, the
penalty applies to the coefficients of the standardised predictors.
Coefficients are always reported on the original scale.

## Usage

``` r
enet(x, ...)

# S3 method for class 'formula'
enet(x, data = NULL, ...)

# Default S3 method
enet(
  x,
  y,
  alpha = 0.5,
  nfolds = 5L,
  foldid = NULL,
  lambda = NULL,
  nlambda = 100L,
  standardize = TRUE,
  intercept = TRUE,
  weights = NULL,
  seed = NULL,
  nthreads = 0L,
  thresh = 1e-07,
  maxit = 100000L,
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  family = c("binomial", "gaussian"),
  ...
)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors, or a model formula for
  the formula method.

- ...:

  Arguments passed to `enet.default()` (formula method); ignored
  otherwise.

- data:

  A data frame, for the formula method.

- y:

  For `family = "binomial"`, a binary response of length `nrow(x)`: a
  0/1 numeric vector, a logical vector, or a factor with two levels (the
  second level is the modelled class); each class needs at least two
  observations. For `family = "gaussian"`, a finite numeric vector (or a
  logical, taken as 0/1) with at least two distinct values.

- alpha:

  The elastic-net mixing parameter in \[0, 1\]: 1 is the lasso, 0 is
  ridge regression. Default `0.5`.

- nfolds:

  Number of cross-validation folds, at least 3. Ignored when `foldid` is
  given.

- foldid:

  Optional vector of fold labels, one per row (at least three distinct
  values). Overrides `nfolds` and `seed`.

- lambda:

  Optional decreasing sequence of penalty values. Default `NULL`
  generates `nlambda` values from the data.

- nlambda:

  Number of `lambda` values to generate. Default `100`.

- standardize:

  Logical; standardise the predictors before fitting. Default `TRUE`.

- intercept:

  Logical; fit an (unpenalised) intercept. Default `TRUE`. For the
  formula method the default follows the formula's intercept term.

- weights:

  Optional positive observation weights of length `nrow(x)`.

- seed:

  Seed for the random fold assignment. `NULL` (default) draws one from
  R's random number stream, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) reproduces a fit; a
  whole number fixes the folds without touching R's stream. Ignored when
  `foldid` is given.

- nthreads:

  Number of threads for the fold fits. `0` (the default, taken from
  `getOption("roadrunner.nthreads")` when set) uses
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  Results are identical for any value.

- thresh:

  Convergence threshold of coordinate descent: a cycle has converged
  when no coefficient update changes the weighted least-squares loss by
  more than `thresh` times the null deviance. Default `1e-7`.

- maxit:

  Maximum number of coordinate-descent passes over the data, summed over
  all `lambda` values of one path. If it is reached the path is cut at
  the last converged `lambda`, with a warning. Default `1e5`.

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

- encoding:

  How factor or character columns of a data-frame `x` are converted:
  `"onehot"` (default, treatment dummies as in
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)),
  `"means"`, `"integer"` or `"auto"`; see
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).

- encoding_spec:

  Optional per-column encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).

- family:

  `"binomial"` (default; logistic regression for a binary response) or
  `"gaussian"` (linear regression for a continuous response).

## Value

An object of class `"enet"`: a list with the path (`lambda`, intercepts
`a0`, coefficient matrix `beta` with one column per `lambda`, number of
nonzero coefficients `df`, fraction of null deviance explained
`dev.ratio` (\\R^2\\ for the gaussian family), and `nulldev`), the CV
curve (`cvm`, `cvsd`, `cvup`, `cvlo`), `lambda.min`, `lambda.1se`, their
positions `index`, the `foldid` used, and the settings of the fit.

## Details

**Algorithm.** Predictors are centred by their weighted mean (when there
is an intercept) and scaled by their weighted standard deviation
(divisor the sum of the weights). The `lambda` sequence starts at the
smallest value with every coefficient zero, \\\lambda\_{max} = \max_j
\|\sum_i w_i x\_{ij} (y_i - \bar y)\| / (\sum_i w_i \max(\alpha,
0.001))\\ for the standardised predictors, and decreases log-linearly
over `nlambda` values to \\\lambda\_{max}\\ times 0.01 when there are
fewer observations than columns, else times 0.0001. Each solution is
warm-started from the previous one. For each `lambda` an outer Newton
loop forms the quadratic approximation to the log-likelihood and an
inner coordinate-descent loop solves the penalised weighted
least-squares problem, cycling over the nonzero coefficients between
full cycles. The sequential strong rule of Tibshirani et al. (2012) with
checks of the Karush-Kuhn-Tucker conditions restricts each solve to the
predictors that can be active. A fitted probability within \\10^{-9}\\
of 0 or 1 is set to 0 or 1 in the Newton step. With a generated sequence
the path stops early, after at least five values, once the fraction of
null deviance explained changes by less than \\10^{-5}\\ between
successive values or exceeds 0.999 (as it will under perfect
separation); a supplied `lambda` is fitted in full. A column that is
constant gets a zero coefficient for every `lambda`; a column constant
on the training rows of one fold is left out of that fold's fit only.

**Cross-validation.** Each training fold is fitted with its own `lambda`
sequence (or the supplied `lambda`); its coefficients are interpolated
linearly in `lambda` at the full-data values (held constant beyond the
ends of its path) to predict the held-out fold. The held-out deviance
uses probabilities clamped to \\\[10^{-5}, 1 - 10^{-5}\]\\. `cvm` is the
weight-averaged deviance over the folds and `cvsd` its standard error
over the folds. `lambda.min` is the `lambda` with the smallest `cvm` and
`lambda.1se` the largest `lambda` whose `cvm` is within one `cvsd` of
that minimum. These rules are those of
`glmnet::cv.glmnet(family = "binomial")`, whose results `enet()`
reproduces given the same `foldid`. The full-data path and the folds are
fitted in parallel over `nthreads`.

**Gaussian family.** With `family = "gaussian"` the response is
continuous and the model minimises, in glmnet's scaling,
\$\$\frac{1}{2}\sum_i \tilde w_i (y_i - \beta_0 - z_i^\top\beta)^2 +
\lambda\left\[\alpha\\\beta\\\_1 + \frac{1-\alpha}{2
s_y}\\\beta\\\_2^2\right\],\$\$ where \\\tilde w_i\\ are the weights
rescaled to sum to one, \\z_i\\ the standardised predictors and \\s_y\\
the weighted standard deviation of `y` (about zero without an
intercept). The factor \\1/s_y\\ on the ridge part is what glmnet's own
rescaling of `y` produces: it fits `y / s_y` and reports `lambda` times
\\s_y\\, so the lasso part is the same on both scales and the ridge part
is not. The response itself is not standardised and `lambda` is on the
scale of `y`. \\\lambda\_{max}\\ is the binomial formula with the
gradient at the weighted mean of `y`. The loss is exactly quadratic, so
each `lambda` needs one coordinate-descent solve (no Newton loop). At
\\\alpha = 0\\ (ridge) the first `lambda` is not the null model and is
solved exactly (the coefficients are small but nonzero, about 2e-3 in a
simulated check, and match the closed-form ridge solution); glmnet
reports an essentially null first solution there (coefficients near
1e-36), so a path comparison with `glmnet()` at `alpha = 0` should skip
index 1. A generated path stops early, after at least five values, once
the \\R^2\\ gained between successive values is below \\10^{-5}\\ of the
current \\R^2\\, or \\R^2\\ exceeds 0.999. Cross-validation proceeds in
two stages, as in `cv.glmnet(lambda = fit$lambda)`: the full-data path
is fitted first, then each training fold on exactly those `lambda`
values (no interpolation); the held-out loss is the weighted squared
error, `cvm` its weight-averaged mean over the folds, and `cvsd` the
standard error over the folds. `dev.ratio` is \\R^2\\ and `nulldev` is
the weighted total sum of squares about the weighted mean (about zero
without an intercept). With `intercept = FALSE` and `standardize = TRUE`
the scale is still the centred standard deviation, as in glmnet. Given
the same `foldid` and a tight `thresh`, coefficients along the path and
the CV choice agree with
[`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html)
and
[`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
(`family = "gaussian"`).

Missing predictor values follow `na.action`; a missing response is an
error.

## References

Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software* 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Tibshirani, R., Bien, J., Friedman, J., Hastie, T., Simon, N., Taylor,
J. and Tibshirani, R. J. (2012). Strong rules for discarding predictors
in lasso-type problems. *Journal of the Royal Statistical Society B*
74(2), 245-266.

## See also

[`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md),
[`coef.enet()`](https://cetialphafive.github.io/roadrunner/reference/coef.enet.md)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(200 * 10), 200, 10)
y <- rbinom(200, 1, plogis(x[, 1] - x[, 2]))
fit <- enet(x, y, nthreads = 1)
fit
#> Elastic-net logistic regression, alpha = 0.5
#> 5-fold cross-validation over 66 lambda values (binomial deviance)
#> 
#>      Lambda Index Measure      SE Nonzero
#> min 0.03797    28   1.112 0.05421       6
#> 1se 0.11595    16   1.159 0.03184       3
predict(fit, x[1:5, ])
#> [1] 0.2512470 0.3286624 0.1609190 0.8535316 0.8164803
coef(fit, s = "lambda.1se")
#> (Intercept)          V1          V2          V3          V4          V5 
#> -0.05798029  0.65598635 -0.27268399  0.00000000  0.00000000  0.00000000 
#>          V6          V7          V8          V9         V10 
#> -0.01981480  0.00000000  0.00000000  0.00000000  0.00000000 

df <- data.frame(am = factor(mtcars$am), mtcars[c("wt", "hp", "qsec")])
fit2 <- enet(am ~ ., data = df, seed = 1, nthreads = 1)
predict(fit2, df[1:3, ], type = "class")
#>     Mazda RX4 Mazda RX4 Wag    Datsun 710 
#>             1             1             1 
#> Levels: 0 1

# a continuous response
yc <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
fit3 <- enet(x, yc, family = "gaussian", alpha = 1, seed = 1, nthreads = 1)
coef(fit3, s = "lambda.1se")
#> (Intercept)          V1          V2          V3          V4          V5 
#>  0.01528504  0.71106264 -0.28977459  0.00000000  0.00000000  0.00000000 
#>          V6          V7          V8          V9         V10 
#>  0.00000000  0.00000000  0.00000000  0.00000000  0.00000000 
```
