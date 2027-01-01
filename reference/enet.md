# Elastic-net regression with a cross-validated lambda

Fits the elastic-net penalised regression path of Friedman, Hastie and
Tibshirani (2010) and chooses the penalty `lambda` by K-fold
cross-validation. The outcome can be continuous, binary, a count, a
class among several, a survival time, several continuous outcomes at
once, or anything a [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
family describes.
[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
and
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
are the two ends of the elastic net. The model minimises, over the
intercept \\\beta_0\\ and coefficients \\\beta\\, \$\$-\frac{1}{\sum_i
w_i}\sum_i w_i \ell_i(\beta_0, \beta) + \lambda\sum_j
v_j\left\[\frac{1-\alpha}{2}\beta_j^2 + \alpha\|\beta_j\|\right\],\$\$
where \\\ell_i\\ is the log-likelihood of observation \\i\\ (for a glm
family, minus half its deviance), \\v_j\\ the penalty factor of
predictor \\j\\ (1 by default) and, with `standardize = TRUE`, the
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
  family = NULL,
  offset = NULL,
  strata = NULL,
  penalty.factor = NULL,
  exclude = NULL,
  lower.limits = -Inf,
  upper.limits = Inf,
  lambda.min.ratio = NULL,
  dfmax = NULL,
  pmax = NULL,
  relax = FALSE,
  gamma = c(0, 0.25, 0.5, 0.75, 1),
  maxp = NULL,
  type.measure = c("default", "mse", "deviance", "class", "auc", "mae", "C"),
  grouped = TRUE,
  alignment = c("lambda", "fraction"),
  keep = FALSE,
  type.multinomial = c("ungrouped", "grouped"),
  standardize.response = FALSE,
  cox.ties = c("efron", "breslow"),
  squares = FALSE,
  interactions = FALSE,
  tune = NULL,
  ...
)
```

## Arguments

- x:

  A numeric matrix, a sparse matrix (Matrix package) or a data frame of
  predictors, or a model formula for the formula method. A formula may
  hold [`offset()`](https://rdrr.io/r/stats/offset.html) and, for a Cox
  model, `strata()` terms.

- ...:

  Arguments passed to `enet.default()` (formula method); otherwise an
  unknown argument gives a warning.

- data:

  A data frame, for the formula method.

- y:

  The response: see the families above. For two classes, a 0/1 numeric
  vector, a logical vector or a factor (the second level is the modelled
  class).

- alpha:

  The elastic-net mixing parameter in \[0, 1\]: 1 is the lasso, 0 is
  ridge regression. Default `0.5`. With several values the best is
  chosen by cross-validation.

- nfolds:

  Number of cross-validation folds, at least 3, or 0 to fit the path
  without cross-validation. Ignored when `foldid` is given.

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

  The outcome type, a name or a family object; see above. The default
  `NULL` chooses from `y`: `"cox"` for a `Surv` object, `"binomial"` for
  a 0/1 or logical vector or a factor with two levels, `"multinomial"`
  for more levels, `"mgaussian"` for a matrix and `"gaussian"` for any
  other numeric vector. (Counts are not told from other numbers: ask for
  `"poisson"`.)

- offset:

  Optional numbers added to the linear predictor, one per row (a matrix
  with a column per class or response for `"multinomial"` and
  `"mgaussian"`).

- strata:

  Optional strata of a Cox model, one value per row.

- penalty.factor:

  Penalty factors: one number, one per column, a vector named by columns
  (or by the factor they come from; the others get 1), the word
  `"adaptive"`, or a function of any of `x`, `y` and `weights` that
  returns them. A function is called again on the rows of each training
  fold. See above.

- exclude:

  Columns to leave out, by number or name, or a function returning them,
  called like `penalty.factor`.

- lower.limits, upper.limits:

  Bounds on the coefficients (on the scale of `x`): one number, one per
  column, or a named vector. Lower limits must be at most 0 and upper
  limits at least 0.

- lambda.min.ratio:

  Smallest generated `lambda` as a fraction of the largest; the default
  is given above.

- dfmax, pmax:

  Optional limits: a generated path ends once a solution has more than
  `dfmax` nonzero coefficients, or before more than `pmax` predictors
  have ever been nonzero.

- relax:

  Logical; also refit without penalty, see above. Default `FALSE`.

- gamma:

  For `relax = TRUE`, the shares of the penalised fit to cross-validate,
  in \[0, 1\].

- maxp:

  Largest active set to refit; default the number of rows minus 3. Later
  points of the path keep the last refit.

- type.measure:

  What to cross-validate: `"deviance"`, `"mse"`, `"mae"` (mean absolute
  error), `"class"` (misclassification; binomial and multinomial),
  `"auc"` (binomial) or `"C"` (Harrell's concordance; cox). The default
  is the mean squared error for the gaussian families and the deviance
  otherwise.

- grouped:

  Logical; compute the measure and its standard error from one value per
  fold (default), or from one value per observation. For a Cox deviance,
  `FALSE` uses the partial likelihood within each held-out fold.

- alignment:

  How folds are matched to the full-data path: at the same `"lambda"`
  (default) or at the same `"fraction"` of progress along their own
  sequences.

- keep:

  Logical; also return `fit.preval`, the linear predictor of every
  observation from the fold that held it out.

- type.multinomial:

  `"ungrouped"` (default) or `"grouped"`; see above.

- standardize.response:

  Logical; for `"mgaussian"`, scale each response to unit variance for
  the fit. Coefficients are on the original scale.

- cox.ties:

  `"efron"` (default, as in
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)) or
  `"breslow"` (the default of glmnet 5.2).

- squares, interactions:

  Logical; add the square of every predictor, and the product of every
  pair of predictors, as further columns; see *Squares and
  interactions*. Both are `FALSE` by default. With `tune`, both are
  tried unless you set them; `FALSE` then keeps them out.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

## Value

An object of class `"enet"`: a list with the path (`lambda`, intercepts
`a0`, coefficients `beta` with one column per `lambda`, number of
nonzero coefficients `df`, fraction of null deviance explained
`dev.ratio`, and `nulldev`), the CV curve (`cvm`, `cvsd`, `cvup`,
`cvlo`), `lambda.min`, `lambda.1se`, their positions `index`, the
`foldid` used, and the settings of the fit. For several classes or
responses `beta` is a list with one matrix for each and `a0` a matrix;
for a sparse `x` the matrices are sparse. A relaxed fit has `gamma.min`,
`gamma.1se` and `relaxed`, with the refitted coefficients and the CV
curves by `gamma`.

## Details

**Families.** `family` is chosen from `y` when it is not given.

- `"gaussian"`: least squares for a numeric `y`; see below.

- `"binomial"`: logistic regression for two classes, or a two-column
  matrix of counts or proportions (the second column is modelled).

- `"poisson"`: log-linear regression for counts.

- `"multinomial"`: the symmetric multinomial model for a factor, or a
  matrix with a column of counts or proportions per class. Each class
  has its own coefficients. `type.multinomial = "grouped"` lets a
  predictor enter for all classes or none, by the penalty
  \\\\\beta_j\\\_2\\ on its coefficients in place of \\\|\beta_j\|\\.

- `"mgaussian"`: least squares for the columns of a numeric matrix
  together, with the grouped penalty.

- `"cox"`: the Cox proportional hazards model for a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  response, right censored or with start and stop times, optionally
  stratified. Tied event times are handled as `cox.ties` says.

- A family object such as `Gamma(link = "log")`,
  `binomial(link = "probit")` or `MASS::negative.binomial(2)`. Common
  links and variances run in compiled code; any other family is
  evaluated through its own R functions, on one thread.
  [`gaussian()`](https://rdrr.io/r/stats/family.html),
  [`binomial()`](https://rdrr.io/r/stats/family.html) and
  [`poisson()`](https://rdrr.io/r/stats/family.html) with their default
  links are the same as the names in quotes.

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
of 0 or 1 is set to 0 or 1 in the Newton step. For families other than
plain logistic regression a Newton step that raises the objective is
halved until it does not. With a generated sequence the path stops
early, after at least five values, once the fraction of null deviance
explained changes by less than \\10^{-5}\\ between successive values or
exceeds 0.999 (as it will under perfect separation); a supplied `lambda`
is fitted in full. A column that is constant gets a zero coefficient for
every `lambda`; a column constant on the training rows of one fold is
left out of that fold's fit only.

**Controlling the penalty.** `penalty.factor` multiplies `lambda` for
each predictor. A factor of 0 leaves the predictor unpenalised, so that
it is always in the model, and `Inf` (or `exclude`) keeps it out. As in
glmnet the factors are rescaled to sum to the number of columns.
`penalty.factor = "adaptive"` gives the adaptive lasso of Zou (2006):
the factors are the reciprocals of the absolute coefficients of a ridge
regression, computed afresh within every training fold so that the
cross-validation stays honest. `lower.limits` and `upper.limits` bound
the coefficients; `lower.limits = 0` makes them all nonnegative.

**Relaxed fits.** With `relax = TRUE` every active set on the path is
refitted without penalty, and the cross-validation chooses `lambda`
together with the share `gamma` of the penalised fit in a mix of the two
linear predictors. The refits are solved directly rather than by
coordinate descent (unless coefficients have limits), so they are exact
also for strongly correlated predictors.

**Squares and interactions.** `squares = TRUE` adds the square of each
predictor and `interactions = TRUE` the product of each pair, so that
the model can bend and one effect can depend on another, while the
penalty drops the terms that do not help. They are named `x1^2` and
`x1:x2`. A predictor has its (weighted) mean subtracted first, except in
a sparse `x`, so `x1^2` is the coefficient of \\(x_1 - \bar x_1)^2\\.
Squares of two-valued columns and products of two levels of one factor
are left out. An added column has twice the penalty of its predictors
(the larger of the two), and is excluded with either of them;
`lower.limits` and `upper.limits` do not apply to it. To set these for
an added column, use its name. A `penalty.factor` that is a function
gets the matrix with all columns. For prediction a value outside the
range of the training data counts as the nearest end of that range in
the added columns, because squares run away quickly; bounding what a
flexible lasso may extrapolate is an idea taken from the hal9001 package
(Hejazi, Coyle and van der Laan, 2020). With \\p\\ predictors there are
up to \\p(p-1)/2\\ products, which takes time and memory when there are
hundreds.

**Choosing alpha.** With several values of `alpha` each is
cross-validated on the same folds and the fit with the best value of the
measure is returned; `alpha.cv` holds the comparison.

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
reproduces given the same `foldid`; the same holds for the other
families and measures. For `"auc"` and `"C"` larger is better and the
rules are turned round. The deviance of a Cox model in a fold is that of
all rows minus that of the training rows (`grouped = TRUE`), per unit of
weight. Random folds are balanced on the classes of a multinomial
outcome and on the events of a Cox model. The full-data path and the
folds are fitted in parallel over `nthreads`.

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

Simon, N., Friedman, J., Hastie, T. and Tibshirani, R. (2011).
Regularization paths for Cox's proportional hazards model via coordinate
descent. *Journal of Statistical Software* 39(5), 1-13.
[doi:10.18637/jss.v039.i05](https://doi.org/10.18637/jss.v039.i05)

Hejazi, N. S., Coyle, J. R. and van der Laan, M. J. (2020). hal9001:
Scalable highly adaptive lasso regression in R. *Journal of Open Source
Software* 5(53), 2526.
[doi:10.21105/joss.02526](https://doi.org/10.21105/joss.02526)

Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal
of the American Statistical Association* 101(476), 1418-1429.
[doi:10.1198/016214506000000735](https://doi.org/10.1198/016214506000000735)

## See also

[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md),
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md),
[`predict.enet()`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md),
[`coef.enet()`](https://cetialphafive.github.io/roadrunner/reference/coef.enet.md),
[`plot.enet()`](https://cetialphafive.github.io/roadrunner/reference/plot.enet.md),
[`enet_assess()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md)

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

# counts, with one predictor left unpenalised and no negative coefficients
yp <- rpois(200, exp(0.5 * x[, 1]))
fit4 <- enet(x, yp, family = "poisson", penalty.factor = c(0, rep(1, 9)),
             lower.limits = 0, seed = 1, nthreads = 1)
coef(fit4)
#> (Intercept)          V1          V2          V3          V4          V5 
#>  0.07349868  0.43563309  0.00000000  0.00000000  0.03090325  0.00000000 
#>          V6          V7          V8          V9         V10 
#>  0.00000000  0.05716571  0.00000000  0.00000000  0.00000000 

# three classes, alpha chosen by cross-validation
fit5 <- enet(as.matrix(iris[1:4]), iris$Species, alpha = c(0, 0.5, 1),
             seed = 1, nthreads = 1)
fit5$alpha.cv
#>   alpha   lambda.min       cvm       cvsd
#> 1   0.0 0.0434995774 0.5741003 0.02913530
#> 2   0.5 0.0005592369 0.1582381 0.02915511
#> 3   1.0 0.0017974079 0.1618300 0.02962181
```
