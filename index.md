# roadrunner [![roadrunner hex sticker](reference/figures/roadrunner_hex.png)](https://github.com/CetiAlphaFive/roadrunner/blob/main/man/figures/roadrunner_hex.png)

Fast, low-dependency, underutilized machine learning algorithms in R.
Useful for causal plug-ins (e.g., nuisance fits in DML) or simple
predictive applications.

`roadrunner` ships C++ backed implementations of classical ML algorithms
with thin, base-R-style interfaces. For the moment, twelve algorithms:

- **[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)**
  – Multivariate Adaptive Regression Splines (MARS).
- **[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)**
  – Kernel Regularized Least Squares (KRLS).
- **[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)**
  – Penalized Linear Discriminant Analysis (L1 / fused-lasso).
- **[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)**
  – Ordinary and weighted least squares.
- **[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)**
  – Binary logistic regression by IRLS.
- **[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)**
  – Component-wise P-spline gradient boosting.
- **[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)**
  – Random forests with the options of `ranger` and `grf`’s non-causal
  forests (classification, regression, probability, quantile, survival,
  local linear, multi-output, boosted).
- **[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)**
  – Random ferns.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)**
  – Elastic-net logistic regression with a cross-validated penalty.
- **[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)**
  – A single classification tree (CART).
- **[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)**,
  **[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)**
  – Linear and quadratic discriminant analysis.

Plus
**[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)**
– a cross-fitted, stacked ensemble of these built-in algorithms and
optionally external learners (`ranger` random forests and `dbarts`
BART), built for Double Machine Learning and causal-forest nuisance
estimation.

## Package design

- **Low dependency.** Only `Rcpp`, `RcppArmadillo`, and `RcppParallel`.
- **Fast.** C++ engines via `Rcpp` with multi-core scoring via
  `RcppParallel`.
- **Deterministic.** Fits are bit-for-bit identical across thread counts
  at a fixed seed.
- **Simple API.** Base-R style: formula and matrix interfaces and
  standard S3 methods (`predict`, `print`, `summary`, `plot`).

## Install

``` r

# install.packages("pak")
pak::pak("CetiAlphaFive/roadrunner")
```

## Speed and accuracy against the reference packages

![Fitting time of each reference package divided by roadrunner's, one
thread](reference/figures/README-speed.png)

Every fitter is tested against the package it is usually compared with,
and timed against it. Each cell is roadrunner / reference, with the
speed-up in parentheses.

| Fitter | Reference | Task | Rows × columns | Fit, 1 thread | Fit, 8 threads | Predict, 1 thread | Accuracy, roadrunner / reference |
|:---|:---|:---|:---|---:|---:|---:|:---|
| [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md) | earth | MARS regression, degree 2 | 10,000 × 10 | 68 ms / 350 ms (5.1×) | 25 ms / 350 ms (14×) † | 1.7 ms / 4.5 ms (2.7×) | MSE: 1.09 / 1.13 |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | KRLS | kernel regularised least squares, exact | 1,500 × 5 | 525 ms / 3.9 s (7.3×) | 504 ms / 3.9 s (7.6×) † | 25 ms / 146 ms (5.9×) | MSE: 0.471 / 0.408 |
| [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md) | penalizedLDA | penalised LDA, L1, K = 2 | 2,000 × 500 | 12 ms / 54 ms (4.6×) | 12 ms / 54 ms (4.6×) † | 8.9 ms / 69 ms (7.8×) | misclassification: 0.189 / 0.189 |
| [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md) | [`lm()`](https://rdrr.io/r/stats/lm.html) | least squares, formula | 200,000 × 20 | 144 ms / 70 ms (0.5×) | one thread only | 3.1 ms / 1.8 ms (0.6×) | MSE: 1.35 / 1.35 |
| [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md) | [`glm()`](https://rdrr.io/r/stats/glm.html) | logistic regression, formula | 200,000 × 20 | 547 ms / 543 ms (1.0×) | one thread only | 3.2 ms / 1.9 ms (0.6×) | misclassification: 0.252 / 0.252 |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | mboost | P-spline boosting, 200 steps | 5,000 × 6 | 235 ms / 172 ms (0.7×) | 152 ms / 172 ms (1.1×) † | 29 ms / 426 ms (15×) | MSE: 2.87 / 2.88 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, classification | 20,000 × 20 | 4.3 s / 27 s (6.3×) | 566 ms / 3.7 s (6.5×) | 279 ms / 2.3 s (8.1×) | misclassification: 0.326 / 0.327 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, regression | 20,000 × 20 | 6.2 s / 28 s (4.5×) | 839 ms / 3.7 s (4.4×) | 302 ms / 2.2 s (7.4×) | MSE: 1.39 / 1.44 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, class probabilities | 20,000 × 20 | 4.1 s / 26 s (6.5×) | 547 ms / 3.6 s (6.7×) | 309 ms / 3.0 s (9.8×) | Brier score: 0.425 / 0.424 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, survival | 5,000 × 20 | 28 s / 410 s (15×) | 3.6 s / 123 s (34×) | 648 ms / 29 s (45×) | C-index: 0.698 / 0.698 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | grf | honest forest, regression | 20,000 × 20 | 5.2 s / 24 s (4.6×) | 680 ms / 3.3 s (4.8×) | 203 ms / 2.1 s (10×) | MSE: 1.43 / 1.43 |
| [`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md) | grf | forest, quantiles | 20,000 × 20 | 23 s / 23 s (1.0×) | 2.9 s / 3.1 s (1.1×) | 2.3 s / 3.1 s (1.4×) | pinball loss: 0.308 / 0.308 |
| [`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md) | grf | honest forest, class probabilities | 20,000 × 20 | 9.0 s / 33 s (3.7×) | 1.2 s / 4.6 s (4.0×) | 284 ms / 2.9 s (10×) | Brier score: 0.421 / 0.421 |
| [`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md) | grf | honest forest, survival | 5,000 × 20 | 14 s / 15 s (1.0×) | 1.8 s / 1.9 s (1.0×) | 1.7 s / 1.8 s (1.0×) | C-index: 0.701 / 0.701 |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md) | rFerns | random ferns, 500 of depth 5 | 20,000 × 20 | 40 ms / 101 ms (2.5×) | 9.9 ms / 15 ms (1.5×) | 19 ms / 30 ms (1.6×) | misclassification: 0.344 / 0.349 |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | glmnet | elastic-net logistic, 5-fold CV | 20,000 × 50 | 633 ms / 801 ms (1.3×) | 194 ms / 801 ms (4.1×) † | 0.55 ms / 2.8 ms (5.1×) | log loss: 0.510 / 0.510 |
| [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md) | rpart | classification tree | 20,000 × 20 | 24 ms / 89 ms (3.7×) | 9.5 ms / 89 ms (9.4×) † | 0.84 ms / 5.5 ms (6.6×) | misclassification: 0.389 / 0.389 |
| [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md) | MASS | linear discriminant analysis | 20,000 × 50 | 15 ms / 75 ms (5.1×) | 6.6 ms / 75 ms (11×) † | 1.4 ms / 26 ms (19×) | misclassification: 0.314 / 0.314 |
| [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md) | MASS | quadratic discriminant analysis | 20,000 × 50 | 15 ms / 47 ms (3.1×) | 7.3 ms / 47 ms (6.3×) † | 20 ms / 34 ms (1.7×) | misclassification: 0.322 / 0.322 |

At one thread roadrunner fitted faster in 14 of the 19 comparisons, by
1.3 to 15 times. It was level with the reference in three
([`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
against [`glm()`](https://rdrr.io/r/stats/glm.html), and
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
and
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
against grf) and slower in two:
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
took about twice as long as [`lm()`](https://rdrr.io/r/stats/lm.html),
and
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
about 1.4 times as long as mboost, which it passes at 8 threads.
Prediction was faster or level everywhere except
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
where a call takes 2 to 3 milliseconds either way. Accuracy is the same
to the digits shown wherever the two packages fit the same model, and
close elsewhere; it comes from one simulated data set, so small
differences mean little. The
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
row differs because the two packages choose different default kernel
widths and penalties: given the same `sigma` and `lambda` their fits
agree to about 1e-13.

Where the algorithm is deterministic the agreement goes further than the
accuracy column, and the test suite checks it:
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
and
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
posteriors match MASS to about 1e-15,
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
grows the same tree as rpart apart from exact ties between splits, and
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
picks the same `lambda.min` as `cv.glmnet()` on the same folds. The
forests and ferns use their own random streams, so they match ranger,
grf and rFerns in distribution, not draw for draw.

**Method.** Times are the median elapsed seconds of three runs (five for
the tree), at `nthreads = 1` and `nthreads = 8`; a call under half a
second is repeated and the time per call reported. † marks a reference
package with no thread argument: its one-thread time is used in the
8-thread column.
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
have no thread argument either. Simulated data of the size shown,
Gaussian predictors (uniform for the MARS and boosting rows, which use
Friedman’s first benchmark function), with 20,000 test rows (2,000 for
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
5,000 for
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md))
on which predictions are timed and scored. Every function runs at its
defaults, with these exceptions, made so that both sides do the same
work:

- [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  and [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) both use
  the exact solver (`approx = "exact"` and `approx = "none"`); KRLS
  otherwise switches to a Nyström approximation above 500 rows.
- `rpart()` runs with `xval = 0, maxsurrogate = 0, maxcompete = 0`: by
  default it also cross-validates the tree ten times and searches for
  surrogate and competing splits, none of which
  [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
  computes. With rpart’s defaults the same fit took 835 ms.
- [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  and `PenalizedLDA()` use `lambda = 0.1` and `K = 2` with no tuning;
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  and `gamboost()` take 200 steps with `nu = 0.1` and matching P-spline
  settings (20 knots, cubic, second-order difference penalty), with no
  tuning;
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  and `cv.glmnet()` use `alpha = 0.5` and the same five folds; both
  ferns models have 500 ferns of depth 5.
- Forests have 500 trees and `seed = 1`. Against ranger both sides run
  at their defaults, which differ in places (in regression
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  tries 6 variables per split and `ranger()` 4). The honest regression
  row compares
  [`grf::regression_forest()`](https://rdrr.io/pkg/grf/man/regression_forest.html)
  with
  `frf(honesty = TRUE, replace = FALSE, sample.fraction = 0.5, mtry = 20, min.node.size = 5, alpha = 0.05, poisson.mtry = TRUE, ci.group.size = 2)`.
  Fit times include the out-of-bag predictions the forest functions
  compute by default.

Accuracy: test mean squared error, misclassification rate, Brier score,
binomial log loss, pinball loss averaged over the 0.1, 0.5 and 0.9
quantiles, and Harrell’s C-index of the predicted restricted mean
survival time. Machine: an 8-core Intel Core i7-10700K, the job pinned
to the 8 physical cores with nothing else running; R 4.6.1 with Intel
MKL as BLAS, held to one thread; GCC 16.2. roadrunner 0.0.0.9073 and
every reference package (earth 5.3.6, KRLS 1.7-1, penalizedLDA 1.1,
mboost 2.9-14, ranger 0.18.0, grf 2.6.1, rFerns 6.0.0, glmnet 5.2, rpart
4.1.27, MASS 7.3-66) were built from source with `-O2`; penalizedLDA is
archived on CRAN and came from the CRAN archive. The script is
[`dev/bench/readme_bench.R`](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/bench/readme_bench.R),
the results are in
[`dev/bench/readme_bench.csv`](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/bench/readme_bench.csv),
and
[`dev/bench/readme_table.R`](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/bench/readme_table.R)
draws the table and the chart from them.

## Usage

### MARS via `ares()`

``` r

library(roadrunner)

# Regression
fit <- ares(mpg ~ ., data = mtcars, degree = 2)
predict(fit, head(mtcars))

# Classification
y <- as.integer(mtcars$am)
fitc <- ares(as.matrix(mtcars[, -9]), y, family = "binomial")
predict(fitc)

# Hands-free hyperparameter tuning
fitt <- ares(mpg ~ ., data = mtcars, autotune = TRUE,
             autotune.speed = "fast", seed.cv = 1995L)
fitt$autotune$degree
```

See the `ares` vignette for autotune, classification, weights, bagging,
and prediction-interval examples.

### KRLS via `krls()`

[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
fits a Kernel Regularized Least Squares model (Hainmueller and Hazlett
2014) with closed-form leave-one-out selection of the ridge penalty and
per-observation marginal effects.

``` r

set.seed(1995)
n <- 200
X <- matrix(rnorm(n * 3), n, 3)
y <- sin(X[, 1]) + 0.5 * X[, 2]^2 - 0.3 * X[, 3] + rnorm(n, sd = 0.2)

fit <- krls(X, y)             # default sigma = ncol(X); lambda by LOO
fit$avgderivatives            # average marginal effects per variable
predict(fit, X)$fit           # in-sample fitted values

# Predict on new data with pointwise SEs
Xnew <- matrix(rnorm(20 * 3), 20, 3)
pr <- predict(fit, Xnew, se.fit = TRUE)
head(pr$fit); head(pr$se.fit)
```

[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
mirrors [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html)
numerically (fits agree to ~1e-13 at matched `sigma` and `lambda`) and
is 6-10x faster on benchmarks at `n >= 500`.

### Penalized LDA via `plda()`

[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
fits penalized Fisher’s linear discriminant analysis (Witten &
Tibshirani 2011) with L1 or fused-lasso penalties, multi-class support,
and built-in cross-validation autotune.

``` r

fit <- plda(Species ~ ., data = iris)
predict(fit, iris)        # factor of predicted Species
```

### Linear models via `ols()` and `logreg()`

[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
fits ordinary and weighted least squares;
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
fits binary logistic regression by IRLS. Both have C++ engines,
classical and HC0-HC3 robust standard errors, optional bagging, and the
standard formula and matrix interfaces.

``` r

fit <- ols(mpg ~ wt + hp, data = mtcars)
summary(fit, robust = "HC3")            # HC3 robust standard errors
predict(fit, mtcars[1:3, ], interval = "confidence")

df  <- data.frame(am = mtcars$am, mtcars[c("wt", "hp")])
lr  <- logreg(am ~ wt + hp, data = df)
predict(lr, df[1:3, ], type = "response")
```

### Boosted additive models via `bgam()`

[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
fits a smooth additive model by component-wise P-spline gradient
boosting (Buehlmann & Yu 2003; Eilers & Marx 1996). The number of
boosting iterations is tuned by cross-validation and doubles as built-in
variable selection. Gaussian and binomial families.

``` r

fit <- bgam(mpg ~ ., data = mtcars)   # CV-tuned number of boosting steps
predict(fit, head(mtcars))
plot(fit)                             # smooth partial-effect curves
```

### Random forests via `frf()`

[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
grows random forests with the interface of `ranger` and the options of
`grf`’s regression and probability forests: honest trees, clusters,
sample weights, missing values learned at each split, native factors.
[`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md),
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md),
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md),
[`multi_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/multi_regression_frf.md),
[`ll_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
and
[`boosted_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/boosted_regression_frf.md)
are the `grf`-style fitters, and the introspection tools
([`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md),
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md),
[`variable_importance()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md),
…) come with them. A forest grown from a given seed is the same for any
number of threads.

``` r

rf <- frf(Species ~ ., data = iris, probability = TRUE, seed = 1)
head(predict(rf, iris, type = "prob")$predictions)

hf <- frf(mpg ~ ., data = mtcars, honesty = TRUE, seed = 1)   # honest regression forest
variable_importance(hf)
```

### Classifiers: `ferns()`, `enet()`, `cart()`, `lda()`, `qda()`

Small, fast classifiers for work that refits many times (permutation
tests, cross-fitting). Each is checked against a reference
implementation (`rFerns`, `glmnet`, `rpart`, `MASS`), which stays an
optional test dependency.

``` r

fe <- ferns(Species ~ ., data = iris, seed = 1)       # out-of-bag scores come with the fit
head(predict(fe, type = "scores"))

x  <- model.matrix(~ .^2, mtcars[c("wt", "hp", "qsec")])[, -1]
en <- enet(x, mtcars$am, alpha = 0.5, nfolds = 5, seed = 1)
predict(en, x[1:3, ], s = "lambda.min", type = "response")

tr <- cart(Species ~ ., data = iris, cp = 0.01)
predict(tr, iris[c(1, 51, 101), ], type = "prob")

ld <- lda(Species ~ ., data = iris)
predict(ld, iris[c(1, 51, 101), ])                    # posterior probabilities
```

### Causal ensembles via `meep()`

[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
cross-fits an ensemble of base learners and returns out-of-fold
predictions designed to drop into Double Machine Learning (`DoubleML`)
or causal forest (`grf`) implementations. The default learners are
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md),
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md),
and
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md),
chosen automatically per nuisance by family: regression nuisances use
`ares`/`krls`/`ols`, classification nuisances use
`ares`/`krls`/`logreg`/`plda`. By default the cross-fitted propensity is
isotonically calibrated (van der Laan et al. 2023) for more reliable
DML/AIPW inference; disable with `calibrate = "none"`.

``` r

set.seed(1995)
n <- 800
X <- matrix(runif(n * 4, -2, 2), n, 4)
Dstar <- sin(X[, 1]) + 0.5 * X[, 2] + 0.3 * X[, 3]^2 + rnorm(n, sd = 1.5)
D <- as.integer(Dstar > median(Dstar))   # binary treatment
Y <- D + cos(X[, 1]) + 0.4 * X[, 2]^2 + 0.5 * X[, 3] + rnorm(n, sd = 1.5)

m  <- meep(X, Y, treatment = D, folds = 5, seed = 1995)
m$y_hat_oof   # cross-fitted E[Y | X]
m$d_hat_oof   # cross-fitted E[D | X]

# hand the cross-fitted nuisances to a causal forest
# grf::causal_forest(X, Y, D, Y.hat = m$y_hat_oof, W.hat = m$d_hat_oof)
```

On smooth, structured signal the ensemble fits the nuisances more
tightly than `grf`’s built-in regression forests (out-of-bag vs
out-of-fold R-squared on the toy above):

``` r

cf <- grf::causal_forest(X, Y, D, seed = 1995)
r2 <- function(p, a) 1 - sum((a - p)^2) / sum((a - mean(a))^2)

data.frame(
  nuisance    = c("E[Y|X]", "E[D|X]"),
  grf_oob_r2  = c(r2(cf$Y.hat, Y),     r2(cf$W.hat, D)),
  meep_oof_r2 = c(r2(m$y_hat_oof, Y),  r2(m$d_hat_oof, D))
)
#>  nuisance grf_oob_r2 meep_oof_r2
#>    E[Y|X]      0.179       0.203
#>    E[D|X]      0.162       0.199
```

Add random-forest and BART learners to the stack with `extra.learners`
(the external packages stay optional – you install them yourself), and
use [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a quick
read on each learner and the stack – ROC curves for binary nuisances,
OOF R-squared and observed-vs-predicted for continuous ones:

``` r

m2 <- meep(X, Y, treatment = D, folds = 5, seed = 1995,
           extra.learners = c("forest", "BART"))   # ranger + dbarts
plot(m2)
```

![meep() diagnostics: per-learner and stacked out-of-fold fit for each
nuisance.](reference/figures/meep-plot.png)

meep() diagnostics: per-learner and stacked out-of-fold fit for each
nuisance.

## References

- Friedman, J. H. (1991). Multivariate Adaptive Regression Splines.
  *Annals of Statistics*, 19(1):1-67.

- Hainmueller, J. and Hazlett, C. (2014). Kernel Regularized Least
  Squares: Reducing Misspecification Bias with a Flexible and
  Interpretable Machine Learning Approach. *Political Analysis*,
  22(2):143-168.

- Witten, D. M. and Tibshirani, R. (2011). Penalized classification
  using Fisher’s linear discriminant. *Journal of the Royal Statistical
  Society, Series B*, 73(5):753-772.

- Buehlmann, P. and Yu, B. (2003). Boosting with the L2 loss: Regression
  and classification. *Journal of the American Statistical Association*,
  98(462):324-339.

- Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
  B-splines and penalties. *Statistical Science*, 11(2):89-121.

- Hofner, B., Mayr, A., Robinzonov, N. and Schmid, M. (2014).
  Model-based boosting in R: A hands-on tutorial using the R package
  mboost. *Computational Statistics*, 29(1-2):3-35.

- Breiman, L. (2001). Random forests. *Machine Learning*, 45(1):5-32.

- Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
  random forests for high dimensional data in C++ and R. *Journal of
  Statistical Software*, 77(1):1-17.

- Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
  forests. *Annals of Statistics*, 47(2):1148-1178.

- Özuysal, M., Calonder, M., Lepetit, V. and Fua, P. (2010). Fast
  keypoint recognition using random ferns. *IEEE Transactions on Pattern
  Analysis and Machine Intelligence*, 32(3):448-461.

- Kursa, M. B. (2014). rFerns: An implementation of the random ferns
  method for general-purpose machine learning. *Journal of Statistical
  Software*, 61(10):1-13.

- Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization
  paths for generalized linear models via coordinate descent. *Journal
  of Statistical Software*, 33(1):1-22.

- Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
  *Classification and Regression Trees*. Wadsworth.

- Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
  with S*, 4th ed. Springer.

## License

GPL-3 (c) Jack T. Rametta. Some of the random forest code derives from
the [ranger](https://github.com/imbs-hl/ranger) and
[grf](https://github.com/grf-labs/grf) packages; we thank their authors.
