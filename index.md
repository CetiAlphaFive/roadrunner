# roadrunner [![roadrunner hex sticker](reference/figures/roadrunner_hex.png)](https://github.com/CetiAlphaFive/roadrunner/blob/main/man/figures/roadrunner_hex.png)

A project that builds LLM-optimized, low-or-no-dependency versions of
classical machine learning algorithms in R that are *as fast as
possible.* My goal is to maintain the fastest and lowest dependency
implementations of these available on the internet. C++ and base R only.
Useful for causal plug-ins (e.g., nuisance fits in DML) or simple
predictive applications.

**This is quite experimental for now. Feel free to take from this repo
but use at your own risk.**

`roadrunner` ships C++ backed implementations of classical ML algorithms
with thin, base-R-style interfaces. For the moment, thirteen algorithms:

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
  – Random forests in the style of `ranger` and `grf` (classification,
  regression, probability, quantile, survival).
- **[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)**
  – Random ferns.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)**,
  **[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**,
  **[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**
  – Penalised regression with a cross-validated penalty, for continuous,
  binary, count, multi-class, survival and multi-response outcomes and
  any [`glm()`](https://rdrr.io/r/stats/glm.html) family.
- **[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)**
  – The highly adaptive lasso, built on
  [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  with a machine-checked specification.
- **[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)**
  – A feed-forward neural network (multilayer perceptron), with a
  machine-checked specification.
- **[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)**
  – A single classification tree (CART).
- **[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)**
  – Bayesian additive regression trees (BART).
- **[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)**
  – Gradient-boosted symmetric trees with native categorical predictors
  (in the manner of CatBoost).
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

![Fit time of each reference package divided by roadrunner's, at one
thread and at eight](reference/figures/README-speed.png)

Each fitter against the package it is usually compared with, on the same
simulated data. Bars right of the dashed line mean roadrunner fits
faster. In the table each cell is roadrunner / reference, and accuracy
is measured on held-out rows.

| Fitter | Reference | Task | Rows × columns | Fit, 1 thread | Fit, 8 threads | Accuracy |
|:---|:---|:---|:---|---:|---:|:---|
| [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md) | earth | MARS regression, degree 2 | 10,000 × 10 | 61 ms / 313 ms (5.1×) | 24 ms / 311 ms (13×) † | MSE: 1.09 / 1.13 |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | KRLS | kernel regularised least squares, exact | 1,500 × 5 | 746 ms / 4.4 s (5.9×) | 277 ms / 2.2 s (8.0×) † | MSE: 0.386 / 0.408 |
| [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md) | penalizedLDA | penalised LDA, L1, K = 2 | 2,000 × 500 | 1.9 ms / 55 ms (29×) | 0.68 ms / 55 ms (82×) † | misclassification: 0.189 / 0.189 |
| [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md) | [`lm()`](https://rdrr.io/r/stats/lm.html) | least squares, formula | 200,000 × 20 | 21 ms / 99 ms (4.6×) | 10 ms / 87 ms (8.4×) † | MSE: 1.35 / 1.35 |
| [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md) | [`glm()`](https://rdrr.io/r/stats/glm.html) | logistic regression, formula | 200,000 × 20 | 107 ms / 544 ms (5.1×) | 42 ms / 548 ms (13×) † | misclassification: 0.252 / 0.252 |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | mboost | P-spline boosting, 200 steps | 5,000 × 6 | 10.0 ms / 182 ms (18×) | 10 ms / 178 ms (18×) † | MSE: 2.87 / 2.88 |
| [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md) | dbarts | BART, 4 chains of 250 draws | 5,000 × 10 | 3.1 s / 5.4 s (1.7×) | 537 ms / 1.7 s (3.1×) | MSE: 1.11 / 1.10 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, classification | 20,000 × 20 | 4.3 s / 27 s (6.2×) | 587 ms / 3.7 s (6.3×) | misclassification: 0.326 / 0.327 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, regression | 20,000 × 20 | 6.2 s / 28 s (4.5×) | 848 ms / 3.7 s (4.4×) | MSE: 1.39 / 1.44 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, class probabilities | 20,000 × 20 | 4.1 s / 26 s (6.4×) | 566 ms / 3.6 s (6.4×) | Brier score: 0.425 / 0.424 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | ranger | forest, survival | 5,000 × 20 | 27 s / 410 s (15×) | 3.5 s / 125 s (36×) | C-index: 0.698 / 0.698 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | grf | honest forest, regression | 20,000 × 20 | 5.3 s / 25 s (4.7×) | 695 ms / 3.3 s (4.8×) | MSE: 1.43 / 1.43 |
| [`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md) | grf | forest, quantiles | 20,000 × 20 | 22 s / 24 s (1.1×) | 2.9 s / 3.1 s (1.1×) | pinball loss: 0.308 / 0.308 |
| [`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md) | grf | honest forest, class probabilities | 20,000 × 20 | 9.0 s / 33 s (3.7×) | 1.2 s / 5.2 s (4.3×) | Brier score: 0.421 / 0.421 |
| [`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md) | grf | honest forest, survival | 5,000 × 20 | 14 s / 15 s (1.0×) | 1.8 s / 1.9 s (1.1×) | C-index: 0.701 / 0.701 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | catboost | boosted trees, 4 factors | 20,000 × 14 | 6.8 s / 12 s (1.7×) | 1.7 s / 3.7 s (2.2×) | MSE: 1.50 / 1.52 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | catboost | boosted trees, 4 factors, binary | 20,000 × 14 | 7.3 s / 17 s (2.4×) | 1.8 s / 5.8 s (3.3×) | log loss: 0.567 / 0.569 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | xgboost | boosted trees, numeric | 20,000 × 20 | 2.6 s / 3.5 s (1.3×) | 741 ms / 905 ms (1.2×) | MSE: 1.06 / 1.16 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | lightgbm | boosted trees, numeric | 20,000 × 20 | 2.6 s / 1.7 s (0.67×) | 741 ms / 573 ms (0.77×) | MSE: 1.06 / 1.15 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | xgboost | boosted trees, 4 factors | 20,000 × 14 | 6.8 s / 7.1 s (1.0×) | 1.7 s / 1.9 s (1.2×) | MSE: 1.50 / 3.03 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | lightgbm | boosted trees, 4 factors | 20,000 × 14 | 6.8 s / 1.8 s (0.27×) | 1.7 s / 913 ms (0.55×) | MSE: 1.50 / 1.87 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | xgboost | boosted trees, 4 factors, binary | 20,000 × 14 | 7.3 s / 6.3 s (0.87×) | 1.8 s / 1.8 s (1.0×) | log loss: 0.567 / 0.982 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | lightgbm | boosted trees, 4 factors, binary | 20,000 × 14 | 7.3 s / 2.0 s (0.28×) | 1.8 s / 916 ms (0.51×) | log loss: 0.567 / 0.665 |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md) | rFerns | random ferns, 500 of depth 5 | 20,000 × 20 | 41 ms / 101 ms (2.5×) | 10 ms / 15 ms (1.5×) | misclassification: 0.344 / 0.349 |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | glmnet | elastic-net logistic, 5-fold CV | 20,000 × 50 | 336 ms / 862 ms (2.6×) | 160 ms / 847 ms (5.3×) † | log loss: 0.510 / 0.510 |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | glmnet | elastic-net least squares, 5-fold CV | 20,000 × 50 | 153 ms / 130 ms (0.85×) | 98 ms / 132 ms (1.3×) † | MSE: 1.32 / 1.32 |
| [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md) | rpart | classification tree | 20,000 × 20 | 24 ms / 86 ms (3.5×) | 10 ms / 86 ms (8.3×) † | misclassification: 0.389 / 0.389 |
| [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md) | MASS | linear discriminant analysis | 20,000 × 50 | 18 ms / 88 ms (5.0×) | 8.0 ms / 78 ms (9.7×) † | misclassification: 0.314 / 0.314 |
| [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md) | MASS | quadratic discriminant analysis | 20,000 × 50 | 17 ms / 47 ms (2.7×) | 9.0 ms / 47 ms (5.3×) † | misclassification: 0.322 / 0.322 |
| [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md) | SuperLearner | stack of 4 learners, 5 folds | 5,000 × 20 | 5.0 s / 24 s (4.7×) | 773 ms / 4.3 s (5.5×) | MSE: 1.30 / 1.29 |

† The reference has no thread option of its own; only the math library
can use the extra threads. Times are medians of three runs on a desktop
with an 8-core Intel Core i7-10700K and OpenBLAS, a tuned math library,
held to the thread count of the column. roadrunner is version
0.0.0.9095, except
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
timed at 0.0.0.9096.

**Where roadrunner is slower.** In fitting:
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
takes 1.5 to 3.7 times as long as LightGBM on one thread and 1.3 to 2.0
times as long on eight; against XGBoost it is about 15% slower on the
binary outcome on one thread;
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
on a continuous outcome takes about 17% longer than glmnet on one
thread.
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
and
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
are within 10% of grf, too close to call. In prediction (not in the
table):
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
take about twice as long as [`lm()`](https://rdrr.io/r/stats/lm.html)
and [`glm()`](https://rdrr.io/r/stats/glm.html), about 4 ms against 2 ms
for 20,000 rows.

**Reading the rows.**
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
and KRLS choose different default kernel widths and penalties, hence the
accuracy gap. XGBoost and LightGBM get the same number of trees (1,000),
learning rate and depth as
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md),
untuned; at their own defaults of 100 trees they fit several times
faster, with a larger error than
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
in all three data sets. The factors, one of them with 1,000 levels,
favour the CatBoost-style encoding that
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
uses.

The machine and its math library matter: with R’s plain reference
library on an Arm machine, an earlier version was 30 times as fast as
KRLS and 102 times as fast as
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) on one thread,
against 5.9 and 5.0 times here. Results from all three machines tried,
with settings, package versions and scripts, are in
[`dev/bench`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/bench).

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
fitt <- ares(mpg ~ ., data = mtcars, tune = TRUE)
fitt$tuning$best
```

See the `ares` vignette for tuning, classification, weights, bagging,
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

fit <- krls(X, y)             # kernel width from the data; lambda by LOO
fit$avgderivatives            # average marginal effects per variable
predict(fit, X)$fit           # in-sample fitted values

# Predict on new data with pointwise SEs
Xnew <- matrix(rnorm(20 * 3), 20, 3)
pr <- predict(fit, Xnew, se.fit = TRUE)
head(pr$fit); head(pr$se.fit)
```

At the same `sigma` and `lambda` the fit agrees with
[`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) to about 1e-13.
The defaults differ:
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
picks the kernel width from the data and stays exact at every size, and
it runs on threads. `krls(loss = "logistic")` fits a binary outcome.

### Penalized LDA via `plda()`

[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
fits penalized Fisher’s linear discriminant analysis (Witten &
Tibshirani 2011) with L1 or fused-lasso penalties, multi-class support,
and a penalty chosen by built-in cross-validation.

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
has the interface of `ranger` and the non-causal options of `grf`:
honest trees, clusters, sample weights, missing values, native factors.
[`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md),
[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
and
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
are the `grf`-style fitters.

``` r

rf <- frf(Species ~ ., data = iris, probability = TRUE, seed = 1)
head(predict(rf, iris, type = "prob")$predictions)

hf <- frf(mpg ~ ., data = mtcars, honesty = TRUE, seed = 1)   # honest regression forest
variable_importance(hf)
```

[`frf_many()`](https://cetialphafive.github.io/roadrunner/reference/frf_many.md)
fits one forest per label vector on the same predictors, side by side on
threads, and returns the out-of-bag class probabilities of each. It
suits permutation tests, where the same forest is refitted on shuffled
labels many times.

``` r

x <- iris[1:4]
perms <- replicate(20, sample(as.character(iris$Species)))   # one column of labels per fit
p <- frf_many(x, perms, seeds = 1:20, num.trees = 200)
dim(p)                                                       # rows x classes x fits
```

### Classifiers: `ferns()`, `enet()`, `cart()`, `lda()`, `qda()`

Small, fast classifiers
([`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
also does regression, see the next section) for work that refits many
times (permutation tests, cross-fitting).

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

### Ridge, lasso and elastic net: `ridge()`, `lasso()`, `enet()`

These cover the model types and options of `glmnet` and `cv.glmnet`,
with the penalty cross-validated in the same call. The outcome type
follows from `y`, or is set with `family`: continuous, binary, counts,
several classes, survival times, several responses, or any
[`glm()`](https://rdrr.io/r/stats/glm.html) family. `x` can be a sparse
matrix.

``` r

la <- lasso(mpg ~ ., data = mtcars, seed = 1)
coef(la, s = "lambda.1se")
plot(la)

# always keep weight in the model, and allow no positive coefficients
lasso(mpg ~ ., data = mtcars, penalty.factor = c(wt = 0), upper.limits = 0, seed = 1)

# choose alpha as well as lambda; refit the chosen variables without penalty
enet(mpg ~ ., data = mtcars, alpha = c(0, 0.5, 1), relax = TRUE, seed = 1)

# add the square of every predictor and the product of every pair
enet(mpg ~ ., data = mtcars, squares = TRUE, interactions = TRUE, seed = 1)

# tuning tries both by default, with alpha and the relaxed fit; FALSE turns one off
enet(mpg ~ ., data = mtcars, tune = TRUE)
enet(mpg ~ ., data = mtcars, tune = TRUE, interactions = FALSE)

# three classes; survival times
lasso(Species ~ ., data = iris, seed = 1)
cx <- ridge(survival::Surv(time, status == 2) ~ age + sex + ph.ecog, data = survival::lung, seed = 1)
predict(cx, survival::lung[1:3, ], type = "survival", times = c(180, 365))
```

### Highly adaptive lasso: `hal()`

[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
fits a lasso over indicator or ramp functions of the predictors and
their interactions, with knots taken from the data (Benkeser and van der
Laan 2016), the method of the `hal9001` package. The lasso is
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
so the penalty is cross-validated in the same call and the outcome can
be continuous, binary or counts.

``` r

set.seed(1)
x <- matrix(runif(600), 200, 3)
y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
fit <- hal(x, y, seed = 1)
predict(fit, x[1:3, ])
coef(fit)      # the basis functions that were kept, knots in the units of the data
```

The basis, the lasso problem and the conditions for its optimum are also
written in the Lean proof assistant, with machine-checked proofs, in
`dev/lean/hal`. The tests require
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
to reproduce worked examples whose answers are proved there.
`dev/lean/hal/README.md` lists what is proved and what is only tested.

### Neural network: `mlp()`

[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
fits a feed-forward network for tabular data, as
[`nnet::nnet()`](https://rdrr.io/pkg/nnet/man/nnet.html) and
scikit-learn’s `MLPRegressor` and `MLPClassifier` do: one or a few
hidden layers, a continuous, binary or multi-class outcome, an L2
penalty. It trains by L-BFGS (all rows at every step, the default up to
20,000 rows) or Adam (mini-batches). A seeded fit does not depend on the
thread count.

``` r

set.seed(1)
x <- matrix(runif(600), 200, 3)
y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
fit <- mlp(x, y, hidden = c(32, 16), seed = 1)
predict(fit, x[1:3, ])
coef(fit)      # weights and biases in the units of the data
```

The Lean specification was written first and the C++ follows it: the
forward pass, back-propagation, the objective, the L-BFGS direction and
the Adam step are defined in `dev/lean/core/RR/Mlp`, with
machine-checked proofs that back-propagation returns the gradient of the
objective and that every L-BFGS step goes downhill. The tests require
the engine to agree with those definitions step by step.
`dev/lean/core/README-mlp.md` lists what is proved and what is only
tested.

### Bayesian additive regression trees via `bart()`

[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
has the model, priors and defaults of
[`dbarts::bart()`](https://rdrr.io/pkg/dbarts/man/bart.html) and returns
posterior draws, so predictions come with intervals. Chains run in
parallel and a seeded fit does not depend on the thread count.

``` r

fit <- bart(mpg ~ ., data = mtcars, n.chains = 4, seed = 1, nthreads = 4)
predict(fit, head(mtcars), interval = "credible")
```

Missing predictor values are median-imputed by default.
`na.action = "na.learn"` keeps every row instead: each split also names
the side that missing values go to, and a tree can split on whether a
value is missing, so missingness itself can carry signal. In small
simulated designs it matched `"impute"` when values were missing at
random (RMSE ratio 1.01) and did better when missingness carried signal
(ratios 0.15 to 0.68); these are small designs, not a guarantee.

``` r

fit <- bart(x, y, na.action = "na.learn")   # x may contain NA; predict() accepts NA too
```

Factors are one-hot encoded by default. `encoding = "native"` keeps a
factor with three or more levels as one predictor that a tree splits by
subsets of its levels. It is an option to try for factors with many
levels, not a new default: in small simulated designs where the effect
is a grouping of levels, held-out RMSE relative to one-hot was 0.74 (10
trees) and 0.93 (50 trees) for 12 levels and 0.64 and 0.72 for 30
levels. It cost a little on pure noise (1.15 to 1.24 times one-hot’s
error), and with 12 levels and 100 trees it can be worse. A factor can
have at most 255 declared levels, and a level not seen in training is an
error in [`predict()`](https://rdrr.io/r/stats/predict.html).

``` r

fit <- bart(d, y, encoding = "native")   # d: data frame with a many-level factor
```

### Boosted trees with categorical predictors via `boosted_trees()`

[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
is gradient boosting on symmetric trees with CatBoost’s defaults and its
handling of categorical predictors: factor and character columns go in
as they are and are encoded by ordered target statistics, so a row’s own
response never enters its own encoding, and combinations of categorical
predictors are built while each tree is grown. It fits numeric and
binary responses, takes an evaluation set for early stopping, and a
seeded fit does not depend on the thread count. Prediction is about
three times as fast as CatBoost’s in the comparison above (20,000 rows,
1,000 trees: 0.078 s against 0.216 s on one thread, 0.026 s against
0.071 s on four).

``` r

set.seed(1)
n <- 2000
d <- data.frame(x = rnorm(n),
                city = factor(sample(sprintf("city%02d", 1:40), n, TRUE)),
                plan = sample(c("basic", "plus", "pro"), n, TRUE))
y <- d$x + rnorm(40)[d$city] + (d$plan == "pro") + rnorm(n)

fit <- boosted_trees(d, y, seed = 1)
fit$importance
predict(fit, data.frame(x = 0, city = "city07", plan = "pro"))
predict(fit, data.frame(x = 0, city = "a new city", plan = "pro"))   # unseen levels are fine
```

### Tuning: `rr_tune()`

Every learner with settings to tune takes `tune =`. Arguments you supply
stay as given, the others are searched:

``` r

fit <- boosted_trees(x, y, tune = TRUE)               # 40 trials, 5 folds, Gaussian-process search
fit <- frf(x, y, mtry = 3, tune = "random")           # mtry stays 3
fit <- ares(x, y, tune = rr_tune_control("tpe", trials = 100, metric = "mae"))
fit$tuning                                            # what was tried, and what it gained
plot(fit$tuning)
```

[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
is the same search on its own, for a space or a model of your choice,
and
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
tunes its whole stack with `tune.control`:

``` r

rr_tune("boosted_trees", x, y, trials = 60,
        space = list(depth = 2:8, learning_rate = rr_num(0.01, 0.3, log = TRUE)))
meep(X, Y, treatment = D, learners = c("frf", "boosted_trees"), tune.control = TRUE)
```

Settings are compared by cross-validation, or on a validation set, as in
CatBoost:

``` r

rr_tune("ares", x, y, validation = 0.2)                   # a random fifth; the final fit uses all rows
rr_tune("ares", x, y, validation = year >= 2024)          # rows you choose
boosted_trees(x, y, eval_set = list(xv, yv), tune = TRUE) # a set of its own, never trained on
```

Methods: `"grid"`, `"random"`, `"sobol"`, `"tpe"`, `"gp"` (default),
`"forest"` and `"hyperband"`, all in C++ without further packages. See
[`?rr_tune_control`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md).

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
DML/AIPW inference; disable with `calibrate = "none"`. `learners` also
accepts `"frf"`, `"bart"`, `"boosted_trees"`, `"enet"`, `"lasso"`,
`"ridge"` and `"tabpfn"` by name (`"lasso"` and `"ridge"` are `enet`
with `alpha` fixed at 1 and 0, so one stack can hold both; `enet`,
`lasso` and `ridge` serve continuous and binary nuisances) (`"tabpfn"`
needs the optional `tabpfn` package and a Python environment).
[`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
lists what each can take: missing values, factors, weights, families.
`bart` takes missing values natively through
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
and one-hot expands factors unless
`bart_args = list(encoding = "native")`.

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

For a doubly robust learner with a known propensity, fit the arm models
only (here a forest and a BART), and keep the final models so
[`predict()`](https://rdrr.io/r/stats/predict.html) does not refit:

``` r

fit <- meep(X, Y, treatment = D, learners = c("frf", "bart"),
            nuisances = c("mu0", "mu1"), final_fit = "eager",
            folds = 5, seed = 1)
fit$mu1_hat_oof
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

- Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
  Bayesian additive regression trees. *The Annals of Applied
  Statistics*, 4(1):266-298.

- He, J. and Hahn, P. R. (2023). Stochastic tree ensembles for
  regularized nonlinear regression. *Journal of the American Statistical
  Association*, 118(541):551-570.

- Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
  *Classification and Regression Trees*. Wadsworth.

- Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
  with S*, 4th ed. Springer.

## License

GPL-3 (c) Jack T. Rametta. Some of the random forest code derives from
the [ranger](https://github.com/imbs-hl/ranger) and
[grf](https://github.com/grf-labs/grf) packages. Various tidbits are
derived from the other reference packages, within their licenses. We
thank the reference authors.
