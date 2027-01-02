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
with thin, base-R-style interfaces. For the moment, sixteen algorithms:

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
- **[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)**
  – Support vector machines for classification and regression, with a
  machine-checked specification.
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
– a cross-fitted, stacked ensemble of these built-in algorithms, built
for Double Machine Learning and causal-forest nuisance estimation.

## Package design

- **Low dependency.** Only `Rcpp`, `RcppArmadillo`, and `RcppParallel`.
- **Fast.** C++ engines via `Rcpp` with multi-core fitting and scoring
  via `RcppParallel`.
- **Deterministic.** Fits are bit-for-bit identical across thread counts
  at a fixed seed
  ([`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  can differ in the last digits when the math library is threaded).
- **Checked.** Every learner has a specification with machine-checked
  proofs in Lean, and tests that hold the code to it.
  [`dev/lean`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean)
  lists what is proved and what is only tested.
- **Simple API.** Base-R style: formula and matrix interfaces and
  standard S3 methods (`predict`, `print`, `summary`, `plot`).

## Install

``` r

# install.packages("pak")
pak::pak("CetiAlphaFive/roadrunner")
```

## Speed and accuracy against the reference packages

**One thread**

  
![A race: when each roadrunner learner crosses the finish line, bars
show how far its reference package has got, for classification and
regression on one thread. The reference takes 1.8 to 30 times
longer.](reference/figures/README-speed.png)

**Eight threads** (click to show)

  
![A race: when each roadrunner learner crosses the finish line, bars
show how far its reference package has got, for classification and
regression on up to eight threads. The reference takes 2.1 to 96 times
longer.](reference/figures/README-speed-threads.png)

![Difference in test error between each roadrunner learner and its
reference package, for classification and regression. roadrunner's error
is lower or within 2% in all 28
comparisons.](reference/figures/README-accuracy.png)

Each learner against the package it is usually compared with, on the
same simulated data: one classification and one regression task, where
the learner and its reference do both. In the table each cell is
roadrunner / reference, and accuracy is measured on held-out rows.

| Fitter | Reference | Task | Rows × columns | Fit, 1 thread | Fit, 8 threads | Accuracy |
|:---|:---|:---|:---|---:|---:|:---|
| [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md) | [`earth::earth()`](https://rdrr.io/pkg/earth/man/earth.html) | MARS regression, degree 2 | 10,000 × 10 | 32 ms / 243 ms (7.7×) | 22 ms / 244 ms (11×) † | MSE: 1.09 / 1.13 |
| [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md) | [`earth::earth()`](https://rdrr.io/pkg/earth/man/earth.html) | MARS classification, degree 2 | 10,000 × 10 | 43 ms / 251 ms (5.8×) | 33 ms / 246 ms (7.3×) † | log loss: 0.527 / 0.527 |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | [`KRLS::krls()`](https://rdrr.io/pkg/KRLS/man/krls.html) | kernel regularised least squares, exact | 1,500 × 5 | 697 ms / 4.6 s (6.5×) | 401 ms / 3.0 s (7.5×) † | MSE: 0.386 / 0.408 |
| [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md) | `penalizedLDA::PenalizedLDA()` | penalised LDA, L1, K = 2 | 2,000 × 500 | 1.5 ms / 46 ms (30×) | 0.83 ms / 80 ms (96×) † | misclassification: 0.189 / 0.189 |
| [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md) | [`stats::lm()`](https://rdrr.io/r/stats/lm.html) | least squares, formula | 200,000 × 20 | 20 ms / 104 ms (5.1×) | 13 ms / 113 ms (9.0×) † | MSE: 1.35 / 1.35 |
| [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md) | [`stats::glm()`](https://rdrr.io/r/stats/glm.html) | logistic regression, formula | 200,000 × 20 | 93 ms / 591 ms (6.4×) | 48 ms / 620 ms (13×) † | misclassification: 0.252 / 0.252 |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | [`mboost::gamboost()`](https://rdrr.io/pkg/mboost/man/gamboost.html) | P-spline boosting, 200 steps | 5,000 × 6 | 7.0 ms / 140 ms (20×) | 7.1 ms / 139 ms (20×) † | MSE: 2.87 / 2.88 |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | [`mboost::gamboost()`](https://rdrr.io/pkg/mboost/man/gamboost.html) | P-spline boosting, 200 steps, binary | 5,000 × 6 | 27 ms / 180 ms (6.6×) | 27 ms / 179 ms (6.6×) † | log loss: 0.542 / 0.540 |
| [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md) | [`dbarts::bart()`](https://rdrr.io/pkg/dbarts/man/bart.html) | BART, 4 chains of 250 draws | 5,000 × 10 | 2.5 s / 4.9 s (2.0×) | 728 ms / 1.8 s (2.5×) | MSE: 1.11 / 1.10 |
| [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md) | [`dbarts::bart()`](https://rdrr.io/pkg/dbarts/man/bart.html) | BART, 4 chains of 250 draws, binary | 5,000 × 10 | 2.9 s / 5.5 s (1.9×) | 839 ms / 1.9 s (2.3×) | log loss: 0.535 / 0.536 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md) | forest, classification | 20,000 × 20 | 3.7 s / 26 s (7.2×) | 680 ms / 5.5 s (8.1×) | misclassification: 0.326 / 0.327 |
| [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md) | [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md) | forest, regression | 20,000 × 20 | 5.3 s / 28 s (5.3×) | 1.0 s / 5.5 s (5.3×) | MSE: 1.39 / 1.44 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | `catboost::catboost.train()` | boosted trees, 4 factors | 20,000 × 14 | 3.0 s / 10.0 s (3.4×) | 1.3 s / 4.8 s (3.7×) | MSE: 1.50 / 1.52 |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | `catboost::catboost.train()` | boosted trees, 4 factors, binary | 20,000 × 14 | 3.1 s / 15 s (4.9×) | 1.7 s / 8.0 s (4.7×) | log loss: 0.567 / 0.569 |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md) | [`rFerns::rFerns()`](https://rdrr.io/pkg/rFerns/man/rFerns.html) | random ferns, 500 of depth 5 | 20,000 × 20 | 33 ms / 87 ms (2.6×) | 14 ms / 29 ms (2.1×) | misclassification: 0.344 / 0.349 |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | [`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html) | elastic-net logistic, 5-fold CV | 20,000 × 50 | 255 ms / 646 ms (2.5×) | 150 ms / 646 ms (4.3×) † | log loss: 0.510 / 0.510 |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | [`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html) | elastic-net least squares, 5-fold CV | 20,000 × 50 | 7.3 ms / 128 ms (18×) | 6.0 ms / 127 ms (21×) † | MSE: 1.32 / 1.32 |
| [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md) | `hal9001::fit_hal()` | highly adaptive lasso, 10-fold CV | 300 × 4 | 578 ms / 4.5 s (7.9×) | 149 ms / 4.5 s (30×) † | MSE: 3.22 / 3.17 |
| [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md) | `hal9001::fit_hal()` | highly adaptive lasso, 10-fold CV, binary | 300 × 4 | 2.1 s / 27 s (13×) | 557 ms / 27 s (49×) † | log loss: 0.560 / 0.555 |
| [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md) | [`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html) | support vector regression, Gaussian kernel | 5,000 × 10 | 248 ms / 861 ms (3.5×) | 242 ms / 873 ms (3.6×) † | MSE: 1.49 / 1.49 |
| [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md) | [`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html) | support vector classification, Gaussian kernel | 5,000 × 10 | 113 ms / 644 ms (5.7×) | 111 ms / 644 ms (5.8×) † | misclassification: 0.280 / 0.280 |
| [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md) | [`nnet::nnet()`](https://rdrr.io/pkg/nnet/man/nnet.html) | neural net, 20 hidden units, regression | 5,000 × 10 | 168 ms / 1.1 s (6.7×) | 45 ms / 1.1 s (24×) † | MSE: 1.11 / 1.18 |
| [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md) | [`nnet::nnet()`](https://rdrr.io/pkg/nnet/man/nnet.html) | neural net, 20 hidden units, binary | 5,000 × 10 | 194 ms / 970 ms (5.0×) | 51 ms / 967 ms (19×) † | log loss: 0.552 / 0.553 |
| [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md) | [`rpart::rpart()`](https://rdrr.io/pkg/rpart/man/rpart.html) | classification tree | 20,000 × 20 | 24 ms / 75 ms (3.2×) | 13 ms / 75 ms (5.6×) † | misclassification: 0.389 / 0.389 |
| [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md) | [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) | linear discriminant analysis | 20,000 × 50 | 18 ms / 89 ms (4.9×) | 11 ms / 120 ms (10×) † | misclassification: 0.314 / 0.314 |
| [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md) | [`MASS::qda()`](https://rdrr.io/pkg/MASS/man/qda.html) | quadratic discriminant analysis | 20,000 × 50 | 27 ms / 49 ms (1.8×) | 21 ms / 91 ms (4.4×) † | misclassification: 0.322 / 0.322 |
| [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md) | `SuperLearner::SuperLearner()` | stack of 4 learners, 5 folds | 5,000 × 20 | 4.3 s / 23 s (5.4×) | 945 ms / 5.4 s (5.7×) | MSE: 1.27 / 1.29 |
| [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md) | `SuperLearner::SuperLearner()` | stack of 4 learners, 5 folds, binary | 5,000 × 20 | 4.1 s / 19 s (4.7×) | 996 ms / 6.0 s (6.0×) | log loss: 0.498 / 0.511 |

† The reference has no thread option of its own; only the math library
can use the extra threads. Times are medians of three runs on a
Framework laptop (Intel Core i5-1240P, 4 performance and 8 efficiency
cores, on mains power) with OpenBLAS, a tuned math library, held to the
thread count of the column. roadrunner is version 0.0.0.9114.

**Where roadrunner is slower.** In fitting, nowhere in this table. In
prediction (not shown),
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
take about twice as long as [`lm()`](https://rdrr.io/r/stats/lm.html)
and [`glm()`](https://rdrr.io/r/stats/glm.html), about 4 ms against 2 ms
for 20,000 rows. LightGBM, which is not in the table, fits faster than
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
on data with factors, with a larger error at the settings tried.

**Reading the rows.**
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
and KRLS choose different default kernel widths and penalties, hence the
accuracy gap. Each accuracy comes from one simulated data set, so small
differences can be chance. The factors in the boosted trees rows, one of
them with 1,000 levels, are the kind of data that CatBoost and
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
are made for. penalizedLDA and MASS fit more slowly with 8 math-library
threads than with one on this laptop, so their one-thread column is the
fairer one. Settings, package versions, scripts and earlier runs on
other machines, with more references (grf, XGBoost, LightGBM), are in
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

### Support vector machines: `svm()`

[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
fits support vector machines for classification (two or more classes)
and regression, with a Gaussian, linear or polynomial kernel. The
arguments mean the same as in
[`e1071::svm()`](https://rdrr.io/pkg/e1071/man/svm.html).
`probability = TRUE` adds class probabilities when there are two
classes.

``` r

fit <- svm(Species ~ ., data = iris)
predict(fit, iris[c(1, 51, 101), ])

rfit <- svm(mpg ~ wt + hp, data = mtcars, cost = 4)   # regression
predict(rfit, mtcars[1:3, ])
```

`dev/lean/core/README-svm.md` lists what is proved in Lean and what is
only tested.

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
numeric outcome: 0.042 s against 0.126 s on one thread, 0.011 s against
0.033 s on eight).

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
fit <- frf(x = x, y = y, mtry = 3, tune = "random")   # mtry stays 3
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
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
and
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md),
for continuous and binary nuisances alike. On [72 test
runs](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/bench/meep_defaults)
the earlier default (`ares`, `krls`, `ols`, `logreg`, `plda`) had about
7% more held-out error (95% interval 0 to 14%). By default the
cross-fitted propensity is isotonically calibrated (van der Laan et
al. 2023) for more reliable DML/AIPW inference; disable with
`calibrate = "none"`. `learners` takes every algorithm in the package by
name: also `"krls"`, `"ols"`, `"logreg"`, `"plda"`, `"bart"`, `"mlp"`,
`"svm"`, `"hal"`, `"lasso"`, `"ridge"`, `"lda"`, `"qda"`, `"cart"` and
`"ferns"`, plus `"tabpfn"`, the one outside learner, which needs the
optional `tabpfn` package and a Python environment. `"lasso"` and
`"ridge"` are `enet` with `alpha` fixed at 1 and 0, so one stack can
hold both.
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
#>    E[Y|X]      0.179       0.214
#>    E[D|X]      0.162       0.202
```

Name the learners yourself to change the stack (here the default plus
BART), and use [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
for a quick read on each learner and the stack – ROC curves for binary
nuisances, OOF R-squared and observed-vs-predicted for continuous ones:

``` r

m2 <- meep(X, Y, treatment = D, folds = 5, seed = 1995,
           learners = c("enet", "ares", "bgam", "frf", "boosted_trees", "bart"))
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

- Benkeser, D. and van der Laan, M. (2016). The highly adaptive lasso
  estimator. *IEEE International Conference on Data Science and Advanced
  Analytics*, 689-696.

- Prokhorenkova, L., Gusev, G., Vorobev, A., Dorogush, A. V. and
  Gulin, A. (2018). CatBoost: unbiased boosting with categorical
  features. *NeurIPS*.

- Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
  Learning*, 20:273-297.

- Platt, J. C. (1999). Fast training of support vector machines using
  sequential minimal optimization. In *Advances in Kernel Methods:
  Support Vector Learning*, 185-208. MIT Press.

- Liu, D. C. and Nocedal, J. (1989). On the limited memory BFGS method
  for large scale optimization. *Mathematical Programming*, 45:503-528.

- Kingma, D. P. and Ba, J. (2015). Adam: a method for stochastic
  optimization. *ICLR*.

## License

GPL-3 (c) Jack T. Rametta. Some of the random forest code derives from
the [ranger](https://github.com/imbs-hl/ranger) and
[grf](https://github.com/grf-labs/grf) packages. Various tidbits are
derived from the other reference packages, within their licenses. We
thank the reference authors.
