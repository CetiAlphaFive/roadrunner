# Ridge, lasso and elastic net: ridge(), lasso(), enet()

Linear regression with a price on every coefficient. It keeps models
steady when columns are many or nearly copies of each other, and the
lasso throws out the ones it does not need.

Penalised regression minimises a loss plus a penalty on the
coefficients: squared (L2) for ridge regression, absolute (L1) for the
least absolute shrinkage and selection operator (lasso), and a mixture
of both for the elastic net.

Guess the fat in meat from infrared light. Turn up the penalty and watch
the lasso drop channels one by one, while ridge keeps them all.

Fat content from a near-infrared absorbance spectrum, 100 channels. Move
along the regularisation path: the L1 penalty sets coefficients to
exactly zero, the L2 penalty only shrinks them.

## How it works

Plain least squares will use any column that helps a little, even by
luck. These three add a price to the thing being minimised:

- **[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**
  charges for the *square* of each coefficient. All of them shrink, none
  reaches zero, and near-copies share the credit.
- **[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**
  charges for the *size* of each coefficient. Weak ones hit exactly
  zero, so you get a short list.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)**
  mixes the two, which helps when useful columns come in groups.

How high should the price be? All three try about 100 values, hold out
part of the data for each, and keep the price that predicted best.

For a numeric response, with predictors centred and scaled to unit
variance,

\min\_{\beta_0,\\ \beta}\\ \frac{1}{2n} \sum\_{i=1}^{n} (y_i - \beta_0 -
x_i^\top \beta)^2 + \lambda \left\[ \alpha \lVert \beta \rVert_1 +
\frac{1 - \alpha}{2} \lVert \beta \rVert_2^2 \right\].

[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
has \alpha = 0,
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
has \alpha = 1, and
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
defaults to \alpha = 0.5. For other families (binomial, Poisson,
multinomial, Cox and any [`glm()`](https://rdrr.io/r/stats/glm.html)
family) the mean negative log-likelihood replaces the squared-error
term. As in glmnet, the formula applies to a Gaussian response in units
of its standard deviation, and the reported \lambda and coefficients are
on the original scale.

Coordinate descent cycles through the coefficients with the exact update

\beta_j \leftarrow \frac{S\\\left( \tfrac1n \sum_i x\_{ij}\\
r_i^{(j)},\\ \lambda \alpha \right)}{1 + \lambda (1 - \alpha)}, \qquad
S(u, t) = \operatorname{sign}(u)\\(\lvert u \rvert - t)\_+ ,

where r^{(j)} is the partial residual without predictor j.

**Choice of \lambda.** The path has up to 100 values, equally spaced on
the log scale from \lambda\_{\max}, the smallest value at which every
coefficient is zero. K-fold cross-validation (five folds by default)
gives `lambda.min`, and `lambda.1se` is the largest \lambda within one
standard error of that minimum. The sequential strong rules, checked
against the Karush–Kuhn–Tucker conditions, limit each solve to
predictors that can be active.

## Real data: what makes an email spam?

The data have 4,601 emails to one office, with the share of each word
and symbol.

Binomial deviance with an L1 penalty: 4,601 messages, 57 predictors
(word, character and capital-run frequencies), 1,000 messages held out.

``` r

library(roadrunner)
data(spam, package = "kernlab")
set.seed(1)
test <- sample(nrow(spam), 1000)

fit <- lasso(type ~ ., data = spam[-test, ], seed = 1)
mean(predict(fit, spam[test, ], type = "class") != spam$type[test])   # share wrong
#> [1] 0.08
```

`lambda.1se` is a stronger penalty that predicts about as well. These
are its heaviest words, after putting the columns on one scale:

The largest coefficients at `lambda.1se`, each multiplied by the
standard deviation of its predictor:

![Bars for the ten strongest signs of spam and of normal
mail.](enet_files/figure-html/unnamed-chunk-3-1.png)

“George” and “hp” mark real mail because George Forman, who gave the
data, worked at Hewlett-Packard. Dollar signs and “remove” mark spam.

The predictors “george” and “hp” identify the recipient, George Forman
of Hewlett-Packard, so they would not transfer to other mailboxes.

## Real data: 100 channels, 215 samples

Neighbouring infrared channels are almost identical, which makes plain
least squares wobble. Predicting fat in the samples held out of the fit,
the typical error in percentage points is:

Adjacent channels are almost perfectly correlated, so X^\top X is
severely ill-conditioned. Root mean squared error on 55 held-out
samples, in percentage points of fat:

``` r

data(meats, package = "modeldata")
x <- as.matrix(meats[1:100])
set.seed(3)
train <- sample(nrow(x), 160)
rmse <- function(fit) sqrt(mean((predict(fit, x[-train, ]) - meats$fat[-train])^2))

c(ols   = rmse(ols(x[train, ], meats$fat[train])),
  ridge = rmse(ridge(x[train, ], meats$fat[train], seed = 1)),
  lasso = rmse(lasso(x[train, ], meats$fat[train], seed = 1)))
#>   ols ridge lasso 
#> 2.734 4.193 2.971
```

Here the lasso needs 10 channels to come close to least squares on all
100. Ridge does worst: the signal sits in small differences between
neighbours, and ridge irons those out. The right penalty depends on the
data, so try more than one.

The cross-validated lasso keeps 10 of 100 coefficients and comes close
to unpenalised least squares. Ridge regression shrinks most along the
low-variance directions of X, and here contrasts between neighbouring
channels, which have low variance, appear to carry much of the signal.
This is one split and 55 test samples.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

This is
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
against glmnet with the same folds. The two agree closely on most
datasets.

[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
and `cv.glmnet()` with identical folds. Both solve the same convex
problem; remaining differences come from the path, the stopping rules
and the \lambda selected.

## Does tuning help?

Add `tune = TRUE` and
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
tries other mixes of the two penalties, and adding squares and products
of columns for you. On 60 real datasets, that cut the error by more than
5% on 29 and raised it by more than 5% on 2. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`enet(..., tune = TRUE)` searches \alpha, a relaxed refit, squared terms
and pairwise products by cross-validation; \lambda is found within each
trial. On 60 benchmark datasets, held-out error fell by more than 5% on
29 and rose by more than 5% on 2; the geometric mean of the ratio of
tuned to default error is 0.76. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** many columns, near-duplicate columns, and short lists of
  what matters. It also fits counts, several classes and survival times
  (`family =`).
- **Look elsewhere** when the pattern bends. Try
  [`hal()`](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md),
  which is a lasso over thousands of small pieces, or a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

- **Suited to** sparse or dense linear signals with p large relative to
  n. With correlated predictors the L1 penalty tends to select one of a
  group, and adding an L2 part stabilises the choice.
- **Consider alternatives** for nonlinear conditional means
  ([`hal()`](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md),
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)).
  Naive standard errors after selection are not valid.

## Sources

- Hoerl, A. E. and Kennard, R. W. (1970). Ridge regression: biased
  estimation for nonorthogonal problems. *Technometrics*, 12(1), 55–67.
  [doi:10.1080/00401706.1970.10488634](https://doi.org/10.1080/00401706.1970.10488634)
- Tibshirani, R. (1996). Regression shrinkage and selection via the
  lasso. *Journal of the Royal Statistical Society, Series B*, 58(1),
  267–288.
  [doi:10.1111/j.2517-6161.1996.tb02080.x](https://doi.org/10.1111/j.2517-6161.1996.tb02080.x)
- Zou, H. and Hastie, T. (2005). Regularization and variable selection
  via the elastic net. *Journal of the Royal Statistical Society, Series
  B*, 67(2), 301–320.
  [doi:10.1111/j.1467-9868.2005.00503.x](https://doi.org/10.1111/j.1467-9868.2005.00503.x)
- Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization
  paths for generalized linear models via coordinate descent. *Journal
  of Statistical Software*, 33(1).
  [doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

- Tibshirani, R. and others (2012). Strong rules for discarding
  predictors in lasso-type problems. *Journal of the Royal Statistical
  Society, Series B*, 74(2), 245–266.
  [doi:10.1111/j.1467-9868.2011.01004.x](https://doi.org/10.1111/j.1467-9868.2011.01004.x)

- Help pages:
  [`?enet`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  [`?lasso`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
