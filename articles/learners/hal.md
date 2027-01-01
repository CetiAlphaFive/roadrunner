# Highly adaptive lasso: hal()

Give the curve a budget for going up and down, and let it spend that
budget wherever the data ask for it. It needs few assumptions and comes
with strong theory.

The highly adaptive lasso is L1-penalised regression on a large basis of
tensor-product splines with knots at the data. The L1 norm of the
coefficients bounds the variation of the fitted function, which yields a
fast, nearly dimension-free convergence rate.

Raise the budget from nothing. The curve spends first where it matters
most. Switch to steps to see the pieces.

The fit along the regularisation path. Relaxing the L1 penalty raises
the variation allowed in the fitted function. Compare the first-order
and the zeroth-order basis.

## How it works

[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
lays down a simple piece at every data point: a *step* that switches on
there, or a *ramp* that starts rising there. With several columns it
adds pieces for pairs of columns too. That can mean thousands of pieces
for a few hundred rows.

Then it runs a
[lasso](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
over all of them. Most pieces get a weight of exactly zero. The sum of
the weights is the budget, and cross-validation decides how large it
should be.

Under mild conditions the estimate closes in on the truth quickly as
data grow, which is why people who study causal effects like it for the
in-between models they need.

For a subset s \subseteq \\1, \dots, p\\ of predictors and a knot u, the
basis functions are

\phi\_{s,u}(x) = \prod\_{j \in s} \mathbf{1}\\x_j \ge u_j\\ \quad
\text{(order 0)}, \qquad \phi\_{s,u}(x) = \prod\_{j \in s} (x_j -
u_j)\_+ \quad \text{(order 1)}.

The argument `smoothness` sets the order, one by default. Knots are the
observed rows, with each predictor rounded down to a grid of its
quantiles, for every s up to size `max_degree` (three, or two with 20 or
more predictors). The coefficients solve

\min\_{\beta_0,\\ \beta}\\ \frac{1}{2n} \sum\_{i=1}^{n} \Big( y_i -
\beta_0 - \sum\_{s,u} \beta\_{s,u}\\ \phi\_{s,u}(x_i) \Big)^2 + \lambda
\lVert \beta \rVert_1 ,

with \lambda chosen by ten-fold cross-validation.
[`enet()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
does the fitting, so its other families are available too.

**Why the L1 norm.** With indicator bases, \lVert \beta \rVert_1 is the
sectional variation norm of the fitted function (the intercept aside).
The estimator therefore minimises empirical risk over right-continuous
functions with left limits whose variation is bounded.

**Rate.** If the true function lies in that class, the zeroth-order
estimator converges in L_2 at the rate n^{-1/3} (\log n)^{2(p-1)/3}
under regularity conditions (Bibaut and van der Laan, 2019). The
dimension enters only through the logarithm. This is faster than the
n^{-1/4} that many semiparametric estimators require of their nuisance
functions.

## Real data: river soil again

Five facts about each place (where it is, how high, how far from the
river, how much organic matter) predict the zinc in its soil. Each model
predicts the places held out of its fit, ten times over.

Log zinc in topsoil given five covariates: coordinates, elevation,
normalised distance to the river and organic matter. Ten-fold
cross-validated root mean squared error, divided by the standard
deviation of the response.

``` r

library(roadrunner)
data(meuse, package = "sp")
d <- na.omit(meuse[c("zinc", "x", "y", "elev", "dist", "om")])
d$zinc <- log(d$zinc)

set.seed(1)
fold <- sample(rep(1:10, length.out = nrow(d)))
cv <- function(learner) {
  p <- numeric(nrow(d))
  for (k in 1:10) p[fold == k] <- predict(learner(d[fold != k, ]), d[fold == k, ])
  sqrt(mean((p - d$zinc)^2)) / sd(d$zinc)       # 1 = no better than the average
}

c(ols   = cv(\(d) ols(zinc ~ ., data = d)),
  lasso = cv(\(d) lasso(zinc ~ ., data = d, seed = 1)),
  hal   = cv(\(d) hal(zinc ~ ., data = d, seed = 1)))
#>    ols  lasso    hal 
#> 0.5366 0.5399 0.3695
```

The links here are curved, and
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
finds that by itself. Its error is 31% lower than that of the straight
line.

The conditional mean is nonlinear in the covariates. The error of the
highly adaptive lasso is 31% below that of least squares. Folds ignore
spatial dependence, which favours flexible methods here.

## Real data: how tall is that tree?

Foresters measure the trunk because height is hard to see from below.

Height against stem diameter at breast height, a standard allometric
relation.

``` r

data(ufc, package = "spuRs")
fit <- hal(height.m ~ dbh.cm, data = ufc, seed = 1)
```

![Tree height against trunk width with the hal() curve, steep at first
and then levelling off.](hal_files/figure-html/unnamed-chunk-5-1.png)

Trees grow up first and out later.

The fit is concave: height growth levels off as diameter increases.

## Checked by a proof assistant

The definition of
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
is written in Lean, a language in which a computer checks each step of a
proof. The facts the code relies on are proved there, and the package’s
tests compare
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
with that definition. See
[`dev/lean/hal`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean/hal).

The basis, the objective and its Karush–Kuhn–Tucker conditions are
formalised in Lean 4. Machine-checked results include the sufficiency of
those conditions for a global optimum and the exactness of the
coordinate update. The proofs concern the specification and not the C++
code, which package tests compare with it on worked examples and random
data. See
[`dev/lean/hal`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean/hal).

## When to use it

- **Good for** small to medium data with unknown shape, and as a helper
  model in causal work.
- **Look elsewhere** with many rows *and* many columns, because the
  number of pieces grows quickly. Lower `num_knots` or `max_degree`, or
  use a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

- **Suited to** small and moderate n with low-order interactions of
  unknown form, and to nuisance estimation in targeted and double
  machine learning.
- **Consider alternatives** when n and p are both large: the basis grows
  combinatorially in `max_degree` and linearly in the number of knots.
  Reduce `num_knots` or `max_degree`, or use
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

## Sources

- Benkeser, D. and van der Laan, M. (2016). The highly adaptive lasso
  estimator. *IEEE International Conference on Data Science and Advanced
  Analytics*, 689–696.
  [doi:10.1109/DSAA.2016.93](https://doi.org/10.1109/DSAA.2016.93)
- van der Laan, M. (2017). A generally efficient targeted minimum loss
  based estimator based on the highly adaptive lasso. *International
  Journal of Biostatistics*, 13(2).
  [doi:10.1515/ijb-2015-0097](https://doi.org/10.1515/ijb-2015-0097)

- Bibaut, A. F. and van der Laan, M. J. (2019). Fast rates for empirical
  risk minimization over càdlàg functions with bounded sectional
  variation norm. [arXiv:1907.09244](https://arxiv.org/abs/1907.09244)

- Help page:
  [`?hal`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
