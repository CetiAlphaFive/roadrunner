# Bayesian trees: bart()

A sum of many tiny trees that never settles on one answer. It keeps
drawing plausible ones, and how much they differ tells you how sure to
be.

Bayesian additive regression trees (BART) model the regression function
as a sum of trees under a prior that keeps each tree small. Markov chain
Monte Carlo draws from the posterior, which gives point and interval
estimates.

Press play. Each curve is one plausible answer. Where they agree the
model is sure; where they spread out it is not.

Forty draws of f from its posterior distribution. The pointwise 2.5% and
97.5% quantiles over all retained draws form the 95% credible band.

## How it works

The model is a sum of 200 small trees. A prior holds each one back, so
no tree can explain much alone. The fit then walks around: it takes one
tree at a time and proposes a small change, such as a new split or one
fewer. Changes that suit the data are usually kept.

After a warm-up, every pass gives one draw of the whole model. Average
the draws for a prediction. Take the middle 95% for an interval.

With g(x; T, M) the step function defined by a binary tree T with leaf
values M = (\mu_1, \dots, \mu_b),

y_i = \sum\_{j=1}^{m} g(x_i; T_j, M_j) + \varepsilon_i, \qquad
\varepsilon_i \sim \mathcal{N}(0, \sigma^2), \qquad m = 200 .

For a binary response, \Pr(y = 1 \mid x) = \Phi\big( \sum_j g(x; T_j,
M_j) \big), fitted with the latent normal variables of Albert and Chib.

**Prior.** The response is rescaled to \[-\tfrac12, \tfrac12\].

- Trees: a node at depth d splits with probability 0.95\\(1 + d)^{-2}.
  Splitting variables and cut points are uniform.
- Leaf values: \mu \sim \mathcal{N}(0, \sigma\_\mu^2) with \sigma\_\mu =
  0.5 / (k \sqrt m) and k = 2, so that f(x) lies within the observed
  range with prior probability of about 95%.
- Error variance: \sigma^2 \sim \nu \lambda / \chi^2\_\nu with \nu = 3,
  and \lambda set so that \Pr(\sigma \< \hat\sigma) = 0.9 for a
  preliminary estimate \hat\sigma.

**Sampler.** Bayesian backfitting: for each j in turn, form the partial
residuals R_j = y - \sum\_{k \ne j} g(x; T_k, M_k), update T_j \mid R_j,
\sigma by a Metropolis–Hastings step (grow, prune or change) with M_j
integrated out, then draw M_j and, after all trees, \sigma^2 from their
full conditionals. By default 100 burn-in sweeps precede 1,000 retained
draws from one chain.

## Real data: trees about trees

The height of 336 trees in an Idaho forest, from trunk width and
species.

Height of 336 trees in the Upper Flat Creek stand, Idaho, given diameter
at breast height and species. Diameter at breast height is called
`dbh.cm`. Posterior mean and 95% credible band for f:

``` r

library(roadrunner)
data(ufc, package = "spuRs")
fit <- bart(height.m ~ dbh.cm + species, data = ufc, seed = 1)
```

![Height against trunk width with the average fit and a band that widens
where there are few
trees.](bart_files/figure-html/unnamed-chunk-3-1.png)

The band is narrow where there are many trees and wide for the few
giants.

The band widens where the design is sparse. It covers f(x), and not a
new observation, whose interval would also include \sigma^2.

## Real data: do the intervals keep their word?

If we ask for 90% intervals, about 90% of new cases should fall inside.
Test it on concrete:

Posterior predictive intervals at level 0.90 on 250 held-out batches of
concrete. They integrate over f and \sigma.

``` r

data(concrete, package = "modeldata")
set.seed(1)
test <- sample(nrow(concrete), 250)

fit <- bart(compressive_strength ~ ., data = concrete[-test, ], seed = 1)
p <- predict(fit, concrete[test, ], interval = "prediction", level = 0.90)
truth <- concrete$compressive_strength[test]

c(inside = mean(truth >= p[, "lwr"] & truth <= p[, "upr"]),
  `typical error (MPa)` = sqrt(mean((p[, "fit"] - truth)^2)))
#>              inside typical error (MPa) 
#>               0.924               3.801
```

92% of the batches fell inside, close to what we asked for.

Empirical coverage is 92% against a nominal 90%. Coverage can fail if
errors are far from normal or heteroskedastic.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Most of these fits kept 300 draws. Both packages draw at random, so
small scatter is expected.

Most fits kept 300 draws. Both samplers target the same kind of
posterior, so the scatter is mostly Monte Carlo error.

## Does tuning help?

Add `tune = TRUE` and
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
tries other priors and numbers of trees for you. On 50 real datasets,
that cut the error by more than 5% on 18 and raised it by more than 5%
on 1. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`bart(..., tune = TRUE)` searches `k`, `base`, `power` and the number of
trees by cross-validation. On 50 benchmark datasets, held-out error fell
by more than 5% on 18 and rose by more than 5% on 1; the geometric mean
of the ratio of tuned to default error is 0.89. Method and results:
[hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** small and medium data, honest uncertainty, and the effect
  of a treatment. It works well untuned.
- **Look elsewhere** for very large data, where
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
  is quicker, or when you need a formula.

- **Suited to** small and moderate n where calibrated uncertainty
  matters, and to causal inference with heterogeneous effects, for which
  a flexible outcome model is needed.
- **Consider alternatives** for large n
  ([`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)).
  One chain gives a limited view of convergence: compare runs with
  different seeds before relying on tail quantiles.

## Sources

- Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
  Bayesian additive regression trees. *Annals of Applied Statistics*,
  4(1), 266–298.
  [doi:10.1214/09-AOAS285](https://doi.org/10.1214/09-AOAS285)
- He, J. and Hahn, P. R. (2023). Stochastic tree ensembles for
  regularized nonlinear regression. *Journal of the American Statistical
  Association*, 118(541), 551–570.
  [doi:10.1080/01621459.2021.1942012](https://doi.org/10.1080/01621459.2021.1942012)

- Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and
  polychotomous response data. *Journal of the American Statistical
  Association*, 88(422), 669–679.
  [doi:10.1080/01621459.1993.10476321](https://doi.org/10.1080/01621459.1993.10476321)

- Help page:
  [`?bart`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
