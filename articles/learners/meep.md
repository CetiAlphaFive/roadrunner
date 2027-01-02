# Stacked ensemble: meep()

Cannot decide on a learner? Use several. meep() blends them, with
weights chosen on data that each one has not seen.

meep() fits a cross-fitted stacked ensemble, also known as a super
learner. Out-of-fold predictions from several learners are combined by
non-negative least squares, and serve as nuisance estimates in double
machine learning.

Predicting wages. Set the weights yourself and try to beat the stack.

Log wages. Root mean squared error of a convex combination of
out-of-fold predictions, compared with the stacked weights. Both are
evaluated on the same rows.

## How it works

Split the rows into five parts. Hide one part, fit every learner on the
other four, and predict the hidden part. After five rounds every row has
a prediction from every learner, made without having seen that row.

Now find the blend of those predictions that comes closest to the truth,
with no negative weights. That is *stacking*. A learner that only
repeats what another one says gets little weight, even if it is good on
its own. Unless you name learners yourself, the blend holds five that go
wrong in different places:
[`enet()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md),
[`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md),
[`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
and
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md).

Partition the rows into V folds (five by default) and let v(i) be the
fold of row i. For learners j = 1, \dots, J, fitted without fold v(i),
the out-of-fold predictions are

Z\_{ij} = \hat f_j^{\\(-v(i))}(x_i) .

The ensemble weights solve a non-negative least-squares problem without
an intercept, and are then normalised:

\tilde w = \operatorname\*{arg\\min}\_{w \ge 0} \sum\_{i=1}^{n} \Big(
y_i - \sum\_{j=1}^{J} w_j Z\_{ij} \Big)^2, \qquad \hat w = \tilde w
\Big/ \sum\_{j} \tilde w_j, \qquad \hat f(x) = \sum\_{j=1}^{J} \hat
w_j\\ \hat f_j(x),

with \hat f_j refitted to all rows for new data. Under bounded loss and
a library that does not grow too fast, the cross-validated selector
performs asymptotically as well as the best candidate in the library
(van der Laan, Polley and Hubbard, 2007).

Predicted probabilities for a binary response or treatment are
calibrated by isotonic regression by default. Two qualifications apply.
Tuning parameters are selected once on all rows (`tune = "once"`), and
the weights use all out-of-fold predictions; `tune = "per_fold"` removes
the first dependence.

The default library is `enet`, `ares`, `bgam`, `frf` and
`boosted_trees`: a penalised linear model, two smooth additive or
low-order models and two tree ensembles.
[`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
lists the others.

![Five rows of five blocks; in each row a different block is held
out.](meep_files/figure-html/unnamed-chunk-2-1.png)

## Real data: wages

595 American workers in 1982.

595 workers from the Panel Study of Income Dynamics, 1982. The response
is the log wage.

``` r

library(roadrunner)
data(PSID7682, package = "AER")
pay <- subset(PSID7682, year == "1982", select = -c(year, id))

fit <- meep(pay[names(pay) != "wage"], log(pay$wage),
            learners = c("ols", "ares", "krls", "frf", "boosted_trees"),
            folds = 5, seed = 1)
fit$learner_cv_perf
#>   nuisance       learner   loss metric
#> 1  outcome           ols 0.1113    mse
#> 2  outcome          ares 0.1104    mse
#> 3  outcome          krls 0.1052    mse
#> 4  outcome           frf 0.1086    mse
#> 5  outcome boosted_trees 0.1155    mse
fit$ensemble_weights$outcome
#>           ols          ares          krls           frf boosted_trees 
#>        0.1863        0.2891        0.2831        0.0000        0.2415
```

The forest is among the better learners alone, yet it gets no weight:
the others already say what it says.

The weights reflect complementarity and not only marginal accuracy: the
forest is among the more accurate single learners, yet its weight is
zero given the others.

`fit$y_hat_oof` holds the blended prediction for each worker, made
without that worker’s own wage in any learner’s fit.

`fit$y_hat_oof` holds the combined out-of-fold predictions.

## Why causal questions need this

Do union members earn more? They also differ in job, region and
schooling. *Double machine learning* predicts both the wage and union
membership from everything else, keeps what is left over, and relates
the two leftovers. That only works with predictions for rows the model
has not seen, which is what
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
returns.

In the partially linear model

Y = \theta D + g(X) + \varepsilon, \qquad D = m(X) + \eta, \qquad
\mathbb{E}\[\varepsilon \mid D, X\] = \mathbb{E}\[\eta \mid X\] = 0,

let \ell(X) = \mathbb{E}\[Y \mid X\]. The Neyman-orthogonal estimator
regresses residuals on residuals:

\hat\theta = \frac{\sum_i \big( D_i - \hat m(X_i) \big) \big( Y_i -
\hat\ell(X_i) \big)}{\sum_i \big( D_i - \hat m(X_i) \big)^2} .

With cross-fitted nuisance estimates that each converge faster than
n^{-1/4}, \hat\theta is \sqrt n-consistent and asymptotically normal.
Here Y is the log wage and D is union membership:

``` r

x <- pay[!names(pay) %in% c("wage", "union")]
both <- meep(x, log(pay$wage), treatment = as.integer(pay$union == "yes"),
             learners = c("ols", "logreg", "ares", "frf"),
             nuisances = c("outcome", "treatment"), folds = 5, seed = 1)

left <- data.frame(wage = both$y_resid, union = both$d_resid)
summary(ols(wage ~ union, data = left), robust = "HC1")$coefficients
#>              Estimate Std. Error t value  Pr(>|t|)
#> (Intercept) -0.002468    0.01336 -0.1847 0.8535232
#> union        0.121994    0.03307  3.6895 0.0002454
```

Union members earned about 13% more than comparable workers. That is the
effect of the union only if the columns here cover everything that
drives both.

The estimate is \hat\theta = 0.122 log points, or about 13%. It has a
causal interpretation only under conditional exogeneity of union
membership given these covariates, overlap, and a constant effect in log
points.

## When to use it

- **Good for** the best prediction you can get without choosing a
  method, and for the in-between models in causal work.
- **Look elsewhere** when you need one simple model to explain, or an
  answer right away: it fits every learner several times.

- **Suited to** prediction without committing to one model class, and to
  nuisance estimation in semiparametric inference.
- **Consider alternatives** when a single interpretable model is needed.
  The cost is about V + 1 fits of every learner.

## Sources

- Wolpert, D. H. (1992). Stacked generalization. *Neural Networks*,
  5(2), 241–259.
  [doi:10.1016/S0893-6080(05)80023-1](https://doi.org/10.1016/S0893-6080(05)80023-1)
- van der Laan, M. J., Polley, E. C. and Hubbard, A. E. (2007). Super
  learner. *Statistical Applications in Genetics and Molecular Biology*,
  6(1).
  [doi:10.2202/1544-6115.1309](https://doi.org/10.2202/1544-6115.1309)
- Chernozhukov, V. and others (2018). Double/debiased machine learning
  for treatment and structural parameters. *Econometrics Journal*,
  21(1), C1–C68.
  [doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097)

- Breiman, L. (1996). Stacked regressions. *Machine Learning*, 24(1),
  49–64. [doi:10.1007/BF00117832](https://doi.org/10.1007/BF00117832)
- Robinson, P. M. (1988). Root-N-consistent semiparametric regression.
  *Econometrica*, 56(4), 931–954.
  [doi:10.2307/1912705](https://doi.org/10.2307/1912705)

- Help page:
  [`?meep`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
