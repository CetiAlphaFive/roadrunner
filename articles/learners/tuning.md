# Does tuning help?

Most learners have dials. Turning them well can help a lot, or not at
all. Add tune = TRUE and roadrunner tries up to 40 settings for you,
then keeps the best.

Hyperparameter search with rr_tune(), or tune = TRUE in a fitter: by
default 40 trials of Bayesian optimisation with a Gaussian process,
scored by cross-validation or out-of-bag error. The benchmark compares
tuned with default fits on held-out rows.

Each dot is one learner on one real dataset. Left of the line, tuning
cut the error. Pick a dot to replay its search.

Ratio of held-out error, tuned over default (log scale). Each point is
one learner and dataset; select one to replay its search.

## What came out

We took 60 real datasets and fitted each learner twice, once as it comes
and once tuned. That made 564 pairs.

- **Better, 233 times.** The error on new rows fell by more than 5%.
- **About the same, 298 times.** The defaults were already good.
- **Worse, 33 times.** The settings that looked best in the search did
  worse on new rows.

Trouble comes mostly with little data: 67% of the bad cases had 500 rows
or fewer to learn from, against 46% of all pairs.

Of 564 learner and dataset pairs, held-out error fell by more than 5% in
233, rose by more than 5% in 33, and changed by less in 298. The
geometric mean of the error ratio is 0.83.

| Learner | Datasets | Better | Worse | Error ratio | Search |
|:---|---:|---:|---:|---:|---:|
| [`mlp()`](https://cetialphafive.github.io/roadrunner/articles/learners/mlp.md) | 60 | 35 | 3 | 0.91 | 3.9 s |
| [`svm()`](https://cetialphafive.github.io/roadrunner/articles/learners/svm.md) | 60 | 30 | 7 | 0.95 | 0.8 s |
| [`enet()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md) | 60 | 29 | 2 | 0.95 | 0.8 s |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md) | 50 | 24 | 5 | 0.95 | 6.8 s |
| [`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md) | 50 | 20 | 8 | 0.98 | 0.2 s |
| [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md) | 60 | 24 | 0 | 0.97 | 1.1 s |
| [`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md) | 50 | 18 | 1 | 0.99 | 12 s |
| [`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md) | 49 | 17 | 2 | 0.97 | 6.2 s |
| [`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md) | 25 | 8 | 2 | 0.99 | 0.3 s |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md) | 50 | 14 | 1 | 0.99 | 3.3 s |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/articles/learners/ferns.md) | 25 | 7 | 2 | 0.97 | under 0.1 s |
| [`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md) | 25 | 7 | 0 | 0.99 | 0.5 s |

Error ratios and search times are middle values. A ratio of 0.90 means
the tuned error was 90% of the untuned one. The times are for one
processor core.

Medians of the ratio and of the search time on one thread. With one
split per dataset and no standard errors, small differences between
learners should not be interpreted. Of the 33 clear losses, 22 had at
most 500 training rows.

## Try it

How strong is a batch of concrete? A linear model cannot bend, so it
does poorly here. Tuning can also try adding squares and products of the
columns.

Compressive strength of concrete, 250 batches held out. For
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
the search covers the mixing parameter \alpha, a relaxed refit, squared
terms and pairwise products.

``` r

library(roadrunner)
data(concrete, package = "modeldata")
set.seed(1)
test <- sample(nrow(concrete), 250)
truth <- concrete$compressive_strength[test]
rmse <- function(fit) sqrt(mean((predict(fit, concrete[test, ]) - truth)^2))

plain <- enet(compressive_strength ~ ., data = concrete[-test, ])
tuned <- enet(compressive_strength ~ ., data = concrete[-test, ],
              tune = rr_tune_control(seed = 1))   # or just tune = TRUE
c(default = rmse(plain), tuned = rmse(tuned))   # megapascals
#> default   tuned 
#>   9.861   7.681

str(tuned$tuning$best)
#> List of 4
#>  $ alpha       : num 0.366
#>  $ relax       : logi FALSE
#>  $ squares     : logi TRUE
#>  $ interactions: logi TRUE
```

The search switched on both squares and products, and the error dropped
by 22%. Anything you set yourself stays as you set it:
`enet(..., squares = FALSE, tune = TRUE)` searches only the rest.

Test error falls by 22%. Supplied arguments are fixed and the remaining
ones are searched.
[`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md)
shows the default space, and
[`rr_num()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md),
[`rr_int()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
and
[`rr_cat()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
define another.

## How it works

The first try is always the learner’s own defaults. The next nine are
spread out over the sensible range. After that a model of the results so
far guesses where a better setting might hide, and the search looks
there. Each try is scored on rows it did not learn from, and hopeless
ones are dropped early.

The score of the winner is a little too good, because it is the best of
many. To judge a tuned model, keep some rows that the search never sees.

Let \theta \in \Theta collect the settings and let \hat
f\_\theta^{\\(-v)} be fitted without fold v. The search minimises the
cross-validated loss

L(\theta) = \frac1n \sum\_{i=1}^{n} \ell\big( y_i,\\ \hat
f\_\theta^{\\(-v(i))}(x_i) \big) .

Random forests and random ferns use their out-of-bag predictions
instead, and least-squares kernel regression its leave-one-out formula.
The default loss \ell is squared error for a numeric response. For
classes it is the log loss, the Brier score for
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
and
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md),
and the misclassification rate for
[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
and
[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md).

**Proposals.** The defaults come first, then a space-filling design, ten
trials in all. From then on L has a Gaussian process prior with a Matérn
5/2 kernel, one length scale per setting and a noise variance. With
posterior mean \mu(\theta), standard deviation s(\theta) and best loss
so far L^\star, the next setting maximises the expected improvement

\mathrm{EI}(\theta) = \mathbb{E}\big\[ (L^\star - L(\theta))\_+ \big\] =
\big( L^\star - \mu(\theta) \big)\\ \Phi(z) + s(\theta)\\ \varphi(z),
\qquad z = \frac{L^\star - \mu(\theta)}{s(\theta)} .

Spaces with at most 40 combinations, such as that of
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
are searched in full.

**Racing.** A setting is first scored on two folds. The remaining folds
are skipped when it is unlikely to catch up with the best.

**Optimism.** \min\_\theta L(\theta) is biased downwards as an estimate
of the risk of the selected model. Use nested resampling or a separate
test set.

Other methods in
[`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md):
`"random"`, `"sobol"`, `"grid"`, `"tpe"` (tree-structured Parzen
estimator), `"forest"` (a random forest surrogate) and `"hyperband"`.

## How it was done

The datasets come from R packages. They were set aside while the tuning
was first built, but most of them later helped to design the squares and
products in
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
so its result here may be a little flattering. On 98 datasets that had
no part in that, tuning
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
was clearly better on 37 and clearly worse on 4. Each dataset had at
most 1,000 rows. We hid 30% of them, tuned on the rest, and measured the
error once on the hidden rows. For numbers the error is the squared
error. Not every learner ran on every dataset, because some only handle
classes.

Sixty tasks with at most 1,000 rows, from CRAN packages. They are
disjoint from the tasks used to design the original search. Later
refinements of
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
and
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
were checked on some of them, and 49 of the 60 entered the design of the
squares and interactions of
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
whose result here is therefore optimistic. On 98 tasks outside that
design (version 0.0.0.9105) the count for
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
was 37 better and 4 worse. One random split per task: 70% for the
default fit and for the entire search, 30% for a single evaluation. Loss
is the squared error for numeric responses; for classes the log loss,
the Brier score
([`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md))
or the misclassification rate
([`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md),
[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)).
Learners are absent where they do not apply.

Made with roadrunner 0.0.0.9109
([`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md):
0.0.0.9115,
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md):
0.0.0.9120); the code is in
[`dev/site`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/site).

## Sources

- Bergstra, J. and Bengio, Y. (2012). Random search for hyper-parameter
  optimization. *Journal of Machine Learning Research*, 13, 281–305.
  [jmlr.org/papers/v13/bergstra12a](https://jmlr.org/papers/v13/bergstra12a.html)
- Snoek, J., Larochelle, H. and Adams, R. P. (2012). Practical Bayesian
  optimization of machine learning algorithms. *Advances in Neural
  Information Processing Systems*, 25.
  [arXiv:1206.2944](https://arxiv.org/abs/1206.2944)

- Jones, D. R., Schonlau, M. and Welch, W. J. (1998). Efficient global
  optimization of expensive black-box functions. *Journal of Global
  Optimization*, 13(4), 455–492.
  [doi:10.1023/A:1008306431147](https://doi.org/10.1023/A:1008306431147)

- Help pages:
  [`?rr_tune`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
  [`?rr_tune_control`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md),
  [`?rr_tune_space`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md)
