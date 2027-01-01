# Random forest: frf()

One tree is jumpy. Grow hundreds, each on a slightly different version
of the data, and let them vote. It rarely needs tuning and rarely
embarrasses you.

A random forest averages many decorrelated trees, each grown on a
bootstrap sample with a random subset of predictors considered at every
split. frf() covers regression, classification, quantiles and survival.

Start with one tree and add more. The blocky map settles down as they
vote. Click to drop in a new penguin and see who changes their mind.

Majority vote of classification trees grown on bootstrap samples, with
one randomly chosen predictor per split. The error is out of bag. Click
to add an observation and refit.

## How it works

Two kinds of chance make the trees differ. Each tree sees a random
resample of the rows, and at each split it may only look at a random
handful of columns. Any one tree makes odd mistakes, but different trees
make *different* odd mistakes, and averaging cancels them.

There is a bonus. Each tree never saw about a third of the rows, so
those rows can test it. That gives an honest error for free, called the
*out-of-bag* error.

For b = 1, \dots, B (500 by default), draw a bootstrap sample and grow a
tree. At each node, draw `mtry` of the p predictors at random and split
on the one, and at the point, with the largest decrease in impurity: the
sum of squares for regression, Gini for classification. Nodes are split
until they reach a minimum size, with no pruning.

Let L_b(x) be the bootstrap rows in the leaf of tree b that contains x,
counted with multiplicity. The regression forest is

\hat f(x) = \frac{1}{B} \sum\_{b=1}^{B} \frac{1}{\lvert L_b(x) \rvert}
\sum\_{i \in L_b(x)} y_i = \sum\_{i=1}^{n} \alpha_i(x)\\ y_i, \qquad
\sum\_{i=1}^{n} \alpha_i(x) = 1 .

The weights \alpha_i(x) make the forest an adaptive nearest-neighbour
method. For classification, each tree casts one vote and the majority
wins.

**Variance.** With trees of variance \sigma^2 and pairwise correlation
\rho, the average has variance \rho \sigma^2 + (1 - \rho)\\ \sigma^2 /
B. A small `mtry` lowers \rho at some cost in bias. The defaults are
\max(\lceil \sqrt p\\ \rceil, \lfloor p/3 \rfloor) for regression and
\max(\lfloor \sqrt p \rfloor, 2) for classification.

**Out-of-bag error.** A bootstrap sample omits a given row with
probability (1 - 1/n)^n \approx 0.37. Predicting each row only from
trees that omit it estimates the generalisation error without a separate
test set.

## Real data: house prices in Ames, Iowa

2,930 sales, 73 facts about each house, many of them categories. No
preparation needed.

2,930 sales and 73 predictors, many of them factors. The R^2 below is
out of bag.

``` r

library(roadrunner)
data(ames, package = "modeldata")
ames <- as.data.frame(ames)

fit <- frf(Sale_Price ~ ., data = ames, importance = "permutation", seed = 1)
fit$r.squared    # out of bag: share of price differences explained
#> [1] 0.8994
```

*Permutation importance* asks how much worse the forest gets when one
column is shuffled.

Permutation importance: the increase in out-of-bag error when the values
of one predictor are permuted, averaged over trees.

![Bars for the ten most important
columns.](frf_files/figure-html/unnamed-chunk-3-1.png)

## Ranges, not just averages

[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
predicts a range for each house instead of one number.

[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
applies the forest weights to the conditional distribution function,

\hat F(y \mid x) = \sum\_{i=1}^{n} \alpha_i(x)\\ \mathbf{1}\\y_i \le
y\\, \qquad \hat q\_\tau(x) = \inf\\ y : \hat F(y \mid x) \ge \tau \\.

As in the grf package, splits target differences in quantiles, trees are
honest (separate subsamples choose the splits and fill the leaves), and
the default is 2,000 trees.

``` r

set.seed(1)
test <- sample(nrow(ames), 700)
num <- names(ames)[sapply(ames, is.numeric) & names(ames) != "Sale_Price"]

q <- quantile_frf(ames[-test, num], ames$Sale_Price[-test],
                  quantiles = c(0.05, 0.95), seed = 1)
p <- predict(q, ames[test, num])$predictions
price <- ames$Sale_Price[test]
mean(price >= p[, 1] & price <= p[, 2])   # aimed at 0.90
#> [1] 0.9771
```

The ranges are on the cautious side: they catch more houses than the 90%
asked for.

Empirical coverage on the 700 held-out sales is above the nominal 0.90,
so the intervals are conservative here.

## Real data: how long do patients live?

[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
handles patients who were still alive when the study ended. These are
the Mayo Clinic’s patients with primary biliary cholangitis, a liver
disease.

For right-censored data
[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
splits on the log-rank statistic and applies the Kaplan–Meier estimator
under forest weights,

\hat S(t \mid x) = \prod\_{t_k \le t} \left( 1 - \frac{\sum_i
\alpha_i(x)\\ \mathbf{1}\\T_i = t_k,\\ \delta_i = 1\\}{\sum_i
\alpha_i(x)\\ \mathbf{1}\\T_i \ge t_k\\} \right),

where T_i is the observed time and \delta_i the event indicator. The
data are patients with primary biliary cholangitis from the Mayo Clinic.
Death is the event; transplantation is treated as censoring.

``` r

x <- c("age", "sex", "bili", "albumin", "edema", "protime")
pbc <- na.omit(survival::pbc[c("time", "status", x)])

fit <- survival_frf(pbc[x], pbc$time, pbc$status == 2, seed = 1)
two <- data.frame(age = 50, sex = factor("f", levels = levels(pbc$sex)),
                  bili = c(0.8, 6), albumin = 3.5, edema = 0, protime = 10.6)
s <- predict(fit, two)   # the same person, but for bilirubin in the blood
```

![Survival curves for a patient with low bilirubin and one with high
bilirubin.](frf_files/figure-html/unnamed-chunk-6-1.png)

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Both grew 300 trees on most of these, each with its own defaults. The
two forests use different random numbers, so small scatter is expected.

Both grew 300 trees on most datasets, each package with its own
defaults. Random number streams differ, so Monte Carlo scatter about the
diagonal is expected.

## Does tuning help?

Add `tune = TRUE` and
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
tries other ways to grow the trees for you. On 60 real datasets, that
cut the error by more than 5% on 24 and raised it by more than 5% on
none. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`frf(..., tune = TRUE)` searches `mtry`, `min.node.size`,
`sample.fraction` and `splitrule` on the out-of-bag loss. On 60
benchmark datasets, held-out error fell by more than 5% on 24 and rose
by more than 5% on none; the geometric mean of the ratio of tuned to
default error is 0.76. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** almost any table, with little or no preparation. It takes
  categories, missing values, several classes, quantiles and survival
  times.
- **Look elsewhere** for a formula you can read
  ([`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)),
  smooth trends beyond the range of the data
  ([`ols()`](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md)),
  or the last bit of accuracy
  ([`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)).

- **Suited to** general-purpose prediction with interactions and mixed
  predictor types. Missing predictor values are handled in the splits.
- **Consider alternatives** when the signal is additive or linear
  ([`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md),
  [`ols()`](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md)).
  Predictions are weighted averages of observed responses, so a forest
  cannot extrapolate.
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
  is often more accurate when tuned.

## Sources

- Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5–32.
  [doi:10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324)
- Wright, M. N. and Ziegler, A. (2017). ranger: a fast implementation of
  random forests for high dimensional data in C++ and R. *Journal of
  Statistical Software*, 77(1).
  [doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)
- Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
  forests. *Annals of Statistics*, 47(2), 1148–1178.
  [doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)
- Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S.
  (2008). Random survival forests. *Annals of Applied Statistics*, 2(3),
  841–860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)
- Data: De Cock, D. (2011). Ames, Iowa: alternative to the Boston
  housing data as an end of semester regression project. *Journal of
  Statistics Education*, 19(3).
  [doi:10.1080/10691898.2011.11889627](https://doi.org/10.1080/10691898.2011.11889627)

- Meinshausen, N. (2006). Quantile regression forests. *Journal of
  Machine Learning Research*, 7, 983–999.
  [jmlr.org/papers/v7/meinshausen06a](https://jmlr.org/papers/v7/meinshausen06a.html)

- Help pages:
  [`?frf`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  [`?quantile_frf`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md),
  [`?survival_frf`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
