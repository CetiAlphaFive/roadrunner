# Random forest: frf()

One tree is jumpy. Grow hundreds, each on a slightly different version
of the data, and let them vote. It rarely needs tuning and rarely
embarrasses you.

Start with one tree and add more. The blocky map settles down as they
vote. Click to drop in a new penguin and see who changes their mind.

## How it works

Two kinds of chance make the trees differ. Each tree sees a random
resample of the rows, and at each split it may only look at a random
handful of columns. Any one tree makes odd mistakes, but different trees
make *different* odd mistakes, and averaging cancels them.

There is a bonus. Each tree never saw about a third of the rows, so
those rows can test it. That gives an honest error for free, called the
*out-of-bag* error.

## Real data: house prices in Ames, Iowa

2,930 sales, 73 facts about each house, many of them categories. No
preparation needed.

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

![Bars for the ten most important
columns.](frf_files/figure-html/unnamed-chunk-3-1.png)

## Ranges, not just averages

[`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
predicts a range for each house instead of one number.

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

## Real data: how long do patients live?

[`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
handles patients who were still alive when the study ended. These are
the Mayo Clinic’s patients with primary biliary cholangitis, a liver
disease.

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

Both grew 300 trees on most of these, each with its own defaults. The
two forests use different random numbers, so small scatter is expected.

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
- Help pages:
  [`?frf`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
  [`?quantile_frf`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md),
  [`?survival_frf`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
