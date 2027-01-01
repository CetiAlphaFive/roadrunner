# Bayesian trees: bart()

A sum of many tiny trees that never settles on one answer. It keeps
drawing plausible ones, and how much they differ tells you how sure to
be.

Press play. Each curve is one plausible answer. Where they agree the
model is sure; where they spread out it is not.

## How it works

The model is a sum of 200 small trees. A prior holds each one back, so
no tree can explain much alone. The fit then walks around: it takes one
tree at a time and proposes a small change, such as a new split or one
fewer. Changes that suit the data are usually kept.

After a warm-up, every pass gives one draw of the whole model. Average
the draws for a prediction. Take the middle 95% for an interval.

## Real data: trees about trees

The height of 336 trees in an Idaho forest, from trunk width and
species.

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

## Real data: do the intervals keep their word?

If we ask for 90% intervals, about 90% of new cases should fall inside.
Test it on concrete:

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Most of these fits kept 300 draws. Both packages draw at random, so
small scatter is expected.

## When to use it

- **Good for** small and medium data, honest uncertainty, and the effect
  of a treatment. It works well untuned.
- **Look elsewhere** for very large data, where
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
  is quicker, or when you need a formula.

## Sources

- Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
  Bayesian additive regression trees. *Annals of Applied Statistics*,
  4(1), 266–298.
  [doi:10.1214/09-AOAS285](https://doi.org/10.1214/09-AOAS285)
- He, J. and Hahn, P. R. (2023). Stochastic tree ensembles for
  regularized nonlinear regression. *Journal of the American Statistical
  Association*, 118(541), 551–570.
  [doi:10.1080/01621459.2021.1942012](https://doi.org/10.1080/01621459.2021.1942012)
- Help page:
  [`?bart`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
