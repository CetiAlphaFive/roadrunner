# Highly adaptive lasso: hal()

Give the curve a budget for going up and down, and let it spend that
budget wherever the data ask for it. It needs few assumptions and comes
with strong theory.

Raise the budget from nothing. The curve spends first where it matters
most. Switch to steps to see the pieces.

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

## Real data: river soil again

Five facts about each place (where it is, how high, how far from the
river, how much organic matter) predict the zinc in its soil. Each model
predicts the places held out of its fit, ten times over.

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

## Real data: how tall is that tree?

Foresters measure the trunk because height is hard to see from below.

``` r

data(ufc, package = "spuRs")
fit <- hal(height.m ~ dbh.cm, data = ufc, seed = 1)
```

![Tree height against trunk width with the hal() curve, steep at first
and then levelling off.](hal_files/figure-html/unnamed-chunk-5-1.png)

Trees grow up first and out later.

## Checked by a proof assistant

The definition of
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
is written in Lean, a language in which a computer checks each step of a
proof. The facts the code relies on are proved there, and the package’s
tests compare
[`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
with that definition. See
[`dev/lean/hal`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean/hal).

## When to use it

- **Good for** small to medium data with unknown shape, and as a helper
  model in causal work.
- **Look elsewhere** with many rows *and* many columns, because the
  number of pieces grows quickly. Lower `num_knots` or `max_degree`, or
  use a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

## Sources

- Benkeser, D. and van der Laan, M. (2016). The highly adaptive lasso
  estimator. *IEEE International Conference on Data Science and Advanced
  Analytics*, 689–696.
  [doi:10.1109/DSAA.2016.93](https://doi.org/10.1109/DSAA.2016.93)
- van der Laan, M. (2017). A generally efficient targeted minimum loss
  based estimator based on the highly adaptive lasso. *International
  Journal of Biostatistics*, 13(2).
  [doi:10.1515/ijb-2015-0097](https://doi.org/10.1515/ijb-2015-0097)
- Help page:
  [`?hal`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
