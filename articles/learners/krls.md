# Kernel regression: krls()

Similar cases should have similar outcomes. krls() turns that one idea
into a smooth surface, then tells you the effect of each column at every
point.

The blue curve is the sum of the thin bumps, one per data point (every
third is shown). Change their width and the penalty.

## How it works

Put a bump on every data point and add the bumps up. Each bump’s height
is chosen so the sum passes near the data, and a penalty keeps the
heights small so the curve stays smooth.

Two settings matter. The *width* says how far similarity reaches, and
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
picks the one that spreads out the similarities the most. The *penalty*
is set by leaving each point out in turn and predicting it from the
rest. That sounds slow, but there is a formula that does it in one go.

## Real data: poison along a river

The river Meuse left zinc on its flood plain. Soil was sampled at 155
places;
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
fills in the map.

``` r

library(roadrunner)
data(meuse, package = "sp")

fit <- krls(log(zinc) ~ x + y, data = meuse)
place <- data.frame(x = 180000, y = 332000)   # anywhere you like
predict(fit, place, se.fit = TRUE)[c("fit", "se.fit")]
#> $fit
#>       [,1]
#> [1,] 6.053
#> 
#> $se.fit
#>         [,1]
#> [1,] 0.08573
```

![Map of estimated zinc beside the river Meuse, highest along the
bank.](krls_files/figure-html/unnamed-chunk-3-1.png)

The dark band follows the river bank on the west side.

## Real data: what goes with infant deaths?

Hainmueller and Hazlett built this method for social science, where the
question is usually “how much does this matter, and for whom?”

``` r

un <- na.omit(carData::UN)
fit <- krls(infantMortality ~ ppgdp + fertility + pctUrban, data = un)
fit$avgderivatives
#>           ppgdp fertility pctUrban
#> [1,] -0.0004373     9.234 -0.05595
```

Those are averages. The effect of income differs from country to
country:

![An extra 1,000 dollars goes with fewer infant deaths in most
countries, most of all at middle incomes, and makes no difference in
rich ones.](krls_files/figure-html/unnamed-chunk-5-1.png)

Each dot is a country. In rich countries, extra income no longer goes
with fewer infant deaths. The pull is strongest around the middle, and
among the poorest countries it varies a lot.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

These are the datasets with at most 250 rows to learn from, because the
original package gets slow beyond that. The two use the same method, but
choose the width in slightly different ways.

## When to use it

- **Good for** smooth relationships, a few dozen columns, and effects
  that differ between cases.
- **Look elsewhere** for big data, since work grows with the cube of the
  rows. Use `approx = "nystrom"`, or a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

## Sources

- Hainmueller, J. and Hazlett, C. (2014). Kernel regularized least
  squares: reducing misspecification bias with a flexible and
  interpretable machine learning approach. *Political Analysis*, 22(2),
  143–168. [doi:10.1093/pan/mpt019](https://doi.org/10.1093/pan/mpt019)
- Help page:
  [`?krls`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
