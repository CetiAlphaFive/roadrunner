# Linear regression: ols()

Draw the straight line that comes closest to the points. It is the
oldest tool here, the fastest, and the one to beat.

Drag a point. The line moves to keep the total area of the squares as
small as it can.

## How it works

Every line misses each point by some amount. Square those misses, add
them up, and pick the line with the smallest total. With several columns
the line becomes a flat surface, and each coefficient says how much the
outcome changes when that column goes up by one and the others stay put.

Squaring makes big misses count far more than small ones. That is why
one point, dragged far enough, can pull the whole line towards it.

## Real data: where “regression” got its name

In the 1880s Francis Galton measured 934 adult children and their
parents. Tall parents had tall children, but less extreme than
themselves. He called it regression towards mediocrity, and the name
stuck to the method.

``` r

library(roadrunner)
data(GaltonFamilies, package = "HistData")

fit <- ols(childHeight ~ midparentHeight + gender, data = GaltonFamilies)
summary(fit)
#> Call:
#> ols.formula(x = childHeight ~ midparentHeight + gender, data = GaltonFamilies)
#> 
#> linear model (OLS)
#> 
#> Coefficients:
#>                 Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)      16.5141     2.7339    6.04  2.2e-09 ***
#> midparentHeight   0.6870     0.0394   17.42  < 2e-16 ***
#> gendermale        5.2151     0.1422   36.69  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard error: 2.17 on 931 degrees of freedom
#> Multiple R-squared: 0.633,  Adjusted R-squared: 0.632
#> F-statistic: 804 on 2 and 931 DF,  p-value: <2e-16
```

An extra inch of parents goes with 0.69 inches of child, not a full
inch. Sons are about 5.2 inches taller than daughters.

![Child height against parent height, with separate lines for sons and
daughters.](ols_files/figure-html/unnamed-chunk-4-1.png)

## Real data: when the spread is uneven

Countries where women have more children also lose more infants. Where
families are small, countries look alike; where they are large,
countries differ a lot. The usual standard errors assume equal spread
everywhere. Robust ones do not.

``` r

un <- na.omit(carData::UN)
fit <- ols(infantMortality ~ fertility, data = un)

summary(fit)$coefficients
#>             Estimate Std. Error t value  Pr(>|t|)
#> (Intercept)   -20.79     2.4825  -8.376 1.161e-14
#> fertility      18.53     0.8032  23.076 3.876e-57
summary(fit, robust = "HC3")$coefficients
#>             Estimate Std. Error t value  Pr(>|t|)
#> (Intercept)   -20.79      2.318  -8.972 2.713e-16
#> fertility      18.53      1.009  18.368 4.512e-44
```

The estimate is the same. The honest standard error is 26% larger.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

The dots sit on the line because the answer is exact:
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and [`lm()`](https://rdrr.io/r/stats/lm.html) solve the same problem.
The difference is time.

## When to use it

- **Good for** clear effects you can explain, quick baselines, and small
  data.
- **Look elsewhere** when the pattern bends
  ([`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md))
  or when you have nearly as many columns as rows ([`ridge()` and
  `lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)).

## Sources

- Galton, F. (1886). Regression towards mediocrity in hereditary
  stature. *Journal of the Anthropological Institute*, 15, 246–263.
  [doi:10.2307/2841583](https://doi.org/10.2307/2841583)
- White, H. (1980). A heteroskedasticity-consistent covariance matrix
  estimator and a direct test for heteroskedasticity. *Econometrica*,
  48(4), 817–838. [doi:10.2307/1912934](https://doi.org/10.2307/1912934)
- Help page:
  [`?ols`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
