# Linear regression: ols()

Draw the straight line that comes closest to the points. It is the
oldest tool here, the fastest, and the one to beat.

Ordinary least squares estimates the coefficients of a linear model by
minimising the residual sum of squares. ols() reports classical and
heteroskedasticity-consistent (HC0 to HC3) standard errors.

Drag a point. The line moves to keep the total area of the squares as
small as it can.

Drag an observation. The line is the least-squares fit, and the area of
each square is a squared residual.

## How it works

Every line misses each point by some amount. Square those misses, add
them up, and pick the line with the smallest total. With several columns
the line becomes a flat surface, and each coefficient says how much the
outcome changes when that column goes up by one and the others stay put.

Squaring makes big misses count far more than small ones. That is why
one point, dragged far enough, can pull the whole line towards it.

For responses y_i and predictor rows x_i \in \mathbb{R}^p (the intercept
included),

y_i = x_i^\top \beta + \varepsilon_i, \qquad \mathbb{E}\[\varepsilon_i
\mid x_i\] = 0 .

With observation weights w_i (all equal to one by default) and W =
\operatorname{diag}(w), the estimator is

\hat\beta = \operatorname\*{arg\\min}\_{\beta} \sum\_{i=1}^{n} w_i
\\(y_i - x_i^\top \beta)^2 = (X^\top W X)^{-1} X^\top W y .

Under homoskedastic errors, \operatorname{Var}(\hat\beta \mid X) =
\sigma^2 (X^\top W X)^{-1} with \hat\sigma^2 = \mathrm{RSS}/(n-p).
Without that assumption, the unweighted sandwich estimator HC3 is

\widehat{\operatorname{Var}}\_{\mathrm{HC3}}(\hat\beta) = (X^\top
X)^{-1} \Big\[ \sum\_{i=1}^{n} \frac{e_i^2}{(1-h_i)^2}\\ x_i x_i^\top
\Big\] (X^\top X)^{-1},

where e_i is the residual and h_i = x_i^\top (X^\top X)^{-1} x_i the
leverage.

**Computation.** Normal equations with one step of iterative refinement
for a well-conditioned design, and a Householder QR factorisation
otherwise. A rank-deficient design is an error unless
`singular.ok = TRUE`.

## Real data: where “regression” got its name

In the 1880s Francis Galton measured 934 adult children and their
parents. Tall parents had tall children, but less extreme than
themselves. He called it regression towards mediocrity, and the name
stuck to the method.

Galton’s data on 934 adult children. Regressing adult height on
mid-parental height gives a slope below one: the conditional mean lies
closer to the population mean than the parents do.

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

The estimated slope on mid-parental height is 0.69. Holding it fixed,
the male minus female contrast is 5.2 inches. Siblings share a family,
so the errors are not independent and these classical standard errors
are likely too small.

![Child height against parent height, with separate lines for sons and
daughters.](ols_files/figure-html/unnamed-chunk-4-1.png)

## Real data: when the spread is uneven

Countries where women have more children also lose more infants. Where
families are small, countries look alike; where they are large,
countries differ a lot. The usual standard errors assume equal spread
everywhere. Robust ones do not.

The residual variance of infant mortality rises with fertility, so the
classical variance estimator is inconsistent. HC3 is consistent under
heteroskedasticity of unknown form.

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

The point estimate is unaffected. The HC3 standard error of the slope is
26% larger than the classical one.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

The dots sit on the line because the answer is exact:
[`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
and [`lm()`](https://rdrr.io/r/stats/lm.html) solve the same problem.
The difference is time.

Both functions solve the same problem, so the errors agree up to
numerical precision.

## When to use it

- **Good for** clear effects you can explain, quick baselines, and small
  data.
- **Look elsewhere** when the pattern bends
  ([`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md))
  or when you have nearly as many columns as rows ([`ridge()` and
  `lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)).

- **Suited to** inference on the coefficients of a linear conditional
  mean, or of its best linear approximation.
- **Consider alternatives** when the conditional mean is nonlinear
  ([`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md)),
  or when p/n is not small and the variance of \hat\beta dominates
  ([`ridge()`,
  `lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)).

## Sources

- Galton, F. (1886). Regression towards mediocrity in hereditary
  stature. *Journal of the Anthropological Institute*, 15, 246–263.
  [doi:10.2307/2841583](https://doi.org/10.2307/2841583)
- White, H. (1980). A heteroskedasticity-consistent covariance matrix
  estimator and a direct test for heteroskedasticity. *Econometrica*,
  48(4), 817–838. [doi:10.2307/1912934](https://doi.org/10.2307/1912934)

- MacKinnon, J. G. and White, H. (1985). Some
  heteroskedasticity-consistent covariance matrix estimators with
  improved finite sample properties. *Journal of Econometrics*, 29(3),
  305–325.
  [doi:10.1016/0304-4076(85)90158-7](https://doi.org/10.1016/0304-4076(85)90158-7)

- Help page:
  [`?ols`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
