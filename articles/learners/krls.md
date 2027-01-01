# Kernel regression: krls()

Similar cases should have similar outcomes. krls() turns that one idea
into a smooth surface, then tells you the effect of each column at every
point.

Kernel regularized least squares fits a function in the reproducing
kernel Hilbert space of a Gaussian kernel, with a squared-norm penalty.
The solution is available in closed form, and so are its partial
derivatives.

The blue curve is the sum of the thin bumps, one per data point (every
third is shown). Change their width and the penalty.

The fitted function is a kernel expansion; the thin curves are its terms
(every third is shown). Vary the kernel bandwidth and the ridge penalty,
and watch the leave-one-out error.

## How it works

Put a bump on every data point and add the bumps up. Each bump’s height
is chosen so the sum passes near the data, and a penalty keeps the
heights small so the curve stays smooth.

Two settings matter. The *width* says how far similarity reaches, and
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
takes it from the typical distance between the points. The *penalty* is
set by leaving each point out in turn and predicting it from the rest.
That sounds slow, but there is a formula that does it in one go.

Predictors and response are standardised. With the Gaussian kernel

k(x, x') = \exp\\\left( - \frac{\lVert x - x' \rVert^2}{\sigma} \right),
\qquad f(x) = \sum\_{i=1}^{n} c_i\\ k(x, x_i), \qquad K\_{ij} = k(x_i,
x_j),

the coefficients solve a ridge problem in the norm of the function
space:

\hat c = \operatorname\*{arg\\min}\_{c}\\ \lVert y - K c \rVert_2^2 +
\lambda\\ c^\top K c = (K + \lambda I)^{-1} y .

The same \hat f is the posterior mean of a Gaussian process with
covariance k and noise variance \lambda.

**Bandwidth.** \sigma = \sqrt{p \cdot \operatorname{median}\_{i\<j}
\lVert x_i - x_j \rVert^2}, unless given.

**Penalty.** \lambda minimises the sum of squared leave-one-out
residuals, which needs no refitting. With G = K + \lambda I,

\mathrm{LOO}(\lambda) = \sum\_{i=1}^{n} \left( \frac{\hat
c_i}{(G^{-1})\_{ii}} \right)^{2} .

**Marginal effects.** The derivative of the fit is explicit at every
observation,

\frac{\partial \hat f}{\partial x_j}(x_i) = - \frac{2}{\sigma}
\sum\_{l=1}^{n} \hat c_l\\ K\_{il}\\ (x\_{ij} - x\_{lj}),

and
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
reports it on the original scale, with averages and their standard
errors. For a binary predictor it reports the first difference.

One eigendecomposition of K serves every \lambda, at a cost of O(n^3).

## Real data: poison along a river

The river Meuse left zinc on its flood plain. Soil was sampled at 155
places;
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
fills in the map.

Topsoil zinc at 155 locations on the Meuse flood plain. A surface for
log zinc on the two map coordinates, with a pointwise standard error:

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

Concentrations peak along the river bank on the west side. Cells more
than 250 m from any sample are left blank.

## Real data: what goes with infant deaths?

Hainmueller and Hazlett built this method for social science, where the
question is usually “how much does this matter, and for whom?”

Hainmueller and Hazlett proposed the method for applied social science,
where marginal effects and their heterogeneity are the estimands.

``` r

un <- na.omit(carData::UN)
fit <- krls(infantMortality ~ ppgdp + fertility + pctUrban, data = un)
fit$avgderivatives
#>           ppgdp fertility pctUrban
#> [1,] -0.0004373     9.234 -0.05595
```

Those are averages. The effect of income differs from country to
country:

These are sample averages of the pointwise derivatives. The derivatives
with respect to income vary with its level:

![An extra 1,000 dollars goes with fewer infant deaths in most
countries, most of all at middle incomes, and makes no difference in
rich ones.](krls_files/figure-html/unnamed-chunk-5-1.png)

Each dot is a country. In rich countries, extra income no longer goes
with fewer infant deaths. The pull is strongest around the middle, and
among the poorest countries it varies a lot.

The estimated derivative is near zero at high incomes, largest in size
in the middle of the distribution, and dispersed among the poorest
countries. These are features of a conditional mean and not causal
effects.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

These are the datasets with at most 250 rows to learn from, because the
original package gets slow beyond that. The two use the same method, but
choose the width in slightly different ways.

Datasets with at most 250 training rows, since the reference
implementation scales poorly. The estimator is the same; the bandwidth
rule differs: KRLS 1.7 chooses the \sigma that maximises the variance of
the entries of K.

## Does tuning help?

Add `tune = TRUE` and
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
tries other widths, also a separate one for each column for you. On 49
real datasets, that cut the error by more than 5% on 17 and raised it by
more than 5% on 2. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`krls(..., tune = TRUE)` searches the bandwidth \sigma and the strength
of per-predictor bandwidths, on the leave-one-out error for a numeric
response; \lambda is found within each trial. On 49 benchmark datasets,
held-out error fell by more than 5% on 17 and rose by more than 5% on 2;
the geometric mean of the ratio of tuned to default error is 0.89.
Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** smooth relationships, a few dozen columns, and effects
  that differ between cases.
- **Look elsewhere** for big data, since work grows with the cube of the
  rows. Use `approx = "nystrom"`, or a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

- **Suited to** smooth regression functions in moderate dimension with n
  up to a few thousand, and to estimating average and heterogeneous
  partial effects.
- **Consider alternatives** for large n: `approx = "nystrom"` replaces K
  by a low-rank approximation, without marginal effects. An isotropic
  kernel degrades with many irrelevant predictors; compare
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

## Sources

- Hainmueller, J. and Hazlett, C. (2014). Kernel regularized least
  squares: reducing misspecification bias with a flexible and
  interpretable machine learning approach. *Political Analysis*, 22(2),
  143–168. [doi:10.1093/pan/mpt019](https://doi.org/10.1093/pan/mpt019)

- Kimeldorf, G. S. and Wahba, G. (1970). A correspondence between
  Bayesian estimation on stochastic processes and smoothing by splines.
  *Annals of Mathematical Statistics*, 41(2), 495–502.
  [doi:10.1214/aoms/1177697089](https://doi.org/10.1214/aoms/1177697089)

- Help page:
  [`?krls`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
