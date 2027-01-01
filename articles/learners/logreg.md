# Logistic regression: logreg()

Linear regression for yes-or-no questions. It bends the line into an S
so that the answer is always a chance between 0 and 100%.

Binary logistic regression models the log-odds of an event as a linear
function of the predictors. Coefficients are maximum-likelihood
estimates, computed by iteratively reweighted least squares.

Click near the top to add a male penguin, near the bottom to add a
female one. Move the cut-off to trade one kind of mistake for the other.

Click in the upper half to add an observation with y = 1, in the lower
half for y = 0. The curve is refitted by maximum likelihood, and the
threshold sets the classification rule.

## How it works

Each column pushes the log-odds up or down by a fixed amount, and the
S-curve turns log-odds into a chance. The fit picks the curve that makes
what actually happened as likely as possible. There is no formula for
the answer, so
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
takes a few quick rounds of weighted least squares to reach it.

A chance is not yet a decision. Where you put the cut-off depends on
which mistake costs more.

For y_i \in \\0, 1\\ and \pi_i = \Pr(y_i = 1 \mid x_i),

\log \frac{\pi_i}{1 - \pi_i} = x_i^\top \beta, \qquad \ell(\beta) =
\sum\_{i=1}^{n} w_i \left\[ y_i\\ x_i^\top \beta - \log\\\big(1 +
e^{x_i^\top \beta}\big) \right\].

The log-likelihood \ell is concave.
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
maximises it by Fisher scoring, which for the logit link is Newton’s
method. Each step is a weighted least-squares fit:

\beta^{(t+1)} = (X^\top \Omega_t X)^{-1} X^\top \Omega_t z_t, \qquad
\Omega_t = \operatorname{diag}\\w_i \pi_i (1 - \pi_i)\\, \qquad z\_{t,i}
= x_i^\top \beta^{(t)} + \frac{y_i - \pi_i}{\pi_i (1 - \pi_i)} .

Standard errors come from the inverse Fisher information (X^\top
\hat\Omega X)^{-1}. A coefficient \beta_j is a log odds ratio:
e^{\beta_j} multiplies the odds for a unit increase in x_j, holding the
other predictors fixed.

**Existence.** Under complete or quasi-complete separation no finite
maximum-likelihood estimate exists.
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
tests for it, warns, and records the result in `fit$separation`.

## Real data: the Donner Party

In the winter of 1846 a wagon train was trapped by snow in the Sierra
Nevada, and about half of its members died. The data list 90 of them.

Survival of 90 members of the Donner Party, 1846–47, as a function of
age and sex.

``` r

library(roadrunner)
data(Donner, package = "vcdExtra")

fit <- logreg(survived ~ age + sex, data = Donner)
summary(fit)
#> Call:
#> logreg.formula(x = survived ~ age + sex, data = Donner)
#> 
#> binary logistic regression
#> 
#> Coefficients:
#>             Estimate Std. Error z value Pr(>|z|)   
#> (Intercept)   1.5992     0.5041    3.17   0.0015 **
#> age          -0.0338     0.0151   -2.24   0.0252 * 
#> sexMale      -1.2068     0.4790   -2.52   0.0118 * 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#>     Null deviance: 124  on 89 degrees of freedom
#> Residual deviance: 111  on 87 degrees of freedom
#> AIC: 117
#> Number of Fisher Scoring iterations: 4
```

![Chance of survival by age for women and men in the Donner
Party.](logreg_files/figure-html/unnamed-chunk-3-1.png)

The model gives a 25-year-old woman a 68% chance and a man of the same
age 39%.

The fitted probability of survival at age 25 is 0.68 for women and 0.39
for men. Conditional on age, the male to female odds ratio is 0.3.

## Real data: the 1984 election

Who turned out to vote? The American National Election Study asked
people about themselves, then checked the voter rolls.

Validated turnout in the 1984 American National Election Studies. Mean
predicted probabilities are compared with observed frequencies, by bins
of the prediction, on a held-out quarter of the sample.

``` r

data(anes_vote84, package = "stevedata")
votes <- na.omit(as.data.frame(anes_vote84)[-(1:2)])   # leave out the id and the state
set.seed(1)
test <- sample(nrow(votes), nrow(votes) / 4)

fit <- logreg(vote ~ ., data = votes[-test, ])
chance <- predict(fit, votes[test, ], type = "response")
group <- cut(chance, c(0, 0.7, 0.8, 0.9, 1))
data.frame(people = as.vector(table(group)),
           `model says` = round(tapply(chance, group, mean), 2),
           `really voted` = round(tapply(votes$vote[test], group, mean), 2),
           check.names = FALSE)
#>           people model says really voted
#> (0,0.7]       56       0.61         0.77
#> (0.7,0.8]     57       0.76         0.75
#> (0.8,0.9]    135       0.86         0.86
#> (0.9,1]      110       0.93         0.88
```

Most people in this sample voted, so “yes” is nearly always the best
single guess. The chances still say more than that: they show who is
less likely to go. This model is too gloomy about the lowest group,
which voted more than it expected.

The base rate is high, so the 0.5 threshold classifies almost everyone
as a voter and accuracy says little. Calibration is adequate in the
upper bins; in the lowest bin the model underpredicts turnout.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Both packages maximise the same likelihood, so they nearly always agree.

Both maximise the same likelihood. Differences arise mainly where the
estimate does not exist or the iterations stop early.

## When to use it

- **Good for** yes-or-no outcomes where you need to explain the effect
  of each column, and for chances you can trust.
- **Look elsewhere** with many columns
  ([`lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md))
  or several classes
  ([`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md),
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)).

- **Suited to** binary outcomes where conditional odds ratios or
  probabilities are of interest and n \gg p.
- **Consider alternatives** under separation or with many predictors
  ([`lasso()` with a binomial
  family](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)),
  for multi-class outcomes
  ([`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md),
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)),
  or for a nonlinear log-odds
  ([`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md)).

## Sources

- Cox, D. R. (1958). The regression analysis of binary sequences.
  *Journal of the Royal Statistical Society, Series B*, 20(2).
  [doi:10.1111/j.2517-6161.1958.tb00292.x](https://doi.org/10.1111/j.2517-6161.1958.tb00292.x)
- Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
  with S*, 4th ed. Springer.

- McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models*,
  2nd ed. Chapman and Hall.

- Help page:
  [`?logreg`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
