# Logistic regression: logreg()

Linear regression for yes-or-no questions. It bends the line into an S
so that the answer is always a chance between 0 and 100%.

Click near the top to add a male penguin, near the bottom to add a
female one. Move the cut-off to trade one kind of mistake for the other.

## How it works

Each column pushes the log-odds up or down by a fixed amount, and the
S-curve turns log-odds into a chance. The fit picks the curve that makes
what actually happened as likely as possible. There is no formula for
the answer, so
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
takes a few quick rounds of weighted least squares to reach it.

A chance is not yet a decision. Where you put the cut-off depends on
which mistake costs more.

## Real data: the Donner Party

In the winter of 1846 a wagon train was trapped by snow in the Sierra
Nevada, and about half of its members died. The data list 90 of them.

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

## Real data: the 1984 election

Who turned out to vote? The American National Election Study asked
people about themselves, then checked the voter rolls.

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Both packages maximise the same likelihood, so they nearly always agree.

## When to use it

- **Good for** yes-or-no outcomes where you need to explain the effect
  of each column, and for chances you can trust.
- **Look elsewhere** with many columns
  ([`lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md))
  or several classes
  ([`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md),
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)).

## Sources

- Cox, D. R. (1958). The regression analysis of binary sequences.
  *Journal of the Royal Statistical Society, Series B*, 20(2).
  [doi:10.1111/j.2517-6161.1958.tb00292.x](https://doi.org/10.1111/j.2517-6161.1958.tb00292.x)
- Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
  with S*, 4th ed. Springer.
- Help page:
  [`?logreg`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
