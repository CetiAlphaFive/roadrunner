# Boosted GAM: bgam()

One smooth curve for each column, added together. The curves grow a
little at a time, and the model stops before it starts to memorise.

Component-wise gradient boosting fits a generalised additive model. Each
iteration updates a single penalised B-spline, the one that best fits
the negative gradient of the loss, so early stopping performs shrinkage
and variable selection.

Where do mackerel lay their eggs? Press play: each round nudges only the
one curve that helps most.

Estimated partial effects on log(1 + egg count) as boosting proceeds.
Each iteration updates the single best-fitting component.

## How it works

Start by guessing the average for everyone. Then repeat: look at what is
still unexplained, fit one gentle curve per column to it, and keep only
the best of those curves, shrunk to a tenth of its size.

Useful columns get picked again and again. Useless ones may never be
picked, so the model chooses its columns along the way. The number of
rounds is the one setting that matters, and
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
finds it by cross-validation.

Because the curves are simply added, you can look at each one by itself.
That is the whole model.

The additive predictor is

F(x) = F_0 + \sum\_{j=1}^{p} f_j(x_j), \qquad f_j(x_j) = b_j(x_j)^\top
\beta_j ,

where b_j is a cubic B-spline basis with 20 interior knots. For a
numeric response \mathbb{E}\[y \mid x\] = F(x); for a binary one
\operatorname{logit} \Pr(y = 1 \mid x) = F(x).

Let B_j be the matrix with rows b_j(x\_{ij})^\top. From F_0 (the mean,
or its logit), iterate for m = 1, \dots, M:

1.  Compute the pseudo-residuals u_i, proportional to the negative
    gradient of the loss: u_i = y_i - F(x_i), or u_i \propto y_i -
    \Pr(y_i = 1 \mid x_i) for a binary response.
2.  Fit every base-learner by penalised least squares, \tilde\beta_j =
    (B_j^\top B_j + \lambda_j P)^{-1} B_j^\top u.
3.  Select j^\star = \arg\min_j \lVert u - B_j \tilde\beta_j \rVert^2
    and update \beta\_{j^\star} \leftarrow \beta\_{j^\star} + \nu\\
    \tilde\beta\_{j^\star}, with step length \nu = 0.1.

The matrix P penalises second-order differences of the spline
coefficients, so straight lines are not penalised. Each \lambda_j is set
so that the base-learner has four effective degrees of freedom,
\operatorname{tr}\\ B_j (B_j^\top B_j + \lambda_j P)^{-1} B_j^\top \\ =
4, which makes the selection comparable across predictors.

**Stopping.** M is the tuning parameter, chosen by five-fold
cross-validation from 10, 20, \dots, 300. A predictor that is never
selected has f_j \equiv 0.

## Real data: mackerel eggs

``` r

library(roadrunner)
data(mack, package = "gamair")
set.seed(1)
test <- sample(nrow(mack), 150)

fit <- bgam(log1p(egg.count) ~ b.depth + c.dist + temp.surf + temp.20m + lat + lon,
            data = mack[-test, ], seed.cv = 1)
round(sort(fit$selection_frequency, decreasing = TRUE), 2)    # share of rounds
#>       lat       lon    c.dist   b.depth temp.surf  temp.20m 
#>      0.24      0.23      0.19      0.13      0.11      0.09
cor(predict(fit, mack[test, ]), log1p(mack$egg.count[test]))  # on stations held out
#> [1] 0.8691
```

## Real data: who has diabetes?

`family = "binomial"` does the same for yes-or-no outcomes. This is the
US health survey NHANES, adults only.

Binomial deviance with a logit link, for adults in the National Health
and Nutrition Examination Survey (NHANES). Survey weights are not used,
so this does not estimate population prevalence.

``` r

data(NHANES, package = "NHANES")
keep <- c("ID", "Diabetes", "Age", "BMI", "Pulse", "SleepHrsNight", "Height")
d <- unique(as.data.frame(NHANES)[keep])
d <- na.omit(subset(d, Age >= 20))[-1]
d$Diabetes <- as.integer(d$Diabetes == "Yes")

fit <- bgam(Diabetes ~ ., data = d, family = "binomial", seed.cv = 1)
```

![Curves for age, BMI and pulse: risk rises with age and
BMI.](bgam_files/figure-html/unnamed-chunk-4-1.png)

Each curve changes one column and holds the others at their middle
value.

Fitted probability along each predictor, with the others at their
medians. The model is additive on the logit scale, so the level of the
others changes the shape of these curves but not that of f_j.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Both were allowed up to 300 rounds.

The number of iterations was capped at 300 for both.

## Does tuning help?

Add `tune = TRUE` and
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
tries other step sizes and amounts of bend for you. On 50 real datasets,
that cut the error by more than 5% on 14 and raised it by more than 5%
on 1. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`bgam(..., tune = TRUE)` searches the step length \nu, the degrees of
freedom of the base-learners and the number of knots by
cross-validation; the number of iterations is found within each trial.
On 50 benchmark datasets, held-out error fell by more than 5% on 14 and
rose by more than 5% on 1; the geometric mean of the ratio of tuned to
default error is 0.93. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** smooth effects you want to show in a picture, with some
  columns that may not matter.
- **Look elsewhere** when columns work together: the curves are added,
  never multiplied. Try
  [`ares(degree = 2)`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
  or
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md).

- **Suited to** smooth additive structure with irrelevant predictors,
  and to presenting component functions.
- **Consider alternatives** when interactions matter:
  [`ares(degree = 2)`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
  or
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md).
  Shrinkage from early stopping biases the components towards zero, and
  no standard errors are provided.

## Sources

- Bühlmann, P. and Yu, B. (2003). Boosting with the L2 loss: regression
  and classification. *Journal of the American Statistical Association*,
  98(462), 324–339.
  [doi:10.1198/016214503000125](https://doi.org/10.1198/016214503000125)
- Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
  B-splines and penalties. *Statistical Science*, 11(2), 89–121.
  [doi:10.1214/ss/1038425655](https://doi.org/10.1214/ss/1038425655)
- Hofner, B., Mayr, A., Robinzonov, N. and Schmid, M. (2014).
  Model-based boosting in R: a hands-on tutorial using the R package
  mboost. *Computational Statistics*, 29(1–2), 3–35.
  [doi:10.1007/s00180-012-0382-5](https://doi.org/10.1007/s00180-012-0382-5)

- Bühlmann, P. and Hothorn, T. (2007). Boosting algorithms:
  regularization, prediction and model fitting. *Statistical Science*,
  22(4), 477–505.
  [doi:10.1214/07-STS242](https://doi.org/10.1214/07-STS242)

- Help page:
  [`?bgam`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
