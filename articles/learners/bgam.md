# Boosted GAM: bgam()

One smooth curve for each column, added together. The curves grow a
little at a time, and the model stops before it starts to memorise.

Where do mackerel lay their eggs? Press play: each round nudges only the
one curve that helps most.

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Both were allowed up to 300 rounds.

## When to use it

- **Good for** smooth effects you want to show in a picture, with some
  columns that may not matter.
- **Look elsewhere** when columns work together: the curves are added,
  never multiplied. Try
  [`ares(degree = 2)`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
  or
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md).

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
- Help page:
  [`?bgam`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
