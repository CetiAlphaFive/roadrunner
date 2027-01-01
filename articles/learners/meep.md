# Stacked ensemble: meep()

Cannot decide on a learner? Use several. meep() blends them, with
weights chosen on data that each one has not seen.

Predicting wages. Set the weights yourself and try to beat the stack.

## How it works

Split the rows into five parts. Hide one part, fit every learner on the
other four, and predict the hidden part. After five rounds every row has
a prediction from every learner, made without having seen that row.

Now find the blend of those predictions that comes closest to the truth,
with no negative weights. That is *stacking*. A learner that only
repeats what another one says gets little weight, even if it is good on
its own.

![Five rows of five blocks; in each row a different block is held
out.](meep_files/figure-html/unnamed-chunk-2-1.png)

## Real data: wages

595 American workers in 1982.

``` r

library(roadrunner)
data(PSID7682, package = "AER")
pay <- subset(PSID7682, year == "1982", select = -c(year, id))

fit <- meep(pay[names(pay) != "wage"], log(pay$wage),
            learners = c("ols", "ares", "krls", "frf", "boosted_trees"),
            folds = 5, seed = 1)
fit$learner_cv_perf
#>   nuisance       learner   loss metric
#> 1  outcome           ols 0.1113    mse
#> 2  outcome          ares 0.1104    mse
#> 3  outcome          krls 0.1052    mse
#> 4  outcome           frf 0.1086    mse
#> 5  outcome boosted_trees 0.1155    mse
fit$ensemble_weights$outcome
#>           ols          ares          krls           frf boosted_trees 
#>        0.1863        0.2891        0.2831        0.0000        0.2415
```

The forest is among the better learners alone, yet it gets no weight:
the others already say what it says.

`fit$y_hat_oof` holds the blended prediction for each worker, made
without that worker’s own wage in any learner’s fit.

## Why causal questions need this

Do union members earn more? They also differ in job, region and
schooling. *Double machine learning* predicts both the wage and union
membership from everything else, keeps what is left over, and relates
the two leftovers. That only works with predictions for rows the model
has not seen, which is what
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
returns.

``` r

x <- pay[!names(pay) %in% c("wage", "union")]
both <- meep(x, log(pay$wage), treatment = as.integer(pay$union == "yes"),
             learners = c("ols", "logreg", "ares", "frf"),
             nuisances = c("outcome", "treatment"), folds = 5, seed = 1)

left <- data.frame(wage = both$y_resid, union = both$d_resid)
summary(ols(wage ~ union, data = left), robust = "HC1")$coefficients
#>              Estimate Std. Error t value  Pr(>|t|)
#> (Intercept) -0.002468    0.01336 -0.1847 0.8535232
#> union        0.121994    0.03307  3.6895 0.0002454
```

Union members earned about 13% more than comparable workers. That is the
effect of the union only if the columns here cover everything that
drives both.

## When to use it

- **Good for** the best prediction you can get without choosing a
  method, and for the in-between models in causal work.
- **Look elsewhere** when you need one simple model to explain, or an
  answer right away: it fits every learner several times.

## Sources

- Wolpert, D. H. (1992). Stacked generalization. *Neural Networks*,
  5(2), 241–259.
  [doi:10.1016/S0893-6080(05)80023-1](https://doi.org/10.1016/S0893-6080(05)80023-1)
- van der Laan, M. J., Polley, E. C. and Hubbard, A. E. (2007). Super
  learner. *Statistical Applications in Genetics and Molecular Biology*,
  6(1).
  [doi:10.2202/1544-6115.1309](https://doi.org/10.2202/1544-6115.1309)
- Chernozhukov, V. and others (2018). Double/debiased machine learning
  for treatment and structural parameters. *Econometrics Journal*,
  21(1), C1–C68.
  [doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097)
- Help page:
  [`?meep`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
