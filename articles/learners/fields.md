# 56 datasets from 56 fields

One real dataset from each of 56 fields, from archaeology to zoology.
Pick one and see how every learner did.

Out-of-sample error of every applicable learner on 56 real datasets, one
from each of 56 fields. Errors are averaged over three random splits.

Choose a field.

Select a field. Learners are ordered by average test performance.

## What to take from it

- **No learner wins everywhere.** 18 of the 20 learners are best, or
  tied for best, on at least one dataset.
- **Simple models often hold up.**
  [`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md),
  a linear model, beat
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  on 18 of the 53 datasets where both ran.
- **Rare classes trip up
  [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md).**
  It treats every class as equally common, so it names rare ones too
  often. That is why it can do worse than guessing.
- **Some outcomes are hard.** On 5 datasets no learner did more than 5%
  better than guessing.

- **No uniformly best learner.** 18 of the 20 learners attain the lowest
  mean test error, ties included, on at least one dataset.
- **Linear models are competitive.** The least absolute shrinkage and
  selection operator,
  [`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md),
  had a lower error than the random forest on 18 of the 53 datasets
  where both ran.
- **Random ferns assume equal class priors.** They over-predict rare
  classes, so their misclassification rate can exceed that of the
  majority-class rule.
- **Weak signals.** On 5 datasets no learner lowered the error of the
  constant predictor by more than 5%.

## How it was done

Each learner used its default settings. It was fitted on three quarters
of the rows, at most 1,125 of them, and judged on the rest. The score is
the average over three random splits. Small gaps can still be luck,
above all on small datasets. Missing numbers were filled in with the
median, and columns with more than 20 categories were left out.

Default settings throughout. Training sets were three quarters of the
rows, capped at 1,125; metrics are means over three random splits,
without standard errors, so small differences should not be interpreted.
Classification uses the misclassification rate, regression the root mean
squared error divided by that of the training mean, and survival the
concordance index. Missing numeric values were imputed by the median,
and factors with more than 20 levels were dropped.

A learner is missing where it does not apply, such as
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
for numeric outcomes, where a class had too few rows or the columns
overlapped too much for it, or where one fit took over a minute on one
thread or ran out of memory (5 GB). Made with roadrunner 0.0.0.9115
([`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
0.0.0.9116,
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md):
0.0.0.9120); the code is in
[`dev/site`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/site).

Learners are absent where they do not apply
([`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
for numeric responses), where a class was too small or a covariance
singular, or where a fit exceeded one minute on one thread or 5 GB of
memory. Made with roadrunner 0.0.0.9115
([`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md):
0.0.0.9116,
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md):
0.0.0.9120); the code is in
[`dev/site`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/site).

Each learner’s own page compares it with the package people usually use,
on many more datasets.

Each learner’s page reports a larger comparison with its reference
implementation.
