# Bayesian additive regression trees

Fits a sum-of-trees model by Markov chain Monte Carlo and returns draws
from the posterior distribution of the regression function. Each tree is
kept small by its prior, so the fit is a sum of many weak pieces, and
the draws give point predictions together with their uncertainty.

## Usage

``` r
bart(x, ...)

# S3 method for class 'formula'
bart(
  x,
  data = NULL,
  subset = NULL,
  na.action = c("impute", "omit", "na.learn"),
  weights = NULL,
  ...
)

# Default S3 method
bart(
  x,
  y,
  family = c("gaussian", "binomial"),
  n.trees = 200L,
  n.samples = 1000L,
  n.burn = 100L,
  n.chains = 1L,
  n.thin = 1L,
  k = 2,
  power = 2,
  base = 0.95,
  sigdf = 3,
  sigquant = 0.9,
  sigest = NULL,
  numcut = 100L,
  usequants = FALSE,
  offset = 0,
  min.leaf = 1L,
  max.depth = 20L,
  proposal = c("auto", "uniform", "likelihood"),
  weights = NULL,
  seed = NULL,
  nthreads = 0L,
  keep.trees = TRUE,
  na.action = c("impute", "omit", "na.learn"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  ...
)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors, or a model formula when
  calling the formula method.

- ...:

  Passed from the formula method to the default method.

- data:

  A data frame; used by the formula method only.

- subset:

  Optional subset of rows; used by the formula method only.

- na.action:

  How to handle missing values in `x`: `"impute"` (default) fills them
  with column medians, `"omit"` drops incomplete rows, and `"na.learn"`
  keeps every row and learns where missing values go (missingness
  incorporated in attributes; for BART see Kapelner and Bleich,
  arXiv:1306.0618), as `na.action = "na.learn"` does in
  [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md).
  The default is `"impute"`. See Details.

- weights:

  Optional positive weights (gaussian only): the residual variance of
  row `i` is `sigma^2 / weights[i]`.

- y:

  Response: numeric for `family = "gaussian"`; 0/1, logical or a
  two-level factor for `family = "binomial"`.

- family:

  `"gaussian"` (default) or `"binomial"` (probit link).

- n.trees:

  Number of trees in the sum. Default `200`.

- n.samples:

  Posterior draws kept per chain. Default `1000`.

- n.burn:

  Sweeps discarded at the start of each chain. Default `100`.

- n.chains:

  Number of independent chains. Default `1`.

- n.thin:

  Sweeps per kept draw. Default `1`.

- k:

  Leaf-value prior: the sum of the trees is given a prior standard
  deviation of half the range of the response divided by `k`. Default
  `2`.

- power, base:

  Tree prior: a node at depth `d` splits with probability
  `base * (1 + d)^(-power)`. Defaults `2` and `0.95`.

- sigdf, sigquant:

  Prior of the residual variance (gaussian): a scaled inverse
  chi-squared distribution with `sigdf` degrees of freedom, placed so
  that `sigquant` of its mass lies below the rough estimate `sigest`.
  Defaults `3` and `0.9`.

- sigest:

  Rough estimate of the residual standard deviation. Default: the
  residual standard deviation of a least-squares fit, or the standard
  deviation of `y` when there are too few rows for one.

- numcut:

  Largest number of cut points per predictor (at most 255). A predictor
  with no more distinct values than that gets a cut point between each
  pair of neighbouring values. Any other predictor gets `numcut` cut
  points, evenly spaced over its range, or at its quantiles when
  `usequants = TRUE`. Default `100`.

- usequants:

  Place the cut points of a predictor with many distinct values at its
  quantiles (`TRUE`) or evenly over its range (`FALSE`, the default).

- offset:

  Binomial fits: the model is \\P(y = 1) = \Phi(\mathrm{offset} +
  f(x))\\. Default `0`.

- min.leaf:

  Smallest number of rows in a leaf. Default `1`.

- max.depth:

  Largest depth of a tree; a safeguard, since the prior makes deep trees
  very unlikely. Default `20`.

- proposal:

  How a move chooses the cut point of a rule: `"uniform"`,
  `"likelihood"`, or `"auto"` (default), which picks by the number of
  rows; see Details. The choice made is stored in the fit.

- seed:

  Optional integer seed. With a seed the fit is reproducible and does
  not depend on `nthreads`; without one a seed is drawn from R's random
  number generator.

- nthreads:

  Number of threads. `0` (the default) uses
  `getOption("roadrunner.nthreads")` when that is set and every
  available thread otherwise; `1` = serial. Chains run side by side;
  with 4,096 rows or more the threads left over (all of them with one
  chain) share the passes over the rows inside each chain. The result is
  identical for every value.

- keep.trees:

  If `TRUE` (default), the sampled trees are stored so that
  [`predict()`](https://rdrr.io/r/stats/predict.html) can be called on
  new data.

- encoding, encoding_spec:

  How factor columns of a data frame are turned into numeric columns;
  see
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).

## Value

An object of class `"bart_rr"` (the name avoids a clash with the
`"bart"` class of other packages): a list with, among others,

- `fitted.values`:

  Posterior mean of the regression function at the training rows (a
  probability for `family = "binomial"`).

- `sigma`:

  Draws of the residual standard deviation (gaussian).

- `varcount`:

  Matrix with one row per draw and one column per predictor: how many
  splits use the predictor.

- `varcount.na`:

  `na.action = "na.learn"` fits with missing values in `x` only: the
  same for the indicator attributes of missingness, one column per
  distinct pattern of missingness (named for the first column with that
  pattern, plus `.NA`).

- `mia`:

  `na.action = "na.learn"` fits only: the columns with missing values
  (`cols`), the groups of columns sharing a pattern (`groups`), the
  first column of each group (`rep`) and the names of the indicators
  (`names`).

- `trees`:

  The stored trees of every draw.

- `n.draws`:

  Number of posterior draws, `n.samples * n.chains`.

- `accept`:

  Acceptance rates of the moves, one row per chain. With
  `proposal = "likelihood"`, `change` is the redrawing of a cut and
  `switch` the change of a rule's predictor.

## Details

The model and its priors are those of Chipman, George and McCulloch
(2010): a node at depth `d` splits with probability
`base * (1 + d)^(-power)`, leaf values are normal with a variance chosen
so that the sum of `n.trees` leaves covers the range of the response
(`k`), and the residual variance has a scaled inverse chi-squared prior
(`sigdf`, `sigquant`). A binary response is modelled by probit
regression on a latent normal variable.

The sampler is Bayesian backfitting: each sweep makes one
Metropolis-Hastings move on every tree (grow a leaf, prune a pair of
sibling leaves, or change the rule above one) and redraws its leaf
values. With `proposal = "uniform"` a move draws its rule from the
prior, as in the classical sampler. With `proposal = "likelihood"` every
cut point of the chosen predictor is scored by its marginal likelihood
in the same pass over the data and the cut is drawn in proportion (the
idea behind the grow-from-root sampler of He and Hahn 2023, used here
inside reversible moves). Both target the same posterior. The second
costs a fixed amount more per move, which doubles the cost of a sweep on
a few hundred rows and matters little on many thousands, and it moves
through the posterior faster; on large data, where the classical
proposals mix slowly, that shows as a better posterior mean and
intervals closer to their nominal coverage for the same number of
sweeps. `proposal = "auto"` (the default) therefore uses `"likelihood"`
when there are at least 4,000 rows and `"uniform"` otherwise.

Arguments and defaults follow `bart()` of the dbarts package where the
two have a counterpart (`n.trees` is its `ntree`, `n.samples` its
`ndpost`, `n.burn` its `nskip`, `n.thin` its `keepevery`, `n.chains` its
`nchain`, `offset` its `binaryOffset`). Two things differ. The trees are
kept by default (`keep.trees`), because
[`predict()`](https://rdrr.io/r/stats/predict.html) on new data needs
them, where dbarts takes the test rows at fit time. And a predictor with
few distinct values gets one cut point between each pair of neighbouring
values, not `numcut` points of which most coincide, so that the sampler
knows when such a predictor has no split left to offer. Several chains
(`n.chains = 4`, say) cost little on several threads and give a better
posterior mean and better-calibrated intervals than one long chain,
because separate chains settle in different regions of the posterior.

With `na.action = "na.learn"` the sampler keeps every row and learns
where missing predictor values go ("missingness incorporated in
attributes", Kapelner and Bleich, arXiv:1306.0618, who study it for
BART). The default stays `"impute"`. In plain words: the rule of a split
on a predictor that has missing values also names a side, left or right,
for the rows whose value is missing; the side is part of the rule, it is
a fair coin in the prior, and the sampler learns it together with the
cut point. For each distinct pattern of missingness (the set of rows
that are missing) there is also one indicator attribute, "is missing",
that a tree can split on to separate missing from observed rows; the
number of splits on each is returned in `varcount.na`. Cut points are
computed from the observed values only, and `numcut` is at most 254 (the
code 255 marks a missing value). The indicators enlarge the set of
predictors a split is drawn from, so each original predictor is chosen
with a smaller probability than in a fit without missing values.
Prediction sends a missing value in newdata to the side the stored rule
names. A column that had no missing value in training has no learned
side: its missing values in newdata go, at every split on that column,
to the child that held more training rows (the left one on a tie), with
a warning. A split on a column that had missing values in training, but
none at that node, keeps the side the sampler holds there; in the prior
it is a fair coin, and in a check on pure-noise responses about half of
the stored sides pointed right. A categorical predictor with missing
values in a data frame needs `encoding = "onehot"` (with `"means"` or
`"integer"` it is an error); its missing value is then missing in every
indicator column of the factor. A numeric column with missing values
also works with `encoding = "means"`. With no missing value in `x` the
fit is the same as with `na.action = "impute"`, draw for draw, and fits
with `"impute"` or `"omit"` are the same, to the last bit, as in
roadrunner 0.0.0.9085. A fit made with `"na.learn"` stores extra tree
information and cannot be read by an older roadrunner; fits made by
older versions still predict identically. With `"na.learn"`, NaN and
infinite values in `x` are errors.

In small simulated designs (400 to 600 training rows; 20 or 30
replicates each; evidence for these designs, not a guarantee) the ratio
of the held-out root mean squared error of `"na.learn"` to that of
`"impute"`, against the noiseless truth, was 1.01 with values missing
completely at random. When missingness carried signal it was 0.15
(gaussian), 0.36 (binomial, error in the predicted probability) and 0.68
for a milder design in which the filled-in value partly reveals the
missingness (continuous column).

## References

Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
Bayesian additive regression trees. *The Annals of Applied Statistics*,
4(1), 266–298.

He, J. and Hahn, P. R. (2023). Stochastic tree ensembles for regularized
nonlinear regression. *Journal of the American Statistical Association*,
118(541), 551–570.

Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and
polychotomous response data. *Journal of the American Statistical
Association*, 88(422), 669–679.

Kapelner, A. and Bleich, J. Prediction with missing data via Bayesian
additive regression trees. arXiv:1306.0618.

## See also

[`predict.bart_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.bart_rr.md)

## Examples

``` r
set.seed(1)
x <- matrix(runif(300 * 4), 300, 4)
y <- 10 * sin(pi * x[, 1] * x[, 2]) + 5 * x[, 3] + rnorm(300)
fit <- bart(x, y, n.trees = 50, n.samples = 100, n.burn = 50, seed = 1)
fit
#> Call:
#> bart.default(x = x, y = y, n.trees = 50, n.samples = 100, n.burn = 50, 
#>     seed = 1)
#> 
#> bart fit:  family = gaussian 
#>   n = 300   p (predictors) = 4 
#>   trees = 50   draws = 100 (1 chain x 100)   burn-in = 50 
#>   residual sd: posterior mean 1.061  (prior guess 2.131 )
#> 
#> Share of splits, top predictors:
#>   V1             0.330
#>   V2             0.314
#>   V3             0.196
#>   V4             0.159
predict(fit, x[1:3, ], interval = "credible")
#>           fit      lwr      upr
#> [1,] 8.594580 7.605923 9.759297
#> [2,] 6.598116 5.416437 7.693845
#> [3,] 8.160276 7.483328 8.974210

# Missing values: learn where they go
xm <- x
xm[sample(300, 60), 1] <- NA
fitm <- bart(xm, y, n.trees = 50, n.samples = 100, n.burn = 50, seed = 1,
             na.action = "na.learn")
predict(fitm, xm[1:3, ])
#> [1] 9.318873 6.976096 8.044122
```
