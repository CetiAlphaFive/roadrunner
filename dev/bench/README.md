# Benchmarks

Timing and agreement scripts. None of them is part of the test suite.

| File | What it does |
|:---|:---|
| `readme_bench.R` | Times and scores every fitter against its reference package; writes `readme_bench.csv`. |
| `readme_table.R` | Draws the README table and `man/figures/README-speed.png` from that CSV. |
| `cart.R`, `enet.R`, `ferns.R`, `lda.R` | Closer studies of one fitter against rpart, glmnet, rFerns and MASS. |

## How the README comparison was run

Times are the median elapsed seconds of three runs, at `nthreads = 1` and
`nthreads = 8`. A call under half a second is repeated and the
time per call reported. Where a reference package has no thread argument, its
one-thread time is used in the 8-thread column (marked †).

The data are simulated at the sizes shown in the table, with Gaussian predictors
(uniform for the MARS, boosting and BART rows, which use Friedman's first benchmark
function) and 20,000 test rows (2,000 for `krls()`, 5,000 for `plda()`) on which
predictions are timed and scored. Every function runs at its defaults, with these
exceptions, made so that both sides do the same work:

- `krls()` and `KRLS::krls()` both use the exact solver (`approx = "exact"` and
  `approx = "none"`). KRLS otherwise switches to a Nyström approximation above 500
  rows. The two packages choose different default kernel widths and penalties, so
  their accuracy differs; given the same `sigma` and `lambda` the fits agree to
  about 1e-13.
- `rpart()` runs with `xval = 0, maxsurrogate = 0, maxcompete = 0`. By default it
  also cross-validates the tree ten times and searches for surrogate and competing
  splits, none of which `cart()` computes. With rpart's defaults the same fit took
  835 ms.
- `plda()` and `PenalizedLDA()` use `lambda = 0.1` and `K = 2` with no tuning.
- `bgam()` and `gamboost()` take 200 steps with `nu = 0.1` and matching P-spline
  settings (20 knots, cubic, second-order difference penalty), with no tuning.
- `bart()` and `dbarts::bart()` run four chains of 250 draws each after 100 burn-in
  sweeps, with `seed = 1` and everything else at its default. Both keep their trees,
  and the predictions come from `predict()`. With four chains the 8-thread column
  uses four of the threads.
- `enet()` and `cv.glmnet()` use `alpha = 0.5` and the same five folds.
- `boosted_trees()` and `catboost.train()` both run at their defaults (1,000 trees of
  depth 6) with seed 1, on 10 Gaussian predictors and 4 factors with 8, 40, 200 and
  1,000 levels; CatBoost's data set is built inside the timed call, as `boosted_trees()`
  encodes its own.
- Both ferns models have 500 ferns of depth 5.
- Forests have 500 trees and `seed = 1`. Against ranger both sides run at their
  defaults, which differ in places (in regression `frf()` tries 6 variables per
  split and `ranger()` 4). The honest regression row compares
  `grf::regression_forest()` with `frf(honesty = TRUE, replace = FALSE,
  sample.fraction = 0.5, mtry = 20, min.node.size = 5, alpha = 0.05,
  poisson.mtry = TRUE, ci.group.size = 2)`. Fit times include the out-of-bag
  predictions the forest functions compute by default.

Accuracy is test mean squared error, misclassification rate, Brier score, binomial
log loss, pinball loss averaged over the 0.1, 0.5 and 0.9 quantiles, or Harrell's
C-index of the predicted restricted mean survival time. It comes from one simulated
data set, so small differences mean little.

Where the algorithm is deterministic the agreement goes further than the accuracy
column, and the test suite checks it: `lda()` and `qda()` posteriors match MASS to
about 1e-15, `cart()` grows the same tree as rpart apart from exact ties between
splits, and `enet()` picks the same `lambda.min` as `cv.glmnet()` on the same folds.
The forests and ferns use their own random streams, so they match ranger, grf and
rFerns in distribution, not draw for draw.

## Machine and versions

An NVIDIA GB10 (Arm), the job pinned to 10 of its Cortex-X925 cores (`taskset`) with
another user's light desktop session running; R 4.6.2 with R's reference BLAS and LAPACK
3.12; GCC 13.3. roadrunner 0.0.0.9083 was built from source with `-O2`. Reference
packages: earth 5.3.6, KRLS 1.7-1, penalizedLDA 1.1, mboost 2.9-15, dbarts 0.9-34, ranger
0.18.0, grf 2.6.1, rFerns 6.0.0, glmnet 5.2, rpart 4.1.27, MASS 7.3-66, survival 3.8-12
and catboost 1.2.10. earth, mboost, dbarts and grf are the CRAN binaries for Ubuntu
24.04 on Arm (Posit Package Manager), since that machine has no Fortran compiler;
penalizedLDA, archived on CRAN, came from the CRAN archive; catboost is the official
release build for Linux on Arm; the rest were built from source with `-O2`. KRLS spends
its time in LAPACK's eigendecomposition, so its time here, with the reference LAPACK,
is several times what it is with a tuned BLAS.
