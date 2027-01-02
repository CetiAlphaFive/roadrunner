# Benchmarks

Timing and agreement scripts. None of them is part of the test suite.

| File | What it does |
|:---|:---|
| `readme_bench.R` | Times and scores every fitter against its reference package. `TASKS=main` runs the README's comparison: one classification and one regression task per learner, each against one named reference. Without it, the wider set of tasks runs, with grf, XGBoost and LightGBM. Writes `readme_bench.csv` and `readme_bench_session.txt` (hardware, math library, compiler, package versions). |
| `readme_bench_desktop_9095.csv`, `readme_bench_cloud_9094.csv`, `readme_bench_arm_9083.csv` | Earlier runs of the wider set on a desktop, a cloud Intel machine and an Arm machine, kept for comparison (see below). |
| `readme_table.R` | Draws the README table, `man/figures/README-speed.png` (one thread), `README-speed-threads.png` (8 threads) and `README-accuracy.png` from that CSV. |
| `boosting_defaults.R` | XGBoost and LightGBM at their own defaults on the same data. |
| `cart.R`, `enet.R`, `ferns.R`, `lda.R` | Closer studies of one fitter against rpart, glmnet, rFerns and MASS. |

## How the README comparison was run

Times are the median elapsed seconds of three runs, at `nthreads = 1` and
`nthreads = 8`. A call under half a second is repeated and the
time per call reported. The math library (BLAS) is held to the thread count of the
column for both packages. A reference package with no thread argument is marked †; in the
8-thread column only its matrix work can use the extra threads.

The data are simulated at the sizes shown in the table, with Gaussian predictors
(uniform for the MARS, P-spline boosting, BART, `hal()`, `svm()` and `mlp()` rows, which use
Friedman's first benchmark function; for their binary outcomes its standardised value sets the
log-odds) and 20,000 test rows (2,000 for `krls()`, 500 for `hal()`, 5,000 for `plda()`) on which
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
  835 ms on the Arm machine.
- `plda()` and `PenalizedLDA()` use `lambda = 0.1` and `K = 2` with no tuning.
- `bgam()` and `gamboost()` take 200 steps with `nu = 0.1` and matching P-spline
  settings (20 knots, cubic, second-order difference penalty), with no tuning.
- `bart()` and `dbarts::bart()` run four chains of 250 draws each after 100 burn-in
  sweeps, with `seed = 1` and everything else at its default. Both keep their trees,
  and the predictions come from `predict()`. With four chains the 8-thread column
  uses four of the threads.
- `svm()` and `e1071::svm()` run at their defaults, which are the same problem and stopping
  rule (Gaussian kernel, `gamma = 1 / p`, `cost = 1`); e1071 gets the 256 MB kernel cache that
  `svm()` uses instead of its own 40 MB.
- `mlp()` and `nnet()` both fit one hidden layer of 20 logistic units with the same weight
  penalty and at most 200 iterations of a quasi-Newton solver (L-BFGS and BFGS). `nnet()` does
  not scale its inputs, so it is given standardised data, which `mlp()` makes for itself. They
  start from different random weights.
- `hal()` and `fit_hal()` run at their defaults (ramps, interactions up to three predictors,
  10-fold CV) with seed 1. The data are small (300 rows, 4 predictors) because hal9001 takes long, in `predict()` above all.
- `enet()` and `cv.glmnet()`, for both outcomes, use `alpha = 0.5` and the same five folds.
- `boosted_trees()` and `catboost.train()` both run at their defaults (1,000 trees of
  depth 6) with seed 1, on 10 Gaussian predictors and 4 factors with 8, 40, 200 and
  1,000 levels; CatBoost's data set is built inside the timed call, as `boosted_trees()`
  encodes its own.
- XGBoost and LightGBM run with 1,000 trees, depth 6 (LightGBM: at most 64 leaves) and the
  learning rate that `boosted_trees()` picks for the data, with everything else at its
  default and no early stopping. Factors go in as native categorical predictors, and the data set is built
  inside the timed call. The numeric rows use the 20 Gaussian predictors of the forest
  rows, the others the CatBoost data. The `boosted_trees()` fit is timed once per data
  set and shown beside each reference.
- `meep()` is compared with `SuperLearner()`: the same 5,000 rows and five folds, a
  continuous outcome and no treatment, and four learners at matching settings: MARS (degree 2, penalty 3, at most 41
  forward terms), least squares, lasso with 5-fold CV, and a forest (500 trees, 4
  variables per split, node size 5), using earth, `lm()`, glmnet and ranger on the
  SuperLearner side. Both stack by non-negative least squares and refit on all rows for
  prediction (`final_fit = "eager"`), but `meep()` refits only the learners with positive
  weight and `SuperLearner()` all four. Only ranger uses threads there. This is a comparison of whole
  stacks, so the faster learners explain much of the gap.
- The binary `meep()` row is the same comparison with a binary outcome: logistic regression
  takes the place of least squares, the forests have node size 10, and the calibration step,
  which SuperLearner does not have, is off.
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

In the laptop run, as in the earlier desktop run, predictions were identical at 1 and 8 threads for every fitter except `krls()`, whose
error agrees to the five digits recorded. On the cloud machine its predictions moved by about 2e-14, which
came from the threaded math library: with OpenBLAS held to one thread, `krls()` (0.0.0.9094) returned
identical results for `nthreads = 1` and `nthreads = 4`.

## Earlier runs: speed-up on each machine

These are the wider set of tasks, with several references for the forests and the boosted trees,
at the versions of roadrunner named below.

Fit time of the reference divided by roadrunner's; below 1 means roadrunner is slower.
The machines differ in processor, math library, thread count, package versions and the
version of roadrunner, so a difference between them has no single cause.

| Fitter | Reference | Task | Desktop, 1 thread | Desktop, 8 threads | Cloud, 1 thread | Cloud, 4 threads | Arm, 1 thread | Arm, 8 threads |
|:---|:---|:---|---:|---:|---:|---:|---:|---:|
| `ares()` | earth | MARS regression, degree 2 | 5.1× | 13× | 6.7× | 11× | 4.9× | 11× |
| `krls()` | KRLS | kernel regularised least squares, exact | 5.9× | 8.0× | 3.0× | 5.9× | 30× | 81× |
| `plda()` | penalizedLDA | penalised LDA, L1, K = 2 | 29× | 82× | 27× | 38× | 7.8× | 8.3× |
| `ols()` | stats | least squares, formula | 4.6× | 8.4× | 3.3× | 4.3× | 0.79× | 1.0× |
| `logreg()` | stats | logistic regression, formula | 5.1× | 13× | 5.7× | 7.9× | 2.8× | 5.2× |
| `bgam()` | mboost | P-spline boosting, 200 steps | 18× | 18× | 21× | 26× | 28× | 28× |
| `bart()` | dbarts | BART, 4 chains of 250 draws | 1.7× | 3.1× | 1.9× | 2.0× | 2.0× | 2.8× |
| `frf()` | ranger | forest, classification | 6.2× | 6.3× | 6.6× | 8.1× | 7.3× | 7.7× |
| `frf()` | ranger | forest, regression | 4.5× | 4.4× | 5.0× | 6.8× | 5.3× | 5.5× |
| `frf()` | ranger | forest, class probabilities | 6.4× | 6.4× | 8.2× | 7.7× | 7.2× | 8.1× |
| `frf()` | ranger | forest, survival | 15× | 36× | 13× | 10× | 12× | 14× |
| `frf()` | grf | honest forest, regression | 4.7× | 4.8× | 6.2× | 6.7× | 5.8× | 6.0× |
| `quantile_frf()` | grf | forest, quantiles | 1.1× | 1.1× | 1.1× | 1.3× | 1.3× | 1.4× |
| `probability_frf()` | grf | honest forest, class probabilities | 3.7× | 4.3× | 4.5× | 5.6× | 4.6× | 5.1× |
| `survival_frf()` | grf | honest forest, survival | 1.0× | 1.1× | 0.93× | 0.89× | 1.1× | 1.1× |
| `boosted_trees()` | catboost | boosted trees, 4 factors | 1.7× | 2.2× | 1.7× | 2.5× | 2.0× | 2.4× |
| `boosted_trees()` | catboost | boosted trees, 4 factors, binary | 2.4× | 3.3× | 2.6× | 3.3× | 3.1× | 4.1× |
| `boosted_trees()` | xgboost | boosted trees, numeric | 1.3× | 1.2× | 1.5× | 1.9× | not run | not run |
| `boosted_trees()` | lightgbm | boosted trees, numeric | 0.67× | 0.77× | 0.73× | 1.2× | not run | not run |
| `boosted_trees()` | xgboost | boosted trees, 4 factors | 1.0× | 1.2× | 1.4× | 1.8× | not run | not run |
| `boosted_trees()` | lightgbm | boosted trees, 4 factors | 0.27× | 0.55× | 0.39× | 0.73× | not run | not run |
| `boosted_trees()` | xgboost | boosted trees, 4 factors, binary | 0.87× | 1.0× | 1.3× | 1.2× | not run | not run |
| `boosted_trees()` | lightgbm | boosted trees, 4 factors, binary | 0.28× | 0.51× | 0.39× | 0.58× | not run | not run |
| `ferns()` | rFerns | random ferns, 500 of depth 5 | 2.5× | 1.5× | 3.6× | 1.7× | 1.7× | 9.1× |
| `enet()` | glmnet | elastic-net logistic, 5-fold CV | 2.6× | 5.3× | 1.4× | 4.9× | 0.85× | 4.4× |
| `enet()` | glmnet | elastic-net least squares, 5-fold CV | 0.85× | 1.3× | 0.56× | 1.2× | not run | not run |
| `cart()` | rpart | classification tree | 3.5× | 8.3× | 2.6× | 5.0× | 3.7× | 7.1× |
| `lda()` | MASS | linear discriminant analysis | 5.0× | 9.7× | 7.6× | 8.1× | 102× | 101× |
| `qda()` | MASS | quadratic discriminant analysis | 2.7× | 5.3× | 3.3× | 5.0× | 6.8× | 13× |
| `meep()` | SuperLearner | stack of 4 learners, 5 folds | 4.7× | 5.5× | 5.3× | 5.8× | not run | not run |

The desktop run was in the README before its comparison was cut to one reference per learner. The other two were not repeated, so the rows
added after the Arm run are marked "not run" there.

## XGBoost and LightGBM at their own defaults

100 trees, learning rate 0.3 (XGBoost) or 0.1 (LightGBM); same machine and data as the
desktop run (`boosting_defaults.R` with `THREADS=1,8`). Fit seconds at 1 and 8 threads, then held-out error;
`boosted_trees()` at its defaults (1,000 trees) for reference.

| Data | `boosted_trees()` | XGBoost | LightGBM |
|:---|:---|:---|:---|
| numeric (MSE) | 2.6 / 0.74 s, 1.06 | 0.39 / 0.11 s, 1.22 | 0.26 / 0.07 s, 1.14 |
| 4 factors (MSE) | 6.8 / 1.7 s, 1.50 | 0.75 / 0.21 s, 3.30 | 0.30 / 0.14 s, 2.50 |
| 4 factors, binary (log loss) | 7.3 / 1.8 s, 0.567 | 0.68 / 0.20 s, 0.945 | 0.33 / 0.14 s, 0.633 |

## Machines and versions

**README table (`readme_bench.csv`).** A Framework laptop with an Intel Core i5-1240P (4 performance and 8
efficiency cores, 16 logical, AVX2) and 46 GiB of memory; CachyOS, R 4.5.3, OpenBLAS 0.3.34 (pthreads) for BLAS and
LAPACK, set up as in the cloud run below, with GCC 15.3. On mains power, with the balanced power profile and
Dropbox and a desktop app open. Eight threads cannot all sit on performance cores, and the processor's sustained
power limit (28 W) may hold back the longer 8-thread fits; it reached 98 °C but throttled for about 5 seconds
in the 28-minute run. penalizedLDA and `MASS::qda()` fitted more slowly with OpenBLAS at 8 threads than at 1.
An earlier run the same day (0.0.0.9114) gave one-thread times of the references within 5% of these, but the 8-thread
times of penalizedLDA, `lm()`, `lda()` and `qda()` were 15 to 37% lower here than there, so read those four as rough.
roadrunner is 0.0.0.9120. Exact versions are in `readme_bench_session.txt`.

**Desktop (`readme_bench_desktop_9095.csv`).** An Intel Core i7-10700K (8 cores, 16 logical, AVX2) with 62 GiB of memory;
CachyOS, R 4.5.3, OpenBLAS 0.3.34 (pthreads) for BLAS and LAPACK. The frequency governor was
`powersave`; nothing else ran above about 3% of one core. The packages were set up as in the cloud run,
in a separate conda-forge environment with its compiler flags, which do not assume AVX (the least-squares and
elastic-net kernels pick AVX2 at run time). GCC 15.3. roadrunner is 0.0.0.9095; the `krls` rows,
KRLS included, were rerun with 0.0.0.9096, which changes only `krls()`.

**Cloud (`readme_bench_cloud_9094.csv`).** A cloud virtual machine with 4 cores of an Intel Xeon at 2.1 GHz
(AVX-512) and 16 GB of memory; Ubuntu 24.04, R 4.5.3, OpenBLAS 0.3.34 (pthreads) for BLAS and
LAPACK. roadrunner 0.0.0.9094, KRLS, penalizedLDA were built from source with GCC 16.2; the
other packages are conda-forge binaries. All use conda-forge's compiler flags, whose
baseline (`-march=nocona -O2`) does not assume AVX. On a shared cloud machine whole-fit times
can drift by 10 to 30% between runs, so ratios between about 0.8 and 1.3 are not a clear win for either side.

**Arm (`readme_bench_arm_9083.csv`).** An NVIDIA GB10 (Arm), the job pinned to 10 of its Cortex-X925 cores (`taskset`) with
another user's light desktop session running; R 4.6.2 with R's reference BLAS and LAPACK
3.12; GCC 13.3. roadrunner 0.0.0.9083 (0.0.0.9084 for the `boosted_trees()` rows) was built from source with `-O2`. Reference
packages: earth 5.3.6, KRLS 1.7-1, penalizedLDA 1.1, mboost 2.9-15, dbarts 0.9-34, ranger
0.18.0, grf 2.6.1, rFerns 6.0.0, glmnet 5.2, rpart 4.1.27, MASS 7.3-66, survival 3.8-12
and catboost 1.2.10. earth, mboost, dbarts and grf are the CRAN binaries for Ubuntu
24.04 on Arm (Posit Package Manager), since that machine has no Fortran compiler;
penalizedLDA, archived on CRAN, came from the CRAN archive; catboost is the official
release build for Linux on Arm; the rest were built from source with `-O2`. KRLS spends
its time in LAPACK's eigendecomposition, so its time there, with the reference LAPACK,
is several times what it is with a tuned BLAS.
