# Which learners should `meep()` use by default?

The study behind the default of 0.0.0.9116, run 2027-01-02 on 4 cloud cores, one thread per fit.

- `tasks.R`: seven simulated surfaces (smooth with an interaction, sparse linear, dense linear, additive, steps,
  Kang and Schafer's, mixed column types), each continuous and binary, 300 and 1,500 rows, two draws; and 35 real
  outcomes from CRAN packages (45 to 1,500 training rows, 4 to 73 columns), two splits each. 126 runs.
- `run.R`: every learner of the package on every run, at the settings `meep()` uses by default (`krls` only up to 600
  rows and on part of the larger continuous tasks, `hal` up to 600 rows and 10 columns, because they are slow).
- `analyse.R`: rebuilds the stack of any set of learners and scores it on held-out rows. Output: `results.csv`, one row
  per run, a column per set (error relative to predicting the mean; lower is better) and seconds.
- `causal.R`: the effect estimate of a partially linear model with three sets of learners.

## Error against the default

Geometric mean over tasks, with a 95% interval. The five were chosen on these same runs, so the gains over other sets
are somewhat flattering.

| Learners | Error, default = 1 | 95% interval | Runs |
|---|---|---|---|
| **enet, ares, bgam, frf, boosted_trees (default)** | 1 | | 126 |
| ares, krls, ols, logreg, plda (default to 0.0.0.9115) | 1.07 | 1.00 to 1.14 | 72 |
| frf, boosted_trees, enet | 1.12 | 1.04 to 1.20 | 126 |
| default without enet | 1.08 | 0.98 to 1.19 | 126 |
| default without ares | 1.04 | 1.00 to 1.07 | 126 |
| default without bgam | 1.02 | 1.00 to 1.04 | 126 |
| default without boosted_trees | 1.02 | 1.00 to 1.04 | 126 |
| default without frf | 1.01 | 1.00 to 1.03 | 126 |
| default with bart | 0.99 | 0.98 to 1.00 | 126 |
| default with krls | 1.00 | 0.97 to 1.02 | 72 |

Adding any single further learner changes the error by 1% or less. `bart` is the nearest to worth it, but it
takes about 1.5 times as long and takes no weights for a binary nuisance. The weakest case for the default is a
linear signal spread over many columns with few rows and a binary outcome, where `logreg` or `ridge` helps.

## Time, median seconds (one thread, five folds and the search for settings)

| Outcome | Rows | New default | Old default |
|---|---|---|---|
| continuous | up to 600 | 2.0 | 1.5 |
| continuous | 700 to 1,500 | 3.8 | 61 |
| binary | up to 600 | 2.4 | 21 |

With a binary outcome and 1,500 rows, `krls` was stopped after five minutes in all three tries.

## Effect estimates (`causal.R`)

True effect 0.5, 400 rows, 80 data sets per design (48 for the binary treatment). Root mean squared error of the estimate
and, in brackets, how often its 95% interval held the truth.

| Design | New default | Old default | frf, boosted_trees, enet |
|---|---|---|---|
| smooth | 0.102 (96%) | 0.098 (99%) | 0.108 (94%) |
| linear | 0.052 (94%) | 0.054 (91%) | 0.052 (94%) |
| steps | 0.105 (84%) | 0.168 (50%) | 0.103 (80%) |
| binary treatment, smooth | 0.112 (94%) | 0.120 (92%) | 0.191 (77%) |

The new default is best or close to it in all four. In the steps design every set leaves some bias at 400 rows.
