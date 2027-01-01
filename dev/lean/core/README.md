# Lean-verified cores of roadrunner's learners

A [Lean 4](https://lean-lang.org) project (with Mathlib) that states, for each
learner in the package, what it computes and proves the mathematics the code
relies on. Lean checks every proof; there is no `sorry`, no `native_decide`
and no added axiom (the proofs use only Lean's three standard ones).

Lean does not read the R or C++ code. For each learner the link to the code is
a test file `tests/testthat/test-lean-<learner>.R`, which requires the package
to reproduce worked examples whose answers Lean proves, compares the C++ with
line-by-line R copies of the Lean definitions, and checks the proved
properties numerically at the fit. The purpose is to give later speed and
accuracy work something fixed to check against.

## Learners

Each learner has its own README with the full list of definitions, theorems,
what is only tested and what is left out; the column "Proved" names the main
results only. The Lean of a learner is in `RR/<Dir>/`, its tests in
`tests/testthat/test-lean-<name>.R`, its worked examples come from
`golden/<name>.py`.

| Learner | Lean, tests | Proved (main results) | Details |
|---|---|---|---|
| `ols()` | `RR/Ols/`, `ols` | minimiser = normal equations = `(X'WX)⁻¹X'Wy`; unique fitted values; distance from the optimum for an approximate solve; leverages, leave-one-out, HC0-HC3; row, column, weight and affine invariances | [README-ols.md](README-ols.md) |
| `enet()`, `ridge()`, `lasso()` | `RR/Enet/`, `enet` | KKT conditions are necessary and sufficient, with coefficient limits; every coordinate-descent update is exact and goes downhill; safe screening; standardisation is a change of variables; `lambda_max`; logistic case | [README-enet.md](README-enet.md) |
| `logreg()` | `RR/Logreg/`, `logreg` | estimate = zero score; uniqueness; the Newton step is a weighted least-squares fit and its fixed points are the estimates; no estimate under separation; invariances | [README-logreg.md](README-logreg.md) |
| `lda()`, `qda()` | `RR/Lda/`, `lda` | class means minimise the within-class scatter; the factorised scores the code computes equal the direct ones; posterior = Bayes' rule; unique predicted class; affine invariance | [README-lda.md](README-lda.md) |
| `plda()` | `RR/Plda/`, `plda` | "fuse, then threshold" is the exact proximal map; a pass never lowers the criterion; fixed points are stationary; deflation for later vectors; `lambda ≥ 2` gives zero (both penalties); vectors beyond the rank `≤ min(p, G-1)` are zero | [README-plda.md](README-plda.md) |
| `krls()` | `RR/Krls/`, `krls` | `(K + λI)⁻¹y` is the global minimiser; the eigen route; leave-one-out and leave-cluster-out shortcuts; marginal effects are the partial derivatives of the fit; ridge and Nystrom duality | [README-krls.md](README-krls.md) |
| `cart()` (and the general tree definitions) | `RR/Cart/`, `cart` | leaves partition the rows; split-gain identities; the code's pruning is a pruning of the cost-complexity minimiser; the fit's risk is its training error; monotone transformations of predictors | [README-cart.md](README-cart.md) |
| `ferns()` | `RR/Ferns/`, `ferns` | smoothed shares and score ratios; predicted class = largest product of exact ratios; out-of-bag scores do not depend on the row's own class | [README-ferns.md](README-ferns.md) |
| `frf()` (regression, classification, probability forests) | `RR/Frf/`, `frf` | split criteria are the impurity decrease; the stored split is best over every threshold; forest = weighted nearest neighbours; out-of-bag predictions are honest; affine and monotone invariances | [README-frf.md](README-frf.md) |
| `boosted_trees()` (the fit without random draws; target statistics) | `RR/Boost/`, `boost` | bins at training and prediction agree; a step changes the squared-error loss by an exact amount; Newton leaf values minimise the second-order model; the logistic step does not raise the loss under a stated condition | [README-boost.md](README-boost.md) |
| `bgam()` | `RR/Bgam/`, `bgam` | B-spline rows sum to one and reproduce lines; the difference penalty does not penalise lines; the base-learner fit minimises the penalised criterion; exact loss change of a boosting step; degrees of freedom | [README-bgam.md](README-bgam.md) |
| `bart()` | `RR/Bart/`, `bart` | leaf conjugacy (joint = marginal × posterior) with the constants the code drops; acceptance ratios of all moves for both proposals; the sigma draw; scaling of the response | [README-bart.md](README-bart.md) |
| `ares()` | `RR/Ares/`, `ares` | hinge identities and the running sums of the knot scan; incremental least squares keeps the true residual, so every score is the true drop in RSS; the backward pass; GCV | [README-ares.md](README-ares.md) |
| `meep()` | `RR/Meep/`, `meep` | fold sizes; every out-of-fold column is independent of the row's own fold (and cluster); stacking = non-negative least squares with necessary and sufficient conditions, the Lawson-Hanson stopping state and steps; what normalising the weights keeps and loses; convexity of the ensemble; calibration is monotone | [README-meep.md](README-meep.md) |
| `svm()` | `RR/Svm/`, `svm` | optimality conditions are necessary and sufficient; the stopping rule bounds the distance from the optimum; every solver step is feasible, exact on its line and strictly downhill; the fit minimises the regularised hinge loss (classification) and epsilon-insensitive loss (regression); the intercept; the vote over pairs of classes | [README-svm.md](README-svm.md) |
| `mlp()` | `RR/Mlp/`, `mlp` | back-propagation returns the gradient of the objective; standardising is a change of the first and last layer; the two-loop recursion multiplies by the BFGS matrix, which is positive definite, so every L-BFGS direction points downhill and every accepted step lowers the objective; softmax facts; Adam's averages and first step | [README-mlp.md](README-mlp.md) |

Later files import earlier ones (so a change to a definition in `Ols`, `Enet`,
`Cart`, `Lda`, `Logreg`, `Boost` or `Krls` can break a later learner's
proofs; `lake build` shows it): `Enet` and `Ares` use `Ols`; `Logreg` uses
`Ols` and `Enet`; `Plda` uses `Lda` and `Enet`; `Ferns` uses `Lda`; `Frf` uses
`Cart`; `Boost` uses `Cart` and `Logreg`; `Bgam` uses `Ols`, `Logreg`, `Krls`
and `Boost`; `Bart` uses `Cart` and `Boost`; `Meep` uses `Ols` and `Enet`; `Svm` uses `Krls`
(its kernels and positive-semidefinite matrices); `Mlp` uses `Enet` (the logistic
functions) and is the only one that imports calculus from Mathlib.

## Using this when changing a learner

1. Before the change, check that everything is green:
   `cd dev/lean/core && lake build`, and from the package root
   `Rscript -e 'library(testthat); library(roadrunner); test_file("tests/testthat/test-lean-<name>.R")'`
   (reinstall the package first if C++ or R code changed).
2. **A change that must not alter results** (speed, memory, refactoring):
   change the code only. The `test-lean-<name>.R` file must still pass
   unchanged: the worked examples pin exact answers, and the R copies of the
   Lean definitions pin the behaviour on random data. If a check has to be
   loosened, the change did alter behaviour.
3. **A change that is meant to alter behaviour**: change the Lean definition
   and the script `golden/<name>.py` first, run the script
   (`python3 golden/<name>.py` rewrites `RR/<Dir>/Golden.lean` and
   `tests/testthat/data/lean-<name>-golden.R`), run `lake build` to see which
   theorems still hold for the new definition, repair or drop the ones that
   do not, and update the R copy of the definition in the test file and the
   learner's README. Only then change the code until the tests pass.
4. Never edit `Golden.lean` or the `lean-<name>-golden.R` data by hand, and
   never make a proof pass with `sorry`, `native_decide` or a new axiom.
   `#print axioms <theorem>` must list only `propext`, `Classical.choice` and
   `Quot.sound`.
5. Each README has a section on what is **not** proved (only tested) and
   what is out of scope; a change in those parts is covered by the tests at
   most. Checks marked `skip("known issue: ...")` in a test file document
   behaviour that disagrees with the specification or the documentation;
   when the code is fixed, remove the `skip`.

## Layout

* `RR/Prelude.lean`: the shared Mathlib imports.
* `RR/<Learner>.lean`, `RR/<Learner>/*.lean`: one learner each, in the
  namespace `RR.<Learner>`; `RR.lean` imports them all.
* `RR/<Learner>/Golden.lean`: worked examples with exact rational answers,
  written by `golden/<learner>.py` (Python standard library only), which also
  writes the same numbers to `tests/testthat/data/lean-<learner>-golden.R`.
* `README-<learner>.md`: what is defined, proved, only tested, and left out.

## Checking the proofs

```sh
cd dev/lean/core
lake build     # the first run compiles the needed part of Mathlib, which takes a while
```

The Lean toolchain is pinned in `lean-toolchain` and Mathlib in
`lake-manifest.json`. To regenerate a learner's examples:
`python3 golden/<learner>.py`.
