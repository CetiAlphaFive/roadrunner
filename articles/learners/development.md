# Development

roadrunner rewrites well-known methods to make them fast. This is how we
check that the answers are still right, and where those checks stop.

How the implementations are specified, verified against reference
software, and tested, and what this evidence does not cover.

**1,634**real datasets in our bug huntsreal datasets in the stress tests

**1,557**automatic testsunit tests (`test_that` blocks)

**3,316**facts proved and checked by computertheorems and lemmas checked
by Lean

**61**numbered tests that keep old bugs from coming backnumbered
regression test files

## We start from the best sources

Each method follows the paper that introduced it and the R package most
people already use for it. Every [learner’s
page](https://cetialphafive.github.io/roadrunner/articles/learners/overview.md)
lists those sources. The random forests build on code from `ranger` and
`grf`, two of the most used forest packages.

Each estimator follows its original publication and the conventions of
an established reference implementation, cited on its
[page](https://cetialphafive.github.io/roadrunner/articles/learners/overview.md).
Parts of the forest engine derive from `ranger` (Wright and Ziegler
2017) and `grf` (Athey, Tibshirani and Wager 2019).

## We compare answers with the usual packages

Where a method has one right answer, ours has to match the usual
package. Our tests check that:

Where the estimate is determined by the data and the settings, the test
suite requires numerical agreement with the reference. Tolerances are
those set in the linked test files.

| Learner | Checked against | What has to match |
|:---|:---|:---|
| [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md) | [`lm()`](https://rdrr.io/r/stats/lm.html) | [Same coefficients and standard errors](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-ols-basic.R) |
| [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md) | [`glm()`](https://rdrr.io/r/stats/glm.html) | [Same coefficients and probabilities](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-logreg-basic.R) |
| [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md), [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md) | `MASS` | [Same class probabilities](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-lda-parity.R) |
| [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md) | `rpart` | [Same tree](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-cart-rpart.R) |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | `glmnet` | [Same penalty chosen, same predictions](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-enet-parity.R) |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | `KRLS` | [Same fit and marginal effects](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-krls.R) |
| [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md) | `e1071` | [Same border and same classes](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-svm.R) |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | `mboost` | [Same steps and same fit, with matching settings](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-bug-051-bgam-weighted-df.R) |
| [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md) | `penalizedLDA` | [Same discriminant directions](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-plda-parity.R) |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md) | `rFerns` | [Same scores, once both use the same random draws](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-ferns-parity.R) |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | `CatBoost` | [Same predictions, with the random parts off](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-boosted-trees.R) |

| Learner | Checked against | Required agreement (relative or absolute) |
|:---|:---|:---|
| [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md) | [`lm()`](https://rdrr.io/r/stats/lm.html) | [Coefficients, fitted values, covariance: 1.5e-8](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-ols-basic.R) |
| [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md) | [`glm()`](https://rdrr.io/r/stats/glm.html) | [Coefficients: 1e-7; fitted values: 1e-8](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-logreg-basic.R) |
| [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md), [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md) | `MASS` | [Posterior probabilities (LDA): 1e-10](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-lda-parity.R) |
| [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md) | `rpart` | [Identical splits and node counts; probabilities: 1e-12](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-cart-rpart.R) |
| [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md) | `glmnet` | [Same selected \lambda; predicted probabilities: 1e-6](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-enet-parity.R) |
| [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md) | `KRLS` | [Fit at given \sigma, \lambda: 1e-9; marginal effects: 1e-8](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-krls.R) |
| [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md) | `e1071` | [Two classes: decision values 1e-4, same support vectors and classes](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-svm.R) |
| [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md) | `mboost` | [Identical selection path, linear predictor 1e-6, under `mboost`’s trace(S) definition of df](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-bug-051-bgam-weighted-df.R) |
| [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md) | `penalizedLDA` | [Discriminant vectors: 1e-4 (first), 1e-3 (two vectors)](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-plda-parity.R) |
| [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md) | `rFerns` | [Scores given the same partition and bag: 1e-12](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-ferns-parity.R) |
| [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md) | `CatBoost` | [Predictions without random parts: 1e-5](https://github.com/CetiAlphaFive/roadrunner/blob/main/tests/testthat/test-boosted-trees.R) |

[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
and
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
can’t match digit for digit, because they make random draws or small
choices of their own. For those, and for most of the others too, we
compare errors on real data. Over 26,792 comparisons, roadrunner’s error
was lower by more than 5% in 16%, higher by more than 5% in 8%, and
about the same in the rest. Each learner’s page shows every dataset,
including the ones we lose.

[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
[`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md),
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
and
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
differ from `earth`, `ranger`, `dbarts` and `nnet` by random streams,
search rules or starting weights, so they are compared by predictive
error. Over 26,792 learner and dataset pairs (16 learners),
out-of-sample error was lower than the reference’s by more than 5% in
16%, higher by more than 5% in 8%, and within 5% otherwise. These
results are for version 0.0.0.9101
([`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
and
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md):
0.0.0.9115), after faults found on the same datasets had been fixed, so
they are not an independent evaluation. Each learner’s page plots every
pair.

## We prove the maths

[Lean](https://lean-lang.org) is a language for writing proofs that a
computer checks line by line. For every learner we wrote down exactly
what it should compute, and proved the facts the code relies on. For
instance, we proved how to recognise the best possible lasso fit, and
the tests check that ours is one.

Lean checks the maths, not our C++ code. So the tests tie the two
together: the code has to reproduce worked examples whose answers Lean
has proved.

It pays off. Writing the proofs turned up about a dozen real faults,
such as
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
giving a confident answer when no answer exists. All were fixed, or
explained in the help page.

Every learner has a specification in Lean 4 with Mathlib: definitions of
the estimand or algorithm, and machine-checked theorems on the
properties the code uses. Examples are necessity and sufficiency of the
Karush–Kuhn–Tucker conditions for
[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
global optimality of (K + \lambda I)^{-1}y for
[`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md),
and the Metropolis–Hastings acceptance ratios for
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md).
No proof is left open (`sorry`) and no axiom is added.

The proofs concern the specification, not the C++ source, floating-point
rounding or statistical performance. The link to the code is empirical:
tests require it to reproduce worked examples with proved exact answers,
to agree with R transcriptions of the Lean definitions, and to satisfy
the proved properties at the fit. The README files of
[`dev/lean/core`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean/core)
and
[`dev/lean/hal`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/lean/hal)
state for each learner what is proved, what is only tested, and what is
left out.

Writing the specifications exposed about a dozen faults, among them
undetected quasi-separation in
[`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
and stacking weights in
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
that depended on the units of the response. They are listed in the
[changelog](https://cetialphafive.github.io/roadrunner/news/index.md)
under 0.0.0.9107 and 0.0.0.9108.

## We go hunting for bugs

Textbook examples are tidy. Real data has gaps, odd codes, rare
categories and columns that never change. So we ran the learners on
1,634 real datasets, taken from hundreds of R packages, and followed up
the failures and the clear losses to the usual package.

- We shuffled the rows and changed the units. The answer should stay the
  same. In
  [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  it didn’t always, and that is now fixed.
- We found that
  [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  never quite learned a plain straight line. Fixed too.
- Fixed bugs get a test of their own, so they can’t quietly return.

Round one used 56 datasets, one from each of 56 fields
([results](https://cetialphafive.github.io/roadrunner/articles/learners/fields.md));
round two used 1,578 others from 292 CRAN packages. Half of round two
compared each fitter with its reference; the other half tested
invariances, such as row order and units of measurement. Every dataset
with a clear loss was repeated on five new splits and the cause of
persistent gaps traced.

Faults found this way include row-order dependence in
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md),
a
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
difference penalty that shrank linear effects, and an incorrect gradient
in binomial
[`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md).
The
[changelog](https://cetialphafive.github.io/roadrunner/news/index.md)
lists them under 0.0.0.9100 and 0.0.0.9101, and the
[`test-bug-*`](https://github.com/CetiAlphaFive/roadrunner/tree/main/tests/testthat)
files hold the regression tests.

## We test the hard cases

Some checks are too slow to run on every change, so they [run every
week](https://github.com/CetiAlphaFive/roadrunner/actions/workflows/trust.yaml),
and whenever the C++ code or the proofs change.

- **Official answers.** The US standards institute, NIST, publishes
  datasets made to trip up regression software, with certified answers.
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  matches them on 10 of the 11. It refuses the last one, which is too
  delicate for ordinary computer arithmetic, rather than return wrong
  digits.
- **Honest uncertainty.** We invented data where we know the truth and
  asked
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  for 90% ranges, in 18 setups with 2,000 datasets each. The ranges held
  the truth 88% to 92% of the time.
- **Awkward data.** New random datasets every week, with ties, gaps,
  constant columns and more columns than rows.
- **Memory.** The tests also run with tools that watch the C++ code for
  reading or writing where it shouldn’t.
- **Proofs.** Lean checks every proof again from the start.

These run
[weekly](https://github.com/CetiAlphaFive/roadrunner/actions/workflows/trust.yaml),
and on pull requests that touch the C++ code, the proofs or the checks.
[`dev/trust`](https://github.com/CetiAlphaFive/roadrunner/tree/main/dev/trust)
holds the scripts and states what each check does not show.

- **Certified values.**
  [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  reproduces the certified coefficients of 10 of the 11
  linear-regression sets in NIST’s [Statistical Reference
  Datasets](https://www.itl.nist.gov/div898/strd/) to at least 5 to 13
  digits, depending on the set. It rejects the eleventh, Filip, as
  rank-deficient in double precision. Part of the ordinary tests.
- **Simulation-based calibration** (Talts et al. 2018) of
  [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  in 18 designs with 2,000 simulated datasets each: 90% posterior
  intervals covered the truth in 88% to 92% of cases, and a deliberately
  wrong prior was detected. This concerns small problems and long
  chains, not mixing on large data.
- **Randomised tests** of 15 fitters on ties, constant columns, missing
  values and p \> n, checking invariants such as identical fits for any
  number of threads.
- **Sanitizers.** The test suite and the randomised tests run on a build
  with GCC’s address and undefined-behaviour sanitizers.
- **Proofs.** The Lean projects are rebuilt and every theorem is traced
  to Lean’s three standard axioms.
- **Slow tests**, and comparisons with `penalizedLDA` and `sandwich`.

## Every change is checked

- Each change runs the tests on Windows, macOS and Linux before it goes
  in. You can [see the
  results](https://github.com/CetiAlphaFive/roadrunner/actions).
- Set a seed and you get the same answer on one processor core or
  sixteen. The tests check this too.
- Changes meant only for speed are compared with the version before. The
  answers have to stay the same, rounding aside.

- `R CMD check` runs on every pull request on Windows, macOS and Ubuntu,
  with the release, development and previous versions of R on Ubuntu
  ([runs](https://github.com/CetiAlphaFive/roadrunner/actions)).
  [Coverage](https://app.codecov.io/gh/CetiAlphaFive/roadrunner) is
  measured on every change.
- Seeded fits are bit-for-bit identical for any number of threads;
  dedicated tests enforce this. With Intel’s MKL as the matrix library,
  this also needs `MKL_CBWR=COMPATIBLE`.
- Slow simulation tests, comparisons with `penalizedLDA` and `sandwich`,
  and the Lean proofs are not run on every change, but weekly.

## What we can’t promise

roadrunner is young and still experimental, and no amount of testing
proves that software has no bugs. If a result matters, fit it with the
usual package as well. They should tell the same story, and if they
don’t, we want to know.

The package is experimental and its defaults may still change. Agreement
is tested on selected problems, not proved for all inputs, and the
reference implementations can themselves be wrong. For consequential
results, replicate with the reference package.

Found something odd? [Open an
issue](https://github.com/CetiAlphaFive/roadrunner/issues) with a small
example.

## Check it yourself

``` r

library(roadrunner)
ours   <- ols(mpg ~ wt + hp, data = mtcars)
theirs <- lm(mpg ~ wt + hp, data = mtcars)
all.equal(coef(ours), coef(theirs))
#> [1] TRUE

one  <- frf(Species ~ ., data = iris, seed = 1, num.threads = 1)
four <- frf(Species ~ ., data = iris, seed = 1, num.threads = 4)
identical(one$predictions, four$predictions)
#> [1] TRUE
```

The full set of tests is in
[`tests/testthat`](https://github.com/CetiAlphaFive/roadrunner/tree/main/tests/testthat).

The full suite is in
[`tests/testthat`](https://github.com/CetiAlphaFive/roadrunner/tree/main/tests/testthat);
set `ARES_FULL_TESTS=1` to include the slow tests.

## Sources

- Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
  forests. *Annals of Statistics*, 47(2), 1148–1178.
  [doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)
- Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of
  random forests for high dimensional data in C++ and R. *Journal of
  Statistical Software*, 77(1), 1–17.
  [doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)
- Talts, S., Betancourt, M., Simpson, D., Vehtari, A. and Gelman, A.
  (2018). Validating Bayesian inference algorithms with simulation-based
  calibration. [arXiv:1804.06788](https://arxiv.org/abs/1804.06788)
- Lean and its mathematical library:
  [lean-lang.org](https://lean-lang.org),
  [Mathlib](https://leanprover-community.github.io)
