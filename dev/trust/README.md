# Checks that back up the answers

`tests/testthat` runs on every change. The checks here are slower, or ask a
different question, and run every Monday, by hand, and on pull requests that
touch the C++ code, the proofs or the checks (workflow
[`trust`](../../.github/workflows/trust.yaml)).

| Question | Check | Run it |
|---|---|---|
| Are the numbers right where an official answer exists? | `ols()` against the certified values of the linear-regression sets of NIST's [Statistical Reference Datasets](https://www.itl.nist.gov/div898/strd/). Part of the ordinary tests: `tests/testthat/test-nist-strd.R` | `Rscript dev/trust/nist_download.R` fetches the data again |
| Are the intervals of `bart()` as sure as they should be? | Simulation-based calibration (Talts et al. 2018, [arXiv:1804.06788](https://arxiv.org/abs/1804.06788)): draw a forest from the prior, simulate data from it, fit, and see where the truth falls among the posterior draws. 18 designs cover both families, both proposals, native factors and learned missing values. A fit with a wrong prior is included and must be caught | `Rscript dev/trust/bart_sbc.R 2000 4` |
| Does awkward data break a learner? | Random small data sets (ties, constant columns, more columns than rows, missing values, odd units) with rules that must hold whatever the data are: same fit for any number of threads, same prediction whatever other rows are asked for, finite values, probabilities that add to one | `Rscript dev/trust/fuzz.R 60` |
| Does the C++ code ever touch memory it should not? | The whole test suite and the random data on a build with GCC's address and undefined-behaviour sanitizers, with bounds checks in the C++ library on | see below |
| Do the proofs still hold? | The Lean proofs are rebuilt, every theorem is followed down to the axioms it rests on, and the worked examples are generated again and compared with the committed ones | `lake env lean --run ../check_axioms.lean RR` in `dev/lean/core` after `lake build` |
| Do the slow tests and the rarer comparisons pass? | The whole test suite with `ARES_FULL_TESTS=1` and every reference package, `penalizedLDA` and `sandwich` included | `ARES_FULL_TESTS=1 dev/trust/run_tests.sh` |

The random data differ from week to week. A failure prints its seed, and
`Rscript dev/trust/fuzz.R 0 <seed> <learner>` runs that data set again.

## Memory checks by hand

```sh
mkdir /tmp/san
R_MAKEVARS_USER=$PWD/dev/trust/sanitizers.mk R CMD INSTALL --no-test-load --no-byte-compile -l /tmp/san .
R_LIBS=/tmp/san dev/trust/run_tests.sh 4 . --sanitized
```

Delete `src/*.o` before and after: objects of the two builds do not mix.

## What these do not show

* Calibration shows that the sampler draws from the posterior of the stated
  model on small problems with long chains. It says nothing about how well
  default-length chains mix on large data, or whether the model suits the data.
* A sanitizer sees only the code paths that run. Races between threads are not
  checked by a tool, only through the rule that thread counts never change a fit.
* NIST has no certified sets for the other learners; those are compared with
  reference packages and with the worked examples proved in Lean.
