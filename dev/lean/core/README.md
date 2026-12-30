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

| Learner | Lean | What is covered | Tests |
|---|---|---|---|
| `ols()` | `RR/Ols/` | [README-ols.md](README-ols.md) | `tests/testthat/test-lean-ols.R` |
| `enet()`, `ridge()`, `lasso()` | `RR/Enet/` | [README-enet.md](README-enet.md) | `tests/testthat/test-lean-enet.R` |
| `logreg()` | `RR/Logreg/` | [README-logreg.md](README-logreg.md) | `tests/testthat/test-lean-logreg.R` |
| `lda()`, `qda()` | `RR/Lda/` | [README-lda.md](README-lda.md) | `tests/testthat/test-lean-lda.R` |
| `plda()` | `RR/Plda/` | [README-plda.md](README-plda.md) | `tests/testthat/test-lean-plda.R` |
| `krls()` | `RR/Krls/` | [README-krls.md](README-krls.md) | `tests/testthat/test-lean-krls.R` |
| `cart()` (and the general tree definitions) | `RR/Cart/` | [README-cart.md](README-cart.md) | `tests/testthat/test-lean-cart.R` |
| `ferns()` | `RR/Ferns/` | [README-ferns.md](README-ferns.md) | `tests/testthat/test-lean-ferns.R` |
| `frf()` (regression, classification and probability forests) | `RR/Frf/` | [README-frf.md](README-frf.md) | `tests/testthat/test-lean-frf.R` |
| `boosted_trees()` (the fit without random draws; target statistics) | `RR/Boost/` | [README-boost.md](README-boost.md) | `tests/testthat/test-lean-boost.R` |
| `bgam()` (B-spline basis, penalty, the boosting step for both families, degrees of freedom) | `RR/Bgam/` | [README-bgam.md](README-bgam.md) | `tests/testthat/test-lean-bgam.R` |
| `bart()` (leaf conjugacy, tree prior, the acceptance ratios of all moves for both proposals, the sigma draw, scaling) | `RR/Bart/` | [README-bart.md](README-bart.md) | `tests/testthat/test-lean-bart.R` |
| `ares()` (hinge terms, the forward step with its incremental least squares, the backward pass, GCV) | `RR/Ares/` | [README-ares.md](README-ares.md) | `tests/testthat/test-lean-ares.R` |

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
