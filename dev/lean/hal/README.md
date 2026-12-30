# HAL in Lean

A formal specification of the highly adaptive lasso (HAL) that `hal()` in this
package implements, written in [Lean 4](https://lean-lang.org) with Mathlib.
Lean checks every proof here; there is no `sorry`, no `native_decide` and no
added axiom (the proofs use only Lean's three standard ones).

Everything is stated over an arbitrary linearly ordered field, so it holds for
the real numbers, and the definitions can be run exactly on the rationals.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `HAL.basis order s u x` | basis function for predictor set `s` and knot `u`: product over `j ∈ s` of `1[u j ≤ x j]` (order 0) or `max (x j - u j) 0` (order 1) | `hal_design_cpp()` in `src/hal.cpp` |
| `HAL.design` | the basis matrix: a row per training point, a column per basis function | the matrix `hal()` gives to `enet()` |
| `HAL.obj N lam X y a β` | `1/(2N) Σ (y - a - Xβ)² + lam Σ |β|` | what `enet(alpha = 1, standardize = FALSE)` minimises for a numeric outcome |
| `HAL.IsHAL` | `(a, β)` minimises `obj` on the HAL design | the fit |
| `HAL.predict` | intercept plus the basis at a new point times `β` | `predict.hal()` |
| `HAL.soft` | the soft-threshold operator | the coordinate update in `enet()` |

## What is proved

| Theorem | Statement |
|---|---|
| `basis_zero_eq_ite`, `basis_one_eq_ite` | closed forms of the basis functions |
| `basis_nonneg`, `basis_mono`, `design_zero_mem` | basis values are non-negative, non-decreasing in each predictor, and 0 or 1 for order 0 |
| `basis_zero_const` | an order-0 basis function with its knot at or below all the data is the constant 1 (why it is dropped) |
| `design_zero_affine`, `basis_zero_strictMono` | order-0 HAL does not depend on the units of the predictors |
| `design_one_affine` | for order 1, rescaling predictors by `c j` multiplies a column by `∏ c j` (what `scale = TRUE` does) |
| `repr_one_dim`, `repr_one_dim_l1` | with one predictor, order-0 HAL can reproduce any values on the data, with coefficients equal to the jumps; the penalty is the total variation |
| `obj_diff`, `gap_bound` | exact difference of two objective values; the convexity inequality |
| `kkt_optimal`, `isHAL_of_kkt` | the KKT conditions are sufficient for a global optimum |
| `kkt_gap` | if the KKT conditions hold up to small errors, the objective is within an explicit bound of any other point |
| `soft_min` | the soft-threshold update is the exact minimiser in one coefficient |
| `cd_fixed_point_optimal`, `isHAL_of_cd_fixed_point` | a point that coordinate descent leaves unchanged is a global optimum |
| `merge_dup` | leaving out one of two identical columns does not change the minimum |
| `exA`, `exB`, `exC` (`Golden.lean`) | three small data sets: the design matrix, the optimal intercept and coefficients, and predictions at new points, all proved exactly |

## What is not proved, only tested

Lean does not read the C++ or R code, so nothing here is a proof about the
code itself. The link is made by `tests/testthat/test-hal.R`:

* `hal()` must reproduce the three worked examples (basis, coefficients,
  predictions) whose answers Lean proves.
* The C++ basis matrix must equal, entry for entry, a line-by-line R copy of
  `HAL.basis`, on random data with ties.
* On other data the three error terms of `kkt_gap` are computed at the fit
  and must be tiny, so by that theorem the fit is within a tiny distance of
  the exact optimum.
* The consequences of `merge_dup`, `design_zero_affine`, `design_one_affine`
  and `repr_one_dim` are checked numerically.

Also outside the proofs: floating-point rounding, the choice of knots
(quantiles of the data), cross-validation, the outcome types other than
numeric (the theorems are for squared error), and the statistical
properties of HAL (its rate of convergence).

## Checking the proofs

```sh
cd dev/lean/hal
lake update        # fetches Mathlib
lake build         # compiles Mathlib's needed part (about 20 minutes) and checks the proofs
```

`golden.py` regenerates `HAL/Golden.lean` and `tests/testthat/data/hal-golden.R`
with exact rational arithmetic.
