# `ares()` in Lean

A formal specification of the MARS fit that `ares()` computes (Friedman 1991,
as implemented in `src/ares.cpp`), in `RR/Ares/` (namespace `RR.Ares`).
Everything is stated over an arbitrary linearly ordered field, so it holds for
the real numbers and the definitions can be run exactly on the rationals.

The forward and backward pass are specified as the code runs them with every
candidate rescored at every step (`fast.k = 0`); the default `fast.k = 20`
gives the same fit whenever a step has at most 20 candidates (parent,
predictor) that were not just created. Tolerances of the code ("this column is
in the span of the model") are exact tests here.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `hingeP x t`, `hingeM x t` | `max 0 (x - t)`, `max 0 (t - x)` | `hinge()` in `src/ares.cpp` |
| `Factor`, `Term`, `Term.eval`, `Term.degree` | a term has one factor per predictor: none, either hinge, or the predictor itself; its value is the product | rows of `$dirs` (0, 1, -1, 2) and `$cuts`; `build_term_column`, `mars_basis_cpp` |
| `ip w u v` | weighted inner product `Σ w u v` | every dot product of the engine (which multiplies columns by `√w` instead) |
| `proj`, `perp w Q c`, `rss w Q y` | projection on orthogonal columns `Q`, what is left of `c`, squared length of what is left of `y` | `Q1`, `resid`, `rss` in `mars_fit_cpp` (the code keeps `Q` normalised) |
| `push w Q c` | append the part of `c` orthogonal to `Q` unless `c` is in the span | `qr_append_col` |
| `gain`, `gain1` | drop in RSS from adding one column, `(c⊥·r)² / (c⊥·c⊥)` | `single_col_gain` |
| `perpIp`, `gs2`, `scanGain`, `pairGain` | the pair score from five numbers, as the knot scan forms it | `KnotScanner::run` (`cp_perp_norm2`, …, `red_p + red_m`) |
| `knotLoop`, `knotPos`, `knots`, `eligVals` | candidate knots of a (parent, predictor): `endspan`, `minspan`, distinct values, largest value only if alone | the knot loop of `KnotScanner::run` |
| `Cand`, `better`, `firstBest` | scored candidate, the preference (larger drop, lower predictor, smaller knot, earlier parent), first best of a list | `Candidate`, `better()`, the reduction loops |
| `useLinear` | the `auto.linpreds` rule | `use_linear` in `mars_fit_cpp` |
| `State`, `State.init`, `State.append`, `emit`, `cands`, `step`, `forward`, `forwardFit`, `nkCap`, `rssStart` | the forward pass | the forward loop of `mars_fit_cpp` |
| `State.Valid` | `Q` orthogonal, spans the terms' columns, `r` is the residual of `y` | the invariant the code maintains |
| `effParams`, `gcvDen`, `gcvVal`, `gcv`, `defaultPenalty` | `C = m + penalty (m - 1) / 2`, `GCV = RSS / (n (1 - C/n)²)`, infinite when `1 - C/n ≤ 0` | `compute_gcv`, `$gcv`, `$gcv.per.subset` |
| `delInc`, `delIncs`, `argminFirst`, `backChoice` | increase in RSS from deleting a term, `β j² / A j j`; the first smallest; the term removed | the backward loop (`qr_downdate_col` trials) |
| `gcvCap`, `optLt`, `pickSize` | the size returned: smallest GCV within `nprune`, the larger model on a tie | `best_size` in `mars_fit_cpp` |
| `design`, `designF`, `dropCol` | design matrix of a list of terms; without one column | `$bx` |

The fitted values and predictions are `RR.Ols.fit` on `designF` at the
training or new rows with the coefficients of the returned size.

## What is proved

Hinges and terms (`Hinge.lean`)

| Theorem | Statement |
|---|---|
| `hingeP_sub_hingeM`, `hingeP_add_hingeM`, `hingeP_mul_hingeM` | `h+ - h- = x - t`, `h+ + h- = |x - t|`, `h+ h- = 0` |
| `affine_eq_hinges`, `Term.eval_lin` | a pair with the constant (or the parent) reproduces every straight line |
| `hingeP_of_ge`, `hingeM_of_le`, `hingeP_mono`, `hingeP_lipschitz` | linear beyond the knot (also outside the data), monotone, continuous |
| `hingeP_knot_ge`, `hingeP_knot_mid`, `hingeP_knot_le` | how a hinge changes when its knot moves |
| `hingeP_affine`, `hingeP_affine_neg`, `Term.eval_rescale` | positive rescaling scales a hinge; a negative scale swaps the pair |
| `Term.eval_update`, `Term.degree_update`, `Term.eval_pair_mul`, `Term.eval_nonneg` | a child column is the parent column times the factor; degree goes up by one; the two children are never both non-zero |
| `sum_mul_hingeP`, `sum_mul_hingeM`, `sum_mul_hingeP_sq`, `sum_mul_hingeM_sq`, `sum_high` | the running-sum identities of the knot scan; rows equal to the knot may be on either side |

Incremental least squares (`Project.lean`), for orthogonal `Q`

| Theorem | Statement |
|---|---|
| `rss_le`, `rss_mono`, `rss_congr`, `perp_congr` | `rss w Q y` is the least squared distance from `y` to the span; it depends only on the span and cannot increase when the span grows |
| `normal_of_perp`, `exists_isOLS` | it is the weighted RSS of the least-squares fit (`RR.Ols.IsOLS`) on any design with the same span |
| `orth_push`, `span_push`, `perp_push_resid`, `rss_push`, `rss_push_le` | appending a column keeps `Q` orthogonal, adds the column to the span, updates the residual as the code does and lowers RSS by exactly `gain` |
| `ip_perp_perp`, `ip_perp_orth`, `gain1_eq`, `scanGain_eq` | the numbers of the knot scan (`‖c‖² - Σ(q·c)²`, …) are inner products of orthogonalised columns; `single_col_gain` and the pair score are correct |
| `pairGain_eq_rss`, `pairGain_comm`, `gain_le_pairGain` | the pair score is the drop in RSS from adding both columns; the order of the two does not matter; a linear term never beats the pair |
| `gs_orth`, `gs_span` | Gram-Schmidt on any list of columns, dependent ones included |

Forward pass (`Forward.lean`)

| Theorem | Statement |
|---|---|
| `firstBest_mem`, `firstBest_best`, `firstBest_first` | the selection returns a candidate nothing beats, the first among equals |
| `better_trans`, `not_better_trans`, `not_better_red` | the preference is a strict total order; the chosen candidate has the largest drop |
| `knots_subset` | every candidate knot is a data value |
| `init_valid`, `append_valid`, `step_valid`, `forward_valid`, `forwardFit_valid` | every state of the forward pass is `Valid` |
| `State.Valid.exists_isOLS` | hence the residual it tracks is that of the least-squares fit on the current terms, and its RSS the minimum |
| `State.Valid.scanGain_eq_rss` | hence every candidate's score is the true drop in that minimum |
| `append_rss_le` | adding a term never raises RSS |

Backward pass and GCV (`Backward.lean`)

| Theorem | Statement |
|---|---|
| `del_rss`, `del_rss_dropCol` | with `A = (X'WX)⁻¹`, the best fit without column `j` has RSS larger by exactly `β j² / A j j`, with coefficients `β - (β j / A j j) A e_j` |
| `inv_diag_pos`, `delInc_nonneg` | `A j j > 0`; removing a term never lowers RSS |
| `argminFirst_le` | the term removed has the smallest increase |
| `gcvVal_mono_rss`, `gcvVal_lt_iff`, `gcvVal_drop_lt`, `gcvDen_lt` | GCV orders models of one size by RSS; comparison without division; a term whose removal costs nothing is worth removing |
| `pickSize_spec` | the returned size has the smallest GCV among sizes within the cap and is the first such size visited (the largest) |

Invariances (`Invariance.lean`)

| Theorem | Statement |
|---|---|
| `perp_add_span`, `gain_smul_resid`, `scanGain_smul_resid`, `better_red_scale`, `useLinear_scale`, `gcv_smul`, `optLt_map_mul`, `delInc_smul` | `y ↦ a y + b`: same residual direction, all scores times `a²`, same choices |
| `sortAsc_map`, `knotPos_map`, `knots_map`, `gain_smul_col` | `x ↦ a x + b`, `a > 0`: the knots move along, scores stay |
| `ip_smul_weight`, `proj_smul_weight`, `gain_smul_weight`, `ip_rowEquiv`, `ip_sqrt` | scale of the weights, order of the rows, the `√w` route |

Worked examples (`Golden.lean`, generated by `golden/ares.py`)

| Example | Data |
|---|---|
| `exA` | 10 rows, one predictor, additive, `auto.linpreds` off; later steps add one hinge because the mirror hinge is in the span |
| `exB` | 12 rows, two predictors with ties, weights, `degree = 2`, penalty 3; two linear terms, one the product of both predictors |
| `exC` | 11 rows, a numeric and a 0/1 predictor, `minspan = endspan = 2`, `nprune = 3`; stops on `thresh` |

For each: every forward step (all scored candidates, the one chosen, the new
state: `cands_k`, `best_k`, `step_k`), the whole forward pass (`forward`,
`valid`), every backward size (`inv_m`, `normal_m`, `rss_m`, `gcv_m`, `incs_m`,
`choice_m`, `drop_m`, `rss_step_m`), the size returned (`pick`), optimality of
its coefficients (`isOLS`) and predictions at new points (`pred_eq`).

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-ares.R`:

* `ares()` must reproduce the three worked examples (terms, knots, selected
  terms, coefficients, RSS and GCV of every size, predictions), with
  `fast.k = 0` and with the default.
* Line-by-line R copies of the definitions must give the same fit as the
  engine on random data with tied predictor values, 0/1 predictors, weights,
  `degree` 1 to 3 and all the controls, and reproduce the examples step by
  step (every candidate's score). The copies replace `= 0` by the code's
  tolerances and "equal scores" by "equal to nine digits".
* The automatic `minspan` and `endspan` (formulas with logarithms) are copied
  in R and compared with `$minspan`, `$endspan`.
* Numerical checks of the theorems: the hinge and running-sum identities, the
  state invariant, scores against real refits, the deletion shortcut against
  refits, the normal equations at the fit, the GCV facts and the size rule
  (also under `nprune`), the knot rules, the invariances, predictions.
* For `family = "binomial"` the test checks only what is specified: the terms
  are those of the gaussian fit on the 0/1 response, and the coefficients are
  those of `glm.fit` on the selected basis (the minimiser studied in
  `RR/Logreg`). Nothing new is proved for the GLM families.
* That `forward` and the backward rules, strung together, are what
  `mars_fit_cpp` does: the backward pass is given in Lean as its rules
  (`backChoice`, `pickSize`), not as one function.

Two checks are skipped as known issues (see the test file):

* Exact ties. Scores that are equal in exact arithmetic (for example the same
  predictor in two units) are compared in floating point, so rounding, not
  the rule of `better`, decides.
* Shifts. With `auto.linpreds` and `degree ≥ 2` the fit can depend on the
  origin of a predictor: a linear term is the predictor measured from 0, and
  as a parent its column and its non-zero rows change under a shift.

## Out of scope

* Floating-point rounding; the tolerances (`1e-10` of a column's squared
  length for "in the span", the absolute floors of the knot scan); the guard
  against a blown-up RSS; the `Units` rescaling of columns in extreme units.
* The Fast-MARS cache (`fast.k`, `fast.beta`) when it skips candidates.
* How the code gets the numbers: Householder QR, Givens downdates and the
  periodic refresh in the backward pass, AVX2, threads. In exact arithmetic
  they give the quantities specified here.
* The rank check after the fit (`.ares_drop_dependent`, pivoted QR at `1e-7`):
  it never acts in exact arithmetic because dependent columns are not
  appended; dropping aliased columns is covered by `RR.Ols.isOLS_extend`.
* `pmethod = "cv"`, bagging, variance models, tuning, factor encoding,
  missing values, the formula interface, the GLM fits themselves.
* Things that are not invariances and are not claimed: mirroring a predictor
  (the knots are chosen walking upwards and ties go to the smaller knot), and
  replacing repeated rows by weights (`endspan`, `minspan` and the `n` of GCV
  count rows).

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/ares.py     # regenerates RR/Ares/Golden.lean and tests/testthat/data/lean-ares-golden.R
```
