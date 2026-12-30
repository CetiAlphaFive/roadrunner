# `ares()` in Lean

A formal specification of the MARS fit that `ares()` computes (Friedman 1991,
as implemented in `src/ares.cpp`), in `RR/Ares/` (namespace `RR.Ares`).
Everything is stated over an arbitrary linearly ordered field, so it holds for
the real numbers and the definitions can be run exactly on the rationals.

The forward and backward pass are specified as the code runs them with every
candidate rescored at every step (`fast.k = 0`); the default `fast.k = 20`
gives the same fit whenever a step has at most 20 candidates (parent,
predictor) that were not just created. Tolerances of the code ("this column is
in the span of the model") are exact tests here. The tie bands of the candidate
choice are part of the specification (`knotTol`, `tieTol` of `Params`; the code
uses `1e-9` and `1e-6`), and so is the tolerance below which a sum of squares
counts as zero (`exactTol`, `1e-14` of the total sum of squares about the
mean): it decides when a response is fitted exactly.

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
| `Cand`, `better`, `firstBest` | scored candidate, the exact preference (larger drop, lower predictor, smaller knot, earlier parent), first best of a list | `Candidate`; the rule the code follows when no scores are close |
| `tieFloor`, `maxRed`, `prefer`, `bandBest` | the rule with a tie band: among the candidates whose score is at least `M - tol |M|`, `M` the largest score, the one with the lower predictor, then the smaller knot, then the earlier parent | `tie_floor`, `preferred()`, the end of `KnotScanner::run` and the reduction loop of `mars_fit_cpp` |
| `pairGroups`, `cands`, `pairWinners`, `choose` | the candidates of a step by (parent, predictor); all of them; the first stage (per pair, band `knotTol`: the smallest knot within the band); the choice of the step (among the winners, band `tieTol`) | `KnotScanner::run` (`kKnotTieTol`), the reduction loop (`kTieTol`) |
| `Cand.rssAfter` | the residual sum of squares after adding the two columns of a candidate | |
| `useLinear` | the `auto.linpreds` rule | `use_linear` in `mars_fit_cpp` |
| `State`, `State.init`, `State.append`, `emit`, `cands`, `stepRaw`, `step`, `forward`, `forwardFit`, `nkCap`, `rssStart` | the forward pass. `step` stops when the residual sum of squares is at most `exactTol` times the starting one (the response is fitted exactly) or the chosen candidate lowers it by at most that much; otherwise it is `stepRaw`, the step with the test "score not positive" | the forward loop of `mars_fit_cpp` (`kExactTol`, `exact_floor`) |
| `State.Valid` | `Q` orthogonal, spans the terms' columns, `r` is the residual of `y` | the invariant the code maintains |
| `effParams`, `gcvDen`, `gcvVal`, `gcv`, `defaultPenalty` | `C = m + penalty (m - 1) / 2`, `GCV = RSS / (n (1 - C/n)²)`, infinite when `1 - C/n ≤ 0` | `compute_gcv`, `$gcv`, `$gcv.per.subset` |
| `delInc`, `delIncs`, `argminFirst`, `backChoice` | increase in RSS from deleting a term, `β j² / A j j`; the first smallest; the term removed | the backward loop (`qr_downdate_col` trials) |
| `gcvCap`, `optLt`, `pickSize` | the size by GCV: smallest GCV within `nprune`, the larger model on a tie | `best_size` in the backward loop of `mars_fit_cpp` |
| `isExact`, `pickSizeTol` | the size returned: if sizes within `nprune` with a finite GCV have a residual sum of squares of at most the tolerance (`exactTol` times that of the intercept alone), the smallest of them; otherwise `pickSize` | `exact_fit_size` and its use after the backward loop |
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
| `bandBest_isSome`, `bandBest_mem`, `bandBest_floor`, `bandBest_pref` | the rule with a band is well defined: a non-empty list has a choice, it is in the list, its score is within the band of the largest, and no candidate in the band is preferred to it |
| `bandBest_eq_some_iff`, `bandBest_perm`, `maxRed_perm` | these properties determine the choice, so it does not depend on the order in which candidates are scored (threads) |
| `bandBest_eq_firstBest`, `separated_zero`, `firstBest_better_eq` | when scores are equal or further apart than the band (`Separated`), in particular with band 0, it is the exact rule |
| `firstBest_flatten`, `twoStage_eq_flat`, `choose_eq_firstBest`, `choose_eq_firstBest_zero` | choosing per (parent, predictor) and then among the winners is the exact rule on all candidates, under the same condition at both stages |
| `twoStage_red`, `cands_red_eq_rss`, `chosen_rss` | what the bands cost: the chosen pair lowers the residual sum of squares by at least `(1 - tieTol)(1 - knotTol)` times the drop of any candidate of the step |
| `better_trans`, `not_better_trans`, `not_better_red` | the preference is a strict total order; the chosen candidate has the largest drop |
| `knots_subset` | every candidate knot is a data value |
| `init_valid`, `append_valid`, `step_valid`, `forward_valid`, `forwardFit_valid` | every state of the forward pass is `Valid` |
| `State.Valid.exists_isOLS` | hence the residual it tracks is that of the least-squares fit on the current terms, and its RSS the minimum |
| `State.Valid.scanGain_eq_rss` | hence every candidate's score is the true drop in that minimum |
| `append_rss_le` | adding a term never raises RSS |
| `step_exact`, `step_no_gain` | a response fitted exactly (RSS within the tolerance) gets no further term; a candidate whose score is within the tolerance of zero is not added |
| `step_some` | every step taken is a step of `stepRaw`, from an RSS above the tolerance, with a score above it |
| `step_eq_stepRaw` | where the RSS is above the tolerance and the chosen score is not in `(0, tol]`, `step` is `stepRaw`: nothing changes for a response that is not fitted exactly |
| `stepRaw_of_rss_zero`, `step_eq_stepRaw_zero` | in exact arithmetic an RSS of zero makes every score zero, so `stepRaw` stops by itself and with `exactTol = 0` the two are the same function: the tolerance is for floating point only |

Backward pass and GCV (`Backward.lean`)

| Theorem | Statement |
|---|---|
| `del_rss`, `del_rss_dropCol` | with `A = (X'WX)⁻¹`, the best fit without column `j` has RSS larger by exactly `β j² / A j j`, with coefficients `β - (β j / A j j) A e_j` |
| `inv_diag_pos`, `delInc_nonneg` | `A j j > 0`; removing a term never lowers RSS |
| `argminFirst_le` | the term removed has the smallest increase |
| `gcvVal_mono_rss`, `gcvVal_lt_iff`, `gcvVal_drop_lt`, `gcvDen_lt` | GCV orders models of one size by RSS; comparison without division; a term whose removal costs nothing is worth removing |
| `pickSize_spec` | the size by GCV has the smallest GCV among sizes within the cap and is the first such size visited (the largest) |
| `pickSizeTol_exact`, `pickSizeTol_exists` | if some listed size is fitted exactly, the size returned is one: listed, within the cap, GCV finite, RSS at most the tolerance, and no size listed after it (no smaller one) is fitted exactly |
| `pickSizeTol_rss_le`, `pickSizeTol_gcv_le` | its RSS exceeds that of no other size by more than the tolerance, and its GCV that of no other size by more than `tol / (n (1 - C/n)²)` |
| `pickSizeTol_eq_pickSize`, `pickSizeTol_neg` | when no size within the cap with a finite GCV has an RSS within the tolerance (always, for a negative tolerance), the size returned is `pickSize`'s |

Invariances (`Invariance.lean`)

| Theorem | Statement |
|---|---|
| `perp_add_span`, `gain_smul_resid`, `scanGain_smul_resid`, `better_red_scale`, `useLinear_scale`, `gcv_smul`, `optLt_map_mul`, `delInc_smul` | `y ↦ a y + b`: same residual direction, all scores times `a²`, same choices |
| `sortAsc_map`, `knotPos_map`, `knots_map`, `gain_smul_col` | `x ↦ a x + b`, `a > 0`: the knots move along, scores stay |
| `band_scale`, `tieFloor_mul` | the tie band is relative: a common factor on the scores changes nothing |
| `Term.eval_lin_shift`, `Term.eval_update_unused` | a shift of a predictor changes its linear term under a parent that does not use it by a multiple of the parent: same span (so `degree = 1` fits do not depend on the origin) |
| `Term.eval_lin_parent_shift`, `lin_zero_rows_shift` | as a parent the linear term is not equivariant: its child changes by a multiple of a term that need not be in the model, and the rows where it is zero are other rows |
| `shift_changes_fit`, `shift_changes_size` (`Golden.lean`) | proved by example: with `auto.linpreds` and `degree = 2`, shifting the predictors changes the residual sum of squares of the forward pass and the size returned |
| `ip_smul_weight`, `proj_smul_weight`, `gain_smul_weight`, `ip_rowEquiv`, `ip_sqrt` | scale of the weights, order of the rows, the `√w` route |

Worked examples (`Golden.lean`, generated by `golden/ares.py`)

| Example | Data |
|---|---|
| `exA` | 10 rows, one predictor, additive, `auto.linpreds` off; later steps add one hinge because the mirror hinge is in the span |
| `exB` | 12 rows, two predictors with ties, weights, `degree = 2`, penalty 3; two linear terms, one the product of both predictors |
| `exC` | 11 rows, a numeric and a 0/1 predictor, `minspan = endspan = 2`, `nprune = 3`; stops on `thresh` |
| `exD` | 12 rows, three predictors, the second is the first in other units: exact ties between candidates, decided by the rule; the copy never enters |
| `exE`, `exF` | 10 rows, `degree = 2`, `auto.linpreds`; `exF` is `exE` with the predictors shifted by (2, 1): a linear term is the parent of a hinge pair, and the two fits differ |
| `exG` | 12 rows, two predictors, the response is `2 + 3 max(0, x - 5)` plus one millionth in one row, which stands for rounding error (in exact arithmetic an exact fit has RSS 0 and both rules agree). After one step the RSS is `5.0e-13`, a `1e-15` of the starting one: the pass stops (`step_2`, `exact_2`), while `stepRaw` adds a term that lowers it by `5.0e-13` (`raw_2`). Sizes 3 and 2 are both fitted exactly; size 2 is returned (`pick`), while the GCV rule returns size 3 with the mirror hinge (`pick_raw`) |

For each: every forward step (all scored candidates, the one chosen, the new
state: `cands_k`, `best_k` (by `choose`, with the code's bands), `step_k` (by `step`, with the code's `exactTol`)), the whole forward pass (`forward`,
`valid`), every backward size (`inv_m`, `normal_m`, `rss_m`, `gcv_m`, `incs_m`,
`choice_m`, `drop_m`, `rss_step_m`), the size returned (`pick`, by `pickSizeTol`), optimality of
its coefficients (`isOLS`) and predictions at new points (`pred_eq`).

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-ares.R`:

* `ares()` must reproduce the worked examples (terms, knots, selected
  terms, coefficients, RSS and GCV of every size, predictions), with
  `fast.k = 0` and with the default. For `exG` this means stopping after one
  step and returning size 2 where the GCV values of the fit itself are
  smallest at size 3; the previous code fails it.
* Line-by-line R copies of the definitions must give the same fit as the
  engine on random data with tied predictor values, 0/1 predictors, weights,
  `degree` 1 to 3 and all the controls, and reproduce the examples step by
  step (every candidate's score). The copies replace `= 0` by the code's
  tolerances; the candidate choice is `choose` as defined, with the code's
  bands.
* Ties: a predictor in the data twice in different units enters through its
  first column, for any number of threads (40 + 60 data sets, units up to
  `1e5 x + 1e4`); a response exactly linear in a predictor gets the smallest
  knot, or a linear term with `auto.linpreds`; the properties of `bandBest`
  (membership, band, order of the list, agreement with the exact rule) on
  random candidate lists (`test-lean-ares.R`, `test-bug-053-ares-tie-band.R`).
* Exact fits (`test-bug-060-ares-exact-fit.R`): a response exactly linear in a
  predictor gets one linear term, or one hinge pair without `auto.linpreds`,
  and the forward pass holds nothing else; an exact hinge (every data value a
  knot) is returned alone; a sum of two hinges is fitted exactly by the
  smallest size on the backward path that does so; the same terms for any
  order of the rows and any number of threads; 3, 5 and 8 rows; weights; a
  constant response in the engine; a candidate with a rounding-level score on
  a response that is not fitted exactly; the properties of `pickSizeTol` on
  random lists; and on fits that are not exact the size is the GCV rule's.
* Shifts: fits with `degree = 1` or without `auto.linpreds` do not change
  when predictors are shifted; `exE` / `exF` are reproduced and differ;
  rescaling never changes a fit; earth depends on the origin in the same
  situation (`test-bug-054-ares-shift-origin.R`).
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

## Found by this specification, and what was done

* Exact ties (fixed). Scores that are equal in exact arithmetic (the same
  predictor in two units; every knot of a response that is exactly linear)
  were compared in floating point, so rounding, not the rule of `better`,
  decided: the second copy of a predictor took the first hinge in 20 of 40
  data sets. The choice is now `choose`: tie bands of `1e-9` between the knots
  of one (parent, predictor) and `1e-6` between the winners, and the rule
  within a band. The two sizes are measured: rounding moves equal scores of
  one predictor in two units by up to a few `1e-7` of their size, and equal
  scores of neighbouring knots by less than `1e-10`, while neighbouring knots
  that are not tied are often within `1e-6` of each other once `n` is in the
  thousands (one band of `1e-6` for both changed 21 of 1,464 unrelated fits;
  the two bands changed none).
* Shifts (documented, not changed). With `auto.linpreds` and `degree ≥ 2` the
  fit depends on the origin of a predictor: a linear term is the predictor
  measured from 0, and as a parent its column and its non-zero rows change
  under a shift. A comment in `src/ares.cpp` said otherwise. earth behaves the
  same way (its fit changed under a shift in 178 of 200 small data sets).
  Measuring a linear factor inside an interaction from the smallest value of
  its predictor (the hinge that `auto.linpreds` replaces) or from its mean
  makes the fit independent of the origin, but on a benchmark of 10 simulated
  and 17 real data sets with `degree` 2 and 3 both fitted worse than the
  present rule (test error higher by 8% and 6% on the simulated sets, 1% on
  the real ones, geometric mean), so the code is unchanged; the comment and
  `?ares` now say precisely when the origin matters, and Lean proves it by
  example (`shift_changes_fit`).
* Exactly fitted responses (fixed). When the model reproduces the response
  (it is exactly linear in a predictor, an exact hinge function, or `n` is
  tiny) the residual sum of squares is rounding error, and two tests of it
  against zero were decided by rounding. (a) The forward pass had four ways to
  stop: `nk` terms, no candidate with a positive score, nothing appended, and
  a step whose improvement is below `thresh` times the starting RSS (the
  terms of that step are kept). A candidate that "improved" an RSS of `4e-29`
  to `3.9e-29` passed the second test, so one more term or pair was added
  before the fourth test stopped the pass. (b) The same happened without an
  exact fit once every useful knot of a predictor with few values was in the
  model: a score of `1e-16` of the total sum of squares was "positive"
  (`cars`, a 0/1 response on `speed`: a twelfth term). (c) The backward pass
  compared GCV values of the exactly fitted sizes, which differ by rounding,
  and returned the junk term in some cases (`y = 1 + x / 2` on 8 rows:
  intercept, `x` and a hinge at 4; and the terms depended on the order of the
  rows). Now a sum of squares counts as zero when it is at most `1e-14` of
  the total sum of squares about the mean (`exactTol`): `step` stops on an
  RSS that small and does not take a candidate with a score that small, and
  `pickSizeTol` returns the smallest exactly fitted size. The size of the
  tolerance is measured on 400 exactly fitted or nearly fitted responses (up
  to 5,000 rows, `degree` 1 to 3, weights, a response whose mean is up to a
  million standard deviations from 0), telling rounding from structure by
  refitting with the rows in another order: an RSS that is rounding error was
  at most `3e-18` of the total (`2e-25` when the mean of the response is near
  0); the rounding of the response itself to double precision, when its mean
  is a million standard deviations away, left up to `7e-16`; the smallest RSS
  with structure left in it was `6e-13`. With the tolerance none of the 400
  fits changed its terms when the rows were reordered. In 2,336 fits of
  simulated and bundled data that are not exact the smallest RSS of any size
  was `1.4e-6` of the total.
  earth has two more stopping rules, an RSq of `1 - thresh = 0.999` and a GRSq
  below -10, and discards the terms of the step that falls below `thresh`;
  `ares()` has neither and keeps them, as before (adopting them would change
  ordinary fits). On exactly fitted data the two packages now return the same
  terms where their knots coincide (a linear response with `auto.linpreds`, an
  exact hinge with `minspan = endspan = 1`); a linear response without
  `auto.linpreds` is one hinge at the smallest value in earth and a pair at the
  smallest eligible knot here; a sum of two hinges is fitted exactly here and
  to an RSq of 0.999 by earth.
* Looked at and left alone: equal deletion increments or equal GCV values
  between sizes that are not fitted exactly. They would need a coincidence in
  the data; in 600 random fits (rounded predictors, 0/1 and two-level columns,
  a predictor in two units, weights) the two smallest increments were never
  closer than `7e-5` relatively, nor the two best GCV values.

## Out of scope

* Floating-point rounding (that scores equal in exact arithmetic come out
  within the tie bands, and that the residual sum of squares of an exact fit
  comes out below `exactTol`, is measured, not proved; a response whose mean
  is more than about ten million standard deviations from 0 is outside what
  was measured, and there the old behaviour can return); the tolerances (`1e-10` of a column's squared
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
* Things that are not invariances and are not claimed: shifting a predictor
  when `auto.linpreds` is on and `degree ≥ 2` (see above); mirroring a predictor
  (the knots are chosen walking upwards and ties go to the smaller knot), and
  replacing repeated rows by weights (`endspan`, `minspan` and the `n` of GCV
  count rows).

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/ares.py     # regenerates RR/Ares/Golden.lean and tests/testthat/data/lean-ares-golden.R
```
