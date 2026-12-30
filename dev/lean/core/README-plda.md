# `plda()` in Lean

A formal specification of penalised linear discriminant analysis as `plda()`
computes it (R/plda.R, src/plda.cpp, `predict.plda` in R/predict.R; Witten and
Tibshirani 2011), in `RR/Plda/` (namespace `RR.Plda`). Everything is stated
over an arbitrary linearly ordered field, so it runs exactly on the rationals;
only the remark that the largest log prior is the largest prior needs the real
numbers. Normalising a vector takes a square root, which is avoided by
describing the result of a pass as "a positive multiple of a vector of unit
length".

## The problem, as the code poses it

`X i` is the row of predictors of observation `i`, `y i` its class; there are
no observation weights.

1. **Standardisation.** Predictor `j` is centred at its overall mean `mu j`
   and divided by its within-class standard deviation `s j` (divisor `n`).
   `M g` is the mean of class `g` in these coordinates and `π g = n_g / n`.
2. **Between-class matrix.** `A = Σ g, π g • M g (M g)'`. The code never forms
   it: it keeps `B` (`M` with row `g` times `√π g`) and uses products with `B`
   and `B'`; `B' B = A`.
3. **Criterion.** A discriminant vector `β` should make
   `β' A β - d (λ Σ |β j| + λ₂ Σ |β (j+1) - β j|)` large subject to
   `β · β ≤ 1`, where `d` is the largest eigenvalue of `A` (`λ₂ = 0` for
   `penalty = "L1"`). In the units of the data, with `b j = β j / s j`, this is
   `b' S_b b - d λ Σ s j |b j|` subject to `b' diag(S_w) b ≤ 1`.
4. **Iteration** (minorise-maximise). Start at the leading eigenvector of `A`
   with unit length, its entry largest in size made positive. One pass from
   `b`: `u = A b`; for the fused penalty `z` = the 1-D total-variation
   proximal map of `u` with weight `d λ₂ / 2` (Condat's algorithm), otherwise
   `z = u`; `q` = soft threshold of `z` at `d λ / 2`; the new vector is
   `q / ‖q‖`, or zero if `q = 0`. Stop when the vector is zero, after `maxit`
   passes, or when the criterion has four values and its last relative change
   is at most `tol`. For `λ ≥ 2` no pass is run: every vector is zero
   (`isStepL1_zero_of_two_le`, `isStep_zero_of_two_le`).
5. **Later vectors.** For vector `k` the same iteration runs on `B' P B`,
   `P = 1 - Σ u u' / (u · u)` over mutually orthogonal vectors spanning
   `B β₁, …, B β_{k-1}` (obtained by plane rotations). Vector `k` is zero
   without being computed when `k > min(p, G' - 1)`, `G'` the number of
   classes with rows (`deflated_eq_zero_of_rank` with the rank bounds), and
   when the largest eigenvalue `d` of that matrix is negligible: at most
   `1e-20 d₁ + e`, where `d₁` is the `d` of the first vector and
   `e = Σ j, (1e-15 n |mu j| / s j)²` allows for the rounding of the centring
   (`Negligible`).
6. **Classification.** A new row is standardised with `mu` and `s` and
   projected on the vectors; class `g` gets the score
   `log π g - ½ ‖projection - projection of M g‖²`. The class is the one with
   the largest score, the first at an exact tie; the posterior is the softmax
   of the scores. Cross-validation uses the same rule.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `mu X`, `wvar X y`, `IsSd X y s` | overall means, within-class variances (divisor `n`), `s` their square roots | `$mu`, `$sdw`; `plda_prep_cols` |
| `zscore m s x`, `stdMean X y s g` | a standardised row; the standardised class mean | `plda_project_cpp`; `$cmeans` (`M` in `PldaPrep`) |
| `RR.Lda.propPrior y` | class proportions | `$prior` |
| `bmat rt M`, `between π M` | `B`, and `B' B = Σ π g • M g (M g)'` | `B` in `PldaPrep` (the matrix is never formed) |
| `l1 b`, `tv lo hi b`, `pen lo hi τ₁ τ₂ b` | the lasso penalty, the fusion penalty over the pairs `(lo k, hi k)`, their weighted sum | |
| `crit A lo hi d λ λ₂ b`, `critL1 A d λ b` | the criterion | `crit` in `plda_discriminant` |
| `softv τ u` (`RR.Enet.soft`) | soft threshold | `soft_threshold` |
| `dtr lo hi t`, `TVCert lo hi τ₂ u z t` | the optimality certificate of the fusion step: `u = z + τ₂ D' t`, `|t k| ≤ 1`, `t k` the sign of the `k`-th difference of `z` where that is not zero | what `tv1d` must return |
| `IsStep A lo hi d λ λ₂ b b'`, `IsStepL1 A d λ b b'` | `b'` is the result of one pass from `b` | the loop body of `plda_discriminant` |
| `IsLead A d v`, `SignOK v` | leading eigenpair with unit vector; the sign convention | the start of `plda_discriminant` |
| `proj U`, `Orth U`, `deflated B U` | `Pmat`, mutual orthogonality, `B' Pmat B` | `plda_solve` |
| `score D M c z g` | the score of class `g` | `predict.plda`, `PldaLambdaWorker` |
| `rescale a b X` | predictor `j` replaced by `a j * x + b j` | |
| `Negligible tol e d₁ d` | `d ≤ tol * d₁ + e`: the level below which the `d` of a later vector is treated as zero | `d_floor` in `plda_discriminant`, set in `plda_solve` |

The fusion penalty is stated for any list of pairs of predictors (a graph);
the code uses the neighbours `(j, j + 1)`.

## What is proved

The problem (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `bmat_transpose_mul`, `between_transpose`, `maha_between`, `maha_between_nonneg` | `B' B` is the between-class matrix; it is symmetric and positive semidefinite, with `b' A b = Σ π g (M g · b)²` |
| `stdMean_centred`, `total_var`, `between_diag` | the standardised class means have weighted mean zero; total variance = within + between; the diagonal of `A` is total/within variance minus one |
| `maha_between_orig`, `l1_orig`, `norm_orig` | the criterion and the constraint in the units of the data (item 3 above) |
| `pen_smul`, `crit_lam2_zero` | the penalty is positively homogeneous; with `λ₂ = 0` the criterion is the lasso one |
| `between_two`, `rank_one_mulVec`, `rank_one_top`, `two_class_lead` | two classes: `A = π₀ π₁ δ δ'` with `δ` the difference of the standardised class means; its leading eigenpair is `(π₀ π₁ δ·δ, δ/‖δ‖)` |
| `two_class_orig`, `fisher_diag` | in the units of the data that direction is `(m₀ - m₁) / s²`, Fisher's direction when the within-class covariance is replaced by its diagonal, which maximises `(v · (m₀ - m₁))² / Σ s² v²` |
| `top_of_between` | a way to prove that `d` bounds the quadratic form (used in the examples) |
| `mu_perm`, `wvar_perm`, `stdMean_perm`, `propPrior_perm` | row order does not matter |
| `between_relabel` | renaming the classes does not change `A` |
| `mu_rescale`, `classMean_rescale`, `wvar_rescale`, `stdMean_rescale`, `stdMean_rescale_neg`, `zscore_rescale` | units do not matter: under `x ↦ a x + b` per predictor the standard deviation is multiplied by `|a|` and the standardised class means and rows are unchanged (they change sign for a predictor with `a < 0`) |

The iteration (`Step.lean`)

| Theorem | Statement |
|---|---|
| `soft_cases`, `abs_sub_soft_le`, `sub_soft_mul`, `soft_mono`, `soft_zero_left` | the soft threshold: its three cases; it moves a number by at most the threshold, by exactly the threshold where the result is not zero; it keeps the order; threshold zero changes nothing |
| `flsa_min` | **"fuse, then threshold" is the exact proximal map**: if `z` has a certificate for the fusion step, `q = soft τ₁ z` minimises `½‖q - u‖² + τ₁ Σ|q j| + τ₂ Σ|q (hi k) - q (lo k)|`, every other vector being worse by at least half its squared distance from `q` |
| `tv_min`, `tvCert_unique`, `tvCert_zero` | the certificate is sufficient for the fusion step, whose output is unique; with weight zero the output is the input |
| `step_max`, `step_value`, `step_zero_max` | **the update is exact**: over the unit ball `β ↦ β · u - pen β` is largest at `q/‖q‖`, with value `‖q‖`; when `q = 0` the maximiser is zero |
| `minorise` | for symmetric positive semidefinite `A`, `2 β' A b - b' A b ≤ β' A β` |
| `isStep_max`, `mm_ascent`, `mm_ascent_l1` | a pass maximises the minorised criterion, hence **never decreases the criterion** (the code treats a decrease of more than `1e-6` as an error) |
| `isStep_of_l1`, `isStep_norm` | the lasso pass is the fused pass with `λ₂ = 0`; the result of a pass is zero or of unit length |
| `fixed_stationary`, `fixed_l1_kkt` | **a fixed point is stationary**: no vector of the unit ball improves the minorised criterion; for the lasso, entry by entry, `(A b) j = c b j ± d λ/2` on the support and `|(A b) j| ≤ d λ/2` off it |
| `abs_mulVec_le`, `step_l1_zero`, `isStepL1_zero_of_two_le` | **`λ ≥ 2` gives zero** (lasso): no entry of `A b` exceeds `d` for `b` in the unit ball, and the threshold is `d λ / 2 ≥ d`, so the first pass ends at the zero vector |
| `tvCert_abs_le`, `isStep_zero_of_two_le` (`Rank.lean`) | the fusion step does not take an entry outside the range of its input, so **`λ ≥ 2` gives zero with the fused penalty too** |
| `lead_step`, `lead_max` | with `λ = 0` the starting direction is a fixed point and the global maximiser of `β' A β` over the unit ball |

Later vectors (`Deflate.lean`)

| Theorem | Statement |
|---|---|
| `proj_transpose`, `proj_idem`, `proj_mulVec_self`, `proj_mulVec_of_orth` | `Pmat` is symmetric and idempotent, removes the earlier directions, and keeps what is orthogonal to them |
| `proj_unique`, `proj_eq_of_span` | it is the only such matrix, so it does not depend on which orthogonal vectors with the same span the rotations produce |
| `deflated_eq`, `deflated_one` | `B' Pmat B = A - Σ (B' u)(B' u)' / (u · u)`; for the second vector it is `A - (A β₁)(A β₁)' / (β₁' A β₁)`, a function of `A` and `β₁` only |
| `deflated_transpose`, `deflated_nonneg`, `deflated_le`, `deflated_prev` | the deflated matrix is symmetric positive semidefinite (so `mm_ascent` applies to every vector), lies below `A`, and sends the earlier vectors to zero |
| `deflated_eq_zero_of_span` | when the vectors found already span everything `B` produces (as many vectors as the rank of `A`; one predictor), the deflated matrix is zero and the next vector is zero |

Where the vectors are zero by rule (`Rank.lean`)

| Theorem | Statement |
|---|---|
| `rank_bmat_le_card`, `rank_bmat_lt_card`, `rank_bmat_stdMean_lt_card` | **`B` has rank at most `min(p, G - 1)`**: at most the number of predictors, and below the number of classes because its rows weighted by `√π g` add up to `Σ π g • M g = 0` (`stdMean_centred`) |
| `isStep_mulVec_ne_zero`, `not_mem_span_of_deflated_ne_zero` | the result `β` of a pass on a deflated matrix is zero or `B β` is outside the span of the earlier `B β`: every vector that is not zero uses up a dimension |
| `orth_linearIndependent`, `deflated_eq_zero_of_rank` | once as many mutually orthogonal non-zero `B β` are found as `B` has rank, **the deflated matrix is zero** and so is every further vector |
| `negligible_zero`, `negligible_iff_eq_zero` | the level rule agrees with the exact rule (`d = 0`) whenever the exact `d` is zero or above the level |
| `maha_le_of_negligible` | what the level rule can drop: a direction whose between-class variance in the deflated matrix is at most the level |

The classifier (`Classify.lean`)

| Theorem | Statement |
|---|---|
| `score_eq_discScore` | the score is `lda()`'s nearest-centroid score with `scaling = D / s`, so the lemmas on `RR.Lda.IsPred` and `RR.Lda.softmax` (unique predicted class, shift invariance, posterior ordered as the scores) apply |
| `score_expand`, `score_dist` | the expanded squared distance `predict.plda` evaluates; the score as a quadratic form in `D D'` |
| `score_zero`, `isPred_zero`, `isPred_log` | with all vectors zero the predicted class is the first of the classes with the largest prior |
| `score_mul_orth` | rotating the discriminant vectors or changing their signs changes no score |
| `score_relabel`, `score_rescale` | renaming the classes renames the scores; the scores do not depend on the units |

Worked examples (`Golden.lean`, written by `golden/plda.py`)

* `ex2`: two classes of 2 and 6 rows. Standardisation, `A`, its leading
  eigenpair; for `λ = 32/105` the vector `(3/5, 4/5, 0)` is proved to be a
  fixed point (`ex2.fixed`), stationary (`ex2.stationary`), with criterion
  `108/25`; scores of six new rows.
* `ex4`: four classes of two rows with
  `A = 49/2 v₁ v₁' + 49/8 v₂ v₂'`, `v₁ = (2, 3, 6)/7`, `v₂ = (3, -6, 2)/7`.
  Leading eigenpair and sign; the first vector for `λ = 0`; one pass with
  `λ = 2/7` and one fused pass with `λ₂ = 3/7` (with certificate), before
  normalisation; zero for `λ = 2`; the deflated matrix, its eigenpair and the
  second vector `-v₂` (sign convention); nothing left for a third vector;
  scores and predicted classes of eight new rows with one and two vectors.
* `ex1`: one predictor, three classes of 2, 8 and 8 rows, `A = (4)`, `d = 4`:
  the case where the solver's comparisons are equalities. The entry of `A b`
  equals the threshold at `λ = 2` (`ex1.at_threshold`); zero for `λ ≥ 2` with
  either penalty; `B` has rank at most one, so nothing is left for a second
  vector (`ex1.nothing_left`, by the rank rule); a zero second vector changes
  no score.
* `tvA` to `tvD`: four fusion steps with certificates and the fused-lasso
  signal approximations obtained from them.

## Not proved, only tested

`tests/testthat/test-lean-plda.R` checks these numerically.

* That the C++ computes the definitions. In particular Condat's algorithm
  (`tv1d`) is not modelled: the tests check that its output has a certificate
  `TVCert` on random inputs (with ties) and in every fused pass they examine;
  by `tv_min` and `tvCert_unique` that makes it the unique minimiser.
* The one-sided Jacobi rotations that give the starting direction, `d` and
  the orthogonal vectors for the deflation: `IsLead`, `SignOK` and `Orth` are
  hypotheses. The tests compare with `eigen()` and `qr()`.
* The whole algorithm: an R copy of the Lean description with the code's
  stopping rule is compared with the engine for both penalties and several
  vectors, and the cross-validation error counts with the Lean rule.
* Convergence of the iteration, and how good the limit is. The criterion is
  not concave, so a fixed point is stationary (`fixed_stationary`) but need
  not be the global maximiser; no rate is proved. The tests check monotone
  ascent and the fixed-point conditions at a tightly converged fit.
* That rounding leaves the `d` of a vector beyond the rank below the level
  `1e-20 d₁ + e`. The level is a rule of the code, not a consequence of the
  mathematics: Lean proves only that it agrees with the exact rule when the
  exact `d` is zero or above the level. Measured, the rounded `d` is near
  `1e-31 d₁` (up to `1e-28 d₁` with 50 000 predictors), and near
  `(1e-16 |mu| / s)²` per predictor when the data sit far from zero, which
  is what `e` covers. The tests use constant and repeated predictors and
  classes with the same rows, also shifted by `1e6` and `-1e9`, and check
  that a real direction with `d` near `1e-10 d₁` is kept.
* The stand-in scale for a predictor that is constant within every class
  (a thirtieth of its overall standard deviation, or 1): in the Lean `s` is
  any positive scale. A test checks the documented rule.

## Faults the specification found, now fixed

Both comparisons below are equalities in exact arithmetic for whole families
of inputs and were decided by rounding. They are now decided by the rules of
`Rank.lean`; the checks run in `test-lean-plda.R`,
`test-bug-045-plda-lambda-two-one-predictor.R` and
`test-bug-046-plda-vectors-beyond-rank.R`.

1. **One predictor, `lambda = 2`.** With a single predictor `|A b|` equals the
   threshold `d` exactly (`ex1.at_threshold`), and rounding left it above `d`
   in about a third of data sets: the coefficient was 1 instead of the
   documented 0. The engine now returns zero vectors for `lambda >= 2` without
   a pass (both penalties). Results for `lambda < 2` are unchanged.
2. **More vectors than the between-class matrix has rank.** The test was
   `d > 0`; rounding left `d` tiny but positive, and the extra vector repeated
   an earlier direction, which counted it twice in the distances and changed
   predictions (with the default `K = G - 1` in most data sets with fewer
   predictors than `G - 1`, and in `ex4`). Vectors beyond `min(p, G - 1)` are
   now zero by rule, and below that bound a negligible `d` counts as zero.
   `K` and the number of columns of `discrim` stay as asked; the extra
   columns are zero. Fits with `K` within the rank are unchanged bit for bit.

## Out of scope

* The choice of `lambda` and `K` by cross-validation (the class-stratified
  fold assignment, the tie-breaking towards the largest `lambda` and smallest
  `K`). One part is specified: with `cluster` the folds are a dealing of
  whole clusters (`RR.Meep.subFold` in `RR/Meep/Inner.lean`: every cluster in
  one fold, equally many clusters per fold up to one), so a held-out
  prediction does not depend on any row of its own cluster
  (`RR.Meep.inner_honest_cluster`). Tested in
  `test-bug-057-meep-inner-cluster.R` and by golden `exL` of
  `README-meep.md`. These folds are not stratified by class; `plda()` stops
  when one would hold every row of a class.
* Input handling: factor encoding, missing values, the formula interface.
* Threads, bitwise reproducibility, floating-point behaviour.
* Statistical properties of the estimator.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/plda.py     # regenerates RR/Plda/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
