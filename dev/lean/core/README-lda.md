# `lda()` and `qda()` in Lean

A formal specification of the estimates and the prediction rule of linear and
quadratic discriminant analysis as `lda()` and `qda()` compute them
(R/lda.R, src/lda.cpp), in `RR/Lda/` (namespace `RR.Lda`). Everything except
the posterior probabilities is stated over an arbitrary linearly ordered
field, so it can be run exactly on the rationals; the posterior (`exp`) and
the log-determinant (`log`, `sqrt`) need the real numbers.

## The problem, as the code poses it

`X i` is the row of predictors of observation `i`, `y i` its class. There are
no observation weights and no shrinkage or ridge term in the code, and none in
the specification. Both learners estimate the class means and

* `lda`: one covariance matrix pooled over the classes, with divisor `n - K`
  (`K` the number of classes with rows);
* `qda`: one covariance matrix per class, with divisor `n_g - 1`.

The prior is the vector of class proportions unless one is supplied. For a
new row `x` the code computes one score per class,

    lda:  log prior g - ‖(x - xbar) S - (m g - xbar) S‖² / 2
    qda:  log prior g - ldet g - ‖(x - m g) S_g‖² / 2

and returns the softmax of the scores; the predicted class is the one with the
largest posterior, the first in level order at an exact tie. `S` (`scaling`)
comes from a QR decomposition of the centred data scaled to unit within-class
standard deviation, followed by a singular value decomposition of the
prior-weighted class means in the whitened coordinates; `S_g` is the inverse
of the triangular factor of the class's centred data and `ldet g` the sum of
the logs of its diagonal. In the Lean the log prior is an arbitrary term `c g`.

A singular covariance is not regularised: `lda` stops when a predictor is
constant within classes, and drops whitened directions with singular value at
most `tol` with a warning; `qda` stops.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `count y g`, `classSum`, `classMean X y g` | class size and class mean | `$counts`, `$means`; `class_means()` |
| `centred X y i` | a row minus its class mean | the matrix `A` in `lda_fit_cpp`, `work` in `qda_fit_cpp` (before scaling) |
| `withinScatter X y`, `pooledCov X y` | `Σ i, (x i - m)(x i - m)'` and the same divided by `n - K` | what `lda` whitens (never formed) |
| `classScatter X y g`, `classCov X y g` | the same within one class; divided by `n_g - 1` | what `qda` factorises (never formed) |
| `propPrior y`, `grandMean π m` | class proportions; prior-weighted mean of the class means | default `$prior`; `$xbar` |
| `maha P d` | `d' P d` | |
| `ldaScore P m c x g` | `c g - (x - m g)' P (x - m g) / 2`, `P` the inverse pooled covariance | the textbook score |
| `ldaCoef`, `ldaIntercept`, `linScore` | `P m_g`, `c g - m_g' P m_g / 2`, and the linear discriminant function | |
| `discScore S xbar m c x g` | the score in discriminant coordinates | `LdaPredictWorker` with `$scaling`, `$xbar`, `$zmeans` |
| `qdaScore P m ld c x g`, `qdaScoreCode S m ld c x g` | the direct `qda` score, and the one with `S g = R_g⁻¹` | `QdaPredictWorker` with `$scaling`, `$ldet` |
| `IsPred s g` | `g` has a largest score and is the first such class | `max.col(ties.method = "first")` in `.da_finish` |
| `softmax s`, `gauss c D d` | posterior from scores; the Gaussian density | `softmax_row()` |
| `affine A b X` | every row `x` replaced by `A x + b` | |

## What is proved

Means and scatter (`Basic.lean`)

| Theorem | Statement |
|---|---|
| `fiber_centred` | within every class the centred rows add up to zero |
| `scatter_shift`, `total_scatter` | scatter about any class centres = within-class scatter + scatter of the class means about those centres; in particular total = within + between |
| `withinSS_eq`, `withinSS_le` | the class means minimise the within-class sum of squares (the least-squares and Gaussian maximum-likelihood centres); any other centres do worse by exactly `Σ g, n_g ‖m g - c g‖²` |
| `classScatter_sum` | the within-class scatter is the sum of the class scatters |
| `count_sum`, `propPrior_sum`, `grandMean_propPrior` | the default prior sums to one, and with it `xbar` is the mean of all rows |
| `withinScatter_transpose`, `maha_withinScatter`, `maha_withinScatter_nonneg` | the scatter is symmetric and positive semidefinite |

Scores, rule and posterior (`Score.lean`)

| Theorem | Statement |
|---|---|
| `ldaScore_eq_lin`, `ldaScore_sub` | the `lda` score is `linScore` minus a term common to all classes; score differences (log posterior odds) are linear in `x`, with coefficients `P (m g - m h)` |
| `disc_dist`, `discScore_eq`, `discScore_eq_of_full` | **the factorisation trick**: if the kept directions `S` and dropped directions `T` satisfy `S S' + T T' = P` and every class mean has the coordinates of `xbar` along `T`, the code's score equals the direct score plus a term that does not depend on the class |
| `whiten_of_qr`, `mul_transpose_eq_inv`, `split_orth`, `scaling_spherical` | the steps that produce `S`: from `R' R = D C D` the matrix `D R⁻¹` whitens `C` (the rescaling by standard deviations cancels); a square whitening matrix is a square root of `C⁻¹`; rotating and splitting it keeps `S S' + T T' = C⁻¹`; `S' C S = 1` |
| `qdaScoreCode_eq`, `qda_scaling_inv`, `ldet_eq` | the `qda` score the code computes is the direct one; `R⁻¹ R⁻¹'` is the inverse of `C = R' R`; `Σ log |R k k| = log √(det C)` |
| `exists_isPred`, `isPred_unique` | every score vector has exactly one predicted class |
| `isPred_congr`, `isPred_add_const`, `isPred_softmax` | the predicted class depends only on the order of the scores, ignores a common shift, and is the same from scores and from posteriors |
| `softmax_pos`, `softmax_sum`, `softmax_add_const`, `softmax_le_iff`, `log_softmax_div` | posteriors are positive, sum to one, ignore a common shift (the code subtracts the largest score), are ordered as the scores, and their log odds is the score difference |
| `softmax_log_add`, `softmax_eq_posterior`, `softmax_eq_posterior_lda` | the softmax of the scores is Bayes' rule with Gaussian class densities: `π g φ_g(x) / Σ h, π h φ_h(x)` |
| `isPred_two`, `lda_two_class` | two classes: class 1 exactly when `w · (x - (m₀ + m₁)/2) > c₀ - c₁`, `w = P (m₁ - m₀)` (Fisher's direction); a tie goes to class 0 |
| `maha_cauchy_schwarz`, `fisher_rayleigh`, `fisher_rayleigh_eq` | Fisher's direction maximises `(v · d)² / (v' C v)`, the ratio of between- to within-class variance, with maximum `d' P d` |

Invariances (`Invariance.lean`)

| Theorem | Statement |
|---|---|
| `count_perm`, `classMean_perm`, `withinScatter_perm`, `pooledCov_perm`, `classCov_perm` | row order does not matter |
| `count_relabel`, `classMean_relabel`, `withinScatter_relabel`, `pooledCov_relabel`, `classCov_relabel`, `ldaScore_relabel`, `qdaScore_relabel` | renaming the classes renames the estimates and the scores |
| `classMean_affine`, `withinScatter_affine`, `pooledCov_affine`, `classCov_affine`, `inv_affine` | under `x ↦ A x + b` the means become `A m + b`, the covariances `A C A'`, their inverses `A⁻¹' P A⁻¹` |
| `maha_affine`, `ldaScore_affine` | Mahalanobis distances and `lda` scores do not change, so neither do `lda` classes and posteriors |
| `qdaScore_affine`, `log_sqrt_det_affine`, `qda_posterior_affine`, `qda_isPred_affine` | all `qda` scores move by the same `log |det A|`, so `qda` classes and posteriors do not change |

Worked examples (`Golden.lean`, written by `golden/lda.py`): `exA` (two
classes of four rows; the class covariances differ but have the same
determinant; one new row is an exact tie) and `exB` (three classes of 4, 3
and 3 rows). For each, exact rational class means, within-class scatter,
pooled covariance and its inverse, discriminant coefficients and intercepts,
linear and direct scores at six new rows, predicted classes, class
covariances with inverses and determinants, and `qda` scores are proved from
the definitions. In `exA` the proved `lda` and `qda` classes differ on one new
row.

## Not proved, only tested

`tests/testthat/test-lean-lda.R` checks these numerically.

* That the C++ computes the definitions: the Householder QR, the triangular
  inverse and the one-sided Jacobi singular value decomposition are not
  modelled. The tests compare the fit and the predictions with R copies of
  the Lean definitions and check the hypotheses of `discScore_eq`
  (`P - S S'` positive semidefinite and zero on every `m g - xbar`),
  `scaling_spherical`, `qda_scaling_inv` and `ldet_eq` at the fit.
* The hypotheses of `discScore_eq` for the code's `scaling`: that the
  directions it drops in the between-class step (singular value at most `tol`
  times the largest) are exactly those with singular value zero. With `K`
  classes at most `K - 1` singular values are nonzero.
* The tolerance rules: `tol` for constant-within-class predictors and for
  collinear directions in `lda`, and the `1e-7` rank rule of `qda`. When `lda`
  drops a collinear direction there is no inverse covariance and the direct
  score does not exist; the tests check that the code then follows
  `discScore` with its own `scaling`.
* A class with prior zero (posterior zero), a factor level without rows
  (dropped with a warning), and exact ties in `.da_finish`.

## Out of scope

* That the Gaussian model holds, and the Bayes optimality of the rule under it.
* The link between Fisher's direction and the least-squares coefficients of a
  two-class indicator regression; the canonical-variate interpretation of the
  later columns of `scaling` and of `$svd`.
* Input handling: factor encoding, missing values, the formula interface.
* Threads, bitwise reproducibility, and floating-point behaviour of the
  softmax (non-finite scores give `NA`).

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/lda.py     # regenerates RR/Lda/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
