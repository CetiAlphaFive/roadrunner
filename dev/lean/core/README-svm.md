# `svm()` in Lean

A formal specification of the problem `svm()` solves (support vector
classification and epsilon-insensitive support vector regression, the
problems of LIBSVM's `C-SVC` and `epsilon-SVR`), of the solver's steps
(sequential minimal optimisation with second-order pair selection) and of the
vote over pairs of classes, in `RR/Svm/` (namespace `RR.Svm`). Everything is
stated for an arbitrary symmetric positive semidefinite kernel matrix over any
linearly ordered field, so it holds for the real numbers and the definitions
run exactly on the rationals. The kernels and the positive-semidefinite facts
are those of `krls()` (`RR/Krls/Basic.lean`, `RR/Krls/Kernel.lean`): the two
learners share that part of the core.

Unlike the other learners, `svm()` was written after its specification: the
solver in `src/svm.cpp` implements the Lean definitions (`IsSelI`, `IsSelJ`,
`stepLen`, `smo`, the intercept rule) one for one.

## The problem, as the code poses it

1. With `scale = TRUE` every column of `x` is centred and divided by its
   standard deviation (`sd()`, divisor `n - 1`; a constant column is centred
   only), and so is `y` for regression. Predictions are mapped back.
2. The kernel matrix `K` of the scaled rows: `"linear"` `u'v`,
   `"polynomial"` `(gamma u'v + coef0)^degree`, `"rbf"`
   `exp(-gamma ‖u - v‖²)`, `gamma = 1 / p` by default.
3. Row `i` has the cost `C i = cost * class.weights[class i] * weights[i]`
   (`cost * weights[i]` for regression).
4. **Two classes**, the first level coded `y = 1`, the other `y = -1`: the
   solver minimises `a' Q a / 2 - Σ a` over `0 ≤ a i ≤ C i`, `y' a = 0`, with
   `Q i j = y i * y j * K i j`. The fit stores `coefs = a i * y i` for the
   rows with `a i > 0` (the support vectors) and the intercept `ρ`; the
   decision value of a row `x` is `Σ coefs j * k(x, x j) + ρ` and the class is
   the first level when it is positive.
5. **More than two classes**: one such machine for every pair of levels
   `c < d`, on the rows of the two classes (`c` coded `1`). A new row gets the
   class that wins the most pairs, the first such level on a tie.
6. **Regression**, response `z`: two coordinates per row, `a` and `a*`, both
   in `[0, C i]`, with `Σ (a - a*) = 0`; the solver minimises
   `β' K β / 2 + epsilon Σ (a + a*) - Σ β z` for `β = a - a*`. The fitted
   value of row `x` is `Σ β j * k(x, x j) + ρ`.
7. The solver starts from zero. Each step takes the first coordinate `i` of
   `up` with the largest `viol` (`viol t = -y t * G t`, `G` the gradient), the
   coordinate `j` of `low` with `viol j < viol i` and the largest
   `(viol i - viol j)² / eta` (`eta = K ii + K jj - 2 K ij`, replaced by
   `1e-12` when it is not positive), and moves the pair along
   `y i e_i - y j e_j` by `min((viol i - viol j) / eta, room i, room j)`. It
   stops when `max viol on up - min viol on low ≤ tol`.
8. The intercept `ρ` is the mean of `viol` over the coordinates strictly
   between their limits, or the midpoint of the two extremes when there is
   none.

## What is defined

| Lean | Code |
|---|---|
| `dual`, `grad`, `viol` | the objective, `G`, and `V` (the vector the solver carries) in `solve()` |
| `Feas`, `KKT`, `KKTeps`, `IsMin` | constraints and optimality conditions |
| `up`, `low` | `isup`, `islow` |
| `dir`, `eta`, `bgap`, `roomUp`, `roomLow`, `stepLen`, `smo` | one step of `solve()` |
| `IsSelI`, `score`, `IsSelJ` | the choice of the pair |
| `svcQ`, `coefs`, `dec`, `Margin`, `hinge`, `primal`, `decNew` | classification: `svm_fit_class_cpp()`, `$coefs`, `predict(type = "decision")` |
| `linPrimal`, `linW` | `$w` for the linear kernel |
| `sgn`, `row`, `svrQ`, `svrP`, `svrC`, `beta`, `Tube`, `epsLoss`, `primalR` | regression: `svm_fit_reg_cpp()` |
| `votes`, `IsPred` | `.svm_votes()`, the predicted class |

## What is proved

**The solver's problem** (`Basic.lean`, `Smo.lean`, `Select.lean`), for a
positive semidefinite `Q` and `y i = ±1`:

* `dual_add`: the exact change of the objective along any direction.
* `kkt_isMin`: a feasible point with a `ρ` satisfying the optimality
  conditions is a global minimiser. `isMin_kkt`: conversely a minimiser has
  such a `ρ`. `isMin_iff_kkt`, `isMin_iff_pairs`: so a feasible point is a
  minimiser exactly when no pair in `up × low` has `viol i > viol j`, which is
  the solver's stopping test with tolerance zero.
* `stop_near` (with `kktEps_near`): when the solver stops with tolerance
  `tol`, its objective is within `tol * Σ C i` of the minimum.
* `dual_line`, `gain_unclipped`: along the direction of a step the objective
  is `dual a - t * bgap + t² * eta / 2`; without limits the best step lowers
  it by `bgap² / (2 eta)`, which is what `score` ranks by.
* `grad_step`: the gradient after a step from two rows of `Q`, the update the
  code applies to `V`.
* `smo_feas`, `smo_lt`, `smo_line_min`: the step keeps the point feasible,
  lowers the objective strictly on a violating pair, and ends at the best
  feasible point of its line. `eta_nonneg`.
* `sel_step`: a step on the pair the selection rule picks is feasible and
  strictly downhill. `sel_stop`, `no_up_stop`: if the rule finds no pair, the
  point is a global minimiser.
* `rho_free`, `rho_free_mean`, `rho_between`: the intercept rule gives a `ρ`
  satisfying the optimality conditions, and the only one when some coordinate
  is strictly between its limits.

**Classification** (`Classify.lean`):

* `svcQ_psd`; `kkt_iff_margin`: the optimality conditions are
  `y i * dec i ≥ 1` where `a i < C i` and `≤ 1` where `a i > 0`.
* `weak_duality`, `strong_duality`, `svc_primal_min`: the fit minimises the
  regularised hinge loss `β' K β / 2 + Σ C i * hinge (y i * ((K β) i + b))`
  over all `β` and `b`.
* `lin_primal_min`: for the linear kernel the weight vector `$w` minimises
  `|w|² / 2 + Σ C i * hinge (y i * (x i ' w + b))` over all `w` and `b`.
* `decNew_train`, `decNew_support`: decision values need the support vectors
  only. `svc_flip`: exchanging the classes changes the sign of `ρ` and of the
  decision values, nothing else.

**Regression** (`Regress.lean`):

* `svrQ_psd`; `kkt_iff_tube`: the optimality conditions in terms of the
  residuals and the tube of half-width `epsilon`.
* `weak_duality_svr`, `strong_duality_svr`, `svr_primal_min`: the fit
  minimises `β' K β / 2 + Σ C i * max(0, |z i - (K β) i - b| - epsilon)`.
* `sum_beta`: the coefficients sum to zero. `tube_inside`: a row strictly
  inside the tube is not a support vector. `tube_not_both`.

**The vote** (`Multi.lean`): `exists_isPred`, `isPred_unique` (exactly one
class is predicted), `votes_le`.

**Worked examples** (`Golden.lean`, generated by `golden/svm.py`), all on the
rationals with every number proved:

* `exA`: linear kernel, two overlapping classes: solution, margin conditions,
  optimality for both objectives, intercept, weights, decision values, and
  the whole run of the solver from zero: five steps, each with the proof that
  the pair is the one the selection rule picks, ending exactly at the
  solution.
* `exB`: polynomial kernel on scaled data with class weights and observation
  weights (a different cost for every row).
* `exC`: regression.
* `exD`: three classes: the three machines, each proved optimal, and the vote
  for five new rows, with a three-way tie.

## Class probabilities for two classes (`Platt.lean`)

`svm(probability = TRUE)` learns a curve `P(first class | f) = sigmoid(a f + b)`
of the decision value `f` (Platt 2000, in the stable form of Lin, Lin and Weng
2007, which is what LIBSVM does). The curve minimises the weighted
cross-entropy against Platt's targets, on decision values of every row from a
machine fitted without that row's fold.

* `plattP_pos`, `plattP_lt_one`: the probability is strictly between 0 and 1.
* `plattP_mono`, `plattP_lt`: with a non-negative (positive) slope the
  probability keeps the order of the decision values.
* `plattP_gt_half_iff`: it is above one half exactly where `a f + b > 0`
  (so with `b` different from 0 the class with the larger probability can
  differ from the voted class near the boundary, as in LIBSVM).
* `plattP_libsvm`: LIBSVM's `1 / (1 + exp(A f + B))` is the same curve with
  `A = -a`, `B = -b`.
* `tPos_mem`, `tNeg_mem`: the targets lie strictly inside (0, 1).
* `plattLoss_eq_crossEntropy`: the form the code sums is the cross-entropy.
* `plattLoss_eq_nll`: the loss is the logistic-regression loss of `RR.Enet`
  with one predictor and an intercept.
* `platt_isMin_of_stationary`: **where both derivatives vanish, no other
  curve has a lower loss.**

Only tested (`tests/testthat/test-lean-svm-platt.R`): that the Newton
iteration reaches such a point (the test requires both derivatives to be
within `1e-6` per row of zero, and compares with `glm()`); that the decision
values come from machines that did not see the row (rebuilt by hand in the
test); floating point. The fold rule (rows dealt to five folds in their
order, within each class) is a choice of this package: LIBSVM draws the folds
at random. Three or more classes are not covered.

## What is not proved, only tested

* **That the solver stops.** Every step is proved to be strictly downhill and
  the stopping test is proved to be exact, but not that the number of steps
  is finite. Convergence of this selection rule is studied in Fan, Chen and
  Lin (2005) and Chen, Fan and Lin (2006); none of it is formalised here.
  The code has `max.iter` and warns when it is reached.
* **Floating point.** The theorems are about exact arithmetic. The tests
  require the C++ to agree bit for bit with an R copy of the steps that
  carries `viol` the same way (`spec_solve` in the test file) and check at
  every step that the carried `viol`, the pair and the step length agree with
  the definitions evaluated from scratch. Where two candidates tie exactly in
  exact arithmetic (for instance the two coordinates of the previous step,
  whose `viol` are equal by construction), rounding decides between them;
  both choices are steps the theorems cover.
* **Shrinking** (`shrinking = TRUE`, the default). Coordinates at a limit that
  are far from violating are set aside for a while, so `i` and `j` are then
  the best of the active coordinates, not of all. Each step is still a `smo`
  step on a violating pair (`smo_feas`, `smo_lt` apply), and the code stops
  only after rebuilding `viol` for all coordinates and checking the stopping
  rule on all of them, so `stop_near` applies to the result. The tests
  compare fits with and without shrinking. `shrinking = FALSE` takes exactly
  the steps of the specification.
* **The block phase** (`block_phase()`, with `shrinking = TRUE` and 1000
  coordinates or more). The solver starts with `smo` steps inside blocks of
  128 coordinates, so `i` and `j` are then the best of the block. Each is a
  step on a violating pair (`smo_feas`, `smo_lt` apply) and `viol` follows
  from `grad_step`, summed over the block. Near the tolerance the solver of
  the specification takes over from that point and stops by its own rule.
* **The kernel cache and the threads** change no value (tested: fits are
  identical across thread counts, cache sizes and the two vector builds).
* **The Gaussian kernel matrix is positive semidefinite.** Assumed, as for
  `krls()`; the theorems take `PSD K` as a hypothesis. It is proved for the
  linear kernel (`linK_psd`) and checked by factorisation in `exB`.
* **Input handling** in R: factors, missing values, unused levels, scaling
  back of regression predictions.

## Out of scope

`nu`-SVM, one-class SVM, probabilities for three or more classes, the sigmoid
kernel (not positive semidefinite), a specialised solver for the linear
kernel, low-rank approximations of the kernel matrix.

## Sources

Each was looked up when this was written (January 2027).

* Boser, B. E., Guyon, I. M. and Vapnik, V. N. (1992). A training algorithm
  for optimal margin classifiers. *COLT '92*, 144-152.
  doi:10.1145/130385.130401
* Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
  Learning* 20, 273-297. doi:10.1007/BF00994018
* Drucker, H., Burges, C. J. C., Kaufman, L., Smola, A. and Vapnik, V. (1997).
  Support vector regression machines. *Advances in Neural Information
  Processing Systems* 9, 155-161.
* Platt, J. C. (1999). Fast training of support vector machines using
  sequential minimal optimization. In *Advances in Kernel Methods: Support
  Vector Learning*, 185-208. MIT Press.
* Platt, J. C. (2000). Probabilistic outputs for support vector machines and
  comparisons to regularized likelihood methods. In *Advances in Large Margin
  Classifiers*, 61-74. MIT Press. (The curve and its targets.)
* Lin, H.-T., Lin, C.-J. and Weng, R. C. (2007). A note on Platt's
  probabilistic outputs for support vector machines. *Machine Learning* 68,
  267-276. doi:10.1007/s10994-007-5018-6 (The stable Newton iteration.)
* Joachims, T. (1999). Making large-scale SVM learning practical. In
  *Advances in Kernel Methods: Support Vector Learning*, 169-184. MIT Press.
  (Shrinking.)
* Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection using
  second order information for training support vector machines. *Journal of
  Machine Learning Research* 6, 1889-1918. (The pair selection rule.)
* Chen, P.-H., Fan, R.-E. and Lin, C.-J. (2006). A study on SMO-type
  decomposition methods for support vector machines. *IEEE Transactions on
  Neural Networks* 17(4), 893-908. doi:10.1109/TNN.2006.875973
* Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector
  machines. *ACM Transactions on Intelligent Systems and Technology* 2(3),
  27. doi:10.1145/1961189.1961199 (The formulation, stopping rule and
  intercept rule followed here. No LIBSVM code is used.)

## Checking

    cd dev/lean/core && lake build
    lake env lean --run ../check_axioms.lean RR
    python3 golden/svm.py && git diff --exit-code     # the examples are the generated ones
    Rscript -e 'library(testthat); library(roadrunner); test_file("tests/testthat/test-lean-svm.R")'
