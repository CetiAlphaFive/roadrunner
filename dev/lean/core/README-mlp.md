# `mlp()` in Lean

A formal specification of the feed-forward network `mlp()` fits and of the two
methods it fits it with, in `RR/Mlp/` (namespace `RR.Mlp`). Unlike the other
learners here, `mlp()` was written after its specification: the Lean came
first and the C++ engine (`src/mlp.cpp`, `src/mlp_kernels.h`,
`src/mlp_vectors.h`) follows its
definitions name by name.

The network, back-propagation, the objective, its gradient and the L-BFGS
direction are algebra over any field, so they can be run exactly on the
rationals. Derivatives, the logistic and softmax losses and Adam's square root
need the real numbers. `RR/Mlp/Deriv.lean` is the only file of the project
that uses calculus (Mathlib's `HasDerivAt`).

## The problem, as the code poses it

A network with inputs `Fin m`, hidden layers of widths `hs` and outputs
`Fin n` is a value of `Net K n m hs`: a list of layers, each with a weight
matrix `W j k` (unit `j`, input `k`) and biases `b j`. A hidden layer computes
`σ (b j + Σ k, W j k * a k)`; the output layer is affine. For a continuous
outcome the output is the prediction, for a binary one the log-odds, for
several classes one score per class.

The code minimises

    obj = (Σ i, w i * ℓ (eval N (x i)) (y i) + α / 2 * Σ (all weights)²) / Σ i, w i

with `ℓ` half the squared error (`sqLoss`), the logistic loss `softplus o - y o`
(`binLoss`) or the softmax cross-entropy `log Σ exp o - Σ y o` (`mnLoss`).
Biases are not penalised. This is scikit-learn's objective (the default value of `alpha` is not scikit-learn's; it is a choice made on real data and no theorem depends on it). Predictors, and a
continuous outcome, are standardised first; that is a change of the first and
last layer (below).

* `solver = "lbfgs"`: all rows at every step. Direction `-H g` from the
  two-loop recursion over the last `memory` pairs (step, change in gradient),
  starting matrix `γ I` with `γ = sᵀy / yᵀy` of the newest pair (`1` with no
  pair); trial step `1` (`min (1, 1 / ‖g‖)` with no pair), halved up to 30
  times until `f (x + t d) ≤ f x + 1e-4 t gᵀd`; a new pair is kept when
  `yᵀs > 1e-10 yᵀy`; stop when `(f_old - f_new) / max (|f_old|, |f_new|, 1) ≤ tol`,
  when the gradient is zero, when no trial step passes, or at `max_iter`.
* `solver = "adam"`: mini-batches of `batch_size` rows in a shuffled order
  (the objective above over the rows of the batch), every parameter updated by
  `adamStep`; stop when the mean objective of an epoch has not improved by
  `tol` for more than `n_iter_no_change` epochs in a row, or at `max_iter`
  epochs.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `Layer`, `Net K n m hs` | a layer; a network | `$weights`, `$biases`; the parameter vector of the engine |
| `Layer.lin`, `eval σ N a` | the affine map of a layer; the output of the network | `forward()` in `mlp_kernels.h`; `mlp_predict_cpp()`; `predict(type = "link")` |
| `back σ σ' N a δ` | the backward pass for one row: derivatives for every weight and bias, and for the input | `backward()` |
| `tan σ σ' N D a da` | the forward-mode derivative of the output along a direction | not computed by the code; used in the proofs |
| `dot`, `dotW`, `sqW`, `line`, `add`, `scale`, `wpart`, `sumNet` | inner product, penalty, `N + t D` and the operations the gradient is built from | the accumulation in `lane()` and `objgrad()` |
| `obj σ ℓ α w x y N`, `grad σ σ' dℓ α w x y N` | the objective and the gradient the code returns | `objgrad()`, `mlp_grad_cpp()`, `$loss` |
| `relu`, `relu'`, `NoKink` | the ReLU, the derivative the code uses (0 at the kink), "no hidden unit is exactly at zero" | `activation = "relu"` |
| `sqLoss`/`sqDelta`, `binLoss`/`binDelta`, `mnLoss`/`mnDelta`, `lse`, `softmax` | the three losses with their derivative in the output | `mlp_loss_delta()`; `predict(type = "response")` |
| `inAffine`, `outAffine`, `inPerm`, `collapse` | an affine change of the inputs or outputs folded into the first or last layer; reordered inputs; the network as one layer | `coef(standardized = FALSE)` |
| `vdot`, `twoLoop γ ps q`, `Hop γ ps`, `direction`, `push` | the two-loop recursion, the matrix it multiplies by, the search direction, the memory update | the L-BFGS loop of `mlp_fit_cpp()` |
| `Armijo`, `backtrack ok k t` | the sufficient-decrease test and the backtracking line search | the line search |
| `adamM`, `adamV`, `adamStep` | Adam's two running averages and the change of one parameter | the Adam loop |

## What is proved

The network (`Net.lean`), over any commutative ring or field

| Theorem | Statement |
|---|---|
| `adjoint`, `adjoint_param` | **back-propagation is the transpose of the forward-mode derivative**: `⟨back, D⟩ + ⟨back_input, da⟩ = ⟨δ, tan⟩` for every direction `D` of the parameters and `da` of the input |
| `dot_grad` | the inner product of the accumulated gradient with any direction, in terms of `tan` |
| `outBias_grad`, `sum_delta_eq_zero` | the output-bias entries of the gradient are the weighted mean of `δ`; where the gradient vanishes, residuals add up to zero (squared error) and fitted and observed class shares agree (logistic, softmax) |
| `eval_inAffine`, `eval_outAffine` | **standardising is a change of variables**: the network on `(x - μ) / s` is a network on `x` with a changed first layer, and rescaling the output is a changed last layer |
| `eval_permHidden`, `eval_inPerm` | hidden units can be reordered without changing the function (the weights are not identified) |
| `eval_rescale` | when `σ (c x) = c σ x`, what goes into a hidden unit can be multiplied by `c` and what comes out divided by it |
| `eval_identity` | with the identity activation the network is one affine map (`collapse`) |

Activations and losses (`Loss.lean`)

| Theorem | Statement |
|---|---|
| `relu_mul`, `eval_rescale_relu` | `relu (c x) = c relu x` for `c ≥ 0`: the units of a ReLU network can be rescaled by any positive factors |
| `eval_signflip_tanh` | the units of a `tanh` network can have their signs flipped |
| `softmax_pos`, `softmax_sum`, `softmax_le_one` | the class probabilities are positive and add up to one |
| `softmax_shift`, `lse_shift` | adding a constant to every output changes nothing (the code subtracts the largest output before `exp`) |
| `softmax_le_iff` | the most probable class is the one with the largest output (`predict(type = "class")`) |
| `softmax_two`, `lse_two`, `binLoss_eq_mnLoss` | two classes with outputs `0` and `η` are the logistic model |
| `mnLoss_eq` | the cross-entropy is minus the weighted log-probabilities |
| `sqLoss_nonneg`, `binLoss_nonneg`, `mnLoss_nonneg`, `le_lse` | no loss is negative, so the objective is bounded below by zero |

The gradient (`Deriv.lean`), over the reals

| Theorem | Statement |
|---|---|
| `hasDerivAt_eval` | `tan` is the derivative of the output when parameters and input move |
| `hasDerivAt_sqW` | the derivative of the penalty |
| `lossDeriv_sq`, `lossDeriv_bin`, `lossDeriv_mn` | `sqDelta`, `binDelta`, `mnDelta` ("fitted minus observed") are the derivatives of the three losses in the output |
| `hasDerivAt_relu`, `hasDerivAt_tanh`, `hasDerivAt_sigmoid`, `hasDerivAt_softplus` | the derivatives of the activations in the form the code computes them (`1 - tanh²`, `s (1 - s)`); the ReLU away from zero |
| `hasDerivAt_obj` | **the backward pass returns the gradient of the objective**: for every direction `D`, `d/dt obj (N + t D)` at `t = 0` is `⟨grad N, D⟩`, whenever the activation has the derivative the code uses at every pre-activation that occurs (`Smooth`) |
| `smooth_of_forall`, `smooth_relu` | that condition always holds for `tanh`, logistic and identity, and holds for the ReLU when no hidden unit is exactly at zero for any row (`NoKink`) |
| `hasDerivAt_obj_relu_sq`, `_bin`, `_mn` | the three models with the ReLU |

L-BFGS (`Lbfgs.lean`), over any ordered field

| Theorem | Statement |
|---|---|
| `twoLoop_eq` | **the two-loop recursion multiplies by the BFGS matrix** `H⁺ = (I - ρ s yᵀ) H (I - ρ y sᵀ) + ρ s sᵀ` built from `γ I`, without forming it |
| `Hop_secant` | `H y = s` for the newest pair |
| `Hop_symm`, `Hop_add`, `Hop_smul` | `H` is linear and symmetric |
| `Hop_pos`, `Hop_quad` | with `γ > 0` and `yᵀs > 0` for every pair, `vᵀ H v > 0` for `v ≠ 0` |
| `push_pos`, `gamma_pos` | the memory update keeps only pairs with `yᵀs > 0`, at every iteration, and the code's `γ` is positive |
| `descent` | **every direction points downhill**: `gᵀ(-H g) < 0` when `g ≠ 0` |
| `armijo_decrease` | an accepted step lowers the objective, strictly |
| `backtrack_spec`, `backtrack_none` | the line search returns the first trial step `t / 2^i` that passes; when it fails, every trial step failed |

Adam (`Adam.lean`)

| Theorem | Statement |
|---|---|
| `adamM_append`, `adamV_append`, `adamM_const`, `adamV_const`, `adam_first` | the recursions; for a constant gradient `m = (1 - β₁^t) g` and `v = (1 - β₂^t) g²`, which is what the step divides out |
| `adamV_nonneg`, `adamM_nonneg` | `v ≥ 0`; `m ≥ 0` when every gradient was |
| `adamStep_first` | with `eps = 0` the first step is exactly `lr` against the sign of the gradient |
| `adamStep_zero`, `adamStep_zeros` | a parameter whose gradients were all zero does not move |
| `adamStep_nonpos` | the step goes against the gradients when they agree in sign |
| `adamM_scale`, `adamV_scale`, `adamStep_scale` | with `eps = 0`, multiplying the loss by a constant does not change the step |

Worked examples (`Golden.lean`, generated by `golden/mlp.py`)

| Example | Data |
|---|---|
| `exA` | ReLU network 2-2-1, four weighted rows, `α = 1/2`: no unit at the kink, outputs, objective `2237/720`, every entry of the gradient, the backward pass of one row |
| `exB` | ReLU network 2-2-2-2 (two hidden layers, two outputs), three weighted rows, `α = 1/3`: the same |
| `exL` | an L-BFGS direction from two pairs in three dimensions, and that it is downhill |
| `exT` | a line search on `x²` accepted at the fourth trial step, `1/8` |
| `exM` | Adam's two averages after four gradients |

## What is not proved, only tested

Lean does not read the C++ or R code. The link is
`tests/testthat/test-lean-mlp.R`:

* The engine must reproduce `exA` and `exB` (outputs, objective, gradient, the
  backward pass of one row), and the R copies of the definitions must
  reproduce all five examples.
* `mlp_grad_cpp()` and `mlp_predict_cpp()` must agree with line-by-line R
  copies of `eval`, `back`, `obj` and `grad` for every family and activation,
  with weights, a repeated row, a row of weight zero, no hidden layer, one and
  two hidden layers, and on a mini-batch.
* `mlp_fit_cpp()` must agree with the two training loops written in R from the
  copies of `twoLoop`, `direction`, `push`, `backtrack` and `adamStep`: same
  number of iterations, same stopping status, same objective at every
  iteration and the same final weights, for the three families, two memory
  sizes, with and without shuffling (the shuffled row orders are read from
  the engine with `mlp_perm_cpp()`).
* `hasDerivAt_obj` and `adjoint` are checked against finite differences;
  `descent` and `armijo_decrease` on every iteration of the fits;
  `outBias_grad` and `sum_delta_eq_zero` at a starting point and at a fit; the
  BFGS matrix facts, the softmax and Adam facts and all symmetries
  numerically.
* `coef()` must return a network that reproduces `predict()` on the raw data
  (`eval_inAffine`, `eval_outAffine`), and `$loss` must be `obj` in the
  standardised units.
* The result must be the same bits on any number of threads and on the
  default and the AVX2 build of the engine.

## Out of scope

* **Convergence, and the quality of the point reached.** The objective is not
  convex. What is proved is that every L-BFGS step lowers it and that its
  gradient is computed correctly, not that a minimum is reached, that it is a
  global one, or anything about Adam's path (Adam is not a descent method).
* **The ReLU at the kink.** Where a hidden unit is exactly zero the objective
  has no derivative and `hasDerivAt_obj` does not apply; the code uses `0`
  there. With the other activations there is no such exception.
* That the line search finds a step (it does for a smooth objective and a
  descent direction, by Taylor's theorem; not formalised). The code reports
  `status = 2` when it does not.
* Statistics: consistency, rates, what early stopping does to the fit.
* Floating-point rounding, and the order in which the engine adds the rows
  (in lanes, up to sixteen rows at a time): the tests compare to `1e-12` or so, and the
  training loops to `1e-7` after a dozen iterations, because rounding
  differences grow along a path. The engine's stable forms of `softplus`, the
  logistic function and the softmax are the same functions (`softmax_shift`)
  but are not separately proved.
* The starting weights (Glorot and Bengio's uniform rule, drawn in R) and the
  shuffling generator are inputs to the specification.
* Factor encoding, missing values, the formula interface, `print()`.

## Sources

* Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
  representations by back-propagating errors. *Nature* 323, 533-536.
* Liu, D. C. and Nocedal, J. (1989). On the limited memory BFGS method for
  large scale optimization. *Mathematical Programming* 45, 503-528. Nocedal,
  J. and Wright, S. J. (2006). *Numerical Optimization*, 2nd ed., algorithm
  7.4 (the two-loop recursion) and section 3.1 (backtracking).
* Kingma, D. P. and Ba, J. (2015). Adam: a method for stochastic
  optimization. *ICLR*.
* Glorot, X. and Bengio, Y. (2010). Understanding the difficulty of training
  deep feedforward neural networks. *AISTATS*.
* Pedregosa, F. et al. (2011). Scikit-learn: machine learning in Python.
  *JMLR* 12, 2825-2830 (the objective, the defaults and Adam's stopping rule
  follow `MLPRegressor` and `MLPClassifier`).

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/mlp.py  # regenerates RR/Mlp/Golden.lean and tests/testthat/data/lean-mlp-golden.R
```
