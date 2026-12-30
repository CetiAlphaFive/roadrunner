# `bart()` in Lean

A formal specification of the sampler behind `bart()` (R/bart.R, src/bart.cpp),
in `RR/Bart/` (namespace `RR.Bart`). It reuses the tree type, routing and leaf
partition of `RR/Cart/Tree.lean` and the bins of `RR/Boost/Basic.lean`.

`bart()` is a Markov chain Monte Carlo sampler. Lean proves nothing about the
random numbers. What it proves is **the algebra that makes the sampler target
the right posterior**: the conditional distribution and the marginal
likelihood of a leaf, the prior of a tree, the acceptance ratio of every move
as the C++ computes it, the draw of the residual variance, and the scaling of
the response. Densities are explicit functions; a Gaussian quantity is
written as a rational prefactor (under a square root) and a rational
exponent, so everything up to `sqrt`, `exp` and `log` is stated over an
arbitrary ordered field and runs on exact rational numbers.

Covered: numeric predictors without missing values, `family = "gaussian"`
(with weights) and the parts of `"binomial"` named below, both proposals.
Not covered: `na.action = "na.learn"` and `encoding = "native"` (see "Out of
scope").

## The method, as the code computes it

* **Scale.** Gaussian: `scale = max(y) - min(y)` (1 for a constant response),
  `shift = min(y) + scale/2`; the sampler sees `(y - shift)/scale`, in
  `[-1/2, 1/2]`, and a stored value `f` is returned as `shift + scale * f`.
  Binomial: no scaling.
* **Priors.** A leaf value is `N(0, tau)` with `tau = (c / (k sqrt(n.trees)))²`,
  `c = 1/2` (gaussian) or `3` (binomial). The residual variance is
  `nu lambda / chisq(nu)` with `nu = sigdf` and
  `lambda = (sigest/scale)² qchisq(1 - sigquant, nu) / nu`. A node at depth `d`
  that can be split (a predictor has a cut left there and `d < max.depth`)
  is split with probability `q d = base (1 + d)^(-power)`; the rule is uniform
  over the predictors with a cut left, then over that predictor's cuts.
* **Cuts.** A predictor is binned: the bin of a value is the number of cut
  points strictly below it. The rule `(v, c)` sends a row left when its bin is
  at most `c`. A node may use the cuts `lo ≤ c < hi` of a predictor; the left
  child of `(v, c)` has `hi = c`, the right child `lo = c + 1`. Which cuts are
  available depends on the rules above a node, never on the rows.
* **One sweep** visits every tree once. For tree `j`, with `e` the residual
  of the whole fit, the partial residual is `e` plus the tree's own value. A
  leaf with weight sum `sw` and partial residual sum `sr` has marginal
  likelihood `sqrt(s2/d) exp(tau sr² / (2 s2 d))`, `d = s2 + tau sw`, up to
  factors common to all trees. One move is proposed and accepted with
  probability `min(1, a)`:
  * a single-leaf tree always proposes a grow; otherwise grow has probability
    0.25, prune 0.25, and the rest is "change" (classical proposals) or "cut"
    (0.35) and "switch" (0.15) (likelihood proposals);
  * **grow** a leaf drawn uniformly from the `nG` leaves that can be split:
    `a = [p_prune / nW'] / [p_fwd / nG] * q/(1 - q) * W / m(leaf)`, where `nW'`
    is the number of parents of two leaves after the move, `p_fwd` is 1 for a
    single-leaf tree and `p_grow` otherwise, and `W` is
    `m(left) m(right) P(left stays a leaf) P(right stays a leaf)` of the rule
    drawn (classical: predictor and cut uniform) or the average of that over
    the cuts of the predictor drawn (likelihood: the cut is then drawn in
    proportion to it);
  * **prune** a parent of two leaves drawn uniformly: the reciprocal;
  * **change** (classical): a new rule drawn as in grow, `a = W(new)/W(old)`;
  * **cut** (likelihood): the cut is redrawn in proportion to its weight and
    always accepted; **switch**: another predictor `v'` drawn uniformly and a
    cut in proportion, `a = [S(v')/C(v')] / [S(v)/C(v)]` with `S` the sum of
    the weights and `C` the number of cuts.
  * A proposal with a child of fewer than `min.leaf` rows is rejected
    (classical) or has weight 0 (likelihood).
  Then every leaf value is drawn from `N(tau sr / d, s2 tau / d)`.
* **After the sweep**, gaussian: `s2 = (nu lambda + Σ w e²) / chisq(nu + n)`.
  Binomial: `s2 = 1`, and each latent value is redrawn as `f + t` (`y = 1`) or
  `f - t` (`y = 0`), `t` a standard normal draw conditioned to be above
  `-offset - f`, respectively `f + offset`.
* **Prediction.** A draw at a row is the sum of the leaf values the row
  reaches, mapped back by `shift + scale * f` (gaussian) or `Phi(offset + f)`
  (binomial); the point prediction is the mean over the draws.

## What is defined

| Lean | Meaning | In the package |
|---|---|---|
| `sw`, `sr`, `srr` | a leaf's sums of `w`, `w r`, `w r²` | `sw`, `leaf_sr` |
| `quad` | `Σ w (r - mu)²/s2 + mu²/tau` | |
| `muMean`, `muVar` | mean and variance of the conditional distribution of a leaf value | `bart_draw_mu` |
| `mlPre`, `mlExp`, `marg`, `logm` | prefactor (squared), exponent, value and code form of the marginal likelihood of a leaf | `bart_logm` |
| `splitPre`, `splitExp` | the same for the ratio "split" against "one leaf" | the likelihood lines of `la` |
| `normalPdf`, `jointPdf`, `common`, `fullMarg` | the densities, the factors `bart_logm` drops, the whole marginal likelihood | |
| `yScale`, `yShift`, `toScaled`, `fromScaled` | the scaling of the response and its inverse | R/bart.R, `bart_predict_cpp` |
| `leafVar`, `lambdaOf` | `tau` and `lambda` | R/bart.R |
| `sicKernel`, `likKernel`, `postScale`, `drawS2` | the scaled inverse chi-squared kernel, the likelihood of the variance, the scale of the conditional, the code's draw | `bart_draw_s2` |
| `Rule`, `BTree`, `goesLeft`, `treeFit`, `forestFit`, `respDraw`, `postMean` | rules, trees, the value of a tree, of a draw, on the response scale, the mean over draws | `BartStore`, `bart_predict_cpp` |
| `resid`, `partialResid` | the residual of the fit; of the fit without one tree | `S.e` |
| `MinLeafOK`, `StatsOK`, `ResidOK` | invariants of the state (stated) | |
| `latent` | the new latent value of a probit fit | `bart_draw_latent` |
| `Box`, `Box.left`, `Box.right`, `Box.ncuts`, `Box.navail`, `Box.Valid` | the cuts a node may use | `bart_ranges`, `bart_var_range`, `navail` |
| `subAt`, `replaceAt`, `boxAt`, `Setup.rowsAt` | the subtree, cuts and rows at the end of a path; a tree with a subtree replaced | |
| `isNog`, `numNog`, `parentNog`, `Setup.numGrow` | parents of two leaves and their count `nW`; leaves that can be split, `nG` | `is_nog`, `nog_list`, `grow_list` |
| `Setup` | `q`, the number of predictors, `max.depth`, the bins, the marginal likelihood `m` of a set of rows | `BartPar`, `BartData` |
| `Setup.Growable`, `leafPrior`, `rulePrior`, `prior`, `lik`, `target` | the prior of a tree, the product of its leaves' marginal likelihoods, their product | `bart_growable`, `bart_lleaf`, `lsplit`, `lnosplit` |
| `Setup.splitW`, `SizeOK`, `cutW`, `cutSum` | weight of a rule; of a cut in the scored sampler; their sum | `BartCuts::score` (`wt`, `wsum`) |
| `growRatio`, `pruneRatio`, `changeRatio`, `switchRatio`, `pFwd` | the acceptance ratios, as the code computes them | `la` in `bart_mh_tree_uniform`, `bart_mh_tree_scored` |
| `gaussSetup` | the setup with `m = marg` of the leaf's sums | |

## What is proved

A leaf (`Leaf.lean`)

| Theorem | Statement |
|---|---|
| `complete_square` | **`Σ w (r - mu)²/s2 + mu²/tau = (mu - muMean)²/muVar + Σ w r²/s2 - 2 mlExp`**, constant included |
| `muVar_eq_inv_precision`, `muMean_eq_precision_form`, `muMean_eq_shrunk_mean` | the code's expressions are the textbook `1/(sw/s2 + 1/tau)` and `(sr/s2)/(sw/s2 + 1/tau)`; the mean is the leaf's mean residual shrunk towards 0 |
| `quad_min` | the conditional mean maximises the joint density |
| `joint_eq_marg_mul_posterior` | **the joint density of the residuals and the leaf value is `fullMarg` times the `N(muMean, muVar)` density**, for every value: the leaf value is drawn from the right distribution and `fullMarg` is the likelihood with the value integrated out (given that a normal density integrates to one) |
| `logm_eq_log_marg` | the code's `bart_logm` is `log marg` |
| `common_union`, `fullMarg_split` | **the terms `bart_logm` drops (`n log(2 pi s2)`, `Σ w r²`, the weights) cancel between a leaf and its two children** |
| `log_split_ratio` | **`logm(left) + logm(right) - logm(leaf)` is the log of the ratio of marginal likelihoods, and equals `1/2 log(splitPre) + splitExp`** |
| `cut_exponent`, `cut_weight_eq` | **the weight the scored sampler computes for a cut, `s2 sqrt(1/(dl dr)) exp(...)`, is `marg(left) marg(right)`** |
| `mlPre_eq`, `mlExp_eq`, `mlPre_pos`, `mlPre_le_one`, `mlExp_nonneg`, `empty_leaf` | the prefactor is `muVar/tau`, the exponent `muMean²/(2 muVar)`; ranges; an empty leaf has likelihood 1 and its value is drawn from the prior |

Scale and prior settings (`Scale.lean`)

| Theorem | Statement |
|---|---|
| `fromScaled_toScaled`, `toScaled_fromScaled` | the two maps are inverse |
| `toScaled_lo_hi`, `toScaled_mem`, `toScaled_const` | the scaled response is in `[-1/2, 1/2]` with both ends attained; a constant response becomes `-1/2` |
| `toScaled_affine`, `fromScaled_affine` | **`y → a y + b`, `a > 0`, gives the sampler the same numbers, and the same output maps back to `a` times the old prediction plus `b`** |
| `toScaled_affine_neg` | with `a < 0` the sampler sees the numbers with the opposite sign |
| `leafVar_sum`, `leafVar_eq_code` | the sum of `n.trees` leaf values has prior variance `(c/k)²`; the code's expression is `leafVar` |
| `prior_below_iff` | **a prior draw of the variance is below `(sigest/scale)²` exactly when the chi-squared draw is above the quantile**: the calibration puts probability `sigquant` there |

The residual variance (`Sigma.lean`)

| Theorem | Statement |
|---|---|
| `sigma_conjugate` | **prior kernel x likelihood = the kernel with `nu + n` degrees of freedom and scale `(nu lambda + sse)/(nu + n)`**, powers and exponents |
| `drawS2_eq`, `drawS2_prior` | the code's draw is `(nu + n) postScale / chisq(nu + n)`; with no data it is a prior draw |
| `prod_normalPdf_eq` | the likelihood of residuals `N(0, s2/w)` is a constant times `likKernel` with `n` rows and `sse = Σ w e²` |

The sum of trees and the state (`Model.lean`)

| Theorem | Statement |
|---|---|
| `goesLeft_iff` | "bin ≤ c" is "x ≤ cut c" |
| `forestFit_cons`, `forestFit_append`, `forestFit_perm`, `treeFit_congr` | a draw is the sum of its trees, in any order, and depends on a row only through the outcomes of the rules |
| `partialResid_eq`, `leafSr_eq` | **the residual sum of a leaf as the code computes it (`Σ w e` plus value times weight) is the sum of the partial residuals** |
| `resid_update`, `partialResid_update` | replacing a tree changes the residual by (old value) - (new value) and leaves that tree's partial residual unchanged |
| `sum_fit_eq_leaves`, `sum_card_leaves`, `numLeaves_le_of_minLeafOK` | sums over rows are sums over leaves; with `min.leaf` rows per leaf a tree has at most `n / min.leaf` leaves |
| `latent_sign` | the latent value is above `-offset` exactly for `y = 1` |

The prior of a tree and the counts (`Prior.lean`)

| Theorem | Statement |
|---|---|
| `Box.navail_left`, `Box.navail_right` | **`nav_l`, `nav_r` of the code**: a child loses a predictor exactly at the first (left) or last (right) cut |
| `prior_replaceAt`, `lik_replaceAt`, `numGrow_replaceAt` | replacing a subtree changes prior, likelihood and `nG` only by the factors of that subtree |
| `target_grow` | **the target of a tree with one more split**: `target(t') (leafPrior m(leaf)) = target(t) (q rulePrior splitW)` |
| `numNog_grow` | **`nW_new = nW + 1 - [the leaf's parent is a parent of two leaves]`** |
| `numGrow_grow`, `numGrow_pos` | **`nG_new = nG - [left can be split] - [right can be split] + 1`** for the prune; `nG ≥ 1` when a leaf can be split |
| `numNog_eq_zero_iff_nil`, `numNog_pos_of_subAt` | a tree is a single leaf exactly when `nW = 0` |
| `replaceAt_replaceAt`, `subAt_replaceAt`, `boxAt_replaceAt`, `rowsAt_replaceAt` | a grow and the prune of the new node undo each other and see the same node |

The moves (`Moves.lean`). Each `*_mh` theorem is the Metropolis-Hastings
equation `a target(T) P(T → T') = target(T') P(T' → T)` for the code's ratio
`a`, the target above and the proposal probabilities the code uses.

| Theorem | Statement |
|---|---|
| `detailed_balance` | that equation gives `target(T) P(T → T') min(1, a) = target(T') P(T' → T) min(1, 1/a)` |
| `grow_uniform_mh` | **classical grow** |
| `grow_scored_mh` | **likelihood grow: the ratio with the average weight `S(v)/C(v)` is right for every cut that can be drawn** (and does not depend on it) |
| `growRatio_mul_pruneRatio`, `pruneRatio_eq_inv`, `grow_prune_code`, `prune_sees_same_node` | **the prune ratio is the reciprocal of the grow ratio, with the counts and `p_rev` as the code computes them on the other tree**, for both proposals |
| `cut_gibbs` | **the cut move is a Gibbs step**: among cuts of the same predictor the target is proportional to the weight |
| `switch_mh` | **switch** |
| `change_uniform_mh` | **classical change** |
| `leafPrior_left`, `leafPrior_right` | the prior factor of a child as the code computes it (`gl`, `gr`, `pf`, `one_less`) |

The Gaussian target (`Gauss.lean`)

| Theorem | Statement |
|---|---|
| `fullLik_eq` | **the product of whole marginal likelihoods over the leaves is `common`(all rows) times the product of `marg`s**: the dropped terms are the same for every tree |
| `lik_eq_sqrt_exp`, `gauss_lik_eq` | the likelihood of a tree is `sqrt(Π mlPre) exp(Σ mlExp)` |
| `gauss_m_pos` | the marginal likelihoods are positive, as the move theorems require |

Worked examples (`Golden.lean`, written by `golden/bart.py`), each proved from
the definitions by `decide +kernel`:

* `exL`: a leaf of 5 weighted rows: sums, conditional mean and variance,
  prefactor and exponent, both sides of the completed square.
* `exP`: a split of 6 rows: `splitPre`, `splitExp`, the children's
  conditional distributions.
* `exS`: scaling, its inverse and its invariance; the default leaf
  variances `1/3200` and `9/800`; one draw of the variance.
* `exT`: 8 rows, 2 predictors (3 cuts, 1 cut), one tree, `max.depth = 2`,
  `min.leaf = 2`: **all 22 trees** with prior, likelihood (prefactor,
  exponent), `nG`, `nW`; the weights of the cuts at the root; four grow moves
  with the rational part of the ratio, the reverse prune, and the likelihood
  part.
* `exU`: 8 rows, 2 predictors with one cut each, `max.depth = 3`: all 9
  trees; leaves with no predictor left have prior factor 1.

## Found while doing this

**No error in the acceptance ratios.** Every ratio in `bart_mh_tree_uniform`
and `bart_mh_tree_scored` (numeric predictors, no missing values) satisfies
the Metropolis-Hastings equation for the documented prior; the likelihood
proposal's ratio, the average weight of the predictor's cuts, is the correct
one. The C++ sampler reproduces the transition probabilities these ratios
imply (see below). Things worth knowing:

* **A constant response is not centred.** The scale is 1 and the shift is
  the value plus one half, so the sampler sees `-1/2` everywhere and the
  leaf prior, centred at 0, sits half a unit above the data. With 30 rows of
  `y = 2` the fitted values were 2.00 to 2.06 and the `sigma` draws about
  0.16 (the fallback `sigest = 1`). Harmless for real data; `toScaled_const`.
* **The move probabilities are not documented**: 0.25 grow, 0.25 prune, 0.5
  change (classical) or 0.35 cut and 0.15 switch (likelihood); a single-leaf
  tree always proposes a grow. They can be set through `...` (`p.grow`,
  `p.prune`, `p.cut`).
* **`max.depth` above 60 is silently lowered to 60** in `bart_setup`.
* The help page describes `k` through "half the range of the response",
  which is the gaussian case; for `family = "binomial"` the constant is 3
  (`tau = (3 / (k sqrt(n.trees)))²`).
* `min.leaf` restricts the target: the chain lives on trees whose leaves all
  hold `min.leaf` rows, with the prior renormalised there. Cuts that
  separate no row are part of the prior (they count in `C(v)`) but cannot be
  taken when `min.leaf ≥ 1`.
* The leaf values of a tree whose move was rejected are still redrawn, from
  the sums of the same pass.
* **Row order.** A gaussian fit uses the rows only through sums over leaves,
  so with the same seed a permutation of the rows gives the same chain up to
  rounding (observed: 7e-15 after 2,000 sweeps; a rounding difference could
  in principle flip an acceptance and separate two chains). A binomial fit
  is **not** invariant: the latent values are drawn row by row from the
  stream, so permuted rows get different draws (fitted probabilities
  differed by up to 0.25 in a check). Neither statement is in the Lean, which
  has no model of the stream; the gaussian one is tested on a short chain.
* Affine invariance (`toScaled_affine`) holds bit for bit in the tests only
  because `a y + b` and `a * sigest` are exact there; in general it holds up
  to rounding, which a long chain can amplify.

## Not proved, only tested

`tests/testthat/test-lean-bart.R`, single-threaded and seeded. R copies of
the Lean definitions (same names, prefix `lf_`) reproduce every worked
example. How strongly each part of the C++ is tied to the specification:

* **Acceptance ratios, proposal probabilities, tree prior, marginal
  likelihood: strong, but statistical.** The C++ has no entry point that
  returns a ratio. For `exT` and `exU` the R copies give the exact
  transition matrix of the chain on the trees (one tree, so one move per
  sweep; `sigdf = 1e10` holds sigma fixed). The test checks that this matrix
  satisfies detailed balance for the Lean target to 1e-15, and then that
  150,000 sweeps of the C++ have (a) no transition of probability zero, (b)
  every transition count within 5 standard errors of its binomial
  expectation (about 100 cells per run, each an acceptance probability), and
  (c) visit frequencies within 5 standard errors computed from the matrix.
  Both proposals; `exT` also with weights. Deliberate errors in the R copy
  (the average weight replaced by the sum, `p_rev`, `nW_new`, the rule
  prior, the leaf prior, the switch ratio) all fail these checks; an error
  below about one percent in a ratio would not be seen.
* **Leaf draws: strong, statistical.** In the same runs every stored leaf
  value, standardised by `muMean` and `muVar`, must have mean 0, variance 1
  and 95% coverage to 5 standard errors (about 400,000 values per run).
* **Sigma draw and prior calibration: strong, statistical.** With a
  predictor that has no cut the tree stays a single leaf; mean, quantiles of
  the sigma draws and the mean leaf value are compared with the exact
  posterior by one-dimensional integration of
  `sicKernel * likKernel * marg` (with and without weights; `lambda` from
  `lambdaOf` and `qchisq`). The quantile function itself is R's.
* **Probit: moderate.** The same single-leaf design: the draws of the leaf
  value must match the exact posterior
  `Phi(offset + mu)^n1 Phi(-offset - mu)^n0 N(mu; 0, tau)` (mean, standard
  deviation, mean probability). The latent values are not returned, so the
  sign invariant is tested on the R copy only. Probit fits with trees that
  change are tested for structure and prediction only.
* **Stored trees and prediction: exact.** On random data (ties, weights,
  both proposals, quantile cuts, both families) every stored rule uses a cut
  available in its node, no tree exceeds `max.depth`, every leaf holds
  `min.leaf` training rows, `varcount` is the count of the stored rules, and
  `predict(type = "draws")`, `predict()`, `fitted.values` and
  `linear.predictors` equal the Lean `respDraw` / `postMean` of the stored
  trees to 1e-10, at new rows on cut points and outside the range too.
* **Not observable, so not tested against the C++**: the cached leaf counts
  and weights (`StatsOK`), the residual cache between sweeps (`ResidOK`; its
  consequence `fitted.values = mean of the draws` is tested), the pending
  residual update, and the histogram arithmetic of the scored sampler.
* The cut points (`.bart_cuts`: midpoints, even spacing, quantiles) are not
  in the Lean; the tests take them from the fit and check only the binning.
* The random number generators (xoshiro256**, polar normal, Marsaglia-Tsang
  gamma, Robert's truncated normal) are tested only through the distributions
  above. That a normal density integrates to one, and that
  `nu scale / chisq(nu)` has the scaled inverse chi-squared density, are
  taken as known.
* Floating point throughout.

## Out of scope

* Convergence, mixing, and any statement about the random stream. Detailed
  balance of each move is proved; that the chain is irreducible, and the
  composition of the moves over the trees and with the sigma and latent
  draws into one Gibbs sweep, is standard and not formalised.
* `na.action = "na.learn"`: rules with a direction for missing values (the
  rule count of such a predictor is doubled and the direction is a fair
  coin), indicator attributes, `mdir`, prediction of missing values.
* `encoding = "native"`: categorical rules, the exact and the guided
  proposal (`BartCatRules`) and its correction. This is the part of the
  sampler most in need of the same treatment: the guided proposal is not the
  prior and its ratio is corrected by hand.
* Several chains, thinning and burn-in, `keep.trees`, threads and the claim
  that a fit is the same for every thread count; `predict()` intervals;
  `tune`; the formula interface and factor encodings; `sigest` from least
  squares.
* The probit model beyond the single-leaf posterior and the sign statement.

## Checking

```sh
cd dev/lean/core
lake build
python3 golden/bart.py     # regenerates RR/Bart/Golden.lean and the R golden file
```

No `sorry`, no `native_decide`, no added axiom: `#print axioms` on the main
theorems shows only `propext`, `Classical.choice` and `Quot.sound`.
