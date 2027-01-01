# Package index

## Tuning: rr_tune()

Hyperparameter search for every learner: grid, random, Sobol, TPE,
Gaussian process, random forest and Hyperband, with early dropping of
poor settings. Also `tune =` in the fitters and `tune.control =` in
meep().

- [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
  : Tune the settings of a learner
- [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  : How to tune
- [`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md)
  : The default search space of a learner
- [`rr_num()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  [`rr_int()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  [`rr_cat()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
  : Search spaces for tuning
- [`plot(`*`<rr_tune>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.rr_tune.md)
  : Plot a search

## MARS: ares()

Fast MARS with GCV / CV pruning, tuning, bagging, weights, families, and
prediction intervals.

- [`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
  : Fast Multivariate Adaptive Regression Splines

- [`predict(`*`<ares>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.ares.md)
  :

  Predictions from an `ares` fit

- [`print(`*`<ares>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.ares.md)
  :

  Print method for `ares` fits

- [`summary(`*`<ares>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ares.md)
  [`print(`*`<summary.ares>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ares.md)
  :

  Summary method for `ares` fits

- [`plot(`*`<ares>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.ares.md)
  :

  Diagnostic plots for an `ares` fit

## KRLS: krls()

Kernel Regularized Least Squares with closed-form LOO lambda selection
and marginal effects.

- [`krls()`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  [`predict(`*`<krls_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/krls.md)
  : Kernel Regularized Least Squares

- [`plot(`*`<krls_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.krls_rr.md)
  : Diagnostic plot for KRLS fits

- [`slim_krls()`](https://cetialphafive.github.io/roadrunner/reference/slim_krls.md)
  : Strip heavy fields off a KRLS fit

- [`unslim_krls()`](https://cetialphafive.github.io/roadrunner/reference/unslim_krls.md)
  :

  Undo
  [`slim_krls()`](https://cetialphafive.github.io/roadrunner/reference/slim_krls.md)
  (placeholder)

- [`get_landmarks()`](https://cetialphafive.github.io/roadrunner/reference/get_landmarks.md)
  : Extract landmark coordinates from a Nystrom krls fit

## Support vector machines: svm()

Support vector classification and regression with linear, polynomial and
Gaussian kernels, solved exactly.

- [`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
  [`fitted(`*`<svm_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
  : Support vector machines
- [`predict(`*`<svm_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.svm_rr.md)
  : Predictions from a support vector machine
- [`print(`*`<svm_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.svm_rr.md)
  : Print a support vector machine

## Causal ensemble: meep()

Cross-fitted, stacked ensemble of the package’s base learners (frf,
bart, boosted_trees, enet, lasso, ridge and TabPFN by name; optionally
ranger/dbarts) for DML and causal-forest nuisance estimation, with a
choice of nuisances.

- [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  : Fast cross-fitted causal ensemble

- [`meep_learners()`](https://cetialphafive.github.io/roadrunner/reference/meep_learners.md)
  :

  List the learners
  [`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
  can use and what each can take

- [`predict(`*`<meep>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.meep.md)
  :

  Predict from a fitted `meep` object

- [`plot(`*`<meep>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.meep.md)
  :

  Diagnostic plots for a `meep` cross-fitted ensemble

## Penalized LDA: plda()

Penalized Fisher’s linear discriminant (Witten & Tibshirani 2011) with
L1 and fused-lasso penalties, multi-class, and a cross-validated
penalty.

- [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  : Penalized linear discriminant analysis

- [`predict(`*`<plda>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.plda.md)
  : Predict from a penalized LDA fit

- [`print(`*`<plda>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.plda.md)
  :

  Print method for `plda` fits

- [`summary(`*`<plda>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.plda.md)
  [`print(`*`<summary.plda>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.plda.md)
  :

  Summary method for `plda` fits

- [`plot(`*`<plda>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.plda.md)
  :

  Projection plot for `plda` fits

## Linear models: ols()

Ordinary and weighted least squares with classical and HC robust
standard errors, bagging, and prediction intervals.

- [`ols()`](https://cetialphafive.github.io/roadrunner/reference/ols.md)
  : Ordinary and weighted least squares

- [`predict(`*`<ols>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.ols.md)
  :

  Predictions from an `ols` fit

- [`print(`*`<ols>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.ols.md)
  :

  Print method for `ols` fits

- [`summary(`*`<ols>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ols.md)
  [`print(`*`<summary.ols>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ols.md)
  :

  Summary method for `ols` fits

- [`plot(`*`<ols>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.ols.md)
  :

  Diagnostic plots for an `ols` fit

## Boosted GAM: bgam()

Component-wise P-spline gradient boosting (gamboost-style) with weights,
bagging, and a cross-validated number of steps. Gaussian and binomial
families.

- [`bgam()`](https://cetialphafive.github.io/roadrunner/reference/bgam.md)
  : Component-wise P-spline gradient boosting

- [`predict(`*`<bgam>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.bgam.md)
  :

  Predictions from a `bgam` fit

- [`print(`*`<bgam>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.bgam.md)
  :

  Print a `bgam` fit

- [`summary(`*`<bgam>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.bgam.md)
  [`print(`*`<summary.bgam>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.bgam.md)
  :

  Summarise a `bgam` fit

- [`plot(`*`<bgam>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.bgam.md)
  :

  Plot a `bgam` fit

## Logistic regression: logreg()

Binary logistic regression by IRLS with classical and HC robust standard
errors and bagging.

- [`logreg()`](https://cetialphafive.github.io/roadrunner/reference/logreg.md)
  : Binary logistic regression

- [`predict(`*`<logreg>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.logreg.md)
  :

  Predictions from a `logreg` fit

- [`print(`*`<logreg>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.logreg.md)
  :

  Print method for `logreg` fits

- [`summary(`*`<logreg>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.logreg.md)
  [`print(`*`<summary.logreg>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.logreg.md)
  :

  Summary method for `logreg` fits

- [`plot(`*`<logreg>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.logreg.md)
  :

  Diagnostic plots for a `logreg` fit

## Random forests: frf()

Random forests with the options of ranger and grf’s regression and
probability forests; identical for any number of threads.

- [`frf()`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  [`print(`*`<frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/frf.md)
  : Random forests for classification, regression, probability, quantile
  and survival
- [`frf_many()`](https://cetialphafive.github.io/roadrunner/reference/frf_many.md)
  : Many forests on the same predictors, one per label vector
- [`predict(`*`<frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)
  [`print(`*`<frf.prediction>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)
  : Predict with an frf forest
- [`importance()`](https://cetialphafive.github.io/roadrunner/reference/importance.md)
  [`predictions()`](https://cetialphafive.github.io/roadrunner/reference/importance.md)
  : Variable importance and prediction accessors
- [`timepoints()`](https://cetialphafive.github.io/roadrunner/reference/timepoints.md)
  : Time points of a survival forest
- [`as.data.frame(`*`<frf.prediction>`*`)`](https://cetialphafive.github.io/roadrunner/reference/as.data.frame.frf.prediction.md)
  [`print(`*`<frf_tuning_output>`*`)`](https://cetialphafive.github.io/roadrunner/reference/as.data.frame.frf.prediction.md)
  : Prediction data frames and tuning output
- [`probability_frf()`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md)
  [`predict(`*`<probability_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/probability_frf.md)
  : Probability forest (grf)
- [`quantile_frf()`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
  [`predict(`*`<quantile_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
  [`print(`*`<quantile_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/quantile_frf.md)
  : Quantile forest (grf)
- [`survival_frf()`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
  [`predict(`*`<survival_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
  [`print(`*`<survival_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/survival_frf.md)
  : Survival forest (grf)
- [`multi_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/multi_regression_frf.md)
  [`predict(`*`<multi_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/multi_regression_frf.md)
  [`print(`*`<multi_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/multi_regression_frf.md)
  : Multi-output regression forest
- [`ll_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
  [`predict(`*`<ll_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
  [`print(`*`<ll_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/ll_regression_frf.md)
  : Local linear regression forest
- [`boosted_regression_frf()`](https://cetialphafive.github.io/roadrunner/reference/boosted_regression_frf.md)
  [`predict(`*`<boosted_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/boosted_regression_frf.md)
  [`print(`*`<boosted_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/boosted_regression_frf.md)
  : Boosted regression forest
- [`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md)
  : Forest weights
- [`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
  [`get_leaf_node()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
  [`print(`*`<frf_tree>`*`)`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
  : Retrieve one tree, and the leaf of new rows in it
- [`getTerminalNodeIDs()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)
  [`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)
  : Tree information in ranger's format
- [`split_frequencies()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md)
  [`variable_importance()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md)
  : Split frequencies and split-count variable importance
- [`deforest()`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  [`print(`*`<deforest.frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  [`print(`*`<deforest.quantile_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  [`print(`*`<deforest.survival_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  [`print(`*`<deforest.multi_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  [`print(`*`<deforest.ll_regression_frf>`*`)`](https://cetialphafive.github.io/roadrunner/reference/deforest.md)
  : Remove trees from a forest
- [`merge_forests()`](https://cetialphafive.github.io/roadrunner/reference/merge_forests.md)
  : Merge forests
- [`export_graphviz()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md)
  [`plot(`*`<frf_tree>`*`)`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md)
  [`plot_treeinfo()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md)
  : Plot a tree, or export it as DOT
- [`importance_pvalues()`](https://cetialphafive.github.io/roadrunner/reference/importance_pvalues.md)
  : P-values for variable importance
- [`holdoutRF()`](https://cetialphafive.github.io/roadrunner/reference/holdoutRF.md)
  : Hold-out random forests
- [`csrf()`](https://cetialphafive.github.io/roadrunner/reference/csrf.md)
  : Case-specific random forests
- [`hshrink()`](https://cetialphafive.github.io/roadrunner/reference/hshrink.md)
  : Hierarchical shrinkage

## Random ferns: ferns()

Random ferns classifier (Özuysal et al. 2010; Kursa 2014) with
out-of-bag scores computed during the fit.

- [`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
  : Random ferns classifier
- [`predict(`*`<ferns>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.ferns.md)
  : Predict with a random ferns fit
- [`print(`*`<ferns>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.ferns.md)
  : Print a random ferns fit
- [`summary(`*`<ferns>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ferns.md)
  [`print(`*`<summary.ferns>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.ferns.md)
  : Summarise a random ferns fit

## Ridge, lasso and elastic net: ridge(), lasso(), enet()

Elastic-net penalised logistic regression with a cross-validated lambda
(Friedman, Hastie & Tibshirani 2010); folds fitted in parallel,
identical for any number of threads.

- [`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)
  : Elastic-net regression with a cross-validated lambda

- [`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
  [`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
  : Ridge and lasso regression

- [`predict(`*`<enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.enet.md)
  :

  Predict from an `enet` fit

- [`coef(`*`<enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/coef.enet.md)
  :

  Coefficients of an `enet` fit

- [`print(`*`<enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.enet.md)
  :

  Print an `enet` fit

- [`summary(`*`<enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.enet.md)
  [`print(`*`<summary.enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.enet.md)
  :

  Summarise an `enet` fit

- [`plot(`*`<enet>`*`)`](https://cetialphafive.github.io/roadrunner/reference/plot.enet.md)
  :

  Plot an `enet` fit

- [`enet_assess()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md)
  [`enet_confusion()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md)
  [`enet_roc()`](https://cetialphafive.github.io/roadrunner/reference/enet_assess.md)
  :

  Assess an `enet` fit on new data

## Highly adaptive lasso: hal()

A lasso over indicator or ramp basis functions with knots at the data
(Benkeser & van der Laan 2016), fitted by enet(); specified and partly
proved in Lean (dev/lean/hal).

- [`hal()`](https://cetialphafive.github.io/roadrunner/reference/hal.md)
  : Highly adaptive lasso
- [`predict(`*`<hal>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.hal.md)
  [`coef(`*`<hal>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.hal.md)
  : Predictions from a highly adaptive lasso fit

## Neural network: mlp()

A feed-forward network for tabular data (continuous, binary and
multi-class outcomes) trained by L-BFGS or Adam; specified in Lean
before it was written, with machine-checked proofs
(dev/lean/core/RR/Mlp).

- [`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
  : Feed-forward neural network
- [`predict(`*`<mlp>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.mlp.md)
  : Predictions from a neural network
- [`coef(`*`<mlp>`*`)`](https://cetialphafive.github.io/roadrunner/reference/coef.mlp.md)
  : The weights of a neural network

## Classification tree: cart()

A single CART classification tree (Gini, pruning at cp) with native
factor splits; the same tree as rpart(method = “class”) on complete
data.

- [`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
  : Classification tree (CART)
- [`predict(`*`<cart>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.cart.md)
  : Predict from a classification tree
- [`print(`*`<cart>`*`)`](https://cetialphafive.github.io/roadrunner/reference/print.cart.md)
  : Print a classification tree
- [`summary(`*`<cart>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.cart.md)
  [`print(`*`<summary.cart>`*`)`](https://cetialphafive.github.io/roadrunner/reference/summary.cart.md)
  : Summarise a classification tree

## Bayesian additive regression trees: bart()

BART (Chipman, George & McCulloch 2010) for numeric and binary
responses, with the defaults of dbarts; a seeded fit is identical for
any number of threads.

- [`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
  : Bayesian additive regression trees

- [`predict(`*`<bart_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.bart_rr.md)
  :

  Predictions from a `bart` fit

## Boosted trees with categorical predictors: boosted_trees()

Gradient boosting on symmetric trees with ordered target statistics and
combinations for categorical predictors, after CatBoost, with its
defaults; a seeded fit is identical for any number of threads.

- [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
  : Boosted trees with native categorical predictors
- [`predict(`*`<boosted_trees>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.boosted_trees.md)
  : Predictions of boosted trees

## Discriminant analysis: lda(), qda()

Linear and quadratic discriminant analysis with plug-in estimates;
posteriors equal to MASS’s, bitwise reproducible.

- [`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
  : Linear discriminant analysis
- [`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
  : Quadratic discriminant analysis
- [`predict(`*`<lda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md)
  [`predict(`*`<qda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md)
  : Predict from a discriminant analysis fit
- [`print(`*`<lda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  [`print(`*`<qda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  [`summary(`*`<lda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  [`summary(`*`<qda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  [`print(`*`<summary.lda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  [`print(`*`<summary.qda_rr>`*`)`](https://cetialphafive.github.io/roadrunner/reference/lda_rr-methods.md)
  : Print and summarise discriminant analysis fits

## Factor encoding

Standalone factor/categorical encoders (one-hot, sufrep means, integer,
auto, manual) with a replayable recipe for predict-time reuse.

- [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
  : Encode factor / categorical covariates into a numeric matrix
- [`rr_encode_apply()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_apply.md)
  : Replay a stored factor encoding on new data

## Package

- [`roadrunner`](https://cetialphafive.github.io/roadrunner/reference/roadrunner-package.md)
  [`roadrunner-package`](https://cetialphafive.github.io/roadrunner/reference/roadrunner-package.md)
  : roadrunner: Fast, Low-Dependency Machine Learning Algorithms
