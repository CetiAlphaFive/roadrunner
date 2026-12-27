## Random forests: ported from the frf package's R/frf.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

#' Random forests for classification, regression, probability, quantile and survival
#'
#' Grows a random forest following Breiman (2001), with the interface and options of the
#' ranger package: classification (factor, character or logical response), regression
#' (numeric response), probability forests (`probability = TRUE`), quantile regression
#' forests (`quantreg = TRUE`) and survival forests (a right-censored `Surv` response).
#' Predictors may be numeric, logical, factor, ordered factor or character columns, and
#' may contain missing values. The options of grf's regression forest (honest trees,
#' sample weights, clusters, little-bag variance estimates and parameter tuning) are
#' available as arguments and are off by default.
#'
#' A forest grown with a given `seed` is identical for any `num.threads`.
#'
#' The forest is that of the frf package (its engine is included in roadrunner): a fit
#' is identical to `frf::frf()`'s for the same arguments.
#'
#' @param formula A formula such as `y ~ .` or `y ~ a + b`; used with `data`.
#' Transformations (`log(x)`, `I(x^2)`, `poly(x, 2)`, `factor(a)`), numeric interactions
#' (`a:b`, `a*b`, the product, named `"a:b"` as ranger) and a transformed response
#' (`log(y) ~ .`) go through `model.frame`; `predict` applies the same terms to new
#' data.
#' @param data A data frame for the formula interface.
#' @param x Predictors: a numeric (or logical) matrix, or a data frame whose columns are
#' numeric, logical, factor, ordered factor or character (factor and character columns
#' need a data frame), or a sparse `Matrix` (densified; needs the Matrix package).
#' Missing values (`NA`, `NaN`) are allowed, see `na.action`; infinite values are an
#' error. For `print`, a `"frf"` object.
#' @param y Response: a factor (classification), numeric vector (regression) or a
#' right-censored `Surv` object (survival; also `Surv(time, status) ~ .` in `formula`).
#' A survival forest is ranger's: splitrules `"logrank"` (default), `"extratrees"`,
#' `"C"` and `"C_ignore_ties"` (the two C rules need `respect.unordered.factors =
#' "ignore"` or `"order"` when there are unordered factor predictors); its fit and
#' predictions hold `chf`, `survival` and `unique.death.times`, and `prediction.error`
#' is one minus Harrell's C. See [timepoints()].
#' @param num.trees Number of trees.
#' @param mtry Variables drawn at each split. Default `floor(sqrt(p))`, and
#' at least 2 when `x` has two or more columns, for classification; the larger of
#' `ceiling(sqrt(p))` and `floor(p/3)` for regression.
#' @param min.node.size Nodes of at most this size (in-bag draws) are not split. Default
#' 1 for classification, 5 for regression, 10 for a probability forest. For
#' classification it may be a vector with one value per class (in level order), as in
#' ranger: a node is then not split if some class has fewer in-bag draws in it than its
#' value.
#' @param min.bucket Minimal size of each child of a split. For classification and
#' probability forests, a vector of one whole number >= 0 per class (level order): a
#' split is admissible only if each child holds at least that many in-bag observations
#' of every class (ranger's class-wise `min.bucket`).
#' @param max.depth Maximal tree depth; `NULL` or a value <= 0 for unlimited.
#' @param replace Sample with replacement (bootstrap)?
#' @param sample.fraction Fraction of observations drawn per tree. Default 1 with
#' replacement, 0.632 without. For classification and probability forests, a vector of
#' one value in \[0, 1\] per class (level order): class k contributes
#' `round(sample.fraction[k] * n)` draws from its own observations, n being the total
#' number of observations (ranger's class-wise sampling).
#' @param max.bins `NULL` (exact mode, the default) or a whole number B >= 2: columns
#' with more than B distinct values are binned into at most B rank-quantile bins.
#' @param num.threads Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
#'   when that is set and every core otherwise. The forest, its
#' out-of-bag output and its importance do not depend on it.
#' @param seed Random seed: a whole number, or a 64-bit seed as `"0x"` followed by 16
#' hex digits. With `NULL` a seed is drawn from R's RNG, so `set.seed()` gives
#' reproducible forests.
#' @param oob.error Compute out-of-bag predictions and error?
#' @param compute.oob.predictions grf's name for `oob.error`; `NULL` (default) leaves
#' `oob.error` as given.
#' @param keep.inbag Keep the n x num.trees matrix of in-bag counts?
#' @param write.forest Store the forest? With `FALSE` (as ranger's) the fit keeps the
#' out-of-bag output, error and importance but `forest` is `NULL`, so `predict` works
#' only without new data. Saves time and memory when only out-of-bag output is wanted.
#' @param verbose Print progress messages?
#' @param na.action Missing values: `"na.learn"` (default) keeps rows with missing
#' predictors and learns where they go at each split (missing incorporated in
#' attributes, MIA); a missing response is then an error. `"na.omit"` drops every row
#' with a missing value in the response or a used predictor; `"na.fail"` stops on any
#' missing value.
#' @param respect.unordered.factors `"partition"` (default): an unordered factor or
#' character predictor splits its levels into two groups (see Details). `"ignore"`: it
#' is treated like an ordered factor, by its level index. `"order"` (ranger's): its
#' levels are ordered once, before growing, by the mean response (classification with
#' more than two classes: the first principal component of the class proportions;
#' survival: the median survival time) and it is then an ordered factor; a level unseen
#' in training is missing at predict. `TRUE` means `"order"` and `FALSE` `"ignore"`.
#' @param importance Variable importance: `"none"` (default), `"impurity"`,
#' `"impurity_corrected"` (ranger's; alias `"impurity_unbiased"`) or `"permutation"`
#' (see Details). `"impurity_corrected"` (Nembrini et al. 2018) grows the trees on the
#' predictors and a row-permuted copy of them (one permutation per forest, from the
#' seed), drawing `mtry` from the 2p columns, and reports each predictor's impurity
#' decrease minus its copy's. A split on a copy is stored as a split on the predictor at
#' the copy's threshold, so the forest's predictions differ from a plain fit's
#' (`predict()` warns, as ranger). Not with `regularization.factor`.
#' @param scale.permutation.importance Divide the permutation importance by its standard
#' error over trees (as randomForest's scaled measure)?
#' @param honesty Grow honest trees (Wager and Athey, as in grf; see Details)?
#' @param honesty.fraction With `honesty`, the share of each tree's distinct in-bag rows
#' used to choose the splits, in (0, 1); the rest estimate the leaf values.
#' @param honesty.prune.leaves With `honesty`, remove the splits that leave a leaf with
#' no estimation row (as grf)? Otherwise such a leaf is kept and gives no prediction.
#' @param alpha grf's minimum child fraction, in \[0, 0.25): a split is allowed only if
#' each child has at least `max(min.bucket, ceiling(alpha * N))` of the node's size N.
#' With `splitrule = "maxstat"` it is instead ranger's significance threshold in \[0, 1\]
#' (0.5 when not given): a node splits only if the Benjamini-Hochberg adjusted p-value
#' of its best variable is at most `alpha`.
#' @param imbalance.penalty grf's penalty \eqn{\lambda \ge 0}: splits are chosen by
#' \eqn{decrease - \lambda (1/N_L + 1/N_R)} (in the criterion's units), and with
#' \eqn{\lambda > 0} a node splits only if that is positive.
#' @param poisson.mtry As grf: draw the number of variables tried at each node as
#' `max(1, min(Poisson(mtry), p))`.
#' @param sample.weights `NULL` or one weight \eqn{\ge 0} per row (grf's sample
#' weights): they enter the split criterion and the leaf estimates (the forest
#' prediction is grf's ratio of weighted averages), not the sampling; node-size rules
#' stay on counts.
#' @param clusters `NULL` or one cluster label per row. Trees then sample clusters (and
#' at most `spc` rows of each), honesty splits clusters, and a row is out of bag only
#' when its cluster is not in the tree's sample.
#' @param equalize.cluster.weights With `clusters`: `TRUE` draws as many rows from each
#' cluster as the smallest cluster has (needs `sample.weights = NULL`); `FALSE` takes
#' whole clusters.
#' @param ci.group.size Trees per group for the little-bags variance (grf): with `G >=
#' 2`, groups of G trees share a half-sample, `num.trees` is rounded up to a multiple of
#' G, and `variance.estimates` are returned (needs `replace = FALSE` and
#' `sample.fraction <= 0.5`).
#' @param tune.parameters `"none"` (default), `"all"` or a subset of
#' `"sample.fraction"`, `"mtry"`, `"min.node.size"`, `"honesty.fraction"`,
#' `"honesty.prune.leaves"`, `"alpha"`, `"imbalance.penalty"`: tune these by grf's
#' method (small forests on a random design scored by their out-of-bag debiased error, a
#' Gaussian-process surrogate, a retrained check against the given values). The design
#' comes from the seed; R's random number state is not used.
#' @param tune.num.trees Trees of each small tuning forest (grf's `regression_forest`
#' default, 50). When `tune.parameters` is used and `replace` is not given, the forest
#' switches to grf's subsampling (`replace = FALSE`, `sample.fraction = 0.5` unless
#' given), with a message.
#' @param tune.num.reps Number of small tuning forests.
#' @param tune.num.draws Number of candidate draws scored by the surrogate.
#' @param splitrule `NULL`, `"variance"` (regression) or `"gini"` (classification): the
#' exhaustive search. `"extratrees"`: extremely randomized trees (Geurts, Ernst and
#' Wehenkel 2006, as ranger), with `num.random.splits` random thresholds (numeric) or
#' random partitions (factors) per variable tried. Geurts' original is `replace = FALSE,
#' sample.fraction = 1`. As ranger: `"maxstat"` (regression and survival; maximally
#' selected rank statistics, Wright et al. 2017, with `alpha` and `minprop`), `"beta"`
#' (regression with y in \[0, 1\]; beta log-likelihood), `"poisson"` (regression with
#' y >= 0; Poisson deviance, with `poisson.tau`) and `"hellinger"` (binary classification;
#' Hellinger distance). These four refuse missing values in x (`na.action = "na.omit"`
#' works), `sample.weights`, `class.weights`, `imbalance.penalty`, tuning and
#' regularization; maxstat, beta and poisson split factors only with
#' `respect.unordered.factors = "ignore"`.
#' @param num.random.splits An integer >= 1: the random splits per variable with
#' `splitrule = "extratrees"`; ignored otherwise.
#' @param minprop For `splitrule = "maxstat"`: the lower quantile of the covariate
#' distribution considered for splitting, in \[0, 0.5\].
#' @param poisson.tau For `splitrule = "poisson"`: a positive number; a leaf whose
#' responses are all 0 predicts \eqn{(1 - a)} times its parent's mean, with \eqn{a = N
#' \mu_P / (N \mu_P + \tau)} (ranger).
#' @param probability `TRUE` grows a probability forest (Malley et al. 2012, as ranger's
#' `probability = TRUE`; a factor response only): the trees are grown as for
#' classification, each leaf keeps its in-bag class proportions, and the forest averages
#' those proportions over the trees instead of counting votes. Then `probabilities` (out
#' of bag) and `predict(type = "prob")` are the averaged proportions, `predictions`
#' their argmax, and `prediction.error` is ranger's `mean((1 - p_true)^2)` over the
#' out-of-bag rows. Permutation importance uses the same measure.
#' @param keep.data Store the training data in the fit, as `X.orig` (the predictors as
#' given) and `Y.orig` (the response), for the rows trained on (after `na.omit`). Needed
#' by the local linear correction of [predict.frf()] (`linear.correction.variables`),
#' [get_forest_weights()], the leaf samples of [get_tree()] and the out-of-bag
#' predictions of [merge_forests()]. Nothing else changes.
#' @param quantreg Prepare quantile prediction as in quantile regression forests
#' (Meinshausen 2006), as ranger: regression only. Each leaf keeps the response of one
#' training row drawn at random among those that fall in it (with `honesty = TRUE`,
#' among the tree's estimation rows), in `forest$qvalue`; quantiles are then predicted
#' with `predict(type = "quantiles")`. With `keep.inbag = TRUE` the out-of-bag values
#' are prepared too (`random.node.values.oob`: per row, the same number of values, each
#' the response of another training row in its leaf of a tree where it is out of bag),
#' so that `predict(type = "quantiles")` without data gives out-of-bag quantiles; that
#' needs at least 10 trees where every row is out of bag. Not with `sample.weights`.
#' @param case.weights `NULL` or one weight \eqn{\ge 0} per row: the probability of
#' drawing the row into a tree's sample (with or without replacement, as ranger). They
#' do not enter the split criterion or the leaves (`sample.weights` do). All equal is
#' the same as `NULL`.
#' @param class.weights `NULL` or one weight \eqn{\ge 0} per class, in level order: the
#' Gini criterion weights each class's squared count (ranger), and a classification leaf
#' predicts the class with the largest weighted count. Probability leaves keep the
#' unweighted proportions.
#' @param split.select.weights `NULL`, a vector of one weight in \[0, 1\] per predictor,
#' or a list of one such vector per tree: the variables of each node are drawn with
#' these probabilities (successively, without replacement).
#' @param always.split.variables `NULL` or predictor names searched at every node in
#' addition to the `mtry` drawn ones.
#' @param regularization.factor 1 (off), or 1 or p values in \[0, 1\]: a variable not
#' yet used anywhere in the forest has its split criterion multiplied by its factor
#' (Deng and Runger 2012, as ranger: for classification the Gini score, for regression
#' the decrease). Trees are then grown one after another.
#' @param regularization.usedepth `TRUE` uses the factor to the power depth + 1.
#' @param inbag `NULL` or a list of `num.trees` vectors of in-bag counts (one per row)
#' that replace the trees' random samples.
#' @param holdout `TRUE` (with `case.weights`): the rows with case weight 0 are the
#' out-of-bag rows of every tree.
#' @param node.stats `TRUE` stores per node the sample size, the split's decrease and
#' the node's prediction (`forest$node_size`, `node_stat`, `node_pred`, and `node_prob`
#' for probability forests).
#' @param classification `TRUE` with a numeric response grows a classification forest on
#' its distinct values; predictions are then those numeric values (as ranger).
#' @param dependent.variable.name With `data` (and no formula): the response column;
#' every other column is a predictor.
#' @param status.variable.name With `dependent.variable.name` (the time column): the
#' status column (1 = event, 0 = censored) of a survival forest.
#' @param save.memory Accepted for ranger compatibility (`TRUE` or `FALSE`); it has no
#' effect, as frf's memory use does not depend on it, and is not stored.
#' @param time.interest Survival forests only: `NULL` (the unique event times), a
#' positive integer k (a grid of at most k of them) or a vector of times; the times at
#' which the cumulative hazard is estimated (ranger's).
#' @param local.importance With `importance = "permutation"`, also return
#' `variable.importance.local`, an n x p matrix: for each training row and predictor,
#' the sum over the trees where the row is out of bag of the change in its error when
#' the predictor is permuted (the same permutations as the forest-level measure),
#' divided by `num.trees` (as ranger). The forest-level values are unchanged.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param .debug For internal use.
#' @param ... Ignored.
#'
#' @details With `na.action = "na.learn"`, a split on a variable with missing values in
#' the node is chosen among the thresholds with the missing rows sent left, the same
#' thresholds with them sent right, and the split of the missing rows from the others.
#' Every split stores the direction of a missing value; where the node had no missing
#' value of the split variable, it is the larger child (left on equal sizes). `predict`
#' sends a missing value that way, for every forest.
#'
#' An ordered factor is split like a numeric column of its level indices. An unordered
#' factor (or character) predictor is split into two groups of levels. For regression
#' and two classes the levels in the node are sorted by their mean response (or the
#' share of the second class) and every split of that order is tried, which contains the
#' best partition. With three or more classes, every partition is tried when the node
#' holds at most 12 levels (missing values count as one more level); beyond that, the
#' levels are ordered by the first principal component of their class proportions
#' (Coppersmith, Hong and Hosking, 1999). A level absent from the node goes to the
#' larger child. In `predict`, levels are matched by name; a value that is not a
#' training level is treated as missing.
#'
#' `importance = "impurity"` gives the mean decrease in impurity (randomForest's
#' `MeanDecreaseGini` / `IncNodePurity`): the split criterion's decrease summed over the
#' nodes splitting on each variable, divided by the number of trees. It is biased toward
#' variables with many distinct values. `importance = "permutation"` gives Breiman's
#' out-of-bag mean decrease in accuracy (`importance(type = 1)` in randomForest): in
#' each tree, each variable is permuted among the tree's out-of-bag rows, and the
#' increase in misclassification rate (classification) or squared error (regression) of
#' that tree is averaged over the trees that have an out-of-bag row. `importance.sd` is
#' its standard deviation over those trees; with `scale.permutation.importance = TRUE`
#' the importance is divided by `importance.sd / sqrt(T)`, or 0 where the standard
#' deviation is 0. Both are identical for any number of threads.
#'
#' With `honesty = TRUE`, each tree's distinct in-bag rows are split at random into a
#' splitting half (`ceiling(honesty.fraction * d)` of the d rows) and an estimation
#' half. The tree is grown on the splitting rows only; the estimation rows then fall
#' down the tree and give each leaf its value (mean or majority class). A leaf no
#' estimation row reaches is empty: with `honesty.prune.leaves = TRUE` its parent's
#' split is removed (the sibling subtree takes its place), else it is kept and a row
#' landing there gets no prediction from that tree. Out-of-bag and `predict` results
#' average (or vote) over the trees that give a prediction; a row with none is `NA`. grf
#' subsamples (`replace = FALSE, sample.fraction = 0.5`); with the bootstrap, the copies
#' of a row stay in one half. Honest leaves are less biased by the split search, at the
#' cost of fewer rows per leaf. The impurity importance counts the splits of the final
#' (pruned) trees; the permutation importance leaves out a tree's out-of-bag rows that
#' it does not predict.
#'
#' @section Options:
#' `options(frf.max.bitset.bytes = b)` bounds the memory used by the stored partitions
#' of factor splits (one bit per level per factor node), counted while the forest grows.
#' A fit that would exceed it stops with an error instead of exhausting memory. The
#' default is 2 GiB; the largest allowed value is 8 GiB, the storage format's limit.
#' This matters only for factors with very many levels (tens of thousands).
#'
#' @return An object of class `"frf"`, a list with, among others,
#' `num.independent.variables`, `dependent.variable.name` (formula or
#' `dependent.variable.name` interface), `r.squared` (regression, out of bag),
#' `confusion.matrix` (classification without `probability`, out of bag; as ranger),
#' `has.missing.values`, `tunable.params` (as grf), `excess.error` (next to
#' `debiased.error`), `predictions` (out-of-bag), `probabilities` (classification: the
#' out-of-bag vote fractions, or averaged leaf proportions with `probability = TRUE`, a
#' matrix with one column per class in level order; each row is over the trees for which
#' the row is out of bag and that give it a prediction, and a row with none is `NA`;
#' `NULL` for regression), `prediction.error`, `forest`, `col_types` (the type of each
#' predictor, `"numeric"`, `"factor"` or `"ordinal"`), `xlevels` (the training levels of
#' the factor and ordinal predictors) and `na.action` (the indices of the rows dropped
#' by `"na.omit"`, of class `"omit"`, or `NULL`), `importance.mode`, and with importance
#' `variable.importance` (named by predictor) and, for `"permutation"`, `importance.sd`
#' (and `variable.importance.local` with `local.importance = TRUE`), and `honesty`,
#' `honesty.fraction`, `honesty.prune.leaves`. Regression fits with `replace = FALSE`
#' also return `debiased.error` (grf's per-row out-of-bag debiased squared error); with
#' `ci.group.size >= 2`, `variance.estimates`; with tuning, `tuning.output` (`status`,
#' `params`, `error`, `grid`). `sample.weights`, `clusters`, `equalize.cluster.weights`
#' and `ci.group.size` are stored. Sample weights, clusters, `ci.group.size > 1` and
#' tuning are for regression forests; clusters, `ci.group.size > 1` and tuning need
#' `replace = FALSE`.
#'
#' @references
#' Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5--32.
#' \doi{10.1023/A:1010933404324}
#'
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' Wager, S. and Athey, S. (2018). Estimation and inference of heterogeneous treatment
#' effects using random forests. *Journal of the American Statistical Association*,
#' 113(523), 1228--1242. \doi{10.1080/01621459.2017.1319839}
#'
#' Coppersmith, D., Hong, S. J. and Hosking, J. R. M. (1999). Partitioning nominal
#' attributes in decision trees. *Data Mining and Knowledge Discovery*, 3(2), 197--217.
#' \doi{10.1023/A:1009869804967}
#'
#' Geurts, P., Ernst, D. and Wehenkel, L. (2006). Extremely randomized trees. *Machine
#' Learning*, 63(1), 3--42. \doi{10.1007/s10994-006-6226-1}
#'
#' Malley, J. D., Kruppa, J., Dasgupta, A., Malley, K. G. and Ziegler, A. (2012).
#' Probability machines: consistent probability estimation using nonparametric learning
#' machines. *Methods of Information in Medicine*, 51(1), 74--81.
#' \doi{10.3414/ME00-01-0052}
#'
#' Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine Learning
#' Research*, 7, 983--999.
#'
#' Nembrini, S., K\enc{ö}{o}nig, I. R. and Wright, M. N. (2018). The revival of the Gini
#' importance? *Bioinformatics*, 34(21), 3711--3718. \doi{10.1093/bioinformatics/bty373}
#'
#' Wright, M. N., Dankowski, T. and Ziegler, A. (2017). Unbiased split variable
#' selection for random survival forests using maximally selected rank statistics.
#' *Statistics in Medicine*, 36(8), 1272--1284. \doi{10.1002/sim.7212}
#'
#' Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008). Random
#' survival forests. *The Annals of Applied Statistics*, 2(3), 841--860.
#' \doi{10.1214/08-AOAS169}
#'
#' Deng, H. and Runger, G. (2012). Feature selection via regularized trees. *The 2012
#' International Joint Conference on Neural Networks (IJCNN)*, IEEE.
#'
#' @seealso [predict.frf()], [importance()], [importance_pvalues()], [treeInfo()], [get_tree()],
#'   [timepoints()], [probability_frf()], [quantile_frf()], [survival_frf()]
#'
#' @examples
#' # Classification
#' f <- frf(Species ~ ., data = iris, num.trees = 50, num.threads = 1, seed = 1)
#' f
#' head(predict(f, iris, type = "prob")$predictions)
#'
#' # Regression with permutation importance
#' r <- frf(mpg ~ ., data = mtcars, num.trees = 50, importance = "permutation",
#'          num.threads = 1, seed = 1)
#' r$prediction.error
#' sort(importance(r), decreasing = TRUE)
#'
#' # Probability forest
#' p <- frf(Species ~ ., data = iris, probability = TRUE, num.trees = 50,
#'          num.threads = 1, seed = 1)
#' head(p$probabilities)
#'
#' # The same seed gives the same forest with any number of threads
#' r2 <- frf(mpg ~ ., data = mtcars, num.trees = 50, importance = "permutation",
#'           num.threads = 2, seed = 1)
#' identical(r$predictions, r2$predictions)
#'
#' # Survival forest
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   s <- frf(survival::Surv(time, status) ~ ., data = survival::veteran,
#'            num.trees = 50, num.threads = 1, seed = 1)
#'   s
#' }
#' @importFrom stats terms
#' @export
frf <- function(formula = NULL, data = NULL, x = NULL, y = NULL,
                    num.trees = 500, mtry = NULL, min.node.size = NULL, min.bucket = 1,
                    max.depth = NULL, replace = TRUE, sample.fraction = NULL,
                    max.bins = NULL, num.threads = NULL, seed = NULL,
                    oob.error = TRUE, keep.inbag = FALSE, verbose = FALSE,
                    na.action = "na.learn", respect.unordered.factors = "partition",
                    importance = "none", scale.permutation.importance = FALSE,
                    honesty = FALSE, honesty.fraction = 0.5, honesty.prune.leaves = TRUE,
                    alpha = 0, imbalance.penalty = 0, poisson.mtry = FALSE,
                    sample.weights = NULL, clusters = NULL, equalize.cluster.weights = FALSE,
                    ci.group.size = 1, tune.parameters = "none", tune.num.trees = 50,
                    tune.num.reps = 100, tune.num.draws = 1000, write.forest = TRUE,
                    splitrule = NULL, num.random.splits = 1, minprop = 0.1, poisson.tau = 1,
                    probability = FALSE,
                    keep.data = FALSE, quantreg = FALSE,
                    case.weights = NULL, class.weights = NULL, split.select.weights = NULL,
                    always.split.variables = NULL, regularization.factor = 1,
                    regularization.usedepth = FALSE, inbag = NULL, holdout = FALSE,
                    node.stats = FALSE, classification = NULL,
                    dependent.variable.name = NULL, status.variable.name = NULL,
                    save.memory = FALSE,
                    time.interest = NULL, local.importance = FALSE,
                    compute.oob.predictions = NULL, .debug = FALSE,
                    tune = NULL) {
  call <- match.call()
  if (!is.logical(save.memory) || length(save.memory) != 1L || is.na(save.memory))  # SPEC 28.4
    stop("frf: 'save.memory' must be TRUE or FALSE", call. = FALSE)
  if (!is.null(max.bins)) max.bins <- check_count(max.bins, "max.bins", min = 2)
  if (!identical(na.action, "na.learn") && !identical(na.action, "na.omit") &&
      !identical(na.action, "na.fail"))
    stop("frf: 'na.action' must be \"na.learn\", \"na.omit\" or \"na.fail\"", call. = FALSE)
  ## (the defaults skip the closure calls: tiny fits pay for every one)
  ruf_order <- FALSE
  if (!identical(respect.unordered.factors, "partition")) {  # SPEC 32.7
    respect.unordered.factors <- resolve_ruf(respect.unordered.factors)
    ruf_order <- respect.unordered.factors == "order"
  }
  if (!is.null(compute.oob.predictions)) {  # SPEC 32.11: grf's name for oob.error
    if (!is.logical(compute.oob.predictions) || length(compute.oob.predictions) != 1L ||
        is.na(compute.oob.predictions))
      stop("frf: 'compute.oob.predictions' must be TRUE or FALSE", call. = FALSE)
    if (!missing(oob.error) && !identical(oob.error, compute.oob.predictions))
      stop("frf: give 'oob.error' or 'compute.oob.predictions', not both", call. = FALSE)
    oob.error <- compute.oob.predictions
  }
  if (identical(importance, "none")) {
    imp_mode <- 1L
  } else {
    imp_modes <- c("none", "impurity", "permutation", "impurity_corrected")
    if (identical(importance, "impurity_unbiased")) importance <- "impurity_corrected"  # SPEC 29.1
    if (!is.character(importance) || length(importance) != 1L || !(importance %in% imp_modes))
      stop("frf: 'importance' must be \"none\", \"impurity\", \"impurity_corrected\" or ",
           "\"permutation\"", call. = FALSE)
    imp_mode <- match(importance, imp_modes)
  }
  ## SPEC 13: honest trees
  if (!is.logical(honesty) || length(honesty) != 1L || is.na(honesty))
    stop("frf: 'honesty' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(honesty.prune.leaves) || length(honesty.prune.leaves) != 1L ||
      is.na(honesty.prune.leaves))
    stop("frf: 'honesty.prune.leaves' must be TRUE or FALSE", call. = FALSE)
  if (!is.numeric(honesty.fraction) || length(honesty.fraction) != 1L ||
      !is.finite(honesty.fraction) || honesty.fraction <= 0 || honesty.fraction >= 1)
    stop("frf: 'honesty.fraction' must be a number in (0, 1)", call. = FALSE)
  honesty.fraction <- as.double(honesty.fraction)
  ## SPEC 15: grf split options
  ## SPEC 30: under maxstat, alpha is ranger's significance threshold (0.5 if not given)
  ms_alpha <- NULL
  if (!is.null(splitrule) || !(missing(minprop) && missing(poisson.tau))) {
    ms_alpha <- check_rule_opts(splitrule, alpha, missing(alpha), minprop, poisson.tau,
                                !(missing(minprop) && missing(poisson.tau)))
    if (!is.null(ms_alpha)) alpha <- 0
  }
  ## (identical(v, 0) / identical(v, FALSE), isTRUE() and isFALSE() are written out in
  ## primitives below: the default call skips the closures)
  if (!(is.double(alpha) && length(alpha) == 1L && is.null(attributes(alpha)) &&
        !is.na(alpha) && alpha == 0 &&
        is.double(imbalance.penalty) && length(imbalance.penalty) == 1L &&
        is.null(attributes(imbalance.penalty)) && !is.na(imbalance.penalty) &&
        imbalance.penalty == 0 &&
        is.logical(poisson.mtry) && length(poisson.mtry) == 1L &&
        is.null(attributes(poisson.mtry)) && !is.na(poisson.mtry) && !poisson.mtry))
    check_grf_opts(alpha, imbalance.penalty, poisson.mtry)

  ## ---- data ----
  if (!(missing(dependent.variable.name) && missing(status.variable.name)) &&
      !is.null(xy <- depvar_xy(data, formula, dependent.variable.name,
                               status.variable.name))) {  # SPEC 22.2
    x <- xy$x
    y <- xy$y
  } else if (!is.null(formula)) {
    if (is.null(data)) stop("frf: 'data' is required with 'formula'", call. = FALSE)
    xy <- formula_xy(formula, data)
    x <- xy$x
    y <- xy$y
  } else if (is.null(x) || is.null(y)) {
    stop("frf: supply 'formula' and 'data', or 'x' and 'y'", call. = FALSE)
  }
  if (!is.null(tune) && !identical(tune, FALSE)) {
    if (!is.null(oldClass(y)) && inherits(y, "Surv"))
      stop("frf: 'tune' does not cover survival forests", call. = FALSE)
    return(.tune_from_fitter("frf", tune, match.call(), environment(), x, y))
  }
  if (ruf_order) x <- order_factors(x, y, importance)  # SPEC 32.7
  if (!is.null(oldClass(y)) && inherits(y, "Surv"))  # SPEC 26 (oldClass: no call for plain y)
    return(frf_surv(environment(), missing(min.bucket)))
  if (!is.null(time.interest))
    stop("frf: time.interest only applicable to survival forests", call. = FALSE)
  px <- prep_x(x, respect.unordered.factors)
  xm <- px$x
  p <- ncol(xm)
  if (p < 1L) stop("frf: at least 1 predictor is required", call. = FALSE)
  if (is.data.frame(y)) y <- y[[1L]]
  if (is.matrix(y) && ncol(y) == 1L) y <- y[, 1L]
  if (length(y) != nrow(xm))
    stop("frf: x and y have different numbers of observations", call. = FALSE)
  ## SPEC 11.1: missing values (NA, NaN) per na.action; infinite x is an error.  The
  ## first test is the fast path for complete data.
  omitted <- NULL
  if (!all(is.finite(xm)) || anyNA(y)) {
    miss <- is.na(y)
    if (anyNA(xm)) miss <- miss | rowSums(is.na(xm)) > 0
    if (any(miss)) {
      if (na.action == "na.fail")
        stop("frf: missing values in x or y (na.action = \"na.fail\")", call. = FALSE)
      if (na.action == "na.omit") {
        omitted <- which(miss)
        if (length(omitted) == length(miss))
          stop("frf: every row has a missing value (na.action = \"na.omit\")", call. = FALSE)
        row_names <- if (is.data.frame(x)) attr(x, "row.names") else rownames(x)
        if (!is.null(row_names) && !is.numeric(row_names))
          names(omitted) <- row_names[omitted]
        else names(omitted) <- as.character(omitted)
        class(omitted) <- "omit"
        xm <- xm[!miss, , drop = FALSE]
        y <- y[!miss]
        ## SPEC 16.1: weights and clusters follow their rows
        if (length(sample.weights) == length(miss)) sample.weights <- sample.weights[!miss]
        if (length(clusters) == length(miss)) clusters <- clusters[!miss]
        ## SPEC 22.3: case weights and inbag counts too
        if (length(case.weights) == length(miss)) case.weights <- case.weights[!miss]
        if (is.list(inbag)) inbag <- lapply(inbag, function(v)
          if (length(v) == length(miss)) v[!miss] else v)
      } else if (anyNA(y)) {
        stop("frf: missing values in y; use na.action = \"na.omit\" to drop those rows",
             call. = FALSE)
      }
    }
    check_inf(xm)
  }
  n <- nrow(xm)
  if (n < 2L) stop("frf: at least 2 observations are required", call. = FALSE)
  class.values <- NULL
  if (!missing(classification) &&
      !is.null(class.values <- check_classification(classification, y)))  # SPEC 22.2
    y <- factor(y, levels = class.values)
  if (is.character(y) || is.logical(y)) y <- factor(y)
  if (is.factor(y)) {
    classification <- TRUE
    lev <- levels(y)
    K <- length(lev)
    if (K < 2L) stop("frf: a classification y needs at least 2 levels", call. = FALSE)
    y_engine <- as.integer(y) - 1L
  } else if (is.numeric(y)) {
    classification <- FALSE
    lev <- NULL
    K <- 0L
    y_engine <- as.double(y)
    if (!all(is.finite(y_engine)))
      stop("frf: infinite values in y are not supported", call. = FALSE)
  } else {
    stop("frf: y must be a factor, character, logical or numeric vector", call. = FALSE)
  }

  ## ---- parameters ----
  et <- if (is.null(splitrule) && is.double(num.random.splits) &&  # SPEC 17 (defaults)
            length(num.random.splits) == 1L && is.null(attributes(num.random.splits)) &&
            !is.na(num.random.splits) && num.random.splits == 1)
    (if (classification) et_default_cls else et_default_reg) else
    check_splitrule(splitrule, num.random.splits, classification, sample.weights)
  if (!is.null(et$code))  # SPEC 30
    et$opts <- frf_rule_check(et$rule, classification, K, y_engine, xm, px$fac_k,
                              list(sample.weights = sample.weights, class.weights = class.weights,
                                   imbalance.penalty = imbalance.penalty,
                                   tune.parameters = tune.parameters,
                                   regularization.factor = regularization.factor,
                                   honesty = honesty, ms_alpha = if (is.null(ms_alpha)) 0.5 else
                                     ms_alpha, minprop = minprop, poisson.tau = poisson.tau))
  num.trees <- check_count(num.trees, "num.trees", min = 1)
  if (is.null(mtry)) {
    # Never one when there are more: the splits are then on random columns, with
    # far larger errors on real data with few columns. For regression p / 3 beats
    # sqrt(p) on wide data and loses to it on 5 to 15 columns.
    mtry <- if (classification) max(floor(sqrt(p)), 2) else max(ceiling(sqrt(p)), floor(p / 3))
  }
  mtry <- check_count(mtry, "mtry", min = 0)
  mtry <- as.integer(min(max(mtry, 1L), p))
  ## SPEC 20.1: probability forests default to min.node.size 10; a class-specific vector
  mnc <- NULL
  mns_null <- is.null(min.node.size)
  if (mns_null) min.node.size <- if (classification) 1L else 5L
  ps <- attr(probability, "pure_split")  # SPEC 22.8: set by probability_frf
  pure_split <- is.logical(ps) && length(ps) == 1L && !is.na(ps) && ps
  ## (identical(probability, FALSE) || isFALSE(probability) is isFALSE(probability))
  if (!(is.logical(probability) && length(probability) == 1L && !is.na(probability) &&
        !probability) ||
      length(min.node.size) != 1L) {
    pr <- check_probability(probability, classification, min.node.size, K, mns_null)
    probability <- pr$probability
    min.node.size <- pr$min.node.size
    mnc <- pr$mnc
  } else {
    min.node.size <- check_count(min.node.size, "min.node.size", min = 0)
  }
  cs <- NULL  # SPEC 31: class-wise options (opts for the engine, values to store)
  if (length(min.bucket) > 1L) {
    cs <- list(opts = clsamp_bucket(min.bucket, classification, K, et,
                                    list(sample.weights = sample.weights,
                                         tune.parameters = tune.parameters)),
               store = list(min.bucket = as.integer(min.bucket)))
    min.bucket <- 1L  # the engine's scalar bucket (SPEC 31.2)
  } else {
    min.bucket <- check_count(min.bucket, "min.bucket", min = 1)
  }
  ## max.depth: NULL or <= 0 means unlimited (SPEC 9c)
  max_depth_engine <- if (is.null(max.depth)) 0L else
    max(0L, check_count(max.depth, "max.depth", min = -.Machine$integer.max))
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace))
    stop("frf: 'replace' must be TRUE or FALSE", call. = FALSE)
  if (!missing(tune.parameters) && missing(replace) && !identical(tune.parameters, "none")) {
    ## SPEC 32.12: tuning at the defaults uses grf's subsampling
    replace <- FALSE
    if (is.null(sample.fraction)) sample.fraction <- 0.5
    message("frf: tune.parameters uses grf's subsampling (replace = FALSE, sample.fraction = ",
            sample.fraction, ")")
  }
  if (is.null(sample.fraction)) sample.fraction <- if (replace) 1 else 0.632
  if (length(sample.fraction) > 1L) {  # SPEC 31.1
    cf <- clsamp_fraction(sample.fraction, classification, K, lev, y_engine, n, replace,
                          list(case.weights = case.weights, inbag = inbag,
                               sample.weights = sample.weights, clusters = clusters,
                               ci.group.size = ci.group.size,
                               tune.parameters = tune.parameters))
    n_sample <- cf$n_sample
    cs$opts <- c(cs$opts, cf$opts)
    cs$store$sample.class <- as.integer(y_engine)
  } else {
  if (!is.numeric(sample.fraction) || length(sample.fraction) != 1L ||
      !is.finite(sample.fraction) || sample.fraction <= 0)
    stop("frf: 'sample.fraction' must be a positive number", call. = FALSE)
  if (!replace && sample.fraction > 1)
    stop("frf: 'sample.fraction' must be at most 1 when replace = FALSE", call. = FALSE)
  ## SPEC 9: n_s = max(1, round(sample.fraction * n)) (R's half-to-even), <= n without
  ## replacement
  n_sample <- max(1, round(sample.fraction * n))
  if (!replace) n_sample <- min(n_sample, n)
  if (n_sample > .Machine$integer.max)
    stop("frf: 'sample.fraction' is too large", call. = FALSE)
  }
  num.threads <- resolve_threads(num.threads)
  seed <- resolve_seed(seed)
  ## the usual case in one byte-compiled test; the loop only to name a bad flag
  if (!(is.logical(oob.error) && length(oob.error) == 1L && !is.na(oob.error) &&
        is.logical(keep.inbag) && length(keep.inbag) == 1L && !is.na(keep.inbag) &&
        is.logical(verbose) && length(verbose) == 1L && !is.na(verbose) &&
        is.logical(.debug) && length(.debug) == 1L && !is.na(.debug) &&
        is.logical(scale.permutation.importance) &&
        length(scale.permutation.importance) == 1L && !is.na(scale.permutation.importance) &&
        is.logical(write.forest) && length(write.forest) == 1L && !is.na(write.forest) &&
        is.logical(keep.data) && length(keep.data) == 1L && !is.na(keep.data) &&
        is.logical(quantreg) && length(quantreg) == 1L && !is.na(quantreg))) {
    for (nm in c("oob.error", "keep.inbag", "verbose", ".debug",
                 "scale.permutation.importance", "write.forest", "keep.data", "quantreg")) {
      v <- get(nm)
      if (!is.logical(v) || length(v) != 1L || is.na(v))
        stop("frf: '", nm, "' must be TRUE or FALSE", call. = FALSE)
    }
  }
  if (quantreg) quantreg_check(classification, sample.weights, write.forest)  # SPEC 24.1
  split_path <- getOption("frf.split.path")  # (no default: getOption skips its %||%)
  if (is.null(split_path)) {
    split_path <- 0L
  } else {
    split_path <- as.integer(split_path)
    if (length(split_path) != 1L || is.na(split_path) || split_path < 0L || split_path > 2L)
      split_path <- 0L  # (= !(split_path %in% 0:2), without the closure)
  }
  ## SPEC 16: one test sends every supplied v0.6 argument to frf_v06() (missing() forces
  ## no promise); the default call pays nothing else.  debiased.error: regression,
  ## replace = FALSE, OOB (SPEC 16.6).
  v6 <- v6_none
  if (!(missing(sample.weights) && missing(clusters) && missing(equalize.cluster.weights) &&
        missing(ci.group.size) && missing(tune.parameters))) {
    v6 <- frf_v06(n, classification, replace, sample.fraction, num.trees, importance,
                  sample.weights, clusters, equalize.cluster.weights, ci.group.size,
                  tune.parameters, oob.error, n_sample, probability)
    num.trees <- v6$num.trees
    n_sample <- v6$n_sample
    if (!identical(tune.parameters, "none")) {
      ## SPEC 16.7 (frf_tune below; kept out of frf()'s body)
      tt <- frf_tune(xm, y_engine, n, p, v6, tune.parameters, honesty,
                     list(sample.fraction = sample.fraction, mtry = mtry,
                          min.node.size = min.node.size, honesty.fraction = honesty.fraction,
                          honesty.prune.leaves = honesty.prune.leaves, alpha = as.double(alpha),
                          imbalance.penalty = as.double(imbalance.penalty)),
                     list(min.bucket = min.bucket, max_depth = max_depth_engine, seed = seed,
                          split_path = split_path, bins = bins_engine(max.bins),
                          threads = num.threads, fac_k = px$fac_k, poisson = poisson.mtry,
                          et = et$et, r = et$r),
                     tune.num.trees, tune.num.reps, tune.num.draws)
      v6$tuning.output <- tt$to
      a <- tt$par
      sample.fraction <- a$sample.fraction; mtry <- a$mtry; min.node.size <- a$min.node.size
      honesty.fraction <- a$honesty.fraction; honesty.prune.leaves <- a$honesty.prune.leaves
      alpha <- a$alpha; imbalance.penalty <- a$imbalance.penalty
      n_sample <- tt$n_sample
    }
  }
  debiased <- !classification && !replace && oob.error
  ## SPEC 22: one test sends every supplied option to frf_ropts()
  o22 <- NULL
  if (!(missing(case.weights) && missing(class.weights) && missing(split.select.weights) &&
        missing(always.split.variables) && missing(regularization.factor) &&
        missing(regularization.usedepth) && missing(inbag) && missing(holdout) &&
        missing(node.stats))) {
    o22 <- frf_ropts(list(case.weights = case.weights, class.weights = class.weights,
                          split.select.weights = split.select.weights,
                          always.split.variables = always.split.variables,
                          regularization.factor = regularization.factor,
                          regularization.usedepth = regularization.usedepth, inbag = inbag,
                          holdout = holdout, node.stats = node.stats),
                     n, p, K, lev, classification, replace, sample.fraction, num.trees, mtry,
                     poisson.mtry, colnames(xm), et$et, v6, tune.parameters,
                     as.double(imbalance.penalty), n_sample)
    n_sample <- o22$n_sample
  }

  ## SPEC 29: corrected importance widens x to (x, shadows); local importance
  x_eng <- xm
  fk_eng <- px$fac_k
  opts_eng <- o22$opts
  if (imp_mode == 4L || !(is.logical(local.importance) && length(local.importance) == 1L &&
                          !is.na(local.importance) && !local.importance)) {
    w4 <- w4_prepare(imp_mode, local.importance, xm, px$fac_k, seed, o22$opts, quantreg)
    x_eng <- w4$x
    fk_eng <- w4$fac_k
    opts_eng <- w4$opts
  }
  if (pure_split) opts_eng$pure_split <- TRUE  # SPEC 22.8 (probability_frf only)
  if (!is.null(et$opts)) opts_eng <- c(opts_eng, et$opts)  # SPEC 30
  if (!is.null(cs)) opts_eng <- c(opts_eng, cs$opts)  # SPEC 31

  ## ---- engine ---- (frf_cpp_train's arguments, straight to the registered routine: the
  ## R wrapper's 38 promises cost more than the tiny fits can spare)
  res <- .Call(`_roadrunner_frf_cpp_train`, x_eng, y_engine, classification, as.integer(K), mtry,
                   if (is.null(mnc)) as.double(min.node.size) else 0, as.double(min.bucket),
                   as.integer(max_depth_engine), replace, as.integer(n_sample),
                   as.integer(num.trees), seed, keep.inbag, .debug, oob.error,
                   split_path, bins_engine(max.bins), as.integer(num.threads),
                   inject_fail_tree(), fk_eng,
                   if (imp_mode == 1L) 0L else c(0L, 1L, 2L, 1L)[imp_mode],
                   honesty, honesty.fraction, honesty.prune.leaves,
                   as.double(alpha), as.double(imbalance.penalty), poisson.mtry,
                   v6$sw, v6$cl, v6$spc, v6$eG, debiased, write.forest,
                   et$et, et$r, probability, mnc, opts_eng)

  ## ---- result ----
  predictions <- NULL; probabilities <- NULL
  prediction.error <- NA_real_
  if (oob.error) {
    if (classification) {
      ## the engine returns 1-based class codes (NA: never OOB); build the factor and
      ## the error on the codes (same values as factor() and Ops.factor, much cheaper)
      predictions <- res$oob  # = structure(levels =, class =), without its overhead
      attr(predictions, "levels") <- lev
      class(predictions) <- "factor"
      ## SPEC 18: OOB vote fractions (n x K, columns in level order; NA: never OOB)
      probabilities <- res$oob.prob
      dimnames(probabilities) <- list(NULL, lev)
      if (!is.null(v6$sw)) {
        ## SPEC 22.5: weighted by the sample weights over the rows with a prediction
        ok <- !is.na(res$oob)
        if (any(ok)) {
          e <- if (probability) (1 - probabilities[cbind(which(ok), y_engine[ok] + 1L)])^2
               else res$oob[ok] != y_engine[ok] + 1L
          prediction.error <- sum(v6$sw[ok] * e) / sum(v6$sw[ok])
        }
      } else if (probability) {
        ## SPEC 20.2: ranger's error, mean (1 - p_true)^2 over the rows with a prediction
        ok <- !is.na(res$oob)
        if (any(ok)) {
          pt <- probabilities[cbind(which(ok), y_engine[ok] + 1L)]
          prediction.error <- mean((1 - pt)^2)
        }
      } else if (!anyNA(res$oob)) {  # every row OOB somewhere: no subsetting (same values)
        prediction.error <- mean(res$oob != y_engine + 1L)
      } else {
        ok <- !is.na(res$oob)
        if (any(ok)) prediction.error <- mean(res$oob[ok] != y_engine[ok] + 1L)
      }
    } else {
      predictions <- res$oob
      if (!anyNA(predictions) && is.null(v6$sw)) {
        prediction.error <- mean((predictions - y_engine)^2)
      } else if (any(ok <- !is.na(predictions))) {
        prediction.error <- if (is.null(v6$sw)) mean((predictions[ok] - y_engine[ok])^2) else
          sum(v6$sw[ok] * (predictions[ok] - y_engine[ok])^2) / sum(v6$sw[ok])  # SPEC 16.3
      }
    }
  }
  forest <- res$forest
  out <- list(
    predictions = predictions,
    probabilities = probabilities,
    prediction.error = prediction.error,
    num.trees = num.trees,
    mtry = mtry,
    min.node.size = min.node.size,
    min.bucket = min.bucket,
    max.depth = if (is.null(max.depth)) NULL else as.integer(max.depth),
    replace = replace,
    sample.fraction = sample.fraction,
    max.bins = max.bins,
    treetype = if (classification) "Classification" else "Regression",
    levels = lev,
    independent.variable.names = dimnames(xm)[[2L]],  # = colnames(xm), without the closure
    col_types = px$col_types,
    xlevels = px$xlevels,
    na.action = omitted,
    respect.unordered.factors = respect.unordered.factors,
    num.samples = n,
    num.threads = num.threads,
    seed = seed,
    call = call,
    forest = forest,
    honesty = honesty,
    honesty.fraction = honesty.fraction,
    honesty.prune.leaves = honesty.prune.leaves,
    alpha = if (is.null(ms_alpha)) as.double(alpha) else ms_alpha,
    imbalance.penalty = as.double(imbalance.penalty),
    poisson.mtry = poisson.mtry,
    ## SPEC 16.1, as literals at the defaults (no promise is forced)
    sample.weights = NULL, clusters = NULL, equalize.cluster.weights = FALSE,
    ci.group.size = 1L, tuning.output = NULL,
    splitrule = et$rule,
    num.random.splits = et$r,
    minprop = as.double(minprop),
    poisson.tau = as.double(poisson.tau),
    probability = probability,
    quantreg = quantreg,
    ## SPEC 32.10: ranger's and grf's fields
    num.independent.variables = p,
    has.missing.values = anyNA(xm),
    tunable.params = list(sample.fraction = sample.fraction, mtry = mtry,
                          min.node.size = min.node.size, honesty.fraction = honesty.fraction,
                          honesty.prune.leaves = honesty.prune.leaves,
                          alpha = if (is.null(ms_alpha)) as.double(alpha) else ms_alpha,
                          imbalance.penalty = as.double(imbalance.penalty))
  )
  if (debiased) {
    out$debiased.error <- res[["debiased.error"]]
    out$excess.error <- (predictions - y_engine)^2 - out$debiased.error  # SPEC 32.10
  }
  if (!is.null(v6$G)) {  # the values of any supplied v0.6 argument
    out[c("sample.weights", "clusters", "equalize.cluster.weights", "ci.group.size",
          "tuning.output")] <-
      list(sample.weights, clusters, equalize.cluster.weights, v6$G, v6$tuning.output)
    if (!is.null(res$variance)) {
      out$variance.estimates <- res$variance
      if (classification) dimnames(out$variance.estimates) <- list(NULL, lev)  # SPEC 22.8
    }
  }
  out$importance.mode <- importance
  if (imp_mode > 1L) {
    ## SPEC 12: named over the predictors; permutation adds the sd over the T' trees
    ## with an OOB row, and optionally the scaled measure (0 where the sd is 0)
    vi <- res$importance$importance
    if (imp_mode == 3L) {
      sd <- res$importance$sd
      tp <- res$importance$n_trees
      if (tp == 0L)
        warning("frf: no tree has an out-of-bag row; permutation importance is NA",
                call. = FALSE)
      if (scale.permutation.importance) vi <- ifelse(sd == 0, 0, vi / (sd / sqrt(tp)))
      names(sd) <- colnames(xm)
    }
    names(vi) <- colnames(xm)
    out$variable.importance <- vi
    if (imp_mode == 3L) out$importance.sd <- sd
    if (!is.null(res$importance$local))  # SPEC 29.2
      out$variable.importance.local <- w4_local_names(res$importance$local, x, omitted,
                                                      colnames(xm))
  }
  if (keep.inbag) out$inbag.counts <- res$inbag
  if (!is.null(o22)) {
    out[names(o22$store)] <- o22$store  # SPEC 22.1
    ## SPEC 22.3 / 19.3: the manual counts, for regenerating the samples
    if (!is.null(o22$opts$inbag)) out$inbag.manual <- matrix(o22$opts$inbag, n)
  }
  if (!is.null(cs)) out[names(cs$store)] <- cs$store  # SPEC 31
  if (!is.null(class.values)) {  # SPEC 22.2: numeric class values, as ranger
    out$class.values <- class.values
    if (!is.null(out$predictions)) out$predictions <- class.values[res$oob]
  }
  if (keep.data) {  # SPEC 19.3: the rows trained on
    out$X.orig <- if (is.null(omitted)) x else if (is.null(dim(x))) x[-as.integer(omitted)] else
      x[-as.integer(omitted), , drop = FALSE]
    out$Y.orig <- y
  }
  if (.debug) out$debug <- lapply(res$debug, debug_tree, levels = lev)
  ## SPEC 32.10: ranger's and grf's fields (primitives only: tiny fits pay for every call)
  ## (one .Call: R's own arithmetic, without the R-level allocations)
  if (!classification) {
    out$r.squared <- .Call(`_roadrunner_frf_cpp_fit_extras`, y_engine, NULL, NULL, prediction.error)
  } else if (!probability && oob.error) {
    out$confusion.matrix <- .Call(`_roadrunner_frf_cpp_fit_extras`, y_engine, res$oob, lev, 0)
  }
  if (!is.null(formula)) {  # SPEC 32.6 / 32.10 (a plain formula fit equals the x / y fit)
    if (!is.null(xy$terms))
      out[c("dependent.variable.name", "formula.terms")] <- list(xy$depvar, xy$terms)
  } else if (!is.null(dependent.variable.name)) {
    out$dependent.variable.name <- dependent.variable.name
  }
  if (verbose) message("frf: grew ", num.trees, " trees")
  class(out) <- "frf"
  if (quantreg) out <- quantreg_prepare(out, xm, y_engine, keep.inbag)  # SPEC 24.1
  out
}

## Formula interface: y ~ . or y ~ a + b (no interactions or transforms in v0).
formula_xy <- function(formula, data) {
  if (!inherits(formula, "formula")) formula <- stats::as.formula(formula)
  if (is_surv_formula(formula)) return(surv_formula_xy(formula, data))  # SPEC 26.2
  if (inherits(data, "Matrix"))  # SPEC 32.8 (ranger's rule)
    stop("frf: sparse matrices are only supported with x / y", call. = FALSE)
  data <- as.data.frame(data)
  if (length(formula) != 3L)
    stop("frf: the formula needs a response, e.g. y ~ .", call. = FALSE)
  if (!is.name(formula[[2L]])) return(formula_mf(formula, data))  # SPEC 32.6
  resp <- as.character(formula[[2L]])
  if (!resp %in% names(data))
    stop("frf: response '", resp, "' not found in data", call. = FALSE)
  tt <- terms(formula, data = data)
  labs <- gsub("^`|`$", "", attr(tt, "term.labels"))
  if (length(labs) == 0L) stop("frf: the formula has no predictors", call. = FALSE)
  ## SPEC 32.6: transformations and interactions through model.frame
  if (any(attr(tt, "order") != 1L) || !all(labs %in% names(data)))
    return(formula_mf(formula, data))
  ## Predictors in formula term order (y ~ . expands in data order).  SPEC 9c's wording
  ## is ambiguous here; this is the reading the tests assert (y ~ b + a == x[, c(b, a)]).
  list(x = data[, labs, drop = FALSE], y = data[[resp]], depvar = resp)
}

## Predictors -> list(x = numeric double matrix with column names (missing values kept as
## NA / NaN), col_types, xlevels, fac_k) (SPEC 11.1): numeric and logical columns as
## doubles; an unordered factor or character column under "partition" as its 0-based level
## index (fac_k = its number of levels, -1 for other columns); an ordered factor, or any
## factor under "ignore", as its 1-based level index (ordinal).  Enforces SPEC section 1
## except the missing / infinite checks (frf, check_inf).
prep_x <- function(x, ruf = "partition") {
  if (is.data.frame(x)) {
    nm <- names(x)
    p <- length(x)
    xm <- matrix(0, nrow(x), p)
    types <- rep.int("numeric", p)
    fac_k <- rep.int(-1L, p)
    xlev <- vector("list", p)
    for (j in seq_len(p)) {
      v <- x[[j]]
      if (is.character(v)) v <- factor(v)
      if (is.factor(v)) {
        xlev[[j]] <- levels(v)
        if (is.ordered(v) || identical(ruf, "ignore")) {
          types[j] <- "ordinal"
          xm[, j] <- as.integer(v)
        } else {
          types[j] <- "factor"
          fac_k[j] <- length(xlev[[j]])
          xm[, j] <- as.integer(v) - 1L
        }
      } else if (is.numeric(v) || is.logical(v)) {
        xm[, j] <- as.double(v)
      } else {
        stop("frf: predictors must be numeric, logical, factor or character", call. = FALSE)
      }
    }
    colnames(xm) <- nm
  } else {
    if (is.null(dim(x))) {
      if (is.character(x) || is.factor(x))
        stop("frf: x must be a numeric matrix; pass a data.frame for factor or character ",
             "predictors", call. = FALSE)
      x <- matrix(x, ncol = 1L)
    }
    if (!(is.numeric(x) || is.logical(x)) || length(dim(x)) != 2L) {
      if (!inherits(x, "Matrix"))
        stop("frf: x must be a numeric matrix; pass a data.frame for factor or character ",
             "predictors", call. = FALSE)
      x <- densify(x)  # SPEC 32.8
    }
    ## fast path: a double matrix with column names, no row names and no other
    ## attributes is used as is (no copy)
    dn <- dimnames(x)  # (colnames() / rownames() of a matrix, without the closures)
    cn <- dn[[2L]]
    if (is.double(x) && !is.null(cn) && is.null(dn[[1L]]) && length(attributes(x)) == 2L) {
      types <- rep.int("numeric", length(cn))
      names(types) <- cn
      return(list(x = x, col_types = types, xlevels = empty_named_list, fac_k = integer(0)))
    }
    xm <- x
    storage.mode(xm) <- "double"
    attributes(xm) <- list(dim = dim(x), dimnames = dimnames(x))
    if (is.null(colnames(xm))) colnames(xm) <- paste0("X", seq_len(ncol(xm)))
    rownames(xm) <- NULL
    ## every column numeric: no factor codes (fac_k empty), no levels
    types <- rep.int("numeric", ncol(xm))
    names(types) <- colnames(xm)
    return(list(x = xm, col_types = types, xlevels = empty_named_list, fac_k = integer(0)))
  }
  if (is.null(colnames(xm))) colnames(xm) <- paste0("X", seq_len(ncol(xm)))
  rownames(xm) <- NULL
  nm <- colnames(xm)
  names(types) <- nm
  keep <- types != "numeric"
  xlevels <- if (any(keep)) structure(xlev[keep], names = nm[keep]) else empty_named_list
  list(x = xm, col_types = types, xlevels = xlevels, fac_k = if (any(fac_k >= 0L)) fac_k else integer(0))
}

## SPEC 15: alpha in [0, 0.25) (grf), imbalance.penalty >= 0, poisson.mtry TRUE / FALSE.
check_grf_opts <- function(alpha, imbalance.penalty, poisson.mtry) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 ||
      alpha >= 0.25)
    stop("frf: 'alpha' must be a number in [0, 0.25)", call. = FALSE)
  if (!is.numeric(imbalance.penalty) || length(imbalance.penalty) != 1L ||
      !is.finite(imbalance.penalty) || imbalance.penalty < 0)
    stop("frf: 'imbalance.penalty' must be a number >= 0", call. = FALSE)
  if (!is.logical(poisson.mtry) || length(poisson.mtry) != 1L || is.na(poisson.mtry))
    stop("frf: 'poisson.mtry' must be TRUE or FALSE", call. = FALSE)
  invisible(NULL)
}

check_ruf <- function(ruf) {
  if (!identical(ruf, "partition") && !identical(ruf, "ignore"))
    stop("frf: 'respect.unordered.factors' must be \"partition\" or \"ignore\"", call. = FALSE)
}

## SPEC 11.1: +-Inf in training x is an error (missing values are handled elsewhere).
check_inf <- function(xm) {
  if (!all(is.finite(xm) | is.na(xm)))
    stop("frf: infinite values in x are not supported", call. = FALSE)
}

## SPEC 9c / 14.11: NULL draws a seed from R's RNG; a whole number |seed| <= 2^53; or a
## 64-bit seed64 as "0x" + 16 hex digits (kept as that string).
resolve_seed <- function(seed) {
  if (is.null(seed)) return(as.double(sample.int(.Machine$integer.max, 1L)))
  if (is.character(seed) && length(seed) == 1L && !is.na(seed) &&
      grepl("^0x[0-9a-fA-F]{16}$", seed))
    return(seed)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != round(seed) || abs(seed) > 2^53)
    stop("frf: 'seed' must be a whole number or \"0x\" followed by 16 hex digits",
         call. = FALSE)
  as.double(seed)
}

check_count <- function(v, name, min) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v != round(v) || v < min ||
      v > .Machine$integer.max)
    stop("frf: '", name, "' must be a whole number >= ", min, call. = FALSE)
  as.integer(v)
}

# NULL means getOption("roadrunner.nthreads") when that is a positive number, else every
# core.  A value given in the call always wins.
resolve_threads <- function(num.threads) {
  if (is.null(num.threads)) {
    opt <- getOption("roadrunner.nthreads", 0L)
    opt <- if (is.numeric(opt) && length(opt) == 1L) suppressWarnings(as.integer(opt)) else NA
    if (!is.na(opt) && opt > 0L) return(opt)
    num.threads <- frf_cpp_hardware_threads()
    lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
    if (nzchar(lim) && !identical(toupper(lim), "FALSE")) num.threads <- min(num.threads, 2L)
  }
  check_count(num.threads, "num.threads", min = 1)
}

debug_tree <- function(d, levels) {
  nodes <- d$nodes
  nodes <- structure(nodes, class = "data.frame", row.names = .set_row_names(length(nodes$node)))
  lc <- d$leaf_counts
  if (!is.null(lc)) colnames(lc) <- levels
  out <- list(inbag = d$inbag, nodes = nodes, mtry_vars = d$mtry_vars, leaf_counts = lc,
              factor_left = d$factor_left)
  v6 <- intersect(c("sample_rows", "group", "half_rows", "leaf_weight", "clusters",
                    "half_clusters", "honest_split_clusters", "honest_est_clusters"), names(d))
  if (length(v6)) out[v6] <- d[v6]  # SPEC 16.8
  if (!is.null(out$leaf_weight)) {  # SPEC 16.8: m_1 per final node, a nodes column
    out$nodes$leaf_weight <- out$leaf_weight
    out$leaf_weight <- NULL
  }
  if (!is.null(d$perm_delta))  # SPEC 12
    out[c("perm_delta", "oob_rows", "perm_src")] <- d[c("perm_delta", "oob_rows", "perm_src")]
  if (!is.null(d$honest_split)) {  # SPEC 13
    gn <- d$grown_nodes
    out$honest_split <- d$honest_split
    out$honest_est <- d$honest_est
    out$grown_nodes <- structure(gn, class = "data.frame",
                                 row.names = .set_row_names(length(gn$node)))
    out$grown_mtry_vars <- d$grown_mtry_vars
    out$grown_factor_left <- d$grown_factor_left
    out$final_to_grown <- d$final_to_grown
  }
  if (!is.null(d$et)) out$et <- et_frames(d$et)  # SPEC 17.3
  if (!is.null(d$grown_et)) out$grown_et <- et_frames(d$grown_et)
  out
}

## Test hook: getOption("frf.debug.fail_tree") = t (0-based) makes the worker that
## grows tree t throw, to exercise the per-worker exception path.
inject_fail_tree <- function() {
  v <- getOption("frf.debug.fail_tree")  # (no default: getOption skips its %||%)
  if (is.null(v)) return(-1)
  if (!is.numeric(v) || length(v) != 1L || is.na(v)) -1 else as.double(v)
}

## max.bins for the engine: 0 = exact mode.
bins_engine <- function(max.bins) if (is.null(max.bins)) 0L else as.integer(max.bins)

## fit$xlevels with no factor or ordinal predictor (SPEC 11.6)
empty_named_list <- structure(list(), names = character(0))

## ---- SPEC 16: sample weights, clusters, CI groups, tuning (frf()) ----

## the engine's SPEC 16 arguments at their defaults
v6_none <- list(sw = NULL, cl = NULL, spc = 0L, eG = 1L)  # no element named G

## SPEC 16.1: weights of length n, finite, >= 0, no NA (grf's checks)
check_weights <- function(w, n) {
  if (is.null(w)) return(NULL)
  if (!(is.numeric(w) || is.logical(w)) || length(w) != n)
    stop("frf: 'sample.weights' must be a numeric vector with one value per row",
         call. = FALSE)
  w <- as.double(w)
  if (anyNA(w) || any(w < 0) || any(is.infinite(w)))
    stop("frf: 'sample.weights' must be nonnegative and without missing values", call. = FALSE)
  w
}

## SPEC 16.1 / 16.2: 0-based cluster index (sorted unique values, as grf), C and spc
prep_clusters <- function(clusters, n, equalize, sw) {
  if (!is.logical(equalize) || length(equalize) != 1L || is.na(equalize))
    stop("frf: 'equalize.cluster.weights' must be TRUE or FALSE", call. = FALSE)
  if (is.null(clusters)) {
    if (equalize)
      stop("frf: equalize.cluster.weights = TRUE needs 'clusters'", call. = FALSE)
    return(NULL)
  }
  if (!is.null(dim(clusters)) || length(clusters) != n)
    stop("frf: 'clusters' must be a vector with one value per row", call. = FALSE)
  if (anyNA(clusters)) stop("frf: 'clusters' has missing values", call. = FALSE)
  if (equalize && !is.null(sw))
    stop("frf: if equalize.cluster.weights is TRUE, sample.weights must be NULL", call. = FALSE)
  cl <- as.integer(factor(clusters)) - 1L
  sizes <- tabulate(cl + 1L)
  list(cl = cl, C = length(sizes), spc = if (equalize) min(sizes) else max(sizes))
}

## SPEC 16.2 / 14.3: units drawn per tree (rows, or clusters)
grf_ns <- function(units, sf, G) {
  if (G == 1L) round(sf * units) else min(ceiling(2 * sf * floor(units / 2)), floor(units / 2))
}

frf_v06 <- function(n, classification, replace, sample.fraction, num.trees, importance,
                    sample.weights, clusters, equalize, ci.group.size, tune.parameters,
                    oob.error, n_sample, probability = FALSE) {
  G <- check_count(ci.group.size, "ci.group.size", min = 1)
  ## SPEC 22.5: sample weights and clusters also for classification; CI groups need a
  ## probability forest; tuning stays regression-only
  if (classification && !identical(tune.parameters, "none"))
    stop("frf: tune.parameters needs a regression forest", call. = FALSE)
  if (classification && G > 1L && !isTRUE(probability))
    stop("frf: ci.group.size > 1 needs a regression or probability forest", call. = FALSE)
  sw <- check_weights(sample.weights, n)
  if (!is.null(sw) && identical(importance, "permutation"))
    stop("frf: importance = \"permutation\" with sample.weights is not supported",
         call. = FALSE)
  pc <- prep_clusters(clusters, n, equalize, sw)
  if (replace && (!is.null(pc) || G > 1L))
    stop("frf: 'clusters' and ci.group.size > 1 need replace = FALSE", call. = FALSE)
  if (G > 1L && sample.fraction > 0.5)
    stop("frf: 'sample.fraction' must be at most 0.5 when ci.group.size > 1", call. = FALSE)
  if (!identical(tune.parameters, "none") && replace)
    stop("frf: tune.parameters needs replace = FALSE", call. = FALSE)
  out <- list(sw = sw, cl = pc$cl, spc = if (is.null(pc)) 0L else as.integer(pc$spc), G = G, eG = G,
              num.trees = as.integer(G * ceiling(num.trees / G)), n_sample = n_sample)
  if (!is.null(pc) || G > 1L) {
    out$n_sample <- grf_ns(if (is.null(pc)) n else pc$C, sample.fraction, G)
    if (out$n_sample < 1)
      stop("frf: 'sample.fraction' is too small: a tree would get no ",
           if (is.null(pc)) "row" else "cluster", call. = FALSE)
  }
  out
}

## SPEC 16.7 for frf(): small forests at the design's values with the call's other arguments,
## G = 1 and the call's seed (error = mean(debiased.error, na.rm = TRUE)); returns the tuning
## output, the resolved parameters and the final forest's n_sample.
frf_tune <- function(xm, y, n, p, v6, tune.parameters, honesty, cur, fix, num.trees, num.reps,
                     num.draws) {
  tn <- tune_names(tune.parameters, honesty)
  units <- if (is.null(v6$cl)) n else max(v6$cl) + 1L
  ns_of <- function(sf) {
    ns <- if (is.null(v6$cl)) min(max(1, round(sf * n)), n) else round(sf * units)
    if (ns < 1) stop("frf: 'sample.fraction' is too small: a tree would get no cluster",
                     call. = FALSE)
    as.integer(ns)
  }
  fit_err <- function(par, trees) {
    a <- utils::modifyList(cur, par)
    r <- frf_cpp_train(xm, y, FALSE, 0L, as.integer(min(max(a$mtry, 1L), p)),
                       as.double(a$min.node.size), as.double(fix$min.bucket),
                       as.integer(fix$max_depth), FALSE, ns_of(a$sample.fraction),
                       as.integer(trees), fix$seed, FALSE, FALSE, TRUE, fix$split_path, fix$bins,
                       as.integer(fix$threads), -1, fix$fac_k, 0L, honesty,
                       as.double(a$honesty.fraction), a$honesty.prune.leaves, as.double(a$alpha),
                       as.double(a$imbalance.penalty), fix$poisson, v6$sw, v6$cl, v6$spc, 1L, TRUE, FALSE,
                       fix$et, fix$r, FALSE, NULL, NULL)
    mean(r[["debiased.error"]], na.rm = TRUE)
  }
  to <- tune_run(tn, n, p, fix$seed, fit_err, cur[tn], num.trees, num.reps, num.draws)
  a <- utils::modifyList(cur, to$params)
  a$mtry <- as.integer(min(max(a$mtry, 1L), p))
  a$min.node.size <- as.integer(a$min.node.size)
  ns <- if (!is.null(v6$cl) || v6$G > 1L) grf_ns(units, a$sample.fraction, v6$G) else
    ns_of(a$sample.fraction)
  list(to = to, par = a, n_sample = ns)
}
