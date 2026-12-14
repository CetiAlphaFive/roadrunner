## Random forests: ported from the frf package's R/quantile.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 24: quantile forests.  ranger 0.18.0's quantreg (Meinshausen 2006) on frf(), and
## grf 2.6.1's quantile_forest, read from their source.  Engine: src/frf_quantile.cpp, and the
## vector path's quantile mode (src/frf_multi.cpp, mode 4).

## quantiles: numeric, no NA, at least one; open = TRUE: in (0, 1) (grf), else [0, 1]
check_quantiles <- function(quantiles, open) {
  if (!is.numeric(quantiles) || length(quantiles) < 1L || anyNA(quantiles))
    stop("frf: 'quantiles' must be a non-empty numeric vector without NA", call. = FALSE)
  if (open && (min(quantiles) <= 0 || max(quantiles) >= 1))
    stop("frf: 'quantiles' must be in (0, 1)", call. = FALSE)
  if (!open && (min(quantiles) < 0 || max(quantiles) > 1))
    stop("frf: 'quantiles' must be in [0, 1]", call. = FALSE)
  as.double(quantiles)
}

## ---- SPEC 24.1: frf(..., quantreg = TRUE) ----

## Called at the end of frf(): the leaf draws (forest$qvalue) and, with keep.inbag, the
## out-of-bag draws.  xm / y: the predictors and response as the fit read them.
quantreg_prepare <- function(fit, xm, y, keep.inbag) {
  r <- frf_cpp_quantreg_prepare(xm, as.double(y), fit$forest, as.integer(fit$num.trees),
                                sample_spec(fit), tree_origins(fit), as_seed(fit$seed),
                                keep.inbag, as.integer(fit$num.threads), anyNA(xm))
  fit$forest$qvalue <- r$qvalue
  if (keep.inbag) {
    if (r$minoob < 10L)
      stop("frf: too few trees for out-of-bag quantile regression", call. = FALSE)
    fit$random.node.values.oob <- r$oob
  }
  fit
}

quantreg_check <- function(classification, sample.weights, write.forest) {
  if (classification)
    stop("frf: quantreg = TRUE needs a regression forest", call. = FALSE)
  if (!is.null(sample.weights))
    stop("frf: quantreg = TRUE does not support sample.weights", call. = FALSE)
  if (!write.forest)
    stop("frf: quantreg = TRUE needs write.forest = TRUE", call. = FALSE)
}

## SPEC 24.2: predict.frf(type = "quantiles")
predict_quantreg <- function(object, data, has_data, num.threads, num.trees, quantiles, what) {
  if (is.null(object$forest) || is.null(object$forest$qvalue))
    stop("frf: set quantreg = TRUE in frf() for quantile prediction", call. = FALSE)
  if (is.null(what)) quantiles <- check_quantiles(quantiles, open = FALSE)
  else if (!is.function(what))
    stop("frf: 'what' must be NULL or a function", call. = FALSE)
  n_tree <- object$num.trees
  k <- check_count(num.trees, "num.trees", min = 1)
  if (k > n_tree) stop("frf: 'num.trees' must be at most the forest's ", n_tree, " trees", call. = FALSE)
  num.threads <- resolve_threads(num.threads)
  if (!has_data) {
    if (is.null(object$random.node.values.oob))
      stop("frf: set keep.inbag = TRUE in frf() for out-of-bag quantile prediction, or ",
           "pass 'data'", call. = FALSE)
    if (!is.null(object$forest$tree_index) || k != n_tree)
      stop("frf: out-of-bag quantiles need the whole forest as fitted (not deforested, ",
           "merged or with num.trees < num.trees of the fit); pass 'data'", call. = FALSE)
    v <- object$random.node.values.oob
  } else {
    if (k < n_tree) object <- keep_trees(object, seq_len(k))
    x <- prep_newdata(object, data)
    leaves <- frf_cpp_leaves(x, object$forest, as.integer(k), as.integer(num.threads), anyNA(x))
    v <- object$forest$qvalue[leaves + rep(object$forest$tree_offsets[seq_len(k)],
                                           each = nrow(x)) + 1L]
    v[is.nan(v)] <- NA_real_
    dim(v) <- c(nrow(x), k)
  }
  n <- nrow(v)
  if (is.null(what)) {
    pred <- frf_cpp_quantile_type7(v, quantiles, as.integer(num.threads))
    colnames(pred) <- paste("quantile=", quantiles)
  } else {
    res <- lapply(seq_len(n), function(i) {
      vi <- v[i, ]
      what(vi[!is.na(vi)])
    })
    r <- if (n) length(res[[1L]]) else 0L
    if (!all(vapply(res, function(z) is.numeric(z) && length(z) == r, logical(1))))
      stop("frf: 'what' must return a numeric vector of the same length for every row",
           call. = FALSE)
    pred <- matrix(as.double(unlist(res, use.names = FALSE)), n, r, byrow = TRUE)
  }
  structure(list(predictions = pred, num.trees = k,
                 num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                 treetype = object$treetype,
                 num.samples = n, type = "quantiles"),
            class = "frf.prediction")
}

## ---- SPEC 24.3: quantile_frf ----

#' Quantile forest (grf)
#'
#' grf's quantile forest (Athey, Tibshirani and Wager 2019; grf's `quantile_forest`):
#' trees split on the response relabelled per node into the classes between its sample
#' quantiles at `quantiles`, with grf's probability-forest criterion; conditional
#' quantiles are the weighted empirical quantiles of the training responses under the
#' forest weights ([get_forest_weights()]).
#'
#' @param X Predictors: a numeric matrix or a data frame (factors as in [frf()]).
#'   Missing values are allowed (`na.action`).
#' @param Y The response, a finite numeric vector.
#' @param num.trees Number of trees.
#' @param quantiles Quantiles (in (0, 1)) used for the relabelling, and the default
#'   quantiles of `predict`. They are used sorted and without duplicates for the splits.
#' @param regression.splitting `TRUE`: split with grf's regression criterion instead of
#'   the quantile relabelling.
#' @param clusters,equalize.cluster.weights Clusters of rows, sampled as units (as in
#'   [frf()]).
#' @param sample.fraction Fraction of the rows (or clusters) drawn without replacement
#'   for each tree.
#' @param mtry Variables tried per split; `NULL` is grf's
#'   `min(ceiling(sqrt(p) + 20), p)`.
#' @param min.node.size A node with at most this many rows is not split.
#' @param honesty,honesty.fraction,honesty.prune.leaves Honest trees (grf).
#' @param alpha Each child must keep at least `ceiling(alpha * n)` of the node's n rows.
#' @param imbalance.penalty grf's penalty on unbalanced splits.
#' @param compute.oob.predictions Store the out-of-bag quantile predictions at
#'   `quantiles` as `predictions`.
#' @param poisson.mtry Draw the number of variables per node from a Poisson distribution
#'   with mean `mtry`, as grf.
#' @param max.depth,max.bins,na.action,respect.unordered.factors As in [frf()].
#' @param num.threads Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
#'   when that is set and every core otherwise. Results do not depend on
#'   it.
#' @param seed Seed; `NULL` draws one from R's random number generator.
#' @param object,x A `"quantile_frf"` fit.
#' @param newdata New predictors; `NULL` gives out-of-bag predictions.
#' @param ... Unused (`predict` warns, naming any argument given here).
#'
#' @return `quantile_frf` returns an object of class `"quantile_frf"`. `predict` returns
#'   `list(predictions = )`, a matrix with one row per observation and one column per
#'   quantile (in the order given). A row without forest weights (out of bag in no tree)
#'   is `NA`.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine Learning
#' Research*, 7, 983--999.
#'
#' @seealso [frf()], [predict.frf()]
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(300 * 3), 300, 3)
#' Y <- X[, 1] + (1 + abs(X[, 2])) * rnorm(300)
#' q <- quantile_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
#' predict(q, X[1:3, ])$predictions
#' head(predict(q, quantiles = 0.5)$predictions)  # out of bag
#' @export
quantile_frf <- function(X, Y, num.trees = 2000, quantiles = c(0.1, 0.5, 0.9),
                         regression.splitting = FALSE, clusters = NULL,
                         equalize.cluster.weights = FALSE, sample.fraction = 0.5, mtry = NULL,
                         min.node.size = 5, honesty = TRUE, honesty.fraction = 0.5,
                         honesty.prune.leaves = TRUE, alpha = 0.05, imbalance.penalty = 0,
                         compute.oob.predictions = FALSE, poisson.mtry = TRUE,
                         max.depth = NULL, max.bins = NULL, na.action = "na.learn",
                         respect.unordered.factors = "partition", num.threads = NULL,
                         seed = NULL) {
  call <- match.call()
  quantiles <- check_quantiles(quantiles, open = TRUE)
  if (!is.logical(regression.splitting) || length(regression.splitting) != 1L ||
      is.na(regression.splitting))
    stop("frf: 'regression.splitting' must be TRUE or FALSE", call. = FALSE)
  s <- grfx_setup(X, num.trees, sample.fraction, mtry, min.node.size, honesty,
                  honesty.fraction, honesty.prune.leaves, alpha, imbalance.penalty, FALSE,
                  poisson.mtry, 1, max.depth, max.bins, na.action, respect.unordered.factors,
                  compute.oob.predictions, num.threads, seed)
  if (is.data.frame(Y)) Y <- Y[[1L]]
  if (is.matrix(Y) && ncol(Y) == 1L) Y <- Y[, 1L]
  if (!is.numeric(Y) || !is.null(dim(Y)) || length(Y) != s$n0)
    stop("frf: 'Y' must be a numeric vector with one value per row of X", call. = FALSE)
  if (!all(is.finite(Y))) stop("frf: 'Y' has missing or infinite values", call. = FALSE)
  Y <- grfx_keep(as.double(Y), s$keep, s$n0)
  clusters <- grfx_keep(clusters, s$keep, s$n0)
  u <- grfx_units(s, NULL, clusters, equalize.cluster.weights, sample.fraction)
  mode <- if (regression.splitting) 2L else 4L
  forest <- frf_cpp_grf_train(s$xm, mode, Y, NULL, NULL, 0L, 1L,
                              if (mode == 4L) sort(unique(quantiles)) else NULL, 0, s$mtry,
                              as.double(s$min.node.size), as.integer(s$max_depth_engine),
                              as.integer(u$n_s), s$T, 1L, s$seed, s$bins, as.integer(s$threads),
                              s$px$fac_k, honesty, as.double(honesty.fraction),
                              honesty.prune.leaves, as.double(alpha), as.double(imbalance.penalty),
                              FALSE, poisson.mtry, NULL, u$pc$cl, u$spc)$forest
  out <- c(list(predictions = NULL, forest = forest),
           grfx_fields(s, u, sample.fraction, honesty, honesty.fraction, honesty.prune.leaves,
                       alpha, imbalance.penalty, FALSE, poisson.mtry, max.depth, NULL, clusters,
                       equalize.cluster.weights, respect.unordered.factors),
           list(X.orig = s$X, Y.orig = Y, quantiles.orig = quantiles,
                regression.splitting = regression.splitting,
                has.missing.values = anyNA(s$xm), n_sample = as.integer(u$n_s),
                call = call))
  class(out) <- "quantile_frf"
  if (compute.oob.predictions) out$predictions <- quantile_predict(out, NULL, quantiles, s$threads)
  out
}

## SPEC 19.3's sampling description of a quantile_frf fit (grf path, G = 1)
quantile_spec <- function(object) {
  pc <- grfx_pc(object)
  list(n = as.integer(object$num.samples), grf = TRUE, replace = FALSE,
       n_sample = as.integer(object$n_sample), honesty = isTRUE(object$honesty),
       honesty_fraction = as.double(object$honesty.fraction), G = 1L,
       clusters = pc$cl, spc = as.integer(if (is.null(pc)) 0L else pc$spc))
}

quantile_predict <- function(object, newdata, quantiles, num.threads) {
  xt <- grfx_x(object)
  xq <- if (is.null(newdata)) xt else prep_newdata(object, newdata)
  n_tree <- as.integer(object$num.trees)
  org <- tree_origins(object)  # SPEC 19.11: deforested or merged fits keep their origins
  frf_cpp_quantile_predict(xq, xt, as.double(object$Y.orig), object$forest, n_tree,
                           quantile_spec(object), org, is.null(newdata), as.double(quantiles),
                           as.integer(num.threads), anyNA(xq), anyNA(xt))
}

#' @rdname quantile_frf
#' @export
predict.quantile_frf <- function(object, newdata = NULL, quantiles = NULL, num.threads = NULL,
                                 ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  quantiles <- if (is.null(quantiles)) object$quantiles.orig else
    check_quantiles(quantiles, open = TRUE)
  if (is.null(newdata) && identical(quantiles, object$quantiles.orig) &&
      !is.null(object$predictions))
    return(list(predictions = object$predictions))
  list(predictions = quantile_predict(object, newdata, quantiles, resolve_threads(num.threads)))
}

#' @rdname quantile_frf
#' @export
print.quantile_frf <- function(x, ...) {
  cat("frf quantile forest\n")
  cat("Number of trees:", x$num.trees, "\n")
  cat("Number of training samples:", x$num.samples, "\n")
  vi <- variable_importance(structure(x, class = "frf"))
  vi <- as.data.frame(t(round(vi[, 1L], 3)))
  rownames(vi) <- ""
  cat("Variable importance:", "\n")
  print(vi)
  invisible(x)
}
