## Random forests: ported from the frf package's R/grfreg.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 25: grf 2.6.1's multi_regression_forest, ll_regression_forest (and the local linear
## correction on a regression frf() fit) and boosted_regression_forest, read from its source.

## ---- SPEC 25.1: multi-output regression forest ----

#' Multi-output regression forest
#'
#' Grows a regression forest for several outcomes at once, as grf's
#' `multi_regression_forest`: each split maximises the sum over the outcomes of the
#' usual regression criterion, and the leaves keep each outcome's mean.
#'
#' @param X Predictors, as `x` in [frf()].
#' @param Y The outcomes: a numeric vector, or a matrix or data frame of finite
#'   outcomes.
#' @param num.trees,sample.weights,clusters,equalize.cluster.weights,sample.fraction,mtry,min.node.size
#'   As in [frf()]; `mtry = NULL` is grf's default.
#' @param honesty,honesty.fraction,honesty.prune.leaves,alpha,imbalance.penalty,poisson.mtry,max.depth
#'   As in [frf()].
#' @param max.bins,na.action,respect.unordered.factors,num.threads,seed As in [frf()].
#' @param compute.oob.predictions Store the out-of-bag predictions.
#' @param object,x A `"multi_regression_frf"` fit.
#' @param newdata `NULL` for out-of-bag predictions, or new predictors.
#' @param drop Drop a singleton outcome dimension.
#' @param ... Unused (`predict` warns, naming any argument given here).
#'
#' @return `multi_regression_frf` returns an object of class `"multi_regression_frf"`
#'   with the out-of-bag predictions in `predictions`. `predict` returns
#'   `list(predictions = )`, an n x outcomes matrix with the column names of `Y` (`"Y1"`,
#'   ... when it has none); `NA` for a row without an out-of-bag tree.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [frf()]
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' X <- matrix(runif(n * 3), n, 3)
#' Y <- cbind(a = X[, 1] + rnorm(n), b = X[, 2]^2 + rnorm(n))
#' m <- multi_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
#' predict(m, X[1:3, ])
#' @export
multi_regression_frf <- function(X, Y, num.trees = 2000, sample.weights = NULL,
                                 clusters = NULL, equalize.cluster.weights = FALSE,
                                 sample.fraction = 0.5, mtry = NULL, min.node.size = 5,
                                 honesty = TRUE, honesty.fraction = 0.5,
                                 honesty.prune.leaves = TRUE, alpha = 0.05,
                                 imbalance.penalty = 0, compute.oob.predictions = TRUE,
                                 poisson.mtry = TRUE, max.depth = NULL, max.bins = NULL,
                                 na.action = "na.learn",
                                 respect.unordered.factors = "partition", num.threads = NULL,
                                 seed = NULL) {
  call <- match.call()
  s <- grfx_setup(X, num.trees, sample.fraction, mtry, min.node.size, honesty,
                  honesty.fraction, honesty.prune.leaves, alpha, imbalance.penalty, FALSE,
                  poisson.mtry, 1L, max.depth, max.bins, na.action,
                  respect.unordered.factors, compute.oob.predictions, num.threads, seed)
  n0 <- s$n0
  Y <- grfx_ymat(Y, n0)
  if (!is.null(s$keep)) {
    Y <- Y[s$keep, , drop = FALSE]
    sample.weights <- grfx_keep(sample.weights, s$keep, n0)
    clusters <- grfx_keep(clusters, s$keep, n0)
  }
  u <- grfx_units(s, sample.weights, clusters, equalize.cluster.weights, sample.fraction)
  M <- ncol(Y)
  Ym <- Y
  dimnames(Ym) <- NULL
  forest <- frf_cpp_grf_train(s$xm, 2L, Ym, NULL, NULL, 0L, as.integer(M), NULL, 0, s$mtry,
                              as.double(s$min.node.size), as.integer(s$max_depth_engine),
                              as.integer(u$n_s), s$T, 1L, s$seed, s$bins, as.integer(s$threads),
                              s$px$fac_k, honesty, as.double(honesty.fraction),
                              honesty.prune.leaves, as.double(alpha), as.double(imbalance.penalty),
                              FALSE, poisson.mtry, u$sw, u$pc$cl, u$spc)$forest
  pred <- NULL
  if (compute.oob.predictions)
    pred <- frf_cpp_grf_predict(s$xm, forest, 2L, 0L, as.integer(M), s$T, 1L, TRUE, s$seed,
                                as.integer(u$n_s), FALSE, as.integer(s$threads), anyNA(s$xm),
                                u$pc$cl, u$spc, NULL, NULL, NULL)$predictions
  out <- c(list(predictions = pred, forest = forest, X.orig = s$X, Y.orig = Y),
           grfx_fields(s, u, sample.fraction, honesty, honesty.fraction, honesty.prune.leaves,
                       alpha, imbalance.penalty, FALSE, poisson.mtry, max.depth,
                       sample.weights, clusters, equalize.cluster.weights,
                       respect.unordered.factors),
           list(call = call))
  out$stabilize.splits <- NULL
  out$has.missing.values <- anyNA(s$xm)  # SPEC 32.19
  class(out) <- "multi_regression_frf"
  out
}

#' @rdname multi_regression_frf
#' @export
predict.multi_regression_frf <- function(object, newdata = NULL, num.threads = NULL,
                                         drop = FALSE, ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  if (!is.logical(drop) || length(drop) != 1L || is.na(drop))
    stop("frf: 'drop' must be TRUE or FALSE", call. = FALSE)
  M <- NCOL(object$Y.orig)
  cn <- colnames(object$Y.orig)
  nm <- if (is.null(cn)) paste0("Y", seq_len(M)) else cn
  pr <- if (is.null(newdata) && !is.null(object$predictions) &&
            is.null(object$forest$tree_index)) object$predictions else  # SPEC 19.12
    grfx_predict(object, 2L, 0L, M, newdata, FALSE, num.threads)$predictions
  pr <- matrix(pr, ncol = M)
  colnames(pr) <- nm
  list(predictions = pr[, , drop = drop])
}

#' @rdname multi_regression_frf
#' @export
print.multi_regression_frf <- function(x, ...) {
  cat("frf multi-output regression forest\n\n")
  cat("Number of trees:                 ", x$num.trees, "\n")
  cat("Sample size:                     ", x$num.samples, "\n")
  cat("Number of independent variables: ", length(x$independent.variable.names), "\n")
  cat("Outcomes:                        ", NCOL(x$Y.orig), "\n")
  cat("Mtry:                            ", x$mtry, "\n")
  cat("Minimal node size:               ", x$min.node.size, "\n")
  cat("Sample fraction:                 ", x$sample.fraction, "\n")
  cat("Honesty:                         ", x$honesty, "\n")
  invisible(x)
}

## ---- SPEC 25.2: the local linear prediction ----

## grf's validate_ll_vars / validate_ll_lambda / validate_ll_cutoff (messages after "frf: ")
ll_vars <- function(v, p) {
  if (is.null(v)) return(seq_len(p))
  if (!is.numeric(v) || !length(v) || anyNA(v))
    stop("frf: Linear correction variables must be a vector of integers.", call. = FALSE)
  if (min(v) < 1) stop("frf: Linear correction variables must take positive integer values.",
                       call. = FALSE)
  if (max(v) > p) stop("frf: Invalid range of correction variables.", call. = FALSE)
  if (!is.vector(v) || !all(v == floor(v)))
    stop("frf: Linear correction variables must be a vector of integers.", call. = FALSE)
  as.integer(v)
}
ll_lambda <- function(l) {
  if (!is.numeric(l) || length(l) != 1L || is.na(l))
    stop("frf: Lambda must be a scalar.", call. = FALSE)
  if (l < 0) stop("frf: Lambda cannot be negative.", call. = FALSE)
  as.double(l)
}
ll_cutoff <- function(c, n) {
  if (is.null(c)) return(floor(sqrt(n)))
  if (!is.numeric(c) || length(c) != 1L || is.na(c))
    stop("frf: LL split cutoff must be NULL or a scalar", call. = FALSE)
  if (c < 0 || c > n) stop("frf: Invalid range for LL split cutoff", call. = FALSE)
  as.double(c)
}

## the correction / split variables must be numeric predictors without missing values
ll_numeric <- function(object_types, vars, x, what) {
  if (!is.null(object_types) && any(object_types[vars] != "numeric"))
    stop("frf: ", what, " must be numeric predictors (not factors or ordinals)", call. = FALSE)
  if (anyNA(x[, vars]))
    stop("frf: missing values in the ", what, call. = FALSE)
}

ll_path <- c(0, 0.001, 0.01, 0.05, 0.1, 0.3, 0.5, 0.7, 1, 10)

## SPEC 25.2 on a fit (frf regression, or an ll_regression_frf): list(pred, var, lambda)
ll_core <- function(object, newdata, linear.correction.variables, ll.lambda,
                    ll.weight.penalty, estimate.variance, num.threads) {
  if (!is.logical(ll.weight.penalty) || length(ll.weight.penalty) != 1L ||
      is.na(ll.weight.penalty))
    stop("frf: 'll.weight.penalty' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(estimate.variance) || length(estimate.variance) != 1L ||
      is.na(estimate.variance))
    stop("frf: 'estimate.variance' must be TRUE or FALSE", call. = FALSE)
  G <- if (is.null(object$ci.group.size)) 1L else as.integer(object$ci.group.size)
  if (estimate.variance && G < 2L)
    stop("frf: estimate.variance = TRUE needs ci.group.size >= 2", call. = FALSE)
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE)", call. = FALSE)
  xt <- train_x(object)
  y <- as.double(object$Y.orig)
  p <- ncol(xt)
  C <- ll_vars(linear.correction.variables, p)
  if (is.null(linear.correction.variables) && !is.null(object$col_types)) {
    ## all of them, but a factor cannot enter the local regression
    C <- C[object$col_types[C] == "numeric"]
    if (!length(C))
      stop("frf: the local linear correction needs at least one numeric predictor",
           call. = FALSE)
  }
  if (!is.null(ll.lambda)) ll.lambda <- ll_lambda(ll.lambda)
  ll_numeric(object$col_types, C, xt, "linear correction variables")
  xq <- NULL
  if (!is.null(newdata)) {
    xq <- prep_newdata(object, newdata)
    ll_numeric(NULL, C, xq, "linear correction variables")
  }
  th <- as.integer(resolve_threads(num.threads))
  n_tree <- as.integer(object$num.trees)
  spec <- sample_spec(object)
  org <- tree_origins(object)
  ct <- xt[, C, drop = FALSE]
  run <- function(xx, oob, lam, ev)
    frf_cpp_ll_predict(xx, xt, object$forest, n_tree, spec, org, oob, th, anyNA(xx), anyNA(xt), y, ct,
                       xx[, C, drop = FALSE], as.double(lam), ll.weight.penalty, ev, G, NULL)
  tuned <- NULL
  if (is.null(ll.lambda)) {
    ## grf's tune_ll_regression_forest: OOB on the training rows, always
    tuned <- run(xt, TRUE, ll_path, FALSE)$predictions
    err <- colMeans((tuned - y)^2, na.rm = TRUE)
    if (all(is.nan(err)))
      stop("frf: no training row has an out-of-bag prediction; cannot tune ll.lambda",
           call. = FALSE)
    ll.lambda <- ll_path[which.min(err)]
  }
  if (is.null(xq) && !estimate.variance && !is.null(tuned)) {
    pred <- tuned[, match(ll.lambda, ll_path)]
    return(list(pred = pred, var = NULL, lambda = ll.lambda))
  }
  r <- if (is.null(xq)) run(xt, TRUE, ll.lambda, estimate.variance) else
    run(xq, FALSE, ll.lambda, estimate.variance)
  list(pred = as.vector(r$predictions), var = if (estimate.variance) r$variance,
       lambda = ll.lambda)
}

## ---- SPEC 25.3: predict.frf with linear correction variables ----

predict_ll_frf <- function(object, data, type, num.threads, estimate.variance, predict.all,
                           num.trees, linear.correction.variables, ll.lambda,
                           ll.weight.penalty) {
  if (!identical(object$treetype, "Regression"))
    stop("frf: local linear correction needs a regression forest", call. = FALSE)
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE)", call. = FALSE)
  if (is.null(object$X.orig) || is.null(object$Y.orig))
    stop("frf: the training data are not stored; refit with keep.data = TRUE", call. = FALSE)
  if (!is.null(object$sample.weights))
    stop("frf: sample.weights are currently not supported for local linear forests.",
         call. = FALSE)
  if (!identical(type, "response") || !isFALSE(predict.all) ||
      !(is.numeric(num.trees) && length(num.trees) == 1L && !is.na(num.trees) &&
        num.trees == object$num.trees))
    stop("frf: local linear correction needs type = \"response\", predict.all = FALSE and ",
         "all trees", call. = FALSE)
  r <- ll_core(object, data, linear.correction.variables, ll.lambda, ll.weight.penalty,
               estimate.variance, num.threads)
  out <- list(predictions = r$pred)
  if (isTRUE(estimate.variance)) out$variance.estimates <- r$var
  out <- c(out, list(ll.lambda = r$lambda, num.trees = object$num.trees,
                     num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                     treetype = object$treetype, num.samples = length(r$pred),
                     type = "response"))
  structure(out, class = "frf.prediction")
}

## ---- SPEC 25.4: ll_regression_frf ----

#' Local linear regression forest
#'
#' grf's `ll_regression_forest` (Friedberg et al., 2020): a regression forest whose
#' predictions are local ridge regressions weighted by the forest weights. Optionally
#' the trees split on the residuals of node-wise ridge regressions.
#'
#' @param X Predictors without missing values (a matrix or data frame).
#' @param Y A finite numeric outcome.
#' @param enable.ll.split Split on the residuals of a ridge regression of Y on the split
#'   variables, fitted in each node.
#' @param ll.split.weight.penalty Use the covariance ridge penalty in the splits.
#' @param ll.split.lambda The ridge penalty of the splits.
#' @param ll.split.variables The split regression's predictors (column numbers; `NULL`
#'   for all). They must be numeric.
#' @param ll.split.cutoff Nodes with fewer rows use one overall ridge fit instead;
#'   `NULL` is `floor(sqrt(nrow(X)))`.
#' @param num.trees,clusters,equalize.cluster.weights,sample.fraction,mtry,min.node.size,honesty
#'   As in [frf()]; `mtry = NULL` is grf's default.
#' @param honesty.fraction,honesty.prune.leaves,alpha,imbalance.penalty,ci.group.size,tune.parameters
#'   As in [frf()]. Tuning needs `enable.ll.split = FALSE`.
#' @param tune.num.trees,tune.num.reps,tune.num.draws,poisson.mtry,max.depth,max.bins
#'   As in [frf()].
#' @param respect.unordered.factors,num.threads,seed As in [frf()].
#' @param object,x An `"ll_regression_frf"` fit.
#' @param newdata `NULL` for out-of-bag predictions, or new predictors.
#' @param linear.correction.variables,ll.lambda,ll.weight.penalty As in
#'   [predict.frf()]; `NULL` variables means all numeric predictors.
#' @param estimate.variance Also return variance estimates (needs `ci.group.size >= 2`).
#' @param ... Unused (`predict` warns, naming any argument given here).
#'
#' @details frf reads `ll.split.variables` as column numbers of `X`, as grf documents
#' them. grf 2.6.1 passes them to its C++ code without converting them to zero-based
#' indices (as it does for `linear.correction.variables` at prediction), so each number
#' selects the next column there; with `enable.ll.split = TRUE` and explicit
#' `ll.split.variables` the two packages can therefore grow different trees.
#'
#' @return `ll_regression_frf` returns an object of class `"ll_regression_frf"`.
#'   `predict` returns a data frame with `predictions`, optionally `variance.estimates`,
#'   and `ll.lambda`, the penalty used.
#'
#' @references
#' Friedberg, R., Tibshirani, J., Athey, S. and Wager, S. (2021). Local linear forests.
#' *Journal of Computational and Graphical Statistics*, 30(2), 503--517.
#' \doi{10.1080/10618600.2020.1831930}
#'
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [frf()], [predict.frf()]
#'
#' @examples
#' set.seed(1)
#' n <- 400
#' X <- matrix(runif(n * 3), n, 3)
#' Y <- 3 * X[, 1] + X[, 2] + rnorm(n)
#' l <- ll_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
#' predict(l, X[1:3, ], estimate.variance = TRUE)
#' @export
ll_regression_frf <- function(X, Y, enable.ll.split = FALSE, ll.split.weight.penalty = FALSE,
                              ll.split.lambda = 0.1, ll.split.variables = NULL,
                              ll.split.cutoff = NULL, num.trees = 2000, clusters = NULL,
                              equalize.cluster.weights = FALSE, sample.fraction = 0.5,
                              mtry = NULL, min.node.size = 5, honesty = TRUE,
                              honesty.fraction = 0.5, honesty.prune.leaves = TRUE,
                              alpha = 0.05, imbalance.penalty = 0, ci.group.size = 2,
                              tune.parameters = "none", tune.num.trees = 50,
                              tune.num.reps = 100, tune.num.draws = 1000,
                              poisson.mtry = TRUE, max.depth = NULL, max.bins = NULL,
                              respect.unordered.factors = "partition", num.threads = NULL,
                              seed = NULL) {
  call <- match.call()
  for (nm in c("enable.ll.split", "ll.split.weight.penalty")) {
    v <- get(nm)
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("frf: '", nm, "' must be TRUE or FALSE", call. = FALSE)
  }
  if (is.null(dim(X)) || length(dim(X)) != 2L)
    stop("frf: 'X' must be a matrix or data frame", call. = FALSE)
  if (anyNA(X)) stop("frf: The feature matrix X contains at least one NA.", call. = FALSE)
  if (is.data.frame(Y)) Y <- Y[[1L]]
  if (is.matrix(Y) && ncol(Y) == 1L) Y <- Y[, 1L]
  if (!is.numeric(Y) || !is.null(dim(Y)))
    stop("frf: 'Y' must be a numeric vector", call. = FALSE)
  n <- nrow(X)
  p <- ncol(X)
  if (length(Y) != n) stop("frf: length of Y does not equal nrow(X)", call. = FALSE)
  if (!all(is.finite(Y))) stop("frf: 'Y' has missing or infinite values", call. = FALSE)
  Y <- as.double(Y)
  S <- ll_vars(ll.split.variables, p)
  lam <- ll_lambda(ll.split.lambda)
  cut <- ll_cutoff(ll.split.cutoff, n)
  if (is.null(mtry)) mtry <- min(ceiling(sqrt(p) + 20), p)
  tp <- c("sample.fraction", "mtry", "min.node.size", "honesty.fraction",
          "honesty.prune.leaves", "alpha", "imbalance.penalty")
  ll <- list(enable.ll.split = enable.ll.split, ll.split.weight.penalty = ll.split.weight.penalty,
             ll.split.lambda = lam, ll.split.variables = S, ll.split.cutoff = cut)
  if (!enable.ll.split) {
    ## SPEC 25.4: grf's regression forest, without OOB predictions, keeping the data
    fit <- frf(x = X, y = Y, num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
               max.depth = max.depth, replace = FALSE, sample.fraction = sample.fraction,
               max.bins = max.bins, num.threads = num.threads, seed = seed, oob.error = FALSE,
               respect.unordered.factors = respect.unordered.factors, honesty = honesty,
               honesty.fraction = honesty.fraction,
               honesty.prune.leaves = honesty.prune.leaves, alpha = alpha,
               imbalance.penalty = imbalance.penalty, poisson.mtry = poisson.mtry,
               clusters = clusters, equalize.cluster.weights = equalize.cluster.weights,
               ci.group.size = ci.group.size, tune.parameters = tune.parameters,
               tune.num.trees = tune.num.trees, tune.num.reps = tune.num.reps,
               tune.num.draws = tune.num.draws, keep.data = TRUE)
    fit <- c(fit, ll, list(tunable.params = fit[tp]))
    fit$call <- call
    class(fit) <- "ll_regression_frf"
    return(fit)
  }
  if (!identical(tune.parameters, "none"))
    stop("frf: Tuning is currently only supported when enable.ll.split = FALSE.",
         call. = FALSE)
  s <- grfx_setup(X, num.trees, sample.fraction, mtry, min.node.size, honesty,
                  honesty.fraction, honesty.prune.leaves, alpha, imbalance.penalty, FALSE,
                  poisson.mtry, ci.group.size, max.depth, max.bins, "na.fail",
                  respect.unordered.factors, FALSE, num.threads, seed)
  ll_numeric(s$px$col_types, S, s$xm, "ll split variables")
  u <- grfx_units(s, NULL, clusters, equalize.cluster.weights, sample.fraction)
  XS <- s$xm[, S, drop = FALSE]
  beta <- NULL
  if (cut > 0) {
    ## grf's overall beta (here on the split variables, SPEC 25.4)
    J <- diag(length(S) + 1L)
    J[1, 1] <- 0
    D <- cbind(1, XS)
    beta <- as.vector(solve(t(D) %*% D + lam * J) %*% t(D) %*% Y)
  }
  forest <- frf_cpp_llf_train(s$xm, Y, XS, lam, ll.split.weight.penalty, cut, beta, s$mtry,
                              as.double(s$min.node.size), as.integer(s$max_depth_engine),
                              as.integer(u$n_s), s$T, s$G, s$seed, s$bins, as.integer(s$threads),
                              s$px$fac_k, honesty, as.double(honesty.fraction),
                              honesty.prune.leaves, as.double(alpha), as.double(imbalance.penalty),
                              poisson.mtry, u$pc$cl, u$spc)$forest
  fit <- c(list(forest = forest, X.orig = s$X, Y.orig = Y),
           grfx_fields(s, u, sample.fraction, honesty, honesty.fraction, honesty.prune.leaves,
                       alpha, imbalance.penalty, FALSE, poisson.mtry, max.depth, NULL,
                       clusters, equalize.cluster.weights, respect.unordered.factors),
           ll, list(overall.beta = beta, tuning.output = NULL, call = call))
  fit$stabilize.splits <- NULL
  fit$tunable.params <- fit[tp]
  fit$has.missing.values <- anyNA(s$xm)  # SPEC 32.19
  class(fit) <- "ll_regression_frf"
  fit
}

#' @rdname ll_regression_frf
#' @export
predict.ll_regression_frf <- function(object, newdata = NULL,
                                      linear.correction.variables = NULL, ll.lambda = NULL,
                                      ll.weight.penalty = FALSE, num.threads = NULL,
                                      estimate.variance = FALSE, ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  r <- ll_core(object, newdata, linear.correction.variables, ll.lambda, ll.weight.penalty,
               estimate.variance, num.threads)
  out <- data.frame(predictions = r$pred)
  if (isTRUE(estimate.variance)) out$variance.estimates <- r$var
  out$ll.lambda <- rep(r$lambda, nrow(out))
  out
}

#' @rdname ll_regression_frf
#' @export
print.ll_regression_frf <- function(x, ...) {
  cat("frf local linear regression forest\n\n")
  cat("Number of trees:                 ", x$num.trees, "\n")
  cat("CI group size:                   ", x$ci.group.size, "\n")
  cat("Sample size:                     ", x$num.samples, "\n")
  cat("Number of independent variables: ", length(x$independent.variable.names), "\n")
  cat("Mtry:                            ", x$mtry, "\n")
  cat("Minimal node size:               ", x$min.node.size, "\n")
  cat("Sample fraction:                 ", x$sample.fraction, "\n")
  cat("Honesty:                         ", x$honesty, "\n")
  cat("LL split:                        ", x$enable.ll.split, "\n")
  if (isTRUE(x$enable.ll.split)) {
    cat("LL split lambda:                 ", x$ll.split.lambda, "\n")
    cat("LL split cutoff:                 ", x$ll.split.cutoff, "\n")
  }
  invisible(x)
}

## ---- SPEC 25.5: boosted_regression_frf ----

#' Boosted regression forest
#'
#' grf's `boosted_regression_forest`: a sequence of grf-style regression forests, each
#' fitted to the out-of-bag residuals of the previous ones. Steps are added while a small
#' forest's debiased out-of-bag error improves enough.
#'
#' @param X,Y Predictors and a numeric outcome, as `x` and `y` in [frf()].
#' @param num.trees,sample.weights,clusters,equalize.cluster.weights,sample.fraction,mtry,min.node.size
#'   Of each forest, as in [frf()]; `mtry = NULL` is grf's default.
#' @param honesty,honesty.fraction,honesty.prune.leaves,alpha,imbalance.penalty,ci.group.size
#'   Of each forest, as in [frf()].
#' @param tune.parameters,tune.num.trees,tune.num.reps,tune.num.draws,num.threads,seed
#'   Of each forest, as in [frf()]. Tuning applies to the first forest; the later ones
#'   reuse its parameters. Every forest uses the same seed.
#' @param boost.steps A fixed number of forests, or `NULL` to choose it.
#' @param boost.error.reduction A step is added only if a small forest's debiased error
#'   is at most this fraction of the current one.
#' @param boost.max.steps The most forests when `boost.steps = NULL`.
#' @param boost.trees.tune Trees of the small forest that decides each step.
#' @param object,x A `"boosted_regression_frf"` fit.
#' @param newdata `NULL` for the out-of-bag predictions, or new predictors.
#' @param boost.predict.steps Use only the first forests (new data only).
#' @param ... Unused (`predict` warns, naming any argument given here).
#'
#' @return A list of class `"boosted_regression_frf"` with `forests` (the [frf()]
#'   fits), `error` (each step's mean debiased error) and `predictions` (out of bag).
#'   `predict` returns `data.frame(predictions)`.
#'
#' @references
#' Ghosal, I. and Hooker, G. (2021). Boosting random forests to reduce bias; one-step
#' boosted forest and its variance estimate. *Journal of Computational and Graphical
#' Statistics*, 30(2), 493--502. \doi{10.1080/10618600.2020.1820345}
#'
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [frf()], [ll_regression_frf()]
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' X <- matrix(runif(n * 3), n, 3)
#' Y <- 3 * X[, 1] + X[, 2]^2 + rnorm(n)
#' b <- boosted_regression_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
#' predict(b, X[1:3, ])
#' @export
boosted_regression_frf <- function(X, Y, num.trees = 2000, sample.weights = NULL,
                                   clusters = NULL, equalize.cluster.weights = FALSE,
                                   sample.fraction = 0.5, mtry = NULL, min.node.size = 5,
                                   honesty = TRUE, honesty.fraction = 0.5,
                                   honesty.prune.leaves = TRUE, alpha = 0.05,
                                   imbalance.penalty = 0, ci.group.size = 2,
                                   tune.parameters = "none", tune.num.trees = 10,
                                   tune.num.reps = 100, tune.num.draws = 1000,
                                   boost.steps = NULL, boost.error.reduction = 0.97,
                                   boost.max.steps = 5, boost.trees.tune = 10,
                                   num.threads = NULL, seed = NULL) {
  if (!is.numeric(boost.error.reduction) || length(boost.error.reduction) != 1L ||
      is.na(boost.error.reduction) || boost.error.reduction < 0 || boost.error.reduction > 1)
    stop("frf: boost.error.reduction must be between 0 and 1", call. = FALSE)
  if (!is.null(boost.steps)) boost.steps <- check_count(boost.steps, "boost.steps", min = 1)
  boost.max.steps <- check_count(boost.max.steps, "boost.max.steps", min = 1)
  boost.trees.tune <- check_count(boost.trees.tune, "boost.trees.tune", min = 1)
  if (is.null(mtry)) mtry <- min(ceiling(sqrt(NCOL(X)) + 20), NCOL(X))
  seed <- resolve_seed(seed)
  rf <- function(y, trees, par, tune)
    frf(x = X, y = y, num.trees = trees, mtry = par$mtry, min.node.size = par$min.node.size,
        replace = FALSE, sample.fraction = par$sample.fraction, num.threads = num.threads,
        seed = seed, honesty = honesty, honesty.fraction = par$honesty.fraction,
        honesty.prune.leaves = as.logical(par$honesty.prune.leaves), alpha = par$alpha,
        imbalance.penalty = par$imbalance.penalty, poisson.mtry = TRUE,
        sample.weights = sample.weights, clusters = clusters,
        equalize.cluster.weights = equalize.cluster.weights, ci.group.size = ci.group.size,
        tune.parameters = tune, tune.num.trees = tune.num.trees,
        tune.num.reps = tune.num.reps, tune.num.draws = tune.num.draws)
  par <- list(sample.fraction = sample.fraction, mtry = mtry, min.node.size = min.node.size,
              honesty.fraction = honesty.fraction, honesty.prune.leaves = honesty.prune.leaves,
              alpha = alpha, imbalance.penalty = imbalance.penalty)
  f1 <- rf(Y, num.trees, par, tune.parameters)
  tunable <- f1[names(par)]  # the first forest's resolved (tuned) parameters
  Y.hat <- f1$predictions
  err <- f1$debiased.error
  forests <- list(f1)
  error <- list(mean(err))
  step <- 1L
  repeat {
    step <- step + 1L
    R <- Y - Y.hat
    if (!is.null(boost.steps)) {
      if (step > boost.steps) break
    } else if (step > boost.max.steps) {
      break
    }
    if (anyNA(R))  # SPEC 25.5: a row without an OOB prediction has no residual
      stop("frf: some rows have no out-of-bag prediction after boosting step ", step - 1L,
           "; use more trees", call. = FALSE)
    if (is.null(boost.steps)) {
      small <- rf(R, boost.trees.tune, tunable, "none")
      if (!(mean(small$debiased.error, na.rm = TRUE) <=
            boost.error.reduction * mean(err, na.rm = TRUE))) break
    }
    fk <- rf(R, num.trees, tunable, "none")
    Y.hat <- Y.hat + fk$predictions
    err <- fk$debiased.error
    forests[[step]] <- fk
    error[[step]] <- mean(err)
  }
  structure(list(forests = forests, error = error, predictions = Y.hat),
            class = "boosted_regression_frf")
}

#' @rdname boosted_regression_frf
#' @export
predict.boosted_regression_frf <- function(object, newdata = NULL, boost.predict.steps = NULL,
                                           num.threads = NULL, ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  if (is.null(newdata)) return(data.frame(predictions = object$predictions))
  forests <- object$forests
  k <- length(forests)
  if (!is.null(boost.predict.steps))
    k <- min(check_count(boost.predict.steps, "boost.predict.steps", min = 1), k)
  Y.hat <- 0
  for (f in seq_len(k))
    Y.hat <- Y.hat + predict(forests[[f]], newdata, num.threads = num.threads)$predictions
  data.frame(predictions = Y.hat)
}

#' @rdname boosted_regression_frf
#' @export
print.boosted_regression_frf <- function(x, ...) {
  cat("frf boosted regression forest\n")
  cat("Number of forests: ", length(x$forests), "\n")
  invisible(x)
}
