## Random forests: ported from the frf package's R/ropts.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 22: ranger's frf() options (checks and the engine's option list) and grf's
## probability forest.

## SPEC 22.2: the data.frame interface (dependent.variable.name; SPEC 26.2: with
## status.variable.name, a survival response)
depvar_xy <- function(data, formula, dep, status) {
  if (!is.null(status) && is.null(dep))
    stop("frf: status.variable.name needs dependent.variable.name (the time)", call. = FALSE)
  if (is.null(dep)) return(NULL)
  if (!is.null(formula))
    stop("frf: give 'formula' or 'dependent.variable.name', not both", call. = FALSE)
  if (is.null(data)) stop("frf: 'data' is required with 'dependent.variable.name'", call. = FALSE)
  if (!is.character(dep) || length(dep) != 1L || is.na(dep))
    stop("frf: 'dependent.variable.name' must be one column name", call. = FALSE)
  data <- as.data.frame(data)
  if (!dep %in% names(data))
    stop("frf: response '", dep, "' not found in data", call. = FALSE)
  if (!is.null(status)) {  # SPEC 26.2
    if (!is.character(status) || length(status) != 1L || is.na(status))
      stop("frf: 'status.variable.name' must be one column name", call. = FALSE)
    if (!status %in% names(data))
      stop("frf: status variable '", status, "' not found in data", call. = FALSE)
    return(list(x = data[, !(names(data) %in% c(dep, status)), drop = FALSE],
                y = surv_object(data[[dep]], data[[status]])))
  }
  list(x = data[, names(data) != dep, drop = FALSE], y = data[[dep]])
}

## SPEC 22.2: classification = TRUE on a numeric y (classes sort(unique(y)))
check_classification <- function(classification, y) {
  if (is.null(classification)) return(NULL)
  if (!is.logical(classification) || length(classification) != 1L || is.na(classification))
    stop("frf: 'classification' must be NULL, TRUE or FALSE", call. = FALSE)
  if (classification && is.numeric(y) && !is.factor(y)) sort(unique(y)) else NULL
}

is_flag <- function(v) is.logical(v) && length(v) == 1L && !is.na(v)

## SPEC 22.3 - 22.7: checks; returns the engine's option list (NULL when every option is
## off), the n_sample to use and the values to store in the fit.
frf_ropts <- function(a, n, p, K, lev, classification, replace, sample.fraction, num.trees,
                      mtry, poisson.mtry, vars, et, v6, tune.parameters, imbalance.penalty,
                      n_sample) {
  o <- list()
  st <- list()
  for (nm in c("holdout", "regularization.usedepth", "node.stats"))
    if (!is_flag(a[[nm]])) stop("frf: '", nm, "' must be TRUE or FALSE", call. = FALSE)
  grf_s <- !is.null(v6$cl) || v6$eG > 1L
  ## 22.3 case weights and holdout
  cw <- a$case.weights
  if (!is.null(cw)) {
    if (!(is.numeric(cw) || is.logical(cw)) || !is.null(dim(cw)) || length(cw) != n)
      stop("frf: 'case.weights' must be a numeric vector with one value per row", call. = FALSE)
    cw <- as.double(cw)
    if (anyNA(cw) || any(!is.finite(cw)) || any(cw < 0) || !(sum(cw) > 0))
      stop("frf: 'case.weights' must be finite and nonnegative, without missing values, ",
           "and not all 0", call. = FALSE)
    st$case.weights <- cw
  }
  use_cw <- !is.null(cw) && length(unique(cw)) > 1L
  if (a$holdout && !(use_cw && any(cw == 0)))
    stop("frf: holdout = TRUE needs case.weights (not all equal) with some weights 0",
         call. = FALSE)
  if (use_cw) {
    if (grf_s)
      stop("frf: 'case.weights' cannot be combined with clusters or ci.group.size > 1",
           call. = FALSE)
    sf <- if (a$holdout) sample.fraction * mean(cw > 0) else sample.fraction
    n_sample <- max(1, round(sf * n))
    if (!replace) {
      n_sample <- min(n_sample, n)
      if (sum(cw > 0) < n_sample)
        stop("frf: fewer positive case weights than observations to sample", call. = FALSE)
    }
    o$case_weights <- cw
    o$holdout <- a$holdout
    st$holdout <- a$holdout
  }
  ## 22.3 manual inbag
  ib <- a$inbag
  if (!is.null(ib)) {
    if (!is.list(ib) || length(ib) != num.trees)
      stop("frf: 'inbag' must be a list of num.trees vectors", call. = FALSE)
    if (any(lengths(ib) != n))
      stop("frf: every element of 'inbag' needs one count per observation", call. = FALSE)
    m <- unlist(ib, use.names = FALSE)
    if (!is.numeric(m) || anyNA(m) || any(!is.finite(m)) || any(m < 0) || any(m != round(m)) ||
        any(m > .Machine$integer.max))
      stop("frf: 'inbag' counts must be whole numbers >= 0", call. = FALSE)
    if (any(colSums(matrix(m, n)) == 0))
      stop("frf: a tree in 'inbag' has no in-bag observation", call. = FALSE)
    if (!is.null(cw)) stop("frf: 'inbag' cannot be combined with 'case.weights'", call. = FALSE)
    if (grf_s)
      stop("frf: 'inbag' cannot be combined with clusters or ci.group.size > 1", call. = FALSE)
    o$inbag <- as.integer(m)
  }
  ## 22.5 class weights (level order)
  cl <- a$class.weights
  if (!is.null(cl)) {
    if (!classification)
      stop("frf: 'class.weights' is only for classification", call. = FALSE)
    if (!is.numeric(cl) || length(cl) != K || any(!is.finite(cl)) || any(cl < 0))
      stop("frf: 'class.weights' needs one finite weight >= 0 per class (", K, " values)",
           call. = FALSE)
    st$class.weights <- structure(as.double(cl), names = lev)
    if (any(cl != 1)) {
      if (et)
        stop("frf: 'class.weights' with splitrule = \"extratrees\" is not supported yet",
             call. = FALSE)
      o$class_weights <- as.double(cl)
    }
  }
  ## 22.4 always-split variables and split select weights
  A <- integer(0)
  asv <- a$always.split.variables
  if (!is.null(asv)) {
    if (!is.character(asv) || anyNA(asv) || anyDuplicated(asv) || !all(asv %in% vars))
      stop("frf: 'always.split.variables' must be distinct predictor names", call. = FALSE)
    A <- sort(match(asv, vars)) - 1L
    if (length(A) + mtry > p)
      stop("frf: the number of always-split variables plus mtry cannot exceed the number ",
           "of predictors", call. = FALSE)
    o$always <- as.integer(A)
    st$always.split.variables <- asv
  }
  ssw <- a$split.select.weights
  if (!is.null(ssw)) {
    L <- if (is.list(ssw)) ssw else list(ssw)
    if (is.list(ssw) && length(ssw) != num.trees)
      stop("frf: a 'split.select.weights' list needs one vector per tree", call. = FALSE)
    need <- if (poisson.mtry) 1L else mtry
    for (v in L) {
      if (!is.numeric(v) || length(v) != p || anyNA(v) || any(v < 0) || any(v > 1))
        stop("frf: 'split.select.weights' needs one value in [0, 1] per predictor",
             call. = FALSE)
      pos <- v > 0
      pos[A + 1L] <- FALSE
      if (sum(pos) < need)
        stop("frf: too many zeros in 'split.select.weights': at least mtry variables ",
             "(not always-split) need a positive weight", call. = FALSE)
    }
    o$ssw <- as.double(unlist(L, use.names = FALSE))
    st$split.select.weights <- ssw
  }
  ## 22.6 regularization
  rf <- a$regularization.factor
  if (!is.numeric(rf) || !(length(rf) %in% c(1L, p)) || anyNA(rf) || any(rf < 0) || any(rf > 1))
    stop("frf: 'regularization.factor' needs 1 or p values in [0, 1]", call. = FALSE)
  rf <- rep_len(as.double(rf), p)
  if (any(rf != 1)) {
    if (imbalance.penalty > 0)
      stop("frf: regularization cannot be combined with imbalance.penalty > 0", call. = FALSE)
    o$reg_factor <- rf
    o$reg_depth <- a$regularization.usedepth
    st$regularization.factor <- rf
    st$regularization.usedepth <- a$regularization.usedepth
  }
  ## 22.7
  if (a$node.stats) {
    o$node_stats <- TRUE
    st$node.stats <- TRUE
  }
  if (length(o) && !identical(tune.parameters, "none"))
    stop("frf: tune.parameters cannot be combined with case.weights, inbag, class.weights, ",
         "split.select.weights, always.split.variables, regularization or node.stats",
         call. = FALSE)
  list(opts = if (length(o)) o, n_sample = n_sample, store = st)
}

## ---- SPEC 22.8: grf's probability_forest ----

#' Probability forest (grf)
#'
#' grf's `probability_forest`: `frf(probability = TRUE)` with grf's defaults (honest
#' trees, subsamples of half the rows, Poisson-drawn `mtry`, `alpha = 0.05`,
#' confidence-interval groups of two trees), sample weights in the Gini criterion and
#' the leaves, clusters, and per-class variance estimates. As in grf, a node holding a
#' single class is still split (at the first admissible split) down to `min.node.size`;
#' the ranger-style `frf(probability = TRUE)` stops at such nodes.
#'
#' @param X Predictors (a matrix or data frame, as `frf`'s `x`).
#' @param Y The class labels, a factor.
#' @param num.trees,sample.weights,clusters,equalize.cluster.weights,sample.fraction,mtry,min.node.size
#'   As in grf's `probability_forest`; see [frf()].
#' @param honesty,honesty.fraction,honesty.prune.leaves,alpha,imbalance.penalty,ci.group.size,num.threads,seed
#'   As in grf's `probability_forest`; see [frf()].
#' @param compute.oob.predictions `TRUE` stores the out-of-bag estimates.
#' @param ... Passed to [frf()] (e.g. `max.bins`, `na.action`).
#' @param object A `probability_frf` fit.
#' @param newdata New predictors, or `NULL` for the out-of-bag estimates.
#' @param estimate.variance `TRUE` adds the per-class variance estimates (needs
#'   `ci.group.size >= 2`).
#'
#' @return `probability_frf` returns an object of class `c("probability_frf", "frf")`:
#'   an `frf` fit whose `predictions` is the n x K matrix of out-of-bag class
#'   probabilities (grf's shape), with `variance.estimates` (n x K) and
#'   `class.predictions` (frf's factor). `predict` returns
#'   `list(predictions, variance.estimates)`, each n x K.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' Malley, J. D., Kruppa, J., Dasgupta, A., Malley, K. G. and Ziegler, A. (2012).
#' Probability machines: consistent probability estimation using nonparametric learning
#' machines. *Methods of Information in Medicine*, 51(1), 74--81.
#' \doi{10.3414/ME00-01-0052}
#'
#' @seealso [frf()], [predict.frf()]
#'
#' @examples
#' set.seed(1)
#' X <- matrix(runif(400), 100)
#' Y <- factor(X[, 1] + runif(100) > 1)
#' pf <- probability_frf(X, Y, num.trees = 50, num.threads = 1, seed = 1)
#' predict(pf, X[1:3, ], estimate.variance = TRUE)
#' @export
probability_frf <- function(X, Y, num.trees = 2000, sample.weights = NULL, clusters = NULL,
                            equalize.cluster.weights = FALSE, sample.fraction = 0.5,
                            mtry = min(ceiling(sqrt(ncol(X)) + 20), ncol(X)),
                            min.node.size = 5, honesty = TRUE, honesty.fraction = 0.5,
                            honesty.prune.leaves = TRUE, alpha = 0.05, imbalance.penalty = 0,
                            ci.group.size = 2, compute.oob.predictions = TRUE,
                            num.threads = NULL, seed = NULL, ...) {
  if (!is.factor(Y)) stop("The class labels must be a factor vector.", call. = FALSE)
  if (nlevels(Y) != nlevels(droplevels(Y)))
    warning("The class label vector Y contains unused levels (see `droplevels()` to drop ",
            "unused levels).", call. = FALSE)
  if (!is_flag(compute.oob.predictions))
    stop("frf: 'compute.oob.predictions' must be TRUE or FALSE", call. = FALSE)
  fit <- frf(x = X, y = Y, num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
             replace = FALSE, sample.fraction = sample.fraction, num.threads = num.threads,
             seed = seed, oob.error = compute.oob.predictions, honesty = honesty,
             honesty.fraction = honesty.fraction, honesty.prune.leaves = honesty.prune.leaves,
             alpha = alpha, imbalance.penalty = imbalance.penalty, poisson.mtry = TRUE,
             sample.weights = sample.weights, clusters = clusters,
             equalize.cluster.weights = equalize.cluster.weights,
             ci.group.size = ci.group.size,
             probability = structure(TRUE, pure_split = TRUE), ...)  # SPEC 22.8
  fit$call <- match.call()
  fit$class.predictions <- fit$predictions
  fit$predictions <- fit$probabilities
  ## SPEC 32.10: grf's fields
  fit$num.classes <- length(fit$levels)
  fit$class.names <- fit$levels
  fit$Y.relabeled <- as.numeric(Y) - 1
  class(fit) <- c("probability_frf", "frf")
  fit
}

#' @rdname probability_frf
#' @export
predict.probability_frf <- function(object, newdata = NULL, num.threads = NULL,
                                    estimate.variance = FALSE, ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  if (!is_flag(estimate.variance))
    stop("frf: 'estimate.variance' must be TRUE or FALSE", call. = FALSE)
  if (estimate.variance && (is.null(object$ci.group.size) || object$ci.group.size < 2L))
    stop("frf: estimate.variance = TRUE needs ci.group.size >= 2", call. = FALSE)
  if (is.null(newdata)) {
    if (is.null(object$predictions))
      stop("frf: no out-of-bag predictions stored (fit with compute.oob.predictions = TRUE), ",
           "or pass 'newdata'", call. = FALSE)
    return(list(predictions = object$predictions,
                variance.estimates = if (estimate.variance) object$variance.estimates))
  }
  obj <- object
  class(obj) <- "frf"
  r <- predict.frf(obj, newdata, type = "prob", num.threads = num.threads,
                   estimate.variance = estimate.variance)
  list(predictions = r$predictions,
       variance.estimates = if (estimate.variance) r$variance.estimates)
}

## SPEC 22.5 / 22.8: newdata predictions of a probability forest with sample weights or
## the per-class variance (engine-side, grf's ratio of averages)
predict_prob_v22 <- function(object, x, type, estimate.variance, num.threads) {
  if (!is_flag(estimate.variance))
    stop("frf: 'estimate.variance' must be TRUE or FALSE", call. = FALSE)
  G <- if (is.null(object$ci.group.size)) 1L else object$ci.group.size
  if (estimate.variance && (G < 2L || is.null(object$forest$leaf_prob)))
    stop("frf: estimate.variance = TRUE needs ci.group.size >= 2", call. = FALSE)
  r <- frf_cpp_prob_predict(x, object$forest, length(object$levels), as.integer(object$num.trees),
                            as.integer(G), estimate.variance,
                            if (is.character(object$seed)) object$seed else as.double(object$seed),
                            as.integer(num.threads), anyNA(x))
  prob <- r$prob
  colnames(prob) <- object$levels
  pred <- if (type == "response") cls_values(r$response, object) else prob
  out <- list(predictions = pred, probabilities = prob, num.trees = object$num.trees,
              num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
              treetype = object$treetype, num.samples = nrow(x), type = type)
  if (estimate.variance) {
    colnames(r$variance) <- object$levels
    out$variance.estimates <- r$variance
  }
  structure(out, class = "frf.prediction")
}

## 1-based class codes -> the response: a factor, or (SPEC 22.2) the numeric class values
cls_values <- function(codes, object) {
  if (!is.null(object$class.values)) return(object$class.values[codes])
  attr(codes, "levels") <- object$levels  # = structure(), without its overhead
  class(codes) <- "factor"
  codes
}
