## Random forests: ported from the frf package's R/survival.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 26: survival forests.  ranger 0.18.0's survival trees on frf() (a Surv response),
## and grf 2.6.1's survival_forest as survival_frf().  Engine: src/frf_surv.cpp (growth),
## src/frf_survpred.cpp (training glue, prediction).

## ---- SPEC 26.2: the response ----

## A right-censored response from the pieces (no survival:: call: survival is in Suggests)
surv_object <- function(time, status) {
  structure(cbind(time = as.double(time), status = as.double(status)), type = "right",
            class = "Surv")
}

## formula with Surv(a, b) / survival::Surv(a, b) on the left: TRUE
is_surv_formula <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 3L) return(FALSE)
  lhs <- formula[[2L]]
  if (!is.call(lhs)) return(FALSE)
  f <- lhs[[1L]]
  identical(f, as.name("Surv")) ||
    (is.call(f) && identical(f[[1L]], as.name("::")) && identical(f[[3L]], as.name("Surv")))
}

## SPEC 26.2: Surv(a, b) ~ rhs; a and b column names of data; "." excludes them
surv_formula_xy <- function(formula, data) {
  data <- as.data.frame(data)
  lhs <- formula[[2L]]
  if (length(lhs) != 3L || !is.name(lhs[[2L]]) || !is.name(lhs[[3L]]))
    stop("frf: the survival formula needs Surv(time, status) with two column names",
         call. = FALSE)
  tn <- as.character(lhs[[2L]])
  sn <- as.character(lhs[[3L]])
  for (nm in c(tn, sn))
    if (!nm %in% names(data)) stop("frf: response '", nm, "' not found in data", call. = FALSE)
  tt <- terms(formula, data = data)
  labs <- gsub("^`|`$", "", attr(tt, "term.labels"))
  if (length(labs) == 0L || any(attr(tt, "order") != 1L) || !all(labs %in% names(data)))
    stop("frf: only formulas like Surv(time, status) ~ . or ~ a + b are supported",
         call. = FALSE)
  list(x = data[, labs, drop = FALSE], y = surv_object(data[[tn]], data[[sn]]),
       names = c(tn, sn))
}

## the response's time and status (checked); NA kept for na.action
surv_parts <- function(y) {
  if (!identical(attr(y, "type"), "right") || NCOL(y) != 2L)
    stop("frf: only right-censored Surv responses are supported", call. = FALSE)
  tm <- as.double(y[, 1L])
  st <- as.double(y[, 2L])
  if (any(is.infinite(tm))) stop("frf: survival times must be finite", call. = FALSE)
  ok <- !is.na(st)
  if (!all(st[ok] %in% c(0, 1)))
    stop("frf: status must be 0 (censored) or 1 (event); competing risks are not supported",
         call. = FALSE)
  list(time = tm, status = st)
}

## SPEC 26.2: the grid
surv_grid <- function(time, status, time.interest) {
  u <- sort(unique(time[status == 1]))
  if (!length(u)) stop("frf: a survival response needs at least one event", call. = FALSE)
  if (is.null(time.interest)) return(u)
  if (!is.numeric(time.interest) || !length(time.interest) || anyNA(time.interest) ||
      any(!is.finite(time.interest)))
    stop("frf: 'time.interest' must be NULL, a positive integer or a vector of times",
         call. = FALSE)
  if (length(time.interest) == 1L) {
    if (time.interest < 1 || time.interest != round(time.interest))
      stop("frf: time.interest must be a positive integer", call. = FALSE)
    if (length(u) <= time.interest) return(u)
    return(u[unique(round(seq.int(1, length(u), length.out = time.interest)))])
  }
  sort(unique(as.double(time.interest)))
}

## ---- SPEC 26.3: frf() with a Surv response ----

surv_unsupported <- function(e) {
  bad <- character(0)
  if (!is.null(e$sample.weights)) bad <- c(bad, "sample.weights")
  if (!is.null(e$clusters)) bad <- c(bad, "clusters")
  if (!isFALSE(e$equalize.cluster.weights)) bad <- c(bad, "equalize.cluster.weights")
  if (!identical(as.numeric(e$ci.group.size), 1)) bad <- c(bad, "ci.group.size")
  if (!identical(e$tune.parameters, "none")) bad <- c(bad, "tune.parameters")
  if (!isFALSE(e$probability)) bad <- c(bad, "probability")
  if (!isFALSE(e$quantreg)) bad <- c(bad, "quantreg")
  if (!is.null(e$class.weights)) bad <- c(bad, "class.weights")
  if (isTRUE(e$classification)) bad <- c(bad, "classification")
  if (!isFALSE(e$node.stats)) bad <- c(bad, "node.stats")
  if (!identical(as.numeric(e$alpha), 0)) bad <- c(bad, "alpha")
  if (!identical(as.numeric(e$imbalance.penalty), 0)) bad <- c(bad, "imbalance.penalty")
  if (length(bad))
    stop("frf: '", bad[1L], "' is not supported for survival forests", call. = FALSE)
}

surv_rules <- c(logrank = 0L, C = 1L, auc = 1L, C_ignore_ties = 2L, auc_ignore_ties = 2L,
                extratrees = 3L)

## Called by frf() for a Surv response: e is frf()'s frame (x and y already set).
frf_surv <- function(e, mb_missing) {
  surv_unsupported(e)
  call <- e$call
  x <- e$x
  y <- e$y
  sp <- surv_parts(y)
  px <- prep_x(x, e$respect.unordered.factors)
  xm <- px$x
  p <- ncol(xm)
  if (p < 1L) stop("frf: at least 1 predictor is required", call. = FALSE)
  if (length(sp$time) != nrow(xm))
    stop("frf: x and y have different numbers of observations", call. = FALSE)
  na.action <- e$na.action
  tm <- sp$time
  st <- sp$status
  sw_case <- e$case.weights
  inbag <- e$inbag
  omitted <- NULL
  miss <- is.na(tm) | is.na(st)
  if (anyNA(xm)) miss <- miss | rowSums(is.na(xm)) > 0
  if (any(miss)) {
    if (na.action == "na.fail")
      stop("frf: missing values in x or y (na.action = \"na.fail\")", call. = FALSE)
    if (na.action == "na.omit") {
      omitted <- which(miss)
      if (length(omitted) == length(miss))
        stop("frf: every row has a missing value (na.action = \"na.omit\")", call. = FALSE)
      row_names <- if (is.data.frame(x)) attr(x, "row.names") else rownames(x)
      names(omitted) <- if (!is.null(row_names) && !is.numeric(row_names))
        row_names[omitted] else as.character(omitted)
      class(omitted) <- "omit"
      keep <- !miss
      xm <- xm[keep, , drop = FALSE]
      tm <- tm[keep]
      st <- st[keep]
      y <- surv_object(tm, st)  # (subsetting a Surv drops its class without survival)
      if (length(sw_case) == length(miss)) sw_case <- sw_case[keep]
      if (is.list(inbag)) inbag <- lapply(inbag, function(v)
        if (length(v) == length(miss)) v[keep] else v)
    } else if (anyNA(tm) || anyNA(st)) {
      stop("frf: missing values in y; use na.action = \"na.omit\" to drop those rows",
           call. = FALSE)
    }
  }
  check_inf(xm)
  n <- nrow(xm)
  if (n < 2L) stop("frf: at least 2 observations are required", call. = FALSE)
  u <- surv_grid(tm, st, e$time.interest)
  D <- length(u)
  tix <- findInterval(tm, u, left.open = TRUE)  # a_i: the first u >= T_i (0-based), or D

  ## split rule
  splitrule <- e$splitrule
  if (is.null(splitrule)) splitrule <- "logrank"
  ms <- identical(splitrule, "maxstat")  # SPEC 30.6
  if (ms) surv_rule_check(xm, px$fac_k, e$regularization.factor)
  if (!ms && (!is.character(splitrule) || length(splitrule) != 1L ||
              !(splitrule %in% names(surv_rules))))
    stop("frf: splitrule must be \"logrank\", \"extratrees\", \"C\", \"C_ignore_ties\" ",
         "or \"maxstat\" for survival", call. = FALSE)
  rule <- if (ms) 4L else surv_rules[[splitrule]]
  if (rule %in% 1:2) {
    if (anyNA(xm))
      stop("frf: splitrule \"C\" does not support missing values", call. = FALSE)
    if (any(px$fac_k >= 0L))
      stop("frf: unordered factor splitting is not implemented for the C splitting rule; ",
           "use respect.unordered.factors = \"ignore\"", call. = FALSE)
  }
  r <- check_count(e$num.random.splits, "num.random.splits", min = 1)

  num.trees <- check_count(e$num.trees, "num.trees", min = 1)
  mtry <- e$mtry
  if (is.null(mtry)) mtry <- ceiling(sqrt(p))
  mtry <- check_count(mtry, "mtry", min = 0)
  mtry <- as.integer(min(max(mtry, 1L), p))
  min.node.size <- e$min.node.size
  min.node.size <- if (is.null(min.node.size)) 3L else
    check_count(min.node.size, "min.node.size", min = 0)
  min.bucket <- if (mb_missing) 3L else check_count(e$min.bucket, "min.bucket", min = 1)
  max.depth <- e$max.depth
  max_depth_engine <- if (is.null(max.depth)) 0L else
    max(0L, check_count(max.depth, "max.depth", min = -.Machine$integer.max))
  replace <- e$replace
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace))
    stop("frf: 'replace' must be TRUE or FALSE", call. = FALSE)
  sample.fraction <- e$sample.fraction
  if (is.null(sample.fraction)) sample.fraction <- if (replace) 1 else 0.632
  if (!is.numeric(sample.fraction) || length(sample.fraction) != 1L ||
      !is.finite(sample.fraction) || sample.fraction <= 0)
    stop("frf: 'sample.fraction' must be a positive number", call. = FALSE)
  if (!replace && sample.fraction > 1)
    stop("frf: 'sample.fraction' must be at most 1 when replace = FALSE", call. = FALSE)
  n_sample <- max(1, round(sample.fraction * n))
  if (!replace) n_sample <- min(n_sample, n)
  num.threads <- resolve_threads(e$num.threads)
  seed <- resolve_seed(e$seed)
  for (nm in c("oob.error", "keep.inbag", "verbose", "scale.permutation.importance",
               "write.forest", "keep.data"))
    if (!is_flag(e[[nm]])) stop("frf: '", nm, "' must be TRUE or FALSE", call. = FALSE)
  imp_mode <- match(e$importance, c("none", "impurity", "permutation", "impurity_corrected"))
  o22 <- NULL
  opt_names <- c("case.weights", "split.select.weights", "always.split.variables",
                 "regularization.factor", "regularization.usedepth", "inbag", "holdout")
  given <- !vapply(opt_names, function(nm) identical(e[[nm]], formals(frf)[[nm]]), logical(1))
  if (any(given)) {
    o22 <- frf_ropts(list(case.weights = sw_case, class.weights = NULL,
                          split.select.weights = e$split.select.weights,
                          always.split.variables = e$always.split.variables,
                          regularization.factor = e$regularization.factor,
                          regularization.usedepth = e$regularization.usedepth, inbag = inbag,
                          holdout = e$holdout, node.stats = FALSE),
                     n, p, 0L, NULL, FALSE, replace, sample.fraction, num.trees, mtry,
                     e$poisson.mtry, colnames(xm), rule == 3L, v6_none, "none", 0, n_sample)
    n_sample <- o22$n_sample
  }
  status_int <- as.integer(st)
  ## SPEC 29: corrected importance widens x to (x, shadows); no local importance here
  if (!isFALSE(e$local.importance))
    stop("frf: local.importance is not supported for survival forests", call. = FALSE)
  x_eng <- xm
  fk_eng <- px$fac_k
  opts_eng <- o22$opts
  if (imp_mode == 4L) {
    w4 <- w4_prepare(imp_mode, FALSE, xm, px$fac_k, seed, o22$opts, FALSE)
    x_eng <- w4$x
    fk_eng <- w4$fac_k
    opts_eng <- w4$opts
  }
  res <- frf_cpp_surv_train(x_eng, as.integer(tix), status_int, as.double(tm), as.integer(D), 0L, rule,
                            mtry, as.double(min.node.size), as.double(min.bucket),
                            as.integer(max_depth_engine), replace, as.integer(n_sample),
                            as.integer(num.trees), seed, e$keep.inbag, e$oob.error,
                            bins_engine(e$max.bins), as.integer(num.threads), fk_eng,
                            c(0L, 1L, 2L, 1L)[imp_mode], e$honesty, as.double(e$honesty.fraction),
                            e$honesty.prune.leaves, e$poisson.mtry, as.integer(r), e$write.forest,
                            0, NULL, 0L, if (ms) c(opts_eng, list(ms_alpha = e$ms_alpha,
                                                  minprop = as.double(e$minprop))) else opts_eng)
  ## names of the response columns (ranger: from the formula or the data.frame interface)
  dvn <- svn <- NULL
  if (!is.null(e$dependent.variable.name)) {
    dvn <- e$dependent.variable.name
    svn <- e$status.variable.name
  } else if (!is.null(e$formula) && is_surv_formula(stats::as.formula(e$formula))) {
    lhs <- stats::as.formula(e$formula)[[2L]]
    dvn <- as.character(lhs[[2L]])
    svn <- as.character(lhs[[3L]])
  }
  out <- list(predictions = NULL, chf = NULL, survival = NULL, unique.death.times = u,
              prediction.error = NA_real_)
  if (e$oob.error) {
    chf <- res$chf
    chf[res$k == 0L, ] <- NA_real_
    out$chf <- chf
    out$survival <- exp(-chf)
    out$prediction.error <- if (res$P > 0) 1 - 0.5 * res$c2 / res$P else NA_real_
  }
  out <- c(out, list(
    num.trees = num.trees, mtry = mtry, min.node.size = min.node.size,
    min.bucket = min.bucket,
    max.depth = if (is.null(max.depth)) NULL else as.integer(max.depth),
    replace = replace, sample.fraction = sample.fraction, max.bins = e$max.bins,
    treetype = "Survival", levels = NULL, independent.variable.names = colnames(xm),
    col_types = px$col_types, xlevels = px$xlevels, na.action = omitted,
    respect.unordered.factors = e$respect.unordered.factors, num.samples = n,
    num.threads = num.threads, seed = seed, call = call, forest = res$forest,
    honesty = e$honesty, honesty.fraction = e$honesty.fraction,
    honesty.prune.leaves = e$honesty.prune.leaves, alpha = if (ms) e$ms_alpha else 0,
    imbalance.penalty = 0,
    poisson.mtry = e$poisson.mtry, sample.weights = NULL, clusters = NULL,
    equalize.cluster.weights = FALSE, ci.group.size = 1L, tuning.output = NULL,
    splitrule = splitrule, num.random.splits = r, minprop = as.double(e$minprop),
    probability = FALSE, quantreg = FALSE,
    dependent.variable.name = dvn, status.variable.name = svn,
    time.interest = e$time.interest,
    num.independent.variables = ncol(xm)))  # SPEC 32.19
  out$importance.mode <- e$importance
  if (imp_mode > 1L) {
    vi <- res$importance$importance
    if (imp_mode == 3L) {
      sd <- res$importance$sd
      tp <- res$importance$n_trees
      if (tp == 0L)
        warning("frf: no tree has an out-of-bag row; permutation importance is NA",
                call. = FALSE)
      if (e$scale.permutation.importance) vi <- ifelse(sd == 0, 0, vi / (sd / sqrt(tp)))
      names(sd) <- colnames(xm)
      out$importance.sd <- sd
    }
    names(vi) <- colnames(xm)
    out$variable.importance <- vi
  }
  if (e$keep.inbag) out$inbag.counts <- res$inbag
  if (!is.null(o22)) {
    out[names(o22$store)] <- o22$store
    if (!is.null(o22$opts$inbag)) out$inbag.manual <- matrix(o22$opts$inbag, n)
  }
  if (e$keep.data) {
    out$X.orig <- if (is.null(omitted)) x else x[-as.integer(omitted), , drop = FALSE]
    out$Y.orig <- y
  }
  if (e$verbose) message("frf: grew ", num.trees, " trees")
  class(out) <- "frf"
  out
}

## ---- SPEC 26.6: predict ----

predict_surv <- function(object, data, has_data, type, num.threads, predict.all, num.trees,
                         estimate.variance, linear.correction.variables) {
  if (!(type %in% c("response", "terminalNodes")))
    stop("frf: type = \"", type, "\" is not available for survival forests", call. = FALSE)
  if (!isFALSE(estimate.variance))
    stop("frf: estimate.variance is not available for survival forests", call. = FALSE)
  if (!is.null(linear.correction.variables))
    stop("frf: the local linear correction is not available for survival forests",
         call. = FALSE)
  if (!is.logical(predict.all) || length(predict.all) != 1L || is.na(predict.all))
    stop("frf: 'predict.all' must be TRUE or FALSE", call. = FALSE)
  n_tree <- object$num.trees
  k <- check_count(num.trees, "num.trees", min = 1)
  if (k > n_tree) stop("frf: 'num.trees' must be at most the forest's ", n_tree, " trees", call. = FALSE)
  u <- object$unique.death.times
  if (!has_data) {
    if (type == "terminalNodes" || predict.all || k != n_tree)
      stop("frf: predict.all, type = \"terminalNodes\" and num.trees need 'data'",
           call. = FALSE)
    if (is.null(object$chf))
      stop("frf: no out-of-bag predictions stored (fit with oob.error = TRUE), or pass 'data'",
           call. = FALSE)
    return(structure(list(unique.death.times = u, chf = object$chf, survival = object$survival,
                          num.trees = n_tree,
                          num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                          treetype = "Survival",
                          num.samples = nrow(object$chf), type = type),
                     class = "frf.prediction"))
  }
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE); only predict() without ",
         "'data' (the out-of-bag values) works", call. = FALSE)
  if (k < n_tree) object <- keep_trees(object, seq_len(k))
  num.threads <- resolve_threads(num.threads)
  x <- prep_newdata(object, data)
  n <- nrow(x)
  if (type == "terminalNodes")
    return(structure(list(predictions = frf_cpp_leaves(x, object$forest, as.integer(k),
                                                       as.integer(num.threads), anyNA(x)),
                          num.trees = k,
                          num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                          treetype = "Survival", num.samples = n,
                          type = type), class = "frf.prediction"))
  r <- frf_cpp_surv_predict(x, object$forest, as.integer(k), length(u), NULL, predict.all,
                            as.integer(num.threads), anyNA(x))
  chf <- r$chf
  structure(list(unique.death.times = u, chf = chf, survival = exp(-chf), num.trees = k,
                 num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                 treetype = "Survival", num.samples = n, type = type),
            class = "frf.prediction")
}

## SPEC 26.8: the OOB outputs of a (merged) ranger survival forest
surv_oob_recompute <- function(object, num.threads) {
  n_tree <- as.integer(object$num.trees)
  if (is.null(object$X.orig) || is.null(object$Y.orig))
    stop("frf: recomputing the out-of-bag predictions needs the training data; refit with ",
         "keep.data = TRUE, or use compute.oob.predictions = FALSE", call. = FALSE)
  xt <- train_x(object)
  sp <- surv_parts(object$Y.orig)
  w <- frf_cpp_oob_words(sample_spec(object), tree_origins(object), n_tree,
                         as.integer(num.threads))
  r <- frf_cpp_surv_predict(xt, object$forest, n_tree, length(object$unique.death.times), w,
                            FALSE, as.integer(num.threads), anyNA(xt))
  chf <- r$chf
  ok <- r$k > 0L
  chf[!ok, ] <- NA_real_
  pe <- NA_real_
  if (any(ok)) {
    cp <- frf_cpp_harrell_c(sp$time[ok], as.integer(sp$status[ok]), chf[ok, , drop = FALSE])
    if (cp[2L] > 0) pe <- 1 - 0.5 * cp[1L] / cp[2L]
  }
  list(chf = chf, survival = exp(-chf), prediction.error = pe)
}

## ---- ranger's timepoints ----

#' Time points of a survival forest
#'
#' ranger's `timepoints`: the times at which an [frf()] survival forest, or its
#' prediction, estimates the cumulative hazard (`unique.death.times`).
#'
#' @param x A survival `"frf"` fit or its prediction.
#' @param ... Ignored.
#'
#' @return The vector of time points.
#'
#' @seealso [frf()], [predict.frf()], [survival_frf()]
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x <- data.frame(a = rnorm(n), b = rnorm(n))
#' tm <- rexp(n, exp(x$a))
#' cens <- rexp(n, 0.5)
#' y <- structure(cbind(time = pmin(tm, cens), status = as.numeric(tm <= cens)),
#'                type = "right", class = "Surv")
#' f <- frf(x = x, y = y, num.trees = 50, num.threads = 1, seed = 1)
#' head(timepoints(f))
#' p <- predict(f, x[1:2, ])
#' dim(p$survival)
#' @export
timepoints <- function(x, ...) UseMethod("timepoints")

#' @rdname timepoints
#' @export
timepoints.frf <- function(x, ...) {
  if (!identical(x$treetype, "Survival"))
    stop("frf: no timepoints found; the object is not a survival forest", call. = FALSE)
  x$unique.death.times
}

#' @rdname timepoints
#' @method timepoints frf.prediction
#' @export
timepoints.frf.prediction <- function(x, ...) {
  if (!identical(x$treetype, "Survival") || is.null(x$unique.death.times))
    stop("frf: no timepoints found; the object is not a survival prediction", call. = FALSE)
  x$unique.death.times
}

## ---- SPEC 26.9: survival_frf (grf's survival_forest) ----

#' Survival forest (grf)
#'
#' grf's survival forest (grf's `survival_forest`): trees split with the logrank
#' statistic (grf's exact or accelerated rule, each child keeping at least
#' `ceiling(alpha * n)` of the node's failures); the survival curve of an observation is
#' the Kaplan-Meier or Nelson-Aalen estimate of the training data under the forest
#' weights ([get_forest_weights()]) times the sample weights, on the grid
#' `failure.times`.
#'
#' @param X Predictors: a numeric matrix or a data frame (factors as in [frf()]).
#'   Missing values are allowed (`na.action`).
#' @param Y Event or censoring times, non-negative.
#' @param D Event indicator: 1 = event (failure), 0 = censored.
#' @param failure.times The grid of the curves: `NULL` (the unique event times) or an
#'   increasing vector.
#' @param num.trees Number of trees.
#' @param sample.weights Weights of the training rows in the curves (not in the splits).
#' @param clusters,equalize.cluster.weights Clusters of rows, sampled as units (as in
#'   [frf()]).
#' @param sample.fraction Fraction of the rows (or clusters) drawn without replacement
#'   for each tree.
#' @param mtry Variables tried per split; `NULL` is grf's
#'   `min(ceiling(sqrt(p) + 20), p)`.
#' @param min.node.size A node with at most this many rows is not split.
#' @param honesty,honesty.fraction,honesty.prune.leaves Honest trees (grf).
#' @param alpha Each child must keep at least `max(ceiling(alpha * n), 1)` of the node's
#'   failures (n: the node's rows).
#' @param prediction.type Kaplan-Meier or Nelson-Aalen curves (the fit's default type
#'   for `predict`).
#' @param compute.oob.predictions Store the out-of-bag curves as `predictions`.
#' @param fast.logrank Use grf's accelerated logrank approximation.
#' @param poisson.mtry Draw the number of variables per node from a Poisson distribution
#'   with mean `mtry`, as grf.
#' @param max.depth,max.bins,na.action,respect.unordered.factors As in [frf()].
#' @param num.threads Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
#'   when that is set and every core otherwise. Results do not depend on
#'   it.
#' @param seed Seed; `NULL` draws one from R's random number generator.
#' @param object,x A `"survival_frf"` fit.
#' @param newdata New predictors; `NULL` gives out-of-bag predictions.
#' @param prediction.times `"curve"`: each row's curve at every time of `failure.times`;
#'   `"time"`: row i at `failure.times[i]` only.
#' @param ... Unused (`predict` warns, naming any argument given here).
#'
#' @return `survival_frf` returns an object of class `"survival_frf"` with, among
#'   others, `predictions` (the out-of-bag curves, one row per observation and one column
#'   per failure time) and `failure.times`. `predict` returns
#'   `list(predictions, failure.times)`; times before the first failure time are 1, and a
#'   row without forest weights is `NA`.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008). Random
#' survival forests. *The Annals of Applied Statistics*, 2(3), 841--860.
#' \doi{10.1214/08-AOAS169}
#'
#' @seealso [frf()], [timepoints()]
#'
#' @examples
#' set.seed(1)
#' n <- 300
#' X <- matrix(rnorm(n * 3), n, 3)
#' tm <- rexp(n, exp(X[, 1]))
#' cens <- rexp(n, 0.5)
#' Y <- pmin(tm, cens)
#' D <- as.integer(tm <= cens)
#' s <- survival_frf(X, Y, D, num.trees = 50, num.threads = 1, seed = 1)
#' p <- predict(s, X[1:3, ], failure.times = c(0.5, 1, 2))
#' p$predictions
#' @export
survival_frf <- function(X, Y, D, failure.times = NULL, num.trees = 1000, sample.weights = NULL,
                         clusters = NULL, equalize.cluster.weights = FALSE,
                         sample.fraction = 0.5, mtry = NULL, min.node.size = 15,
                         honesty = TRUE, honesty.fraction = 0.5, honesty.prune.leaves = TRUE,
                         alpha = 0.05, prediction.type = c("Kaplan-Meier", "Nelson-Aalen"),
                         compute.oob.predictions = TRUE, fast.logrank = FALSE,
                         poisson.mtry = TRUE, max.depth = NULL, max.bins = NULL,
                         na.action = "na.learn", respect.unordered.factors = "partition",
                         num.threads = NULL, seed = NULL) {
  call <- match.call()
  prediction.type <- match.arg(prediction.type)
  if (!is_flag(fast.logrank)) stop("frf: 'fast.logrank' must be TRUE or FALSE", call. = FALSE)
  s <- grfx_setup(X, num.trees, sample.fraction, mtry, min.node.size, honesty,
                  honesty.fraction, honesty.prune.leaves, alpha, 0, FALSE, poisson.mtry, 1,
                  max.depth,
                  max.bins, na.action, respect.unordered.factors, compute.oob.predictions,
                  num.threads, seed)
  obs <- function(v, nm) {
    if (is.data.frame(v)) v <- v[[1L]]
    if (is.matrix(v) && ncol(v) == 1L) v <- v[, 1L]
    if (!(is.numeric(v) || is.logical(v)) || !is.null(dim(v)) || length(v) != s$n0)
      stop("frf: '", nm, "' must be a numeric vector with one value per row of X", call. = FALSE)
    v <- as.double(v)
    if (!all(is.finite(v))) stop("frf: '", nm, "' has missing or infinite values", call. = FALSE)
    v
  }
  Y <- obs(Y, "Y")
  if (any(Y < 0)) stop("The event times must be non-negative.", call. = FALSE)
  D <- obs(D, "D")
  if (!all(D %in% c(0, 1))) stop("The censor values can only be 0 or 1.", call. = FALSE)
  Y <- grfx_keep(Y, s$keep, s$n0)
  D <- grfx_keep(D, s$keep, s$n0)
  sample.weights <- grfx_keep(sample.weights, s$keep, s$n0)
  clusters <- grfx_keep(clusters, s$keep, s$n0)
  if (is.null(failure.times)) {
    failure.times <- sort(unique(Y[D == 1]))
  } else if (!is.numeric(failure.times) || anyNA(failure.times) ||
             is.unsorted(failure.times, strictly = TRUE)) {
    stop("Argument `failure.times` should be a vector with elements in increasing order.",
         call. = FALSE)
  }
  if (!length(failure.times))
    stop("frf: survival_frf needs at least one failure time", call. = FALSE)
  Y.relabeled <- findInterval(Y, failure.times)
  u <- grfx_units(s, sample.weights, clusters, equalize.cluster.weights, sample.fraction)
  rule <- if (fast.logrank) 11L else 10L
  forest <- frf_cpp_surv_train(s$xm, as.integer(Y.relabeled), as.integer(D), as.double(Y),
                               length(failure.times), 1L, rule, s$mtry, as.double(s$min.node.size),
                               1, as.integer(s$max_depth_engine), FALSE, as.integer(u$n_s), s$T,
                               s$seed, FALSE, FALSE, s$bins, as.integer(s$threads), s$px$fac_k, 0L,
                               honesty, as.double(honesty.fraction), honesty.prune.leaves,
                               poisson.mtry, 1L,
                               TRUE, as.double(alpha), u$pc$cl, u$spc, NULL)$forest
  out <- c(list(predictions = NULL, forest = forest),
           grfx_fields(s, u, sample.fraction, honesty, honesty.fraction, honesty.prune.leaves,
                       alpha, 0, FALSE, poisson.mtry, max.depth, sample.weights, clusters,
                       equalize.cluster.weights, respect.unordered.factors),
           list(X.orig = s$X, Y.orig = Y, Y.relabeled = Y.relabeled, D.orig = D,
                failure.times = failure.times,
                prediction.type = if (prediction.type == "Kaplan-Meier") 0L else 1L,
                fast.logrank = fast.logrank, has.missing.values = anyNA(s$xm),
                n_sample = as.integer(u$n_s), call = call))
  class(out) <- "survival_frf"
  if (compute.oob.predictions)
    out$predictions <- survival_predict_internal(out, NULL, TRUE, out$prediction.type,
                                                 s$threads)
  out
}

## SPEC 19.3's sampling description of a survival_frf fit (grf path, G = 1)
survival_spec <- function(object) {
  pc <- grfx_pc(object)
  list(n = as.integer(object$num.samples), grf = TRUE, replace = FALSE,
       n_sample = as.integer(object$n_sample), honesty = isTRUE(object$honesty),
       honesty_fraction = as.double(object$honesty.fraction), G = 1L,
       clusters = pc$cl, spc = as.integer(if (is.null(pc)) 0L else pc$spc))
}

## SPEC 26.9 / 26.10: curves on the fit's failure times for the query predictors xq (NULL:
## the training predictors); oob: tree t is used for row i only when i is out of bag (xq
## then has the training rows, possibly with modified values).
survival_predict_internal <- function(object, xq, oob, ptype, num.threads) {
  xt <- grfx_x(object)
  if (is.null(xq)) xq <- xt
  sw <- object$sample.weights
  frf_cpp_surv_grf_predict(xq, xt, as.integer(object$Y.relabeled), as.integer(object$D.orig),
                           if (is.null(sw)) NULL else as.double(sw), object$forest,
                           as.integer(object$num.trees), survival_spec(object),
                           tree_origins(object), oob, length(object$failure.times),
                           as.integer(ptype), as.integer(num.threads), anyNA(xq), anyNA(xt))
}

#' @rdname survival_frf
#' @export
predict.survival_frf <- function(object, newdata = NULL, failure.times = NULL,
                                 prediction.times = c("curve", "time"),
                                 prediction.type = c("Kaplan-Meier", "Nelson-Aalen"),
                                 num.threads = NULL, ...) {
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)  # SPEC 32.4
  prediction.times <- match.arg(prediction.times)
  default.type <- length(prediction.type) == 2L
  prediction.type <- match.arg(prediction.type)
  ptype <- if (default.type) object$prediction.type else
    if (prediction.type == "Kaplan-Meier") 0L else 1L
  ft0 <- object$failure.times
  if (is.null(failure.times)) failure.times <- ft0
  if (prediction.times == "curve") {
    if (is.unsorted(failure.times, strictly = TRUE))
      stop("Argument `failure.times` should be a vector with elements in increasing order.",
           call. = FALSE)
  } else {
    nr <- if (is.null(newdata)) object$num.samples else NROW(newdata)
    if (length(failure.times) != nr)
      stop("Argument `failure.times` should be a vector with length equal to the number of ",
           "samples.", call. = FALSE)
  }
  if (is.null(newdata) && identical(as.integer(ptype), as.integer(object$prediction.type)) &&
      !is.null(object$predictions)) {
    pred <- object$predictions
  } else {
    xq <- if (is.null(newdata)) NULL else prep_newdata(object, newdata)
    pred <- survival_predict_internal(object, xq, is.null(newdata), ptype,
                                      resolve_threads(num.threads))
  }
  idx <- findInterval(failure.times, ft0)
  if (prediction.times == "curve") {
    out <- matrix(1, nrow = nrow(pred), ncol = length(failure.times))
    out[, idx > 0] <- pred[, idx]
  } else {
    out <- matrix(1, nrow = nrow(pred), ncol = 1)
    out[idx > 0] <- pred[cbind(seq_along(idx), idx)]
  }
  list(predictions = out, failure.times = failure.times)
}

#' @rdname survival_frf
#' @export
print.survival_frf <- function(x, ...) {
  cat("frf survival forest\n")
  cat("Number of trees:", x$num.trees, "\n")
  cat("Number of training samples:", x$num.samples, "\n")
  vi <- variable_importance(structure(x, class = "frf"))
  vi <- as.data.frame(t(round(vi[, 1L], 3)))
  rownames(vi) <- ""
  cat("Variable importance:", "\n")
  print(vi)
  invisible(x)
}
