## Random forests: ported from the frf package's R/predict.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

#' Predict with an frf forest
#'
#' Predictions from an `"frf"` forest, for new data or out of bag: class labels, class
#' probabilities, regression means, survival curves, terminal node ids, per-tree
#' predictions, quantiles (with `quantreg = TRUE`), standard errors (infinitesimal
#' jackknife or jackknife-after-bootstrap), grf's little-bag variance estimates and
#' grf's local linear correction.
#'
#' @param object A `"frf"` object.
#' @param data New data: a matrix or data frame with the training predictors. Missing
#' values (`NA`, `NaN`) follow each split's stored direction; infinite values are
#' allowed. Columns are matched by name; a predictor missing from named data is an
#' error. Data without column names (or named data when the fit was trained on an
#' unnamed matrix) are matched by position and must have one column per predictor.
#' Factor, ordered and character columns are matched to the training levels by name, and
#' a value that is not a training level counts as missing; a numeric column for an
#' ordered predictor is its level index. If `data` is missing, the out-of-bag
#' predictions stored by the fit are returned (as grf's `predict` without new data):
#' `predictions` (or the vote fractions with `type = "prob"`), `probabilities`, and with
#' `estimate.variance = TRUE` the out-of-bag variance estimates. This needs a fit with
#' `oob.error = TRUE`.
#' @param type `"response"` (class or mean), `"prob"` (vote fractions, or the averaged
#' leaf proportions of a probability forest; classification only) or `"terminalNodes"`
#' (as ranger: an n x `num.trees` integer matrix of each row's leaf in each tree,
#' 0-based node ids as in [treeInfo()]) or `"quantiles"` (quantile regression forest,
#' for a fit with `quantreg = TRUE`; without `data`, out of bag, which needs `keep.inbag
#' = TRUE` in the fit) or `"se"` (standard errors, as ranger: regression, or per class
#' for a probability forest; needs `data` and `keep.inbag = TRUE` in the fit; the result
#' has `predictions`, the mean of the tree predictions, and `se`).
#' @param num.threads Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
#'   when that is set and every core otherwise.
#' @param x A `"frf.prediction"` object.
#' @param ... Unused: `predict` warns, naming any argument given here.
#' @param newdata grf's name for `data`; give one of the two.
#' @param seed,verbose ranger's arguments, accepted and unused (frf's class ties are
#' already deterministic, and it prints no progress).
#' @param estimate.variance Also return `variance.estimates` (grf's little-bags
#' variance; needs a regression forest grown with `ci.group.size >= 2`).
#' @param predict.all `TRUE` returns one prediction per tree (ranger): an n x
#' `num.trees` matrix of the leaf values, or for classification of the 1-based class
#' indices; `NA` where the leaf is empty (honesty). For a probability forest, an n x
#' classes x `num.trees` array of the leaf class proportions. For a survival forest,
#' `chf` and `survival` are n x times x `num.trees` arrays of the trees' leaf curves
#' (ranger).
#' @param num.trees Predict with the first `num.trees` trees only (ranger); the same as
#' `predict(deforest(object, (num.trees + 1):object$num.trees), data)`.
#' @param quantiles With `type = "quantiles"`: the probabilities, in \[0, 1\]. Each is
#' R's type-7 `quantile` of the row's leaf values over the trees.
#' @param what With `type = "quantiles"`: `NULL`, or a function applied to each row's
#' leaf values (a numeric vector) in place of `quantile`; it must return a numeric
#' vector of the same length for every row, and the result has one row per observation.
#' @param linear.correction.variables `NULL` (no correction), or the predictors (column
#' numbers) of grf's local linear correction: each prediction is then the intercept of a
#' ridge regression of the training outcome on these predictors, centred at the test
#' point and weighted by the forest weights ([get_forest_weights()]). Needs a regression
#' forest grown with `keep.data = TRUE` and without sample weights; the variables must
#' be numeric. The result also carries `ll.lambda`.
#' @param ll.lambda The ridge penalty; `NULL` chooses it from grf's path by the
#' out-of-bag error of the corrected predictions.
#' @param ll.weight.penalty Scale the penalty by each variable's weighted second moment
#' (grf's covariance penalty) instead of the average diagonal.
#' @param se.method For `type = "se"`: `"infjack"` (the infinitesimal jackknife for
#' bagging with Wager, Hastie and Efron's Monte Carlo bias correction and empirical
#' Bayes calibration, whose half-forest draw comes from the fit's seed) or `"jack"` (the
#' bias-corrected jackknife-after-bootstrap; regression only).
#'
#' @return An object of class `"frf.prediction"`. For a survival forest (ranger's) it
#' holds `unique.death.times`, `chf` (the cumulative hazard, one row per observation and
#' one column per time: the mean of the trees' leaf Nelson-Aalen curves) and `survival`
#' (`exp(-chf)`). Otherwise it has elements `predictions` and, for classification,
#' `probabilities` (the vote fractions, or for a forest grown with `probability = TRUE`
#' the leaf class proportions averaged over the trees, whatever `type`). For an honest
#' forest (`honesty = TRUE`) a tree whose leaf for the row is empty gives no prediction:
#' the mean, vote and vote fractions are over the other trees, and a row no tree
#' predicts is `NA`. A forest grown with sample weights predicts grf's ratio of weighted
#' averages over the trees. Every prediction object carries `num.trees`,
#' `num.independent.variables`, `num.samples`, `treetype` and `type`. Without `data`, a
#' regression fit that stores grf's `debiased.error` and `excess.error` (`replace =
#' FALSE`) returns them too.
#'
#' @references
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' Wager, S., Hastie, T. and Efron, B. (2014). Confidence intervals for random forests:
#' the jackknife and the infinitesimal jackknife. *Journal of Machine Learning
#' Research*, 15, 1625--1651.
#'
#' Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine Learning
#' Research*, 7, 983--999.
#'
#' Friedberg, R., Tibshirani, J., Athey, S. and Wager, S. (2021). Local linear forests.
#' *Journal of Computational and Graphical Statistics*, 30(2), 503--517.
#' \doi{10.1080/10618600.2020.1831930}
#'
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [frf()], [as.data.frame.frf.prediction()], [timepoints()], [get_forest_weights()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1)
#' predict(f, mtcars)$predictions
#' head(predict(f)$predictions)  # out of bag
#' predict(f, mtcars[1:3, ], type = "terminalNodes")$predictions[, 1:5]
#' rowMeans(predict(f, mtcars[1:3, ], predict.all = TRUE)$predictions)
#' predict(f, mtcars[1:3, ], num.trees = 10)$predictions
#' q <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1,
#'          quantreg = TRUE)
#' predict(q, mtcars[1:3, ], type = "quantiles")$predictions
#' predict(q, mtcars[1:3, ], type = "quantiles", what = function(v) sd(v))$predictions
#' fl <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1,
#'           keep.data = TRUE)
#' predict(fl, mtcars[1:3, ], linear.correction.variables = c(3, 4), ll.lambda = 0.1)
#' @export
predict.frf <- function(object, data,
                        type = c("response", "prob", "terminalNodes", "quantiles", "se"),
                        num.threads = NULL, ..., estimate.variance = FALSE,
                        predict.all = FALSE, num.trees = object$num.trees,
                        quantiles = c(0.1, 0.5, 0.9), what = NULL,
                        linear.correction.variables = NULL, ll.lambda = NULL,
                        ll.weight.penalty = FALSE, se.method = c("infjack", "jack"),
                        newdata = NULL, seed = NULL, verbose = TRUE) {
  ## SPEC 32.1: grf's 'newdata' spelling; SPEC 32.4: nothing in '...' is silently dropped;
  ## 'seed' and 'verbose' are ranger's formals, accepted and unused (SPEC 32.5)
  if (!missing(newdata) && !is.null(newdata)) {
    if (!missing(data))
      stop("frf: give 'data' or 'newdata', not both", call. = FALSE)
    data <- newdata
  }
  if (...length()) warn_dots(match.call(expand.dots = FALSE)$...)
  type <- if (missing(type)) "response" else match.arg(type)  # (match.arg is costly)
  if (identical(object$treetype, "Survival"))  # SPEC 26.6
    return(predict_surv(object, if (missing(data)) NULL else data, !missing(data), type,
                        num.threads, predict.all, num.trees, estimate.variance,
                        linear.correction.variables))
  if (identical(object$importance.mode, "impurity_corrected") && !missing(data))  # SPEC 29.1
    warning("Forest was grown with 'impurity_corrected' variable importance. For prediction ",
            "it is advised to grow another forest without this importance setting.",
            call. = FALSE)
  if (type == "se")  # SPEC 29.3
    return(predict_se(object, if (missing(data)) NULL else data, !missing(data), se.method,
                      num.threads, num.trees))
  if (type == "quantiles")  # SPEC 24.2
    return(predict_quantreg(object, if (missing(data)) NULL else data, !missing(data),
                            num.threads, num.trees, quantiles, what))
  ## SPEC 25.3: grf's local linear correction
  if (!is.null(linear.correction.variables))
    return(predict_ll_frf(object, if (missing(data)) NULL else data, type, num.threads,
                          estimate.variance, predict.all, num.trees,
                          linear.correction.variables, ll.lambda, ll.weight.penalty))
  classification <- identical(object$treetype, "Classification")
  if (type == "prob" && !classification)
    stop("frf: type = \"prob\" needs a classification forest", call. = FALSE)
  ## SPEC 19.1 / 19.2: leaf ids, per-tree predictions, the first k trees
  ## (at the defaults: no promise forced, no closure called)
  if (type == "terminalNodes" || !(missing(predict.all) || isFALSE(predict.all)) ||
      !(if (missing(num.trees))
          is.numeric(nt <- object$num.trees) && length(nt) == 1L && !is.na(nt)
        else
          is.numeric(num.trees) && length(num.trees) == 1L && !is.na(num.trees) &&
            num.trees == object$num.trees))
    return(predict_19(object, if (missing(data)) NULL else data, !missing(data), type,
                      num.threads, estimate.variance, predict.all, num.trees))
  if (missing(data)) return(predict_oob(object, type, estimate.variance))
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE); only predict() without ",
         "'data' (the out-of-bag values) works", call. = FALSE)
  num.threads <- resolve_threads(num.threads)
  x <- prep_newdata(object, data)
  fo <- object$forest
  if (classification) {
    ## SPEC 22.5 / 22.8: probability forests with sample weights, or the variance
    if (!(missing(estimate.variance) || isFALSE(estimate.variance)) ||
        (!is.null(fo$leaf_weight) && !is.null(fo$leaf_prob)))
      return(predict_prob_v22(object, x, type, estimate.variance, num.threads))
  } else if (!(missing(estimate.variance) || isFALSE(estimate.variance)) ||
             !is.null(fo$leaf_weight)) {
    return(predict_v06(object, x, estimate.variance, num.threads))
  }
  K <- length(object$levels)
  hon <- object$honesty
  ## SPEC 13 / 22.5: leaves that may be empty (NaN): honesty, or sample weights
  nan_leaves <- (is.logical(hon) && length(hon) == 1L && !is.na(hon) && hon) ||  # isTRUE
    !is.null(fo$leaf_weight)
  res <- frf_cpp_predict(x, fo, classification, as.integer(K),
                         as.integer(object$num.trees),
                         if (is.character(object$seed)) object$seed else as.double(object$seed),
                         as.integer(num.threads), anyNA(x), nan_leaves)
  prob <- NULL
  if (!classification) {
    pred <- res$response
  } else if (!is.null(res$prob)) {
    ## SPEC 20.2: a probability forest's averaged leaf proportions (engine-side)
    prob <- res$prob
    dimnames(prob) <- list(NULL, object$levels)  # = colnames<- (no dimnames yet), cheaper
    pred <- if (type == "response") cls_values(res$response, object) else prob
  } else {
    ## SPEC 13: with honesty, the fractions are over the trees that gave a prediction
    ## (a row no tree predicts is NA in every column)
    ## (SPEC 22.5: likewise with sample weights, whose zero-weight leaves give no vote)
    den <- if (nan_leaves) rowSums(res$votes) else object$num.trees
    prob <- res$votes / den
    if (nan_leaves) prob[den == 0, ] <- NA_real_
    dimnames(prob) <- list(NULL, object$levels)  # = colnames<- (no dimnames yet), cheaper
    pred <- if (type == "response") cls_values(res$response, object) else prob
  }
  out <- list(predictions = pred, probabilities = prob, num.trees = object$num.trees,
              num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
              treetype = object$treetype, num.samples = nrow(x), type = type)
  class(out) <- "frf.prediction"
  out
}

## SPEC 18: predict() without data gives the out-of-bag predictions stored by the fit
predict_oob <- function(object, type, estimate.variance) {
  if (!is.logical(estimate.variance) || length(estimate.variance) != 1L ||
      is.na(estimate.variance))
    stop("frf: 'estimate.variance' must be TRUE or FALSE", call. = FALSE)
  if (is.null(object$predictions))
    stop("frf: no out-of-bag predictions stored (fit with oob.error = TRUE), or pass 'data'",
         call. = FALSE)
  if (estimate.variance && is.null(object$variance.estimates))
    stop("frf: estimate.variance = TRUE needs ci.group.size >= 2", call. = FALSE)
  out <- list(predictions = if (type == "prob") object$probabilities else object$predictions,
              probabilities = object$probabilities, num.trees = object$num.trees,
              num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
              treetype = object$treetype, num.samples = length(object$predictions),
              type = type)
  if (estimate.variance) out$variance.estimates <- object$variance.estimates
  ## SPEC 32.18: grf's OOB error columns, when the fit stores them
  if (!is.null(de <- object$debiased.error)) out$debiased.error <- de
  if (!is.null(ex <- object$excess.error)) out$excess.error <- ex
  structure(out, class = "frf.prediction")
}

## SPEC 32.4: the arguments that landed in a predict method's '...'
warn_dots <- function(dots) {
  nm <- names(dots)
  if (is.null(nm)) nm <- character(length(dots))
  nm[is.na(nm) | nm == ""] <- "<unnamed>"
  warning("frf: unused argument(s) in predict(): ", paste(nm, collapse = ", "),
          call. = FALSE)
}

prep_newdata <- function(object, data) {
  vars <- object$independent.variable.names
  ## fast path: a double matrix whose column names are the training names, all predictors
  ## numeric -- the general code below returns it as is
  if (!is.null(vars) && is.double(data) && length(dim(data)) == 2L &&
      identical(dimnames(data)[[2L]], vars) &&
      (is.null(types <- object$col_types) || all(types == "numeric")))
    return(data)
  if (isS4(data) && inherits(data, "Matrix")) data <- densify(data)  # SPEC 32.8
  if (!is.null(ft <- object$formula.terms)) data <- apply_terms(ft, vars, data)  # SPEC 32.6
  p <- length(vars)
  if (is.null(dim(data))) data <- matrix(data, ncol = p)
  nm <- colnames(data)
  if (!is.null(nm) && all(vars %in% nm)) {
    if (!identical(nm, vars)) data <- data[, vars, drop = FALSE]
  } else if (!is.null(nm) &&
             !(ncol(data) == p && !any(nm %in% vars) && identical(vars, paste0("X", seq_len(p))))) {
    ## SPEC 32.2: named new data must contain every training predictor by name (the
    ## exception: training names X1..Xp and new names sharing none of them, grf's position)
    miss <- vars[!(vars %in% nm)]
    stop("frf: One or more independent variables not found in data: ",
         paste(miss[seq_len(min(10L, length(miss)))], collapse = ", "),
         if (length(miss) > 10L) ", ...", call. = FALSE)
  } else if (ncol(data) != p) {
    stop("frf: 'data' must contain the ", p, " predictors used for training",
         call. = FALSE)
  }
  types <- object$col_types
  plain <- is.null(types) || all(types == "numeric")
  if (is.data.frame(data) || !plain) {
    ## SPEC 11.4 / 11.7: factor and ordinal columns are matched to the training levels by
    ## name (an unseen level is missing); a numeric column for an ordinal predictor is the
    ## level index; numeric values for a factor predictor are matched by name too.
    col <- if (is.data.frame(data)) function(j) data[[j]] else function(j) data[, j]
    xm <- matrix(0, nrow(data), p)
    for (j in seq_len(p)) {
      v <- col(j)
      ty <- if (plain) "numeric" else types[[j]]
      if (ty == "numeric") {
        if (is.factor(v) || is.character(v))
          stop("frf: predictor '", vars[j], "' is numeric in training, but 'data' has a ",
               "factor or character column", call. = FALSE)
        xm[, j] <- as.double(v)
      } else if (ty == "ordinal" && !(is.factor(v) || is.character(v))) {
        xm[, j] <- as.double(v)
      } else {
        idx <- match(as.character(v), object$xlevels[[vars[j]]])
        xm[, j] <- if (ty == "factor") idx - 1L else idx
      }
    }
  } else {
    if (is.character(data))
      stop("frf: 'data' must be numeric; pass a data.frame for factor or character columns",
           call. = FALSE)
    ## the engine only reads x: a double matrix is passed as is (no copy)
    xm <- if (is.double(data) && length(dim(data)) == 2L) data else
      matrix(as.double(data), nrow(data), p)
  }
  ## missing values (NA, NaN) follow each node's NA direction (SPEC 11.1, 11.3)
  xm
}

## SPEC 16.3 / 16.6: weighted forests (ratio of averages) and the variance (G >= 2)
predict_v06 <- function(object, x, estimate.variance, num.threads) {
  if (!is.logical(estimate.variance) || length(estimate.variance) != 1L ||
      is.na(estimate.variance))
    stop("frf: 'estimate.variance' must be TRUE or FALSE", call. = FALSE)
  G <- if (is.null(object$ci.group.size)) 1L else object$ci.group.size
  if (estimate.variance && G < 2L)
    stop("frf: estimate.variance = TRUE needs ci.group.size >= 2", call. = FALSE)
  r <- frf_cpp_reg_predict(x, object$forest, as.integer(object$num.trees), as.integer(G),
                           estimate.variance, as.integer(num.threads), anyNA(x))
  out <- list(predictions = r$predictions, num.trees = object$num.trees,
              num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
              treetype = object$treetype, num.samples = nrow(x), type = "response")
  if (estimate.variance) out$variance.estimates <- r$variance
  structure(out, class = "frf.prediction")
}
