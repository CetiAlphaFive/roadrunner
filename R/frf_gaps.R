## Random forests: ported from the frf package's R/gaps.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 32: audit gaps (formula terms, "order" factors, sparse x, S3 methods, fit fields)

## ---- SPEC 32.6: formulas with transformations and interactions ----

## list(x, y, terms, depvar): the predictors built from the formula's terms
formula_mf <- function(formula, data) {
  tt <- stats::terms(formula, data = data)
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  tx <- stats::delete.response(stats::terms(mf))  # keeps model.frame's predvars
  ## the training columns the predictors read (predict requires them by name)
  attr(tx, "frf.vars") <- intersect(all.vars(tx), names(data))
  list(x = terms_x(tx, mf), y = stats::model.response(mf), terms = tx,
       depvar = all.vars(formula[[2L]])[1L])
}

unquote <- function(s) gsub("^`|`$", "", s)

## the predictor data.frame of SPEC 32.6 from a model frame
terms_x <- function(tx, mf) {
  labs <- attr(tx, "term.labels")
  if (length(labs) == 0L) stop("frf: the formula has no predictors", call. = FALSE)
  ord <- attr(tx, "order")
  fac <- attr(tx, "factors")
  vars <- rownames(fac)
  out <- list()
  nms <- character()
  for (k in seq_along(labs)) {
    if (ord[k] == 1L) {
      v <- mf[[unquote(labs[k])]]
      if (is.matrix(v)) {
        cn <- colnames(v)
        if (is.null(cn)) cn <- seq_len(ncol(v))
        for (j in seq_len(ncol(v))) {
          out[[length(out) + 1L]] <- as.vector(v[, j])
          nms <- c(nms, paste0(unquote(labs[k]), cn[j]))
        }
      } else {
        out[[length(out) + 1L]] <- if (is.null(dim(v))) v else as.vector(v)
        nms <- c(nms, unquote(labs[k]))
      }
    } else {
      pr <- 1
      for (cv in vars[fac[, k] > 0]) {
        v <- mf[[unquote(cv)]]
        if (!is.numeric(v) || is.matrix(v))
          stop("frf: Only numeric columns allowed in interaction terms.", call. = FALSE)
        pr <- pr * v
      }
      out[[length(out) + 1L]] <- as.double(pr)
      nms <- c(nms, unquote(labs[k]))
    }
  }
  names(out) <- nms
  structure(out, class = "data.frame", row.names = c(NA_integer_, -nrow(mf)))
}

## SPEC 32.6: new data through the fit's stored terms (unless it already has the names)
apply_terms <- function(ft, vars, data) {
  nm <- colnames(data)
  if (!is.null(nm) && all(vars %in% nm)) return(data)
  ## never from the formula's environment: every training column by name
  need <- attr(ft, "frf.vars")
  miss <- need[!(need %in% nm)]
  if (length(miss))
    stop("frf: One or more independent variables not found in data: ",
         paste(miss[seq_len(min(10L, length(miss)))], collapse = ", "),
         if (length(miss) > 10L) ", ...", call. = FALSE)
  if (!is.data.frame(data)) data <- as.data.frame(data)
  terms_x(ft, stats::model.frame(ft, data, na.action = stats::na.pass))
}

## ---- SPEC 32.7: respect.unordered.factors ----

resolve_ruf <- function(ruf) {
  if (isTRUE(ruf)) return("order")
  if (isFALSE(ruf)) return("ignore")
  if (!(identical(ruf, "partition") || identical(ruf, "ignore") || identical(ruf, "order")))
    stop("frf: 'respect.unordered.factors' must be \"partition\", \"ignore\", \"order\", ",
         "TRUE or FALSE", call. = FALSE)
  ruf
}

## ranger.R:433-480: unordered factor / character columns as ordered factors
order_factors <- function(x, y, importance) {
  if (!is.data.frame(x) || length(x) == 0L) return(x)
  rec <- vapply(x, function(v) is.character(v) || (is.factor(v) && !is.ordered(v)), NA)
  if (!any(rec)) return(x)
  if (importance %in% c("impurity_corrected", "impurity_unbiased"))
    warning("Corrected impurity importance may not be unbiased for re-ordered factor ",
            "levels. Consider setting respect.unordered.factors to 'ignore' or 'partition' ",
            "or manually compute corrected importance.", call. = FALSE)
  if (is.data.frame(y)) y <- y[[1L]]
  if (is.character(y) || is.logical(y)) y <- factor(y)
  num.y <- if (is.factor(y)) as.numeric(y) else y
  for (j in which(rec)) {
    xx <- x[[j]]
    if (!is.factor(xx)) xx <- as.factor(xx)
    lv <- if (length(levels(xx)) == 1L) {
      levels(xx)
    } else if (inherits(y, "Surv")) {
      o <- ruf_surv(y, xx)
      c(setdiff(levels(xx), o), o)
    } else if (is.factor(y) && nlevels(y) > 2L) {
      ruf_pca(y, xx)
    } else {
      means <- vapply(levels(xx), function(l) mean(num.y[xx == l], na.rm = TRUE), 0)
      as.character(levels(xx)[order(means)])
    }
    x[[j]] <- factor(xx, levels = lv, ordered = TRUE, exclude = NULL)
  }
  x
}

## ranger's pca.order (utility.R)
ruf_pca <- function(y, x) {
  x <- droplevels(x)
  if (nlevels(x) < 2L) return(as.character(levels(x)))
  N <- table(x, droplevels(y))
  P <- N / rowSums(N)
  S <- stats::cov.wt(P, wt = rowSums(N))$cov
  pc1 <- stats::prcomp(S, rank. = 1)$rotation
  score <- P %*% pc1
  as.character(levels(x)[order(score)])
}

## ranger's largest.quantile (utility.R)
ruf_surv <- function(y, xx) {
  if (!requireNamespace("survival", quietly = TRUE))
    stop("frf: respect.unordered.factors = \"order\" for survival needs the survival package",
         call. = FALSE)
  fit <- survival::survfit(y ~ xx)
  smry <- summary(fit)
  max_quant <- max(tapply(smry$surv, smry$strata, min))
  q <- stats::quantile(fit, conf.int = FALSE, probs = min(0.5, 1 - max_quant))
  q <- if (is.matrix(q)) q[, 1] else q
  names(q) <- gsub(".+=", "", names(q))
  names(sort(q))
}

## ---- SPEC 32.8: sparse x ----

densify <- function(x) {
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("frf: sparse x needs the Matrix package", call. = FALSE)
  as.matrix(x)
}

## ---- SPEC 32.9: S3 methods ----

#' Prediction data frames and tuning output
#'
#' `as.data.frame` converts an `"frf.prediction"` to a data frame (as ranger's
#' `as.data.frame.ranger.prediction`), and `print` shows the tuning output stored in
#' `fit$tuning.output` (as grf's `print.tuning_output`).
#'
#' @param x A `"frf.prediction"`, or a tuning output.
#' @param row.names,optional Unused (the generic's arguments).
#' @param tuning.quantiles Quantiles of each tuned parameter by which the average error
#' is shown.
#' @param ... Unused.
#'
#' @return `as.data.frame`: for survival, one column `time=<t>` per time of the survival
#' curves; for `type = "prob"`, one column per class; otherwise a column `prediction`;
#' plus `se` when present. `print`: `x`, invisibly.
#'
#' @seealso [predict.frf()], [frf()]
#'
#' @examples
#' f <- frf(mpg ~ ., mtcars, num.trees = 50, num.threads = 1, seed = 1)
#' head(as.data.frame(predict(f, mtcars)))
#' @method as.data.frame frf.prediction
#' @export
as.data.frame.frf.prediction <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (identical(x$treetype, "Survival")) {
    df <- data.frame(x$survival)
    colnames(df) <- paste0("time=", x$unique.death.times)
  } else if (!is.null(x$probabilities) && identical(x$type, "prob")) {
    df <- data.frame(x$probabilities, check.names = FALSE)
  } else {
    df <- data.frame(prediction = x$predictions)
  }
  if (!is.null(x$se)) df$se <- x$se
  df
}

## grf's print.tuning_output (print.R), for frf's tuning output
#' @rdname as.data.frame.frf.prediction
#' @export
print.frf_tuning_output <- function(x, tuning.quantiles = seq(0, 1, 0.2), ...) {
  if (x$status == "failure") {
    cat("Tuning status: failure.\n")
    cat("This indicates tuning was attempted but failed due to an error, and we fell back to default parameters: \n\n")
    params <- x$params
    cat(paste0(names(params), ": ", params, "\n"))
  } else if (x$status == "default") {
    cat("Tuning status: default.\n")
    cat("This indicates tuning was attempted. ")
    cat("However, we could not find parameters that were expected to perform better than default: \n\n")
    params <- x$params
    cat(paste0(names(params), ": ", params, "\n"))
  } else if (x$status == "tuned") {
    cat("Tuning status: tuned.\n")
    cat("This indicates tuning found parameters that are expected to perform better than default. \n\n")
    grid <- x$grid
    out <- lapply(colnames(grid)[-1], function(name) {
      q <- stats::quantile(grid[, name], probs = tuning.quantiles)
      q <- unique(q)  # grf's test is always TRUE
      ## SPEC 32.16: one distinct value gives one break, which cut() refuses
      rank <- if (length(q) < 2L) grid[, name] else cut(grid[, name], q, include.lowest = TRUE)
      if (length(levels(rank)) == 1) rank <- grid[, name]
      out <- stats::aggregate(grid[, "error"], by = list(rank), FUN = mean)
      colnames(out) <- c(name, "error")
      out
    })
    cat(paste0("Predicted debiased error: ", x$error, "\n\n"))
    cat("Tuned parameters: \n")
    cat(paste0(names(x$params), ": ", x$params, "\n"))
    cat("\n")
    cat("Average error by ", length(tuning.quantiles) - 1, "-quantile:\n", sep = "")
    for (i in out) {
      cat("\n")
      print(i, row.names = FALSE)
    }
  } else {
    stop("Error while reading tuning output. ",
         "Parameter 'status' must be one of 'failure', 'default', or 'tuned'", call. = FALSE)
  }
  invisible(x)
}

## ---- SPEC 32.13: grf forests given to the same-named utilities ----
## The forest's utilities share grf's names, so attaching this package after grf masks
## them. A grf object (class "grf"; a "grf_tree" for get_leaf_node) is handed to grf's own
## function with the call as written.
grf_forward <- function(fn) {
  if (!requireNamespace("grf", quietly = TRUE))
    stop("frf: this is a grf forest; ", fn, "() on it needs the grf package", call. = FALSE)
  cl <- sys.call(-1L)
  cl[[1L]] <- call("::", as.name("grf"), as.name(fn))
  eval(cl, parent.frame(2L))
}
