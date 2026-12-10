## Random forests: ported from the frf package's R/print.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

#' @rdname frf
#' @export
print.frf <- function(x, ...) {
  cat("frf random forest\n\n")
  cat("Type:                            ", x$treetype,
      if (isTRUE(x$probability)) "(probability forest)", "\n")
  cat("Number of trees:                 ", x$num.trees, "\n")
  cat("Sample size:                     ", x$num.samples, "\n")
  cat("Number of independent variables: ", length(x$independent.variable.names), "\n")
  cat("Mtry:                            ", x$mtry, "\n")
  cat("Minimal node size:               ", x$min.node.size, "\n")
  cat("Minimal bucket size:             ", x$min.bucket, "\n")
  if (!is.null(x$max.depth)) cat("Maximal depth:                   ", x$max.depth, "\n")
  cat("Replace:                         ", x$replace, "\n")
  cat("Sample fraction:                 ", x$sample.fraction, "\n")
  if (!is.null(x$importance.mode))
    cat("Variable importance mode:        ", x$importance.mode, "\n")
  if (isTRUE(x$honesty))
    cat("Honesty:                         ",
        paste0("TRUE (fraction ", x$honesty.fraction,
               if (isTRUE(x$honesty.prune.leaves)) ", empty leaves pruned)"
               else ", empty leaves kept)"), "\n")
  if (identical(x$treetype, "Survival")) {  # SPEC 26.8 (ranger's lines)
    cat("Splitrule:                       ", x$splitrule, "\n")
    cat("Number of unique death times:    ", length(x$unique.death.times), "\n")
    if (!is.null(x$chf))
      cat("OOB prediction error (1-C):      ", format(x$prediction.error, digits = 6), "\n")
  }
  if (!is.null(x$predictions)) {
    lab <- if (isTRUE(x$probability)) "OOB prediction error (Brier):    "
           else if (x$treetype == "Classification") "OOB prediction error:            "
           else "OOB prediction error (MSE):      "
    cat(lab, format(x$prediction.error, digits = 6), "\n")
  }
  invisible(x)
}

#' @rdname predict.frf
#' @method print frf.prediction
#' @export
print.frf.prediction <- function(x, ...) {
  cat("frf prediction\n\n")
  cat("Type:                            ", x$treetype, "\n")
  cat("Sample size:                     ", x$num.samples, "\n")
  cat("Number of trees:                 ", x$num.trees, "\n")
  invisible(x)
}
