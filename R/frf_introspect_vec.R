## Random forests: ported from the frf package's R/introspect_vec.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 19.12: the SPEC 19 tools on the vector-path forests (multi_regression_frf,
## ll_regression_frf with the ll split).

## a fit's own class, without deforest()'s prefix
vec_class <- function(o) {
  cl <- class(o)
  cl[!startsWith(cl, "deforest.")][1L]
}

## leaf statistics per node (NULL without them)
leaf_width <- function(o) {
  ls <- o$forest$leaf_stats
  if (is.null(ls)) NULL else length(ls) %/% length(o$forest$left)
}

## the OOB words of a deforested or merged fit (NULL otherwise: the fit's own path)
vec_oob_words <- function(object, num.threads) {
  if (is.null(object$forest$tree_index)) return(NULL)
  frf_cpp_oob_words(sample_spec(object), tree_origins(object), as.integer(object$num.trees),
                    as.integer(num.threads))
}

## merge_forests(compute.oob.predictions = TRUE): what the class stores, as predict() gives
## it (grf's merge_forests), over each row's out-of-bag trees
vec_oob <- function(object, num.threads) {
  if (inherits(object, "ll_regression_frf")) return(list())  # stores no OOB predictions
  object$predictions <- NULL
  M <- NCOL(object$Y.orig)
  r <- grfx_predict(object, 2L, 0L, M, NULL, FALSE, num.threads)
  list(predictions = r$predictions)
}

#' @rdname deforest
#' @method deforest multi_regression_frf
#' @export
deforest.multi_regression_frf <- function(object, which.trees = NULL, warn = TRUE, ...)
  deforest_impl(object, which.trees, warn, "deforest.multi_regression_frf")

#' @rdname deforest
#' @method deforest ll_regression_frf
#' @export
deforest.ll_regression_frf <- function(object, which.trees = NULL, warn = TRUE, ...)
  deforest_impl(object, which.trees, warn, "deforest.ll_regression_frf")

print_deforest_note <- function() {
  cat("frf random forest (deforested)\n\n")
  cat("Note that many of the components of a typical forest object are not available",
      "after deforestation and are instead replaced with `NA`.\n\n")
}

#' @rdname deforest
#' @method print deforest.multi_regression_frf
#' @export
print.deforest.multi_regression_frf <- function(x, ...) { print_deforest_note(); NextMethod() }

#' @rdname deforest
#' @method print deforest.ll_regression_frf
#' @export
print.deforest.ll_regression_frf <- function(x, ...) { print_deforest_note(); NextMethod() }
