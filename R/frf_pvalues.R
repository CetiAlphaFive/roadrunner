## Random forests: ported from the frf package's R/pvalues.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 28.1: importance p-values (ranger 0.18.0's importance_pvalues).

#' P-values for variable importance
#'
#' ranger's `importance_pvalues`: p-values for the variable importance of an `"frf"`
#' fit, by the method of Janitza et al. (2018) or of Altmann et al. (2010).
#'
#' @param x An `"frf"` fit grown with `importance`, or a [holdoutRF()] fit.
#' @param method `"janitza"` (fast; the null distribution is built from the non-positive
#' importances) or `"altmann"` (refits on permuted responses).
#' @param num.permutations Altmann: the number of permutations.
#' @param formula,data Altmann: the formula and data the fit was grown with.
#' @param ... Altmann: further arguments to [frf()] for the refits (not `seed`).
#'
#' @details Janitza: with `m1` the negative importances and `m2` the zeros, the null
#' sample is `c(m1, -m1, m2)`, and a predictor's p-value is the share of the null sample
#' that is not smaller than its importance. The method needs an importance that is
#' unbiased under the null: the corrected impurity importance (`importance =
#' "impurity_corrected"` in [frf()]) or the hold-out permutation importance of
#' [holdoutRF()]. As in ranger, impurity importance is an error, permutation importance
#' of a single forest gives a warning, and so does a forest that is not a classification
#' forest.
#'
#' Altmann: the response is permuted and the forest refitted `num.permutations` times
#' with the fit's `num.trees`, `mtry`, `min.node.size`, `replace` and importance mode.
#' The p-value is `(#{null >= importance} + 1) / (num.permutations + 1)`. The
#' permutations and the refits' seeds derive from the fit's seed, so the result is
#' reproducible and does not use R's random numbers.
#'
#' @return A matrix with one row per predictor and columns `importance` and `pvalue`.
#'
#' @references
#' Janitza, S., Celik, E. and Boulesteix, A.-L. (2018). A computationally fast variable
#' importance test for random forests for high-dimensional data. *Advances in Data
#' Analysis and Classification*, 12(4), 885--915. \doi{10.1007/s11634-016-0276-4}
#'
#' Altmann, A., Tolo\enc{ş}{s}i, L., Sander, O. and Lengauer, T. (2010). Permutation
#' importance: a corrected feature importance measure. *Bioinformatics*, 26(10),
#' 1340--1347. \doi{10.1093/bioinformatics/btq134}
#'
#' Nembrini, S., K\enc{ö}{o}nig, I. R. and Wright, M. N. (2018). The revival of the Gini
#' importance? *Bioinformatics*, 34(21), 3711--3718. \doi{10.1093/bioinformatics/bty373}
#'
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' @seealso [holdoutRF()], [importance()], [frf()]
#'
#' @examples
#' # Janitza: hold-out permutation importance, with noise predictors added
#' set.seed(1)
#' d <- data.frame(iris, noise = matrix(rnorm(150 * 6), 150))
#' h <- holdoutRF(Species ~ ., data = d, num.trees = 50, num.threads = 1, seed = 1)
#' importance_pvalues(h, "janitza")
#'
#' # Altmann: permutations of the response
#' f <- frf(Species ~ ., data = iris, num.trees = 50, importance = "permutation",
#'          num.threads = 1, seed = 1)
#' importance_pvalues(f, "altmann", num.permutations = 10, formula = Species ~ .,
#'                    data = iris, num.threads = 1)
#' @export
importance_pvalues <- function(x, method = c("janitza", "altmann"), num.permutations = 100,
                               formula = NULL, data = NULL, ...) {
  method <- match.arg(method)
  if (!inherits(x, c("frf", "holdoutRF")))
    stop("frf: importance_pvalues needs an frf or holdoutRF fit", call. = FALSE)
  mode <- x$importance.mode
  vi <- x$variable.importance
  if (is.null(mode) || length(mode) != 1L || is.na(mode) || identical(mode, "none") ||
      is.null(vi) || length(vi) < 1L)
    stop("No variable importance found. Please use 'importance' option when growing the forest.",
         call. = FALSE)
  if (anyNA(vi)) stop("frf: the variable importance contains NA", call. = FALSE)

  if (method == "janitza") {
    if (identical(mode, "impurity"))
      stop("Impurity variable importance found. Please use (hold-out) permutation importance ",
           "or corrected impurity importance to use this method.", call. = FALSE)
    if (!inherits(x, "holdoutRF") && identical(mode, "permutation"))
      warning("Permutation variable importance found, inaccurate p-values. Please use ",
              "hold-out permutation importance or corrected impurity importance to use ",
              "this method.", call. = FALSE)
    if (!identical(x$treetype, "Classification"))
      warning("This method is tested for classification only, use with care.", call. = FALSE)
    pval <- janitza_pvalues(vi)
  } else {
    if (inherits(x, "holdoutRF"))
      stop("Altmann method not available for holdoutRF objects.", call. = FALSE)
    if (is.null(formula) || is.null(data))
      stop("Formula and data required for the 'altmann' method.", call. = FALSE)
    if ("seed" %in% names(list(...)))
      stop("frf: 'seed' is set by importance_pvalues (from the fit's seed); ",
           "do not pass it", call. = FALSE)
    P <- check_count(num.permutations, "num.permutations", min = 1)
    if (is.character(formula)) formula <- stats::formula(formula)
    yv <- if (identical(x$treetype, "Survival")) all.vars(formula)[1:2] else all.vars(formula)[1]
    n <- nrow(data)
    vimp <- matrix(NA_real_, length(vi), P)
    for (i in seq_len(P)) {
      d <- frf_cpp_altmann_perm(x$seed, i, n)
      dat <- data
      dat[, yv] <- dat[d$perm, yv]
      v0 <- frf(formula, dat, num.trees = x$num.trees, mtry = x$mtry,
                min.node.size = x$min.node.size, importance = mode, replace = x$replace,
                seed = d$seed, ...)$variable.importance
      if (!identical(names(v0), names(vi)))
        stop("frf: the refit's predictors differ from the fit's; use the fit's formula and data",
             call. = FALSE)
      vimp[, i] <- v0
    }
    pval <- (rowSums(vimp >= vi) + 1) / (P + 1)
  }
  res <- cbind(vi, pval)
  dimnames(res) <- list(names(vi), c("importance", "pvalue"))
  res
}

## Janitza et al. (2018): the null distribution from the non-positive importances.  The
## count is ranger's numSmaller (strictly smaller).  Errors and warnings as ranger's.
janitza_pvalues <- function(vi) {
  m1 <- vi[vi < 0]
  m2 <- vi[vi == 0]
  v0 <- sort(c(m1, -m1, m2))
  if (length(m1) == 0L)
    stop("No negative importance values found. Consider the 'altmann' approach.", call. = FALSE)
  if (length(m1) < 100L)
    warning("Only few negative importance values found, inaccurate p-values. ",
            "Consider the 'altmann' approach.", call. = FALSE)
  1 - findInterval(vi, v0, left.open = TRUE) / length(v0)
}
