## Random forests: ported from the frf package's R/rwrap.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 28.5: ranger's holdoutRF, csrf and hshrink, in R over SPEC 22's options.

#' Hold-out random forests
#'
#' ranger's `holdoutRF`: two forests, each grown on a random half of the data, whose
#' permutation importance is measured on the other half (Janitza et al. 2018). The
#' average is the hold-out variable importance, for [importance_pvalues()] with
#' `method = "janitza"`.
#'
#' @param ... Arguments to [frf()], except `case.weights`, `holdout`, `importance` and
#' `replace`, which holdoutRF sets.
#'
#' @details Each row goes to one half with probability 1/2. The halves and the two
#' forests' seeds are derived from `seed` (in `...`; drawn from R's random numbers when
#' `NULL`), so the result is reproducible. Each forest is `frf(..., importance =
#' "permutation", case.weights = w, replace = FALSE, holdout = TRUE)` with `w` the
#' indicator of its half.
#'
#' @return An object of class `"holdoutRF"`: a list with the two forests `rf1` and
#' `rf2`, `variable.importance` (their mean), `treetype` and `importance.mode`.
#'
#' @references
#' Janitza, S., Celik, E. and Boulesteix, A.-L. (2018). A computationally fast variable
#' importance test for random forests for high-dimensional data. *Advances in Data
#' Analysis and Classification*, 12(4), 885--915. \doi{10.1007/s11634-016-0276-4}
#'
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' @seealso [importance_pvalues()], [frf()]
#'
#' @examples
#' h <- holdoutRF(Species ~ ., data = iris, num.trees = 50, num.threads = 1, seed = 1)
#' h$variable.importance
#' @export
holdoutRF <- function(...) {
  args <- list(...)
  if ("case.weights" %in% names(args))
    stop("Error: Argument 'case.weights' not supported in holdoutRF.", call. = FALSE)
  if ("holdout" %in% names(args))
    stop("Error: Argument 'holdout' not supported in holdoutRF.", call. = FALSE)
  if ("importance" %in% names(args))
    stop("Error: Argument 'importance' not supported in holdoutRF. Always set to 'permutation'.",
         call. = FALSE)
  if ("replace" %in% names(args))
    stop("Error: Argument 'replace' not supported in holdoutRF.", call. = FALSE)
  nm <- names(args)
  if (is.null(nm)) nm <- rep("", length(args))
  ## ranger: `data` if named, else the 2nd argument; frf also takes the 2nd unnamed one
  ## (formula = y ~ ., d) and falls back to x / y
  data <- if ("data" %in% nm) args$data else {
    pos <- which(nm == "")
    if (length(args) >= 2L && nm[2L] == "" && !is.null(dim(args[[2L]]))) args[[2L]] else
      if (length(pos) >= 2L) args[[pos[2L]]] else if (length(pos) == 1L &&
        !is.null(dim(args[[pos[1L]]]))) args[[pos[1L]]]
  }
  n <- if (!is.null(data)) NROW(data) else if (!is.null(args$x)) NROW(args$x) else
    if (!is.null(args$y)) NROW(args$y) else
      stop("frf: holdoutRF needs 'data', or 'x' and 'y'", call. = FALSE)
  h <- frf_cpp_holdout_halves(resolve_seed(args$seed), as.integer(n))
  w <- h$w
  grow <- function(..., seed = NULL, cw, s)
    frf(..., importance = "permutation", case.weights = cw, replace = FALSE, holdout = TRUE,
        seed = s)
  res <- list(rf1 = grow(..., cw = w, s = h$seeds[1L]),
              rf2 = grow(..., cw = 1 - w, s = h$seeds[2L]))
  res$variable.importance <- (res$rf1$variable.importance + res$rf2$variable.importance) / 2
  res$treetype <- res$rf1$treetype
  res$importance.mode <- res$rf1$importance.mode
  class(res) <- "holdoutRF"
  res
}

#' Case-specific random forests
#'
#' ranger's `csrf` (Xu et al. 2016): for each test row, a forest whose rows are drawn
#' with probability proportional to how often they share a terminal node with that row
#' in a first forest.
#'
#' @param formula The model formula.
#' @param training_data,test_data Data frames.
#' @param params1 A list of further [frf()] arguments for the first (proximity) forest.
#' @param params2 A list of further [frf()] arguments for the case-specific forests.
#' @param verbose Print progress.
#'
#' @details The case weights of test row i are `c / sum(c)`, where `c[j]` counts the
#' trees of the first forest in which training row j falls in the same terminal node as
#' row i. The random numbers come from `seed` in `params1` and `params2` (or, without
#' it, from R's).
#'
#' @return The predictions for `test_data`: a numeric vector for regression, a factor
#' for classification.
#'
#' @references
#' Xu, R., Nettleton, D. and Nordman, D. J. (2016). Case-specific random forests.
#' *Journal of Computational and Graphical Statistics*, 25(1), 49--65.
#' \doi{10.1080/10618600.2014.983641}
#'
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' @seealso [frf()]
#'
#' @examples
#' csrf(mpg ~ ., mtcars[1:25, ], mtcars[26:28, ],
#'      params1 = list(num.trees = 20, num.threads = 1, seed = 1),
#'      params2 = list(num.trees = 10, num.threads = 1, seed = 2))
#' @export
csrf <- function(formula, training_data, test_data, params1 = list(), params2 = list(),
                 verbose = FALSE) {
  rf.proximity <- do.call(frf, c(list(formula = formula, data = training_data,
                                      write.forest = TRUE), params1))
  terminal.nodeIDs.train <- predict(rf.proximity, training_data, type = "terminalNodes")$predictions
  terminal.nodeIDs.test <- predict(rf.proximity, test_data, type = "terminalNodes")$predictions
  predictions <- sapply(seq_len(nrow(test_data)), function(i) {
    if (isTRUE(verbose))
      message("Computing case-specific prediction for test observation ", i, " of ",
              nrow(test_data), ". (", round(i / nrow(test_data) * 100, digits = 2),
              "% complete.)")
    num.same.node <- colSums(terminal.nodeIDs.test[i, ] == t(terminal.nodeIDs.train))
    weights <- num.same.node / sum(num.same.node)
    rf.prediction <- do.call(frf, c(list(formula = formula, data = training_data,
                                         write.forest = TRUE, case.weights = weights), params2))
    predict(rf.prediction, test_data[i, , drop = FALSE])$predictions
  })
  predictions
}

#' Hierarchical shrinkage
#'
#' ranger's `hshrink` (Agarwal et al. 2022): shrinks each leaf's prediction toward its
#' ancestors' predictions, more strongly where a node holds few samples.
#'
#' @param rf A regression or probability `"frf"` fit grown with `node.stats = TRUE`.
#' @param lambda The shrinkage parameter, \eqn{\ge 0}.
#'
#' @details A leaf on the root-to-leaf path \eqn{v_0, \dots, v_d} gets \eqn{\hat y(v_0)
#' + \sum_{k=1}^d (\hat y(v_k) - \hat y(v_{k-1})) / (1 + \lambda / n(v_{k-1}))}, with
#' \eqn{\hat y} the node's mean (or class proportions) and \eqn{n} its in-bag sample
#' count. Unlike ranger, which changes the forest in place, `hshrink` returns the shrunk
#' fit and leaves its argument unchanged: write `rf <- hshrink(rf, lambda)`. The
#' shrinkage always starts from the unshrunk node values, so calling it again with
#' another `lambda` replaces the earlier shrinkage. Out-of-bag predictions stored in the
#' fit are not updated. The first call of a session says so once, with a message.
#'
#' @return The shrunk fit.
#'
#' @references
#' Agarwal, A., Tan, Y. S., Ronen, O., Singh, C. and Yu, B. (2022). Hierarchical
#' shrinkage: improving the accuracy and interpretability of tree-based methods.
#' *Proceedings of the 39th International Conference on Machine Learning*, PMLR 162,
#' 111--135.
#'
#' Wright, M. N. and Ziegler, A. (2017). ranger: A fast implementation of random forests
#' for high dimensional data in C++ and R. *Journal of Statistical Software*, 77(1),
#' 1--17. \doi{10.18637/jss.v077.i01}
#'
#' @seealso [frf()], [predict.frf()]
#'
#' @examples
#' rf <- frf(Species ~ ., iris, probability = TRUE, node.stats = TRUE, num.trees = 20,
#'           num.threads = 1, seed = 1)
#' rf_shrunk <- hshrink(rf, lambda = 5)
#' predict(rf, iris[c(1, 51, 101), ])$probabilities
#' predict(rf_shrunk, iris[c(1, 51, 101), ])$probabilities
#' @export
hshrink <- function(rf, lambda) {
  if (!inherits(rf, "frf")) stop("frf: hshrink needs an frf fit", call. = FALSE)
  f <- rf$forest
  if (is.null(f$node_size))
    stop("Hierarchical shrinkage needs node statistics, set node.stats=TRUE in frf() call.",
         call. = FALSE)
  if (!is.numeric(lambda) || length(lambda) != 1L || is.na(lambda))
    stop("frf: 'lambda' must be a number", call. = FALSE)
  if (lambda < 0) stop("Shrinkage parameter lambda has to be non-negative.", call. = FALSE)
  prob <- isTRUE(rf$probability)
  if (identical(rf$treetype, "Regression")) {
    K <- 1L
    pred <- matrix(f$node_pred, ncol = 1L)
  } else if (identical(rf$treetype, "Classification") && prob) {
    K <- length(f$node_prob) %/% length(f$left)
    pred <- matrix(f$node_prob, ncol = K, byrow = TRUE)
  } else if (identical(rf$treetype, "Classification")) {
    stop("To apply hierarchical shrinkage to classification forests, use probability=TRUE ",
         "in the frf() call.", call. = FALSE)
  } else if (identical(rf$treetype, "Survival")) {
    stop("Hierarchical shrinkage not yet implemented for survival.", call. = FALSE)
  } else {
    stop("Unknown treetype.", call. = FALSE)
  }
  cum <- hshrink_pass(f$left, f$tree_offsets, f$node_size, pred, lambda)
  leaf <- f$left == 0L
  if (K == 1L) {
    f$value[leaf] <- cum[leaf, 1L]
  } else {
    lp <- matrix(f$leaf_prob, ncol = K, byrow = TRUE)
    lp[leaf, ] <- cum[leaf, , drop = FALSE]
    f$leaf_prob <- as.vector(t(lp))
  }
  rf$forest <- f
  if (is.null(hshrink_state$told)) {  # SPEC 32.15: once per session
    hshrink_state$told <- TRUE
    message("frf: hshrink() returns the shrunk fit and does not change its argument in ",
            "place (ranger does); write rf <- hshrink(rf, lambda)")
  }
  rf  # SPEC 28.5: returned, never assigned in the caller's frame
}

hshrink_state <- new.env(parent = emptyenv())  # SPEC 32.15

## ranger's recursion, level by level over all trees at once: a child's cum is its
## parent's cum + (pred(child) - pred(parent)) / (1 + lambda / n(parent)).  Children of the
## local node k are k + left[k] and k + left[k] + 1 (SPEC 8, 0-based within a tree).
hshrink_pass <- function(left, offsets, size, pred, lambda) {
  n_tree <- length(offsets) - 1L
  cum <- pred
  g <- offsets[seq_len(n_tree)] + 1L  # global 1-based ids of the roots
  base <- offsets[seq_len(n_tree)]
  while (length(g)) {
    int <- left[g] != 0L
    g <- g[int]
    base <- base[int]
    if (!length(g)) break
    lc <- base + left[g] + 1L
    ch <- c(lc, lc + 1L)
    par <- c(g, g)
    div <- 1 + lambda / size[par]
    cum[ch, ] <- cum[par, , drop = FALSE] +
      (pred[ch, , drop = FALSE] - pred[par, , drop = FALSE]) / div
    g <- ch
    base <- c(base, base)
  }
  cum
}
