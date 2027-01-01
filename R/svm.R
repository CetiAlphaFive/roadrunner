# svm(): support vector machines for classification and regression.
#
# The mathematics is specified and proved in dev/lean/core/RR/Svm
# (README-svm.md there); tests/testthat/test-lean-svm.R ties this file and
# src/svm.cpp to it.

#' Support vector machines
#'
#' Support vector classification (two or more classes) and
#' epsilon-insensitive support vector regression with a linear, polynomial or
#' Gaussian (radial basis function) kernel (Boser, Guyon and Vapnik 1992;
#' Cortes and Vapnik 1995; Drucker et al. 1997). The problem solved and the
#' meaning of the arguments are those of 'LIBSVM' (Chang and Lin 2011), so a
#' fit agrees with `e1071::svm()` at the same settings up to the solver's
#' tolerance.
#'
#' @details
#' **What is fitted.** With `K` the kernel matrix of the (scaled) training
#' rows, classification with two classes coded `y = 1` and `y = -1` minimises
#' the regularised hinge loss
#' `b' K b / 2 + sum(C_i * max(0, 1 - y_i * ((K b)_i + b0)))` and regression
#' minimises `b' K b / 2 + sum(C_i * max(0, abs(y_i - (K b)_i - b0) - epsilon))`,
#' where `C_i` is `cost` times the class weight times the observation weight
#' of row `i`. Rows with a nonzero coefficient are the support vectors. With
#' more than two classes one machine is fitted for every pair of classes and
#' a new row gets the class that wins the most pairs (the first such class in
#' the order of the levels on a tie).
#'
#' **Kernels.** `"rbf"`: `exp(-gamma * sum((u - v)^2))`; `"polynomial"`:
#' `(gamma * sum(u * v) + coef0)^degree`; `"linear"`: `sum(u * v)`.
#'
#' **Solver.** The dual problem is solved by sequential minimal optimisation
#' with second-order selection of the working pair (Platt 1999; Fan, Chen and
#' Lin 2005): each step moves two coefficients to the exact minimum along
#' their feasible line. It stops when the largest violation of the
#' optimality conditions is at most `tol`; the objective is then within
#' `tol * sum(C_i)` of its minimum. Rows of the kernel matrix are computed
#' when first needed, by several threads for large data, and kept in a cache
#' of `cache` megabytes. The machines of the pairs of classes are fitted in
#' parallel. A fit does not depend on `nthreads`.
#'
#' **Verified core.** The statements above (optimality conditions, the step,
#' the stopping rule, that the fit minimises the loss given, the intercept,
#' the vote) are proved in Lean; see `dev/lean/core/README-svm.md` in the
#' source repository. The package tests require this code to reproduce worked
#' examples whose exact answers Lean proves.
#'
#' @param x A numeric matrix or a data frame of predictors (factor columns of
#'   a data frame become indicator columns), or a formula.
#' @param y The response: a factor (or character or logical vector) for
#'   classification, a numeric vector for regression.
#' @param kernel `"rbf"` (default), `"linear"` or `"polynomial"`.
#' @param cost The cost `C` of a unit of loss. Larger values fit the training
#'   data more closely.
#' @param gamma Kernel parameter of the `"rbf"` and `"polynomial"` kernels.
#'   Default `1 / ncol(x)` (after factor columns are expanded).
#' @param degree,coef0 Degree and constant of the polynomial kernel.
#' @param epsilon Half-width of the tube within which a residual costs
#'   nothing (regression only). With `scale = TRUE` it is in units of the
#'   standard deviation of `y`.
#' @param class.weights Optional named numeric vector: a factor for the cost
#'   of the rows of each class (classes not named get 1). `"balanced"` uses
#'   `n / (k * n_class)`.
#' @param weights Optional non-negative observation weights; the cost of row
#'   `i` is multiplied by `weights[i]`. Rows with weight zero are left out.
#' @param scale If `TRUE` (default) every predictor is centred and scaled to
#'   standard deviation one, and so is `y` for regression; predictions are
#'   returned on the original scale. Constant predictors are centred only.
#' @param tol Tolerance of the stopping rule.
#' @param max.iter Largest number of steps for one machine; `0` (default)
#'   means `max(1e7, 100 * n)`. A warning is given when it is reached.
#' @param shrinking If `TRUE` (default) the solver sets aside, for a while,
#'   coefficients that sit at a limit and are far from violating the
#'   optimality conditions (Joachims 1999). The stopping rule is always
#'   checked on all coefficients, so the accuracy of the fit is the same.
#' @param cache Megabytes for the cache of kernel rows.
#' @param na.action `"impute"` (default; medians, most frequent levels) or
#'   `"omit"` for missing predictor values.
#' @param nthreads Number of threads. `0` (the default, taken from
#'   `getOption("roadrunner.nthreads")` when set) uses all cores.
#' @param probability If `TRUE`, a fit with two classes also learns a curve that turns
#'   the decision value into a class probability, for `predict(type = "prob")` (Platt
#'   2000, in the stable form of Lin, Lin and Weng 2007, as in LIBSVM). The curve is
#'   fitted to decision values from five machines, each trained without a fifth of the
#'   rows of each class (rows are dealt to the fifths in their order, so nothing is
#'   random), which costs about four more fits. The predicted class stays the vote, so
#'   it can differ from the class with the larger probability. Not for three or more
#'   classes yet.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]: `cost`, `gamma` and, for
#'   regression, `epsilon`. An argument you supply keeps your value.
#' @param ... Passed from the formula method to the default method.
#'
#' @return An object of class `svm_rr` with, among others, `type`
#'   (`"classification"` or `"regression"`), `SV` (the scaled support
#'   vectors), `index` (their rows in the training data), `coefs` (one column
#'   per machine), `intercept`, `nSV`, `iterations`, `objective` (the value
#'   of the dual objective of each machine), `converged`, `fitted` and, for
#'   classification, `levels` and `pairs`. With `probability = TRUE`, `prob` holds the
#'   curve: `a` and `b` of `P(first class) = 1 / (1 + exp(-(a f + b)))` for decision value
#'   `f` (`A = -a` and `B = -b` are LIBSVM's `probA` and `probB`).
#'
#' @references
#' Boser, B. E., Guyon, I. M. and Vapnik, V. N. (1992). A training algorithm
#' for optimal margin classifiers. *Proceedings of the Fifth Annual Workshop
#' on Computational Learning Theory*, 144-152. \doi{10.1145/130385.130401}
#'
#' Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
#' Learning* 20, 273-297. \doi{10.1007/BF00994018}
#'
#' Drucker, H., Burges, C. J. C., Kaufman, L., Smola, A. and Vapnik, V.
#' (1997). Support vector regression machines. *Advances in Neural
#' Information Processing Systems* 9, 155-161.
#'
#' Lin, H.-T., Lin, C.-J. and Weng, R. C. (2007). A note on Platt's
#' probabilistic outputs for support vector machines. *Machine Learning*
#' 68, 267-276.
#'
#' Platt, J. C. (2000). Probabilistic outputs for support vector machines and
#' comparisons to regularized likelihood methods. In *Advances in Large Margin
#' Classifiers*, 61-74. MIT Press.
#'
#' Platt, J. C. (1999). Fast training of support vector machines using
#' sequential minimal optimization. In *Advances in Kernel Methods: Support
#' Vector Learning*, 185-208. MIT Press.
#'
#' Joachims, T. (1999). Making large-scale SVM learning practical. In
#' *Advances in Kernel Methods: Support Vector Learning*, 169-184. MIT Press.
#'
#' Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection using
#' second order information for training support vector machines. *Journal
#' of Machine Learning Research* 6, 1889-1918.
#'
#' Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector
#' machines. *ACM Transactions on Intelligent Systems and Technology* 2(3),
#' 27. \doi{10.1145/1961189.1961199}
#'
#' @examples
#' fit <- svm(Species ~ ., data = iris, nthreads = 1)
#' fit
#' table(predict(fit, iris), iris$Species)
#'
#' # regression
#' rfit <- svm(mpg ~ wt + hp, data = mtcars, cost = 4, nthreads = 1)
#' head(predict(rfit, mtcars))
#' @export
svm <- function(x, ...) UseMethod("svm")

#' @rdname svm
#' @export
svm.default <- function(x, y, kernel = c("rbf", "linear", "polynomial"), cost = 1,
                        gamma = NULL, degree = 3L, coef0 = 0, epsilon = 0.1,
                        class.weights = NULL, weights = NULL, scale = TRUE,
                        tol = 1e-3, max.iter = 0, shrinking = TRUE, cache = 256,
                        na.action = c("impute", "omit"), nthreads = 0L,
                        probability = FALSE, tune = NULL, ...) {
  if (.tune_given(tune))
    return(.tune_from_fitter("svm", tune, match.call(), environment(), x, y))
  kernel <- match.arg(kernel)
  na.action <- match.arg(na.action)
  num1 <- function(v, nm, lo = 0, strict = TRUE) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < lo || (strict && v <= lo))
      stop(sprintf("svm: `%s` must be a single %s number.", nm,
                   if (strict) "positive" else "non-negative"), call. = FALSE)
    as.numeric(v)
  }
  cost <- num1(cost, "cost")
  tol <- num1(tol, "tol", strict = FALSE)
  epsilon <- num1(epsilon, "epsilon", strict = FALSE)
  cache <- num1(cache, "cache")
  max.iter <- num1(max.iter, "max.iter", strict = FALSE)
  if (!is.numeric(coef0) || length(coef0) != 1L || !is.finite(coef0))
    stop("svm: `coef0` must be a single number.", call. = FALSE)
  if (kernel == "polynomial") {
    if (!is.numeric(degree) || length(degree) != 1L || is.na(degree) || degree < 1 ||
        degree != round(degree))
      stop("svm: `degree` must be a positive whole number.", call. = FALSE)
    if (coef0 < 0)
      stop("svm: `coef0` must not be negative (the kernel would not be positive semidefinite).",
           call. = FALSE)
  }
  if (!is.logical(shrinking) || length(shrinking) != 1L || is.na(shrinking))
    stop("svm: `shrinking` must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale))
    stop("svm: `scale` must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(probability) || length(probability) != 1L || is.na(probability))
    stop("svm: `probability` must be TRUE or FALSE.", call. = FALSE)
  nthreads <- .da_nthreads(nthreads, "svm")

  if (missing(y) || is.null(y))
    stop("svm: `y` is required.", call. = FALSE)
  if (is.matrix(y) && ncol(y) == 1L) y <- y[, 1L]
  regression <- is.numeric(y) && !is.factor(y)
  if (!regression && !is.factor(y)) y <- factor(y)
  if (anyNA(y))
    stop("svm: `y` contains missing values.", call. = FALSE)
  if (regression && any(!is.finite(y)))
    stop("svm: `y` must be finite.", call. = FALSE)

  # ---- predictors -----------------------------------------------------------
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  factor_info <- encoding_info <- na_modes <- na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "svm")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    enc <- .da_encode(x, "onehot", NULL, "svm")
    x <- enc$x
    factor_info <- enc$factor_info
    encoding_info <- enc$encoding_info
  }
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.numeric(x))
    stop("svm: `x` must be numeric (or a data frame).", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  if (ncol(x) < 1L)
    stop("svm: `x` must have at least one column.", call. = FALSE)
  if (length(y) != nrow(x))
    stop(sprintf("svm: `y` has length %d but `x` has %d rows.", length(y), nrow(x)),
         call. = FALSE)
  n0 <- nrow(x)
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != n0 || anyNA(weights) ||
        any(!is.finite(weights)) || any(weights < 0))
      stop("svm: `weights` must be non-negative finite numbers, one per row.", call. = FALSE)
    weights <- as.numeric(weights)
  }
  rows <- seq_len(n0)
  na_medians <- NULL
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  if (na_force || anyNA(x) || !rr_all_finite_cpp(x)) {
    na_res <- .rr_na_action_x(x, y = y, weights = weights, na.action = na.action,
                              prefix = "svm", min_rows = 2L, force_medians = na_force)
    x <- na_res$x
    y <- na_res$y
    weights <- na_res$weights
    na_medians <- na_res$na.medians
    if (!is.null(na_res$keep)) rows <- rows[na_res$keep]
  }
  if (!is.null(weights) && any(weights == 0)) {
    keep <- weights > 0
    x <- x[keep, , drop = FALSE]
    y <- y[keep]
    weights <- weights[keep]
    rows <- rows[keep]
  }
  n <- nrow(x)
  p <- ncol(x)
  if (n < 2L) stop("svm: need at least two rows.", call. = FALSE)
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(p))

  if (is.null(gamma)) gamma <- 1 / p
  gamma <- num1(gamma, "gamma")

  # ---- scaling (RR.Krls.stdX) -------------------------------------------------
  center <- rep(0, p)
  scl <- rep(1, p)
  if (scale) {
    center <- colMeans(x)
    sds <- sqrt(colSums((x - rep(center, each = n))^2) / (n - 1))
    scl <- ifelse(is.finite(sds) & sds > 0, sds, 1)
    xs <- (x - rep(center, each = n)) / rep(scl, each = n)
  } else {
    xs <- x
  }
  names(center) <- names(scl) <- colnames(x)

  ktype <- match(kernel, c("linear", "polynomial", "rbf")) - 1L
  degree <- as.integer(degree)
  w <- if (is.null(weights)) rep(1, n) else weights

  fit <- list(kernel = kernel, cost = cost, gamma = gamma, degree = degree, coef0 = coef0,
              epsilon = epsilon, tol = tol, scaled = scale, xbar = center, x.scale = scl,
              N = n, rows = rows, nthreads = nthreads, factor_info = factor_info,
              encoding_info = encoding_info, na.medians = na_medians, na.modes = na_modes,
              na.action = na.action)

  if (!regression) {
    lev <- levels(y)
    codes <- as.integer(y)
    counts_all <- tabulate(codes, length(lev))
    present <- counts_all > 0L
    if (!all(present))
      warning(sprintf("svm: class level(s) %s have no rows and are dropped; predicted classes keep every level.",
                      paste(lev[!present], collapse = ", ")), call. = FALSE)
    classes <- lev[present]
    k <- length(classes)
    if (k < 2L) stop("svm: need at least two classes with rows.", call. = FALSE)
    yint <- cumsum(present)[codes] - 1L
    counts <- counts_all[present]
    cw <- rep(1, k)
    names(cw) <- classes
    if (!is.null(class.weights)) {
      if (identical(class.weights, "balanced")) {
        cw[] <- n / (k * counts)
      } else {
        if (!is.numeric(class.weights) || is.null(names(class.weights)) ||
            anyNA(class.weights) || any(class.weights <= 0) ||
            !all(names(class.weights) %in% lev))
          stop("svm: `class.weights` must be positive numbers named by levels of `y`, or \"balanced\".",
               call. = FALSE)
        nm <- intersect(names(class.weights), classes)
        cw[nm] <- class.weights[nm]
      }
    }
    Crow <- cost * cw[yint + 1L] * w
    eng <- svm_fit_class_cpp(xs, yint, k, as.numeric(Crow), ktype, gamma, coef0, degree,
                             tol, max.iter, cache, shrinking, nthreads)
    sv_rows <- sort(unique(unlist(lapply(eng, `[[`, "rows"))))
    coefs <- matrix(0, length(sv_rows), length(eng))
    for (q in seq_along(eng))
      coefs[match(eng[[q]]$rows, sv_rows), q] <- eng[[q]]$coef
    pairs <- t(vapply(eng, `[[`, integer(2L), "classes"))
    colnames(coefs) <- paste(classes[pairs[, 1L]], classes[pairs[, 2L]], sep = "/")
    fit <- c(fit, list(
      type = "classification", levels = lev, classes = classes, counts = counts,
      class.weights = cw, pairs = pairs, index = rows[sv_rows],
      SV = xs[sv_rows, , drop = FALSE], coefs = coefs,
      intercept = vapply(eng, `[[`, 0, "rho"),
      nSV = vapply(eng, function(e) length(e$rows), 0L),
      nBSV = vapply(eng, `[[`, 0L, "nbound"),
      iterations = vapply(eng, `[[`, 0, "iter"),
      objective = vapply(eng, `[[`, 0, "obj"),
      gap = vapply(eng, `[[`, 0, "gap"),
      converged = vapply(eng, `[[`, NA, "converged")))
    if (probability) {
      if (k != 2L)
        stop("svm: `probability = TRUE` is for two classes; with more, use type = \"votes\".",
             call. = FALSE)
      fit$prob <- .svm_platt_fit(xs, yint, as.numeric(Crow), w, function(tr)
        svm_fit_class_cpp(xs[tr, , drop = FALSE], yint[tr], 2L, as.numeric(Crow)[tr], ktype, gamma,
                          coef0, degree, tol, max.iter, cache, shrinking, nthreads)[[1L]],
        fit)
    }
  } else {
    y <- as.numeric(y)
    ybar <- 0
    ysd <- 1
    if (scale) {
      ybar <- mean(y)
      s <- stats::sd(y)
      if (is.finite(s) && s > 0) ysd <- s
    }
    z <- (y - ybar) / ysd
    Crow <- cost * w
    eng <- svm_fit_reg_cpp(xs, z, as.numeric(Crow), epsilon, ktype, gamma, coef0, degree,
                           tol, max.iter, cache, shrinking, nthreads)
    sv_rows <- which(eng$beta != 0)
    coefs <- matrix(eng$beta[sv_rows], ncol = 1L)
    fit <- c(fit, list(
      type = "regression", y.center = ybar, y.scale = ysd, index = rows[sv_rows],
      SV = xs[sv_rows, , drop = FALSE], coefs = coefs, intercept = eng$rho,
      nSV = length(sv_rows), nBSV = sum(abs(eng$beta[sv_rows]) >= Crow[sv_rows]),
      iterations = eng$iter, objective = eng$obj, gap = eng$gap,
      converged = eng$converged))
  }
  if (!all(fit$converged))
    warning("svm: the solver reached `max.iter` before `tol`; the fit is approximate (largest violation ",
            format(max(fit$gap), digits = 3), ").", call. = FALSE)
  if (kernel == "linear") {
    # weight vectors on the scaled predictors (RR.Svm.linW)
    fit$w <- crossprod(fit$SV, fit$coefs)
    rownames(fit$w) <- colnames(x)
  }
  fit$call <- match.call()
  class(fit) <- "svm_rr"
  # decision values of the training rows: from the solver when it has them
  dv <- if (regression) matrix(eng$dec, ncol = 1L)
        else if (length(eng) == 1L && length(eng[[1L]]$dec) == n) matrix(eng[[1L]]$dec, ncol = 1L)
        else .svm_decision(fit, xs)
  fit$fitted <- .svm_finish(fit, dv, "response")
  if (regression) fit$residuals <- y - fit$fitted
  fit
}

#' @param formula A model formula `y ~ predictors`.
#' @param data A data frame (or environment) holding the formula variables.
#' @rdname svm
#' @export
svm.formula <- function(formula, data = NULL, ...) {
  fit <- .da_formula(formula, data, svm.default, ...)
  fit$call <- match.call()
  fit
}

# Decision values of scaled rows: one column per machine.
.svm_decision <- function(object, xs) {
  if (object$kernel == "linear")
    return(xs %*% object$w + rep(object$intercept, each = nrow(xs)))
  ktype <- match(object$kernel, c("linear", "polynomial", "rbf")) - 1L
  svm_decision_cpp(xs, object$SV, object$coefs, object$intercept, ktype, object$gamma,
                   object$coef0, object$degree, object$nthreads)
}

# ---- class probabilities for two classes (RR.Svm.Platt) -----------------------
#
# Platt (2000) as made stable by Lin, Lin and Weng (2007), the method of LIBSVM:
# decision values of every row from machines that did not see it (folds), then the
# curve P(first class | f) = sigmoid(a f + b) closest in cross-entropy to Platt's
# targets.

# Fold of each row: within each class, in row order, 1, 2, ..., nf, 1, 2, ...
.svm_platt_folds <- function(yint, nf = 5L) {
  nf <- min(nf, min(tabulate(yint + 1L, 2L)))
  if (nf < 2L) return(NULL)
  fold <- integer(length(yint))
  for (cl in 0:1) {
    i <- which(yint == cl)
    fold[i] <- (seq_along(i) - 1L) %% nf + 1L
  }
  fold
}

# Slope and intercept (RR.Svm.plattLoss, plattGa, plattGb): Newton steps with
# halving, from a = 0 and the intercept of the class shares.
.svm_platt_curve <- function(f, pos, w = rep(1, length(f)), maxit = 100L, eps = 1e-10) {
  np <- sum(w[pos])
  nn <- sum(w[!pos])
  t <- ifelse(pos, (np + 1) / (np + 2), 1 / (nn + 2))      # RR.Svm.tPos, tNeg
  loss <- function(a, b) {
    z <- a * f + b
    # softplus(z) - t z, with softplus(z) = max(z, 0) + log1p(exp(-|z|))
    sum(w * (pmax(z, 0) + log1p(exp(-abs(z))) - t * z))
  }
  a <- 0
  b <- log((np + 1) / (nn + 1))
  cur <- loss(a, b)
  sw <- sum(w)
  converged <- FALSE
  it <- 0L
  while (it < maxit) {
    p <- stats::plogis(a * f + b)
    ga <- sum(w * f * (t - p))
    gb <- sum(w * (t - p))
    if (max(abs(ga), abs(gb)) <= eps * sw) { converged <- TRUE; break }
    it <- it + 1L
    d <- w * p * (1 - p)
    haa <- sum(d * f * f) + 1e-12
    hbb <- sum(d) + 1e-12
    hab <- sum(d * f)
    det <- haa * hbb - hab * hab
    da <- (hbb * ga - hab * gb) / det
    db <- (haa * gb - hab * ga) / det
    step <- 1
    repeat {
      new <- loss(a + step * da, b + step * db)
      if (new < cur + 1e-4 * step * -(ga * da + gb * db)) break
      step <- step / 2
      if (step < 1e-10) break
    }
    if (step < 1e-10) break
    a <- a + step * da
    b <- b + step * db
    cur <- new
  }
  # the last steps can be too small for the loss to register: judge by the derivatives
  p <- stats::plogis(a * f + b)
  converged <- converged ||
    max(abs(sum(w * f * (t - p))), abs(sum(w * (t - p)))) <= 1e-6 * sw
  list(a = a, b = b, A = -a, B = -b, loss = cur, iterations = it, converged = converged,
       targets = c((np + 1) / (np + 2), 1 / (nn + 2)))
}

.svm_platt_fit <- function(xs, yint, Crow, w, fit_rows, object) {
  n <- length(yint)
  fold <- .svm_platt_folds(yint)
  if (is.null(fold)) {
    warning("svm: a class has one row, so the probabilities come from the decision values of ",
            "the training rows.", call. = FALSE)
    dv <- as.numeric(.svm_decision(object, xs))
    nf <- 0L
  } else {
    nf <- max(fold)
    dv <- numeric(n)
    for (v in seq_len(nf)) {
      tr <- which(fold != v)
      e <- fit_rows(tr)
      o <- object
      o$SV <- xs[tr[e$rows], , drop = FALSE]
      o$coefs <- matrix(e$coef, ncol = 1L)
      o$intercept <- e$rho
      if (o$kernel == "linear") o$w <- crossprod(o$SV, o$coefs)
      dv[fold == v] <- .svm_decision(o, xs[fold == v, , drop = FALSE])
    }
  }
  c(.svm_platt_curve(dv, yint == 0L, w), list(folds = nf))
}

# The vote over the machines of the pairs (RR.Svm.votes, RR.Svm.IsPred).
.svm_votes <- function(dv, pairs, k) {
  votes <- matrix(0L, nrow(dv), k)
  for (q in seq_len(nrow(pairs))) {
    win <- dv[, q] > 0
    cidx <- ifelse(win, pairs[q, 1L], pairs[q, 2L])
    ij <- cbind(seq_len(nrow(dv)), cidx)
    votes[ij] <- votes[ij] + 1L
  }
  votes
}

.svm_finish <- function(object, dv, type) {
  if (object$type == "regression")
    return(as.numeric(dv) * object$y.scale + object$y.center)
  if (type == "decision") {
    colnames(dv) <- colnames(object$coefs)
    return(dv)
  }
  if (type == "prob") {
    if (is.null(object$prob))
      stop("svm: type = \"prob\" needs a fit with `probability = TRUE`.", call. = FALSE)
    p <- stats::plogis(object$prob$a * dv[, 1L] + object$prob$b)     # RR.Svm.plattP
    return(cbind(p, 1 - p, deparse.level = 0L) |> `colnames<-`(object$classes))
  }
  votes <- .svm_votes(dv, object$pairs, length(object$classes))
  if (type == "votes") {
    colnames(votes) <- object$classes
    return(votes)
  }
  factor(object$classes[max.col(votes, ties.method = "first")], levels = object$levels)
}

#' Predictions from a support vector machine
#'
#' @param object A fit from [svm()].
#' @param newdata New predictors, in the form used for fitting.
#' @param type `"response"` (default): the predicted class (a factor) or the
#'   predicted value. `"decision"`: the decision values, one column per pair
#'   of classes (positive values favour the first class of the pair).
#'   `"votes"`: the number of pairs each class wins. `"prob"`: class probabilities,
#'   for a two-class fit with `probability = TRUE`.
#' @param ... Unused.
#' @return A factor, a numeric vector or a matrix, by `type`. Rows of
#'   `newdata` with a missing value get `NA` unless the fit stored fill
#'   values (`na.action = "impute"` with missing values at training).
#' @examples
#' fit <- svm(Species ~ ., data = iris, nthreads = 1)
#' head(predict(fit, iris, type = "decision"))
#' @export
predict.svm_rr <- function(object, newdata, type = c("response", "decision", "votes", "prob"), ...) {
  type <- match.arg(type)
  if (object$type == "regression" && type != "response")
    stop("svm: `type` must be \"response\" for a regression fit.", call. = FALSE)
  nd <- .da_newdata(object, newdata, length(object$xbar), "svm")
  xs <- nd$x
  if (object$scaled)
    xs <- (xs - rep(object$xbar, each = nrow(xs))) / rep(object$x.scale, each = nrow(xs))
  dv <- .svm_decision(object, xs)
  out <- .svm_finish(object, dv, type)
  if (!is.null(nd$mask) && any(nd$mask)) {
    if (is.matrix(out)) out[nd$mask, ] <- NA else out[nd$mask] <- NA
  }
  out
}

#' @rdname svm
#' @param object A fit from `svm()`.
#' @export
fitted.svm_rr <- function(object, ...) object$fitted

#' Print a support vector machine
#' @param x A fit from [svm()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.svm_rr <- function(x, ...) {
  cat("Support vector machine (", x$type, ")\n", sep = "")
  kp <- switch(x$kernel,
               linear = "linear",
               polynomial = sprintf("polynomial, degree %d, gamma %s, coef0 %s", x$degree,
                                    format(x$gamma, digits = 4), format(x$coef0)),
               rbf = sprintf("rbf, gamma %s", format(x$gamma, digits = 4)))
  cat("  Kernel: ", kp, "; cost ", format(x$cost),
      if (x$type == "regression") paste0("; epsilon ", format(x$epsilon)), "\n", sep = "")
  cat("  Rows: ", x$N, ", predictors: ", length(x$xbar),
      if (x$type == "classification") paste0(", classes: ", length(x$classes)), "\n", sep = "")
  cat("  Support vectors: ", nrow(x$SV),
      if (length(x$nSV) > 1L) paste0(" (per pair: ", paste(x$nSV, collapse = ", "), ")"),
      "\n", sep = "")
  if (x$type == "classification") {
    y <- x$fitted
    cat("  Steps: ", format(sum(x$iterations)), "\n", sep = "")
  } else {
    cat("  Steps: ", format(x$iterations), "; residual sd ",
        format(stats::sd(x$residuals), digits = 4), "\n", sep = "")
  }
  invisible(x)
}
