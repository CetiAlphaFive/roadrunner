#' Highly adaptive lasso
#'
#' `hal()` fits the highly adaptive lasso of Benkeser and van der Laan (2016):
#' a lasso over a large set of simple basis functions made from the data. With
#' `smoothness = 0` a basis function is an indicator `x1 >= u1 & x2 >= u2 ...`
#' and the fit is piecewise constant; with `smoothness = 1` it is a product of
#' ramps `pmax(x1 - u1, 0) * pmax(x2 - u2, 0) ...` and the fit is piecewise
#' (multi)linear. The knots `u` are taken from the data. The lasso is fitted
#' by [enet()], which also chooses the penalty by cross-validation.
#'
#' @details
#' **Basis.** For every set of at most `max_degree` predictors, each of the
#' predictors is rounded down to a grid of `num_knots` of its quantiles, and
#' every distinct rounded row of the data is a knot. Basis functions that are
#' zero on all rows, that are constant, or that equal an earlier basis function
#' on the training rows are left out; none of this changes the fit.
#'
#' **Units.** With `smoothness = 1` the basis depends on the units of the
#' predictors, so by default (`scale = TRUE`) each predictor is first divided
#' by `sqrt(12)` times its standard deviation, the width of a uniform variable
#' with that standard deviation, so that most of its values span about one
#' unit. This is the same as giving each basis function its own penalty
#' weight. Because a ramp is then mostly below 1, products of several ramps
#' are small and interactions are penalised more than main effects. On 90 real
#' datasets this was more accurate than dividing by the standard deviation
#' alone, and much more accurate than not scaling. With `smoothness = 0` the
#' units do not matter.
#'
#' **Checked against a formal specification.** The definitions of the basis,
#' the lasso problem and the conditions for its optimum are written in the Lean
#' proof assistant in `dev/lean/hal` of the source repository, with
#' machine-checked proofs of the facts used here (see the README there). The
#' package's tests compare `hal()` with that specification.
#'
#' @param x A numeric matrix or a data frame of predictors, or a formula.
#' @param y The response, as for [enet()]: numeric, a factor, a 0/1 vector,
#'   counts, or a `Surv` object.
#' @param data A data frame, for the formula method.
#' @param max_degree The largest number of predictors in one basis function.
#'   The default is 3 with fewer than 20 predictors and 2 otherwise (and never
#'   more than the number of predictors).
#' @param smoothness 0 for indicator basis functions, 1 (the default) for ramps.
#' @param num_knots The number of quantiles used as knots per predictor, one
#'   number per degree. The default is `c(50, 25, 12)` for `smoothness = 1`
#'   and `c(200, 100, 50)` for `smoothness = 0`. A shorter vector is extended
#'   by halving.
#' @param scale Rescale each predictor before making the basis (see Details).
#'   Only matters for `smoothness = 1`.
#' @param family The outcome type, as for [enet()]; chosen from `y` when `NULL`.
#' @param nfolds,foldid,lambda,nlambda,lambda.min.ratio,weights,seed,nthreads
#'   Passed to [enet()]. `nfolds = 0` fits the path without cross-validation.
#' @param na.action `"impute"` (missing values are replaced by the column
#'   median, or the most common level) or `"omit"`.
#' @param ... Other arguments of [enet()], for example `offset`, `thresh` or
#'   `type.measure`. `alpha` and `standardize` are fixed.
#' @return An object of class `"hal"`: a list with the lasso fit (`fit`, of
#'   class `"enet"`), the basis (`basis`), and what [predict()] needs.
#' @references Benkeser, D. and van der Laan, M. (2016). The highly adaptive
#'   lasso estimator. *IEEE International Conference on Data Science and
#'   Advanced Analytics*, 689-696.
#' @seealso [predict.hal()], [enet()]
#' @examples
#' set.seed(1)
#' x <- matrix(runif(600), 200, 3)
#' y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
#' fit <- hal(x, y, seed = 1, nthreads = 1)
#' fit
#' head(predict(fit, x))
#' @export
hal <- function(x, ...) UseMethod("hal")

#' @rdname hal
#' @export
hal.formula <- function(x, data = NULL, ...) {
  formula <- x
  if (is.null(data)) data <- environment(formula)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  dots <- list(...)
  y <- stats::model.response(mf)
  if (is.null(y)) stop("hal: the formula has no response.", call. = FALSE)
  if (!is.null(stats::model.offset(mf)))
    stop("hal: give an offset as the `offset` argument, not in the formula.", call. = FALSE)
  act <- if (is.null(dots$na.action)) "impute" else match.arg(dots$na.action, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "hal")
  mf <- nf$df
  xm <- .rr_model_matrix(tt, mf)
  icpt <- match("(Intercept)", colnames(xm), nomatch = 0L)
  if (icpt > 0L) xm <- xm[, -icpt, drop = FALSE]
  if (nf$force) attr(xm, "rr_na_force") <- TRUE
  fit <- do.call(hal.default, c(list(quote(xm), quote(y)), dots), envir = environment())
  fit$na.modes <- nf$modes
  fit$call <- match.call()
  fit$terms <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit
}

#' @rdname hal
#' @export
hal.default <- function(x, y, max_degree = NULL, smoothness = 1L, num_knots = NULL,
                        scale = TRUE, family = NULL, nfolds = 10L, foldid = NULL,
                        lambda = NULL, nlambda = 100L, lambda.min.ratio = 1e-4,
                        weights = NULL, seed = NULL, nthreads = 0L,
                        na.action = c("impute", "omit"), ...) {
  cl <- match.call()
  na.action <- match.arg(na.action)
  dots <- list(...)
  bad <- intersect(names(dots), c("alpha", "standardize", "tune", "encoding", "encoding_spec",
                                  "penalty.factor", "exclude", "lower.limits", "upper.limits"))
  if (length(bad))
    stop("hal: argument(s) not available in hal(): ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  na_force <- isTRUE(attr(x, "rr_na_force"))
  attr(x, "rr_na_force") <- NULL

  # ---- Predictors -------------------------------------------------------------
  factor_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "hal")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    enc <- .enet_encode_df(x, "onehot", NULL)
    x <- enc$x
    factor_info <- enc$factor_info
  }
  if (inherits(x, "Matrix")) x <- as.matrix(x)
  if (!is.matrix(x) || !(is.numeric(x) || is.logical(x)))
    stop("hal: x must be a numeric matrix or a data frame.", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  if (ncol(x) < 1L) stop("hal: x must have at least one column.", call. = FALSE)
  n0 <- nrow(x)
  ylen <- if (is.matrix(y) || is.data.frame(y)) nrow(y) else length(y)
  if (ylen != n0)
    stop("hal: length(y) (", ylen, ") must equal nrow(x) (", n0, ").", call. = FALSE)
  if (!is.null(weights) && length(weights) != n0)
    stop("hal: weights must have one value per row of x.", call. = FALSE)
  if (!is.null(foldid) && length(foldid) != n0)
    stop("hal: foldid must have one value per row of x.", call. = FALSE)
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  na_medians <- NULL
  if (na_force || anyNA(x)) {
    na_res <- .rr_na_action_x(x, na.action = na.action, prefix = "hal", min_rows = 3L,
                              force_medians = na_force)
    k <- na_res$keep
    if (!is.null(k)) {
      y <- if (is.matrix(y) || is.data.frame(y)) y[k, , drop = FALSE] else y[k]
      if (!is.null(weights)) weights <- weights[k]
      if (!is.null(foldid)) foldid <- foldid[k]
      if (!is.null(dots$offset)) dots$offset <- as.matrix(dots$offset)[k, , drop = FALSE]
      if (!is.null(dots$strata)) dots$strata <- dots$strata[k]
    }
    x <- na_res$x
    na_medians <- na_res$na.medians
  } else if (!rr_all_finite_cpp(x)) {
    stop("hal: x contains NaN or +/-Inf values; aborting fit.", call. = FALSE)
  }
  n <- nrow(x)
  p <- ncol(x)
  xnames <- colnames(x)
  if (is.null(xnames)) xnames <- paste0("V", seq_len(p))

  # ---- Settings ---------------------------------------------------------------
  if (!is.numeric(smoothness) || length(smoothness) != 1L || !smoothness %in% c(0, 1))
    stop("hal: smoothness must be 0 or 1.", call. = FALSE)
  smoothness <- as.integer(smoothness)
  if (is.null(max_degree)) max_degree <- if (p >= 20L) 2L else 3L
  if (!is.numeric(max_degree) || length(max_degree) != 1L || is.na(max_degree) ||
      max_degree < 1 || max_degree != round(max_degree))
    stop("hal: max_degree must be a positive whole number.", call. = FALSE)
  max_degree <- as.integer(min(max_degree, p))
  num_knots <- .hal_num_knots(num_knots, max_degree, smoothness)
  if (!is.logical(scale) || length(scale) != 1L || is.na(scale))
    stop("hal: scale must be TRUE or FALSE.", call. = FALSE)

  # ---- Units ------------------------------------------------------------------
  sds <- rep(1, p)
  if (scale && smoothness > 0L) {
    sds <- sqrt(12) * apply(x, 2L, stats::sd)
    sds[!is.finite(sds) | sds <= 0] <- 1
    x <- sweep(x, 2L, sds, "/")
  }

  # ---- Basis ------------------------------------------------------------------
  kn <- .hal_knots(x, max_degree, num_knots)
  cells <- as.numeric(n) * sum(vapply(kn$knots, nrow, 1L))
  if (cells > 4e9)
    stop("hal: the basis would have ", sum(vapply(kn$knots, nrow, 1L)), " columns for ", n,
         " rows, which is too large; lower max_degree or num_knots.", call. = FALSE)
  threads <- .hal_threads(nthreads)
  des <- hal_design_cpp(x, kn$cols, kn$knots, smoothness, TRUE, threads)
  nb <- length(des$set)
  if (nb < 1L)
    stop("hal: no basis function varies on the data (is every predictor constant?).",
         call. = FALSE)
  # the basis functions that are kept, by coordinate set
  used <- sort(unique(des$set))
  basis <- list(
    cols = kn$cols[used],
    knots = lapply(used, function(t) kn$knots[[t]][des$knot[des$set == t], , drop = FALSE]))
  degree <- lengths(kn$cols)[des$set]
  H <- .hal_matrix(des, nthreads = threads)
  # the nonzero cells and the coordinate sets, which the path fitter reads to check
  # columns (src/hal_scan.h)
  if (is.matrix(H)) {
    attr(H, "rr_hal_cells") <- des[c("i", "p", "x")]
    attr(H, "rr_hal_sets") <- list(x, basis$cols, basis$knots, smoothness)
  }

  # ---- Lasso ------------------------------------------------------------------
  args <- c(list(x = H, y = y, alpha = 1, standardize = FALSE, family = family,
                 nfolds = nfolds, foldid = foldid, lambda = lambda, nlambda = nlambda,
                 lambda.min.ratio = lambda.min.ratio, weights = weights, seed = seed,
                 nthreads = nthreads), dots)
  fit <- do.call(enet.default, args)
  fit$call <- NULL
  out <- list(
    fit = fit, basis = basis, degree = degree, smoothness = smoothness,
    max_degree = max_degree, num_knots = num_knots, scale = sds, scaled = scale && smoothness > 0L,
    family = fit$family, lambda = fit$lambda, lambda.min = fit$lambda.min,
    lambda.1se = fit$lambda.1se, nobs = n, xnames = xnames, factor_info = factor_info,
    na.medians = na_medians, na.modes = na_modes, na.action = na.action, call = cl)
  class(out) <- "hal"
  out
}

# The threads for the basis, chosen as enet() chooses its own. An invalid
# nthreads gives 1 here; enet() then reports it.
.hal_threads <- function(nthreads) {
  k <- suppressWarnings(as.integer(nthreads))
  if (length(k) != 1L || is.na(k) || k < 0L) return(1L)
  if (k == 0L) {
    o <- getOption("roadrunner.nthreads", 0L)
    if (!is.null(o) && o > 0L) k <- as.integer(o)
  }
  if (k == 0L) RcppParallel::defaultNumThreads() else k
}

# The number of knots per predictor for each degree.
.hal_num_knots <- function(num_knots, max_degree, smoothness) {
  if (is.null(num_knots)) num_knots <- if (smoothness == 0L) 200 else 50
  if (!is.numeric(num_knots) || !length(num_knots) || anyNA(num_knots) || any(num_knots < 1) ||
      any(num_knots != round(num_knots)))
    stop("hal: num_knots must hold positive whole numbers.", call. = FALSE)
  k <- as.numeric(num_knots)
  while (length(k) < max_degree) k <- c(k, max(round(k[length(k)] / 2), 1))
  as.integer(k[seq_len(max_degree)])
}

# At most k knots for one predictor: all its distinct values when there are no
# more than k, otherwise k of its quantiles (type 1, so each is a data value),
# from the smallest to the largest value.
.hal_grid <- function(v, k) {
  u <- sort(unique(v))
  if (length(u) <= k) return(u)
  if (k == 1L) return(u[1L])
  unique(stats::quantile(v, seq(0, 1, length.out = k), type = 1L, names = FALSE))
}

# The coordinate sets and their knots. For degree d every predictor is rounded
# down to its grid of num_knots[d] values; the knots of a set of d predictors
# are the distinct rounded rows.
.hal_knots <- function(x, max_degree, num_knots) {
  n <- nrow(x)
  p <- ncol(x)
  cols <- list()
  knots <- list()
  for (d in seq_len(max_degree)) {
    grids <- lapply(seq_len(p), function(j) .hal_grid(x[, j], num_knots[d]))
    bin <- vapply(seq_len(p), function(j) findInterval(x[, j], grids[[j]]), integer(n))
    dim(bin) <- c(n, p)
    base <- max(lengths(grids)) + 1
    sets <- utils::combn(p, d, simplify = FALSE)
    for (s in sets) {
      code <- numeric(n)
      for (j in s) code <- code * base + bin[, j]
      first <- which(!duplicated(code))
      first <- first[order(code[first])]
      U <- vapply(s, function(j) grids[[j]][bin[first, j]], numeric(length(first)))
      dim(U) <- c(length(first), d)
      cols[[length(cols) + 1L]] <- as.integer(s)
      knots[[length(knots) + 1L]] <- U
    }
  }
  list(cols = cols, knots = knots)
}

# The basis matrix from hal_design_cpp(): dense, or sparse when that is much
# smaller and the Matrix package is there.
.hal_matrix <- function(des, sparse = NULL, nthreads = 1L) {
  nb <- length(des$set)
  if (is.null(sparse)) {
    density <- length(des$x) / (as.numeric(des$n) * nb)
    sparse <- (density < 0.1 || as.numeric(des$n) * nb > 2^31 - 1) &&
      requireNamespace("Matrix", quietly = TRUE)
  }
  if (!sparse) {
    if (as.numeric(des$n) * nb > 2^31 - 1)
      stop("hal: the basis matrix is too large; install the Matrix package, or lower ",
           "max_degree or num_knots.", call. = FALSE)
    return(hal_dense_cpp(des$i, des$p, des$x, des$n, nthreads))
  }
  if (length(des$x) > .Machine$integer.max)
    stop("hal: the basis matrix is too large; lower max_degree or num_knots.", call. = FALSE)
  methods::new("dgCMatrix", i = des$i, p = as.integer(des$p), x = des$x,
               Dim = c(as.integer(des$n), nb))
}

# The numeric predictor matrix of newdata, in the units of the basis.
.hal_newdata <- function(object, newdata) {
  if (inherits(newdata, "Matrix")) newdata <- as.matrix(newdata)
  x <- .enet_newdata_matrix(object, newdata)
  if (anyNA(x)) x <- .rr_na_impute_newdata(x, object$na.medians, prefix = "hal")
  else x <- list(x = x, na_rows_mask = NULL)
  na_rows <- x$na_rows_mask
  x <- x$x
  if (object$scaled) x <- sweep(x, 2L, object$scale, "/")
  list(x = x, na_rows = na_rows)
}

#' Predictions from a highly adaptive lasso fit
#'
#' @param object A fit from [hal()].
#' @param newdata A matrix or data frame with the predictors of the fit.
#' @param s The penalty: `"lambda.min"` (the default for a cross-validated
#'   fit), `"lambda.1se"`, or numbers.
#' @param type `"response"`, `"link"` or `"class"`, as for [predict.enet()].
#' @param ... Other arguments of [predict.enet()].
#' @return As [predict.enet()]: a vector, or a matrix with a column per value
#'   of `s`.
#' @export
predict.hal <- function(object, newdata = NULL, s = NULL,
                        type = c("response", "link", "class"), ...) {
  type <- match.arg(type)
  if (is.null(newdata)) stop("hal: newdata is required.", call. = FALSE)
  nd <- .hal_newdata(object, newdata)
  fit <- object$fit
  gamma <- list(...)$gamma
  cf <- .enet_coef_list(fit, s, gamma)
  nz <- Reduce(`|`, lapply(cf, function(b) rowSums(b[-1L, , drop = FALSE] != 0) > 0))
  act <- which(nz)
  # only the basis functions with a non-zero coefficient are evaluated
  if (!length(act)) act <- 1L
  b <- .hal_subset(object$basis, act)
  des <- hal_design_cpp(nd$x, b$cols, b$knots, object$smoothness, FALSE)
  H <- hal_dense_cpp(des$i, des$p, des$x, des$n)
  rownames(H) <- rownames(nd$x)
  sub <- function(m) if (is.list(m)) lapply(m, sub) else m[act, , drop = FALSE]
  fit$beta <- sub(fit$beta)
  if (!is.null(fit$relaxed)) fit$relaxed$beta <- sub(fit$relaxed$beta)
  fit$xnames <- fit$xnames[act]
  out <- predict.enet(fit, H, s = s, type = type, ...)
  if (any(nd$na_rows)) {
    if (is.matrix(out)) out[nd$na_rows, ] <- NA else out[nd$na_rows] <- NA
  }
  out
}

# The basis functions `idx` (positions among the kept ones) as a basis list.
.hal_subset <- function(basis, idx) {
  sizes <- vapply(basis$knots, nrow, 1L)
  set <- rep.int(seq_along(sizes), sizes)[idx]
  row <- (seq_len(sum(sizes)) - rep.int(cumsum(sizes) - sizes, sizes))[idx]
  cols <- basis$cols[set]
  knots <- lapply(seq_along(idx), function(k) basis$knots[[set[k]]][row[k], , drop = FALSE])
  list(cols = cols, knots = knots)
}

# The names of basis functions, with the knots in the units of the data.
.hal_terms <- function(object, idx) {
  b <- .hal_subset(object$basis, idx)
  vapply(seq_along(idx), function(k) {
    j <- b$cols[[k]]
    u <- signif(b$knots[[k]][1L, ] * object$scale[j], 4)
    if (object$smoothness == 0L)
      paste0("[", paste0(object$xnames[j], " >= ", u, collapse = " & "), "]")
    else paste0("(", object$xnames[j], " - ", u, ")+", collapse = " * ")
  }, character(1L))
}

#' @rdname predict.hal
#' @description `coef()` gives the intercept and the non-zero coefficients at
#'   one value of `s`, named by their basis function with the knots in the
#'   units of the data.
#' @export
coef.hal <- function(object, s = NULL, ...) {
  cf <- .enet_coef_list(object$fit, s, list(...)$gamma)
  if (length(cf) > 1L || ncol(cf[[1L]]) != 1L)
    stop("hal: coef() takes one value of `s` and a fit with one linear predictor; ",
         "see object$fit for the rest.", call. = FALSE)
  b <- cf[[1L]][, 1L]
  act <- which(b[-1L] != 0)
  if (!length(act)) return(c(`(Intercept)` = unname(b[1L])))
  sub <- .hal_subset(object$basis, act)
  # back to the units of the data: a ramp in x / sd is the ramp in x divided by sd
  per_unit <- vapply(sub$cols, function(j) prod(object$scale[j]), 1)
  out <- c(b[1L], b[-1L][act] / if (object$smoothness == 0L) 1 else per_unit)
  names(out) <- c("(Intercept)", .hal_terms(object, act))
  out
}

#' @export
print.hal <- function(x, ...) {
  cat("Highly adaptive lasso (", x$family, ")\n", sep = "")
  cat(x$nobs, " rows, ", length(x$xnames), " predictor", if (length(x$xnames) != 1L) "s",
      "; smoothness ", x$smoothness, ", interactions of up to ", x$max_degree,
      " predictor", if (x$max_degree != 1L) "s", "\n", sep = "")
  tab <- tabulate(x$degree, x$max_degree)
  cat(length(x$degree), " basis functions (",
      paste0(tab, " of degree ", seq_along(tab), collapse = ", "), ")\n", sep = "")
  f <- x$fit
  if (is.null(f$cvm)) {
    cat(length(f$lambda), " lambda values, not cross-validated\n", sep = "")
  } else {
    i <- f$index
    ch <- .enet_at_index(f)
    cat(f$nfolds, "-fold cross-validation over ", length(f$lambda), " lambda values (",
        .enet_measure_name(f), ")\n\n", sep = "")
    print(data.frame(Lambda = f$lambda[i], Measure = ch$cvm, SE = ch$cvsd,
                     Nonzero = f$df[i], row.names = c("min", "1se")), digits = 4)
  }
  invisible(x)
}
