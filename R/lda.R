# R/lda.R

#' Linear discriminant analysis
#'
#' Fisher's linear discriminant analysis with plug-in (moment) estimates of
#' the class means and the pooled within-class covariance matrix (Venables &
#' Ripley 2002, ch. 12; Ripley 1996). Each class is modelled as Gaussian with
#' its own mean and a common covariance matrix; posterior class probabilities
#' follow from Bayes' rule with the given prior.
#'
#' @details
#' The fit follows the steps of the classical algorithm:
#'
#' 1. The class means are removed from every row and each predictor is scaled
#'    by its within-class standard deviation (divisor `n - 1`). A predictor
#'    whose within-class standard deviation is below `tol` is constant within
#'    classes, and the fit stops with an error naming it.
#' 2. The scaled, centred data, divided by `sqrt(n - K)`, are decomposed; its
#'    singular values are the square roots of the eigenvalues of the pooled
#'    within-class correlation matrix. Directions whose singular value is at
#'    most `tol` (combinations of unit-variance predictors with variance below
#'    `tol^2`) are dropped with a warning that the predictors are collinear.
#' 3. The class means, centred at their prior-weighted average and weighted
#'    by `sqrt(n * prior / (K - 1))`, are projected onto the remaining
#'    directions and decomposed again. Discriminant directions whose singular
#'    value is at most `tol` times the largest are dropped; the rest form the
#'    `scaling` matrix, which makes the within-class covariance spherical.
#' 4. A new row `x` with discriminant scores `z` is assigned the posterior
#'    probability proportional to `prior[g] * exp(-||z - z_g||^2 / 2)`, where
#'    `z_g` are the class-mean scores.
#'
#' Without dropped directions the posterior equals the Gaussian posterior with
#' the full pooled covariance matrix. The prior also sets the weights of the
#' between-class step, so it rotates the discriminant directions within their
#' span.
#'
#' A factor level of `y` with no rows is dropped with a warning; predicted
#' classes still carry every level of `y`. The default `prior` is the vector
#' of class proportions. A supplied `prior` is given in the order of the
#' levels of `y` (names are ignored), one entry per level, non-negative and
#' summing to 1 (to five decimal places); it is used as given, and entries
#' of dropped levels are removed without renormalising.
#'
#' All arithmetic is done by plain loops in a fixed order (no BLAS), so a fit
#' and its predictions are bitwise reproducible and do not depend on
#' `nthreads`. A large fit spreads the column updates of its Householder
#' steps over `nthreads` threads; `nthreads` is also stored on the fit and used
#' by [predict.lda_rr()], which splits the rows into blocks.
#'
#' @param x A numeric matrix or data frame of predictors, or a model formula
#'   for the formula method.
#' @param ... Passed to the default method from the formula method;
#'   otherwise ignored.
#' @return An object of class `"lda_rr"`: a list with
#'   * `prior`, `counts`: the prior and the number of rows of each class;
#'   * `means`: the class means (classes by predictors);
#'   * `scaling`: the discriminant directions (predictors by dimensions),
#'     normalised so that the within-class covariance is spherical;
#'   * `svd`: the ratios of between- to within-class standard deviations along
#'     the discriminant directions;
#'   * `xbar`, `zmeans`: the prior-weighted mean and the class means in
#'     discriminant coordinates;
#'   * `rank`: the number of within-class directions kept;
#'   * `classes`, `lev`: the classes with rows and all levels of `y`;
#'   * `N`, `tol`, `nthreads`, `call` and the encoding and missing-value
#'     recipes replayed by [predict.lda_rr()].
#' @references
#' Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics with
#' S*, 4th ed., ch. 12. Springer.
#'
#' Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
#' Cambridge University Press.
#' @seealso [qda()], [predict.lda_rr()]
#' @examples
#' fit <- lda(Species ~ ., data = iris)
#' fit
#' head(predict(fit, iris))
#' table(predict(fit, iris, type = "class"), iris$Species)
#'
#' # x / y interface with an explicit prior
#' fit2 <- lda(as.matrix(iris[, 1:4]), iris$Species, prior = c(0.5, 0.25, 0.25))
#' @export
lda <- function(x, ...) UseMethod("lda")

#' @param y The class labels: a factor, or a vector coerced to one, of length
#'   `nrow(x)`. Missing labels are an error.
#' @param prior Prior class probabilities in the order of the levels of `y`;
#'   `NULL` (default) uses the class proportions.
#' @param tol Tolerance for singularity: predictors with within-class standard
#'   deviation below `tol` stop the fit, and directions with standardised
#'   within-class standard deviation at most `tol` are dropped. Default
#'   `1e-4`.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param encoding How factor and character columns of a data-frame `x` become
#'   numeric predictors: `"onehot"` (default) uses the indicator columns of
#'   `model.matrix(~ ., x)` without the intercept; `"means"`, `"integer"` and
#'   `"auto"` are passed to [rr_encode_factors()]. The recipe is replayed by
#'   `predict()`. Ignored for a numeric matrix and for the formula method.
#' @param encoding_spec Optional per-column encoding recipe passed to
#'   [rr_encode_factors()] as `spec`.
#' @param nthreads Number of threads for large fits and for `predict()`. `0` (default) takes
#'   `getOption("roadrunner.nthreads")` when set, else
#'   `RcppParallel::defaultNumThreads()`. Results do not depend on it.
#' @rdname lda
#' @export
lda.default <- function(x, y, prior = NULL, tol = 1e-4,
                        na.action = c("impute", "omit"),
                        encoding = c("onehot", "means", "integer", "auto"),
                        encoding_spec = NULL, nthreads = 0L, ...) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop("lda: `tol` must be a single positive number.", call. = FALSE)
  # match.arg() only when an argument is not its default (same result, less work).
  d <- .da_setup(x, y, prior,
                 if (identical(na.action, c("impute", "omit"))) "impute" else match.arg(na.action),
                 if (identical(encoding, c("onehot", "means", "integer", "auto"))) "onehot"
                 else match.arg(encoding),
                 encoding_spec, nthreads, "lda")
  if (!all(d$present)) {
    warning(sprintf("lda: class level(s) %s have no rows and are dropped; predicted classes keep every level.",
                    paste(d$lev[!d$present], collapse = ", ")), call. = FALSE)
  }
  K <- length(d$classes)
  if (K < 2L)
    stop("lda: need at least two classes with rows.", call. = FALSE)
  eng <- lda_fit_cpp(d$x, d$yint, K, d$prior, tol, d$nthreads)
  .da_status(eng, "lda")
  if (eng$status == 2L)
    stop(sprintf("lda: predictor(s) %s constant within classes (within-class sd below tol = %g).",
                 .rr_name_list(.da_colnames(d$x, eng$bad)), tol), call. = FALSE)
  if (eng$collinear)
    warning(sprintf("lda: predictors are collinear; %d of %d within-class directions kept.",
                    eng$rank, ncol(d$x)), call. = FALSE)
  pnames <- colnames(d$x)
  q <- length(eng$svd)
  ldn <- if (q > 0L) paste0("LD", seq_len(q)) else character(0)
  dimnames(eng$means) <- list(d$classes, pnames)
  dimnames(eng$scaling) <- list(pnames, ldn)
  dimnames(eng$zmeans) <- list(d$classes, ldn)
  names(eng$xbar) <- pnames
  names(eng$svd) <- ldn
  fit <- list(prior = d$prior, counts = d$counts, means = eng$means,
              scaling = eng$scaling, svd = eng$svd, xbar = eng$xbar,
              zmeans = eng$zmeans, rank = eng$rank, N = nrow(d$x),
              classes = d$classes, lev = d$lev, tol = tol,
              nthreads = d$nthreads, factor_info = d$factor_info,
              encoding_info = d$encoding_info, na.medians = d$na.medians, na.modes = d$na.modes,
              na.action = d$na.action, call = match.call())
  class(fit) <- "lda_rr"
  fit
}

#' @param formula A model formula `class ~ predictors`.
#' @param data A data frame (or environment) holding the formula variables.
#' @rdname lda
#' @export
lda.formula <- function(formula, data = NULL, ...) {
  fit <- .da_formula(formula, data, lda.default, ...)
  fit$call <- match.call()
  fit
}

#' Quadratic discriminant analysis
#'
#' Quadratic discriminant analysis with plug-in (moment) estimates (Venables &
#' Ripley 2002, ch. 12; Ripley 1996): each class is modelled as Gaussian with
#' its own mean and its own covariance matrix, and posterior class
#' probabilities follow from Bayes' rule with the given prior.
#'
#' @details
#' For each class the centred rows, divided by `sqrt(n_g - 1)`, are reduced
#' to an upper-triangular factor `R_g` with `t(R_g) %*% R_g` equal to the
#' class covariance matrix (divisor `n_g - 1`). A new row `x` is assigned the
#' posterior probability proportional to
#' `prior[g] * exp(-||(x - m_g) R_g^-1||^2 / 2) / |det R_g|`.
#'
#' Every class needs at least `p + 1` rows, so a factor level of `y` with no
#' rows is an error too. A class whose covariance matrix is singular stops the
#' fit: while the class's centred columns are reduced in order, a column
#' whose part not explained by the earlier columns has norm at most `1e-7`
#' times its own norm (for example a predictor constant within the class)
#' makes the class rank deficient. The rules for `prior` are those of
#' [lda()].
#'
#' Arithmetic is done by plain loops in a fixed order (no BLAS), so fits and
#' predictions are bitwise reproducible and do not depend on `nthreads`.
#'
#' @inheritParams lda
#' @param nthreads Number of threads, used across classes by the fit (when the
#'   classes are large) and across row blocks by `predict()`. `0` (default)
#'   takes `getOption("roadrunner.nthreads")` when set, else
#'   `RcppParallel::defaultNumThreads()`. Results do not depend on it.
#' @return An object of class `"qda_rr"`: a list with `prior`, `counts`,
#'   `means` (classes by predictors), `scaling` (a predictors by predictors by
#'   classes array holding each `R_g^-1`, upper triangular), `ldet` (each
#'   class's half log-determinant of its covariance matrix), `classes`, `lev`,
#'   `N`, `nthreads`, `call` and the encoding and missing-value recipes
#'   replayed by [predict.qda_rr()].
#' @references
#' Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics with
#' S*, 4th ed., ch. 12. Springer.
#'
#' Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
#' Cambridge University Press.
#' @seealso [lda()], [predict.qda_rr()]
#' @examples
#' fit <- qda(Species ~ ., data = iris)
#' fit
#' head(predict(fit, iris))
#' table(predict(fit, iris, type = "class"), iris$Species)
#' @export
qda <- function(x, ...) UseMethod("qda")

#' @rdname qda
#' @export
qda.default <- function(x, y, prior = NULL,
                        na.action = c("impute", "omit"),
                        encoding = c("onehot", "means", "integer", "auto"),
                        encoding_spec = NULL, nthreads = 0L, ...) {
  # match.arg() only when an argument is not its default (same result, less work).
  d <- .da_setup(x, y, prior,
                 if (identical(na.action, c("impute", "omit"))) "impute" else match.arg(na.action),
                 if (identical(encoding, c("onehot", "means", "integer", "auto"))) "onehot"
                 else match.arg(encoding),
                 encoding_spec, nthreads, "qda")
  p <- ncol(d$x)
  if (length(d$lev) < 2L)
    stop("qda: need at least two classes.", call. = FALSE)
  small <- d$counts_all < p + 1L
  if (any(small))
    stop(sprintf("qda: every class needs at least p + 1 = %d rows; too few in: %s.",
                 p + 1L, paste(d$lev[small], collapse = ", ")), call. = FALSE)
  K <- length(d$classes)
  eng <- qda_fit_cpp(d$x, d$yint, K, d$nthreads)
  .da_status(eng, "qda")
  if (eng$status == 2L)
    stop(sprintf("qda: the covariance matrix of class %s is singular (rank deficient).",
                 d$classes[eng$bad]), call. = FALSE)
  pnames <- colnames(d$x)
  dimnames(eng$means) <- list(d$classes, pnames)
  dimnames(eng$scaling) <- list(pnames, pnames, d$classes)
  names(eng$ldet) <- d$classes
  fit <- list(prior = d$prior, counts = d$counts, means = eng$means,
              scaling = eng$scaling, ldet = eng$ldet, N = nrow(d$x),
              classes = d$classes, lev = d$lev, nthreads = d$nthreads,
              factor_info = d$factor_info, encoding_info = d$encoding_info,
              na.medians = d$na.medians, na.modes = d$na.modes, na.action = d$na.action,
              call = match.call())
  class(fit) <- "qda_rr"
  fit
}

#' @inheritParams lda.formula
#' @rdname qda
#' @export
qda.formula <- function(formula, data = NULL, ...) {
  fit <- .da_formula(formula, data, qda.default, ...)
  fit$call <- match.call()
  fit
}

#' Predict from a discriminant analysis fit
#'
#' Posterior class probabilities or predicted classes from an [lda()] or
#' [qda()] fit.
#'
#' @param object An `"lda_rr"` or `"qda_rr"` fit.
#' @param newdata A numeric matrix or data frame with the predictors used in
#'   the fit, matched by name (by position when the fit or `newdata` has no
#'   column names). Missing values are filled with the
#'   values stored at fit time; a fit that stored none returns `NA` for
#'   incomplete rows. An unseen factor level is an error.
#' @param type `"posterior"` (default) for the matrix of posterior
#'   probabilities, or `"class"` for the class with the largest posterior
#'   (the first such class in level order at an exact tie).
#' @param ... Unused.
#' @return For `type = "posterior"` a matrix with one row per row of
#'   `newdata` and one column per class (in level order); for
#'   `type = "class"` a factor with the levels of the training labels.
#' @examples
#' fit <- lda(Species ~ ., data = iris)
#' head(predict(fit, iris))
#' head(predict(fit, iris, type = "class"))
#' @export
predict.lda_rr <- function(object, newdata, type = c("posterior", "class"), ...) {
  type <- if (identical(type, c("posterior", "class"))) "posterior" else match.arg(type)
  nd <- .da_newdata(object, newdata, length(object$xbar), "lda")
  post <- lda_predict_cpp(nd$x, object$xbar, object$scaling, object$zmeans,
                          log(object$prior), object$nthreads)
  .da_finish(post, nd, object, type)
}

#' @rdname predict.lda_rr
#' @examples
#' qfit <- qda(Species ~ ., data = iris)
#' head(predict(qfit, iris))
#' @export
predict.qda_rr <- function(object, newdata, type = c("posterior", "class"), ...) {
  type <- if (identical(type, c("posterior", "class"))) "posterior" else match.arg(type)
  nd <- .da_newdata(object, newdata, ncol(object$means), "qda")
  post <- qda_predict_cpp(nd$x, object$means, object$scaling, object$ldet,
                          log(object$prior), object$nthreads)
  .da_finish(post, nd, object, type)
}

#' Print and summarise discriminant analysis fits
#'
#' @param x An `"lda_rr"`, `"qda_rr"`, `"summary.lda_rr"` or
#'   `"summary.qda_rr"` object.
#' @param object An `"lda_rr"` or `"qda_rr"` fit.
#' @param ... Unused.
#' @return `print` methods return `x` invisibly; `summary` methods return an
#'   object of class `"summary.lda_rr"` or `"summary.qda_rr"` holding the
#'   class counts, priors and means, and for `lda` the discriminant
#'   dimensions with their share of the between-class variance.
#' @examples
#' fit <- lda(Species ~ ., data = iris)
#' print(fit)
#' summary(fit)
#' summary(qda(Species ~ ., data = iris))
#' @name lda_rr-methods
NULL

#' @rdname lda_rr-methods
#' @export
print.lda_rr <- function(x, ...) {
  cat("Linear discriminant analysis (plug-in estimates)\n")
  .da_print_head(x)
  q <- length(x$svd)
  if (q > 0L) {
    tr <- x$svd^2 / sum(x$svd^2)
    cat("  Discriminants: ", q, " (share of trace: ",
        paste(formatC(tr, format = "f", digits = 4), collapse = ", "), ")\n", sep = "")
  } else {
    cat("  Discriminants: 0\n")
  }
  if (x$rank < length(x$xbar))
    cat("  Within-class rank:", x$rank, "of", length(x$xbar), "\n")
  invisible(x)
}

#' @rdname lda_rr-methods
#' @export
print.qda_rr <- function(x, ...) {
  cat("Quadratic discriminant analysis (plug-in estimates)\n")
  .da_print_head(x)
  invisible(x)
}

#' @rdname lda_rr-methods
#' @export
summary.lda_rr <- function(object, ...) {
  tr <- if (length(object$svd)) object$svd^2 / sum(object$svd^2) else numeric(0)
  structure(list(counts = object$counts, prior = object$prior,
                 means = object$means, svd = object$svd, trace = tr,
                 rank = object$rank, N = object$N),
            class = "summary.lda_rr")
}

#' @rdname lda_rr-methods
#' @export
summary.qda_rr <- function(object, ...) {
  structure(list(counts = object$counts, prior = object$prior,
                 means = object$means, ldet = object$ldet, N = object$N),
            class = "summary.qda_rr")
}

#' @rdname lda_rr-methods
#' @export
print.summary.lda_rr <- function(x, ...) {
  cat("Linear discriminant analysis summary\n")
  .da_print_tables(x)
  if (length(x$svd)) {
    cat("\nDiscriminant dimensions:\n")
    print(rbind(svd = x$svd, "share of trace" = x$trace), digits = 4)
  }
  invisible(x)
}

#' @rdname lda_rr-methods
#' @export
print.summary.qda_rr <- function(x, ...) {
  cat("Quadratic discriminant analysis summary\n")
  .da_print_tables(x)
  cat("\nHalf log-determinant of each class covariance:\n")
  print(x$ldet, digits = 4)
  invisible(x)
}

# ---------------------------------------------------------------- helpers ----

# Shared input handling for lda() and qda(): predictors to a double matrix
# (data frames through the package's encoders), labels to a factor, missing
# predictors through `.rr_na_action_x`, prior validated and named, and the
# 0-based index of each row's class among the classes with rows.
.da_setup <- function(x, y, prior, na.action, encoding, encoding_spec,
                      nthreads, prefix) {
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  nthreads <- .da_nthreads(nthreads, prefix)
  factor_info <- NULL
  encoding_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = prefix)
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    enc <- .da_encode(x, encoding, encoding_spec, prefix)
    x <- enc$x
    factor_info <- enc$factor_info
    encoding_info <- enc$encoding_info
  }
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.numeric(x))
    stop(prefix, ": `x` must be numeric (or a data frame).", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  if (ncol(x) < 1L)
    stop(prefix, ": `x` must have at least one column.", call. = FALSE)
  if (!is.factor(y)) y <- factor(y)
  if (length(y) != nrow(x))
    stop(sprintf("%s: `y` has length %d but `x` has %d rows.", prefix, length(y), nrow(x)),
         call. = FALSE)
  if (anyNA(y))
    stop(prefix, ": `y` contains missing class labels (NA).", call. = FALSE)
  na_medians <- NULL
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  if (na_force || anyNA(x)) {
    na_res <- .rr_na_action_x(x, y = y, na.action = na.action,
                              prefix = prefix, min_rows = 3L, force_medians = na_force)
    x <- na_res$x
    y <- na_res$y
    na_medians <- na_res$na.medians
  }
  lev <- levels(y)
  codes <- as.integer(y)
  counts_all <- tabulate(codes, length(lev))
  prior <- .da_prior(prior, counts_all, lev, prefix)
  present <- counts_all > 0L
  if (all(present)) {
    yint <- codes - 1L
    classes <- lev
    counts <- counts_all
  } else {
    yint <- cumsum(present)[codes] - 1L
    classes <- lev[present]
    counts <- counts_all[present]
    prior <- prior[present]
  }
  names(counts) <- classes
  list(x = x, yint = yint, lev = lev, classes = classes, counts = counts,
       counts_all = counts_all, present = present, prior = prior,
       nthreads = nthreads, factor_info = factor_info,
       encoding_info = encoding_info, na.medians = na_medians,
       na.modes = na_modes, na.action = na.action)
}

.da_nthreads <- function(nthreads, prefix) {
  # A single positive count needs no coercion checks (as.integer() of a finite
  # double in range neither warns nor fails).
  if (length(nthreads) == 1L && (is.integer(nthreads) || is.double(nthreads)) &&
      !is.na(nthreads) && nthreads >= 1 && nthreads < 2147483648)
    return(as.integer(nthreads))
  nthreads <- suppressWarnings(as.integer(nthreads))
  if (length(nthreads) != 1L || is.na(nthreads) || nthreads < 0L)
    stop(prefix, ": `nthreads` must be a single non-negative integer.", call. = FALSE)
  if (nthreads == 0L) {
    opt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt) && opt > 0L) as.integer(opt) else 0L
  }
  if (nthreads <= 0L) RcppParallel::defaultNumThreads() else nthreads
}

.da_prior <- function(prior, counts_all, lev, prefix) {
  if (is.null(prior)) {
    prior <- counts_all / sum(counts_all)
  } else {
    if (!is.numeric(prior) || anyNA(prior))
      stop(prefix, ": `prior` must be a numeric vector without missing values.", call. = FALSE)
    if (length(prior) != length(lev))
      stop(sprintf("%s: `prior` has length %d; it needs one entry per level of `y` (%d).",
                   prefix, length(prior), length(lev)), call. = FALSE)
    if (any(prior < 0) || round(sum(prior), 5) != 1)
      stop(prefix, ": `prior` must be non-negative and sum to 1.", call. = FALSE)
    prior <- as.numeric(prior)
  }
  names(prior) <- lev
  prior
}

# Data frame to numeric matrix, as plda(): factor and character columns are
# expanded to indicator columns of model.matrix(~ ., x) without the intercept
# by default, or encoded by rr_encode_factors() for the other encodings.
.da_encode <- function(x, encoding, encoding_spec, prefix) {
  is_cat <- vapply(x, function(z) is.factor(z) || is.character(z), logical(1L))
  if (!any(is_cat)) {
    nm <- names(x)
    xm <- .da_bind(unclass(x), nm, nrow(x))
    if (is.null(xm)) {
      xm <- .rr_num_matrix(x, prefix)
      colnames(xm) <- nm
    }
    return(list(x = xm, factor_info = NULL, encoding_info = NULL))
  }
  if (identical(encoding, "onehot") && is.null(encoding_spec)) {
    for (j in which(is_cat))
      if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
    xlevels <- lapply(x[is_cat], levels)
    ordered <- vapply(x[is_cat], is.ordered, logical(1L))
    mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
    xmm <- .rr_model_matrix(stats::terms(mf), mf)
    xmm <- xmm[, colnames(xmm) != "(Intercept)", drop = FALSE]
    attr(xmm, "assign") <- NULL
    attr(xmm, "contrasts") <- NULL
    return(list(x = xmm, encoding_info = NULL,
                factor_info = list(xlevels = xlevels, ordered = ordered,
                                   orig_names = names(x),
                                   expanded_names = colnames(xmm))))
  }
  enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec, prefix = prefix)
  list(x = enc$x, factor_info = NULL, encoding_info = enc$encoding_info)
}

.da_formula <- function(formula, data, fitter, ...) {
  if (is.null(data)) data <- environment(formula)
  fast <- .da_plain_frame(formula, data)
  if (!is.null(fast)) {
    fit <- fitter(fast$x, fast$y, ...)
    fit$plain_terms <- TRUE
    fit$terms <- fast$terms
    fit$xlevels <- structure(list(), names = character(0))
    return(fit)
  }
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  trms <- attr(mf, "terms")
  y <- stats::model.response(mf)
  # Missing factor values are filled here, before the indicator columns exist.
  act <- list(...)$na.action
  act <- if (is.null(act)) "impute" else match.arg(act, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "lda")
  mf <- nf$df
  x <- .da_plain_columns(trms, mf)
  plain <- !is.null(x)
  if (!plain) x <- .da_model_matrix(trms, mf)
  if (nf$force) attr(x, "rr_na_force") <- TRUE
  fit <- fitter(x, y, ...)
  fit$na.modes <- nf$modes
  fit$plain_terms <- plain
  fit$terms <- trms
  fit$xlevels <- stats::.getXlevels(trms, mf)
  fit
}

# Model matrix without the intercept column.
.da_model_matrix <- function(trms, mf) {
  x <- .rr_model_matrix(trms, mf)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  attr(x, "assign") <- NULL
  attr(x, "contrasts") <- NULL
  x
}

# A double matrix with column names `nm` from a non-empty list of plain
# numeric columns of length n (double or integer vectors without class or
# dim); NULL when the list is empty or a column is not plain.
.da_bind <- function(cols, nm, n) da_bind_cpp(cols, as.integer(n), nm)

# When every term of `trms` is a single plain numeric column of `data` (a
# model frame, or new data), the model matrix without intercept is just those
# columns: bind them directly, skipping model.frame() / model.matrix(). NULL
# when any term is anything else, so the caller falls back to the model matrix.
.da_plain_columns <- function(trms, data) {
  labs <- attr(trms, "term.labels")
  if (!length(labs) || !is.null(attr(trms, "offset")) || any(attr(trms, "order") != 1L) ||
      !all(labs %in% names(data)))
    return(NULL)
  .da_bind(unclass(data)[labs], labs, length(.subset2(data, labs[1L])))
}

# The model frame of a formula whose response is a factor column of the data
# frame `data` and whose other variables are plain numeric columns of it, built
# without model.frame(): the response, the predictor matrix and the terms with
# the "predvars" and "dataClasses" attributes model.frame() would attach. NULL
# for anything else (the caller then uses model.frame()).
.da_plain_frame <- function(formula, data) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) return(NULL)
  trms <- stats::terms(formula, data = data)
  vars <- as.list(attr(trms, "variables"))[-1L]
  labs <- attr(trms, "term.labels")
  if (attr(trms, "response") != 1L || !length(labs) || !is.null(attr(trms, "offset")) ||
      any(attr(trms, "order") != 1L) || !all(vapply(vars, is.name, logical(1L))))
    return(NULL)
  vn <- vapply(vars, as.character, character(1L))
  if (!all(vn %in% names(data)) || !all(labs %in% vn[-1L])) return(NULL)
  cols <- unclass(data)[vn]
  y <- cols[[1L]]
  ycl <- class(y)
  if (!(identical(ycl, "factor") || identical(ycl, c("ordered", "factor")))) return(NULL)
  n <- length(y)
  x <- .da_bind(cols[-1L], vn[-1L], n)
  if (is.null(x)) return(NULL)
  if (!identical(labs, vn[-1L])) x <- .da_bind(cols[labs], labs, n)
  attr(trms, "predvars") <- attr(trms, "variables")
  attr(trms, "dataClasses") <- c(if (length(ycl) == 2L) "ordered" else "factor",
                                 rep("numeric", length(vn) - 1L))
  names(attr(trms, "dataClasses")) <- vn
  list(x = x, y = y, terms = trms)
}

# newdata to the fit's numeric predictor matrix, then the stored NA rule.
.da_newdata <- function(object, newdata, p, prefix) {
  if (missing(newdata) || is.null(newdata))
    stop(prefix, ": `newdata` is required.", call. = FALSE)
  if (!is.null(object$terms)) {
    newdata <- as.data.frame(newdata)
    # Only a fit whose terms were plain numeric columns may bind them directly
    # (the term labels are the same with or without the response).
    x <- if (isTRUE(object$plain_terms)) .da_plain_columns(object$terms, newdata)
    if (is.null(x)) {
      trms <- stats::delete.response(object$terms)
      mf <- stats::model.frame(trms, newdata, xlev = object$xlevels,
                               na.action = stats::na.pass)
      mf <- .rr_na_fill_cat_new(.rr_match_classes(mf, trms), object$na.modes)$df
      cl <- attr(trms, "dataClasses")
      if (!is.null(cl)) stats::.checkMFClasses(cl, mf)
      x <- .da_model_matrix(trms, mf)
    }
  } else if (is.data.frame(newdata) && !is.null(object$encoding_info)) {
    x <- .rr_encode_apply_na(newdata, object, prefix = prefix)
  } else if (is.data.frame(newdata) && !is.null(object$factor_info)) {
    fi <- object$factor_info
    miss <- setdiff(fi$orig_names, names(newdata))
    if (length(miss))
      stop(prefix, ": `newdata` is missing column(s): ", paste(miss, collapse = ", "), ".",
           call. = FALSE)
    nd <- .rr_na_fill_cat_new(newdata[, fi$orig_names, drop = FALSE], object$na.modes)$df
    for (jn in names(fi$xlevels)) {
      tr_lev <- fi$xlevels[[jn]]
      col_chr <- as.character(nd[[jn]])
      if (any(!is.na(col_chr) & !(col_chr %in% tr_lev)))
        stop(prefix, ": `newdata` column ", jn, " has factor level(s) not seen in training.",
             call. = FALSE)
      nd[[jn]] <- factor(col_chr, levels = tr_lev, ordered = fi$ordered[[jn]])
    }
    mf <- stats::model.frame(~ ., data = nd, na.action = stats::na.pass)
    x <- .rr_model_matrix(stats::terms(mf), mf)
    x <- x[, fi$expanded_names, drop = FALSE]
  } else {
    x <- newdata
    if (is.null(dim(x))) x <- matrix(x, nrow = 1L)
    x <- .rr_by_name(x, names(object$xbar) %||% colnames(object$means), prefix)
    if (is.data.frame(x))
      x <- .da_bind(unclass(x), names(x), nrow(x)) %||% .rr_num_matrix(x, prefix, "newdata")
    x <- as.matrix(x)
  }
  if (!is.numeric(x))
    stop(prefix, ": `newdata` must be numeric.", call. = FALSE)
  if (ncol(x) != p)
    stop(sprintf("%s: `newdata` has %d column(s); the fit expects %d.", prefix, ncol(x), p),
         call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  mask <- NULL
  if (anyNA(x)) {
    imp <- .rr_na_impute_newdata(x, object$na.medians, prefix = prefix)
    x <- imp$x
    mask <- imp$na_rows_mask
  }
  list(x = x, mask = mask)
}

.da_finish <- function(post, nd, object, type) {
  if (!is.null(nd$mask) && any(nd$mask)) post[nd$mask, ] <- NA_real_
  if (type == "class") {
    k <- max.col(post, ties.method = "first")
    return(factor(object$classes[k], levels = object$lev))
  }
  colnames(post) <- object$classes
  post
}

.da_status <- function(eng, prefix) {
  if (eng$status == 1L)
    stop(prefix, ": x contains NaN or +/-Inf values; aborting fit.",
         " (NA is handled via `na.action`; NaN / Inf are not.)", call. = FALSE)
}

.da_colnames <- function(x, idx) {
  nm <- colnames(x)
  if (is.null(nm)) as.character(idx) else nm[idx]
}

.da_print_head <- function(x) {
  cat("  Rows: ", x$N, ", predictors: ", ncol(x$means), ", classes: ",
      length(x$classes), "\n", sep = "")
  cat("  Prior: ", paste(sprintf("%s %.4g", names(x$prior), x$prior), collapse = ", "),
      "\n", sep = "")
}

.da_print_tables <- function(x) {
  cat("  Rows:", x$N, "\n\nClass counts:\n")
  print(x$counts)
  cat("\nPrior:\n")
  print(x$prior, digits = 4)
  cat("\nClass means:\n")
  print(x$means, digits = 4)
}
