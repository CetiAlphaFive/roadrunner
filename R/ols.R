# ols -- ordinary / weighted least squares fitter
#
# File layout:
#   1. ols()           -- S3 generic
#   2. ols.formula()   -- formula -> matrix dispatch (mirrors ares.formula)
#   3. ols.default()   -- main entry; validation, C++ engine call, bagging,
#                         optional residual-variance model.
#
# Conventions:
#   - The C++ engine is reached via two Rcpp exports: ols_fit_cpp and
#     ols_vcov_cpp (see src/ols.cpp).
#   - An intercept column is included by default (formula path via
#     model.matrix; default path prepends a column of ones).
#   - Determinism contract: bagging uses a serial bootstrap loop, so fits
#     are byte-identical across thread counts. Any change that breaks this
#     invariant is a bug.

# ============================================================================
#  S3 generic + formula method
# ============================================================================

#' Ordinary and weighted least squares
#'
#' Fits a linear regression model by ordinary least squares, or by
#' weighted least squares when `weights` are supplied. For a
#' well-conditioned design the solver forms the normal equations in C++
#' and corrects their solution with one refinement step; any other design
#' is solved by a Householder QR factorisation (LAPACK). A rank-deficient
#' design matrix is rejected with a clear error by default; with
#' `singular.ok = TRUE` the aliased columns are dropped as [stats::lm()]
#' does (see `singular.ok`).
#'
#' A factor level with no training row (declared but unused, or absent after
#' `subset`) gets no coefficient; `predict()` puts a new row carrying it at the
#' reference level and warns once, naming the column and the level.
#'
#' Two interfaces are provided. The formula method takes a model formula
#' and a data frame. The default method takes a numeric predictor matrix
#' `x` and a numeric response vector `y`.
#'
#' Optional bagging (`n.boot > 0`) refits the model on bootstrap-weight
#' resamples; `predict()` then returns the bag mean. Bagging is a serial
#' loop and is byte-identical across thread counts.
#'
#' @param x A numeric matrix or data frame of predictors, or a model
#'   formula when calling the formula method.
#' @param y A numeric response vector with length `nrow(x)`.
#' @param data A data frame. Used only by the formula method.
#' @param subset Optional row-subsetting vector for the formula method
#'   (integer indices or logical), passed through to
#'   [stats::model.frame()]. Ignored by the default method.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param weights Optional non-negative numeric vector of length
#'   `nrow(x)` for weighted least squares. Default `NULL` (unweighted).
#'   Negative, `NA`, `NaN`, or `Inf` weights are rejected; zero weights
#'   are rejected (drop the row instead).
#' @param intercept Logical; include an intercept term. Default `TRUE`.
#'   Honoured by the default method; the formula method follows the
#'   formula's own intercept specification.
#' @param n.boot Number of bootstrap replicate fits for bagging.
#'   Default `0` (no bagging). When `> 0`, `predict()` averages over the
#'   replicates plus the central fit and (with `se.fit = TRUE`) returns a
#'   per-prediction bag standard deviation.
#' @param nthreads Number of threads for the fit. `0` (the default) uses
#'   `getOption("roadrunner.nthreads")` when that is set and every available
#'   thread otherwise; `1` = serial. Threads are used when there are enough
#'   rows to gain from them, and the result is identical for every value.
#' @param seed Optional integer seed for the bagging bootstrap draws.
#'   Pass an integer for reproducible bagging; `NULL` (default) uses the
#'   current RNG state. The user's RNG stream is restored on exit when a
#'   seed is supplied.
#' @param varmod Residual variance model used by `predict()` for
#'   prediction intervals.
#'   - `"none"` (default): the closed-form prediction interval uses the
#'     fitted residual standard error directly.
#'   - `"const"`: stores a single residual SD.
#'   - `"lm"`: fits a small linear model of `|resid|` on the fitted
#'     values to allow simple yhat-dependent heteroscedasticity. Shares
#'     the `ares()` variance-model helper.
#' @param encoding Factor-encoding scheme for data-frame `x` in the
#'   default method: `"onehot"` (default; treatment-contrast indicators,
#'   byte-identical to prior behaviour), `"means"`, `"integer"`, or
#'   `"auto"`. Ignored for numeric-matrix `x` and the formula interface.
#' @param encoding_spec Optional pre-built encoding recipe (from a prior
#'   fit) applied in place of inferring one from `x`. Default `NULL`.
#' @param singular.ok Logical, as in [stats::lm()]. `FALSE` (default): a
#'   rank-deficient design is an error. `TRUE`: the model is fitted on a
#'   maximal set of linearly independent columns chosen by a pivoted QR
#'   (LINPACK, tolerance `1e-7`, so a column that is a combination of earlier
#'   columns is the one dropped and the intercept is never dropped before later
#'   columns); the dropped columns get `NA` coefficients, `predict()` uses the
#'   fitted columns only, and the fit gains `$aliased` (a named logical over all
#'   columns) and `$dropped`. `$X`, `$XtXinv`, `$vcov` and `$hatvalues` then
#'   refer to the fitted columns, `$p` to all columns, and `$rank` and
#'   `$df.residual` to the rank. A full-rank design gives the same fit either
#'   way.
#' @param ... Currently ignored.
#' @return An object of class `"ols"`: a list with the fitted
#'   `coefficients`, `fitted.values`, `residuals`, `sigma2` and `sigma`,
#'   `df.residual`, the classical variance-covariance matrix `vcov`, the
#'   numerical `rank`, `hatvalues`, `(X'WX)^-1` as `XtXinv`, the design
#'   matrix `X` and response `y`, echoed `weights`, the `call`, and
#'   (when requested) `$varmod` and `$boot` fields, and `$aliased` (all
#'   `FALSE` unless `singular.ok = TRUE` dropped columns).
#' @references
#' MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties.
#' *Journal of Econometrics* 29(3):305-325.
#' @examples
#' fit <- ols(mpg ~ wt + hp, data = mtcars)
#' print(fit)
#' predict(fit, mtcars[1:3, ])
#' @export
ols <- function(x, ...) UseMethod("ols")

#' @rdname ols
#' @export
ols.formula <- function(x, data = NULL, subset = NULL,
                        na.action = c("impute", "omit"), weights = NULL, ...,
                        y = NULL) {
  na.action <- match.arg(na.action)
  formula <- x
  if (is.null(data)) data <- environment(formula)
  cl <- match.call()

  # Reject offset() terms: ols has no offset concept; silently absorbing
  # one into the design would be wrong.
  pre_tt <- stats::terms(formula, data = data)
  if (length(attr(pre_tt, "offset"))) {
    stop("ols: offset() terms are not supported in the formula. ",
         "Subtract the offset from y before calling ols() if needed.",
         call. = FALSE)
  }

  # Build the model frame. We pass weights through model.frame so the
  # lm()-style match.call() trick resolves `subset` and `weights` against
  # the caller's environment. We force `na.action = na.pass` so model.frame
  # does not drop NA rows; X-missingness is then handled by ols.default per
  # its own `na.action` (median-impute or omit). A missing/non-finite
  # response still hard-stops in ols.default, which is correct.
  mfcall <- match.call(expand.dots = FALSE)
  mfcall$y <- NULL
  mfcall[[1L]] <- quote(stats::model.frame)
  names(mfcall)[names(mfcall) == "x"] <- "formula"
  mfcall$`...` <- NULL
  mfcall$na.action <- quote(stats::na.pass)
  mf <- eval(mfcall, parent.frame())
  yv <- .rr_model_response(mf)
  if (is.null(yv))
    stop("ols: response variable is missing from formula/data.")
  w <- stats::model.weights(mf)
  # Missing factor values are filled here, before the indicator columns exist.
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = na.action, prefix = "ols")
  mf <- nf$df
  mm <- .rr_model_matrix(attr(mf, "terms"), mf)
  mm <- .rr_drop_empty_level_cols(mm, mf, attr(mf, "terms"))
  if (nf$force) attr(mm, "rr_na_force") <- TRUE

  out <- ols.default(x = mm, y = as.numeric(yv), weights = w,
                     intercept = FALSE, na.action = na.action, ...)
  out$na.modes <- nf$modes
  out$call <- cl
  tt <- attr(mf, "terms")   # with "predvars": poly(), scale(), ... keep their basis
  out$terms <- tt
  out$xlevels <- if (.rr_any_cat(mf)) stats::.getXlevels(tt, mf)
  out$empty.levels <- .rr_empty_levels_mf(mf, tt)
  out
}

# ============================================================================
#  Main default method
# ============================================================================

#' @rdname ols
#' @export
ols.default <- function(x, y, weights = NULL, intercept = TRUE,
                        n.boot = 0L, seed = NULL,
                        varmod = c("none", "const", "lm"),
                        na.action = c("impute", "omit"),
                        encoding = c("onehot", "means", "integer", "auto"),
                        encoding_spec = NULL, nthreads = 0L,
                        singular.ok = FALSE, ...) {
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  cl <- match.call()
  if (!is.logical(singular.ok) || length(singular.ok) != 1L || is.na(singular.ok))
    stop("ols: singular.ok must be TRUE or FALSE.", call. = FALSE)
  varmod <- match.arg(varmod)
  na.action <- match.arg(na.action)
  encoding <- match.arg(encoding)
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "ols")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
  }

  # ---- Coerce x to a numeric matrix ---------------------------------------
  # A data frame with factor / character columns is expanded to a numeric
  # model matrix via model.matrix(~ ., x); an intercept column is then
  # dropped here so the `intercept` argument below controls it uniformly.
  factor_info <- NULL
  encoding_info <- NULL
  empty_levels <- NULL
  if (is.data.frame(x) && !(identical(encoding, "onehot") && is.null(encoding_spec))) {
    # New encoding mode (or an explicit spec): delegate to the shared
    # encoder, which returns a de-intercepted numeric design matrix and a
    # reusable recipe. This converges to the same downstream numeric-matrix
    # path (`.rr_na_action_x` + engine) the onehot default uses.
    enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec,
                             prefix = "ols")
    empty_levels <- .rr_empty_levels_df(x, names(Filter(
      function(e) identical(e$mode, "onehot"), enc$encoding_info$encoders)))
    x <- enc$x
    encoding_info <- enc$encoding_info
    factor_info <- NULL
    dm <- .rr_drop_empty_dummies(
      x, lapply(Filter(function(e) identical(e$mode, "onehot"),
                       encoding_info$encoders), `[[`, "dummy_names"),
      intercept)
    x <- dm$x
    encoding_info$expanded_names <- colnames(x)
  } else if (is.data.frame(x)) {
    is_cat <- vapply(x, \(z) is.factor(z) || is.character(z), logical(1L))
    if (any(is_cat)) {
      for (j in which(is_cat))
        if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
      xlevels <- lapply(x[is_cat], levels)
      empty_levels <- .rr_empty_levels_df(x)
      # Build with na.action = na.pass so incomplete rows SURVIVE into the
      # expanded matrix; the shared `.rr_na_action_x` helper below then
      # imputes/omits on the full numeric matrix (keeps nrow(x) == length(y)).
      mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
      xmm <- .rr_model_matrix(stats::terms(mf), mf)
      asg <- attr(xmm, "assign")
      if ("(Intercept)" %in% colnames(xmm))
        xmm <- xmm[, colnames(xmm) != "(Intercept)", drop = FALSE]
      # a factor level without a row leaves a collinear dummy column
      lab <- attr(stats::terms(mf), "term.labels")
      xmm <- .rr_drop_empty_dummies(
        xmm, lapply(which(lab %in% names(x)[is_cat]),
                    function(i) colnames(xmm)[asg[asg > 0L] == i]),
        intercept)$x
      factor_info <- list(xlevels = xlevels, orig_names = names(x),
                          is_cat = is_cat,
                          ordered = vapply(x[is_cat], is.ordered, logical(1L)),
                          expanded_names = colnames(xmm))
      x <- xmm
    } else {
      nm <- names(x)
      x <- .rr_num_matrix(x, "ols")
      colnames(x) <- nm
    }
  }
  if (!is.matrix(x) || !is.numeric(x))
    stop("ols: x must be a numeric matrix or data frame.")
  if (!is.numeric(y))
    stop("ols: y must be numeric.")
  if (length(y) != nrow(x))
    stop("ols: length(y) (", length(y), ") must equal nrow(x) (",
         nrow(x), ").")
  if (!is.double(x)) storage.mode(x) <- "double"   # copies x even when it is double
  y <- as.numeric(y)

  # ---- Observation weights (validation) -----------------------------------
  if (!is.null(weights)) {
    if (!is.numeric(weights))
      stop("ols: weights must be numeric.")
    if (length(weights) != length(y))
      stop("ols: length(weights) (", length(weights),
           ") must equal length(y) (", length(y), ").")
    if (any(is.na(weights)) || any(!is.finite(weights[!is.na(weights)])))
      stop("ols: weights contain NA / NaN / Inf; all weights must be finite.")
  }

  # ---- Missing-value handling (default method) ----------------------------
  # X-missingness is governed by `na.action` ("impute" = per-column median,
  # "omit" = drop incomplete rows) via the shared helper. y is NEVER
  # imputed: a non-finite response hard-stops up front. NA weights also
  # hard-error (validated above); they are not row-dropped.
  if (any(!is.finite(y)))
    stop("ols: y contains NA, NaN, or Inf values; aborting fit.",
         call. = FALSE)
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  na_res <- .rr_na_action_x(x, y = y, weights = weights,
                            na.action = na.action, prefix = "ols",
                            min_rows = 3L, force_medians = na_force)
  x <- na_res$x
  y <- na_res$y
  weights <- na_res$weights
  na_medians <- na_res$na.medians
  # Formula fits pass an intercept-bearing design into `.default`, so the NA
  # helper may have captured an "(Intercept)" median. Drop it so stored
  # `na.medians` is uniformly predictors-only across default and formula paths
  # (predict strips the intercept from newdata before positional imputation).
  if (!is.null(na_medians))
    na_medians <- na_medians[names(na_medians) != "(Intercept)"]

  # Reject non-positive weights now that NA rows are gone. Zero weights
  # would bias the (n - p) residual df, so we require strictly positive
  # weights and tell the user to drop the row instead.
  if (!is.null(weights) && any(weights <= 0))
    stop("ols: weights must be strictly positive. To omit a row, drop",
         " it from x/y; weights = 0 is not a substitute.")

  n <- nrow(x)
  if (n < 1L) stop("ols: no observations left to fit.")

  # ---- Intercept ----------------------------------------------------------
  # The default method prepends an intercept column when intercept = TRUE.
  # The formula method passes intercept = FALSE because model.matrix has
  # already produced the intercept column (or omitted it per the formula).
  if (isTRUE(intercept)) {
    cn <- colnames(x)
    if (is.null(cn)) cn <- paste0("V", seq_len(ncol(x)))
    rn <- rownames(x)
    x <- cbind(1, x, deparse.level = 0)
    dimnames(x) <- list(rn, c("(Intercept)", cn))
  } else if (is.null(colnames(x))) {
    colnames(x) <- paste0("V", seq_len(ncol(x)))
  }
  p <- ncol(x)
  if (p < 1L) stop("ols: x must have at least one column.")
  if (n <= p && !singular.ok)
    stop("ols: need more observations than columns (n = ", n,
         ", p = ", p, ").")

  # ---- Weight vector for the engine ---------------------------------------
  # The engine expects an explicit weight vector; OLS passes ones.
  w_vec <- if (is.null(weights)) rep(1, n) else as.numeric(weights)

  # ---- C++ fit ------------------------------------------------------------
  nthreads <- .rr_threads(nthreads, "ols")
  w_eng <- if (is.null(weights)) numeric(0) else w_vec
  if (singular.ok) {
    # Fit on a maximal independent set of columns chosen by a pivoted QR;
    # a full-rank design goes through the engine unchanged.
    sf <- .rr_singular_fit(x, if (is.null(weights)) 1 else sqrt(w_vec), "ols",
                           function(xk) ols_fit_cpp(xk, y, w_eng, nthreads))
    eng <- sf$eng
    kept <- sf$kept
    x_all <- x
    x <- x[, kept, drop = FALSE]
  } else {
    eng <- ols_fit_cpp(x, y, w_eng, nthreads)
    kept <- seq_len(p)
    x_all <- x
  }
  aliased <- stats::setNames(!(seq_len(p) %in% kept), colnames(x_all))
  coef <- rep(NA_real_, p)
  coef[kept] <- as.numeric(eng$coefficients)
  names(coef) <- colnames(x_all)

  out <- list(
    coefficients  = coef,
    fitted.values = as.numeric(eng$fitted),
    residuals     = as.numeric(eng$residuals),
    sigma2        = eng$sigma2,
    sigma         = sqrt(eng$sigma2),
    rss           = eng$rss,
    df.residual   = eng$df,
    rank          = eng$rank,
    hatvalues     = as.numeric(eng$hatdiag),
    XtXinv        = eng$XtXinv,
    vcov          = eng$sigma2 * eng$XtXinv,
    X             = x,
    y             = y,
    weights       = weights,
    intercept     = isTRUE(intercept),
    n             = n,
    p             = p,
    call          = cl,
    factor_info   = factor_info,
    encoding_info = encoding_info,
    na.medians    = na_medians,
    na.modes      = na_modes,
    na.action     = na.action,
    aliased       = aliased,
    singular.ok   = singular.ok
  )
  if (any(aliased)) out$dropped <- names(aliased)[aliased]
  dimnames(out$vcov) <- list(colnames(x), colnames(x))
  dimnames(out$XtXinv) <- list(colnames(x), colnames(x))

  # ---- Bagging ------------------------------------------------------------
  # Bootstrap-weight resamples: each replicate draws row multiplicities
  # ~ Multinomial(n, 1/n), multiplies them into the prior weights, and
  # refits. The bootstrap weight vector is renormalised so its mean is 1
  # within the replicate (consistency with the central fit's convention).
  # Serial loop -> trivially deterministic across thread counts.
  n_boot <- as.integer(n.boot)
  if (is.na(n_boot) || n_boot < 0L) n_boot <- 0L
  if (n_boot > 0L) {
    has_seed <- !is.null(seed)
    if (has_seed) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        old_seed <- get(".Random.seed", envir = globalenv(),
                        inherits = FALSE)
        on.exit(assign(".Random.seed", old_seed, envir = globalenv()),
                add = TRUE)
      } else {
        on.exit(rm(list = ".Random.seed", envir = globalenv()), add = TRUE)
      }
      set.seed(as.integer(seed))
    }
    boot_coef <- matrix(NA_real_, nrow = p, ncol = n_boot)
    # The resamples are drawn here, in order, and fitted side by side by the
    # engine, a block of replicates at a time (about 16 million indices). A
    # replicate uses the rows it drew, weighted by how often; one that
    # collapses to a rank-deficient design (e.g. a rare dummy whose only
    # positive row was not drawn) is left NA rather than aborting the fit.
    # With dropped (aliased) columns the replicates fit the kept columns and
    # the dropped rows stay NA.
    blk <- max(1L, min(n_boot, as.integer(2^24 %/% n)))
    done <- 0L
    while (done < n_boot) {
      nb <- min(blk, n_boot - done)
      idx <- sample.int(n, n * nb, replace = TRUE)
      boot_coef[kept, done + seq_len(nb)] <- ols_boot_cpp(x, y, w_vec, idx, nb, nthreads)
      done <- done + nb
    }
    rownames(boot_coef) <- colnames(x_all)
    out$boot <- list(coefficients = boot_coef, n.boot = n_boot)
  }

  # ---- Residual variance model -------------------------------------------
  # Reuse the ares() varmod helper so prediction intervals share one
  # implementation. The helper consumes $residuals, $fitted.values and
  # $coefficients, all present on `out` at this point.
  out$varmod <- NULL
  if (varmod != "none")
    out$varmod <- .ares_fit_varmod(out, varmod = varmod, weights = weights)

  out$empty.levels <- empty_levels
  class(out) <- "ols"
  out
}

# ============================================================================
#  Rank-deficient designs: singular.ok = TRUE (shared by ols and logreg)
# ============================================================================

# QR tolerances tried in turn: LINPACK's (as lm), then two looser ones used only
# if the engine's own rank test still rejects the reduced design.
.rr_qr_tols <- c(1e-7, 1e-6, 1e-5)

# Columns kept by a pivoted QR (LINPACK dqrdc2, as lm): aliased columns are
# moved to the end, so earlier columns win. Returned in original order.
.rr_qr_kept <- function(xd, tol) {
  q <- qr(xd, tol = tol)
  sort(q$pivot[seq_len(q$rank)])
}

# Fit `fit(x[, kept])`, where `kept` comes from a pivoted QR of x * sw (sw: the
# square-root weights, or 1). If the engine still reports a rank-deficient
# design, retry with a looser QR tolerance. Returns list(eng, kept).
.rr_singular_fit <- function(x, sw, prefix, fit) {
  last <- NULL
  for (tol in .rr_qr_tols) {
    kept <- .rr_qr_kept(x * sw, tol)
    if (!length(kept))
      stop(prefix, ": the design has rank 0; there is nothing to fit.", call. = FALSE)
    if (nrow(x) <= length(kept))
      stop(prefix, ": need more observations than independent columns (n = ",
           nrow(x), ", rank = ", length(kept), ").", call. = FALSE)
    res <- tryCatch(list(eng = fit(x[, kept, drop = FALSE])),
                    error = function(e) e)
    if (!inherits(res, "error")) return(list(eng = res$eng, kept = kept))
    if (!grepl("rank-deficient", conditionMessage(res), fixed = TRUE)) stop(res)
    last <- res
  }
  stop(last)
}

# Logical over the coefficients of an ols / logreg fit: TRUE for the columns
# that were fitted (all TRUE for a fit with no aliased column or from before
# `singular.ok` existed).
.rr_kept <- function(object) {
  a <- object$aliased
  if (is.null(a)) rep(TRUE, length(object$coefficients)) else !a
}

# Coefficients of the fitted (non-aliased) columns only: what multiplies the
# reduced design.
.rr_coef_kept <- function(object) {
  object$coefficients[.rr_kept(object)]
}

# Names of the full design (all columns, including aliased ones) that newdata
# must supply. For a full-rank fit these are colnames(object$X).
.rr_design_names <- function(object) {
  if (any(object$aliased)) names(object$coefficients) else colnames(object$X)
}
