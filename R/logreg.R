# logreg -- binary logistic regression fitter
#
# File layout:
#   1. logreg()           -- S3 generic
#   2. logreg.formula()   -- formula -> matrix dispatch (mirrors ols.formula)
#   3. logreg.default()   -- main entry; validation, C++ IRLS engine call,
#                            optional bagging.
#
# Conventions:
#   - The C++ engine is reached via two Rcpp exports: logreg_fit_cpp and
#     logreg_vcov_cpp (see src/logistic.cpp).
#   - An intercept column is included by default (formula path via
#     model.matrix; default path prepends a column of ones).
#   - The fit minimises the binomial deviance by iteratively reweighted
#     least squares (Fisher scoring). Non-convergence and separation are
#     reported with a warning rather than an error; separation is tested at
#     the returned point and stored in `$separation`.
#   - Determinism contract: bagging uses a serial bootstrap loop, so fits
#     are byte-identical across thread counts. Any change that breaks this
#     invariant is a bug.

# ============================================================================
#  S3 generic + formula method
# ============================================================================

#' Binary logistic regression
#'
#' Fits a binary logistic regression model by iteratively reweighted least
#' squares (Fisher scoring). The IRLS step is a weighted economy-QR solve
#' in C++ (Armadillo/LAPACK), mirroring the [ols()] engine. The response
#' must be binary; it may be supplied as a 0/1 numeric vector, a logical
#' vector, or a two-level factor.
#'
#' A factor level with no training row (declared but unused, or absent after
#' `subset`) gets no coefficient; `predict()` puts a new row carrying it at the
#' reference level and warns once, naming the column and the level.
#'
#' Two interfaces are provided. The formula method takes a model formula
#' and a data frame. The default method takes a numeric predictor matrix
#' `x` and a binary response `y`.
#'
#' Optional bagging (`n.boot > 0`) refits the model on bootstrap-weight
#' resamples; `predict()` then returns the bag-mean probability. Bagging
#' is a serial loop and is byte-identical across thread counts.
#'
#' When the IRLS iteration fails to converge within `maxit` steps the fit is
#' returned with `converged = FALSE` and a warning is emitted.
#'
#' @section Separation:
#' When a combination of the predictors splits the two classes (complete
#' separation), or splits them apart from rows that lie exactly on the
#' boundary (quasi-complete separation), no maximum-likelihood estimate
#' exists: the deviance keeps falling as the coefficients grow. The iteration
#' still stops, because the deviance changes less and less, and may report
#' `converged = TRUE`; the coefficients and standard errors it returns are
#' large numbers that depend on `maxit` and `tol`, not estimates. `logreg()`
#' tests the point it returns, stores the result in `$separation` and gives
#' one warning when it is not `"none"`:
#' - `"complete"`: the returned coefficients put every training row on the
#'   side of its own class. This proves that no estimate exists, so it cannot
#'   be reported for data that have one.
#' - `"quasi"`: the next scoring step would still change the linear predictor
#'   of some row by 0.5 or more towards its own class, and would move no row
#'   towards the wrong class by more than a millionth of that. This is a
#'   numerical test with a tolerance, not a proof; at an estimate the step is
#'   zero, so a fit that has converged to one is not flagged.
#'
#' The returned numbers are the same as without the test, and `converged`
#' keeps its meaning (the stopping rule was met), as in [stats::glm()]. (The
#' warning of `glm()`, "fitted probabilities numerically 0 or 1 occurred", is
#' a looser sign of the same thing: it is also given for data with strong
#' signal that have an estimate.)
#' Remedies are to drop or merge the separating predictor or level, or a
#' penalised fit ([enet()] with `family = "binomial"`). The bootstrap
#' replicates of `n.boot` are not tested one by one; a resample can be
#' separated when the full data are not.
#'
#' @param x A numeric matrix or data frame of predictors, or a model
#'   formula when calling the formula method.
#' @param y A binary response of length `nrow(x)`: a 0/1 numeric vector, a
#'   logical vector, or a factor with exactly two levels (the second
#'   level is treated as the "success" class).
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
#' @param encoding Categorical-encoding strategy for factor / character
#'   columns of a data-frame `x` (default-method only): `"onehot"`
#'   (default, current behavior), `"means"`, `"integer"`, or `"auto"`.
#'   Ignored for numeric-matrix and formula input.
#' @param encoding_spec Optional pre-built encoding recipe passed to the
#'   encoder; `NULL` (default) builds one from the data.
#' @param weights Optional non-negative numeric vector of length
#'   `nrow(x)` of prior weights for weighted logistic regression. Default
#'   `NULL` (unweighted). Negative, `NA`, `NaN`, or `Inf` weights are
#'   rejected; zero weights are rejected (drop the row instead).
#' @param intercept Logical; include an intercept term. Default `TRUE`.
#'   Honoured by the default method; the formula method follows the
#'   formula's own intercept specification.
#' @param n.boot Number of bootstrap replicate fits for bagging.
#'   Default `0` (no bagging). When `> 0`, `predict()` averages the
#'   fitted probabilities over the replicates plus the central fit.
#' @param nthreads Number of threads for the fit. `0` (the default) uses
#'   `getOption("roadrunner.nthreads")` when that is set and every available
#'   thread otherwise; `1` = serial. Threads are used when there are enough
#'   rows to gain from them, and the result is identical for every value.
#' @param seed Optional integer seed for the bagging bootstrap draws.
#'   Pass an integer for reproducible bagging; `NULL` (default) uses the
#'   current RNG state. The user's RNG stream is restored on exit when a
#'   seed is supplied.
#' @param maxit Maximum number of IRLS iterations. Default `25`.
#' @param tol Convergence tolerance on the relative change in deviance
#'   between IRLS iterations. Default `1e-8`.
#' @param singular.ok Logical, as in [stats::lm()]. `FALSE` (default): a
#'   rank-deficient design is an error. `TRUE`: the model is fitted on a
#'   maximal set of linearly independent columns chosen by a pivoted QR of the
#'   prior-weighted design (LINPACK, tolerance `1e-7`; a column that is a
#'   combination of earlier columns is the one dropped); the dropped columns
#'   get `NA` coefficients, `predict()` uses the fitted columns only, and the
#'   fit gains `$aliased` (a named logical over all columns) and `$dropped`.
#'   `$X`, `$XtWXinv`, `$vcov` and `$hatvalues` then refer to the fitted
#'   columns, `$p` to all columns, and `$rank`, `$df.residual` and `$aic` to
#'   the rank. A full-rank design gives the same fit either way.
#' @param ... Currently ignored.
#' @return An object of class `"logreg"`: a list with the fitted
#'   `coefficients`, `fitted.values` (probabilities), `linear.predictors`,
#'   deviance and working `residuals`, `deviance`, `null.deviance`, `aic`,
#'   `df.residual`, `df.null`, the classical variance-covariance matrix
#'   `vcov`, the IRLS `iter` count and `converged` flag, `separation`
#'   (`"none"`, `"complete"` or `"quasi"`, see the section on separation), the
#'   numerical `rank`, `hatvalues`, `(X'WX)^-1` as `XtWXinv`, the design matrix `X`
#'   and the (numeric 0/1) response `y`, echoed `weights`, the `call`,
#'   (when requested) a `$boot` field, and `$aliased` (all `FALSE` unless
#'   `singular.ok = TRUE` dropped columns). `working.weights` are the weights
#'   of the last scoring step taken, one step before the final probabilities
#'   (as in [stats::glm()]); `hatvalues` and `vcov` use the final ones.
#' @references
#' McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models*,
#' 2nd ed. Chapman and Hall.
#'
#' MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties.
#' *Journal of Econometrics* 29(3):305-325.
#' @examples
#' df <- data.frame(y = as.integer(mtcars$am), mtcars[c("wt", "hp")])
#' fit <- logreg(y ~ wt + hp, data = df)
#' print(fit)
#' predict(fit, df[1:3, ], type = "response")
#' @export
logreg <- function(x, ...) UseMethod("logreg")

#' @rdname logreg
#' @export
logreg.formula <- function(x, data = NULL, subset = NULL,
                           na.action = c("impute", "omit"), weights = NULL,
                           ..., y = NULL) {
  na.action <- match.arg(na.action)
  formula <- x
  if (is.null(data)) data <- environment(formula)
  cl <- match.call()

  # Reject offset() terms: logreg has no offset concept; silently
  # absorbing one into the linear predictor would be wrong.
  pre_tt <- stats::terms(formula, data = data)
  if (length(attr(pre_tt, "offset"))) {
    stop("logreg: offset() terms are not supported in the formula. ",
         "Subtract the offset from the linear predictor before calling ",
         "logreg() if needed.", call. = FALSE)
  }

  # Build the model frame. We pass weights through model.frame so the
  # lm()-style match.call() trick resolves `subset` and `weights` against
  # the caller's environment. We force `na.action = na.pass` so model.frame
  # does not drop NA rows; X-missingness is then handled by logreg.default
  # per its own `na.action` (median-impute or omit). A missing response
  # still hard-stops in logreg.default, which is correct.
  mfcall <- match.call(expand.dots = FALSE)
  mfcall$y <- NULL
  mfcall[[1L]] <- quote(stats::model.frame)
  names(mfcall)[names(mfcall) == "x"] <- "formula"
  mfcall$`...` <- NULL
  mfcall$na.action <- quote(stats::na.pass)
  mf <- eval(mfcall, parent.frame())
  yv <- stats::model.response(mf)
  if (is.null(yv))
    stop("logreg: response variable is missing from formula/data.")
  w <- stats::model.weights(mf)
  # Missing factor values are filled here, before the indicator columns exist.
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = na.action, prefix = "logreg")
  mf <- nf$df
  mm <- .rr_model_matrix(attr(mf, "terms"), mf)
  mm <- .rr_drop_empty_level_cols(mm, mf, attr(mf, "terms"))
  if (nf$force) attr(mm, "rr_na_force") <- TRUE

  out <- logreg.default(x = mm, y = yv, weights = w,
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

#' @rdname logreg
#' @export
logreg.default <- function(x, y, weights = NULL, intercept = TRUE,
                           n.boot = 0L, seed = NULL,
                           maxit = 25L, tol = 1e-8,
                           na.action = c("impute", "omit"),
                           encoding = c("onehot", "means", "integer", "auto"),
                           encoding_spec = NULL, nthreads = 0L,
                           singular.ok = FALSE, ...) {
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  cl <- match.call()
  if (!is.logical(singular.ok) || length(singular.ok) != 1L || is.na(singular.ok))
    stop("logreg: singular.ok must be TRUE or FALSE.", call. = FALSE)
  na.action <- match.arg(na.action)
  encoding <- match.arg(encoding)
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "logreg")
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
  if (is.data.frame(x)) {
    if (identical(encoding, "onehot") && is.null(encoding_spec)) {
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
        x <- .rr_num_matrix(x, "logreg")
        colnames(x) <- nm
      }
    } else {
      # Alternative categorical encoders (means / integer / auto, or an
      # explicit recipe). Converge to the same numeric-matrix path below; the
      # encoder returns a de-intercepted numeric design and a replay recipe.
      enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec,
                               prefix = "logreg")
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
    }
  }
  if (!is.matrix(x) || !is.numeric(x))
    stop("logreg: x must be a numeric matrix or data frame.")
  if (length(y) != nrow(x))
    stop("logreg: length(y) (", length(y), ") must equal nrow(x) (",
         nrow(x), ").")
  storage.mode(x) <- "double"

  # ---- Binary response coercion -------------------------------------------
  # Accept a 0/1 numeric vector, a logical vector, or a two-level factor.
  # The non-NA values must reduce to exactly two distinct classes; the
  # response is stored as numeric 0/1 with the "second" class as 1.
  y_levels <- NULL
  if (is.factor(y)) {
    lv <- levels(y)
    if (length(lv) != 2L)
      stop("logreg: a factor response must have exactly two levels; got ",
           length(lv), ".")
    y_levels <- lv
    y <- as.numeric(y) - 1
  } else if (is.logical(y)) {
    y_levels <- c("FALSE", "TRUE")
    y <- as.numeric(y)
  } else if (is.numeric(y)) {
    uy <- sort(unique(y[!is.na(y)]))
    if (length(uy) > 2L || (length(uy) == 2L && !all(uy == c(0, 1))) ||
        (length(uy) == 1L && !uy %in% c(0, 1)))
      stop("logreg: a numeric response must be coded 0/1; observed ",
           "value(s): ", paste(utils::head(uy, 5L), collapse = ", "),
           if (length(uy) > 5L) ", ..." else "", ".")
    y <- as.numeric(y)
  } else {
    stop("logreg: y must be a 0/1 numeric vector, a logical vector, or a ",
         "two-level factor.")
  }

  # ---- Observation weights (validation) -----------------------------------
  if (!is.null(weights)) {
    if (!is.numeric(weights))
      stop("logreg: weights must be numeric.")
    if (length(weights) != length(y))
      stop("logreg: length(weights) (", length(weights),
           ") must equal length(y) (", length(y), ").")
    if (any(is.na(weights)) || any(!is.finite(weights[!is.na(weights)])))
      stop("logreg: weights contain NA / NaN / Inf; all weights must be ",
           "finite.")
  }

  # ---- Missing-value handling (default method) ----------------------------
  # X-missingness is governed by `na.action` ("impute" = per-column median,
  # "omit" = drop incomplete rows) via the shared helper. y is NEVER
  # imputed: a missing response hard-stops up front (the message must read
  # "y contains" so callers can detect it). NA weights also hard-error
  # (validated above); they are not row-dropped.
  if (anyNA(y))
    stop("logreg: y contains NA values; aborting fit.", call. = FALSE)
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  na_res <- .rr_na_action_x(x, y = y, weights = weights,
                            na.action = na.action, prefix = "logreg",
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

  # Re-check the response is genuinely binary after NA removal: a column
  # that collapses to a single class carries no logistic information.
  uy <- unique(y)
  if (length(uy) < 2L)
    stop("logreg: response has only one class after dropping missing ",
         "values; logistic regression needs both classes present.")

  # Reject non-positive weights now that NA rows are gone. Zero weights
  # would bias the residual df, so we require strictly positive weights.
  if (!is.null(weights) && any(weights <= 0))
    stop("logreg: weights must be strictly positive. To omit a row, drop",
         " it from x/y; weights = 0 is not a substitute.")

  n <- nrow(x)
  if (n < 1L) stop("logreg: no observations left to fit.")

  # ---- Intercept ----------------------------------------------------------
  # The default method prepends an intercept column when intercept = TRUE.
  # The formula method passes intercept = FALSE because model.matrix has
  # already produced the intercept column (or omitted it per the formula).
  if (isTRUE(intercept)) {
    cn <- colnames(x)
    if (is.null(cn)) cn <- paste0("V", seq_len(ncol(x)))
    x <- cbind(`(Intercept)` = 1, x)
    colnames(x) <- c("(Intercept)", cn)
  } else if (is.null(colnames(x))) {
    colnames(x) <- paste0("V", seq_len(ncol(x)))
  }
  p <- ncol(x)
  if (p < 1L) stop("logreg: x must have at least one column.")
  if (n <= p && !singular.ok)
    stop("logreg: need more observations than columns (n = ", n,
         ", p = ", p, ").")
  has_int <- isTRUE(intercept) || "(Intercept)" %in% colnames(x)

  # ---- IRLS controls ------------------------------------------------------
  maxit <- as.integer(maxit)
  if (is.na(maxit) || maxit < 1L)
    stop("logreg: maxit must be a positive integer.")
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol <= 0)
    stop("logreg: tol must be a single positive number.")

  # ---- Weight vector for the engine ---------------------------------------
  # The engine expects an explicit prior-weight vector; unweighted passes
  # ones.
  w_vec <- if (is.null(weights)) rep(1, n) else as.numeric(weights)

  # ---- C++ IRLS fit -------------------------------------------------------
  # BUG-020 (v0.0.0.9055): pass has_intercept so the null-deviance
  # baseline uses mu0 = 0.5 for no-intercept formulas (y ~ 0 + x), where
  # the canonical null model is eta = 0 -> mu = 0.5. Without this, the
  # engine always used the weighted mean of y and disagreed with
  # stats::glm() while df.null was already adjusted on the R side.
  nthreads <- .rr_threads(nthreads, "logreg")
  if (singular.ok) {
    # Fit on a maximal independent set of columns chosen by a pivoted QR; a
    # full-rank design goes through the engine unchanged.
    sf <- .rr_singular_fit(x, sqrt(w_vec), "logreg", function(xk)
      logreg_fit_cpp(xk, y, w_vec, maxit, tol, has_int, nthreads))
    eng <- sf$eng
    kept <- sf$kept
    x_all <- x
    x <- x[, kept, drop = FALSE]
  } else {
    eng <- logreg_fit_cpp(x, y, w_vec, maxit, tol, has_int, nthreads)
    kept <- seq_len(p)
    x_all <- x
  }
  rk <- length(kept)
  aliased <- stats::setNames(!(seq_len(p) %in% kept), colnames(x_all))
  coef <- rep(NA_real_, p)
  coef[kept] <- as.numeric(eng$coefficients)
  names(coef) <- colnames(x_all)

  # ---- Separation ---------------------------------------------------------
  # The engine tests the point it returns (logreg_separation in
  # src/logistic.cpp; the rules are those of
  # dev/lean/core/RR/Logreg/Separation.lean). One warning per fit: under
  # separation it names the kind, and says so when the iteration limit was
  # reached as well. `converged` keeps its meaning (the stopping rule was
  # met), as in glm().
  separation <- c("none", "complete", "quasi")[eng$separation + 1L]
  not_conv <- if (!isTRUE(eng$converged))
    paste0("IRLS did not converge in ", maxit, " iteration(s). ") else ""
  if (separation == "complete") {
    warning("logreg: ", not_conv, "complete separation: the returned ",
            "coefficients put every row on the side of its own class, so no ",
            "maximum-likelihood estimate exists. The coefficients and standard ",
            "errors are not estimates; they grow with maxit.", call. = FALSE)
  } else if (separation == "quasi") {
    warning("logreg: ", not_conv, "quasi-complete separation suspected: the ",
            "next scoring step still moves the linear predictor by 0.5 or more ",
            "and moves no row towards the wrong class, so the coefficients are ",
            "diverging and no maximum-likelihood estimate exists. The ",
            "coefficients and standard errors are not estimates; they grow ",
            "with maxit.", call. = FALSE)
  } else if (!isTRUE(eng$converged)) {
    warning("logreg: IRLS did not converge in ", maxit, " iteration(s). ",
            "This often indicates (quasi-)perfect separation; ",
            "coefficient estimates may be unreliable.", call. = FALSE)
  }

  # ---- Residuals ----------------------------------------------------------
  # Deviance residuals: sign(y - mu) * sqrt(unit deviance). Working
  # residuals: (y - mu) / (mu (1 - mu)), the IRLS working response minus
  # the linear predictor.
  mu <- as.numeric(eng$fitted)
  eta <- as.numeric(eng$eta)
  # Unit deviances, 2 w (y log(y / mu) + (1 - y) log((1 - y) / (1 - mu))), with
  # the convention 0 log 0 = 0.
  term <- numeric(n)
  pos <- y > 0
  term[pos] <- y[pos] * log(y[pos] / mu[pos])
  neg <- y < 1
  term[neg] <- term[neg] + (1 - y[neg]) * log((1 - y[neg]) / (1 - mu[neg]))
  dev_unit <- 2 * w_vec * term
  dev_resid <- sign(y - mu) * sqrt(pmax(dev_unit, 0))
  work_resid <- (y - mu) / (mu * (1 - mu))

  # AIC for the binomial model: deviance + 2 * (number of parameters).
  # With binary y the saturated log-likelihood is 0, so the model
  # log-likelihood is -deviance / 2 and aic = deviance + 2 p.
  aic <- eng$deviance + 2 * rk

  out <- list(
    coefficients      = coef,
    fitted.values     = mu,
    linear.predictors = eta,
    residuals         = dev_resid,
    working.residuals = work_resid,
    working.weights   = as.numeric(eng$working),
    deviance          = eng$deviance,
    null.deviance     = eng$`null.deviance`,
    aic               = aic,
    df.residual       = n - rk,
    df.null           = n - as.integer(has_int),
    rank              = rk,
    iter              = eng$iter,
    converged         = isTRUE(eng$converged),
    separation        = separation,
    hatvalues         = as.numeric(eng$hatdiag),
    XtWXinv           = eng$XtWXinv,
    vcov              = eng$XtWXinv,
    X                 = x,
    y                 = y,
    weights           = weights,
    y.levels          = y_levels,
    intercept         = has_int,
    n                 = n,
    p                 = p,
    maxit             = maxit,
    tol               = tol,
    call              = cl,
    factor_info       = factor_info,
    encoding_info     = encoding_info,
    na.medians        = na_medians,
    na.modes          = na_modes,
    na.action         = na.action,
    aliased           = aliased,
    singular.ok       = singular.ok
  )
  if (any(aliased)) out$dropped <- names(aliased)[aliased]
  dimnames(out$vcov) <- list(colnames(x), colnames(x))
  dimnames(out$XtWXinv) <- list(colnames(x), colnames(x))

  # ---- Bagging ------------------------------------------------------------
  # Bootstrap-weight resamples: each replicate draws row multiplicities
  # ~ Multinomial(n, 1/n), multiplies them into the prior weights, and
  # refits. Serial loop -> trivially deterministic across thread counts.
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
    # collapses to a single class or a rank-deficient design is left NA.
    blk <- max(1L, min(n_boot, as.integer(2^24 %/% n)))
    done <- 0L
    while (done < n_boot) {
      nb <- min(blk, n_boot - done)
      idx <- sample.int(n, n * nb, replace = TRUE)
      boot_coef[kept, done + seq_len(nb)] <-
        logreg_boot_cpp(x, y, w_vec, idx, nb, maxit, tol, has_int, nthreads)
      done <- done + nb
    }
    rownames(boot_coef) <- colnames(x_all)
    out$boot <- list(coefficients = boot_coef, n.boot = n_boot)
  }

  out$empty.levels <- empty_levels
  class(out) <- "logreg"
  out
}
