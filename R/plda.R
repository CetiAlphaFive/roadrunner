# R/plda.R

#' Penalized linear discriminant analysis
#'
#' Penalized Fisher's linear discriminant (Witten & Tibshirani 2011) with L1 or
#' fused-lasso penalties, multi-class support, and built-in cross-validation.
#'
#' @param x Numeric predictor matrix or a data frame (factor / character
#'   columns are expanded to a numeric model matrix via `model.matrix(~ ., x)`,
#'   with the intercept column dropped), or a formula for the formula interface.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... Passed to methods.
#' @return An object of S3 class `"plda"`. The sign of a discriminant vector
#'   (a column of `discrim`) is fixed by its starting direction, whose entry
#'   largest in size is made positive.
#' @export
plda <- function(x, ...) UseMethod("plda")

#' @param y Factor (or coercible) class label of length `nrow(x)`.
#' @param K Number of discriminant vectors (`<= G-1`). If supplied, `K` is
#'   fixed; if `NULL` (default), `K` is chosen by cross-validation along with
#'   `lambda`. When you supply `lambda`, `NULL` means `G-1`. The class means
#'   span at most `min(ncol(x), G-1)` dimensions (fewer when predictors are
#'   constant or repeat each other); a vector asked for beyond that is zero
#'   (a zero column of `discrim`) and changes no prediction.
#' @param lambda Magnitude penalty. If you supply it, it is used as given; if `NULL`
#'   (default), it is chosen by cross-validation.
#' @param penalty `"L1"` (default) or `"fused"`.
#' @param lambda2 Fused-lasso difference penalty (used when `penalty = "fused"`).
#' @param autotune Deprecated: leave it out. `TRUE` cross-validates also when `lambda` is
#'   supplied.
#' @param nfold CV folds.
#' @param cluster Optional vector that names a cluster for each row (no missing values), for
#'   the cross-validation of `lambda` and `K`: whole clusters are dealt into the `nfold`
#'   folds, so that the rows of a cluster are never split between the fitting and the
#'   held-out part of a fold. Use it when rows of a cluster are dependent (repeated
#'   measurements, duplicated rows): with folds drawn over the rows the held-out error is
#'   then too low and too small a penalty is chosen. The folds hold equally many clusters,
#'   up to one, and are not stratified by class (it is an error when a fold holds every row
#'   of a class); with fewer clusters than `nfold` every cluster is a fold. The folds used
#'   are returned in `$cv$foldid`. Ignored when `lambda` is supplied. `NULL` (default):
#'   folds are drawn over the rows, within each class. [meep()] passes its `cluster` here.
#' @param lambda_grid Optional CV grid. The default is 12 values, evenly
#'   spaced on the log scale, from 0.02 to 2. At 2 (and for any `lambda`
#'   above it) every coefficient is zero and the largest class is predicted.
#' @param maxit MM solver maximum iterations.
#' @param tol MM solver convergence tolerance.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param encoding How factor / character columns in a data-frame `x` are
#'   converted to numeric predictors: `"onehot"` (default) reproduces the
#'   legacy `model.matrix(~ ., x)` indicator expansion exactly; `"means"`,
#'   `"integer"`, and `"auto"` defer to [rr_encode_factors()]. The recipe is
#'   stored on the fit and replayed at `predict()`. Ignored for a numeric
#'   matrix `x` or the formula interface.
#' @param encoding_spec Optional explicit encoding recipe passed to
#'   [rr_encode_factors()] as `spec`; when supplied the default `"onehot"`
#'   model-matrix path is bypassed.
#' @param nthreads Integer. Number of worker threads. `0` (the default, taken
#'   from `getOption("roadrunner.nthreads")` when set) uses
#'   `RcppParallel::defaultNumThreads()`. The predictors are standardised on
#'   the threads and, in cross-validation, the penalty values of a fold run
#'   side by side. The fit is byte-identical for every `nthreads`.
#' @rdname plda
#' @export
plda.default <- function(x, y, K = NULL, lambda = NULL,
                         penalty = c("L1", "fused"), lambda2 = NULL,
                         autotune = NULL, nfold = 5L, lambda_grid = NULL,
                         maxit = 100L, tol = 1e-6,
                         na.action = c("impute", "omit"),
                         encoding = c("onehot", "means", "integer", "auto"),
                         encoding_spec = NULL,
                         nthreads = 0L, cluster = NULL, tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE) && !is.null(cluster))
    stop("plda: with `tune`, give the clusters to rr_tune() (its `cluster` argument), ",
         "which keeps them together in its folds.", call. = FALSE)
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("plda", tune, match.call(), environment(), x, y))
  # Save and restore the global RNG state so plda() does not leave .Random.seed
  # behind when the caller had none — every Rcpp export (plda_wcsd_cpp,
  # plda_fit_cpp, plda_project_cpp) creates .Random.seed via RNGScope.
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(list = ".Random.seed", envir = globalenv()), add = TRUE)
  }
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  penalty <- match.arg(penalty)
  na.action <- match.arg(na.action)
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "plda")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
  }
  encoding <- match.arg(encoding)
  # ---- Coerce x to a numeric matrix ---------------------------------------
  # A data frame with factor / character columns is expanded to a numeric
  # model matrix via model.matrix(~ ., x). plda has no intercept concept (it
  # standardizes / centres features internally), so the intercept column is
  # dropped outright -- the remaining dummy + numeric columns become `x`.
  # factor_info is stored on the fit so predict.plda can replay the same
  # expansion; it stays NULL for an already-numeric matrix (back-compat).
  #
  # NA handling matches ols/logreg: expand FIRST (passing NA through with
  # na.action = na.pass so incomplete rows survive into the expanded matrix),
  # THEN let the shared `.rr_na_action_x` helper below impute/omit on the full
  # expanded numeric matrix. This keeps `na.medians` aligned with the expanded
  # column order so predict.plda's positional re-impute is correct.
  factor_info <- NULL
  encoding_info <- NULL
  if (is.data.frame(x)) {
    is_cat <- vapply(x, \(z) is.factor(z) || is.character(z), logical(1L))
    use_onehot_default <- identical(encoding, "onehot") && is.null(encoding_spec)
    if (any(is_cat) && use_onehot_default) {
      for (j in which(is_cat))
        if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
      xlevels <- lapply(x[is_cat], levels)
      mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
      xmm <- .rr_model_matrix(stats::terms(mf), mf)
      if ("(Intercept)" %in% colnames(xmm))
        xmm <- xmm[, colnames(xmm) != "(Intercept)", drop = FALSE]
      factor_info <- list(xlevels = xlevels, orig_names = names(x),
                          is_cat = is_cat,
                          ordered = vapply(x[is_cat], is.ordered, logical(1L)),
                          expanded_names = colnames(xmm))
      x <- xmm
    } else if (any(is_cat)) {
      enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec,
                               prefix = "plda")
      x <- enc$x
      encoding_info <- enc$encoding_info
    } else {
      nm <- names(x)
      x <- .rr_num_matrix(x, "plda")
      colnames(x) <- nm
    }
  }
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("plda: `x` must be numeric.", call. = FALSE)
  if (ncol(x) < 1L) stop("plda: `x` must have at least one column.", call. = FALSE)
  # y (class labels) is NEVER imputed or omit-tolerated: a missing label is a
  # hard error. Validate it before the X-missingness helper (which may subset y
  # under na.action = "omit"). Coerce to factor first so anyNA() catches NA.
  y <- as.factor(y)
  if (anyNA(y))
    stop("plda: `y` contains missing class labels (NA). Remove rows with missing labels before fitting.", call. = FALSE)
  # X-missingness on the full expanded numeric matrix is governed by
  # `na.action`: "impute" stores per-column medians (spanning every expanded
  # column, in column order) and reapplies them; "omit" drops incomplete rows
  # and subsets y. NaN / Inf and entirely-NA columns hard-error inside the
  # helper. This single call is the sole source of `na.medians` so predict's
  # positional re-impute aligns for both numeric-matrix and factor-df fits.
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  na_res <- .rr_na_action_x(x, y = y, na.action = na.action,
                            prefix = "plda", min_rows = 3L, force_medians = na_force)
  if (!is.null(cluster)) {
    if (length(cluster) != length(y) || anyNA(cluster))
      stop("plda: cluster must have one value per row and no missing values.",
           call. = FALSE)
    if (!is.null(na_res$keep)) cluster <- cluster[na_res$keep]
  }
  x <- na_res$x
  y <- na_res$y
  # `na.medians` comes SOLELY from the shared helper, which returns NULL when
  # training X had no NA. This keeps plda consistent with ares/krls/ols/logreg/
  # bgam: no training NA -> no stored medians -> predict NA-outs newdata NAs.
  na_medians <- na_res$na.medians
  y <- droplevels(y)
  if (nrow(x) != length(y)) stop("plda: nrow(x) must equal length(y).", call. = FALSE)
  classes <- levels(y)
  G <- length(classes)
  if (G < 2L) stop("plda: need at least two classes.", call. = FALSE)
  yint <- as.integer(y)
  # LDA needs within-class variance, so every class must have >= 2 members.
  # A singleton class also makes stratified CV folds impossible.
  class_counts <- tabulate(yint, nbins = G)
  if (any(class_counts < 2L)) {
    bad <- classes[class_counts < 2L]
    stop(sprintf("plda: every class needs at least 2 observations; too few in: %s.",
                 paste(bad, collapse = ", ")), call. = FALSE)
  }
  # An explicit K is honoured by the cross-validation (only lambda is tuned); K = NULL
  # lets cross-validation choose K alongside lambda.
  tune_K <- is.null(K)
  if (is.null(K)) K <- G - 1L
  if (K < 1L || K > G - 1L)
    stop(sprintf("plda: K must be in 1..%d (G-1).", G - 1L), call. = FALSE)
  lam2 <- if (is.null(lambda2)) 0 else lambda2
  pen_code <- if (penalty == "fused") 1L else 0L

  # Validate nfold
  nfold <- as.integer(nfold)
  if (is.na(nfold) || nfold < 2L)
    stop("plda: `nfold` must be an integer >= 2.", call. = FALSE)
  if (nfold > nrow(x))
    stop(sprintf("plda: `nfold` (%d) cannot exceed nrow(x) (%d).", nfold, nrow(x)),
         call. = FALSE)
  # BUG-021 (v0.0.0.9055): the stratified fold builder places each class
  # into folds 1..length(class) via sample(rep_len(seq_len(nfold), ...)),
  # which means when min(class_count) < nfold some folds receive zero
  # test observations for that class. Those folds short-circuit with
  # err_slot = 0, biasing the CV error toward 0 and selecting the wrong
  # lambda. Reject upfront with a clear message recommending the
  # largest valid nfold.
  if (!is.null(autotune))
    .autotune_warn("plda", "leave it out: `lambda` is chosen by cross-validation unless you supply it")
  choose_lambda <- if (is.null(autotune)) is.null(lambda) else isTRUE(autotune)
  if (choose_lambda) {
    min_class <- min(class_counts)
    if (is.null(cluster) && nfold > min_class)
      stop(sprintf(
        paste0("plda: `nfold` (%d) exceeds the smallest class count ",
               "(%d). Stratified CV cannot place every class into ",
               "every fold; set nfold = %d (or smaller)."),
        nfold, min_class, min_class),
        call. = FALSE)
  }

  # Resolve nthreads. `0` (or anything <= 0) means "use the package default".
  # Mirror krls.default: bare 0L in the signature; option lookup + resolution
  # in the body so `getOption("roadrunner.nthreads")` is honoured at call time.
  # Determinism invariant: the parallel CV harness (plda_cv_inner_cpp) writes
  # each fold into a private slot and reduces in fixed fold order, so the
  # fitted discriminants are byte-identical for any nthreads.
  nthreads <- as.integer(nthreads)
  if (length(nthreads) != 1L || is.na(nthreads) || nthreads < 0L)
    stop("plda: `nthreads` must be a single non-negative integer.", call. = FALSE)
  if (nthreads == 0L) {
    opt_nt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt_nt) && opt_nt > 0L) as.integer(opt_nt) else 0L
  }
  nthreads_eff <- if (nthreads <= 0L)
    RcppParallel::defaultNumThreads() else nthreads
  RcppParallel::setThreadOptions(numThreads = nthreads_eff)

  # Validate lambda2 / warn if irrelevant
  if (penalty == "L1" && !is.null(lambda2) && lambda2 != 0) {
    warning("plda: `lambda2` is ignored when `penalty = 'L1'`.", call. = FALSE)
  }
  if (penalty == "fused") {
    if (!is.numeric(lam2) || length(lam2) != 1L || !is.finite(lam2) || lam2 < 0)
      stop("plda: `lambda2` must be a single non-negative finite number when `penalty = 'fused'`.", call. = FALSE)
  }

  nthreads_used <- 1L
  if (choose_lambda) {
    cv <- .plda_cv(x, yint, G, K, penalty, pen_code, lam2, nfold,
                   lambda_grid, maxit, tol, nthreads_eff, tune_K, cluster)
    lambda <- cv$lambda; K <- cv$K
    nthreads_used <- cv$nthreads_used
  } else if (is.null(lambda)) {
    stop("plda: supply `lambda`, or leave out `autotune` to choose it by cross-validation.", call. = FALSE)
  } else {
    cv <- NULL
  }

  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda <= 0)
    stop("plda: `lambda` must be a single positive finite number.", call. = FALSE)

  eng <- plda_fit_cpp(x, yint, G, K, lambda, lam2, pen_code,
                      as.integer(maxit), tol, as.integer(nthreads_eff))
  # Class priors = training class proportions. Used by predict.plda for the
  # LDA decision rule -0.5*d2 + log(prior) and prior-weighted posteriors,
  # matching penalizedLDA::Classify (BUG-036).
  prior <- class_counts / sum(class_counts)
  names(prior) <- classes
  structure(list(discrim = eng$discrim, xnames = colnames(x), mu = eng$mu, sdw = eng$sdw,
                 cmeans = eng$cmeans, classes = classes, prior = prior,
                 K = K, lambda = lambda, lambda2 = lam2, penalty = penalty,
                 cv = cv, nthreads_used = nthreads_used,
                 factor_info = factor_info, encoding_info = encoding_info,
                 na.medians = na_medians, na.modes = na_modes,
                 na.action = na.action, call = match.call()),
            class = "plda")
}

#' @keywords internal
#' @noRd
# Default lambda grid, evenly spaced on the log scale. The solver multiplies
# lambda by d, the leading eigenvalue of the between-class covariance, and
# soft-thresholds d * v at d * lambda / 2, where v is a unit vector. So the
# useful range is the same for all data, and at lambda = 2 the discriminant is
# zero: the fit cross-validation should choose when no predictor helps. (The
# engine returns zero for lambda >= 2 by rule, without a pass: with one
# predictor the comparison is an equality.)
.plda_lambda_grid <- function(n = 12L) exp(seq(log(0.02), log(2), length.out = n))

#' @keywords internal
#' @noRd
# k-fold CV over the lambda grid; picks the lambda (and, when tune_K = TRUE,
# the K in 1..K) with lowest mean misclassification error. When tune_K = FALSE
# the supplied K is held fixed and only lambda is tuned. Saves and restores the
# global RNG state so the caller's random-number stream is unaffected (same
# pattern as .krls_lambdasearch in this package).
#
# Parallelism: the fold assignment is computed here in R (set.seed(0) +
# sample) and passed into plda_cv_inner_cpp, which runs the fold loop with TBB
# — one fold per task, each fold writing its misclassification counts into a
# private slot, reduced in fixed fold order. The result is therefore byte-
# identical for any `nthreads` (the roadrunner determinism invariant). `nthreads`
# is a trailing argument with a default of 1L so existing positional callers
# (e.g. tests calling .plda_cv directly) remain valid and deterministic.
.plda_cv <- function(x, yint, G, K, penalty, pen_code, lam2, nfold,
                     lambda_grid, maxit, tol, nthreads = 1L, tune_K = TRUE,
                     cluster = NULL) {
  # Save and restore the global RNG state so this call does not leak a seed
  # change to the caller — consistent with .krls_lambdasearch.
  # MUST be the very first statements: an Rcpp export creates .Random.seed via RNGScope/GetRNGstate(), so
  # the existence check must run before any C++ is touched.
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(list = ".Random.seed", envir = globalenv()), add = TRUE)
  }
  if (is.null(lambda_grid)) lambda_grid <- .plda_lambda_grid()
  n <- nrow(x)
  set.seed(0L)
  # Class-stratified fold assignment: each class is spread evenly across folds
  # so every training fold (the nfold-1 complement) retains every class. With
  # the >= 2-per-class guarantee from plda.default this means no training fold
  # can lose a class. Still deterministic — set.seed(0L) fixes the sampling.
  folds <- integer(n)
  if (is.null(cluster)) {
    for (g in seq_len(G)) {
      ig <- which(yint == g)
      folds[ig] <- sample(rep_len(seq_len(nfold), length(ig)))
    }
  } else {
    # Whole clusters are dealt into the folds, as meep() deals its own (Lean: `subFold`,
    # `subFold_respects`, `inner_honest_cluster` in RR/Meep/Inner.lean). The folds cannot
    # be stratified by class as well, so the fitting part of every fold is checked: it
    # needs rows of every class.
    folds <- .rr_cluster_folds(cluster, nfold, "plda")
    nfold <- max(folds)
    for (f in seq_len(nfold)) {
      miss <- setdiff(seq_len(G), yint[folds != f])
      if (length(miss))
        stop(sprintf(paste0("plda: with `cluster`, cross-validation fold %d holds every row of ",
                            "class %d of %d, so nothing is left to fit that class on. Use more, ",
                            "smaller folds (`nfold`), or supply `lambda`."),
                     f, miss[1L], G), call. = FALSE)
    }
  }

  res <- plda_cv_inner_cpp(x, as.integer(yint), as.integer(folds),
                           as.integer(nfold), G, K, as.numeric(lambda_grid),
                           lam2, pen_code, as.integer(maxit), tol,
                           as.integer(nthreads))
  err <- res$err / n
  if (!isTRUE(res$ok))
    warning("plda: minorize-maximize criterion decreased in one or more CV folds; ",
            "results may be unreliable. Consider a smaller lambda grid or larger maxit.",
            call. = FALSE)
  # When the user supplied K explicitly (tune_K = FALSE), tune lambda only:
  # restrict the (nlam x K) error matrix to the single K-th column so the K
  # choice is fixed at the supplied value.
  if (!tune_K) err <- err[, K, drop = FALSE]
  # K selection: keep prior behavior — the column of the first tied minimum
  # (smallest K among ties). Lambda tie-break: BUG-037 — among the tied minima
  # WITHIN the chosen K column, pick the LARGEST (sparsest) lambda, matching
  # PenalizedLDA.cv. lambda_grid is ascending, so that is the largest tied row.
  best <- which(err == min(err), arr.ind = TRUE)[1, ]
  best_col <- as.integer(best[2])
  best_K <- if (tune_K) best_col else K
  tied_rows <- which(err[, best_col] == min(err))
  best_row <- max(tied_rows)
  c(list(lambda = lambda_grid[best_row], K = best_K,
         grid = lambda_grid, errors = err[, best_col],
         nthreads_used = as.integer(res$nthreads_used)),
    if (!is.null(cluster)) list(foldid = folds))
}

#' @param formula A model formula; response on the left, predictors on the right.
#' @param data A data frame (or environment) containing the formula variables.
#' @rdname plda
#' @export
plda.formula <- function(formula, data = NULL, ...) {
  if (is.null(data)) data <- environment(formula)
  # Build the model frame with na.pass so NA in predictors flows through to
  # plda.default(), which applies its own na.action (median-impute or omit).
  # The response (class label) is validated downstream and never imputed.
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  y <- stats::model.response(mf)
  # Missing factor values are filled here, before the indicator columns exist.
  act <- list(...)$na.action
  act <- if (is.null(act)) "impute" else match.arg(act, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "plda")
  mf <- nf$df
  x <- .rr_model_matrix(attr(mf, "terms"), mf)
  icpt <- match("(Intercept)", colnames(x), nomatch = 0L)
  if (icpt > 0L) x <- x[, -icpt, drop = FALSE]
  if (nf$force) attr(x, "rr_na_force") <- TRUE
  fit <- plda.default(x, y, ...)
  fit$na.modes <- nf$modes
  fit$call <- match.call()
  fit$terms <- attr(mf, "terms")
  fit$xlevels <- stats::.getXlevels(attr(mf, "terms"), mf)
  fit
}
