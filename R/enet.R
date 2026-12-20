# enet -- elastic-net regression (binomial or gaussian) with a cross-validated lambda
#
# File layout:
#   1. enet()          -- S3 generic
#   2. enet.formula()  -- formula -> matrix dispatch
#   3. enet.default()  -- validation and the single call into the C++ engine
#                         (src/enet.cpp), which fits the full-data path and the
#                         K training-fold paths in parallel and returns the CV
#                         curve
#   4. predict / coef / print / summary methods and their helpers
#
# Determinism: the folds come from `foldid` or from `seed` (drawn from R's
# stream when NULL); the engine uses no R random numbers, runs each path on one
# thread and reduces the CV curve in fold order, so a fit is byte-identical for
# any `nthreads`.

#' Elastic-net regression with a cross-validated lambda
#'
#' Fits the elastic-net penalised logistic regression path of Friedman, Hastie
#' and Tibshirani (2010) and chooses the penalty `lambda` by K-fold
#' cross-validation of the binomial deviance (`family = "binomial"`, the
#' default) or of the squared error (`family = "gaussian"`, see below). The
#' binomial model minimises, over the
#' intercept \eqn{\beta_0}{b0} and coefficients \eqn{\beta}{b},
#' \deqn{-\frac{1}{\sum_i w_i}\sum_i w_i \ell_i(\beta_0, \beta) +
#'   \lambda\left[\frac{1-\alpha}{2}\|\beta\|_2^2 + \alpha\|\beta\|_1\right],}{
#'   -sum_i w_i l_i(b0, b) / sum_i w_i
#'   + lambda * ((1 - alpha) / 2 * ||b||_2^2 + alpha * ||b||_1),}
#' where \eqn{\ell_i}{l_i} is the binomial log-likelihood of observation
#' \eqn{i}{i} and, with `standardize = TRUE`, the penalty applies to the
#' coefficients of the standardised predictors. Coefficients are always reported on the
#' original scale.
#'
#' **Algorithm.** Predictors are centred by their weighted mean (when there is
#' an intercept) and scaled by their weighted standard deviation (divisor the
#' sum of the weights). The `lambda` sequence starts at the smallest value with
#' every coefficient zero, \eqn{\lambda_{max} = \max_j |\sum_i w_i x_{ij}
#' (y_i - \bar y)| / (\sum_i w_i \max(\alpha, 0.001))}{lambda_max = max_j
#' |sum_i w_i x_ij (y_i - ybar)| / (sum_i w_i * max(alpha, 0.001))} for the
#' standardised predictors, and decreases log-linearly over `nlambda` values
#' to \eqn{\lambda_{max}}{lambda_max} times 0.01 when there are fewer
#' observations than columns, else times 0.0001. Each solution is warm-started from the
#' previous one. For each `lambda` an outer Newton loop forms the quadratic
#' approximation to the log-likelihood and an inner coordinate-descent loop
#' solves the penalised weighted least-squares problem, cycling over the
#' nonzero coefficients between full cycles. The sequential strong rule of
#' Tibshirani et al. (2012) with checks of the Karush-Kuhn-Tucker conditions
#' restricts each solve to the predictors that can be active. A fitted
#' probability within \eqn{10^{-9}} of 0 or 1 is set to 0 or 1 in the Newton
#' step. With a generated sequence the path stops early, after at least five
#' values, once the fraction of null deviance explained changes by less than
#' \eqn{10^{-5}} between successive values or exceeds 0.999 (as it will under
#' perfect separation); a supplied `lambda` is fitted in full. A column that
#' is constant gets a zero coefficient for every `lambda`; a column constant
#' on the training rows of one fold is left out of that fold's fit only.
#'
#' **Cross-validation.** Each training fold is fitted with its own `lambda`
#' sequence (or the supplied `lambda`); its coefficients are interpolated
#' linearly in `lambda` at the full-data values (held constant beyond the
#' ends of its path) to predict the held-out fold. The held-out deviance uses
#' probabilities clamped to \eqn{[10^{-5}, 1 - 10^{-5}]}. `cvm` is the
#' weight-averaged deviance over the folds and `cvsd` its standard error over
#' the folds. `lambda.min` is the `lambda` with the smallest `cvm` and
#' `lambda.1se` the largest `lambda` whose `cvm` is within one `cvsd` of that
#' minimum. These rules are those of `glmnet::cv.glmnet(family = "binomial")`,
#' whose results `enet()` reproduces given the same `foldid`. The full-data
#' path and the folds are fitted in parallel over `nthreads`.
#'
#' **Gaussian family.** With `family = "gaussian"` the response is continuous
#' and the model minimises, in glmnet's scaling,
#' \deqn{\frac{1}{2}\sum_i \tilde w_i (y_i - \beta_0 - z_i^\top\beta)^2 +
#'   \lambda\left[\alpha\|\beta\|_1 + \frac{1-\alpha}{2 s_y}\|\beta\|_2^2\right],}{
#'   sum_i wt_i (y_i - b0 - z_i'b)^2 / 2 + lambda * (alpha * ||b||_1
#'   + (1 - alpha) / (2 s_y) * ||b||_2^2),}
#' where \eqn{\tilde w_i}{wt_i} are the weights rescaled to sum to one,
#' \eqn{z_i}{z_i} the standardised predictors and \eqn{s_y}{s_y} the weighted
#' standard deviation of `y` (about zero without an intercept). The factor
#' \eqn{1/s_y}{1/s_y} on the ridge part is what glmnet's own rescaling of `y`
#' produces: it fits `y / s_y` and reports `lambda` times \eqn{s_y}{s_y}, so
#' the lasso part is the same on both scales and the ridge part is not. The
#' response itself is not standardised and `lambda` is on the scale of `y`.
#' \eqn{\lambda_{max}}{lambda_max} is the binomial formula with the gradient
#' at the weighted mean of `y`. The loss is exactly quadratic, so each `lambda`
#' needs one coordinate-descent solve (no Newton loop). At \eqn{\alpha = 0}{alpha = 0}
#' (ridge) the first `lambda` is not the null model and is solved exactly (the
#' coefficients are small but nonzero, about 2e-3 in a simulated check, and
#' match the closed-form ridge solution); glmnet reports an essentially null
#' first solution there (coefficients near 1e-36), so a path comparison with
#' `glmnet()` at `alpha = 0` should skip index 1. A generated
#' path stops early, after at least five values, once the \eqn{R^2}{R^2} gained
#' between successive values is below \eqn{10^{-5}}{1e-5} of the current
#' \eqn{R^2}{R^2}, or \eqn{R^2}{R^2} exceeds 0.999. Cross-validation
#' proceeds in two stages, as in `cv.glmnet(lambda = fit$lambda)`: the
#' full-data path is fitted first, then each training fold on exactly those
#' `lambda` values (no interpolation); the held-out loss is the weighted
#' squared error, `cvm` its weight-averaged mean over the folds, and `cvsd` the
#' standard error over the folds. `dev.ratio` is \eqn{R^2}{R^2} and `nulldev`
#' is the weighted total sum of squares about the weighted mean (about zero
#' without an intercept). With `intercept = FALSE` and `standardize = TRUE`
#' the scale is still the centred standard deviation, as in glmnet. Given the
#' same `foldid` and a tight `thresh`, coefficients along the path and the
#' CV choice agree with `glmnet::glmnet()` and `glmnet::cv.glmnet()`
#' (`family = "gaussian"`).
#'
#' Missing predictor values follow `na.action`; a missing response is an
#' error.
#'
#' @param x A numeric matrix or data frame of predictors, or a model formula
#'   for the formula method.
#' @param y For `family = "binomial"`, a binary response of length `nrow(x)`:
#'   a 0/1 numeric vector, a logical vector, or a factor with two levels (the
#'   second level is the modelled class); each class needs at least two
#'   observations. For `family = "gaussian"`, a finite numeric vector (or a
#'   logical, taken as 0/1) with at least two distinct values.
#' @param data A data frame, for the formula method.
#' @param alpha The elastic-net mixing parameter in \[0, 1\]: 1 is the lasso,
#'   0 is ridge regression. Default `0.5`.
#' @param nfolds Number of cross-validation folds, at least 3. Ignored when
#'   `foldid` is given.
#' @param foldid Optional vector of fold labels, one per row (at least three
#'   distinct values). Overrides `nfolds` and `seed`.
#' @param lambda Optional decreasing sequence of penalty values. Default
#'   `NULL` generates `nlambda` values from the data.
#' @param nlambda Number of `lambda` values to generate. Default `100`.
#' @param standardize Logical; standardise the predictors before fitting.
#'   Default `TRUE`.
#' @param intercept Logical; fit an (unpenalised) intercept. Default `TRUE`.
#'   For the formula method the default follows the formula's intercept term.
#' @param weights Optional positive observation weights of length `nrow(x)`.
#' @param seed Seed for the random fold assignment. `NULL` (default) draws one
#'   from R's random number stream, so [set.seed()] reproduces a fit; a whole
#'   number fixes the folds without touching R's stream. Ignored when `foldid`
#'   is given.
#' @param nthreads Number of threads for the fold fits. `0` (the default,
#'   taken from `getOption("roadrunner.nthreads")` when set) uses
#'   `RcppParallel::defaultNumThreads()`. Results are identical for any value.
#' @param thresh Convergence threshold of coordinate descent: a cycle has
#'   converged when no coefficient update changes the weighted least-squares
#'   loss by more than `thresh` times the null deviance. Default `1e-7`.
#' @param maxit Maximum number of coordinate-descent passes over the data,
#'   summed over all `lambda` values of one path. If it is reached the path is
#'   cut at the last converged `lambda`, with a warning. Default `1e5`.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param encoding How factor or character columns of a data-frame `x` are
#'   converted: `"onehot"` (default, treatment dummies as in
#'   [stats::model.matrix()]), `"means"`, `"integer"` or `"auto"`; see
#'   [rr_encode_factors()].
#' @param encoding_spec Optional per-column encoding recipe passed to
#'   [rr_encode_factors()].
#' @param family `"binomial"` (default; logistic regression for a binary
#'   response) or `"gaussian"` (linear regression for a continuous response).
#' @param ... Arguments passed to `enet.default()` (formula method); ignored
#'   otherwise.
#' @return An object of class `"enet"`: a list with the path (`lambda`,
#'   intercepts `a0`, coefficient matrix `beta` with one column per `lambda`,
#'   number of nonzero coefficients `df`, fraction of null deviance explained
#'   `dev.ratio` (\eqn{R^2}{R^2} for the gaussian family), and `nulldev`), the CV curve (`cvm`, `cvsd`, `cvup`, `cvlo`),
#'   `lambda.min`, `lambda.1se`, their positions `index`, the `foldid` used,
#'   and the settings of the fit.
#' @references
#' Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
#' for generalized linear models via coordinate descent. *Journal of
#' Statistical Software* 33(1), 1-22. \doi{10.18637/jss.v033.i01}
#'
#' Tibshirani, R., Bien, J., Friedman, J., Hastie, T., Simon, N., Taylor, J.
#' and Tibshirani, R. J. (2012). Strong rules for discarding predictors in
#' lasso-type problems. *Journal of the Royal Statistical Society B* 74(2),
#' 245-266.
#' @seealso [predict.enet()], [coef.enet()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200 * 10), 200, 10)
#' y <- rbinom(200, 1, plogis(x[, 1] - x[, 2]))
#' fit <- enet(x, y, nthreads = 1)
#' fit
#' predict(fit, x[1:5, ])
#' coef(fit, s = "lambda.1se")
#'
#' df <- data.frame(am = factor(mtcars$am), mtcars[c("wt", "hp", "qsec")])
#' fit2 <- enet(am ~ ., data = df, seed = 1, nthreads = 1)
#' predict(fit2, df[1:3, ], type = "class")
#'
#' # a continuous response
#' yc <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
#' fit3 <- enet(x, yc, family = "gaussian", alpha = 1, seed = 1, nthreads = 1)
#' coef(fit3, s = "lambda.1se")
#' @export
enet <- function(x, ...) UseMethod("enet")

#' @rdname enet
#' @export
enet.formula <- function(x, data = NULL, ...) {
  formula <- x
  if (is.null(data)) data <- environment(formula)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  if (length(attr(tt, "offset")))
    stop("enet: offset() terms are not supported.", call. = FALSE)
  y <- stats::model.response(mf)
  if (is.null(y))
    stop("enet: the formula has no response.", call. = FALSE)
  dots <- list(...)
  # Missing factor values are filled here, before the indicator columns exist.
  act <- if (is.null(dots$na.action)) "impute" else match.arg(dots$na.action, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "enet")
  mf <- nf$df
  xm <- stats::model.matrix(tt, mf)
  icpt <- match("(Intercept)", colnames(xm), nomatch = 0L)
  if (icpt > 0L) xm <- xm[, -icpt, drop = FALSE]
  if (nf$force) attr(xm, "rr_na_force") <- TRUE
  fit <- if (is.null(dots$intercept))
    enet.default(xm, y, intercept = attr(tt, "intercept") == 1L, ...)
  else enet.default(xm, y, ...)
  fit$na.modes <- nf$modes
  fit$call <- match.call()
  fit$terms <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit
}

#' @rdname enet
#' @export
enet.default <- function(x, y, alpha = 0.5, nfolds = 5L, foldid = NULL,
                         lambda = NULL, nlambda = 100L, standardize = TRUE,
                         intercept = TRUE, weights = NULL, seed = NULL,
                         nthreads = 0L, thresh = 1e-7, maxit = 100000L,
                         na.action = c("impute", "omit"),
                         encoding = c("onehot", "means", "integer", "auto"),
                         encoding_spec = NULL,
                         family = c("binomial", "gaussian"), ...) {
  family <- match.arg(family)
  gaussian <- identical(family, "gaussian")
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  cl <- match.call()
  na.action <- if (identical(na.action, c("impute", "omit"))) "impute" else match.arg(na.action)

  # ---- Predictors -----------------------------------------------------------
  factor_info <- NULL
  encoding_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "enet")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    encoding <- match.arg(encoding)
    enc <- .enet_encode_df(x, encoding, encoding_spec)
    x <- enc$x
    factor_info <- enc$factor_info
    encoding_info <- enc$encoding_info
  }
  if (!is.matrix(x) || !is.numeric(x))
    stop("enet: x must be a numeric matrix or a data frame.", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  n <- nrow(x)
  p <- ncol(x)
  if (p < 1L) stop("enet: x must have at least one column.", call. = FALSE)
  if (length(y) != n)
    stop("enet: length(y) (", length(y), ") must equal nrow(x) (", n, ").",
         call. = FALSE)

  # ---- Response ---------------------------------------------------------------
  y_levels <- NULL
  if (gaussian) {
    if (is.logical(y)) y <- as.numeric(y)
    if (!is.numeric(y))
      stop("enet: family = \"gaussian\" needs a numeric y.", call. = FALSE)
    y <- as.numeric(y)
    if (anyNA(y) || any(!is.finite(y)))
      stop("enet: y contains NA or non-finite values.", call. = FALSE)
    if (length(unique(y)) < 2L)
      stop("enet: y is constant; there is nothing to fit.", call. = FALSE)
  } else if (is.factor(y)) {
    y <- droplevels(y)
    lv <- levels(y)
    if (length(lv) > 2L)
      stop("enet: y has ", length(lv), " classes; enet() fits binary ",
           "(binomial) responses only.", call. = FALSE)
    if (length(lv) < 2L)
      stop("enet: y must have two classes.", call. = FALSE)
    y_levels <- lv
    y <- as.numeric(y) - 1
  } else if (is.logical(y)) {
    y_levels <- c("FALSE", "TRUE")
    y <- as.numeric(y)
  } else if (is.numeric(y)) {
    if (any(y != 0 & y != 1, na.rm = TRUE))
      stop("enet: a numeric y must be coded 0/1; for more than two classes ",
           "note that enet() fits binary (binomial) responses only; ",
           "use family = \"gaussian\" for a continuous response.",
           call. = FALSE)
    y <- as.numeric(y)
  } else {
    stop("enet: y must be a 0/1 numeric vector, a logical vector or a ",
         "two-level factor.", call. = FALSE)
  }
  if (anyNA(y)) stop("enet: y contains NA values.", call. = FALSE)

  # ---- Weights and folds (validated before rows can be dropped) ---------------
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != n)
      stop("enet: weights must be a numeric vector of length nrow(x).",
           call. = FALSE)
    if (anyNA(weights) || any(!is.finite(weights)) || any(weights <= 0))
      stop("enet: weights must be finite and strictly positive.",
           call. = FALSE)
    weights <- as.numeric(weights)
  }
  if (!is.null(foldid)) {
    if (length(foldid) != n || anyNA(foldid))
      stop("enet: foldid must have one non-missing value per row of x.",
           call. = FALSE)
  }

  # ---- Missing predictor values -----------------------------------------------
  na_medians <- NULL
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  if (na_force || anyNA(x)) {
    na_res <- .rr_na_action_x(x, y = y, weights = weights,
                              na.action = na.action, prefix = "enet",
                              min_rows = 3L, force_medians = na_force)
    if (!is.null(na_res$keep) && !is.null(foldid))
      foldid <- foldid[na_res$keep]
    x <- na_res$x
    y <- na_res$y
    weights <- na_res$weights
    na_medians <- na_res$na.medians
    n <- nrow(x)
  }
  if (gaussian) {
    if (n < 3L)
      stop("enet: family = \"gaussian\" needs at least three observations.",
           call. = FALSE)
  } else {
    n1 <- sum(y)
    if (n1 < 2 || n - n1 < 2)
      stop("enet: each class of y needs at least two observations.",
           call. = FALSE)
  }
  w <- if (is.null(weights)) rep(1, n) else weights

  # ---- Settings ------------------------------------------------------------------
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha < 0 || alpha > 1)
    stop("enet: alpha must be a single number in [0, 1].", call. = FALSE)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize))
    stop("enet: standardize must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept))
    stop("enet: intercept must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(thresh) || length(thresh) != 1L || is.na(thresh) ||
      thresh <= 0)
    stop("enet: thresh must be a single positive number.", call. = FALSE)
  if (!is.numeric(maxit) || length(maxit) != 1L || is.na(maxit) || maxit < 1)
    stop("enet: maxit must be a positive number.", call. = FALSE)
  if (is.null(lambda)) {
    nlambda <- .enet_count(nlambda, "nlambda", 1L)
    lambda <- numeric(0)
  } else {
    if (!is.numeric(lambda) || !length(lambda) || anyNA(lambda) ||
        any(!is.finite(lambda)) || any(lambda < 0))
      stop("enet: lambda must be a vector of non-negative finite numbers.",
           call. = FALSE)
    lambda <- sort(as.numeric(lambda), decreasing = TRUE)
    nlambda <- length(lambda)
  }
  if (is.null(foldid)) {
    nfolds <- .enet_count(nfolds, "nfolds", 3L)
    if (nfolds > n)
      stop("enet: nfolds (", nfolds, ") exceeds the number of rows (", n, ").",
           call. = FALSE)
    if (is.null(seed)) {
      seed <- sample.int(.Machine$integer.max, 1L)
    } else if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
               seed != round(seed) || abs(seed) > 2^53) {
      stop("enet: seed must be NULL or a single whole number.", call. = FALSE)
    }
    foldid <- enet_folds_cpp(n, nfolds, as.numeric(seed))
  } else {
    fi <- if (is.numeric(foldid)) suppressWarnings(as.integer(foldid)) else NULL
    if (!is.null(fi) && !anyNA(fi) && all(fi == foldid) && min(fi) >= 1L &&
        max(fi) <= length(fi) && all(tabulate(fi) > 0L)) {
      # already labelled 1..K with every fold used: the recoding below is the identity
      nfolds <- max(fi)
      foldid <- fi
    } else {
      ids <- sort(unique(foldid))
      nfolds <- length(ids)
      foldid <- match(foldid, ids)
    }
    if (nfolds < 3L)
      stop("enet: foldid must contain at least three distinct folds.",
           call. = FALSE)
  }

  # ---- Threads ---------------------------------------------------------------------
  nthreads <- suppressWarnings(as.integer(nthreads))
  if (length(nthreads) != 1L || is.na(nthreads) || nthreads < 0L)
    stop("enet: nthreads must be a single non-negative integer.", call. = FALSE)
  if (nthreads == 0L) {
    opt_nt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt_nt) && opt_nt > 0L) as.integer(opt_nt) else 0L
  }
  nthreads_eff <- if (nthreads <= 0L)
    RcppParallel::defaultNumThreads() else nthreads

  # ---- Engine ------------------------------------------------------------------------
  eng <- enet_cv_cpp(x, y, w, foldid, nfolds, as.numeric(alpha), lambda,
                     as.integer(nlambda), standardize, intercept,
                     as.numeric(thresh), as.numeric(maxit),
                     as.integer(nthreads_eff), if (gaussian) 1L else 0L)
  .enet_check_status(eng, maxit, family)

  xnames <- colnames(x)
  if (is.null(xnames)) xnames <- paste0("V", seq_len(p))
  lam <- eng$lambda
  L <- length(lam)
  beta <- eng$beta
  dimnames(beta) <- list(xnames, paste0("s", seq_len(L) - 1L))
  cvm <- eng$cvm
  cvsd <- eng$cvsd
  imin <- which.min(cvm)
  i1se <- min(which(cvm <= cvm[imin] + cvsd[imin]))
  df <- colSums(beta != 0)
  names(df) <- NULL
  a0 <- eng$a0
  names(a0) <- colnames(beta)
  fit <- list(
    lambda        = lam,
    cvm           = cvm,
    cvsd          = cvsd,
    cvup          = cvm + cvsd,
    cvlo          = cvm - cvsd,
    lambda.min    = lam[imin],
    lambda.1se    = lam[i1se],
    index         = c(min = imin, `1se` = i1se),
    a0            = a0,
    beta          = beta,
    df            = df,
    dev.ratio     = eng$dev.ratio,
    nulldev       = eng$nulldev,
    npasses       = eng$npasses,
    foldid        = foldid,
    nfolds        = nfolds,
    alpha         = as.numeric(alpha),
    family        = family,
    standardize   = standardize,
    intercept     = intercept,
    nobs          = n,
    y.levels      = y_levels,
    xnames        = xnames,
    nthreads_used = eng$nthreads_used,
    call          = cl,
    factor_info   = factor_info,
    encoding_info = encoding_info,
    na.medians    = na_medians,
    na.modes      = na_modes,
    na.action     = na.action
  )
  class(fit) <- "enet"
  fit
}

# Encode a data-frame `x` to a numeric matrix. The default one-hot path is the
# treatment-dummy expansion of model.matrix(~ ., x) without the intercept and
# keeps the recipe in `factor_info`; other encodings go through
# rr_encode_factors() and keep `encoding_info`.
.enet_encode_df <- function(x, encoding, encoding_spec) {
  factor_info <- NULL
  encoding_info <- NULL
  if (identical(encoding, "onehot") && is.null(encoding_spec)) {
    is_cat <- vapply(x, \(z) is.factor(z) || is.character(z), logical(1L))
    if (any(is_cat)) {
      for (j in which(is_cat))
        if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
      xlevels <- lapply(x[is_cat], levels)
      mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
      xm <- stats::model.matrix(stats::terms(mf), mf)
      xm <- xm[, colnames(xm) != "(Intercept)", drop = FALSE]
      factor_info <- list(xlevels = xlevels, orig_names = names(x),
                          is_cat = is_cat, expanded_names = colnames(xm))
    } else {
      xm <- as.matrix(x)
      if (is.logical(xm)) storage.mode(xm) <- "double"
      colnames(xm) <- names(x)
    }
  } else {
    enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec,
                             prefix = "enet")
    xm <- enc$x
    encoding_info <- enc$encoding_info
  }
  list(x = xm, factor_info = factor_info, encoding_info = encoding_info)
}

.enet_count <- function(v, name, min) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) || v < min)
    stop("enet: ", name, " must be a whole number >= ", min, ".", call. = FALSE)
  as.integer(v)
}

# Turn the engine's status codes into errors and warnings (after the parallel
# region, on the main thread).
.enet_check_status <- function(eng, maxit, family = "binomial") {
  st <- eng$status
  gaussian <- identical(family, "gaussian")
  if (st == 2L)
    stop(if (gaussian) "enet: y is constant; there is nothing to fit."
         else "enet: y has a single class.", call. = FALSE)
  if (st == 3L)
    stop("enet: every column of x is constant; there is nothing to fit.",
         call. = FALSE)
  if (st == 9L || any(eng$fold_status == 9L))
    stop("enet: the fit failed (out of memory?).", call. = FALSE)
  bad <- which(eng$fold_status == 2L)
  if (length(bad) && gaussian)
    stop("enet: the training rows of fold ", bad[1L], " have a constant y; ",
         "use fewer folds or a foldid that keeps y varying in every training ",
         "set.", call. = FALSE)
  if (length(bad))
    stop("enet: the training rows of fold ", bad[1L], " hold a single class ",
         "of y; use fewer folds or a foldid that keeps both classes in every ",
         "training set.", call. = FALSE)
  if (st == 1L) {
    if (eng$status_at <= 1L)
      stop("enet: no convergence at the first lambda within maxit = ", maxit,
           " passes.", call. = FALSE)
    warning("enet: no convergence at lambda ", eng$status_at, " within maxit = ",
            maxit, " passes; the path stops at the previous lambda.",
            call. = FALSE)
  }
  nc <- which(eng$fold_status == 3L)
  if (length(nc))
    warning("enet: every column of x is constant on the training rows of fold(s) ",
            paste(nc, collapse = ", "), "; those folds are scored with the ",
            "intercept-only model.", call. = FALSE)
  ff <- which(eng$fold_status == 1L)
  if (length(ff))
    warning("enet: no convergence within maxit = ", maxit, " passes in fold(s) ",
            paste(ff, collapse = ", "), "; their paths stop early.",
            call. = FALSE)
  invisible(NULL)
}

# Coefficients (intercept first) at the requested `s`, as a (p + 1) x m
# matrix. A numeric `s` between two path values is interpolated linearly in
# lambda; beyond the ends of the path the end solution is used.
.enet_coef_matrix <- function(object, s) {
  if (is.character(s)) {
    s <- match.arg(s, c("lambda.min", "lambda.1se"))
    sv <- object[[s]]
    nm <- s
  } else {
    if (!is.numeric(s) || !length(s) || anyNA(s) || any(s < 0))
      stop("enet: s must be \"lambda.min\", \"lambda.1se\" or non-negative ",
           "numbers.", call. = FALSE)
    sv <- as.numeric(s)
    nm <- paste0("s=", format(sv, digits = 6))
  }
  lam <- object$lambda
  L <- length(lam)
  a0 <- object$a0
  beta <- object$beta
  col <- function(j) c(a0[[j]], beta[, j])
  out <- vapply(sv, function(v) {
    if (L == 1L || v >= lam[1L]) return(col(1L))
    if (v <= lam[L]) return(col(L))
    j <- max(which(lam >= v))
    if (lam[j] == v) return(col(j))
    f <- (lam[j] - v) / (lam[j] - lam[j + 1L])
    (1 - f) * col(j) + f * col(j + 1L)
  }, numeric(nrow(beta) + 1L))
  out <- matrix(out, nrow = nrow(beta) + 1L)
  dimnames(out) <- list(c("(Intercept)", object$xnames), nm)
  out
}

# Build the numeric predictor matrix for `newdata`, aligned with the training
# columns (formula, data-frame encoding, or positional matrix).
.enet_newdata_matrix <- function(object, newdata) {
  cn <- object$xnames
  if (is.data.frame(newdata) && !is.null(object$encoding_info)) {
    x <- .rr_encode_apply_na(newdata, object, prefix = "enet")
  } else if (!is.null(object$terms)) {
    tt <- stats::delete.response(object$terms)
    mf <- stats::model.frame(tt, as.data.frame(newdata), xlev = object$xlevels,
                             na.action = stats::na.pass)
    mf <- .rr_na_fill_cat_new(mf, object$na.modes)$df
    x <- stats::model.matrix(tt, mf)
    miss <- setdiff(cn, colnames(x))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    x <- x[, cn, drop = FALSE]
  } else if (is.data.frame(newdata) && !is.null(object$factor_info)) {
    fi <- object$factor_info
    miss <- setdiff(fi$orig_names, names(newdata))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    nd <- .rr_na_fill_cat_new(newdata[, fi$orig_names, drop = FALSE], object$na.modes)$df
    for (jn in names(fi$xlevels)) {
      col <- as.character(nd[[jn]])
      lev <- fi$xlevels[[jn]]
      if (any(!is.na(col) & !(col %in% lev)))
        stop("enet: out-of-vocabulary factor level(s) in newdata column ", jn,
             ".", call. = FALSE)
      nd[[jn]] <- factor(nd[[jn]], levels = lev)
    }
    mf <- stats::model.frame(~ ., data = nd, na.action = stats::na.pass)
    x <- stats::model.matrix(stats::terms(mf), mf)
    x <- x[, fi$expanded_names, drop = FALSE]
  } else if (is.data.frame(newdata)) {
    miss <- setdiff(cn, names(newdata))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    x <- as.matrix(.rr_na_fill_cat_new(newdata[, cn, drop = FALSE], object$na.modes)$df)
  } else if (is.matrix(newdata) || is.numeric(newdata)) {
    x <- if (is.matrix(newdata)) newdata else matrix(newdata, nrow = 1L)
    if (ncol(x) != length(cn))
      stop("enet: newdata has ", ncol(x), " column(s); the fit has ",
           length(cn), ".", call. = FALSE)
  } else {
    stop("enet: newdata must be a matrix or a data frame.", call. = FALSE)
  }
  if (!is.numeric(x) && !is.logical(x))
    stop("enet: newdata must be numeric.", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

#' Predict from an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param newdata A numeric matrix (columns in the order used for fitting) or a
#'   data frame (for fits from a data frame or a formula).
#' @param s Where on the path to predict: `"lambda.min"` (default; note that
#'   `predict()` for `cv.glmnet` defaults to `"lambda.1se"`), `"lambda.1se"`,
#'   or one or more `lambda` values. A value between two path values is
#'   interpolated linearly in `lambda`; beyond the ends of the path the end
#'   solution is used.
#' @param type `"response"` (default) for probabilities of the second class,
#'   `"link"` for log-odds, or `"class"` for the predicted class. For a
#'   gaussian fit `"response"` and `"link"` both return the linear predictor
#'   and `"class"` is an error.
#' @param ... Unused.
#' @return A vector with one element per row of `newdata` (a factor for
#'   `type = "class"` when `y` was a factor or logical); with several numeric
#'   `s`, a matrix with one column per value. Rows with missing predictors
#'   that cannot be imputed give `NA`.
#' @examples
#' set.seed(2)
#' x <- matrix(rnorm(150 * 5), 150, 5)
#' y <- rbinom(150, 1, plogis(x[, 1]))
#' fit <- enet(x, y, seed = 1, nthreads = 1)
#' predict(fit, x[1:3, ], type = "link")
#' predict(fit, x[1:3, ], s = fit$lambda[c(5, 10)])
#' @export
predict.enet <- function(object, newdata, s = c("lambda.min", "lambda.1se"),
                         type = c("response", "link", "class"), ...) {
  type <- match.arg(type)
  gaussian <- identical(object$family, "gaussian")
  if (gaussian && type == "class")
    stop("enet: type = \"class\" needs a binomial fit.", call. = FALSE)
  if (missing(newdata) || is.null(newdata))
    stop("enet: newdata is required.", call. = FALSE)
  cf <- .enet_coef_matrix(object, s)
  x <- .enet_newdata_matrix(object, newdata)
  na_rows <- NULL
  if (anyNA(x)) {
    imp <- .rr_na_impute_newdata(x, object$na.medians, prefix = "enet")
    x <- imp$x
    na_rows <- imp$na_rows_mask
  }
  eta <- enet_link_cpp(x, cf[1L, ], cf[-1L, , drop = FALSE])
  if (any(na_rows)) eta[na_rows, ] <- NA_real_
  out <- switch(type,
    link = eta,
    response = if (gaussian) eta else 1 / (1 + exp(-eta)),
    class = {
      cls <- (eta > 0) + 0L
      if (!is.null(object$y.levels)) {
        cls <- matrix(object$y.levels[cls + 1L], nrow = nrow(eta))
      }
      cls
    })
  if (ncol(eta) == 1L) {
    out <- out[, 1L]
    if (type == "class" && !is.null(object$y.levels))
      out <- factor(out, levels = object$y.levels)
    names(out) <- rownames(x)
  } else {
    colnames(out) <- colnames(cf)
  }
  out
}

#' Coefficients of an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param s `"lambda.min"` (default), `"lambda.1se"`, or one or more `lambda`
#'   values (interpolated linearly between path values).
#' @param ... Unused.
#' @return A named vector, intercept first, on the original scale of the
#'   predictors; a matrix with one column per value for several numeric `s`.
#' @examples
#' set.seed(3)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' fit <- enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1)
#' coef(fit)
#' @importFrom stats coef
#' @export
coef.enet <- function(object, s = c("lambda.min", "lambda.1se"), ...) {
  cf <- .enet_coef_matrix(object, s)
  if (ncol(cf) == 1L) cf[, 1L] else cf
}

#' Print an `enet` fit
#'
#' @param x An `"enet"` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' set.seed(4)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' print(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#' @export
print.enet <- function(x, ...) {
  gaussian <- identical(x$family, "gaussian")
  cat(if (gaussian) "Elastic-net linear regression, alpha = "
      else "Elastic-net logistic regression, alpha = ", format(x$alpha), "\n",
      sep = "")
  cat(x$nfolds, "-fold cross-validation over ", length(x$lambda),
      if (gaussian) " lambda values (mean squared error)\n\n"
      else " lambda values (binomial deviance)\n\n", sep = "")
  i <- x$index
  tab <- data.frame(Lambda = x$lambda[i], Index = unname(i),
                    Measure = x$cvm[i], SE = x$cvsd[i], Nonzero = x$df[i],
                    row.names = c("min", "1se"))
  print(tab, digits = 4)
  invisible(x)
}

#' Summarise an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param ... Unused.
#' @return An object of class `"summary.enet"` holding the coefficients at
#'   `lambda.min` and `lambda.1se` and the cross-validation summary.
#' @examples
#' set.seed(5)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' summary(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#' @export
summary.enet <- function(object, ...) {
  cf <- cbind(lambda.min = coef(object, s = "lambda.min"),
              lambda.1se = coef(object, s = "lambda.1se"))
  structure(list(call = object$call, alpha = object$alpha,
                 family = if (is.null(object$family)) "binomial" else object$family,
                 nfolds = object$nfolds, nobs = object$nobs,
                 nlambda = length(object$lambda),
                 lambda.min = object$lambda.min,
                 lambda.1se = object$lambda.1se,
                 cvm = object$cvm[object$index], cvsd = object$cvsd[object$index],
                 dev.ratio = object$dev.ratio[object$index],
                 coefficients = cf),
            class = "summary.enet")
}

#' @rdname summary.enet
#' @param x A `"summary.enet"` object.
#' @export
print.summary.enet <- function(x, ...) {
  gaussian <- identical(x$family, "gaussian")
  cat(if (gaussian) "Elastic-net linear regression, alpha = "
      else "Elastic-net logistic regression, alpha = ", format(x$alpha), ", ",
      x$nobs, " observations\n", sep = "")
  cat(x$nfolds, "-fold cross-validation over ", x$nlambda, " lambda values\n",
      sep = "")
  cvlab <- if (gaussian) "CV mean squared error" else "CV deviance"
  cat(sprintf("  lambda.min = %.4g  (%s %.4g, SE %.4g, deviance explained %.3f)\n",
              x$lambda.min, cvlab, x$cvm[1L], x$cvsd[1L], x$dev.ratio[1L]))
  cat(sprintf("  lambda.1se = %.4g  (%s %.4g, SE %.4g, deviance explained %.3f)\n",
              x$lambda.1se, cvlab, x$cvm[2L], x$cvsd[2L], x$dev.ratio[2L]))
  cf <- x$coefficients
  keep <- rowSums(cf != 0) > 0 | rownames(cf) == "(Intercept)"
  cat("\nNonzero coefficients:\n")
  print(cf[keep, , drop = FALSE], digits = 4)
  invisible(x)
}
