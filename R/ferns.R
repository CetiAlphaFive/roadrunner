# R/ferns.R

#' Random ferns classifier
#'
#' Fits an ensemble of random ferns (Ozuysal et al. 2010) in the
#' general-purpose form of Kursa (2014): each fern is a depth-`depth` stack of
#' random binary tests trained on a bootstrap sample, leaf scores are smoothed
#' log class ratios, and out-of-bag scores are computed during the fit.
#'
#' **Algorithm.** Each fern draws `depth` predictors uniformly at random, with
#' replacement, and one random test per predictor:
#' * numeric (double) column: `x < (x[i] + x[j]) / 2` for two rows `i`, `j`
#'   drawn uniformly from the training rows (those where `x` is observed);
#' * integer or logical column: `x < x[r]` for one such random row `r`;
#' * unordered factor (or character) column with `L` levels: membership in a
#'   random level subset, drawn uniformly from the `2^(L-1) - 1` two-way
#'   partitions of all levels, including levels absent from the data;
#' * ordered factor: as an unordered factor with `ordered = "subset"` (the
#'   default), or `x < x[r]` on the level codes with `ordered = "threshold"`.
#'
#' Bit `d` of a row's leaf index is the outcome of test `d`, so a fern has
#' `2^depth` leaves. The fern is trained on a bootstrap sample of `n` draws.
#' With \eqn{c_{ly}} the number of draws of class \eqn{y} in leaf \eqn{l}
#' (repeated draws counted), \eqn{c_l = \sum_y c_{ly}}, \eqn{n_y} the draws of
#' class \eqn{y} and \eqn{C} the number of classes, the leaf score is
#' \deqn{S_{ly} = \log\frac{1 + c_{ly}}{c_l + C} - \log\frac{1 + n_y}{n + C},}{
#' S[l, y] = log((1 + c[l, y]) / (c[l] + C)) - log((1 + n[y]) / (n + C)),}
#' a smoothed class probability in the leaf divided by the smoothed class
#' share of the sample (Kursa 2014, section 2.4). Scores for new rows are the
#' **mean** of the leaf scores over all ferns; out-of-bag scores of a training
#' row are the **sum** over the ferns that did not draw it, and are `NA` for a
#' row that every fern drew. The predicted class is the one with the largest
#' score (the first such class on ties). These are the score scales of the
#' 'rFerns' package.
#'
#' **Ordered factors.** With `ordered = "subset"` an ordered factor is split
#' by a random level subset, ignoring the order, which is what the 'rFerns'
#' package does (established by black-box runs of rFerns 6.0.0). Subsets find
#' signal that is not monotone in the level order, such as odd levels against
#' even ones, which no threshold can split. An ordered factor with more than
#' 30 levels has too many levels for a subset and is split by threshold in
#' either mode. `ordered = "threshold"` splits on the level order instead,
#' like an integer: the better choice when the signal is monotone in the
#' order, since every threshold split then separates low levels from high
#' ones, and for factors with many levels.
#'
#' **Inputs.** Factors and ordered factors are used directly; there is no
#' `encoding` argument. Unordered factors may have at most 30 levels;
#' convert a factor with more levels to an ordered factor. Character columns
#' are treated as unordered factors. Infinite values are allowed. Unused
#' levels of `y` are dropped; a missing class in `y` is an error.
#'
#' **Missing values.** Predictors may contain `NA` (or `NaN`), in `x` and in
#' `newdata`; nothing is imputed and there is no `na.action` argument. A
#' missing value fails every test: the row takes the side of `x >= threshold`
#' of a threshold test and the side of "level not in the subset" of a subset
#' test, so missingness itself can carry signal. Thresholds are drawn from
#' the rows where the predictor is observed, and a predictor with no observed
#' value in `x` gives tests that every row fails. A factor level not seen in
#' training is not treated as missing: [predict.ferns()] stops with an error.
#' The documentation of 'rFerns' does not allow missing values, so this rule
#' has no reference to match.
#'
#' A fit with a given `seed` is identical for any `nthreads`.
#'
#' @param x A data frame of predictors (numeric, integer, logical, factor,
#'   ordered-factor or character columns) or a numeric matrix; for `ferns()`
#'   itself, also a formula.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... Passed to methods; ignored by the fitting methods.
#' @return An object of class `"ferns"`: a list with
#'   \describe{
#'   \item{`classes`}{class labels (the used levels of `y`).}
#'   \item{`ferns`, `depth`, `ordered`}{ensemble size, fern depth and the rule
#'     for ordered factors.}
#'   \item{`splits`}{a list of three `depth` x `ferns` matrices: `var`, the
#'     column of `x` tested at each level of each fern; `threshold`, the
#'     threshold of a threshold test (`NA` for a subset test, and for a
#'     test on a predictor with no observed value, which every row fails);
#'     `subset`, the level subset of a subset test as a bit mask (bit `k - 1`
#'     set when level `k` is in the subset; `0` for a threshold test).}
#'   \item{`leaf_scores`}{a `C` x `2^depth` x `ferns` array of leaf scores.}
#'   \item{`oob_scores`}{an `n` x `C` matrix of out-of-bag scores.}
#'   \item{`oob_n`}{for each training row, the number of ferns for which it
#'     was out of bag.}
#'   \item{`oob_class`}{out-of-bag predicted classes (`NA` where `oob_n` is 0).}
#'   \item{`oob_error`}{out-of-bag error rate over rows with an out-of-bag
#'     prediction.}
#'   \item{`y`}{the training classes, as a factor.}
#'   \item{`seed`, `nthreads_used`, `call`}{the seed used, the number of
#'     threads used and the call.}
#'   }
#' @references
#' Ozuysal M, Calonder M, Lepetit V, Fua P (2010). Fast keypoint recognition
#' using random ferns. *IEEE Transactions on Pattern Analysis and Machine
#' Intelligence* 32(3), 448-461. \doi{10.1109/TPAMI.2009.23}
#'
#' Kursa MB (2014). rFerns: An implementation of the random ferns method for
#' general-purpose machine learning. *Journal of Statistical Software* 61(10),
#' 1-13. \doi{10.18637/jss.v061.i10}
#' @examples
#' fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
#' fit
#' head(predict(fit, type = "scores"))          # out-of-bag scores
#' predict(fit, iris[c(1, 51, 101), ])           # classes for new rows
#' @export
ferns <- function(x, ...) UseMethod("ferns")

#' @param y Class labels: a factor (or a vector coerced with [factor()]) of
#'   length `nrow(x)` with at least two classes.
#' @param ferns Number of ferns.
#' @param depth Depth of each fern, from 1 to 16. Time and memory grow as
#'   `2^depth`.
#' @param ordered How ordered factors are split: `"subset"` (the default, as
#'   in 'rFerns') by a random level subset, `"threshold"` by a threshold on
#'   the level order. See Details.
#' @param seed Seed of the fit: a whole number. With `NULL` (the default) a
#'   seed is drawn from R's random number generator, so [set.seed()]
#'   reproduces the fit; a given `seed` leaves R's generator untouched.
#' @param nthreads Number of threads. `0` (the default, taken from
#'   `getOption("roadrunner.nthreads")` when set) uses
#'   `RcppParallel::defaultNumThreads()`. Ferns are grown in parallel and
#'   out-of-bag sums are added in fern order, so the fit does not depend on
#'   `nthreads`.
#' @rdname ferns
#' @export
ferns.default <- function(x, y, ferns = 500L, depth = 5L,
                          ordered = c("subset", "threshold"), seed = NULL,
                          nthreads = 0L, tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("ferns", tune, match.call(), environment(), x, y))
  ordered <- if (identical(ordered, c("subset", "threshold"))) "subset" else match.arg(ordered)
  px <- .ferns_columns(x, "x", ordered)
  yr <- .ferns_response(y, px$n)
  ferns <- .ferns_whole(ferns, "ferns", 1, .Machine$integer.max)
  depth <- .ferns_whole(depth, "depth", 1, 16)
  seed <- .ferns_seed(seed)
  nthreads <- .ferns_threads(nthreads)
  .ferns_fit(px, yr, ferns, depth, seed, nthreads, call = match.call(),
             ordered = ordered)
}

#' @param formula A model formula: the class on the left, predictors on the
#'   right. Only the variables are used (a term such as `a:b` adds nothing).
#' @param data A data frame (or environment) holding the formula variables.
#' @rdname ferns
#' @export
ferns.formula <- function(formula, data = NULL, ...) {
  if (is.null(data)) data <- environment(formula)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  if (attr(tt, "response") == 0L)
    stop("ferns: the formula needs a class on the left-hand side.", call. = FALSE)
  y <- stats::model.response(mf)
  x <- mf[-1L]
  attr(x, "terms") <- NULL
  fit <- ferns.default(x, y, ...)
  fit$call <- match.call()
  fit$terms <- stats::delete.response(tt)
  fit
}

# Fit from prepared inputs. `keep_inbag = TRUE` adds the bootstrap counts
# (`inbag`, n x ferns) and the leaf class counts (`leaf_counts`, same layout
# as `leaf_scores`) to the fit.
.ferns_fit <- function(px, yr, ferns, depth, seed, nthreads, call = NULL,
                       keep_inbag = FALSE, ordered = "subset") {
  classes <- yr$classes
  # the engine returns the score arrays and factors with their attributes set
  eng <- ferns_fit_cpp(px$data, px$kind, px$nlev, px$na, yr$y, classes, ferns, depth,
                       seed, nthreads, keep_inbag)
  fit <- list(classes = classes, ferns = ferns, depth = depth, ordered = ordered,
              splits = list(var = eng$var, threshold = eng$threshold,
                            subset = eng$subset),
              leaf_scores = eng$scores, oob_scores = eng$oob, oob_n = eng$oob_n,
              oob_class = eng$oob_class, oob_error = eng$oob_error, y = eng$y,
              predictors = px$info, seed = seed,
              nthreads_used = eng$nthreads_used, call = call)
  if (keep_inbag) {
    fit$leaf_counts <- eng$counts
    fit$inbag <- eng$inbag
  }
  class(fit) <- "ferns"
  fit
}

# Describe the predictor columns for the engine: kind 0 = threshold at the
# mean of two values, 1 = threshold at one value, 2 = level subset. With
# ordered = "subset", ordered factors of at most 30 levels use level subsets.
.ferns_columns <- function(x, what, ordered = "subset") {
  is_df <- is.data.frame(x)
  if (!is_df && !(is.matrix(x) && (is.numeric(x) || is.logical(x))))
    stop("ferns: ", what, " must be a data frame or a numeric matrix.", call. = FALSE)
  d <- ferns_describe_cpp(x)
  kind <- d$kind
  nm <- if (is_df) names(x) else colnames(x)
  if (any(kind == -1L)) {
    for (j in which(kind == -1L)) x[[j]] <- factor(.subset2(x, j))
    d <- ferns_describe_cpp(x)
    kind <- d$kind
  }
  if (any(kind == -2L)) {
    j <- which(kind == -2L)[1L]
    stop(sprintf(paste0("ferns: column '%s' of %s has unsupported type '%s'; use numeric, ",
                        "integer, logical, factor, ordered or character columns."),
                 nm[j], what, class(.subset2(x, j))[1L]), call. = FALSE)
  }
  nlev <- d$nlev
  big <- kind == 2L & nlev > 30L
  if (any(big)) {
    j <- which(big)[1L]
    stop(sprintf(paste0("ferns: factor column '%s' has %d levels; at most 30 are ",
                        "allowed. Convert it to an ordered factor or merge levels."),
                 nm[j], nlev[j]), call. = FALSE)
  }
  if (ordered == "subset") {
    ord <- d$factor & kind == 1L & nlev <= 30L
    if (any(ord)) kind[ord] <- 2L
  }
  p <- length(kind)
  n <- d$n
  if (p < 1L) stop("ferns: ", what, " has no columns.", call. = FALSE)
  if (n < 1L) stop("ferns: ", what, " has no rows.", call. = FALSE)
  info <- list(names = nm, kind = kind, nlev = nlev, levels = d$levels, matrix = !is_df)
  list(data = x, kind = kind, nlev = nlev, na = d$na, n = n, info = info)
}

.ferns_response <- function(y, n) {
  if (!is.factor(y)) y <- factor(y)
  if (length(y) != n)
    stop(sprintf("ferns: length(y) (%d) must equal nrow(x) (%d).", length(y), n),
         call. = FALSE)
  if (anyNA(y)) stop("ferns: y has missing values, which are not supported.", call. = FALSE)
  classes <- levels(y)
  yi <- as.integer(y)
  used <- tabulate(yi, length(classes)) > 0L
  if (!all(used)) {
    yi <- cumsum(used)[yi]
    classes <- classes[used]
  }
  if (length(classes) < 2L)
    stop("ferns: y must have at least two classes.", call. = FALSE)
  list(y = yi, classes = classes)
}

.ferns_whole <- function(v, name, lo, hi) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) || v < lo || v > hi)
    stop(sprintf("ferns: `%s` must be a whole number from %s to %s.", name,
                 format(lo), format(hi)), call. = FALSE)
  as.integer(v)
}

.ferns_seed <- function(seed) {
  if (is.null(seed)) return(as.double(sample.int(.Machine$integer.max, 1L)))
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed != round(seed) || abs(seed) > 2^53)
    stop("ferns: `seed` must be NULL or a single whole number.", call. = FALSE)
  as.double(seed)
}

# Resolved as in plda(): 0 means getOption("roadrunner.nthreads") when set,
# else RcppParallel::defaultNumThreads().
.ferns_threads <- function(nthreads) {
  nthreads <- suppressWarnings(as.integer(nthreads))
  if (length(nthreads) != 1L || is.na(nthreads) || nthreads < 0L)
    stop("ferns: `nthreads` must be a single non-negative integer.", call. = FALSE)
  if (nthreads == 0L) {
    opt_nt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt_nt) && opt_nt > 0L) as.integer(opt_nt) else 0L
  }
  if (nthreads <= 0L) RcppParallel::defaultNumThreads() else nthreads
}

#' Predict with a random ferns fit
#'
#' @param object A `"ferns"` fit.
#' @param newdata Predictors for new rows: a data frame (or, for a fit on a
#'   matrix, a matrix) with the training columns. Columns are matched by name
#'   when the fit has column names. Factor levels are matched by label; a
#'   level not seen in training is an error. Missing values are allowed and
#'   fail every test (see [ferns()]). `NULL` (the default) returns the
#'   out-of-bag predictions for the training rows, computed during the fit.
#' @param type `"class"` for a factor of predicted classes, `"scores"` for
#'   an `n` x `C` matrix of class scores with columns in class order, or
#'   `"prob"` for an `n` x `C` matrix of class probabilities. For new
#'   rows the scores are means over all ferns; out-of-bag scores are sums over
#'   the ferns for which the row was out of bag (`NA` for a row never out of
#'   bag). See [ferns()].
#' @param calibration For `type = "prob"`, how scores become probabilities:
#'   `"logistic"` (the default) or `"isotonic"`. See the Probabilities section.
#' @param ... Ignored.
#' @return A factor of classes, or a numeric matrix of scores or of
#'   probabilities.
#' @section Probabilities:
#' Fern scores are log ratios, not probabilities, and exponentiating them
#' treats the ferns as independent, which gives probabilities very close to 0
#' and 1. `type = "prob"` calibrates the scores instead, on the out-of-bag
#' scores of the training rows (divided by the number of ferns behind each, to
#' put them on the scale of new-row scores), which come from ferns that did
#' not see the row. Nothing is added to the fit: the calibration is computed
#' from `oob_scores`, `oob_n` and `y` when `predict()` is called.
#'
#' With two classes the difference of the two scores is calibrated against
#' the class. With more, each class's score minus the largest of the others is
#' calibrated against that class and the rows are rescaled to sum to one.
#' `"logistic"` fits a logistic curve with an intercept and a slope (Platt
#' 1999); `"isotonic"` fits a non-decreasing step function (Zadrozny and Elkan
#' 2002), which follows the data more closely, needs more rows, and is
#' interpolated linearly between its steps. Both stay strictly between 0 and
#' 1, and neither reverses the order of the scores: the logistic slope is
#' held at zero or above, so out-of-bag scores that point the wrong way give
#' the class share for every row, not a reversed curve.
#'
#' The scores remove each class's share of the sample and the calibration puts
#' it back, so with unbalanced classes the most probable class can differ from
#' `type = "class"`, which is the class with the largest score. Out-of-bag
#' scores use about a third of the ferns and are noisier than new-row scores,
#' which makes the probabilities for new rows slightly conservative. With no
#' `newdata` the out-of-bag rows are calibrated on themselves, which matters
#' little for `"logistic"` (two parameters) and more for `"isotonic"`; rows
#' never out of bag get `NA`.
#' @references
#' Platt, J. (1999). Probabilistic outputs for support vector machines and
#' comparisons to regularized likelihood methods. In *Advances in Large Margin
#' Classifiers*, 61-74. MIT Press.
#'
#' Zadrozny, B. and Elkan, C. (2002). Transforming classifier scores into
#' accurate multiclass probability estimates. *Proceedings of KDD*, 694-699.
#' @details Prediction for new rows runs on the number of threads of the fit
#'   (`object$nthreads_used`); the result does not depend on it.
#' @examples
#' fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
#' table(predict(fit), iris$Species)              # out of bag
#' predict(fit, iris[1:3, ], type = "scores")
#' predict(fit, iris[c(1, 51, 101), ], type = "prob")
#' @export
predict.ferns <- function(object, newdata = NULL, type = c("class", "scores", "prob"),
                          calibration = c("logistic", "isotonic"), ...) {
  type <- if (identical(type, "scores")) "scores" else if (identical(type, c("class", "scores", "prob")))
    "class" else match.arg(type)
  if (type == "prob") return(.ferns_prob(object, newdata, match.arg(calibration)))
  if (is.null(newdata))
    return(if (type == "scores") object$oob_scores else object$oob_class)
  xd <- .ferns_newdata(object, newdata)
  ferns_predict_cpp(xd, object$predictors$kind, object$splits$var,
                    object$splits$threshold, object$splits$subset,
                    object$leaf_scores, object$classes, object$nthreads_used,
                    type == "class")
}

# Class probabilities: the scores are calibrated on the out-of-bag scores of the
# training rows, which no fern that contributes to them has seen.
.ferns_prob <- function(object, newdata, calibration) {
  classes <- object$classes
  C <- length(classes)
  oob_n <- object$oob_n
  ok <- oob_n > 0L
  if (!any(ok))
    stop("ferns: type = \"prob\" needs training rows that are out of bag; this fit has none.",
         call. = FALSE)
  # out-of-bag scores are sums over the ferns that did not draw the row;
  # new-row scores are means over all ferns: put both on the mean scale
  s_oob <- object$oob_scores[ok, , drop = FALSE] / oob_n[ok]
  y <- as.integer(object$y)[ok]
  if (is.null(newdata)) {
    s_new <- object$oob_scores / oob_n
    s_new[!ok, ] <- NA_real_
  } else {
    s_new <- predict.ferns(object, newdata, type = "scores")
  }
  cal <- if (calibration == "logistic") .ferns_cal_logistic else .ferns_cal_isotonic
  if (C == 2L) {
    p2 <- cal(s_oob[, 2L] - s_oob[, 1L], y == 2L, s_new[, 2L] - s_new[, 1L])
    prob <- cbind(1 - p2, p2)
  } else {
    m_oob <- .ferns_margin(s_oob)
    m_new <- .ferns_margin(s_new)
    prob <- matrix(0, nrow(s_new), C)
    for (k in seq_len(C)) prob[, k] <- cal(m_oob[, k], y == k, m_new[, k])
    prob <- prob / rowSums(prob)
  }
  dimnames(prob) <- list(rownames(s_new), classes)
  prob
}

# Each class's score minus the largest score among the other classes.
.ferns_margin <- function(s) {
  m <- s
  for (k in seq_len(ncol(s))) m[, k] <- s[, k] - do.call(pmax, as.data.frame(s[, -k, drop = FALSE]))
  m
}

# Platt scaling: logistic regression of the class indicator on the margin,
# with Platt's smoothed targets, so that perfectly separated margins still
# give a finite fit, and with the slope held at zero or above. Newton steps
# with halving on two parameters.
.ferns_cal_logistic <- function(m, pos, m_new) {
  n1 <- sum(pos)
  n0 <- length(pos) - n1
  t <- ifelse(pos, (n1 + 1) / (n1 + 2), 1 / (n0 + 2))
  sc <- stats::sd(m)
  if (!is.finite(sc) || sc <= 0) return(rep(mean(t), length(m_new)) + 0 * m_new)
  ctr <- mean(m)
  z <- (m - ctr) / sc
  nll <- function(b) {
    eta <- b[1L] + b[2L] * z
    sum(log1p(exp(-abs(eta))) + pmax(eta, 0) - t * eta)
  }
  b <- c(stats::qlogis(mean(t)), 0)
  f <- nll(b)
  for (it in seq_len(100L)) {
    p <- stats::plogis(b[1L] + b[2L] * z)
    w <- pmax(p * (1 - p), 1e-12)
    g <- c(sum(p - t), sum((p - t) * z))
    h <- matrix(c(sum(w), sum(w * z), sum(w * z), sum(w * z * z)), 2L)
    step <- tryCatch(solve(h, g), error = function(e) g / max(h[1L, 1L], h[2L, 2L]))
    lam <- 1
    repeat {
      b_new <- b - lam * step
      f_new <- nll(b_new)
      if (is.finite(f_new) && f_new <= f) break
      lam <- lam / 2
      if (lam < 1e-10) break
    }
    if (lam < 1e-10) break
    done <- f - f_new < 1e-10 * (abs(f) + 1e-10)
    b <- b_new
    f <- f_new
    if (done) break
  }
  # A calibration never reverses the order of the scores: when the fitted
  # slope is negative (out-of-bag scores that point the wrong way, which
  # happens about half the time when there is no signal), the best
  # non-decreasing fit is the constant one.
  if (b[2L] < 0) b <- c(stats::qlogis(mean(t)), 0)
  stats::plogis(b[1L] + b[2L] * (m_new - ctr) / sc)
}

# Isotonic regression of the class indicator on the margin (pool adjacent
# violators), linear between the fitted points and constant beyond them. The
# result is kept inside Platt's target bounds so that it is never exactly 0 or 1.
.ferns_cal_isotonic <- function(m, pos, m_new) {
  n1 <- sum(pos)
  n0 <- length(pos) - n1
  lo <- 1 / (n0 + 2)
  hi <- (n1 + 1) / (n1 + 2)
  o <- order(m)
  yf <- stats::isoreg(m[o], as.numeric(pos[o]))$yf
  p <- if (m[o[1L]] == m[o[length(o)]]) rep(mean(yf), length(m_new)) + 0 * m_new else
    stats::approx(m[o], yf, xout = m_new, rule = 2, ties = mean)$y
  pmin(pmax(p, lo), hi)
}

# Bring newdata into the training column order and coding.
.ferns_newdata <- function(object, newdata) {
  info <- object$predictors
  if (!is.null(object$terms)) {
    newdata <- stats::model.frame(object$terms, newdata, na.action = stats::na.pass)
    attr(newdata, "terms") <- NULL
  }
  p <- length(info$kind)
  if (info$matrix && is.matrix(newdata)) {
    if (!(is.numeric(newdata) || is.logical(newdata)))
      stop("ferns: newdata must be numeric.", call. = FALSE)
    if (!is.null(info$names) && !is.null(colnames(newdata))) {
      miss <- setdiff(info$names, colnames(newdata))
      if (length(miss))
        stop("ferns: newdata is missing columns: ", paste(miss, collapse = ", "),
             call. = FALSE)
      if (!identical(colnames(newdata), info$names))
        newdata <- newdata[, info$names, drop = FALSE]
    } else if (ncol(newdata) != p) {
      stop(sprintf("ferns: newdata has %d columns; the fit has %d.", ncol(newdata), p),
           call. = FALSE)
    }
    return(newdata)
  }
  # common case: the training columns, types and levels, in order
  if (is.data.frame(newdata) && identical(names(newdata), info$names) &&
        ferns_newdata_ok_cpp(newdata, info$levels))
    return(newdata)
  if (is.matrix(newdata)) newdata <- as.data.frame(newdata)
  if (!is.data.frame(newdata))
    stop("ferns: newdata must be a data frame.", call. = FALSE)
  if (!is.null(info$names) && !identical(names(newdata), info$names)) {
    miss <- setdiff(info$names, names(newdata))
    if (length(miss))
      stop("ferns: newdata is missing columns: ", paste(miss, collapse = ", "),
           call. = FALSE)
    newdata <- newdata[info$names]
  } else if (length(newdata) != p) {
    stop(sprintf("ferns: newdata has %d columns; the fit has %d.", length(newdata), p),
         call. = FALSE)
  }
  out <- vector("list", p)
  for (j in seq_len(p)) {
    v <- .subset2(newdata, j)
    lev <- info$levels[[j]]
    nm <- if (is.null(info$names)) j else info$names[j]
    if (is.null(lev)) {
      # dates and times are numbers to the fit, so they are here too
      if (inherits(v, c("Date", "POSIXct", "difftime"))) v <- as.numeric(v)
      if (!((is.numeric(v) || is.logical(v)) && !is.factor(v)))
        stop(sprintf("ferns: newdata column '%s' must be numeric.", nm), call. = FALSE)
      out[[j]] <- v
    } else {
      if (is.logical(v) && all(is.na(v))) {
        v <- rep.int(NA_integer_, length(v))
      } else if (!(is.factor(v) && identical(levels(v), lev))) {
        if (!(is.factor(v) || is.character(v)))
          stop(sprintf("ferns: newdata column '%s' must be a factor.", nm), call. = FALSE)
        vc <- as.character(v)
        code <- match(vc, lev)
        bad <- is.na(code) & !is.na(vc)
        if (any(bad))
          stop(sprintf("ferns: newdata column '%s' has level(s) not seen in training: %s",
                       nm, paste(utils::head(unique(vc[bad]), 5L), collapse = ", ")),
               call. = FALSE)
        v <- code
      }
      out[[j]] <- v
    }
  }
  out
}

#' Print a random ferns fit
#'
#' @param x A `"ferns"` fit.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.ferns <- function(x, ...) {
  cat("Random ferns: ", x$ferns, " ferns of depth ", x$depth, ", ",
      length(x$classes), " classes\n", sep = "")
  never <- sum(x$oob_n == 0L)
  cat(sprintf("OOB error: %.2f%%", 100 * x$oob_error))
  if (never > 0L) cat(sprintf(" (%d rows never out of bag)", never))
  cat("\n")
  invisible(x)
}

#' Summarise a random ferns fit
#'
#' @param object A `"ferns"` fit.
#' @param ... Ignored.
#' @return An object of class `"summary.ferns"` with the out-of-bag confusion
#'   matrix (`confusion`), per-class out-of-bag error (`class_error`), class
#'   counts and the fit settings.
#' @examples
#' fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
#' summary(fit)
#' @export
summary.ferns <- function(object, ...) {
  conf <- table(predicted = object$oob_class, true = object$y)
  class_error <- 1 - diag(conf) / colSums(conf)
  structure(list(call = object$call, ferns = object$ferns, depth = object$depth,
                 classes = object$classes, counts = table(object$y),
                 predictors = length(object$predictors$kind),
                 oob_error = object$oob_error, class_error = class_error,
                 confusion = conf, never_oob = sum(object$oob_n == 0L)),
            class = "summary.ferns")
}

#' @rdname summary.ferns
#' @param x A `"summary.ferns"` object.
#' @export
print.summary.ferns <- function(x, ...) {
  cat("Random ferns: ", x$ferns, " ferns of depth ", x$depth, " on ",
      x$predictors, " predictors\n", sep = "")
  cat("Rows per class:\n")
  print(x$counts)
  cat(sprintf("\nOOB error: %.2f%%", 100 * x$oob_error))
  if (x$never_oob > 0L) cat(sprintf(" (%d rows never out of bag)", x$never_oob))
  cat("\nOOB error by class:\n")
  print(round(x$class_error, 4))
  cat("\nOOB confusion matrix:\n")
  print(x$confusion)
  invisible(x)
}
