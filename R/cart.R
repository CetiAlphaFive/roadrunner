# cart -- a single classification tree (CART)
#
# File layout:
#   1. cart()            -- S3 generic
#   2. cart.formula()    -- model frame -> predictors kept as columns (factors
#                           stay factors; no model matrix)
#   3. cart.default()    -- main entry: validation, NA handling, one call to
#                           the C++ engine (src/cart.cpp), node table
#   4. predict / print / summary methods
#
# Conventions:
#   - Predictors reach the engine as a list of columns (numeric columns as
#     doubles, factor columns as their integer codes) or, for a numeric
#     matrix, as the matrix itself. Column kinds: 0 numeric, 1 ordered,
#     2 unordered factor.
#   - The engine works on the observed classes only; empty levels of `y` are
#     put back as zero columns in the counts and probabilities.
#   - No random numbers anywhere: the tree is a deterministic function of the
#     data and the controls, byte-identical for any `nthreads`.

#' Classification tree (CART)
#'
#' Grows a binary classification tree by recursive partitioning (Breiman,
#' Friedman, Olshen and Stone 1984) and prunes it by cost complexity at the
#' complexity parameter `cp`. The rules are those of `rpart(method = "class")`
#' with its defaults for classification: splits are chosen by the Gini index,
#' the class priors are the observed class frequencies and all
#' misclassification losses are equal, so a node's class probabilities are its
#' class proportions and its risk is the number of training observations it
#' misclassifies. On complete data `cart()` grows the same tree as
#' `rpart::rpart(method = "class")` with the same `cp`, `minsplit`,
#' `minbucket` and `maxdepth`, apart from rare cases described under Ties in
#' Details.
#'
#' Predictors may be numeric (or logical), ordered factors or unordered
#' factors (character columns are treated as unordered factors). A numeric
#' predictor is split at the midpoint between two adjacent distinct values; an
#' ordered factor is split between two adjacent levels present in the node;
#' an unordered factor is split into two sets of levels. With two classes the
#' levels are ordered by their class proportion and only the ordered splits
#' are searched, which finds the best subset (Breiman et al. 1984); with three
#' or more classes every subset is tried, which is limited to factors with at
#' most 30 levels.
#'
#' **Stopping and pruning.** A node is split only if it holds at least
#' `minsplit` observations, its depth is below `maxdepth` (the root has depth
#' 0), and a split exists that leaves at least `minbucket` observations on
#' each side and lowers the Gini impurity. The tree is then pruned at the
#' scaled complexity parameter: with risk \eqn{R} the number misclassified,
#' a split survives only if its subtree lowers the risk by more than
#' `cp * R(root)` per split, so `cp = 1` always gives the root alone and
#' `cp = 0` keeps every split that lowers the risk at all (a negative `cp`
#' also keeps splits that lower only the impurity). As in rpart, this pruning
#' is done while the tree grows: a node's complexity is the risk decrease per
#' split of its subtree, counting as a leaf any child whose own complexity is
#' smaller.
#'
#' **Which side goes left.** The side whose mean class index (classes
#' numbered in level order) is smaller is the left child. Node numbers follow
#' rpart: the root is 1 and the children of node \eqn{k} are \eqn{2k} (left)
#' and \eqn{2k+1} (right).
#'
#' **Ties.** Between equally good splits the earlier predictor (column order)
#' wins and, within a numeric or ordered predictor, the smaller split point.
#' Split scores are compared exactly, so mathematically equal splits are
#' recognised as ties. rpart compares the same scores in floating point, and
#' in a small fraction of exact ties its rounding favours a later candidate;
#' those trees then differ from rpart's below the tied node. Separately, in a
#' few trees with very small nodes (`minbucket = 1`) rpart prunes a subtree
#' that the rule above keeps.
#'
#' **Missing values.** Surrogate splits are not implemented. Missing
#' predictor values are handled by `na.action` before the tree is grown:
#' `"impute"` (default) replaces a missing numeric value with its column
#' median and a missing factor value with the column's most frequent level
#' (both stored on the fit and reapplied by [predict.cart()]); `"omit"` drops
#' incomplete rows. Either way a warning is given. `NaN` and infinite values
#' are an error, and so is a missing class label.
#'
#' @param x A data frame of predictors, a numeric (or logical) matrix, or a
#'   formula for the formula method.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... For the formula method, arguments passed to `cart.default()`.
#'   Unknown arguments are an error.
#' @return An object of class `"cart"`: a list with
#'   \describe{
#'     \item{`frame`}{The tree, one row per node in depth-first order:
#'       `node` (node number), `var` (split variable, `"<leaf>"` for a leaf),
#'       `n`, `loss` (observations misclassified), `yval` (predicted class),
#'       `left` and `right` (the rules sending observations to the left and
#'       right child: `"< c"` / `">= c"` for a numeric split, otherwise the
#'       comma-separated levels), `cut` (numeric split point, else `NA`),
#'       `improve` (Gini improvement, \eqn{n} times the impurity decrease),
#'       and the matrices `counts` and `prob` (class counts and proportions,
#'       one column per class).}
#'     \item{`classes`}{The class labels (levels of `y`).}
#'     \item{`where`}{The row of `frame` (leaf) of each training
#'       observation used in the fit.}
#'     \item{`control`}{`cp`, `minsplit`, `minbucket`, `maxdepth`.}
#'   }
#'   and the information `predict()` needs.
#' @references
#' Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
#' *Classification and Regression Trees*. Wadsworth.
#'
#' Therneau, T. M. and Atkinson, E. J. *An Introduction to Recursive
#' Partitioning Using the RPART Routines*. Vignette of the rpart package.
#' @examples
#' fit <- cart(Species ~ ., data = iris)
#' fit
#' head(predict(fit, iris))
#' table(predict(fit, iris, type = "class"), iris$Species)
#'
#' # x / y interface, a smaller cp grows a larger tree
#' fit2 <- cart(iris[1:4], iris$Species, cp = 0.001, minbucket = 3)
#' fit2$frame[, c("node", "var", "n", "yval", "left", "right")]
#' @export
cart <- function(x, ...) UseMethod("cart")

#' @param formula A model formula with the class labels on the left. The
#'   right-hand side lists the predictors (interactions are not used; `.`
#'   means all other columns of `data`).
#' @param data A data frame containing the formula variables.
#' @rdname cart
#' @export
cart.formula <- function(formula, data = NULL, ...) {
  if (is.null(data)) data <- environment(formula)
  # na.pass keeps incomplete rows: missing predictors are handled by
  # cart.default()'s na.action, a missing label is an error there.
  mf <- .cart_model_frame(formula, data)
  tt <- attr(mf, "terms")
  ri <- attr(tt, "response")
  if (!ri) stop("cart: the formula needs the class labels on the left-hand side.", call. = FALSE)
  if (length(attr(tt, "offset")))
    stop("cart: offset() terms are not supported.", call. = FALSE)
  x <- mf[-ri]
  if (!length(x)) stop("cart: the formula has no predictors.", call. = FALSE)
  fit <- cart.default(x, mf[[ri]], ...)
  fit$call <- match.call()
  fit$call[[1L]] <- as.name("cart")
  fit$terms <- tt
  fit
}

#' @param y Class labels, a factor (or a vector coerced with [factor()]) of
#'   length `nrow(x)`. Empty levels are kept as classes with zero
#'   probability.
#' @param cp Complexity parameter: a split is kept only if it lowers the
#'   training misclassification count by more than `cp` times that of the
#'   root, per split. Default `0.01`.
#' @param minsplit Smallest node that is split. Default `20`. If only
#'   `minbucket` is given, `minsplit` is `3 * minbucket`.
#' @param minbucket Smallest number of observations in a child.
#'   Default `round(minsplit / 3)`.
#' @param maxdepth Largest depth of any node, the root counted as depth 0;
#'   at most 30. Default `30`.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param nthreads Maximum number of threads for the initial sort and for the split search
#'   and partition at large nodes (one thread per about 8 000 node cells,
#'   observations times predictors, so small nodes stay serial) and for
#'   prediction on 20 000 rows or more. `0` (default) means
#'   `getOption("roadrunner.nthreads")` when set, else
#'   `RcppParallel::defaultNumThreads()`. The tree is byte-identical for any
#'   value.
#' @rdname cart
#' @export
cart.default <- function(x, y, cp = 0.01, minsplit = 20L,
                         minbucket = round(minsplit / 3), maxdepth = 30L,
                         na.action = c("impute", "omit"), nthreads = 0L, tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("cart", tune, match.call(), environment(), x, y))
  if (...length())
    stop("cart: unused argument(s): ", paste(names(list(...)), collapse = ", "), call. = FALSE)
  if (missing(minsplit) && !missing(minbucket)) minsplit <- minbucket * 3
  na.action <- match.arg(na.action)
  ctl <- .cart_control(cp, minsplit, minbucket, maxdepth)
  nthreads <- .cart_threads(nthreads)
  px <- if (is.data.frame(x)) cart_prep_cpp(x)
  if (is.null(px)) px <- .cart_x(x)
  if (!is.factor(y)) y <- factor(y)
  if (length(y) != px$n)
    stop("cart: length(y) (", length(y), ") must equal nrow(x) (", px$n, ").", call. = FALSE)
  if (anyNA(y))
    stop("cart: `y` contains missing class labels (NA). Remove those rows before fitting.", call. = FALSE)
  na_medians <- NULL
  na_modes <- NULL
  if (px$anyna) {
    na_res <- .cart_na_fit(px, y, na.action)
    px <- na_res$px
    y <- na_res$y
    na_medians <- na_res$na.medians
    na_modes <- na_res$na.modes
  }
  n <- length(y)
  if (n < 1L) stop("cart: no observations.", call. = FALSE)
  classes <- levels(y)
  K <- length(classes)
  yc <- as.integer(y)
  seen <- which(tabulate(yc, K) > 0L)
  if (length(seen) < K) yc <- match(yc, seen)
  if (length(seen) > 2L) {
    for (j in which(px$type == 2L & px$nlev > 30L))
      if (sum(tabulate(px$xs[[j]], px$nlev[j]) > 0L) > 30L)
        stop("cart: factor `", px$names[j], "` has more than 30 levels; with three or more",
             " classes every subset of levels is searched, which is limited to 30 levels.",
             call. = FALSE)
  }

  # the engine returns the tree, the node table and the training leaves
  eng <- cart_fit_cpp(px$xs, px$type, px$nlev, yc, length(seen), ctl$cp,
                      ctl$minsplit, ctl$minbucket, ctl$maxdepth, nthreads,
                      px$names, px$levels, classes, seen)
  frame <- eng$frame
  if (length(eng$todo)) frame <- .cart_level_labels(frame, eng$tree, px, eng$todo)
  cl <- match.call()
  cl[[1L]] <- as.name("cart")
  fit <- list(
    frame = frame,
    classes = classes,
    where = eng$where,
    control = ctl,
    tree = eng$tree,
    prob = eng$prob,
    yval = eng$yval,
    xinfo = px[c("names", "type", "nlev", "levels", "matrix")],
    na.action = na.action,
    na.medians = na_medians,
    na.modes = na_modes,
    nthreads = nthreads,
    call = cl
  )
  class(fit) <- "cart"
  fit
}

# ---- fit-time helpers --------------------------------------------------------

# The model frame of `formula` in `data` with na.pass. When every variable of
# the formula is a plain column name of the data frame `data` the frame is
# assembled directly (the same columns, and the terms with the same
# "predvars" and "dataClasses" attributes as model.frame() gives them);
# anything else goes through model.frame().
.cart_model_frame <- function(formula, data) {
  if (is.data.frame(data)) {
    tt <- stats::terms(formula, data = data)
    vars <- attr(tt, "variables")
    nm <- vapply(as.list(vars)[-1L], function(v) if (is.name(v)) as.character(v) else "", "")
    if (length(nm) && all(nzchar(nm)) && !anyDuplicated(nm) && all(nm %in% names(data))) {
      mf <- .subset(data, nm)
      attr(tt, "predvars") <- vars
      dc <- cart_mfclass_cpp(mf)
      for (j in which(!nzchar(dc))) dc[[j]] <- stats::.MFclass(mf[[j]])
      attr(tt, "dataClasses") <- dc
      attr(mf, "row.names") <- .set_row_names(length(mf[[1L]]))
      attr(mf, "terms") <- tt
      class(mf) <- "data.frame"
      return(mf)
    }
  }
  stats::model.frame(formula, data, na.action = stats::na.pass)
}

.cart_control <- function(cp, minsplit, minbucket, maxdepth) {
  whole <- function(v, nm, lo, hi = Inf) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) || v < lo || v > hi)
      stop(sprintf("cart: `%s` must be a whole number in [%s, %s].", nm, lo, hi), call. = FALSE)
    as.integer(v)
  }
  if (!is.numeric(cp) || length(cp) != 1L || !is.finite(cp))
    stop("cart: `cp` must be a single finite number.", call. = FALSE)
  list(cp = as.double(cp), minsplit = whole(minsplit, "minsplit", 1L, .Machine$integer.max),
       minbucket = whole(minbucket, "minbucket", 1L, .Machine$integer.max),
       maxdepth = whole(maxdepth, "maxdepth", 0L, 30L))
}

# Thread count resolved as in plda.default(): 0 means the package default.
.cart_threads <- function(nthreads) {
  if (!is.numeric(nthreads) || length(nthreads) != 1L || is.na(nthreads) || nthreads < 0)
    stop("cart: `nthreads` must be a single non-negative integer.", call. = FALSE)
  nthreads <- as.integer(nthreads)
  if (nthreads == 0L) {
    opt_nt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt_nt) && opt_nt > 0L) as.integer(opt_nt) else 0L
  }
  if (nthreads <= 0L) RcppParallel::defaultNumThreads() else nthreads
}

# Predictors as the engine wants them: `xs` (list of columns or a numeric
# matrix), `type` (0 numeric, 1 ordered, 2 unordered), `nlev`, `levels`.
.cart_x <- function(x) {
  if (is.matrix(x) && (is.numeric(x) || is.logical(x))) {
    p <- ncol(x)
    if (!p) stop("cart: `x` has no columns.", call. = FALSE)
    nm <- colnames(x)
    if (is.null(nm)) nm <- paste0("V", seq_len(p))
    if (!is.double(x)) storage.mode(x) <- "double"
    return(list(xs = x, n = nrow(x), type = integer(p), nlev = integer(p),
                levels = vector("list", p), names = nm, matrix = TRUE, anyna = anyNA(x)))
  }
  if (!is.data.frame(x))
    stop("cart: `x` must be a data frame or a numeric matrix.", call. = FALSE)
  p <- length(x)
  if (!p) stop("cart: `x` has no columns.", call. = FALSE)
  nm <- names(x)
  if (anyDuplicated(nm) || any(!nzchar(nm)))
    stop("cart: the columns of `x` need distinct, non-empty names.", call. = FALSE)
  x <- unclass(x)
  xs <- vector("list", p)
  type <- integer(p)
  nlev <- integer(p)
  lev <- vector("list", p)
  anyna <- FALSE
  for (j in seq_len(p)) {
    v <- x[[j]]
    if (!is.null(dim(v)))
      stop("cart: column `", nm[j], "` is a matrix; give its columns separately.", call. = FALSE)
    if (is.character(v)) v <- factor(v)
    if (is.factor(v)) {
      type[j] <- if (is.ordered(v)) 1L else 2L
      lev[[j]] <- levels(v)
      nlev[j] <- length(lev[[j]])
      v <- as.integer(v)
    } else if (is.numeric(v) || is.logical(v)) {
      if (!is.double(v)) v <- as.double(v)
    } else {
      stop("cart: column `", nm[j], "` has unsupported type ", class(v)[1L], ".", call. = FALSE)
    }
    if (anyNA(v)) anyna <- TRUE
    xs[[j]] <- v
  }
  list(xs = xs, n = length(xs[[1L]]), type = type, nlev = nlev, levels = lev,
       names = nm, matrix = FALSE, anyna = anyna)
}

# Missing predictor values before the fit: numeric columns through the shared
# helpers (median impute / omit), factor columns by their most frequent level
# or by dropping the rows.
.cart_na_fit <- function(px, y, na.action) {
  na_medians <- NULL
  na_modes <- NULL
  if (px$matrix) {
    res <- .rr_na_action_x(px$xs, y = y, na.action = na.action, prefix = "cart", min_rows = 2L)
    px$xs <- res$x
    return(list(px = px, y = res$y, na.medians = res$na.medians, na.modes = NULL))
  }
  num <- px$type == 0L
  if (any(num)) {
    for (j in which(num))
      if (any(is.nan(px$xs[[j]])) || any(is.infinite(px$xs[[j]])))
        stop("cart: x contains NaN or +/-Inf values; aborting fit.",
             " (NA is handled via `na.action`; NaN / Inf are not.)", call. = FALSE)
    df <- structure(px$xs[num], names = px$names[num], row.names = c(NA, -px$n),
                    class = "data.frame")
    res <- .rr_na_df_x(df, na.action = na.action, prefix = "cart", min_rows = 2L)
    if (!is.null(res$keep)) {
      px$xs <- lapply(px$xs, function(v) v[res$keep])
      y <- y[res$keep]
      px$n <- length(y)
    } else {
      px$xs[num] <- unclass(res$df)
    }
    na_medians <- res$na.medians
  }
  fac <- which(px$type > 0L)
  fac <- fac[vapply(px$xs[fac], anyNA, logical(1L))]
  if (na.action == "impute") {
    # A fit that imputes anything stores a fill value for every predictor.
    if (is.null(na_medians) && any(num)) {
      na_medians <- vapply(px$xs[num], stats::median, numeric(1L))
      names(na_medians) <- px$names[num]
    }
    fill <- which(px$type > 0L)
    if (length(fill)) {
      na_modes <- vapply(fill, function(j) {
        tab <- tabulate(px$xs[[j]], px$nlev[j])
        if (!any(tab > 0L))
          stop("cart: na.action='impute' but factor column `", px$names[j],
               "` is entirely NA. Drop the column or pass na.action='omit'.", call. = FALSE)
        px$levels[[j]][which.max(tab)]
      }, character(1L))
      names(na_modes) <- px$names[fill]
    }
  }
  if (length(fac)) {
    if (na.action == "impute") {
      n_na <- 0L
      for (j in fac) {
        v <- px$xs[[j]]
        miss <- is.na(v)
        n_na <- n_na + sum(miss)
        v[miss] <- match(na_modes[[px$names[j]]], px$levels[[j]])
        px$xs[[j]] <- v
      }
      warning("Missing values in X: imputed ", n_na, " NA value(s) in factor column(s) with the",
              " most frequent level. The levels are stored and reapplied at predict().",
              call. = FALSE)
    } else {
      keep <- !Reduce(`|`, lapply(px$xs[fac], is.na))
      warning("Missing values in X: dropped ", sum(!keep), " incomplete row(s) (factor columns).",
              call. = FALSE)
      px$xs <- lapply(px$xs, function(v) v[keep])
      y <- y[keep]
      px$n <- length(y)
      if (px$n < 2L)
        stop("cart: na.action='omit' left fewer than 2 rows; aborting.", call. = FALSE)
    }
  }
  list(px = px, y = y, na.medians = na_medians, na.modes = na_modes)
}

# Level-set labels of the factor splits in rows `todo` of the node table (the
# engine makes them itself when the levels are ASCII).
.cart_level_labels <- function(frame, tree, px, todo) {
  for (i in todo) {
    j <- tree$var[i]
    tab <- tree$cat[tree$catoff[i] - 1L + seq_len(px$nlev[j])]
    frame$left[i] <- paste(px$levels[[j]][tab == 1L], collapse = ",")
    frame$right[i] <- paste(px$levels[[j]][tab == 3L], collapse = ",")
  }
  frame
}

# ---- predict -----------------------------------------------------------------

#' Predict from a classification tree
#'
#' Drops each row of `newdata` down the tree. An observation whose level of
#' an unordered factor did not occur in a node's training data (so the node's
#' split does not place it) stops at that node and gets that node's
#' prediction, as in rpart. Levels never seen in training are an error.
#'
#' Missing values in `newdata`: if the fit stored imputation values
#' (`na.action = "impute"` with missing values in training) they are filled
#' in; otherwise the rows with missing values get `NA` predictions. Either way
#' a warning is given.
#'
#' @param object A `"cart"` fit.
#' @param newdata A data frame (or, for a matrix fit, a matrix) with the
#'   predictor columns, matched by name (by position for a matrix without
#'   column names). If missing, the predictions for the training rows are
#'   returned.
#' @param type `"prob"` (default): an `n x K` matrix of class probabilities,
#'   columns in level order; `"class"`: a factor of predicted classes.
#' @param ... Ignored.
#' @return A matrix (`type = "prob"`) or a factor (`type = "class"`).
#' @examples
#' fit <- cart(Species ~ ., data = iris)
#' predict(fit, iris[c(1, 51, 101), ])
#' predict(fit, iris[c(1, 51, 101), ], type = "class")
#' @export
predict.cart <- function(object, newdata, type = c("prob", "class"), ...) {
  type <- match.arg(type)
  mask <- NULL
  if (missing(newdata) || is.null(newdata)) {
    rows <- object$where
  } else {
    xi <- object$xinfo
    rows <- NULL
    # data frame whose predictor columns can be used as they are: no copies
    if (!xi$matrix && is.data.frame(newdata) && all(xi$names %in% names(newdata)) &&
        (is.null(object$terms) || .cart_plain_terms(object$terms)))
      rows <- cart_predict_df_cpp(object$tree, .subset(newdata, xi$names), xi$type, xi$nlev,
                                  xi$levels, object$nthreads)
    if (is.null(rows)) {
      nd <- .cart_newdata(object, newdata)
      rows <- cart_predict_cpp(object$tree, nd$xs, xi$type, xi$nlev, nd$n, object$nthreads)
      mask <- nd$mask
    }
  }
  if (type == "prob") {
    out <- object$prob[rows, , drop = FALSE]
    if (any(mask)) out[mask, ] <- NA_real_
  } else {
    cls <- object$yval[rows]
    if (any(mask)) cls[mask] <- NA_integer_
    attr(cls, "levels") <- object$classes
    class(cls) <- "factor"
    out <- cls
  }
  out
}

# TRUE if every predictor variable of the terms is a plain name.
.cart_plain_terms <- function(tt) {
  vars <- as.list(attr(tt, "variables"))[-1L]
  ri <- attr(tt, "response")
  if (ri) vars <- vars[-ri]
  all(vapply(vars, is.name, NA))
}

# newdata -> engine columns in the training order, with the stored NA rule.
.cart_newdata <- function(object, newdata) {
  xi <- object$xinfo
  p <- length(xi$names)
  if (!is.null(object$terms)) {
    # plain column names: the predictors are the columns themselves, as
    # model.frame() would return them
    plain <- is.data.frame(newdata) && .cart_plain_terms(object$terms) && all(xi$names %in% names(newdata))
    if (!plain)
      newdata <- stats::model.frame(stats::delete.response(object$terms), as.data.frame(newdata),
                                    na.action = stats::na.pass)
  }
  if (xi$matrix) {
    xn <- if (is.data.frame(newdata)) as.matrix(newdata) else newdata
    if (!is.matrix(xn)) stop("cart: `newdata` must be a matrix or a data frame.", call. = FALSE)
    if (!is.null(colnames(xn)) && all(xi$names %in% colnames(xn))) {
      xn <- xn[, xi$names, drop = FALSE]
    } else if (ncol(xn) != p) {
      stop("cart: `newdata` must have the ", p, " predictor columns of the fit.", call. = FALSE)
    }
    if (!(is.numeric(xn) || is.logical(xn)))
      stop("cart: `newdata` must be numeric for a fit on a numeric matrix.", call. = FALSE)
    if (!is.double(xn)) storage.mode(xn) <- "double"
    mask <- NULL
    if (anyNA(xn)) {
      res <- .rr_na_impute_newdata(xn, object$na.medians, prefix = "cart")
      xn <- res$x
      mask <- res$na_rows_mask
    }
    return(list(xs = xn, n = nrow(xn), mask = mask))
  }
  if (is.matrix(newdata)) newdata <- as.data.frame(newdata)
  if (!is.data.frame(newdata)) stop("cart: `newdata` must be a data frame.", call. = FALSE)
  nd <- unclass(newdata)
  if (!all(xi$names %in% names(nd)))
    stop("cart: newdata is missing columns: ",
         paste(setdiff(xi$names, names(nd)), collapse = ", "), call. = FALSE)
  nd <- nd[xi$names]
  n <- length(nd[[1L]])
  mask <- NULL
  n_imp <- 0L
  for (j in seq_len(p)) {
    v <- nd[[j]]
    nmj <- xi$names[j]
    if (xi$type[j] == 0L) {
      if (is.factor(v) || is.character(v))
        stop("cart: newdata column ", nmj, " must be numeric.", call. = FALSE)
      v <- as.double(v)
      fill <- object$na.medians[nmj]
    } else {
      lev <- xi$levels[[j]]
      if (!(is.factor(v) && identical(levels(v), lev))) {
        ch <- as.character(v)
        v <- match(ch, lev)
        if (any(!is.na(ch) & is.na(v)))
          stop("cart: out-of-vocabulary factor level(s) in newdata column ", nmj, ".", call. = FALSE)
      } else {
        v <- as.integer(v)
      }
      fill <- if (is.null(object$na.modes)) NULL else match(object$na.modes[nmj], lev)
    }
    miss <- is.na(v)
    if (any(miss)) {
      if (length(fill) == 1L && !is.na(fill)) {
        v[miss] <- fill
        n_imp <- n_imp + 1L
      } else {
        mask <- if (is.null(mask)) miss else mask | miss
        v[miss] <- if (xi$type[j] == 0L) 0 else 1L
      }
    }
    nd[[j]] <- v
  }
  if (n_imp)
    warning("Missing values in newdata: imputed with the values stored from training.", call. = FALSE)
  if (!is.null(mask))
    warning("Missing values in newdata with no stored imputation value; the affected ", sum(mask),
            " row(s) will return NA predictions.", call. = FALSE)
  list(xs = nd, n = n, mask = mask)
}

# ---- print / summary ---------------------------------------------------------

#' Print a classification tree
#'
#' One line per node, indented by depth: node number, the rule that leads to
#' it, the number of training observations, the number misclassified, the
#' predicted class and the class probabilities; `*` marks a leaf.
#'
#' @param x A `"cart"` fit.
#' @param digits Significant digits for the probabilities.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @examples
#' cart(Species ~ ., data = iris)
#' @export
print.cart <- function(x, digits = 3L, ...) {
  fr <- x$frame
  nn <- nrow(fr)
  cat("Classification tree (CART): ", fr$n[1L], " observations, ",
      length(x$classes), " classes, ", sum(fr$var == "<leaf>"), " leaves\n", sep = "")
  ctl <- x$control
  cat("cp = ", format(ctl$cp), ", minsplit = ", ctl$minsplit, ", minbucket = ", ctl$minbucket,
      ", maxdepth = ", ctl$maxdepth, "\n\n", sep = "")
  cat("node) rule, n, misclassified, class, (class probabilities); * = leaf\n\n")
  node <- fr$node
  parent <- match(node %/% 2L, node)
  rule <- rep("root", nn)
  for (i in seq_len(nn)[-1L]) {
    pi <- parent[i]
    lab <- if (node[i] %% 2L == 0L) fr$left[pi] else fr$right[pi]
    rule[i] <- if (is.na(fr$cut[pi]))
      paste0(fr$var[pi], " = ", lab) else paste0(fr$var[pi], " ", lab)
  }
  depth <- floor(log2(node))
  pr <- apply(fr$prob, 1L, function(r) paste(formatC(r, digits = digits, format = "f"), collapse = " "))
  lines <- paste0(strrep("  ", depth), node, ") ", rule, " ", fr$n, " ", fr$loss, " ",
                  as.character(fr$yval), " (", pr, ")", ifelse(fr$var == "<leaf>", " *", ""))
  cat(lines, sep = "\n")
  invisible(x)
}

#' Summarise a classification tree
#'
#' @param object A `"cart"` fit.
#' @param ... Ignored.
#' @return An object of class `"summary.cart"`: the call, the number of
#'   observations, the class counts at the root, the controls, the numbers of
#'   splits and leaves, the depth, the training misclassification rate, and a
#'   table of the split variables (number of splits and total Gini
#'   improvement).
#' @examples
#' summary(cart(Species ~ ., data = iris))
#' @export
summary.cart <- function(object, ...) {
  fr <- object$frame
  int <- fr$var != "<leaf>"
  vars <- NULL
  if (any(int)) {
    imp <- tapply(fr$improve[int], fr$var[int], sum)
    cnt <- tapply(fr$improve[int], fr$var[int], length)
    vars <- data.frame(variable = names(imp), splits = as.integer(cnt), improve = as.numeric(imp))
    vars <- vars[order(-vars$improve), , drop = FALSE]
    rownames(vars) <- NULL
  }
  structure(list(call = object$call, n = fr$n[1L], counts = fr$counts[1L, ],
                 control = object$control, nsplit = sum(int), nleaves = sum(!int),
                 depth = max(floor(log2(fr$node))),
                 error = sum(fr$loss[!int]) / fr$n[1L], variables = vars),
            class = "summary.cart")
}

#' @param x A `"summary.cart"` object.
#' @rdname summary.cart
#' @export
print.summary.cart <- function(x, ...) {
  cat("Classification tree (CART)\n")
  if (!is.null(x$call)) cat("Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  cat("Observations: ", x$n, "\nClass counts: ",
      paste(names(x$counts), x$counts, sep = " = ", collapse = ", "), "\n", sep = "")
  ctl <- x$control
  cat("Controls: cp = ", format(ctl$cp), ", minsplit = ", ctl$minsplit, ", minbucket = ",
      ctl$minbucket, ", maxdepth = ", ctl$maxdepth, "\n", sep = "")
  cat("Splits: ", x$nsplit, ", leaves: ", x$nleaves, ", depth: ", x$depth, "\n", sep = "")
  cat("Training misclassification rate: ", format(x$error, digits = 4), "\n", sep = "")
  if (!is.null(x$variables)) {
    cat("\nSplit variables:\n")
    print(x$variables, row.names = FALSE, digits = 4)
  }
  invisible(x)
}
