# boosted_trees(): gradient boosting on symmetric trees with ordered target
# statistics for categorical predictors, after CatBoost.
#
#   1. boosted_trees()            -- S3 generic
#   2. boosted_trees.formula()    -- formula -> data frame dispatch
#   3. boosted_trees.default()    -- validation, encoding, the engine (src/boost.cpp)
#   4. .bt_encode()               -- numeric matrix and category codes of a data set
#      .bt_columns()              -- the same, as columns for predict()
#   5. predict.boosted_trees(), print.boosted_trees()
#
# Engines: boost_fit_cpp, boost_predict_cpp.

#' Boosted trees with native categorical predictors
#'
#' Gradient boosting on symmetric (oblivious) decision trees in the manner of
#' CatBoost (Prokhorenkova et al. 2018; Dorogush et al. 2018). Categorical
#' predictors are used as they are: each is turned into ordered target
#' statistics, computed for a row from the rows before it in a random
#' permutation so that a row's own response never enters its own statistic,
#' and combinations of categorical predictors are built while a tree is grown.
#'
#' @section Categorical predictors:
#' Factor, character and logical columns of a data frame are categorical (and
#' any column named in `cat_features`). A categorical predictor with at most
#' `one_hot_max_size` levels is split one level against the rest. Any other is
#' replaced by target statistics
#' `(countInClass + prior) / (totalCount + 1)`, with priors 0, 0.5 and 1, where
#' the class of a row is its response for a binary response and "above the
#' median" for a numeric one, and by the counter statistic
#' `count / (largest count + 1)`, which does not use the response. From the
#' second level of a tree on, the predictors the tree has already used
#' are combined with every categorical predictor, and the statistics of the
#' combination are candidates too: the combination behind each statistic the
#' tree has split on, and its numeric splits taken together, up to
#' `max_ctr_complexity` categorical predictors in a combination. A statistic
#' whose table the model does not hold yet is penalised (`model_size_reg`). A level that was not in
#' the training data, and a missing value that was not, count as a value
#' never seen.
#'
#' @section Differences from CatBoost:
#' The defaults are those of CatBoost 1.2.10 on CPU. With `has_time = TRUE`,
#' `random_strength = 0` and `bootstrap_type = "No"` a fit reproduces
#' CatBoost's, up to ties between equivalent splits. Three steps that its
#' documentation does not specify are done as described here: the random part of a split score is
#' normal with standard deviation `random_strength` times the root mean square
#' gradient, divided by `1 + learning_rate * (trees so far)`; minimal variance
#' sampling uses the squared mean absolute gradient as its regulariser; and
#' the borders of a numeric predictor maximise the sum of the logarithms of
#' the bucket sizes by greedy bisection. A fit is therefore not identical to
#' CatBoost's with the same seed.
#'
#' With `boosting_type = "Ordered"` under the same conditions a fit follows
#' CatBoost's for its first trees and can drift from it later; held-out error
#' is at parity.
#'
#' @param x A data frame or numeric matrix of predictors, or a formula.
#' @param y The response: numeric for squared error; a factor, logical or
#'   character vector with two values (or a 0/1 numeric vector together with
#'   `loss_function = "Logloss"`) for binary classification.
#' @param data,subset,na.action For the formula method. Missing predictor
#'   values are kept (a missing number is below every border, a missing
#'   level is a level of its own); rows with a missing response are
#'   dropped.
#' @param loss_function `"RMSE"` or `"Logloss"`; chosen from `y` when `NULL`.
#' @param iterations Number of trees.
#' @param learning_rate Step size. `NULL` sets it from the number of rows and
#'   of iterations as CatBoost does (smaller for more iterations, larger for
#'   more rows, at most 0.5; another rule applies with an `eval_set`), and to
#'   0.03 when `l2_leaf_reg` is given.
#' @param depth Depth of the trees (1 to 16).
#' @param l2_leaf_reg L2 penalty on the leaf values.
#' @param random_strength Amount of randomness in the choice of splits; 0 for
#'   none.
#' @param bootstrap_type Row sampling per tree: `"MVS"` (minimal variance
#'   sampling, the default), `"Bernoulli"`, `"Bayesian"` or `"No"`. It affects
#'   the choice of splits; leaf values use every row.
#' @param subsample Sampling rate for `"MVS"` and `"Bernoulli"`. `NULL`: 0.8
#'   for MVS, 0.66 for Bernoulli, and 1 below 100 rows.
#' @param bagging_temperature Exponent of the weights of the Bayesian
#'   bootstrap.
#' @param rsm Share of the numeric predictors tried at each level.
#' @param border_count Largest number of borders of a numeric predictor (1 to
#'   254).
#' @param one_hot_max_size Categorical predictors with at most this many
#'   levels are split by level instead of by target statistics.
#' @param max_ctr_complexity Largest number of categorical predictors in a
#'   combination. `NULL`: 4 from 200 iterations on and 1 (no combinations)
#'   below, as CatBoost does.
#' @param permutation_count Number of random permutations for the ordered
#'   statistics: one for leaf values, the others for tree structures.
#' @param has_time `TRUE` when the rows are in time order: the ordered
#'   statistics then follow the rows' own order instead of random
#'   permutations.
#' @param boosting_type `"Plain"` or `"Ordered"`. Ordered boosting chooses
#'   each tree on gradients that a row's own response has not shaped: a row's
#'   gradient comes from a model fitted only on the rows before it in a
#'   random permutation (one model per segment of 1, 2, 4, ... rows), and a
#'   split is scored by how well the leaf means of earlier rows predict the
#'   later rows' gradients. The leaf values kept in the model are those of
#'   plain boosting. Slower than `"Plain"`; it can help on small data.
#' @param model_size_reg Penalty on bringing a new table of target statistics
#'   into the model: the score of a split on a statistic whose table the model
#'   does not hold yet is multiplied by `(1 + u / U)^(-model_size_reg)`, `u`
#'   being the number of values of the predictor or combination and `U` the
#'   largest such number among the candidates. `0` for none.
#' @param score_function `"Cosine"` or `"L2"`.
#' @param cat_features Names or indices of further columns to treat as
#'   categorical.
#' @param weights Optional non-negative row weights.
#' @param eval_set Optional `list(x, y)` (and optionally `weights`) on which
#'   the loss is tracked after every tree. With `tune` it takes the place of
#'   cross-validation: the settings and the number of trees that do best on it
#'   are chosen, and the fit does not learn from it.
#' @param early_stopping_rounds With an `eval_set`, stop when the loss on it
#'   has not improved for this many trees.
#' @param use_best_model With an `eval_set`, keep the trees up to the best
#'   iteration.
#' @param seed Whole number; a fit with a given seed is the same for every
#'   thread count. `NULL` draws one from R's random number generator.
#' @param nthreads Number of threads. `0` takes
#'   `getOption("roadrunner.nthreads")` when that is set and every available
#'   thread otherwise.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... Passed to the default method.
#'
#' @return An object of class `"boosted_trees"`: the trees (`model`), the
#'   `importance` of each predictor (the change of the prediction when its
#'   splits are undone, scaled to sum to 100), `learning_rate`,
#'   `best_iteration`, the loss on the evaluation set per tree (`eval_metric`)
#'   and what is needed to encode new data. With `boosting_type = "Ordered"`,
#'   also `ordered_fitted`: for each training row, the prediction (on the
#'   scale of `predict(type = "response")`) of the models that were fitted
#'   without its response, averaged over the permutations that chose the
#'   trees, after all trees. They are not held-out predictions: the tree
#'   structures were chosen on all rows, and a row early in a permutation
#'   gets its value from models fitted on few rows.
#'
#' @references
#' Prokhorenkova, L., Gusev, G., Vorobev, A., Dorogush, A. V. and Gulin, A.
#' (2018). CatBoost: unbiased boosting with categorical features. *NeurIPS*.
#'
#' Dorogush, A. V., Ershov, V. and Gulin, A. (2018). CatBoost: gradient
#' boosting with categorical features support. arXiv:1810.11363.
#'
#' Ibragimov, B. and Gusev, G. (2019). Minimal variance sampling in stochastic
#' gradient boosting. *NeurIPS*.
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' d <- data.frame(x = rnorm(n), g = factor(sample(letters[1:8], n, TRUE)))
#' y <- d$x + 2 * (d$g %in% c("a", "b")) + rnorm(n)
#' fit <- boosted_trees(d, y, iterations = 100, seed = 1, nthreads = 1)
#' fit$importance
#' head(predict(fit, d))
#' @export
boosted_trees <- function(x, ...) UseMethod("boosted_trees")

#' @rdname boosted_trees
#' @export
boosted_trees.formula <- function(x, data = NULL, subset = NULL, na.action = NULL,
                                  weights = NULL, ...) {
  formula <- x
  if (is.null(data)) data <- environment(formula)
  cl <- match.call()
  mfcall <- match.call(expand.dots = FALSE)
  mfcall[[1L]] <- quote(stats::model.frame)
  names(mfcall)[names(mfcall) == "x"] <- "formula"
  mfcall$`...` <- NULL
  mfcall$na.action <- quote(stats::na.pass)
  mf <- eval(mfcall, parent.frame())
  yy <- stats::model.response(mf)
  ww <- stats::model.weights(mf)
  tt <- attr(mf, "terms")
  if (any(attr(tt, "order") > 1L))
    stop("boosted_trees: interaction terms are not supported (the trees find interactions ",
         "themselves); list the variables with `+`.", call. = FALSE)
  xx <- mf[, attr(tt, "term.labels"), drop = FALSE]
  is_mat <- vapply(xx, function(v) !is.null(dim(v)), logical(1L))
  if (any(is_mat))
    stop("boosted_trees: term ", names(xx)[which(is_mat)[1L]],
         " is a matrix; give its columns separately.", call. = FALSE)
  keep <- !is.na(yy)
  fit <- boosted_trees.default(xx[keep, , drop = FALSE], yy[keep],
                               weights = if (is.null(ww)) NULL else ww[keep], ...)
  fit$call <- cl
  fit$terms <- stats::delete.response(tt)
  fit
}

# Numeric matrix and zero-based category codes of a data set. With `info`
# (from the training data) columns are matched by name and levels by value;
# a level that is not in the training data becomes -1.
.bt_encode <- function(x, cat_features = NULL, info = NULL) {
  if (is.matrix(x)) {
    if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(ncol(x)))
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(x)) stop("boosted_trees: x must be a data frame or a matrix.", call. = FALSE)
  if (is.null(info)) {
    is_cat <- vapply(x, function(v) is.factor(v) || is.character(v) || is.logical(v), logical(1))
    if (!is.null(cat_features)) {
      idx <- if (is.character(cat_features)) match(cat_features, names(x)) else as.integer(cat_features)
      if (anyNA(idx) || any(idx < 1L | idx > ncol(x)))
        stop("boosted_trees: cat_features names a column that x does not have.", call. = FALSE)
      is_cat[idx] <- TRUE
    }
    bad <- !is_cat & !vapply(x, is.numeric, logical(1))
    if (any(bad)) stop("boosted_trees: column ", names(x)[which(bad)[1L]],
                       " is neither numeric nor categorical.", call. = FALSE)
    info <- list(names = names(x), is_cat = unname(is_cat),
                 levels = lapply(x[is_cat], function(v) {
                   lv <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))
                   if (anyNA(v)) c(lv, NA_character_) else lv
                 }))
  } else {
    miss <- setdiff(info$names, names(x))
    if (length(miss)) stop("boosted_trees: newdata lacks column ", miss[1L], ".", call. = FALSE)
    x <- x[info$names]
  }
  num <- x[!info$is_cat]
  xf <- matrix(0, nrow(x), length(num))
  for (j in seq_along(num)) xf[, j] <- as.numeric(num[[j]])
  cats <- x[info$is_cat]
  xc <- matrix(0L, nrow(x), length(cats))
  for (j in seq_along(cats)) {
    v <- cats[[j]]
    lv <- info$levels[[j]]
    if (is.factor(v)) {
      # Match each level once, then index by the integer codes: the same
      # codes as matching every value's string, without making the strings.
      map <- match(levels(v), lv) - 1L   # an NA level matches an NA level
      map[is.na(map)] <- -1L
      code <- map[as.integer(v)]
      if (anyNA(code)) code[is.na(code)] <- match(NA_character_, lv, nomatch = 0L) - 1L
    } else {
      code <- match(as.character(v), lv) - 1L   # NA matches an NA level
      code[is.na(code)] <- -1L
    }
    xc[, j] <- code
  }
  list(xf = xf, xc = xc, info = info)
}

# The columns of newdata for predict(), coded as .bt_encode() codes them but
# without building its matrices: a list of the numeric columns as doubles
# (a plain double column as it is), and a list of the categorical ones. A
# factor column is passed as its integer codes with, in `map`, the zero-based
# training code of each of its levels (-1: not in the training data) and, in
# `na`, the code of NA; the C++ side applies them. Any other categorical
# column is coded here, its `map` NULL.
.bt_columns <- function(x, info) {
  if (is.matrix(x)) {
    if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(ncol(x)))
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(x)) stop("boosted_trees: x must be a data frame or a matrix.", call. = FALSE)
  miss <- setdiff(info$names, names(x))
  if (length(miss)) stop("boosted_trees: newdata lacks column ", miss[1L], ".", call. = FALSE)
  n <- nrow(x)
  cols <- .subset(x, info$names)
  num <- cols[!info$is_cat]
  for (j in seq_along(num)) {
    v <- num[[j]]
    if (is.factor(v) || is.character(v))
      stop("boosted_trees: column ", names(num)[j], " was numeric in training and is ",
           "categorical in newdata.", call. = FALSE)
    if (!is.double(v) || !is.null(oldClass(v))) num[j] <- list(as.numeric(v))
  }
  cats <- cols[info$is_cat]
  map <- vector("list", length(cats))
  na <- integer(length(cats))
  for (j in seq_along(cats)) {
    v <- cats[[j]]
    lv <- info$levels[[j]]
    if (is.factor(v)) {
      m <- match(levels(v), lv) - 1L   # an NA level matches an NA level
      m[is.na(m)] <- -1L
      a <- match(NA_character_, lv, nomatch = 0L) - 1L
      if (typeof(v) == "integer") {
        map[j] <- list(m)
        na[j] <- a
        next
      }
      code <- m[as.integer(v)]
      if (anyNA(code)) code[is.na(code)] <- a
    } else {
      code <- match(as.character(v), lv) - 1L   # NA matches an NA level
      code[is.na(code)] <- -1L
    }
    cats[j] <- list(code)
  }
  list(num = num, cat = cats, map = map, na = na, n = n)
}

# The automatic learning rate: a power law in rows and iterations, as the
# reference chooses it (differently when there is an evaluation set), at most
# 0.5.
.bt_learning_rate <- function(n, iterations, loss, eval = FALSE) {
  co <- if (loss == "RMSE") {
    if (eval) c(0.15175, 0.157, -0.610) else c(1.329, 0.158, -0.813)
  } else {
    if (eval) c(-2.15311, 0.247, -0.435) else c(-1.1906, 0.427, -0.917)
  }
  min(0.5, exp(co[1L] + co[2L] * log(n) + co[3L] * log(iterations)))
}

# The settings of a fit, checked and with their defaults filled in, as the engine takes
# them. `a` holds arguments of boosted_trees(); one that is missing or NULL gets its
# default. `eval`: is there an evaluation set?
.bt_params <- function(a, n, loss_function, od_wait = 0L, nthreads = 1L, eval = FALSE) {
  d <- list(iterations = 1000L, depth = 6L, random_strength = 1, bootstrap_type = "MVS",
            bagging_temperature = 1, rsm = 1, border_count = 254L, one_hot_max_size = 2L,
            permutation_count = 4L, boosting_type = "Plain",
            model_size_reg = 0.5, score_function = "Cosine")
  known <- c(names(d), "has_time", "use_best_model",
             "l2_leaf_reg", "learning_rate", "subsample", "max_ctr_complexity", "seed")
  if (length(bad <- setdiff(names(a), known)))
    stop("boosted_trees: unknown argument(s): ", paste(bad, collapse = ", "), call. = FALSE)
  for (nm in names(d)) assign(nm, a[[nm]] %||% d[[nm]])
  has_time <- a$has_time %||% FALSE
  use_best_model <- a$use_best_model %||% TRUE
  learning_rate <- a$learning_rate
  subsample <- a$subsample
  max_ctr_complexity <- a$max_ctr_complexity
  seed <- a$seed
  bootstrap_type <- match.arg(bootstrap_type, c("MVS", "Bernoulli", "Bayesian", "No"))
  score_function <- match.arg(score_function, c("Cosine", "L2"))
  boosting_type <- match.arg(boosting_type, c("Plain", "Ordered"))
  whole <- function(v, nm, lo, hi) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) || v < lo || v > hi)
      stop("boosted_trees: ", nm, " must be a whole number from ", lo, " to ", hi, ".", call. = FALSE)
    as.integer(v)
  }
  iterations <- whole(iterations, "iterations", 1, 1e6)
  depth <- whole(depth, "depth", 1, 16)
  border_count <- whole(border_count, "border_count", 1, 254)
  one_hot_max_size <- whole(one_hot_max_size, "one_hot_max_size", 0, 255)
  if (is.null(max_ctr_complexity)) max_ctr_complexity <- if (iterations >= 200L) 4L else 1L
  max_ctr_complexity <- whole(max_ctr_complexity, "max_ctr_complexity", 1, 8)
  permutation_count <- whole(permutation_count, "permutation_count", 1, 64)
  pos <- function(v, nm, zero = FALSE) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 || (!zero && v == 0))
      stop("boosted_trees: ", nm, " must be a ", if (zero) "non-negative" else "positive", " number.", call. = FALSE)
    as.numeric(v)
  }
  l2_given <- !is.null(a$l2_leaf_reg)
  l2_leaf_reg <- if (l2_given) pos(a$l2_leaf_reg, "l2_leaf_reg") else 3
  random_strength <- pos(random_strength, "random_strength", zero = TRUE)
  bagging_temperature <- pos(bagging_temperature, "bagging_temperature", zero = TRUE)
  model_size_reg <- pos(model_size_reg, "model_size_reg", zero = TRUE)
  rsm <- pos(rsm, "rsm")
  if (rsm > 1) stop("boosted_trees: rsm must be at most 1.", call. = FALSE)
  if (is.null(learning_rate))
    learning_rate <- if (l2_given) 0.03
                     else .bt_learning_rate(n, iterations, loss_function, eval)
  learning_rate <- pos(learning_rate, "learning_rate")
  if (is.null(subsample))
    subsample <- if (n < 100L) 1 else if (bootstrap_type == "Bernoulli") 0.66 else 0.8
  subsample <- pos(subsample, "subsample")
  if (subsample > 1) stop("boosted_trees: subsample must be at most 1.", call. = FALSE)
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  seed <- whole(seed, "seed", 0, .Machine$integer.max)
  if (!identical(od_wait, 0L)) od_wait <- whole(od_wait, "early_stopping_rounds", 1, 1e6)
  list(loss = if (loss_function == "RMSE") 0L else 1L, iterations = iterations,
              depth = depth, learning_rate = learning_rate, l2_leaf_reg = l2_leaf_reg,
              random_strength = random_strength,
              bootstrap = match(bootstrap_type, c("No", "Bayesian", "Bernoulli", "MVS")) - 1L,
              subsample = subsample, bagging_temperature = bagging_temperature, rsm = rsm,
              border_count = border_count, one_hot_max_size = one_hot_max_size,
              max_ctr_complexity = max_ctr_complexity, ctr_border_count = 15L,
              permutation_count = permutation_count,
              score = if (score_function == "Cosine") 0L else 1L, seed = as.numeric(seed),
              nthreads = nthreads, od_wait = as.integer(od_wait), use_best_model = isTRUE(use_best_model),
              has_time = isTRUE(has_time), model_size_reg = model_size_reg,
              ordered = boosting_type == "Ordered")
}

#' @rdname boosted_trees
#' @export
boosted_trees.default <- function(x, y,
                                  loss_function = NULL,
                                  iterations = 1000L,
                                  learning_rate = NULL,
                                  depth = 6L,
                                  l2_leaf_reg = 3,
                                  random_strength = 1,
                                  bootstrap_type = c("MVS", "Bernoulli", "Bayesian", "No"),
                                  subsample = NULL,
                                  bagging_temperature = 1,
                                  rsm = 1,
                                  border_count = 254L,
                                  one_hot_max_size = 2L,
                                  max_ctr_complexity = NULL,
                                  permutation_count = 4L,
                                  has_time = FALSE,
                                  boosting_type = c("Plain", "Ordered"),
                                  model_size_reg = 0.5,
                                  score_function = c("Cosine", "L2"),
                                  cat_features = NULL,
                                  weights = NULL,
                                  eval_set = NULL,
                                  early_stopping_rounds = NULL,
                                  use_best_model = TRUE,
                                  seed = NULL,
                                  nthreads = 0L, tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("boosted_trees", tune, match.call(), environment(), x, y))
  if (length(list(...)))
    stop("boosted_trees: unknown argument(s): ", paste(names(list(...)), collapse = ", "), call. = FALSE)
  cl <- match.call()
  l2_given <- !missing(l2_leaf_reg)
  bootstrap_type <- match.arg(bootstrap_type)
  score_function <- match.arg(score_function)
  boosting_type <- match.arg(boosting_type)
  nthreads <- .rr_threads(nthreads, "boosted_trees")
  enc <- .bt_encode(x, cat_features)
  n <- nrow(enc$xf)
  if (length(y) != n) stop("boosted_trees: length(y) must equal nrow(x).", call. = FALSE)
  if (anyNA(y)) stop("boosted_trees: y has missing values.", call. = FALSE)
  if (ncol(enc$xf) + ncol(enc$xc) < 1L) stop("boosted_trees: x has no columns.", call. = FALSE)
  if (any(is.infinite(enc$xf))) stop("boosted_trees: x has infinite values.", call. = FALSE)

  two <- is.factor(y) || is.logical(y) || is.character(y)
  if (is.null(loss_function)) loss_function <- if (two) "Logloss" else "RMSE"
  loss_function <- match.arg(loss_function, c("RMSE", "Logloss"))
  ylev <- NULL
  if (loss_function == "Logloss") {
    ylev <- if (is.factor(y)) levels(droplevels(y)) else sort(unique(as.vector(y)))
    if (length(ylev) != 2L) stop("boosted_trees: Logloss needs a response with two values.", call. = FALSE)
    yn <- as.numeric(as.character(y) == as.character(ylev[2L]))
  } else {
    if (!is.numeric(y)) stop("boosted_trees: RMSE needs a numeric response.", call. = FALSE)
    yn <- as.numeric(y)
  }
  w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  if (length(w) != n || anyNA(w) || any(w < 0) || sum(w) <= 0)
    stop("boosted_trees: weights must be non-negative, one per row, and not all zero.", call. = FALSE)

  par <- .bt_params(list(
    iterations = iterations, learning_rate = learning_rate, depth = depth,
    l2_leaf_reg = if (l2_given) l2_leaf_reg, random_strength = random_strength,
    bootstrap_type = bootstrap_type, subsample = subsample,
    bagging_temperature = bagging_temperature, rsm = rsm, border_count = border_count,
    one_hot_max_size = one_hot_max_size, max_ctr_complexity = max_ctr_complexity,
    permutation_count = permutation_count, has_time = has_time, boosting_type = boosting_type,
    model_size_reg = model_size_reg, score_function = score_function, seed = seed,
    use_best_model = use_best_model), n, loss_function,
    od_wait = early_stopping_rounds %||% 0L, nthreads = nthreads, eval = !is.null(eval_set))

  ccard <- as.integer(lengths(enc$info$levels))
  ev <- list(xf = matrix(0, 0L, ncol(enc$xf)), xc = matrix(0L, 0L, ncol(enc$xc)))
  yev <- wev <- numeric(0)
  if (!is.null(eval_set)) {
    if (!is.list(eval_set) || length(eval_set) < 2L)
      stop("boosted_trees: eval_set must be list(x, y).", call. = FALSE)
    ev <- .bt_encode(eval_set[[1L]], info = enc$info)
    ye <- eval_set[[2L]]
    yev <- if (loss_function == "Logloss") as.numeric(as.character(ye) == as.character(ylev[2L])) else as.numeric(ye)
    if (length(yev) != nrow(ev$xf) || anyNA(yev))
      stop("boosted_trees: the response of eval_set has the wrong length or missing values.", call. = FALSE)
    wev <- if (!is.null(eval_set$weights)) as.numeric(eval_set$weights) else rep(1, length(yev))
  }
  model <- boost_fit_cpp(enc$xf, enc$xc, ccard, yn, w, par, ev$xf, ev$xc, yev, wev)
  nm <- c(enc$info$names[!enc$info$is_cat], enc$info$names[enc$info$is_cat])
  imp <- stats::setNames(model$importance, nm)[enc$info$names]
  model$importance <- NULL
  ofit <- model$ordered_fitted
  model$ordered_fitted <- NULL
  if (boosting_type == "Ordered" && loss_function == "Logloss") ofit <- stats::plogis(ofit)
  structure(list(model = model, info = enc$info, loss_function = loss_function, levels = ylev,
                 importance = imp, learning_rate = par$learning_rate,
                 iterations = length(model$tree_depth), best_iteration = model$best_iteration,
                 eval_metric = model$eval_metric,
                 ordered_fitted = if (boosting_type == "Ordered") ofit,
                 seed = as.integer(par$seed), params = par, call = cl),
            class = "boosted_trees")
}

#' Predictions of boosted trees
#'
#' @param object A fit of [boosted_trees()].
#' @param newdata Data with the predictors of the fit (columns are matched by
#'   name).
#' @param type `"response"`: the value for a numeric response and the
#'   probability of the second level for a binary one. `"link"`: the raw sum
#'   of the trees. `"class"`: the more probable level.
#' @param ntree_end Use the first this many trees (default: all).
#' @param nthreads Number of threads, as in [boosted_trees()].
#' @param ... Unused.
#' @return A numeric vector, or a factor for `type = "class"`.
#' @export
predict.boosted_trees <- function(object, newdata, type = c("response", "link", "class"),
                                  ntree_end = NULL, nthreads = 0L, ...) {
  type <- match.arg(type)
  if (missing(newdata)) stop("predict.boosted_trees: newdata is required.", call. = FALSE)
  nthreads <- .rr_threads(nthreads, "predict.boosted_trees")
  if (!is.null(object$terms) && is.data.frame(newdata)) {
    mf <- stats::model.frame(object$terms, newdata, na.action = stats::na.pass)
    newdata <- mf[, attr(object$terms, "term.labels"), drop = FALSE]
  }
  cols <- .bt_columns(newdata, object$info)
  nt <- if (is.null(ntree_end)) object$iterations else min(as.integer(ntree_end), object$iterations)
  f <- boost_predict_cpp(object$model, cols$num, cols$cat, cols$map, cols$na, cols$n, nt, nthreads)
  if (type == "link" || (type == "response" && object$loss_function == "RMSE")) return(f)
  if (object$loss_function != "Logloss")
    stop("predict.boosted_trees: type = \"class\" needs a classification fit.", call. = FALSE)
  p <- 1 / (1 + exp(-f))
  if (type == "response") return(p)
  factor(object$levels[1L + (p > 0.5)], levels = object$levels)
}

#' @export
print.boosted_trees <- function(x, ...) {
  cat("Boosted trees (", x$loss_function, "): ", x$iterations, " trees of depth ",
      x$params$depth, ", learning rate ", signif(x$learning_rate, 4), "\n", sep = "")
  cat(sum(!x$info$is_cat), " numeric and ", sum(x$info$is_cat), " categorical predictors\n", sep = "")
  if (length(x$eval_metric))
    cat("Best iteration on the evaluation set: ", x$best_iteration, " (loss ",
        signif(min(x$eval_metric), 5), ")\n", sep = "")
  top <- utils::head(sort(x$importance, decreasing = TRUE), 6L)
  cat("Importance: ", paste0(names(top), " ", round(top, 1), collapse = ", "), "\n", sep = "")
  invisible(x)
}
