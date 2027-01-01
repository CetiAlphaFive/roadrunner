# ============================================================================
#  Tuning: rr_tune(), rr_tune_control(), search spaces
# ============================================================================
#
# Layers:
#   * src/tune.cpp      -- where to look next (random, Sobol', TPE, Gaussian process,
#                          random forest).
#   * R/tune.R          -- search spaces, the search loop (racing, Hyperband), the result.
#   * R/tune-learners.R -- for each learner: its default space, its settings when not
#                          tuned, and how a batch of settings is scored.
#   * `tune =` in the fitters and `tune.control =` in meep() are thin callers.
#
# Nothing here draws from R's random number generator once the seed is known.

# ---- Search spaces ----------------------------------------------------------

#' Search spaces for tuning
#'
#' Describe the values [rr_tune()] may try for a setting. A search space is a named list of
#' these; plain vectors work too (see Details).
#'
#' In a search space a character, logical or factor vector is read as `rr_cat()` of its
#' values, and a numeric vector as an ordered set of values to choose from:
#' `list(depth = 4:8, score_function = c("Cosine", "L2"))`.
#'
#' @param lower,upper Smallest and largest value.
#' @param log Search on a log scale? Right for settings whose effect is a matter of
#'   ratios, such as a penalty or a learning rate. `lower` must then be positive.
#' @param ... Two or more values to choose from, without an order.
#' @return An object of class `"rr_param"`.
#' @seealso [rr_tune()], [rr_tune_space()]
#' @examples
#' list(learning_rate = rr_num(0.01, 0.3, log = TRUE),
#'      depth = rr_int(2, 8),
#'      score_function = rr_cat("Cosine", "L2"))
#' @export
rr_num <- function(lower, upper, log = FALSE) .tune_range("num", lower, upper, log)

#' @rdname rr_num
#' @export
rr_int <- function(lower, upper, log = FALSE) .tune_range("int", lower, upper, log)

#' @rdname rr_num
#' @export
rr_cat <- function(...) {
  v <- list(...)
  if (length(v) == 1L && length(v[[1L]]) > 1L) v <- as.list(v[[1L]])
  if (length(v) < 2L) stop("rr_cat: give two or more values.", call. = FALSE)
  if (length(v) > 60L) stop("rr_cat: at most 60 values.", call. = FALSE)
  structure(list(type = "cat", values = unname(v)), class = "rr_param")
}

.tune_range <- function(type, lower, upper, log) {
  who <- paste0("rr_", type)
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(lower) || !one(upper) || lower >= upper)
    stop(who, ": lower and upper must be single finite numbers, lower < upper.", call. = FALSE)
  if (!is.logical(log) || length(log) != 1L || is.na(log))
    stop(who, ": log must be TRUE or FALSE.", call. = FALSE)
  if (log && lower <= 0) stop(who, ": lower must be positive when log = TRUE.", call. = FALSE)
  if (type == "int" && (lower != round(lower) || upper != round(upper)))
    stop(who, ": lower and upper must be whole numbers.", call. = FALSE)
  structure(list(type = type, lower = as.numeric(lower), upper = as.numeric(upper), log = log),
            class = "rr_param")
}

#' @export
print.rr_param <- function(x, ...) {
  cat(.tune_param_label(x), "\n", sep = "")
  invisible(x)
}

.tune_param_label <- function(p) {
  switch(p$type,
    cat = , set = paste0("one of ", paste(vapply(p$values, .tune_show, ""), collapse = ", ")),
    paste0(if (p$type == "int") "whole number" else "number", " from ", format(p$lower),
           " to ", format(p$upper), if (p$log) ", log scale"))
}
.tune_show <- function(v) {
  if (is.null(v)) "NULL"
  else if (is.numeric(v) && length(v) == 1L) format(signif(v, 4), scientific = FALSE, drop0trailing = TRUE)
  else if (is.atomic(v)) paste(v, collapse = "/")
  else paste0("<", class(v)[1L], ">")
}

.tune_as_space <- function(space) {
  if (!is.list(space) || !length(space) || is.null(names(space)) || any(!nzchar(names(space))) ||
      anyDuplicated(names(space)))
    stop("rr_tune: `space` must be a list with a name for each setting.", call. = FALSE)
  out <- lapply(names(space), function(nm) {
    v <- space[[nm]]
    if (inherits(v, "rr_param")) return(v)
    if (is.factor(v)) v <- as.character(v)
    if (is.atomic(v) && !anyNA(v)) v <- unique(v)
    if (!is.atomic(v) || anyNA(v) || length(v) < 2L)
      stop("rr_tune: space$", nm, " must be rr_num(), rr_int(), rr_cat() or a vector of two ",
           "or more values.", call. = FALSE)
    if (is.numeric(v)) structure(list(type = "set", values = as.list(sort(v))), class = "rr_param")
    else rr_cat(v)
  })
  names(out) <- names(space)
  out
}

# One space, or a list of spaces by learner.
.tune_as_spaces <- function(space) {
  nested <- is.list(space) && length(space) &&
    all(vapply(space, function(v) is.list(v) && !inherits(v, "rr_param"), NA))
  if (!nested) return(.tune_as_space(space))
  if (is.null(names(space)) || !all(names(space) %in% names(.tune_learners)))
    stop("rr_tune: a list of search spaces needs the name of a learner for each.", call. = FALSE)
  structure(lapply(space, .tune_as_space), by_learner = TRUE)
}
.tune_space_for <- function(space, learner)
  if (isTRUE(attr(space, "by_learner"))) space[[learner]] else space

# Every parameter is one coordinate of the engine: a number in [0, 1], or 0, 1, ... for a
# choice. `at` holds the coordinates of the possible values when there are few; each whole
# number owns an equal share of its scale, so the end values are as likely as the others.
.tune_code <- function(p) {
  if (p$type == "cat") return(list(kind = length(p$values), at = numeric(0)))
  if (p$type == "set") {
    k <- length(p$values)
    return(list(kind = 0L, at = (seq_len(k) - 0.5) / k))
  }
  if (p$type == "int") {
    if (p$upper - p$lower <= 1000) {
      v <- seq(p$lower, p$upper)
      return(list(kind = 0L, at = .tune_to_unit(p, v), values = as.integer(v)))
    }
  }
  list(kind = 0L, at = numeric(0))
}
.tune_to_unit <- function(p, v) {
  h <- if (p$type == "int") 0.5 else 0
  a <- p$lower - h
  b <- p$upper + h
  if (p$log) (log(v) - log(a)) / (log(b) - log(a)) else (v - a) / (b - a)
}
.tune_value <- function(p, code, u) {
  if (p$type == "cat") return(p$values[[as.integer(u) + 1L]])
  if (p$type == "set") return(p$values[[which.min(abs(code$at - u))]])
  if (!is.null(code$values)) return(code$values[which.min(abs(code$at - u))])
  h <- if (p$type == "int") 0.5 else 0
  a <- p$lower - h
  b <- p$upper + h
  v <- if (p$log) exp(log(a) + u * (log(b) - log(a))) else a + u * (b - a)
  v <- if (p$type == "int") as.integer(round(v)) else signif(v, 5)
  min(max(v, p$lower), p$upper)
}
# The coordinate of a value, the nearest one when it is outside the space; the middle of
# the space when there is no usable value.
.tune_unit <- function(p, code, v) {
  if (p$type == "cat") {
    i <- which(vapply(p$values, function(w) isTRUE(all.equal(w, v, check.attributes = FALSE)), NA))
    return(if (length(i)) i[1L] - 1 else 0)
  }
  if (!is.numeric(v) || length(v) != 1L || is.na(v)) {
    u <- 0.5
  } else if (p$type == "set") {
    u <- code$at[which.min(abs(unlist(p$values) - v))]
  } else {
    u <- .tune_to_unit(p, min(max(v, p$lower), p$upper))
  }
  if (length(code$at)) u <- code$at[which.min(abs(code$at - u))]
  min(max(u, 0), 1)
}

# ---- Control ----------------------------------------------------------------

.tune_methods <- c("auto", "gp", "forest", "tpe", "hyperband", "random", "sobol", "grid")

#' How to tune
#'
#' Collects the options of a search. Use it as the `tune` argument of a fitter
#' (`boosted_trees(x, y, tune = rr_tune_control(trials = 100))`), as `tune.control` in
#' [meep()], or give the same options to [rr_tune()] directly.
#'
#' @section Search methods:
#' * `"grid"`: every combination of `grid.levels` values per numeric setting and all the
#'   choices. `trials` is not used.
#' * `"random"`: random points of the space. `"sobol"`: points spread evenly over it.
#' * `"tpe"`: the tree-structured Parzen estimator (Bergstra et al. 2011) in the
#'   multivariate form Optuna uses: settings are drawn where good trials are dense
#'   relative to poor ones.
#' * `"gp"`: Bayesian optimisation with a Gaussian process and expected improvement. The
#'   model is refitted after each batch.
#' * `"forest"`: Bayesian optimisation with a random forest as the model, as in SMAC
#'   (Hutter, Hoos and Leyton-Brown 2011).
#' * `"hyperband"`: many settings are tried on a small share of the rows and the best third
#'   move on to three times as many (Li et al. 2018). New settings are proposed by TPE once
#'   there are enough trials, which is the BOHB method (Falkner, Klein and Hutter 2018).
#'   `trials` then counts full-size evaluations' worth of work. Meant for large data.
#' * `"auto"` (default): `"gp"`; `"grid"` when there are no more than `trials` combinations
#'   in all.
#'
#' The first trial is always the learner's own default settings, so a search can only
#' replace them with something that did better on the same held-out rows.
#'
#' @section Validation set:
#' With `validation` each setting is fitted once instead of once per fold, which is several times
#' faster, but the choice rests on fewer rows. It suits large data; on small data
#' cross-validation is the safer choice. The held-out rows also choose the number of rounds of
#' `boosted_trees` and `bgam` and the `lambda` of `enet`; `frf`, `ferns` and `krls` are scored
#' on them in place of their out-of-bag or leave-one-out error.
#'
#' * `validation = 0.2` draws the rows at random, with classes and low and high responses in
#'   proportion and the rows of a `cluster` together. The final fit uses all rows. This is the
#'   default of CatBoost's `grid_search()`.
#' * A logical vector chooses the rows, for instance the latest ones of a time series.
#' * `validation = list(x_valid, y_valid)` is a set of its own, which the final fit does not
#'   see, unless `refit = TRUE`. `boosted_trees(x, y, eval_set = list(x_valid, y_valid), tune =
#'   TRUE)` is the same.
#'
#' `repeats = 3` with a share draws three validation sets and averages over them.
#'
#' @section Racing:
#' With `race = TRUE` a setting is first scored on two folds. If its loss there is so far
#' above that of the best setting so far that the remaining folds are unlikely to make up
#' for it, those folds are skipped. The spread of the fold-by-fold differences seen so far
#' in the search decides what is unlikely. Dropped settings are kept in the table of trials
#' with an estimated loss and can never be chosen.
#'
#' @param method Search method, see below.
#' @param trials Number of settings to try, the defaults included.
#' @param folds Number of cross-validation folds, or a vector with one fold label per row.
#'   Not used by [frf()] and [ferns()], which are scored on their out-of-bag rows, nor by a
#'   squared-error [krls()], which has a formula for its leave-one-out error (all three use
#'   folds when `cluster` or a vector of folds is given).
#' @param repeats Repeat the cross-validation this many times with new folds, or draw this many
#'   validation sets when `validation` is a share. Steadier on small data, and as many times
#'   slower.
#' @param validation Score settings on one validation set in place of cross-validation: a
#'   share of the rows such as `0.2`, drawn at random (`TRUE` for 0.2); a logical vector, `TRUE`
#'   for the rows to hold out; or a set of its own, `list(x, y)`, optionally with `weights`.
#'   See *Validation set*.
#' @param refit After a search with a `validation` set, should the final fit learn from its rows
#'   too? Default: yes for rows held out of `x`, no for a set given as a list.
#' @param metric What to minimise. `"auto"` is squared error (reported as `rmse`) for a
#'   numeric response, and for classes the log loss, or the Brier score for learners whose
#'   probabilities can be exactly 0 or 1 (`frf`, `cart`), or the error rate (`ferns`, `svm`).
#'   Others: `"mae"`; `"logloss"`, `"brier"`, `"error"`, `"auc"` (one minus the area is
#'   minimised, the area is reported; two classes only); `"poisson"` and `"gamma"`
#'   (deviances). A function `f(y, pred, weights)` that returns a number to minimise also
#'   works; for two classes `y` is 0/1 and `pred` the probability of the second, for more
#'   `y` holds class numbers and `pred` a matrix of probabilities.
#' @param space A search space that replaces the learner's default one: a named list, see
#'   [rr_num()] and [rr_tune_space()]. For [meep()], a list of such lists by learner:
#'   `list(ares = list(degree = 1:2), frf = list(mtry = 1:4))`; a learner not named keeps
#'   its default space.
#' @param race Drop poor settings after a few folds?
#' @param batch Number of settings proposed at a time. Larger batches use many cores better
#'   and learn a little less from each trial. The result depends on it, but not on the
#'   number of threads.
#' @param initial Number of evenly spread settings to try before a model takes over.
#'   Default: 10 or a quarter of `trials`, whichever is smaller, but at least 4.
#' @param grid.levels Values per numeric setting for `method = "grid"`: one number, or a
#'   named vector with one for each setting (the others get 3).
#' @param time.limit Stop starting new trials after this many seconds. A search that stops
#'   this way depends on the speed of the machine.
#' @param seed A whole number that fixes the folds, the search and the learner's own
#'   random numbers; `NULL` draws one from R's generator.
#' @param verbose Print progress?
#' @return A list of class `"rr_tune_control"`.
#' @references
#' Bergstra, J., Bardenet, R., Bengio, Y. and Kegl, B. (2011). Algorithms for
#' hyper-parameter optimization. *NeurIPS 24*.
#'
#' Falkner, S., Klein, A. and Hutter, F. (2018). BOHB: robust and efficient hyperparameter
#' optimization at scale. *ICML*.
#'
#' Hutter, F., Hoos, H. H. and Leyton-Brown, K. (2011). Sequential model-based optimization
#' for general algorithm configuration. *LION 5*.
#'
#' Li, L., Jamieson, K., DeSalvo, G., Rostamizadeh, A. and Talwalkar, A. (2018). Hyperband:
#' a novel bandit-based approach to hyperparameter optimization. *JMLR* 18(185).
#' @seealso [rr_tune()]
#' @examples
#' rr_tune_control("tpe", trials = 100, metric = "auc")
#' @export
rr_tune_control <- function(method = c("auto", "gp", "forest", "tpe", "hyperband", "random",
                                       "sobol", "grid"),
                            trials = 40L, folds = 5L, repeats = 1L, validation = NULL,
                            refit = NULL, metric = "auto",
                            space = NULL, race = TRUE, batch = 4L, initial = NULL,
                            grid.levels = 3L, time.limit = Inf, seed = NULL,
                            verbose = FALSE) {
  if (!is.character(method) || !length(method) || !all(method %in% .tune_methods) ||
      (length(method) > 1L && !identical(method, .tune_methods)))
    stop("rr_tune_control: `method` must be one of ",
         paste0("\"", .tune_methods, "\"", collapse = ", "), ".", call. = FALSE)
  whole <- function(v, nm, lo) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v != round(v) || v < lo || v > 1e8)
      stop("rr_tune_control: `", nm, "` must be a whole number, at least ", lo, ".", call. = FALSE)
    as.integer(v)
  }
  flag <- function(v, nm) {
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("rr_tune_control: `", nm, "` must be TRUE or FALSE.", call. = FALSE)
    v
  }
  validation <- .tune_as_validation(validation)
  if (!is.null(validation)) {
    if (!missing(folds) && !is.null(folds))
      stop("rr_tune_control: give `folds` for cross-validation or `validation` for a validation ",
           "set, not both.", call. = FALSE)
    if (!is.numeric(validation) && !identical(as.numeric(repeats), 1))
      stop("rr_tune_control: `repeats` needs a `validation` share, not a fixed set.", call. = FALSE)
  } else if (!is.null(refit)) {
    stop("rr_tune_control: `refit` is for use with `validation`.", call. = FALSE)
  }
  if (length(folds) == 1L) folds <- whole(folds, "folds", 2)
  else if (!is.atomic(folds) || anyNA(folds) || length(unique(folds)) < 2L)
    stop("rr_tune_control: `folds` must be a whole number or one fold label per row, with ",
         "two or more folds and no missing values.", call. = FALSE)
  if (!is.function(metric) && !(is.character(metric) && length(metric) == 1L &&
                                metric %in% .tune_metric_names))
    stop("rr_tune_control: `metric` must be a function or one of ",
         paste0("\"", .tune_metric_names, "\"", collapse = ", "), ".", call. = FALSE)
  if (!is.numeric(time.limit) || length(time.limit) != 1L || is.na(time.limit) || time.limit <= 0)
    stop("rr_tune_control: `time.limit` must be a positive number of seconds.", call. = FALSE)
  if (!is.numeric(grid.levels) || !length(grid.levels) || anyNA(grid.levels) ||
      any(grid.levels < 2 | grid.levels != round(grid.levels)) ||
      (length(grid.levels) > 1L && is.null(names(grid.levels))))
    stop("rr_tune_control: `grid.levels` must be a whole number, at least 2, or a named ",
         "vector of them.", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                         seed != round(seed) || abs(seed) > .Machine$integer.max))
    stop("rr_tune_control: `seed` must be NULL or a whole number.", call. = FALSE)
  structure(list(method = method[1L], trials = whole(trials, "trials", 1), folds = folds,
                 repeats = whole(repeats, "repeats", 1), validation = validation,
                 refit = if (!is.null(validation))
                   (if (is.null(refit)) !is.list(validation) else flag(refit, "refit")),
                 metric = metric,
                 space = if (!is.null(space)) .tune_as_spaces(space),
                 race = flag(race, "race"), batch = whole(batch, "batch", 1),
                 initial = if (!is.null(initial)) whole(initial, "initial", 1),
                 grid.levels = grid.levels, time.limit = time.limit,
                 seed = if (!is.null(seed)) as.integer(seed), verbose = flag(verbose, "verbose")),
            class = "rr_tune_control")
}

# NULL, a share, a logical vector, or list(x, y, weights)
.tune_as_validation <- function(v) {
  if (is.null(v) || identical(v, FALSE)) return(NULL)
  if (identical(v, TRUE)) return(0.2)
  if (is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0 && v < 1) return(as.numeric(v))
  if (is.logical(v) && length(v) > 1L && !anyNA(v) && any(v) && !all(v)) return(v)
  if (is.list(v) && !is.data.frame(v) && length(v) %in% 2:3) {
    nm <- names(v) %||% rep("", length(v))
    want <- c("x", "y", "weights")
    nm[!nzchar(nm)] <- setdiff(want, nm)[seq_len(sum(!nzchar(nm)))]
    if (setequal(nm, want[seq_along(v)])) return(stats::setNames(v, nm))
  }
  stop("rr_tune_control: `validation` must be a share of the rows between 0 and 1, a logical ",
       "vector with TRUE for the rows to hold out, or list(x, y).", call. = FALSE)
}

#' @export
print.rr_tune_control <- function(x, ...) {
  cat("Tuning: method \"", x$method, "\", ", x$trials, " trials, ",
      if (is.null(x$validation)) {
        paste(if (length(x$folds) == 1L) x$folds else length(unique(x$folds)), "folds")
      } else if (is.numeric(x$validation)) {
        paste0("validation on ", format(100 * x$validation), "% of the rows")
      } else {
        paste("validation on", if (is.list(x$validation)) NROW(x$validation$x) else sum(x$validation),
              if (is.list(x$validation)) "separate rows" else "of the rows")
      },
      if (x$repeats > 1L) paste0(" x ", x$repeats), ", metric ",
      if (is.function(x$metric)) "(a function)" else paste0("\"", x$metric, "\""), "\n", sep = "")
  if (isTRUE(attr(x$space, "by_learner"))) {
    cat("  search spaces for ", paste(names(x$space), collapse = ", "), "\n", sep = "")
  } else {
    for (nm in names(x$space)) cat("  ", nm, ": ", .tune_param_label(x$space[[nm]]), "\n", sep = "")
  }
  invisible(x)
}

# What a fitter's `tune` may be: NULL / FALSE (off), TRUE, a method, or a control.
.tune_as_control <- function(tune, who) {
  if (is.null(tune) || identical(tune, FALSE)) return(NULL)
  if (inherits(tune, "rr_tune_control")) return(tune)
  if (identical(tune, TRUE)) return(rr_tune_control())
  if (is.character(tune) && length(tune) == 1L && tune %in% .tune_methods)
    return(rr_tune_control(tune))
  stop(who, ": `tune` must be TRUE, FALSE, the name of a search method or ",
       "rr_tune_control(...).", call. = FALSE)
}

# ---- Losses -----------------------------------------------------------------

.tune_metric_names <- c("auto", "rmse", "mae", "logloss", "brier", "error", "auc", "poisson", "gamma")

# list(name, loss(y, pred, w), show(loss)): `loss` is averaged over folds, `show` turns the
# average into the reported number.
.tune_metric <- function(metric, task, auto) {
  if (is.function(metric)) {
    f <- function(y, p, w) {
      v <- metric(y, p, w)
      if (!is.numeric(v) || length(v) != 1L)
        stop("rr_tune: the metric must return a single number.", call. = FALSE)
      as.numeric(v)
    }
    return(list(name = "loss", loss = f, show = identity))
  }
  if (metric == "auto") metric <- if (task != "reg" || auto %in% c("poisson", "gamma")) auto else "rmse"
  need <- switch(metric, rmse = , mae = , poisson = , gamma = "reg", auc = "bin", c("bin", "multi"))
  if (!task %in% need)
    stop("rr_tune: metric \"", metric, "\" is for ",
         switch(need[1L], reg = "a numeric response", if (metric == "auc") "two classes" else "classes"),
         ".", call. = FALSE)
  wm <- function(v, w) sum(v * w) / sum(w)
  loss <- switch(metric,
    rmse = function(y, p, w) wm((y - p)^2, w),
    mae = function(y, p, w) wm(abs(y - p), w),
    poisson = function(y, p, w) {
      p <- pmax(p, 1e-10)
      wm(2 * (ifelse(y > 0, y * log(y / p), 0) - y + p), w)
    },
    gamma = function(y, p, w) {
      p <- pmax(p, 1e-10)
      wm(2 * ((y - p) / p - log(y / p)), w)
    },
    logloss = function(y, p, w) {
      q <- if (is.matrix(p)) p[cbind(seq_along(y), y)] else ifelse(y == 1, p, 1 - p)
      wm(-log(pmax(q, 1e-7)), w)
    },
    brier = function(y, p, w) {
      if (!is.matrix(p)) return(wm((y - p)^2, w))
      p[cbind(seq_along(y), y)] <- p[cbind(seq_along(y), y)] - 1
      wm(rowSums(p^2), w)
    },
    error = function(y, p, w)
      wm(if (is.matrix(p)) max.col(p, "first") != y else (p > 0.5) != (y == 1), w),
    auc = function(y, p, w) {
      o <- order(p)
      p <- p[o]; y <- y[o]; w <- w[o]
      g <- cumsum(c(TRUE, p[-1L] != p[-length(p)]))
      n0 <- rowsum(w * (y != 1), g)[, 1L]
      n1 <- rowsum(w * (y == 1), g)[, 1L]
      if (sum(n0) == 0 || sum(n1) == 0) return(NA_real_)
      1 - sum(n1 * (cumsum(n0) - n0 / 2)) / (sum(n0) * sum(n1))
    })
  list(name = metric, loss = loss,
       show = switch(metric, rmse = sqrt, auc = function(v) 1 - v, identity))
}

# ---- Folds ------------------------------------------------------------------

# One vector of fold numbers per repeat. Classes are spread evenly over the folds, and so
# are the low and the high values of a numeric response; the rows of a cluster stay
# together.
.tune_folds <- function(y, folds, repeats, cluster, seed) {
  n <- length(y)
  if (length(folds) > 1L) {
    if (length(folds) != n)
      stop("rr_tune: `folds` must have one label per row (", n, ").", call. = FALSE)
    return(list(as.integer(factor(folds))))
  }
  lapply(seq_len(repeats), function(r) {
    if (!is.null(cluster)) {
      g <- as.integer(factor(cluster, levels = unique(cluster)))
      G <- max(g)
      if (G < folds)
        stop("rr_tune: fewer clusters (", G, ") than folds (", folds, ").", call. = FALSE)
      f <- integer(G)
      f[order(tune_unif_cpp(G, seed, r))] <- rep_len(seq_len(folds), G)
      return(f[g])
    }
    u <- tune_unif_cpp(n, seed, r)
    f <- integer(n)
    f[order(if (is.numeric(y) && length(unique(y)) > 20L) ceiling(rank(y, ties.method = "first") / folds)
            else y, u)] <- rep_len(seq_len(folds), n)
    f
  })
}

# TRUE for the rows of a random validation set. Rows are lined up by class, or in blocks of
# similar response, in random order within each, and taken at even steps.
.tune_holdout <- function(y, share, cluster, seed, r) {
  n <- length(y)
  if (!is.null(cluster)) {
    g <- as.integer(factor(cluster, levels = unique(cluster)))
    G <- max(g)
    if (G < 2L) stop("rr_tune: a validation set needs at least two clusters.", call. = FALSE)
    o <- order(tune_unif_cpp(G, seed, r))
    size <- cumsum(tabulate(g, G)[o])
    k <- min(G - 1L, max(1L, which.min(abs(size - share * n))))
    return(g %in% o[seq_len(k)])
  }
  u <- tune_unif_cpp(n, seed, r)
  b <- if (is.numeric(y) && length(unique(y)) > 20L) ceiling(rank(y, ties.method = "first") / 10) else y
  o <- order(b, u)
  out <- logical(n)
  out[o] <- diff(floor(seq(0, n) * share + tune_unif_cpp(1L, seed, r + 1000L))) > 0
  if (!any(out)) out[o[n]] <- TRUE
  if (all(out)) out[o[1L]] <- FALSE
  out
}

# Training rows with a validation set below them.
.tune_bind_x <- function(x, v) {
  if (is.null(dim(v)) || length(dim(v)) != 2L)
    stop("rr_tune: the x of the validation set must be a matrix or data frame.", call. = FALSE)
  if (nrow(v) < 1L) stop("rr_tune: the validation set has no rows.", call. = FALSE)
  nm <- colnames(x)
  if (is.data.frame(x) && !is.data.frame(v)) v <- as.data.frame(v)
  if (!is.null(nm) && !is.null(colnames(v))) {
    if (length(miss <- setdiff(nm, colnames(v))))
      stop("rr_tune: the validation set lacks column(s) ", paste(utils::head(miss, 5L), collapse = ", "),
           if (length(miss) > 5L) ", ...", ".", call. = FALSE)
    v <- v[, nm, drop = FALSE]
  } else if (ncol(v) != ncol(x)) {
    stop("rr_tune: the validation set has ", ncol(v), " columns, x has ", ncol(x), ".", call. = FALSE)
  }
  if (is.data.frame(x)) {
    names(v) <- names(x)
    kind <- function(z) if (is.numeric(z) || is.logical(z)) "number" else "category"
    for (j in seq_along(x)) if (kind(x[[j]]) != kind(v[[j]]))
      stop("rr_tune: column ", names(x)[j], " is a ", kind(x[[j]]), " in x and a ", kind(v[[j]]),
           " in the validation set.", call. = FALSE)
  } else {
    if (is.data.frame(v)) v <- as.matrix(v)
    if (is.numeric(x) != is.numeric(v))
      stop("rr_tune: x and the validation set must both be numeric.", call. = FALSE)
    colnames(v) <- nm
  }
  out <- rbind(x, v)
  rownames(out) <- NULL
  out
}
.tune_bind_y <- function(y, v, n) {
  if (is.data.frame(v) && ncol(v) == 1L) v <- v[[1L]]
  if (is.matrix(v) && ncol(v) == 1L) v <- v[, 1L]
  if (!is.atomic(v) || length(v) != n || anyNA(v) || (is.numeric(v) && !all(is.finite(v))))
    stop("rr_tune: the y of the validation set must have one value per row, none missing.", call. = FALSE)
  if (is.numeric(y) != is.numeric(v))
    stop("rr_tune: the y of the validation set is of another type than y.", call. = FALSE)
  if (is.numeric(y)) return(c(y, v))
  if (length(new <- setdiff(as.character(v), as.character(y))))
    stop("rr_tune: the validation set has a class that y lacks: ", new[1L], ".", call. = FALSE)
  factor(c(as.character(y), as.character(v)),
         levels = if (is.factor(y)) levels(droplevels(y)) else sort(unique(as.vector(y))))
}

# ---- The search -------------------------------------------------------------

#' Tune the settings of a learner
#'
#' Searches for the settings of a roadrunner learner, or of any other model given as a pair
#' of functions, that predict held-out rows best. Offers grid and random search, model-based
#' search (TPE, Gaussian process, random forest) and Hyperband, all on one engine written in
#' C++; see [rr_tune_control()] for the methods.
#'
#' Every fitter with settings to tune also takes the search as its `tune` argument:
#' `boosted_trees(x, y, tune = TRUE)` returns the fit with the settings found, with the
#' search in `$tuning`. The rule is the same everywhere: **an argument you supply keeps your
#' value, and the settings you leave alone are tuned.** [meep()] tunes all its learners with
#' `tune.control`.
#'
#' @section What is tuned:
#' `rr_tune_space(learner, x, y)` shows the default space for your data. Some settings are
#' not searched but found within each trial, at no extra cost: the number of rounds of
#' `boosted_trees` (from the loss after each round on the held-out rows, up to `iterations`,
#' 2000 if not given) and of `bgam`, and `lambda` of `enet` and `krls`. If you supply one of
#' them it stays as given.
#'
#' `ares` compares a grid of 36 settings, which costs little because settings that share a
#' `degree` share a forward pass. It keeps its defaults when the best trial would not beat
#' them without its best fold. `krls` searches the kernel width and whether each column gets
#' a width of its own, and takes the widest kernel within 1% of the best. `enet` searches
#' `alpha`, and whether to relax the fit, to add squares and to add interactions, each of
#' which it does only for a loss at least 5% lower. `squares = FALSE` and
#' `interactions = FALSE` keep them out. Interactions are not tried when they would make more
#' than 5,000 columns or 20 million values. The search uses `thresh = 1e-5` unless you give
#' `thresh`. With three or more classes a relaxed fit refits at most one coefficient per 10
#' rows (`maxp`), unless you give `relax` or `maxp`.
#'
#' `mlp` searches the width of one hidden layer, `alpha` and the activation (relu or tanh).
#' `svm` searches `cost`, the kernel's `gamma` and, for a numeric response, `epsilon`. Its
#' classes are scored by the error rate, since a support vector machine gives no
#' probabilities; with two classes and `probability = TRUE` (or a metric that needs
#' probabilities) they are scored by the probabilities of [svm()]'s fitted curve, which
#' costs about four more fits for each fit.
#'
#' During the search `frf` grows at most 250 trees and `bart` keeps at most 300 draws. The
#' final fit uses the numbers you asked for, or the defaults.
#'
#' @section How good is the reported loss:
#' The loss of the best trial is the smallest of many, so it is a little too good. To judge
#' the tuned model, use rows the search has not seen.
#'
#' @param learner Name of a learner: `"boosted_trees"`, `"frf"`, `"bart"`, `"ares"`,
#'   `"krls"`, `"bgam"`, `"enet"`, `"plda"`, `"cart"`, `"ferns"`, `"mlp"` or `"svm"`. Or your own model: a list
#'   with functions `fit(x, y, weights, ...)`, which gets the settings as further arguments,
#'   and `predict(object, newdata)`, which returns numbers, probabilities of the second
#'   class, or a matrix of class probabilities; it needs a `space`.
#' @param x Predictors: a data frame or matrix, as the learner takes them.
#' @param y Response, without missing values.
#' @param args Named list of arguments for the learner that stay fixed, such as
#'   `list(family = "binomial")`.
#' @param weights Observation weights, used by the fits and by the loss.
#' @param cluster Vector that names a cluster for each row. Rows of a cluster are never
#'   split between training and held-out rows. `krls` (squared-error loss) is also given
#'   the clusters of the rows of every fit, and chooses its `lambda` by leaving whole
#'   clusters out (its `cluster` argument).
#' @param control The options of the search, from [rr_tune_control()].
#' @param ... Options of the search by name, in place of `control`:
#'   `rr_tune("ares", x, y, method = "random", trials = 60)`.
#' @param fit Fit the learner to all rows with the settings found?
#' @return A list of class `"rr_tune"`:
#'   \item{best}{the settings found, a named list;}
#'   \item{value, default_value}{the metric for them and for the defaults (the first
#'     trial);}
#'   \item{metric}{its name;}
#'   \item{trials}{a data frame with one row per trial: its settings, `value`, `loss` (what
#'     was minimised), `folds` (how many it was scored on), `status` (`"done"`, `"dropped"`
#'     by racing or Hyperband, or `"failed"`) and `seconds`;}
#'   \item{errors}{the messages of failed trials;}
#'   \item{kept_defaults}{`TRUE` when `ares` kept its defaults by the rule above;}
#'   \item{fit}{the final fit, when `fit = TRUE`;}
#'   \item{validation}{the row numbers of the validation set, a list with one vector for each
#'     repeat, when they were held out of `x`;}
#'   \item{learner, args, space, method, folds, seed, seconds}{how it was run.}
#' `predict()` on it predicts from the final fit, and `plot()` shows the course of the
#' search and the effect of each setting.
#' @seealso [rr_tune_control()], [rr_tune_space()], [meep()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(300 * 5), 300, dimnames = list(NULL, letters[1:5]))
#' y <- x[, 1] * x[, 2] + sin(2 * x[, 3]) + rnorm(300, sd = 0.3)
#' tn <- rr_tune("ares", x, y, trials = 15, seed = 1)
#' tn
#' tn$best
#' head(predict(tn, x))
#'
#' # the same from the fitter; degree stays at 2
#' fit <- ares(x, y, degree = 2, tune = rr_tune_control(trials = 10, seed = 1))
#' fit$tuning$best
#'
#' # a validation set in place of cross-validation: a fifth of the rows
#' rr_tune("ares", x, y, trials = 15, validation = 0.2, seed = 1)
#'
#' # a model of your own
#' nn <- list(fit = function(x, y, weights, k) list(x = x, y = y, k = k),
#'            predict = function(object, newdata) apply(newdata, 1, function(r)
#'              mean(object$y[order(colSums((t(object$x) - r)^2))[seq_len(object$k)]])))
#' rr_tune(nn, x, y, space = list(k = rr_int(1, 50, log = TRUE)), trials = 8, seed = 1)$best
#' @export
rr_tune <- function(learner, x, y, args = list(), weights = NULL, cluster = NULL,
                    control = NULL, ..., fit = TRUE) {
  dots <- list(...)
  if (length(dots)) {
    if (!is.null(control))
      stop("rr_tune: give the options in `control` or by name, not both.", call. = FALSE)
    if (is.null(names(dots)) || !all(names(dots) %in% names(formals(rr_tune_control))))
      stop("rr_tune: unknown option(s) ",
           paste(setdiff(c(names(dots), if (is.null(names(dots))) "(unnamed)"),
                         names(formals(rr_tune_control))), collapse = ", "),
           "; arguments for the learner go in `args`.", call. = FALSE)
    control <- do.call(rr_tune_control, dots)
  }
  if (is.null(control)) control <- rr_tune_control()
  if (!inherits(control, "rr_tune_control"))
    stop("rr_tune: `control` must come from rr_tune_control().", call. = FALSE)
  if (!is.logical(fit) || length(fit) != 1L || is.na(fit))
    stop("rr_tune: `fit` must be TRUE or FALSE.", call. = FALSE)
  ctx <- .tune_context(learner, x, y, args, weights, cluster, control)
  if (!length(ctx$space))
    stop("rr_tune: nothing to tune: every setting of ", ctx$name, "() that could be is ",
         "fixed by `args`.", call. = FALSE)
  res <- .tune_search(ctx, control)
  if (fit) res$fit <- .tune_final(ctx, res$best_args)
  res$best_args <- NULL
  res$call <- match.call()
  res
}

#' The default search space of a learner
#'
#' The settings [rr_tune()] would search for these data. Change the list and pass it as
#' `space` to search something else.
#'
#' @param learner,x,y,args As in [rr_tune()].
#' @return A named list of [rr_num()], [rr_int()] and [rr_cat()] objects.
#' @examples
#' x <- data.frame(a = rnorm(100), b = rnorm(100))
#' sp <- rr_tune_space("boosted_trees", x, rnorm(100))
#' sp$depth <- rr_int(1, 4)
#' str(names(sp))
#' @export
rr_tune_space <- function(learner, x, y, args = list()) {
  .tune_context(learner, x, y, args, NULL, NULL, rr_tune_control(seed = 1L))$space
}

# Everything the scoring functions need, checked once.
.tune_context <- function(learner, x, y, args, weights, cluster, control) {
  control$space <- .tune_space_for(control$space, if (is.character(learner)) learner[1L] else "")
  if (is.list(learner)) {
    if (!is.function(learner$fit) || !is.function(learner$predict))
      stop("rr_tune: a learner of your own needs functions `fit` and `predict`.", call. = FALSE)
    if (is.null(control$space))
      stop("rr_tune: a learner of your own needs a `space`.", call. = FALSE)
    name <- "custom"
    L <- .tune_custom(learner)
  } else {
    if (!is.character(learner) || length(learner) != 1L || is.na(learner))
      stop("rr_tune: `learner` must be a name or a list of functions.", call. = FALSE)
    L <- .tune_learners[[learner]]
    if (is.null(L))
      stop("rr_tune: \"", learner, "\" is not a learner that can be tuned; choose from ",
           paste(names(.tune_learners), collapse = ", "), ".",
           if (learner %in% c("lasso", "ridge"))
             " lasso() and ridge() choose their one setting, lambda, in every fit.", call. = FALSE)
    name <- learner
  }
  if (is.null(dim(x)) || length(dim(x)) != 2L) stop("rr_tune: x must be a matrix or data frame.", call. = FALSE)
  if (is.data.frame(x) && !identical(class(x), "data.frame")) x <- as.data.frame(x)
  if (is.data.frame(y) && ncol(y) == 1L) y <- y[[1L]]
  if (is.matrix(y) && ncol(y) == 1L) y <- y[, 1L]
  if (!is.null(dim(y)) || !is.atomic(y))
    stop("rr_tune: y must be a vector: numbers or classes.", call. = FALSE)
  n <- nrow(x)
  if (length(y) != n) stop("rr_tune: length(y) must equal nrow(x).", call. = FALSE)
  if (anyNA(y) || (is.numeric(y) && !all(is.finite(y))))
    stop("rr_tune: y has missing or infinite values.", call. = FALSE)
  if (!is.list(args) || (length(args) && (is.null(names(args)) || any(!nzchar(names(args))))))
    stop("rr_tune: `args` must be a named list.", call. = FALSE)
  args <- args[!vapply(args, is.null, NA)]
  wn <- L$weights_arg
  if (!is.null(wn) && !is.null(args[[wn]])) {
    if (!is.null(weights)) stop("rr_tune: weights given twice.", call. = FALSE)
    weights <- args[[wn]]
    args[[wn]] <- NULL
  }
  if (!is.null(weights)) {
    if (is.null(wn)) stop("rr_tune: ", name, "() does not take weights.", call. = FALSE)
    if (!is.numeric(weights) || length(weights) != n || !all(is.finite(weights)) ||
        any(weights < 0) || sum(weights) <= 0)
      stop("rr_tune: weights must be non-negative numbers, one per row.", call. = FALSE)
    weights <- as.numeric(weights)
  }
  if (!is.null(cluster) && (length(cluster) != n || anyNA(cluster)))
    stop("rr_tune: `cluster` must have one value per row, none missing.", call. = FALSE)
  # rows of the final fit; NULL: all of them
  fit_x <- fit_y <- fit_w <- NULL
  nfit <- n
  valid <- control$validation
  if (is.logical(valid) && length(valid) != n)
    stop("rr_tune: `validation` must have one value per row (", n, ").", call. = FALSE)
  if (is.list(valid)) {
    if (!is.null(valid$weights)) {
      v <- valid$weights
      if (!is.numeric(v) || length(v) != NROW(valid$x) || !all(is.finite(v)) || any(v < 0) || sum(v) <= 0)
        stop("rr_tune: the weights of the validation set must be non-negative numbers, one per row.",
             call. = FALSE)
      if (is.null(wn) && isTRUE(control$refit))
        stop("rr_tune: ", name, "() does not take weights.", call. = FALSE)
    }
    x0 <- x
    y0 <- y
    x <- .tune_bind_x(x, valid$x)
    m <- nrow(x) - n
    y <- .tune_bind_y(y, valid$y, m)
    eval_w <- c(weights %||% rep(1, n), valid$weights %||% rep(1, m))
    if (!control$refit) {
      fit_x <- x0
      fit_y <- if (is.factor(y)) y[seq_len(n)] else y0
      fit_w <- weights
    } else {
      nfit <- n + m
    }
    if (!is.null(weights) || (control$refit && !is.null(valid$weights))) weights <- eval_w
    if (!is.null(cluster)) cluster <- NULL       # the set is given, nothing to draw
    valid <- c(logical(n), rep(TRUE, m))
    n <- n + m
  } else if (is.logical(valid) && !control$refit) {
    nfit <- sum(!valid)
  }
  if (identical(args$autotune, FALSE)) args$autotune <- NULL
  bad <- intersect(names(args), L$refuse)
  if (length(bad))
    stop("rr_tune: `", bad[1L], "` cannot be combined with tuning.", call. = FALSE)
  # `y` as the loss sees it: numbers, 0/1, or class numbers
  task <- L$task(y, args)
  lev <- NULL
  if (task == "reg") {
    if (!is.numeric(y) && !is.logical(y))
      stop("rr_tune: ", name, "() needs a numeric response here; for classes set its family ",
           "in `args`.", call. = FALSE)
    ys <- as.numeric(y)
  } else {
    f <- if (is.factor(y)) droplevels(y) else factor(y)
    lev <- levels(f)
    if (length(lev) < 2L) stop("rr_tune: y has a single class.", call. = FALSE)
    if (task == "bin" && length(lev) > 2L)
      stop("rr_tune: ", name, "() needs two classes here.", call. = FALSE)
    ys <- if (length(lev) == 2L) as.integer(f) - 1L else as.integer(f)
    task <- if (length(lev) == 2L) "bin" else "multi"
  }
  if (task != "reg" && identical(L$task(1, args), "class") || (task != "reg" && !is.numeric(y)))
    y <- factor(y, levels = lev)
  seed <- control$seed
  if (is.null(seed)) {
    seed <- if (!is.null(L$seed_arg)) args[[L$seed_arg]]
    seed <- if (is.numeric(seed) && length(seed) == 1L && is.finite(seed) && abs(seed) < 2^31 &&
                seed == round(seed)) as.integer(seed) else sample.int(.Machine$integer.max, 1L)
  }
  if (!is.null(L$seed_arg) && is.null(args[[L$seed_arg]])) args[[L$seed_arg]] <- abs(seed)
  ctx <- list(name = name, L = L, x = x, y = y, ys = ys, lev = lev, task = task, args = args,
              w = weights, ws = if (is.list(control$validation)) eval_w else weights %||% rep(1, n),
              cluster = cluster, n = n, nfit = nfit, seed = seed, holdout = !is.null(valid),
              rounds_to_best = isTRUE(control$rounds_to_best),
              nthreads = .rr_threads(args[[L$threads_arg %||% "nthreads"]] %||% 0L, "rr_tune"))
  auto <- if (is.function(L$auto_metric)) L$auto_metric(args) else L$auto_metric
  if (task == "reg" && is.character(args$family) && args$family[1L] %in% c("poisson", "gamma"))
    auto <- args$family[1L]
  ctx$metric <- .tune_metric(control$metric, task, auto)
  if (!is.null(valid)) {
    ctx$valid <- if (is.logical(valid)) list(valid)
                 else lapply(seq_len(control$repeats), function(r) .tune_holdout(ys, valid, cluster, seed, r))
    if (!control$refit) {
      # the first set, when there are several
      tr <- which(!ctx$valid[[1L]])
      ctx$nfit <- length(tr)
      ctx$fit <- if (!is.null(fit_x)) list(x = fit_x, y = fit_y, w = fit_w)
                 else list(x = x[tr, , drop = FALSE], y = y[tr], w = weights[tr])
    }
  }
  ctx$control_space <- control$space
  more <- if (!is.null(L$defaults)) L$defaults(ctx)
  for (nm in names(more)) if (is.null(args[[nm]]) && !is.null(more[[nm]])) args[[nm]] <- more[[nm]]
  ctx$args <- args
  # Scored on all rows at once (out of bag, leave one out, its own cross-validation), or
  # fold by fold?
  ctx$whole <- !is.null(L$whole) && L$whole(ctx) &&
    (isTRUE(L$own_cv) || (is.null(cluster) && length(control$folds) == 1L))
  # On a validation set only bgam() scores itself, given one that chooses its rounds.
  if (ctx$holdout) ctx$whole <- ctx$whole && isTRUE(L$own_split) && length(ctx$valid) == 1L
  if (ctx$whole && isTRUE(L$own_cv) && length(unique(control$folds)) == 1L && control$folds[1L] < 3L)
    ctx$whole <- FALSE
  if (is.null(control$space)) {
    sp <- L$space(ctx)
    sp <- sp[setdiff(names(sp), names(args))]
    ctx$space <- if (length(sp)) .tune_as_space(sp) else list()
  } else {
    ctx$space <- control$space
    both <- intersect(names(ctx$space), names(args))
    if (length(both))
      stop("rr_tune: `", both[1L], "` is both fixed and in the search space.", call. = FALSE)
    if (is.character(learner)) {
      unknown <- setdiff(names(ctx$space), names(formals(.tune_fitter(learner))))
      if (length(unknown))
        stop("rr_tune: ", learner, "() has no argument `", unknown[1L], "`.", call. = FALSE)
    }
  }
  if (length(ctx$space)) {
    ctx$code <- lapply(ctx$space, .tune_code)
    s0 <- L$start(ctx)
    fm <- if (is.character(learner)) as.list(formals(.tune_fitter(learner))) else list()
    if (!is.null(L$prep)) ctx$pre <- L$prep(ctx)
    ctx$start <- lapply(stats::setNames(nm = names(ctx$space)), function(nm) {
      if (!is.null(s0[[nm]])) return(s0[[nm]])
      v <- fm[[nm]]
      if (is.call(v)) v <- tryCatch(eval(v, baseenv()), error = function(e) NULL)
      if (is.name(v) || is.null(v)) NULL else if (is.character(v)) v[1L] else v
    })
  }
  ctx
}

.tune_fitter <- function(name) {
  if (name == "frf") frf else get(paste0(name, ".default"), envir = topenv(), mode = "function")
}

.tune_final <- function(ctx, best) {
  a <- utils::modifyList(ctx$args, best)
  d <- ctx$fit %||% list(x = ctx$x, y = ctx$y, w = ctx$w)
  if (!is.null(d$w)) a[[ctx$L$weights_arg]] <- d$w
  ca <- .tune_cluster_arg(ctx)
  if (!is.null(ca) && length(ctx$cluster) == NROW(d$x)) a[[ca]] <- ctx$cluster
  ctx$final <- TRUE
  ctx$L$fit(ctx, d$x, d$y, a)
}

# Trials live in an environment while the search runs.
.tune_search <- function(ctx, control) {
  t0 <- proc.time()[[3L]]
  sp <- ctx$space
  d <- length(sp)
  kind <- vapply(ctx$code, function(z) as.integer(z$kind), 1L)
  snap <- lapply(ctx$code, `[[`, "at")
  U0 <- matrix(mapply(.tune_unit, sp, ctx$code, ctx$start), 1L)

  size <- prod(vapply(ctx$code, function(z)
    if (z$kind > 0L) z$kind else if (length(z$at)) length(z$at) else Inf, 1))
  method <- control$method
  if (method == "auto") method <- if (size <= control$trials) "grid" else "gp"
  exhaustive <- control$method != "grid" && size <= control$trials
  if (exhaustive) method <- "grid"

  if (ctx$whole) {
    folds <- list(NULL)
    fold_id <- NULL
  } else if (ctx$holdout) {
    folds <- lapply(ctx$valid, function(v) list(train = which(!v), test = which(v)))
  } else {
    fold_id <- .tune_folds(ctx$ys, control$folds, control$repeats, ctx$cluster, ctx$seed)
    folds <- unlist(lapply(fold_id, function(f)
      lapply(sort(unique(f)), function(k) list(train = which(f != k), test = which(f == k)))),
      recursive = FALSE)
  }
  ctx$foldid <- if (ctx$whole && ctx$holdout) ctx$valid[[1L]] else if (ctx$whole)
    .tune_folds(ctx$ys, control$folds, 1L, ctx$cluster, ctx$seed)[[1L]]
  K <- length(folds)
  fw <- if (ctx$whole) 1 else vapply(folds, function(f) sum(ctx$ws[f$test]), 1)

  S <- new.env(parent = emptyenv())
  S$U <- matrix(0, 0L, d)          # coordinates
  S$loss <- numeric(0)             # NA: failed
  S$status <- character(0)
  S$nf <- integer(0)
  S$sec <- numeric(0)
  S$share <- numeric(0)            # share of the training rows
  S$extra <- list()
  S$P <- list()
  S$errors <- character(0)
  S$best <- NA_integer_            # best trial scored on every fold and row
  S$best_fold <- NULL
  S$first_fold <- NULL             # losses of the defaults
  S$dsd <- numeric(0)              # spread over folds of the differences to the best trial

  values <- function(u) stats::setNames(lapply(seq_len(d), function(j)
    .tune_value(sp[[j]], ctx$code[[j]], u[j])), names(sp))
  show <- function(v) format(signif(ctx$metric$show(v), 5))
  mean_w <- function(v, ks) sum(v * fw[ks]) / sum(fw[ks])

  # Score the rows of U; fidelity `share` trains on that share of each training set.
  score <- function(U, race = control$race, share = 1) {
    m <- nrow(U)
    P <- lapply(seq_len(m), function(i) values(U[i, ]))
    cells <- vector("list", m)       # per trial, one cell per fold done
    alive <- rep(TRUE, m)
    loss <- rep(NA_real_, m)
    status <- rep("done", m)
    extra <- vector("list", m)
    sec <- numeric(m)
    nf <- integer(m)
    ff <- folds
    if (share < 1 && !ctx$whole) {      # a random share of each training set
      u <- tune_unif_cpp(ctx$n, ctx$seed, 0L)
      ff <- lapply(folds, function(f) {
        f$train <- sort(f$train[order(u[f$train])[seq_len(max(2L, ceiling(share * length(f$train))))]])
        f
      })
    }
    race <- race && K > 2L && share == 1
    # two folds, then the rest in up to two parts
    stages <- if (!race) list(seq_len(K)) else {
      rest <- 3:K
      c(list(1:2), if (length(rest) > 2L) split(rest, rep(1:2, c(1L, length(rest) - 1L))) else as.list(rest))
    }
    for (ks in stages) {
      a <- which(alive)
      if (!length(a)) break
      t1 <- proc.time()[[3L]]
      got <- ctx$L$score(ctx, P[a], ff[ks], share)
      sec[a] <- sec[a] + (proc.time()[[3L]] - t1) / length(a)
      for (q in seq_along(a)) {
        i <- a[q]
        cells[[i]] <- c(cells[[i]], got[[q]])
        nf[i] <- length(cells[[i]])
        done <- seq_len(nf[i])
        bad <- Filter(function(z) inherits(z, "error"), cells[[i]])
        r <- if (!length(bad)) .tune_combine(cells[[i]], fw[done])
        if (length(bad) || !all(is.finite(r$fold))) {
          alive[i] <- FALSE
          status[i] <- "failed"
          loss[i] <- NA_real_
          S$errors[as.character(length(S$loss) + i)] <-
            if (length(bad)) conditionMessage(bad[[1L]]) else "the loss is not finite"
          next
        }
        loss[i] <- mean_w(r$fold, done)
        extra[i] <- list(r$extra)
        if (nf[i] == K) {
          if (share == 1) {
            if (!length(S$loss) && i == 1L) S$first_fold <- r$fold
            if (!is.null(S$best_fold) && K > 1L)
              S$dsd <- c(S$dsd, stats::sd(r$fold - S$best_fold))
            if (is.null(S$best_fold) || loss[i] < mean_w(S$best_fold, done)) {
              S$best <- length(S$loss) + i
              S$best_fold <- r$fold
            }
          }
        } else if (race && length(S$dsd) >= 3L) {
          # The difference on the folds done estimates the one on all folds with this
          # standard error; the median guards against a few wild trials.
          gap <- mean_w(r$fold - S$best_fold[done], done)
          se <- stats::median(S$dsd) * sqrt(1 / nf[i] - 1 / K)
          if (gap > 1.5 * se) {
            alive[i] <- FALSE
            status[i] <- "dropped"
            loss[i] <- mean_w(S$best_fold, seq_len(K)) + gap
          }
        }
      }
    }
    if (share < 1) status[status == "done"] <- "dropped"
    new <- length(S$loss) + seq_len(m)
    S$U <- rbind(S$U, U)
    S$loss <- c(S$loss, loss)
    S$status <- c(S$status, status)
    S$nf <- c(S$nf, nf)
    S$sec <- c(S$sec, sec)
    S$share <- c(S$share, rep(share, m))
    S$extra <- c(S$extra, extra)
    S$P <- c(S$P, P)
    if (control$verbose)
      message(sprintf("  rr_tune: %d trials, best %s %s", length(S$loss), ctx$metric$name,
                      if (is.na(S$best)) "-" else show(S$loss[S$best])))
    new
  }
  late <- function() proc.time()[[3L]] - t0 > control$time.limit
  batches <- function(U) {
    size <- if (method == "grid" && !is.null(ctx$L$batch)) min(nrow(U), ctx$L$batch) else control$batch
    for (lo in seq(1L, by = size, length.out = ceiling(nrow(U) / size))) {
      if (late()) break
      score(U[lo:min(nrow(U), lo + size - 1L), , drop = FALSE])
    }
  }
  design <- function(m, spread) tune_design_cpp(m, kind, snap, spread, ctx$seed, S$U)
  # failed trials count as the worst loss seen
  propose <- function(m, how, rows = seq_along(S$loss)) {
    y <- S$loss[rows]
    if (all(is.na(y))) return(design(m, FALSE))
    y[is.na(y)] <- max(y, na.rm = TRUE)
    tune_propose_cpp(S$U[rows, , drop = FALSE], y, kind, snap,
                     match(how, c("tpe", "gp", "forest")) - 1L, m, ctx$seed, length(S$loss))
  }

  N <- control$trials
  if (method == "grid") {
    G <- .tune_grid(sp, ctx$code, if (exhaustive) Inf else control$grid.levels)
    score(U0)
    G <- G[!apply(G, 1L, function(g) all(abs(g - U0[1L, ]) < 1e-9)), , drop = FALSE]
    if (nrow(G)) batches(G)
  } else if (method == "hyperband") {
    .tune_hyperband(ctx, S, N, U0, score, propose, design, late)
  } else {
    score(U0)
    if (N > 1L) {
      m0 <- if (method %in% c("random", "sobol")) N
            else min(N, control$initial %||% max(4L, min(10L, N %/% 4L)))
      if (m0 > 1L) {
        U <- design(m0 - 1L, method != "random")
        if (nrow(U)) batches(U)
      }
      while (length(S$loss) < N && !late()) {
        before <- length(S$loss)
        score(propose(min(control$batch, N - before), method))
      }
    }
  }
  if (is.na(S$best)) {
    msg <- unique(S$errors)
    stop("rr_tune: no trial of ", ctx$name, "() succeeded",
         if (length(msg)) paste0(": ", msg[1L]) else "", ".", call. = FALSE)
  }

  kept <- isTRUE(ctx$L$steady) && S$best != 1L && !is.null(S$first_fold) && K > 2L &&
    .tune_rests_on_one(S$first_fold - S$best_fold)
  if (kept) S$best <- 1L
  if (!is.null(ctx$L$prefer)) S$best <- ctx$L$prefer(S$P, ifelse(S$status == "done", S$loss, NA), S$best)

  ok <- !is.na(S$loss)
  shown <- S$loss
  shown[ok] <- ctx$metric$show(S$loss[ok])
  cols <- lapply(names(sp), function(nm) {
    v <- lapply(S$P, `[[`, nm)
    if (all(vapply(v, function(z) is.atomic(z) && length(z) == 1L, NA))) unlist(v)
    else vapply(v, .tune_show, "")
  })
  names(cols) <- names(sp)
  tb <- data.frame(trial = seq_along(S$loss), cols, value = shown, loss = S$loss,
                   folds = S$nf, status = S$status, seconds = round(S$sec, 3),
                   check.names = FALSE, stringsAsFactors = FALSE)
  if (any(S$share < 1)) tb$rows <- signif(S$share, 3)
  # what was found within the trial (rounds, lambda), as arguments
  found <- S$extra[[S$best]]
  best <- c(S$P[[S$best]], found)
  if (!is.null(ctx$L$finish)) best <- ctx$L$finish(best)
  first <- which(S$share == 1)[1L]
  structure(list(learner = ctx$name, best = best, best_args = best,
                 value = shown[S$best], default_value = if (S$status[first] == "failed") NA_real_ else shown[first],
                 metric = ctx$metric$name, trials = tb, errors = S$errors, args = ctx$args,
                 space = sp, method = method,
                 folds = if (ctx$holdout) .tune_valid_label(ctx) else if (ctx$whole) ctx$L$whole_label
                         else if (length(fold_id) == 1L) fold_id[[1L]] else fold_id,
                 validation = if (ctx$holdout && !is.list(control$validation)) lapply(ctx$valid, which),
                 kept_defaults = kept, seed = ctx$seed, seconds = proc.time()[[3L]] - t0),
            class = "rr_tune")
}

.tune_valid_label <- function(ctx) {
  m <- vapply(ctx$valid, sum, 1L)
  if (length(m) == 1L) paste("a validation set of", m, "rows")
  else paste(length(m), "validation sets of about", round(mean(m)), "rows")
}

# Does a gain over the defaults (one value per fold) go away without its best fold?
.tune_rests_on_one <- function(gain) sum(gain[-which.max(gain)]) <= 0

# A trial's cells to one loss per fold, and the settings found on the way. A cell is a list
# with `loss`, or with the course of the loss in `curve` (one value per `at`), whose best
# point is chosen on the folds together.
.tune_combine <- function(cells, w) {
  if (is.null(cells[[1L]]$curve))
    return(list(fold = vapply(cells, `[[`, 1, "loss"),
                extra = .tune_found(lapply(cells, `[[`, "found"))))
  len <- max(vapply(cells, function(z) length(z$curve), 1L))
  M <- vapply(cells, function(z) c(z$curve, rep(z$curve[length(z$curve)], len - length(z$curve))),
              numeric(len))
  dim(M) <- c(len, length(cells))
  i <- which.min(M %*% w)
  if (!length(i)) return(list(fold = rep(NA_real_, length(cells))))
  list(fold = M[i, ], extra = cells[[1L]]$at(i))
}
# numbers found in each fold: their median
.tune_found <- function(f) {
  if (is.null(f[[1L]])) return(NULL)
  lapply(stats::setNames(nm = names(f[[1L]])), function(nm) {
    v <- stats::median(vapply(f, `[[`, 1, nm))
    if (is.integer(f[[1L]][[nm]])) as.integer(round(v)) else v
  })
}

.tune_grid <- function(sp, code, levels) {
  ax <- lapply(names(sp), function(nm) {
    z <- code[[nm]]
    if (z$kind > 0L) return(seq_len(z$kind) - 1)
    k <- if (length(levels) == 1L && is.null(names(levels))) levels
         else if (nm %in% names(levels)) levels[[nm]] else 3
    if (length(z$at)) {
      if (sp[[nm]]$type == "set" || length(z$at) <= k) return(z$at)
      return(z$at[unique(round(seq(1, length(z$at), length.out = k)))])
    }
    seq(0, 1, length.out = k)
  })
  m <- prod(lengths(ax))
  if (m > 20000)
    stop("rr_tune: the grid has ", format(m, big.mark = ","), " combinations; use fewer ",
         "settings, a smaller `grid.levels`, or another method.", call. = FALSE)
  as.matrix(expand.grid(ax, KEEP.OUT.ATTRS = FALSE))
}

# Hyperband with TPE proposals (BOHB). A bracket starts many trials on a share of the
# training rows and keeps the best third at three times the share, up to all rows. `N`
# counts evaluations on all rows. Shares below about 200 training rows are not used.
.tune_hyperband <- function(ctx, S, N, U0, score, propose, design, late) {
  n <- if (ctx$holdout) sum(!ctx$valid[[1L]]) else ctx$n * 0.8
  smax <- max(0L, min(3L, floor(log(n / 200, 3) + 1e-9)))
  score(U0)
  spent <- 1
  s <- smax
  first <- TRUE
  while (spent < N && !late()) {
    m <- ceiling((smax + 1) / (s + 1) * 3^s)
    while (s > 0 && spent + m * 3^-s > N && !first) {    # a bracket the budget still allows
      s <- s - 1L
      m <- ceiling((smax + 1) / (s + 1) * 3^s)
    }
    if (s == 0) m <- min(m, max(1L, ceiling(N - spent)))
    # a model needs trials at one share: the largest share with enough of them
    tab <- table(S$share)
    big <- as.numeric(names(tab))[tab >= max(8L, 2L * length(ctx$space))]
    U <- if (length(big)) {
      at <- which(abs(S$share - max(big)) < 1e-9)
      k <- ceiling(m * 0.8)
      rbind(propose(k, "tpe", at), if (m > k) tune_design_cpp(m - k, vapply(ctx$code, function(z)
        as.integer(z$kind), 1L), lapply(ctx$code, `[[`, "at"), FALSE, ctx$seed + length(S$loss), S$U))
    } else design(m, TRUE)
    if (!nrow(U)) break
    for (r in s:0) {
      share <- 3^-r
      id <- score(U, race = r == 0, share = share)
      spent <- spent + nrow(U) * share
      if (r == 0 || late()) break
      keep <- order(S$loss[id])[seq_len(max(1L, floor(nrow(U) / 3)))]
      U <- U[keep, , drop = FALSE]
    }
    first <- FALSE
    s <- if (s == 0) smax else s - 1L
  }
}

# ---- `tune =` in the fitters --------------------------------------------------

# Called at the top of a fitter: `call` its match.call(), `env` its frame. The arguments
# the caller supplied stay fixed; the fit with the settings found is returned.
.tune_from_fitter <- function(name, tune, call, env, x, y, xname = "x") {
  control <- .tune_as_control(tune, name)
  given <- setdiff(names(call)[-1L], c("", "...", xname, "y", "tune", "formula", "data"))
  fm <- names(formals(.tune_fitter(name)))
  dots <- if ("..." %in% fm) eval(quote(list(...)), env) else list()
  given <- given[given %in% fm]
  args <- stats::setNames(lapply(given, get, envir = env, inherits = FALSE), given)
  args <- c(args, dots)
  args <- args[!grepl("^autotune", names(args))]
  if (isTRUE(control$from_autotune))      # these described the old search
    args <- args[setdiff(names(args), c("nfold", "ncross", "stratify", "cv.1se", "pmethod"))]
  if (name == "boosted_trees" && !is.null(args$eval_set)) {
    if (!is.null(control$validation))
      stop("boosted_trees: give `eval_set` or a `validation` set in `tune`, not both.", call. = FALSE)
    if (length(control$folds) > 1L || control$repeats > 1L)
      stop("boosted_trees: with an `eval_set` tuning uses that set; `folds` and `repeats` are for ",
           "cross-validation.", call. = FALSE)
    control$validation <- .tune_as_validation(args$eval_set)
    control$refit <- FALSE
    control$rounds_to_best <- !identical(args$use_best_model, FALSE)
    args[c("eval_set", "use_best_model")] <- NULL
  }
  # meep() passes the clusters, and stops after the search when it wants the settings only
  ctx <- .tune_context(name, x, y, args, NULL, control$cluster, control)
  if (!length(ctx$space)) {
    message(name, ": every setting that could be tuned is fixed; fitting as given.")
    fit <- .tune_final(ctx, list())
  } else {
    res <- .tune_search(ctx, control)
    if (isTRUE(control$search_only)) return(list(tuning = res))
    fit <- .tune_final(ctx, res$best_args)
    res$best_args <- NULL
    fit$tuning <- res
    if (isTRUE(control$from_autotune)) fit$autotune <- c(res$best, list(grid = res$trials))
  }
  fit$call <- call
  fit
}

.tune_given <- function(tune) !is.null(tune) && !identical(tune, FALSE)

# ---- the deprecated `autotune` ------------------------------------------------

.autotune_warn <- function(name, what)
  .Deprecated(msg = paste0(name, "(): `autotune` is deprecated; ", what, "."))

# `autotune = TRUE` in ares() and krls() as a value of `tune`.
.autotune_as_tune <- function(name, nfold, ncross, seed) {
  .autotune_warn(name, "use `tune = TRUE`, which now does the search; see rr_tune()")
  count <- function(v, default) if (is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 1) v else default
  control <- rr_tune_control(folds = max(2L, count(nfold, 5L)), repeats = count(ncross, 1L),
                             seed = if (is.numeric(seed)) as.integer(seed[1L]))
  control$from_autotune <- TRUE
  control
}

# One line on the settings chosen, for the print methods of the fits.
.tune_line <- function(tuning) {
  if (is.null(tuning)) return(invisible())
  b <- tuning$best
  cat("  Tuned: ", paste0(names(b), " = ", vapply(b, .tune_show, ""), collapse = ", "), "\n", sep = "")
}

# ---- Methods ------------------------------------------------------------------

#' @export
print.rr_tune <- function(x, ...) {
  st <- table(factor(x$trials$status, levels = c("done", "dropped", "failed")))
  cat("Tuned ", if (x$learner == "custom") "learner" else paste0(x$learner, "()"), ": ",
      nrow(x$trials), " trials (", x$method, "), ", format(round(x$seconds, 1)), " s",
      if (st[["dropped"]]) paste0("; ", st[["dropped"]], " stopped early"),
      if (st[["failed"]]) paste0("; ", st[["failed"]], " failed"), "\n", sep = "")
  cat("  ", x$metric, ": ", format(signif(x$value, 5)), " (defaults: ",
      format(signif(x$default_value, 5)), "), ",
      if (is.character(x$folds)) x$folds
      else paste0(length(unique(unlist(x$folds))), "-fold cross-validation",
                  if (is.list(x$folds)) paste0(", ", length(x$folds), " repeats")), "\n", sep = "")
  if (isTRUE(x$kept_defaults))
    cat("  the defaults are kept: the gain of the best trial rests on a single fold\n")
  for (nm in names(x$best)) cat("  ", nm, " = ", .tune_show(x$best[[nm]]), "\n", sep = "")
  invisible(x)
}

#' @export
predict.rr_tune <- function(object, newdata, ...) {
  if (is.null(object$fit))
    stop("predict.rr_tune: there is no final fit; use fit = TRUE in rr_tune().", call. = FALSE)
  if (object$learner == "custom") return(object$fit$predict(object$fit$object, newdata))
  stats::predict(object$fit, newdata, ...)
}

#' Plot a search
#'
#' The first panel shows the metric of each trial and the best so far; the others show it
#' against each setting. Hollow points are trials that were stopped early.
#'
#' @param x A result of [rr_tune()], or the `$tuning` element of a tuned fit.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' x <- matrix(rnorm(200 * 3), 200)
#' tn <- rr_tune("cart", x, factor(x[, 1] > 0), trials = 12, seed = 1)
#' plot(tn)
#' @export
plot.rr_tune <- function(x, ...) {
  tb <- x$trials[!is.na(x$trials$value), ]
  pr <- names(x$space)
  k <- length(pr) + 1L
  nc <- ceiling(sqrt(k))
  old <- graphics::par(mfrow = c(ceiling(k / nc), nc), mar = c(4, 4, 1.5, 0.5), mgp = c(2.3, 0.7, 0))
  on.exit(graphics::par(old))
  full <- tb$status == "done"
  # poor trials would flatten the rest
  worse <- if (x$metric == "auc") -tb$value else tb$value
  lim <- range(tb$value[worse <= stats::quantile(worse, 0.9)])
  pch <- ifelse(full, 19, 1)
  col <- ifelse(tb$loss == min(tb$loss[full]) & full, "#C0392B", "#2C6E9B")
  graphics::plot(tb$trial, tb$value, ylim = lim, pch = pch, col = col, xlab = "trial", ylab = x$metric)
  run <- if (x$metric == "auc") cummax else cummin
  graphics::lines(tb$trial[full], run(tb$value[full]), type = "s", col = "grey40")
  for (nm in pr) {
    v <- tb[[nm]]
    p <- x$space[[nm]]
    if (is.numeric(v)) {
      graphics::plot(v, tb$value, ylim = lim, pch = pch, col = col, xlab = nm, ylab = x$metric,
                     log = if (isTRUE(p$log)) "x" else "")
    } else {
      f <- factor(v)
      graphics::plot(as.integer(f), tb$value, ylim = lim, pch = pch, col = col, xlab = nm,
                     ylab = x$metric, xaxt = "n", xlim = c(0.5, nlevels(f) + 0.5))
      graphics::axis(1, seq_len(nlevels(f)), levels(f))
    }
  }
  invisible(x)
}
