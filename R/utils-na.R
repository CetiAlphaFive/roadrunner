# Shared missing-value (NA) handling for X across roadrunner learners.
#
# Contract:
#   * NA in X -> imputed with per-column median ("impute") or dropped by row
#     ("omit"), governed by `na.action`.
#   * NaN / +-Inf in X -> ALWAYS a hard error (never imputed/omitted).
#   * y and weights are NEVER imputed or omit-tolerated here; the caller
#     validates them separately. (.rr_na_action_x only *subsets* y/weights to
#     match dropped X rows under "omit".)
# Internal; not exported.

# The response of a model frame, as stats::model.response() returns it but
# without names. model.response() attaches the row names as names, one
# string per row, which on a large data set costs as much as the fit.
.rr_model_response <- function(mf) {
  if (!attr(attr(mf, "terms"), "response")) return(NULL)
  v <- mf[[1L]]
  if (is.matrix(v) && ncol(v) == 1L) dim(v) <- NULL
  v
}

.rr_na_action_x <- function(x, y = NULL, weights = NULL,
                            na.action = c("impute", "omit"),
                            prefix = "fit", min_rows = 3L,
                            force_medians = FALSE) {
  na.action <- match.arg(na.action)
  na_medians <- NULL
  keep <- NULL
  # Every value finite: no NA, NaN or Inf, and none of the element-wise checks
  # below is needed.
  clean <- is.double(x) && rr_all_finite_cpp(x)
  if (!clean && (any(is.nan(x)) || any(is.infinite(x))))
    stop(prefix, ": x contains NaN or +/-Inf values; aborting fit.",
         " (NA is handled via `na.action`; NaN / Inf are not.)", call. = FALSE)
  na_x <- if (clean) NULL else is.na(x)
  if (!clean && any(na_x)) {
    rows_aff <- sum(rowSums(na_x) > 0L)
    cols_aff <- sum(colSums(na_x) > 0L)
    if (na.action == "impute") {
      na_medians <- vapply(seq_len(ncol(x)),
                           function(j) stats::median(x[, j], na.rm = TRUE),
                           numeric(1L))
      names(na_medians) <- colnames(x)
      if (any(!is.finite(na_medians)))
        stop(prefix, ": na.action='impute' but at least one x column is",
             " entirely NA; cannot compute median. Drop the column: ",
             paste((colnames(x) %||% paste0("V", seq_len(ncol(x))))[!is.finite(na_medians)],
                   collapse = ", "), ".", call. = FALSE)
      for (j in seq_len(ncol(x))) {
        na_j <- na_x[, j]
        if (any(na_j)) x[na_j, j] <- unname(na_medians[j])
      }
      warning("Missing values in X: median-imputed ", sum(na_x),
              " NA value(s) across ", rows_aff, " row(s) and ", cols_aff,
              " column(s). Column medians are stored on the fit and reapplied",
              " at predict() time. Pass `na.action='omit'` to drop incomplete",
              " rows instead.", call. = FALSE)
    } else {
      keep <- rowSums(na_x) == 0L
      warning("Missing values in X: dropped ", sum(!keep),
              " incomplete row(s) (across ", cols_aff,
              " column(s) with NA). Pass `na.action='impute'` to median-impute",
              " instead.", call. = FALSE)
      x <- x[keep, , drop = FALSE]
      if (!is.null(y)) y <- y[keep]
      if (!is.null(weights)) weights <- weights[keep]
      if (nrow(x) < min_rows)
        stop(prefix, ": na.action='omit' left fewer than ", min_rows,
             " rows; aborting.", call. = FALSE)
    }
  }
  # A categorical predictor was filled before `x` was built (see
  # .rr_na_fill_cat): store the medians of every column all the same, so that
  # predict() can fill a missing numeric value too.
  if (is.null(na_medians) && isTRUE(force_medians) && na.action == "impute" && ncol(x)) {
    na_medians <- vapply(seq_len(ncol(x)), function(j) stats::median(x[, j]), numeric(1L))
    names(na_medians) <- colnames(x)
  }
  if (!is.null(attr(x, "rr_na_force"))) attr(x, "rr_na_force") <- NULL
  list(x = x, y = y, weights = weights, na.medians = na_medians, keep = keep)
}

# ---------------------------------------------------------------------------
# Missing values in categorical predictors (factor, character, logical)
# ---------------------------------------------------------------------------
# These are handled in the data frame, before it is expanded to numeric
# columns: a missing value takes the column's most frequent level (ties: the
# first level in level order). Filling the indicator columns one by one with
# their medians, which is what happens when the missing value is left to the
# numeric helpers, picks the most frequent level only when it covers more
# than half the rows.
#
# One rule for what a fit stores: if `na.action = "impute"` and any predictor
# has a missing value, the fit stores a fill value for every predictor (the
# levels here in `$na.modes`, the medians in `$na.medians`); otherwise it
# stores none and predict() returns NA for a row with a missing value.

.rr_is_cat <- function(v) is.factor(v) || is.character(v) || is.logical(v)

# The most frequent value of a categorical vector, NA when it has none.
.rr_mode_level <- function(v) {
  if (is.factor(v)) {
    tab <- tabulate(v, nlevels(v))
    return(if (any(tab > 0L)) levels(v)[which.max(tab)] else NA_character_)
  }
  u <- sort(unique(v[!is.na(v)]))
  if (!length(u)) return(u[NA_integer_])
  u[which.max(tabulate(match(v, u), length(u)))]
}

# The predictor columns of a model frame: not the response, not "(weights)".
.rr_mf_predictors <- function(mf) {
  nm <- names(mf)
  keep <- !startsWith(nm, "(")
  resp <- attr(attr(mf, "terms"), "response")
  if (length(resp) && resp > 0L) keep[resp] <- FALSE
  nm[keep]
}

# Fit time. `df` is a data frame of predictors or a model frame, `cols` the
# predictor columns to look at. Returns
#   df       the data frame, categorical NAs filled under "impute";
#   modes    named list of fill values, one per categorical column, or NULL;
#   force    TRUE when the numeric helper must store its medians as well;
#   na_rows  under "omit", the rows with a missing categorical value (the
#            caller sets them to NA in the numeric matrix so that
#            .rr_na_action_x drops them whatever the encoding).
# The columns are read from the unclassed list: `[[.data.frame` costs more
# than everything else here when nothing is missing.
.rr_na_fill_cat <- function(df, cols = names(df), na.action = c("impute", "omit"),
                            prefix = "fit") {
  out <- list(df = df, modes = NULL, force = FALSE, na_rows = NULL)
  if (anyDuplicated(names(df)))
    stop(prefix, ": x has duplicated column names: ",
         paste(unique(names(df)[duplicated(names(df))]), collapse = ", "),
         ". predict() matches columns by name, so they must differ.", call. = FALSE)
  l <- unclass(df)[cols]
  is_cat <- vapply(l, .rr_is_cat, logical(1L), USE.NAMES = FALSE)
  if (!any(is_cat)) return(out)
  na.action <- match.arg(na.action)
  cat_cols <- cols[is_cat]
  cat_na <- vapply(l[is_cat], anyNA, logical(1L), USE.NAMES = FALSE)
  if (na.action == "omit") {
    if (any(cat_na))
      out$na_rows <- which(Reduce(`|`, lapply(l[cat_cols[cat_na]], is.na)))
    return(out)
  }
  if (!any(cat_na) && !any(vapply(l[!is_cat], anyNA, logical(1L), USE.NAMES = FALSE)))
    return(out)
  modes <- lapply(l[is_cat], .rr_mode_level)
  names(modes) <- cat_cols
  bad <- vapply(modes, function(m) length(m) != 1L || is.na(m), logical(1L))
  if (any(bad))
    stop(prefix, ": na.action='impute' but categorical column `", cat_cols[bad][1L],
         "` is entirely NA. Drop the column or pass na.action='omit'.", call. = FALSE)
  n_na <- 0L
  for (cn in cat_cols[cat_na]) {
    miss <- is.na(l[[cn]])
    n_na <- n_na + sum(miss)
    df[[cn]][miss] <- modes[[cn]]
  }
  if (n_na)
    warning("Missing values in X: imputed ", n_na, " NA value(s) in ", sum(cat_na),
            " factor column(s) with the most frequent level. The levels are stored and",
            " reapplied at predict(). Pass `na.action='omit'` to drop incomplete rows",
            " instead.", call. = FALSE)
  out$df <- df
  out$modes <- modes
  out$force <- TRUE
  out
}

# Predict time: fill the categorical NAs of `df` with the stored levels.
# Returns the data frame and `na_rows`, the rows that still have a missing
# categorical value (no stored level): the caller makes them NA predictions.
.rr_na_fill_cat_new <- function(df, modes = NULL, cols = names(df)) {
  l <- unclass(df)[cols]
  hit <- vapply(l, function(v) .rr_is_cat(v) && anyNA(v), logical(1L), USE.NAMES = FALSE)
  if (!any(hit)) return(list(df = df, na_rows = integer(0)))
  left <- logical(nrow(df))
  n_fill <- 0L
  for (cn in cols[hit]) {
    v <- l[[cn]]
    m <- modes[[cn]]
    if (is.null(m)) {
      left <- left | is.na(v)
      next
    }
    miss <- is.na(v)
    if (is.factor(v) && !(m %in% levels(v))) levels(v) <- c(levels(v), m)
    v[miss] <- m
    df[[cn]] <- v
    n_fill <- n_fill + sum(miss)
  }
  if (n_fill)
    warning("Missing values in newdata: imputed ", n_fill, " factor value(s) with the",
            " levels stored from training.", call. = FALSE)
  list(df = df, na_rows = which(left))
}

# Predict time, data frame under a stored encoding: fill the stored levels,
# replay the encoding, and make a row with an unfilled categorical value all
# NA (the "means" encoding would otherwise give it the grand means).
.rr_encode_apply_na <- function(newdata, object, prefix = "predict") {
  ei <- object$encoding_info
  if (!is.data.frame(newdata)) newdata <- as.data.frame(newdata, stringsAsFactors = FALSE)
  ff <- .rr_na_fill_cat_new(newdata, object$na.modes, cols = intersect(ei$orig_names, names(newdata)))
  x <- rr_encode_apply(ff$df, ei, prefix = prefix)$x
  if (length(ff$na_rows)) x[ff$na_rows, ] <- NA_real_
  x
}

.rr_na_df_x <- function(df, na.action = c("impute", "omit"),
                        prefix = "fit", min_rows = 3L) {
  na.action <- match.arg(na.action)
  num_names <- names(df)[vapply(df, is.numeric, logical(1L))]
  na_medians <- NULL
  keep <- NULL
  if (length(num_names) && anyNA(df[, num_names, drop = FALSE])) {
    if (na.action == "impute") {
      na_medians <- vapply(num_names,
                           function(jn) stats::median(df[[jn]], na.rm = TRUE),
                           numeric(1L))
      names(na_medians) <- num_names
      if (any(!is.finite(na_medians)))
        stop(prefix, ": na.action='impute' but at least one numeric column is",
             " entirely NA. Drop the column: ",
             paste(num_names[!is.finite(na_medians)], collapse = ", "), ".",
             call. = FALSE)
      n_na <- 0L
      for (jn in num_names) {
        na_j <- is.na(df[[jn]])
        if (any(na_j)) {
          df[[jn]][na_j] <- na_medians[[jn]]
          n_na <- n_na + sum(na_j)
        }
      }
      warning("Missing values in X: median-imputed ", n_na,
              " NA value(s) across numeric column(s). Column medians stored",
              " and reapplied at predict().", call. = FALSE)
    } else {
      keep <- stats::complete.cases(df[, num_names, drop = FALSE])
      warning("Missing values in X: dropped ", sum(!keep),
              " incomplete row(s).", call. = FALSE)
      df <- df[keep, , drop = FALSE]
      if (nrow(df) < min_rows)
        stop(prefix, ": na.action='omit' left fewer than ", min_rows,
             " rows; aborting.", call. = FALSE)
    }
  }
  # NOTE: under "omit" the caller must subset y/weights itself via `keep`
  # (unlike .rr_na_action_x, this helper has no y/weights to subset).
  list(df = df, na.medians = na_medians, keep = keep)
}

# POSITIONAL CONTRACT: na.medians is aligned to xnew BY POSITION (column
# order), not by name -- column j of xnew is filled with na.medians[j].
# Callers MUST therefore pass an xnew whose columns match the stored
# medians' order exactly: no intercept column, and the same factor /
# data.frame expansion order used at fit time. Mis-ordered columns will
# impute with the wrong medians silently (this caused two prior bugs).
.rr_na_impute_newdata <- function(xnew, na.medians = NULL,
                                  prefix = "predict") {
  na_rows_mask <- logical(nrow(xnew))
  if (any(is.na(xnew))) {
    nrow_aff <- sum(rowSums(is.na(xnew)) > 0L)
    if (!is.null(na.medians)) {
      for (j in seq_len(ncol(xnew))) {
        na_j <- is.na(xnew[, j])
        if (any(na_j)) xnew[na_j, j] <- unname(na.medians[j])
      }
      warning("Missing values in newdata: median-imputed ", nrow_aff,
              " row(s) using the column medians stored from training.",
              call. = FALSE)
    } else {
      na_rows_mask <- rowSums(is.na(xnew)) > 0L
      xnew[is.na(xnew)] <- 0
      warning("Missing values in newdata but no medians stored (the training data had",
              " no missing values, or na.action='omit' was used); the affected ", nrow_aff,
              " row(s) will return NA predictions.", call. = FALSE)
    }
  }
  list(x = xnew, na_rows_mask = na_rows_mask)
}
