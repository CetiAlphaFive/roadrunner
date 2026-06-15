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

.rr_na_action_x <- function(x, y = NULL, weights = NULL,
                            na.action = c("impute", "omit"),
                            prefix = "fit", min_rows = 3L) {
  na.action <- match.arg(na.action)
  na_medians <- NULL
  keep <- NULL
  if (any(is.nan(x)) || any(is.infinite(x)))
    stop(prefix, ": x contains NaN or +/-Inf values; aborting fit.",
         " (NA is handled via `na.action`; NaN / Inf are not.)", call. = FALSE)
  na_x <- is.na(x)
  if (any(na_x)) {
    rows_aff <- sum(rowSums(na_x) > 0L)
    cols_aff <- sum(colSums(na_x) > 0L)
    if (na.action == "impute") {
      na_medians <- vapply(seq_len(ncol(x)),
                           function(j) stats::median(x[, j], na.rm = TRUE),
                           numeric(1L))
      names(na_medians) <- colnames(x)
      if (any(!is.finite(na_medians)))
        stop(prefix, ": na.action='impute' but at least one x column is",
             " entirely NA; cannot compute median. Drop the column or",
             " pass na.action='omit'.", call. = FALSE)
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
  list(x = x, y = y, weights = weights, na.medians = na_medians, keep = keep)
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
             " entirely NA. Drop the column or pass na.action='omit'.",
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
      warning("Missing values in newdata but no medians stored (training used",
              " na.action='omit'); the affected ", nrow_aff,
              " row(s) will return NA predictions.", call. = FALSE)
    }
  }
  list(x = xnew, na_rows_mask = na_rows_mask)
}
