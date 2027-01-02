# Shared helpers that turn a data frame, a model frame or new data into the
# numeric design matrix of a fit. Internal; not exported.
#
# The rules they enforce, for every learner:
#   * a factor or character predictor with a single value adds a column of
#     zeros instead of stopping in contrasts();
#   * at predict() a categorical predictor takes the training levels and the
#     training kind (ordered or not), whatever the class in newdata, so it is
#     expanded with the contrasts of the fit;
#   * new data with column names is matched to the fit by name.

# stats::model.matrix() for terms and a model frame, except that a categorical
# variable with one level becomes a numeric column of zeros under its own name.
.rr_model_matrix <- function(object, data, ...) {
  if (...length() == 0L && !is.null(mm <- .rr_plain_matrix(object, data))) return(mm)
  cls <- unclass(data)
  one <- vapply(seq_along(cls), function(j) {
    v <- cls[[j]]
    if (is.factor(v)) nlevels(v) == 1L
    else is.character(v) && is.null(dim(v)) && length(v) > 0L && length(unique(v)) == 1L
  }, logical(1L))
  resp <- attr(attr(data, "terms"), "response")
  if (length(resp) && resp > 0L) one[resp] <- FALSE
  for (j in which(one)) data[[j]] <- as.numeric(ifelse(is.na(cls[[j]]), NA, 0))
  stats::model.matrix(object, data, ...)
}

# TRUE if a column of the list `l` needs levels (factor, character or logical).
.rr_any_cat <- function(l) {
  for (v in unclass(l)) if (is.factor(v) || is.character(v) || is.logical(v)) return(TRUE)
  FALSE
}

# model.matrix() for terms that are single numeric columns of the model frame:
# the same matrix with the same attributes. NULL when the terms or the columns
# are anything else.
.rr_plain_matrix <- function(tt, mf) {
  if (!inherits(tt, "terms") || is.null(attr(mf, "terms")) || !is.null(attr(tt, "offset")))
    return(NULL)
  lab <- attr(tt, "term.labels")
  int <- attr(tt, "intercept") == 1L
  resp <- attr(attr(mf, "terms"), "response")
  if (length(resp) && resp > 0L && names(mf)[resp] %in% lab) return(NULL)
  if (!length(lab) || any(attr(tt, "order") != 1L) || anyDuplicated(names(mf)) ||
      !all(lab %in% names(mf)))
    return(NULL)
  rn <- attr(mf, "row.names")
  x <- rr_design_cpp(.subset(mf, lab), length(rn), int)
  if (is.null(x)) return(NULL)
  dimnames(x) <- list(as.character(rn), if (int) c("(Intercept)", lab) else lab)
  attr(x, "assign") <- if (int) 0L:length(lab) else seq_along(lab)
  x
}

# The linear predictor of a single ols() or logreg() fit for new data made of
# plain, finite numbers, with the names predict() gives it. NULL for anything
# else (factors, transformations, missing values, dropped columns, ...), which
# predict() then handles in general.
.rr_plain_eta <- function(object, newdata) {
  if (!is.null(object$boot) || !is.null(object$encoding_info) || !is.null(object$factor_info) ||
      any(object$aliased))
    return(NULL)
  b <- object$coefficients
  nm <- names(b)
  i0 <- which(nm == "(Intercept)")
  if (length(i0) > 1L || (length(i0) && i0 != 1L)) return(NULL)
  b0 <- 0
  if (length(i0)) {
    b0 <- b[[1L]]
    b <- b[-1L]
    nm <- nm[-1L]
  }
  if (!length(b) || anyDuplicated(nm)) return(NULL)
  if (is.data.frame(newdata)) {
    tt <- object$terms
    if (!is.null(tt)) {
      vars <- attr(tt, "variables")
      ri <- attr(tt, "response")
      vn <- character(0)
      for (i in seq_len(length(vars) - 1L)) {
        if (i == ri) next
        if (!is.name(vars[[i + 1L]])) return(NULL)
        vn <- c(vn, as.character(vars[[i + 1L]]))
      }
      # main effects only: one coefficient per variable, under its own name
      if (!identical(attr(tt, "term.labels"), nm) || !setequal(vn, nm) ||
          !all(attr(tt, "dataClasses")[nm] %in% "numeric"))
        return(NULL)
    }
    if (anyDuplicated(names(newdata)) || !all(nm %in% names(newdata))) return(NULL)
    rn <- attr(newdata, "row.names")
    eta <- rr_eta_cols_cpp(.subset(newdata, nm), length(rn), b, b0)
    if (!is.null(eta) && (!is.null(tt) || .row_names_info(newdata) > 0L))
      names(eta) <- as.character(rn)
  } else if (is.matrix(newdata) && is.double(newdata) && !is.object(newdata) &&
             is.null(object$terms)) {
    cn <- colnames(newdata)
    if (ncol(newdata) != length(b) || !(is.null(cn) || identical(cn, nm))) return(NULL)
    eta <- rr_eta_mat_cpp(newdata, b, b0)
    if (!is.null(eta)) names(eta) <- rownames(newdata)
  } else {
    return(NULL)
  }
  eta
}

# Column names for a message: the first ten, then a count of the rest.
.rr_name_list <- function(nm, max = 10L) {
  if (length(nm) <= max) return(paste(nm, collapse = ", "))
  paste0(paste(nm[seq_len(max)], collapse = ", "), " and ", length(nm) - max, " more")
}

# Dates, date-times and time differences of a data frame as numbers.
.rr_time_num <- function(df) {
  is_time <- vapply(df, inherits, logical(1L), what = c("Date", "POSIXct", "difftime"))
  for (j in which(is_time)) df[[j]] <- as.numeric(df[[j]])
  df
}

# A categorical column of newdata on the training levels. `ordered` is what the
# fit recorded; NULL (a fit made before it was recorded) keeps the column's own.
.rr_relevel <- function(v, levels, ordered = NULL) {
  if (is.null(ordered) || is.na(ordered)) ordered <- is.ordered(v)
  factor(as.character(v), levels = levels, ordered = ordered)
}

# Model frame of newdata: give each factor the kind (ordered or not) that the
# variable had in training, read from the "dataClasses" of the stored terms.
.rr_match_classes <- function(mf, tt) {
  cl <- attr(tt, "dataClasses")
  for (vn in intersect(names(cl), names(mf))) {
    v <- mf[[vn]]
    if (!is.factor(v)) next
    want <- cl[[vn]] == "ordered"
    if (is.ordered(v) != want && cl[[vn]] %in% c("ordered", "factor", "character"))
      mf[[vn]] <- factor(as.character(v), levels = levels(v), ordered = want)
  }
  mf
}

# A data frame without categorical columns as a double matrix. Logical columns
# become 0/1 and dates, date-times and time differences their numeric value, as
# model.matrix() does for a formula. Any other column is an error.
.rr_num_matrix <- function(df, prefix = "fit", what = "x") {
  df <- .rr_time_num(df)
  bad <- !vapply(df, function(v)
    (is.numeric(v) || is.logical(v)) && !inherits(v, "integer64"), logical(1L))
  if (any(bad))
    stop(prefix, ": column(s) of ", what, " that are not numeric: ",
         paste(names(df)[bad], collapse = ", "), ". Convert them first.", call. = FALSE)
  x <- as.matrix(df)
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

# Put the columns of a matrix or data frame `x` in the order `names` of the fit.
# Without names on either side, or when no name matches, columns are taken by
# position. A data frame that lacks a column of the fit is an error. So is a
# matrix with the right number of columns but only some of the names; with
# another number of columns it is returned as is, and the caller says so.
.rr_by_name <- function(x, names, prefix = "predict") {
  cn <- colnames(x)
  if (is.null(cn) || is.null(names) || identical(cn, names) || anyDuplicated(names) ||
      anyDuplicated(cn))
    return(x)
  miss <- setdiff(names, cn)
  if (!is.data.frame(x) && length(miss) &&
      (length(miss) == length(names) || length(cn) != length(names)))
    return(x)
  if (length(miss))
    stop(prefix, ": newdata is missing columns: ", paste(miss, collapse = ", "),
         call. = FALSE)
  x[, names, drop = FALSE]
}
