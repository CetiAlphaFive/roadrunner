# Factor / categorical encoding for X.
#
# Public API: rr_encode_factors() (fit) + rr_encode_apply() (predict replay).
# Internal sub-helpers (.rr_*) are not exported.
#
# Contract:
#   * Encodes the factor / character columns of a data.frame X into a numeric
#     matrix; numeric columns pass through unchanged in their original position
#     (so onehot mode reproduces `model.matrix(~ ., x)[, -1]` exactly).
#   * Modes: "onehot", "means" (sufrep E[X_other | G=g], leakage-free, optional
#     out-of-fold via `folds`), "integer", "auto", "manual".
#   * Ordering: ENCODE first; NA handling is delegated to R/utils-na.R. This
#     helper never imputes -- it only uses na.rm=TRUE inside the means means.
#   * OOV factor level at predict() -> hard stop (matches plda / krls).
#   * Reproducible: pure base R, no RNG, invariant to row order.

.rr_encode_concrete_modes <- c("onehot", "means", "integer")

# Within-level column means of the numeric block, with a small-level fallback
# to the grand mean. Returns full-sample level means + grand means (the recipe
# payload reapplied at predict time).
.rr_means_level_table <- function(g, xnum, levels, min_level_n) {
  p <- ncol(xnum)
  grand <- .rr_col_means(xnum, seq_len(nrow(xnum)))
  lt <- matrix(NA_real_, length(levels), p,
               dimnames = list(levels, colnames(xnum)))
  # by position: a level may be the empty string, which is no valid row name
  for (l in seq_along(levels)) {
    rows <- which(g == levels[l])
    lt[l, ] <- if (length(rows) >= min_level_n)
      .rr_col_means(xnum, rows, grand) else grand
  }
  list(level_means = lt, grand_means = grand)
}

# Column means of `rows`; a column with no observed value there takes `grand`,
# or NA (not NaN), so that the NA handling can name an all-missing column.
.rr_col_means <- function(xnum, rows, grand = rep(NA_real_, ncol(xnum))) {
  m <- colMeans(xnum[rows, , drop = FALSE], na.rm = TRUE)
  m[is.nan(m)] <- grand[is.nan(m)]
  m
}

# Training-time means-encoded block. With `folds`, each row's value comes from
# the complement fold only (out-of-fold / leakage-free); without folds it is the
# in-sample level mean.
.rr_means_train_block <- function(g, xnum, levels, folds, min_level_n) {
  n <- length(g)
  p <- ncol(xnum)
  out <- matrix(NA_real_, n, p)
  fill <- function(rows, val) {
    if (length(rows)) out[rows, ] <<- matrix(val, length(rows), p, byrow = TRUE)
  }
  if (is.null(folds)) {
    lt <- .rr_means_level_table(g, xnum, levels, min_level_n)
    for (l in seq_along(levels))
      fill(which(g == levels[l]), lt$level_means[l, ])
  } else {
    for (k in unique(folds)) {
      te <- which(folds == k)
      tr <- which(folds != k)
      grand_k <- .rr_col_means(xnum, tr)
      for (lv in levels) {
        rows_te <- te[g[te] == lv & !is.na(g[te])]
        if (!length(rows_te)) next
        rows_tr <- tr[g[tr] == lv & !is.na(g[tr])]
        val <- if (length(rows_tr) >= min_level_n) {
          .rr_col_means(xnum, rows_tr, grand_k)
        } else {
          grand_k
        }
        fill(rows_te, val)
      }
    }
  }
  # NA-level rows (missing factor) -> grand means, matching the predict path.
  na_g <- which(is.na(g))
  if (length(na_g)) {
    grand <- .rr_col_means(xnum, seq_len(n))
    out[na_g, ] <- matrix(grand, length(na_g), p, byrow = TRUE)
  }
  out
}

# Manual one-hot (treatment) dummies, built without model.matrix so NA rows are
# preserved (NA factor -> NA dummies) and length is never dropped.
.rr_onehot_block <- function(g, levels, dummy_names) {
  n <- length(g)
  if (length(levels) < 2L) return(matrix(numeric(0), n, 0L))
  out <- vapply(levels[-1L], function(l) as.numeric(g == l), numeric(n))
  out <- matrix(out, n, length(levels) - 1L)
  colnames(out) <- dummy_names
  out
}

# Thin wrappers so manual-mode interactivity is mockable in tests.
.rr_interactive <- function() interactive()
.rr_menu <- function(choices, title = "") utils::menu(choices, title = title)

# Pasteable R code reproducing the manual per-factor choices, so an interactive
# `mode = "manual"` run can be replayed non-interactively via `spec=`.
.rr_encode_manual_replay_code <- function(cat_modes) {
  items <- paste0('  "', names(cat_modes), '" = "', unname(cat_modes), '"',
                  collapse = ",\n")
  paste0("spec = list(\n", items, "\n)")
}

#' Encode factor / categorical covariates into a numeric matrix
#'
#' Expands the factor / character columns of a data frame into a numeric design
#' matrix using one of several encodings, and returns both the encoded matrix
#' and a reusable recipe (`encoding_info`) that [rr_encode_apply()] replays on
#' new data. Numeric columns pass through unchanged in their original position.
#'
#' @param x A data frame (or object coercible to one). Numeric columns pass
#'   through; factor / character columns are encoded. Logical columns are
#'   treated as numeric (0/1).
#' @param mode Encoding applied to every factor column:
#'   * `"onehot"` -- treatment dummies, identical to
#'     `model.matrix(~ ., x)[, -1]`.
#'   * `"means"` -- sufficient-representation means encoding: each level is
#'     replaced by the within-level means of the *other* numeric covariates,
#'     \eqn{E[X_{other} \mid G = g]}. Leakage-free with respect to the response,
#'     and optionally computed out-of-fold via `folds`.
#'   * `"integer"` -- ordinal codes `1..L`, one column per factor.
#'   * `"auto"` -- per-factor rule: one-hot when the level count is `<=`
#'     `auto_onehot_max`, else means when numeric covariates exist, else integer.
#'   * `"manual"` -- interactive per-factor menu; errors in a non-interactive
#'     session (pass `spec` instead). After the prompts, a pasteable `spec=`
#'     code block reproducing the choices is printed to the console for
#'     non-interactive replay.
#' @param spec Optional named list of per-column modes
#'   (`"onehot"`/`"means"`/`"integer"`) overriding `mode` for those columns. The
#'   deterministic, non-interactive alternative to `mode = "manual"`.
#' @param folds Optional fold ids (length `nrow(x)`) for out-of-fold means
#'   encoding: each row's encoded value is computed from the complementary folds
#'   only, so a row never informs its own encoding. Ignored by non-means modes.
#' @param auto_onehot_max Level-count threshold for `mode = "auto"` (default 10).
#' @param min_level_n Levels with fewer than this many rows fall back to the
#'   grand mean in means encoding (default 1).
#' @param prefix Label used in error / warning messages.
#'
#' @return A list with `x` (the encoded numeric matrix) and `encoding_info` (the
#'   recipe consumed by [rr_encode_apply()]).
#' @seealso [rr_encode_apply()]
#' @examples
#' df <- data.frame(z = rnorm(20),
#'                  g = factor(sample(c("a", "b", "c"), 20, TRUE)))
#' enc <- rr_encode_factors(df, mode = "onehot")
#' head(enc$x)
#'
#' m <- rr_encode_factors(df, mode = "means")
#' head(m$x)
#' @export
rr_encode_factors <- function(x,
                              mode = c("onehot", "means", "integer",
                                       "auto", "manual"),
                              spec = NULL,
                              folds = NULL,
                              auto_onehot_max = 10L,
                              min_level_n = 1L,
                              prefix = "encode") {
  mode <- match.arg(mode)
  if (!is.data.frame(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  orig_names <- names(x)
  n <- nrow(x)

  # dates and logical -> numeric; then classify columns.
  x <- .rr_time_num(x)
  for (j in seq_along(x)) if (is.logical(x[[j]])) x[[j]] <- as.numeric(x[[j]])
  is_num <- vapply(x, is.numeric, logical(1L))
  is_cat <- vapply(x, function(z) is.factor(z) || is.character(z), logical(1L))
  names(is_num) <- names(is_cat) <- orig_names
  if (any(!is_num & !is_cat))
    stop(prefix, ": column(s) ",
         paste(orig_names[!is_num & !is_cat], collapse = ", "),
         " are neither numeric nor factor/character.", call. = FALSE)
  for (j in which(is_cat))
    if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])

  num_names <- orig_names[is_num]
  cat_names <- orig_names[is_cat]
  xnum <- if (length(num_names)) {
    as.matrix(x[, num_names, drop = FALSE])
  } else {
    matrix(numeric(0), n, 0L)
  }
  if (length(num_names)) colnames(xnum) <- num_names

  if (!is.null(folds)) {
    if (length(folds) != n)
      stop(prefix, ": `folds` length (", length(folds), ") != nrow(x) (", n,
           ").", call. = FALSE)
    if (anyNA(folds))
      stop(prefix, ": `folds` must not contain NA.", call. = FALSE)
    if (length(unique(folds)) < 2L)
      warning(prefix, ": a single fold gives no out-of-fold benefit.",
              call. = FALSE)
  }

  # Resolve the concrete per-factor mode (spec > top-level > auto/manual).
  cat_modes <- setNames(character(length(cat_names)), cat_names)
  for (cn in cat_names) {
    if (!is.null(spec) && cn %in% names(spec)) {
      m <- match.arg(spec[[cn]], .rr_encode_concrete_modes)
    } else if (mode %in% .rr_encode_concrete_modes) {
      m <- mode
    } else if (mode == "auto") {
      l_card <- nlevels(x[[cn]])
      m <- if (l_card <= auto_onehot_max) {
        "onehot"
      } else if (length(num_names) >= 1L) {
        "means"
      } else {
        "integer"
      }
    } else {
      if (!.rr_interactive())
        stop(prefix, ': mode="manual" requires an interactive session. Pass an',
             " explicit per-factor `spec=` list instead, e.g. spec=list(", cn,
             '="means").', call. = FALSE)
      idx <- .rr_menu(.rr_encode_concrete_modes,
                         title = paste0("Encoding for factor '", cn, "' (",
                                        nlevels(x[[cn]]), " levels):"))
      if (idx == 0L)
        stop(prefix, ": no encoding chosen for '", cn, "'.", call. = FALSE)
      m <- .rr_encode_concrete_modes[idx]
    }
    cat_modes[[cn]] <- m
  }

  if (identical(mode, "manual") && length(cat_names))
    message(prefix, ": replay these manual choices non-interactively by",
            " passing the following to rr_encode_factors():\n\n",
            .rr_encode_manual_replay_code(cat_modes), "\n")

  if (any(cat_modes == "means") && length(num_names) == 0L)
    stop(prefix, ': mode="means" needs >= 1 numeric covariate to average; none',
         " present.", call. = FALSE)

  # Assemble blocks by walking columns in original order.
  encoders <- setNames(vector("list", length(cat_names)), cat_names)
  blocks <- vector("list", length(orig_names))
  exp_names <- character(0)
  for (i in seq_along(orig_names)) {
    cn <- orig_names[i]
    if (is_num[[cn]]) {
      b <- xnum[, cn, drop = FALSE]
      colnames(b) <- cn
      blocks[[i]] <- b
      exp_names <- c(exp_names, cn)
      next
    }
    g <- x[[cn]]
    lev <- levels(g)
    m <- cat_modes[[cn]]
    if (m == "onehot") {
      dummy_names <- if (length(lev) >= 2L) paste0(cn, lev[-1L]) else character(0)
      b <- .rr_onehot_block(g, lev, dummy_names)
      encoders[[cn]] <- list(mode = "onehot", levels = lev,
                             dummy_names = dummy_names)
      blocks[[i]] <- b
      exp_names <- c(exp_names, dummy_names)
    } else if (m == "integer") {
      if (length(lev) < 2L)
        warning(prefix, ": factor '", cn, "' has a single level; integer",
                " encoding is constant.", call. = FALSE)
      b <- matrix(as.numeric(match(as.character(g), lev)), n, 1L)
      colnames(b) <- cn
      encoders[[cn]] <- list(mode = "integer", levels = lev, out_name = cn)
      blocks[[i]] <- b
      exp_names <- c(exp_names, cn)
    } else {
      out_names <- paste0(cn, "_mean_", num_names)
      lt <- .rr_means_level_table(g, xnum, lev, min_level_n)
      b <- .rr_means_train_block(g, xnum, lev, folds, min_level_n)
      colnames(b) <- out_names
      encoders[[cn]] <- list(mode = "means", levels = lev, num_cols = num_names,
                             level_means = lt$level_means,
                             grand_means = lt$grand_means, out_names = out_names)
      blocks[[i]] <- b
      exp_names <- c(exp_names, out_names)
    }
  }

  enc_x <- if (length(blocks)) {
    do.call(cbind, blocks)
  } else {
    matrix(numeric(0), n, 0L)
  }
  colnames(enc_x) <- exp_names
  rownames(enc_x) <- rownames(x)

  encoding_info <- list(
    version = 1L, mode = mode, orig_names = orig_names,
    is_cat = is_cat, is_num = is_num, cat_modes = cat_modes,
    xlevels = lapply(x[cat_names], levels),
    num_names = num_names, expanded_names = exp_names, encoders = encoders
  )
  list(x = enc_x, encoding_info = encoding_info)
}

#' Replay a stored factor encoding on new data
#'
#' Applies an `encoding_info` recipe produced by [rr_encode_factors()] to new
#' data, reproducing the training-time columns in the same order. The result is
#' length-preserving; an out-of-vocabulary factor level triggers an error. Means
#' encoding uses the full-sample level means stored at fit time (predict has no
#' folds).
#'
#' @param newdata A data frame containing at least the original columns.
#' @param encoding_info The recipe returned by [rr_encode_factors()].
#' @param prefix Label used in error / warning messages.
#'
#' @return A list with `x`, the encoded numeric matrix for `newdata`.
#' @seealso [rr_encode_factors()]
#' @examples
#' df  <- data.frame(z = rnorm(20),
#'                   g = factor(sample(c("a", "b", "c"), 20, TRUE)))
#' enc <- rr_encode_factors(df, mode = "means")
#' new <- data.frame(z = rnorm(3),
#'                   g = factor(c("a", "b", "c"), levels = c("a", "b", "c")))
#' rr_encode_apply(new, enc$encoding_info)$x
#' @export
rr_encode_apply <- function(newdata, encoding_info, prefix = "encode") {
  ei <- encoding_info
  if (!is.data.frame(newdata))
    newdata <- as.data.frame(newdata, stringsAsFactors = FALSE)
  if (!all(ei$orig_names %in% colnames(newdata)))
    stop(prefix, ": newdata is missing column(s): ",
         paste(setdiff(ei$orig_names, colnames(newdata)), collapse = ", "),
         call. = FALSE)
  nd <- .rr_time_num(newdata[, ei$orig_names, drop = FALSE])
  n <- nrow(nd)
  blocks <- vector("list", length(ei$orig_names))
  exp_names <- character(0)
  for (i in seq_along(ei$orig_names)) {
    cn <- ei$orig_names[i]
    if (ei$is_num[[cn]]) {
      col <- nd[[cn]]
      if (is.logical(col)) col <- as.numeric(col)
      b <- matrix(as.numeric(col), n, 1L)
      colnames(b) <- cn
      blocks[[i]] <- b
      exp_names <- c(exp_names, cn)
      next
    }
    enc <- ei$encoders[[cn]]
    lev <- enc$levels
    col_chr <- as.character(nd[[cn]])
    oov <- !is.na(col_chr) & !(col_chr %in% lev)
    if (any(oov))
      stop(prefix, ": out-of-vocabulary factor level(s) in newdata column ", cn,
           ": ", paste(unique(col_chr[oov]), collapse = ", "), call. = FALSE)
    g <- factor(col_chr, levels = lev)
    if (enc$mode == "onehot") {
      b <- .rr_onehot_block(g, lev, enc$dummy_names)
      blocks[[i]] <- b
      exp_names <- c(exp_names, enc$dummy_names)
    } else if (enc$mode == "integer") {
      b <- matrix(as.numeric(match(as.character(g), lev)), n, 1L)
      colnames(b) <- enc$out_name
      blocks[[i]] <- b
      exp_names <- c(exp_names, enc$out_name)
    } else {
      idx <- match(as.character(g), lev)
      b <- enc$level_means[idx, , drop = FALSE]
      na_rows <- is.na(idx)
      if (any(na_rows))
        b[na_rows, ] <- matrix(enc$grand_means, sum(na_rows), ncol(b),
                               byrow = TRUE)
      rownames(b) <- NULL
      colnames(b) <- enc$out_names
      blocks[[i]] <- b
      exp_names <- c(exp_names, enc$out_names)
    }
  }
  enc_x <- if (length(blocks)) {
    do.call(cbind, blocks)
  } else {
    matrix(numeric(0), n, 0L)
  }
  colnames(enc_x) <- exp_names
  enc_x <- enc_x[, ei$expanded_names, drop = FALSE]
  rownames(enc_x) <- rownames(newdata)
  list(x = enc_x)
}

# Drop the one-hot dummy columns that make a linear design rank deficient
# because a factor level has no row: a column that is zero in every row, and,
# when the fit has an intercept and the surviving dummies of a factor add to
# one in every row (the first level is the missing one), the first of them.
# `groups` is a list with the dummy column names of each factor. Returns the
# reduced matrix and the dropped names; a design without such a column comes
# back unchanged, so fits that work today are not touched.
#
# @keywords internal
.rr_drop_empty_dummies <- function(x, groups, intercept = TRUE) {
  drop <- character(0)
  for (g in groups) {
    g <- intersect(g, colnames(x))
    if (!length(g)) next
    empty <- colSums(x[, g, drop = FALSE] != 0, na.rm = TRUE) == 0
    keep <- g[!empty]
    drop <- c(drop, g[empty])
    if (isTRUE(intercept) && length(keep)) {
      rs <- rowSums(x[, keep, drop = FALSE])
      if (any(!is.na(rs)) && all(rs == 1, na.rm = TRUE))
        drop <- c(drop, keep[1L])
    }
  }
  if (length(drop)) x <- x[, !(colnames(x) %in% drop), drop = FALSE]
  list(x = x, dropped = drop)
}

# Formula interface: drop the model-matrix columns that a factor level without
# a row makes collinear, so the fit succeeds as lm()/glm() do. Acts only when a
# factor in the model frame has a declared level with no row; any other design
# comes back unchanged. The all-zero and first-level cases go through
# `.rr_drop_empty_dummies()` (main effects keep the x/y convention, the dropped
# first level becomes the reference); what still aliases within the terms of
# such a factor (an interaction with a numeric) is dropped by a pivoted QR with
# lm()'s tolerance. A collinearity outside those terms is left for the fit to
# report. `mm` is the model matrix of `tt` on `mf`.
#
# @keywords internal
.rr_drop_empty_level_cols <- function(mm, mf, tt) {
  if (!.rr_any_cat(mf)) return(mm)
  fac <- attr(tt, "factors")
  asg <- attr(mm, "assign")
  if (is.null(fac) || is.null(asg) || !length(fac)) return(mm)
  vars <- intersect(rownames(fac), names(mf))
  empty_var <- vapply(vars, function(v) {
    z <- mf[[v]]
    is.factor(z) && any(tabulate(z, nlevels(z)) == 0L)
  }, logical(1L))
  if (!any(empty_var)) return(mm)
  hit <- which(colSums(fac[vars[empty_var], , drop = FALSE] > 0) > 0)
  has_int <- isTRUE(attr(tt, "intercept") == 1L)
  cn <- colnames(mm)
  main <- hit[colSums(fac[, hit, drop = FALSE] > 0) == 1L]
  oth <- setdiff(hit, main)
  grp <- function(ids) lapply(ids, function(i) cn[asg == i])
  mm <- .rr_drop_empty_dummies(mm, grp(main), has_int)$x
  mm <- .rr_drop_empty_dummies(mm, grp(oth), FALSE)$x
  # what still aliases inside the affected terms (e.g. `f * x` with the first
  # level of f empty): drop it, as lm() does
  cols <- which(colnames(mm) %in% cn[asg %in% hit])
  ok <- stats::complete.cases(mm)
  if (length(cols) && sum(ok) > ncol(mm)) {
    q <- qr(mm[ok, , drop = FALSE], tol = 1e-7)
    if (q$rank < ncol(mm)) {
      alias <- q$pivot[(q$rank + 1L):ncol(mm)]
      alias <- intersect(alias, cols)
      if (length(alias)) mm <- mm[, -alias, drop = FALSE]
    }
  }
  mm
}

# Declared factor levels of the columns of `df` that have no non-missing row,
# as a named list (column -> levels); NULL when there is none. Stored on a fit
# as `$empty.levels` so predict() can say which rows it had to place at the
# reference level.
#
# @keywords internal
.rr_empty_levels_df <- function(df, cols = names(df)) {
  out <- list()
  for (cn in intersect(cols, names(df))) {
    z <- df[[cn]]
    if (!is.factor(z)) next
    e <- levels(z)[tabulate(z, nlevels(z)) == 0L]
    if (length(e)) out[[cn]] <- e
  }
  if (length(out)) out else NULL
}

# Formula version: the model-frame variables (by their formula name, e.g.
# "f" or "factor(f)") with an empty declared level.
#
# @keywords internal
.rr_empty_levels_mf <- function(mf, tt) {
  fac <- attr(tt, "factors")
  if (is.null(fac) || !.rr_any_cat(mf)) return(NULL)
  .rr_empty_levels_df(mf, intersect(rownames(fac), names(mf)))
}

# Predict time: one classed warning when rows of `newdata` carry a level the
# fit stored in `$empty.levels` (no training rows; the row is predicted at the
# reference level). The condition has class "rr_empty_level" and fields `n`
# (rows) so meep() can fold it into a single summary.
#
# @keywords internal
.rr_warn_empty_levels <- function(object, newdata, prefix, env = parent.frame()) {
  el <- object$empty.levels
  if (is.null(el) || !is.data.frame(newdata)) return(invisible(NULL))
  hit_rows <- logical(nrow(newdata))
  parts <- character(0)
  for (nm in names(el)) {
    z <- if (nm %in% names(newdata)) newdata[[nm]] else
      tryCatch(eval(str2lang(nm), newdata, environment(object$terms)),
               error = function(e) NULL)
    if (is.null(z) || length(z) != nrow(newdata)) next
    zc <- as.character(z)
    h <- !is.na(zc) & zc %in% el[[nm]]
    if (!any(h)) next
    hit_rows <- hit_rows | h
    parts <- c(parts, paste0("'", nm, "' (",
                             paste0("\"", unique(zc[h]), "\"", collapse = ", "), ")"))
  }
  k <- sum(hit_rows)
  if (!k) return(invisible(NULL))
  msg <- paste0(prefix, ": ", k, " row(s) have a level of ", paste(parts, collapse = ", "),
                " with no training rows; predicted at the reference level")
  warning(structure(class = c("rr_empty_level", "warning", "condition"),
                    list(message = msg, call = NULL, n = k)))
  invisible(NULL)
}

# Run `expr` (a learner's predict), muffle its "rr_empty_level" warnings and
# record the row counts in `acc` (an environment) for one summary later.
#
# @keywords internal
.meep_collect_empty <- function(expr, acc, learner, nuisance) {
  withCallingHandlers(expr, rr_empty_level = function(w) {
    acc$rows <- c(acc$rows, list(list(learner = learner, nuisance = nuisance, n = w$n)))
    invokeRestart("muffleWarning")
  })
}

# One warning summarising what `.meep_collect_empty()` gathered.
#
# @keywords internal
.meep_warn_empty <- function(acc, what = "out-of-fold", where = "training fold or arm") {
  r <- acc$rows
  if (!length(r)) return(invisible(NULL))
  ln <- vapply(r, `[[`, "", "learner")
  nn <- vapply(r, `[[`, "", "nuisance")
  k <- vapply(r, `[[`, 0L, "n")
  per <- vapply(unique(ln), function(l) sum(k[ln == l]), 0L)
  for_nu <- vapply(unique(ln), function(l) paste(unique(nn[ln == l]), collapse = ", "), "")
  warning("meep: ", paste0(unique(ln), " made ", per, " ", what, " prediction(s) at the reference level",
                           " (nuisance(s) ", for_nu, ")", collapse = "; "),
          ": factor level(s) with no rows in the ", where, call. = FALSE)
  invisible(NULL)
}
