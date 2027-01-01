# ============================================================================
#  meep() -- cross-fitted causal ensemble (Phase Q-DML)
# ============================================================================
#
# Pure-R orchestration layer over the package's `ares()` (MARS) and `krls()`
# (Kernel Regularized Least Squares) fitters. `meep()` produces cross-fitted
# (out-of-fold) nuisance estimates suitable for Double Machine Learning and
# causal forests -- it does NOT estimate treatment effects itself. The honest
# OOF prediction matrix it returns is meant to be handed downstream to
# `grf::causal_forest()` (via `Y.hat` / `W.hat`) or to a DML routine.
#
# No C++ in this file. No new hard dependencies: the non-negative least
# squares solver used by the stacking ensemble is hand-rolled below
# (Lawson-Hanson active-set).
#
# File contents:
#   - meep()                 main entry point
#   - build_folds()          K-fold, cluster-aware, seeded fold construction
#   - .meep_nnls()           Lawson-Hanson non-negative least squares
#   - .meep_learner_specs()  named-list dispatch of adapter closures
#   - .meep_combine()        stacking / averaging / best ensemble combine
#   - predict.meep()         predictions on NEW data (full-data refits)
#   - print.meep()           compact summary
#   - summary.meep()         full diagnostics incl. overlap
#   - print.summary.meep()   formatter

# ----------------------------------------------------------------------------
#  Small internal utilities
# ----------------------------------------------------------------------------
# (`%||%` is defined in R/ares.R and shared package-wide.)

# Is a vector binary (exactly two distinct finite values, coercible to 0/1)?
.meep_is_binary <- function(v) {
  u <- unique(v[is.finite(v)])
  length(u) == 2L
}

# Coerce a 2-valued vector to 0/1 numeric. The smaller value maps to 0.
.meep_to01 <- function(v) {
  u <- sort(unique(v[is.finite(v)]))
  as.numeric(v == u[2L])
}

# Is learner `name` applicable to a nuisance of family `fam`?
#
# Read from the learner registry (`.meep_registry()`): `ares`, `krls`, `bgam`,
# `frf`, `bart`, `boosted_trees`, `tabpfn` and the external learners are
# family-agnostic (`enet`, `lasso` and `ridge` serve both families); `ols` is
# gaussian only; `logreg` and `plda` are binomial (classification) learners
# only. Any other name is a custom
# list-learner -- not filtered (the user is responsible for matching it to the
# nuisance families).
.meep_learner_family_ok <- function(name, fam, builtin = TRUE) {
  if (!builtin) {
    # user adapter list: the 0.0.0.9085 name rule, whatever the names are
    if (identical(name, "ols"))    return(identical(fam, "gaussian"))
    if (identical(name, "logreg")) return(identical(fam, "binomial"))
    if (identical(name, "plda"))   return(identical(fam, "binomial"))
    return(TRUE)
  }
  reg <- .meep_registry()
  i <- match(name, reg$learner)
  if (is.na(i) || !(fam %in% c("gaussian", "binomial"))) return(TRUE)
  isTRUE(reg[[fam]][i])
}

# ----------------------------------------------------------------------------
#  Learner registry -- the single source for name resolution, family
#  applicability, weight support, native NA / factor handling and
#  meep_learners().
# ----------------------------------------------------------------------------
.meep_registry <- function() {
  tok <- c("ares", "krls", "ols", "logreg", "plda", "bgam", "frf", "bart",
           "boosted_trees", "enet", "lasso", "ridge", "mlp", "svm", "tabpfn",
           "forest", "BART")
  # One named row per learner; the columns are read off in `tok` order, so a
  # row can not slip against its name.
  row <- function(gaussian, binomial, weights_gaussian, weights_binomial,
                  na_native, factor_native, seed, thread_invariant, tuned,
                  package, default, channel = "learners")
    list(gaussian = gaussian, binomial = binomial,
         weights_gaussian = weights_gaussian, weights_binomial = weights_binomial,
         na_native = na_native, factor_native = factor_native, seed = seed,
         thread_invariant = thread_invariant, tuned = tuned, package = package,
         default = default, channel = channel)
  enet_row <- row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE,
                  NA_character_, FALSE)
  rows <- list(
    ares   = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, NA_character_, TRUE),
    krls   = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, NA_character_, TRUE),
    ols    = row(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, NA_character_, TRUE),
    logreg = row(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, NA_character_, TRUE),
    plda   = row(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, NA_character_, TRUE),
    bgam   = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, NA_character_, FALSE),
    frf    = row(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, NA_character_, FALSE),
    bart   = row(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, NA_character_, FALSE),
    boosted_trees = row(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, NA_character_, FALSE),
    enet   = enet_row,
    lasso  = enet_row,
    ridge  = enet_row,
    mlp    = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, NA_character_, FALSE),
    svm    = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, NA_character_, FALSE),
    tabpfn = row(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, "tabpfn", FALSE),
    forest = row(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, "ranger", FALSE,
                 channel = "extra.learners"),
    BART   = row(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, "dbarts", FALSE,
                 channel = "extra.learners"))
  col <- function(nm) unlist(lapply(rows[tok], `[[`, nm), use.names = FALSE)
  reg <- data.frame(
    learner = tok,
    channel = col("channel"),
    gaussian = col("gaussian"),
    binomial = col("binomial"),
    weights_gaussian = col("weights_gaussian"),
    weights_binomial = col("weights_binomial"),
    na_native = col("na_native"),
    factor_native = col("factor_native"),
    seed = col("seed"),
    thread_invariant = col("thread_invariant"),
    tuned = col("tuned"),
    tunable = tok %in% .meep_tunable,
    package = col("package"),
    default = col("default"),
    stringsAsFactors = FALSE)
  # roadrunner's bart() takes missing values natively (na.action = "na.learn")
  # by default when the installed bart offers it; factors stay expanded.
  reg$na_native[reg$learner == "bart"] <- .meep_bart_caps()$na_learn
  reg
}

# What the installed bart() offers, read from the documented hooks on its
# formals. Evaluated at call time.
.meep_bart_caps <- function() {
  list(na_learn = isTRUE("na.learn" %in% eval(formals(bart.default)$na.action)),
       native   = isTRUE("native" %in% eval(formals(bart.default)$encoding)))
}

# Per-call plan for the bart learner: whether bart gets na.action = "na.learn",
# whether it gets native factors, whether an all-"onehot" encoding_spec is left
# out, and the reason when the call keeps the legacy path. Consumes no RNG.
.meep_bart_plan <- function(bart_args, X, na_given, na.action, encoding,
                            encoding_spec) {
  user <- as.list(bart_args)
  caps <- .meep_bart_caps()
  reason <- NULL
  native_factors <- identical(user[["encoding"]], "native")
  if (native_factors && !caps$native)
    stop("meep: bart_args = list(encoding = \"native\") needs a roadrunner ",
         "whose bart() offers native factors.", call. = FALSE)
  native_factors <- native_factors && is.data.frame(X)
  has_cat_na <- is.data.frame(X) &&
    any(vapply(X, function(z) .rr_is_cat(z) && anyNA(z), logical(1L)))
  enc <- if ("encoding" %in% names(user)) user$encoding else
    .meep_default_enc(encoding)
  spec <- if ("encoding_spec" %in% names(user)) user$encoding_spec else
    .meep_default_spec(X, "bart", encoding, encoding_spec)
  spec_onehot <- is.null(spec) || all(unlist(spec) == "onehot")
  if ("na.action" %in% names(user)) {
    na_learn <- caps$na_learn && identical(user$na.action, "na.learn")
  } else {
    numcut_ok <- is.null(user$numcut) ||
      (is.numeric(user$numcut) && length(user$numcut) == 1L &&
         user$numcut <= 254)
    cat_ok <- !has_cat_na || native_factors ||
      (identical(enc, "onehot") && spec_onehot)
    asked_omit <- na_given && identical(na.action, "omit")
    na_learn <- caps$na_learn && !asked_omit && numcut_ok && cat_ok
    if (caps$na_learn && !asked_omit && !na_learn)
      reason <- c(if (!numcut_ok) "numcut above 254, which na.learn does not take",
                  if (!cat_ok)
                    "an encoding other than one-hot with a categorical NA")
  }
  drop_spec <- na_learn && has_cat_na && !native_factors &&
    identical(enc, "onehot") && spec_onehot
  list(na_learn = na_learn, native_factors = native_factors,
       drop_spec = drop_spec, reason = reason)
}

# The learner names that resolve through the registry rather than the
# legacy `match.arg()` list.
.meep_new_learner_names <- c("frf", "bart", "boosted_trees", "enet", "lasso",
                             "ridge", "mlp", "svm", "tabpfn")

#' List the learners `meep()` can use and what each can take
#'
#' Returns one row per learner token that [meep()] accepts, with the
#' capabilities it relies on: which nuisance families the learner can serve,
#' whether observation weights are accepted, whether missing values and factor
#' columns are passed through natively, whether `meep()`'s `seed` reaches the
#' fit, and whether the fit is promised to be identical for every thread count.
#' The table is the one `meep()` itself dispatches on, so a caller does not
#' need to hard-code learner lists. The `forest` extra (ranger) takes missing
#' values with a ranger version that accepts them (checked with ranger 0.18.0).
#'
#' The two native columns describe the **default** settings of a call. For
#' `bart`, missing values are used natively by default (`bart()`'s
#' `na.action = "na.learn"`, when the installed `bart()` offers it, so
#' `na_native` is `TRUE`), and factors are one-hot expanded by default
#' (`factor_native` is `FALSE`; native factors are opt-in with
#' `bart_args = list(encoding = "native")`). An explicit `bart_args` entry or
#' `na.action = "omit"` can switch a single call to the old behaviour, and the
#' call's `learner_info` records what actually happened.
#'
#' @param installed Logical; if `TRUE`, drop the rows whose required package
#'   is not installed. For `"tabpfn"` this checks only the R package, not the
#'   Python environment.
#' @return A `data.frame` with columns `learner` (the token to pass),
#'   `channel` (`"learners"` or `"extra.learners"`), `gaussian` and `binomial`
#'   (can serve a nuisance of that family), `weights_gaussian` and
#'   `weights_binomial` (observation weights accepted for that family; `FALSE`
#'   where the family is unsupported), `na_native` and `factor_native` (missing
#'   values / factor columns passed through untouched), `seed` (`meep()`'s seed
#'   reaches the fit), `thread_invariant` (the same fit for every thread count
#'   is promised), `tuned` (`tune = "once"` / `"per_fold"` acts on it), `tunable`
#'   (`tune.control` acts on it),
#'   `package` (required package, `NA` for \pkg{roadrunner}'s own), `installed`
#'   and `default` (in the default `learners`).
#' @examples
#' meep_learners()
#' meep_learners()[, c("learner", "na_native", "factor_native")]
#' @seealso [meep()]
#' @export
meep_learners <- function(installed = FALSE) {
  if (!is.logical(installed) || length(installed) != 1L || is.na(installed))
    stop("meep_learners: `installed` must be TRUE or FALSE.", call. = FALSE)
  reg <- .meep_registry()
  inst <- is.na(reg$package) |
    vapply(ifelse(is.na(reg$package), "", reg$package),
           function(pk) nzchar(pk) && requireNamespace(pk, quietly = TRUE),
           logical(1L))
  dflt <- reg$default
  reg$default <- NULL
  reg$installed <- inst
  reg$default <- dflt
  if (installed) reg <- reg[reg$installed, , drop = FALSE]
  rownames(reg) <- NULL
  reg
}

# Normalize the user-facing `extra.learners` argument to a canonical, deduped
# character vector of internal learner names. NULL / empty -> character(0).
# Accepts a character vector; canonicalizes case-insensitively
# ("forest" -> "forest", "BART"/"bart" -> "bart"). Unknown tokens error with a
# clear listing of valid values. The availability check (requireNamespace) is
# done separately by the caller after normalization.
.meep_normalize_extra_learners <- function(extra) {
  if (is.null(extra) || length(extra) == 0L)
    return(character(0))
  if (!is.character(extra))
    stop("meep: `extra.learners` must be a character vector (a subset of ",
         'c("forest", "BART")) or NULL.', call. = FALSE)
  lc <- tolower(trimws(extra))
  out <- character(length(lc))
  for (i in seq_along(lc)) {
    tok <- lc[i]
    if (identical(tok, "forest")) {
      out[i] <- "forest"
    } else if (identical(tok, "bart")) {
      out[i] <- "bart"
    } else {
      stop("meep: unknown extra.learner \"", extra[i],
           "\"; valid values are \"forest\" and \"BART\".", call. = FALSE)
    }
  }
  unique(out)
}

# ----------------------------------------------------------------------------
#  Causal isotonic calibration helpers (van der Laan et al. 2023)
# ----------------------------------------------------------------------------
# Pooled isotonic regression of the binary response on the cross-fitted
# predicted probability. Calibration is monotone (ranking, hence ROC/AUC,
# unchanged) and recalibrates the probability scale, stabilizing downstream
# AIPW / DML inference. Isotonic regression emits exactly 0/1 in its end
# blocks, so calibrated probabilities are TRUNCATED to `bounds` to prevent
# inverse-propensity-weight blow-ups. No RNG -- deterministic.

# Fit a pooled isotonic calibrator: stats::isoreg on (p, y) sorted by p.
# Returns the stored step function (x, yf) plus the truncation bounds.
.meep_isotonic_calibrator <- function(p, y, bounds = c(1e-3, 1 - 1e-3)) {
  ok <- is.finite(p) & is.finite(y)
  p <- p[ok]; y <- y[ok]
  o  <- order(p)
  ir <- stats::isoreg(p[o], y[o])
  list(x = ir$x, yf = ir$yf, bounds = bounds)
}

# Apply a stored calibrator to new predicted probabilities. Uses a constant
# (right-continuous step) interpolation with rule = 2 (flat extrapolation at
# the ends), then truncates to the stored bounds.
.meep_apply_calibrator <- function(cal, newp) {
  g <- stats::approxfun(cal$x, cal$yf, method = "constant",
                        rule = 2, ties = "ordered")
  out <- g(newp)
  out[!is.finite(out)] <- NA_real_
  pmin(pmax(out, cal$bounds[1]), cal$bounds[2])
}

# ----------------------------------------------------------------------------
#  build_folds() -- K-fold assignment, cluster-aware, seeded
# ----------------------------------------------------------------------------

#' Construct cross-fitting fold assignments
#'
#' Builds a length-`n` integer vector of fold ids in `1:K`. When `cluster`
#' is supplied, whole clusters are kept together within a fold (folds are
#' assigned at the cluster level), which is required for cluster-robust
#' cross-fitting. Used internally by [meep()]; exported is unnecessary.
#'
#' @param n Integer sample size.
#' @param K Integer number of folds.
#' @param cluster Optional length-`n` grouping vector; clusters kept whole.
#' @param seed Optional integer seed for reproducible fold draws.
#' @return Integer vector of length `n` with values in `1:K`.
#' @keywords internal
#' @noRd
build_folds <- function(n, K, cluster = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  K <- as.integer(K)
  if (is.na(K) || K < 2L)
    stop("meep: `folds` must be an integer >= 2 (got ", K, ").",
         call. = FALSE)
  if (K > n)
    stop("meep: `folds` (", K, ") cannot exceed the sample size (", n, ").",
         call. = FALSE)

  if (is.null(cluster)) {
    # plain K-fold: shuffle then deal round-robin so fold sizes are balanced
    ord <- sample.int(n)
    fid <- integer(n)
    fid[ord] <- rep_len(seq_len(K), n)
    return(fid)
  }

  if (length(cluster) != n)
    stop("meep: `cluster` must have length n = ", n, " (got ",
         length(cluster), ").", call. = FALSE)
  cl <- as.character(cluster)
  ucl <- unique(cl)
  ncl <- length(ucl)
  if (ncl < K)
    stop("meep: number of clusters (", ncl,
         ") is smaller than `folds` (", K, ").", call. = FALSE)
  # assign each cluster to a fold, round-robin over a shuffled cluster order
  cl_ord <- sample.int(ncl)
  cl_fold <- integer(ncl)
  cl_fold[cl_ord] <- rep_len(seq_len(K), ncl)
  names(cl_fold) <- ucl
  as.integer(cl_fold[cl])
}

# The folds of a learner's own cross-validation when it is given clusters (bgam(), plda(),
# and enet() through meep's adapter): the clusters present among the rows it was given are
# dealt into folds by build_folds(), the construction of meep()'s outer folds, so that all
# rows of a cluster are in one fold. Lean: `subFold` (RR/Meep/Inner.lean) is this dealing;
# `subFold_respects` and `card_subFold` say that it keeps clusters together and that the
# folds hold equally many clusters, up to one; `inner_honest_cluster` is what follows for
# the validation predictions. With fewer clusters than `nfold` every cluster is a fold of
# its own. The order is drawn from R's random-number stream as it stands; the caller sets
# the seed.
.rr_cluster_folds <- function(cluster, nfold, prefix, min_folds = 2L) {
  if (anyNA(cluster))
    stop(prefix, ": `cluster` must not have missing values.", call. = FALSE)
  ncl <- length(unique(as.character(cluster)))
  if (ncl < min_folds)
    stop(prefix, ": cross-validation with `cluster` needs at least ", min_folds,
         " clusters (got ", ncl, ").", call. = FALSE)
  build_folds(length(cluster), min(as.integer(nfold), ncl), cluster = cluster)
}

# Evaluate `expr` with R's random-number stream seeded, and put the stream back after.
.meep_seeded <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}

# The clusters of the rows a learner is fitted on, added to its settings for the learners
# that cross-validate inside their own fit. Not when rr_tune() tunes the learner: it is
# given the clusters in its control.
.meep_inner_cv <- c("bgam", "plda", "enet", "lasso", "ridge", "krls")
.meep_inner_cluster <- function(hp, lname, cluster, rows = NULL) {
  if (is.null(cluster) || !(lname %in% .meep_inner_cv) || !is.null(hp$tune)) return(hp)
  hp <- as.list(hp)
  hp$cluster <- if (is.null(rows)) cluster else cluster[rows]
  hp
}

# A fold vector given together with `cluster`: every cluster must lie in one
# fold. This is `RespectsClusters cl f` of dev/lean/core/RR/Meep/Crossfit.lean,
# the hypothesis of `oof_honest_cluster`; when it fails, a row of a cluster
# trains the model that predicts another row of that cluster
# (`respectsClusters_iff`, `oof_cluster_leak`), so this stops.
.meep_check_fold_clusters <- function(fold_id, cluster) {
  n <- length(fold_id)
  if (length(cluster) != n)
    stop("meep: `cluster` must have length n = ", n, " (got ",
         length(cluster), ").", call. = FALSE)
  g <- match(cluster, unique(cluster))
  first <- fold_id[match(seq_len(max(g)), g)]      # fold of each cluster's first row
  bad <- fold_id != first[g]
  if (!any(bad)) return(invisible(TRUE))
  split <- unique(g[bad])
  c1 <- split[1L]
  stop("meep: the `folds` vector puts cluster '", format(unique(cluster)[c1]),
       "' in more than one fold (folds ",
       paste(sort(unique(fold_id[g == c1])), collapse = ", "), ")",
       if (length(split) > 1L)
         paste0("; ", length(split) - 1L, " more cluster",
                if (length(split) > 2L) "s are" else " is", " split as well"),
       ". With `cluster`, all rows of a cluster must be in the same fold, or ",
       "rows of a cluster would train the model that predicts the others. ",
       "Give `folds` as a single number K to have whole clusters dealt into K ",
       "folds, supply a fold vector that is constant within every cluster, ",
       "or drop `cluster`.", call. = FALSE)
}

# ----------------------------------------------------------------------------
#  .meep_nnls() -- non-negative least squares (Lawson-Hanson active set)
# ----------------------------------------------------------------------------
#
# Solves   min_w ||A w - b||^2   s.t.   w >= 0
# Hand-rolled, no dependencies. Standard Lawson & Hanson (1974) algorithm.
#
# `tol` is relative, so that the answer does not depend on the units of `A` or
# `b` (dev/lean/core/RR/Meep/Stack.lean: `LHStopRel`, `lhStopRel_unit`):
#   * a column j outside the passive set enters while its score
#     a_j'(b - A w) exceeds  tol * ||a_j|| * ||b||   (`RelSmall`);
#   * a passive coefficient counts as positive when it exceeds
#     tol * ||b|| / ||a_j||                          (`RelPos`).
# Both sides of each comparison scale alike when the columns are multiplied by
# a > 0 and `b` by b > 0, so the solution is multiplied by b / a (exactly for
# powers of two, to rounding otherwise). The column that enters passes the
# second test (`lh_enter_rel`). `lh_stop_rel_gap` bounds the distance from the
# optimum at the stopping state. A column of zeros never enters. The iteration
# cap is a count, and the fallback solve works on a system scaled to unit
# diagonal: neither depends on units.

.meep_nnls <- function(A, b, tol = 1e-10, maxit = NULL) {
  A <- as.matrix(A)
  m <- nrow(A); p <- ncol(A)
  if (is.null(maxit)) maxit <- 3L * p
  w <- numeric(p)                       # solution
  P <- logical(p)                       # passive (free) set membership
  AtA <- crossprod(A)
  Atb <- as.numeric(crossprod(A, b))
  nrm <- sqrt(diag(AtA))                # ||a_j||
  nb <- sqrt(sum(b^2))                  # ||b||
  tol_grad <- tol * nrm * nb            # for the score of column j
  tol_coef <- tol * nb / nrm            # for the coefficient of column j (Inf
                                        # for a column of zeros, never passive)
  grad <- Atb - as.numeric(AtA %*% w)   # negative gradient of 0.5||Aw-b||^2
  iter <- 0L
  # (max() of the comparisons, not any(): a non-finite score must stop with an
  # error here, as before, for .meep_combine() to fall back to equal weights)
  while (any(!P) && max((grad > tol_grad)[!P]) > 0 && iter < 30L * maxit) {
    iter <- iter + 1L
    # move the most-violating variable into the passive set
    cand <- which(!P & grad > tol_grad)
    j <- cand[which.max(grad[cand])]
    P[j] <- TRUE
    # inner loop: solve unconstrained LS on the passive set
    repeat {
      idx <- which(P)
      z <- numeric(p)
      sol <- tryCatch(
        solve(AtA[idx, idx, drop = FALSE], Atb[idx]),
        error = function(e) NULL)
      if (is.null(sol)) {
        # singular passive subsystem (e.g. an out-of-fold column with a few
        # extreme values): column-scaled ridge, then a pseudo-inverse
        sol <- .meep_solve_scaled(AtA[idx, idx, drop = FALSE], Atb[idx])
      }
      z[idx] <- sol
      if (all(z[idx] > tol_coef[idx])) {
        w <- z
        break
      }
      # some passive coefficient went non-positive: step back
      neg <- idx[z[idx] <= tol_coef[idx]]
      alpha <- min(w[neg] / (w[neg] - z[neg]))
      w <- w + alpha * (z - w)
      P[abs(w) < tol_coef] <- FALSE
      if (!any(P)) { w <- z; break }
    }
    grad <- Atb - as.numeric(AtA %*% w)
  }
  w[w < 0] <- 0
  w
}

# Fallback solve of M x = r for a singular or badly scaled normal-equations
# block of .meep_nnls(). The columns are rescaled to unit diagonal (a column
# with values near 1e10 makes M entries near 1e20 and a plain ridge of 1e-8
# invisible); a ridge of 1e-8 on the scaled system is tried first, then an SVD
# pseudo-inverse with relative cutoff 1e-12. A column with a zero or
# non-finite diagonal gets coefficient 0. The result is finite or this stops.
.meep_solve_scaled <- function(M, r, ridge = 1e-8, cutoff = 1e-12) {
  k <- length(r)
  d <- sqrt(diag(M))
  ok <- is.finite(d) & d > 0 & is.finite(r)
  if (!any(ok) || any(!is.finite(M[ok, ok])))
    stop("system is computationally singular: no usable column", call. = FALSE)
  D <- 1 / d[ok]
  Ms <- M[ok, ok, drop = FALSE] * outer(D, D)
  rs <- r[ok] * D
  sol <- tryCatch(solve(Ms + diag(ridge, sum(ok)), rs), error = function(e) NULL)
  if (is.null(sol) || any(!is.finite(sol))) {
    sv <- svd(Ms)
    keep <- sv$d > cutoff * max(sv$d)
    sol <- if (any(keep))
      drop(sv$v[, keep, drop = FALSE] %*%
             ((crossprod(sv$u[, keep, drop = FALSE], rs)) / sv$d[keep]))
    else rep(0, sum(ok))
  }
  out <- numeric(k)
  out[ok] <- sol * D
  if (any(!is.finite(out)))
    stop("system is computationally singular: non-finite solution", call. = FALSE)
  out
}

# dbarts drops rows with a missing numeric predictor (so fitted and predicted
# vectors come back shorter than the data) and crashes R on a missing factor
# value; refuse both before the call. `bart` (roadrunner's own) handles them.
.meep_dbarts_no_na <- function(df) {
  if (anyNA(df))
    stop("meep: extra.learner \"BART\" (dbarts) cannot use missing predictor ",
         "values; use learners = \"bart\" (roadrunner's own, which can), or ",
         "complete the data.", call. = FALSE)
  invisible(df)
}

# ----------------------------------------------------------------------------
#  Learner adapter dispatch
# ----------------------------------------------------------------------------
#
# Each learner is a named entry with a $fit closure and a $predict closure.
# The named-list design is the extensibility hook: a future "ranger" entry
# slots in here with no change to the cross-fitting machinery.
#
#   $fit(X, y, family, weights, hp)  -> a fitted model object
#   $predict(model, newX, family)    -> numeric vector (response scale;
#                                       probabilities for binomial)

#
# `ols` and `logreg` are in the default `learners`; `bgam` is opt-in. They
# are unregularized linear fitters with NO hyperparameters, so `tune` is a
# no-op for them -- every fold is a plain refit. `ols` is the gaussian
# learner; `logreg` is the binomial learner (binary outcome / propensity).
# Per-learner default factor encoding for meep (encoding = "per_learner").
# Rule, per factor column of a data.frame X: a binary (<=2 level) factor is
# one-hot (a single 0/1 dummy) for every learner; a >=3-level factor uses sufrep
# `means` for the flexible learners (krls/ares/bgam) and `onehot` for the linear
# ones (ols/logreg/plda); `means` falls back to `onehot` when X has no numeric
# covariate to average. Returns a named per-column `spec` list (or NULL when X
# is not a data.frame / has no factor columns). Pure, deterministic.
.meep_smart_encoding_spec <- function(X, learner) {
  if (!is.data.frame(X)) return(NULL)
  is_cat <- vapply(X, function(z) is.factor(z) || is.character(z), logical(1L))
  if (!any(is_cat)) return(NULL)
  has_num <- any(vapply(X, is.numeric, logical(1L)))
  flexible <- learner %in% c("krls", "ares", "bgam")
  spec <- list()
  for (cn in names(X)[is_cat]) {
    g <- X[[cn]]
    n_lev <- if (is.factor(g)) nlevels(g) else length(unique(g[!is.na(g)]))
    spec[[cn]] <- if (n_lev <= 2L) {
      "onehot"
    } else if (flexible && has_num) {
      "means"
    } else {
      "onehot"
    }
  }
  spec
}

# Resolve the meep-level encoding default for one learner. `encoding =
# "per_learner"` -> base "onehot" + the smart per-column spec; any explicit mode
# is passed through unchanged.
.meep_default_enc <- function(encoding) {
  if (identical(encoding, "per_learner")) "onehot" else encoding
}
.meep_default_spec <- function(X, learner, encoding, encoding_spec) {
  if (identical(encoding, "per_learner")) {
    .meep_smart_encoding_spec(X, learner)
  } else {
    encoding_spec
  }
}

.meep_learner_specs <- function(ares_args = list(), krls_args = list(),
                                ols_args = list(), logreg_args = list(),
                                bgam_args = list(), plda_args = list(),
                                forest_args = list(), bart_args = list(),
                                na.action = "impute",
                                encoding = "onehot", encoding_spec = NULL,
                                frf_args = list(), boosted_trees_args = list(),
                                enet_args = list(), tabpfn_args = list(),
                                seed = NULL, nthreads = NULL,
                                bart_plan = NULL,
                                mlp_args = list(), svm_args = list()) {
  # Front-end defaults shared by the adapters that run behind a na.action /
  # encoding front end (bart, enet): meep's value unless the user's own
  # `*_args` already names the argument.
  front_end <- function(user, X, learner) {
    c(if (!("na.action" %in% names(user))) list(na.action = na.action),
      if (!("encoding" %in% names(user)))
        list(encoding = .meep_default_enc(encoding)),
      if (!("encoding_spec" %in% names(user)))
        list(encoding_spec = .meep_default_spec(X, learner, encoding,
                                                encoding_spec)))
  }
  # meep's seed / thread defaults for a learner, unless the user's args win.
  seed_default <- function(user, key = "seed")
    if (!is.null(seed) && is.null(user[[key]])) stats::setNames(list(seed), key)
  thread_default <- function(user, key)
    if (!is.null(nthreads) && is.null(user[[key]]))
      stats::setNames(list(nthreads), key)
  spec_list <- list(
    ares = list(
      fit = function(X, y, family, weights, hp) {
        base_args <- c(list(x = X, y = y, family = family),
                       # meep-level na.action; user `ares_args` overrides it
                       # (added only when the user did not supply their own).
                       if (!("na.action" %in% names(ares_args)))
                         list(na.action = na.action),
                       # meep-level encoding; user `ares_args` overrides it.
                       if (!("encoding" %in% names(ares_args)))
                         list(encoding = .meep_default_enc(encoding)),
                       if (!("encoding_spec" %in% names(ares_args)))
                         list(encoding_spec = .meep_default_spec(X, "ares", encoding, encoding_spec)),
                       if (!is.null(weights)) list(weights = weights))
        # BUG-031 (M4): frozen hp must win over user `ares_args` on a key
        # collision (e.g. ares_args = list(degree = 2) + frozen degree).
        # Deduping with modifyList(user, hp) prevents the duplicate-named
        # do.call() error that would silently drop ares from the ensemble.
        user_hp <- utils::modifyList(as.list(ares_args), as.list(hp))
        args <- c(base_args,
                  user_hp[setdiff(names(user_hp), names(base_args))])
        do.call(ares, args)
      },
      predict = function(model, newX, family) {
        as.numeric(predict(model, newdata = newX, type = "response"))
      }
    ),
    krls = list(
      fit = function(X, y, family, weights, hp) {
        loss <- if (identical(family, "binomial")) "logistic" else "ls"
        ## meep uses krls as a pure curve fitter for DML / CF nuisance
        ## estimation: only the OOF prediction matrix is consumed
        ## downstream. The default krls() pipeline pays ~40% per fit for
        ## vcov (coefficient + fitted-value covariance) and pointwise /
        ## average derivatives, none of which meep reads. Turn both off
        ## by default; the user can opt back in via
        ## `krls_args = list(vcov = TRUE, derivative = TRUE, ...)`.
        krls_curve_defaults <- list(vcov = FALSE, derivative = FALSE)
        krls_args_resolved  <- utils::modifyList(krls_curve_defaults,
                                                 as.list(krls_args))
        hp <- as.list(hp)
        # BUG-031 (M4): under tune = "once" the frozen hp carries a resolved
        # `sigma` (scalar or per-feature vector) and `lambda`. These must win
        # over user `krls_args` on a key collision. A frozen sigma_vec also
        # conflicts *semantically* with ard = "cheap": krls errors when
        # length(sigma) > 1 and ard != "none". Since the tune already resolved
        # the bandwidth, drop `ard` from the user args whenever a frozen sigma
        # is present -- otherwise every fold would error and krls would be
        # silently dropped from the ensemble.
        if (!is.null(hp$sigma) && !is.null(krls_args_resolved$ard) &&
            !identical(krls_args_resolved$ard, "none"))
          krls_args_resolved$ard <- NULL
        krls_args_resolved <- utils::modifyList(krls_args_resolved, hp)
        # The clusters of the rows (from meep's `cluster`) make krls() choose lambda by
        # leaving whole clusters out. Not where krls() has no such rule: the logistic
        # loss, and the criteria that leave no rows out. With rr_tune() the clusters
        # are in its control.
        lam_how <- krls_args_resolved$lambda.method[1L] %||% "loo"
        if (!is.null(krls_args_resolved$cluster) &&
            (!is.null(krls_args_resolved$tune) || lam_how %in% c("gcv", "mll") ||
             (identical(loss, "logistic") &&
              !(lam_how == "cv" && is.null(krls_args_resolved$lambda)))))
          krls_args_resolved$cluster <- NULL
        base_args <- c(list(X = X, y = y, loss = loss),
                       # meep-level na.action; user `krls_args` overrides it.
                       if (!("na.action" %in% names(krls_args_resolved)))
                         list(na.action = na.action),
                       # meep-level encoding; user `krls_args` overrides it.
                       if (!("encoding" %in% names(krls_args_resolved)))
                         list(encoding = .meep_default_enc(encoding)),
                       if (!("encoding_spec" %in% names(krls_args_resolved)))
                         list(encoding_spec = .meep_default_spec(X, "krls", encoding, encoding_spec)),
                       if (!is.null(weights)) list(weights = weights))
        args <- c(base_args,
                  krls_args_resolved[setdiff(names(krls_args_resolved),
                                             names(base_args))])
        # krls is verbose-by-default on some paths; keep it quiet here
        do.call(krls, args)
      },
      predict = function(model, newX, family) {
        ty <- if (identical(family, "binomial")) "prob" else "response"
        pr <- predict(model, newdata = newX, type = ty)
        # predict.krls_rr returns a list with a $fit matrix; predict.ares
        # returns a bare numeric. Normalise to a numeric vector.
        if (is.list(pr)) pr <- pr$fit
        as.numeric(pr)
      }
    ),
    ols = list(
      # Gaussian learner. No hyperparameters: `hp` is always empty.
      fit = function(X, y, family, weights, hp) {
        if (identical(family, "binomial"))
          stop("meep: learner 'ols' cannot fit a binomial nuisance; ",
               "use 'logreg' for binary outcomes/treatments.",
               call. = FALSE)
        args <- c(list(x = X, y = y),
                  # meep-level na.action; user `ols_args` overrides it.
                  if (!("na.action" %in% names(ols_args)))
                    list(na.action = na.action),
                  # meep-level encoding; user `ols_args` overrides it.
                  if (!("encoding" %in% names(ols_args)))
                    list(encoding = .meep_default_enc(encoding)),
                  if (!("encoding_spec" %in% names(ols_args)))
                    list(encoding_spec = .meep_default_spec(X, "ols", encoding, encoding_spec)),
                  if (!is.null(weights)) list(weights = weights),
                  # drop aliased columns as lm() does instead of losing the
                  # learner; the user's `ols_args` can still set it.
                  if (!("singular.ok" %in% names(ols_args)))
                    list(singular.ok = TRUE),
                  ols_args)
        do.call(ols, args)
      },
      predict = function(model, newX, family) {
        as.numeric(predict(model, newdata = newX, type = "response"))
      }
    ),
    logreg = list(
      # Binomial learner. No hyperparameters: `hp` is always empty.
      fit = function(X, y, family, weights, hp) {
        if (!identical(family, "binomial"))
          stop("meep: learner 'logreg' only fits binomial nuisances; ",
               "use 'ols' for a continuous outcome/treatment.",
               call. = FALSE)
        args <- c(list(x = X, y = y),
                  # meep-level na.action; user `logreg_args` overrides it.
                  if (!("na.action" %in% names(logreg_args)))
                    list(na.action = na.action),
                  # meep-level encoding; user `logreg_args` overrides it.
                  if (!("encoding" %in% names(logreg_args)))
                    list(encoding = .meep_default_enc(encoding)),
                  if (!("encoding_spec" %in% names(logreg_args)))
                    list(encoding_spec = .meep_default_spec(X, "logreg", encoding, encoding_spec)),
                  if (!is.null(weights)) list(weights = weights),
                  # drop aliased columns as glm() does instead of losing the
                  # learner; the user's `logreg_args` can still set it.
                  if (!("singular.ok" %in% names(logreg_args)))
                    list(singular.ok = TRUE),
                  logreg_args)
        do.call(logreg, args)
      },
      predict = function(model, newX, family) {
        as.numeric(predict(model, newdata = newX, type = "response"))
      }
    ),
    plda = list(
      # Penalized-LDA classifier. Binomial-only; no `weights` support.
      # Hyperparameters frozen by tune="once": lambda, K, penalty, lambda2.
      fit = function(X, y, family, weights, hp) {
        if (!identical(family, "binomial"))
          stop("meep: learner 'plda' only fits binomial nuisances; ",
               "use 'ols' for a continuous outcome/treatment.",
               call. = FALSE)
        yf <- factor(y, levels = sort(unique(y)))
        base_args <- c(list(x = X, y = yf),
                       # meep-level na.action; user `plda_args` overrides it.
                       if (!("na.action" %in% names(plda_args)))
                         list(na.action = na.action),
                       # meep-level encoding; user `plda_args` overrides it.
                       if (!("encoding" %in% names(plda_args)))
                         list(encoding = .meep_default_enc(encoding)),
                       if (!("encoding_spec" %in% names(plda_args)))
                         list(encoding_spec = .meep_default_spec(X, "plda", encoding, encoding_spec)))
        # plda has no `family` or `weights` argument; never pass them.
        extra <- utils::modifyList(as.list(plda_args), as.list(hp))
        if (!is.null(extra$tune)) extra$cluster <- NULL   # rr_tune() has the clusters
        args <- c(base_args, extra[setdiff(names(extra), names(base_args))])
        do.call(plda, args)
      },
      predict = function(model, newX, family) {
        p <- predict(model, newdata = newX, type = "posterior")
        # last column = P(success) (columns sorted by class label; "1" last).
        as.numeric(p[, ncol(p)])
      }
    ),
    bgam = list(
      # Family-agnostic P-spline gradient boosting learner.
      # Hyperparameters frozen by tune="once": mstop, nu, nknots, degree, dpen.
      fit = function(X, y, family, weights, hp) {
        base_args <- c(
          list(x = X, y = y, family = family),
          # meep-level na.action; user `bgam_args` overrides it.
          if (!("na.action" %in% names(bgam_args)))
            list(na.action = na.action),
          # meep-level encoding; user `bgam_args` overrides it.
          if (!("encoding" %in% names(bgam_args)))
            list(encoding = .meep_default_enc(encoding)),
          if (!("encoding_spec" %in% names(bgam_args)))
            list(encoding_spec = .meep_default_spec(X, "bgam", encoding, encoding_spec)),
          if (!is.null(weights)) list(weights = weights)
        )
        # BUG-031 (M4): frozen hp (mstop/nu/nknots/degree/dpen) must win over
        # user `bgam_args` on a key collision; modifyList(user, hp) dedups and
        # gives precedence to the frozen value. base_args keys are dropped from
        # the combination.
        user_hp <- utils::modifyList(as.list(bgam_args), as.list(hp))
        # no cross-validation of mstop unless this is a tuning fit
        if (is.null(user_hp$mstop) && is.null(user_hp$tune) && !isTRUE(user_hp$.choose))
          user_hp$mstop <- user_hp$mstop_max %||% 300L
        user_hp$.choose <- NULL
        # the clusters are for bgam's own folds: not with folds given, nor with rr_tune()
        if (!is.null(user_hp$foldid) || !is.null(user_hp$tune)) user_hp$cluster <- NULL
        args <- c(base_args,
                  user_hp[setdiff(names(user_hp), names(base_args))])
        do.call(bgam, args)
      },
      predict = function(model, newX, family) {
        as.numeric(predict(model, newdata = newX, type = "response"))
      }
    ),
    forest = list(
      # External opt-in learner: random forest via the suggested {ranger}
      # package. Family-agnostic (gaussian regression + binomial probability
      # forest). No hyperparameters tuned by meep -- package defaults plus
      # anything in `forest_args`; `tune` is a no-op (plain refit per fold).
      fit = function(X, y, family, weights, hp) {
        if (!requireNamespace("ranger", quietly = TRUE))
          stop("meep: extra.learner \"forest\" requires the 'ranger' ",
               "package; install it with install.packages(\"ranger\").",
               call. = FALSE)
        Xdf <- as.data.frame(X)
        # ranger defaults to all available cores (num.threads = 0); the user
        # can override via forest_args$num.threads.
        nthr <- forest_args$num.threads %||% 0L
        if (identical(family, "binomial")) {
          yy <- factor(y, levels = sort(unique(y)))
          base_args <- list(x = Xdf, y = yy, probability = TRUE,
                            num.threads = nthr)
        } else {
          base_args <- list(x = Xdf, y = as.numeric(y), num.threads = nthr)
        }
        if (!is.null(weights)) base_args$case.weights <- weights
        # Dedupe: forest_args keys already set by base_args win for the user.
        extra <- forest_args[setdiff(names(forest_args), names(base_args))]
        do.call(ranger::ranger, c(base_args, extra))
      },
      predict = function(model, newX, family) {
        pr <- predict(model, data = as.data.frame(newX),
                      num.threads = forest_args$num.threads %||% 0L)$predictions
        if (identical(family, "binomial")) {
          # n x 2 matrix with columns named by class ("0","1"); P(success) is
          # the last column.
          pr <- pr[, ncol(pr)]
        }
        as.numeric(pr)
      }
    ),
    bart = list(
      # External opt-in learner: Bayesian Additive Regression Trees via the
      # suggested {dbarts} package. Family-agnostic (gaussian posterior mean +
      # binary posterior probability). No hyperparameters tuned by meep --
      # package defaults plus anything in `bart_args`; `tune` is a no-op.
      fit = function(X, y, family, weights, hp) {
        if (!requireNamespace("dbarts", quietly = TRUE))
          stop("meep: extra.learner \"BART\" requires the 'dbarts' ",
               "package; install it with install.packages(\"dbarts\").",
               call. = FALSE)
        Xdf <- as.data.frame(X)
        .meep_dbarts_no_na(Xdf)
        # For binomial, y is already 0/1 (meep passes the 0/1-coded target);
        # dbarts::bart treats a 0/1 y.train as binary probit and returns the
        # posterior probability on predict.
        base_args <- list(x.train = Xdf, y.train = as.numeric(y),
                          keeptrees = TRUE, verbose = FALSE)
        if (!is.null(weights)) base_args$weights <- weights
        # Dedupe: bart_args keys already set by base_args win for the user.
        extra <- bart_args[setdiff(names(bart_args), names(base_args))]
        do.call(dbarts::bart, c(base_args, extra))
      },
      predict = function(model, newX, family) {
        # colMeans over posterior draws -> posterior mean (gaussian) or
        # posterior P(y=1) (binary, dbarts returns the probability scale).
        newdf <- as.data.frame(newX)
        .meep_dbarts_no_na(newdf)
        as.numeric(colMeans(predict(model, newdf)))
      }
    )
  )
  # ---- learners addressable by name (registry tokens) --------------------
  # `hp` is empty unless `tune.control` is given. Owned keys are fixed by meep;
  # every other key of the user's `*_args` wins over meep's injected defaults.
  spec_list$frf <- list(
    fit = function(X, y, family, weights, hp) {
      binom <- identical(family, "binomial")
      base <- list(x = X,
                   y = if (binom) factor(y, levels = c(0, 1)) else y)
      if (binom) base$probability <- TRUE
      if (!is.null(weights)) base$sample.weights <- weights
      user <- as.list(frf_args)
      user <- utils::modifyList(user[setdiff(names(user), c("x", "y", "probability",
                                                            "sample.weights"))], as.list(hp))
      do.call(frf, c(base, seed_default(user), user))
    },
    predict = function(model, newX, family) {
      nt <- as.list(frf_args)[["num.threads"]]
      a <- c(list(model, newX),
             if (identical(family, "binomial")) list(type = "prob"),
             if (!is.null(nt)) list(num.threads = nt))
      pr <- do.call(stats::predict, a)$predictions
      if (identical(family, "binomial")) pr <- pr[, "1"]
      as.numeric(pr)
    }
  )
  # The roadrunner bart() adapter lives under an internal key: the legacy
  # key "bart" is the dbarts adapter selected by extra.learners.
  spec_list$bart_rr <- list(
    fit = function(X, y, family, weights, hp) {
      base <- list(x = X, y = y, family = family)
      if (!is.null(weights)) base$weights <- weights
      user <- as.list(bart_args)
      user <- user[setdiff(names(user), c(names(base), "x", "y", "family",
                                          "weights"))]
      user <- utils::modifyList(user, as.list(hp))
      # an all-"onehot" spec equals bart's own one-hot under na.learn; bart
      # refuses a spec together with na.learn and a categorical NA
      if (!is.null(bart_plan) && bart_plan$drop_spec)
        user <- user[setdiff(names(user), "encoding_spec")]
      fe <- front_end(user, X, "bart")
      if (!is.null(bart_plan)) {
        if (bart_plan$na_learn && !("na.action" %in% names(user)))
          fe$na.action <- "na.learn"
        if (bart_plan$native_factors || bart_plan$drop_spec)
          fe <- fe[setdiff(names(fe), "encoding_spec")]
      }
      do.call(bart, c(base, seed_default(user), thread_default(user, "nthreads"),
                      fe, user))
    },
    predict = function(model, newX, family) {
      as.numeric(predict(model, newX, type = "response"))
    }
  )
  spec_list$boosted_trees <- list(
    fit = function(X, y, family, weights, hp) {
      base <- list(x = X, y = y,
                   loss_function = if (identical(family, "binomial"))
                     "Logloss" else "RMSE")
      if (!is.null(weights)) base$weights <- weights
      user <- as.list(boosted_trees_args)
      user <- user[setdiff(names(user), c(names(base), "x", "y",
                                          "loss_function", "weights"))]
      user <- utils::modifyList(user, as.list(hp))
      do.call(boosted_trees, c(base, seed_default(user),
                               thread_default(user, "nthreads"), user))
    },
    predict = function(model, newX, family) {
      as.numeric(predict(model, newX, type = "response"))
    }
  )
  # enet, lasso and ridge share one adapter: `lasso` and `ridge` are enet with
  # alpha fixed at 1 and 0 (they own `alpha`), `enet` keeps enet()'s own 0.5
  # or the user's `enet_args$alpha`. Both families.
  enet_adapter <- function(alpha = NULL) list(
    fit = function(X, y, family, weights, hp) {
      base <- list(x = X, y = y, family = family)
      if (!is.null(weights)) base$weights <- weights
      user <- as.list(enet_args)
      owned <- c(names(base), "x", "y", "weights", "family",
                 if (!is.null(alpha)) "alpha")
      user <- utils::modifyList(user[setdiff(names(user), owned)], as.list(hp))
      if (!is.null(alpha)) base$alpha <- alpha
      # enet() has no `cluster`: with clusters, its cross-validation of lambda gets folds
      # that keep them together, unless the user gave folds or switched it off
      cl_in <- user$cluster
      user$cluster <- NULL
      if (!is.null(cl_in) && is.null(user$foldid) && is.null(user$tune) &&
          !identical(as.numeric(user$nfolds), 0))
        user$foldid <- .meep_seeded(user$seed %||% seed,
          .rr_cluster_folds(cl_in, user$nfolds %||% 5L, "enet", min_folds = 3L))
      do.call(enet, c(base, seed_default(user),
                      thread_default(user, "nthreads"),
                      front_end(user, X, "enet"), user))
    },
    predict = function(model, newX, family) {
      as.numeric(predict(model, newX, type = "response"))
    }
  )
  spec_list$enet  <- enet_adapter()
  spec_list$lasso <- enet_adapter(1)
  spec_list$ridge <- enet_adapter(0)
  # mlp(): a neural network for both families. It fills or drops missing values
  # and expands factors itself.
  spec_list$mlp <- list(
    fit = function(X, y, family, weights, hp) {
      base <- list(x = X, y = y, family = family)
      if (!is.null(weights)) base$weights <- weights
      user <- as.list(mlp_args)
      user <- utils::modifyList(user[setdiff(names(user), c("x", "y", "family", "weights"))],
                                as.list(hp))
      do.call(mlp, c(base, seed_default(user), thread_default(user, "nthreads"),
                     if (!("na.action" %in% names(user))) list(na.action = na.action),
                     user))
    },
    predict = function(model, newX, family) {
      as.numeric(predict(model, newX, type = "response"))
    }
  )
  # svm(): regression for a continuous nuisance; for a binary one the two-class
  # machine with class probabilities (Platt scaling, `probability = TRUE`).
  spec_list$svm <- list(
    fit = function(X, y, family, weights, hp) {
      binom <- identical(family, "binomial")
      base <- list(x = X, y = if (binom) factor(y, levels = c(0, 1)) else y)
      if (binom) base$probability <- TRUE
      if (!is.null(weights)) base$weights <- weights
      user <- as.list(svm_args)
      user <- utils::modifyList(user[setdiff(names(user), c("x", "y", "probability", "weights"))],
                                as.list(hp))
      do.call(svm, c(base, thread_default(user, "nthreads"),
                     if (!("na.action" %in% names(user))) list(na.action = na.action),
                     user))
    },
    predict = function(model, newX, family) {
      if (identical(family, "binomial"))
        as.numeric(predict(model, newX, type = "prob")[, "1"])
      else as.numeric(predict(model, newX))
    }
  )
  spec_list$tabpfn <- list(
    fit = function(X, y, family, weights, hp) {
      xx <- as.data.frame(X)
      yy <- if (identical(family, "binomial"))
        factor(as.integer(y), levels = c("0", "1")) else as.numeric(y)
      user <- as.list(tabpfn_args)
      user <- user[setdiff(names(user), c("x", "y"))]
      args <- c(list(x = xx, y = yy), user)
      if (is.null(user[["control"]]) && !is.null(seed))
        args$control <- tabpfn::control_tab_pfn(random_state = as.integer(seed))
      do.call(tabpfn::tab_pfn, args)
    },
    predict = function(model, newX, family) {
      pr <- stats::predict(model, as.data.frame(newX))
      if (identical(family, "binomial")) {
        if (!(".pred_1" %in% names(pr)))
          stop("meep: tabpfn prediction has no '.pred_1' column.",
               call. = FALSE)
        as.numeric(pr[[".pred_1"]])
      } else {
        as.numeric(pr$.pred)
      }
    }
  )
  spec_list
}

# Free the GPU memory held by TabPFN models R no longer references. A fitted
# TabPFN model keeps its own copy of the weights on the device (~0.8 GiB for
# v3.5) but R holds only a small external pointer, so the garbage collector
# feels no pressure and dropped fits pile up inside one meep() call. gc()
# finalises the dropped Python objects; emptying torch's CUDA cache then
# returns the blocks to the device. A silent no-op unless Python is already
# running with CUDA initialised; never errors, never touches predictions.
.meep_free_gpu <- function() {
  gc(verbose = FALSE)
  if (requireNamespace("reticulate", quietly = TRUE) &&
      reticulate::py_available(initialize = FALSE)) {
    try({
      torch <- reticulate::import("torch")
      if (isTRUE(torch$cuda$is_initialized())) torch$cuda$empty_cache()
    }, silent = TRUE)
  }
  invisible(NULL)
}

# Wrap a custom adapter so that meep's seed / thread count reach it when the
# adapter names the argument as a formal (a `...` does not count). Adapters
# that declare neither are returned untouched, so 5-formal adapters behave
# exactly as before. Extra fields of the spec are preserved.
.meep_wrap_adapter <- function(spec, seed, nthreads) {
  ff <- names(formals(spec$fit))
  pf <- names(formals(spec$predict))
  add_fit <- c(if (!is.null(seed) && "seed" %in% ff) list(seed = seed),
               if (!is.null(nthreads) && "nthreads" %in% ff)
                 list(nthreads = nthreads))
  add_pred <- if (!is.null(nthreads) && "nthreads" %in% pf)
    list(nthreads = nthreads)
  wrapped <- length(add_fit) > 0L || length(add_pred) > 0L
  if (length(add_fit)) {
    fit0 <- spec$fit
    spec$fit <- function(X, y, family, weights, hp)
      do.call(fit0, c(list(X, y, family, weights, hp), add_fit))
  }
  if (length(add_pred)) {
    pred0 <- spec$predict
    spec$predict <- function(model, newX, family)
      do.call(pred0, c(list(model, newX, family), add_pred))
  }
  attr(spec, "meep_wrapped") <- wrapped
  spec
}

# Out-of-fold predictions beyond this factor times the largest |response| (at
# least 1) are treated as a learner failure.
.meep_abs_limit_factor <- 1e6

# ----------------------------------------------------------------------------
#  .meep_combine() -- ensemble combination over the OOF matrix
# ----------------------------------------------------------------------------
#
# OOF is an n x L matrix; column l is the honest cross-fitted prediction of
# learner l. Some columns may be entirely NA for some rows (a learner that
# failed a fold). Returns a named numeric weight vector summing to 1.

.meep_combine <- function(OOF, resp, ensemble, weights, cv_perf_mse,
                          label = NULL) {
  L <- ncol(OOF)
  lnames <- colnames(OOF)
  # a learner is "alive" if it produced any non-NA prediction at all
  alive <- vapply(seq_len(L), function(l) any(is.finite(OOF[, l])),
                  logical(1L))
  if (!any(alive))
    stop("meep: every learner failed on every fold; cannot ensemble.",
         call. = FALSE)

  if (identical(ensemble, "average")) {
    w <- as.numeric(alive)
    w <- w / sum(w)
    names(w) <- lnames
    return(w)
  }

  if (identical(ensemble, "best")) {
    w <- numeric(L)
    perf <- cv_perf_mse
    perf[!alive] <- Inf
    w[which.min(perf)] <- 1
    names(w) <- lnames
    return(w)
  }

  # ensemble == "stack": NNLS of resp on the OOF columns, on rows where all
  # alive learners have a prediction (complete cases over the alive set).
  alive_idx <- which(alive)
  A <- OOF[, alive_idx, drop = FALSE]
  # complete and finite rows only (an infinite out-of-fold value would stop the
  # solver)
  cc <- stats::complete.cases(A) & is.finite(resp) &
    (rowSums(!is.finite(A)) == 0L)
  if (sum(cc) < 2L) {
    # not enough complete rows to stack: fall back to equal weights
    w <- as.numeric(alive)
    w <- w / sum(w)
    names(w) <- lnames
    return(w)
  }
  Acc <- A[cc, , drop = FALSE]
  bcc <- resp[cc]
  if (!is.null(weights)) {
    sw <- sqrt(weights[cc])
    Acc <- Acc * sw
    bcc <- bcc * sw
  }
  wa <- tryCatch(.meep_nnls(Acc, bcc), error = function(e) e)
  if (inherits(wa, "error") || any(!is.finite(wa))) {
    # nothing a learner returned may abort the fit: equal weights over the
    # surviving learners, a warning, and the message for the caller's record
    msg <- if (inherits(wa, "error")) conditionMessage(wa) else
      "non-finite weights"
    w <- as.numeric(alive)
    w <- w / sum(w)
    names(w) <- lnames
    warning("meep: stacking weights",
            if (!is.null(label)) paste0(" for nuisance '", label, "'") else "",
            " could not be computed (", msg,
            "); using equal weights over the surviving learners.",
            call. = FALSE)
    attr(w, "stack_error") <- msg
    return(w)
  }
  s <- sum(wa)
  if (s <= 0) {
    # degenerate: NNLS zeroed everything -> equal weight over alive learners
    wa <- rep(1, length(alive_idx))
    s <- sum(wa)
  }
  wa <- wa / s
  w <- numeric(L)
  w[alive_idx] <- wa
  names(w) <- lnames
  w
}

# Row-wise ensemble prediction: OOF %*% w, but renormalizing the weights
# over the non-NA columns for each row independently (graceful degradation).
.meep_apply_weights <- function(OOF, w) {
  n <- nrow(OOF); L <- ncol(OOF)
  out <- numeric(n)
  for (i in seq_len(n)) {
    row <- OOF[i, ]
    ok <- is.finite(row) & w > 0
    if (!any(ok)) {
      # no learner predicted this row at all -- should not happen because
      # an all-fail fold stops earlier, but guard anyway
      out[i] <- NA_real_
      next
    }
    wi <- w[ok] / sum(w[ok])
    out[i] <- sum(row[ok] * wi)
  }
  out
}

# Levels of the character columns of a data-frame X, as `factor()` orders them
# for the whole column (NULL when there is none to convert).
.meep_chr_levels <- function(X) {
  if (!is.data.frame(X)) return(NULL)
  lv <- list()
  for (nm in names(X)) {
    x <- X[[nm]]
    if (is.character(x) && any(!is.na(x))) lv[[nm]] <- levels(factor(x))
  }
  if (length(lv)) lv else NULL
}

# Turn the character columns named in `lv` into factors with those levels. A
# value not in `lv` (new data) is kept as an extra last level, so that the
# learner reports it itself instead of it becoming NA.
.meep_chr_apply <- function(X, lv) {
  if (is.null(lv) || !is.data.frame(X)) return(X)
  for (nm in intersect(names(lv), names(X))) {
    x <- X[[nm]]
    if (!is.character(x)) next          # already a factor (or other type)
    extra <- sort(setdiff(unique(x[!is.na(x)]), lv[[nm]]))
    X[[nm]] <- factor(x, levels = c(lv[[nm]], extra))
  }
  X
}

# ----------------------------------------------------------------------------
#  meep() -- main entry point
# ----------------------------------------------------------------------------

#' Fast cross-fitted causal ensemble
#'
#' `meep()` produces honest, cross-fitted (out-of-fold) nuisance estimates
#' for use in Double Machine Learning (DML) and causal-forest workflows.
#' For an outcome `y`, an optional `treatment`, and covariates `X`, it
#' cross-fits an ensemble of the package's base learners -- by default
#' [ares()] (MARS), [krls()] (Kernel Regularized Least Squares), [ols()],
#' [logreg()], and [plda()] (penalized LDA), with [bgam()] (P-spline
#' boosting) available opt-in -- and returns the
#' out-of-fold predictions \eqn{\hat E[Y\mid X]} and (when `treatment` is
#' supplied) \eqn{\hat E[D\mid X]}, plus the residuals \eqn{Y-\hat Y} and
#' \eqn{D-\hat D}.
#'
#' `meep()` does **not** estimate a treatment effect. The honest OOF
#' predictions are meant to be handed to a downstream DML estimator or to
#' `grf::causal_forest()` (see Examples). Because each column of the OOF
#' prediction matrix already comes from a model that never saw the row it
#' predicts, the stacking ensemble (`ensemble = "stack"`) can fit
#' non-negative least squares directly on that matrix without a second
#' layer of nesting -- leakage is already purged column-wise. What that does
#' and does not give is in *What is honest, and the stacking weights*.
#'
#' @section What is honest, and the stacking weights:
#' Each **column** of an out-of-fold matrix is honest: with `tune = "none"` or
#' `"per_fold"`, a learner's prediction for a row does not change when the
#' responses, weights or predictors of the rows of that row's fold are changed
#' (with `cluster`: of any row of its cluster).
#'
#' * `tune = "once"` (the default) chooses the settings from **all** rows,
#'   the row being predicted included, and then uses them in every fold. A
#'   row's response can therefore reach its own out-of-fold prediction through
#'   the settings chosen, and the statement above no longer holds exactly. Use
#'   `"per_fold"` or `"none"` when it must.
#' * The **combination** is fitted on all rows. The weights of
#'   `ensemble = "stack"`, the choice of `ensemble = "best"` and the isotonic
#'   calibration are computed from the whole out-of-fold matrix and every
#'   response, so `y_hat_oof` for a row depends on that row's own response
#'   through these few numbers, although every column is honest.
#' * The guard against absurd predictions (see *Graceful degradation*) compares
#'   with the largest absolute response over all rows, so it also looks at the
#'   responses of the fold being predicted.
#'
#' The stacking weights are the non-negative least-squares coefficients of the
#' response on the out-of-fold columns (no intercept, squared error also for a
#' binomial nuisance), **divided by their sum**. Before that division the
#' stack fits the out-of-fold data at least as well as every single learner
#' and every average of learners. After it that need not be so: a learner that
#' predicts twice the response gets the coefficient 1/2 and then the weight 1,
#' and the stack is worse in sample than another learner that would have done
#' better alone. `$learner_cv_perf` shows each learner's loss for comparison.
#' The weights do not depend on the units of the response (multiplying a
#' continuous `y` or `treatment` by a positive number leaves them unchanged up
#' to rounding, as far as the learners themselves follow the change of units),
#' but they do change when a constant is added to it.
#'
#' @section Family auto-detection:
#' When `family` is `NULL`, a binary `y` (exactly two distinct values)
#' triggers `ares(family = "binomial")` and `krls(loss = "logistic")`;
#' otherwise the gaussian path is used. The same logic applies to
#' `treatment_family`: a binary treatment is modelled as a propensity
#' score via logistic regression, a continuous treatment via gaussian
#' regression. A treatment with three or more distinct values is rejected
#' (multi-valued / continuous-treatment IRM is out of scope).
#'
#' The family also governs which default learners are fitted for each
#' nuisance. `ares` and `krls` are family-agnostic and always apply.
#' `ols` is fitted only for gaussian (continuous) nuisances; `logreg` and
#' `plda` are classification learners fitted only for binomial (binary)
#' nuisances. Because the Y-model and the D-model can differ in family,
#' applicability is resolved *per nuisance*: a gaussian outcome with a
#' binary treatment fits `ols` for `outcome`/`mu0`/`mu1` and
#' `logreg`/`plda` for `treatment`. A learner that does not apply to a
#' nuisance is simply skipped -- its OOF column stays all-`NA` and it is
#' *not* recorded as a fold failure.
#'
#' @section Tuning (`tune`):
#' * `"once"` (default) -- tune each learner on the full data, freeze
#'   the resulting hyperparameters, and refit those frozen settings within
#'   every fold. Standard DML practice: fit honesty (cross-fitting) is what
#'   protects inference; freezing hyperparameters is a deliberate, second-
#'   order compromise.
#'   The settings are chosen from all rows, so with `"once"` an out-of-fold
#'   prediction is not strictly independent of the responses of its own fold
#'   (see *What is honest, and the stacking weights*).
#' * `"per_fold"` -- tune independently inside every fold, on the training
#'   rows of that fold only. Purist option; slower.
#' * `"none"` -- the fast path. Call [ares()] and [krls()] with their own
#'   default arguments (plus anything passed via `ares_args` / `krls_args`).
#'   Nothing is tuned; `bgam` runs `mstop_max` (300) steps unless `bgam_args` has `mstop`.
#'
#' By default `ares` and `krls` are tuned by [rr_tune()], and `bgam` and `plda` choose `mstop`
#' and `lambda` by cross-validation, as they do on their own (with `cluster`, in folds of whole
#' clusters); the others are not tuned.
#' With `tune.control` every learner that has settings is tuned by [rr_tune()], also
#' `frf`, `bart`, `boosted_trees`, `enet`, `mlp` and `svm`: once per family of nuisance on all rows
#' (`"once"`), or separately in every fold (`"per_fold"`). Arguments in a learner's `*_args`
#' stay fixed, `cluster` and `weights` are respected, and the searches are returned in
#' `$tuning` (with `"once"`). Example:
#' `meep(X, y, treatment, learners = c("frf", "boosted_trees"), tune.control = rr_tune_control(trials = 30))`.
#' `rr_tune_control(validation = 0.2)` tunes on a random fifth of the rows in place of cross-validation.
#'
#' @section Propensity calibration:
#' With `calibrate = "isotonic"` (the default), every cross-fitted *binomial*
#' nuisance -- the propensity score and any binary-outcome nuisance -- is
#' recalibrated by a pooled isotonic regression of the response on the
#' already-cross-fitted combined (stacked) prediction (causal isotonic
#' calibration; van der Laan, Carone, Luedtke & van der Laan 2023). The
#' calibration is *pooled* on the out-of-fold predictions -- isotonic
#' regression is low-complexity, so no extra cross-fitting layer is needed --
#' and only the combined `*_hat_oof` vector is calibrated; the per-learner
#' `oof_matrix` columns stay on their raw scale. Because the calibration map
#' is monotone non-decreasing, the ranking of the propensity (and hence its
#' ROC / AUC) is preserved; only the probability scale changes. Calibrated
#' probabilities are truncated to `calibrate_bounds` so that the 0 / 1 end
#' blocks of the isotonic fit cannot produce exploding inverse-propensity
#' weights. The recalibrated propensity flows automatically into `d_resid`
#' (and the recalibrated outcome probability into `y_resid`). This still holds
#' with the new arguments: a binary arm model (`mu0`, `mu1`) is recalibrated
#' too, and `calibrate = "none"` turns it off.
#'
#' @section External learners:
#' `extra.learners` opts external-package models into the stack without making
#' those packages dependencies of \pkg{roadrunner}. `"forest"` uses
#' \pkg{ranger} and `"BART"` uses \pkg{dbarts}; both live in `Suggests`, so
#' you must install them yourself (`install.packages("ranger")` /
#' `install.packages("dbarts")`). Requesting an extra learner whose package is
#' absent is a clear error, not a silent skip. The external learners are
#' family-agnostic (they serve gaussian and binomial nuisances alike) and run
#' with package defaults plus any `forest_args` / `bart_args`; `tune` does not
#' apply to them (no tuning, no hyperparameter freezing -- a plain refit per
#' fold). Their cross-fitted OOF columns join the same NNLS stacking / average
#' / best ensemble as the built-in learners.
#'
#' @section What stays the same:
#' Defaults are unchanged. `nuisances = NULL`, `final_fit = "lazy"` and the
#' default `learners` behave as before, and 20 calls checked against 0.0.0.9085
#' were equal or within the release's own run-to-run noise (largest difference
#' 1.8e-14). Two kinds of call change on purpose: (1) a `learners` vector that
#' includes `"frf"`, `"bart"`, `"boosted_trees"`, `"enet"`, `"lasso"`, `"ridge"` or `"tabpfn"` now
#' fits that learner; on 0.0.0.9085 such a name was silently ignored when
#' another name in the vector was valid; (2) a custom adapter whose `fit` or
#' `predict` names a `seed` or `nthreads` argument now receives meep's `seed` /
#' `nthreads` when you pass them. A user-supplied list of adapters is otherwise
#' treated exactly as before, whatever its element names (checked: 20
#' adapter-name by family by alone/mixed cells and 8 legacy-name cells were
#' identical to the release with deterministic adapters). The 20 calls covered
#' default learners, binary and continuous treatment, outcome-only fits,
#' ensemble rules, tuning settings, weights, clusters, user folds, `arm_models`,
#' `nthreads`, data frames with factors and missing values, `extra.learners`, a
#' custom adapter and calibration bounds. The release is not
#' bit-for-bit repeatable on some fields. One caveat that is older than this
#' version: with a `folds` vector, `seed` did not govern the tuning of `ares`
#' and `krls`; it now seeds R's random number generator before they run, so two
#' identical calls agree (with a single `folds` number, `seed` already did).
#'
#' @section Choosing nuisances:
#' `nuisances = NULL` (default) fits what `meep()` always fitted: the pooled
#' outcome model, the treatment model when `treatment` is given, and the arm
#' models `mu0` / `mu1` according to `arm_models`. A character vector drawn
#' from `c("outcome", "treatment", "mu0", "mu1")` fits exactly those, always in
#' that order. `nuisances = c("mu0", "mu1")` fits the arm models only (no
#' pooled outcome model, no treatment model), which is what a doubly robust
#' learner with a known propensity needs: `treatment` may be supplied without
#' `"treatment"` in `nuisances`; it is validated as usual and defines the arms,
#' but no propensity model is fitted. Arm models need a binary `treatment`
#' and are an error with `arm_models = "never"`; `"treatment"` needs a
#' non-`NULL` `treatment`. A nuisance that is not fitted has no entry in
#' `oof_matrix`, `ensemble_weights`, `calibrators` or `learner_cv_perf`, and
#' its `*_hat_oof` (and `y_resid` / `d_resid`) are `NULL`. The fitted names
#' are returned in `$nuisances`. With `tune = "once"`, hyperparameters are
#' frozen only for the families of the nuisances that are fitted.
#'
#' @section Learners by name:
#' Besides `"ares"`, `"krls"`, `"ols"`, `"logreg"`, `"plda"` and `"bgam"`,
#' `learners` accepts `"frf"` ([frf()]), `"bart"` ([bart()]),
#' `"boosted_trees"` ([boosted_trees()]), `"enet"`, `"lasso"` and `"ridge"`
#' ([enet()] with its default `alpha`, `alpha = 1` and `alpha = 0`), `"mlp"`
#' ([mlp()], a neural network), `"svm"` ([svm()], a support vector machine:
#' regression for a continuous nuisance, and for a binary one the two-class
#' machine with `probability = TRUE`, which costs five more fits each time) and
#' `"tabpfn"` (the CRAN package \pkg{tabpfn}; it needs a Python environment with the
#' TabPFN model, see `?tabpfn::tab_pfn`, and is slow per fit, has no
#' observation weights and CPU row limits -- 5,000 rows on CPU for TabPFN
#' v3.5 unless `ignore_pretraining_limits = TRUE` in `tabpfn_args`). These
#' names match exactly (no partial matching). `frf`, `bart` and
#' `boosted_trees` serve gaussian and binary nuisances, as do `enet`, `lasso`,
#' `ridge` (elastic-net linear or logistic regression) and `tabpfn`. `lasso`
#' and `ridge` are `enet` with `alpha` fixed at 1 and 0, so that one stack can
#' hold both (a stack column is keyed by learner name); they share `enet_args`,
#' which may not set `alpha` for them, while `enet` keeps `enet()`'s 0.5 or
#' `enet_args$alpha`. `tune` does not apply to the new names: they are
#' plain refits per fold. Observation weights: `bart` accepts them for a
#' gaussian nuisance only, `tabpfn` not at all (both are checked before any
#' fitting). `meep_learners()` returns this table, and the capabilities it
#' lists (families, weights, native missing values / factors, seed, thread
#' invariance, tuning, required package) are the ones `meep()` dispatches on.
#' `learners = "bart"` is roadrunner's own [bart()]; `extra.learners = "BART"`
#' is the \pkg{dbarts} sampler. They are different models, and requesting both
#' is an error (both would produce a column named `bart`). `bart` with
#' `weights` is an error for a binary nuisance (gaussian is fine). `tabpfn` is
#' an optional dependency: it needs the R package \pkg{tabpfn} (in `Suggests`)
#' and a working Python environment, takes no weights, and is slow on a CPU.
#'
#' The capabilities are, in short: `frf`, `boosted_trees` and `tabpfn` take
#' missing values and factors natively; `bart` takes missing values natively by
#' default (its `na.action = "na.learn"`) and expands factors unless
#' `bart_args = list(encoding = "native")`; `enet`, `lasso` and `ridge`, like the six original
#' learners, gets missing values filled and factors expanded first (see
#' *Missing values and factors*). Weights are not accepted by `plda` or
#' `tabpfn`, and by `bart` only for a gaussian nuisance. The full table is
#' `meep_learners()`.
#'
#' @section Missing values and factors:
#' `frf`, `boosted_trees` and `tabpfn` take missing values and factor columns
#' natively. They are called **without** `na.action`, `encoding` and
#' `encoding_spec` and receive `X` exactly as supplied (in cross-fitting, the
#' eager final fit and the lazy refit in `predict()`); a level absent from the
#' training rows of an arm stays a known level. Every other built-in learner
#' (`ares`, `krls`, `ols`, `logreg`, `plda`, `bgam`, and the new `bart`,
#' `enet`, `lasso` and `ridge`) keeps receiving `na.action` / `encoding` / `encoding_spec`, fills or
#' drops missing values, and expands factors, exactly as before; a set of
#' learners can mix both kinds. `bart` is the exception for missing values (next
#' paragraph). The external `extra.learners` are never passed
#' these arguments. With `na.action = "omit"` a non-native learner returns `NA`
#' for rows with missing predictors, while a native one would use them, which
#' would silently change the stacking sample. So this is an error: `na.action =
#' "omit"` given explicitly, `X` with missing values, and at least one of
#' `frf`, `boosted_trees`, `tabpfn` requested together with at least one
#' non-native learner (`bart` counts as native in this rule whenever it uses
#' missing values natively, see below).
#'
#' `bart` ([bart()]) takes missing values natively by default: `meep()` passes
#' `na.action = "na.learn"`, also when `X` has no missing value, where the fit
#' is draw for draw the same as with `"impute"`, so complete-data numbers do not
#' move (identical to 0.0.0.9086 on the complete-data calls checked; calls with
#' `encoding = "means"` agree to about 1e-14 only, as that path is not
#' reproducible bit for bit on either version). Native missing values cost a
#' few percent of RMSE when values are missing completely at random and gain
#' under informative missingness (see `NEWS.md` for the simulation and its
#' limits). `bart_args = list(na.action = "impute")` gives the old behaviour
#' (median fill), and so does an explicit `na.action = "omit"` in `meep()`,
#' where `bart` stays non-native and drops rows with non-finite predictors. A
#' `meep()`-level `na.action = "impute"` does not make `bart` impute: `bart`
#' takes the values natively, and only `bart_args = list(na.action = "impute")`
#' gives the median fill. Two
#' cases keep the old path instead of `"na.learn"`: `bart_args$numcut` above
#' 254 (`"na.learn"` allows at most 254 cut points); and a categorical column
#' with missing values together with a `meep()`-level `encoding` of `"means"`,
#' `"integer"` or `"auto"` or an `encoding_spec` that is not all `"onehot"`
#' (ordered factor columns are fine).
#' An `encoding_spec` that is all `"onehot"` in `bart_args` is
#' dropped when `"na.learn"` is used (it describes bart's own one-hot). When such a
#' call has missing values in `X` and the user did not ask for the old path,
#' `meep()` gives one `message()` naming the reason and that `bart` will
#' median-impute. A
#' held-out fold or new data with missing values in a column that had none in
#' training gives `bart()`'s own warning. Factors are one-hot expanded by
#' default; `bart_args = list(encoding = "native")` hands them to `bart()`
#' as factors (character columns become factors with the levels of the whole
#' `X`, so every fold sees the same levels). Native factors are an option to try
#' for a factor with many levels, not a replacement: in small pilots they were
#' better at 30 levels and worse at 12 levels or on pure noise (see
#' `NEWS.md`). A level at `predict()` that `bart()` never saw makes `bart()`
#' stop; `meep()` turns that into a "prediction failed" warning naming `bart`
#' and returns `NA` predictions for the whole call.
#' The `learner_info` entry of `bart` records what the call did.
#'
#' A row of `newdata` carrying a factor level with no training row is
#' predicted at the reference level; `meep()` and `predict()` summarise such
#' rows from `ols` and `logreg` in a single warning per call.
#'
#' Custom adapter lists may declare `na_native` / `factor_native` fields, which
#' only feed this rule and the stored `learner_info`; `meep()` never alters `X`
#' for an adapter.
#'
#' A character column of a data-frame `X` is turned into a factor whose levels
#' are those of the whole `X` before any fold or arm is fitted (and, in
#' `predict()`, new character values are aligned to those levels), so a level
#' that is absent from one training fold or treatment arm no longer stops the
#' learners that expand factors; a value not seen in training stays visible and
#' the learner reports it: the encoder learners return `NA` for the whole
#' `predict()` call, with a "prediction failed" warning,
#' whereas `frf` and `boosted_trees` return
#' finite values. This applies to the built-in learners,
#' not to a custom list of adapters, which always receive `X` as given. `tabpfn`
#' still receives the column as character. The rank-deficiency failure of `ols`
#' and `logreg` for a factor level with no training row is not changed.
#'
#' @section Seeds and threads:
#' When `seed` is not `NULL`, it is the seed of every fit of a learner that has
#' one -- `frf`, `bart`, `boosted_trees`, `enet`, `lasso`, `ridge`, `tabpfn` (as `random_state`)
#' and any custom adapter whose `fit` names a `seed` argument -- in every
#' nuisance, every fold, the eager final fit and the lazy refit. A fit then
#' depends on its training rows, the arguments and the seed, not on the
#' nuisance, the fold, the other learners or the thread count. The same `seed`
#' is passed to every fit (every fold, every nuisance), which is what makes an
#' arms-only forest equal a hand-written fold loop. A `seed` in a
#' learner's own `*_args` wins. `nthreads` reaches `frf` (as `num.threads`,
#' also in `predict`), `boosted_trees`, `enet`, `lasso`, `ridge`, `bart` and any adapter whose
#' `fit` / `predict` names an `nthreads` argument. `frf`, `bart` (with a
#' seed), `boosted_trees`, `enet`, `lasso` and `ridge` return the same fit for every thread
#' count; no such promise is made for `tabpfn`, `forest` and `BART`. For `ares`
#' and `krls`, `seed` seeds R's random number generator (when `folds` is a
#' single number this happens while the folds are built, with a `folds` vector
#' right after it is read), so their tuning and internal CV repeat.
#'
#' @section Errors:
#' A learner's own error message is recorded in `$fold_failures`. When every
#' applicable learner fails a fold, the error lists each learner's message.
#' After `final_fit = "eager"`, or when a learner given by name or with a
#' declaration is used, `predict()` turns a refit or prediction error into a
#' warning naming the nuisance, the learner and the message.
#'
#' @section Eager final fit:
#' `final_fit = "lazy"` (default) refits each learner on the full training
#' rows the first time `predict()` needs it. `final_fit = "eager"` fits those
#' models (for every learner with a positive ensemble weight) when `meep()`
#' runs and stores them, so `predict()` on new data does not refit; the numbers
#' are the same as the lazy refit. A failed final fit is logged in
#' `$fold_failures` (`fold = NA`) and `predict()` warns.
#'
#' @section Graceful degradation:
#' If a learner errors on a fold (for example, a constant nuisance in a
#' fold subset), its column for that fold becomes `NA`, the ensemble
#' weights are renormalized over the surviving learners on a per-row basis,
#' and the event is logged in `$fold_failures`. If *every* learner fails a
#' fold, `meep()` stops.
#'
#' Nothing a learner returns can abort the stacking step. An out-of-fold
#' prediction that is non-finite, or absurdly large (more than 1e6 times the
#' largest absolute response over all rows of the nuisance, at least 1e6), is
#' set to `NA` and the learner is
#' named in `$fold_failures` (reason beginning "predict:"), so a misbehaving
#' learner is visible rather than quietly down-weighted. If the non-negative
#' least-squares solve of `ensemble = "stack"` still fails, `meep()` warns,
#' uses equal weights over the surviving learners for that nuisance, and logs
#' an entry with `learner = "(stack)"`.
#'
#' @section Learners that cannot serve a nuisance:
#' A learner you name in `learners` that cannot serve a nuisance's family
#' (`ols` on a binary target, `logreg` or `plda` on a continuous one) is left
#' out of that nuisance's stack with weight 0. `meep()` says so once, in a
#' warning that names the learner and the nuisance(s). The warning is not
#' given when `learners` is left at its default, when `learners` is a list of
#' adapters, or when the usual pair is present (`ols` with `logreg` or `plda`,
#' which cover each other's family). If no named learner can serve a nuisance,
#' `meep()` stops. `ols` and `logreg` fit with `singular.ok = TRUE` inside
#' `meep()` (aliased columns are dropped, as [stats::lm()] does, instead of
#' losing the learner on that fold); a `singular.ok` in `ols_args` or
#' `logreg_args` wins.
#'
#' @section DoubleML recipe:
#' To use these nuisances with the \pkg{DoubleML} package, pass
#' `y_hat_oof` / `d_hat_oof` as `external_predictions` and reuse
#' `fit$folds` as the sample split so the cross-fitting partition matches.
#'
#' @param X An n-by-p numeric matrix or data.frame of covariates. Factor
#'   columns in a data.frame are expanded by the base fitters, except for
#'   `frf`, `boosted_trees` and `tabpfn`, which take them (and missing values)
#'   as they are.
#' @param y Length-n outcome vector.
#' @param treatment Optional length-n treatment / exposure vector. `NULL`
#'   gives an outcome-only fit (no `d_hat_oof`, no arm models).
#' @param folds Either a single integer `K` (number of folds), or a
#'   length-n integer vector of fold ids that is honored verbatim. Given
#'   together with `cluster`, a fold vector must keep every cluster in one
#'   fold (see `cluster`).
#' @param learners Character subset of `c("ares", "krls", "ols",
#'   "logreg", "plda", "bgam", "frf", "bart", "boosted_trees", "enet",
#'   "lasso", "ridge", "mlp", "svm", "tabpfn")` (see *Learners by name*), or a named list of adapter closures
#'   (extensibility hook). The default is
#'   `c("ares", "krls", "ols", "logreg", "plda")`; `"bgam"` is opt-in.
#'   `ares` and `krls` are family-agnostic and apply to every nuisance.
#'   `"ols"`, `"logreg"`, and `"plda"` are applied *per nuisance by
#'   family*: gaussian (continuous) targets get `ols`, binomial (binary)
#'   targets get `logreg` and `plda`. So gaussian nuisances draw on
#'   `{ares, krls, ols}` and binomial nuisances on
#'   `{ares, krls, logreg, plda}`. `ols`/`logreg` are unregularized linear
#'   learners with no hyperparameters (so `tune` is a no-op for them -- a
#'   plain refit per fold); `plda` is the penalized-LDA classifier and is
#'   classification-only. `plda` has no observation-weight support: passing
#'   `weights` while `"plda"` is among the (built-in) `learners` is an
#'   error. A learner that does not apply to a nuisance is skipped, leaving
#'   an all-`NA` OOF column that the ensemble excludes; it is not counted as
#'   a fold failure. Narrowing `learners` to names that are all
#'   family-incompatible with a nuisance (for example `learners = "ols"`
#'   with a binary outcome) is an error. Custom list-learners are never
#'   family-filtered.
#' @param extra.learners `NULL` (default, off). A character vector subset of
#'   `c("forest", "BART")` adding external-package learners to the stack:
#'   `"forest"` = random forest via the suggested \pkg{ranger} package,
#'   `"BART"` = Bayesian Additive Regression Trees via the suggested
#'   \pkg{dbarts} package. These packages are **not** dependencies of
#'   \pkg{roadrunner}; if an extra learner is requested but its package is not
#'   installed, `meep()` errors with an install hint. Both are family-agnostic
#'   (gaussian + binomial) and use package defaults -- `tune` is a no-op for
#'   them (a plain refit per fold, no tuning / freeze), exactly like
#'   `ols`/`logreg`. Tokens are case-insensitive (`"BART"`, `"bart"` both
#'   resolve to the same learner). Cannot be combined with a custom list of
#'   `learners`.
#' @param ensemble How to combine learners: `"stack"` (non-negative least
#'   squares on the OOF matrix, the coefficients then divided by their sum;
#'   see *What is honest, and the stacking weights*), `"average"` (equal
#'   weights), or `"best"` (pick the single lowest-OOF-loss learner). If a learner fails on some
#'   folds and `"stack"` gives every learner that predicted a row zero weight,
#'   those out-of-fold values are `NA` and `meep()` warns (only when a learner
#'   fit failed for that nuisance; rows dropped by `na.action = "omit"` do not
#'   warn); `"average"` fills them from the other learners.
#' @param arm_models `"auto"` fits arm-specific outcome models
#'   (\eqn{\mu_0}, \eqn{\mu_1}) only when the treatment is binary;
#'   `"always"` forces them; `"never"` suppresses them.
#' @param family Outcome family, `"gaussian"` or `"binomial"`. `NULL`
#'   auto-detects.
#' @param treatment_family Treatment family, `"gaussian"` or `"binomial"`.
#'   `NULL` auto-detects.
#' @param tune One of `"once"`, `"per_fold"`, `"none"`. See *Tuning*.
#' @param na.action Missing-value strategy for the predictors `X`, threaded
#'   into the learners that fill or drop (`ares`, `krls`, `ols`, `logreg`,
#'   `bgam`, `plda`, `enet`); not into `frf`, `boosted_trees`, `tabpfn`, which
#'   take missing values natively, nor into `bart`, which uses its own
#'   `"na.learn"` unless `na.action = "omit"` is given here or `bart_args`
#'   says otherwise (see *Missing values and factors*, including the `"omit"`
#'   rule). One of `"impute"` (default;
#'   median fill) or `"omit"` (drop rows
#'   with non-finite predictors). A per-learner `*_args` entry (e.g.
#'   `ols_args = list(na.action = "omit")`) overrides this value for that
#'   learner. The external `extra.learners` (`"forest"`, `"BART"`) are
#'   **not** passed `na.action`. For the
#'   expand-first learners (`ols`, `logreg`, `bgam`, `plda`), `NA`s in
#'   factor / character predictor columns are imputed on the expanded
#'   indicator scale under `"impute"`; use `"omit"` to drop such rows.
#' @param encoding Factor / categorical encoding for the predictors `X`,
#'   threaded into the learners that expand factors (`ares`, `krls`, `ols`,
#'   `logreg`, `bgam`, `plda`, `bart`, `enet`); not into `frf`,
#'   `boosted_trees`, `tabpfn`. `bart` expands factors by default and keeps them
#'   as factors with `bart_args = list(encoding = "native")`. One of `"per_learner"` (default), `"onehot"`,
#'   `"means"`, `"integer"`, or `"auto"`. `"per_learner"` picks a sensible
#'   default per learner and per factor column: a binary factor is one-hot
#'   (0/1) everywhere; a multi-level (>=3) factor uses sufrep `"means"` for the
#'   flexible learners (`krls`/`ares`/`bgam`) and `"onehot"` for the linear
#'   ones (`ols`/`logreg`/`plda`), falling back to `"onehot"` when `X` has no
#'   numeric covariate. This intentionally lets learners encode factors
#'   differently, which decorrelates the stacked ensemble. Any other value
#'   forces that single mode on all built-in learners. A per-learner `*_args`
#'   entry (e.g. `ols_args = list(encoding = "means")`) overrides this for that
#'   learner. The external `extra.learners` (`"forest"`, `"BART"`) are
#'   **not** passed `encoding`.
#' @param encoding_spec Optional explicit encoding specification threaded
#'   into the built-in learners alongside `encoding` (`NULL` by default). A
#'   per-learner `*_args` entry overrides it; the external `extra.learners`
#'   are not passed `encoding_spec`.
#' @param calibrate One of `"isotonic"` (default) or `"none"`. `"isotonic"`
#'   post-processes each cross-fitted *binomial* nuisance (the propensity
#'   \eqn{\hat E[D\mid X]} and any binary-outcome nuisance) through pooled
#'   isotonic calibration -- causal isotonic calibration of van der Laan,
#'   Carone, Luedtke and van der Laan (2023). This improves propensity
#'   calibration and the coverage of downstream DML / AIPW intervals at no
#'   extra fitting cost. The map is monotone, so it does **not** change the
#'   ROC / AUC of the nuisance -- only the probability scale. `"none"`
#'   disables calibration. See *Propensity calibration*.
#' @param calibrate_bounds Numeric length-2; calibrated probabilities are
#'   truncated to this range (default `c(0.001, 0.999)`). Truncation is
#'   mandatory: isotonic regression emits exactly 0 / 1 in its end blocks,
#'   which would let an inverse-propensity weight blow up.
#' @param cluster Optional length-n grouping vector. Folds are assigned at
#'   the cluster level so each cluster lands entirely within one fold. When
#'   `folds` is a vector, it is checked instead: it must be constant within
#'   every cluster, and `meep()` stops, naming a cluster, when it is not
#'   (otherwise rows of a cluster would train the model that predicts the
#'   others). The clusters are also passed to the tuning by [rr_tune()]
#'   (`ares` and `krls` by default, every tuned learner with `tune.control`),
#'   which keeps them together in its own folds, and to the cross-validation
#'   that `bgam`, `plda`, `enet`, `lasso` and `ridge` run inside their own fit
#'   (of `mstop`, of `lambda` and `K`, of `lambda`): there too whole clusters
#'   are dealt into the folds, among the rows the learner is fitted on, in
#'   every fold, for `tune = "once"` and in the fits that `predict()` uses.
#'   `krls` chooses its `lambda` by leaving whole clusters out instead of
#'   single rows (its `cluster` argument), in the same fits and in those that
#'   [rr_tune()] makes for it; not for a binomial nuisance (its logistic
#'   loss chooses `lambda` by a leave-one-out deviance over the rows, unless
#'   `krls_args` has `lambda.method = "cv"`), nor with `lambda.method = "gcv"`
#'   or `"mll"` in `krls_args`.
#'   A learner's own `cluster` or `foldid` in its `*_args` is not needed. With
#'   too few clusters among the rows of a fit for that (fewer than two, three
#'   for `enet`), or when `plda` would have to validate on every row of a
#'   class, that learner fails there and is reported in `fold_failures`.
#' @param weights Optional length-n case weights, forwarded to every base
#'   fit and into the NNLS stacking objective. Not supported by `plda` or
#'   `tabpfn`, nor by `bart` for a binomial nuisance (an error before any
#'   fitting).
#' @param seed Optional integer seed for fold construction. It is also the
#'   seed of every fit of `frf`, `bart`, `boosted_trees`, `enet`, `tabpfn` and
#'   of custom adapters that name a `seed` argument; see *Seeds and threads*.
#' @param nthreads Number of threads for the learners, or `NULL` (default) to
#'   leave each learner at its own default. A single integer is passed as
#'   `nthreads` to every built-in learner (`0` = all available threads) and
#'   as `num.threads` to the forest and to `frf`; it also reaches `bart`,
#'   `boosted_trees`, `enet` and adapters that name an `nthreads` argument (not
#'   `tabpfn`). An `nthreads` given in a learner's own argument list takes
#'   precedence. The built-in learners return the same fit for every thread
#'   count, so the ensemble does too (not promised for `tabpfn`, `forest`,
#'   `BART`).
#' @param ares_args A named list of extra arguments spliced into every
#'   [ares()] call.
#' @param krls_args A named list of extra arguments spliced into every
#'   [krls()] call.
#' @param ols_args A named list of extra arguments spliced into every
#'   [ols()] call (only relevant when `"ols"` is among `learners`).
#' @param logreg_args A named list of extra arguments spliced into every
#'   [logreg()] call (only relevant when `"logreg"` is among
#'   `learners`).
#' @param bgam_args A named list of extra arguments spliced into every
#'   [bgam()] call (only relevant when `"bgam"` is among `learners`).
#' @param plda_args A named list of extra arguments spliced into every
#'   [plda()] call (only relevant when `"plda"` is among `learners`; plda
#'   is binomial-only).
#' @param forest_args A named list of extra arguments spliced into every
#'   `ranger::ranger()` call (only relevant when `"forest"` is among
#'   `extra.learners`). By default the forest uses all available cores
#'   (`num.threads = 0`); override with `forest_args = list(num.threads = k)`.
#'   The adapter-set `x`/`y`/`probability` arguments are not overridable.
#' @param bart_args A named list of extra arguments spliced into every
#'   `dbarts::bart()` call when `"BART"` is among `extra.learners` (a key the
#'   adapter also sets, e.g. `keeptrees`, `verbose`, takes the user value), or
#'   into every roadrunner [bart()] call when `"bart"` is among `learners`
#'   (the adapter owns `x`, `y`, `family`, `weights`). For roadrunner's
#'   [bart()]: `na.action` (default `"na.learn"`, see *Missing values and
#'   factors*) and `encoding = "native"` (native factors, opt-in) are the two
#'   entries that change how missing values and factors are handled.
#' @param verbose Logical; if `TRUE`, print progress per nuisance / fold.
#' @param frf_args A named list of extra arguments spliced into every [frf()]
#'   call (when `"frf"` is among `learners`). The adapter owns `x`, `y`,
#'   `probability` and `sample.weights`; every other key, including `seed`,
#'   `num.threads` and `na.action`, takes the user value.
#' @param boosted_trees_args A named list of extra arguments spliced into every
#'   [boosted_trees()] call. The adapter owns `x`, `y`, `loss_function` and
#'   `weights`.
#' @param enet_args A named list of extra arguments spliced into every
#'   [enet()] call of `"enet"`, `"lasso"` and `"ridge"` (binomial and gaussian
#'   nuisances). The adapter owns `x`, `y`, `family` and `weights`, and for
#'   `"lasso"` and `"ridge"` also `alpha` (1 and 0); an `alpha` given here
#'   applies to `"enet"` only.
#' @param mlp_args A named list of extra arguments spliced into every [mlp()]
#'   call. The adapter owns `x`, `y`, `family` and `weights`.
#' @param svm_args A named list of extra arguments spliced into every [svm()]
#'   call. The adapter owns `x`, `y`, `weights` and `probability`.
#' @param tabpfn_args A named list of extra arguments spliced into the
#'   `tabpfn::tab_pfn()` call (the adapter owns `x` and `y`). When it has no
#'   `control` element and `seed` is set, `control =
#'   tabpfn::control_tab_pfn(random_state = seed)` is added. TabPFN is slow per
#'   fit, accepts no weights, and has CPU row limits (5,000 rows on CPU for
#'   version v3.5 unless `ignore_pretraining_limits = TRUE`).
#' @param nuisances `NULL` (default: the legacy rule) or a character vector
#'   drawn from `c("outcome", "treatment", "mu0", "mu1")`; see *Choosing
#'   nuisances*.
#' @param final_fit `"lazy"` (default) or `"eager"`; see *Eager final fit*.
#' @param tune.control `TRUE`, the name of a search method, or [rr_tune_control()], to tune
#'   `ares`, `krls`, `plda`, `bgam`, `frf`, `bart`, `boosted_trees`, `enet`, `mlp` and `svm` with
#'   [rr_tune()]; see *Tuning*. `NULL` (default): only `ares` and `krls` that way.
#' @param ... Currently unused; reserved.
#'
#' @return An object of S3 class `"meep"`: a list with `y_hat_oof`,
#'   `d_hat_oof`, `mu0_hat_oof`, `mu1_hat_oof`, `y_resid`, `d_resid`,
#'   `folds`, `oof_matrix` (per-nuisance n-by-L matrices), `ensemble_weights`,
#'   `learner_cv_perf`, `learners`, `family`, `treatment_family`, `tune`,
#'   `calibrate`, `calibrate_bounds`, `calibrators` (a named list of stored
#'   isotonic calibrators, one per nuisance, `NULL` for nuisances that were
#'   not calibrated), `ensemble`, `n`, `p`, `frozen_hyperparams`, `tuning` (with
#'   `tune = "once"`: the [rr_tune()] results by family and learner),
#'   `fold_failures`, `cluster`, `weights`, `seed`, and `call`, plus
#'   `nuisances` (the fitted nuisance names, in fit order), `final_fit` and
#'   `learner_info` (per learner, whether it took missing values and factors
#'   natively; for `bart` it records what the call did). `y_hat_oof`, `d_hat_oof`, `mu0_hat_oof`, `mu1_hat_oof`,
#'   `y_resid` and `d_resid` are `NULL` for a nuisance that was not fitted.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 800; p <- 5
#' X <- matrix(runif(n * p), n, p)
#' m  <- 0.4 * X[, 1] + 0.3 * sin(3 * X[, 2])
#' D  <- m + rnorm(n, sd = 0.3)
#' g  <- X[, 1]^2 + 0.5 * X[, 3]
#' Y  <- 1.0 * D + g + rnorm(n, sd = 0.5)        # true ATE = 1.0
#' fit <- meep(X, Y, treatment = D, folds = 5, seed = 42)
#' fit
#' # Hand the honest OOF nuisances to a causal forest:
#' # grf::causal_forest(X, Y, D, Y.hat = fit$y_hat_oof, W.hat = fit$d_hat_oof)
#' }
#'
#' \donttest{
#' # Arm models only, with a known propensity (no outcome / treatment model):
#' set.seed(2)
#' n <- 400; p <- 4
#' X <- matrix(runif(n * p), n, p)
#' D <- rbinom(n, 1, 0.5)
#' Y <- X[, 1] + D * (1 + X[, 2]) + rnorm(n, sd = 0.3)
#' arms <- meep(X, Y, treatment = D, learners = "frf",
#'              nuisances = c("mu0", "mu1"), folds = 5, seed = 1)
#' arms$nuisances
#' head(arms$mu1_hat_oof)
#'
#' # Two learners by name, stacked:
#' both <- meep(X, Y, treatment = D, learners = c("frf", "bart"),
#'              folds = 5, seed = 1)
#' both$ensemble_weights$outcome
#' }
#'
#' @seealso [meep_learners()], [ares()], [krls()], [ols()], [logreg()],
#'   [plda()], [bgam()], [frf()], [bart()], [boosted_trees()], [enet()]
#' @export
meep <- function(X, y, treatment = NULL,
                 folds = 5L,
                 learners = c("ares", "krls", "ols", "logreg", "plda"),
                 extra.learners = NULL,
                 ensemble = c("stack", "average", "best"),
                 arm_models = c("auto", "always", "never"),
                 family = NULL,
                 treatment_family = NULL,
                 tune = c("once", "per_fold", "none"),
                 na.action = c("impute", "omit"),
                 encoding = c("per_learner", "onehot", "means", "integer", "auto"),
                 encoding_spec = NULL,
                 calibrate = c("isotonic", "none"),
                 calibrate_bounds = c(1e-3, 1 - 1e-3),
                 cluster = NULL,
                 weights = NULL,
                 seed = NULL,
                 nthreads = NULL,
                 ares_args = list(),
                 krls_args = list(),
                 ols_args = list(),
                 logreg_args = list(),
                 bgam_args = list(),
                 plda_args = list(),
                 forest_args = list(),
                 bart_args = list(),
                 verbose = FALSE,
                 frf_args = list(),
                 boosted_trees_args = list(),
                 enet_args = list(),
                 tabpfn_args = list(),
                 mlp_args = list(),
                 svm_args = list(),
                 nuisances = NULL,
                 final_fit = c("lazy", "eager"),
                 tune.control = NULL,
                 ...) {
  cl <- match.call()
  na_action_given <- !missing(na.action)
  learners_given <- !missing(learners)
  nuisances_given <- !is.null(nuisances)
  # The thread count goes to the learners through their argument lists; one
  # given there already takes precedence.
  if (!is.null(nthreads)) {
    if (!is.numeric(nthreads) || length(nthreads) != 1L || is.na(nthreads) ||
        nthreads < 0 || nthreads != round(nthreads))
      stop("meep: `nthreads` must be NULL or a single non-negative integer.",
           call. = FALSE)
    nthreads <- as.integer(nthreads)
    with_threads <- function(a) {
      a <- as.list(a)
      if (is.null(a$nthreads)) a$nthreads <- nthreads
      a
    }
    ares_args   <- with_threads(ares_args)
    krls_args   <- with_threads(krls_args)
    ols_args    <- with_threads(ols_args)
    logreg_args <- with_threads(logreg_args)
    bgam_args   <- with_threads(bgam_args)
    plda_args   <- with_threads(plda_args)
    forest_args <- as.list(forest_args)
    if (is.null(forest_args$num.threads)) forest_args$num.threads <- nthreads
    # learners addressable by name: num.threads for frf, nthreads for the
    # others (roadrunner's bart() only when it is requested). Not tabpfn.
    frf_args <- as.list(frf_args)
    if (is.null(frf_args[["num.threads"]])) frf_args[["num.threads"]] <- nthreads
    boosted_trees_args <- with_threads(boosted_trees_args)
    enet_args          <- with_threads(enet_args)
    mlp_args           <- with_threads(mlp_args)
    svm_args           <- with_threads(svm_args)
    if (is.character(learners) && "bart" %in% learners)
      bart_args <- with_threads(bart_args)
  }
  final_fit  <- match.arg(final_fit)
  ensemble   <- match.arg(ensemble)
  arm_models <- match.arg(arm_models)
  tune       <- match.arg(tune)
  tune.control <- .tune_as_control(tune.control, "meep")
  # the learners' deprecated `autotune` arguments: meep's own `tune` decides
  no_autotune <- function(a) a[!grepl("^autotune", names(a) %||% character(length(a)))]
  ares_args <- no_autotune(ares_args)
  krls_args <- no_autotune(krls_args)
  bgam_args <- no_autotune(bgam_args)
  plda_args <- no_autotune(plda_args)
  if (!is.null(tune.control)) {
    if (identical(tune, "none"))
      stop("meep: `tune.control` was given with tune = \"none\".", call. = FALSE)
    if (length(tune.control$folds) > 1L)
      stop("meep: `folds` in `tune.control` must be a number; use `cluster` to keep rows ",
           "together.", call. = FALSE)
    if (!is.null(tune.control$validation) && !is.numeric(tune.control$validation))
      stop("meep: `validation` in `tune.control` must be a share of the rows, such as 0.2.", call. = FALSE)
    if (!is.null(tune.control$space) && !isTRUE(attr(tune.control$space, "by_learner")))
      stop("meep: `space` in `tune.control` must be a list with a search space for each ",
           "learner, such as list(ares = list(degree = 1:2)).", call. = FALSE)
    if (is.null(tune.control$seed) && is.numeric(seed) && length(seed) == 1L)
      tune.control$seed <- as.integer(seed)
  }
  na.action  <- match.arg(na.action)
  encoding   <- match.arg(encoding)
  calibrate  <- match.arg(calibrate)
  if (!is.numeric(calibrate_bounds) || length(calibrate_bounds) != 2L ||
      anyNA(calibrate_bounds) || calibrate_bounds[1] >= calibrate_bounds[2] ||
      calibrate_bounds[1] < 0 || calibrate_bounds[2] > 1)
    stop("meep: `calibrate_bounds` must be a length-2 numeric with ",
         "0 <= lower < upper <= 1.", call. = FALSE)

  # ---- input validation --------------------------------------------------
  if (is.data.frame(X)) {
    Xn <- nrow(X)
  } else {
    X <- as.matrix(X)
    if (!is.numeric(X))
      stop("meep: `X` must be numeric (or a data.frame).", call. = FALSE)
    Xn <- nrow(X)
  }
  n <- Xn
  p <- ncol(X)
  if (length(y) != n)
    stop("meep: length(y) (", length(y), ") must equal nrow(X) (", n, ").",
         call. = FALSE)
  # BUG-019 (v0.0.0.9055): a factor or character outcome with >= 3 levels
  # used to be silently coerced to integer codes by as.numeric() below,
  # then auto-detected as gaussian, then fit as a regression on the
  # label codes. Multi-class outcomes are out of scope -- reject upfront
  # with a clear message, mirroring the treatment-validation pattern
  # downstream at lines ~557-561.
  if (is.factor(y) || is.character(y)) {
    nlv <- nlevels(as.factor(y))
    if (nlv > 2L)
      stop("meep: outcome `y` has ", nlv,
           " distinct categorical levels. Multi-class outcomes are not ",
           "supported (only binary or continuous).", call. = FALSE)
    y <- as.factor(y)          # "yes" / "no" have no numeric value of their own
  }
  y <- as.numeric(y)

  if (!is.null(treatment)) {
    if (length(treatment) != n)
      stop("meep: length(treatment) (", length(treatment),
           ") must equal nrow(X) (", n, ").", call. = FALSE)
  }
  if (!is.null(weights)) {
    if (length(weights) != n)
      stop("meep: length(weights) must equal nrow(X).", call. = FALSE)
    weights <- as.numeric(weights)
  }

  # ---- normalize + availability-check the opt-in external learners ------
  # NULL/empty -> none. Canonicalize case-insensitively; unknown tokens error.
  extra_resolved <- .meep_normalize_extra_learners(extra.learners)
  if (!is.list(learners) && "bart" %in% learners && "bart" %in% extra_resolved)
    stop("meep: learner \"bart\" (roadrunner) and extra.learner \"BART\" ",
         "(dbarts) would both produce a column named \"bart\"; request one ",
         "of them.", call. = FALSE)
  for (ex in extra_resolved) {
    pkg <- if (identical(ex, "forest")) "ranger" else "dbarts"
    disp <- if (identical(ex, "forest")) "forest" else "BART"
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("meep: extra.learner \"", disp, "\" requires the '", pkg,
           "' package; install it with install.packages(\"", pkg, "\").",
           call. = FALSE)
  }

  # ---- resolve learner specs --------------------------------------------
  learners_is_builtin <- !is.list(learners)
  # character columns -> factors with the levels of the whole X (not of one
  # fold or arm), for built-in learners only
  chr_levels <- if (learners_is_builtin) .meep_chr_levels(X) else NULL
  if (!is.null(chr_levels)) X <- .meep_chr_apply(X, chr_levels)
  learner_native_na <- NULL     # per-learner NA-native flag (rule 7.4)
  learner_info <- list()
  strict_predict <- identical(final_fit, "eager")
  if (is.list(learners)) {
    if (length(extra_resolved))
      stop("meep: `extra.learners` cannot be combined with a custom list of ",
           "`learners`; add the external adapters to the list yourself.",
           call. = FALSE)
    learner_specs <- learners
    learner_names <- names(learner_specs)
    if (is.null(learner_names) || any(!nzchar(learner_names)))
      stop("meep: a list of `learners` must be fully named.", call. = FALSE)
  } else {
    # Names of the registry's new learners resolve exactly; everything else
    # goes through the legacy partial-matching `match.arg()`.
    is_new <- learners %in% .meep_new_learner_names
    if (!all(is_new) || length(learners) == 0L) {
      legacy_nm <- c("ares", "krls", "ols", "logreg", "bgam", "plda")
      unknown_learner <- function(tk) {
        bad <- unique(tk[is.na(pmatch(tk, legacy_nm, duplicates.ok = TRUE))])
        if (!length(bad)) return(invisible())
        stop("meep: unknown learner(s) ",
             paste0("\"", bad, "\"", collapse = ", "),
             "; valid names are ",
             paste0("\"", .meep_registry()$learner[
               .meep_registry()$channel == "learners"], "\"",
               collapse = ", "), ".", call. = FALSE)
      }
      # `match.arg(several.ok = TRUE)` drops an unmatched name whenever another
      # one matches, so check every name first.
      if (is.character(learners)) unknown_learner(learners[!is_new])
      legacy_ok <- match.arg(learners[!is_new], legacy_nm, several.ok = TRUE)
      if (length(learners) == 0L) learners <- legacy_ok
      else learners[!is_new] <- legacy_ok
    }
    learners <- unique(learners)
    if ("tabpfn" %in% learners &&
        !requireNamespace("tabpfn", quietly = TRUE))
      stop("meep: learner \"tabpfn\" requires the 'tabpfn' package and a ",
           "Python environment with the TabPFN model; install the package ",
           "with install.packages(\"tabpfn\") and see ?tabpfn::tab_pfn for ",
           "the Python setup.", call. = FALSE)
    bart_plan <- if ("bart" %in% learners)
      .meep_bart_plan(bart_args, X, na_action_given, na.action, encoding,
                      encoding_spec)
    if (!is.null(bart_plan) && !is.null(bart_plan$reason) &&
        (if (is.data.frame(X)) any(vapply(X, anyNA, logical(1L))) else anyNA(X)))
      message("meep: bart keeps median imputation for this call (",
              paste(bart_plan$reason, collapse = "; "),
              "); see fit$learner_info$bart")
    all_specs <- .meep_learner_specs(ares_args, krls_args,
                                     ols_args, logreg_args, bgam_args,
                                     plda_args, forest_args, bart_args,
                                     na.action = na.action,
                                     encoding = encoding,
                                     encoding_spec = encoding_spec,
                                     frf_args = frf_args,
                                     boosted_trees_args = boosted_trees_args,
                                     enet_args = enet_args,
                                     tabpfn_args = tabpfn_args,
                                     seed = seed, nthreads = nthreads,
                                     bart_plan = bart_plan,
                                     mlp_args = mlp_args, svm_args = svm_args)
    # Append the opt-in external learners (deduped, extras after built-ins).
    learner_names <- unique(c(learners, extra_resolved))
    # roadrunner's bart() lives under an internal key; the legacy key "bart"
    # is the dbarts adapter selected by extra.learners.
    spec_keys <- ifelse(learner_names == "bart" & "bart" %in% learners,
                        "bart_rr", learner_names)
    learner_specs <- all_specs[spec_keys]
    names(learner_specs) <- learner_names
    if (!is.null(chr_levels) && "tabpfn" %in% learners) {
      # tabpfn keeps receiving the character columns, as before
      unfac <- function(X) {
        for (nm in intersect(names(chr_levels), names(X)))
          if (is.factor(X[[nm]])) X[[nm]] <- as.character(X[[nm]])
        X
      }
      tp <- learner_specs[["tabpfn"]]
      fit0 <- tp$fit
      pred0 <- tp$predict
      tp$fit <- function(X, y, family, weights, hp)
        fit0(unfac(X), y, family, weights, hp)
      tp$predict <- function(model, newX, family)
        pred0(model, unfac(newX), family)
      learner_specs[["tabpfn"]] <- tp
    }
  }
  L <- length(learner_specs)
  if (L < 1L)
    stop("meep: at least one learner is required.", call. = FALSE)

  # Adapters: seed / nthreads reach an adapter that names them as formals.
  reg <- .meep_registry()
  if (!learners_is_builtin) {
    learner_specs <- lapply(learner_specs, .meep_wrap_adapter,
                            seed = seed, nthreads = nthreads)
    any_declared <- any(vapply(learner_specs, function(sp)
      isTRUE(attr(sp, "meep_wrapped")) || !is.null(sp$na_native) ||
        !is.null(sp$factor_native), logical(1L)))
    seed_reaches <- !is.null(seed) &&
      any(vapply(learner_specs, function(sp)
        isTRUE(attr(sp, "meep_wrapped")) &&
          "seed" %in% names(formals(sp$fit)), logical(1L)))
    learner_info <- lapply(learner_specs, function(sp) list(
      na_native     = if (is.null(sp$na_native)) NA else as.logical(sp$na_native),
      factor_native = if (is.null(sp$factor_native)) NA else
        as.logical(sp$factor_native)))
    learner_native_na <- vapply(learner_info, function(z) isTRUE(z$na_native),
                                logical(1L))
    if (any_declared) strict_predict <- TRUE
  } else {
    seed_reaches <- !is.null(seed) &&
      any(learner_names %in% .meep_new_learner_names)
    ri <- match(learner_names, reg$learner)
    # extra.learners "BART" shares the lower-case internal name "bart"
    ri[learner_names == "bart" & !("bart" %in% learners)] <-
      match("BART", reg$learner)
    learner_info <- lapply(seq_along(learner_names), function(i) list(
      na_native = reg$na_native[ri[i]], factor_native = reg$factor_native[ri[i]]))
    names(learner_info) <- learner_names
    if (!is.null(bart_plan))
      learner_info[["bart"]] <- list(na_native = bart_plan$na_learn,
                                     factor_native = bart_plan$native_factors)
    # rule 7.4 counts only the by-name learners as NA-native: the external
    # learners keep their legacy behaviour under na.action = "omit".
    learner_native_na <- learner_names %in% .meep_new_learner_names &
      vapply(learner_info, function(z) isTRUE(z$na_native), logical(1L))
    if (any(learner_names %in% .meep_new_learner_names))
      strict_predict <- TRUE
  }
  if (seed_reaches &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
       seed != round(seed) || abs(seed) > .Machine$integer.max))
    stop("meep: `seed` must be a single finite whole number with absolute ",
         "value at most .Machine$integer.max when a learner that receives ",
         "the seed is used.", call. = FALSE)

  # plda / tabpfn have no `weights` argument; reject the combination upfront
  # (built-in path only -- a custom list-learner named "plda" is the user's
  # contract).
  if (!is.null(weights) && learners_is_builtin) {
    for (ln in learner_names) {
      ri <- match(ln, reg$learner)
      if (ln %in% learners && !is.na(ri) && !reg$weights_gaussian[ri] &&
          !reg$weights_binomial[ri])
        stop("meep: learner '", ln, "' does not support observation weights; ",
             "drop '", ln, "' from `learners` or call meep() without ",
             "`weights`.", call. = FALSE)
    }
  }

  # rule 7.4: na.action = "omit" would leave incomplete OOF columns for the
  # non-native learners while a native learner uses the missing values.
  if (na_action_given && identical(na.action, "omit") &&
      !is.null(learner_native_na) && any(learner_native_na) &&
      !all(learner_native_na)) {
    x_has_na <- if (is.data.frame(X))
      any(vapply(X, anyNA, logical(1L))) else anyNA(X)
    if (x_has_na)
      stop("meep: na.action = \"omit\" would leave incomplete out-of-fold ",
           "columns for the non-native learners (",
           paste(learner_names[!learner_native_na &
                                 !vapply(learner_info, function(z)
                                   isTRUE(z$na_native), logical(1L))],
                 collapse = ", "),
           ") while ", paste(learner_names[learner_native_na],
                             collapse = ", "),
           " use the missing values; use na.action = \"impute\" or request ",
           "only NA-native learners.", call. = FALSE)
  }

  # ---- resolve outcome family -------------------------------------------
  if (is.null(family)) {
    family <- if (.meep_is_binary(y)) "binomial" else "gaussian"
  } else {
    family <- match.arg(family, c("gaussian", "binomial"))
    # BUG-029 (M2): an explicit family = "binomial" used to skip the
    # multi-value check, so a 3+-valued y silently dichotomized in
    # .meep_to01() (levels merged into "control"). Reject here too --
    # .meep_to01() must only ever see genuinely binary input.
    if (identical(family, "binomial")) {
      uy <- unique(y[is.finite(y)])
      if (length(uy) > 2L)
        stop("meep: outcome `y` has ", length(uy),
             " distinct values but family = \"binomial\" was requested. ",
             "Binomial outcomes must be binary (only binary or continuous ",
             "outcomes are supported).", call. = FALSE)
    }
  }
  y_model <- if (identical(family, "binomial")) .meep_to01(y) else y

  # ---- resolve treatment family -----------------------------------------
  d_binary <- FALSE
  if (!is.null(treatment)) {
    u_treat <- unique(treatment[is.finite(treatment)])
    if (length(u_treat) < 2L)
      stop("meep: `treatment` is constant; nothing to model.", call. = FALSE)
    if (is.null(treatment_family)) {
      if (length(u_treat) == 2L) {
        treatment_family <- "binomial"
      } else if (is.factor(treatment) || is.character(treatment)) {
        stop("meep: `treatment` has ", length(u_treat),
             " distinct values. Multi-valued / categorical treatments are ",
             "not supported (only binary or continuous). ",
             "See the package scope notes.", call. = FALSE)
      } else if (length(u_treat) <= 10L &&
                 all(u_treat == round(u_treat))) {
        # a small set of integer-valued treatment levels is treated as
        # multi-valued and rejected (continuous treatment should have many
        # distinct values).
        stop("meep: `treatment` has ", length(u_treat),
             " distinct integer values. Multi-valued treatments are not ",
             "supported (only binary or continuous). For a genuinely ",
             "continuous treatment pass it as a numeric vector with many ",
             "distinct values.", call. = FALSE)
      } else {
        treatment_family <- "gaussian"
      }
    } else {
      treatment_family <- match.arg(treatment_family,
                                    c("gaussian", "binomial"))
      # BUG-029 (M2): an explicit treatment_family = "binomial" used to skip
      # the multi-value check above, so a 3+-valued treatment silently
      # dichotomized in .meep_to01() (e.g. treatment = c(0, 1, 2) -> both 0
      # and 2 become "control"). Reject here too.
      if (identical(treatment_family, "binomial") && length(u_treat) > 2L)
        stop("meep: `treatment` has ", length(u_treat),
             " distinct values but treatment_family = \"binomial\" was ",
             "requested. Binomial treatments must be binary (only binary or ",
             "continuous treatments are supported).", call. = FALSE)
    }
    d_binary <- identical(treatment_family, "binomial")
    treatment <- as.numeric(treatment)
    d_model <- if (d_binary) .meep_to01(treatment) else treatment
  } else {
    d_model <- NULL
  }

  # ---- decide whether arm models are engaged ----------------------------
  use_arms <- switch(arm_models,
                     auto   = !is.null(treatment) && d_binary,
                     always = !is.null(treatment),
                     never  = FALSE)
  if (identical(arm_models, "always") && !is.null(treatment) && !d_binary)
    stop("meep: arm_models = 'always' requires a binary treatment.",
         call. = FALSE)

  # ---- choose the nuisances to fit (`nuisances`) ------------------------
  all_nuis <- c("outcome", "treatment", "mu0", "mu1")
  if (!is.null(nuisances)) {
    if (!is.character(nuisances) || length(nuisances) < 1L ||
        anyNA(nuisances))
      stop("meep: `nuisances` must be NULL or a non-empty character vector ",
           "drawn from c(\"outcome\", \"treatment\", \"mu0\", \"mu1\").",
           call. = FALSE)
    bad <- setdiff(nuisances, all_nuis)
    if (length(bad))
      stop("meep: unknown `nuisances` value(s): ",
           paste0("\"", bad, "\"", collapse = ", "),
           "; valid values are \"outcome\", \"treatment\", \"mu0\", ",
           "\"mu1\".", call. = FALSE)
    if (anyDuplicated(nuisances))
      stop("meep: `nuisances` has duplicated value(s): ",
           paste0("\"", unique(nuisances[duplicated(nuisances)]), "\"",
                  collapse = ", "), ".", call. = FALSE)
    if ("treatment" %in% nuisances && is.null(treatment))
      stop("meep: nuisance \"treatment\" requested but `treatment` is NULL.",
           call. = FALSE)
    if (any(c("mu0", "mu1") %in% nuisances)) {
      if (is.null(treatment) || !d_binary)
        stop("meep: arm models (\"mu0\", \"mu1\") need a binary `treatment`.",
             call. = FALSE)
      if (identical(arm_models, "never"))
        stop("meep: `nuisances` requests arm models (\"mu0\", \"mu1\") but ",
             "arm_models = \"never\".", call. = FALSE)
    }
    nuis_fit <- all_nuis[all_nuis %in% nuisances]
  } else {
    nuis_fit <- c("outcome",
                  if (!is.null(treatment)) "treatment",
                  if (use_arms) c("mu0", "mu1"))
  }

  # roadrunner's bart() supports weights for a gaussian nuisance only.
  if (!is.null(weights) && learners_is_builtin && "bart" %in% learners) {
    nfam <- c(outcome = family, treatment = treatment_family,
              mu0 = family, mu1 = family)[nuis_fit]
    badn <- names(nfam)[nfam %in% "binomial"]
    if (length(badn))
      stop("meep: learner 'bart' supports weights only for a gaussian ",
           "nuisance; nuisance '", badn[1L], "' is binomial. Drop 'bart' or ",
           "call meep() without `weights`, or restrict `nuisances`.",
           call. = FALSE)
  }

  # ---- fold construction -------------------------------------------------
  if (length(folds) == n) {
    fold_id <- as.integer(folds)
    if (anyNA(fold_id))
      stop("meep: user-supplied `folds` vector contains NA.", call. = FALSE)
    K <- length(unique(fold_id))
    if (K < 2L)
      stop("meep: user-supplied `folds` must contain >= 2 distinct folds.",
           call. = FALSE)
    # with `cluster`, the folds given must keep every cluster in one fold
    if (!is.null(cluster)) .meep_check_fold_clusters(fold_id, cluster)
    # `build_folds()` seeds R's generator from `seed`; with a fold vector it is
    # never called, so the tuning and the internal CV of `ares` / `krls`
    # would draw from whatever state the session happens to be in.
    if (learners_is_builtin && any(c("ares", "krls") %in% learner_names) &&
        is.numeric(seed) && length(seed) == 1L && is.finite(seed) &&
        seed == round(seed) && abs(seed) <= .Machine$integer.max)
      set.seed(seed)
  } else {
    if (length(folds) != 1L)
      stop("meep: `folds` must be a single integer K or a length-n vector.",
           call. = FALSE)
    K <- as.integer(folds)
    fold_id <- build_folds(n, K, cluster = cluster, seed = seed)
  }
  fold_levels <- sort(unique(fold_id))
  K <- length(fold_levels)

  # tiny-fold sanity warning
  for (k in fold_levels) {
    ntr <- sum(fold_id != k)
    if (ntr < 2L * p)
      warning("meep: fold ", k, " leaves only ", ntr,
              " training rows for p = ", p,
              " predictors (< 2p); fits may be unstable.", call. = FALSE)
  }

  # ---- tune == "once": tune on full data, freeze hyperparameters ----
  # BUG-028 (M1): hyperparameters must be frozen PER NUISANCE FAMILY. The
  # outcome and treatment can differ in family (the canonical DML case is a
  # gaussian Y + a binomial D); family-agnostic learners (ares/krls/bgam) tune
  # on incomparable objective scales across families, so a single frozen set
  # tuned on the outcome and spliced into the propensity systematically
  # mis-tunes it. We freeze once per (family) using that family's own response
  # and key the frozen structure by family; `.meep_pick_hp` selects the set
  # matching the nuisance being fit. ols/logreg/plda are already family-
  # specific (empty / own hp), so per-family freezing is harmless for them.
  frozen <- NULL
  tuning <- NULL
  # Without a `tune.control`, ares and krls run their default search, and bgam and plda
  # choose mstop and lambda by cross-validation in their own fit.
  tunable <- if (!learners_is_builtin || identical(tune, "none")) character()
             else intersect(learners, if (is.null(tune.control)) c("ares", "krls") else .meep_tunable)
  tune_with <- tune.control %||%
    rr_tune_control(seed = if (is.numeric(seed) && length(seed) == 1L) as.integer(seed))
  if (identical(tune, "once")) {
    fam_resp <- list()
    if (is.null(nuisances) || any(c("outcome", "mu0", "mu1") %in% nuis_fit))
      fam_resp[[family]] <- y_model
    if (!is.null(treatment) &&
        (is.null(nuisances) || "treatment" %in% nuis_fit))
      fam_resp[[treatment_family]] <- d_model
    frozen <- list()
    for (fam_key in names(fam_resp)) {
      frozen[[fam_key]] <- .meep_freeze_hyperparams(
        X, fam_resp[[fam_key]], fam_key, weights,
        learner_names, ares_args, krls_args,
        verbose, bgam_args = bgam_args, plda_args = plda_args,
        quiet = if (learners_is_builtin)
          intersect(learners, .meep_new_learner_names) else character(),
        skip = tunable, cluster = if (learners_is_builtin) cluster)
      for (lname in tunable) {
        if (!.meep_learner_family_ok(lname, fam_key, TRUE)) next
        got <- .meep_tune_learner(learner_specs[[match(lname, learner_names)]], lname, X,
                                  fam_resp[[fam_key]], fam_key, weights, cluster, tune_with,
                                  report = verbose && is.null(tune.control))
        frozen[[fam_key]][[lname]] <- got$best
        tuning[[fam_key]][[lname]] <- got
      }
    }
  }

  empty_acc <- new.env(parent = emptyenv())
  # ---- assemble the nuisance task list ----------------------------------
  nuis_tasks <- list(
    outcome = list(resp = y_model, fam = family, rows = NULL)
  )
  if (!is.null(treatment)) {
    nuis_tasks$treatment <- list(resp = d_model, fam = treatment_family,
                                 rows = NULL)
    if (use_arms || (!is.null(nuisances) && d_binary)) {
      # arm 0 outcome model: trained on rows with D == 0
      nuis_tasks$mu0 <- list(resp = y_model, fam = family,
                             rows = which(d_model == 0))
      nuis_tasks$mu1 <- list(resp = y_model, fam = family,
                             rows = which(d_model == 1))
    }
  }
  nuis_tasks <- nuis_tasks[nuis_fit]

  # ---- learners left out of a nuisance ------------------------------------
  # A learner the caller asked for by name that cannot serve a nuisance's
  # family (ols on a binary target, logreg or plda on a continuous one) sits
  # in the stack at weight 0. Say so once, unless the caller did not choose the
  # learners, passed adapters, or the ols / logreg / plda pair idiom is
  # present (each covers the other's family).
  if (learners_given && learners_is_builtin) {
    skipped <- list()
    for (nm in names(nuis_tasks)) {
      fam <- nuis_tasks[[nm]]$fam
      ok <- vapply(learner_names, function(ln)
        .meep_learner_family_ok(ln, fam, TRUE), logical(1L))
      if (!any(ok)) next               # the error below names every learner
      for (ln in learner_names[!ok]) {
        if (ln == "ols" && any(c("logreg", "plda") %in% learner_names)) next
        if (ln %in% c("logreg", "plda") && "ols" %in% learner_names) next
        skipped[[ln]] <- c(skipped[[ln]], sprintf("'%s' (%s)", nm, fam))
      }
    }
    if (length(skipped)) {
      lines <- vapply(names(skipped), function(ln) {
        hint <- if (ln == "ols") "use 'logreg' for binary targets"
                else "use 'ols' for continuous targets"
        sprintf("learner '%s' cannot serve nuisance(s) %s and is left out of the stack there (weight 0); %s",
                ln, paste(skipped[[ln]], collapse = ", "), hint)
      }, character(1L))
      warning("meep: ", paste(lines, collapse = ". Also: "), ".",
              call. = FALSE)
    }
  }

  # ---- cross-fitting loop -----------------------------------------------
  oof_matrix       <- list()
  ensemble_weights <- list()
  oof_pred         <- list()
  fold_failures    <- list()
  cv_perf_rows     <- list()
  calibrators      <- list()

  for (nm in names(nuis_tasks)) {
    N <- nuis_tasks[[nm]]
    resp <- N$resp
    fam  <- N$fam
    OOF  <- matrix(NA_real_, n, L,
                   dimnames = list(NULL, learner_names))
    # which rows are eligible to be predicted (arm models: only that arm's
    # rows have a defined nuisance; we still predict the whole fold so the
    # OOF vector is length n, but residuals/usage downstream is the user's
    # job -- arm models cross-fit on arm-restricted training rows).
    arm_rows <- N$rows
    # an out-of-fold prediction beyond this is treated as a failure of the
    # learner (see the fold loop)
    abs_limit <- .meep_abs_limit_factor * max(1, abs(resp[is.finite(resp)]))

    # which learners apply to this nuisance's family. `ols` is gaussian-only,
    # `logreg` binomial-only; an inapplicable learner is skipped (its OOF
    # column stays all-NA) -- not a failure. Custom list-learners always
    # apply. An empty applicable set means the user narrowed `learners` to
    # family-incompatible names; stop with a clear message.
    applicable <- vapply(learner_names,
                         function(ln) .meep_learner_family_ok(ln, fam, learners_is_builtin),
                         logical(1L))
    if (!any(applicable)) {
      why <- paste0(") are all family-incompatible: 'ols' needs a continuous ",
                    "(gaussian) target, 'logreg' and 'plda' a binary ",
                    "(binomial) one.")
      stop("meep: no applicable learner for nuisance '", nm,
           "' (family '", fam, "'). The requested learners (",
           paste(learner_names, collapse = ", "), why, call. = FALSE)
    }

    for (k in fold_levels) {
      te <- which(fold_id == k)
      tr <- which(fold_id != k)
      if (!is.null(arm_rows)) {
        tr <- intersect(tr, arm_rows)
      }
      if (length(tr) < 2L) {
        # not enough training rows for this fold/arm: whole fold is NA.
        # Only applicable learners are recorded as failures -- a learner
        # skipped for family incompatibility is not a failure.
        for (li in seq_len(L)) {
          if (!applicable[li]) next
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = k, learner = learner_names[li],
            reason = "insufficient training rows")
        }
        next
      }
      Xtr <- if (is.data.frame(X)) X[tr, , drop = FALSE] else
        X[tr, , drop = FALSE]
      Xte <- if (is.data.frame(X)) X[te, , drop = FALSE] else
        X[te, , drop = FALSE]
      ytr <- resp[tr]
      wtr <- if (is.null(weights)) NULL else weights[tr]
      # rows with a missing predictor legitimately get NA from a learner that
      # does not take missing values (na.action = "omit"): not a failure
      na_row <- !stats::complete.cases(Xte)

      n_failed_here <- 0L
      ff_start <- length(fold_failures)
      for (li in seq_len(L)) {
        # skip a learner that does not apply to this nuisance's family;
        # its OOF column stays all-NA and no failure is recorded.
        if (!applicable[li]) next
        lname <- learner_names[li]
        spec  <- learner_specs[[li]]
        fit_l <- tryCatch({
          hp <- if (identical(tune, "per_fold") && lname %in% tunable)
            .meep_tune_hp(tune_with, cluster[tr])
          else .meep_pick_hp(tune, frozen, lname,
                             Xtr, ytr, fam, wtr,
                             ares_args, krls_args)
          if (learners_is_builtin) hp <- .meep_inner_cluster(hp, lname, cluster, tr)
          spec$fit(Xtr, ytr, fam, wtr, hp)
        }, error = function(e) e)
        if (inherits(fit_l, "error")) {
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = k, learner = lname,
            reason = conditionMessage(fit_l))
          n_failed_here <- n_failed_here + 1L
          next
        }
        pr <- tryCatch(
          .meep_collect_empty(spec$predict(fit_l, Xte, fam), empty_acc,
                              lname, nm),
          error = function(e) e)
        # out-of-fold fit is no longer needed: release its GPU memory
        if (identical(lname, "tabpfn")) {
          rm(fit_l)
          .meep_free_gpu()
        }
        if (inherits(pr, "error")) {
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = k, learner = lname,
            reason = paste0("predict: ", conditionMessage(pr)))
          n_failed_here <- n_failed_here + 1L
          next
        }
        pr <- as.numeric(pr)
        if (length(pr) == 1L) pr <- rep(pr, length(te))
        if (length(pr) != length(te) ||
            (all(!is.finite(pr)) && !all(na_row))) {
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = k, learner = lname,
            reason = if (length(pr) != length(te))
              paste0("predict: returned ", length(pr), " prediction(s) for ",
                     length(te), " row(s)")
            else "predict: non-finite predictions")
          n_failed_here <- n_failed_here + 1L
          next
        }
        # A prediction that is non-finite (on a row with complete predictors)
        # or absurdly large (beyond `abs_limit`, far outside anything the
        # response can take) is set to NA, so it cannot reach the stacking
        # step, and reported in `fold_failures` -- the learner is named, not
        # silently down-weighted.
        chk <- if (is.null(arm_rows)) rep(TRUE, length(te)) else
          te %in% arm_rows
        bad_nf <- !is.finite(pr)
        bad_big <- !bad_nf & chk & abs(pr) > abs_limit
        rep_nf <- bad_nf & chk & !na_row
        if (any(rep_nf) || any(bad_big)) {
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = k, learner = lname,
            reason = paste0(
              "predict: ", sum(rep_nf), " non-finite and ", sum(bad_big),
              " absurdly large (|prediction| > ", format(abs_limit, digits = 3),
              ") out-of-fold prediction(s) of ", length(te),
              " set to NA"))
        }
        pr[bad_nf | bad_big] <- NA_real_
        OOF[te, li] <- pr
        if (verbose)
          message("  [", nm, "] fold ", k, " / learner ", lname, " ok")
      }
      if (n_failed_here == sum(applicable)) {
        here <- fold_failures[seq_along(fold_failures) > ff_start]
        msgs <- vapply(here, function(z) paste0(z$learner, ": ", z$reason),
                       character(1L))
        stop("meep: every learner failed on fold ", k,
             " for nuisance '", nm, "'. Cannot cross-fit.",
             if (length(msgs))
               paste0(" Learner messages: ", paste(msgs, collapse = "; ")),
             call. = FALSE)
      }
    }

    # per-learner OOF loss (MSE for gaussian, binomial deviance for binary)
    perf <- numeric(L)
    for (li in seq_len(L)) {
      col <- OOF[, li]
      ok <- is.finite(col) & is.finite(resp)
      if (!is.null(arm_rows)) ok <- ok & (seq_len(n) %in% arm_rows)
      if (!any(ok)) { perf[li] <- Inf; next }
      perf[li] <- .meep_loss(resp[ok], col[ok], fam,
                             if (is.null(weights)) NULL else weights[ok])
      cv_perf_rows[[length(cv_perf_rows) + 1L]] <- data.frame(
        nuisance = nm, learner = learner_names[li],
        loss = perf[li],
        metric = if (identical(fam, "binomial")) "deviance" else "mse",
        stringsAsFactors = FALSE)
    }

    # combine -- weights are scored on the rows relevant to this nuisance
    if (!is.null(arm_rows)) {
      OOF_score <- OOF[arm_rows, , drop = FALSE]
      resp_score <- resp[arm_rows]
      w_score <- if (is.null(weights)) NULL else weights[arm_rows]
    } else {
      OOF_score <- OOF
      resp_score <- resp
      w_score <- weights
    }
    wts <- .meep_combine(OOF_score, resp_score, ensemble, w_score, perf,
                         label = nm)
    stack_err <- attr(wts, "stack_error")
    if (!is.null(stack_err)) {
      attr(wts, "stack_error") <- NULL
      fold_failures[[length(fold_failures) + 1L]] <- list(
        nuisance = nm, fold = NA_integer_, learner = "(stack)",
        reason = stack_err)
    }
    pred <- .meep_apply_weights(OOF, wts)

    # BUG-030 (M3): ensemble = "best" puts all weight on a single learner. If
    # that learner failed a fold, `.meep_apply_weights` leaves those rows NA
    # even though OTHER learners predicted them. Fall back per-row to the
    # surviving learners (equal weight over the alive columns) and warn --
    # never propagate silent NA OOF rows into a downstream causal_forest /
    # DML hand-off. (stack/average already spread weight over all alive
    # learners, so they self-heal in .meep_apply_weights.)
    if (identical(ensemble, "best")) {
      score_rows <- if (is.null(arm_rows)) seq_len(n) else arm_rows
      na_rows <- score_rows[!is.finite(pred[score_rows])]
      if (length(na_rows)) {
        alive <- vapply(seq_len(L), function(l) any(is.finite(OOF[, l])),
                        logical(1L))
        fb_w <- as.numeric(alive)
        if (sum(fb_w) > 0) {
          fb_w <- fb_w / sum(fb_w)
          fb <- .meep_apply_weights(OOF[na_rows, , drop = FALSE], fb_w)
          pred[na_rows] <- fb
          filled <- sum(is.finite(fb))
          if (filled > 0L)
            warning("meep: ensemble = 'best' learner missing on ", filled,
                    " row(s) of nuisance '", nm,
                    "'; filled from surviving learners.", call. = FALSE)
        }
      }
    }

    # Out-of-fold rows left without a prediction (a learner failed some folds
    # and the weights leave no other learner for them): warn, change nothing.
    na_n <- sum(!is.finite(pred))
    ff <- Filter(function(z) identical(z$nuisance, nm), fold_failures)
    if (na_n > 0L && length(ff)) {
      who <- unique(vapply(ff, function(z) z$learner, character(1L)))
      fl <- sort(unique(vapply(ff, function(z) as.integer(z$fold),
                               integer(1L))))
      warning("meep: nuisance '", nm, "': ", na_n,
              " out-of-fold row(s) have no prediction (NA). Learner fit(s) ",
              "failed for this nuisance (learner(s) ",
              paste0("'", who, "'", collapse = ", "), ", fold(s) ",
              paste(fl, collapse = ", "), ") and the ensemble weights leave ",
              "no other learner for those rows. See `$fold_failures`; ",
              "`ensemble = \"average\"` fills such rows from the other ",
              "learners.", call. = FALSE)
    }

    # Causal isotonic calibration of binomial nuisances (ON by default).
    # Pooled isotonic regression of the response on the cross-fitted combined
    # probability, then truncate to `calibrate_bounds`. Only the combined
    # (stacked) prediction is calibrated -- the per-learner `oof_matrix`
    # columns stay raw (plot.meep / learner_cv_perf use them). Monotone, so
    # ROC/AUC of the calibrated propensity is unchanged.
    cal <- NULL
    if (identical(calibrate, "isotonic") && identical(fam, "binomial")) {
      cal_rows  <- if (is.null(arm_rows)) seq_len(n) else arm_rows
      resp_cal  <- resp[cal_rows]
      pred_cal  <- pred[cal_rows]
      keep      <- is.finite(resp_cal) & is.finite(pred_cal)
      n_finite  <- sum(keep)
      two_resp  <- length(unique(resp_cal[keep])) == 2L
      if (n_finite >= 10L && two_resp) {
        cal  <- .meep_isotonic_calibrator(pred_cal, resp_cal, calibrate_bounds)
        # apply to ALL rows so the full OOF vector is on the calibrated scale
        pred <- .meep_apply_calibrator(cal, pred)
      }
    }

    oof_matrix[[nm]]       <- OOF
    ensemble_weights[[nm]] <- wts
    oof_pred[[nm]]         <- pred
    calibrators[[nm]]      <- cal
  }

  learner_cv_perf <- if (length(cv_perf_rows))
    do.call(rbind, cv_perf_rows) else
    data.frame(nuisance = character(0), learner = character(0),
               loss = numeric(0), metric = character(0),
               stringsAsFactors = FALSE)
  rownames(learner_cv_perf) <- NULL

  # ---- assemble return ---------------------------------------------------
  y_hat_oof <- oof_pred$outcome
  d_hat_oof <- oof_pred$treatment %||% NULL
  mu0_hat_oof <- oof_pred$mu0 %||% NULL
  mu1_hat_oof <- oof_pred$mu1 %||% NULL

  y_resid <- if (!is.null(y_hat_oof)) y_model - y_hat_oof else NULL
  d_resid <- if (!is.null(d_hat_oof)) d_model - d_hat_oof else NULL

  # ---- eager final fit ---------------------------------------------------
  # lazy cache env for predict.meep() full-data refits (not serialized)
  full_fits <- new.env(parent = emptyenv())
  if (identical(final_fit, "eager")) {
    for (nm in names(nuis_tasks)) {
      N <- nuis_tasks[[nm]]
      wts_nm <- ensemble_weights[[nm]]
      rows <- N$rows
      Xf <- X; rf <- N$resp
      if (!is.null(rows)) {
        Xf <- Xf[rows, , drop = FALSE]
        rf <- rf[rows]
      }
      wf <- if (is.null(weights)) NULL else if (is.null(rows)) weights else
        weights[rows]
      for (li in seq_len(L)) {
        if (!isTRUE(wts_nm[li] > 0)) next
        lname <- learner_names[li]
        hp <- if (identical(tune, "once"))
          ((frozen[[N$fam]][[lname]]) %||% list())
        else if (lname %in% tunable)
          .meep_tune_hp(tune_with, if (is.null(rows)) cluster else cluster[rows])
        else list()
        if (learners_is_builtin) hp <- .meep_inner_cluster(hp, lname, cluster, rows)
        fm <- tryCatch(learner_specs[[li]]$fit(Xf, rf, N$fam, wf, hp),
                       error = function(e) e)
        if (inherits(fm, "error")) {
          fold_failures[[length(fold_failures) + 1L]] <- list(
            nuisance = nm, fold = NA_integer_, learner = lname,
            reason = paste0("final fit: ", conditionMessage(fm)))
          next
        }
        assign(paste0(nm, "::", lname), fm, envir = full_fits)
      }
    }
  }

  .meep_warn_empty(empty_acc)
  out <- list(
    y_hat_oof        = y_hat_oof,
    d_hat_oof        = d_hat_oof,
    mu0_hat_oof      = mu0_hat_oof,
    mu1_hat_oof      = mu1_hat_oof,
    y_resid          = y_resid,
    d_resid          = d_resid,
    folds            = fold_id,
    oof_matrix       = oof_matrix,
    ensemble_weights = ensemble_weights,
    learner_cv_perf  = learner_cv_perf,
    learners         = learner_names,
    family           = family,
    treatment_family = treatment_family,
    tune             = tune,
    calibrate        = calibrate,
    calibrate_bounds = calibrate_bounds,
    calibrators      = calibrators,
    ensemble         = ensemble,
    arm_models       = arm_models,
    n                = n,
    p                = p,
    frozen_hyperparams = frozen,
    fold_failures    = fold_failures,
    cluster          = cluster,
    weights          = weights,
    seed             = seed,
    call             = cl,
    nuisances        = names(nuis_tasks),
    final_fit        = final_fit,
    learner_info     = learner_info
  )
  out$tuning <- tuning
  out$tune.control <- tune.control
  out$.full_fits <- full_fits
  # stash data needed for full-data refits
  out$.train <- list(X = X, y = y_model, d = d_model,
                      ares_args = ares_args, krls_args = krls_args,
                      bgam_args = bgam_args,
                      learner_specs = learner_specs, tunable = tunable,
                      tune_with = tune_with,
                      strict_predict = strict_predict,
                      nuisances_given = nuisances_given,
                      char_levels = chr_levels,
                      builtin = learners_is_builtin)
  class(out) <- "meep"
  out
}

# ----------------------------------------------------------------------------
#  Hyperparameter freezing / picking helpers
# ----------------------------------------------------------------------------

# Tune each learner that rr_tune() does not once on the full data and capture the winning
# hyperparameters as a per-learner list of argument lists.
.meep_freeze_hyperparams <- function(X, y, family, weights, learner_names,
                                     ares_args, krls_args, verbose,
                                     bgam_args = list(), plda_args = list(),
                                     quiet = character(), skip = character(),
                                     cluster = NULL) {
  frozen <- list()
  for (lname in setdiff(learner_names, skip)) {
    if (identical(lname, "bgam")) {
      # Choose mstop on full data; freeze mstop, nu, nknots, degree, dpen.
      base_bgam <- c(list(x = X, y = y, family = family),
                     if (!is.null(weights)) list(weights = weights))
      extra_bgam <- bgam_args[setdiff(names(bgam_args), names(base_bgam))]
      # the cross-validation of mstop keeps the clusters together
      if (!is.null(cluster) && is.null(extra_bgam$foldid)) extra_bgam$cluster <- cluster
      args <- c(base_bgam, extra_bgam)
      fit <- tryCatch(do.call(bgam, args), error = function(e) e)
      if (inherits(fit, "error")) {
        frozen[[lname]] <- list()
      } else {
        frozen[[lname]] <- list(
          mstop  = fit$mstop,
          nu     = fit$nu,
          nknots = fit$nknots,
          degree = fit$degree,
          dpen   = fit$dpen
        )
      }
    } else if (identical(lname, "plda")) {
      # Tune plda on full data; freeze lambda, K, penalty and lambda2 for the
      # per-fold refits. plda is binomial-only;
      # for a gaussian outcome it is family-filtered out, so freezing is a
      # cheap no-op (stored hp is never consumed). Skip the call
      # entirely in that case.
      if (!identical(family, "binomial")) {
        frozen[[lname]] <- list()
      } else {
        yf <- factor(y, levels = sort(unique(y)))
        base_plda <- list(x = X, y = yf)
        extra_plda <- plda_args[setdiff(names(plda_args), names(base_plda))]
        # the cross-validation of lambda and K keeps the clusters together
        if (!is.null(cluster)) extra_plda$cluster <- cluster
        args <- c(base_plda, extra_plda)
        fit <- tryCatch(do.call(plda, args), error = function(e) e)
        if (inherits(fit, "error")) {
          frozen[[lname]] <- list()
        } else {
          frozen[[lname]] <- list(
            lambda   = fit$lambda,
            K        = fit$K,
            penalty  = fit$penalty,
            lambda2  = fit$lambda2
          )
        }
      }
    } else {
      # ols / logreg (no hyperparameters) and any unknown learner --
      # nothing to freeze; the per-fold call is a plain refit.
      frozen[[lname]] <- list()
    }
    if (verbose && !(lname %in% quiet))
      message("  [tune=once] froze hyperparameters for learner ", lname)
  }
  frozen
}

# ---- tune.control: the learners' own `tune` argument, reached through the adapters --------

.meep_tunable <- c("ares", "krls", "plda", "bgam", "frf", "bart", "boosted_trees", "enet",
                   "mlp", "svm")

# The settings that make a learner tune itself.
.meep_tune_hp <- function(control, cluster = NULL, search_only = FALSE) {
  control$cluster <- cluster
  control$search_only <- search_only
  list(tune = control)
}

# The search for one learner on all rows. When it fails the learner keeps its defaults, with
# a warning.
.meep_tune_learner <- function(spec, lname, X, y, family, weights, cluster, control, report = FALSE) {
  fit <- tryCatch(suppressMessages(
    spec$fit(X, y, family, weights, .meep_tune_hp(control, cluster, search_only = TRUE))),
    error = function(e) e)
  if (inherits(fit, "error")) {
    warning("meep: tuning of learner '", lname, "' (", family, ") failed, so it uses its ",
            "defaults: ", conditionMessage(fit), call. = FALSE)
    return(NULL)
  }
  r <- fit$tuning      # NULL when the user's arguments fix every setting
  r$best_args <- NULL
  if (!is.null(r) && control$verbose)
    message("  [tune.control] ", lname, " (", family, "): ", r$metric, " ",
            format(signif(r$value, 4)), ", defaults ", format(signif(r$default_value, 4)))
  if (report) message("  [tune=once] froze hyperparameters for learner ", lname)
  r
}

# Decide the hyperparameter list to splice into a per-fold base call.
.meep_pick_hp <- function(tune, frozen, lname, Xtr, ytr, fam, wtr,
                          ares_args, krls_args) {
  if (identical(tune, "none")) {
    # fast path: pure base-learner defaults. No tuning, no frozen hp.
    return(list())
  }
  if (identical(tune, "once")) {
    # BUG-028 (M1): `frozen` is keyed by family first, then learner. Select the
    # frozen set whose family matches the nuisance being fit so the propensity
    # (binomial) draws on its own logistic tune, not the outcome's LS tune.
    fam_frozen <- frozen[[fam]]
    if (is.null(fam_frozen)) return(list())
    hp <- fam_frozen[[lname]]
    if (is.null(hp)) hp <- list()
    return(hp)
  }
  # tune == "per_fold": bgam and plda choose mstop and lambda in their own fit; the other
  # learners with settings are tuned by .meep_tune_hp()
  if (identical(lname, "bgam")) return(list(.choose = TRUE))
  list()
}

# ----------------------------------------------------------------------------
#  Loss helper
# ----------------------------------------------------------------------------

.meep_loss <- function(resp, pred, family, weights = NULL) {
  if (is.null(weights)) weights <- rep(1, length(resp))
  if (identical(family, "binomial")) {
    eps <- 1e-12
    p <- pmin(pmax(pred, eps), 1 - eps)
    dev <- -2 * (resp * log(p) + (1 - resp) * log(1 - p))
    sum(weights * dev) / sum(weights)
  } else {
    sum(weights * (resp - pred)^2) / sum(weights)
  }
}

# ----------------------------------------------------------------------------
#  predict.meep() -- predictions on NEW data
# ----------------------------------------------------------------------------

#' Predict from a fitted `meep` object
#'
#' Out-of-fold predictions exist only for the training rows (and are stored
#' on the fitted object). For genuinely new data, `predict.meep()` refits
#' each base learner on the **full** training sample -- using the frozen
#' hyperparameters when `tune = "once"` -- then combines the refits with the
#' stored ensemble weights. Full-data refits are cached lazily in an
#' environment field on the object and are not serialized.
#'
#' Predictions on new data can extrapolate; the cross-fitting honesty
#' guarantee applies only to the training-row OOF predictions.
#'
#' @param object A fitted `"meep"` object.
#' @param newdata A matrix or data.frame of new covariates.
#' @param nuisance Which nuisance to predict: `"outcome"`, `"treatment"`,
#'   `"mu0"`, or `"mu1"`.
#' @param ... Unused.
#' @return A numeric vector of length `nrow(newdata)`.
#' @export
predict.meep <- function(object, newdata,
                         nuisance = c("outcome", "treatment",
                                      "mu0", "mu1"),
                         ...) {
  if (missing(nuisance)) {
    have <- c("outcome", "treatment", "mu0", "mu1")
    have <- have[have %in% names(object$oof_matrix)]
    nuisance <- if (length(have)) have[1L] else "outcome"
  } else {
    nuisance <- match.arg(nuisance)
  }
  if (missing(newdata) || is.null(newdata))
    stop("meep: predict() requires `newdata`.", call. = FALSE)
  # Every learner gets the training columns, by name and in training order.
  # Without this a learner that matches by position would use the wrong ones.
  if (is.null(dim(newdata))) newdata <- as.matrix(newdata)
  newdata <- .rr_by_name(newdata, colnames(object$.train$X), prefix = "meep")
  if (ncol(newdata) != object$p)
    stop("meep: newdata has ", ncol(newdata), " column(s); the fit has ", object$p, ".",
         call. = FALSE)
  newdata <- .meep_chr_apply(newdata, object$.train$char_levels)
  if (!nuisance %in% names(object$oof_matrix))
    stop("meep: nuisance '", nuisance,
         "' was not fitted by this meep() call.", call. = FALSE)

  wts <- object$ensemble_weights[[nuisance]]
  specs <- object$.train$learner_specs
  fam <- if (nuisance == "treatment") object$treatment_family else
    object$family

  # response + training rows for this nuisance
  if (nuisance == "outcome") {
    resp <- object$.train$y; rows <- NULL
  } else if (nuisance == "treatment") {
    resp <- object$.train$d; rows <- NULL
  } else if (nuisance == "mu0") {
    resp <- object$.train$y; rows <- which(object$.train$d == 0)
  } else {
    resp <- object$.train$y; rows <- which(object$.train$d == 1)
  }
  Xtr <- object$.train$X
  if (!is.null(rows)) {
    Xtr <- if (is.data.frame(Xtr)) Xtr[rows, , drop = FALSE] else
      Xtr[rows, , drop = FALSE]
    resp <- resp[rows]
  }

  L <- length(object$learners)
  strict <- isTRUE(object$.train$strict_predict)
  warn_learner <- function(lname, what, e)
    warning("meep: predict() ", what, " failed for learner '", lname,
            "' on nuisance '", nuisance, "': ", conditionMessage(e),
            call. = FALSE)
  empty_acc <- new.env(parent = emptyenv())
  P <- matrix(NA_real_, nrow(as.data.frame(newdata)), L)
  for (li in seq_len(L)) {
    lname <- object$learners[li]
    if (wts[li] <= 0) next                # learner contributes nothing
    key <- paste0(nuisance, "::", lname)
    fitted_model <- object$.full_fits[[key]]
    from_cache <- !is.null(fitted_model)
    # BUG-028 (M1): frozen_hyperparams is keyed by family then learner; pick
    # the set matching this nuisance's family (gaussian outcome vs binomial
    # treatment) so new-data refits match the cross-fit refits.
    refit <- function() {
      hp <- if (identical(object$tune, "once"))
        ((object$frozen_hyperparams[[fam]][[lname]]) %||% list())
      else if (lname %in% object$.train$tunable)
        .meep_tune_hp(object$.train$tune_with,
                      if (is.null(rows)) object$cluster else object$cluster[rows])
      else list()
      # a refit that cross-validates inside the learner keeps the clusters together
      if (isTRUE(object$.train$builtin))
        hp <- .meep_inner_cluster(hp, lname, object$cluster, rows)
      # BUG-018 (v0.0.0.9055): for arm-restricted refits (mu0 / mu1),
      # `rows` selects the treatment-arm subset; weights must be sliced
      # to match, otherwise the learner errors length(weights) !=
      # length(y), the tryCatch swallows it, the OOF column stays NA,
      # and predict.meep() returns NA_real_ per row.
      wtr <- if (is.null(object$weights)) NULL
             else if (is.null(rows)) object$weights
             else object$weights[rows]
      tryCatch(specs[[li]]$fit(Xtr, resp, fam, wtr, hp),
               error = function(e) e)
    }
    if (is.null(fitted_model)) {
      fitted_model <- refit()
      if (inherits(fitted_model, "error")) {
        warn_learner(lname, "refit", fitted_model)
        next
      }
      assign(key, fitted_model, envir = object$.full_fits)
    }
    pr <- tryCatch(.meep_collect_empty(specs[[li]]$predict(fitted_model, newdata, fam),
                                       empty_acc, lname, nuisance),
                   error = function(e) e)
    if (inherits(pr, "error") && strict && from_cache) {
      # a stored model that no longer predicts (e.g. an external pointer that
      # did not survive saveRDS): discard it, refit once, retry.
      if (exists(key, envir = object$.full_fits, inherits = FALSE))
        rm(list = key, envir = object$.full_fits)
      fitted_model <- refit()
      if (inherits(fitted_model, "error")) {
        warn_learner(lname, "refit", fitted_model)
        next
      }
      assign(key, fitted_model, envir = object$.full_fits)
      pr <- tryCatch(.meep_collect_empty(specs[[li]]$predict(fitted_model, newdata, fam),
                                         empty_acc, lname, nuisance),
                     error = function(e) e)
    }
    if (inherits(pr, "error")) {
      warn_learner(lname, "prediction", pr)   # its weight goes to the others
      next
    }
    P[, li] <- as.numeric(pr)
  }
  .meep_warn_empty(empty_acc, what = "new-data", where = "training rows")
  combined <- .meep_apply_weights(P, wts)
  # apply the stored isotonic calibrator so new-data predictions land on the
  # same calibrated probability scale as the training OOF predictions.
  cal <- object$calibrators[[nuisance]]
  if (!is.null(cal))
    combined <- .meep_apply_calibrator(cal, combined)
  combined
}

# ----------------------------------------------------------------------------
#  print.meep()
# ----------------------------------------------------------------------------

#' @export
print.meep <- function(x, ...) {
  cat("meep(): cross-fitted causal ensemble\n")
  cat("Call: "); print(x$call)
  cat("\n  n = ", x$n, ",  p = ", x$p, "\n", sep = "")
  K <- length(unique(x$folds))
  cat("  folds: ", K, "-fold cross-fitting\n", sep = "")
  cat("  learners: ", paste(x$learners, collapse = ", "), "\n", sep = "")
  cat("  outcome family: ", x$family, sep = "")
  if (!is.null(x$treatment_family))
    cat("  |  treatment family: ", x$treatment_family, sep = "")
  cat("\n")
  cat("  ensemble: ", x$ensemble, "  |  tune: ", x$tune, "\n", sep = "")
  if (isTRUE(x$.train$nuisances_given))
    cat("  nuisances: ", paste(x$nuisances, collapse = ", "), "\n", sep = "")

  cat("\nEnsemble weights:\n")
  for (nm in names(x$ensemble_weights)) {
    w <- x$ensemble_weights[[nm]]
    cat("  ", format(nm, width = 9), ": ",
        paste(sprintf("%s=%.3f", names(w), w), collapse = "  "),
        "\n", sep = "")
  }

  cat("\nOOF loss (per nuisance, ensemble):\n")
  y_resp <- if (!is.null(x$y_hat_oof)) x$y_resid + x$y_hat_oof else
    x$.train$y                               # reconstruct training response
  d_resp <- if (!is.null(x$d_resid)) x$d_resid + x$d_hat_oof else NULL
  for (nm in names(x$oof_matrix)) {
    fam <- if (nm == "treatment") x$treatment_family else x$family
    pred <- switch(nm,
                   outcome   = x$y_hat_oof,
                   treatment = x$d_hat_oof,
                   mu0       = x$mu0_hat_oof,
                   mu1       = x$mu1_hat_oof)
    resp <- if (nm == "treatment") d_resp else y_resp
    ok <- is.finite(pred) & is.finite(resp)
    lv <- if (any(ok)) .meep_loss(resp[ok], pred[ok], fam) else NA_real_
    metric <- if (identical(fam, "binomial")) "deviance" else "mse"
    cat("  ", format(nm, width = 9), ": ", metric, " = ",
        format(lv, digits = 4), "\n", sep = "")
  }

  nfail <- length(x$fold_failures)
  if (nfail > 0L)
    cat("\n  fold failures logged: ", nfail,
        " (see summary() / $fold_failures)\n", sep = "")
  invisible(x)
}

# ----------------------------------------------------------------------------
#  summary.meep()
# ----------------------------------------------------------------------------

#' @export
summary.meep <- function(object, ...) {
  qprobs <- c(0, 0.05, 0.25, 0.5, 0.75, 0.95, 1)
  yq <- if (!is.null(object$y_hat_oof))
    stats::quantile(object$y_hat_oof, qprobs, na.rm = TRUE) else NULL
  dq <- if (!is.null(object$d_hat_oof))
    stats::quantile(object$d_hat_oof, qprobs, na.rm = TRUE) else NULL

  overlap <- NULL
  if (!is.null(object$d_hat_oof) &&
      identical(object$treatment_family, "binomial")) {
    ps <- object$d_hat_oof
    overlap <- list(
      min = min(ps, na.rm = TRUE),
      max = max(ps, na.rm = TRUE),
      n_extreme = sum(ps < 0.01 | ps > 0.99, na.rm = TRUE))
  }

  # fold-failure summary table
  ff <- object$fold_failures
  ff_tab <- NULL
  if (length(ff) > 0L) {
    ff_df <- do.call(rbind, lapply(ff, function(z) data.frame(
      nuisance = z$nuisance, fold = z$fold, learner = z$learner,
      reason = z$reason, stringsAsFactors = FALSE)))
    ff_tab <- ff_df
  }

  out <- list(
    call             = object$call,
    n                = object$n,
    p                = object$p,
    K                = length(unique(object$folds)),
    learners         = object$learners,
    family           = object$family,
    treatment_family = object$treatment_family,
    ensemble         = object$ensemble,
    tune             = object$tune,
    ensemble_weights = object$ensemble_weights,
    learner_cv_perf  = object$learner_cv_perf,
    y_quantiles      = yq,
    d_quantiles      = dq,
    overlap          = overlap,
    fold_failures    = ff_tab,
    n_fold_failures  = length(ff)
  )
  class(out) <- "summary.meep"
  out
}

#' @export
print.summary.meep <- function(x, ...) {
  cat("meep() summary\n")
  cat("Call: "); print(x$call)
  cat("\n  n = ", x$n, ",  p = ", x$p, ",  ", x$K, "-fold\n", sep = "")
  cat("  learners: ", paste(x$learners, collapse = ", "), "\n", sep = "")
  cat("  outcome family: ", x$family, sep = "")
  if (!is.null(x$treatment_family))
    cat("  |  treatment family: ", x$treatment_family, sep = "")
  cat("\n  ensemble: ", x$ensemble, "  |  tune: ", x$tune, "\n", sep = "")

  cat("\nPer learner x nuisance OOF performance:\n")
  print(x$learner_cv_perf, row.names = FALSE)

  cat("\nEnsemble weights:\n")
  for (nm in names(x$ensemble_weights)) {
    w <- x$ensemble_weights[[nm]]
    cat("  ", format(nm, width = 9), ": ",
        paste(sprintf("%s=%.3f", names(w), w), collapse = "  "),
        "\n", sep = "")
  }

  if (!is.null(x$y_quantiles)) {
    cat("\nCross-fitted E[Y|X] quantiles:\n")
    print(round(x$y_quantiles, 4))
  }
  if (!is.null(x$d_quantiles)) {
    cat("\nCross-fitted E[D|X] quantiles:\n")
    print(round(x$d_quantiles, 4))
  }

  if (!is.null(x$overlap)) {
    cat("\nOverlap diagnostic (propensity score):\n")
    cat("  range = [", format(x$overlap$min, digits = 4), ", ",
        format(x$overlap$max, digits = 4), "]\n", sep = "")
    cat("  n outside [0.01, 0.99] = ", x$overlap$n_extreme, sep = "")
    if (x$overlap$n_extreme > 0L)
      cat("  (overlap warning: extreme propensities)")
    cat("\n")
  }

  if (x$n_fold_failures > 0L) {
    cat("\nFold failures (", x$n_fold_failures, " total):\n", sep = "")
    print(x$fold_failures, row.names = FALSE)
  } else {
    cat("\nNo fold failures.\n")
  }
  invisible(x)
}
