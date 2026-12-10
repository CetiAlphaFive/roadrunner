## Random forests: ported from the frf package's R/grfx.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 23: the shared setup and engine calls of grf 2.6.1's forest types (read from its
## source).  Engine: frf_cpp_grf_train / frf_cpp_grf_predict (src/frf_grfx.cpp); mode 2 =
## multi-output regression, 3 = the same with the probability criterion (SPEC 23.4), 4 =
## quantile forest (SPEC 24.3).

## ---- shared setup ----

## The common checks and X preparation of the grf-style fits (SPEC 14.1, 16.1).
grfx_setup <- function(X, num.trees, sample.fraction, mtry, min.node.size, honesty,
                       honesty.fraction, honesty.prune.leaves, alpha, imbalance.penalty,
                       stabilize.splits, poisson.mtry, ci.group.size, max.depth, max.bins,
                       na.action, respect.unordered.factors, compute.oob.predictions,
                       num.threads, seed) {
  for (nm in c("honesty", "honesty.prune.leaves", "stabilize.splits", "compute.oob.predictions")) {
    v <- get(nm)
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("frf: '", nm, "' must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.numeric(honesty.fraction) || length(honesty.fraction) != 1L ||
      !is.finite(honesty.fraction) || honesty.fraction <= 0 || honesty.fraction >= 1)
    stop("frf: 'honesty.fraction' must be a number in (0, 1)", call. = FALSE)
  check_grf_opts(alpha, imbalance.penalty, poisson.mtry)
  G <- check_count(ci.group.size, "ci.group.size", min = 1)
  T0 <- check_count(num.trees, "num.trees", min = 1)
  if (!is.numeric(sample.fraction) || length(sample.fraction) != 1L ||
      !is.finite(sample.fraction) || sample.fraction <= 0 || sample.fraction > 1)
    stop("frf: 'sample.fraction' must be a number in (0, 1]", call. = FALSE)
  if (G > 1L && sample.fraction > 0.5)
    stop("frf: 'sample.fraction' must be at most 0.5 when ci.group.size > 1", call. = FALSE)
  min.node.size <- check_count(min.node.size, "min.node.size", min = 0)
  max_depth_engine <- if (is.null(max.depth)) 0L else
    max(0L, check_count(max.depth, "max.depth", min = -.Machine$integer.max))
  if (!is.null(max.bins)) max.bins <- check_count(max.bins, "max.bins", min = 2)
  if (!identical(na.action, "na.learn") && !identical(na.action, "na.omit") &&
      !identical(na.action, "na.fail"))
    stop("frf: 'na.action' must be \"na.learn\", \"na.omit\" or \"na.fail\"", call. = FALSE)
  check_ruf(respect.unordered.factors)
  px <- prep_x(X, respect.unordered.factors)
  xm <- px$x
  p <- ncol(xm)
  if (p < 1L) stop("frf: at least 1 predictor is required", call. = FALSE)
  n0 <- nrow(xm)
  keep <- NULL
  omitted <- NULL
  if (anyNA(xm)) {
    miss <- rowSums(is.na(xm)) > 0
    if (na.action == "na.fail")
      stop("frf: missing values in X (na.action = \"na.fail\")", call. = FALSE)
    if (na.action == "na.omit") {
      omitted <- which(miss)
      if (length(omitted) == n0)
        stop("frf: every row has a missing value (na.action = \"na.omit\")", call. = FALSE)
      row_names <- if (is.data.frame(X)) attr(X, "row.names") else rownames(X)
      if (!is.null(row_names) && !is.numeric(row_names))
        names(omitted) <- row_names[omitted]
      else names(omitted) <- as.character(omitted)
      class(omitted) <- "omit"
      keep <- !miss
      xm <- xm[keep, , drop = FALSE]
      X <- if (is.null(dim(X))) X[keep] else X[keep, , drop = FALSE]
    }
  }
  check_inf(xm)
  n <- nrow(xm)
  if (n < 2L) stop("frf: at least 2 observations are required", call. = FALSE)
  if (is.null(mtry)) mtry <- min(ceiling(sqrt(p) + 20), p)
  mtry <- check_count(mtry, "mtry", min = 0)
  mtry <- as.integer(min(max(mtry, 1L), p))
  list(X = X, xm = xm, px = px, p = p, n0 = n0, n = n, keep = keep, omitted = omitted,
       G = G, T0 = T0, T = as.integer(G * ceiling(T0 / G)), mtry = mtry,
       min.node.size = min.node.size, max_depth_engine = max_depth_engine,
       max.bins = max.bins, bins = bins_engine(max.bins),
       threads = resolve_threads(num.threads), seed = resolve_seed(seed))
}

## Row subset (na.omit) of a vector or matrix with n0 rows; anything else is unchanged.
grfx_keep <- function(v, keep, n0) {
  if (is.null(keep) || is.null(v)) return(v)
  if (is.null(dim(v))) return(if (length(v) == n0) v[keep] else v)
  if (nrow(v) == n0) v[keep, , drop = FALSE] else v
}

## Weights, clusters and the rows (or clusters) per tree (SPEC 16.1 / 16.2).
grfx_units <- function(s, sample.weights, clusters, equalize.cluster.weights, sample.fraction) {
  sw <- check_weights(sample.weights, s$n)
  pc <- prep_clusters(clusters, s$n, equalize.cluster.weights, sw)
  n_s <- grf_ns(if (is.null(pc)) s$n else pc$C, sample.fraction, s$G)
  if (n_s < 1)
    stop("frf: 'sample.fraction' is too small: no ", if (is.null(pc)) "row" else "cluster",
         " would be sampled", call. = FALSE)
  list(sw = sw, pc = pc, spc = as.integer(if (is.null(pc)) 0L else pc$spc),
       units = if (is.null(pc)) s$n else pc$C, n_s = n_s)
}

## Y as an n x M numeric matrix (grf's validate_observations with allow.matrix).
grfx_ymat <- function(Y, n, name = "Y") {
  if (is.data.frame(Y)) Y <- as.matrix(Y)
  if (is.null(dim(Y))) {
    if (!(is.numeric(Y) || is.logical(Y)))
      stop("frf: '", name, "' must be numeric", call. = FALSE)
    Y <- matrix(as.double(Y), ncol = 1L)
  } else {
    if (!(is.numeric(Y) || is.logical(Y)) || length(dim(Y)) != 2L)
      stop("frf: '", name, "' must be a numeric vector or matrix", call. = FALSE)
    cn <- colnames(Y)
    Y <- matrix(as.double(Y), nrow(Y), ncol(Y), dimnames = list(NULL, cn))
  }
  if (nrow(Y) != n) stop("frf: '", name, "' must have one value (row) per row of X", call. = FALSE)
  if (ncol(Y) < 1L) stop("frf: '", name, "' has no columns", call. = FALSE)
  if (!all(is.finite(Y)))
    stop("frf: '", name, "' has missing or infinite values", call. = FALSE)
  Y
}

grfx_x <- function(object) prep_x(object$X.orig, object$respect.unordered.factors)$x

## SPEC 16.2: the clusters of a fit (0-based, C, spc) or NULL, for OOB regeneration
grfx_pc <- function(object) {
  if (is.null(object$clusters)) return(NULL)
  prep_clusters(object$clusters, object$num.samples, isTRUE(object$equalize.cluster.weights),
                NULL)
}

## Engine prediction for a fit (OOB when newdata is NULL).
grfx_predict <- function(object, mode, K, M, newdata, estimate.variance, num.threads) {
  num.threads <- resolve_threads(num.threads)
  if (is.null(newdata)) {
    xm <- grfx_x(object)
    oob <- TRUE
  } else {
    xm <- prep_newdata(object, newdata)
    oob <- FALSE
  }
  G <- object$ci.group.size
  pc <- if (oob) grfx_pc(object)
  n_s <- grf_ns(if (is.null(pc)) object$num.samples else pc$C, object$sample.fraction, G)
  frf_cpp_grf_predict(xm, object$forest, as.integer(mode), as.integer(K), as.integer(M),
                      as.integer(object$num.trees), as.integer(G), oob, object$seed,
                      as.integer(n_s), estimate.variance, as.integer(num.threads), anyNA(xm),
                      pc$cl, as.integer(if (is.null(pc)) 0L else pc$spc), NULL, NULL,
                      if (oob) vec_oob_words(object, num.threads))  # SPEC 19.12
}

## The fields every fit shares (SPEC 14.9 / 23).
grfx_fields <- function(s, u, sample.fraction, honesty, honesty.fraction,
                        honesty.prune.leaves, alpha, imbalance.penalty, stabilize.splits,
                        poisson.mtry, max.depth, sample.weights, clusters,
                        equalize.cluster.weights, respect.unordered.factors) {
  list(num.trees = s$T, ci.group.size = s$G, mtry = s$mtry, min.node.size = s$min.node.size,
       sample.fraction = sample.fraction, honesty = honesty,
       honesty.fraction = as.double(honesty.fraction),
       honesty.prune.leaves = honesty.prune.leaves, alpha = as.double(alpha),
       imbalance.penalty = as.double(imbalance.penalty), stabilize.splits = stabilize.splits,
       poisson.mtry = poisson.mtry,
       max.depth = if (is.null(max.depth)) NULL else as.integer(max.depth),
       max.bins = s$max.bins, seed = s$seed,
       independent.variable.names = colnames(s$xm), col_types = s$px$col_types,
       xlevels = s$px$xlevels, na.action = s$omitted,
       respect.unordered.factors = respect.unordered.factors, num.samples = s$n,
       num.threads = s$threads, sample.weights = sample.weights, clusters = clusters,
       equalize.cluster.weights = equalize.cluster.weights)
}
