#' Many forests on the same predictors, one per label vector
#'
#' Fits one classification or probability forest for each of several label vectors on
#' the same predictors and returns the out-of-bag class probabilities of each. The work
#' that depends on the predictors only is done once, the fits run side by side on
#' threads (each fit on one thread), and no forest is stored. This is the fast way to
#' refit a forest on permuted or resampled labels.
#'
#' Fit `b` is the forest [frf()] grows from the same arguments:
#' `frf_many(x, y, seeds, ...)[, , b]` is identical to
#' `frf(x = x, y = y[[b]], seed = seeds[b], probability = TRUE, ...)$probabilities`,
#' for every `num.threads`.
#'
#' @param x Predictors, as in [frf()]: a numeric matrix, or a data frame whose columns
#' are numeric, logical, factor, ordered factor or character. Missing values are
#' handled as `na.action` says.
#' @param y The label vectors, without missing values: a data frame or list of factors
#' that all have the same levels (character and logical vectors are converted with
#' `factor()`), a single factor, or a matrix with one column per fit, whose classes are
#' the sorted distinct values of the whole matrix.
#' @param seeds One whole number per fit, the `seed` of that fit. With `NULL` they are
#' drawn from R's random number generator, one after the other, as `frf()` draws its
#' own seed.
#' @param num.trees,mtry,min.node.size,max.depth,replace,max.bins,num.random.splits As
#' in [frf()], with the same defaults.
#' @param min.bucket,sample.fraction As in [frf()], a single value each (the
#' class-wise forms are not supported).
#' @param splitrule `NULL` or `"gini"` (the default rule), or `"extratrees"`.
#' @param probability `TRUE` (default) for probability forests, whose out-of-bag
#' probabilities average the class proportions of the leaves; `FALSE` for
#' classification forests, whose out-of-bag probabilities are vote fractions.
#' @param na.action `"na.learn"` (default), `"na.omit"` or `"na.fail"`, as in [frf()],
#' applied to the missing values of `x`. With `"na.omit"` the result has a row for each
#' kept row of `x` and the dropped rows are in its `"na.action"` attribute.
#' @param respect.unordered.factors `"partition"` (default) or `"ignore"`. `"order"`
#' orders the levels by the labels, so it differs between fits and is not supported.
#' @param num.threads Number of threads; `NULL` (default) uses
#' `getOption("roadrunner.nthreads")` when that is set and every core otherwise. The
#' result does not depend on it.
#'
#' @return An array of out-of-bag class probabilities with one row per observation, one
#' column per class (in level order) and one slice per label vector. A row that was
#' never out of bag in a fit is `NA` in that slice.
#'
#' @seealso [frf()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200 * 4), 200, dimnames = list(NULL, paste0("x", 1:4)))
#' labels <- factor(ifelse(x[, 1] + rnorm(200) > 0, "a", "b"))
#' # the data and three permutations of the labels
#' y <- data.frame(labels, sample(labels), sample(labels), sample(labels))
#' p <- frf_many(x, y, seeds = 1:4, num.trees = 50, num.threads = 2)
#' dim(p)
#' one <- frf(x = x, y = y[[2]], seed = 2, num.trees = 50, probability = TRUE,
#'            num.threads = 1)
#' identical(unname(p[, , 2]), unname(one$probabilities))
#' @export
frf_many <- function(x, y, seeds = NULL, num.trees = 500, mtry = NULL,
                     min.node.size = NULL, min.bucket = 1, max.depth = NULL,
                     replace = TRUE, sample.fraction = NULL, max.bins = NULL,
                     splitrule = NULL, num.random.splits = 1, probability = TRUE,
                     na.action = "na.learn", respect.unordered.factors = "partition",
                     num.threads = NULL) {
  if (!is.null(max.bins)) max.bins <- check_count(max.bins, "max.bins", min = 2)
  if (!identical(na.action, "na.learn") && !identical(na.action, "na.omit") &&
      !identical(na.action, "na.fail"))
    stop("frf: 'na.action' must be \"na.learn\", \"na.omit\" or \"na.fail\"", call. = FALSE)
  ruf <- resolve_ruf(respect.unordered.factors)
  if (ruf == "order")
    stop("frf_many: respect.unordered.factors = \"order\" depends on the labels and is ",
         "not supported; use \"partition\" or \"ignore\"", call. = FALSE)
  if (!is.logical(probability) || length(probability) != 1L || is.na(probability))
    stop("frf: 'probability' must be TRUE or FALSE", call. = FALSE)

  ## ---- data: x once, the labels as one matrix of class codes ----
  lab <- many_labels(y)
  px <- prep_x(x, ruf)
  xm <- px$x
  p <- ncol(xm)
  if (p < 1L) stop("frf: at least 1 predictor is required", call. = FALSE)
  if (nrow(lab$codes) != nrow(xm))
    stop("frf: x and y have different numbers of observations", call. = FALSE)
  omitted <- NULL
  if (!all(is.finite(xm))) {
    if (anyNA(xm) && any(miss <- rowSums(is.na(xm)) > 0)) {
      if (na.action == "na.fail")
        stop("frf: missing values in x or y (na.action = \"na.fail\")", call. = FALSE)
      if (na.action == "na.omit") {
        omitted <- which(miss)
        if (length(omitted) == length(miss))
          stop("frf: every row has a missing value (na.action = \"na.omit\")", call. = FALSE)
        row_names <- if (is.data.frame(x)) attr(x, "row.names") else rownames(x)
        names(omitted) <- if (!is.null(row_names) && !is.numeric(row_names))
          row_names[omitted] else as.character(omitted)
        class(omitted) <- "omit"
        xm <- xm[!miss, , drop = FALSE]
        lab$codes <- lab$codes[!miss, , drop = FALSE]
      }
    }
    check_inf(xm)
  }
  n <- nrow(xm)
  if (n < 2L) stop("frf: at least 2 observations are required", call. = FALSE)
  K <- length(lab$levels)
  B <- ncol(lab$codes)

  ## ---- parameters, resolved as frf() resolves them ----
  et <- check_splitrule(splitrule, num.random.splits, TRUE)
  if (!is.null(et$code))
    stop("frf_many: 'splitrule' must be NULL, \"gini\" or \"extratrees\"", call. = FALSE)
  num.trees <- check_count(num.trees, "num.trees", min = 1)
  if (is.null(mtry)) mtry <- max(floor(sqrt(p)), 2)
  mtry <- check_count(mtry, "mtry", min = 0)
  mtry <- as.integer(min(max(mtry, 1L), p))
  mns_null <- is.null(min.node.size)
  if (mns_null) min.node.size <- 1L
  pr <- check_probability(probability, TRUE, min.node.size, K, mns_null)
  if (length(min.bucket) != 1L)
    stop("frf_many: a class-wise 'min.bucket' is not supported", call. = FALSE)
  min.bucket <- check_count(min.bucket, "min.bucket", min = 1)
  max_depth_engine <- if (is.null(max.depth)) 0L else
    max(0L, check_count(max.depth, "max.depth", min = -.Machine$integer.max))
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace))
    stop("frf: 'replace' must be TRUE or FALSE", call. = FALSE)
  if (is.null(sample.fraction)) sample.fraction <- if (replace) 1 else 0.632
  if (length(sample.fraction) > 1L)
    stop("frf_many: a class-wise 'sample.fraction' is not supported", call. = FALSE)
  if (!is.numeric(sample.fraction) || length(sample.fraction) != 1L ||
      !is.finite(sample.fraction) || sample.fraction <= 0)
    stop("frf: 'sample.fraction' must be a positive number", call. = FALSE)
  if (!replace && sample.fraction > 1)
    stop("frf: 'sample.fraction' must be at most 1 when replace = FALSE", call. = FALSE)
  n_sample <- max(1, round(sample.fraction * n))
  if (!replace) n_sample <- min(n_sample, n)
  if (n_sample > .Machine$integer.max)
    stop("frf: 'sample.fraction' is too large", call. = FALSE)
  if (is.null(num.threads)) {
    opt <- suppressWarnings(as.integer(getOption("roadrunner.nthreads", 0L)))
    if (length(opt) == 1L && !is.na(opt) && opt > 0L) num.threads <- opt
  }
  num.threads <- resolve_threads(num.threads)
  if (is.null(seeds)) {
    seeds <- vapply(seq_len(B), function(b) resolve_seed(NULL), 0)
  } else {
    if (!is.numeric(seeds) || length(seeds) != B || !all(is.finite(seeds)) ||
        any(seeds != round(seeds)) || any(abs(seeds) > 2^53))
      stop("frf_many: 'seeds' must be NULL or one whole number per label vector (", B, ")",
           call. = FALSE)
    seeds <- as.double(seeds)
  }
  split_path <- getOption("frf.split.path")
  if (is.null(split_path)) {
    split_path <- 0L
  } else {
    split_path <- as.integer(split_path)
    if (length(split_path) != 1L || is.na(split_path) || split_path < 0L || split_path > 2L)
      split_path <- 0L
  }

  res <- forest_many_cpp(xm, lab$codes, as.integer(K), mtry,
                         if (is.null(pr$mnc)) as.double(pr$min.node.size) else 0, pr$mnc,
                         as.double(min.bucket), as.integer(max_depth_engine), replace,
                         as.integer(n_sample), as.integer(num.trees), seeds, split_path,
                         bins_engine(max.bins), as.integer(num.threads), px$fac_k,
                         et$et, as.integer(et$r), pr$probability)
  dimnames(res) <- list(NULL, lab$levels, lab$names)
  if (!is.null(omitted)) attr(res, "na.action") <- omitted
  res
}

## The label vectors of frf_many() as an n x B integer matrix of 0-based class codes, with
## the common levels and the names of the fits.
many_labels <- function(y) {
  if (is.factor(y)) y <- list(y)
  if (is.matrix(y)) {
    if (!is.atomic(y) || ncol(y) < 1L)
      stop("frf_many: a matrix 'y' needs at least one column of labels", call. = FALSE)
    if (anyNA(y)) stop("frf_many: missing values in y are not supported", call. = FALSE)
    lev <- levels(factor(as.vector(y)))
    codes <- matrix(match(as.character(y), lev) - 1L, nrow(y), ncol(y))
    nms <- colnames(y)
  } else if (is.list(y)) {
    if (!length(y)) stop("frf_many: 'y' holds no label vector", call. = FALSE)
    nms <- names(y)
    y <- lapply(unname(as.list(y)), function(v) {
      if (is.character(v) || is.logical(v)) v <- factor(v)
      if (!is.factor(v))
        stop("frf_many: each label vector must be a factor, character or logical vector",
             call. = FALSE)
      v
    })
    lev <- levels(y[[1L]])
    n <- length(y[[1L]])
    for (v in y) {
      if (!identical(levels(v), lev))
        stop("frf_many: the label vectors must all have the same levels", call. = FALSE)
      if (length(v) != n)
        stop("frf_many: the label vectors must all have the same length", call. = FALSE)
    }
    codes <- matrix(unlist(lapply(y, as.integer), use.names = FALSE) - 1L, n, length(y))
    if (anyNA(codes)) stop("frf_many: missing values in y are not supported", call. = FALSE)
  } else {
    stop("frf_many: 'y' must be a factor, a data frame or list of factors, or a matrix ",
         "with one column per fit", call. = FALSE)
  }
  if (length(lev) < 2L) stop("frf: a classification y needs at least 2 levels", call. = FALSE)
  list(codes = codes, levels = lev, names = nms)
}
