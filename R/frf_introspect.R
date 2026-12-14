## Random forests: ported from the frf package's R/introspect.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 19: forest weights, leaf ids, tree introspection, merge (grf 2.6.1 and ranger
## 0.18.0, read from their source).

## ---- shared helpers ----

## SPEC 19.11: "grf" = the other grf-type fits (SPEC 23, 25), sampled with grf's
## subsampling; an ll_regression_frf fit without the ll split is an frf() regression fit
## (SPEC 25.4)
grf_classes <- c("multi_regression_frf", "quantile_frf", "survival_frf")
fit_kind <- function(object) {
  if (inherits(object, "frf")) "frf" else
    if (inherits(object, grf_classes)) "grf" else if (inherits(object, "ll_regression_frf"))
      (if (isTRUE(object$enable.ll.split)) "grf" else "frf") else NA
}

## grf_ok: the SPEC 19.11 classes are accepted (get_forest_weights only)
check_fit <- function(object, what = "object", grf_ok = FALSE) {
  k <- fit_kind(object)
  ## SPEC 19.11: quantile_frf fits take every SPEC 19 tool
  if (is.na(k) || (k == "grf" && !grf_ok &&
                   !inherits(object, c("quantile_frf", "survival_frf"))))  # SPEC 26.9
    stop("frf: '", what, "' must be an frf fit", call. = FALSE)
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE)", call. = FALSE)
  invisible(object)
}

as_seed <- function(s) if (is.character(s)) s else as.double(s)

## SPEC 19.3: the sampling options regeneration needs (a list for the C++ side)
sample_spec <- function(object) {
  n <- as.integer(object$num.samples)
  G <- sampling_G(object)
  pc <- if (is.null(object$clusters)) NULL else
    prep_clusters(object$clusters, n, isTRUE(object$equalize.cluster.weights), NULL)
  grf <- fit_kind(object) %in% "grf" || !is.null(pc) || G > 1L
  sf <- object$sample.fraction
  if (grf) {
    ns <- grf_ns(if (is.null(pc)) n else pc$C, sf, G)
    replace <- FALSE
  } else {
    replace <- isTRUE(object$replace)
    ns <- max(1, round(sf * n))
    if (!replace) ns <- min(ns, n)
  }
  hf <- if (is.null(object$honesty.fraction)) 0.5 else object$honesty.fraction
  ## SPEC 22.3: case weights (not all equal), holdout, manual in-bag counts
  cw <- object$case.weights
  if (!is.null(cw) && length(unique(cw)) == 1L) cw <- NULL
  if (!is.null(cw)) {
    ho <- isTRUE(object$holdout)
    ns <- max(1, round((if (ho) sf * mean(cw > 0) else sf) * n))
    if (!replace) ns <- min(ns, n)
  }
  ## SPEC 31.1: class-wise draw sizes
  cns <- if (!is.null(object$sample.class)) as.integer(round(sf * n))
  if (!is.null(cns)) ns <- sum(cns)
  list(n = n, grf = grf, replace = replace, n_sample = as.integer(ns),
       honesty = isTRUE(object$honesty), honesty_fraction = as.double(hf), G = G,
       clusters = pc$cl, spc = as.integer(if (is.null(pc)) 0L else pc$spc),
       case_weights = if (!is.null(cw)) as.double(cw), holdout = isTRUE(object$holdout),
       inbag = object$inbag.manual, sample_class = object$sample.class, class_ns = cns)
}

## SPEC 19.3 / 19.8: the CI group size the trees were drawn with (it stays when deforest
## breaks a group and ci.group.size, the variance's group size, becomes 1)
sampling_G <- function(object) {
  G <- object$forest$sample_G
  if (is.null(G)) G <- object$ci.group.size
  if (is.null(G)) 1L else as.integer(G)
}

## SPEC 19.3: per-tree origins (source seed, index in the source fit)
tree_origins <- function(object) {
  f <- object$forest
  if (!is.null(f$tree_index))
    return(list(seeds = lapply(f$origin_seeds, as_seed), tree_origin = f$tree_origin,
                tree_index = f$tree_index))
  n_tree <- object$num.trees
  list(seeds = list(as_seed(object$seed)), tree_origin = integer(n_tree),
       tree_index = seq_len(n_tree) - 1L)
}

## the training predictors as the fit read them (NULL if not stored)
train_x <- function(object, required = TRUE) {
  if (is.null(object$X.orig)) {
    if (required)
      stop("frf: the training data are not stored; refit with keep.data = TRUE",
           call. = FALSE)
    return(NULL)
  }
  if (fit_kind(object) %in% "grf") grfx_x(object) else
    prep_newdata(object, object$X.orig)
}

## the per-node components of a forest, and their values per node
node_fields <- c("left", "var", "value", "split_code", "flags", "leaf_weight", "qvalue",
                 "node_size", "node_stat", "node_pred", "chf_len")  # SPEC 22.7, 24.1, 26.5
known_fields <- c("tree_offsets", node_fields, "leaf_stats", "leaf_prob", "node_prob", "bits",
                  "bit_offsets", "chf_time", "chf_haz", "chf_offsets",
                  "origin_seeds", "tree_origin", "tree_index", "sample_G")

check_known_fields <- function(f) {
  unk <- setdiff(names(f), known_fields)
  if (length(unk))
    stop("frf: unknown forest component(s) ", paste(unk, collapse = ", "),
         "; this function does not support them yet", call. = FALSE)
}

## trees `keep` (1-based, in that order) of a fit's forest, with their origins
forest_subset <- function(object, keep) {
  f <- object$forest
  check_known_fields(f)
  org <- tree_origins(object)
  off <- f$tree_offsets
  len <- off[keep + 1L] - off[keep]
  idx <- sequence(len, from = off[keep] + 1L)
  out <- list(tree_offsets = c(0L, cumsum(len)))
  for (nm in node_fields) if (!is.null(f[[nm]])) out[[nm]] <- f[[nm]][idx]
  if (!is.null(f$leaf_stats)) {
    LW <- length(f$leaf_stats) %/% length(f$left)  # SPEC 19.11: any leaf-statistics width
    out$leaf_stats <- f$leaf_stats[rep((idx - 1L) * LW, each = LW) + seq_len(LW)]
  }
  for (nm in c("leaf_prob", "node_prob")) if (!is.null(f[[nm]])) {
    ## SPEC 19.11: K per node (SPEC 20.2's leaf_prob, SPEC 22.7's node_prob)
    K <- length(f[[nm]]) %/% length(f$left)
    out[[nm]] <- f[[nm]][rep((idx - 1L) * K, each = K) + seq_len(K)]
  }
  if (length(f$bits)) {
    bo <- f$bit_offsets
    bl <- bo[keep + 1L] - bo[keep]
    out$bits <- f$bits[sequence(bl, from = bo[keep] + 1L)]
    out$bit_offsets <- c(0L, cumsum(bl))
  } else {
    out$bits <- integer(0)
    out$bit_offsets <- integer(length(keep) + 1L)
  }
  if (!is.null(f$chf_offsets)) {  # SPEC 26.5: the jumps, per tree like the bitsets
    co <- f$chf_offsets
    cl <- co[keep + 1L] - co[keep]
    ci <- sequence(cl, from = co[keep] + 1L)
    out$chf_time <- f$chf_time[ci]
    out$chf_haz <- f$chf_haz[ci]
    out$chf_offsets <- c(0L, cumsum(cl))
  }
  out$origin_seeds <- org$seeds
  out$tree_origin <- org$tree_origin[keep]
  out$tree_index <- org$tree_index[keep]
  out$sample_G <- sampling_G(object)
  out[intersect(c(known_fields), names(out))]
}

## a fit restricted to trees `keep` (shared by deforest and predict's num.trees)
keep_trees <- function(object, keep) {
  n_tree <- object$num.trees
  object$forest <- forest_subset(object, keep)
  object$num.trees <- length(keep)
  if (!is.null(object$inbag.counts))
    object$inbag.counts <- object$inbag.counts[, keep, drop = FALSE]
  G <- if (is.null(object$ci.group.size)) 1L else object$ci.group.size
  if (G > 1L) {
    ## SPEC 19.8: groups stay only if each is wholly kept or wholly removed
    grp <- (keep - 1L) %/% G
    cnt <- tabulate(grp + 1L, nbins = n_tree %/% G)
    if (!all(cnt %in% c(0L, G)) || is.unsorted(keep)) object$ci.group.size <- 1L
  }
  object
}

na_like <- function(v) {
  if (is.null(v)) return(NULL)
  v[] <- NA
  v
}

## ---- SPEC 19.1 / 19.2: leaf ids, predict.all, num.trees ----

predict_19 <- function(object, data, has_data, type, num.threads, estimate.variance,
                       predict.all, num.trees) {
  if (!is.logical(predict.all) || length(predict.all) != 1L || is.na(predict.all))
    stop("frf: 'predict.all' must be TRUE or FALSE", call. = FALSE)
  n_tree <- object$num.trees
  k <- check_count(num.trees, "num.trees", min = 1)
  if (k > n_tree) stop("frf: 'num.trees' must be at most the forest's ", n_tree, " trees", call. = FALSE)
  if (!has_data)
    stop("frf: predict.all, type = \"terminalNodes\" and num.trees need 'data'", call. = FALSE)
  if (is.null(object$forest))
    stop("frf: the forest was not stored (write.forest = FALSE); only predict() without ",
         "'data' (the out-of-bag values) works", call. = FALSE)
  if (k < n_tree) {
    G <- if (is.null(object$ci.group.size)) 1L else object$ci.group.size
    if (isTRUE(estimate.variance) && k %% G != 0L)
      stop("frf: with estimate.variance = TRUE, 'num.trees' must be a multiple of ",
           "ci.group.size", call. = FALSE)
    object <- keep_trees(object, seq_len(k))
  }
  if (type != "terminalNodes" && !predict.all)
    return(predict.frf(object, data, type = type, num.threads = num.threads,
                       estimate.variance = estimate.variance))
  num.threads <- resolve_threads(num.threads)
  x <- prep_newdata(object, data)
  n <- nrow(x)
  leaves <- frf_cpp_leaves(x, object$forest, as.integer(k), as.integer(num.threads), anyNA(x))
  out <- list(predictions = NULL, num.trees = k,
              num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
              treetype = object$treetype,
              num.samples = n, type = type)
  if (type == "terminalNodes") {
    out$predictions <- leaves
  } else {
    g <- leaves + rep(object$forest$tree_offsets[seq_len(k)], each = n) + 1L
    lp <- object$forest$leaf_prob
    if (!is.null(lp)) {
      ## SPEC 19.11: per-tree leaf proportions, n x K x k (ranger's layout)
      lev <- object$levels
      K <- length(lev)
      a <- array(NA_real_, c(n, K, k), dimnames = list(NULL, lev, NULL))
      for (cc in seq_len(K)) {
        v <- lp[(g - 1L) * K + cc]
        v[is.nan(v)] <- NA_real_
        a[, cc, ] <- v
      }
      out$predictions <- a
      return(structure(out, class = "frf.prediction"))
    }
    if (type == "prob")
      stop("frf: predict.all = TRUE with type = \"prob\" needs a probability forest",
           call. = FALSE)
    ## SPEC 19.2: per-tree leaf values (1-based class index for classification)
    v <- object$forest$value[g]
    v[is.nan(v)] <- NA_real_
    if (identical(object$treetype, "Classification")) v <- v + 1
    dim(v) <- c(n, k)
    out$predictions <- v
  }
  structure(out, class = "frf.prediction")
}

#' @rdname treeInfo
#' @export
getTerminalNodeIDs <- function(rf, dat) {
  check_fit(rf, "rf")
  x <- prep_newdata(rf, dat)
  frf_cpp_leaves(x, rf$forest, as.integer(rf$num.trees), as.integer(resolve_threads(NULL)),
                 anyNA(x))
}

## ---- SPEC 19.4: forest weights ----

#' Forest weights
#'
#' The forest's kernel weights (grf's `get_forest_weights`): for each test row, the
#' weight of each training row, from the training rows that share its leaves.
#'
#' @param forest An `"frf"` fit grown with `keep.data = TRUE`, or a
#' `"multi_regression_frf"` or `"ll_regression_frf"` fit.
#' @param newdata Test rows (as `predict`'s `data`). `NULL`: the training rows, out of
#' bag (each row uses only the trees that did not draw it).
#' @param num.threads Number of threads. `NULL` takes `getOption("roadrunner.nthreads")`
#'   when that is set and every core otherwise.
#'
#' @details For test row i, a tree whose leaf for i holds estimation rows L (the in-bag
#' rows, or with honesty the estimation half) gives row j in L the weight \eqn{w_j /
#' \sum_{L} w}, with \eqn{w_j} its in-bag count. The weights are averaged over those
#' trees (out of bag: the trees where i is out of bag); a row with no such tree has no
#' weights. Each row sums to one. For an unweighted regression forest `W %*% y` is the
#' prediction (or the out-of-bag prediction). Sample weights do not enter the weights,
#' as in grf. The trees' samples are regenerated from the seed. The result is the same
#' for any number of threads.
#'
#' @return A sparse `Matrix::dgCMatrix`, test rows x training rows (the rows trained
#' on). Needs the \pkg{Matrix} package.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [get_tree()], [merge_forests()], [predict.frf()]
#'
#' @examples
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   f <- frf(mpg ~ ., data = mtcars, num.trees = 50, keep.data = TRUE, num.threads = 1,
#'            seed = 1)
#'   W <- get_forest_weights(f, mtcars[1:3, ])
#'   as.vector(W %*% mtcars$mpg)
#'   predict(f, mtcars[1:3, ])$predictions
#' }
#' @export
get_forest_weights <- function(forest, newdata = NULL, num.threads = NULL) {
  if (inherits(forest, "grf")) return(grf_forward("get_forest_weights"))  # SPEC 32.13
  object <- forest
  check_fit(object, "forest", grf_ok = TRUE)
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("frf: get_forest_weights() needs the Matrix package", call. = FALSE)
  num.threads <- resolve_threads(num.threads)
  xt <- train_x(object)
  if (is.null(newdata)) {
    xq <- xt
    oob <- TRUE
  } else {
    xq <- prep_newdata(object, newdata)
    oob <- FALSE
  }
  if (!w4_regen_ok(object))  # SPEC 29.1
    stop("frf: get_forest_weights is not available for a forest grown with ",
         "importance = \"impurity_corrected\"", call. = FALSE)
  r <- frf_cpp_forest_weights(xq, xt, object$forest, as.integer(object$num.trees),
                              sample_spec(object), tree_origins(object), oob,
                              as.integer(num.threads), anyNA(xq), anyNA(xt))
  Matrix::sparseMatrix(i = r$i, p = r$p, x = r$x, dims = c(nrow(xq), nrow(xt)),
                       index1 = FALSE, repr = "C")
}

## ---- SPEC 19.5: get_tree, get_leaf_node, print ----

## tree t's local vectors
tree_nodes <- function(f, index) {
  o <- f$tree_offsets[index]
  nn <- f$tree_offsets[index + 1L] - o
  i <- o + seq_len(nn)
  list(left = f$left[i], var = f$var[i], value = f$value[i], flags = f$flags[i],
       bits = if (length(f$bits)) f$bits[f$bit_offsets[index] + seq_len(f$bit_offsets[index + 1L] -
                                                                         f$bit_offsets[index])]
              else integer(0),
       n = nn, node_size = f$node_size[i], node_stat = f$node_stat[i])  # SPEC 22.7
}

## levels (1-based indices) of a factor node that go left (SPEC 11.6 bitset)
factor_left_idx <- function(bits, word_off, k) {
  w <- bits[word_off + seq_len((k + 31L) %/% 32L)]
  b <- as.logical(unlist(lapply(w, intToBits)))
  which(b[seq_len(k)])
}

## canonical ids in breadth-first order (grf's get_tree numbering)
bfs_order <- function(left) {
  lvl <- 0L
  out <- integer(0)
  while (length(lvl)) {
    out <- c(out, lvl)
    int <- lvl[left[lvl + 1L] != 0L]
    lvl <- as.vector(rbind(left[int + 1L], left[int + 1L] + 1L))
  }
  out
}

## SPEC 19.3: tree `index`'s estimation rows per leaf (canonical id -> 1-based rows)
tree_leaf_samples <- function(object, index, xt, spec, org) {
  s <- frf_cpp_tree_sample(spec, org$seeds[[org$tree_origin[index] + 1L]],
                           as.integer(org$tree_index[index]))
  est <- s$est + 1L
  sub <- forest_subset(object, index)
  lv <- frf_cpp_leaves(xt[est, , drop = FALSE], sub, 1L, 1L, anyNA(xt))
  rows <- rep(est, s$weight[est])
  leaf <- rep(as.vector(lv), s$weight[est])
  list(by_leaf = split(rows, leaf), drawn = which(s$weight > 0L))
}

## per-node prediction (leaf value; NA at internal nodes and empty leaves)
node_prediction <- function(object, tn) {
  leaf <- tn$left == 0L
  ## SPEC 19.12: vector leaves have no scalar value
  if (inherits(object, "multi_regression_frf"))
    return(rep(NA_real_, length(leaf)))
  ## the stored leaf value: class index or mean
  v <- tn$value
  v[!leaf | is.nan(v)] <- NA_real_
  v
}

#' Retrieve one tree, and the leaf of new rows in it
#'
#' grf's tree introspection: `get_tree` returns one tree as a list of nodes in
#' breadth-first order, and `get_leaf_node` finds the leaf of each row of new data in
#' such a tree.
#'
#' @param forest An `"frf"`, `"quantile_frf"`, `"multi_regression_frf"` or
#' `"ll_regression_frf"` fit.
#' @param index The tree's number, 1 to `num.trees`.
#' @param tree,x A tree from `get_tree`.
#' @param newdata Rows to send down the tree (as `predict`'s `data`).
#' @param node.id `TRUE`: each row's leaf (its position in `tree$nodes`); `FALSE`: the
#' rows grouped by leaf.
#' @param ... Ignored.
#'
#' @return `get_tree`: an object of class `"frf_tree"` with `num_samples` and
#' `drawn_samples` (the tree's in-bag rows), `columns` (predictor names),
#' `has.missing.values`, `index`, `node.id` (each entry's 0-based node id in the forest,
#' as in [treeInfo()]) and `nodes`. The root is node 1 and the children of the k-th
#' split node are 2k and 2k + 1. A split node has `split_variable`, `split_value`,
#' `send_missing_left`, `left_child`, `right_child`, and at a factor split
#' `split_value = NA` and `levels_left` (the levels sent left). A leaf has `value` (its
#' prediction; `NA` if empty), `samples` (its estimation rows, a row repeated by its
#' in-bag count; needs the training data: `keep.data = TRUE`) and `leaf_stats` (grf's
#' leaf average of Y; `NaN` for an empty leaf). Multi-output fits have vector leaves:
#' their `value` is `NA` and they have no `leaf_stats`.
#'
#' `get_leaf_node`: an integer vector of leaf numbers, or a list of row indices per
#' leaf.
#'
#' @seealso [export_graphviz()], [treeInfo()], [get_forest_weights()],
#' [split_frequencies()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 5, keep.data = TRUE, num.threads = 1, seed = 1)
#' tr <- get_tree(f, 1)
#' tr
#' get_leaf_node(tr, mtcars[1:5, ])
#' @export
get_tree <- function(forest, index) {
  if (inherits(forest, "grf")) return(grf_forward("get_tree"))  # SPEC 32.13
  object <- forest
  check_fit(object, "forest", grf_ok = TRUE)  # SPEC 19.12
  n_tree <- object$num.trees
  if (!is.numeric(index) || length(index) != 1L || is.na(index) || index != round(index) ||
      index < 1 || index > n_tree)
    stop(paste("The provided index,", index, "is not valid."), call. = FALSE)
  index <- as.integer(index)
  tn <- tree_nodes(object$forest, index)
  ord <- bfs_order(tn$left)
  pos <- integer(tn$n)
  pos[ord + 1L] <- seq_along(ord)
  vars <- object$independent.variable.names
  pred <- node_prediction(object, tn)
  cls <- identical(object$treetype, "Classification")
  xt <- train_x(object, required = FALSE)
  spec <- sample_spec(object)
  org <- tree_origins(object)
  ls <- if (!is.null(xt) && w4_regen_ok(object)) tree_leaf_samples(object, index, xt, spec, org)
  drawn <- if (is.null(ls)) {
    s <- frf_cpp_tree_sample(spec, org$seeds[[org$tree_origin[index] + 1L]],
                             as.integer(org$tree_index[index]))
    which(s$weight > 0L)
  } else ls$drawn
  nodes <- vector("list", length(ord))
  for (q in seq_along(ord)) {
    k <- ord[q] + 1L
    if (tn$left[k] == 0L) {
      samples <- if (!is.null(ls)) {
        s <- ls$by_leaf[[as.character(k - 1L)]]
        if (is.null(s)) integer(0) else s
      }
      node <- list(is_leaf = TRUE, samples = samples)
      node$leaf_stats <- frf_leaf_stats(object, samples)
      node$value <- if (cls && !is.na(pred[k])) object$levels[pred[k] + 1L] else pred[k]
    } else {
      fac <- bitwAnd(tn$flags[k], 2L) != 0L
      j <- tn$var[k] + 1L
      node <- list(is_leaf = FALSE, split_variable = j,
                   split_value = if (fac) NA_real_ else tn$value[k],
                   send_missing_left = bitwAnd(tn$flags[k], 1L) == 0L,
                   left_child = pos[tn$left[k] + 1L], right_child = pos[tn$left[k] + 2L])
      if (fac) {
        lev <- object$xlevels[[vars[j]]]
        node$levels_left <- lev[factor_left_idx(tn$bits, as.integer(tn$value[k]), length(lev))]
      }
    }
    nodes[[q]] <- node
  }
  tree <- list(num_samples = length(drawn), drawn_samples = drawn, nodes = nodes,
               columns = vars,
               has.missing.values = if (is.null(xt)) NA else anyNA(xt),
               index = index, node.id = ord,
               prep = list(independent.variable.names = vars, col_types = object$col_types,
                           xlevels = object$xlevels))
  class(tree) <- "frf_tree"
  tree
}

## grf's leaf_stats (rounded to 2 digits): regression avg_Y
frf_leaf_stats <- function(object, samples) {
  ## SPEC 19.5: an empty leaf (integer(0)) gets grf's means of no rows (NaN)
  if (is.null(samples) || is.null(object$Y.orig)) return(NULL)
  if (fit_kind(object) == "grf" && !inherits(object, "quantile_frf")) return(NULL)
  if (identical(object$treetype, "Regression"))
    return(c(avg_Y = round(mean(object$Y.orig[samples]), 2)))
  NULL
}

#' @rdname get_tree
#' @export
get_leaf_node <- function(tree, newdata, node.id = TRUE) {
  if (inherits(tree, "grf_tree")) return(grf_forward("get_leaf_node"))  # SPEC 32.13
  if (!inherits(tree, "frf_tree"))
    stop("frf: get_leaf_node needs a tree from get_tree()", call. = FALSE)
  x <- prep_newdata(tree$prep, newdata)
  n <- nrow(x)
  nd <- tree$nodes
  is_leaf <- vapply(nd, `[[`, logical(1), "is_leaf")
  g <- function(f, d) vapply(nd, function(z) if (is.null(z[[f]])) d else z[[f]], d)
  sv <- g("split_variable", 0L); sval <- g("split_value", NA_real_)
  sml <- g("send_missing_left", NA); lc <- g("left_child", 0L); rc <- g("right_child", 0L)
  fac <- which(!is_leaf & vapply(nd, function(z) !is.null(z$levels_left), logical(1)))
  fac_set <- list()
  for (q in fac) {
    lev <- tree$prep$xlevels[[tree$columns[sv[q]]]]
    ## prep_newdata's factor codes are 0-based level indices
    fac_set[[as.character(q)]] <- match(nd[[q]]$levels_left, lev) - 1L
  }
  node <- rep(1L, n)
  repeat {
    act <- which(!is_leaf[node])
    if (!length(act)) break
    cur <- node[act]
    v <- x[cbind(act, sv[cur])]
    miss <- is.na(v)
    left <- ifelse(miss, sml[cur], v <= sval[cur])
    isf <- cur %in% fac
    if (any(isf))
      for (q in unique(cur[isf])) {
        h <- which(cur == q & !miss)
        left[h] <- v[h] %in% fac_set[[as.character(q)]]
      }
    node[act] <- ifelse(left, lc[cur], rc[cur])
  }
  if (isTRUE(node.id)) node else split(seq_len(n), node)
}

#' @rdname get_tree
#' @method print frf_tree
#' @export
print.frf_tree <- function(x, ...) {
  cat("frf tree object", "\n")
  cat("Number of training samples:", x$num_samples, "\n")
  cat("Variable splits:", "\n")
  nodes <- x$nodes
  stack <- list(c(1L, 0L))
  while (length(stack)) {
    top <- stack[[1L]]
    stack <- stack[-1L]
    node <- nodes[[top[1]]]
    out <- paste0(paste(rep("  ", top[2]), collapse = ""), "(", top[1], ")")
    if (node$is_leaf) {
      txt <- ""
      if (!is.null(node$leaf_stats))
        txt <- paste(names(node$leaf_stats), unname(node$leaf_stats), sep = ": ", collapse = " ")
      else if (!is.null(node$value))
        txt <- paste("value:", if (is.numeric(node$value)) signif(node$value) else node$value)
      ns <- if (is.null(node$samples)) "NA" else length(node$samples)
      out <- paste(out, "* num_samples:", ns, "", txt)
    } else {
      nm <- x$columns[node$split_variable]
      if (!is.null(node$levels_left))
        out <- paste(out, "split_variable:", nm, " split_levels_left:",
                     paste(node$levels_left, collapse = ", "))
      else
        out <- paste(out, "split_variable:", nm, " split_value:", signif(node$split_value))
      stack <- c(list(c(node$left_child, top[2] + 1L), c(node$right_child, top[2] + 1L)), stack)
    }
    cat(out, "\n")
  }
  invisible(x)
}

## ---- SPEC 19.6: split frequencies and variable importance ----

#' Split frequencies and split-count variable importance
#'
#' grf's split-count summaries of a forest: `split_frequencies` counts the splits on
#' each predictor at each depth, and `variable_importance` turns these counts into grf's
#' depth-weighted importance measure.
#'
#' @param forest An `"frf"` fit.
#' @param max.depth The depths counted (the root has depth 1 here).
#' @param decay.exponent Depth d gets weight \eqn{d^{-decay.exponent}}.
#'
#' @return `split_frequencies`: a `max.depth` x p matrix; entry \[d, j\] counts the
#' splits on predictor j at depth d over all trees. `variable_importance`: a p x 1
#' matrix, grf's weighted average over depths of each predictor's share of the splits.
#' Both are named by predictor (grf's are unnamed).
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [importance()], [get_tree()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 50, num.threads = 1, seed = 1)
#' split_frequencies(f, 2)
#' variable_importance(f)
#' @export
split_frequencies <- function(forest, max.depth = 4) {
  if (inherits(forest, "grf")) return(grf_forward("split_frequencies"))  # SPEC 32.13
  object <- forest
  check_fit(object, "forest", grf_ok = TRUE)  # SPEC 19.11: the tree structure only
  D <- check_count(max.depth, "max.depth", min = 1)
  f <- object$forest
  p <- length(object$independent.variable.names)
  n_tree <- object$num.trees
  res <- matrix(0, D, p, dimnames = list(NULL, object$independent.variable.names))
  base <- f$tree_offsets[seq_len(n_tree)]
  g <- base  # global 0-based node ids of the current depth, with their tree bases
  for (d in seq_len(D)) {
    if (!length(g)) break
    int <- f$left[g + 1L] != 0L
    g <- g[int]
    base <- base[int]
    res[d, ] <- tabulate(f$var[g + 1L] + 1L, nbins = p)
    ch <- base + f$left[g + 1L]
    g <- as.vector(rbind(ch, ch + 1L))
    base <- rep(base, each = 2L)
  }
  res
}

#' @rdname split_frequencies
#' @export
variable_importance <- function(forest, decay.exponent = 2, max.depth = 4) {
  if (inherits(forest, "grf")) return(grf_forward("variable_importance"))  # SPEC 32.13
  if (!is.numeric(decay.exponent) || length(decay.exponent) != 1L || !is.finite(decay.exponent))
    stop("frf: 'decay.exponent' must be a number", call. = FALSE)
  sf <- split_frequencies(forest, max.depth)
  sf <- sf / pmax(1L, rowSums(sf))
  w <- seq_len(nrow(sf))^-decay.exponent
  vi <- t(sf) %*% w / sum(w)
  dimnames(vi) <- list(colnames(sf), NULL)
  vi
}

## ---- SPEC 19.7: treeInfo ----

#' Tree information in ranger's format
#'
#' ranger's `treeInfo`: one tree as a data frame; and `getTerminalNodeIDs`, each row's
#' leaf in each tree.
#'
#' @param object,rf An `"frf"` fit.
#' @param tree The tree's number.
#' @param dat New data (as `predict`'s `data`).
#'
#' @return `treeInfo`: a data frame with one row per node and ranger's columns `nodeID`,
#' `leftChild`, `rightChild` (0-based, `NA` at leaves), `splitvarID` (0-based),
#' `splitvarName`, `splitval`, `terminal` and `prediction` (the leaf's class or mean;
#' `NA` at split nodes and empty leaves; for a probability forest, as ranger, one column
#' `pred.<level>` per class with the leaf's class proportions instead), and frf's
#' `naLeft` (whether a missing value goes left). A rule `x <= splitval` sends a row left.
#' At a factor split `splitval` lists, as ranger, the 1-based indices of the training
#' levels sent right, comma separated; the column is then character.
#'
#' `getTerminalNodeIDs`: `predict(rf, dat, type = "terminalNodes")$predictions`.
#'
#' @seealso [get_tree()], [export_graphviz()], [predict.frf()]
#'
#' @examples
#' f <- frf(Species ~ ., data = iris, num.trees = 5, num.threads = 1, seed = 1)
#' treeInfo(f, 1)
#' getTerminalNodeIDs(f, iris[1:3, ])
#' @export
treeInfo <- function(object, tree = 1) {
  check_fit(object)
  n_tree <- object$num.trees
  if (!is.numeric(tree) || length(tree) != 1L || is.na(tree) || tree != round(tree) || tree < 1)
    stop("frf: 'tree' must be a tree number", call. = FALSE)
  if (tree > n_tree)
    stop("frf: requesting tree ", tree, ", but the forest has only ", n_tree, " trees", call. = FALSE)
  tn <- tree_nodes(object$forest, as.integer(tree))
  term <- tn$left == 0L
  vars <- object$independent.variable.names
  lc <- tn$left
  lc[term] <- NA_integer_
  res <- data.frame(nodeID = seq_len(tn$n) - 1L, leftChild = lc, rightChild = lc + 1L,
                    splitvarID = ifelse(term, NA_integer_, tn$var),
                    splitvarName = ifelse(term, NA_character_, vars[tn$var + 1L]),
                    splitval = ifelse(term, NA_real_, tn$value), terminal = term,
                    stringsAsFactors = FALSE)
  fac <- which(!term & bitwAnd(tn$flags, 2L) != 0L)
  if (length(fac)) {
    ## ranger's partition form: the 1-based training levels going right
    sv <- as.character(res$splitval)
    for (k in fac) {
      nl <- length(object$xlevels[[vars[tn$var[k] + 1L]]])
      lft <- factor_left_idx(tn$bits, as.integer(tn$value[k]), nl)
      sv[k] <- paste(setdiff(seq_len(nl), lft), collapse = ",")
    }
    res$splitval <- sv
  }
  pred <- node_prediction(object, tn)
  if (!is.null(object$forest$leaf_prob)) {
    ## SPEC 19.11: a probability forest's leaf proportions as pred.<level> (ranger)
    lev <- object$levels
    K <- length(lev)
    g <- object$forest$tree_offsets[tree] + seq_len(tn$n) - 1L
    P <- matrix(object$forest$leaf_prob[rep(g * K, each = K) + seq_len(K)], ncol = K,
                byrow = TRUE)
    P[!term | is.nan(P)] <- NA_real_
    colnames(P) <- paste0("pred.", lev)
    res <- data.frame(res, P)
  } else if (identical(object$treetype, "Survival")) {
    ## SPEC 26.8: no prediction column (ranger)
  } else if (identical(object$treetype, "Classification")) {
    res$prediction <- factor(object$levels[pred + 1L], levels = object$levels)
  } else {
    res$prediction <- pred
  }
  ## hooks: SPEC 20's per-leaf class proportions become pred.<level> columns, SPEC 22's
  ## node.stats become numSamples and splitStat (ranger's columns)
  res$naLeft <- ifelse(term, NA, bitwAnd(tn$flags, 1L) == 0L)
  if (!is.null(tn$node_size)) {  # SPEC 22.7
    res$numSamples <- tn$node_size
    res$splitStat <- ifelse(term, NA_real_, tn$node_stat)
  }
  res
}

## ---- SPEC 19.8: deforest ----

#' Remove trees from a forest
#'
#' ranger's `deforest`: returns the fit with some of its trees removed. Methods exist
#' for every forest type of the package.
#'
#' @param object,x An `"frf"`, `"quantile_frf"`, `"survival_frf"`,
#' `"multi_regression_frf"` or `"ll_regression_frf"` fit.
#' @param which.trees The numbers of the trees to remove (`NULL`: none). At least one
#' tree must remain.
#' @param warn Warn that the out-of-bag components are no longer available.
#' @param ... Ignored.
#'
#' @return The fit with the remaining trees, of class `c("deforest.frf", ...)`. As in
#' ranger, the out-of-bag predictions, errors and variable importance are `NA`. CI
#' groups (`ci.group.size`) survive only if each is wholly kept or wholly removed;
#' otherwise `ci.group.size` becomes 1. A multi-output regression fit's `predict()`
#' without new data recomputes the out-of-bag estimates over the remaining trees (class
#' `"deforest.<class>"`).
#'
#' @seealso [merge_forests()], [predict.frf()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 20, num.threads = 1, seed = 1)
#' d <- deforest(f, 11:20, warn = FALSE)
#' identical(predict(d, mtcars)$predictions, predict(f, mtcars, num.trees = 10)$predictions)
#' @export
deforest <- function(object, which.trees = NULL, ...) UseMethod("deforest")

deforest_impl <- function(object, which.trees, warn, cls) {
  check_fit(object, grf_ok = TRUE)  # SPEC 19.12: the vector-path classes have methods
  n_tree <- object$num.trees
  if (!is.null(which.trees)) {
    if (!is.numeric(which.trees) || anyNA(which.trees) || any(which.trees != round(which.trees)) ||
        any(which.trees < 1) || any(which.trees > n_tree))
      stop("frf: 'which.trees' must be tree numbers in 1..", n_tree, call. = FALSE)
  }
  keep <- setdiff(seq_len(n_tree), which.trees)
  if (!length(keep)) stop("frf: deforest() must keep at least one tree", call. = FALSE)
  if (isTRUE(warn))
    warning("Many of the components of a typical forest object are not available after ",
            "deforestation and are instead replaced with `NA` (e.g., out-of-bag (OOB) ",
            "predictions, variable importance scores (if requested), and OOB-based error ",
            "metrics).", call. = FALSE)
  object <- keep_trees(object, keep)
  for (nm in c("predictions", "probabilities", "variance.estimates", "debiased.error",
               "excess.error", "variable.importance", "importance.sd", "chf", "survival"))  # SPEC 26.8
    if (!is.null(object[[nm]])) object[[nm]] <- na_like(object[[nm]])
  if (!is.null(object$prediction.error)) object$prediction.error <- NA_real_
  if (!is.null(object$importance.mode) && !identical(object$importance.mode, "none"))
    object$importance.mode <- NA
  class(object) <- c(cls, setdiff(class(object), cls))
  object
}

#' @rdname deforest
#' @method deforest frf
#' @export
deforest.frf <- function(object, which.trees = NULL, warn = TRUE, ...)
  deforest_impl(object, which.trees, warn, "deforest.frf")

#' @rdname deforest
#' @method deforest quantile_frf
#' @export
deforest.quantile_frf <- function(object, which.trees = NULL, warn = TRUE, ...)
  deforest_impl(object, which.trees, warn, "deforest.quantile_frf")

#' @rdname deforest
#' @method deforest survival_frf
#' @export
deforest.survival_frf <- function(object, which.trees = NULL, warn = TRUE, ...)
  deforest_impl(object, which.trees, warn, "deforest.survival_frf")

#' @rdname deforest
#' @method print deforest.frf
#' @export
print.deforest.frf <- function(x, ...) {
  cat("frf random forest (deforested)\n\n")
  cat("Note that many of the components of a typical forest object are not available",
      "after deforestation and are instead replaced with `NA`.\n\n")
  NextMethod()
}

#' @rdname deforest
#' @method print deforest.quantile_frf
#' @export
print.deforest.quantile_frf <- print.deforest.frf

#' @rdname deforest
#' @method print deforest.survival_frf
#' @export
print.deforest.survival_frf <- print.deforest.frf

## ---- SPEC 19.9: merge_forests ----

#' Merge forests
#'
#' grf's `merge_forests`: one forest from the trees of several forests grown on the same
#' data.
#'
#' @param forest_list A list of fits of one class (`"frf"`, `"quantile_frf"`,
#' `"multi_regression_frf"` or `"ll_regression_frf"`), grown on the same data with the
#' same sampling options (`replace`, `sample.fraction`, honesty, `ci.group.size`,
#' clusters).
#' @param compute.oob.predictions Recompute the out-of-bag predictions and errors of the
#' merged forest (an `"frf"` fit needs `keep.data = TRUE`); with `FALSE` they are
#' `NULL`.
#'
#' @return The first fit with all the trees, in list order. The trees keep their own
#' seeds, so the out-of-bag values and [get_forest_weights()] use each tree's own
#' sample. Variable importance is `NA`.
#'
#' @references
#' Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random forests. *The
#' Annals of Statistics*, 47(2), 1148--1178. \doi{10.1214/18-AOS1709}
#'
#' @seealso [deforest()], [get_forest_weights()]
#'
#' @examples
#' f1 <- frf(mpg ~ ., data = mtcars, num.trees = 20, keep.data = TRUE, num.threads = 1, seed = 1)
#' f2 <- frf(mpg ~ ., data = mtcars, num.trees = 30, keep.data = TRUE, num.threads = 1, seed = 2)
#' m <- merge_forests(list(f1, f2))
#' m$num.trees
#' m$prediction.error
#' @export
merge_forests <- function(forest_list, compute.oob.predictions = TRUE) {
  if (is.list(forest_list) && length(forest_list) > 0L && inherits(forest_list[[1L]], "grf"))
    return(grf_forward("merge_forests"))  # SPEC 32.13
  if (!is.list(forest_list) || !length(forest_list) || is.na(fit_kind(forest_list[[1L]])))
    stop("frf: 'forest_list' must be a non-empty list of frf fits; use ",
         "list(forest1, forest2), not c(forest1, forest2)", call. = FALSE)
  if (!is.logical(compute.oob.predictions) || length(compute.oob.predictions) != 1L ||
      is.na(compute.oob.predictions))
    stop("frf: 'compute.oob.predictions' must be TRUE or FALSE", call. = FALSE)
  first <- forest_list[[1L]]
  kind <- fit_kind(first)
  for (o in forest_list) {
    if (!identical(fit_kind(o), kind) ||
        !identical(inherits(o, "ll_regression_frf"), inherits(first, "ll_regression_frf")) ||
        (kind == "grf" && !identical(vec_class(o), vec_class(first))))  # SPEC 19.12
      stop("frf: all forests in 'forest_list' must be of the same type", call. = FALSE)
    check_fit(o, "forest_list", grf_ok = TRUE)
  }
  same <- c("num.samples", "independent.variable.names", "col_types", "xlevels", "treetype",
            "levels", "replace", "sample.fraction", "honesty", "honesty.fraction",
            "ci.group.size", "clusters", "equalize.cluster.weights",
            "case.weights", "holdout", "node.stats",  # SPEC 22
            "sample.class",  # SPEC 31
            "unique.death.times", "failure.times", "fast.logrank")  # SPEC 26
  for (o in forest_list)
    if (!is.null(o$inbag.manual))
      stop("frf: merge_forests does not support forests grown with 'inbag'", call. = FALSE)
  for (o in forest_list[-1L]) {
    for (nm in same)
      if (!identical(o[[nm]], first[[nm]]))
        stop("frf: all forests in 'forest_list' must be trained on the same data with the ",
             "same sampling options (they differ in '", nm, "')", call. = FALSE)
    if (!identical(sampling_G(o), sampling_G(first)))
      stop("frf: all forests in 'forest_list' must be trained on the same data with the ",
           "same sampling options (they differ in the CI groups they were drawn with)",
           call. = FALSE)
    if (!identical(is.null(o$forest$leaf_weight), is.null(first$forest$leaf_weight)) ||
        !identical(is.null(o$forest$leaf_stats), is.null(first$forest$leaf_stats)) ||
        !identical(is.null(o$forest$qvalue), is.null(first$forest$qvalue)) ||  # SPEC 24.1
        !identical(is.null(o$forest$chf_len), is.null(first$forest$chf_len)) ||  # SPEC 26
        !identical(leaf_width(o), leaf_width(first)))  # SPEC 19.12
      stop("frf: all forests in 'forest_list' must be of the same kind", call. = FALSE)
  }
  ## concatenate the trees, with their origins (seeds deduplicated)
  parts <- lapply(forest_list, function(o) forest_subset(o, seq_len(o$num.trees)))
  seeds <- list()
  big <- list()
  for (pt in parts) {
    map <- vapply(pt$origin_seeds, function(s) {
      hit <- which(vapply(seeds, identical, logical(1), s))
      if (length(hit)) hit[1L] else {
        seeds[[length(seeds) + 1L]] <<- s
        length(seeds)
      }
    }, integer(1)) - 1L
    pt$tree_origin <- map[pt$tree_origin + 1L]
    big[[length(big) + 1L]] <- pt
  }
  nodes <- vapply(big, function(pt) length(pt$left), integer(1))
  words <- vapply(big, function(pt) length(pt$bits), integer(1))
  out <- list()
  out$tree_offsets <- c(0L, unlist(Map(function(pt, s) pt$tree_offsets[-1L] + s, big,
                                       c(0L, cumsum(nodes)[-length(nodes)]))))
  for (nm in c(node_fields, "leaf_stats", "leaf_prob", "node_prob", "bits"))
    if (!is.null(big[[1L]][[nm]])) out[[nm]] <- unlist(lapply(big, `[[`, nm))
  out$bits <- if (is.null(out$bits)) integer(0) else as.integer(out$bits)
  out$bit_offsets <- c(0L, unlist(Map(function(pt, s) pt$bit_offsets[-1L] + s, big,
                                      c(0L, cumsum(words)[-length(words)]))))
  if (!is.null(big[[1L]]$chf_offsets)) {  # SPEC 26.5
    jumps <- vapply(big, function(pt) length(pt$chf_time), integer(1))
    out$chf_time <- unlist(lapply(big, `[[`, "chf_time"))
    out$chf_haz <- unlist(lapply(big, `[[`, "chf_haz"))
    out$chf_offsets <- c(0L, unlist(Map(function(pt, s) pt$chf_offsets[-1L] + s, big,
                                        c(0L, cumsum(jumps)[-length(jumps)]))))
  }
  out$origin_seeds <- seeds
  out$tree_origin <- unlist(lapply(big, `[[`, "tree_origin"))
  out$tree_index <- unlist(lapply(big, `[[`, "tree_index"))
  out$sample_G <- big[[1L]]$sample_G
  res <- first
  class(res) <- if (inherits(first, "quantile_frf")) "quantile_frf" else
    if (inherits(first, "survival_frf")) "survival_frf" else
      if (kind == "grf" || inherits(first, "ll_regression_frf")) vec_class(first) else "frf"
  res$forest <- out[intersect(known_fields, names(out))]
  res$num.trees <- sum(vapply(forest_list, `[[`, integer(1), "num.trees"))
  ib <- lapply(forest_list, `[[`, "inbag.counts")
  res$inbag.counts <- if (all(!vapply(ib, is.null, logical(1)))) do.call(cbind, ib) else NULL
  for (nm in c("variable.importance", "importance.sd"))
    if (!is.null(res[[nm]])) res[[nm]] <- na_like(res[[nm]])
  if (!is.null(res$importance.mode) && !identical(res$importance.mode, "none"))
    res$importance.mode <- NA
  res$debug <- NULL
  oob <- c("predictions", "probabilities", "prediction.error", "variance.estimates",
           "debiased.error", "excess.error",  # SPEC 32.18
           if (identical(first$treetype, "Survival")) c("chf", "survival"))
  if (!compute.oob.predictions) {
    for (nm in oob) res[nm] <- list(NULL)
    return(res)
  }
  r <- oob_recompute(res, resolve_threads(NULL))
  for (nm in oob) res[nm] <- list(r[[nm]])
  res
}

## SPEC 19.9: the out-of-bag outputs of a (merged) forest, by the fit's rules, from the
## regenerated out-of-bag bits
oob_recompute <- function(object, num.threads) {
  n_tree <- as.integer(object$num.trees)
  th <- as.integer(num.threads)
  if (inherits(object, "survival_frf"))  # SPEC 26.9: grf's OOB curves, if it had them
    return(list(predictions = if (!is.null(object$predictions))
      survival_predict_internal(object, NULL, TRUE, object$prediction.type, num.threads)))
  if (identical(object$treetype, "Survival")) return(surv_oob_recompute(object, num.threads))
  if (inherits(object, "quantile_frf")) {  # SPEC 19.11: grf's OOB quantiles, if it had them
    return(list(predictions = if (!is.null(object$predictions))
      quantile_predict(object, NULL, object$quantiles.orig, num.threads)))
  }
  if (fit_kind(object) == "grf" || inherits(object, "ll_regression_frf"))
    return(vec_oob(object, num.threads))  # SPEC 19.12
  if (is.null(object$X.orig) || is.null(object$Y.orig))
    stop("frf: recomputing the out-of-bag predictions needs the training data; refit with ",
         "keep.data = TRUE, or use compute.oob.predictions = FALSE", call. = FALSE)
  xt <- train_x(object)
  y <- object$Y.orig
  w <- frf_cpp_oob_words(sample_spec(object), tree_origins(object), n_tree, th)
  out <- list()
  if (identical(object$treetype, "Classification")) {
    lev <- object$levels
    r <- frf_cpp_oob_frf(xt, object$forest, n_tree, TRUE, length(lev), as_seed(object$seed), w, th,
                         anyNA(xt))
    out$predictions <- structure(r$oob, levels = lev, class = "factor")
    out$probabilities <- r$prob
    dimnames(out$probabilities) <- list(NULL, lev)
    yc <- match(as.character(y), lev)
    ok <- !is.na(r$oob)
    out$prediction.error <- if (!any(ok)) NA_real_ else if (!is.null(object$forest$leaf_prob))
      mean((1 - r$prob[cbind(which(ok), yc[ok])])^2) else  # SPEC 20.2 (ranger's)
      mean(r$oob[ok] != yc[ok])
    return(out)
  }
  y <- as.double(y)
  G <- if (is.null(object$ci.group.size)) 1L else as.integer(object$ci.group.size)
  debiased <- !isTRUE(object$replace)
  if (!is.null(object$forest$leaf_weight) || G > 1L || debiased) {
    r <- frf_cpp_reg_predict_oob(xt, object$forest, n_tree, G, G > 1L, th, anyNA(xt), w,
                                 if (debiased) y else NULL)
    pr <- r$predictions
    if (G > 1L) out$variance.estimates <- r$variance
    if (debiased) {
      out$debiased.error <- r[["debiased.error"]]
      out$excess.error <- (r$predictions - y)^2 - out$debiased.error  # SPEC 32.18
    }
  } else {
    pr <- frf_cpp_oob_frf(xt, object$forest, n_tree, FALSE, 0L, as_seed(object$seed), w, th,
                          anyNA(xt))$oob
  }
  out$predictions <- pr
  ok <- !is.na(pr)
  sw <- object$sample.weights
  out$prediction.error <- if (!any(ok)) NA_real_ else if (is.null(sw))
    mean((pr[ok] - y[ok])^2) else sum(sw[ok] * (pr[ok] - y[ok])^2) / sum(sw[ok])
  out
}

## ---- SPEC 19.10: accessors ----

#' Variable importance and prediction accessors
#'
#' ranger's accessors: `importance` extracts the variable importance of a fit, and
#' `predictions` the predictions of a fit (out of bag) or of a prediction object.
#'
#' @param x An `"frf"` fit, or a prediction.
#' @param ... Ignored.
#'
#' @return `importance`: `x$variable.importance` (an error if the fit has none).
#' `predictions`: `x$predictions` (out of bag for a fit).
#'
#' @seealso [frf()], [importance_pvalues()], [predict.frf()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 20, importance = "impurity", num.threads = 1,
#'          seed = 1)
#' importance(f)
#' head(predictions(f))
#' @export
importance <- function(x, ...) UseMethod("importance")

#' @rdname importance
#' @export
importance.frf <- function(x, ...) {
  if (is.null(x$variable.importance) || length(x$variable.importance) < 1L)
    stop("frf: no variable importance found; fit with importance = \"impurity\" or ",
         "\"permutation\"", call. = FALSE)
  x$variable.importance
}

#' @rdname importance
#' @export
predictions <- function(x, ...) UseMethod("predictions")

#' @rdname importance
#' @export
predictions.frf <- function(x, ...) {
  if (is.null(x$predictions)) stop("frf: no predictions found", call. = FALSE)
  x$predictions
}

#' @rdname importance
#' @method predictions frf.prediction
#' @export
predictions.frf.prediction <- predictions.frf
