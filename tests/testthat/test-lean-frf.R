# frf(): the code against its Lean specification (dev/lean/core/RR/Frf/).
#
# The specification is deterministic given the random draws: the in-bag counts of every
# tree and the candidate predictors of every node. The tests take the draws from the fit
# (`inbag.counts`, the `.debug` record of the candidates) or fix them (`inbag =`,
# `mtry = p`), and require
#  1. the worked examples proved in RR/Frf/Golden.lean;
#  2. every stored tree to satisfy an R copy of the Lean relation `IsGrown` (stop rules,
#     local optimality of every split, leaf values), on random data;
#  3. the forest's predictions, weights, out-of-bag output and importance to equal R
#     copies of the Lean definitions;
#  4. the proved consequences (invariances, out-of-bag honesty, ranges) numerically.

source(test_path("data", "lean-frf-golden.R"), local = TRUE)

# ---- R copies of the Lean definitions (same names) ---------------------------------
# rows are index vectors; `c` is the vector of in-bag counts of one tree
lf_nb <- function(c, s) sum(c[s])
lf_wmean <- function(c, y, s) sum(c[s] * y[s]) / lf_nb(c, s)
lf_csum <- function(c, y, mu, s) sum(c[s] * (y[s] - mu))
lf_reg_crit <- function(c, y, L, R) {
  mu <- lf_wmean(c, y, c(L, R))
  lf_csum(c, y, mu, L)^2 / lf_nb(c, L) + lf_csum(c, y, mu, R)^2 / lf_nb(c, R)
}
lf_cnt <- function(c, y, s, K) vapply(seq_len(K), function(k) sum(c[s][y[s] == k]), 0)
lf_gini_crit <- function(K) function(c, y, L, R) {
  sq <- function(s) sum(lf_cnt(c, y, s, K)^2)
  sq(L) / lf_nb(c, L) + sq(R) / lf_nb(c, R) - sq(c(L, R)) / lf_nb(c, c(L, R))
}
lf_pure <- function(y, s) all(y[s] == y[s[1]])
lf_low <- function(X, s, j, v) s[X[s, j] <= v]
lf_high <- function(X, s, j, v) s[!(X[s, j] <= v)]
lf_admissible <- function(c, P, L, R)
  length(L) > 0 && length(R) > 0 && P$min.bucket <= lf_nb(c, L) && P$min.bucket <= lf_nb(c, R)
lf_stops <- function(c, y, P, d, s)
  lf_nb(c, s) <= P$min.node.size || (P$max.depth > 0 && P$max.depth <= d) || lf_pure(y, s)
# the criteria of every admissible split of the candidates at the values of the node
lf_cand_crits <- function(crit, X, c, y, P, cand, s) {
  out <- numeric(0)
  for (j in cand) for (v in unique(X[s, j])) {
    L <- lf_low(X, s, j, v); R <- lf_high(X, s, j, v)
    if (lf_admissible(c, P, L, R)) out <- c(out, crit(c, y, L, R))
  }
  out
}
# the tasks: criterion and leaf value
lf_reg_task <- list(crit = lf_reg_crit,
                    leaf_ok = function(c, y, s, v) isTRUE(all.equal(v, lf_wmean(c, y, s), tolerance = 1e-12)))
lf_cls_task <- function(K) list(crit = lf_gini_crit(K), leaf_ok = function(c, y, s, v) {
  n <- lf_cnt(c, y, s, K); n[v] == max(n) })
lf_prob_task <- function(K) list(crit = lf_gini_crit(K), leaf_ok = function(c, y, s, v)
  isTRUE(all.equal(v, lf_cnt(c, y, s, K) / lf_nb(c, s), tolerance = 1e-12)))

# IsGrown: TRUE, or a description of the first rule that fails. `cand(id)` gives the
# candidate predictors of the node with the engine's number `id`.
lf_is_grown <- function(task, X, c, y, P, cand, d, t, s, tol = 1e-9) {
  if (!is.null(t$leaf)) {
    if (!lf_stops(c, y, P, d, s) &&
        length(lf_cand_crits(task$crit, X, c, y, P, cand(t$id), s)) > 0)
      return(sprintf("node %d is a leaf but can be split", t$id))
    if (!task$leaf_ok(c, y, s, t$leaf)) return(sprintf("leaf %d has a wrong value", t$id))
    return(TRUE)
  }
  if (lf_stops(c, y, P, d, s)) return(sprintf("node %d is split but stops", t$id))
  if (!(t$var %in% cand(t$id))) return(sprintf("node %d: not a candidate", t$id))
  xs <- X[s, t$var]
  if (!any(xs <= t$value) || !any(xs > t$value)) return(sprintf("node %d: empty side", t$id))
  lo <- max(xs[xs <= t$value]); hi <- min(xs[xs > t$value])       # Adjacent
  if (!identical(t$value, lo + (hi - lo) / 2)) return(sprintf("node %d: not the midpoint", t$id))
  L <- lf_low(X, s, t$var, t$value); R <- lf_high(X, s, t$var, t$value)
  if (!lf_admissible(c, P, L, R)) return(sprintf("node %d: not admissible", t$id))
  best <- task$crit(c, y, L, R)
  all_c <- lf_cand_crits(task$crit, X, c, y, P, cand(t$id), s)
  if (any(all_c > best + tol * max(1, abs(best)))) return(sprintf("node %d: not the best", t$id))
  if (!is.null(t$stat) && !isTRUE(all.equal(t$stat, best, tolerance = 1e-9)))
    return(sprintf("node %d: stored criterion differs", t$id))
  l <- lf_is_grown(task, X, c, y, P, cand, d + 1, t$left, L, tol)
  if (!isTRUE(l)) return(l)
  lf_is_grown(task, X, c, y, P, cand, d + 1, t$right, R, tol)
}
lf_is_tree <- function(task, X, c, y, P, cand, t)
  lf_is_grown(task, X, c, y, P, cand, 0, t, which(c > 0))

lf_dec <- function(t, x) x[t$var] <= t$value
lf_route <- function(t, x) {
  p <- character(0)
  while (is.null(t$leaf)) if (lf_dec(t, x)) { p <- c(p, "L"); t <- t$left } else { p <- c(p, "R"); t <- t$right }
  paste(p, collapse = "")
}
lf_predict <- function(t, x) {
  while (is.null(t$leaf)) t <- if (lf_dec(t, x)) t$left else t$right
  t$leaf
}
lf_leaf_w <- function(c, t, X, x) {              # the vector over the training rows
  same <- vapply(seq_len(nrow(X)), function(i) lf_route(t, X[i, ]) == lf_route(t, x), NA)
  ifelse(same, c / sum(c[same & c > 0]), 0)
}
lf_forest_w <- function(C, Fo, X, x)
  Reduce(`+`, lapply(seq_along(Fo), function(t) lf_leaf_w(C[, t], Fo[[t]], X, x))) / length(Fo)
lf_forest_pred <- function(Fo, x) mean(vapply(Fo, lf_predict, 0, x = x))
lf_votes <- function(Fo, x, K) tabulate(vapply(Fo, lf_predict, 0, x = x), K)
lf_forest_prob <- function(Fo, x) Reduce(`+`, lapply(Fo, lf_predict, x = x)) / length(Fo)
lf_oob_trees <- function(C, i) which(C[i, ] == 0)
lf_oob_pred <- function(C, Fo, X, i) {
  o <- lf_oob_trees(C, i)
  if (length(o)) mean(vapply(Fo[o], lf_predict, 0, x = X[i, ])) else NA_real_
}
lf_oob_votes <- function(C, Fo, X, i, K) lf_votes(Fo[lf_oob_trees(C, i)], X[i, ], K)
lf_oob_prob <- function(C, Fo, X, i, K) {
  o <- lf_oob_trees(C, i)
  if (length(o)) lf_forest_prob(Fo[o], X[i, ]) else rep(NA_real_, K)
}
lf_imp_var <- function(crit, X, c, y, p, t, s) {  # the vector over the predictors
  if (!is.null(t$leaf)) return(numeric(p))
  L <- lf_low(X, s, t$var, t$value); R <- lf_high(X, s, t$var, t$value)
  out <- lf_imp_var(crit, X, c, y, p, t$left, L) + lf_imp_var(crit, X, c, y, p, t$right, R)
  out[t$var] <- out[t$var] + crit(c, y, L, R)
  out
}
lf_crit_list <- function(crit, X, c, y, t, s) {
  if (!is.null(t$leaf)) return(numeric(0))
  L <- lf_low(X, s, t$var, t$value); R <- lf_high(X, s, t$var, t$value)
  c(crit(c, y, L, R), lf_crit_list(crit, X, c, y, t$left, L), lf_crit_list(crit, X, c, y, t$right, R))
}
lf_leaf_sse <- function(X, c, y, t, s) {          # Tree.leafSum of nodeSSE
  if (!is.null(t$leaf)) return(sum(c[s] * (y[s] - lf_wmean(c, y, s))^2))
  lf_leaf_sse(X, c, y, t$left, lf_low(X, s, t$var, t$value)) +
    lf_leaf_sse(X, c, y, t$right, lf_high(X, s, t$var, t$value))
}

# ---- reading the stored forest -------------------------------------------------------
# tree `t` of a fit as a nested list: var (from 1), value, left, right; or leaf; `id` is
# the engine's node number (from 0), `stat` the stored criterion when the fit has it
lf_tree <- function(fit, t) {
  f <- fit$forest
  off <- f$tree_offsets[t]
  K <- length(fit$levels)
  rec <- function(k) {
    g <- off + k + 1L
    if (f$left[g] == 0L) {
      leaf <- if (!is.null(f$leaf_prob)) f$leaf_prob[(g - 1L) * K + seq_len(K)] else
        if (fit$treetype == "Classification") f$value[g] + 1 else f$value[g]
      return(list(leaf = leaf, id = k))
    }
    list(var = f$var[g] + 1L, value = f$value[g], id = k,
         stat = if (!is.null(f$node_stat)) f$node_stat[g],
         left = rec(f$left[g]), right = rec(f$left[g] + 1L))
  }
  rec(0L)
}
lf_forest <- function(fit) lapply(seq_len(fit$num.trees), function(t) lf_tree(fit, t))
lf_same_tree <- function(a, b, tol = 1e-12) {     # stored tree against a golden tree
  if (!is.null(b$leaf)) return(!is.null(a$leaf) && isTRUE(all.equal(a$leaf, b$leaf, tolerance = tol)))
  is.null(a$leaf) && a$var == b$var && identical(a$value, b$value) &&
    lf_same_tree(a$left, b$left, tol) && lf_same_tree(a$right, b$right, tol)
}
lf_all <- function(p) function(id) seq_len(p)
lf_debug_cand <- function(fit, t) function(id) fit$debug[[t]]$mtry_vars[[id + 1L]]
lf_fit <- function(X, y, C, P, ...) {
  colnames(X) <- paste0("x", seq_len(ncol(X)))
  frf(x = X, y = y, num.trees = length(C), mtry = ncol(X), min.node.size = P$min.node.size,
      min.bucket = P$min.bucket, max.depth = if (P$max.depth > 0) P$max.depth, inbag = C,
      keep.inbag = TRUE, keep.data = TRUE, node.stats = TRUE, num.threads = 1, ...)
}
lf_named <- function(X) { colnames(X) <- paste0("x", seq_len(ncol(X))); X }

# ---- 1. the worked examples ----------------------------------------------------------
test_that("frf() reproduces the regression examples proved in Lean", {
  for (nm in c("exR", "exF")) {
    g <- lean_frf_golden[[nm]]
    p <- ncol(g$X)
    for (seed in 1:3) {      # no tie anywhere: the seed cannot matter
      fit <- lf_fit(g$X, g$y, g$inbag, g$P, seed = seed, importance = "impurity")
      Fo <- lf_forest(fit)
      C <- do.call(cbind, g$inbag)
      expect_equal(unname(fit$inbag.counts), C, ignore_attr = TRUE)
      for (t in seq_along(Fo)) {
        expect_true(lf_same_tree(Fo[[t]], g$trees[[t]]), info = paste(nm, t))
        expect_true(lf_is_tree(lf_reg_task, g$X, C[, t], g$y, g$P, lf_all(p), Fo[[t]]))
        st <- treeInfo(fit, t)$splitStat
        expect_equal(sort(st[!is.na(st)]), sort(g$crits[[t]]), tolerance = 1e-12)
        expect_equal(lf_crit_list(lf_reg_crit, g$X, C[, t], g$y, Fo[[t]], which(C[, t] > 0)),
                     g$crits[[t]], tolerance = 1e-12)
      }
      Xn <- lf_named(g$Xnew)
      expect_equal(t(predict(fit, Xn, predict.all = TRUE)$predictions), g$tree_pred,
                   tolerance = 1e-12, ignore_attr = TRUE)
      expect_equal(predict(fit, Xn)$predictions, g$pred, tolerance = 1e-12)
      expect_equal(as.matrix(get_forest_weights(fit, Xn)), g$weights, tolerance = 1e-12,
                   ignore_attr = TRUE)
      expect_equal(unname(fit$variable.importance), g$importance, tolerance = 1e-12)
      if (!is.null(g$oob)) {
        expect_equal(fit$predictions, g$oob, tolerance = 1e-12)
        expect_equal(fit$prediction.error, g$oob_error, tolerance = 1e-12)
      } else {
        expect_true(all(is.na(fit$predictions)))    # every row is in the only bag
        expect_true(is.na(fit$prediction.error))
      }
    }
  }
})

test_that("frf() reproduces the classification and probability examples proved in Lean", {
  g <- lean_frf_golden$exC
  p <- ncol(g$X); K <- g$K
  y <- factor(g$y, levels = seq_len(K))
  C <- do.call(cbind, g$inbag)
  Xn <- lf_named(g$Xnew)
  for (seed in 1:3) {
    fit <- lf_fit(g$X, y, g$inbag, g$P, seed = seed, importance = "impurity")
    Fo <- lf_forest(fit)
    for (t in seq_along(Fo)) {
      expect_true(lf_same_tree(Fo[[t]], g$trees_cls[[t]]), info = paste("cls", t))
      expect_true(lf_is_tree(lf_cls_task(K), g$X, C[, t], g$y, g$P, lf_all(p), Fo[[t]]))
      expect_equal(lf_crit_list(lf_gini_crit(K), g$X, C[, t], g$y, Fo[[t]], which(C[, t] > 0)),
                   g$crits[[t]], tolerance = 1e-12)
    }
    pa <- predict(fit, Xn, predict.all = TRUE)$predictions
    expect_equal(t(apply(pa, 1, tabulate, nbins = K)), g$votes, ignore_attr = TRUE)
    expect_equal(as.integer(predict(fit, Xn)$predictions), g$class)
    oobr <- !is.na(g$oob_class)
    expect_equal(as.integer(fit$predictions), g$oob_class)
    expect_equal(unname(fit$probabilities[oobr, ]),
                 g$oob_votes[oobr, ] / rowSums(g$oob_votes[oobr, ]), tolerance = 1e-12)
    expect_true(all(is.na(fit$probabilities[!oobr, ])))
    expect_equal(fit$prediction.error, g$oob_error, tolerance = 1e-12)
    expect_equal(unname(fit$variable.importance), g$importance, tolerance = 1e-12)

    fp <- lf_fit(g$X, y, g$inbag, g$P, seed = seed, probability = TRUE)
    Fp <- lf_forest(fp)
    for (t in seq_along(Fp)) {
      expect_true(lf_same_tree(Fp[[t]], g$trees_prob[[t]]), info = paste("prob", t))
      expect_true(lf_is_tree(lf_prob_task(K), g$X, C[, t], g$y, g$P, lf_all(p), Fp[[t]]))
    }
    expect_equal(unname(predict(fp, Xn, type = "prob")$predictions), g$prob, tolerance = 1e-12,
                 ignore_attr = TRUE)
    expect_equal(as.integer(predict(fp, Xn)$predictions), g$prob_class)
    expect_equal(unname(fp$probabilities), g$oob_prob, tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(as.integer(fp$predictions), g$oob_prob_class)
    expect_equal(fp$prediction.error, g$oob_prob_error, tolerance = 1e-12)
  }
})

test_that("between tied splits frf() grows one of the trees Lean admits", {
  for (nm in c("exT", "exX")) {
    g <- lean_frf_golden[[nm]]
    seen <- integer(0)
    for (seed in 1:40) {
      fit <- lf_fit(g$X, g$y, g$inbag, g$P, seed = seed)
      t <- lf_tree(fit, 1)
      which_tree <- which(vapply(g$trees, function(b) lf_same_tree(t, b), NA))
      expect_length(which_tree, 1L)
      expect_equal(t$stat, g$crit)
      seen <- union(seen, which_tree)
    }
    expect_setequal(seen, 1:2)               # the choice between ties is random
  }
  # exX: the root split has criterion 0 and is made all the same; the tree then fits
  g <- lean_frf_golden$exX
  fit <- lf_fit(g$X, g$y, g$inbag, g$P, seed = 1)
  expect_equal(g$crit, 0)
  expect_equal(predict(fit, lf_named(g$X))$predictions, g$y)
})

# ---- 2. every stored tree satisfies IsGrown -----------------------------------------
lf_data <- function(n, p, seed) {
  set.seed(seed)
  X <- matrix(sample(1:6, n * p, replace = TRUE) / 2, n, p)   # many tied values
  X[, 1] <- round(rnorm(n), 2)
  lf_named(X)
}

test_that("regression trees satisfy the Lean relation IsGrown (random bags and candidates)", {
  cfg <- list(list(n = 40, p = 3, mtry = 3, mn = 5, mb = 1, md = 0, replace = TRUE),
              list(n = 40, p = 4, mtry = 2, mn = 1, mb = 1, md = 0, replace = TRUE),
              list(n = 30, p = 3, mtry = 1, mn = 3, mb = 3, md = 3, replace = TRUE),
              list(n = 30, p = 3, mtry = 2, mn = 5, mb = 2, md = 0, replace = FALSE))
  for (k in seq_along(cfg)) {
    g <- cfg[[k]]
    X <- lf_data(g$n, g$p, 100 + k)
    y <- round(X[, 1] + (X[, 2] > 1.5) + rnorm(g$n) / 2, 3)
    if (k == 3) y <- round(y)                 # pure nodes, tied criteria
    P <- list(min.node.size = g$mn, min.bucket = g$mb, max.depth = g$md)
    fit <- frf(x = X, y = y, num.trees = 4, mtry = g$mtry, min.node.size = g$mn,
               min.bucket = g$mb, max.depth = if (g$md > 0) g$md, replace = g$replace,
               keep.inbag = TRUE, node.stats = TRUE, seed = k, num.threads = 1, .debug = TRUE)
    C <- fit$inbag.counts
    expect_equal(colSums(C), rep(if (g$replace) g$n else round(0.632 * g$n), 4))
    for (t in 1:4) {
      tr <- lf_tree(fit, t)
      expect_true(lf_is_tree(lf_reg_task, X, C[, t], y, P, lf_debug_cand(fit, t), tr),
                  info = paste(k, t))
      expect_true(all(lengths(Filter(Negate(is.null), fit$debug[[t]]$mtry_vars)) == g$mtry))
    }
  }
})

test_that("classification and probability trees satisfy IsGrown", {
  for (k in 1:3) {
    n <- 36; p <- 3; K <- 3
    X <- lf_data(n, p, 200 + k)
    set.seed(300 + k)
    yi <- pmin(K, 1L + (X[, 1] > 0) + (X[, 2] > 1.5) + (runif(n) < 0.2))
    y <- factor(yi, levels = 1:K)
    P <- list(min.node.size = c(1, 3, 10)[k], min.bucket = 1, max.depth = c(0, 4, 0)[k])
    for (prob in c(FALSE, TRUE)) {
      fit <- frf(x = X, y = y, num.trees = 3, mtry = 2, min.node.size = P$min.node.size,
                 max.depth = if (P$max.depth > 0) P$max.depth, probability = prob,
                 keep.inbag = TRUE, node.stats = TRUE, seed = k, num.threads = 1, .debug = TRUE)
      C <- fit$inbag.counts
      task <- if (prob) lf_prob_task(K) else lf_cls_task(K)
      for (t in 1:3)
        expect_true(lf_is_tree(task, X, C[, t], yi, P, lf_debug_cand(fit, t), lf_tree(fit, t)),
                    info = paste(k, prob, t))
    }
  }
})

test_that("the defaults are the documented ones (min.node.size, mtry, bootstrap)", {
  X <- lf_data(30, 4, 1); y <- X[, 1] + rnorm(30)
  f <- frf(x = X, y = y, num.trees = 2, seed = 1, num.threads = 1, keep.inbag = TRUE, .debug = TRUE)
  expect_equal(c(f$min.node.size, f$mtry, f$min.bucket), c(5, 2, 1))
  P <- list(min.node.size = 5, min.bucket = 1, max.depth = 0)
  for (t in 1:2)
    expect_true(lf_is_tree(lf_reg_task, X, f$inbag.counts[, t], y, P, lf_debug_cand(f, t),
                           lf_tree(f, t)))
  yc <- factor(1 + (X[, 1] > 0))
  expect_equal(frf(x = X, y = yc, num.trees = 1, seed = 1, num.threads = 1)$min.node.size, 1)
  expect_equal(frf(x = X, y = yc, num.trees = 1, seed = 1, num.threads = 1,
                   probability = TRUE)$min.node.size, 10)
})

test_that("IsBest.all_thresholds: no threshold at all beats a stored split", {
  X <- lf_data(40, 3, 7); y <- round(X[, 1] * X[, 2] + rnorm(40), 2)
  P <- list(min.node.size = 5, min.bucket = 2, max.depth = 0)
  C <- list(tabulate(sample(40, 40, TRUE), 40))
  fit <- lf_fit(X, y, C, P, seed = 1)
  c1 <- C[[1]]
  set.seed(3)
  walk <- function(t, s) {
    if (!is.null(t$leaf)) return(invisible())
    best <- t$stat
    for (j in 1:3) for (v in c(runif(20, min(X[, j]) - 1, max(X[, j]) + 1), t$value)) {
      L <- lf_low(X, s, j, v); R <- lf_high(X, s, j, v)
      if (lf_admissible(c1, P, L, R))
        expect_lte(lf_reg_crit(c1, y, L, R), best * (1 + 1e-9))
    }
    walk(t$left, lf_low(X, s, t$var, t$value)); walk(t$right, lf_high(X, s, t$var, t$value))
  }
  walk(lf_tree(fit, 1), which(c1 > 0))
})

test_that("the criteria are the impurity decreases (regCrit_eq_decrease, giniCrit_eq_improve)", {
  set.seed(11)
  for (rep in 1:20) {
    n <- 12; c1 <- sample(0:3, n, TRUE); y <- round(rnorm(n), 2); yk <- sample(1:3, n, TRUE)
    s <- which(c1 > 0); cut <- sample(length(s) - 1, 1); L <- s[seq_len(cut)]; R <- s[-seq_len(cut)]
    sse <- function(u) sum(c1[u] * (y[u] - lf_wmean(c1, y, u))^2)
    expect_equal(lf_reg_crit(c1, y, L, R), sse(s) - sse(L) - sse(R))
    expect_equal(lf_reg_crit(c1, y, L, R),
                 lf_nb(c1, L) * lf_nb(c1, R) / lf_nb(c1, s) * (lf_wmean(c1, y, L) - lf_wmean(c1, y, R))^2)
    gin <- function(u) lf_nb(c1, u) * (1 - sum((lf_cnt(c1, yk, u, 3) / lf_nb(c1, u))^2))
    expect_equal(lf_gini_crit(3)(c1, yk, L, R), gin(s) - gin(L) - gin(R))
    expect_equal(lf_gini_crit(3)(c1, yk, L, R),              # giniCrit_eq_sum_regCrit
                 sum(vapply(1:3, function(k) lf_reg_crit(c1, as.numeric(yk == k), L, R), 0)))
    expect_equal(lf_reg_crit(c1, 3 * y - 2, L, R), 9 * lf_reg_crit(c1, y, L, R))   # regCrit_affine
  }
})

# ---- 3. aggregation ------------------------------------------------------------------
test_that("regression forests aggregate as the Lean definitions (weights, out of bag, error)", {
  n <- 40; X <- lf_data(n, 3, 21); y <- round(X[, 1] + X[, 3] + rnorm(n) / 3, 3)
  fit <- frf(x = X, y = y, num.trees = 6, mtry = 2, keep.inbag = TRUE, keep.data = TRUE,
             node.stats = TRUE, importance = "impurity", seed = 4, num.threads = 1)
  Fo <- lf_forest(fit); C <- fit$inbag.counts
  set.seed(5)
  Xn <- lf_named(rbind(X[1:5, ], matrix(runif(15, -2, 4), 5, 3)))
  pa <- predict(fit, Xn, predict.all = TRUE)$predictions
  expect_equal(pa, t(apply(Xn, 1, function(x) vapply(Fo, lf_predict, 0, x = x))), ignore_attr = TRUE)
  expect_equal(predict(fit, Xn)$predictions, apply(Xn, 1, lf_forest_pred, Fo = Fo))
  # forestPred_eq_weights, forestW_nonneg, sum_forestW
  W <- t(apply(Xn, 1, function(x) lf_forest_w(C, Fo, X, x)))
  expect_equal(as.matrix(get_forest_weights(fit, Xn)), W, ignore_attr = TRUE)
  expect_true(all(W >= 0))
  expect_equal(rowSums(W), rep(1, nrow(Xn)))
  expect_equal(as.vector(W %*% y), predict(fit, Xn)$predictions)
  expect_true(all(predict(fit, Xn)$predictions >= min(y) & predict(fit, Xn)$predictions <= max(y)))
  # out of bag
  oob <- vapply(1:n, function(i) lf_oob_pred(C, Fo, X, i), 0)
  expect_equal(fit$predictions, oob)
  ok <- !is.na(oob)
  expect_equal(fit$prediction.error, mean((oob[ok] - y[ok])^2))
  expect_equal(fit$r.squared, 1 - fit$prediction.error / var(y))
  # the out-of-bag weights (get_forest_weights without new data) give no weight to the row
  Wo <- as.matrix(get_forest_weights(fit))
  expect_equal(unname(diag(Wo)), rep(0, n))
  expect_equal(as.vector(Wo %*% y)[ok], oob[ok])
  # impurity importance: forestImp, non-negative, and the telescoping sum
  imp <- Reduce(`+`, lapply(1:6, function(t)
    lf_imp_var(lf_reg_crit, X, C[, t], y, 3, Fo[[t]], which(C[, t] > 0)))) / 6
  expect_equal(unname(fit$variable.importance), imp)
  expect_true(all(imp >= 0))
  for (t in 1:6) {
    s <- which(C[, t] > 0); c1 <- C[, t]
    expect_equal(sum(lf_crit_list(lf_reg_crit, X, c1, y, Fo[[t]], s)),
                 sum(c1[s] * (y[s] - lf_wmean(c1, y, s))^2) - lf_leaf_sse(X, c1, y, Fo[[t]], s))
  }
})

test_that("a row that is in every bag has no out-of-bag prediction", {
  n <- 12; X <- lf_data(n, 2, 31); y <- round(rnorm(n), 2)
  C <- list(c(2, rep(1, 10), 0), c(1, 0, rep(1, 9), 2), c(1, 2, 0, rep(1, 9)))
  P <- list(min.node.size = 2, min.bucket = 1, max.depth = 0)
  fit <- lf_fit(X, y, C, P, seed = 1)
  Cm <- do.call(cbind, C)
  oob <- vapply(1:n, function(i) lf_oob_pred(Cm, lf_forest(fit), X, i), 0)
  expect_equal(which(is.na(oob)), c(1L, 4:11))
  expect_equal(fit$predictions, oob)
  expect_equal(fit$prediction.error, mean((oob - y)[!is.na(oob)]^2))
  yk <- factor(1 + (y > 0), levels = 1:2)
  fc <- lf_fit(X, yk, C, P, seed = 1)
  expect_equal(is.na(fc$predictions), is.na(oob))
  expect_equal(is.na(fc$probabilities[, 1]), is.na(oob))
})

test_that("classification and probability forests aggregate as the Lean definitions", {
  n <- 45; K <- 3; X <- lf_data(n, 3, 41)
  set.seed(42)
  yi <- pmin(K, 1L + (X[, 1] > 0) + (X[, 2] > 1.5) + (runif(n) < 0.25))
  y <- factor(yi, levels = 1:K)
  Xn <- lf_named(rbind(X[1:6, ], matrix(runif(18, -2, 4), 6, 3)))
  fit <- frf(x = X, y = y, num.trees = 7, mtry = 2, keep.inbag = TRUE, seed = 2, num.threads = 1)
  Fo <- lf_forest(fit); C <- fit$inbag.counts
  V <- t(apply(Xn, 1, lf_votes, Fo = Fo, K = K))
  expect_equal(rowSums(V), rep(7, nrow(Xn)))                       # sum_votes
  cls <- as.integer(predict(fit, Xn)$predictions)
  expect_true(all(V[cbind(seq_len(nrow(Xn)), cls)] == apply(V, 1, max)))   # IsTop
  OV <- t(vapply(1:n, function(i) lf_oob_votes(C, Fo, X, i, K), numeric(K)))
  ok <- rowSums(OV) > 0
  expect_equal(unname(fit$probabilities[ok, ]), OV[ok, ] / rowSums(OV[ok, ]))
  expect_true(all(is.na(fit$predictions[!ok])))
  oc <- as.integer(fit$predictions)
  expect_true(all(OV[cbind(which(ok), oc[ok])] == apply(OV[ok, ], 1, max)))
  expect_equal(fit$prediction.error, mean(oc[ok] != yi[ok]))        # oobMis
  # leaf classes minimise the in-bag misclassified count (isTop_miscount): by IsGrown above

  fp <- frf(x = X, y = y, num.trees = 7, mtry = 2, min.node.size = 4, probability = TRUE,
            keep.inbag = TRUE, keep.data = TRUE, seed = 2, num.threads = 1)
  Fp <- lf_forest(fp); Cp <- fp$inbag.counts
  Pr <- t(apply(Xn, 1, lf_forest_prob, Fo = Fp))
  expect_equal(unname(predict(fp, Xn, type = "prob")$predictions), Pr, ignore_attr = TRUE)
  expect_true(all(Pr >= 0))                                         # forestProb_nonneg
  expect_equal(rowSums(Pr), rep(1, nrow(Xn)))                       # sum_forestProb
  W <- t(apply(Xn, 1, function(x) lf_forest_w(Cp, Fp, X, x)))       # forestProb_eq_weights
  expect_equal(as.matrix(get_forest_weights(fp, Xn)), W, ignore_attr = TRUE)
  expect_equal(W %*% outer(yi, 1:K, `==`), Pr, ignore_attr = TRUE)
  OP <- t(vapply(1:n, function(i) lf_oob_prob(Cp, Fp, X, i, K), numeric(K)))
  expect_equal(unname(fp$probabilities), OP, ignore_attr = TRUE)
  okp <- !is.na(OP[, 1])
  expect_equal(fp$prediction.error, mean((1 - OP[cbind(which(okp), yi[okp])])^2))   # oobProbErr
  pc <- as.integer(fp$predictions)
  expect_true(all(OP[cbind(which(okp), pc[okp])] == apply(OP[okp, ], 1, max)))
})

# ---- 4. the proved consequences ------------------------------------------------------
lf_bags <- function(n, T, seed) {
  set.seed(seed)
  lapply(seq_len(T), function(t) tabulate(sample(n, n, TRUE), n))
}

test_that("out-of-bag predictions do not depend on the row's own response (IsTree.of_oob_*)", {
  n <- 30; X <- lf_data(n, 3, 51); y <- round(X[, 1] + rnorm(n), 3)
  C <- lf_bags(n, 5, 52); Cm <- do.call(cbind, C)
  P <- list(min.node.size = 3, min.bucket = 1, max.depth = 0)
  f0 <- lf_fit(X, y, C, P, seed = 9)
  yk <- factor(1 + (y > 0) + (y > 1), levels = 1:3)
  c0 <- lf_fit(X, yk, C, P, seed = 9)
  p0 <- lf_fit(X, yk, C, P, seed = 9, probability = TRUE)
  for (i in c(1, 7, 19)) {
    y2 <- y; y2[i] <- y[i] + 100
    f1 <- lf_fit(X, y2, C, P, seed = 9)
    o <- lf_oob_trees(Cm, i)
    expect_gt(length(o), 0)
    for (t in o) expect_true(lf_same_tree(lf_tree(f1, t), lf_tree(f0, t), tol = 0))
    expect_identical(f1$predictions[i], f0$predictions[i])
    yk2 <- yk; yk2[i] <- levels(yk)[1 + (as.integer(yk[i]) %% 3)]
    c1 <- lf_fit(X, yk2, C, P, seed = 9)
    p1 <- lf_fit(X, yk2, C, P, seed = 9, probability = TRUE)
    for (t in o) {
      expect_true(lf_same_tree(lf_tree(c1, t), lf_tree(c0, t), tol = 0))
      expect_true(lf_same_tree(lf_tree(p1, t), lf_tree(p0, t), tol = 0))
    }
    expect_identical(c1$probabilities[i, ], c0$probabilities[i, ])
    expect_identical(p1$probabilities[i, ], p0$probabilities[i, ])
  }
})

test_that("affine changes of the response and class renaming (IsTree.affine, IsTree.relabel)", {
  n <- 30; X <- lf_data(n, 3, 61); y <- round(X[, 1] + rnorm(n), 3)
  C <- lf_bags(n, 3, 62)
  P <- list(min.node.size = 3, min.bucket = 1, max.depth = 0)
  f0 <- lf_fit(X, y, C, P, seed = 3)
  set.seed(63); Xn <- lf_named(matrix(runif(30, -2, 4), 10, 3))
  for (ab in list(c(2, 1), c(-0.5, 3))) {
    f1 <- lf_fit(X, ab[1] * y + ab[2], C, P, seed = 3)
    expect_equal(f1$forest$var, f0$forest$var)
    expect_identical(f1$forest$value[f1$forest$left > 0], f0$forest$value[f0$forest$left > 0])
    expect_equal(predict(f1, Xn)$predictions, ab[1] * predict(f0, Xn)$predictions + ab[2])
    expect_equal(f1$predictions, ab[1] * f0$predictions + ab[2])
  }
  yi <- 1L + (y > 0) + (y > 1)
  sig <- c(3L, 1L, 2L)
  c0 <- lf_fit(X, factor(yi, levels = 1:3), C, P, seed = 3)
  c1 <- lf_fit(X, factor(sig[yi], levels = 1:3), C, P, seed = 3)
  K <- 3; Cm <- do.call(cbind, C)
  relabel <- function(t) if (is.null(t$leaf)) modifyList(t, list(left = relabel(t$left), right = relabel(t$right))) else
    modifyList(t, list(leaf = sig[t$leaf]))
  expect_equal(c1$forest$var, c0$forest$var)
  for (t in 1:3) {
    # the renamed stored tree is a grown tree of the renamed data, and it is the tree
    # grown from the renamed data unless a leaf has tied classes (drawn at random)
    a <- relabel(lf_tree(c0, t)); b <- lf_tree(c1, t)
    expect_true(lf_is_tree(lf_cls_task(K), X, Cm[, t], sig[yi], P, lf_all(3), a))
    expect_true(lf_is_tree(lf_cls_task(K), X, Cm[, t], sig[yi], P, lf_all(3), b))
  }
  p0 <- lf_fit(X, factor(yi, levels = 1:3), C, P, seed = 3, probability = TRUE)
  p1 <- lf_fit(X, factor(sig[yi], levels = 1:3), C, P, seed = 3, probability = TRUE)
  expect_equal(predict(p1, Xn, type = "prob")$predictions[, sig],
               predict(p0, Xn, type = "prob")$predictions, ignore_attr = TRUE)
})

test_that("transformations of the predictors (IsTree.strictMono, route_map_affine)", {
  n <- 30; X <- lf_data(n, 3, 71); y <- round(X[, 1] + X[, 2] + rnorm(n), 3)
  C <- lf_bags(n, 4, 72); Cm <- do.call(cbind, C)
  P <- list(min.node.size = 3, min.bucket = 1, max.depth = 0)
  f0 <- lf_fit(X, y, C, P, seed = 3)
  X2 <- lf_named(cbind(exp(X[, 1]), X[, 2]^3, 2 * X[, 3] - 5))
  f1 <- lf_fit(X2, y, C, P, seed = 3)
  expect_equal(f1$forest$var, f0$forest$var)
  expect_equal(f1$forest$left, f0$forest$left)
  for (t in 1:4) {
    a <- lf_tree(f0, t); b <- lf_tree(f1, t)
    expect_true(lf_is_tree(lf_reg_task, X2, Cm[, t], y, P, lf_all(3), b))
    s <- which(Cm[, t] > 0)                   # every row of the bag keeps its path and value
    expect_equal(vapply(s, function(i) lf_route(b, X2[i, ]), ""),
                 vapply(s, function(i) lf_route(a, X[i, ]), ""))
    expect_equal(vapply(s, function(i) lf_predict(b, X2[i, ]), 0),
                 vapply(s, function(i) lf_predict(a, X[i, ]), 0))
  }
  # increasing affine maps of every predictor: every point keeps its prediction
  A <- c(2, 0.5, 4); B <- c(-1, 3, 0.25)      # exact in floating point
  X3 <- lf_named(sweep(sweep(X, 2, A, `*`), 2, B, `+`))
  f3 <- lf_fit(X3, y, C, P, seed = 3)
  set.seed(73); Xn <- lf_named(matrix(round(runif(60, -2, 4), 2), 20, 3))
  Xn3 <- lf_named(sweep(sweep(Xn, 2, A, `*`), 2, B, `+`))
  expect_equal(predict(f3, Xn3)$predictions, predict(f0, Xn)$predictions)
  expect_equal(f3$predictions, f0$predictions)
})

test_that("a point outside the bag can change sides under a non-affine increasing map", {
  # dec_map_not_invariant: the node holds 0 and 2, the point 3/2 is out of bag
  X <- matrix(c(0, 2, 3 / 2), ncol = 1, dimnames = list(NULL, "x1"))
  y <- c(0, 1, 5)
  P <- list(min.node.size = 1, min.bucket = 1, max.depth = 0)
  f0 <- lf_fit(X, y, list(c(1, 1, 0)), P, seed = 1)
  f1 <- lf_fit(X^3, y, list(c(1, 1, 0)), P, seed = 1)
  expect_equal(c(f0$forest$value[1], f1$forest$value[1]), c(1, 4))   # the midpoints
  expect_equal(c(f0$predictions[3], f1$predictions[3]), c(1, 0))     # right, then left
})

test_that("in-bag counts act as repeated rows", {
  n <- 20; X <- lf_data(n, 3, 81); y <- round(X[, 1] + rnorm(n), 3)
  C <- lf_bags(n, 2, 82)
  P <- list(min.node.size = 3, min.bucket = 2, max.depth = 0)
  f0 <- lf_fit(X, y, C, P, seed = 3)
  set.seed(83); Xn <- lf_named(matrix(runif(30, -2, 4), 10, 3))
  for (t in 1:2) {
    idx <- rep(seq_len(n), C[[t]])
    f1 <- lf_fit(X[idx, ], y[idx], list(rep(1, length(idx))), P, seed = 3)
    a <- lf_tree(f0, t); b <- lf_tree(f1, 1)
    expect_true(lf_same_tree(a, b, tol = 1e-12))
    expect_equal(predict(f1, Xn)$predictions, apply(Xn, 1, function(x) lf_predict(a, x)))
  }
})
