# cart() against its formal specification in dev/lean/core/RR/Cart.
#
# What Lean proves is listed in dev/lean/core/README-cart.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Cart/Golden.lean, whose trees (split variables,
#     cut points, directions, rows of every node, Gini improvements) and
#     predictions are proved exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions (candidate order, first
#     largest score, stopping rules, the pruning done while growing) must give
#     the same tree as the C++ engine on random data with many tied values,
#     repeated rows and all the controls;
#  3. the proved consequences (rows routed to the leaf that holds them, risk =
#     training errors, the Gini identities, the cost bound, the relation to
#     textbook pruning, monotone invariance) are checked at the fit.
#
# Scores and complexities are compared exactly, as in the Lean: a fraction is
# a pair c(numerator, denominator) of whole numbers held in doubles, and every
# cp used is a dyadic rational, so cp * risk(root) is exact too.

golden <- function() eval(parse(testthat::test_path("data", "lean-cart-golden.R")))

frac_lt <- function(a, b) a[1] * b[2] < b[1] * a[2]
frac_val <- function(a) a[1] / a[2]

# ---- the definitions of RR/Cart/Grow.lean -----------------------------------
# X is the predictor matrix, y an integer vector of classes 1..K, s a vector of
# row numbers (a node).
spec_cnt <- function(y, s, K) tabulate(y[s], K)                       # RR.Cart.cnt
spec_sq_cnt <- function(y, s, K) sum(spec_cnt(y, s, K)^2)             # RR.Cart.sqCnt
spec_max_cnt <- function(y, s, K) max(spec_cnt(y, s, K))              # RR.Cart.maxCnt
spec_risk <- function(y, s, K) length(s) - spec_max_cnt(y, s, K)      # RR.Cart.risk
spec_label <- function(y, s, K)                                       # RR.Cart.label
  Find(function(k) spec_cnt(y, s, K)[k] == spec_max_cnt(y, s, K), seq_len(K))
spec_prob <- function(y, s, K) spec_cnt(y, s, K) / length(s)          # RR.Cart.prob
spec_idx_sum <- function(y, s) sum(y[s])                              # RR.Cart.idxSum (classes from 1)
spec_score <- function(y, C, D, K)                                    # RR.Cart.score, as a fraction
  c(spec_sq_cnt(y, C, K) * length(D) + spec_sq_cnt(y, D, K) * length(C), length(C) * length(D))
spec_improve_at <- function(y, s, C, K) {                             # RR.Cart.improveAt, as a fraction
  sc <- spec_score(y, C, setdiff(s, C), K)
  c(sc[1] * length(s) - spec_sq_cnt(y, s, K) * sc[2], sc[2] * length(s))
}
spec_first_max <- function(f, l) {                                    # RR.Cart.firstMax
  best <- NULL                     # the recursion of the Lean, from the tail of the list
  for (b in rev(l)) best <- if (is.null(best)) b else if (frac_lt(f(b), f(best))) best else b
  best
}
spec_thresholds <- function(X, s, j) sort(unique(X[s, j]))            # RR.Cart.thresholds
spec_num_cands <- function(X, s) {                                    # RR.Cart.numCands
  out <- list()
  for (j in seq_len(ncol(X))) {
    th <- spec_thresholds(X, s, j)
    for (k in seq_len(length(th) - 1L))
      out[[length(out) + 1L]] <- list(var = j, cut = (th[k] + th[k + 1L]) / 2, C = s[X[s, j] <= th[k]])
  }
  out
}
spec_stops <- function(y, K, P, alpha, s)                             # RR.Cart.stops
  length(s) < P$minsplit || length(s) < 2 * P$minbucket || spec_risk(y, s, K) == 0 ||
    spec_risk(y, s, K) <= alpha
spec_chosen <- function(X, y, K, P, s)                                # RR.Cart.chosen
  spec_first_max(function(c) spec_score(y, c$C, setdiff(s, c$C), K),
                 Filter(function(c) P$minbucket <= length(c$C) && P$minbucket <= length(setdiff(s, c$C)),
                        spec_num_cands(X, s)))
spec_cand_goes_left <- function(y, s, C) {                            # RR.Cart.candGoesLeft
  D <- setdiff(s, C)
  spec_idx_sum(y, C) * length(D) < spec_idx_sum(y, D) * length(C)
}
leaf <- function(s) list(leaf = TRUE, rows = s)
spec_grow <- function(X, y, K, P, alpha, d, s) {                      # RR.Cart.growWith (numCands X)
  if (d == 0L) return(leaf(s))
  if (spec_stops(y, K, P, alpha, s)) return(leaf(s))
  c <- spec_chosen(X, y, K, P, s)
  if (is.null(c)) return(leaf(s))
  if (spec_improve_at(y, s, c$C, K)[1] <= 0) return(leaf(s))
  cl <- spec_cand_goes_left(y, s, c$C)
  D <- setdiff(s, c$C)
  list(leaf = FALSE, var = c$var, cut = c$cut, candLeft = cl, rows = s,
       l = spec_grow(X, y, K, P, alpha, d - 1L, if (cl) c$C else D),
       r = spec_grow(X, y, K, P, alpha, d - 1L, if (cl) D else c$C))
}

# ---- the definitions of RR/Cart/Prune.lean and RR/Cart/Fit.lean -------------
num_leaves <- function(t) if (t$leaf) 1L else num_leaves(t$l) + num_leaves(t$r)   # Tree.numLeaves
tree_risk <- function(y, K, t)                                        # RR.Cart.treeRisk
  if (t$leaf) spec_risk(y, t$rows, K) else tree_risk(y, K, t$l) + tree_risk(y, K, t$r)
tree_cost <- function(y, K, a, t) tree_risk(y, K, t) + a * num_leaves(t)          # RR.Cart.treeCost
spec_tc <- function(risk, st) c(risk - st$r[1] - st$r[2], st$n[1] + st$n[2] + 1)  # LoopState.tc
spec_step <- function(i, risk, own, cc, st) {                         # LoopState.step0 / step1
  if (st$d[i] || !frac_lt(cc, spec_tc(risk, st))) return(st)
  st$r[i] <- own; st$n[i] <- 0; st$d[i] <- TRUE
  st
}
spec_code_loop <- function(risk, sl, sr) {                            # Tree.codeLoop
  st <- list(r = c(sl$subRisk, sr$subRisk), n = c(sl$nsplit, sr$nsplit),
             d = c(sl$nsplit == 0, sr$nsplit == 0))
  st <- spec_step(1L, risk, sl$risk, sl$cplx, st)
  st <- spec_step(2L, risk, sr$risk, sr$cplx, st)
  st <- spec_step(1L, risk, sl$risk, sl$cplx, st)
  spec_step(2L, risk, sr$risk, sr$cplx, st)
}
sub_leaf <- function(r) list(risk = r, subRisk = r, nsplit = 0, cplx = c(0, 1))   # Sub.leaf
spec_code_sub <- function(y, K, a, t) {                               # Tree.codeSub
  if (t$leaf) return(list(tree = t, sub = sub_leaf(spec_risk(y, t$rows, K))))
  own <- spec_risk(y, t$rows, K)
  L <- spec_code_sub(y, K, a, t$l)
  R <- spec_code_sub(y, K, a, t$r)
  st <- spec_code_loop(own, L$sub, R$sub)
  tc <- spec_tc(own, st)
  if (a * tc[2] < tc[1]) {
    t$l <- L$tree; t$r <- R$tree
    list(tree = t, sub = list(risk = own, subRisk = st$r[1] + st$r[2], nsplit = st$n[1] + st$n[2] + 1,
                              cplx = tc))
  } else {
    list(tree = leaf(t$rows), sub = sub_leaf(own))
  }
}
spec_prune_opt <- function(y, K, a, t) {                              # Tree.prune (textbook)
  if (t$leaf) return(t)
  l <- spec_prune_opt(y, K, a, t$l)
  r <- spec_prune_opt(y, K, a, t$r)
  if (spec_risk(y, t$rows, K) + a <= tree_cost(y, K, a, l) + tree_cost(y, K, a, r)) return(leaf(t$rows))
  t$l <- l; t$r <- r
  t
}
spec_alpha <- function(y, K, cp) cp * spec_risk(y, seq_along(y), K)   # RR.Cart.alphaOf
spec_grown <- function(X, y, K, P, cp)                                # RR.Cart.grown
  spec_grow(X, y, K, P, spec_alpha(y, K, cp), P$maxdepth, seq_along(y))
spec_fit <- function(X, y, K, P, cp)                                  # RR.Cart.fit
  spec_code_sub(y, K, spec_alpha(y, K, cp), spec_grown(X, y, K, P, cp))$tree
spec_predict_rows <- function(t, x) {                                 # RR.Cart.predictRows (numDec)
  while (!t$leaf) t <- if ((x[t$var] < t$cut) == t$candLeft) t$l else t$r
  t$rows
}

# the node table of a specification tree, in the depth-first order of fit$frame
spec_frame <- function(y, K, t, node = 1L) {
  s <- t$rows
  row <- list(node = node, var = 0L, n = length(s), loss = spec_risk(y, s, K), yval = spec_label(y, s, K),
              cut = NA_real_, lowleft = NA, improve = NA_real_, counts = spec_cnt(y, s, K), rows = list(s))
  if (t$leaf) return(list(row))
  row$var <- t$var; row$cut <- t$cut; row$lowleft <- t$candLeft
  row$improve <- frac_val(spec_improve_at(y, s, t$l$rows, K))
  c(list(row), spec_frame(y, K, t$l, 2L * node), spec_frame(y, K, t$r, 2L * node + 1L))
}
frame_cols <- function(fr) {
  g <- function(nm) unlist(lapply(fr, `[[`, nm))
  list(node = g("node"), var = g("var"), n = g("n"), loss = g("loss"), yval = g("yval"), cut = g("cut"),
       lowleft = g("lowleft"), improve = g("improve"),
       counts = do.call(rbind, lapply(fr, `[[`, "counts")), rows = lapply(fr, function(r) r$rows[[1L]]))
}
# the same columns from a cart() fit on predictors named x1, x2, ...
cart_cols <- function(fit) {
  fr <- fit$frame
  list(node = fr$node, var = ifelse(fr$var == "<leaf>", 0L, suppressWarnings(as.integer(sub("^x", "", fr$var)))),
       n = fr$n, loss = fr$loss, yval = as.integer(fr$yval), cut = fr$cut,
       lowleft = ifelse(fr$var == "<leaf>", NA, startsWith(as.character(fr$left), "<")),
       improve = fr$improve, counts = unname(fr$counts))
}
expect_same_frame <- function(got, want, info) {
  for (nm in c("node", "var", "n", "loss", "yval", "cut", "lowleft"))
    expect_equal(got[[nm]], want[[nm]], info = paste(info, nm))
  expect_equal(got$improve, want$improve, tolerance = 1e-12, info = paste(info, "improve"))
  expect_equal(got$counts, want$counts, ignore_attr = TRUE, info = paste(info, "counts"))
}
xdf <- function(X) { colnames(X) <- paste0("x", seq_len(ncol(X))); as.data.frame(X) }
run_cart <- function(X, y, K, P, cp)
  cart(xdf(X), factor(y, levels = seq_len(K)), cp = cp, minsplit = P$minsplit, minbucket = P$minbucket,
       maxdepth = P$maxdepth, nthreads = 1L)
un <- function(x) { dimnames(x) <- NULL; names(x) <- NULL; x }

# random data on a coarse grid (many tied values), with repeated rows
rand_data <- function(seed) {
  set.seed(seed)
  n <- sample(12:45, 1L); p <- sample(1:4, 1L); K <- sample(2:4, 1L)
  X <- matrix(sample(0:sample(2:7, 1L), n * p, replace = TRUE) / sample(c(1, 2, 4), 1L), n, p)
  y <- c(seq_len(K), sample.int(K, n - K, replace = TRUE, prob = rev(seq_len(K))))
  if (seed %% 3L == 0L) y <- ifelse(X[, 1L] > stats::median(X[, 1L]), pmin(y, K - 1L) + 0L, y)
  y <- pmax(1L, pmin(K, as.integer(y))); y[seq_len(K)] <- seq_len(K)
  X[n, ] <- X[n - 1L, ]
  mb <- sample(c(1L, 1L, 1L, 2L, 3L), 1L)
  P <- list(minsplit = sample(c(2L, 2L, 2L * mb, 3L * mb), 1L), minbucket = mb,
            maxdepth = sample(c(2L, 3L, 30L, 30L, 30L), 1L))
  list(X = X, y = y, K = K, n = n, p = p, P = P, cp = sample(c(0, 0, 0, 1 / 64, 1 / 32, 1 / 16, 1 / 8, -1 / 8), 1L),
       Xnew = matrix(sample(-1:8, 10L * p, replace = TRUE) / 2, 10L, p))
}

# ---- 1. the worked examples -------------------------------------------------

test_that("cart() reproduces the worked trees proved in Lean", {
  for (nm in names(golden())) {
    e <- golden()[[nm]]
    P <- e[c("minsplit", "minbucket", "maxdepth")]
    for (f in e$fits) {
      info <- sprintf("%s, cp = %g", nm, f$cp)
      fit <- run_cart(e$x, e$y, e$K, P, f$cp)
      expect_same_frame(cart_cols(fit), f, info)
      expect_identical(as.integer(fit$where), f$where, info = info)
      expect_equal(un(predict(fit, xdf(e$newx))), f$pred_prob, tolerance = 1e-14, info = info)
      expect_identical(as.integer(predict(fit, xdf(e$newx), type = "class")), f$pred_class, info = info)
      # the R copy of the definitions gives the proved tree too
      st <- spec_fit(e$x, e$y, e$K, P, f$cp)
      expect_same_frame(frame_cols(spec_frame(e$y, e$K, st)), f, paste(info, "(spec)"))
      rows <- frame_cols(spec_frame(e$y, e$K, st))$rows
      expect_identical(vapply(seq_len(nrow(e$newx)), function(t)
        Position(function(r) setequal(r, spec_predict_rows(st, e$newx[t, ])), rows), 1L), f$pred_node,
        info = info)
    }
  }
})

test_that("ties between equally good splits go to the first candidate (exA.root_tie)", {
  e <- golden()$exA
  P <- e[c("minsplit", "minbucket", "maxdepth")]
  s <- seq_along(e$y)
  cands <- spec_num_cands(e$x, s)
  sc <- lapply(cands, function(c) spec_score(e$y, c$C, setdiff(s, c$C), e$K))
  best <- sc[[e$root_ties[1L]]]
  tied <- which(vapply(sc, function(a) !frac_lt(a, best) && !frac_lt(best, a), NA))
  expect_identical(tied, e$root_ties)
  expect_true(length(tied) >= 3L && !any(vapply(sc, function(a) frac_lt(best, a), NA)))
  # two of the tied candidates are on the first predictor, one on the second:
  # the first predictor and its smaller cut win
  expect_identical(vapply(cands[tied], `[[`, 1L, "var"), c(1L, 1L, 2L))
  fit <- run_cart(e$x, e$y, e$K, P, 0)
  expect_identical(fit$frame$var[1L], "x1")
  expect_equal(fit$frame$cut[1L], min(vapply(cands[tied], `[[`, 1, "cut")[1:2]))
})

test_that("the pruning of cart() is rpart's, not the textbook minimiser (exC.code_not_optimal)", {
  e <- golden()$exC
  P <- e[c("minsplit", "minbucket", "maxdepth")]
  cp <- e$fits[[2L]]$cp
  a <- spec_alpha(e$y, e$K, cp)
  g <- spec_grown(e$x, e$y, e$K, P, cp)
  opt <- spec_prune_opt(e$y, e$K, a, g)
  fit <- run_cart(e$x, e$y, e$K, P, cp)
  # cart() returns the root alone, as the Lean definition of its rule says ...
  expect_identical(nrow(fit$frame), 1L)
  # ... while the minimiser of R(T) + alpha * |leaves| keeps the whole grown tree
  expect_identical(num_leaves(opt), e$textbook_leaves_at_cp2)
  expect_identical(num_leaves(opt), num_leaves(g))
  expect_lt(tree_cost(e$y, e$K, a, opt), tree_cost(e$y, e$K, a, leaf(seq_along(e$y))))
  skip_if_not_installed("rpart")
  ref <- rpart::rpart(y ~ ., data = cbind(xdf(e$x), y = factor(e$y)), method = "class",
                      control = rpart::rpart.control(cp = cp, minsplit = 2, minbucket = 1, xval = 0))
  expect_identical(nrow(ref$frame), 1L)
})

# ---- 2. the definitions against the engine ----------------------------------

# number of internal nodes of a grown tree at which the chosen split had the
# same score as another admissible candidate
count_ties <- function(X, y, K, P, t) {
  if (t$leaf) return(0L)
  s <- t$rows
  cands <- Filter(function(c) P$minbucket <= length(c$C) && P$minbucket <= length(s) - length(c$C),
                  spec_num_cands(X, s))
  top <- spec_score(y, t$l$rows, t$r$rows, K)
  tied <- sum(vapply(cands, function(c) !frac_lt(spec_score(y, c$C, setdiff(s, c$C), K), top), NA))
  (tied > 1L) + count_ties(X, y, K, P, t$l) + count_ties(X, y, K, P, t$r)
}

test_that("the Lean definitions give the tree of cart() on random data with ties", {
  n_nodes <- 0L; n_ties <- 0L; n_pruned <- 0L
  for (seed in 1:50) {
    d <- rand_data(seed)
    info <- sprintf("seed %d", seed)
    fit <- run_cart(d$X, d$y, d$K, d$P, d$cp)
    g <- spec_grown(d$X, d$y, d$K, d$P, d$cp)
    st <- spec_code_sub(d$y, d$K, spec_alpha(d$y, d$K, d$cp), g)$tree
    want <- frame_cols(spec_frame(d$y, d$K, st))
    expect_same_frame(cart_cols(fit), want, info)
    # fit$where is the leaf whose stored rows hold the observation
    leaf_of <- integer(d$n)
    for (k in which(want$var == 0L)) leaf_of[want$rows[[k]]] <- k
    expect_identical(as.integer(fit$where), leaf_of, info = info)
    # predictions for new points: the class proportions and majority class of the leaf
    pr <- lapply(seq_len(nrow(d$Xnew)), function(t) spec_predict_rows(st, d$Xnew[t, ]))
    expect_equal(un(predict(fit, xdf(d$Xnew))), do.call(rbind, lapply(pr, function(s) spec_prob(d$y, s, d$K))),
                 tolerance = 1e-14, info = info)
    expect_identical(as.integer(predict(fit, xdf(d$Xnew), type = "class")),
                     vapply(pr, function(s) spec_label(d$y, s, d$K), 1L), info = info)
    n_nodes <- n_nodes + sum(want$var > 0L)
    n_pruned <- n_pruned + (num_leaves(g) > num_leaves(st))
    n_ties <- n_ties + count_ties(d$X, d$y, d$K, d$P, g)
  }
  # the comparison was not vacuous
  expect_gt(n_nodes, 150L)
  expect_gt(n_ties, 40L)
  expect_gt(n_pruned, 5L)
})

test_that("the two written-out passes are the fixed point of the code's loop (codeLoop_fixed)", {
  set.seed(11)
  changed <- 0L
  for (it in 1:150) {
    mk <- function() {
      ns <- sample(0:3, 1L); own <- sample(0:9, 1L)
      if (ns == 0L) sub_leaf(own) else
        list(risk = own, subRisk = sample(0:own, 1L), nsplit = ns, cplx = c(sample(0:12, 1L), sample(1:4, 1L)))
    }
    sl <- mk(); sr <- mk(); risk <- sl$risk + sr$risk + sample(0:4, 1L)
    # the loop as it is written in Engine::grow
    st <- list(r = c(sl$subRisk, sr$subRisk), n = c(sl$nsplit, sr$nsplit), d = c(sl$nsplit == 0, sr$nsplit == 0))
    own <- c(sl$risk, sr$risk); cc <- list(sl$cplx, sr$cplx)
    repeat {
      was <- st
      for (i in 1:2) st <- spec_step(i, risk, own[i], cc[[i]], st)
      if (identical(was, st)) break
    }
    expect_identical(spec_code_loop(risk, sl, sr), st)
    changed <- changed + any(st$d != c(sl$nsplit == 0, sr$nsplit == 0))
  }
  expect_gt(changed, 10L)
})

# ---- 3. the proved consequences at the fit ----------------------------------

# rows of every node of a fit, from fit$where and the node numbers
node_rows <- function(fit) {
  nd <- fit$frame$node
  leafnode <- nd[fit$where]
  lapply(nd, function(k) which(vapply(leafnode, function(m) {
    while (m > k) m <- m %/% 2L
    m == k
  }, NA)))
}

test_that("node table: majority class, risk, Gini improvement and its closed form", {
  for (seed in c(2, 9, 23, 44)) {
    d <- rand_data(seed)
    fit <- run_cart(d$X, d$y, d$K, modifyList(d$P, list(minsplit = 2L, minbucket = 1L, maxdepth = 30L)), 0)
    fr <- fit$frame; cn <- un(fr$counts); nd <- fr$node
    info <- sprintf("seed %d", seed)
    # label and risk: the first largest count; the rows outside it (miscount_label)
    expect_identical(as.integer(fr$yval), max.col(cn, ties.method = "first"), info = info)
    expect_identical(fr$loss, fr$n - apply(cn, 1L, max), info = info)
    expect_equal(un(fr$prob), cn / fr$n, info = info)
    # the predicted class minimises the misclassified rows (risk_le_miscount)
    expect_true(all(fr$loss <= fr$n - cn), info = info)
    for (i in which(fr$var != "<leaf>")) {
      cl <- cn[match(2L * nd[i], nd), ]; cr <- cn[match(2L * nd[i] + 1L, nd), ]
      nl <- sum(cl); nr <- sum(cr)
      expect_identical(cl + cr, cn[i, ], info = info)
      gini_n <- function(c) sum(c) * (1 - sum((c / sum(c))^2))
      # giniImprove, giniImprove_eq_score, giniImprove_eq
      expect_equal(fr$improve[i], gini_n(cn[i, ]) - gini_n(cl) - gini_n(cr), tolerance = 1e-10, info = info)
      expect_equal(fr$improve[i], sum(cl^2) / nl + sum(cr^2) / nr - sum(cn[i, ]^2) / fr$n[i],
                   tolerance = 1e-10, info = info)
      expect_equal(fr$improve[i], nl * nr / (nl + nr) * sum((cl / nl - cr / nr)^2), tolerance = 1e-10,
                   info = info)
      expect_gt(fr$improve[i], 0)
      # a split never increases the risk (risk_union)
      expect_lte(fr$loss[match(2L * nd[i], nd)] + fr$loss[match(2L * nd[i] + 1L, nd)], fr$loss[i])
      # the left child does not have the larger mean class index (candGoesLeft)
      expect_lte(sum(seq_len(d$K) * cl) * nr, sum(seq_len(d$K) * cr) * nl)
    }
  }
})

test_that("the cut is the midpoint of adjacent values of the node and routes its rows (mem_numCands)", {
  for (seed in c(4, 12, 26, 37, 51)) {
    d <- rand_data(seed)
    fit <- run_cart(d$X, d$y, d$K, d$P, 0)
    fr <- fit$frame; rows <- node_rows(fit); nd <- fr$node
    info <- sprintf("seed %d", seed)
    for (i in which(fr$var != "<leaf>")) {
      j <- as.integer(sub("^x", "", fr$var[i]))
      v <- d$X[rows[[i]], j]
      lo <- max(v[v < fr$cut[i]]); hi <- min(v[v >= fr$cut[i]])
      expect_identical(fr$cut[i], (lo + hi) / 2, info = info)
      expect_false(any(v > lo & v < hi), info = info)
      low <- rows[[i]][v < fr$cut[i]]
      left <- rows[[match(2L * nd[i], nd)]]
      if (startsWith(fr$left[i], "<")) expect_setequal(left, low) else
        expect_setequal(left, setdiff(rows[[i]], low))
    }
    # every training row is routed to the leaf that holds it (mem_predict_of_wellRouted)
    expect_equal(un(predict(fit, xdf(d$X))), un(fit$prob[fit$where, , drop = FALSE]), info = info)
  }
})

test_that("risk = training errors, the cost bound and the relation to textbook pruning", {
  for (seed in 71:110) {
    d <- rand_data(seed)
    if (d$cp <= 0) d$cp <- 1 / 16
    info <- sprintf("seed %d", seed)
    fit <- run_cart(d$X, d$y, d$K, d$P, d$cp)
    fr <- fit$frame
    lf <- fr$var == "<leaf>"
    a <- spec_alpha(d$y, d$K, d$cp)
    # fit_training_errors
    errs <- sum(as.integer(predict(fit, xdf(d$X), type = "class")) != d$y)
    expect_identical(errs, sum(fr$loss[lf]), info = info)
    # fit_cost_le: R(fit) + alpha * splits <= R(root)
    expect_lte(errs + a * sum(!lf), fr$loss[1L])
    # fit_isPruning_prune and prune_optimal: the nodes of the fit are nodes of the
    # textbook minimiser of the grown tree, which costs no more
    g <- spec_grown(d$X, d$y, d$K, d$P, d$cp)
    opt <- frame_cols(spec_frame(d$y, d$K, spec_prune_opt(d$y, d$K, a, g)))
    expect_true(all(fr$node %in% opt$node), info = info)
    expect_true(all(fr$node[!lf] %in% opt$node[opt$var > 0L]), info = info)
    expect_lte(sum(opt$loss[opt$var == 0L]) + a * sum(opt$var == 0L), errs + a * sum(lf))
    # codePrune_of_own_le: without the "risk <= alpha" stopping rule the tree is the same
    g0 <- spec_grow(d$X, d$y, d$K, d$P, -1, d$P$maxdepth, seq_len(d$n))
    st0 <- spec_code_sub(d$y, d$K, a, g0)$tree
    expect_identical(frame_cols(spec_frame(d$y, d$K, st0))$node, fr$node, info = info)
  }
})

test_that("strictly increasing transformations of the predictors change only the cuts (fit_strictMono)", {
  for (seed in c(3, 8, 15, 29, 40, 63)) {
    d <- rand_data(seed)
    info <- sprintf("seed %d", seed)
    fit <- run_cart(d$X, d$y, d$K, d$P, d$cp)
    X2 <- d$X
    for (j in seq_len(d$p)) X2[, j] <- switch((j %% 3L) + 1L, exp(X2[, j]), X2[, j]^3 - 5, 3 * X2[, j] + 1)
    fit2 <- run_cart(X2, d$y, d$K, d$P, d$cp)
    a <- cart_cols(fit); b <- cart_cols(fit2)
    for (nm in c("node", "var", "n", "loss", "yval", "lowleft", "counts"))
      expect_identical(a[[nm]], b[[nm]], info = paste(info, nm))
    expect_equal(fit$frame$improve, fit2$frame$improve, tolerance = 1e-12, info = info)
    expect_identical(fit$where, fit2$where, info = info)
  }
})

# Not proved in Lean, only tested: the order of the rows does not matter, and
# doubling every row (with minsplit and minbucket doubled) doubles the counts.
test_that("row order and duplicated rows (tested only)", {
  for (seed in c(5, 14, 22, 36, 47, 60)) {
    d <- rand_data(seed)
    info <- sprintf("seed %d", seed)
    fit <- run_cart(d$X, d$y, d$K, d$P, d$cp)
    set.seed(seed); o <- sample.int(d$n)
    fito <- run_cart(d$X[o, , drop = FALSE], d$y[o], d$K, d$P, d$cp)
    expect_same_frame(cart_cols(fito), cart_cols(fit), info)
    expect_identical(fito$where, fit$where[o], info = info)
    P2 <- modifyList(d$P, list(minsplit = 2L * d$P$minsplit, minbucket = 2L * d$P$minbucket))
    fit2 <- run_cart(rbind(d$X, d$X), c(d$y, d$y), d$K, P2, d$cp)
    a <- cart_cols(fit); b <- cart_cols(fit2)
    for (nm in c("node", "var", "yval", "cut", "lowleft"))
      expect_equal(b[[nm]], a[[nm]], info = paste(info, nm))
    expect_identical(b$counts, 2L * a$counts, info = info)
    expect_equal(b$improve, 2 * a$improve, tolerance = 1e-12, info = info)
  }
})
