# boosted_trees(): the code against its Lean specification (dev/lean/core/RR/Boost/).
#
# The specification is of the fit in which nothing is drawn: bootstrap_type = "No",
# random_strength = 0, rsm = 1, boosting_type = "Plain", and, when a categorical predictor
# enters through target statistics, has_time = TRUE and max_ctr_complexity = 1. Under those
# settings the tests require
#  1. the worked examples proved in RR/Boost/Golden.lean;
#  2. every stored tree to be the tree an R copy of the Lean definitions grows (each split
#     divides a leaf and has the best score, each leaf value is eta * G / (H + lam)), on
#     random data with ties, missing values, weights (zeros included), both losses, both
#     score functions, one-hot and target-statistic predictors;
#  3. predictions to equal an R copy of the Lean definition;
#  4. the proved consequences (loss decrease, invariances, ranges) numerically.

source(test_path("data", "lean-boost-golden.R"), local = TRUE)
G <- lean_boost_golden
quiet <- list(random_strength = 0, bootstrap_type = "No", seed = 1, nthreads = 1)
bt <- function(...) do.call(boosted_trees, c(list(...), quiet))
int <- function(x) { storage.mode(x) <- "integer"; x }

# ---- R copies of the Lean definitions (same names) ---------------------------------
# `lf` is the leaf of each row, `w`, `g`, `h` weights, gradients and curvatures.
lf_leafSum <- function(lf, f) stats::ave(f, lf, FUN = sum)        # leafSum lf f (lf i), per row
lf_step <- function(lam, lf, w, g) lf_leafSum(lf, w * g) / (lf_leafSum(lf, w) + lam)
lf_num <- function(lam, lf, w, g) sum(w * g * lf_step(lam, lf, w, g))
lf_den <- function(lam, lf, w, g) sum(w * lf_step(lam, lf, w, g)^2)
lf_cosKey <- function(lam, lf, w, g) { d <- lf_den(lam, lf, w, g); if (d == 0) 0 else lf_num(lam, lf, w, g)^2 / d }
lf_cosScore <- function(n, d) if (d > 0) n / sqrt(d) else 0
# the score the code compares: num (L2) or num / sqrt(den) (Cosine)
lf_score <- function(cosine, lam, lf, w, g)
  if (cosine) lf_cosScore(lf_num(lam, lf, w, g), lf_den(lam, lf, w, g)) else lf_num(lam, lf, w, g)
lf_divides <- function(lf, w, t) {
  lo <- tapply(w * !t, lf, sum); hi <- tapply(w * t, lf, sum)
  any(lo > 0 & hi > 0)
}
lf_firstBest <- function(key, valid) {            # index of the first valid candidate with the largest key
  best <- NA_integer_
  for (c in seq_along(key)) if (valid[c] && (is.na(best) || key[best] < key[c])) best <- c
  best
}
lf_lamOf <- function(l2, w) l2 * sum(w) / length(w)
lf_newton <- function(lam, lf, w, g, h, nleaf)
  vapply(seq_len(nleaf) - 1L, function(l) sum((w * g)[lf == l]) / (sum((w * h)[lf == l]) + lam), 0)
lf_binOf <- function(b, x) if (is.na(x)) 0L else sum(b < x)
lf_mids <- function(v) (v[-1L] + v[-length(v)]) / 2
# target statistics (rows in the order `pos`)
lf_ts <- function(prior, c1, ct) (c1 + prior) / (ct + 1)
lf_cntBefore <- function(pos, cat, i) sum(pos < pos[i] & cat == cat[i])
lf_clsBefore <- function(pos, cat, cls, i) sum(pos < pos[i] & cat == cat[i] & cls)
lf_ordTS <- function(prior, pos, cat, cls)
  vapply(seq_along(cat), function(i) lf_ts(prior, lf_clsBefore(pos, cat, cls, i), lf_cntBefore(pos, cat, i)), 0)
lf_tot <- function(cat, c) sum(cat == c)
lf_cnt1 <- function(cat, cls, c) sum(cat == c & cls)
lf_fullTS <- function(prior, cat, cls, c) lf_ts(prior, lf_cnt1(cat, cls, c), lf_tot(cat, c))
lf_maxTot <- function(cat) max(tabulate(match(cat, unique(cat))))
lf_counter <- function(cat, c) lf_tot(cat, c) / (lf_maxTot(cat) + 1)
lf_prior <- c(0, 0.5, 1)
lf_trainStat <- function(pos, cat, cls, kind)
  if (kind == 3L) vapply(cat, function(c) lf_counter(cat, c), 0) else lf_ordTS(lf_prior[kind + 1L], pos, cat, cls)
lf_newStat <- function(cat, cls, kind, c)
  if (kind == 3L) lf_counter(cat, c) else lf_fullTS(lf_prior[kind + 1L], cat, cls, c)
# the bin of a statistic: floor(s * nb) in the Lean; the code adds 1e-6 against rounding
lf_ctrBin <- function(nb, s) floor(s * nb + 1e-6)

# ---- the borders of a predictor, as make_borders() (the Lean covers the midpoint case) ----
lf_borders <- function(x, max_borders) {
  has_nan <- anyNA(x)
  v <- sort(x[!is.na(x)])
  val <- unique(v)
  cum <- cumsum(tabulate(match(v, val)))
  out <- numeric(0)
  if (has_nan && length(val)) { out <- -.Machine$double.xmax; max_borders <- max_borders - 1L }
  m <- length(val)
  if (m < 2L || max_borders < 1L) return(out)
  if (m - 1L <= max_borders) return(c(out, lf_mids(val)))
  # greedy bisection: the bucket whose most even cut gains most (sum of log bucket sizes)
  best <- function(lo, hi) {                   # distinct values lo..hi (from 1); cut after value `cut`
    if (hi <= lo) return(c(gain = -1, lo = lo, hi = hi, cut = -1))
    base <- if (lo > 1L) cum[lo - 1L] else 0
    w <- cum[hi] - base
    a <- lo; b <- hi - 1L
    while (a < b) { c <- (a + b) %/% 2L; if (cum[c] - base < 0.5 * w) a <- c + 1L else b <- c }
    k <- a
    if (k > lo && abs(cum[k - 1L] - base - 0.5 * w) <= abs(cum[k] - base - 0.5 * w)) k <- k - 1L
    wl <- cum[k] - base
    c(gain = log(wl) + log(w - wl) - log(w), lo = lo, hi = hi, cut = k)
  }
  q <- list(best(1L, m))
  cuts <- integer(0)
  while (length(cuts) < max_borders && length(q)) {
    gains <- vapply(q, `[[`, 0, "gain"); los <- vapply(q, `[[`, 0, "lo")
    top <- which(gains == max(gains)); top <- top[which.min(los[top])]
    s <- q[[top]]; q[[top]] <- NULL
    if (s[["cut"]] < 0) next
    cuts <- c(cuts, s[["cut"]])
    if (s[["cut"]] > s[["lo"]]) q <- c(q, list(best(s[["lo"]], s[["cut"]])))
    if (s[["hi"]] > s[["cut"]] + 1) q <- c(q, list(best(s[["cut"]] + 1, s[["hi"]])))
  }
  c(out, lf_mids(val)[sort(cuts)])
}

# ---- the candidates of a data set, in the order the code tries them ------------------
# Returns the splits as rows (type, index, kind, border) with their outcomes on the
# training rows (`T`, rows x candidates) and a function giving the outcomes on new data.
lf_candidates <- function(d, y, loss, border_count = 254L, one_hot_max_size = 2L, nb = 15L) {
  enc <- roadrunner:::.bt_encode(d)
  xf <- enc$xf; xc <- enc$xc; n <- nrow(xf)
  ccard <- lengths(enc$info$levels)
  borders <- lapply(seq_len(ncol(xf)), function(j) lf_borders(xf[, j], border_count))
  cls <- if (loss == "RMSE") y > stats::median(y) else y > 0.5
  pos <- seq_len(n)                             # has_time = TRUE
  S <- list(); T <- list(); nw <- list(); nval <- integer(0)
  add <- function(s, t, f, nv = NA_integer_) {
    S[[length(S) + 1L]] <<- s; T[[length(T) + 1L]] <<- t; nw[[length(nw) + 1L]] <<- f
    nval[length(nval) + 1L] <<- nv
  }
  for (j in seq_len(ncol(xf))) for (k in seq_along(borders[[j]])) local({
    j <- j; b <- borders[[j]][k]
    add(c(0L, j - 1L, 0L, k - 1L), !is.na(xf[, j]) & xf[, j] > b, function(e) !is.na(e$xf[, j]) & e$xf[, j] > b)
  })
  for (c in seq_len(ncol(xc))) if (ccard[c] <= one_hot_max_size && ccard[c] >= 2L)
    for (k in seq_len(ccard[c]) - 1L) local({
      c <- c; k <- k
      add(c(1L, c - 1L, 0L, k), xc[, c] == k, function(e) e$xc[, c] == k)
    })
  for (c in seq_len(ncol(xc))) if (ccard[c] > one_hot_max_size) {
    cat <- xc[, c]
    nv <- length(unique(cat))
    if (nv < 2L) next                           # a predictor with one value has no candidates
    for (kind in 0:3) {
      bin <- lf_ctrBin(nb, lf_trainStat(pos, cat, cls, kind))
      for (k in seq_len(nb) - 1L) local({
        c <- c; kind <- kind; k <- k; cat <- cat
        add(c(2L, c - 1L, kind, k), bin > k,
            function(e) vapply(e$xc[, c], function(v) lf_ctrBin(nb, lf_newStat(cat, cls, kind, v)), 0) > k, nv)
      })
    }
  }
  list(S = do.call(rbind, S), T = do.call(cbind, T), new = nw, nval = nval, borders = borders,
       info = enc$info, cls = cls, xc = xc, n = n)
}

# `divides` and the score of every candidate (the columns of T) on the partition (lf, T[, c])
# at once, from the per-leaf sums (num_eq_sum_leaves, den_eq_sum_leaves): the same numbers
# as lf_divides() and lf_score(), which the tests below confirm on the worked examples.
lf_level <- function(cosine, lam, lf, w, g, T) {
  S1 <- rowsum(w * g * T, lf); S0 <- rowsum(w * g * !T, lf)
  W1 <- rowsum(w * T, lf); W0 <- rowsum(w * !T, lf)
  a0 <- S0 / (W0 + lam); a1 <- S1 / (W1 + lam)
  nu <- colSums(S0 * a0 + S1 * a1); de <- colSums(W0 * a0^2 + W1 * a1^2)
  list(valid = colSums(W0 > 0 & W1 > 0) > 0,
       score = if (cosine) ifelse(de > 0, nu / sqrt(de), 0) else nu)
}

# The fit as the Lean defines it (`boost`), with the code's model-size penalty on the
# statistics (not in the Lean; `model_size_reg = 0` switches it off). With `fit`, every
# level is also compared with the fit's own split: it must divide a leaf and have the best
# score up to rounding, and it is then followed, so a near-tie cannot derail the comparison.
lf_boost <- function(cd, y, w, loss, iterations, depth, eta, l2, cosine, model_size_reg = 0, fit = NULL) {
  n <- cd$n; lam <- lf_lamOf(l2, w)
  bias <- if (loss == "RMSE") sum(w * y) / sum(w) else 0
  F <- rep(bias, n)
  trees <- list(); agree <- 0L; levels <- 0L; path <- numeric(0)
  used <- list()                                 # "predictor:ts" / "predictor:counter" tables in the model
  is_ctr <- cd$S[, 1L] == 2L
  U <- max(1, cd$nval, na.rm = TRUE)
  si <- 0L
  for (t in seq_len(iterations)) {
    p <- stats::plogis(F)
    g <- if (loss == "RMSE") y - F else y - p
    h <- if (loss == "RMSE") rep(1, n) else p * (1 - p)
    lf <- integer(n); ss <- integer(0)
    for (level in seq_len(depth)) {
      tag <- paste0(cd$S[, 2L], ifelse(cd$S[, 3L] == 3L, ":counter", ":ts"))
      mult <- ifelse(is_ctr & !(tag %in% used), (1 + cd$nval / U)^(-model_size_reg), 1)
      mult[!is_ctr] <- 1
      lv <- lf_level(cosine, lam, lf, w, g, cd$T)
      valid <- lv$valid
      sc <- ifelse(valid, lv$score * mult, NA_real_)
      b <- lf_firstBest(sc, valid)
      if (!is.null(fit)) {
        deep <- fit$model$tree_depth[t] >= level
        if (is.na(b) || !deep) {                 # no candidate divides a leaf: the tree stops
          expect_true(is.na(b) && !deep)
          break
        }
        s <- fit$model$splits[si + level, ]
        if (s[1L] == 2L) s[2L] <- fit$model$projections[[s[2L] + 1L]]$cats
        cf <- which(colSums(t(cd$S) == s) == 4L)
        expect_length(cf, 1L)
        expect_true(valid[cf])
        top <- max(sc[valid])
        expect_gte(sc[cf], top - 1e-9 * max(1, abs(top)))
        levels <- levels + 1L
        # when the best score is clear of the others, the code's split is the first best
        if (sum(sc[valid] > top - 1e-9 * max(1, abs(top))) == 1L) { expect_identical(cf, b); agree <- agree + 1L }
        b <- cf
      } else if (is.na(b)) break
      if (is_ctr[b]) used <- c(used, tag[b])
      ss <- c(ss, b)
      lf <- lf + cd$T[, b] * 2^(level - 1L)
    }
    if (!length(ss)) break
    leaf <- eta * lf_newton(lam, lf, w, g, h, 2^length(ss))
    trees[[t]] <- list(splits = ss, leaf = leaf)
    F <- F + leaf[lf + 1L]
    path <- c(path, sum(w * (y - F)^2))
    si <- si + length(ss)
  }
  list(bias = bias, trees = trees, F = F, agree = agree, levels = levels, path = path)
}
# the model's value at new rows (`predict`), the first `m` trees
lf_predict <- function(cd, fit, newdata, m = length(fit$trees)) {
  e <- roadrunner:::.bt_encode(newdata, info = cd$info)
  out <- rep(fit$bias, nrow(e$xf))
  for (t in fit$trees[seq_len(m)]) {
    lf <- integer(nrow(e$xf))
    for (k in seq_along(t$splits)) lf <- lf + cd$new[[t$splits[k]]](e) * 2^(k - 1L)
    out <- out + t$leaf[lf + 1L]
  }
  out
}
# the model of a fit in the same shape
lf_model <- function(cd, fit) {
  m <- fit$model
  sp <- m$splits
  for (r in which(sp[, 1L] == 2L)) sp[r, 2L] <- m$projections[[sp[r, 2L] + 1L]]$cats
  idx <- apply(sp, 1L, function(s) which(colSums(t(cd$S) == s) == 4L))
  ends <- cumsum(m$tree_depth); le <- cumsum(2^m$tree_depth)
  list(bias = m$bias, trees = lapply(seq_along(ends), function(t) list(
    splits = idx[(ends[t] - m$tree_depth[t] + 1L):ends[t]],
    leaf = m$leaf_values[(le[t] - 2^m$tree_depth[t] + 1):le[t]])))
}

# ---- 1. the worked examples -----------------------------------------------------------
test_that("the numeric examples proved in Lean are reproduced", {
  for (nm in c("exA", "exB", "exL", "exS")) {
    e <- G[[nm]]
    X <- as.data.frame(e$X)
    f <- bt(X, e$y, loss_function = e$loss, iterations = e$iterations, depth = e$depth,
            learning_rate = e$learning_rate, l2_leaf_reg = e$l2_leaf_reg,
            score_function = e$score_function, weights = e$w)
    m <- f$model
    expect_equal(e$lam, lf_lamOf(e$l2_leaf_reg, e$w), tolerance = 1e-14, info = nm)
    expect_equal(m$bias, e$bias, tolerance = 1e-14, info = nm)
    expect_equal(m$borders, e$borders, tolerance = 1e-14, info = nm)
    for (j in seq_along(e$borders)) expect_equal(e$borders[[j]], lf_mids(sort(unique(e$X[, j]))))
    expect_identical(m$tree_depth, vapply(e$trees, function(t) nrow(t$splits), 0L), info = nm)
    expect_identical(unname(m$splits), int(do.call(rbind, lapply(e$trees, `[[`, "splits"))), info = nm)
    expect_equal(m$leaf_values, unlist(lapply(e$trees, `[[`, "leaf")), tolerance = 1e-12, info = nm)
    Xn <- stats::setNames(as.data.frame(e$Xnew), names(X))
    for (k in 0:length(e$trees)) {
      expect_equal(predict(f, Xn, type = "link", ntree_end = k), e$staged[k + 1L, ], tolerance = 1e-12, info = nm)
      expect_equal(predict(f, X, type = "link", ntree_end = k), e$fitted[k + 1L, ], tolerance = 1e-12, info = nm)
    }
    # the R copy gives the same trees, and the proved root scores (as num^2 / den for Cosine)
    cd <- lf_candidates(X, e$y, e$loss)
    r <- lf_boost(cd, e$y, e$w, e$loss, e$iterations, e$depth, e$learning_rate, e$l2_leaf_reg,
                  e$score_function == "Cosine")
    expect_equal(lf_model(cd, f), r[c("bias", "trees")], tolerance = 1e-12, info = nm)
    g0 <- if (e$loss == "RMSE") e$y - e$bias else e$y - 0.5
    keys <- vapply(seq_len(ncol(cd$T)), function(c)
      if (!lf_divides(integer(nrow(X)), e$w, cd$T[, c])) NA_real_
      else if (e$score_function == "Cosine") lf_cosKey(e$lam, cd$T[, c] + 0L, e$w, g0)
      else lf_num(e$lam, cd$T[, c] + 0L, e$w, g0), 0)
    expect_equal(keys, e$root_keys, tolerance = 1e-12, info = nm)
    lv <- lf_level(e$score_function == "Cosine", e$lam, integer(nrow(X)), e$w, g0, cd$T)
    expect_identical(unname(lv$valid), !is.na(keys))
    expect_equal(unname(lv$score[lv$valid]), vapply(which(lv$valid), function(c)
      lf_score(e$score_function == "Cosine", e$lam, cd$T[, c] + 0L, e$w, g0), 0), tolerance = 1e-12)
    if (e$loss == "RMSE") {
      expect_equal(colSums(e$w * (e$y - t(e$fitted))^2), e$loss_path, tolerance = 1e-12)
      expect_true(all(diff(e$loss_path) < 0))
    }
  }
  # exL: probabilities and classes of the first tree
  e <- G$exL
  f <- bt(as.data.frame(e$X), e$y, loss_function = "Logloss", iterations = 1L, depth = e$depth,
          learning_rate = e$learning_rate, l2_leaf_reg = e$l2_leaf_reg)
  Xn <- stats::setNames(as.data.frame(e$Xnew), paste0("V", 1:2))
  expect_equal(predict(f, Xn), 1 / (1 + exp(-e$staged[2L, ])), tolerance = 1e-12)
  expect_identical(as.integer(predict(f, Xn, type = "class")) - 1L, as.integer(e$staged[2L, ] > 0))
  # exS: no candidate divides a leaf after the first level
  expect_identical(bt(as.data.frame(G$exS$X), G$exS$y, iterations = 2L, depth = 3L, learning_rate = 1,
                      l2_leaf_reg = 1)$model$tree_depth, c(1L, 1L))
})

test_that("the target-statistic example proved in Lean is reproduced", {
  e <- G$exC
  lev <- c("a", "b", "c")
  d <- data.frame(x = e$x, g = factor(lev[e$cat + 1L]))
  f <- bt(d, e$y, iterations = 1L, depth = e$depth, learning_rate = e$learning_rate, l2_leaf_reg = 1,
          has_time = TRUE, model_size_reg = 0, max_ctr_complexity = 1L)
  m <- f$model
  expect_equal(m$bias, e$bias)
  expect_identical(unname(m$splits), int(e$trees[[1L]]$splits))
  expect_equal(m$leaf_values, e$trees[[1L]]$leaf, tolerance = 1e-12)
  # the tables the model keeps: rows and upper-class rows per level, the largest count
  pr <- m$projections[[1L]]
  expect_identical(pr$tot, int(e$tot)); expect_identical(pr$cnt1, int(e$cnt1)); expect_identical(pr$maxtot, int(e$maxtot))
  expect_identical(e$cls, e$y > stats::median(e$y))
  expect_equal(e$med, stats::median(e$y))
  # the R copies of the statistics give the proved tables
  pos <- seq_along(e$y)
  for (kind in 0:3) {
    expect_equal(lf_trainStat(pos, e$cat, e$cls, kind), e$ord[kind + 1L, ], tolerance = 1e-14)
    expect_equal(floor(15 * e$ord[kind + 1L, ] + 1e-6), e$ord_bin[kind + 1L, ])
    expect_equal(vapply(c(0, 1, 2, 9), function(c) lf_newStat(e$cat, e$cls, kind, c), 0), e$full[kind + 1L, ],
                 tolerance = 1e-14)
  }
  for (kind in 0:2)
    expect_equal(lf_ordTS(lf_prior[kind + 1L], e$pos2, e$cat, e$cls), e$ord2[kind + 1L, ], tolerance = 1e-14)
  # predictions: new rows (an unseen level, a missing number) and the training rows, which
  # are not predicted with the values the fit saw
  dn <- data.frame(x = e$xnew, g = c(lev, "zz")[pmin(e$catnew, 3L) + 1L])
  expect_equal(predict(f, dn), e$pred, tolerance = 1e-12)
  expect_equal(predict(f, d), e$back, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(e$back, e$fitted)))
  cd <- lf_candidates(d, e$y, "RMSE")
  r <- lf_boost(cd, e$y, rep(1, 8), "RMSE", 1L, e$depth, e$learning_rate, 1, TRUE)
  expect_equal(r$F, e$fitted, tolerance = 1e-12)
  expect_equal(lf_model(cd, f), r[c("bias", "trees")], tolerance = 1e-12)
})

# ---- 2. the stored trees are the trees of the specification ---------------------------
bt_random <- function(seed, n, cats = FALSE) {
  set.seed(seed)
  d <- data.frame(a = round(rnorm(n), 1), b = sample(0:4, n, TRUE) + 0, c = runif(n),
                  e = sample(c(0, 1), n, TRUE))
  d$a[sample(n, 3L)] <- NA
  if (cats) {
    d$u <- sample(c("p", "q"), n, TRUE)                              # split by level
    d$g <- factor(sample(letters[1:5], n, TRUE))                     # target statistics
    d$h <- factor(sample(c("k", "l", "m", NA), n, TRUE, c(.4, .3, .2, .1)), exclude = NULL)
    d$one <- factor(rep("z", n))                                     # one value: no candidates
  }
  f <- ifelse(is.na(d$a), 0, d$a) + d$b * (d$c > 0.5) - d$e +
    if (cats) (d$g %in% c("a", "b")) + (d$u == "p") else 0
  list(d = d, y = round(f + rnorm(n), 2), yb = as.numeric(f + rnorm(n) > 1))
}

test_that("numeric predictors: every tree is the tree the Lean definitions grow", {
  agree <- 0L; levels <- 0L
  grid <- expand.grid(loss = c("RMSE", "Logloss"), score = c("Cosine", "L2"), stringsAsFactors = FALSE)
  for (r in seq_len(nrow(grid))) {
    z <- bt_random(10L + r, 60L)
    y <- if (grid$loss[r] == "RMSE") z$y else z$yb
    w <- if (r %% 2L) rep(1, 60L) else { set.seed(r); w <- round(runif(60L, 0, 3), 1); w[1:4] <- 0; w }
    depth <- c(1L, 3L, 2L, 4L)[r]; eta <- c(1, 0.3, 0.5, 0.1)[r]; l2 <- c(3, 0.5, 1, 10)[r]
    f <- bt(z$d, y, loss_function = grid$loss[r], iterations = 4L, depth = depth, learning_rate = eta,
            l2_leaf_reg = l2, score_function = grid$score[r], weights = w)
    cd <- lf_candidates(z$d, y, grid$loss[r])
    expect_equal(f$model$borders, cd$borders, tolerance = 0)
    res <- lf_boost(cd, y, w, grid$loss[r], 4L, depth, eta, l2, grid$score[r] == "Cosine", fit = f)
    expect_equal(lf_model(cd, f), res[c("bias", "trees")], tolerance = 1e-10)
    # the model on the training rows is what boosting ended with (numeric predictors only)
    expect_equal(predict(f, z$d, type = "link"), res$F, tolerance = 1e-10)
    agree <- agree + res$agree; levels <- levels + res$levels
  }
  expect_gt(agree, 0.8 * levels)
})

test_that("one-hot and target-statistic predictors: the trees and the predictions", {
  agree <- 0L; levels <- 0L
  for (r in 1:4) {
    z <- bt_random(30L + r, 80L, cats = TRUE)
    loss <- c("RMSE", "Logloss")[1L + r %% 2L]
    y <- if (loss == "RMSE") z$y else z$yb
    msr <- c(0, 0.5, 0, 2)[r]; cosine <- r <= 2L
    f <- bt(z$d, y, loss_function = loss, iterations = 4L, depth = 3L, learning_rate = 0.4, l2_leaf_reg = 2,
            score_function = if (cosine) "Cosine" else "L2", has_time = TRUE, max_ctr_complexity = 1L,
            model_size_reg = msr)
    cd <- lf_candidates(z$d, y, loss)
    expect_true(all(0:2 %in% cd$S[, 1L]))
    res <- lf_boost(cd, y, rep(1, 80L), loss, 4L, 3L, 0.4, 2, cosine, model_size_reg = msr, fit = f)
    mod <- lf_model(cd, f)
    expect_equal(mod, res[c("bias", "trees")], tolerance = 1e-10)
    agree <- agree + res$agree; levels <- levels + res$levels
    # predictions at new rows: unseen levels, missing values; staged
    set.seed(r)
    dn <- z$d[sample(80L, 30L), ]
    dn$g <- as.character(dn$g); dn$g[1:3] <- "new"; dn$u[4:5] <- NA; dn$a[6:8] <- NA; dn$c[9] <- 100
    dn$h <- as.character(dn$h)
    for (k in c(1L, 4L))
      expect_equal(predict(f, dn, type = "link", ntree_end = k), lf_predict(cd, mod, dn, k), tolerance = 1e-10)
    # the tables of the model are the counts over all rows, the class being y above its median
    for (pr in f$model$projections) {
      cat <- cd$xc[, pr$cats + 1L]
      expect_identical(pr$tot, vapply(pr$keys, function(c) lf_tot(cat, c), 0L))
      expect_identical(pr$cnt1, vapply(pr$keys, function(c) lf_cnt1(cat, cd$cls, c), 0L))
      expect_identical(pr$maxtot, lf_maxTot(cat))
    }
  }
  expect_gt(agree, 0.6 * levels)
})

test_that("the model-size penalty on statistics (tested only, not in the Lean)", {
  # the score of a statistic whose table the model does not hold yet is multiplied by
  # (1 + u / U)^(-model_size_reg); data on which the penalty decides between a numeric
  # predictor and the statistics
  kinds <- character(0)
  for (seed in c(3L, 5L)) for (msr in c(0, 0.5, 1)) {
    set.seed(seed); n <- 80L
    g <- factor(sample(letters[1:6], n, TRUE)); h <- factor(sample(LETTERS[1:3], n, TRUE))
    eff <- c(-2, -1, 0, 0, 1, 2)[as.integer(g)]
    d <- data.frame(x = eff + rnorm(n, sd = 1.2), g = g, h = h)
    y <- round(eff + 0.7 * (h == "A") + rnorm(n, sd = 0.5), 2)
    f <- bt(d, y, iterations = 3L, depth = 3L, learning_rate = 0.4, l2_leaf_reg = 2, has_time = TRUE,
            max_ctr_complexity = 1L, model_size_reg = msr)
    cd <- lf_candidates(d, y, "RMSE")
    res <- lf_boost(cd, y, rep(1, n), "RMSE", 3L, 3L, 0.4, 2, TRUE, model_size_reg = msr, fit = f)
    expect_equal(lf_model(cd, f), res[c("bias", "trees")], tolerance = 1e-10)
    kinds <- c(kinds, paste(f$model$splits[, 1L], collapse = ""))
  }
  expect_gt(length(unique(kinds)), 3L)           # the penalty changed the trees
})

test_that("borders: the documented greedy rule, bins, and the two forms of a split", {
  set.seed(5)
  for (r in 1:6) {
    n <- 200L
    x <- switch(r, round(rnorm(n), 1), rexp(n), sample(0:30, n, TRUE) + 0, rnorm(n), c(rep(0, 150), 1:50), runif(n))
    if (r %in% c(2L, 4L)) x[sample(n, 9L)] <- NA
    bc <- c(5L, 12L, 7L, 254L, 3L, 31L)[r]
    f <- bt(data.frame(x = x), rnorm(n), iterations = 1L, depth = 1L, border_count = bc)
    b <- f$model$borders[[1L]]
    expect_equal(b, lf_borders(x, bc), tolerance = 0)
    expect_lte(length(b), bc)
    expect_false(is.unsorted(b, strictly = TRUE))
    # lt_binOf_iff: bin > k is x > border k; a missing value is in bin 0
    bin <- vapply(x, function(v) lf_binOf(b, v), 0L)
    for (k in seq_along(b)) expect_identical(bin > k - 1L, !is.na(x) & x > b[k])
    if (r == 4L) {                               # all midpoints kept: the bin is the rank (binOf_mids)
      expect_equal(b[-1L], lf_mids(sort(unique(x))))
      expect_identical(bin[!is.na(x)], match(x[!is.na(x)], sort(unique(x))))
    }
  }
})

# ---- 3. the proved consequences, numerically ------------------------------------------
test_that("scores: the sums of the code, the objective behind them, the cosine", {
  set.seed(2)
  n <- 40L
  lf <- sample(0:5, n, TRUE); w <- round(runif(n, 0, 2), 1); g <- rnorm(n); lam <- 0.7
  S <- tapply(w * g, lf, sum); W <- tapply(w, lf, sum)
  nu <- lf_num(lam, lf, w, g); de <- lf_den(lam, lf, w, g)
  expect_equal(nu, sum(S^2 / (W + lam)))                         # num_eq_sum_leaves
  expect_equal(de, sum(W * (S / (W + lam))^2))                   # den_eq_sum_leaves
  expect_lte(de, nu)                                             # den_le_num
  expect_equal(lf_den(0, lf, w, g), lf_num(0, lf, w, g))         # den_eq_num
  expect_equal(lf_cosKey(0, lf, w, g), lf_num(0, lf, w, g))      # cosKey_lam_zero
  expect_equal(lf_cosScore(nu, de)^2, lf_cosKey(lam, lf, w, g))  # cosScore_eq_sqrt
  obj <- function(v) sum(w * (g - v[as.character(lf)])^2) + lam * sum(v^2)
  a <- S / (W + lam)
  expect_equal(obj(0 * a) - obj(a), nu)                          # obj_drop
  for (k in 1:5) expect_gte(obj(a + rnorm(6)), obj(a))           # step_minimises
  for (eta in c(0.1, 1, 1.7, 2)) {                               # sqLoss_step, sqLoss_step_le
    dec <- sum(w * g^2) - sum(w * (g - eta * lf_step(lam, lf, w, g))^2)
    expect_equal(dec, 2 * eta * nu - eta^2 * de)
    expect_gte(dec, eta * (2 - eta) * nu - 1e-12)
    expect_lte(dec, nu^2 / de + 1e-12)                           # linesearch_le
  }
  expect_equal(2 * (nu / de) * nu - (nu / de)^2 * de, nu^2 / de) # linesearch_eq
  expect_lte(lf_num(0, lf %/% 2L, w, g), lf_num(0, lf, w, g))    # num_mono_refine
  expect_gt(lf_num(1, c(0, 0), c(1, 1), c(1, 1)), lf_num(1, c(0, 1), c(1, 1), c(1, 1)))  # num_not_mono_of_lam
})

test_that("squared error: the training loss falls by 2 eta num - eta^2 den at every tree", {
  z <- bt_random(3L, 70L)
  w <- rep(c(1, 2), 35L)
  for (eta in c(0.5, 1.9)) {
    f <- bt(z$d, z$y, iterations = 6L, depth = 3L, learning_rate = eta, l2_leaf_reg = 1, weights = w)
    cd <- lf_candidates(z$d, z$y, "RMSE")
    res <- lf_boost(cd, z$y, w, "RMSE", 6L, 3L, eta, 1, TRUE, fit = f)
    path <- vapply(0:6, function(k) sum(w * (z$y - predict(f, z$d, ntree_end = k))^2), 0)
    expect_equal(path[-1L], res$path, tolerance = 1e-10)
    expect_true(all(diff(path) <= 0))            # sqLoss_boost_le
  }
  # the starting value: the weighted mean (bias_minimises); 0 for the logistic loss
  expect_equal(f$model$bias, sum(w * z$y) / sum(w))
  expect_identical(bt(z$d, z$yb, loss_function = "Logloss", iterations = 2L)$model$bias, 0)
})

test_that("the first m trees are the fit with m iterations (boost_take)", {
  z <- bt_random(4L, 60L, cats = TRUE)
  a <- list(depth = 3L, learning_rate = 0.3, has_time = TRUE, max_ctr_complexity = 1L)
  f6 <- do.call(bt, c(list(z$d, z$y, iterations = 6L), a))
  f2 <- do.call(bt, c(list(z$d, z$y, iterations = 2L), a))
  expect_identical(f2$model$splits, f6$model$splits[seq_len(sum(f2$model$tree_depth)), , drop = FALSE])
  expect_identical(predict(f2, z$d), predict(f6, z$d, ntree_end = 2L))
})

test_that("invariances: response, weights, row order, repeated and transformed columns", {
  z <- bt_random(6L, 80L)
  w <- round(runif(80L, 0.5, 2), 1)
  a <- list(iterations = 5L, depth = 3L, learning_rate = 0.3, l2_leaf_reg = 2)
  for (score in c("Cosine", "L2")) {
    f <- do.call(bt, c(list(z$d, z$y, weights = w, score_function = score), a))
    # boost_affine: y -> a y + b, a of either sign
    for (ab in list(c(3, -2), c(-0.5, 7))) {
      f2 <- do.call(bt, c(list(z$d, ab[1L] * z$y + ab[2L], weights = w, score_function = score), a))
      expect_identical(f2$model$splits, f$model$splits)
      expect_equal(f2$model$leaf_values, ab[1L] * f$model$leaf_values, tolerance = 1e-9)
      expect_equal(predict(f2, z$d), ab[1L] * predict(f, z$d) + ab[2L], tolerance = 1e-9)
    }
    # boost_weight_scale: a common factor on the weights
    f3 <- do.call(bt, c(list(z$d, z$y, weights = 4 * w, score_function = score), a))
    expect_identical(f3$model$splits, f$model$splits)
    expect_equal(f3$model$leaf_values, f$model$leaf_values, tolerance = 1e-10)
    # boost_comp_equiv: the order of the rows
    o <- sample(80L)
    f4 <- do.call(bt, c(list(z$d[o, ], z$y[o], weights = w[o], score_function = score), a))
    expect_identical(f4$model$splits, f$model$splits)
    expect_equal(f4$model$leaf_values, f$model$leaf_values, tolerance = 1e-10)
    # boost_append_dup: a copy of a column placed after the others
    f5 <- do.call(bt, c(list(cbind(z$d, a2 = z$d$a, c2 = z$d$c), z$y, weights = w, score_function = score), a))
    expect_identical(f5$model$splits, f$model$splits)
    expect_equal(f5$model$leaf_values, f$model$leaf_values, tolerance = 1e-12)
    # binOf_mids_map: a strictly increasing transformation of a predictor (all midpoints kept)
    d6 <- z$d; d6$c <- exp(3 * d6$c); d6$b <- d6$b^3
    f6 <- do.call(bt, c(list(d6, z$y, weights = w, score_function = score), a))
    expect_identical(f6$model$splits, f$model$splits)
    expect_equal(predict(f6, d6), predict(f, z$d), tolerance = 1e-10)
    # binOf_mids_affine: an increasing affine transformation, new rows included
    d7 <- z$d; d7$c <- 2 * d7$c - 1
    f7 <- do.call(bt, c(list(d7, z$y, weights = w, score_function = score), a))
    dn <- data.frame(a = c(0.33, NA, -1), b = c(2.5, 0, 9), c = c(0.123, 0.5, 0.987), e = c(0.5, 1, 0))
    dn7 <- dn; dn7$c <- 2 * dn7$c - 1
    expect_equal(predict(f7, dn7), predict(f, dn), tolerance = 1e-10)
  }
})

test_that("target statistics: ranges, no leakage, training against prediction", {
  set.seed(8)
  n <- 50L
  cat <- sample(0:6, n, TRUE); cls <- runif(n) > 0.5; pos <- sample(n) - 1L
  for (kind in 0:2) {
    s <- lf_ordTS(lf_prior[kind + 1L], pos, cat, cls)
    expect_true(all(s >= 0 & s <= 1))                              # ordTS_mem
    # ordTS_update_self, ordTS_update_later: a row's own class, and any later row's, do not matter
    for (i in c(1L, 17L, 50L)) {
      cls2 <- cls; cls2[pos >= pos[i]] <- !cls2[pos >= pos[i]]
      expect_identical(lf_ordTS(lf_prior[kind + 1L], pos, cat, cls2)[i], s[i])
    }
    # ordTS_first: the first row of each value gets the prior
    first <- vapply(seq_len(n), function(i) pos[i] == min(pos[cat == cat[i]]), NA)
    expect_true(all(s[first] == lf_prior[kind + 1L]))
    # ordTS_comp_equiv: renaming the rows
    o <- sample(n)
    expect_identical(lf_ordTS(lf_prior[kind + 1L], pos[o], cat[o], cls[o]), s[o])
    # lt_ctrBin_iff (exact floor), and the code's 1e-6 does not change a bin here
    bin <- floor(round(2 * 15 * s * 2 * (vapply(seq_len(n), function(i) lf_cntBefore(pos, cat, i), 0) + 1)) /
                   (4 * (vapply(seq_len(n), function(i) lf_cntBefore(pos, cat, i), 0) + 1)))
    expect_identical(lf_ctrBin(15L, s), bin)
    for (k in 0:14) expect_identical(bin > k, s >= (k + 1) / 15 - 1e-12)
  }
  # cntBefore_lt_tot; tot_eq_cntBefore_add for the last row
  cb <- vapply(seq_len(n), function(i) lf_cntBefore(pos, cat, i), 0L)
  expect_true(all(cb < vapply(cat, function(c) lf_tot(cat, c), 0L)))
  last <- which.max(pos)
  expect_identical(lf_tot(cat, cat[last]), cb[last] + 1L)
  # counter_lt_one, fullTS_unseen, counter_unseen
  expect_true(all(vapply(0:6, function(c) lf_counter(cat, c), 0) < 1))
  expect_identical(c(lf_fullTS(0.5, cat, cls, 99), lf_counter(cat, 99)), c(0.5, 0))
})

test_that("logistic loss: gradient, curvature, the parabola bound and the class", {
  set.seed(9)
  n <- 60L
  F <- rnorm(n, sd = 2); y <- rbinom(n, 1, 0.4); w <- runif(n)
  p <- 1 / (1 + exp(-F)); g <- y - p; h <- p * (1 - p)
  loss <- function(F) sum(w * (log1p(exp(F)) - y * F))
  eps <- 1e-6                                                       # hasDerivAt_rowLoss, hasDerivAt_sigmoid
  expect_equal((log1p(exp(F + eps)) - y * (F + eps) - log1p(exp(F - eps)) + y * (F - eps)) / (2 * eps), -g,
               tolerance = 1e-6)
  expect_equal((stats::plogis(F + eps) - stats::plogis(F - eps)) / (2 * eps), h, tolerance = 1e-6)
  expect_true(all(h <= 0.25))                                       # sigmoid_var_le
  for (k in 1:5) {                                                  # logLoss_upper
    d <- rnorm(n, sd = k)
    expect_lte(loss(F + d), loss(F) - sum(w * g * d) + sum(w * d^2) / 8 + 1e-10)
  }
  # logLoss_newton_le: the step of the code when eta W <= 8 (H + lam) in every leaf
  lf <- sample(0:3, n, TRUE); lam <- 0.5
  G <- tapply(w * g, lf, sum); H <- tapply(w * h, lf, sum); W <- tapply(w, lf, sum)
  eta <- min(8 * (H + lam) / W)
  expect_lte(loss(F + (eta * G / (H + lam))[as.character(lf)]), loss(F))
  # a fit: probabilities are the logistic function of the link, the class is link > 0
  z <- bt_random(12L, 80L)
  f <- bt(z$d, z$yb, loss_function = "Logloss", iterations = 5L, depth = 2L, learning_rate = 0.5)
  li <- predict(f, z$d, type = "link")
  expect_equal(predict(f, z$d), 1 / (1 + exp(-li)), tolerance = 1e-14)
  expect_identical(as.integer(predict(f, z$d, type = "class")) - 1L, as.integer(li > 0))  # half_lt_sigmoid_iff
})
