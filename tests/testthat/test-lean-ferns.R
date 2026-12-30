# ferns() against its formal specification in dev/lean/core/RR/Ferns.
#
# ferns() is randomised. The specification is a function of the random draws:
# the tests of every fern (fit$splits) and its bootstrap bag (the `inbag`
# matrix that the internal .ferns_fit(keep_inbag = TRUE) adds to the fit; the
# exported ferns() does not return it). What Lean proves is listed in
# dev/lean/core/README-ferns.md. The tests here tie the code to it in three ways:
#  1. the worked examples of RR/Ferns/Golden.lean (leaves, bag counts, exact
#     ratios, predictions, out-of-bag classes and error) must be reproduced:
#     exA by the fit itself at the seed its draws were recorded from, exT (with
#     exact ties) through the engine's prediction entry point;
#  2. line-by-line R copies of the Lean definitions, fed the draws of a fit,
#     must give the fit's counts, scores, out-of-bag results and predictions,
#     on random data with ties, missing values and every kind of column;
#  3. the proved consequences (shares add up to one, empty leaves, products of
#     ratios, out-of-bag honesty, invariances, margins) are checked at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-ferns-golden.R")))

# ---- the definitions of RR/Ferns/Basic.lean ----------------------------------
# A column is a vector (double, integer, or integer level codes); kind is
# 0 = real, 1 = integer, 2 = level subset, as in .ferns_columns().
spec_eval <- function(col, kind, thr, mask) {                # RR.Ferns.Test.eval
  if (kind == 2L) {
    code <- as.integer(col)
    ifelse(is.na(code), FALSE, bitwAnd(bitwShiftR(mask, pmax(code, 1L) - 1L), 1L) == 1L)
  } else if (is.na(thr)) {
    rep(FALSE, length(col))
  } else {
    ifelse(is.na(col), FALSE, col < thr)
  }
}
spec_leaf <- function(cols, kind, var, thr, mask) {          # RR.Ferns.leafIdx (0-based)
  leaf <- integer(length(cols[[1L]]))
  for (d in seq_along(var))
    leaf <- leaf + spec_eval(cols[[var[d]]], kind[var[d]], thr[d], mask[d]) * 2L^(d - 1L)
  as.integer(leaf)
}
spec_cnt <- function(lf, y, b, l, k) sum(b[lf == l & y == k])          # RR.Ferns.cnt
spec_leaf_tot <- function(lf, b, l) sum(b[lf == l])                    # RR.Ferns.leafTot
spec_cls_tot <- function(y, b, k) sum(b[y == k])                       # RR.Ferns.clsTot
spec_bag_tot <- function(b) sum(b)                                     # RR.Ferns.bagTot
spec_smooth <- function(C, c, t) (1 + c) / (t + C)                     # RR.Ferns.smooth
spec_ratio <- function(C, c, t, m, n) spec_smooth(C, c, t) / spec_smooth(C, m, n)  # RR.Ferns.ratio
spec_score <- function(C, c, t, m, n)                                  # RR.Ferns.score
  (log(1 + c) - log(t + C)) - (log(1 + m) - log(n + C))
spec_mid_thr <- function(a, b) 0.5 * a + 0.5 * b                       # RR.Ferns.midThr
spec_is_drawn <- function(col, kind, nlev, thr, mask) {                # RR.Ferns.IsDrawn
  obs <- col[!is.na(col)]
  if (kind == 2L) return(is.na(thr) && ((mask >= 1L && mask < 2^(nlev - 1L)) || (nlev < 2L && mask == 0L)))
  if (mask != 0L) return(FALSE)
  if (!length(obs)) return(is.na(thr))
  if (kind == 1L) return(!is.na(thr) && thr %in% obs)
  !is.na(thr) && thr %in% outer(obs, obs, spec_mid_thr)
}
spec_is_pred <- function(s) which(s == max(s))[1L]                     # RR.Lda.IsPred

# ---- the definitions of RR/Ferns/Ensemble.lean -------------------------------
# var, thr, mask are depth x ferns; inbag is n x ferns; y in 1..C.
spec_fit <- function(cols, kind, y, C, var, thr, mask, inbag) {
  n <- length(y); D <- nrow(var); K <- ncol(var); L <- 2L^D
  leaves <- matrix(0L, n, K)
  counts <- array(0L, c(C, L, K))
  ratios <- scores <- array(0, c(C, L, K))
  oob <- matrix(0, n, C); oob_n <- integer(n)
  for (k in seq_len(K)) {
    lf <- spec_leaf(cols, kind, var[, k], thr[, k], mask[, k])         # Fern.leafOf
    b <- inbag[, k]
    for (l in seq_len(L)) for (c in seq_len(C)) {
      cc <- spec_cnt(lf, y, b, l - 1L, c); tt <- spec_leaf_tot(lf, b, l - 1L)
      m <- spec_cls_tot(y, b, c); nn <- spec_bag_tot(b)
      counts[c, l, k] <- as.integer(cc)
      ratios[c, l, k] <- spec_ratio(C, cc, tt, m, nn)                  # Fern.leafRatio
      scores[c, l, k] <- spec_score(C, cc, tt, m, nn)                  # Fern.leafScore
    }
    out <- which(b == 0L)                                              # oobSet
    for (i in out) oob[i, ] <- oob[i, ] + scores[, lf[i] + 1L, k]      # oobScore
    oob_n[out] <- oob_n[out] + 1L                                      # oobN
    leaves[, k] <- lf
  }
  oob_class <- rep(NA_integer_, n)                                     # IsOobClass
  for (i in which(oob_n > 0L)) oob_class[i] <- spec_is_pred(oob[i, ])
  oob[oob_n == 0L, ] <- NA_real_
  tested <- oob_n > 0L
  list(leaves = leaves, counts = counts, ratios = ratios, scores = scores, oob = oob,
       oob_n = oob_n, oob_class = oob_class,
       oob_error = sum(oob_class[tested] != y[tested]) / sum(tested))  # oobError
}
spec_predict <- function(cols, kind, var, thr, mask, scores) {         # predScore
  K <- ncol(var); C <- dim(scores)[1L]
  acc <- matrix(0, length(cols[[1L]]), C)
  for (k in seq_len(K)) {
    lf <- spec_leaf(cols, kind, var[, k], thr[, k], mask[, k])
    acc <- acc + t(scores[, lf + 1L, k, drop = TRUE])
  }
  acc / K
}
spec_margin <- function(s)                                             # RR.Ferns.margin
  t(apply(s, 1L, function(r) vapply(seq_along(r), function(k) r[k] - max(r[-k]), 0)))

# ---- helpers -----------------------------------------------------------------
gold_frame <- function(cols) {
  as.data.frame(lapply(cols, function(cl) switch(cl$kind,
    real = as.double(cl$v), int = as.integer(cl$v),
    factor = factor(letters[cl$v], levels = letters[seq_len(cl$nlev)]))),
    col.names = paste0("x", seq_along(cols)))
}
fit_draws <- function(x, y, ferns, depth, seed, ordered = "subset") {
  px <- roadrunner:::.ferns_columns(x, "x", ordered)
  yr <- roadrunner:::.ferns_response(y, px$n)
  roadrunner:::.ferns_fit(px, yr, as.integer(ferns), as.integer(depth), as.double(seed), 1L,
                          keep_inbag = TRUE, ordered = ordered)
}
fit_cols <- function(x) if (is.matrix(x)) lapply(seq_len(ncol(x)), function(j) x[, j]) else
  lapply(x, function(v) if (is.factor(v)) as.integer(v) else if (is.logical(v)) as.integer(v) else v)
spec_of_fit <- function(fit, x) {
  thr <- fit$splits$threshold
  spec_fit(fit_cols(x), fit$predictors$kind, as.integer(fit$y), length(fit$classes),
           fit$splits$var, thr, fit$splits$subset, fit$inbag)
}
engine_predict <- function(cols, kind, var, thr, mask, scores, C, want_class)
  roadrunner:::ferns_predict_cpp(cols, as.integer(kind), var, thr, mask, scores,
                                 as.character(seq_len(C)), 1L, want_class)
rand_data <- function(n, C, seed, na = TRUE) {
  set.seed(seed)
  x <- data.frame(
    a = round(rnorm(n), 1),                                   # real, tied values
    b = sample(-3:3, n, TRUE),                                # integer
    f = factor(sample(letters[1:5], n, TRUE), levels = letters[1:6]),   # one unused level
    g = runif(n),                                             # real, no ties
    o = factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"), ordered = TRUE),
    l = sample(c(TRUE, FALSE), n, TRUE))
  if (na) for (j in 1:5) x[sample(n, max(1L, n %/% 10L)), j] <- NA
  y <- factor(sample(seq_len(C), n, TRUE), levels = seq_len(C))
  y[seq_len(C)] <- seq_len(C)
  list(x = x, y = y)
}

# ---- 1. the worked examples --------------------------------------------------
test_that("ferns() reproduces the Lean example exA from its recorded draws", {
  g <- golden()$exA
  x <- gold_frame(g$cols); y <- factor(g$y)
  fit <- fit_draws(x, y, g$ferns, g$depth, g$seed)
  # the draws of this seed are the ones the Lean example was built from
  expect_identical(unname(fit$splits$var), g$var)
  expect_identical(unname(fit$splits$threshold), g$threshold)
  expect_identical(unname(fit$splits$subset), g$subset)
  expect_identical(unname(fit$inbag), g$inbag)
  # exA.counts_eq, exA.ratios_eq, exA.scores_eq
  expect_identical(c(fit$leaf_counts), c(g$counts))
  expect_equal(c(exp(fit$leaf_scores)), c(g$ratios), tolerance = 1e-13)
  # exA.oobCount_eq, exA.oobRatios_eq, exA.oobClass_eq, exA.oobError_eq
  expect_identical(fit$oob_n, g$oob_n)
  never <- g$oob_n == 0L
  expect_true(any(never))
  expect_true(all(is.na(fit$oob_scores[never, ])))
  expect_equal(unname(exp(fit$oob_scores[!never, ])), g$oob_ratio[!never, ], tolerance = 1e-13)
  expect_identical(as.integer(fit$oob_class), g$oob_class)
  expect_equal(fit$oob_error, g$oob_error, tolerance = 1e-15)
  # exA.predRatios_eq, exA.exp_predScore, exA.predClass_eq
  nx <- gold_frame(g$newcols)
  sc <- predict(fit, nx, type = "scores")
  expect_equal(unname(exp(g$ferns * sc)), g$pred_ratio, tolerance = 1e-13)
  expect_identical(as.integer(predict(fit, nx)), g$pred_class)
  # the same through the public fit
  pub <- ferns(x, y, ferns = g$ferns, depth = g$depth, seed = g$seed, nthreads = 1)
  expect_identical(pub$leaf_scores, fit$leaf_scores)
  expect_identical(pub$oob_scores, fit$oob_scores)
})

test_that("the R copy of the Lean definitions reproduces the Lean examples", {
  for (g in golden()) {
    kind <- vapply(g$cols, function(cl) switch(cl$kind, real = 0L, int = 1L, factor = 2L), 0L)
    nlev <- vapply(g$cols, function(cl) if (is.null(cl$nlev)) 0L else cl$nlev, 0L)
    cols <- lapply(g$cols, `[[`, "v"); ncols <- lapply(g$newcols, `[[`, "v")
    for (k in seq_len(g$ferns)) for (d in seq_len(g$depth))          # *.drawn, *.bag_size
      expect_true(spec_is_drawn(cols[[g$var[d, k]]], kind[g$var[d, k]], nlev[g$var[d, k]],
                                g$threshold[d, k], g$subset[d, k]))
    expect_true(all(colSums(g$inbag) == length(g$y)))
    s <- spec_fit(cols, kind, g$y, g$C, g$var, g$threshold, g$subset, g$inbag)
    expect_identical(s$leaves, g$leaves)                             # *.leaves_eq
    expect_identical(s$counts, g$counts)                             # *.counts_eq
    expect_equal(s$ratios, g$ratios, tolerance = 1e-14)              # *.ratios_eq
    expect_equal(exp(s$scores), g$ratios, tolerance = 1e-13)         # *.scores_eq
    expect_identical(s$oob_n, g$oob_n)
    expect_identical(s$oob_class, g$oob_class)
    expect_equal(s$oob_error, g$oob_error)
    ok <- g$oob_n > 0L
    expect_equal(exp(s$oob[ok, , drop = FALSE]), g$oob_ratio[ok, , drop = FALSE], tolerance = 1e-13)
    sc <- spec_predict(ncols, kind, g$var, g$threshold, g$subset, s$scores)
    expect_equal(exp(g$ferns * sc), g$pred_ratio, tolerance = 1e-13)
  }
})

test_that("the engine predicts the Lean examples from their tests and ratios, ties included", {
  for (g in golden()) {
    kind <- vapply(g$cols, function(cl) switch(cl$kind, real = 0L, int = 1L, factor = 2L), 0L)
    ncols <- lapply(g$newcols, `[[`, "v")
    thr <- g$threshold; thr[is.na(thr)] <- NA_real_
    sc <- engine_predict(ncols, kind, g$var, thr, g$subset, log(g$ratios), g$C, FALSE)
    expect_equal(unname(exp(g$ferns * sc)), g$pred_ratio, tolerance = 1e-13)
    cl <- engine_predict(ncols, kind, g$var, thr, g$subset, log(g$ratios), g$C, TRUE)
    expect_identical(as.integer(cl), g$pred_class)                   # *.predClass_eq
  }
  # exT has rows where classes 1 and 2 tie exactly: the first is predicted
  gt <- golden()$exT
  tie <- gt$pred_ratio[, 1L] == gt$pred_ratio[, 2L] & gt$pred_ratio[, 1L] >= gt$pred_ratio[, 3L]
  expect_true(any(tie))
  expect_true(all(gt$pred_class[tie] == 1L))
})

# ---- 2. the C++ against the R copy of the definitions -------------------------
test_that("ferns() is the specified function of its draws on random data", {
  cfgs <- list(list(n = 40, C = 2, K = 6, D = 1, ord = "subset"),
               list(n = 60, C = 3, K = 5, D = 3, ord = "subset"),
               list(n = 35, C = 5, K = 7, D = 4, ord = "threshold"),
               list(n = 12, C = 4, K = 3, D = 5, ord = "subset"),
               list(n = 80, C = 3, K = 4, D = 2, ord = "threshold"))
  for (ci in seq_along(cfgs)) {
    cf <- cfgs[[ci]]
    dd <- rand_data(cf$n, cf$C, 100 + ci)
    fit <- fit_draws(dd$x, dd$y, cf$K, cf$D, 7 * ci, cf$ord)
    cols <- fit_cols(dd$x); kind <- fit$predictors$kind; nlev <- fit$predictors$nlev
    expect_identical(kind[5L], if (cf$ord == "subset") 2L else 1L)
    # every bag has n draws and every test is one the specification allows (IsDrawn)
    expect_true(all(colSums(fit$inbag) == cf$n))
    for (k in seq_len(cf$K)) for (d in seq_len(cf$D)) {
      j <- fit$splits$var[d, k]
      expect_true(spec_is_drawn(cols[[j]], kind[j], nlev[j], fit$splits$threshold[d, k],
                                fit$splits$subset[d, k]))
    }
    s <- spec_of_fit(fit, dd$x)
    expect_true(all(s$leaves >= 0L & s$leaves < 2L^cf$D))             # leafIdx_lt
    expect_identical(c(fit$leaf_counts), c(s$counts))
    expect_equal(c(fit$leaf_scores), c(s$scores), tolerance = 1e-14)
    expect_identical(fit$oob_n, s$oob_n)
    expect_equal(unname(fit$oob_scores), s$oob, tolerance = 1e-13)
    expect_identical(as.integer(fit$oob_class), s$oob_class)
    expect_equal(fit$oob_error, s$oob_error)
    # new rows, with missing values in every kind of column
    nd <- rand_data(25, cf$C, 200 + ci)$x
    sp <- spec_predict(fit_cols(nd), kind, fit$splits$var, fit$splits$threshold,
                       fit$splits$subset, s$scores)
    pc <- predict(fit, nd, type = "scores")
    expect_equal(unname(pc), sp, tolerance = 1e-13)
    expect_identical(as.integer(predict(fit, nd)), apply(pc, 1L, spec_is_pred))
  }
})

test_that("a numeric matrix and a column that is never observed follow the specification", {
  set.seed(5)
  x <- cbind(round(rnorm(30), 1), NA_real_, rnorm(30))
  y <- factor(sample(1:3, 30, TRUE))
  fit <- fit_draws(x, y, 8, 3, 3)
  never <- fit$splits$var == 2L
  expect_true(any(never))
  expect_true(all(is.na(fit$splits$threshold[never])))               # IsDrawn: no threshold
  s <- spec_of_fit(fit, x)
  expect_identical(c(fit$leaf_counts), c(s$counts))
  expect_equal(c(fit$leaf_scores), c(s$scores), tolerance = 1e-14)
  expect_equal(unname(fit$oob_scores), s$oob, tolerance = 1e-13)
  # every row fails such a test (eval_thr_none): its bit is 0 in every leaf index
  for (k in seq_len(8)) for (d in which(never[, k]))
    expect_true(all(bitwAnd(bitwShiftR(s$leaves[, k], d - 1L), 1L) == 0L))
})

test_that("the three kinds of test are evaluated as specified, missing values included", {
  # threshold tests on integers: any threshold, extreme values, NA (the unsigned-key trick)
  v <- c(NA, -.Machine$integer.max, -7L, -1L, 0L, 1L, 2L, 3L, 1000L, .Machine$integer.max)
  thrs <- c(-Inf, -1e10, -2147483647, -2147483646.5, -0.5, 0, 0.5, 2, 2.5, 3, 1e3, 2147483646.5,
            2147483647, 1e10, Inf, NA)
  sc <- array(c(0, 0, 0, 1), c(2L, 2L, 1L))            # class 2 scores 1 where the bit is set
  for (t in thrs) {
    got <- engine_predict(list(v), 1L, matrix(1L, 1, 1), matrix(t, 1, 1), matrix(0L, 1, 1), sc, 2L, FALSE)
    expect_identical(unname(got[, 2L]) == 1, spec_eval(v, 1L, t, 0L))
  }
  # threshold tests on doubles: NA and NaN fail, infinities compare
  w <- c(NA, NaN, -Inf, -1, 0, 0.5, 1, Inf)
  for (t in c(-Inf, -1, 0.25, 0.5, 1, Inf, NA)) {
    got <- engine_predict(list(w), 0L, matrix(1L, 1, 1), matrix(t, 1, 1), matrix(0L, 1, 1), sc, 2L, FALSE)
    expect_identical(unname(got[, 2L]) == 1, spec_eval(w, 0L, t, 0L))
  }
  # subset tests: every mask the code can draw for 5 levels; NA fails (eval_sub_missing);
  # the last level fails (eval_sub_last); the complement mask is the opposite on
  # observed levels (eval_sub_compl)
  codes <- c(NA, 1:5)
  for (m in 1:15) {
    got <- engine_predict(list(codes), 2L, matrix(1L, 1, 1), matrix(NA_real_, 1, 1), matrix(m, 1, 1), sc, 2L, FALSE)
    bit <- unname(got[, 2L]) == 1
    expect_identical(bit, spec_eval(codes, 2L, NA_real_, m))
    expect_false(bit[1L]); expect_false(bit[6L])
    expect_identical(spec_eval(1:5, 2L, NA_real_, 31L - m), !spec_eval(1:5, 2L, NA_real_, m))
  }
  # the leaf index: bit d is the outcome of test d (testBit_leafIdx)
  x <- list(c(0.2, 0.7, 0.7, NA), c(1L, 5L, 2L, 2L))
  var <- matrix(c(1L, 2L, 1L), 3, 1); thr <- matrix(c(0.5, 3, 1), 3, 1)
  scl <- array(rbind(0:7, 0), c(2L, 8L, 1L))           # class 1 scores the leaf index
  got <- engine_predict(x, c(0L, 1L), var, thr, matrix(0L, 3, 1), scl, 2L, FALSE)
  expect_identical(unname(got[, 1L]), c(1 + 2 + 4, 0 + 0 + 4, 0 + 2 + 4, 0 + 2 + 0))
  expect_identical(as.integer(got[, 1L]), spec_leaf(x, c(0L, 1L), var[, 1L], thr[, 1L], c(0L, 0L, 0L)))
})

test_that("the predicted class is the first largest score", {
  sc <- array(c(0, 0, 0,   1, 2, 2,   3, 1, 3,   -1, -1, -2), c(3L, 4L, 1L))
  x <- list(c(0, 1, 0, 1), c(0, 0, 1, 1))              # leaves 3, 2, 1, 0 with thresholds 0.5
  cl <- engine_predict(x, c(0L, 0L), matrix(1:2, 2, 1), matrix(0.5, 2, 1), matrix(0L, 2, 1), sc, 3L, TRUE)
  expect_identical(as.integer(cl), c(1L, 1L, 2L, 1L))
  expect_identical(as.integer(cl), apply(t(sc[, 4:1, 1L]), 1L, spec_is_pred))
})

# ---- 3. the proved consequences at the fit ------------------------------------
test_that("leaf shares add up to one, empty leaves are uniform, counts add up", {
  dd <- rand_data(50, 4, 11)
  fit <- fit_draws(dd$x, dd$y, 6, 4, 5)
  C <- 4L; n <- 50L; y <- as.integer(dd$y)
  s <- spec_of_fit(fit, dd$x)
  saw_empty <- FALSE
  for (k in 1:6) {
    b <- fit$inbag[, k]; cn <- fit$leaf_counts[, , k]
    ny <- vapply(1:C, function(c) spec_cls_tot(y, b, c), 0)
    expect_identical(as.numeric(rowSums(cn)), ny)                      # sum_cnt_leaf
    expect_identical(sum(ny), as.numeric(n))                           # sum_clsTot, bag size
    prior <- (1 + ny) / (n + C)
    expect_equal(sum(prior), 1)                                        # Fern.sum_bag_share
    share <- exp(fit$leaf_scores[, , k]) * prior                       # smoothed leaf shares
    expect_equal(colSums(share), rep(1, 16), tolerance = 1e-12)        # Fern.sum_leaf_share
    expect_true(all(share > 0 & share < 1))                            # smooth_pos, smooth_lt_one
    empty <- which(colSums(cn) == 0)
    saw_empty <- saw_empty || length(empty) > 0L
    for (l in empty)                                                   # Fern.leafRatio_empty
      expect_equal(unname(exp(fit$leaf_scores[, l, k])), (1 / C) / prior, tolerance = 1e-12)
    tt <- colSums(cn)                                                  # smooth_eq_mix
    for (l in which(tt > 0))
      expect_equal(share[, l], tt[l] / (tt[l] + C) * (cn[, l] / tt[l]) + C / (tt[l] + C) / C,
                   tolerance = 1e-12)
    # a positive score: the class is over-represented in the leaf (score_pos_iff)
    expect_identical(fit$leaf_scores[, , k] > 1e-12, share - prior > 1e-12)
  }
  expect_true(saw_empty)
})

test_that("the largest mean score is the largest product of ratios", {
  dd <- rand_data(40, 3, 21)
  fit <- fit_draws(dd$x, dd$y, 5, 2, 9)
  s <- spec_of_fit(fit, dd$x)
  nd <- rand_data(30, 3, 22)$x
  cols <- fit_cols(nd)
  prodr <- matrix(1, 30, 3)
  for (k in 1:5) {
    lf <- spec_leaf(cols, fit$predictors$kind, fit$splits$var[, k], fit$splits$threshold[, k],
                    fit$splits$subset[, k])
    prodr <- prodr * t(s$ratios[, lf + 1L, k])                         # predRatio
  }
  sc <- predict(fit, nd, type = "scores")
  expect_equal(unname(exp(5 * sc)), prodr, tolerance = 1e-12)          # exp_predScore
  srt <- t(apply(prodr, 1L, sort, decreasing = TRUE))
  clear <- srt[, 1L] > srt[, 2L] * (1 + 1e-9)
  expect_identical(as.integer(predict(fit, nd))[clear],                # isPred_predScore_iff
                   apply(prodr, 1L, spec_is_pred)[clear])
  # out of bag: sums, and the same class on the mean scale (isPred_oobScore_div)
  ok <- fit$oob_n > 0L
  expect_identical(apply(fit$oob_scores[ok, ] / fit$oob_n[ok], 1L, spec_is_pred),
                   as.integer(fit$oob_class)[ok])
})

test_that("out-of-bag scores of a row do not depend on the row's own class or predictors", {
  dd <- rand_data(40, 3, 31, na = FALSE)
  fit <- fit_draws(dd$x, dd$y, 6, 3, 4)
  for (i in c(5L, 17L, 33L)) {
    expect_gt(fit$oob_n[i], 0L)
    y2 <- dd$y; y2[i] <- levels(dd$y)[as.integer(dd$y[i]) %% 3L + 1L]
    fit2 <- fit_draws(dd$x, y2, 6, 3, 4)
    expect_identical(fit2$inbag, fit$inbag)             # the draws do not depend on y
    expect_identical(fit2$splits, fit$splits)
    expect_equal(fit2$oob_scores[i, ], fit$oob_scores[i, ], tolerance = 1e-14)   # oobScore_of_y
    expect_false(isTRUE(all.equal(fit2$leaf_scores, fit$leaf_scores)))
  }
  # in the R copy: the leaf tables behind row i's out-of-bag score are unchanged when
  # row i's predictors are replaced (cnt_of_oob, oobScore_of_X)
  i <- 5L
  x2 <- dd$x; x2[i, ] <- dd$x[9L, ]
  s <- spec_of_fit(fit, dd$x)
  s2 <- spec_fit(fit_cols(x2), fit$predictors$kind, as.integer(dd$y), 3L, fit$splits$var,
                 fit$splits$threshold, fit$splits$subset, fit$inbag)
  oobk <- which(fit$inbag[i, ] == 0L)
  expect_identical(s2$scores[, , oobk], s$scores[, , oobk])
})

test_that("integer tests are invariant under increasing transformations; midpoint tests only under affine ones", {
  dd <- rand_data(45, 3, 41)
  fit <- fit_draws(dd$x, dd$y, 8, 3, 6)
  # integer column: a strictly increasing map with the same draws (leafIdx_mapThr, intThr_map)
  x2 <- dd$x; x2$b <- as.integer(x2$b^3L + 2L * x2$b)
  fit2 <- fit_draws(x2, dd$y, 8, 3, 6)
  expect_identical(fit2$inbag, fit$inbag)
  expect_identical(fit2$leaf_counts, fit$leaf_counts)
  expect_identical(fit2$leaf_scores, fit$leaf_scores)
  expect_identical(fit2$oob_scores, fit$oob_scores)
  tb <- fit$splits$var == 2L
  expect_true(any(tb))
  expect_identical(fit2$splits$threshold[tb], fit$splits$threshold[tb]^3 + 2 * fit$splits$threshold[tb])
  # real columns: an increasing affine map (exact in doubles) (midThr_map_affine)
  x3 <- dd$x; x3$a <- 4 * x3$a - 8; x3$g <- 0.5 * x3$g + 1
  fit3 <- fit_draws(x3, dd$y, 8, 3, 6)
  expect_identical(fit3$leaf_counts, fit$leaf_counts)
  expect_identical(fit3$leaf_scores, fit$leaf_scores)
  # a midpoint test is not invariant under a strictly increasing map
  # (midTest_not_invariant): drawn values 0 and 2, row value 3/2, map v^3
  sc <- array(c(0, 0, 0, 1), c(2L, 2L, 1L))
  bit <- function(v, a, b) engine_predict(list(v), 0L, matrix(1L, 1, 1), matrix(spec_mid_thr(a, b), 1, 1),
                                          matrix(0L, 1, 1), sc, 2L, FALSE)[, 2L] == 1
  expect_false(bit(1.5, 0, 2))
  expect_true(bit(1.5^3, 0^3, 2^3))
  # but only for values strictly between the two drawn values (midTest_outside)
  set.seed(2)
  for (r in 1:200) {
    a <- round(rnorm(1), 1); b <- round(rnorm(1), 1); v <- round(rnorm(1), 1)
    if (v > min(a, b) && v < max(a, b)) next
    expect_identical(exp(v) < spec_mid_thr(exp(a), exp(b)), v < spec_mid_thr(a, b))
  }
})

test_that("renaming the classes renames the scores; rows enter only through multiplicities", {
  dd <- rand_data(40, 3, 51)
  fit <- fit_draws(dd$x, dd$y, 6, 3, 8)
  perm <- c(3L, 1L, 2L)                                 # old class k becomes class perm[k]
  y2 <- factor(perm[as.integer(dd$y)], levels = 1:3)
  fit2 <- fit_draws(dd$x, y2, 6, 3, 8)
  expect_identical(fit2$inbag, fit$inbag)
  expect_equal(unname(fit2$leaf_scores[perm, , ]), unname(fit$leaf_scores), tolerance = 1e-14)  # leafRatio_relabel
  expect_equal(unname(fit2$oob_scores[, perm]), unname(fit$oob_scores), tolerance = 1e-13)
  # the predicted class is renamed where the largest score is unique (isPred_relabel_of_unique)
  ok <- fit$oob_n > 0L
  srt <- t(apply(fit$oob_scores[ok, ], 1L, sort, decreasing = TRUE))
  clear <- srt[, 1L] - srt[, 2L] > 1e-9
  expect_identical(as.integer(fit2$oob_class)[ok][clear], perm[as.integer(fit$oob_class)[ok][clear]])
  # in the R copy (the engine cannot be given a bag): reordering the rows with their
  # multiplicities, and splitting a row drawn b times into b rows drawn once, keep
  # every leaf table (Fern.leafRatio_comp)
  cols <- fit_cols(dd$x); kind <- fit$predictors$kind; y <- as.integer(dd$y)
  s <- spec_of_fit(fit, dd$x)
  o <- sample(40)
  s_perm <- spec_fit(lapply(cols, `[`, o), kind, y[o], 3L, fit$splits$var, fit$splits$threshold,
                     fit$splits$subset, fit$inbag[o, ])
  expect_identical(s_perm$counts, s$counts)
  expect_identical(s_perm$scores, s$scores)
  k <- 1L
  rep_rows <- rep(seq_len(40), fit$inbag[, k])          # the bag written out row by row
  s_dup <- spec_fit(lapply(cols, `[`, rep_rows), kind, y[rep_rows], 3L, fit$splits$var[, k, drop = FALSE],
                    fit$splits$threshold[, k, drop = FALSE], fit$splits$subset[, k, drop = FALSE],
                    matrix(1L, length(rep_rows), 1L))
  expect_identical(s_dup$counts[, , 1L], s$counts[, , k])
  expect_identical(s_dup$scores[, , 1L], s$scores[, , k])
})

test_that("margins order the classes as the scores do and probabilities add up to one", {
  dd <- rand_data(60, 4, 61)
  fit <- ferns(dd$x, dd$y, ferns = 30, depth = 3, seed = 2, nthreads = 1)
  nd <- rand_data(20, 4, 62)$x
  sc <- predict(fit, nd, type = "scores")
  m <- roadrunner:::.ferns_margin(sc)
  expect_equal(unname(m), unname(spec_margin(sc)), tolerance = 1e-15)
  for (i in 1:20) {
    expect_identical(order(m[i, ]), order(sc[i, ]))                   # margin_le_margin_iff
    expect_identical(spec_is_pred(m[i, ]), spec_is_pred(sc[i, ]))     # isPred_margin
    expect_identical(m[i, ] >= 0, sc[i, ] >= max(sc[i, ]))            # margin_nonneg_iff
  }
  for (cal in c("logistic", "isotonic")) {
    p <- predict(fit, nd, type = "prob", calibration = cal)
    expect_equal(unname(rowSums(p)), rep(1, 20), tolerance = 1e-12)   # sum_rescaled
    expect_true(all(p > 0 & p < 1))
  }
})
