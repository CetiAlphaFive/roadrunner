# meep() against its formal specification in dev/lean/core/RR/Meep.
#
# What Lean proves is listed in dev/lean/core/README-meep.md. The tests here
# tie the code to it in three ways:
#  1. the worked examples of RR/Meep/Golden.lean, whose out-of-fold matrices,
#     stacking weights, ensemble predictions and residuals are proved exactly,
#     must be reproduced by meep() and its internal functions;
#  2. line-by-line R copies of the Lean definitions must agree with the code
#     on random data (ties, weights, arms, missing predictions);
#  3. the proved consequences (honesty of every column, the optimality
#     conditions of the stacking weights, the bounds, the invariances) are
#     evaluated numerically.
# Everything runs with deterministic learners, `tune = "none"` and a fold
# vector, on one thread.

golden <- function() eval(parse(testthat::test_path("data", "lean-meep-golden.R")))
m_nnls <- function(...) roadrunner:::.meep_nnls(...)
m_combine <- function(...) roadrunner:::.meep_combine(...)
m_apply <- function(...) roadrunner:::.meep_apply_weights(...)

# ---- the three learners of RR/Meep/Simple.lean, as meep adapters -------------
wts <- function(weights, n) if (is.null(weights)) rep(1, n) else weights
ad_ols <- list(fit = function(X, y, family, weights, hp) roadrunner::ols(X, y, weights = weights),
               predict = function(model, newX, family) as.numeric(predict(model, newdata = newX)))
ad_mean <- list(fit = function(X, y, family, weights, hp) { w <- wts(weights, length(y)); sum(w * y) / sum(w) },
                predict = function(model, newX, family) rep(model, nrow(newX)))
ad_origin <- list(fit = function(X, y, family, weights, hp) {
                    w <- wts(weights, length(y)); sum(w * X[, 1] * y) / sum(w * X[, 1]^2) },
                  predict = function(model, newX, family) model * newX[, 1])
ADS <- list(ols = ad_ols, mean = ad_mean, origin = ad_origin)
run <- function(X, y, ..., learners = ADS)
  roadrunner::meep(X, y, learners = learners, tune = "none", ...)

# ---- RR/Meep/Simple.lean: the same learners as `Learner`s ---------------------
# A Learner is function(s, d, a): training rows s, data d (columns x, y, w), predictor a.
sp_meanL <- function(s, d, a) sum(d$w[s] * d$y[s]) / sum(d$w[s])                  # meanL
sp_originL <- function(s, d, a)                                                  # originL
  sum(d$w[s] * d$x[s] * d$y[s]) / sum(d$w[s] * d$x[s]^2) * a
sp_olsSlope <- function(s, d) {                                                  # olsSlope
  w <- d$w[s]; x <- d$x[s]; y <- d$y[s]
  (sum(w) * sum(w * x * y) - sum(w * x) * sum(w * y)) / (sum(w) * sum(w * x^2) - sum(w * x)^2)
}
sp_olsIcpt <- function(s, d)                                                     # olsIcpt
  (sum(d$w[s] * d$y[s]) - sp_olsSlope(s, d) * sum(d$w[s] * d$x[s])) / sum(d$w[s])
sp_olsL <- function(s, d, a) sp_olsIcpt(s, d) + sp_olsSlope(s, d) * a             # olsL
SPL <- list(ols = sp_olsL, mean = sp_meanL, origin = sp_originL)

# ---- RR/Meep/Crossfit.lean ---------------------------------------------------
sp_trainRows <- function(f, rows, k) rows[f[rows] != k]                          # trainRows
sp_oof <- function(L, f, rows, d, x, i) {                                        # oof
  tr <- sp_trainRows(f, rows, f[i])
  if (length(tr) < 2) NA_real_ else L(tr, d, x[i])
}
sp_oofMat <- function(Ls, f, rows, d, x)                                         # oofMat
  vapply(Ls, function(L) vapply(seq_along(x), function(i) sp_oof(L, f, rows, d, x, i), 0),
         numeric(length(x)))
sp_sanitize <- function(lim, p) if (lim < abs(p)) NA_real_ else p                # sanitize
sp_residual <- function(y, yhat) y - yhat                                        # residual

# ---- RR/Meep/Folds.lean ------------------------------------------------------
# pos (from zero) is the position of each row in the shuffled order `ord`
sp_dealFold <- function(K, pos) pos %% K                                         # dealFold
sp_clusterFold <- function(K, cpos, cl) cpos[cl] %% K                            # clusterFold

# ---- RR/Meep/Stack.lean ------------------------------------------------------
sp_fit <- function(Z, b) as.numeric(Z %*% b)                                     # RR.Ols.fit
sp_wrss <- function(w, Z, y, b) sum(w * (y - sp_fit(Z, b))^2)                    # RR.Ols.wrss
sp_score <- function(w, Z, y, b)                                                 # RR.Ols.score
  vapply(seq_len(ncol(Z)), function(j) sum(w * Z[, j] * (y - sp_fit(Z, b))), 0)
sp_kkt <- function(w, Z, y, b, tol) {                                            # NNKKT
  s <- sp_score(w, Z, y, b)
  all(b >= 0) && all(s <= tol) && all(abs(s * b) <= tol)
}
# LHStop: least squares on the passive set P, positive there, small score elsewhere
sp_lhStop <- function(tol, w, Z, y, P, b, eps) {
  s <- sp_score(w, Z, y, b)
  all(b[!P] == 0) && all(b[P] > 0) && all(abs(s[P]) <= eps) && all(s[!P] <= tol)
}
# the relative rule of .meep_nnls(): nz2, ny2, RelSmall, RelPos, LHStopRel
sp_nz2 <- function(w, Z) colSums(w * Z^2)                                        # nz2
sp_ny2 <- function(w, y) sum(w * y^2)                                            # ny2
sp_relSmall <- function(tol, w, Z, y, b) {                                       # RelSmall
  s <- sp_score(w, Z, y, b)
  s <= 0 | s^2 <= tol^2 * (sp_nz2(w, Z) * sp_ny2(w, y))
}
sp_relPos <- function(tol, w, Z, y, b)                                           # RelPos
  b > 0 & tol^2 * sp_ny2(w, y) < b^2 * sp_nz2(w, Z)
# eps: rounding allowed in "the score is zero on the passive set", relative as well
sp_lhStopRel <- function(tol, w, Z, y, P, b, eps) {                              # LHStopRel
  s <- sp_score(w, Z, y, b)
  all(b[!P] == 0) && all(b[P] > 0) &&
    all(abs(s[P]) <= eps * sqrt(sp_nz2(w, Z)[P] * sp_ny2(w, y))) &&
    all(sp_relSmall(tol, w, Z, y, b)[!P])
}
# the solution by trying every passive set (LSOn + LHStop with tolerance zero)
sp_nnls <- function(w, Z, y, eps = 1e-9) {
  p <- ncol(Z)
  G <- crossprod(Z * sqrt(w)); cv <- as.numeric(crossprod(Z * w, y))
  for (code in 0:(2^p - 1)) {
    P <- bitwAnd(code, 2^(0:(p - 1))) > 0
    b <- numeric(p)
    if (any(P)) {
      sol <- tryCatch(solve(G[P, P, drop = FALSE], cv[P], tol = 1e-12), error = function(e) NULL)
      if (is.null(sol) || any(sol <= 0)) next
      b[P] <- sol
    }
    if (sp_lhStop(eps, w, Z, y, P, b, eps)) return(b)
  }
  NULL
}
sp_stepBack <- function(alpha, b, z) b + alpha * (z - b)                         # stepBack
sp_normalize <- function(b) b / sum(b)                                           # normalize
sp_equalW <- function(A, L) ifelse(seq_len(L) %in% A, 1 / length(A), 0)          # equalW
sp_stackW <- function(A, b) if (sum(b) <= 0) sp_equalW(A, length(b)) else sp_normalize(b)  # stackW
sp_used <- function(row, v) which(!is.na(row) & v > 0)                           # used
sp_applyW <- function(row, v) {                                                  # applyW
  u <- sp_used(row, v)
  if (length(u)) sum(row[u] * (v[u] / sum(v[u]))) else NA_real_
}
sp_isBest <- function(perf, j)                                                   # IsBest
  all(perf[j] <= perf) && all(perf[j] < perf[seq_len(j - 1)])
sp_mse <- function(w, y, p) sum(w * (y - p)^2) / sum(w)                          # mse

# ---- RR/Meep/Calibrate.lean --------------------------------------------------
sp_stepFun <- function(xs, yf, p) {                                              # stepFun
  k <- which(xs <= p)
  if (length(k)) yf[max(k)] else yf[1]
}
sp_clampB <- function(lo, hi, p) min(max(p, lo), hi)                             # clampB
sp_calibrate <- function(xs, yf, lo, hi, p) sp_clampB(lo, hi, sp_stepFun(xs, yf, p))  # calibrate
sp_clipP <- function(eps, p) min(max(p, eps), 1 - eps)                           # clipP
sp_devTerm <- function(eps, y, p)                                                # devTerm
  -2 * (y * log(sp_clipP(eps, p)) + (1 - y) * log(1 - sp_clipP(eps, p)))
sp_deviance <- function(eps, w, y, p)                                            # deviance
  sum(w * mapply(function(a, b) sp_devTerm(eps, a, b), y, p)) / sum(w)

rdata <- function(n, seed, ties = TRUE) {
  set.seed(seed)
  x <- if (ties) sample(1:6, n, replace = TRUE) + 0 else rnorm(n) + 3
  y <- 1 + 0.7 * x + rnorm(n)
  list(x = x, X = matrix(x, n, 1), y = y, w = sample(1:3, n, replace = TRUE) + 0,
       f = sample(rep_len(1:4, n)))
}

# =============================================================================
test_that("golden exA: meep() reproduces the cross-fitted, stacked example", {
  g <- golden()$exA
  X <- matrix(g$x, ncol = 1)
  fit <- run(X, g$y, treatment = g$d, treatment_family = "gaussian", folds = g$folds)
  expect_identical(fit$folds, as.integer(g$folds))
  expect_identical(fit$nuisances, c("outcome", "treatment"))
  for (nm in c("outcome", "treatment")) {
    e <- g[[nm]]
    expect_equal(unname(fit$oof_matrix[[nm]]), e$Z, tolerance = 1e-10, info = nm)
    expect_equal(unname(fit$ensemble_weights[[nm]]), e$v, tolerance = 1e-8, info = nm)
    perf <- fit$learner_cv_perf[fit$learner_cv_perf$nuisance == nm, ]
    expect_equal(perf$loss, e$perf, tolerance = 1e-10, info = nm)
    expect_identical(perf$metric, rep("mse", 3))
  }
  expect_equal(fit$y_hat_oof, g$outcome$pred, tolerance = 1e-8)
  expect_equal(fit$d_hat_oof, g$treatment$pred, tolerance = 1e-8)
  expect_equal(fit$y_resid, g$outcome$res, tolerance = 1e-7)
  expect_equal(fit$d_resid, g$treatment$res, tolerance = 1e-7)
  expect_null(fit$calibrators$outcome)
  # the residual-on-residual slope (exA.theta)
  expect_equal(sum(fit$d_resid * fit$y_resid) / sum(fit$d_resid^2), g$theta, tolerance = 1e-6)
  # the built-in ols learner gives the first column
  b <- run(X, g$y, folds = g$folds, learners = "ols")
  expect_equal(unname(b$oof_matrix$outcome[, "ols"]), g$outcome$Z[, 1], tolerance = 1e-10)
  expect_equal(b$y_hat_oof, g$outcome$Z[, 1], tolerance = 1e-10)
  # per-fold coefficients: ols() on the rows outside the fold (exA.isOLS)
  for (k in 1:3) {
    tr <- g$folds != k
    expect_equal(unname(coef(roadrunner::ols(X[tr, , drop = FALSE], g$y[tr]))),
                 g$outcome$coef[k, ], tolerance = 1e-10)
  }
  # "best" and "average"
  bst <- run(X, g$y, folds = g$folds, ensemble = "best")
  expect_equal(unname(bst$ensemble_weights$outcome), as.numeric(1:3 == g$outcome$best))
  expect_equal(bst$y_hat_oof, g$outcome$Z[, g$outcome$best], tolerance = 1e-10)
  avg <- run(X, g$y, folds = g$folds, ensemble = "average")
  expect_equal(unname(avg$ensemble_weights$outcome), rep(1 / 3, 3))
  expect_equal(avg$y_hat_oof, rowMeans(g$outcome$Z), tolerance = 1e-10)
})

test_that("golden exW: case weights reach the learners and the stacking objective", {
  g <- golden()$exW
  fit <- run(matrix(g$x, ncol = 1), g$y, folds = g$folds, weights = g$w)
  e <- g$outcome
  expect_equal(unname(fit$oof_matrix$outcome), e$Z, tolerance = 1e-10)
  expect_equal(unname(fit$ensemble_weights$outcome), e$v, tolerance = 1e-8)
  expect_equal(fit$y_hat_oof, e$pred, tolerance = 1e-8)
  expect_equal(fit$y_resid, e$res, tolerance = 1e-7)
  expect_equal(fit$learner_cv_perf$loss, e$perf, tolerance = 1e-10)
})

test_that("the R copies of the Lean definitions reproduce the golden examples", {
  g <- golden()
  for (nm in c("exA", "exW")) for (resp in c("outcome", "treatment")) {
    e <- g[[nm]][[resp]]
    if (is.null(e)) next
    w <- if (is.null(g[[nm]]$w)) rep(1, 9) else g[[nm]]$w
    y <- if (resp == "outcome") g[[nm]]$y else g[[nm]]$d
    d <- list(x = g[[nm]]$x, y = y, w = w)
    expect_equal(unname(sp_oofMat(SPL, g[[nm]]$folds, 1:9, d, d$x)), e$Z, tolerance = 1e-12)
    expect_true(sp_kkt(w, e$Z, y, e$beta, 1e-9))
    expect_equal(sp_nnls(w, e$Z, y), e$beta, tolerance = 1e-7)
    expect_equal(sp_stackW(1:3, e$beta), e$v, tolerance = 1e-12)
    expect_equal(apply(e$Z, 1, sp_applyW, v = e$v), e$pred, tolerance = 1e-12)
    expect_equal(sp_residual(y, e$pred), e$res, tolerance = 1e-12)
    expect_equal(vapply(1:3, function(j) sp_mse(w, y, e$Z[, j]), 0), e$perf, tolerance = 1e-12)
    expect_true(sp_isBest(e$perf, e$best))
    expect_equal(sp_wrss(w, e$Z, y, e$beta), e$rss_raw, tolerance = 1e-10)
    expect_equal(sp_wrss(w, e$Z, y, e$v), e$rss_norm, tolerance = 1e-10)
  }
})

test_that("golden exB-exF: the stacking functions reproduce the hand-made examples", {
  g <- golden()
  chk <- function(e, tol = 1e-9) {
    L <- ncol(e$Z)
    colnames(e$Z) <- paste0("l", seq_len(L))
    raw <- m_nnls(e$Z * sqrt(e$w), e$y * sqrt(e$w))
    expect_equal(raw, e$beta, tolerance = tol)
    expect_true(sp_kkt(e$w, e$Z, e$y, e$beta, 1e-12))
    v <- m_combine(e$Z, e$y, "stack", e$w, e$perf)
    expect_equal(unname(v), e$v, tolerance = tol)
    expect_equal(sp_stackW(seq_len(L), e$beta), e$v, tolerance = 1e-12)
    expect_equal(m_apply(e$Z, v), e$pred, tolerance = tol)
    expect_equal(unname(m_combine(e$Z, e$y, "best", e$w, e$perf)), as.numeric(seq_len(L) == e$best))
    expect_equal(vapply(seq_len(L), function(j)
      roadrunner:::.meep_loss(e$y, e$Z[, j], "gaussian", e$w), 0), e$perf, tolerance = 1e-12)
    expect_equal(sp_wrss(e$w, e$Z, e$y, e$v), e$rss_norm, tolerance = 1e-12)
    invisible(v)
  }
  vB <- chk(g$exB)
  expect_identical(sum(vB == 0), 1L)                  # one weight exactly at the bound
  # exC: the normalised stack is worse than the best single learner (normalised_can_be_worse)
  vC <- chk(g$exC)
  expect_equal(g$exC$rss_raw, 0)
  expect_gt(sp_wrss(g$exC$w, g$exC$Z, g$exC$y, unname(vC)), min(g$exC$perf * sum(g$exC$w)))
  # exD: all raw weights zero: equal weights
  vD <- chk(g$exD)
  expect_equal(m_nnls(g$exD$Z, g$exD$y), c(0, 0))
  expect_equal(unname(vD), c(1 / 2, 1 / 2))
  # exE: same out-of-fold matrix, response changed in row 1 only (stack_not_honest)
  va <- chk(g$exE$a); vb <- chk(g$exE$b)
  expect_identical(g$exE$a$Z, g$exE$b$Z)
  expect_identical(g$exE$a$y[-1], g$exE$b$y[-1])
  expect_false(isTRUE(all.equal(g$exE$a$pred[1], g$exE$b$pred[1])))
  # exF: a constant added to the response and to every prediction (exF.shift)
  va <- chk(g$exF$a); vb <- chk(g$exF$b)
  expect_equal(g$exF$b$Z, g$exF$a$Z + 1)
  expect_equal(g$exF$b$y, g$exF$a$y + 1)
  expect_false(isTRUE(all.equal(unname(va), unname(vb))))
})

test_that("golden exG-exI: fold dealing, a missing prediction, calibration", {
  g <- golden()
  e <- g$exG
  pos <- match(seq_len(e$n), e$ord) - 1                # position of each row, from zero
  expect_equal(sp_dealFold(e$K, pos) + 1, e$folds)
  fid <- integer(e$n); fid[e$ord] <- rep_len(seq_len(e$K), e$n)   # the line of build_folds()
  expect_equal(fid, e$folds)
  e <- g$exH
  expect_equal(sp_applyW(e$row, e$v), e$pred)
  expect_equal(m_apply(matrix(e$row, 1), e$v), e$pred)
  e <- g$exI
  cal <- roadrunner:::.meep_isotonic_calibrator(e$p, e$y, e$bounds)
  expect_equal(cal$x, e$p)
  expect_equal(cal$yf, e$yf)
  expect_equal(roadrunner:::.meep_apply_calibrator(cal, e$newp), e$cal)
  expect_equal(vapply(e$newp, function(p) sp_calibrate(e$p, e$yf, e$bounds[1], e$bounds[2], p), 0),
               e$cal)
  # IsIso: no non-decreasing vector is closer to y
  set.seed(1)
  for (r in 1:50) {
    gm <- sort(runif(6, -0.2, 1.2))
    expect_lte(sum((e$y - e$yf)^2), sum((e$y - gm)^2) + 1e-12)
  }
})

# =============================================================================
test_that("build_folds() deals folds along the shuffled order (dealFold, clusterFold)", {
  for (case in list(c(23, 5, 1), c(10, 3, 2), c(12, 4, 3), c(7, 7, 4))) {
    n <- case[1]; K <- case[2]; seed <- case[3]
    fid <- roadrunner:::build_folds(n, K, seed = seed)
    set.seed(seed); ord <- sample.int(n)
    expect_identical(fid, as.integer(sp_dealFold(K, match(seq_len(n), ord) - 1) + 1))
    # card_dealFold, dealFold_balanced, dealFold_nonempty
    expect_identical(as.integer(table(factor(fid, 1:K))),
                     as.integer(n %/% K + (seq_len(K) - 1 < n %% K)))
  }
  # with clusters: the same on the distinct clusters, in order of first appearance
  set.seed(9)
  cl <- sample(c("a", "b", "c", "d", "e", "f", "g"), 40, replace = TRUE)
  fid <- roadrunner:::build_folds(40, 3, cluster = cl, seed = 5)
  ucl <- unique(cl)
  set.seed(5); cord <- sample.int(length(ucl))
  cpos <- setNames(match(seq_along(ucl), cord) - 1, ucl)
  expect_identical(fid, as.integer(sp_clusterFold(3, cpos, cl) + 1))
  # clusterFold_respects, card_clusterFold
  expect_true(all(tapply(fid, cl, function(v) length(unique(v))) == 1))
  expect_identical(as.integer(table(tapply(fid, cl, `[`, 1))), c(3L, 2L, 2L))
  # meep(folds = K, cluster =) uses it
  d <- rdata(40, 3)
  fit <- run(d$X, d$y, folds = 3, cluster = cl, seed = 5)
  expect_identical(fit$folds, fid)
})

test_that("the out-of-fold matrix is `oofMat`: fold labels, weights, arms", {
  for (seed in 1:3) {
    d <- rdata(36, seed, ties = seed != 2)
    labs <- c(7L, -2L, 40L, 3L)[d$f]                   # any labels
    dat <- list(x = d$x, y = d$y, w = rep(1, 36))
    fit <- run(d$X, d$y, folds = labs)
    expect_equal(unname(fit$oof_matrix$outcome), unname(sp_oofMat(SPL, labs, 1:36, dat, d$x)),
                 tolerance = 1e-9)
    # oof_relabel: the labels do not matter
    fit2 <- run(d$X, d$y, folds = d$f)
    expect_equal(fit2$oof_matrix$outcome, fit$oof_matrix$outcome, tolerance = 1e-12)
    expect_equal(fit2$y_hat_oof, fit$y_hat_oof, tolerance = 1e-12)
    # weights
    datw <- list(x = d$x, y = d$y, w = d$w)
    fitw <- run(d$X, d$y, folds = d$f, weights = d$w)
    expect_equal(unname(fitw$oof_matrix$outcome), unname(sp_oofMat(SPL, d$f, 1:36, datw, d$x)),
                 tolerance = 1e-9)
    # the ensemble: stackW of an NNLS solution, applied row by row
    Z <- fitw$oof_matrix$outcome
    b <- sp_nnls(d$w, Z, d$y)
    expect_equal(unname(fitw$ensemble_weights$outcome), sp_stackW(1:3, b), tolerance = 1e-6)
    expect_equal(fitw$y_hat_oof, apply(Z, 1, sp_applyW, v = fitw$ensemble_weights$outcome),
                 tolerance = 1e-12)
    expect_equal(fitw$y_resid, sp_residual(d$y, fitw$y_hat_oof), tolerance = 1e-14)
    expect_equal(fitw$learner_cv_perf$loss,
                 vapply(1:3, function(j) sp_mse(d$w, d$y, Z[, j]), 0), tolerance = 1e-12)
    # arm models: trained on the rows of the arm outside the fold, predicted for every row
    set.seed(seed); tr <- rbinom(36, 1, 0.5)
    fa <- run(d$X, d$y, treatment = tr, folds = d$f, calibrate = "none",
              learners = ADS[c("mean", "origin")])
    expect_identical(fa$nuisances, c("outcome", "treatment", "mu0", "mu1"))
    for (a in 0:1)
      expect_equal(unname(fa$oof_matrix[[paste0("mu", a)]]),
                   unname(sp_oofMat(SPL[c("mean", "origin")], d$f, which(tr == a), dat, d$x)),
                   tolerance = 1e-9)
    expect_equal(fa$d_resid, tr - fa$d_hat_oof)
  }
})

test_that("every column is honest; the stacked combination is not (oof_honest, stack_not_honest)", {
  d <- rdata(40, 11)
  fit <- run(d$X, d$y, folds = d$f, weights = d$w)
  for (k in 1:4) {
    inf <- d$f == k
    y2 <- d$y; y2[inf] <- y2[inf] * -3 + 100           # anything, on the rows of fold k
    w2 <- d$w; w2[inf] <- 7
    X2 <- d$X; X2[which(inf)[-1], 1] <- 99              # also their predictors, except row i's own
    i <- which(inf)[1]
    fit2 <- run(X2, y2, folds = d$f, weights = w2)
    expect_equal(fit2$oof_matrix$outcome[i, ], fit$oof_matrix$outcome[i, ], tolerance = 1e-12)
    # responses only: the whole block of fold k is unchanged
    fit3 <- run(d$X, y2, folds = d$f, weights = d$w)
    expect_equal(fit3$oof_matrix$outcome[inf, ], fit$oof_matrix$outcome[inf, ], tolerance = 1e-12)
    # but the weights, and with them the ensemble prediction of those rows, move
    expect_gt(max(abs(fit3$ensemble_weights$outcome - fit$ensemble_weights$outcome)), 1e-3)
    expect_gt(max(abs(fit3$y_hat_oof[inf] - fit$y_hat_oof[inf])), 1e-3)
  }
  # oof_honest_cluster: with folds that keep clusters whole, nothing of the row's cluster matters
  cl <- rep(1:10, each = 4)
  f <- roadrunner:::build_folds(40, 3, cluster = cl, seed = 2)
  base <- run(d$X, d$y, folds = f)
  y2 <- d$y; y2[cl == cl[5]] <- -50
  X2 <- d$X; X2[setdiff(which(cl == cl[5]), 5), 1] <- 42
  alt <- run(X2, y2, folds = f)
  expect_equal(alt$oof_matrix$outcome[5, ], base$oof_matrix$outcome[5, ], tolerance = 1e-12)
})

test_that("row order does not matter (oof_rowEquiv)", {
  d <- rdata(30, 21)
  fit <- run(d$X, d$y, folds = d$f, weights = d$w)
  set.seed(4); o <- sample(30)
  fit2 <- run(d$X[o, , drop = FALSE], d$y[o], folds = d$f[o], weights = d$w[o])
  expect_equal(fit2$oof_matrix$outcome, fit$oof_matrix$outcome[o, ], tolerance = 1e-10)
  expect_equal(unname(fit2$ensemble_weights$outcome), unname(fit$ensemble_weights$outcome),
               tolerance = 1e-7)
  expect_equal(fit2$y_hat_oof, fit$y_hat_oof[o], tolerance = 1e-7)
})

test_that("a change of units passes through (oof_equivariant, isNNLS_scale); a shift does not", {
  d <- rdata(30, 22)
  fit <- run(d$X, d$y, folds = d$f)
  fit2 <- run(d$X, 2.5 * d$y, folds = d$f)
  expect_equal(fit2$oof_matrix$outcome, 2.5 * fit$oof_matrix$outcome, tolerance = 1e-10)
  expect_equal(fit2$ensemble_weights$outcome, fit$ensemble_weights$outcome, tolerance = 1e-7)
  expect_equal(fit2$y_hat_oof, 2.5 * fit$y_hat_oof, tolerance = 1e-7)
  # ols and mean follow a shift of the response, origin does not; and even with the two
  # that do, the weights change (exF.shift)
  two <- ADS[c("ols", "mean")]
  a <- run(d$X, d$y, folds = d$f, learners = two)
  b <- run(d$X, d$y + 10, folds = d$f, learners = two)
  expect_equal(b$oof_matrix$outcome, a$oof_matrix$outcome + 10, tolerance = 1e-10)
  expect_gt(max(abs(b$ensemble_weights$outcome - a$ensemble_weights$outcome)), 1e-3)
})

# =============================================================================
test_that(".meep_nnls() stops in an optimal state (isNNLS_iff_kkt, lh_stop_gap; data of order one)", {
  set.seed(31)
  for (r in 1:40) {
    n <- sample(4:12, 1); p <- sample(1:4, 1)
    Z <- matrix(sample(-2:5, n * p, replace = TRUE) + 0, n, p)
    if (r %% 4 == 0 && p > 1) Z[, p] <- Z[, 1]         # two learners that agree
    if (r %% 5 == 0) Z[, 1] <- -abs(Z[, 1])            # a learner that gets weight zero
    y <- sample(-1:6, n, replace = TRUE) + 0
    w <- if (r %% 2) rep(1, n) else sample(1:3, n, replace = TRUE) + 0
    b <- m_nnls(Z * sqrt(w), y * sqrt(w))
    s <- sp_score(w, Z, y, b)
    expect_true(all(b >= 0))
    # NNKKT up to the tolerance of the loop (1e-10 * ||z_j|| * ||y||) and rounding
    expect_true(sp_kkt(w, Z, y, b, 1e-7), info = r)
    # the stopping state: passive set = the positive weights
    expect_true(sp_lhStop(1e-7, w, Z, y, b > 0, b, 1e-7), info = r)
    # wrss_sqrt: the code's objective on the scaled rows is the weighted one
    expect_equal(sum((y * sqrt(w) - (Z * sqrt(w)) %*% b)^2), sp_wrss(w, Z, y, b), tolerance = 1e-12)
    # nnls_fit_unique: same fitted values as the solution found by enumeration
    b0 <- sp_nnls(w, Z, y)
    if (!is.null(b0)) expect_equal(sp_fit(Z, b), sp_fit(Z, b0), tolerance = 1e-6, info = r)
    # nnls_gap / lh_stop_gap against random competitors; nnls_le_nonneg
    for (q in 1:10) {
      b2 <- pmax(b + rnorm(p, sd = 0.5), 0) * rbinom(p, 1, 0.8)
      gap <- 2 * (sum(b2 * s) - sum(b * s))
      expect_lte(sp_wrss(w, Z, y, b), sp_wrss(w, Z, y, b2) + gap + 1e-8)
      expect_lte(sp_wrss(w, Z, y, b), sp_wrss(w, Z, y, b2) + 2 * 1e-7 * sum(b2) + 1e-7)
    }
    # nnls_le_single, nnls_mse_le
    for (j in seq_len(p)) {
      expect_lte(sp_wrss(w, Z, y, b), sum(w * (y - Z[, j])^2) + 1e-8)
      expect_lte(sp_mse(w, y, sp_fit(Z, b)), sp_mse(w, y, Z[, j]) + 1e-8)
    }
    # isNNLS_smul, isNNLS_scale, isNNLS_colPerm
    expect_equal(sp_fit(Z, m_nnls(Z * sqrt(w), 3 * y * sqrt(w))), 3 * sp_fit(Z, b), tolerance = 1e-6)
    expect_equal(sp_fit(4 * Z, m_nnls(4 * Z * sqrt(w), 4 * y * sqrt(w))), 4 * sp_fit(Z, b),
                 tolerance = 1e-6)
    o <- sample(p)
    expect_equal(sp_fit(Z[, o, drop = FALSE], m_nnls(Z[, o, drop = FALSE] * sqrt(w), y * sqrt(w))),
                 sp_fit(Z, b), tolerance = 1e-6)
  }
})

test_that("the steps of the loop: entering variable and step back (lh_enter_pos, stepBack_*)", {
  set.seed(32)
  ls_on <- function(w, Z, y, P) {                      # LSOn
    b <- numeric(ncol(Z))
    if (any(P)) b[P] <- solve(crossprod(Z[, P, drop = FALSE] * sqrt(w)),
                             crossprod(Z[, P, drop = FALSE] * w, y))
    b
  }
  done <- 0
  for (r in 1:60) {
    n <- 8; p <- 3
    Z <- matrix(rnorm(n * p), n, p); y <- rnorm(n); w <- runif(n, 0.5, 2)
    P <- c(TRUE, FALSE, FALSE)
    b <- ls_on(w, Z, y, P)
    s <- sp_score(w, Z, y, b)
    j <- which.max(ifelse(P, -Inf, s))
    if (s[j] <= 0) next
    P2 <- P; P2[j] <- TRUE
    z <- ls_on(w, Z, y, P2)
    expect_gt(z[j], 0)                                  # lh_enter_pos
    expect_lt(sp_wrss(w, Z, y, z), sp_wrss(w, Z, y, b))
    # step back from a non-negative point towards z, as far as the code's alpha
    b0 <- abs(rnorm(p)) * P2
    neg <- which(P2 & z <= 0)
    alpha <- if (length(neg)) min(b0[neg] / (b0[neg] - z[neg])) else 1
    nb <- sp_stepBack(alpha, b0, z)
    expect_true(all(nb >= -1e-12))                      # stepBack_nonneg
    expect_lte(sp_wrss(w, Z, y, nb), sp_wrss(w, Z, y, b0) + 1e-10)   # stepBack_le
    done <- done + 1
  }
  expect_gt(done, 10)
})

test_that(".meep_combine() and .meep_apply_weights() are stackW, equalW, IsBest, applyW", {
  set.seed(33)
  for (r in 1:25) {
    n <- 12; L <- sample(2:4, 1)
    Z <- matrix(round(rnorm(n * L, 2), 1), n, L, dimnames = list(NULL, paste0("l", 1:L)))
    y <- round(rnorm(n, 2), 1)
    w <- if (r %% 2) NULL else sample(1:3, n, replace = TRUE) + 0
    w1 <- if (is.null(w)) rep(1, n) else w
    perf <- vapply(1:L, function(j) sp_mse(w1, y, Z[, j]), 0)
    if (r %% 3 == 0) perf[L] <- perf[1] <- min(perf)    # a tie: the first one wins
    v <- m_combine(Z, y, "stack", w, perf)
    b <- m_nnls(Z * sqrt(w1), y * sqrt(w1))
    expect_equal(unname(v), sp_stackW(1:L, b), tolerance = 1e-12)
    # stackW_nonNeg, stackW_sum
    expect_true(all(v >= 0)); expect_equal(sum(v), 1)
    # normalize_isNNLS: the normalised weights solve the problem for y / sum(raw weights)
    if (sum(b) > 0) expect_true(sp_kkt(w1, Z, y / sum(b), unname(v), 1e-7))
    vb <- m_combine(Z, y, "best", w, perf)
    expect_true(sp_isBest(perf, which(vb == 1)))
    expect_equal(sum(vb), 1)
    expect_equal(unname(m_combine(Z, y, "average", w, perf)), sp_equalW(1:L, L))
    # missing predictions: a learner that failed a fold, a learner that never predicted
    Zm <- Z; Zm[1:4, 1] <- NA
    if (L > 2) Zm[, L] <- NA
    alive <- which(colSums(!is.na(Zm)) > 0)
    expect_equal(unname(m_combine(Zm, y, "average", w, perf)), sp_equalW(alive, L))
    vm <- m_combine(Zm, y, "stack", w, perf)
    cc <- stats::complete.cases(Zm[, alive, drop = FALSE])
    bm <- numeric(L)
    bm[alive] <- m_nnls(Zm[cc, alive, drop = FALSE] * sqrt(w1[cc]), y[cc] * sqrt(w1[cc]))
    expect_equal(unname(vm), sp_stackW(alive, bm), tolerance = 1e-12)
    for (vv in list(v, vm, vb)) {
      pr <- m_apply(Zm, vv)
      expect_equal(pr, apply(Zm, 1, sp_applyW, v = vv), tolerance = 1e-13)
      # applyW_mem: between the smallest and largest base prediction used
      for (i in which(!is.na(pr))) {
        u <- sp_used(Zm[i, ], vv)
        expect_true(pr[i] >= min(Zm[i, u]) - 1e-12 && pr[i] <= max(Zm[i, u]) + 1e-12)
      }
    }
    # applyW_full
    expect_equal(m_apply(Z, v), sp_fit(Z, unname(v)), tolerance = 1e-12)
  }
  # integer case weights are repeated rows (RR.Ols.wrss_fiber)
  Z <- matrix(c(1, 2, 0, 2, 1, 1, 3, 3, 1, 4, 2, 3), 4, 3, byrow = TRUE,
              dimnames = list(NULL, c("a", "b", "c")))
  y <- c(1, 2, 2, 5); w <- c(1, 3, 2, 1); rep_i <- rep(1:4, w)
  expect_equal(m_combine(Z, y, "stack", w, rep(0, 3)),
               m_combine(Z[rep_i, ], y[rep_i], "stack", NULL, rep(0, 3)), tolerance = 1e-8)
})

test_that("sanitize: absurd out-of-fold predictions become NA", {
  d <- rdata(24, 41)
  big <- list(fit = function(X, y, family, weights, hp) mean(y),
              predict = function(model, newX, family) {
                p <- rep(model, nrow(newX)); p[1] <- 1e9; p })
  fit <- suppressWarnings(run(d$X, d$y, folds = d$f, learners = list(mean = ad_mean, big = big)))
  lim <- 1e6 * max(1, abs(d$y))
  raw <- sp_oofMat(list(sp_meanL), d$f, 1:24, list(x = d$x, y = d$y, w = rep(1, 24)), d$x)[, 1]
  first <- !duplicated(d$f)                            # the first row of each fold got 1e9
  expect_identical(is.na(fit$oof_matrix$outcome[, "big"]), first)
  expect_identical(is.na(vapply(ifelse(first, 1e9, raw), function(p) sp_sanitize(lim, p), 0)), first)
  expect_true(all(is.finite(fit$y_hat_oof)))
  expect_true(any(vapply(fit$fold_failures, function(z) z$learner == "big", NA)))
})

test_that("binomial nuisances: the deviance, clipping, calibration (calibrate_mono, clampB_mem)", {
  set.seed(51)
  n <- 60
  x <- rnorm(n); X <- matrix(x, n, 1)
  yb <- rbinom(n, 1, plogis(x))
  f <- rep_len(1:3, n)
  w <- sample(1:2, n, replace = TRUE) + 0
  ad_lin <- list(fit = function(X, y, family, weights, hp) coef(lm.wfit(cbind(1, X), y, wts(weights, length(y)))),
                 predict = function(model, newX, family) as.numeric(cbind(1, newX) %*% model))
  L2 <- list(mean = ad_mean, lin = ad_lin)
  raw <- run(X, yb, folds = f, weights = w, learners = L2, calibrate = "none")
  expect_identical(raw$family, "binomial")
  Z <- raw$oof_matrix$outcome
  # the loss reported is the clipped deviance (also for predictions outside [0, 1])
  expect_equal(raw$learner_cv_perf$loss,
               vapply(1:2, function(j) sp_deviance(1e-12, w, yb, Z[, j]), 0), tolerance = 1e-12)
  expect_identical(raw$learner_cv_perf$metric, rep("deviance", 2))
  expect_equal(roadrunner:::.meep_loss(c(1, 0, 1), c(1.2, -0.1, 0.5), "binomial"),
               sp_deviance(1e-12, rep(1, 3), c(1, 0, 1), c(1.2, -0.1, 0.5)))
  # the stacking weights still minimise squared error
  b <- sp_nnls(w, Z, yb)
  expect_equal(unname(raw$ensemble_weights$outcome), sp_stackW(1:2, b), tolerance = 1e-6)
  # calibrated: the step function of isoreg on the combined prediction, truncated
  bounds <- c(0.05, 0.9)
  cal <- run(X, yb, folds = f, weights = w, learners = L2, calibrate_bounds = bounds)
  expect_equal(cal$oof_matrix$outcome, Z)
  cc <- cal$calibrators$outcome
  p <- raw$y_hat_oof
  expect_equal(cc$x, sort(p))
  expect_false(is.unsorted(cc$yf))                      # Monotone yf
  expect_equal(cal$y_hat_oof,
               vapply(p, function(v) sp_calibrate(cc$x, cc$yf, bounds[1], bounds[2], v), 0),
               tolerance = 1e-12)
  expect_true(all(cal$y_hat_oof >= bounds[1] & cal$y_hat_oof <= bounds[2]))
  o <- order(p)
  expect_false(is.unsorted(cal$y_hat_oof[o]))           # calibrate_mono
  expect_equal(cal$y_resid, yb - cal$y_hat_oof)
  # IsIso: isoreg's fit is no worse than other non-decreasing vectors
  ys <- yb[o]
  for (r in 1:30) {
    gm <- sort(runif(n))
    expect_lte(sum((ys - cc$yf)^2), sum((ys - gm)^2) + 1e-10)
  }
})

# =============================================================================
# The relative stopping rule (was a finding: the weights depended on the units)
test_that("golden exJ: the relative stopping rule in two units (exJ.stop, exJ.s.stop)", {
  g <- golden()$exJ
  w <- g$w
  Zs <- g$scale * g$Z; ys <- g$scale * g$y
  expect_equal(m_nnls(g$Z, g$y), g$beta, tolerance = 1e-12)
  expect_equal(m_nnls(Zs, ys), g$beta, tolerance = 1e-12)
  P <- g$beta > 0
  # exJ.stop, exJ.s.stop, exJ.zero_not_stop, exJ.relPos with the R copies
  expect_true(sp_lhStopRel(g$tol, w, g$Z, g$y, P, g$beta, 1e-12))
  expect_true(sp_lhStopRel(g$tol, w, Zs, ys, P, g$beta, 1e-12))
  expect_false(sp_lhStopRel(g$tol, w, g$Z, g$y, c(FALSE, FALSE), c(0, 0), 1e-12))
  expect_false(sp_lhStopRel(g$tol, w, Zs, ys, c(FALSE, FALSE), c(0, 0), 1e-12))
  expect_true(sp_relPos(g$tol, w, g$Z, g$y, g$beta)[1])
  expect_true(sp_relPos(g$tol, w, Zs, ys, g$beta)[1])
  # exJ.absolute_depends_on_units: the absolute rule accepts zero in the small units only
  expect_true(sp_lhStop(g$tol, w, Zs, ys, c(FALSE, FALSE), c(0, 0), 0))
  expect_false(sp_lhStop(g$tol, w, g$Z, g$y, c(FALSE, FALSE), c(0, 0), 0))
  # and through .meep_combine()
  for (sc in c(1, g$scale, 1e8))
    expect_equal(unname(m_combine(sc * g$Z, sc * g$y, "stack", NULL, c(1, 1))), g$v, tolerance = 1e-12)
})

test_that(".meep_nnls() stops in `LHStopRel` and is equivariant (lhStopRel_unit, lh_stop_rel_gap, lh_enter_rel)", {
  set.seed(71)
  tol <- 1e-10
  for (r in 1:60) {
    n <- sample(4:40, 1); p <- sample(1:5, 1)
    f <- rnorm(n)
    Z <- sapply(seq_len(p), function(j) runif(1, -0.5, 1.5) * f + rnorm(n, sd = runif(1, 0.1, 2)))
    if (r %% 4 == 0 && p > 1) Z[, p] <- Z[, 1]
    if (r %% 7 == 0) Z[, 1] <- 0                       # a column of zeros never enters
    y <- f + rnorm(n)
    w <- if (r %% 2) rep(1, n) else runif(n, 0.2, 3)
    unit <- 10^sample(-9:9, 1)                         # the units of the problem
    A <- unit * Z * sqrt(w); bb <- unit * y * sqrt(w)
    b <- m_nnls(A, bb)
    P <- b > 0
    # the stopping state, in the units of the problem (rounding: 1e-9 relative)
    expect_true(sp_lhStopRel(tol + 1e-12, w, unit * Z, unit * y, P, b, 1e-9), info = r)
    if (r %% 7 == 0) expect_identical(b[1], 0)
    # RelPos for the passive coefficients (lh_enter_rel; the inner loop keeps only such)
    expect_true(all(sp_relPos(tol, w, unit * Z, unit * y, b)[P]), info = r)
    # lh_stop_rel_gap_real against random competitors
    s <- sp_score(w, unit * Z, unit * y, b)
    for (q in 1:5) {
      b2 <- pmax(b + rnorm(p, sd = 0.5), 0) * rbinom(p, 1, 0.8)
      bound <- 2 * tol * sqrt(sp_ny2(w, unit * y)) * sum(b2 * sqrt(sp_nz2(w, unit * Z)))
      slack <- 1e-9 * sp_ny2(w, unit * y)
      expect_lte(sp_wrss(w, unit * Z, unit * y, b), sp_wrss(w, unit * Z, unit * y, b2) + bound + slack)
    }
    # lhStopRel_unit with powers of two: the solution is multiplied by b / a exactly
    for (q in 1:3) {
      a <- 2^sample(-40:40, 1); c2 <- 2^sample(-40:40, 1)
      expect_identical(m_nnls(a * A, c2 * bb), (c2 / a) * b, info = r)
    }
    # ... and to rounding for any other factors (unless two columns agree: then the weights
    # are not determined, the fitted values are)
    a <- exp(runif(1, -15, 15)); c2 <- exp(runif(1, -15, 15))
    b3 <- m_nnls(a * A, c2 * bb)
    expect_equal(sp_fit(Z, b3) * a / c2, sp_fit(Z, b), tolerance = 1e-7, info = r)
    if (!(r %% 4 == 0 && p > 1)) expect_equal(b3 * a / c2, b, tolerance = 1e-7, info = r)
    # per-column factors (lhStopRel_unit with a j): the scaled solution is a stopping state
    aj <- 2^sample(-10:10, p, replace = TRUE)
    b4 <- m_nnls(sweep(A, 2, aj, "*"), bb)
    expect_true(sp_lhStopRel(tol + 1e-12, w, unit * Z, unit * y, b4 > 0, b4 * aj, 1e-9), info = r)
  }
})

test_that("the stacking weights do not depend on the units of the response (lhStopRel_scale)", {
  d <- rdata(30, 61)
  fit <- run(d$X, d$y, folds = d$f)
  small <- run(d$X, 1e-6 * d$y, folds = d$f)
  # the columns scale as they should
  expect_equal(small$oof_matrix$outcome, 1e-6 * fit$oof_matrix$outcome, tolerance = 1e-9)
  expect_equal(small$ensemble_weights$outcome, fit$ensemble_weights$outcome, tolerance = 1e-6)
  expect_gt(diff(range(fit$ensemble_weights$outcome)), 0.01)   # not the equal-weight fallback
  expect_equal(small$y_hat_oof, 1e-6 * fit$y_hat_oof, tolerance = 1e-6)
  for (u in c(1e-12, 1e-3, 1e5, 1e9)) {
    other <- run(d$X, u * d$y, folds = d$f)
    expect_equal(other$ensemble_weights$outcome, fit$ensemble_weights$outcome, tolerance = 1e-6, info = u)
  }
  # from the out-of-fold matrix on, a power of two changes nothing at all, also with weights
  Z <- fit$oof_matrix$outcome
  w <- runif(30, 0.5, 2)
  for (k in c(-30, -7, 12, 40)) for (ww in list(NULL, w)) {
    v <- m_combine(Z, d$y, "stack", ww, c(1, 1, 1))
    expect_identical(m_combine(2^k * Z, 2^k * d$y, "stack", ww, c(1, 1, 1)), v)
    # a change of units of the case weights
    if (!is.null(ww)) expect_identical(m_combine(Z, d$y, "stack", 4 * ww, c(1, 1, 1)), v)
  }
})

# =============================================================================
# A fold vector given together with `cluster` (was a finding: no check at all)
test_that("golden exK: a fold vector must keep clusters together (RespectsClusters)", {
  g <- golden()$exK
  sp_respects <- function(cl, f)                       # RespectsClusters
    all(outer(seq_along(cl), seq_along(cl), function(i, j) cl[i] != cl[j] | f[i] == f[j]))
  expect_true(sp_respects(g$cluster, g$good))          # exK.good_respects
  expect_false(sp_respects(g$cluster, g$bad))          # exK.bad_splits
  chk <- roadrunner:::.meep_check_fold_clusters
  expect_true(chk(as.integer(g$good), g$cluster))
  expect_error(chk(as.integer(g$bad), g$cluster), "puts cluster '1' in more than one fold \\(folds 1, 2\\)")
  # respectsClusters_iff: the check agrees with the definition on random folds and clusters
  set.seed(72)
  for (r in 1:200) {
    n <- sample(4:14, 1)
    cl <- sample(letters[1:sample(2:5, 1)], n, replace = TRUE)
    f <- if (r %% 2) sample(1:3, n, replace = TRUE) else match(cl, unique(cl)) %% 2L + 1L
    ok <- !inherits(try(chk(as.integer(f), cl), silent = TRUE), "try-error")
    expect_identical(ok, sp_respects(cl, f), info = r)
    # the definition by training rows: no row of the own cluster trains the model
    leak <- any(vapply(seq_len(n), function(i)
      any(cl[sp_trainRows(f, seq_len(n), f[i])] == cl[i]), NA))
    expect_identical(!leak, sp_respects(cl, f), info = r)
  }
})

test_that("meep() stops when a fold vector splits a cluster, and is honest when it does not", {
  d <- rdata(30, 62)
  cl <- rep(1:10, each = 3)
  f <- rep_len(1:3, 30)                                # splits every cluster over three folds
  expect_error(run(d$X, d$y, folds = f, cluster = cl),
               "puts cluster '1' in more than one fold \\(folds 1, 2, 3\\); 9 more clusters are split")
  expect_error(run(d$X, d$y, folds = f, cluster = cl[-1]), "`cluster` must have length")
  # folds that keep the clusters together are used as given
  f2 <- rep(c(3L, 1L, 2L, 1L, 3L, 2L, 2L, 1L, 3L, 1L), each = 3)
  fit <- run(d$X, d$y, folds = f2, cluster = cl)
  expect_identical(fit$folds, f2)
  expect_identical(fit$cluster, cl)
  expect_true(all(tapply(fit$folds, cl, function(v) length(unique(v))) == 1))
  expect_equal(fit$oof_matrix, run(d$X, d$y, folds = f2)$oof_matrix)   # the cluster changes nothing else here
  # oof_honest_cluster with the user's folds: nothing of a row's cluster matters
  i <- 7; mates <- which(cl == cl[i])
  y2 <- d$y; y2[mates] <- y2[mates] + 50
  fit2 <- run(d$X, y2, folds = f2, cluster = cl)
  expect_equal(fit2$oof_matrix$outcome[i, ], fit$oof_matrix$outcome[i, ], tolerance = 1e-12)
})

# =============================================================================
# Inner folds of a learner that cross-validates inside its own fit (was a finding:
# bgam() and plda() drew them over the rows, also when meep() had clusters)
test_that("golden exL: inner folds deal the clusters of the training rows (subFold)", {
  g <- golden()$exL
  sp_on <- function(cl, f)                             # RespectsClustersOn, on the rows given
    all(outer(seq_along(cl), seq_along(cl), function(i, j) cl[i] != cl[j] | f[i] == f[j]))
  tr <- which(g$outer != g$k)                          # trainRows exL.outer univ 1
  expect_equal(tr, g$train)                            # exL.tr_eq
  cl <- g$cluster[tr]
  # the orders of the golden example are the ones R draws
  set.seed(0); expect_equal(sample.int(length(unique(cl))), g$ord)
  set.seed(1); expect_equal(sample.int(length(tr)), g$row_ord)
  # R copy of subFold: position of each cluster present, modulo K
  sp_sub <- function(cl, ord, K) { ucl <- unique(cl); pos <- match(seq_along(ucl), ord) - 1L
                                   pos[match(cl, ucl)] %% K + 1L }
  expect_equal(sp_sub(cl, g$ord, g$K), g$inner)        # exL.inner_eq
  expect_true(sp_on(cl, g$inner))                      # exL.inner_respects
  expect_equal(as.integer(table(tapply(g$inner, cl, `[`, 1L))), c(2L, 2L))   # exL.inner_counts
  # the helper, bgam() and plda() deal exactly these folds
  set.seed(0)
  expect_equal(roadrunner:::.rr_cluster_folds(cl, g$K, "test"), g$inner)
  set.seed(12)
  x <- matrix(rnorm(12 * 2), 12, 2)[tr, ]; y <- rnorm(12)[tr]
  # (bgam() needs ten rows: every row twice, which leaves the clusters and their order)
  two <- rep(seq_along(tr), each = 2L)
  fb <- bgam(x[two, ], y[two] + rnorm(14), cluster = cl[two], nfold = g$K, seed.cv = 0,
             mstop_max = 20, nknots = 2)
  expect_equal(fb$cv$foldid, g$inner[two])
  yc <- factor(c("a", "b", "a", "b", "a", "b", "a"))
  fp <- plda(x, yc, cluster = cl, nfold = g$K)         # plda() always deals from seed 0
  expect_equal(fp$cv$foldid, g$inner)
  # the folds bgam() drew over the rows before (seed.cv = 1) split a cluster
  rf <- integer(length(tr)); rf[g$row_ord] <- rep_len(seq_len(g$K), length(tr))
  expect_equal(rf, g$row_inner)
  expect_false(sp_on(cl, g$row_inner))                 # exL.rowFold_splits
})

test_that("inner validation predictions do not move with a row's own cluster (inner_honest_cluster)", {
  # R copy of `oof` on the rows given, with the least-squares learner
  inner_oof <- function(x, y, fold) vapply(seq_along(y), function(i) {
    trn <- fold != fold[i]
    sum(cbind(1, x[i, , drop = FALSE]) * stats::lm.fit(cbind(1, x[trn, , drop = FALSE]), y[trn])$coefficients)
  }, 0)
  set.seed(31)
  for (r in 1:20) {
    G <- sample(6:10, 1); cl <- rep(seq_len(G), times = sample(2:4, G, TRUE)); n <- length(cl)
    x <- matrix(rnorm(n * 2), n, 2); y <- rnorm(n)
    K <- sample(2:4, 1)
    fold <- roadrunner:::.rr_cluster_folds(cl, K, "test")              # subFold
    rowf <- integer(n); rowf[sample.int(n)] <- rep_len(seq_len(K), n)   # folds over the rows
    i <- sample.int(n, 1)
    y2 <- y; own <- cl == cl[i]; y2[own] <- y2[own] + rnorm(sum(own), sd = 5)
    x2 <- x; x2[own & seq_len(n) != i, ] <- rnorm(2 * (sum(own) - 1))
    expect_equal(inner_oof(x2, y2, fold)[i], inner_oof(x, y, fold)[i], tolerance = 1e-12)
    # inner_cluster_leak: with row folds that put a row of i's cluster elsewhere, it moves
    if (any(own & rowf != rowf[i]))
      expect_gt(abs(inner_oof(x2, y2, rowf)[i] - inner_oof(x, y, rowf)[i]), 1e-8)
  }
})
