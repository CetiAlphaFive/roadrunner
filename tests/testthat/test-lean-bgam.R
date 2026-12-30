# bgam() against its formal specification in dev/lean/core/RR/Bgam.
#
# What Lean proves is listed in dev/lean/core/README-bgam.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Bgam/Golden.lean, whose knots, design matrices,
#     penalties, base-learner coefficients, gains, selections, fitted values,
#     losses and predictions are proved exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions must agree with the C++
#     engine on random data (tied values, weights, a repeated column, a linear
#     base-learner, both families, every degree and penalty order);
#  3. the proved consequences (rows that sum to one, the straight line that is
#     reproduced and not penalised, the normal equations, the exact drop of the
#     loss, the loss that never increases, the model stored as coefficients,
#     the invariances, the degrees of freedom, weights as repeated rows, the
#     cross-product route) are evaluated numerically.

golden <- function() eval(parse(testthat::test_path("data", "lean-bgam-golden.R")))
one_thread <- function() RcppParallel::setThreadOptions(numThreads = 1)

# ---- RR/Bgam/Bspline.lean, RR/Bgam/Basis.lean ---------------------------------
# Knots and columns are counted from 0 in Lean; `t[[i + 1]]` is Lean's `t i`.
spec_wl <- function(a, b, x) if (a < b) (x - a) / (b - a) else 0     # RR.Bgam.wl
spec_wr <- function(a, b, x) if (a < b) (b - x) / (b - a) else 0     # RR.Bgam.wr
spec_bsp <- function(t, s, d, j, x) {                               # RR.Bgam.bsp
  if (d == 0L) return(as.numeric(j == s))
  spec_wl(t[j + 1], t[j + d + 1], x) * spec_bsp(t, s, d - 1L, j, x) +
    spec_wr(t[j + 2], t[j + d + 2], x) * spec_bsp(t, s, d - 1L, j + 1L, x)
}
find_greatest <- function(pred, n) {                                # Nat.findGreatest
  for (j in n:0) if (pred(j)) return(j)
  0L
}
spec_spanIdx <- function(t, x) {                                    # RR.Bgam.spanIdx
  nk <- length(t)
  if (t[nk] <= x) find_greatest(function(j) t[j + 1] < t[j + 2], nk - 2L)
  else find_greatest(function(j) t[j + 1] <= x, nk - 1L)
}
spec_extra <- function(t, deg, x, j) {                              # RR.Bgam.extra
  nk <- length(t)
  ind <- function(a, b) as.numeric(a == b)
  if (x < t[1])
    deg * (x - t[1]) / (t[deg + 2] - t[2]) * (ind(j, 1) - ind(j, 0))
  else if (t[nk] < x)
    deg * (x - t[nk]) / (t[nk - 1] - t[nk - 1 - deg]) *
      (ind(j, nk - deg - 2) - ind(j, nk - deg - 3))
  else 0
}
spec_basis <- function(t, deg, x, j) {                              # RR.Bgam.basis
  xc <- max(t[1], min(t[length(t)], x))                             # RR.Bgam.clampX
  spec_bsp(t, spec_spanIdx(t, xc), deg, j, xc) + spec_extra(t, deg, x, j)
}
spec_design <- function(t, deg, x) {                                # RR.Bgam.design
  K <- length(t) - deg - 1L
  t(vapply(x, function(v) vapply(0:(K - 1L), function(j) spec_basis(t, deg, v, j), 1),
           numeric(K)))
}
spec_knots <- function(lo, hi, nknots, deg)                         # RR.Bgam.knots
  vapply(0:(nknots + 2L * deg + 1L), function(i)
    lo + (hi - lo) * min(max(i - deg, 0L), nknots + 1L) / (nknots + 1), 1)
spec_greville <- function(t, deg)                                   # RR.Bgam.greville
  vapply(0:(length(t) - deg - 2L), function(j) sum(t[j + 1 + seq_len(deg)]) / deg, 1)

# ---- RR/Bgam/Penalty.lean ------------------------------------------------------
spec_rescale <- function(t, deg)                                    # RR.Bgam.rescale
  (t - t[1]) / (t[length(t)] - t[1]) * (length(t) - 2L * deg - 1L)
spec_dop <- function(tau, deg, l, v) {                              # RR.Bgam.dop
  for (r in seq_len(l)) {
    i <- 0:(length(v) - 2L)
    v <- (v[i + 2] - v[i + 1]) / ((tau[i + deg + 2] - tau[i + r + 1]) / (deg + 1 - r))
  }
  v
}
spec_penMat <- function(tau, deg, dpen, K) {                        # RR.Bgam.penMat
  D <- vapply(seq_len(K), function(a) spec_dop(tau, deg, dpen, as.numeric(seq_len(K) == a)),
              numeric(K - dpen))
  D <- matrix(D, K - dpen, K)
  crossprod(D)
}

# ---- RR/Bgam/Fit.lean, RR/Bgam/Logit.lean, RR/Bgam/Df.lean -----------------------
spec_gram <- function(w, B) crossprod(B, w * B)                     # RR.Ols.gram
spec_xty <- function(w, B, u) as.numeric(crossprod(B, w * u))       # RR.Ols.xty
spec_quad <- function(M, b) sum(b * as.numeric(M %*% b))            # RR.Bgam.quad
spec_normalP <- function(w, B, P, u, lam, beta)                     # RR.Bgam.NormalP: lhs - rhs
  as.numeric(spec_gram(w, B) %*% beta + lam * (P %*% beta)) - spec_xty(w, B, u)
spec_blCoef <- function(w, B, P, u, lam)                            # RR.Bgam.blCoef
  as.numeric(solve(spec_gram(w, B) + lam * P, spec_xty(w, B, u)))
spec_pobj <- function(w, B, P, u, lam, b)                           # RR.Bgam.pobj
  sum(w * (u - as.numeric(B %*% b))^2) + lam * spec_quad(P, b)
spec_gain <- function(w, B, u, beta)                                # RR.Bgam.gain
  2 * sum(beta * spec_xty(w, B, u)) - spec_quad(spec_gram(w, B), beta)
spec_select <- function(g) {                                        # RR.Bgam.select
  best <- 1L
  for (j in seq_along(g)) if (g[j] > g[best]) best <- j
  best
}
spec_sigmoid <- function(t) exp(t) / (1 + exp(t))                   # RR.Enet.sigmoid
spec_binResid <- function(y, Fv) 4 * (y - spec_sigmoid(Fv))         # RR.Bgam.binResid
spec_logLoss <- function(w, y, Fv) sum(w * (log(1 + exp(Fv)) - y * Fv))   # RR.Boost.logLoss
spec_predict <- function(F0, acc, rows)                             # RR.Bgam.predict
  F0 + sum(vapply(seq_along(acc), function(j) sum(rows[[j]] * acc[[j]]), 1))
spec_dfPencil <- function(mu, lam)                                  # RR.Bgam.dfPencil
  sum(ifelse(mu == 0, 0, mu / (mu + lam * (1 - mu))))               # (0 / 0 is 0 in Lean)
# State.init, State.step and State.run with the step the code takes
spec_boost <- function(y, Bs, Ps, lam, nu, mstop, family, w, F0) {
  n <- length(y); p <- length(Bs)
  Fv <- rep(F0, n)
  acc <- lapply(Bs, function(B) numeric(ncol(B)))
  sel <- integer(mstop); gains <- matrix(0, mstop, p); wloss <- numeric(mstop)
  drop <- numeric(mstop); normal <- numeric(mstop)
  for (m in seq_len(mstop)) {
    u <- if (family == "gaussian") y - Fv else spec_binResid(y, Fv)
    betas <- lapply(seq_len(p), function(j) spec_blCoef(w, Bs[[j]], Ps[[j]], u, lam[j]))
    gains[m, ] <- vapply(seq_len(p), function(j) spec_gain(w, Bs[[j]], u, betas[[j]]), 1)
    j <- spec_select(gains[m, ]); b <- betas[[j]]
    normal[m] <- max(abs(spec_normalP(w, Bs[[j]], Ps[[j]], u, lam[j], b)))
    drop[m] <- nu * (2 - nu) * spec_quad(spec_gram(w, Bs[[j]]), b) +
      2 * nu * lam[j] * spec_quad(Ps[[j]], b)
    sel[m] <- j
    acc[[j]] <- acc[[j]] + nu * b
    Fv <- Fv + nu * as.numeric(Bs[[j]] %*% b)
    wloss[m] <- if (family == "gaussian") sum(w * (y - Fv)^2) else spec_logLoss(w, y, Fv)
  }
  list(sel = sel, acc = acc, fitted = Fv, gains = gains, wloss = wloss, drop = drop,
       normal = normal)
}

# ---- helpers --------------------------------------------------------------------
un <- function(x) { dimnames(x) <- NULL; x }
eng_basis <- function(x, t, deg) un(roadrunner:::bgam_bspline_basis_cpp(x, t, deg)$B)
eng_pen <- function(t, deg, dpen) un(roadrunner:::bgam_knot_penalty_cpp(t, deg, dpen))
bfit <- function(...) suppressWarnings(bgam(..., nthreads = 1))
# the matrices bgam() used, from the fit
parts <- function(f) {
  Bs <- lapply(f$base_learners, function(b) un(b$B_train))
  Ps <- lapply(f$base_learners, function(b)
    if (b$K == 1L && length(b$knots) == 2L) matrix(0, 1, 1) else eng_pen(b$knots, b$degree, b$dpen))
  list(Bs = Bs, Ps = Ps, lam = vapply(f$base_learners, function(b) b$lambda, 1))
}
unit_w <- function(w, n) if (is.null(w)) rep(1, n) else w / mean(w)
spec_wmean <- function(w, x) sum(w * x) / sum(w)                    # RR.Krls.wmean
spec_cross <- function(w, Bk, Bj) crossprod(Bk, w * Bj)             # RR.Bgam.cross
start_value <- function(y, w, family) {
  m <- sum(w * y) / sum(w)
  if (family == "gaussian") m else log(m / (1 - m))
}
# random data with tied predictor values and, with `dup`, a repeated column
rand_data <- function(seed, n = 40L, p = 3L, dup = FALSE) {
  set.seed(seed)
  x <- matrix(round(stats::rnorm(n * p), 1), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  if (dup) x[, p] <- x[, 1]
  eta <- sin(2 * x[, 1]) + 0.5 * x[, 2]^2
  list(x = x, y = round(eta + stats::rnorm(n, sd = 0.3), 2),
       yb = as.numeric(eta + stats::rnorm(n) > 0.5),
       w = sample(c(0.5, 1, 1, 2, 3.25), n, replace = TRUE),
       newx = rbind(matrix(round(stats::rnorm(4 * p), 1), 4, p), rep(-9, p), rep(7.5, p)))
}

# ==============================================================================
test_that("bgam() reproduces the worked examples of Golden.lean", {
  one_thread()
  g <- golden()
  for (nm in c("exA", "exB", "exC")) {
    e <- g[[nm]]
    n <- length(e$y); p <- ncol(e$x)
    x <- e$x; colnames(x) <- paste0("x", seq_len(p))
    newx <- e$newx; colnames(newx) <- colnames(x)
    lin <- colnames(x)[e$kinds == "linear"]
    # twice the weights of the example: bgam() rescales them to mean one
    f <- bfit(x, e$y, family = e$family, nu = e$nu, mstop = e$mstop, nknots = e$nknots,
              degree = e$degree, dpen = e$dpen, lambda_method = "fixed",
              lambda_fixed = e$lambda, weights = if (nm == "exB") 2 * e$w else NULL,
              unpenalized = if (length(lin)) lin else NULL)
    for (j in seq_len(p)) {
      l <- e$learners[[j]]; bl <- f$base_learners[[j]]
      expect_equal(un(bl$B_train), l$B, tolerance = 1e-13, info = nm)     # ex*.basis*
      if (e$kinds[j] == "spline") {
        expect_equal(bl$knots, l$knots, tolerance = 1e-14, info = nm)      # ex*.knots*
        expect_equal(eng_pen(bl$knots, e$degree, e$dpen), l$P, tolerance = 1e-12,
                     info = nm)                                             # ex*.pen*
        expect_equal(eng_basis(e$newx[, j], bl$knots, e$degree), l$Bnew, tolerance = 1e-13,
                     info = nm)                                             # ex*.basisNew*
        # the R copies of the definitions give the same numbers
        t <- spec_knots(min(e$x[, j]), max(e$x[, j]), e$nknots, e$degree)
        expect_equal(t, l$knots, tolerance = 1e-14)
        expect_equal(spec_design(t, e$degree, e$x[, j]), l$B, tolerance = 1e-13)
        expect_equal(spec_design(t, e$degree, e$newx[, j]), l$Bnew, tolerance = 1e-13)
        expect_equal(un(spec_penMat(spec_rescale(t, e$degree), e$degree, e$dpen, ncol(l$B))),
                     l$P, tolerance = 1e-12)
        expect_equal(spec_greville(t, e$degree), l$greville, tolerance = 1e-14)
      } else {
        expect_equal(bl$center, l$center, tolerance = 1e-14, info = nm)
      }
    }
    expect_identical(f$selection_path, vapply(e$steps, function(s) as.integer(s$sel), 1L),
                     info = nm)                                             # ex*.best*
    for (j in seq_len(p))                                                   # ex*.acc*_eq
      expect_equal(as.numeric(f$coefficients[[j]]), e$coef[[j]], tolerance = 1e-10, info = nm)
    if (e$family == "gaussian") {
      expect_equal(f$intercept_value, e$mean_y, tolerance = 1e-14, info = nm)   # ex*.F0_eq
      last <- e$steps[[e$mstop]]
      expect_equal(f$fitted.values, last$fitted, tolerance = 1e-11, info = nm)  # ex*.fitted*
      expect_equal(f$loss_path, vapply(e$steps, function(s) s$loss, 1), tolerance = 1e-11,
                   info = nm)                                                   # ex*.loss*
      expect_equal(as.numeric(predict(f, newx)), e$pred, tolerance = 1e-11,
                   info = nm)                                                   # ex*.pred_eq
    } else {
      F0 <- log(e$mean_y / (1 - e$mean_y))
      expect_equal(f$intercept_value, F0, tolerance = 1e-14, info = nm)
      expect_equal(f$linear.predictors, F0 + e$steps[[1]]$dF, tolerance = 1e-11, info = nm)
      expect_equal(f$fitted.values, stats::plogis(F0 + e$steps[[1]]$dF), tolerance = 1e-11)
      expect_equal(as.numeric(predict(f, newx, type = "link")), F0 + e$pred, tolerance = 1e-11,
                   info = nm)
      expect_equal(as.numeric(predict(f, newx)), stats::plogis(F0 + e$pred), tolerance = 1e-11)
    }
    # every step of the example, through the R copy of the loop
    w <- e$w
    s <- spec_boost(e$y, lapply(e$learners, `[[`, "B"), lapply(e$learners, `[[`, "P"),
                    e$lambda, e$nu, e$mstop, e$family, w, f$intercept_value)
    expect_identical(s$sel, f$selection_path, info = nm)
    for (m in seq_len(e$mstop))                                             # ex*.gain*_*
      expect_equal(s$gains[m, ], e$steps[[m]]$gains, tolerance = 1e-9, info = nm)
    if (e$family == "gaussian")                                             # ex*.wrss*
      expect_equal(s$wloss, vapply(e$steps, function(st) st$wrss, 1), tolerance = 1e-11)
    u <- e$steps[[1]]$u                                                     # ex*.normal1_*
    for (j in seq_len(p)) {
      l <- e$learners[[j]]; b <- e$steps[[1]]$betas[[j]]
      expect_lt(max(abs(spec_normalP(w, l$B, l$P, u, e$lambda[j], b))), 1e-11)
      expect_equal(spec_blCoef(w, l$B, l$P, u, e$lambda[j]), b, tolerance = 1e-9)
    }
  }
  # the cross-product route (ex*.cross*, xty_cross_update): the right-hand sides of a
  # step are those of the step before less nu times the block times the coefficients
  # added, and the engine takes the same steps on both routes
  for (nm in c("exA", "exB")) {
    e <- g[[nm]]; n <- length(e$y); w <- e$w
    Bs <- lapply(e$learners, `[[`, "B"); Ps <- lapply(e$learners, `[[`, "P")
    for (m in seq_len(e$mstop)[-1]) {
      prev <- e$steps[[m - 1]]; js <- prev$sel
      for (k in seq_along(Bs))
        expect_equal(spec_xty(w, Bs[[k]], e$steps[[m]]$u),
                     spec_xty(w, Bs[[k]], prev$u) -
                       e$nu * as.numeric(spec_cross(w, Bs[[k]], Bs[[js]]) %*% prev$betas[[js]]),
                     tolerance = 1e-12, info = nm)
    }
    for (gram in 0:1) {
      r <- roadrunner:::bgam_boost_cpp(e$y, rep(e$mean_y, n), Bs, Ps, e$lambda, e$nu, e$mstop,
                                        0L, 1L, w_prior = if (nm == "exB") w else NULL,
                                        gram = gram)
      expect_identical(as.integer(r$selection_path) + 1L,
                       vapply(e$steps, function(s) as.integer(s$sel), 1L), info = nm)
      expect_equal(as.numeric(r$fitted), e$steps[[e$mstop]]$fitted, tolerance = 1e-11, info = nm)
      expect_equal(as.numeric(r$loss_path), vapply(e$steps, function(s) s$loss, 1),
                   tolerance = 1e-11, info = nm)
      for (j in seq_along(Bs))
        expect_equal(as.numeric(r$beta_list[[j]]), e$coef[[j]], tolerance = 1e-10, info = nm)
    }
  }
  # the tie of exA (columns 1 and 3 are the same predictor) goes to column 1
  expect_equal(g$exA$steps[[3]]$gains[1], g$exA$steps[[3]]$gains[3])
  expect_identical(g$exA$steps[[3]]$sel, 1)
  d <- g$exD                                                                # exD.df*
  expect_equal(spec_dfPencil(d$mu, 0), d$df0); expect_equal(spec_dfPencil(d$mu, 1), d$df1)
  expect_equal(spec_dfPencil(d$mu, 4), d$df4)
})

test_that("the basis and the penalty are the Lean definitions, with what is proved of them", {
  one_thread()
  set.seed(11)
  for (deg in 1:5) for (nkn in c(1L, 3L, 6L)) {
    lo <- round(stats::runif(1, -3, 0), 2); hi <- lo + round(stats::runif(1, 0.5, 4), 2)
    t <- spec_knots(lo, hi, nkn, deg)
    K <- nkn + deg + 1L
    info <- sprintf("degree %d, nknots %d", deg, nkn)
    # the knot vector bgam.default() builds                      (knots, knots_clamped)
    expect_equal(t, c(rep(lo, deg + 1L), lo + (hi - lo) * seq_len(nkn) / (nkn + 1),
                      rep(hi, deg + 1L)), tolerance = 1e-14, info = info)
    inside <- c(lo, hi, t[deg + 1L + seq_len(nkn)], stats::runif(6, lo, hi))
    outside <- c(lo - 0.3, lo - 2, hi + 0.01, hi + 5)
    x <- c(inside, outside)
    B <- eng_basis(x, t, deg)
    expect_equal(B, spec_design(t, deg, x), tolerance = 1e-12, info = info)
    expect_equal(rowSums(B), rep(1, length(x)), tolerance = 1e-12, info = info)  # basis_sum
    Bin <- B[seq_along(inside), , drop = FALSE]
    expect_true(all(Bin >= -1e-14) && all(Bin <= 1 + 1e-14), info = info)   # basis_nonneg, _le_one
    expect_true(all(rowSums(Bin != 0) <= deg + 1L), info = info)       # bsp_of_lt, bsp_of_gt
    xi <- spec_greville(t, deg)
    expect_equal(as.numeric(B %*% xi), x, tolerance = 1e-12, info = info)        # basis_greville
    expect_equal(as.numeric(B %*% (2 - 3 * xi)), 2 - 3 * x, tolerance = 1e-11,
                 info = info)                                                    # line_basis
    # outside the knots: the row at the boundary plus distance times a fixed slope vector
    slope_lo <- deg / (t[deg + 2] - t[2]) * ((0:(K - 1) == 1) - (0:(K - 1) == 0))
    slope_hi <- deg / (t[length(t) - 1] - t[length(t) - 1 - deg]) *
      ((0:(K - 1) == K - 1) - (0:(K - 1) == K - 2))
    for (d in c(0.3, 2)) {
      expect_equal(eng_basis(lo - d, t, deg)[1, ], eng_basis(lo, t, deg)[1, ] - d * slope_lo,
                   tolerance = 1e-12, info = info)                               # basis_below
      expect_equal(eng_basis(hi + d, t, deg)[1, ], eng_basis(hi, t, deg)[1, ] + d * slope_hi,
                   tolerance = 1e-12, info = info)                               # basis_above
    }
    # NOT proved in Lean: that slope is the derivative of the basis at the boundary
    h <- 1e-6 * (hi - lo)
    expect_equal((eng_basis(lo + h, t, deg)[1, ] - eng_basis(lo, t, deg)[1, ]) / h, slope_lo,
                 tolerance = 1e-4, info = info)
    expect_equal((eng_basis(hi, t, deg)[1, ] - eng_basis(hi - h, t, deg)[1, ]) / h, slope_hi,
                 tolerance = 1e-4, info = info)
    # an increasing affine map of the predictor                 (basis_knots_affine)
    a <- 2.5; b <- -1.25
    expect_equal(eng_basis(a * x + b, spec_knots(a * lo + b, a * hi + b, nkn, deg), deg), B,
                 tolerance = 1e-11, info = info)
    # NOT proved in Lean: a decreasing map reverses the columns
    expect_equal(eng_basis(-x, spec_knots(-hi, -lo, nkn, deg), deg), B[, K:1], tolerance = 1e-11,
                 info = info)
    tau <- spec_rescale(t, deg)
    for (dpen in seq_len(deg)) {
      P <- eng_pen(t, deg, dpen)
      expect_equal(P, un(spec_penMat(tau, deg, dpen, K)), tolerance = 1e-10, info = info)
      expect_equal(P, t(P), tolerance = 1e-12, info = info)                      # penMat_symm
      expect_gt(min(eigen(P, symmetric = TRUE, only.values = TRUE)$values),
                -1e-9 * max(abs(P)))                                             # penMatrix_psd
      v <- stats::rnorm(K)                                                       # pen_eq_quad
      expect_equal(sum(spec_dop(tau, deg, dpen, v)^2), spec_quad(P, v), tolerance = 1e-10)
      expect_lt(max(abs(P %*% rep(1, K))), 1e-9 * max(abs(P)))                   # dop_const
      if (dpen >= 2L)                                                            # penMat_line
        expect_lt(max(abs(P %*% (2 - 3 * xi))), 1e-8 * max(abs(P)) * max(1, abs(2 - 3 * xi)))
      else                                 # a first-order penalty does shrink a line
        expect_gt(max(abs(P %*% xi)), 1e-3)
      # the penalty does not depend on the units of the predictor   (rescale_affine)
      expect_equal(eng_pen(spec_knots(a * lo + b, a * hi + b, nkn, deg), deg, dpen), P,
                   tolerance = 1e-10, info = info)
    }
  }
})

test_that("bgam() takes the steps of the Lean definitions on random data", {
  one_thread()
  cases <- list(
    list(seed = 1, family = "gaussian", w = FALSE, nu = 0.1, deg = 3L, dpen = 2L, nkn = 6L),
    list(seed = 2, family = "gaussian", w = TRUE, nu = 1, deg = 2L, dpen = 1L, nkn = 4L),
    list(seed = 3, family = "gaussian", w = TRUE, nu = 0.5, deg = 1L, dpen = 1L, nkn = 3L,
         lin = "x2"),
    list(seed = 4, family = "binomial", w = FALSE, nu = 0.1, deg = 3L, dpen = 2L, nkn = 5L),
    list(seed = 5, family = "binomial", w = TRUE, nu = 1, deg = 3L, dpen = 3L, nkn = 4L),
    list(seed = 6, family = "gaussian", w = FALSE, nu = 0.3, deg = 5L, dpen = 2L, nkn = 20L))
  for (cs in cases) {
    d <- rand_data(cs$seed)
    y <- if (cs$family == "gaussian") d$y else d$yb
    n <- length(y)
    info <- sprintf("seed %d", cs$seed)
    mstop <- 25L
    f <- bfit(d$x, y, family = cs$family, nu = cs$nu, mstop = mstop, nknots = cs$nkn,
              degree = cs$deg, dpen = cs$dpen, weights = if (cs$w) d$w else NULL,
              unpenalized = cs$lin)
    w <- unit_w(if (cs$w) d$w else NULL, n)
    pr <- parts(f)
    F0 <- start_value(y, w, cs$family)
    expect_equal(f$intercept_value, F0, tolerance = 1e-13, info = info)
    # the design matrices and knots are those of the definitions
    for (j in seq_len(ncol(d$x))) {
      bl <- f$base_learners[[j]]
      if (identical(colnames(d$x)[j], cs$lin)) {
        # centred by the weighted mean                              (centre_sum)
        expect_equal(pr$Bs[[j]][, 1], d$x[, j] - spec_wmean(w, d$x[, j]), tolerance = 1e-13)
        expect_equal(bl$center, spec_wmean(w, d$x[, j]), tolerance = 1e-13)
        expect_lt(abs(sum(w * pr$Bs[[j]][, 1])), 1e-10)
      } else {
        t <- spec_knots(min(d$x[, j]), max(d$x[, j]), cs$nkn, cs$deg)
        expect_equal(bl$knots, t, tolerance = 1e-13, info = info)
        expect_equal(pr$Bs[[j]], spec_design(t, cs$deg, d$x[, j]), tolerance = 1e-11,
                     info = info)
      }
    }
    s <- spec_boost(y, pr$Bs, pr$Ps, pr$lam, cs$nu, mstop, cs$family, w, F0)
    expect_identical(f$selection_path, s$sel, info = info)
    for (j in seq_along(s$acc))
      expect_equal(as.numeric(f$coefficients[[j]]), s$acc[[j]], tolerance = 1e-7, info = info)
    expect_equal(f$linear.predictors, s$fitted, tolerance = 1e-8, info = info)
    for (j in setdiff(1:3, f$selection_path))                       # run_acc_of_not_mem
      expect_true(all(f$coefficients[[j]] == 0), info = info)
    expect_equal(unname(f$selection_frequency), tabulate(s$sel, 3L) / mstop)
    expect_equal(sum(f$selection_frequency), 1)                     # selFreq_sum
    # the selected fit solves the penalised normal equations         (normalP_blCoef)
    expect_lt(max(s$normal), 1e-8 * max(1, abs(y)) * n, label = info)
    # the weighted loss drops by exactly the proved amount (gaussian) and never rises
    start <- if (cs$family == "gaussian") sum(w * (y - F0)^2) else
      spec_logLoss(w, y, rep(F0, n))
    before <- c(start, s$wloss[-mstop])
    if (cs$family == "gaussian") {
      expect_equal(before - s$wloss, s$drop, tolerance = 1e-8, info = info)   # sqLoss_step
      # loss_path is the weighted mean squared error after each step
      expect_equal(f$loss_path, s$wloss / sum(w), tolerance = 1e-9, info = info)
      expect_equal(f$loss_path[mstop], spec_wmean(w, (y - f$fitted.values)^2), tolerance = 1e-12)
      expect_equal(f$fitted.values, f$linear.predictors)
    } else {
      # logLoss_step: at least a quarter of the squared-error drop, less the overshoot
      expect_true(all(s$wloss <= before - s$drop / 8 + 1e-9), info = info)
      expect_equal(f$fitted.values, spec_sigmoid(f$linear.predictors), tolerance = 1e-13)
      # loss_path is the weighted mean deviance, twice the mean loss (deviance_eq_logLoss)
      expect_equal(f$loss_path, 2 * s$wloss / sum(w), tolerance = 1e-8, info = info)
    }
    # ... and never rises                          (sqLossPath_step_le, devPath_step_le)
    expect_true(all(diff(c(2^(cs$family == "binomial") * start / sum(w), f$loss_path)) <= 1e-12),
                info = info)
    # the weighted mean of the residuals stays zero  (linear_keeps_mean, spline_keeps_mean)
    if (cs$family == "gaussian")
      expect_lt(abs(sum(w * (y - f$fitted.values))), 1e-9 * sum(w * abs(y)))
    expect_true(all(s$wloss <= before + 1e-10), info = info)   # step_drop_nonneg, logLoss_step_le
    expect_true(all(s$gains >= -1e-10), info = info)           # gain_nonneg
    # storing only the coefficients is exact                       (run_fitted, predict)
    newx <- d$newx; colnames(newx) <- colnames(d$x)
    expect_equal(as.numeric(predict(f, d$x, type = "link")), f$linear.predictors,
                 tolerance = 1e-10, info = info)
    rows <- function(xr) lapply(seq_len(ncol(d$x)), function(j) {
      bl <- f$base_learners[[j]]
      if (identical(colnames(d$x)[j], cs$lin)) xr[j] - spec_wmean(w, d$x[, j])
      else spec_design(bl$knots, cs$deg, xr[j])[1, ]
    })
    expect_equal(as.numeric(predict(f, newx, type = "link")),
                 vapply(seq_len(nrow(newx)), function(i)
                   spec_predict(F0, s$acc, rows(newx[i, ])), 1), tolerance = 1e-7, info = info)
  }
})

test_that("equal gains go to the lowest predictor index (IsBest, select_isBest)", {
  one_thread()
  d <- rand_data(31, dup = TRUE)             # column 3 repeats column 1
  n <- length(d$y)
  y <- -2.5 * d$y + 4
  w <- unit_w(d$w, n)
  # ten steps: fewer than the band widths add up to, so the engine recomputes B'Wu
  # from the residuals in every step; thirty steps: it updates B'Wu through the
  # cross-product blocks. On both routes the two gains are the same number.
  for (mstop in c(10L, 30L)) {
    f <- bfit(d$x, y, mstop = mstop, nknots = 5L, lambda_method = "fixed", lambda_fixed = 2,
              weights = d$w)
    expect_false(3L %in% f$selection_path)                    # not_isBest_of_eq_of_lt
    expect_true(1L %in% f$selection_path)
    expect_true(all(f$coefficients[[3]] == 0))
  }
  pr <- parts(f)
  expect_identical(pr$Bs[[1]], pr$Bs[[3]])
  s <- spec_boost(y, pr$Bs, pr$Ps, pr$lam, 0.1, 30L, "gaussian", w, f$intercept_value)
  expect_identical(s$gains[, 1], s$gains[, 3])
  expect_false(3L %in% s$sel)
  expect_identical(f$selection_path, s$sel)
  eng <- function(gram, wp = w) roadrunner:::bgam_boost_cpp(
    y, rep(f$intercept_value, n), pr$Bs, pr$Ps, pr$lam, 0.1, 30L, 0L, 1L, w_prior = wp,
    gram = gram)
  r0 <- eng(0L)                              # the same thirty steps, without cross-products
  expect_identical(as.integer(r0$selection_path) + 1L, s$sel)
  # With the cross-product updates the right-hand sides of the two identical columns
  # are served by blocks read in different directions; the blocks are formed so that
  # both directions hold the same numbers (cross_transpose), and the path is the same.
  r1 <- eng(1L)
  expect_equal(as.numeric(r1$fitted), as.numeric(r0$fitted), tolerance = 1e-9)
  expect_identical(as.integer(r1$selection_path), as.integer(r0$selection_path))
  expect_true(all(r1$beta_list[[3]] == 0))
  # the repeated column in every position relative to the others, with and without weights
  for (ord in list(c(1, 2, 3), c(2, 1, 3), c(1, 3, 2), c(3, 1, 2))) for (wp in list(w, NULL)) {
    e <- function(gram) roadrunner:::bgam_boost_cpp(
      y, rep(f$intercept_value, n), pr$Bs[ord], pr$Ps[ord], pr$lam[ord], 0.1, 60L, 0L, 1L,
      w_prior = wp, gram = gram)
    a0 <- e(0L); a1 <- e(1L)
    later <- max(which(ord != 2))            # the second copy of the repeated column
    expect_false((later - 1L) %in% a0$selection_path)
    expect_identical(as.integer(a1$selection_path), as.integer(a0$selection_path))
  }
})

test_that("the base-learner fit is the penalised least-squares minimiser", {
  one_thread()
  d <- rand_data(21)
  f <- bfit(d$x, d$y, mstop = 1L, weights = d$w, nknots = 5L)
  pr <- parts(f); w <- unit_w(d$w, length(d$y))
  u <- d$y - f$intercept_value
  set.seed(3)
  for (j in 1:2) {
    B <- pr$Bs[[j]]; P <- pr$Ps[[j]]; lam <- pr$lam[j]
    beta <- spec_blCoef(w, B, P, u, lam)
    for (r in 1:5) {                                           # pobj_gap, pobj_isMin
      b <- beta + stats::rnorm(length(beta), sd = 0.3)
      gap <- sum(w * as.numeric(B %*% (b - beta))^2) + lam * spec_quad(P, b - beta)
      expect_equal(spec_pobj(w, B, P, u, lam, b) - spec_pobj(w, B, P, u, lam, beta), gap,
                   tolerance = 1e-8)
      expect_gte(gap, 0)
    }
    # the gain is the drop of the weighted residual sum of squares   (gain_eq, gain_normal)
    g <- spec_gain(w, B, u, beta)
    expect_equal(g, sum(w * u^2) - sum(w * (u - as.numeric(B %*% beta))^2), tolerance = 1e-9)
    expect_equal(g, unname(spec_quad(spec_gram(w, B), beta) + 2 * lam * spec_quad(P, beta)),
                 tolerance = 1e-9)
    expect_lte(g, sum(w * u^2))                                # gain_le
  }
  # the first step of bgam() is nu times the best of these fits
  g <- vapply(1:3, function(j) spec_gain(w, pr$Bs[[j]], u,
                                         spec_blCoef(w, pr$Bs[[j]], pr$Ps[[j]], u, pr$lam[j])), 1)
  j <- f$selection_path[1]
  expect_identical(j, spec_select(g))
  expect_equal(as.numeric(f$coefficients[[j]]),
               0.1 * spec_blCoef(w, pr$Bs[[j]], pr$Ps[[j]], u, pr$lam[j]), tolerance = 1e-9)
})

test_that("a linear effect is not shrunk by a penalty of order two or more (line_fit)", {
  one_thread()
  set.seed(5)
  n <- 30L
  x <- cbind(x1 = round(stats::runif(n, -2, 3), 2), x2 = round(stats::rnorm(n), 1))
  y <- 1.5 - 2 * x[, 1]
  for (dpen in 2:3) for (lam in c(1e-3, 10, 1e6)) {
    f <- bfit(x, y, nu = 1, mstop = 1L, degree = 3L, dpen = dpen, nknots = 7L,
              lambda_method = "fixed", lambda_fixed = lam, weights = seq_len(n))
    expect_identical(f$selection_path, 1L)
    expect_equal(f$fitted.values, y, tolerance = 1e-7)
    t <- f$base_learners[[1]]$knots
    cen <- f$intercept_value                 # the residual is the line minus the start
    expect_equal(as.numeric(f$coefficients[[1]]), (1.5 - cen) - 2 * spec_greville(t, 3L),
                 tolerance = 1e-6)
    # and the component goes on as that line outside the range
    expect_equal(as.numeric(predict(f, cbind(x1 = c(-10, 40), x2 = 0))), 1.5 - 2 * c(-10, 40),
                 tolerance = 1e-5)
  }
  # a first-order penalty does shrink it
  f1 <- bfit(x, y, nu = 1, mstop = 1L, degree = 3L, dpen = 1L, nknots = 7L,
             lambda_method = "fixed", lambda_fixed = 10)
  expect_gt(max(abs(f1$fitted.values - y)), 1e-3)
})

test_that("the invariances proved in Lean hold for the fit", {
  one_thread()
  d <- rand_data(31)
  n <- length(d$y)
  args <- list(mstop = 30L, nknots = 5L, lambda_method = "fixed", lambda_fixed = 2)
  f0 <- do.call(bfit, c(list(d$x, d$y, weights = d$w), args))
  # an increasing affine map of a predictor                     (basis_knots_affine)
  x2 <- d$x; x2[, 2] <- 3 * x2[, 2] - 7
  f1 <- do.call(bfit, c(list(x2, d$y, weights = d$w), args))
  expect_identical(f1$selection_path, f0$selection_path)
  expect_equal(f1$fitted.values, f0$fitted.values, tolerance = 1e-9)
  expect_equal(f1$coefficients, f0$coefficients, tolerance = 1e-8)
  # NOT proved in Lean: a decreasing map (the coefficients come out reversed)
  x3 <- d$x; x3[, 2] <- -x3[, 2]
  f2 <- do.call(bfit, c(list(x3, d$y, weights = d$w), args))
  expect_identical(f2$selection_path, f0$selection_path)
  expect_equal(f2$fitted.values, f0$fitted.values, tolerance = 1e-9)
  expect_equal(as.numeric(f2$coefficients[[2]]), rev(as.numeric(f0$coefficients[[2]])),
               tolerance = 1e-8)
  # an affine map of y                              (normalP_smul, gain_smul, isBest_scale)
  f3 <- do.call(bfit, c(list(d$x, -2.5 * d$y + 4, weights = d$w), args))
  expect_identical(f3$selection_path, f0$selection_path)
  expect_equal(f3$fitted.values, -2.5 * f0$fitted.values + 4, tolerance = 1e-9)
  for (j in 1:3)
    expect_equal(as.numeric(f3$coefficients[[j]]), -2.5 * as.numeric(f0$coefficients[[j]]),
                 tolerance = 1e-8)
  # ... for the binomial family only a common shift of the predictors' scale applies
  fb0 <- do.call(bfit, c(list(d$x, d$yb, family = "binomial"), args))
  fb1 <- do.call(bfit, c(list(x2, d$yb, family = "binomial"), args))
  expect_identical(fb1$selection_path, fb0$selection_path)
  expect_equal(fb1$fitted.values, fb0$fitted.values, tolerance = 1e-9)
  # the order of the rows                           (gram_rowEquiv, xty_rowEquiv)
  set.seed(8); o <- sample(n)
  f4 <- do.call(bfit, c(list(d$x[o, ], d$y[o], weights = d$w[o]), args))
  expect_identical(f4$selection_path, f0$selection_path)
  expect_equal(f4$fitted.values, f0$fitted.values[o], tolerance = 1e-9)
  expect_equal(f4$coefficients, f0$coefficients, tolerance = 1e-8)
  # a common factor on the weights: they are rescaled to mean one
  f5 <- do.call(bfit, c(list(d$x, d$y, weights = 7 * d$w), args))
  expect_identical(f5$selection_path, f0$selection_path)
  expect_equal(f5$coefficients, f0$coefficients, tolerance = 1e-10)
  # repeated rows are integer weights once a fixed lambda is rescaled (normalP_weightScale):
  # with weights k (mean kbar) the code uses k / kbar, so lambda / kbar gives the same fit
  k <- rep(c(1L, 2L, 3L, 1L), length.out = n)
  rep_rows <- rep(seq_len(n), k)
  fr <- do.call(bfit, c(list(d$x[rep_rows, ], d$y[rep_rows]), args))
  fw <- bfit(d$x, d$y, weights = k, mstop = 30L, nknots = 5L, lambda_method = "fixed",
             lambda_fixed = 2 / mean(k))
  expect_identical(fw$selection_path, fr$selection_path)
  expect_equal(fw$coefficients, fr$coefficients, tolerance = 1e-8)
  # ... and with lambda calibrated from df_target they are integer weights as they
  # stand (repeated_rows): the calibrated lambda is the one of the repeated rows
  # divided by kbar, the path, the coefficients and the loss path are the same; also
  # with a linear base-learner (wmean_fiber) and for the binomial family
  for (fam in c("gaussian", "binomial")) for (lin in list(NULL, "x3")) {
    yy <- if (fam == "gaussian") d$y else d$yb
    a2 <- list(mstop = 30L, nknots = 5L, df_target = 3.5, family = fam, unpenalized = lin)
    fr <- do.call(bfit, c(list(d$x[rep_rows, ], yy[rep_rows]), a2))
    fw <- do.call(bfit, c(list(d$x, yy, weights = k), a2))
    info <- paste(fam, lin)
    lam_r <- vapply(fr$base_learners, function(b) b$lambda, 1)
    lam_w <- vapply(fw$base_learners, function(b) b$lambda, 1)
    expect_equal(lam_w, lam_r / mean(k), tolerance = 1e-6, info = info)       # df_weightScale
    expect_identical(fw$selection_path, fr$selection_path, info = info)
    expect_equal(fw$coefficients, fr$coefficients, tolerance = 1e-6, info = info)
    expect_equal(fw$intercept_value, fr$intercept_value, tolerance = 1e-12, info = info)
    expect_equal(fw$fitted.values[rep_rows], fr$fitted.values, tolerance = 1e-7, info = info)
    expect_equal(fw$loss_path, fr$loss_path, tolerance = 1e-7, info = info)
    if (!is.null(lin))
      expect_equal(fw$base_learners$x3$center, fr$base_learners$x3$center, tolerance = 1e-12)
  }
  # gram_fiber, xty_fiber, gain_fiber, gain_weightScale on the matrices of the fit
  pr <- parts(fw); prr <- parts(fr); u <- d$y - mean(d$y); cc <- 1 / mean(k)
  for (j in 1:2) {
    expect_equal(spec_gram(rep(1, length(rep_rows)), prr$Bs[[j]]), spec_gram(k, pr$Bs[[j]]),
                 tolerance = 1e-12)
    expect_equal(spec_xty(rep(1, length(rep_rows)), prr$Bs[[j]], u[rep_rows]),
                 spec_xty(k, pr$Bs[[j]], u), tolerance = 1e-12)
    b <- spec_blCoef(k, pr$Bs[[j]], pr$Ps[[j]], u, 2)
    expect_equal(spec_gain(rep(1, length(rep_rows)), prr$Bs[[j]], u[rep_rows], b),
                 spec_gain(k, pr$Bs[[j]], u, b), tolerance = 1e-10)
    expect_equal(spec_gain(cc * k, pr$Bs[[j]], u, b), cc * spec_gain(k, pr$Bs[[j]], u, b),
                 tolerance = 1e-10)
  }
  # the order of the columns, when no two gains are equal: the same model
  fa <- do.call(bfit, c(list(d$x[, 1:2], d$y), args))
  fb <- do.call(bfit, c(list(d$x[, 2:1], d$y), args))
  expect_identical(fb$selection_path, 3L - fa$selection_path)
  expect_equal(fb$fitted.values, fa$fitted.values, tolerance = 1e-10)
})

test_that("lambda is calibrated to the trace of the smoother matrix (Df.lean)", {
  one_thread()
  d <- rand_data(41, n = 60L)
  for (df_target in c(2.5, 4, 6)) {
    f <- bfit(d$x[, 1:2], d$y, mstop = 2L, nknots = 8L, df_target = df_target,
              weights = d$w)
    for (j in 1:2) {
      bl <- f$base_learners[[j]]
      B <- un(bl$B_train); P <- eng_pen(bl$knots, bl$degree, bl$dpen)
      # the Gram matrix of the weighted fit: the smoother is B (B'WB + lam P)^-1 B'W
      w <- unit_w(d$w, nrow(B))                                # (trace_smoother_weighted)
      G <- spec_gram(w, B)
      S <- B %*% solve(G + bl$lambda * P, t(B * w))
      expect_equal(sum(diag(S)), df_target, tolerance = 1e-6)
      # df does not depend on the scale of the weights once lambda follows  (df_weightScale)
      expect_equal(sum(diag(solve(3 * G + 3 * bl$lambda * P, 3 * G))), df_target, tolerance = 1e-6)
      expect_equal(sum(diag(S)), sum(diag(solve(G + bl$lambda * P, G))),
                   tolerance = 1e-9)                                       # trace_smoother
      mu <- as.numeric(roadrunner:::bgam_pencil_cpp(G, P))
      expect_true(all(mu > -1e-10 & mu < 1 + 1e-10))
      for (lam in c(0.01, 1, bl$lambda, 300))                              # trace_eq_dfPencil
        expect_equal(spec_dfPencil(mu, lam), sum(diag(solve(G + lam * P, G))), tolerance = 1e-8)
      # the hypotheses of trace_eq_dfPencil, for V built as the code builds mu
      R <- chol(G + P); ev <- eigen(backsolve(R, t(backsolve(R, G, transpose = TRUE)),
                                              transpose = TRUE), symmetric = TRUE)
      V <- backsolve(R, ev$vectors)
      expect_equal(t(V) %*% (G + P) %*% V, diag(ncol(G)), tolerance = 1e-8)
      expect_equal(t(V) %*% G %*% V, diag(ev$values), tolerance = 1e-8)
      expect_equal(sort(ev$values), sort(mu), tolerance = 1e-8)
      lams <- 10^seq(-3, 4, length.out = 15)                               # dfPencil_strictAnti
      expect_true(all(diff(vapply(lams, function(l) spec_dfPencil(mu, l), 1)) < 0))
      # the directions the penalty leaves alone count one each: df stays above dpen
      expect_equal(sum(mu > 1 - 1e-8), bl$dpen)
      expect_gt(spec_dfPencil(mu, 1e8), bl$dpen - 1e-6)
    }
  }
})
