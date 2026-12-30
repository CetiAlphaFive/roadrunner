# krls() against its formal specification in dev/lean/core/RR/Krls.
#
# What Lean proves is listed in dev/lean/core/README-krls.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Krls/Golden.lean, whose coefficients, fitted
#     values, leave-one-out errors, marginal effects and variances are proved
#     exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions must agree with the C++
#     engine on random data (tied rows, weights, every kernel, both routes);
#  3. the proved consequences (stationarity, the gap identity, the
#     leave-one-out shortcut against real refits, the eigen route, the Nystrom
#     identities, the invariances) are evaluated numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-krls-golden.R")))
one_thread <- function() RcppParallel::setThreadOptions(numThreads = 1)

# ---- the definitions of RR/Krls/Basic.lean -----------------------------------
mulVec <- function(A, v) as.numeric(A %*% v)
spec_obj <- function(w, K, y, lam, c)                       # RR.Krls.obj
  sum(w * (y - mulVec(K, c))^2) + lam * sum(c * mulVec(K, c))
spec_curv <- function(w, K, lam, d)                         # RR.Krls.curv
  sum(w * mulVec(K, d)^2) + lam * sum(d * mulVec(K, d))
spec_stat <- function(w, K, y, lam, c)                      # RR.Krls.Stat: lhs - rhs
  w * (y - mulVec(K, c)) - lam * c
spec_coef <- function(Gi, y) mulVec(Gi, y)                  # RR.Krls.coef
spec_looLoss <- function(Gi, y) sum((spec_coef(Gi, y) / diag(Gi))^2)   # RR.Krls.looLoss
spec_looCoef <- function(Gi, y, i) {                        # RR.Krls.looCoef
  c <- spec_coef(Gi, y)
  c - c[i] / Gi[i, i] * Gi[, i]
}
spec_postVar <- function(Gi, kss, ks) kss - sum(ks * mulVec(Gi, ks))   # RR.Krls.postVar

# ---- RR/Krls/Eigen.lean ------------------------------------------------------
spec_eigM <- function(Q, a) Q %*% diag(a, length(a)) %*% t(Q)          # RR.Krls.eigM
spec_eigCoef <- function(Q, d, lam, y) mulVec(Q, mulVec(t(Q), y) / (d + lam))   # eigCoef
spec_eigGinvDiag <- function(Q, d, lam)                     # RR.Krls.eigGinvDiag
  vapply(seq_len(nrow(Q)), function(i) sum(Q[i, ]^2 / (d + lam)), 1)
spec_eigLooLoss <- function(Q, d, lam, y)                   # RR.Krls.eigLooLoss
  sum((spec_eigCoef(Q, d, lam, y) / spec_eigGinvDiag(Q, d, lam))^2)
spec_effDf <- function(d, lam) sum(d / (d + lam))           # RR.Krls.effDf
spec_gcvLoss <- function(Q, d, lam, y) {                    # RR.Krls.gcvLoss
  n <- nrow(Q)
  sum((lam / (d + lam))^2 * mulVec(t(Q), y)^2) / n / (1 - spec_effDf(d, lam) / n)^2
}

# ---- RR/Krls/Kernel.lean -----------------------------------------------------
spec_dot <- function(a, b) sum(a * b)                       # RR.Krls.dot
spec_sqdist <- function(a, b) sum((a - b)^2)                # RR.Krls.sqdist
spec_linKer <- function(a, b) spec_dot(a, b)                # RR.Krls.linKer
spec_polyKer <- function(c0, deg) function(a, b) (spec_dot(a, b) + c0)^deg   # polyKer
spec_gaussKer <- function(sigma) function(a, b) exp(-sum((a - b)^2 / sigma)) # gaussKer
spec_kmat <- function(ker, X) {                             # RR.Krls.kmat
  n <- nrow(X)
  K <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) K[i, j] <- ker(X[i, ], X[j, ])
  K
}
spec_predS <- function(ker, X, c, x)                        # RR.Krls.predS
  sum(vapply(seq_len(nrow(X)), function(j) ker(x, X[j, ]) * c[j], 1))
spec_stdX <- function(mu, s, x) (x - mu) / s                # RR.Krls.stdX
spec_stdY <- function(my, sy, y) (y - my) / sy              # RR.Krls.stdY
spec_pred <- function(ker, mu, s, my, sy, Xs, c, x)         # RR.Krls.pred
  my + sy * spec_predS(ker, Xs, c, spec_stdX(mu, s, x))
spec_derivMat <- function(sigma, X, K, c) {                 # RR.Krls.derivMat
  n <- nrow(X); p <- ncol(X)
  D <- matrix(0, n, p)
  for (i in seq_len(n)) for (k in seq_len(p))
    D[i, k] <- -2 / sigma[k] * sum((X[i, k] - X[, k]) * K[i, ] * c)
  D
}
spec_avgDeriv <- function(sigma, X, K, c) colSums(spec_derivMat(sigma, X, K, c)) / nrow(X)
spec_derivU <- function(X, K, k)                            # RR.Krls.derivU
  X[, k] * mulVec(K, rep(1, nrow(X))) - mulVec(K, X[, k])
spec_varAvgDeriv <- function(sigma, X, K, Vc)               # RR.Krls.varAvgDeriv
  vapply(seq_len(ncol(X)), function(k) {
    u <- spec_derivU(X, K, k)
    4 / sigma[k]^2 / nrow(X)^2 * sum(u * mulVec(Vc, u))
  }, 1)
spec_gaussGrad <- function(sigma, X, c, x, k)               # RR.Krls.gaussGrad
  sum(vapply(seq_len(nrow(X)), function(j)
    -2 / sigma[k] * (x[k] - X[j, k]) * spec_gaussKer(sigma)(x, X[j, ]) * c[j], 1))
spec_polyGrad <- function(c0, deg, X, c, x, k)              # RR.Krls.polyGrad
  sum(vapply(seq_len(nrow(X)), function(j)
    deg * (spec_dot(x, X[j, ]) + c0)^(deg - 1) * X[j, k] * c[j], 1))

# ---- RR/Krls/Nystrom.lean ----------------------------------------------------
spec_ridgeCoef <- function(B, Phi, y) mulVec(B, mulVec(t(Phi), y))     # ridgeCoef
spec_nysPhi <- function(C, U, r) C %*% U %*% diag(r, length(r))        # nysPhi
spec_nysAlpha <- function(U, r, beta) mulVec(U, r * beta)              # nysAlpha

# ---- RR/Krls/Weights.lean ----------------------------------------------------
spec_wnorm <- function(w) w * length(w) / sum(w)                       # RR.Krls.wnorm
spec_wmean <- function(w, x) sum(w * x) / sum(w)                       # RR.Krls.wmean
spec_wss <- function(w, x) sum(w * (x - spec_wmean(w, x))^2)           # RR.Krls.wss
spec_wvar <- function(w, x) {                                          # RR.Krls.wvar
  n <- length(x)
  spec_wss(w, x) / sum(w) * n / (n - 1)
}
spec_fiberSum <- function(g, v) as.numeric(tapply(v, g, sum))          # RR.Krls.fiberSum

# ---- helpers ------------------------------------------------------------------
un <- function(x) { dimnames(x) <- NULL; x }
# what krls.default() does before anything else: mean() and sd(), or with
# weights the weighted mean and standard deviation (RR.Krls.Fit)
stdise <- function(X, y, w = NULL) {
  if (is.null(w)) {
    mu <- colMeans(X); s <- apply(X, 2L, stats::sd); my <- mean(y); sy <- stats::sd(y)
  } else {
    mu <- apply(X, 2L, function(v) spec_wmean(w, v))
    s <- apply(X, 2L, function(v) sqrt(spec_wvar(w, v)))
    my <- spec_wmean(w, y); sy <- sqrt(spec_wvar(w, y))
  }
  list(mu = mu, s = s, my = my, sy = sy,
       Xs = sweep(sweep(X, 2L, mu), 2L, s, "/"), ys = (y - my) / sy)
}
# random data with tied predictor values and two identical rows
rand_data <- function(seed, n = 30L, p = 3L) {
  set.seed(seed)
  x <- matrix(round(stats::rnorm(n * p), 1), n, p)
  x[2, ] <- x[1, ]
  y <- round(sin(x[, 1]) + 0.5 * x[, 2]^2 - 0.3 * x[, p] + stats::rnorm(n, sd = 0.3), 2)
  list(x = x, y = y, w = sample(c(0.5, 1, 1, 2, 3.25), n, replace = TRUE),
       newx = matrix(round(stats::rnorm(5 * p), 1), 5, p))
}
kfit <- function(...) suppressWarnings(krls(..., nthreads = 1))
kernels <- list(
  gaussian = function(f) spec_gaussKer(f$sigma_vec),
  linear = function(f) spec_linKer,
  poly1 = function(f) spec_polyKer(f$poly_c, 1), poly2 = function(f) spec_polyKer(f$poly_c, 2),
  poly3 = function(f) spec_polyKer(f$poly_c, 3), poly4 = function(f) spec_polyKer(f$poly_c, 4))

# ==============================================================================
test_that("the engine reproduces exA, a kernel matrix given exactly (Golden.lean)", {
  one_thread()
  e <- golden()$exA
  n <- length(e$y)
  eo <- roadrunner:::krls_eig_cpp(e$K)
  d <- as.numeric(eo$values); V <- eo$vectors
  expect_equal(d, e$d, tolerance = 1e-13)                               # exA.K_eq
  expect_equal(spec_eigM(V, d), e$K, tolerance = 1e-13)
  Vty <- mulVec(t(V), e$y)
  sol <- roadrunner:::krls_solve_cpp(d, V, Vty, e$lambda)
  expect_equal(as.numeric(sol$coeffs), e$coef, tolerance = 1e-13)       # exA.eigCoef_eq
  expect_equal(as.numeric(sol$diagGinv), diag(e$Gi), tolerance = 1e-13) # exA.ginv_diag
  expect_equal(sol$Le, e$Le, tolerance = 1e-13)                         # exA.eigLooLoss_eq
  expect_equal(roadrunner:::krls_loo_loss_cpp(d, V, Vty, e$lambda), e$Le, tolerance = 1e-13)
  expect_equal(roadrunner:::krls_gcv_loss_cpp(d, Vty, sum(e$y^2), n, e$lambda), e$gcv,
               tolerance = 1e-13)                                       # exA.gcv_eq
  expect_equal(sum(d / (d + e$lambda)), e$effdf, tolerance = 1e-13)     # exA.effDf_eq
  w <- e$s2 / (d + e$lambda)^2
  expect_equal(un(roadrunner:::krls_vdvt_cpp(V, w)), e$Vc, tolerance = 1e-13)        # exA.Vc_eig
  expect_equal(un(roadrunner:::krls_vdvt_cpp(V, d^2 * w)), e$Vf, tolerance = 1e-13)  # exA.Vf_eq
  sg <- rep(e$sigma, 2)
  expect_equal(un(roadrunner:::krls_deriv_cpp(e$X, e$K, e$coef, sg)), e$deriv,
               tolerance = 1e-13)                                       # exA.deriv_eq
  expect_equal(as.numeric(roadrunner:::krls_avg_deriv_var_cpp(e$X, e$K, V, d, sg, e$lambda,
                                                              e$s2)),
               e$varavg, tolerance = 1e-13)                             # exA.varavg_eq
  # the R copies of the definitions give the same numbers
  expect_equal(solve(e$K + e$lambda * diag(n)), e$Gi, tolerance = 1e-13)
  expect_equal(spec_coef(e$Gi, e$y), e$coef, tolerance = 1e-14)
  expect_equal(spec_eigCoef(e$Q, e$d, e$lambda, e$y), e$coef, tolerance = 1e-14)
  expect_equal(mulVec(e$K, e$coef), e$fitted, tolerance = 1e-14)
  expect_equal(spec_looLoss(e$Gi, e$y), e$Le, tolerance = 1e-14)
  expect_equal(spec_eigLooLoss(e$Q, e$d, e$lambda, e$y), e$Le, tolerance = 1e-14)
  expect_equal(spec_gcvLoss(e$Q, e$d, e$lambda, e$y), e$gcv, tolerance = 1e-14)
  expect_equal(spec_derivMat(sg, e$X, e$K, e$coef), e$deriv, tolerance = 1e-14)
  expect_equal(spec_avgDeriv(sg, e$X, e$K, e$coef), e$avg, tolerance = 1e-14)
  expect_equal(spec_varAvgDeriv(sg, e$X, e$K, e$Vc), e$varavg, tolerance = 1e-14)
  # exA.loo_refit: the engine, run on the data without observation i, misses
  # observation i by exactly c_i / Gi_ii
  for (i in seq_len(n)) {
    eo_i <- roadrunner:::krls_eig_cpp(e$K[-i, -i])
    c_i <- as.numeric(roadrunner:::krls_solve_cpp(
      as.numeric(eo_i$values), eo_i$vectors, mulVec(t(eo_i$vectors), e$y[-i]), e$lambda)$coeffs)
    expect_equal(e$y[i] - sum(e$K[i, -i] * c_i), e$loo[i], tolerance = 1e-13)
    b <- spec_looCoef(e$Gi, e$y, i)
    expect_equal(b[-i], c_i, tolerance = 1e-13)
    expect_equal(b[i], 0, tolerance = 1e-15)
  }
})

test_that("krls() reproduces exB (poly2 kernel) from the raw data (Golden.lean)", {
  e <- golden()$exB
  f <- kfit(e$x, e$y, whichkernel = "poly2", poly_c = e$poly_c, lambda = e$lambda)
  expect_equal(un(f$K), e$K, tolerance = 1e-13)                         # exB.K_eq
  expect_equal(as.numeric(f$coeffs), e$coef, tolerance = 1e-12)         # exB.coef_eq
  expect_equal(as.numeric(f$fitted), e$fitted, tolerance = 1e-12)       # exB.fit_eq
  expect_equal(f$Looe, e$Looe, tolerance = 1e-12)                       # exB.Looe_eq
  expect_equal(un(f$derivatives), e$deriv, tolerance = 1e-12)           # exB.deriv_eq
  expect_equal(as.numeric(f$avgderivatives), e$avg, tolerance = 1e-12)  # exB.avg_eq
  expect_equal(un(f$vcov.c), e$Vc, tolerance = 1e-12)                   # exB.Vc_eq
  expect_equal(f$Neffective, e$effdf, tolerance = 1e-12)                # exB.trace_eq
  expect_equal(as.numeric(predict(f, e$newx)$fit), e$pred, tolerance = 1e-12)      # exB.pred_eq
  expect_equal(as.numeric(predict(f, e$newx, type = "variance")), e$postvar,
               tolerance = 1e-11)                                       # exB.pv_eq
  expect_equal(as.numeric(predict(f, e$newx, type = "variance", unscale = TRUE)),
               e$postvar * e$sy^2, tolerance = 1e-11)
  # the R copies of the definitions
  s <- stdise(e$x, e$y)
  expect_equal(unname(s$mu), e$mu); expect_equal(unname(s$s), e$s)      # exB.mean_x, exB.sd_x
  expect_equal(c(s$my, s$sy), c(e$my, e$sy))                            # exB.mean_y, exB.sd_y
  ker <- spec_polyKer(e$poly_c, 2)
  expect_equal(spec_kmat(ker, s$Xs), e$K, tolerance = 1e-13)
  for (i in seq_len(nrow(e$newx)))
    expect_equal(spec_pred(ker, s$mu, s$s, s$my, s$sy, s$Xs, e$coef, e$newx[i, ]), e$pred[i],
                 tolerance = 1e-12)
  for (i in 1:5) for (k in 1:2)
    expect_equal(s$sy / s$s[[k]] * spec_polyGrad(e$poly_c, 2, s$Xs, e$coef, s$Xs[i, ], k),
                 e$deriv[i, k], tolerance = 1e-12)
})

test_that("krls() reproduces exC (linear kernel, weights, tied rows) (Golden.lean)", {
  e <- golden()$exC
  f <- kfit(e$x, e$y, whichkernel = "linear", weights = e$weights, lambda = e$lambda)
  expect_equal(f$weights, e$w)                                          # exC.w_eq, exC.w_pos
  expect_equal(spec_wnorm(e$weights), e$w)
  # the weighted means and standard deviations: exC.mean_x, exC.sd_x, exC.mean_y, exC.sd_y
  expect_equal(unname(f$std$X_means), e$mu, tolerance = 1e-14)
  expect_equal(unname(f$std$X_sds), e$s, tolerance = 1e-14)
  expect_equal(c(f$std$y_mean, f$std$y_sd), c(e$my, e$sy), tolerance = 1e-14)
  s <- stdise(e$x, e$y, e$weights)
  expect_equal(unname(c(s$mu, s$s, s$my, s$sy)), c(e$mu, e$s, e$my, e$sy), tolerance = 1e-14)
  expect_equal(s$ys, e$ys, tolerance = 1e-14)                           # exC.ys_eq
  expect_false(isTRUE(all.equal(unname(colMeans(e$x)), e$mu)))          # exC.unweighted_differs
  expect_equal(un(f$K), e$K, tolerance = 1e-13)                         # exC.K_eq
  expect_equal(as.numeric(f$coeffs), e$coef, tolerance = 1e-12)         # exC.coef_eq
  expect_equal(as.numeric(f$fitted), e$fitted, tolerance = 1e-12)       # exC.fit_eq
  expect_equal(f$Looe, e$Looe, tolerance = 1e-12)                       # exC.looLoss_eq
  expect_equal(un(f$derivatives), matrix(e$slope, 5, 2, byrow = TRUE), tolerance = 1e-12)
  expect_equal(as.numeric(predict(f, e$newx)$fit), e$pred, tolerance = 1e-12)   # exC.pred_eq
  # exC.stat, exC.loo_stat, exC.loo_eq in the R copies
  expect_equal(spec_stat(e$w, e$K, e$ys, e$lambda, e$coef), rep(0, 5), tolerance = 1e-14)
  for (i in 1:5) {
    w0 <- replace(e$w, i, 0)
    expect_equal(spec_stat(w0, e$K, e$ys, e$lambda, e$looB[i, ]), rep(0, 5), tolerance = 1e-14)
    expect_equal(e$ys[i] - sum(e$K[i, ] * e$looB[i, ]), e$loo[i], tolerance = 1e-14)
  }
  expect_equal(sum(e$w * e$loo^2), e$Le, tolerance = 1e-14)
})

test_that("the R copies of the Nystrom definitions reproduce exD (Golden.lean)", {
  # No part of the package takes C and W as input, so this example checks the
  # transcription only; the code is tied to it in the Nystrom test below.
  e <- golden()$exD
  Phi <- spec_nysPhi(e$C, e$U, e$r)
  B <- solve(crossprod(Phi) + e$lambda * diag(3))
  beta <- spec_ridgeCoef(B, Phi, e$y)
  expect_equal(beta, e$beta, tolerance = 1e-13)                         # exD.β_eq
  alpha <- spec_nysAlpha(e$U, e$r, beta)
  expect_equal(alpha, e$alpha, tolerance = 1e-13)                       # exD.α_eq
  expect_equal(mulVec(e$C, alpha), e$fitted, tolerance = 1e-13)         # exD.fit_eq
  Kt <- e$C %*% spec_eigM(e$U, e$r^2) %*% t(e$C)
  expect_equal(Kt, e$Kt, tolerance = 1e-13)                             # exD.Kt_eq
  Gi <- solve(Kt + e$lambda * diag(5))
  expect_equal(spec_coef(Gi, e$y), e$coef, tolerance = 1e-12)           # exD.coef_eq
  expect_equal(mulVec(Kt, e$coef), e$fitted, tolerance = 1e-13)         # exD.krls_fit
  S <- Phi %*% B %*% t(Phi)
  expect_equal((e$y - e$fitted) / (1 - diag(S)), e$loo, tolerance = 1e-12)   # exD.loo_hat
  expect_equal(e$coef / diag(Gi), e$loo, tolerance = 1e-12)             # exD.loo_krls
  expect_equal(sum(e$kz * alpha), e$pz, tolerance = 1e-13)              # exD.pred_eq
})

# ---- RR/Krls/Block.lean: leaving a cluster of rows out ------------------------
spec_dropW <- function(w, S) replace(w, S, 0)               # RR.Krls.dropW
spec_blockResid <- function(Gi, y, cl) {                    # the solution of RR.Krls.IsLcoResid
  c <- spec_coef(Gi, y)
  e <- numeric(length(y))
  for (g in unique(cl)) {
    S <- which(cl == g)
    e[S] <- solve(Gi[S, S, drop = FALSE], c[S])
  }
  e
}
spec_lcoCoef <- function(Gi, y, S, e)                       # RR.Krls.lcoCoef
  spec_coef(Gi, y) - mulVec(Gi, replace(numeric(length(y)), S, e[S]))
spec_lcoLoss <- function(e) sum(e^2)                        # RR.Krls.lcoLoss
lco_engine <- function(Q, d, y, lam, cl) {                  # krls_lco_cpp() through its R wrappers
  lco <- roadrunner:::.krls_lco_prep(Q, match(cl, unique(cl)))
  roadrunner:::.krls_lco_resid(d, lco, mulVec(t(Q), y), lam)
}

test_that("the engine reproduces exE: clusters left out of exA's kernel matrix (Golden.lean)", {
  a <- golden()$exA; e <- golden()$exE
  # exE.resid, exE.lcoLoss_eq: the block systems, in the R copy and in the engine
  expect_equal(spec_blockResid(a$Gi, a$y, e$cluster), e$e, tolerance = 1e-13)
  expect_equal(lco_engine(a$Q, a$d, a$y, a$lambda, e$cluster), e$e, tolerance = 1e-13)
  lco <- roadrunner:::.krls_lco_prep(a$Q, e$cluster)
  expect_equal(roadrunner:::.krls_lco_loss(a$d, lco, mulVec(t(a$Q), a$y), a$lambda), e$Le,
               tolerance = 1e-13)
  expect_equal(spec_lcoLoss(e$e), e$Le, tolerance = 1e-14)
  expect_false(isTRUE(all.equal(e$Le, a$Le)))                           # exE.differs
  for (j in 1:4) {
    S <- which(e$cluster == e$cluster[j])
    # exE.refit_eq, exE.refit_stat, exE.refit_resid: the fit without the cluster of row j
    b <- spec_lcoCoef(a$Gi, a$y, S, e$e)
    expect_equal(b, e$b[j, ], tolerance = 1e-13)
    expect_equal(spec_stat(spec_dropW(rep(1, 4), S), a$K, a$y, a$lambda, b), rep(0, 4),
                 tolerance = 1e-13)
    expect_equal(a$y[j] - sum(a$K[j, ] * b), e$e[j], tolerance = 1e-13)
    # and that fit computed afresh from the other rows
    A <- setdiff(1:4, S)
    bA <- solve(a$K[A, A] + a$lambda * diag(length(A)), a$y[A])
    expect_equal(b[A], as.numeric(bA), tolerance = 1e-13)
  }
  # lcoLoss_eq_looLoss: one row per cluster gives the leave-one-out residuals
  expect_equal(lco_engine(a$Q, a$d, a$y, a$lambda, 1:4), a$loo, tolerance = 1e-13)
  expect_equal(spec_blockResid(a$Gi, a$y, 1:4), a$loo, tolerance = 1e-13)
})

test_that("krls() reproduces exF: clusters left out with weights (Golden.lean)", {
  e <- golden()$exC; g <- golden()$exF
  expect_identical(e$x[1, ], e$x[2, ])                                  # exF.same_rows
  f <- kfit(e$x, e$y, whichkernel = "linear", weights = e$weights, lambda = e$lambda,
            cluster = g$cluster)
  expect_equal(as.numeric(f$coeffs), e$coef, tolerance = 1e-12)         # the fit is exC's
  expect_equal(f$Looe, g$Looe, tolerance = 1e-12)                       # exF.lcoLoss_eq
  expect_equal(sum(e$w * g$r^2), g$Le, tolerance = 1e-14)
  # exF.refit_stat, exF.refit_resid: the weighted fit without each cluster
  Hi <- solve(diag(e$w) %*% e$K + e$lambda * diag(5))
  for (j in 1:5) {
    S <- which(g$cluster == g$cluster[j])
    w0 <- spec_dropW(e$w, S)
    b <- as.numeric(solve(diag(w0) %*% e$K + e$lambda * diag(5), w0 * e$ys))
    expect_equal(spec_stat(w0, e$K, e$ys, e$lambda, b), rep(0, 5), tolerance = 1e-13)
    expect_equal(e$ys[j] - sum(e$K[j, ] * b), g$r[j], tolerance = 1e-13)
    # exF.shortcut (lco_resid): sum over the cluster of Hi j k * w k * r k = c j
    expect_equal(sum(Hi[j, S] * e$w[S] * g$r[S]), e$coef[j], tolerance = 1e-13)
  }
  # lco_twist: the engine, on D K D and D y, returns sqrt(w) times these residuals
  lco <- roadrunner:::.krls_lco_prep(f$V, g$cluster)
  expect_equal(roadrunner:::.krls_lco_resid(f$dvals, lco, f$Vty, e$lambda), sqrt(e$w) * g$r,
               tolerance = 1e-10)
})

test_that("the R copies reproduce exG: clusters left out on the Nystrom route (Golden.lean)", {
  e <- golden()$exD; g <- golden()$exG
  Phi <- spec_nysPhi(e$C, e$U, e$r)
  B <- solve(crossprod(Phi) + e$lambda * diag(3))
  H <- Phi %*% B %*% t(Phi)
  Gi <- solve(e$Kt + e$lambda * diag(5))
  r <- e$y - mulVec(Phi, spec_ridgeCoef(B, Phi, e$y))
  for (cl in unique(g$cluster)) {
    S <- which(g$cluster == cl)
    # exG.hat: (1 - H)_SS e_S = (y - fit)_S; exG.resid (ridge_lco): the same e solves Gi_SS e_S = c_S
    expect_equal(as.numeric(solve(diag(length(S)) - H[S, S, drop = FALSE], r[S])), g$e[S],
                 tolerance = 1e-12)
  }
  expect_equal(spec_blockResid(Gi, e$y, g$cluster), g$e, tolerance = 1e-12)
  expect_equal(spec_lcoLoss(g$e), g$Le, tolerance = 1e-13)              # exG.lcoLoss_eq
})

# ==============================================================================
test_that("the default fit equals the definitions: scales, sigma, kernel, solve, LOO", {
  for (seed in 1:2) for (lam in list(NULL, 0.3)) {
    info <- paste(seed, is.null(lam))
    d <- rand_data(seed)
    n <- nrow(d$x); p <- ncol(d$x)
    f <- kfit(d$x, d$y, lambda = lam)
    s <- stdise(d$x, d$y)
    # the default width: sqrt(median squared distance of the standardised rows * p)
    d2 <- as.numeric(stats::dist(s$Xs))^2
    expect_equal(f$sigma, sqrt(stats::median(d2) * p), tolerance = 1e-13, info = info)
    ker <- spec_gaussKer(rep(f$sigma, p))
    K <- spec_kmat(ker, s$Xs)
    expect_equal(un(f$K), K, tolerance = 1e-13, info = info)
    # gaussKer_symm, gaussKer_self, gaussKer_pos, gaussKer_le_one, gaussKer_lt_one, sqdist_eq
    expect_identical(un(f$K), t(un(f$K)), info = info)
    expect_identical(unname(diag(f$K)), rep(1, n), info = info)
    expect_true(all(f$K > 0 & f$K <= 1), info = info)
    dd <- as.matrix(stats::dist(s$Xs))
    expect_identical(unname(f$K[1, 2]), 1, info = info)             # the two identical rows
    expect_true(all(un(f$K)[dd == 0] == 1) && all(un(f$K)[dd > 0] < 1), info = info)
    expect_equal(roadrunner:::krls_pairwise_sqdist_cpp(s$Xs, s$Xs),
                 outer(seq_len(n), seq_len(n), Vectorize(function(i, j)
                   spec_dot(s$Xs[i, ], s$Xs[i, ]) + spec_dot(s$Xs[j, ], s$Xs[j, ]) -
                     2 * spec_dot(s$Xs[i, ], s$Xs[j, ]))), tolerance = 1e-12, info = info)
    # coef, Stat, fit_eq
    lam1 <- f$lambda
    Gi <- solve(K + lam1 * diag(n))
    cf <- as.numeric(f$coeffs)
    expect_equal(cf, spec_coef(Gi, s$ys), tolerance = 1e-8, info = info)
    expect_lt(max(abs(spec_stat(rep(1, n), K, s$ys, lam1, cf))), 1e-10)
    expect_equal(as.numeric(f$fitted), s$my + s$sy * mulVec(K, cf), tolerance = 1e-12, info = info)
    expect_equal(as.numeric(f$fitted), s$my + s$sy * (s$ys - lam1 * cf), tolerance = 1e-9,
                 info = info)
    # looLoss, and Looe = looLoss * sd(y)
    expect_equal(f$Looe, s$sy * spec_looLoss(Gi, s$ys), tolerance = 1e-8, info = info)
    # eigen route: eig_inv, eig_coef, eig_ginv_diag, eig_looLoss, eig_effDf, eig_rss
    V <- f$V; dv <- f$dvals
    expect_equal(crossprod(V), diag(n), tolerance = 1e-12, info = info)
    expect_equal(spec_eigM(V, dv), K, tolerance = 1e-12, info = info)
    expect_equal(spec_eigM(V, 1 / (dv + lam1)), Gi, tolerance = 1e-7, info = info)
    expect_equal(spec_eigCoef(V, dv, lam1, s$ys), cf, tolerance = 1e-10, info = info)
    expect_equal(spec_eigGinvDiag(V, dv, lam1), diag(Gi), tolerance = 1e-8, info = info)
    expect_equal(roadrunner:::krls_loo_loss_cpp(dv, V, f$Vty, lam1),
                 spec_eigLooLoss(V, dv, lam1, s$ys), tolerance = 1e-10, info = info)
    expect_equal(f$Neffective, sum(diag(K %*% Gi)), tolerance = 1e-8, info = info)
    expect_equal(f$Neffective, spec_effDf(dv, lam1), tolerance = 1e-12, info = info)
    expect_equal(sum((s$ys - mulVec(K, cf))^2), sum((lam1 / (dv + lam1))^2 * f$Vty^2),
                 tolerance = 1e-8, info = info)
    expect_equal(roadrunner:::krls_gcv_loss_cpp(dv, f$Vty, sum(s$ys^2), n, lam1),
                 spec_gcvLoss(V, dv, lam1, s$ys), tolerance = 1e-8, info = info)
    # covariance matrices: eig_vcov_c, eig_vcov_fitted
    s2 <- sum((s$ys - mulVec(K, cf))^2) / n
    expect_equal(un(f$vcov.c), s$sy^2 * s2 * Gi %*% Gi, tolerance = 1e-7, info = info)
    expect_equal(un(f$vcov.fitted), K %*% un(f$vcov.c) %*% K, tolerance = 1e-8, info = info)
    # predictions (pred), standard errors and posterior variance (postVar)
    pr <- predict(f, d$newx, se.fit = TRUE)
    pv <- as.numeric(predict(f, d$newx, type = "variance"))
    for (i in seq_len(nrow(d$newx))) {
      expect_equal(pr$fit[i], spec_pred(ker, s$mu, s$s, s$my, s$sy, s$Xs, cf, d$newx[i, ]),
                   tolerance = 1e-12, info = info)
      xs <- spec_stdX(s$mu, s$s, d$newx[i, ])
      ks <- vapply(seq_len(n), function(j) ker(xs, s$Xs[j, ]), 1)
      expect_equal(pr$se.fit[i], sqrt(sum(ks * mulVec(un(f$vcov.c), ks))), tolerance = 1e-9,
                   info = info)
      expect_equal(pv[i], spec_postVar(Gi, ker(xs, xs), ks), tolerance = 1e-7, info = info)
      expect_gte(spec_postVar(Gi, 1, ks), 0)                         # postVar_nonneg
    }
    # predS_train: predictions at the training rows are the fitted values
    expect_equal(as.numeric(predict(f, d$x)$fit), as.numeric(f$fitted), tolerance = 1e-12,
                 info = info)
  }
})

test_that("the leave-one-out shortcut equals real refits (loo_resid, looCoef_stat)", {
  one_thread()
  d <- rand_data(3)
  n <- nrow(d$x)
  for (weighted in c(FALSE, TRUE)) {
    f <- kfit(d$x, d$y, lambda = 0.2, weights = if (weighted) d$w)
    s <- stdise(d$x, d$y, if (weighted) d$w)
    K <- un(f$K)
    w <- if (weighted) f$weights else rep(1, n)
    cf <- as.numeric(f$coeffs)
    Hi <- solve(diag(w) %*% K + f$lambda * diag(n))
    r <- numeric(n)
    for (i in seq_len(n)) {
      # the fit on the other rows, by the engine itself (the D K D route)
      sq <- sqrt(w[-i])
      eo <- roadrunner:::krls_eig_cpp(K[-i, -i] * tcrossprod(sq))
      cs <- as.numeric(roadrunner:::krls_solve_cpp(
        as.numeric(eo$values), eo$vectors, mulVec(t(eo$vectors), sq * s$ys[-i]), f$lambda)$coeffs)
      b <- numeric(n); b[-i] <- sq * cs
      expect_lt(max(abs(spec_stat(replace(w, i, 0), K, s$ys, f$lambda, b))), 1e-10)
      r[i] <- s$ys[i] - sum(K[i, ] * b)
      expect_equal(w[i] * r[i] * Hi[i, i], cf[i], tolerance = 1e-8)        # loo_resid
      if (!weighted) {
        expect_equal(spec_looCoef(Hi, s$ys, i), b, tolerance = 1e-7)       # looCoef_stat
        S <- K %*% Hi                                                      # loo_hat
        expect_equal((s$ys[i] - mulVec(S, s$ys)[i]) / (1 - S[i, i]), r[i], tolerance = 1e-8)
      }
    }
    # what the code reports: sd(y) * sum of weighted squared leave-one-out
    # residuals, with the weights rescaled to mean one and sd(y) the (weighted)
    # standard deviation y was standardised with
    expect_equal(f$Looe, s$sy * sum(w * r^2), tolerance = 1e-8)
    expect_true(all(diag(Hi) > 0))                                         # ginv_diag_pos
  }
})

test_that("the coefficients minimise the objective (obj_gap, isMin_of_stat, obj_near)", {
  d <- rand_data(4)
  n <- nrow(d$x)
  for (weighted in c(FALSE, TRUE)) for (kern in c("gaussian", "linear")) {
    info <- paste(weighted, kern)
    f <- kfit(d$x, d$y, lambda = 0.25, whichkernel = kern, weights = if (weighted) d$w)
    s <- stdise(d$x, d$y, if (weighted) d$w)
    K <- un(f$K)
    w <- if (weighted) f$weights else rep(1, n)
    cf <- as.numeric(f$coeffs)
    # Stat, also for the D K D route (stat_twist)
    expect_lt(max(abs(spec_stat(w, K, s$ys, f$lambda, cf))), 1e-10)
    o <- spec_obj(w, K, s$ys, f$lambda, cf)
    set.seed(5)
    for (k in 1:10) {
      dd <- stats::rnorm(n, sd = 10^(-k %% 4))
      cv <- spec_curv(w, K, f$lambda, dd)
      expect_gte(cv, 0)
      expect_equal(spec_obj(w, K, s$ys, f$lambda, cf + dd), o + cv, tolerance = 1e-9,
                   info = info)                                       # obj_gap
    }
    if (!weighted) {
      Gi <- solve(K + f$lambda * diag(n))
      e <- stats::rnorm(n, sd = 1e-3)
      gap <- spec_obj(w, K, s$ys, f$lambda, spec_coef(Gi, s$ys + e)) - o
      expect_equal(gap, sum(e * mulVec(K, mulVec(Gi, e))), tolerance = 1e-6, info = info)
      expect_lte(gap, sum(e * e) * (1 + 1e-9))                        # curv_gi_le
    }
  }
  # fit_unique: the linear kernel matrix is singular; adding a null vector of K
  # to the coefficients changes neither the objective nor the fitted values
  f <- kfit(d$x, d$y, lambda = 0.25, whichkernel = "linear")
  s <- stdise(d$x, d$y)
  K <- un(f$K)
  z <- qr.resid(qr(s$Xs), stats::rnorm(n))
  expect_lt(max(abs(K %*% z)), 1e-10)
  expect_equal(spec_obj(rep(1, n), K, s$ys, 0.25, as.numeric(f$coeffs) + z),
               spec_obj(rep(1, n), K, s$ys, 0.25, as.numeric(f$coeffs)), tolerance = 1e-12)
})

test_that("every kernel: matrix, predictions and marginal effects equal the definitions", {
  d <- rand_data(6, n = 20L)
  n <- nrow(d$x); p <- ncol(d$x)
  s <- stdise(d$x, d$y)
  cases <- list(list("gaussian", sigma = NULL), list("gaussian", sigma = c(1.5, 4, 0.7)),
                list("linear"), list("poly1"), list("poly2", poly_c = 0.5), list("poly3"),
                list("poly4", poly_c = 2))
  for (cs in cases) {
    kern <- cs[[1]]
    info <- paste(kern, length(cs$sigma))
    args <- c(list(d$x, d$y, whichkernel = kern, lambda = 0.4), cs[-1])
    f <- do.call(kfit, args)
    ker <- kernels[[kern]](f)
    K <- spec_kmat(ker, s$Xs)
    expect_equal(un(f$K), K, tolerance = 1e-12, info = info)
    expect_gte(min(eigen(K, symmetric = TRUE, only.values = TRUE)$values), -1e-8 * max(K))
    cf <- as.numeric(f$coeffs)
    expect_equal(cf, mulVec(solve(K + 0.4 * diag(n)), s$ys), tolerance = 1e-7, info = info)
    pr <- as.numeric(predict(f, d$newx)$fit)
    for (i in seq_len(nrow(d$newx)))
      expect_equal(pr[i], spec_pred(ker, s$mu, s$s, s$my, s$sy, s$Xs, cf, d$newx[i, ]),
                   tolerance = 1e-11, info = info)
    # marginal effects on the original scale: sd(y) / sd(x k) times the gradient
    grad <- switch(kern,
      gaussian = function(i, k) spec_gaussGrad(f$sigma_vec, s$Xs, cf, s$Xs[i, ], k),
      linear = function(i, k) sum(s$Xs[, k] * cf),                    # lin_slope
      function(i, k) spec_polyGrad(f$poly_c, f$kernel_type - 1L, s$Xs, cf, s$Xs[i, ], k))
    G <- outer(seq_len(n), seq_len(p), Vectorize(function(i, k) s$sy / s$s[[k]] * grad(i, k)))
    expect_equal(un(f$derivatives), G, tolerance = 1e-9, info = info)
    expect_equal(as.numeric(f$avgderivatives), colMeans(G), tolerance = 1e-9, info = info)
    # gauss_hasDerivAt, poly_hasDerivAt, hasDerivAt_unstd: the reported effect
    # is the slope of predict() in that coordinate
    h <- 1e-5
    for (k in seq_len(p)) {
      up <- dn <- d$x[3:4, , drop = FALSE]
      up[, k] <- up[, k] + h; dn[, k] <- dn[, k] - h
      num <- (as.numeric(predict(f, up)$fit) - as.numeric(predict(f, dn)$fit)) / (2 * h)
      expect_equal(unname(f$derivatives[3:4, k]), num, tolerance = 1e-6, info = info)
    }
    if (kern == "gaussian") {
      # derivMat_code (the engine's form), gaussGrad_train, avgDeriv_linear, varAvgDeriv_eq
      expect_equal(un(roadrunner:::krls_deriv_cpp(s$Xs, K, cf, f$sigma_vec)),
                   spec_derivMat(f$sigma_vec, s$Xs, K, cf), tolerance = 1e-11, info = info)
      sc <- s$sy / s$s
      Vc_s <- un(f$vcov.c) / s$sy^2
      expect_equal(as.numeric(f$var.avgderivatives),
                   unname(sc^2) * spec_varAvgDeriv(f$sigma_vec, s$Xs, K, Vc_s),
                   tolerance = 1e-8, info = info)
      for (k in seq_len(p)) {
        a <- 2 / (f$sigma_vec[[k]] * n) * spec_derivU(s$Xs, K, k)
        expect_equal(spec_avgDeriv(f$sigma_vec, s$Xs, K, cf)[k], sum(a * cf), tolerance = 1e-10)
        expect_equal(spec_varAvgDeriv(f$sigma_vec, s$Xs, K, Vc_s)[k],
                     sum(a * mulVec(Vc_s, a)), tolerance = 1e-10)
      }
    }
  }
})

test_that("a two-valued column reports first differences (not specified in Lean)", {
  d <- rand_data(7, n = 20L)
  d$x[, 2] <- rep(c(0, 1), 10)
  f <- kfit(d$x, d$y, lambda = 0.4)
  x1 <- x0 <- d$x
  x1[, 2] <- 1; x0[, 2] <- 0
  fd <- as.numeric(predict(f, x1)$fit) - as.numeric(predict(f, x0)$fit)
  expect_true(f$binaryindicator[1, 2])
  expect_equal(unname(f$derivatives[, 2]), fd, tolerance = 1e-9)
  expect_equal(unname(f$avgderivatives[1, 2]), mean(fd), tolerance = 1e-9)
})

test_that("linear-kernel krls() is ridge regression on the standardised data (ridge_dual)", {
  d <- rand_data(8)
  n <- nrow(d$x); p <- ncol(d$x)
  f <- kfit(d$x, d$y, whichkernel = "linear", lambda = 0.7)
  s <- stdise(d$x, d$y)
  B <- solve(crossprod(s$Xs) + 0.7 * diag(p))
  beta <- spec_ridgeCoef(B, s$Xs, s$ys)
  cf <- as.numeric(f$coeffs)
  expect_equal(mulVec(t(s$Xs), cf), beta, tolerance = 1e-9)                 # ridge_dual
  expect_equal(as.numeric(f$fitted), s$my + s$sy * mulVec(s$Xs, beta), tolerance = 1e-9)
  Gi <- solve(un(f$K) + 0.7 * diag(n))
  expect_equal(s$Xs %*% B %*% t(s$Xs), un(f$K) %*% Gi, tolerance = 1e-8)    # ridge_hat
  expect_equal(unname(f$derivatives[1, ]), unname(s$sy / s$s * beta), tolerance = 1e-9)
})

# ==============================================================================
test_that("the Nystrom route is kernel ridge on C W^-1 C' (Nystrom.lean)", {
  d <- rand_data(9, n = 40L)
  n <- nrow(d$x); p <- ncol(d$x)
  s <- stdise(d$x, d$y)
  # with the penalty searched (leave-one-out) and with a supplied one, which is
  # used as given; the landmarks are fixed rows in both
  lm_rows <- c(2L, 7L, 11L, 16L, 23L, 29L, 34L, 38L)
  for (lam0 in list(NULL, 0.37)) {
    f <- kfit(d$x, d$y, approx = "nystrom", landmarks = lm_rows, sigma = 4, lambda = lam0)
    if (!is.null(lam0)) expect_identical(f$lambda, lam0)
    expect_identical(f$landmark_indices, lm_rows)
    Z <- f$landmarks
    m <- nrow(Z)
    expect_equal(un(Z), s$Xs[f$landmark_indices, ], tolerance = 1e-14)
    kg <- function(a, b) exp(-spec_sqdist(a, b) / f$sigma)                    # gaussKer_const
    C <- outer(seq_len(n), seq_len(m), Vectorize(function(i, j) kg(s$Xs[i, ], Z[j, ])))
    W <- spec_kmat(kg, Z)
    U <- f$W_eigen$vectors
    D <- as.numeric(f$W_eigen$values)
    expect_equal(spec_eigM(U, D), W, tolerance = 1e-10)
    Dreg <- pmax(D, f$nystrom_eps * max(D))
    r <- as.numeric(f$Dinvsqrt)
    expect_equal(r, 1 / sqrt(Dreg), tolerance = 1e-12)
    Phi <- spec_nysPhi(C, U, r)
    lam <- f$lambda
    B <- solve(crossprod(Phi) + lam * diag(m))
    beta <- spec_ridgeCoef(B, Phi, s$ys)
    alpha <- spec_nysAlpha(U, r, beta)
    expect_equal(as.numeric(f$coeffs), alpha, tolerance = 1e-7)
    expect_equal(as.numeric(f$fitted), s$my + s$sy * mulVec(C, alpha), tolerance = 1e-9)  # nys_fit
    # nys_kernel, nys_winv, ridge_fit_dual, nys_alpha_dual
    Winv <- spec_eigM(U, r^2)
    expect_equal(spec_eigM(U, Dreg) %*% Winv, diag(m), tolerance = 1e-8)
    Kt <- C %*% Winv %*% t(C)
    expect_equal(tcrossprod(Phi), Kt, tolerance = 1e-9)
    Gi <- solve(Kt + lam * diag(n))
    ck <- spec_coef(Gi, s$ys)
    expect_equal(as.numeric(f$fitted), s$my + s$sy * mulVec(Kt, ck), tolerance = 1e-8)
    expect_equal(as.numeric(f$coeffs), mulVec(Winv, mulVec(t(C), ck)), tolerance = 1e-6)
    # ridge_loo: the hat-matrix form of the leave-one-out residuals
    S <- Phi %*% B %*% t(Phi)
    expect_equal((s$ys - mulVec(S, s$ys)) / (1 - diag(S)), ck / diag(Gi), tolerance = 1e-8)
    # nys_pred: predictions at new rows
    pr <- as.numeric(predict(f, d$newx)$fit)
    for (i in seq_len(nrow(d$newx))) {
      xs <- spec_stdX(s$mu, s$s, d$newx[i, ])
      kz <- vapply(seq_len(m), function(j) kg(xs, Z[j, ]), 1)
      expect_equal(pr[i], s$my + s$sy * sum(kz * alpha), tolerance = 1e-9)
      expect_equal(pr[i], s$my + s$sy * sum(mulVec(C %*% Winv, kz) * ck), tolerance = 1e-7)
    }
    # specified, not proved: effective degrees of freedom and the covariance of alpha
    expect_equal(f$Neffective, sum(diag(S)), tolerance = 1e-8)
    s2 <- sum((s$ys - mulVec(C, alpha))^2) / n
    A <- U %*% diag(r)
    expect_equal(un(f$vcov_alpha), s2 * A %*% B %*% crossprod(Phi) %*% B %*% t(A), tolerance = 1e-6)
    # the leave-one-out loss of the code's search is looLoss of that kernel ridge problem
    expect_equal(sum(((s$ys - mulVec(S, s$ys)) / (1 - diag(S)))^2), spec_looLoss(Gi, s$ys),
                 tolerance = 1e-8)
  }
})

test_that("approx = 'nystrom' uses lambda, L, U, tol and refuses what it cannot do", {
  d <- rand_data(9, n = 40L)
  nys <- function(...) kfit(d$x, d$y, approx = "nystrom", nystrom_m = 8, landmark_seed = 3,
                            sigma = 4, ...)
  f0 <- nys()
  # a supplied penalty is used as given; the fit differs from the searched one
  f <- nys(lambda = 0.5)
  expect_identical(f$lambda, 0.5)
  expect_false(isTRUE(all.equal(as.numeric(f$fitted), as.numeric(f0$fitted))))
  expect_error(nys(lambda = -1))
  # L and U bound the search, tol stops it
  g <- nys(L = 0.1, U = 5)
  expect_true(g$lambda >= 0.1 && g$lambda <= 5)
  g2 <- nys(L = 2, U = 5)
  expect_true(g2$lambda >= 2 && g2$lambda <= 5)
  expect_false(isTRUE(all.equal(g2$lambda, f0$lambda)))
  expect_false(identical(nys(tol = 1e-1)$lambda, f0$lambda))
  expect_equal(nys(tol = 1e-12)$lambda, f0$lambda, tolerance = 1e-3)
  expect_error(nys(L = 5, U = 1), "bounds")
  # the search minimises the leave-one-out loss of the Nystrom ridge problem
  # within its bounds (compared on a grid)
  s <- stdise(d$x, d$y)
  loo <- function(fit, lam) {
    Phi <- spec_nysPhi(exp(-outer(seq_len(nrow(d$x)), seq_len(8), Vectorize(function(i, j)
      spec_sqdist(s$Xs[i, ], fit$landmarks[j, ]))) / fit$sigma), fit$W_eigen$vectors,
      as.numeric(fit$Dinvsqrt))
    S <- Phi %*% solve(crossprod(Phi) + lam * diag(8), t(Phi))
    sum(((s$ys - mulVec(S, s$ys)) / (1 - diag(S)))^2)
  }
  grid <- seq(0.1, 5, length.out = 200)
  expect_lte(loo(g, g$lambda), min(vapply(grid, function(l) loo(g, l), 1)) + 1e-5)
  # not available on this route: an error, never silently ignored
  expect_error(nys(lambda.method = "cv", nfold = 3), "not available with approx = 'nystrom'")
  expect_error(nys(eigtrunc = 0.5), "not available with approx = 'nystrom'")
  expect_error(nys(lambda.method = "gcv"), "nystrom")
  expect_error(nys(lambda.method = "mll"), "nystrom")
  expect_error(nys(weights = d$w), "weights")
  # the default call is unchanged by passing the defaults explicitly
  expect_identical(nys(lambda = NULL, L = NULL, U = NULL, tol = NULL)$coeffs, f0$coeffs)
})

# ==============================================================================
test_that("weights enter the standardisation; repeated rows are weights (Weights.lean)", {
  one_thread()
  d <- rand_data(12)
  n <- nrow(d$x); p <- ncol(d$x)
  f <- kfit(d$x, d$y, weights = d$w, lambda = 0.3, sigma = 2.5)
  # wnorm, wmean, wvar and the forms the code evaluates (wmean_code, wvar_code)
  w <- spec_wnorm(d$w)
  expect_equal(f$weights, w, tolerance = 1e-14)
  s <- stdise(d$x, d$y, d$w)
  expect_equal(unname(f$std$X_means), unname(s$mu), tolerance = 1e-13)
  expect_equal(unname(f$std$X_sds), unname(s$s), tolerance = 1e-13)
  expect_equal(c(f$std$y_mean, f$std$y_sd), c(s$my, s$sy), tolerance = 1e-13)
  expect_equal(sum(w * d$y) / n, spec_wmean(d$w, d$y), tolerance = 1e-14)
  expect_equal(sum(w * (d$y - s$my)^2) / (n - 1), spec_wvar(d$w, d$y), tolerance = 1e-14)
  # they are not the unweighted ones
  expect_gt(max(abs(s$mu - colMeans(d$x))), 1e-3)
  # the fit: kernel matrix of the weighted-standardised rows, Stat with wnorm (Fit)
  ker <- spec_gaussKer(rep(2.5, p))
  K <- spec_kmat(ker, s$Xs)
  expect_equal(un(f$K), K, tolerance = 1e-13)
  cf <- as.numeric(f$coeffs)
  expect_lt(max(abs(spec_stat(w, K, s$ys, 0.3, cf))), 1e-10)
  expect_equal(as.numeric(f$fitted), s$my + s$sy * mulVec(K, cf), tolerance = 1e-12)
  pr <- predict(f, d$newx, se.fit = TRUE)
  for (i in seq_len(nrow(d$newx))) {
    expect_equal(pr$fit[i], spec_pred(ker, s$mu, s$s, s$my, s$sy, s$Xs, cf, d$newx[i, ]),
                 tolerance = 1e-12)
    ks <- vapply(seq_len(n), function(j) ker(spec_stdX(s$mu, s$s, d$newx[i, ]), s$Xs[j, ]), 1)
    expect_equal(pr$se.fit[i], sqrt(sum(ks * mulVec(un(f$vcov.c), ks))), tolerance = 1e-9)
  }
  expect_equal(as.numeric(predict(f, d$x)$fit), as.numeric(f$fitted), tolerance = 1e-12)
  # marginal effects are slopes of predict() (hasDerivAt_unstd with the weighted scales)
  h <- 1e-5
  for (k in seq_len(p)) {
    xp <- xm <- d$x; xp[, k] <- xp[, k] + h; xm[, k] <- xm[, k] - h
    expect_equal(un(f$derivatives)[, k],
                 as.numeric(predict(f, xp)$fit - predict(f, xm)$fit) / (2 * h), tolerance = 1e-6)
  }
  # the default width is that of the weighted-standardised rows
  fd <- kfit(d$x, d$y, weights = d$w)
  expect_equal(fd$sigma, sqrt(stats::median(as.numeric(stats::dist(s$Xs))^2) * p),
               tolerance = 1e-13)
  # wmean_smul, wvar_smul, wnorm_smul: the scale of the weights does not matter
  f7 <- kfit(d$x, d$y, weights = 7 * d$w, lambda = 0.3, sigma = 2.5)
  expect_equal(f7$std, f$std, tolerance = 1e-13)
  expect_equal(as.numeric(f7$coeffs), cf, tolerance = 1e-10)
  expect_equal(f7$Looe, f$Looe, tolerance = 1e-10)
  # wmean_one, wvar_one: equal weights are no weights, bit for bit
  f1 <- kfit(d$x, d$y, lambda = 0.3, sigma = 2.5)
  for (cw in c(1, 2, 0.1)) {
    fe <- kfit(d$x, d$y, weights = rep(cw, n), lambda = 0.3, sigma = 2.5)
    expect_null(fe$std)
    expect_identical(fe$K, f1$K)
    expect_equal(as.numeric(fe$coeffs), as.numeric(f1$coeffs), tolerance = 1e-12)
    expect_equal(as.numeric(predict(fe, d$newx)$fit), as.numeric(predict(f1, d$newx)$fit),
                 tolerance = 1e-12)
  }
  expect_identical(kfit(d$x, d$y, weights = rep(1, n), lambda = 0.3, sigma = 2.5)$coeffs,
                   kfit(d$x, d$y, weights = rep(4, n), lambda = 0.3, sigma = 2.5)$coeffs)

  # wmean_fiber, wss_fiber, wvar_fiber: row i repeated cnt[i] times
  cnt <- c(3, 1, 2, rep(1, n - 6), 4, 1, 2)
  g <- rep(seq_len(n), cnt)
  N <- length(g)
  expect_equal(spec_fiberSum(g, rep(1, N)), cnt)
  kap <- N * (n - 1) / (n * (N - 1))
  for (k in seq_len(p)) {
    expect_equal(mean(d$x[g, k]), spec_wmean(cnt, d$x[, k]), tolerance = 1e-13)
    expect_equal(stats::var(d$x[g, k]), spec_wvar(cnt, d$x[, k]) * kap, tolerance = 1e-13)
  }
  # fit_fiber: the fit on the repeated rows is the fit on the distinct rows
  # with the numbers of copies as weights, when lambda is multiplied by
  # n / (N t) and the kernel absorbs r^2 = kap (gaussKer_rescale: sigma * kap,
  # t = 1; linKer_rescale, polyKer_rescale: t = 1 / kap^deg, poly_c * kap)
  r <- sqrt(kap)
  cases <- list(
    list(kern = "gaussian", deg = 0, rep = list(sigma = 2.5), w = list(sigma = 2.5 * kap)),
    list(kern = "linear", deg = 1, rep = list(), w = list()),
    list(kern = "poly2", deg = 2, rep = list(poly_c = 1.3), w = list(poly_c = 1.3 * kap)))
  for (cs in cases) {
    t <- 1 / kap^cs$deg
    lamr <- 0.4
    fr <- do.call(kfit, c(list(d$x[g, ], d$y[g], lambda = lamr, whichkernel = cs$kern), cs$rep))
    fw <- do.call(kfit, c(list(d$x, d$y, weights = cnt, lambda = lamr * n / (N * t),
                               whichkernel = cs$kern), cs$w))
    sr <- stdise(d$x[g, ], d$y[g])
    expect_equal(unname(fw$std$X_means), unname(sr$mu), tolerance = 1e-12, info = cs$kern)
    expect_equal(unname(fw$std$X_sds), unname(sr$s) / r, tolerance = 1e-12, info = cs$kern)
    expect_equal(c(fw$std$y_mean, fw$std$y_sd), c(sr$my, sr$sy / r), tolerance = 1e-12)
    expect_equal(as.numeric(fw$coeffs), t * r * spec_fiberSum(g, as.numeric(fr$coeffs)),
                 tolerance = 1e-8, info = cs$kern)
    expect_equal(as.numeric(predict(fw, d$newx)$fit), as.numeric(predict(fr, d$newx)$fit),
                 tolerance = 1e-9, info = cs$kern)
    expect_equal(as.numeric(fw$fitted), as.numeric(fr$fitted)[!duplicated(g)],
                 tolerance = 1e-9, info = cs$kern)
    expect_equal(un(fw$derivatives), un(fr$derivatives)[!duplicated(g), ], tolerance = 1e-7,
                 info = cs$kern)
  }
  # without the weights in the standardisation this did not hold: the fit with
  # weights standardised by mean() and sd() predicts differently
  su <- stdise(d$x, d$y)
  Ku <- spec_kmat(spec_gaussKer(rep(2.5 * kap, p)), su$Xs)
  wn <- spec_wnorm(cnt)
  cu <- solve(diag(wn) %*% Ku + 0.4 * n / N * diag(n), wn * su$ys)
  fr <- kfit(d$x[g, ], d$y[g], lambda = 0.4, sigma = 2.5)
  expect_gt(max(abs(su$my + su$sy * mulVec(Ku, cu) - as.numeric(fr$fitted)[!duplicated(g)])),
            1e-3)
})

# ==============================================================================
test_that("invariances: row order, y and column shifts and scales, repeated rows", {
  d <- rand_data(10)
  n <- nrow(d$x); p <- ncol(d$x)
  for (kern in c("gaussian", "poly2")) {
    f <- kfit(d$x, d$y, lambda = 0.3, whichkernel = kern)
    # obj_rowEquiv: reordering the rows reorders coefficients and fitted values
    set.seed(11)
    o <- sample(n)
    fo <- kfit(d$x[o, ], d$y[o], lambda = 0.3, whichkernel = kern)
    expect_equal(as.numeric(fo$coeffs), as.numeric(f$coeffs)[o], tolerance = 1e-9, info = kern)
    expect_equal(as.numeric(fo$fitted), as.numeric(f$fitted)[o], tolerance = 1e-10, info = kern)
    expect_equal(fo$Looe, f$Looe, tolerance = 1e-9, info = kern)
    expect_equal(as.numeric(predict(fo, d$newx)$fit), as.numeric(predict(f, d$newx)$fit),
                 tolerance = 1e-10, info = kern)
    # pred_y_affine: y -> a y + b, also with a < 0
    for (a in c(2.5, -0.4)) {
      fa <- kfit(d$x, a * d$y + 7, lambda = 0.3, whichkernel = kern)
      expect_equal(as.numeric(fa$coeffs), sign(a) * as.numeric(f$coeffs), tolerance = 1e-9)
      expect_equal(as.numeric(fa$fitted), a * as.numeric(f$fitted) + 7, tolerance = 1e-10)
      expect_equal(as.numeric(predict(fa, d$newx)$fit), a * as.numeric(predict(f, d$newx)$fit) + 7,
                   tolerance = 1e-10)
      expect_equal(un(fa$derivatives), a * un(f$derivatives), tolerance = 1e-9)
      expect_equal(fa$Looe, abs(a) * f$Looe, tolerance = 1e-9)
    }
    # stdX_affine, sqdist_colAffine, dot_colAffine: x_k -> a_k x_k + b_k
    a <- c(3, -0.5, 10); b <- c(1, 2, -3)
    tr <- function(x) sweep(sweep(x, 2L, a, "*"), 2L, b, "+")
    fx <- kfit(tr(d$x), d$y, lambda = 0.3, whichkernel = kern)
    expect_equal(un(fx$K), un(f$K), tolerance = 1e-10, info = kern)
    expect_equal(as.numeric(fx$fitted), as.numeric(f$fitted), tolerance = 1e-9, info = kern)
    expect_equal(as.numeric(predict(fx, tr(d$newx))$fit), as.numeric(predict(f, d$newx)$fit),
                 tolerance = 1e-9, info = kern)
    expect_equal(un(fx$derivatives), sweep(un(f$derivatives), 2L, a, "/"), tolerance = 1e-8,
                 info = kern)
  }
  # the defaults (width and leave-one-out choice of lambda) are also unchanged
  f0 <- kfit(d$x, d$y)
  fa <- kfit(d$x, 2.5 * d$y + 7)
  expect_equal(fa$sigma, f0$sigma, tolerance = 1e-13)
  expect_equal(fa$lambda, f0$lambda, tolerance = 1e-4)
  expect_equal(as.numeric(fa$fitted), 2.5 * as.numeric(f0$fitted) + 7, tolerance = 1e-5)
  # obj_fiber, predS_fiber: with repeated rows (same x, same y) the summed
  # coefficients of the copies solve the problem on the distinct rows with the
  # numbers of copies as weights
  g <- c(1, 1, 2, 3, 3, 3, 4:12)
  x <- d$x[c(1, 3:13), ][g, ]; y <- d$y[c(1, 3:13)][g]
  f <- kfit(x, y, lambda = 0.3)
  s <- stdise(x, y)
  first <- !duplicated(g)
  cnt <- as.numeric(table(g))
  Csum <- as.numeric(tapply(as.numeric(f$coeffs), g, sum))
  Kd <- un(f$K)[first, first]
  expect_lt(max(abs(spec_stat(cnt, Kd, s$ys[first], 0.3, Csum))), 1e-10)
  expect_equal(spec_obj(rep(1, length(g)), un(f$K), s$ys, 0.3, as.numeric(f$coeffs)),
               spec_obj(cnt, Kd, s$ys[first], 0.3, Csum), tolerance = 1e-10)
  expect_equal(as.numeric(f$fitted)[first], s$my + s$sy * mulVec(Kd, Csum), tolerance = 1e-10)
})
