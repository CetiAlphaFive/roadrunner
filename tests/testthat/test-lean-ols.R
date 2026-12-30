# ols() against its formal specification in dev/lean/core/RR/Ols.
#
# What Lean proves is listed in dev/lean/core/README-ols.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Ols/Golden.lean, whose coefficients, fitted
#     values, leverages and covariance matrices are proved exactly, must be
#     reproduced;
#  2. line-by-line R copies of the Lean definitions must agree with the C++
#     engine on random data (ties, weights, both solver routes);
#  3. the proved consequences (normal equations, the bound of `wrss_gap`, the
#     invariances, the leverage and leave-one-out identities) are evaluated
#     numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-ols-golden.R")))

# ---- the definitions of RR/Ols/Basic.lean and RR/Ols/Leverage.lean ----------
# X is the full design (intercept column included), as in the Lean.
spec_fit <- function(X, beta)                      # RR.Ols.fit
  vapply(seq_len(nrow(X)), function(i) sum(X[i, ] * beta), 1)
spec_resid <- function(X, y, beta) y - spec_fit(X, beta)             # RR.Ols.resid
spec_wrss <- function(w, X, y, beta) sum(w * spec_resid(X, y, beta)^2)  # RR.Ols.wrss
spec_gram <- function(w, X) {                      # RR.Ols.gram
  p <- ncol(X)
  G <- matrix(0, p, p)
  for (j in seq_len(p)) for (k in seq_len(p)) G[j, k] <- sum(w * X[, j] * X[, k])
  G
}
spec_xty <- function(w, X, y)                      # RR.Ols.xty
  vapply(seq_len(ncol(X)), function(j) sum(w * X[, j] * y), 1)
spec_score <- function(w, X, y, beta) {            # RR.Ols.score
  r <- spec_resid(X, y, beta)
  vapply(seq_len(ncol(X)), function(j) sum(w * X[, j] * r), 1)
}
spec_coef <- function(A, w, X, y) as.numeric(A %*% spec_xty(w, X, y))  # RR.Ols.olsCoef
spec_sigma2 <- function(w, X, y, beta)             # RR.Ols.sigma2
  spec_wrss(w, X, y, beta) / (nrow(X) - ncol(X))
spec_hat <- function(A, w, X)                      # RR.Ols.hat
  vapply(seq_len(nrow(X)), function(i) w[i] * sum(X[i, ] * as.numeric(A %*% X[i, ])), 1)
spec_sandwich <- function(A, v, X) A %*% spec_gram(v, X) %*% A       # RR.Ols.sandwich
spec_hc_factor <- function(n, p, h, type)          # RR.Ols.hcFactor
  switch(type, HC0 = rep(1, length(h)), HC1 = rep(n / (n - p), length(h)),
         HC2 = 1 / (1 - h), HC3 = 1 / (1 - h)^2)
spec_vcov_hc <- function(type, A, w, X, y, beta) {  # RR.Ols.vcovHC
  h <- spec_hat(A, w, X)
  spec_sandwich(A, (w * spec_resid(X, y, beta))^2 * spec_hc_factor(nrow(X), ncol(X), h, type), X)
}
# the right-hand side of RR.Ols.wrss_gap: s' A s with s the score at beta
spec_gap <- function(A, w, X, y, beta) {
  s <- spec_score(w, X, y, beta)
  sum(s * as.numeric(A %*% s))
}

hc_types <- c("HC0", "HC1", "HC2", "HC3")
wts <- function(fit) if (is.null(fit$weights)) rep(1, fit$n) else fit$weights
un <- function(x) { dimnames(x) <- NULL; x }

# random designs: "plain" goes down the normal-equations route of ols_fit_cpp,
# "collinear" is ill-conditioned enough to be sent to the QR route; both have
# tied predictor values and repeated rows
rand_data <- function(seed, n = 40L, p = 3L, kind = "plain") {
  set.seed(seed)
  x <- matrix(round(stats::rnorm(n * p), 1), n, p)
  x[2, ] <- x[1, ]
  x[5, ] <- x[1, ]
  if (kind == "collinear") x[, p] <- x[, 1] + 1e-4 * stats::rnorm(n)
  list(x = x, y = round(drop(x %*% seq_len(p)) + stats::rnorm(n), 2),
       w = sample(c(0.5, 1, 1, 2, 3.25), n, replace = TRUE))
}

test_that("ols() reproduces the examples proved in Lean", {
  g <- golden()
  for (nm in c("exA", "exB", "exC", "exD")) {
    e <- g[[nm]]
    f <- ols(e$x, e$y, weights = e$w, intercept = e$intercept, nthreads = 1)
    expect_equal(unname(f$coefficients), e$coef, tolerance = 1e-12, info = nm)
    expect_equal(f$fitted.values, e$fitted, tolerance = 1e-12, info = nm)
    expect_equal(f$residuals, e$resid, tolerance = 1e-10, info = nm)
    expect_equal(f$rss, e$rss, tolerance = 1e-12, info = nm)
    expect_equal(f$sigma2, e$sigma2, tolerance = 1e-12, info = nm)
    expect_equal(f$df.residual, length(e$y) - length(e$coef), info = nm)
    expect_equal(f$hatvalues, e$hat, tolerance = 1e-12, info = nm)
    expect_equal(un(f$XtXinv), e$XtXinv, tolerance = 1e-12, info = nm)
    expect_equal(un(f$vcov), e$vcov, tolerance = 1e-12, info = nm)
    for (t in hc_types)
      expect_equal(un(roadrunner:::.ols_vcov(f, t)), e[[t]], tolerance = 1e-11,
                   info = paste(nm, t))
    expect_equal(as.numeric(predict(f, e$newx)), e$pred, tolerance = 1e-12, info = nm)
  }
})

test_that("singular.ok = TRUE returns the minimiser proved in Lean (exD.isOLS_full)", {
  g <- golden()
  e <- g$exD
  full <- g$exD_full
  f <- ols(full$x, e$y, weights = e$w, singular.ok = TRUE, nthreads = 1)
  expect_identical(unname(f$aliased), full$aliased)
  expect_equal(unname(f$coefficients[!f$aliased]), e$coef, tolerance = 1e-12)
  expect_true(is.na(f$coefficients[f$aliased]))
  expect_equal(f$fitted.values, e$fitted, tolerance = 1e-12)
  expect_equal(f$rss, e$rss, tolerance = 1e-12)
  expect_equal(f$hatvalues, e$hat, tolerance = 1e-12)
  expect_equal(as.numeric(predict(f, full$newx)), e$pred, tolerance = 1e-12)
  # the default refuses the design
  expect_error(ols(full$x, e$y, weights = e$w), "rank-deficient")
  # exD.isOLS_alt / fit_eq_of_isOLS: another minimiser, same fitted values, and
  # no coefficient vector does better
  X <- cbind(1, full$x)
  b0 <- ifelse(f$aliased, 0, f$coefficients)
  expect_equal(spec_fit(X, full$coef_alt), e$fitted, tolerance = 1e-12)
  expect_equal(spec_wrss(e$w, X, e$y, full$coef_alt), spec_wrss(e$w, X, e$y, b0),
               tolerance = 1e-12)
  set.seed(4)
  for (k in 1:20)
    expect_gte(spec_wrss(e$w, X, e$y, b0 + stats::rnorm(4)), f$rss - 1e-12)
})

test_that("the engine equals the definitions (fit, resid, wrss, gram, hat, vcovHC)", {
  for (kind in c("plain", "collinear")) for (weighted in c(FALSE, TRUE)) for (seed in 1:3) {
    info <- paste(kind, weighted, seed)
    d <- rand_data(seed, kind = kind)
    w <- if (weighted) d$w else rep(1, length(d$y))
    X <- cbind(1, d$x)
    eng <- roadrunner:::ols_fit_cpp(X, d$y, if (weighted) w else numeric(0), 1L)
    b <- as.numeric(eng$coefficients)
    tol <- if (kind == "collinear") 1e-6 else 1e-10
    G <- spec_gram(w, X)
    A <- solve(G)
    # the definitions, evaluated at the engine's coefficients
    expect_equal(as.numeric(eng$fitted), spec_fit(X, b), tolerance = 1e-12, info = info)
    expect_equal(as.numeric(eng$residuals), spec_resid(X, d$y, b), tolerance = 1e-9, info = info)
    expect_equal(eng$rss, spec_wrss(w, X, d$y, b), tolerance = 1e-12, info = info)
    expect_equal(eng$sigma2, spec_sigma2(w, X, d$y, b), tolerance = 1e-12, info = info)
    expect_identical(eng$df, nrow(X) - ncol(X), info = info)
    # the closed form olsCoef, (X'WX)^-1 and the leverages
    expect_equal(b, spec_coef(A, w, X, d$y), tolerance = tol, info = info)
    expect_equal(un(eng$XtXinv) %*% G, diag(ncol(X)), tolerance = tol, info = info)
    expect_equal(as.numeric(eng$hatdiag), spec_hat(A, w, X), tolerance = tol, info = info)
    # the robust covariance matrices, from the engine's own A and leverages
    for (t in seq_along(hc_types)) {
      v <- roadrunner:::ols_vcov_cpp(X, w, eng$residuals, eng$XtXinv, eng$hatdiag,
                                     eng$sigma2, t)
      expect_equal(v, spec_vcov_hc(hc_types[t], eng$XtXinv, w, X, d$y, b),
                   tolerance = if (kind == "collinear") 1e-5 else 1e-10,
                   info = paste(info, hc_types[t]))
    }
    expect_equal(roadrunner:::ols_vcov_cpp(X, w, eng$residuals, eng$XtXinv, eng$hatdiag,
                                           eng$sigma2, 0L),
                 eng$sigma2 * eng$XtXinv, tolerance = 1e-14, info = info)
  }
})

test_that("the fit solves the normal equations and is within the wrss_gap bound of optimal", {
  for (kind in c("plain", "collinear")) for (weighted in c(FALSE, TRUE)) {
    info <- paste(kind, weighted)
    d <- rand_data(7, n = 60L, p = 4L, kind = kind)
    f <- ols(d$x, d$y, weights = if (weighted) d$w, nthreads = 1)
    w <- wts(f)
    b <- unname(f$coefficients)
    # Normal: the score is zero relative to the size of its terms
    s <- spec_score(w, f$X, f$y, b)
    scale <- vapply(seq_len(ncol(f$X)), function(j) sum(abs(w * f$X[, j] * f$residuals)), 1)
    expect_lt(max(abs(s) / scale), 1e-9)
    # wrss_gap: wrss(fit) <= wrss(any b) + s'As, and s'As is negligible
    gap <- spec_gap(f$XtXinv, w, f$X, f$y, b)
    expect_lt(abs(gap), 1e-14 * f$rss)
    set.seed(8)
    for (k in 1:10) {
      other <- b + stats::rnorm(length(b), sd = 10^(-k / 2))
      expect_lte(f$rss, spec_wrss(w, f$X, f$y, other) + abs(gap) + 1e-12 * f$rss)
    }
    # sum_resid_eq_zero, fit_orthogonal, pythagoras
    expect_lt(abs(sum(w * f$residuals)), 1e-9 * sum(abs(w * f$residuals)))
    expect_lt(abs(sum(w * f$residuals * f$fitted.values)),
              1e-9 * sum(abs(w * f$residuals * f$fitted.values)))
    expect_equal(sum(w * f$y^2), sum(w * f$fitted.values^2) + f$rss, tolerance = 1e-12)
  }
})

test_that("wrss_diff and refine_normal hold for the definitions", {
  d <- rand_data(3, n = 30L)
  X <- cbind(1, d$x)
  set.seed(5)
  b0 <- stats::rnorm(4)
  b1 <- stats::rnorm(4)
  # wrss_diff
  expect_equal(spec_wrss(d$w, X, d$y, b1),
               spec_wrss(d$w, X, d$y, b0) - 2 * sum((b1 - b0) * spec_score(d$w, X, d$y, b0)) +
                 sum(d$w * spec_fit(X, b1 - b0)^2), tolerance = 1e-12)
  # refine_normal: one step from any start is the fit
  delta <- solve(spec_gram(d$w, X), spec_score(d$w, X, d$y, b0))
  f <- ols(d$x, d$y, weights = d$w, nthreads = 1)
  expect_equal(b0 + delta, unname(f$coefficients), tolerance = 1e-10)
  # wrss_refine
  A <- solve(spec_gram(d$w, X))
  expect_equal(spec_wrss(d$w, X, d$y, b0), f$rss + spec_gap(A, d$w, X, d$y, b0), tolerance = 1e-10)
})

test_that("repeated rows equal weights (isOLS_fiber), as in a bootstrap replicate", {
  d <- rand_data(11, n = 30L)
  k <- c(rep(1:3, 10))                       # copies of each row
  idx <- rep(seq_along(d$y), k)
  f_dup <- ols(d$x[idx, ], d$y[idx], nthreads = 1)
  f_w <- ols(d$x, d$y, weights = k, nthreads = 1)
  expect_equal(f_dup$coefficients, f_w$coefficients, tolerance = 1e-11)
  expect_equal(f_dup$rss, f_w$rss, tolerance = 1e-11)
  expect_equal(f_dup$XtXinv, f_w$XtXinv, tolerance = 1e-11)
  # with prior weights: copies of row i carrying w[i] each (fiber_weight)
  f_dup <- ols(d$x[idx, ], d$y[idx], weights = d$w[idx], nthreads = 1)
  f_w <- ols(d$x, d$y, weights = k * d$w, nthreads = 1)
  expect_equal(f_dup$coefficients, f_w$coefficients, tolerance = 1e-11)
  # ols_boot_cpp fits a resample as the weighted problem
  set.seed(12)
  draw <- sample.int(30L, 30L, replace = TRUE)
  X <- cbind(1, d$x)
  bc <- roadrunner:::ols_boot_cpp(X, d$y, d$w, draw, 1L, 1L)
  cnt <- tabulate(draw, 30L)
  keep <- cnt > 0
  ref <- roadrunner:::ols_fit_cpp(X[keep, ], d$y[keep], (cnt * d$w)[keep], 1L)
  expect_equal(as.numeric(bc), as.numeric(ref$coefficients), tolerance = 1e-11)
})

test_that("row and column order, column and weight scale, affine changes of y", {
  d <- rand_data(21, n = 35L)
  f <- ols(d$x, d$y, weights = d$w, nthreads = 1)
  b <- unname(f$coefficients)
  set.seed(22)
  # wrss_rowEquiv
  o <- sample.int(35L)
  fo <- ols(d$x[o, ], d$y[o], weights = d$w[o], nthreads = 1)
  expect_equal(unname(fo$coefficients), b, tolerance = 1e-11)
  expect_equal(fo$fitted.values, f$fitted.values[o], tolerance = 1e-11)
  expect_equal(fo$hatvalues, f$hatvalues[o], tolerance = 1e-11)
  # isOLS_colPerm
  s <- c(3, 1, 2)
  fp <- ols(d$x[, s], d$y, weights = d$w, nthreads = 1)
  expect_equal(unname(fp$coefficients), b[c(1, 1 + s)], tolerance = 1e-11)
  # isOLS_colScale / fit_colScale: c * (new coefficient) is the old one
  cc <- c(1e3, -0.25, 7)
  fs <- ols(sweep(d$x, 2, cc, "*"), d$y, weights = d$w, nthreads = 1)
  expect_equal(c(1, cc) * unname(fs$coefficients), b, tolerance = 1e-10)
  expect_equal(fs$fitted.values, f$fitted.values, tolerance = 1e-11)
  expect_equal(fs$hatvalues, f$hatvalues, tolerance = 1e-10)
  # isOLS_weightScale, wrss_weightScale
  fw <- ols(d$x, d$y, weights = 5 * d$w, nthreads = 1)
  expect_equal(unname(fw$coefficients), b, tolerance = 1e-11)
  expect_equal(fw$rss, 5 * f$rss, tolerance = 1e-11)
  expect_equal(fw$vcov, f$vcov, tolerance = 1e-10)
  # isOLS_affine
  gam <- c(2, -1, 0.5, 3)
  fa <- ols(d$x, -3 * d$y + drop(cbind(1, d$x) %*% gam), weights = d$w, nthreads = 1)
  expect_equal(unname(fa$coefficients), -3 * b + gam, tolerance = 1e-10)
})

test_that("leverages: in [0, 1], sum to p, and give leave-one-out residuals (loo_resid)", {
  for (weighted in c(FALSE, TRUE)) {
    d <- rand_data(31, n = 25L)
    f <- ols(d$x, d$y, weights = if (weighted) d$w, nthreads = 1)
    h <- f$hatvalues
    expect_true(all(h >= 0 & h <= 1))                         # hat_nonneg, hat_le_one
    expect_equal(sum(h), ncol(f$X), tolerance = 1e-12)        # hat_sum
    for (i in c(1L, 7L, 25L)) {
      fi <- ols(d$x[-i, ], d$y[-i], weights = if (weighted) d$w[-i], nthreads = 1)
      loo <- d$y[i] - sum(c(1, d$x[i, ]) * fi$coefficients)
      expect_equal(loo * (1 - h[i]), f$residuals[i], tolerance = 1e-10)
    }
    # vcovHC_diag_nonneg
    for (t in hc_types) expect_true(all(diag(roadrunner:::.ols_vcov(f, t)) >= 0))
  }
  # sandwich_const: meat weights s * w give s * A
  d <- rand_data(32, n = 20L)
  X <- cbind(1, d$x)
  A <- solve(spec_gram(d$w, X))
  expect_equal(spec_sandwich(A, 2.5 * d$w, X), 2.5 * A, tolerance = 1e-12)
})

test_that("the Cholesky identities the engine relies on (chol_inv, chol_hat, chol_unscale)", {
  d <- rand_data(41, n = 30L)
  X <- cbind(1, d$x)
  G <- spec_gram(d$w, X)
  s <- sqrt(diag(G))
  Ls <- t(chol(G / tcrossprod(s)))           # factor of the unit-diagonal Gram matrix
  L <- diag(s) %*% Ls
  expect_equal(L %*% t(L), G, tolerance = 1e-12)                       # chol_unscale
  Li <- solve(L)
  expect_equal(G %*% (t(Li) %*% Li), diag(4), tolerance = 1e-10)       # chol_inv
  f <- ols(d$x, d$y, weights = d$w, nthreads = 1)
  z <- forwardsolve(L, t(X))                                           # L z = x_i
  expect_equal(d$w * colSums(z^2), f$hatvalues, tolerance = 1e-11)     # chol_hat
  expect_equal(backsolve(t(L), forwardsolve(L, spec_xty(d$w, X, d$y))),  # chol_solve
               unname(f$coefficients), tolerance = 1e-10)
})
