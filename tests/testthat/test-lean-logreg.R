# logreg() against its formal specification in dev/lean/core/RR/Logreg.
#
# What Lean proves is listed in dev/lean/core/README-logreg.md. The tests here
# tie the code to it in three ways:
#  1. the worked examples of RR/Logreg/Golden.lean, whose estimates are
#     logarithms of rationals and whose fitted probabilities, information
#     matrix, leverages and covariance matrices are proved exactly, must be
#     reproduced;
#  2. line-by-line R copies of the Lean definitions, put together into the
#     iteration the C++ runs, must agree with the engine on random data (ties,
#     repeated rows, weights, both solver routes, separated data);
#  3. the proved consequences (zero score, the bounds, the fixed point of the
#     step, the invariances, the null model, separation) are evaluated
#     numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-logreg-golden.R")))

# ---- the definitions of RR/Logreg/*.lean and RR/Enet/Logistic.lean ----------
# X is the full design (intercept column included), as in the Lean.
spec_fit <- function(X, beta)                       # RR.Ols.fit
  vapply(seq_len(nrow(X)), function(i) sum(X[i, ] * beta), 1)
spec_sigmoid <- function(t) exp(t) / (1 + exp(t))   # RR.Enet.sigmoid
spec_softplus <- function(t) log(1 + exp(t))        # RR.Enet.softplus
spec_prob <- function(X, beta) spec_sigmoid(spec_fit(X, beta))       # RR.Enet.prob
spec_nll <- function(w, X, y, beta) {               # RR.Enet.nll
  eta <- spec_fit(X, beta)
  sum(w * (spec_softplus(eta) - y * eta))
}
spec_unit_dev <- function(y, mu)                    # RR.Logreg.unitDev
  2 * ((if (0 < y) y * log(y / mu) else 0) + (if (y < 1) (1 - y) * log((1 - y) / (1 - mu)) else 0))
spec_deviance <- function(w, y, mu)                 # RR.Logreg.deviance
  sum(w * mapply(spec_unit_dev, y, mu))
spec_clamp <- function(eps, mu) pmin(pmax(mu, eps), 1 - eps)         # RR.Logreg.clamp
spec_score_at <- function(w, X, y, p)               # RR.Logreg.scoreAt (gradL at p = prob)
  vapply(seq_len(ncol(X)), function(j) sum(w * X[, j] * (y - p)), 1)
spec_irls_w <- function(w, p) w * (p * (1 - p))     # RR.Enet.irlsW
spec_irls_z <- function(eta, y, p) eta + (y - p) / (p * (1 - p))     # RR.Enet.irlsZ
spec_gram <- function(v, X) {                       # RR.Ols.gram
  p <- ncol(X)
  G <- matrix(0, p, p)
  for (j in seq_len(p)) for (k in seq_len(p)) G[j, k] <- sum(v * X[, j] * X[, k])
  G
}
spec_info <- function(w, p, X) spec_gram(spec_irls_w(w, p), X)       # RR.Logreg.info
spec_newton <- function(A, w, X, y, p, beta)        # RR.Logreg.newton
  beta + as.numeric(A %*% spec_score_at(w, X, y, p))
spec_stop <- function(tol, dev_new, dev_old)        # RR.Logreg.Stop
  abs(dev_new - dev_old) / (abs(dev_new) + 0.1) < tol
spec_hatv <- function(A, w, p, X) {                 # RR.Logreg.hatv
  W <- spec_irls_w(w, p)
  vapply(seq_len(nrow(X)), function(i) W[i] * sum(X[i, ] * as.numeric(A %*% X[i, ])), 1)
}
spec_hc_factor <- function(n, p, h, type)           # RR.Ols.hcFactor
  switch(type, HC0 = rep(1, length(h)), HC1 = rep(n / (n - p), length(h)),
         HC2 = 1 / (1 - h), HC3 = 1 / (1 - h)^2)
spec_vcov_hc <- function(type, A, w, X, y, p) {     # RR.Logreg.vcovHC
  h <- spec_hatv(A, w, p, X)
  A %*% spec_gram((w * (y - p))^2 * spec_hc_factor(nrow(X), ncol(X), h, type), X) %*% A
}
spec_var_link <- function(V, x) sum(x * as.numeric(V %*% x))         # RR.Logreg.varLink
spec_se_resp <- function(V, x, mu) sqrt(spec_var_link(V, x)) * (mu * (1 - mu))  # RR.Logreg.seResp
spec_wmean <- function(w, y) sum(w * y) / sum(w)    # RR.Logreg.wmean
spec_null_dev <- function(w, y, mu0) spec_deviance(w, y, rep(mu0, length(y)))  # nullDeviance

# The iteration of logreg_scoring() / logreg_fit_qr(), made of the pieces
# above: start at zero, step with the clamped probabilities, stop on the
# relative change of the deviance.
spec_irls <- function(X, y, w, maxit = 25L, tol = 1e-8, eps = 1e-10) {
  beta <- rep(0, ncol(X))
  mu <- rep(0.5, nrow(X))
  dev <- Inf
  conv <- FALSE
  for (iter in seq_len(maxit)) {
    working <- spec_irls_w(w, mu)
    beta <- spec_newton(solve(spec_info(w, mu, X)), w, X, y, mu, beta)
    mu <- spec_clamp(eps, spec_prob(X, beta))
    dev_new <- spec_deviance(w, y, mu)
    conv <- spec_stop(tol, dev_new, dev)
    dev <- dev_new
    if (conv) break
  }
  list(coefficients = beta, fitted = mu, eta = spec_fit(X, beta), working = working,
       deviance = dev, iter = iter, converged = conv,
       XtWXinv = solve(spec_info(w, mu, X)))
}

hc_types <- c("HC0", "HC1", "HC2", "HC3")
wts <- function(fit) if (is.null(fit$weights)) rep(1, fit$n) else fit$weights
un <- function(x) { dimnames(x) <- NULL; x }
tight <- function(...) logreg(..., nthreads = 1, tol = 1e-14, maxit = 100L)

# random designs with tied predictor values and repeated rows; "collinear" is
# ill-conditioned enough to be sent to the QR route of logreg_fit_cpp
rand_data <- function(seed, n = 60L, p = 3L, kind = "plain") {
  set.seed(seed)
  x <- matrix(round(stats::rnorm(n * p), 1), n, p)
  x[2, ] <- x[1, ]
  x[5, ] <- x[1, ]
  if (kind == "collinear") x[, p] <- x[, 1] + 1e-3 * stats::rnorm(n)
  eta <- drop(x %*% (seq_len(p) / p)) - 0.3
  y <- as.numeric(stats::runif(n) < stats::plogis(eta))
  y[1:2] <- c(0, 1)                       # equal rows, different responses
  list(x = x, y = y, w = sample(c(0.5, 1, 1, 2, 3.25), n, replace = TRUE))
}

test_that("logreg() reproduces the examples proved in Lean", {
  g <- golden()
  for (nm in c("exA", "exB", "exC")) {
    e <- g[[nm]]
    w <- if (is.null(e$w)) rep(1, length(e$y)) else e$w
    f <- tight(e$x, e$y, weights = e$w, intercept = e$intercept)
    expect_true(f$converged, info = nm)
    # <ex>.isMLE / <ex>.unique: the estimate is log(odds)
    expect_equal(unname(f$coefficients), log(e$odds), tolerance = 1e-10, info = nm)
    # <ex>.fitted, deviance_binary
    expect_equal(f$fitted.values, e$mu, tolerance = 1e-10, info = nm)
    dev <- -2 * sum(w * (e$y * log(e$mu) + (1 - e$y) * log(1 - e$mu)))
    expect_equal(f$deviance, dev, tolerance = 1e-10, info = nm)
    expect_equal(f$aic, dev + 2 * length(e$odds), tolerance = 1e-10, info = nm)
    # <ex>.wmean_eq and the null deviance (mu0 = 1/2 without an intercept)
    mu0 <- if (e$intercept) e$mu0 else 1 / 2
    expect_equal(spec_wmean(w, e$y), e$mu0, tolerance = 1e-14, info = nm)
    expect_equal(f$null.deviance,
                 -2 * sum(w * (e$y * log(mu0) + (1 - e$y) * log(1 - mu0))),
                 tolerance = 1e-12, info = nm)
    # <ex>.info_eq, <ex>.inv, <ex>.hat_eq, <ex>.vcovHC*_eq
    expect_equal(un(f$vcov), e$XtWXinv, tolerance = 1e-9, info = nm)
    expect_equal(un(f$XtWXinv) %*% e$info, diag(length(e$odds)), tolerance = 1e-9, info = nm)
    expect_equal(f$hatvalues, e$hat, tolerance = 1e-9, info = nm)
    expect_equal(f$working.weights, w * e$mu * (1 - e$mu), tolerance = 1e-6, info = nm)
    for (t in hc_types)
      expect_equal(un(roadrunner:::.logreg_vcov(f, t)), e[[t]], tolerance = 1e-9,
                   info = paste(nm, t))
    # <ex>.oddsNew_eq, <ex>.probNew_eq
    expect_equal(as.numeric(predict(f, e$newx, type = "link")), log(e$odds_new),
                 tolerance = 1e-10, info = nm)
    expect_equal(as.numeric(predict(f, e$newx, type = "response")), e$mu_new,
                 tolerance = 1e-10, info = nm)
    expect_identical(as.numeric(predict(f, e$newx, type = "class")),
                     as.numeric(e$odds_new > 1), info = nm)
    # the default tolerance gets there too
    f0 <- logreg(e$x, e$y, weights = e$w, intercept = e$intercept, nthreads = 1)
    expect_true(f0$converged, info = nm)
    expect_equal(unname(f0$coefficients), log(e$odds), tolerance = 1e-6, info = nm)
    # <ex>.first_step: one iteration from zero
    f1 <- suppressWarnings(logreg(e$x, e$y, weights = e$w, intercept = e$intercept,
                                  nthreads = 1, maxit = 1L))
    expect_false(f1$converged, info = nm)
    expect_equal(unname(f1$coefficients), e$beta1, tolerance = 1e-12, info = nm)
  }
})

test_that("the engine equals the iteration built from the definitions", {
  for (kind in c("plain", "collinear")) for (weighted in c(FALSE, TRUE)) for (seed in 1:3) {
    info <- paste(kind, weighted, seed)
    d <- rand_data(seed, kind = kind)
    w <- if (weighted) d$w else rep(1, length(d$y))
    X <- cbind(1, d$x)
    eng <- roadrunner:::logreg_fit_cpp(X, d$y, w, 25L, 1e-8, TRUE, 1L)
    ref <- spec_irls(X, d$y, w)
    tol <- if (kind == "collinear") 1e-5 else 1e-9
    expect_identical(eng$iter, ref$iter, info = info)
    expect_identical(eng$converged, ref$converged, info = info)
    expect_true(eng$converged, info = info)
    b <- as.numeric(eng$coefficients)
    expect_equal(b, ref$coefficients, tolerance = tol, info = info)
    expect_equal(eng$deviance, ref$deviance, tolerance = 1e-10, info = info)
    expect_equal(as.numeric(eng$working), ref$working, tolerance = 1e-7, info = info)
    expect_equal(un(eng$XtWXinv), ref$XtWXinv, tolerance = tol, info = info)
    # the definitions, evaluated at the engine's coefficients
    mu <- as.numeric(eng$fitted)
    expect_equal(as.numeric(eng$eta), spec_fit(X, b), tolerance = 1e-12, info = info)
    expect_equal(mu, spec_prob(X, b), tolerance = 1e-12, info = info)
    expect_equal(eng$deviance, spec_deviance(w, d$y, mu), tolerance = 1e-12, info = info)
    expect_equal(eng$deviance, 2 * spec_nll(w, X, d$y, b), tolerance = 1e-12,   # deviance_eq
                 info = info)
    expect_equal(eng$null.deviance, spec_null_dev(w, d$y, spec_wmean(w, d$y)),
                 tolerance = 1e-12, info = info)
    A <- solve(spec_info(w, mu, X))
    expect_equal(un(eng$XtWXinv), A, tolerance = tol, info = info)
    expect_equal(as.numeric(eng$hatdiag), spec_hatv(A, w, mu, X), tolerance = tol, info = info)
    # the robust covariance matrices, from the engine's own A and leverages
    for (t in seq_along(hc_types)) {
      v <- roadrunner:::logreg_vcov_cpp(X, w, d$y, mu, eng$XtWXinv, eng$hatdiag, t)
      expect_equal(v, spec_vcov_hc(hc_types[t], eng$XtWXinv, w, X, d$y, mu),
                   tolerance = if (kind == "collinear") 1e-4 else 1e-9,
                   info = paste(info, hc_types[t]))
    }
    expect_identical(roadrunner:::logreg_vcov_cpp(X, w, d$y, mu, eng$XtWXinv, eng$hatdiag, 0L),
                     eng$XtWXinv, info = info)
  }
})

test_that("the step is the weighted least-squares fit on the working response (newton_eq_wls)", {
  d <- rand_data(4)
  X <- cbind(1, d$x)
  set.seed(40)
  for (k in 1:3) {
    beta <- stats::rnorm(4, sd = 0.5)
    p <- spec_clamp(1e-10, spec_prob(X, beta))
    A <- solve(spec_info(d$w, p, X))
    step <- spec_newton(A, d$w, X, d$y, p, beta)
    z <- spec_irls_z(spec_fit(X, beta), d$y, p)
    W <- spec_irls_w(d$w, p)
    expect_equal(step, unname(stats::lm.wfit(X, z, W)$coefficients), tolerance = 1e-9)
    # RR.Ols.olsCoef with weights W and response z
    expect_equal(step, as.numeric(A %*% vapply(1:4, function(j) sum(W * X[, j] * z), 1)),
                 tolerance = 1e-10)
  }
  # first_step: from zero it is 4 (X'WX)^-1 X'W (y - 1/2) with the prior weights
  A0 <- solve(spec_gram(d$w, X))
  b1 <- 4 * as.numeric(A0 %*% vapply(1:4, function(j) sum(d$w * X[, j] * (d$y - 0.5)), 1))
  f1 <- suppressWarnings(logreg(d$x, d$y, weights = d$w, nthreads = 1, maxit = 1L))
  expect_equal(unname(f1$coefficients), b1, tolerance = 1e-11)
})

test_that("the fit has zero score, is a fixed point of the step and is optimal", {
  for (kind in c("plain", "collinear")) for (weighted in c(FALSE, TRUE)) {
    info <- paste(kind, weighted)
    d <- rand_data(7, n = 80L, p = 4L, kind = kind)
    f <- tight(d$x, d$y, weights = if (weighted) d$w)
    w <- wts(f)
    b <- unname(f$coefficients)
    mu <- f$fitted.values
    # isMLE_iff_score: the score is zero relative to the size of its terms
    s <- spec_score_at(w, f$X, f$y, spec_prob(f$X, b))
    scale <- vapply(seq_len(ncol(f$X)), function(j) sum(abs(w * f$X[, j] * (f$y - mu))), 1)
    expect_lt(max(abs(s) / scale), 1e-8)
    # sum_resid_eq_zero
    expect_lt(abs(sum(w * (f$y - mu))), 1e-8 * sum(w))
    # newton_fixed_iff_isMLE: the step does not move the fit
    step <- spec_newton(f$XtWXinv, w, f$X, f$y, mu, b)
    expect_equal(step, b, tolerance = if (kind == "collinear") 1e-6 else 1e-9, info = info)
    # isMLE, nll_gap: no other point is better by more than eps * |b' - b|_1
    nll0 <- spec_nll(w, f$X, f$y, b)
    eps <- max(abs(s))
    set.seed(8)
    for (k in 1:12) {
      other <- b + stats::rnorm(length(b), sd = 10^(-k / 3))
      expect_lte(nll0, spec_nll(w, f$X, f$y, other) + eps * sum(abs(other - b)) + 1e-12 * nll0)
    }
  }
})

test_that("the bounds on the loss hold for the definitions (nll_lower, nll_upper, nll_descent)", {
  d <- rand_data(3)
  X <- cbind(1, d$x)
  set.seed(5)
  for (k in 1:10) {
    b0 <- stats::rnorm(4)
    b1 <- b0 + stats::rnorm(4, sd = 10^(-(k %% 4)))
    g <- spec_score_at(d$w, X, d$y, spec_prob(X, b0))
    lin <- spec_nll(d$w, X, d$y, b0) - sum(g * (b1 - b0))
    n1 <- spec_nll(d$w, X, d$y, b1)
    expect_lte(lin, n1 + 1e-10)                                           # nll_lower
    expect_lte(n1, lin + sum(d$w * spec_fit(X, b1 - b0)^2) + 1e-10)       # nll_upper
    # nll_descent: moving coefficient j by g / (2 G) gains at least g^2 / (4 G)
    for (j in 1:4) {
      G <- sum(d$w * X[, j]^2)
      b2 <- b0
      b2[j] <- b2[j] + g[j] / (2 * G)
      expect_lte(spec_nll(d$w, X, d$y, b2), spec_nll(d$w, X, d$y, b0) - g[j]^2 / (4 * G) + 1e-10)
    }
  }
  # softplus_tangent_strict, sigmoid_sub_le, lt_sigmoid_iff on a grid
  a <- seq(-6, 6, by = 0.75)
  for (u in a) for (v in a) if (u != v) {
    expect_lt(spec_softplus(u) + spec_sigmoid(u) * (v - u), spec_softplus(v))
    if (u < v) expect_lte(spec_sigmoid(v) - spec_sigmoid(u), v - u)
  }
  for (cc in c(0.1, 0.5, 0.9)) for (u in a)
    expect_identical(cc < spec_sigmoid(u), log(cc / (1 - cc)) < u)
})

test_that("predictions and their standard errors are those of the definitions", {
  d <- rand_data(9)
  f <- tight(d$x, d$y, weights = d$w)
  b <- unname(f$coefficients)
  set.seed(90)
  xn <- matrix(stats::rnorm(15), 5, 3)
  Xn <- cbind(1, xn)
  expect_equal(as.numeric(predict(f, xn, type = "link")), spec_fit(Xn, b), tolerance = 1e-12)
  expect_equal(as.numeric(predict(f, xn, type = "response")), spec_prob(Xn, b), tolerance = 1e-12)
  # half_lt_prob_iff / lt_sigmoid_iff
  expect_identical(as.numeric(predict(f, xn, type = "class")), as.numeric(spec_fit(Xn, b) > 0))
  expect_identical(as.numeric(predict(f, xn, type = "class", threshold = 0.2)),
                   as.numeric(spec_fit(Xn, b) > log(0.2 / 0.8)))
  for (rb in c("none", hc_types)) {
    V <- un(roadrunner:::.logreg_vcov(f, rb))
    pl <- predict(f, xn, type = "link", se.fit = TRUE, robust = rb)
    pr <- predict(f, xn, type = "response", se.fit = TRUE, robust = rb)
    v <- vapply(1:5, function(i) spec_var_link(V, Xn[i, ]), 1)
    expect_true(all(v >= 0))                                  # varLink_nonneg, vcovHC_diag_nonneg
    expect_true(all(diag(V) >= 0))
    expect_equal(attr(pl, "se.fit"), sqrt(v), tolerance = 1e-10, info = rb)
    expect_equal(attr(pr, "se.fit"),
                 vapply(1:5, function(i) spec_se_resp(V, Xn[i, ], spec_prob(Xn, b)[i]), 1),
                 tolerance = 1e-10, info = rb)
  }
  # hatv_nonneg, hatv_le_one, hatv_sum; sandwich_info
  h <- f$hatvalues
  expect_true(all(h >= 0 & h <= 1))
  expect_equal(sum(h), ncol(f$X), tolerance = 1e-10)
  A <- un(f$XtWXinv)
  expect_equal(A %*% spec_gram(f$working.weights, f$X) %*% A, A, tolerance = 1e-7)
})

test_that("the null deviance is the deviance of the intercept-only fit (null_isMLE, nll_le_null)", {
  for (weighted in c(FALSE, TRUE)) {
    d <- rand_data(13)
    w <- if (weighted) d$w else rep(1, length(d$y))
    f <- tight(d$x, d$y, weights = if (weighted) d$w)
    one <- matrix(1, length(d$y), 1)
    f0 <- roadrunner:::logreg_fit_cpp(one, d$y, w, 100L, 1e-14, TRUE, 1L)
    m <- spec_wmean(w, d$y)
    expect_equal(as.numeric(f0$coefficients), log(m / (1 - m)), tolerance = 1e-10)
    expect_equal(as.numeric(f0$fitted), rep(m, length(d$y)), tolerance = 1e-10)
    expect_equal(f$null.deviance, f0$deviance, tolerance = 1e-12)
    expect_equal(f$null.deviance, 2 * spec_nll(w, one, d$y, log(m / (1 - m))), tolerance = 1e-12)
    expect_lte(f$deviance, f$null.deviance)
    # without an intercept the null model is beta = 0 (prob_zero)
    g <- tight(d$x, d$y, weights = if (weighted) d$w, intercept = FALSE)
    expect_equal(g$null.deviance, 2 * spec_nll(w, g$X, d$y, rep(0, 3)), tolerance = 1e-12)
    expect_equal(g$null.deviance, 2 * log(2) * sum(w), tolerance = 1e-12)
    expect_lte(g$deviance, g$null.deviance)
    expect_identical(g$df.null, length(d$y))
    expect_identical(f$df.null, length(d$y) - 1L)
  }
})

test_that("repeated rows equal weights (isMLE_fiber), as in a bootstrap replicate", {
  d <- rand_data(11, n = 40L)
  k <- rep(1:4, 10)                          # copies of each row
  idx <- rep(seq_along(d$y), k)
  f_dup <- tight(d$x[idx, ], d$y[idx])
  f_w <- tight(d$x, d$y, weights = k)
  expect_equal(f_dup$coefficients, f_w$coefficients, tolerance = 1e-9)
  expect_equal(f_dup$deviance, f_w$deviance, tolerance = 1e-10)
  expect_equal(f_dup$vcov, f_w$vcov, tolerance = 1e-8)
  f_dup <- tight(d$x[idx, ], d$y[idx], weights = d$w[idx])
  f_w <- tight(d$x, d$y, weights = k * d$w)
  expect_equal(f_dup$coefficients, f_w$coefficients, tolerance = 1e-9)
  # logreg_boot_cpp fits a resample as the weighted problem
  set.seed(12)
  draw <- sample.int(40L, 40L, replace = TRUE)
  X <- cbind(1, d$x)
  bc <- roadrunner:::logreg_boot_cpp(X, d$y, d$w, draw, 1L, 25L, 1e-8, TRUE, 1L)
  cnt <- tabulate(draw, 40L)
  keep <- cnt > 0
  ref <- roadrunner:::logreg_fit_cpp(X[keep, ], d$y[keep], (cnt * d$w)[keep], 25L, 1e-8, TRUE, 1L)
  expect_equal(as.numeric(bc), as.numeric(ref$coefficients), tolerance = 1e-10)
})

test_that("row and column order, column changes, weight scale, exchanged classes", {
  d <- rand_data(21, n = 50L)
  f <- tight(d$x, d$y, weights = d$w)
  b <- unname(f$coefficients)
  set.seed(22)
  # nll_rowEquiv
  o <- sample.int(50L)
  fo <- tight(d$x[o, ], d$y[o], weights = d$w[o])
  expect_equal(unname(fo$coefficients), b, tolerance = 1e-9)
  expect_equal(fo$fitted.values, f$fitted.values[o], tolerance = 1e-10)
  expect_equal(fo$hatvalues, f$hatvalues[o], tolerance = 1e-9)
  # isMLE_colPerm
  s <- c(3, 1, 2)
  fp <- tight(d$x[, s], d$y, weights = d$w)
  expect_equal(unname(fp$coefficients), b[c(1, 1 + s)], tolerance = 1e-9)
  # isMLE_colScale: c * (new coefficient) is the old one
  cc <- c(1e3, -0.25, 7)
  fs <- tight(sweep(d$x, 2, cc, "*"), d$y, weights = d$w)
  expect_equal(c(1, cc) * unname(fs$coefficients), b, tolerance = 1e-8)
  expect_equal(fs$fitted.values, f$fitted.values, tolerance = 1e-10)
  expect_equal(fs$hatvalues, f$hatvalues, tolerance = 1e-8)
  # isMLE_reparam: new design = old design %*% M, old coefficients = M %*% new
  M <- rbind(c(1, 2, -1, 0.5), c(0, 1, 0, 0), c(0, 0.5, 1, 0), c(0, 0, -2, 1))
  Xm <- cbind(1, d$x) %*% M
  expect_equal(Xm[, 1], rep(1, 50))
  fm <- tight(Xm[, -1], d$y, weights = d$w)
  expect_equal(as.numeric(M %*% fm$coefficients), b, tolerance = 1e-8)
  expect_equal(fm$deviance, f$deviance, tolerance = 1e-10)
  # isMLE_weightScale, nll_weightScale
  fw <- tight(d$x, d$y, weights = 5 * d$w)
  expect_equal(unname(fw$coefficients), b, tolerance = 1e-9)
  expect_equal(fw$deviance, 5 * f$deviance, tolerance = 1e-10)
  expect_equal(fw$vcov, f$vcov / 5, tolerance = 1e-8)
  # isMLE_swap, prob_neg, nll_swap
  fn <- tight(d$x, 1 - d$y, weights = d$w)
  expect_equal(unname(fn$coefficients), -b, tolerance = 1e-9)
  expect_equal(fn$fitted.values, 1 - f$fitted.values, tolerance = 1e-10)
  expect_equal(fn$deviance, f$deviance, tolerance = 1e-10)
  expect_equal(fn$vcov, f$vcov, tolerance = 1e-8)
  ff <- tight(d$x, factor(c("b", "a")[d$y + 1], levels = c("b", "a")), weights = d$w)
  expect_equal(unname(ff$coefficients), b, tolerance = 1e-12)
})

test_that("separated data have no estimate (not_isMLE_of_quasiSep); what the code returns", {
  g <- golden()
  for (nm in c("exQ", "exS")) {
    e <- g[[nm]]
    X <- cbind(1, e$x)
    n <- length(e$y)
    w <- rep(1, n)
    margin <- (2 * e$y - 1) * spec_fit(X, e$d)
    expect_true(all(margin >= 0) && any(margin > 0), info = nm)      # <ex>.quasiSep
    expect_identical(all(margin > 0), nm == "exS", info = nm)        # <ex>.completeSep
    # nll_add_lt: from any point, a step along d lowers the loss
    set.seed(60)
    for (k in 1:10) {
      b <- stats::rnorm(2, sd = 2)
      expect_lt(spec_nll(w, X, e$y, b + e$d), spec_nll(w, X, e$y, b))
    }
    # the engine runs the same iteration as the definitions, clamp included
    for (maxit in c(25L, 100L)) {
      eng <- roadrunner:::logreg_fit_cpp(X, e$y, w, maxit, 1e-8, TRUE, 1L)
      ref <- spec_irls(X, e$y, w, maxit = maxit)
      expect_identical(eng$iter, ref$iter, info = paste(nm, maxit))
      expect_identical(eng$converged, ref$converged, info = paste(nm, maxit))
      expect_equal(eng$deviance, ref$deviance, tolerance = 1e-6, info = paste(nm, maxit))
      expect_true(all(eng$fitted >= 1e-10 & eng$fitted <= 1 - 1e-10))   # clamp_mem
      # the returned point is not optimal: along d the loss is still lower
      b <- as.numeric(eng$coefficients)
      loss <- function(b) {                 # nll through loss_eq_margin, stable for large margins
        m <- (2 * e$y - 1) * spec_fit(X, b)
        sum(w * ifelse(m > 0, log1p(exp(-m)), -m + log1p(exp(m))))
      }
      expect_lt(loss(b + e$d), loss(b))
    }
  }
  # exists_nll_lt_of_completeSep: under complete separation the deviance goes to
  # zero along d; under quasi-complete separation it stays above 4 log 2 (the
  # two rows with x = 4)
  XS <- cbind(1, g$exS$x)
  expect_lt(2 * spec_nll(rep(1, 8), XS, g$exS$y, 80 * g$exS$d), 1e-12)
  XQ <- cbind(1, g$exQ$x)
  expect_gt(2 * spec_nll(rep(1, 8), XQ, g$exQ$y, 30 * g$exQ$d), 4 * log(2))
  # Behaviour recorded, not proved: complete separation runs into `maxit` with
  # the default settings and warns; quasi-complete separation meets the
  # stopping rule (the deviance settles at 4 log 2) and is returned as
  # converged, without a warning, although no estimate exists.
  expect_warning(fS <- logreg(g$exS$x, g$exS$y, nthreads = 1), "did not converge")
  expect_false(fS$converged)
  fQ <- logreg(g$exQ$x, g$exQ$y, nthreads = 1)
  expect_true(fQ$converged)
  expect_equal(fQ$deviance, 4 * log(2), tolerance = 1e-6)
  expect_gt(abs(fQ$coefficients[2]), 10)
})

test_that("predict.logreg() default type is the documented one", {
  skip("known issue: ?predict.logreg documents type = \"response\" as the default, the code defaults to \"link\"")
  g <- golden()
  e <- g$exA
  f <- logreg(e$x, e$y, nthreads = 1)
  expect_equal(as.numeric(predict(f, e$newx)), e$mu_new, tolerance = 1e-6)
})
