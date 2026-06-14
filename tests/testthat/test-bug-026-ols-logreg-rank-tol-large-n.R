# BUG-026 regression test.
#
# The rank-deficiency tolerance in ols_fit_cpp / logreg_fit_cpp was
#   rtol = rmax * sqrt(eps) * max(n, p)
# The max(n, p) factor makes the tolerated diag(R) ratio shrink as ~1/n,
# so a perfectly well-conditioned but mixed-scale design (a large-magnitude
# continuous column + a 0/1 dummy + intercept) hard-errored at realistic
# sample sizes (n ~ 5k for ols, ~20k for logreg) where lm()/glm() fit fine.
# Because ols/logreg are DEFAULT meep learners, every cross-fit fold would
# fail on big data and the ensemble silently degraded.
#
# Fix: use rmax * 1e-7, the base::qr / lm / glm.fit default tolerance -- a
# fixed relative pivot threshold independent of n. It does not grow with n (so
# no false rejection at large n) and robustly detects genuine collinearity
# across BLAS builds (an exactly-dependent column leaves a QR pivot ~1e-13,
# far below 1e-7; the interim eps*p ~ 1e-15 was too tight and missed it on
# macOS/Windows). Matching lm/glm also guarantees rank parity with the oracle.

test_that("ols() fits a large-n mixed-scale design that lm() fits", {
  set.seed(101)
  n <- 8000L
  dollars <- runif(n, 1e4, 1e6)      # large-magnitude continuous column.
  dummy <- rbinom(n, 1L, 0.4)        # 0/1 dummy.
  y <- 3 + 1e-5 * dollars + 2 * dummy + rnorm(n)
  df <- data.frame(y = y, dollars = dollars, dummy = dummy)

  expect_no_error(fit <- ols(y ~ dollars + dummy, data = df))
  ref <- stats::lm(y ~ dollars + dummy, data = df)
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-8)
})

test_that("logreg() fits a large-n mixed-scale design that glm() fits", {
  set.seed(202)
  n <- 25000L
  dollars <- runif(n, 1e4, 1e6)
  dummy <- rbinom(n, 1L, 0.4)
  eta <- -2 + 2e-6 * dollars + 1.5 * dummy
  y <- rbinom(n, 1L, plogis(eta))
  df <- data.frame(y = y, dollars = dollars, dummy = dummy)

  expect_no_error(fit <- logreg(y ~ dollars + dummy, data = df))
  ref <- stats::glm(y ~ dollars + dummy, data = df, family = binomial())
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-6)
})

test_that("ols() still errors on a genuinely collinear design", {
  set.seed(303)
  n <- 8000L
  x1 <- rnorm(n)
  x2 <- 2 * x1                        # exact collinearity.
  y <- 1 + x1 + rnorm(n)
  df <- data.frame(y = y, x1 = x1, x2 = x2)
  expect_error(ols(y ~ x1 + x2, data = df), "rank-deficient")
})

test_that("logreg() still errors on a genuinely collinear design", {
  set.seed(404)
  n <- 8000L
  x1 <- rnorm(n)
  x2 <- 3 * x1                        # exact collinearity.
  y <- rbinom(n, 1L, plogis(0.5 * x1))
  df <- data.frame(y = y, x1 = x1, x2 = x2)
  expect_error(logreg(y ~ x1 + x2, data = df), "rank-deficient")
})
