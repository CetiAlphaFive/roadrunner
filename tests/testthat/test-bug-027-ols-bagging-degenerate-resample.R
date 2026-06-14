# BUG-027 regression test.
#
# The ols() bagging loop called ols_fit_cpp() with no tryCatch, so a single
# rank-deficient bootstrap resample hard-errored and killed the entire
# ols() call. The logreg() bagging loop already guards this (skip a
# collapsed resample, wrap the fit in tryCatch, leave the column NA), and
# predict.logreg() filters all-NA replicate columns before the bag matmul.
#
# Fix: mirror the logreg pattern in ols() bagging (tryCatch -> NA column on
# failure) and add the matching NA-column filter to predict.ols() so an
# all-NA replicate does not poison the bag mean with NaN.

test_that("ols() bagging survives degenerate resamples and predicts finite", {
  # A design that is rank-deficient unless almost every row is present:
  # one continuous column plus a dummy that is 1 for a single row. Many
  # bootstrap resamples will omit that single row, collapsing the dummy to
  # an all-zero (collinear with intercept) column -> ols_fit_cpp errors.
  set.seed(11)
  n <- 40L
  x1 <- rnorm(n)
  rare <- numeric(n)
  rare[1L] <- 1                       # singleton dummy.
  y <- 1 + 0.5 * x1 + rnorm(n)
  df <- data.frame(y = y, x1 = x1, rare = rare)

  expect_no_error(
    fit <- ols(y ~ x1 + rare, data = df, n.boot = 50L, seed = 3L)
  )
  expect_false(is.null(fit$boot))
  expect_equal(dim(fit$boot$coefficients), c(3L, 50L))

  # Some replicate columns should have failed (NA) because the singleton
  # row was not resampled.
  bc <- fit$boot$coefficients
  expect_true(any(apply(is.na(bc), 2L, any)))

  # The bag mean must be finite despite the NA columns.
  p <- predict(fit, df)
  expect_true(all(is.finite(p)))

  # predict(newdata = NULL) likewise.
  p0 <- predict(fit)
  expect_true(all(is.finite(p0)))
})

test_that("ols() bagging is reproducible at a fixed seed", {
  set.seed(11)
  n <- 40L
  x1 <- rnorm(n)
  rare <- numeric(n)
  rare[1L] <- 1
  y <- 1 + 0.5 * x1 + rnorm(n)
  df <- data.frame(y = y, x1 = x1, rare = rare)
  f1 <- ols(y ~ x1 + rare, data = df, n.boot = 30L, seed = 9L)
  f2 <- ols(y ~ x1 + rare, data = df, n.boot = 30L, seed = 9L)
  expect_identical(f1$boot$coefficients, f2$boot$coefficients)
})
