# BUG-024 regression test (bgam, F3).
#
# Bagged predict.bgam excluded the central fit from the bag mean:
#   - The bagged branch built `c(list(object), boot_fits)` and re-called
#     predict.bgam on `object` itself, which re-entered the bagged branch
#     (infinite recursion). The nesting-limit error was swallowed by
#     tryCatch -> the central fit's column became all-NA -> rowMeans(na.rm)
#     silently dropped it. The reported bag mean equalled the boot-only mean.
#   - In .bgam_bagged_fit, `fit$boot` was assigned BEFORE computing the
#     central predictions, so the stored bagged `$fitted.values` were also
#     computed from the same recursive (central-dropped) path.
#
# Fix: predict each bag member AND the central fit as NON-bagged single fits
# (strip $boot before recursing); set $boot only after central preds exist.

library(testthat)

test_that("bagged bgam predict includes the central fit in the bag mean", {
  set.seed(31)
  n <- 120
  x <- matrix(rnorm(n * 2), n, 2)
  colnames(x) <- c("x1", "x2")
  y <- as.numeric(sin(x[, 1]) + 0.5 * x[, 2] + rnorm(n, 0, 0.3))

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 50, nu = 0.1, nknots = 8, degree = 3, nthreads = 1,
              n.boot = 5, seed = 42)

  p_bag <- predict(fit, newdata = x, type = "link")
  expect_false(anyNA(p_bag))

  # Manual bag mean = mean over central + boot single-fit predictions.
  central_fit <- fit
  central_fit$boot <- NULL
  central <- as.numeric(predict(central_fit, newdata = x, type = "link"))

  boot <- vapply(fit$boot$fits, function(f) {
    f2 <- f
    f2$boot <- NULL
    as.numeric(predict(f2, newdata = x, type = "link"))
  }, numeric(n))

  manual_with_central <- rowMeans(cbind(central, boot))
  boot_only           <- rowMeans(boot)

  # predict() must match the mean that INCLUDES the central fit.
  expect_equal(p_bag, manual_with_central, tolerance = 1e-8)
  # and must NOT equal the central-dropped (boot-only) mean.
  expect_gt(max(abs(p_bag - boot_only)), 1e-6)
})

test_that("stored bagged fitted.values include the central fit", {
  set.seed(32)
  n <- 120
  x <- matrix(rnorm(n * 2), n, 2)
  colnames(x) <- c("x1", "x2")
  y <- as.numeric(sin(x[, 1]) + 0.5 * x[, 2] + rnorm(n, 0, 0.3))

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 50, nu = 0.1, nknots = 8, degree = 3, nthreads = 1,
              n.boot = 5, seed = 7)

  # Stored fitted should equal a fresh bagged predict on the training x.
  expect_equal(fit$fitted.values,
               as.numeric(predict(fit, newdata = x, type = "response")),
               tolerance = 1e-8)
})
