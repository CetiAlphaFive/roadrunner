# BUG-023 regression test (bgam, F2).
#
# bgam_bspline_basis_cpp / bgam_predict_cpp mishandled evaluation points
# outside the training range:
#   - below x_min: the basis row was all-zero -> intercept-only prediction,
#     discontinuous with the fit at x_min.
#   - above x_max: de Boor recursion on the activated last span produced
#     non-convex, explosive weights (prediction 0 at x_max jumping to large
#     values just past it).
# This path is hit routinely by CV / meep cross-fitting / bagging, where test
# folds can contain values outside the training fold's range.
#
# Fix: clamp the evaluation point to [x_min, x_max] (constant extension), so
# extrapolation is continuous at the boundary and equals the boundary fit.

library(testthat)

test_that("bgam extrapolation is continuous at the training boundary", {
  set.seed(11)
  n <- 120
  x <- matrix(seq(-2, 2, length.out = n), ncol = 1)
  colnames(x) <- "x1"
  y <- as.numeric(sin(x[, 1])) + rnorm(n, 0, 0.1)

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 80, nu = 0.1, nknots = 10, degree = 3, nthreads = 1)

  xmin <- min(x[, 1])
  xmax <- max(x[, 1])

  nd_hi <- matrix(c(xmax, xmax + 1e-9, xmax + 0.5, xmax + 5),
                  ncol = 1, dimnames = list(NULL, "x1"))
  p_hi <- predict(fit, newdata = nd_hi, type = "link")
  # Constant extension: just past max equals at max, and stays flat.
  expect_equal(p_hi[2], p_hi[1], tolerance = 1e-6)
  expect_equal(p_hi[3], p_hi[1], tolerance = 1e-6)
  expect_equal(p_hi[4], p_hi[1], tolerance = 1e-6)

  nd_lo <- matrix(c(xmin, xmin - 1e-9, xmin - 0.5, xmin - 5),
                  ncol = 1, dimnames = list(NULL, "x1"))
  p_lo <- predict(fit, newdata = nd_lo, type = "link")
  expect_equal(p_lo[2], p_lo[1], tolerance = 1e-6)
  expect_equal(p_lo[3], p_lo[1], tolerance = 1e-6)
  expect_equal(p_lo[4], p_lo[1], tolerance = 1e-6)
})

test_that("bgam extrapolated predictions stay bounded (no explosion)", {
  set.seed(12)
  n <- 120
  x <- matrix(seq(0, 1, length.out = n), ncol = 1)
  colnames(x) <- "x1"
  y <- as.numeric(2 * x[, 1]) + rnorm(n, 0, 0.05)

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 80, nu = 0.1, nknots = 10, degree = 3, nthreads = 1)
  fit_range <- range(fit$linear.predictors)

  nd <- matrix(c(-3, -1, 2, 4), ncol = 1, dimnames = list(NULL, "x1"))
  p <- predict(fit, newdata = nd, type = "link")
  # Constant extension cannot exceed the in-sample fitted range.
  expect_true(all(p >= fit_range[1] - 1e-6))
  expect_true(all(p <= fit_range[2] + 1e-6))
})
