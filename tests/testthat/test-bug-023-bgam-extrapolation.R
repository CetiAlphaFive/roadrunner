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
# Fix: evaluate at the boundary and, since 0.0.0.9101, continue along the
# tangent there, so extrapolation is continuous and linear.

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
  # Continuous at the boundary, then a straight line with the slope there.
  slope <- function(at, h) diff(predict(fit, matrix(c(at, at + h), dimnames = list(NULL, "x1")),
                                        type = "link")) / h
  expect_equal(p_hi[2], p_hi[1], tolerance = 1e-6)
  expect_equal((p_hi[3] - p_hi[1]) / 0.5, slope(xmax, -1e-6), tolerance = 1e-4)
  expect_equal((p_hi[4] - p_hi[1]) / 5, (p_hi[3] - p_hi[1]) / 0.5, tolerance = 1e-8)

  nd_lo <- matrix(c(xmin, xmin - 1e-9, xmin - 0.5, xmin - 5),
                  ncol = 1, dimnames = list(NULL, "x1"))
  p_lo <- predict(fit, newdata = nd_lo, type = "link")
  expect_equal(p_lo[2], p_lo[1], tolerance = 1e-6)
  expect_equal((p_lo[3] - p_lo[1]) / -0.5, slope(xmin, 1e-6), tolerance = 1e-4)
  expect_equal((p_lo[4] - p_lo[1]) / -5, (p_lo[3] - p_lo[1]) / -0.5, tolerance = 1e-8)
})

test_that("bgam extrapolates a straight line as one (no explosion)", {
  set.seed(12)
  n <- 120
  x <- matrix(seq(0, 1, length.out = n), ncol = 1)
  colnames(x) <- "x1"
  y <- as.numeric(2 * x[, 1]) + rnorm(n, 0, 0.05)

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 80, nu = 0.1, nknots = 10, degree = 3, nthreads = 1)
  nd <- matrix(c(-3, -1, 2, 4), ncol = 1, dimnames = list(NULL, "x1"))
  p <- predict(fit, newdata = nd, type = "link")
  expect_equal(as.numeric(p), 2 * nd[, 1], tolerance = 0.15, ignore_attr = TRUE)
  expect_true(all(is.finite(predict(fit, matrix(c(-Inf, Inf), dimnames = list(NULL, "x1"))))))
})
