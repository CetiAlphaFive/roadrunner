# BUG-022 regression test (bgam, F1).
#
# bgam.default built the full B-spline knot vector with boundary knots
# repeated `degree` times instead of `degree + 1`:
#   full_knots <- c(rep(x_min, degree), int_knots, rep(x_max, degree))
# This yields K = nknots + degree - 1 columns (one short of the documented
# K = nknots + degree + 1) and, fatally, leaves the B-spline basis exactly
# zero at the training min and max (it is not a partition of unity there).
# Every component is forced to f(x_min) = f(x_max) = 0, attenuating fits over
# the outer quantile segments and crushing mboost parity.
#
# Fix: repeat each boundary knot `degree + 1` times (clamped B-spline), so
# K = nknots + degree + 1 and the basis sums to 1 across [x_min, x_max].

library(testthat)

test_that("bgam basis has the documented K = nknots + degree + 1 columns", {
  set.seed(1)
  n <- 80
  x <- matrix(seq(-2, 2, length.out = n), ncol = 1)
  colnames(x) <- "x1"
  y <- as.numeric(sin(x[, 1])) + rnorm(n, 0, 0.1)

  nknots <- 10L
  degree <- 3L
  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 50, nu = 0.1, nknots = nknots, degree = degree,
              nthreads = 1)

  expect_identical(fit$base_learners[[1L]]$K, nknots + degree + 1L)
})

test_that("bgam B-spline basis is a partition of unity at the boundaries", {
  set.seed(2)
  n <- 80
  x <- matrix(seq(-2, 2, length.out = n), ncol = 1)
  colnames(x) <- "x1"
  y <- as.numeric(cos(x[, 1])) + rnorm(n, 0, 0.1)

  fit <- bgam(x, y, family = "gaussian", autotune = FALSE,
              mstop = 50, nu = 0.1, nknots = 10, degree = 3, nthreads = 1)
  bl <- fit$base_learners[[1L]]

  B <- bgam_bspline_basis_cpp(c(min(x[, 1]), max(x[, 1])), bl$knots,
                              bl$degree)$B
  # Each interior point (incl. boundary) of a clamped B-spline sums to 1.
  expect_equal(rowSums(B), c(1, 1), tolerance = 1e-10)
})
