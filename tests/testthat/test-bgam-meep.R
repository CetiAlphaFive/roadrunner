# test-bgam-meep.R
# T-MEEP-01 through T-MEEP-03: meep() integration with bgam learner
# Derived from test-spec.md Section 3.8
#
# The arguments of bgam_args reach bgam(), here with a fixed `mstop`.

library(testthat)

test_that("T-MEEP-01: meep with bgam gaussian", {
  set.seed(50)
  n <- 80
  X <- matrix(rnorm(n * 3), n, 3)
  y_out <- X[, 1] + rnorm(n)
  D <- 0.5 * X[, 2] + rnorm(n)
  expect_no_error(
    meep(X = X, y = y_out, treatment = D, learners = "bgam",
         tune = "none", folds = 3, seed = 1,
         bgam_args = list(mstop = 20, nu = 0.1,
                          nthreads = 1))
  )
})

test_that("T-MEEP-02: meep with bgam binary outcome", {
  set.seed(51)
  n <- 80
  X <- matrix(rnorm(n * 3), n, 3)
  y_out <- rbinom(n, 1, plogis(X[, 1]))
  D <- rnorm(n)
  expect_no_error(
    meep(X = X, y = y_out, treatment = D, learners = "bgam",
         tune = "none", folds = 3, seed = 1,
         bgam_args = list(mstop = 20, nu = 0.1,
                          nthreads = 1))
  )
})

test_that("T-MEEP-03: meep with bgam+ares", {
  set.seed(50)
  n <- 80
  X <- matrix(rnorm(n * 3), n, 3)
  y_out <- X[, 1] + rnorm(n)
  D <- 0.5 * X[, 2] + rnorm(n)
  fit <- meep(X = X, y = y_out, treatment = D, learners = c("ares", "bgam"),
              tune = "none", folds = 3, seed = 1,
              bgam_args = list(mstop = 20, nu = 0.1,
                               nthreads = 1))
  expect_equal(length(fit$fold_failures), 0L)
})
