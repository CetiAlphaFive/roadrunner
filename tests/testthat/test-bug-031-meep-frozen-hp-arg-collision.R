# BUG-031 regression test (meep MAJOR M4).
#
# Learner arg lists were built c(base_args, user_args, hp). Under tune="once"
# the frozen hp and the user-supplied *_args could collide on a key:
#   * krls_args = list(ard = "cheap") + frozen `sigma` -> krls rejects the call
#     (ard + frozen sigma incompatible) -> every fold fails -> krls silently
#     dropped from the ensemble.
#   * ares_args = list(degree = 2) + frozen `degree` -> duplicate-named args ->
#     do.call() error -> ares silently dropped.
#
# Fix: dedup the combined arg list so the FROZEN hp wins over user args on a key
# collision, BEFORE do.call(). krls/ares stay in the ensemble (non-NA OOF).

test_that("tune='once' + krls_args=list(ard='cheap') does not drop krls", {
  skip_if_quick()
  set.seed(1)
  n <- 150; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- X[, 1] + 0.5 * X[, 2]^2 + rnorm(n, sd = 0.3)

  fit <- meep(X, Y, folds = 3, seed = 2,
              learners = c("krls"), tune = "once",
              krls_args = list(ard = "cheap"), calibrate = "none")

  # krls must remain alive: its OOF column has finite predictions and it carries
  # ensemble weight.
  oof <- fit$oof_matrix$outcome[, "krls"]
  expect_true(any(is.finite(oof)))
  expect_false(anyNA(fit$y_hat_oof))
  # No krls fold failures recorded.
  krls_fails <- Filter(function(z) identical(z$learner, "krls"),
                       fit$fold_failures)
  expect_length(krls_fails, 0L)
})

test_that("tune='once' + ares_args=list(degree=2) does not error-drop ares", {
  skip_if_quick()
  set.seed(3)
  n <- 150; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- X[, 1] + 0.5 * X[, 2]^2 + rnorm(n, sd = 0.3)

  fit <- meep(X, Y, folds = 3, seed = 4,
              learners = c("ares"), tune = "once",
              ares_args = list(degree = 2), calibrate = "none")

  oof <- fit$oof_matrix$outcome[, "ares"]
  expect_true(any(is.finite(oof)))
  expect_false(anyNA(fit$y_hat_oof))
  ares_fails <- Filter(function(z) identical(z$learner, "ares"),
                       fit$fold_failures)
  expect_length(ares_fails, 0L)
})
