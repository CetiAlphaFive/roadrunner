# BUG-055 regression test (found by the Lean specification of meep()).
#
# .meep_nnls() compared the score of a learner with an absolute 1e-10. For a
# response in small units every score is below that, the solver returned all
# zeros and meep() fell back to equal weights (or kept one learner only): the
# stacking weights depended on the units of the response.
#
# Fix: both tolerances are relative (score against tol * ||z_j|| * ||y||,
# coefficients against tol * ||y|| / ||z_j||), so that multiplying the columns
# by a and the response by b multiplies the solution by b / a.
# dev/lean/core/RR/Meep/Stack.lean: LHStopRel, lhStopRel_unit, lh_stop_rel_gap.

test_that(".meep_nnls() is equivariant under a change of units", {
  nnls <- roadrunner:::.meep_nnls
  expect_equal(nnls(cbind(1:3, 1) * 1e-6, (1:3) * 1e-6), c(1, 0), tolerance = 1e-12)
  expect_equal(nnls(cbind(1:3, 1) * 1e6, (1:3) * 1e6), c(1, 0), tolerance = 1e-12)
  set.seed(55)
  for (r in 1:30) {
    n <- 50; p <- 4
    f <- rnorm(n)
    Z <- sapply(1:p, function(j) runif(1, 0, 1.5) * f + rnorm(n))
    y <- f + rnorm(n)
    b <- nnls(Z, y)
    # powers of two: exactly b / a times the solution
    for (k in c(-60, -20, -1, 3, 33)) for (m in c(-45, 0, 27))
      expect_identical(nnls(2^k * Z, 2^m * y), 2^(m - k) * b)
    # any other factor: to rounding
    for (a in c(1e-9, 1e-6, 0.3, 7, 1e4, 1e9)) {
      expect_equal(nnls(a * Z, a * y), b, tolerance = 1e-9)
      expect_equal(nnls(a * Z, y) * a, b, tolerance = 1e-9)
      expect_equal(nnls(Z, a * y) / a, b, tolerance = 1e-9)
    }
  }
  # degenerate inputs: a column of zeros, a zero response
  expect_identical(nnls(cbind(0, 1:3), 1:3), c(0, 1))
  expect_identical(nnls(cbind(1:3, 1), rep(0, 3)), c(0, 0))
})

test_that("meep() stacking weights do not depend on the units of the response", {
  set.seed(1)
  n <- 200; p <- 4
  X <- matrix(rnorm(n * p), n, p)
  y <- 0.6 * X[, 1] + 1.2 * X[, 2] + rnorm(n, sd = 0.5)
  f <- sample(rep_len(1:4, n))
  # two learners whose predictions follow the units of the response exactly; the second
  # predicts half of its least-squares fit, so the weights are far from equal
  sub_l <- function(cols, shrink) list(
    fit = function(X, y, family, weights, hp) roadrunner::ols(X[, cols, drop = FALSE], y),
    predict = function(model, newX, family)
      shrink * as.numeric(predict(model, newdata = newX[, cols, drop = FALSE])))
  run <- function(y) meep(X, y, folds = f, tune = "none",
                          learners = list(a = sub_l(1, 1), b = sub_l(2:4, 0.5)))
  base <- run(y)
  w0 <- base$ensemble_weights$outcome
  expect_gt(min(w0), 0)                       # both learners carry weight
  expect_gt(abs(w0[1] - 0.5), 0.05)           # and not the equal-weight fallback
  for (u in c(1e-9, 1e-6, 1e-3, 1e3, 1e6)) {
    fit <- run(u * y)
    expect_equal(fit$ensemble_weights$outcome, w0, tolerance = 1e-8, info = u)
    expect_equal(fit$y_hat_oof, u * base$y_hat_oof, tolerance = 1e-8, info = u)
  }
  for (k in c(-20, 10)) {                     # a power of two: nothing changes at all
    fit <- run(2^k * y)
    expect_identical(fit$ensemble_weights$outcome, w0)
    expect_identical(fit$y_hat_oof, 2^k * base$y_hat_oof)
  }
})

test_that("a treatment in small units keeps its stacking weights", {
  set.seed(2)
  n <- 150
  X <- matrix(rnorm(n * 3), n, 3)
  d <- 0.8 * X[, 1] + rnorm(n)
  y <- d + X[, 2] + rnorm(n)
  f <- sample(rep_len(1:3, n))
  mean_l <- list(fit = function(X, y, family, weights, hp) mean(y),
                 predict = function(model, newX, family) rep(model, nrow(newX)))
  ols_l <- list(fit = function(X, y, family, weights, hp) roadrunner::ols(X, y),
                predict = function(model, newX, family) as.numeric(predict(model, newdata = newX)))
  L <- list(ols = ols_l, mean = mean_l)
  a <- meep(X, y, treatment = d, treatment_family = "gaussian", folds = f, learners = L, tune = "none")
  b <- meep(X, y, treatment = 1e-7 * d, treatment_family = "gaussian", folds = f, learners = L, tune = "none")
  expect_equal(b$ensemble_weights$treatment, a$ensemble_weights$treatment, tolerance = 1e-8)
  expect_equal(b$d_resid, 1e-7 * a$d_resid, tolerance = 1e-8)
})
