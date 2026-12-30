# test-bug-050-bgam-loss-path-weights.R
#
# `$loss_path` was the unweighted mean squared error (or mean deviance) of the
# training rows also when the fit had weights. The steps minimise the weighted
# loss, so the reported path could rise from one step to the next although the
# loss being minimised cannot. It is now the weighted mean, sum(w * loss) /
# sum(w); without weights nothing changes.
#
# Lean: RR.Bgam.sqLossPath_step_le, devPath_step_le.

test_that("the loss path of a weighted fit is the weighted loss and never rises", {
  set.seed(9)
  n <- 12
  x <- matrix(rnorm(n * 2), n, 2)
  y <- rnorm(n)
  w <- c(100, 100, rep(1, n - 2))
  fit <- bgam(x, y, weights = w, nu = 1, mstop = 6, nknots = 3, nthreads = 1)
  # the path that was reported before: 6.46, 6.13, 6.54, 6.21, 5.05, 5.10
  expect_true(all(diff(fit$loss_path) <= 1e-12))
  expect_equal(fit$loss_path[6], sum(w * (y - fit$fitted.values)^2) / sum(w), tolerance = 1e-12)
  # below the weighted loss of the starting value
  expect_lt(fit$loss_path[1], sum(w * (y - weighted.mean(y, w))^2) / sum(w))
  # every entry, from fits stopped earlier
  for (m in 1:5) {
    fm <- bgam(x, y, weights = w, nu = 1, mstop = m, nknots = 3, nthreads = 1)
    expect_equal(fit$loss_path[m], sum(w * (y - fm$fitted.values)^2) / sum(w), tolerance = 1e-12)
  }
  # the scale of the weights does not matter
  f2 <- bgam(x, y, weights = 7 * w, nu = 1, mstop = 6, nknots = 3, nthreads = 1)
  expect_equal(f2$loss_path, fit$loss_path, tolerance = 1e-12)
})

test_that("the binomial loss path is the weighted mean deviance and never rises", {
  set.seed(10)
  n <- 60
  x <- matrix(rnorm(n * 2), n, 2)
  y <- rbinom(n, 1, plogis(x[, 1]))
  w <- c(rep(40, 5), rep(1, n - 5))
  fit <- bgam(x, y, family = "binomial", weights = w, nu = 1, mstop = 25, nknots = 4,
              nthreads = 1)
  expect_true(all(diff(fit$loss_path) <= 1e-12))
  mu <- fit$fitted.values
  dev <- -2 * (y * log(mu) + (1 - y) * log(1 - mu))
  expect_equal(fit$loss_path[25], sum(w * dev) / sum(w), tolerance = 1e-10)
})

test_that("without weights the loss path is the plain mean, and unit weights give the same", {
  set.seed(11)
  n <- 50
  x <- matrix(rnorm(n * 3), n, 3)
  y <- sin(x[, 1]) + rnorm(n, sd = 0.3)
  f0 <- bgam(x, y, mstop = 40, nthreads = 1)
  f1 <- bgam(x, y, mstop = 40, weights = rep(2, n), nthreads = 1)
  expect_equal(f0$loss_path[40], mean((y - f0$fitted.values)^2), tolerance = 1e-13)
  expect_equal(f1$loss_path, f0$loss_path, tolerance = 1e-12)
  expect_identical(f1$selection_path, f0$selection_path)
})
