# BUG-033 regression test (M2).
#
# predict.ares(type = "link") with newdata = NULL returned the wrong
# scale for poisson and gamma fits: only the binomial branch returned the
# stored linear predictor; poisson/gamma fell through to $fitted.values,
# which is the response (exp) scale. The stored lp is clamped while the
# newdata path was unclamped, so the two paths could also disagree.
#
# Fix: poisson/gamma type="link" now return the (clamped) linear
# predictor; the newdata link path clamps to the same bounds.

test_that("poisson predict(type='link', newdata=NULL) is the linear predictor", {
  set.seed(1)
  n <- 200
  x <- matrix(runif(n * 3), n, 3)
  eta <- 0.5 + 0.8 * x[, 1] - 0.6 * x[, 2]
  y <- rpois(n, lambda = exp(eta))
  fit <- ares(x, y, family = "poisson", nthreads = 2)

  lp_null <- predict(fit, type = "link")
  resp_null <- predict(fit, type = "response")
  # link must NOT equal exp-scale response.
  expect_false(isTRUE(all.equal(lp_null, resp_null)))
  # response == exp(link).
  expect_equal(resp_null, exp(lp_null), tolerance = 1e-8)
  # cross-check against the newdata path on the training x.
  lp_new <- predict(fit, newdata = x, type = "link")
  expect_equal(unname(lp_null), unname(lp_new), tolerance = 1e-8)
})

test_that("gamma predict(type='link', newdata=NULL) is the linear predictor", {
  set.seed(2)
  n <- 200
  x <- matrix(runif(n * 3), n, 3)
  eta <- 0.3 + 0.5 * x[, 1] + 0.4 * x[, 2]
  mu <- exp(eta)
  y <- rgamma(n, shape = 5, rate = 5 / mu)
  fit <- ares(x, y, family = "gamma", nthreads = 2)

  lp_null <- predict(fit, type = "link")
  resp_null <- predict(fit, type = "response")
  expect_false(isTRUE(all.equal(lp_null, resp_null)))
  expect_equal(resp_null, exp(lp_null), tolerance = 1e-8)
  lp_new <- predict(fit, newdata = x, type = "link")
  expect_equal(unname(lp_null), unname(lp_new), tolerance = 1e-8)
})

test_that("binomial link behaviour is unchanged (still log-odds)", {
  set.seed(3)
  n <- 200
  x <- matrix(runif(n * 3), n, 3)
  eta <- -0.2 + 1.5 * x[, 1] - 1.0 * x[, 2]
  y <- rbinom(n, 1, plogis(eta))
  fit <- ares(x, y, family = "binomial", nthreads = 2)
  lp_null <- predict(fit, type = "link")
  resp_null <- predict(fit, type = "response")
  expect_equal(resp_null, plogis(lp_null), tolerance = 1e-8)
  lp_new <- predict(fit, newdata = x, type = "link")
  expect_equal(unname(lp_null), unname(lp_new), tolerance = 1e-8)
})

test_that("gaussian link == response (identity)", {
  set.seed(4)
  n <- 150
  x <- matrix(runif(n * 3), n, 3)
  y <- 1 + 2 * x[, 1] - x[, 2] + rnorm(n)
  fit <- ares(x, y, nthreads = 2)
  expect_equal(predict(fit, type = "link"),
               predict(fit, type = "response"))
})
