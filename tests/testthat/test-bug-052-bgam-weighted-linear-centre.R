# test-bug-052-bgam-weighted-linear-centre.R
#
# A linear base-learner (`unpenalized`, or a near-constant predictor) is one
# column, the predictor minus a centre, with no intercept of its own. The
# centre was the unweighted mean of the predictor also in a weighted fit. The
# column then has a nonzero weighted mean, each step along it moves the
# weighted mean of the residuals, and a fit made of linear base-learners
# cannot reach the weighted least-squares fit: it misses by a constant the
# model does not contain. The centre is now the weighted mean.
#
# Lean: RR.Bgam.centre_sum, linear_keeps_mean, spline_keeps_mean;
# RR.Krls.wmean_fiber.

test_that("a weighted fit of linear base-learners converges to weighted least squares", {
  set.seed(1)
  n <- 200
  x <- cbind(a = rexp(n), b = rnorm(n))
  w <- exp(1.5 * x[, 1])
  y <- 1 + 2 * x[, 1] - x[, 2] + rnorm(n)
  fit <- suppressWarnings(bgam(x, y, weights = w, unpenalized = c("a", "b"), mstop = 3000,
                               nu = 1, nthreads = 1))
  wls <- stats::lm(y ~ x, weights = w)
  # was off by up to 8.8, with 13 times the weighted residual sum of squares
  expect_equal(fit$fitted.values, unname(stats::fitted(wls)), tolerance = 1e-8)
  expect_equal(fit$base_learners$a$center, stats::weighted.mean(x[, 1], w), tolerance = 1e-12)
  expect_equal(fit$intercept_value, stats::weighted.mean(y, w), tolerance = 1e-12)
  # new rows are centred the same way
  nd <- cbind(a = c(0, 1, 5), b = c(-1, 0, 2))
  expect_equal(predict(fit, nd), unname(cbind(1, nd) %*% stats::coef(wls))[, 1], tolerance = 1e-8)
  # the weighted mean of the residuals stays zero after every number of steps
  for (m in c(1, 2, 7)) {
    fm <- suppressWarnings(bgam(x, y, weights = w, unpenalized = "a", mstop = m, nthreads = 1))
    expect_lt(abs(sum(w * (y - fm$fitted.values))) / sum(w), 1e-10)
  }
})

test_that("without weights the centre is the plain mean, and integer weights are repeated rows", {
  set.seed(2)
  n <- 90
  x <- cbind(a = rexp(n), b = rnorm(n), c = runif(n))
  y <- 2 * x[, 1] + sin(3 * x[, 2]) + rnorm(n, sd = 0.3)
  f0 <- suppressWarnings(bgam(x, y, unpenalized = "a", mstop = 40, nthreads = 1))
  expect_identical(f0$base_learners$a$center, mean(x[, 1]))
  k <- 1L + rpois(n, 2 * x[, 1])
  rows <- rep(seq_len(n), k)
  fw <- suppressWarnings(bgam(x, y, weights = k, unpenalized = "a", mstop = 40, nthreads = 1))
  fr <- suppressWarnings(bgam(x[rows, ], y[rows], unpenalized = "a", mstop = 40, nthreads = 1))
  expect_equal(fw$base_learners$a$center, fr$base_learners$a$center, tolerance = 1e-12)
  expect_identical(fw$selection_path, fr$selection_path)
  expect_equal(fw$coefficients, fr$coefficients, tolerance = 1e-6)
})
