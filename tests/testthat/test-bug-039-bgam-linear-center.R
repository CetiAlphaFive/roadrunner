# test-bug-039-bgam-linear-center.R
#
# A linear base-learner (a predictor named in `unpenalized`, or a
# near-constant one) is fitted on the predictor minus its training mean.
# predict() centred new data by the mean of the NEW rows instead, so the
# contribution of the term depended on which rows were predicted together:
# a single row always got 0.

test_that("a linear term is centred by the training mean at predict", {
  set.seed(39)
  n <- 200
  x <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, c("x1", "x2", "x3")))
  y <- sin(x[, 1]) + 2 * x[, 2] + stats::rnorm(n, sd = 0.2)
  fit <- suppressWarnings(bgam(x, y, autotune = FALSE, mstop = 80, unpenalized = "x2"))
  expect_gt(abs(fit$coefficients$x2), 0.5)
  expect_equal(fit$base_learners$x2$center, mean(x[, "x2"]))
  expect_null(fit$base_learners$x1$center)

  # Predictions of the training rows are the fitted values, whatever rows
  # are predicted together.
  full <- predict(fit, x)
  expect_equal(full, as.numeric(fit$fitted.values), tolerance = 1e-10)
  expect_equal(predict(fit, x[1:7, , drop = FALSE]), full[1:7], tolerance = 1e-10)
  expect_equal(predict(fit, x[42, , drop = FALSE]), full[42], tolerance = 1e-10)
  expect_equal(predict(fit, x[1:7, , drop = FALSE], type = "terms"),
               predict(fit, x, type = "terms")[1:7, , drop = FALSE], tolerance = 1e-10)

  # The term is linear in the predictor with the fitted slope.
  x_lo <- x_hi <- x[1:5, , drop = FALSE]
  x_hi[, "x2"] <- x_lo[, "x2"] + 1
  expect_equal(predict(fit, x_hi) - predict(fit, x_lo),
               rep(as.numeric(fit$coefficients$x2), 5), tolerance = 1e-10)

  # A fit saved before the centre was stored falls back on the stored
  # training column.
  old <- fit
  old$base_learners$x2$center <- NULL
  expect_equal(predict(old, x[42, , drop = FALSE]), full[42], tolerance = 1e-10)
})

test_that("bagged fits with a linear term predict row by row", {
  set.seed(40)
  n <- 120
  x <- matrix(stats::rnorm(n * 2), n, 2, dimnames = list(NULL, c("x1", "x2")))
  y <- x[, 1]^2 + x[, 2] + stats::rnorm(n, sd = 0.2)
  fit <- suppressWarnings(bgam(x, y, autotune = FALSE, mstop = 30, unpenalized = "x2",
                               n.boot = 3, seed = 1))
  full <- predict(fit, x)
  expect_equal(predict(fit, x[5, , drop = FALSE]), full[5], tolerance = 1e-10)
})
