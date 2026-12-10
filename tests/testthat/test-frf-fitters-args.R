# The grf-style forests (probability_frf(), quantile_frf(), survival_frf(),
# multi_regression_frf(), ll_regression_frf(), boosted_regression_frf()): argument checks.

test_that("the grf-style fitters reject invalid arguments with clear errors", {
  x <- matrix(rnorm(60), 30, 2)
  y <- rnorm(30)
  expect_error(probability_frf(x, as.character(y > 0), num.threads = 1), "must be a factor")
  expect_warning(probability_frf(x, factor(y > 0, levels = c("FALSE", "TRUE", "maybe")),
                                 num.trees = 4, num.threads = 1, seed = 1), "unused levels")
  expect_error(probability_frf(x, factor(y > 0), compute.oob.predictions = NA), "TRUE or FALSE")
  expect_error(quantile_frf(x, y, quantiles = c(0, 0.5), num.threads = 1), "quantiles")
  expect_error(quantile_frf(x, y[-1], num.threads = 1), "one value per row")
  expect_error(quantile_frf(x, replace(y, 1, NA), num.threads = 1), "missing or infinite")
  expect_error(quantile_frf(x, y, regression.splitting = "yes"), "regression.splitting")
  expect_error(survival_frf(x, -abs(y), rep(1, 30), num.threads = 1), "non-negative")
  expect_error(survival_frf(x, abs(y), rep(2, 30), num.threads = 1), "censor values")
  expect_error(survival_frf(x, abs(y), rep(1, 30), failure.times = c(2, 1), num.threads = 1),
               "increasing order")
  expect_error(survival_frf(x, abs(y), rep(0, 30), num.threads = 1), "at least one failure time")
  expect_error(multi_regression_frf(x, y, honesty.fraction = 1, num.threads = 1),
               "honesty.fraction")
  expect_error(multi_regression_frf(x, cbind(y, NA), num.threads = 1), "missing or infinite")
  expect_error(multi_regression_frf(x, y, na.action = "impute", num.threads = 1), "na.action")
  expect_error(ll_regression_frf(replace(x, 1, NA), y, num.threads = 1), "contains at least one NA")
  expect_error(ll_regression_frf(x, y, ll.split.lambda = -1), "Lambda cannot be negative")
  expect_error(ll_regression_frf(x, y, enable.ll.split = TRUE, ll.split.cutoff = 100),
               "LL split cutoff")
  expect_error(ll_regression_frf(x, y, enable.ll.split = TRUE, tune.parameters = "all"),
               "only supported when enable.ll.split = FALSE")
  expect_error(boosted_regression_frf(x, y, boost.error.reduction = 2), "between 0 and 1")
  expect_error(boosted_regression_frf(x, y, boost.max.steps = 0), "boost.max.steps")
})

test_that("the grf-style predict methods check their arguments", {
  set.seed(2)
  x <- matrix(rnorm(80), 40, 2, dimnames = list(NULL, c("a", "b")))
  y <- rnorm(40)
  q <- quantile_frf(x, y, num.trees = 4, num.threads = 1, seed = 1)
  expect_error(predict(q, x, quantiles = 1.5), "quantiles")
  expect_warning(predict(q, x, bogus = 1), "unused argument")
  s <- survival_frf(x, abs(y), rep(1, 40), num.trees = 4, num.threads = 1, seed = 1)
  expect_error(predict(s, x, prediction.times = "time", failure.times = 1),
               "length equal to the number of samples")
  m <- multi_regression_frf(x, y, num.trees = 4, num.threads = 1, seed = 1)
  expect_error(predict(m, x, drop = NA), "drop")
  l <- ll_regression_frf(x, y, num.trees = 4, ci.group.size = 1, num.threads = 1, seed = 1)
  expect_error(predict(l, x, estimate.variance = TRUE), "ci.group.size >= 2")
  expect_error(predict(l, x, linear.correction.variables = 3), "Invalid range")
  p <- probability_frf(x, factor(y > 0), num.trees = 4, compute.oob.predictions = FALSE,
                       num.threads = 1, seed = 1)
  expect_error(predict(p), "no out-of-bag predictions")
  b <- boosted_regression_frf(x, y, num.trees = 4, boost.steps = 1, num.threads = 1, seed = 1)
  expect_error(predict(b, x, boost.predict.steps = 0), "boost.predict.steps")
})
