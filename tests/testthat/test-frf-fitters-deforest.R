# deforest() on the multi-output and local linear regression forests.

test_that("deforest() removes trees from the vector-path forests", {
  set.seed(6)
  x <- matrix(rnorm(160), 80, 2)
  y <- cbind(a = x[, 1] + rnorm(80), b = x[, 2] + rnorm(80))
  m <- multi_regression_frf(x, y, num.trees = 20, num.threads = 1, seed = 1)
  expect_warning(d <- deforest(m, 11:20), "not available after deforestation")
  expect_s3_class(d, c("deforest.multi_regression_frf", "multi_regression_frf"), exact = TRUE)
  expect_identical(d$num.trees, 10L)
  expect_true(all(is.na(d$predictions)))
  expect_output(print(d), "deforested")
  # keeping every tree, the recomputed out-of-bag predictions are the stored ones
  d0 <- deforest(m, NULL, warn = FALSE)
  expect_identical(predict(d0)$predictions, predict(m)$predictions)
  expect_identical(predict(d0, x[1:3, ])$predictions, predict(m, x[1:3, ])$predictions)
  expect_error(deforest(m, 1:20, warn = FALSE), "at least one tree")
  expect_error(deforest(m, 21, warn = FALSE), "which.trees")
  l <- ll_regression_frf(x, y[, 1], num.trees = 20, num.threads = 1, seed = 1)
  dl <- deforest(l, 1:4, warn = FALSE)
  expect_s3_class(dl, "deforest.ll_regression_frf")
  expect_identical(dl$num.trees, 16L)
  expect_length(predict(dl, x[1:3, ])$predictions, 3L)
})
