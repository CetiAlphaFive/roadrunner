# The boosted regression forest with honesty, tuning, a fixed seed and clusters.

test_that("boosted_regression_frf() with honesty, tuning, a seed and clusters", {
  set.seed(8)
  n <- 120
  X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, c("age", "income", "score")))
  Y <- X[, 1] + 0.5 * X[, 2]^2 + rnorm(n)
  clusters <- rep(seq_len(n / 6), each = 6)
  model <- boosted_regression_frf(X, Y, honesty = TRUE, tune.parameters = "all", seed = 42,
                                  clusters = clusters, num.trees = 40, num.threads = 2)
  expect_s3_class(model, "boosted_regression_frf")
  expect_type(model$predictions, "double")
  expect_length(model$predictions, n)
  f1 <- model$forests[[1]]
  expect_s3_class(f1, "frf")
  expect_identical(f1$independent.variable.names, colnames(X))
  expect_identical(f1$clusters, clusters)
  expect_false(is.null(f1$tuning.output))
  expect_length(predict(f1, X[1:4, ])$predictions, 4L)
  expect_output(print(model), "Number of forests")
})
