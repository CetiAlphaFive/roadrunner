# frf(): argument checks.

test_that("frf() rejects invalid arguments with clear errors", {
  x <- matrix(rnorm(40), 20, 2)
  y <- rnorm(20)
  expect_error(frf(x = x, y = y, num.trees = 0, num.threads = 1), "num.trees")
  expect_error(frf(x = x, y = y, mtry = -1, num.threads = 1), "mtry")
  expect_error(frf(x = x, y = y, na.action = "impute", num.threads = 1), "na.action")
  expect_error(frf(x = x, y = y, importance = "gain", num.threads = 1), "importance")
  expect_error(frf(x = x, y = y, splitrule = "gini", num.threads = 1), "classification")
  expect_error(frf(x = x, y = y, seed = 1.5, num.threads = 1), "seed")
  expect_error(frf(x = x, y = y, sample.fraction = 2, replace = FALSE, num.threads = 1),
               "sample.fraction")
  expect_error(frf(x = x, y = y, honesty.fraction = 1, num.threads = 1), "honesty.fraction")
  expect_error(frf(x = x, y = y[-1], num.threads = 1), "different numbers")
  expect_error(frf(x = x, y = replace(y, 2, NA), num.threads = 1), "missing values in y")
  expect_error(frf(num.trees = 10), "formula")
  expect_error(frf(y ~ ., num.threads = 1), "data")
  expect_error(frf(x = x, y = factor(rep("a", 20)), num.threads = 1), "at least 2 levels")
})

test_that("predict.frf() checks its arguments", {
  x <- matrix(rnorm(60), 30, 2, dimnames = list(NULL, c("a", "b")))
  fit <- frf(x = x, y = rnorm(30), num.trees = 5, seed = 1, num.threads = 1)
  expect_error(predict(fit, x, type = "prob"), "classification")
  expect_error(predict(fit, x[, "a", drop = FALSE]), "not found")
  expect_warning(predict(fit, x, bogus = 1), "unused argument")
  expect_error(predict(fit, data = x, newdata = x), "not both")
  nf <- frf(x = x, y = rnorm(30), num.trees = 5, seed = 1, num.threads = 1,
            write.forest = FALSE)
  expect_error(predict(nf, x), "write.forest")
  expect_error(importance(fit), "no variable importance")
})

test_that("forests take their thread count from options(roadrunner.nthreads) when none is given", {
  old <- options(roadrunner.nthreads = 2L)
  on.exit(options(old), add = TRUE)
  expect_identical(roadrunner:::resolve_threads(NULL), 2L)
  # a value in the call wins over the option
  expect_identical(roadrunner:::resolve_threads(1L), 1L)
  f <- frf(mpg ~ ., data = mtcars, num.trees = 5, seed = 1)
  expect_identical(f$num.threads, 2L)
  f1 <- frf(mpg ~ ., data = mtcars, num.trees = 5, seed = 1, num.threads = 1)
  expect_identical(f1$num.threads, 1L)
  expect_identical(f$predictions, f1$predictions)
  # an unset, zero or unusable option falls back to every core
  options(roadrunner.nthreads = NULL)
  all_cores <- roadrunner:::resolve_threads(NULL)
  expect_gte(all_cores, 1L)
  for (bad in list(0L, -1L, NA, "x", c(2L, 3L))) {
    options(roadrunner.nthreads = bad)
    expect_identical(roadrunner:::resolve_threads(NULL), all_cores)
  }
})
