# frf(): a forest does not depend on the number of threads, and survives saveRDS().

test_that("frf() is identical at 1 and 4 threads", {
  set.seed(11)
  x <- data.frame(a = rnorm(120), b = rnorm(120),
                  f = factor(sample(letters[1:4], 120, TRUE)))
  y <- x$a + (x$f %in% c("a", "c")) + rnorm(120)
  fit1 <- frf(x = x, y = y, num.trees = 40, importance = "permutation", seed = 5,
              num.threads = 1)
  fit4 <- frf(x = x, y = y, num.trees = 40, importance = "permutation", seed = 5,
              num.threads = 4)
  expect_identical(fit1$forest, fit4$forest)
  expect_identical(fit1$predictions, fit4$predictions)
  expect_identical(fit1$variable.importance, fit4$variable.importance)
  expect_identical(predict(fit1, x, num.threads = 1)$predictions,
                   predict(fit4, x, num.threads = 4)$predictions)
})

test_that("seed = NULL draws the seed from R's RNG", {
  x <- matrix(rnorm(200), 100, 2)
  y <- factor(x[, 1] + rnorm(100) > 0)
  set.seed(3)
  f1 <- frf(x = x, y = y, num.trees = 20, num.threads = 1)
  set.seed(3)
  f4 <- frf(x = x, y = y, num.trees = 20, num.threads = 4)
  expect_identical(f1$seed, f4$seed)
  expect_identical(f1$forest, f4$forest)
})

test_that("a fit survives a saveRDS() round trip", {
  set.seed(12)
  d <- data.frame(y = rnorm(80), a = rnorm(80), b = runif(80))
  fit <- frf(y ~ log(b) + a, data = d, num.trees = 20, seed = 2, num.threads = 1)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  back <- readRDS(path)
  expect_identical(back$forest, fit$forest)
  expect_identical(predict(back, d)$predictions, predict(fit, d)$predictions)
  expect_identical(predict(back)$predictions, fit$predictions)
  expect_output(print(back), "frf random forest")
})
