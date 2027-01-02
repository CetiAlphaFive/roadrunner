# frf(): loose agreement with recorded out-of-bag errors of ranger 0.16.0 (same model,
# different engine; 200 trees, seed = 1). The numbers were recorded on 2027-01-02 with the
# calls in the comments, so the tests need no other forest package.

test_that("regression OOB error is close to ranger's", {
  set.seed(31)
  n <- 300
  x <- data.frame(a = runif(n), b = runif(n), c = runif(n))
  y <- 10 * sin(pi * x$a * x$b) + 5 * x$c + rnorm(n)
  ours <- frf(x = x, y = y, num.trees = 200, seed = 1, num.threads = 2)$prediction.error
  # ranger(x = x, y = y, num.trees = 200, seed = 1)$prediction.error
  expect_lt(abs(ours / 2.0032537 - 1), 0.25)
})

test_that("classification and probability OOB errors are close to ranger's", {
  cls <- frf(Species ~ ., data = iris, num.trees = 200, seed = 1, num.threads = 2)
  # ranger(Species ~ ., data = iris, num.trees = 200, seed = 1)$prediction.error
  expect_lt(abs(cls$prediction.error - 0.046666667), 0.05)
  prb <- frf(Species ~ ., data = iris, num.trees = 200, probability = TRUE, seed = 1,
             num.threads = 2)
  # the same with probability = TRUE
  expect_lt(abs(prb$prediction.error - 0.034453211), 0.03)
})

test_that("survival OOB error is close to ranger's", {
  skip_if_not_installed("survival")
  ours <- frf(survival::Surv(time, status) ~ ., data = survival::veteran, num.trees = 200,
              seed = 1, num.threads = 2)
  # ranger(Surv(time, status) ~ ., data = veteran, num.trees = 200, seed = 1)$prediction.error
  expect_lt(abs(ours$prediction.error - 0.310995), 0.06)
  expect_identical(timepoints(ours), ours$unique.death.times)
})
