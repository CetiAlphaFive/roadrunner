# frf(): loose agreement with ranger's out-of-bag error (same model, different engine).

test_that("regression OOB error is close to ranger's", {
  skip_if_not_installed("ranger")
  set.seed(31)
  n <- 300
  x <- data.frame(a = runif(n), b = runif(n), c = runif(n))
  y <- 10 * sin(pi * x$a * x$b) + 5 * x$c + rnorm(n)
  ours <- frf(x = x, y = y, num.trees = 200, seed = 1, num.threads = 2)$prediction.error
  theirs <- ranger::ranger(x = x, y = y, num.trees = 200, seed = 1,
                           num.threads = 2)$prediction.error
  expect_lt(abs(ours / theirs - 1), 0.25)
})

test_that("classification and probability OOB errors are close to ranger's", {
  skip_if_not_installed("ranger")
  cls <- frf(Species ~ ., data = iris, num.trees = 200, seed = 1, num.threads = 2)
  rcls <- ranger::ranger(Species ~ ., data = iris, num.trees = 200, seed = 1, num.threads = 2)
  expect_lt(abs(cls$prediction.error - rcls$prediction.error), 0.05)
  prb <- frf(Species ~ ., data = iris, num.trees = 200, probability = TRUE, seed = 1,
             num.threads = 2)
  rprb <- ranger::ranger(Species ~ ., data = iris, num.trees = 200, probability = TRUE,
                         seed = 1, num.threads = 2)
  expect_lt(abs(prb$prediction.error - rprb$prediction.error), 0.03)
})

test_that("survival OOB error is close to ranger's", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("survival")
  d <- survival::veteran
  ours <- frf(survival::Surv(time, status) ~ ., data = d, num.trees = 200, seed = 1,
              num.threads = 2)
  theirs <- ranger::ranger(survival::Surv(time, status) ~ ., data = d, num.trees = 200,
                           seed = 1, num.threads = 2)
  expect_lt(abs(ours$prediction.error - theirs$prediction.error), 0.06)
  expect_identical(timepoints(ours), ours$unique.death.times)
})
