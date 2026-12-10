# frf's versions of ranger's holdoutRF(), csrf() and hshrink().

test_that("holdoutRF() grows two half-sample forests and averages their importance", {
  expect_error(holdoutRF(Species ~ ., data = iris, case.weights = rep(1, 150)), "case.weights")
  expect_error(holdoutRF(Species ~ ., data = iris, holdout = TRUE), "holdout")
  expect_error(holdoutRF(Species ~ ., data = iris, importance = "impurity"), "importance")
  expect_error(holdoutRF(Species ~ ., data = iris, replace = TRUE), "replace")
  h1 <- holdoutRF(Species ~ ., data = iris, num.trees = 10, seed = 4, num.threads = 1)
  h4 <- holdoutRF(Species ~ ., data = iris, num.trees = 10, seed = 4, num.threads = 4)
  expect_s3_class(h1, "holdoutRF")
  expect_identical(h1$importance.mode, "permutation")
  expect_equal(h1$variable.importance,
               (h1$rf1$variable.importance + h1$rf2$variable.importance) / 2)
  ## the two halves are complementary
  expect_equal(h1$rf1$case.weights + h1$rf2$case.weights, rep(1, 150))
  expect_identical(h1$rf1$forest, h4$rf1$forest)
  expect_identical(h1$variable.importance, h4$variable.importance)
})

test_that("hshrink() with lambda = 0 leaves the predictions and its argument unchanged", {
  rf <- frf(mpg ~ ., data = mtcars, num.trees = 10, node.stats = TRUE, seed = 5,
            num.threads = 1)
  before <- rf
  s0 <- suppressMessages(hshrink(rf, 0))
  expect_identical(rf, before)
  expect_equal(predict(s0, mtcars)$predictions, predict(rf, mtcars)$predictions)
  s5 <- suppressMessages(hshrink(rf, 5))
  expect_false(isTRUE(all.equal(s5$forest$value, rf$forest$value)))
  expect_identical(suppressMessages(hshrink(s5, 0))$forest, s0$forest)
  pr <- frf(Species ~ ., data = iris, probability = TRUE, node.stats = TRUE, num.trees = 10,
            seed = 5, num.threads = 1)
  p <- predict(suppressMessages(hshrink(pr, 3)), iris[c(1, 51, 101), ])$probabilities
  expect_equal(rowSums(p), rep(1, 3))
})

test_that("hshrink() checks its arguments", {
  expect_error(hshrink(list(), 1), "needs an frf fit")
  rf <- frf(mpg ~ ., data = mtcars, num.trees = 5, seed = 5, num.threads = 1)
  expect_error(hshrink(rf, 1), "node.stats=TRUE")
  rf <- frf(mpg ~ ., data = mtcars, num.trees = 5, node.stats = TRUE, seed = 5, num.threads = 1)
  expect_error(hshrink(rf, -1), "non-negative")
  expect_error(hshrink(rf, NA), "'lambda' must be a number")
  cl <- frf(Species ~ ., data = iris, num.trees = 5, node.stats = TRUE, seed = 5,
            num.threads = 1)
  expect_error(hshrink(cl, 1), "probability=TRUE")
})

test_that("csrf() predicts each test row", {
  p <- csrf(mpg ~ ., mtcars[1:25, ], mtcars[26:28, ],
            params1 = list(num.trees = 10, seed = 1, num.threads = 1),
            params2 = list(num.trees = 5, seed = 2, num.threads = 1))
  expect_type(p, "double")
  expect_length(p, 3)
  expect_message(csrf(mpg ~ ., mtcars[1:25, ], mtcars[26, ],
                      params1 = list(num.trees = 5, seed = 1, num.threads = 1),
                      params2 = list(num.trees = 5, seed = 2, num.threads = 1), verbose = TRUE),
                 "test observation 1 of 1")
})
