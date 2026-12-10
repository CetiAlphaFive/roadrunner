# frf(): a regression stump on six rows, checked against a split search written in R.

test_that("a stump matches the best variance split computed by hand", {
  x <- matrix(c(1, 2, 3, 4, 5, 6), ncol = 1, dimnames = list(NULL, "x"))
  y <- c(2, 4, 3, 8, 7, 9)
  # every split "x <= x[k]" vs "x > x[k]": the decrease in the sum of squares
  sse <- function(v) sum((v - mean(v))^2)
  gain <- vapply(1:5, function(k) sse(y) - sse(y[1:k]) - sse(y[-(1:k)]), 0)
  k <- which.max(gain)
  left <- mean(y[1:k])
  right <- mean(y[-(1:k)])
  fit <- frf(x = x, y = y, num.trees = 1, mtry = 1, max.depth = 1, replace = FALSE,
             sample.fraction = 1, min.node.size = 1, oob.error = FALSE, seed = 1,
             num.threads = 1)
  expect_equal(k, 3L)
  expect_equal(predict(fit, x)$predictions, ifelse(x[, 1] <= k, left, right))
  # the threshold is the midpoint between the two sides (as randomForest)
  expect_equal(fit$forest$value[1], (k + (k + 1)) / 2)
  expect_equal(predict(fit, matrix(c(3.4, 3.6), ncol = 1, dimnames = list(NULL, "x")))$predictions,
               c(left, right))
})
