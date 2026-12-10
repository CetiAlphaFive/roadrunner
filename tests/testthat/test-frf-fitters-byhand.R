# The grf-style forests against results computed by hand: with every tree a single leaf
# holding all rows (no subsampling, no honesty, min.node.size = n), each forest's estimate
# at any point is the plain estimate on the whole sample.

nosplit <- function(n) {
  list(num.trees = 4, sample.fraction = 1, honesty = FALSE, min.node.size = n,
       num.threads = 1, seed = 2)
}

test_that("an unsplit quantile forest gives the sample quantiles of Y", {
  set.seed(4)
  n <- 50
  x <- matrix(rnorm(2 * n), n, 2)
  y <- rnorm(n)
  q <- do.call(quantile_frf, c(list(X = x, Y = y, quantiles = c(0.13, 0.57, 0.91)), nosplit(n)))
  p <- predict(q, x[1:3, ])$predictions
  # grf's weighted quantile: the smallest y whose cumulative weight reaches q
  expect_identical(unname(p[2, ]), sort(y)[c(7, 29, 46)])
})

test_that("an unsplit survival forest gives the Kaplan-Meier curve", {
  set.seed(4)
  n <- 50
  x <- matrix(rnorm(2 * n), n, 2)
  tm <- round(rexp(n), 1) + 0.1
  d <- rbinom(n, 1, 0.7)
  s <- do.call(survival_frf, c(list(X = x, Y = tm, D = d), nosplit(n)))
  ft <- s$failure.times
  km <- vapply(ft, function(t) {
    prod(vapply(ft[ft <= t], function(u) 1 - sum(tm == u & d == 1) / sum(tm >= u), 0))
  }, 0)
  expect_equal(predict(s, x[1:2, ])$predictions[1, ], km)
})

test_that("unsplit multi-output, probability and local linear forests", {
  set.seed(4)
  n <- 50
  x <- matrix(rnorm(2 * n), n, 2)
  y <- rnorm(n)
  ym <- cbind(a = y, b = 2 * y + 1)
  m <- do.call(multi_regression_frf, c(list(X = x, Y = ym), nosplit(n)))
  expect_equal(predict(m, x[1:2, ])$predictions[1, ], colMeans(ym))
  pf <- do.call(probability_frf, c(list(X = x, Y = factor(y > 0.3), ci.group.size = 1),
                                   nosplit(n)))
  expect_equal(unname(predict(pf, x[1:2, ])$predictions[1, ]), c(mean(y <= 0.3), mean(y > 0.3)))
  # a local linear forest without penalty on one leaf is least squares on all rows
  l <- do.call(ll_regression_frf, c(list(X = x, Y = y, ci.group.size = 1), nosplit(n)))
  expect_equal(predict(l, x[1:4, ], ll.lambda = 0)$predictions,
               unname(drop(cbind(1, x[1:4, ]) %*% stats::coef(stats::lm(y ~ x)))))
})

test_that("a one-step boosted forest is its first forest", {
  set.seed(4)
  x <- matrix(rnorm(120), 60, 2)
  y <- x[, 1] + rnorm(60)
  b <- boosted_regression_frf(x, y, num.trees = 20, boost.steps = 1, num.threads = 1, seed = 1)
  expect_length(b$forests, 1L)
  expect_identical(b$predictions, b$forests[[1]]$predictions)
  expect_identical(predict(b, x[1:3, ])$predictions,
                   predict(b$forests[[1]], x[1:3, ])$predictions)
})
