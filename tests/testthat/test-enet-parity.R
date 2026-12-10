# enet() against glmnet::cv.glmnet(family = "binomial") with the same folds.
# With the convergence threshold at 1e-14 on both sides the two solve the same
# problem to within its convergence error: over 20 random data sets of each
# kind below (p > n, a constant column with weights, perfect separation) the
# largest differences were 6e-15 (relative) in lambda, 6e-6 in a coefficient
# (relative to the larger of 1 and the largest coefficient) and 1.4e-7 in a
# predicted probability, with identical lambda.min and lambda.1se. The
# tolerances leave a margin over those. The data sets are chosen so that no
# early-stopping test along any path (full data or fold) and no lambda.min /
# lambda.1se comparison is within 1e-7 of its threshold, far above the
# convergence error at this threshold.

compare_cv <- function(x, y, foldid, ...) {
  g <- glmnet::cv.glmnet(x, y, family = "binomial", foldid = foldid,
                         control = list(thresh = 1e-14), ...)
  e <- enet(x, y, foldid = foldid, thresh = 1e-14, nthreads = 2, ...)
  expect_identical(length(e$lambda), length(g$lambda))
  expect_lt(max(abs(e$lambda / g$lambda - 1)), 1e-10)
  B <- as.matrix(g$glmnet.fit$beta)
  scale <- max(1, abs(B))
  expect_lt(max(abs(e$beta - B)) / scale, 1e-4)
  expect_lt(max(abs(e$a0 - g$glmnet.fit$a0)) / scale, 1e-4)
  expect_lt(max(abs(e$cvm - g$cvm)), 1e-5)
  expect_identical(e$lambda.min, e$lambda[g$index[1]])
  expect_identical(e$lambda.1se, e$lambda[g$index[2]])
  for (s in c("lambda.min", "lambda.1se")) {
    pg <- predict(g, x, s = s, type = "response")[, 1]
    expect_lt(max(abs(predict(e, x, s = s) - pg)), 1e-6)
  }
  invisible(list(e = e, g = g))
}

test_that("p > n path, CV curve and predictions match cv.glmnet", {
  skip_if_not_installed("glmnet")
  set.seed(1)
  n <- 60
  x <- matrix(rnorm(n * 100), n, 100)
  y <- rbinom(n, 1, plogis(x[, 1] - x[, 2]))
  r <- compare_cv(x, y, rep_len(1:5, n), alpha = 0.5)
  # a lambda between path values is interpolated as glmnet interpolates it
  s <- c(mean(r$e$lambda[3:4]), r$e$lambda[10])
  expect_lt(max(abs(predict(r$e, x, s = s, type = "link") -
                      predict(r$g$glmnet.fit, x, s = s, type = "link"))), 1e-5)
})

test_that("constant columns, weights and no intercept match cv.glmnet", {
  skip_if_not_installed("glmnet")
  set.seed(11)
  n <- 80
  fid <- rep_len(1:4, n)
  # column 7 is constant; column 8 is a rare dummy whose ones all sit in fold
  # 2, so it is constant on the training rows of that fold only
  x <- cbind(matrix(rnorm(n * 6), n, 6), 2, as.numeric(seq_len(n) %in% c(2, 6, 10)))
  y <- rbinom(n, 1, plogis(x[, 1] + x[, 8]))
  r <- compare_cv(x, y, fid, weights = runif(n, 0.5, 2), alpha = 0.3)
  expect_true(all(r$e$beta[7, ] == 0))
  compare_cv(x, y, fid, intercept = FALSE, alpha = 0.7)
})

test_that("perfect separation stops the path as cv.glmnet does", {
  skip_if_not_installed("glmnet")
  set.seed(3)
  n <- 50
  x <- matrix(rnorm(n * 3), n, 3)
  y <- as.numeric(x[, 1] + 0.5 * x[, 2] > 0)
  compare_cv(x, y, rep_len(1:5, n), alpha = 0.5)
  # with a margin between the classes the path stops once 99.9% of the null
  # deviance is explained
  x2 <- matrix(rnorm(n * 3), n, 3)
  y2 <- as.numeric(x2[, 1] > 0)
  x2[, 1] <- x2[, 1] + ifelse(y2 == 1, 1, -1)
  r <- compare_cv(x2, y2, rep_len(1:5, n), alpha = 0.9)
  expect_lt(length(r$e$lambda), 100L)
  expect_gt(max(r$e$dev.ratio), 0.999)
})

test_that("a supplied lambda sequence is used for every fold", {
  skip_if_not_installed("glmnet")
  set.seed(4)
  n <- 90
  x <- matrix(rnorm(n * 8), n, 8)
  y <- rbinom(n, 1, plogis(x[, 2]))
  compare_cv(x, y, rep_len(1:3, n), alpha = 0.5,
             lambda = exp(seq(log(0.2), log(0.002), length.out = 30)))
})
