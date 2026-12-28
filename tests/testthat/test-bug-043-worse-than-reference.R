# Fits that were far worse than the reference package on real data
# (fixed in 0.0.0.9102).

test_that("bgam() learns a straight line exactly, whatever the distribution of x", {
  set.seed(1)
  n <- 200
  for (x in list(rnorm(n), exp(2 * rnorm(n)), rep(0:3, each = 50))) {
    X <- cbind(a = x)
    y <- 3 * x
    fit <- bgam(X, y, mstop = 300)
    expect_lt(sqrt(mean((predict(fit, X) - y)^2)) / sd(y), 1e-8)
  }
})

test_that("bgam_knot_penalty_cpp leaves polynomials below its order alone", {
  # The coefficients of 1 and x in a B-spline basis are 1 and the Greville
  # abscissae, for any knots.
  for (int in list(1:6 / 7, c(0.01, 0.02, 0.05, 0.3, 0.31, 0.9))) {
    kn <- 5 + 100 * c(rep(0, 4), int, rep(1, 4))
    K <- length(kn) - 4L
    g <- vapply(seq_len(K), \(i) mean(kn[i + 1:3]), 1)
    P <- bgam_knot_penalty_cpp(kn, 3L, 2L)
    expect_lt(max(abs(P %*% cbind(1, g))), 1e-8 * max(abs(P)) * max(g))
    expect_equal(qr(P)$rank, K - 2L)
  }
  # Units and location of x do not matter; inner rows are plain differences.
  kn <- c(rep(0, 4), 1:20, rep(21, 4))
  P <- bgam_knot_penalty_cpp(kn, 3L, 2L)
  expect_equal(bgam_knot_penalty_cpp(1e6 + 1e-3 * kn, 3L, 2L), P, tolerance = 1e-6)
  expect_equal(P[9:16, 9:16], bgam_diff_penalty_cpp(24L, 2L)[9:16, 9:16])
  expect_error(bgam_knot_penalty_cpp(kn, 3L, 4L), "dpen")
  expect_error(bgam_knot_penalty_cpp(rep(1, 9), 3L, 2L), "positive range")
  expect_error(bgam_knot_penalty_cpp(c(0, 0, 0, 0, 1), 3L, 2L), "not enough knots")
  expect_error(bgam_knot_penalty_cpp(c(0, 0, 0, 0, .5, .5, .5, .5, 1, 1, 1, 1), 3L, 2L), "tied")
})

test_that("ares() can use a 0/1 column with few ones or few zeros", {
  set.seed(2)
  n <- 200
  X <- cbind(z = rnorm(n), few = as.numeric(seq_len(n) <= 6),
             most = as.numeric(seq_len(n) > 12 | seq_len(n) <= 6))
  y <- X[, "z"] + 5 * X[, "few"] + 5 * X[, "most"] + rnorm(n, sd = 0.1)
  fit <- ares(X, y)
  expect_true(all(colSums(fit$dirs[fit$selected.terms, ] != 0) > 0))
  expect_lt(sd(y - predict(fit, X)), 0.12)
})

test_that("ares() can put a knot at every value of a column with few values", {
  # With 5 of 60 rows at 1 the old rule excluded a knot at 2.
  x <- rep(1:5, c(5, 13, 14, 14, 14))
  y <- c(0, 9, 9, 9, 9)[x]
  fit <- ares(cbind(x = as.numeric(x)), y)
  expect_true(2 %in% fit$cuts[fit$dirs != 0])
  expect_lt(sqrt(mean((y - predict(fit, cbind(x = as.numeric(x))))^2)), 1e-8)
})

test_that("binomial bgam() heads for the maximum likelihood fit", {
  # Boosting linear base-learners for long enough gives logistic regression.
  set.seed(3)
  n <- 300
  x <- cbind(a = rep(0:1, n / 2), b = rnorm(n))
  y <- rbinom(n, 1, plogis(1.5 * x[, 1] - 2 * x[, 2]))
  X <- x[, 1, drop = FALSE]
  lin <- list(X - mean(X))
  w <- runif(n, 0.5, 2)
  for (wts in list(NULL, w)) {
    ww <- if (is.null(wts)) rep(1, n) else wts
    ref <- suppressWarnings(glm(y ~ X, family = binomial, weights = ww))
    f0 <- unname(coef(ref)[1] + coef(ref)[2] * mean(X))
    fit <- bgam_boost_cpp(y, rep(f0, n), lin, list(matrix(0, 1, 1)), 0, 0.5, 400L, 1L, 1L,
                          w_prior = wts)
    expect_equal(as.numeric(fit$fitted), unname(predict(ref)), tolerance = 1e-6)
  }
  # And the deviance never rises, even with nu = 1.
  fit <- bgam(x, y, family = "binomial", mstop = 100, nu = 1)
  expect_true(all(diff(fit$loss_path) <= 1e-12))
})

test_that("a tuning value the user supplies is used", {
  set.seed(4)
  x <- matrix(rnorm(400), 100, dimnames = list(NULL, letters[1:4]))
  y <- x[, 1] + rnorm(100)
  expect_identical(bgam(x, y, mstop = 37)$mstop, 37L)
  expect_true(suppressWarnings(bgam(x, y, mstop = 37, mstop_max = 50, autotune = TRUE))$mstop %in% (1:5 * 10L))
  cl <- factor(y > 0)
  fit <- plda(x, cl, lambda = 0.123)
  expect_identical(fit$lambda, 0.123)
  expect_null(fit$cv)
  expect_false(is.null(suppressWarnings(plda(x, cl, lambda = 0.123, autotune = TRUE))$cv))
})

test_that("plda() predicts the largest class when no predictor helps", {
  set.seed(5)
  x <- matrix(rnorm(150 * 6), 150)
  y <- factor(rep(c("a", "b"), c(100, 50)))
  fit <- plda(x, y)
  expect_lt(mean(predict(fit, matrix(rnorm(6000), 1000), type = "class") == "b"), 0.05)
})
