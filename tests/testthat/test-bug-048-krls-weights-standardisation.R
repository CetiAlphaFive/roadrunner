# BUG-048 regression test (v0.0.0.9107).
#
# With `weights`, krls() centred and scaled X and y by their unweighted means
# and standard deviations, so the weights were not case weights: a fit with
# weights c(3, 1, ...) was not the fit to the data with the first row repeated
# three times, for any choice of lambda and sigma. The standardisation now uses
# the weights (dev/lean/core/RR/Krls/Weights.lean, `fit_fiber`).

test_that("whole-number weights are numbers of copies", {
  set.seed(48)
  n <- 40
  X <- matrix(rnorm(n * 3), n, 3)
  y <- sin(X[, 1]) + 0.5 * X[, 2]^2 + rnorm(n, sd = 0.2)
  Xn <- matrix(rnorm(30), 10, 3)
  cnt <- c(3, rep(1, n - 1))
  g <- rep(seq_len(n), cnt)
  N <- length(g)
  kap <- N * (n - 1) / (n * (N - 1))
  fr <- krls(X[g, ], y[g], sigma = 3, lambda = 0.4, nthreads = 1)
  fw <- krls(X, y, weights = cnt, sigma = 3 * kap, lambda = 0.4 * n / N, nthreads = 1)
  expect_equal(as.numeric(predict(fw, Xn)$fit), as.numeric(predict(fr, Xn)$fit),
               tolerance = 1e-10)
  expect_equal(as.numeric(fw$fitted), as.numeric(fr$fitted)[!duplicated(g)], tolerance = 1e-10)
  expect_equal(unname(fw$derivatives), unname(fr$derivatives)[!duplicated(g), ],
               tolerance = 1e-8)
  # the means are those of the repeated data
  expect_equal(unname(fw$std$X_means), unname(colMeans(X[g, ])), tolerance = 1e-13)
  expect_equal(fw$std$y_mean, mean(y[g]), tolerance = 1e-13)
  expect_equal(unname(fw$std$X_sds), unname(apply(X[g, ], 2, sd)) / sqrt(kap), tolerance = 1e-13)
})

test_that("weighted fits: scale of the weights, equal weights, predict, bagging", {
  set.seed(49)
  n <- 50
  X <- matrix(rnorm(n * 2), n, 2)
  y <- X[, 1]^2 + rnorm(n, sd = 0.3)
  w <- runif(n, 0.2, 3)
  Xn <- matrix(rnorm(12), 6, 2)
  f <- krls(X, y, weights = w, nthreads = 1)
  f2 <- krls(X, y, weights = 10 * w, nthreads = 1)
  expect_equal(f2$sigma, f$sigma, tolerance = 1e-12)
  expect_equal(as.numeric(predict(f2, Xn)$fit), as.numeric(predict(f, Xn)$fit), tolerance = 1e-6)
  # predict() at the training rows gives the fitted values
  expect_equal(as.numeric(predict(f, X)$fit), as.numeric(f$fitted), tolerance = 1e-10)
  # equal weights: the unweighted fit, and nothing extra stored
  fu <- krls(X, y, nthreads = 1)
  fe <- krls(X, y, weights = rep(1, n), nthreads = 1)
  expect_null(fe$std)
  expect_identical(fe$K, fu$K)
  expect_identical(fe$lambda, fu$lambda)
  expect_equal(as.numeric(fe$fitted), as.numeric(fu$fitted), tolerance = 1e-12)
  # a weighted mean far from the unweighted one: the fit follows the weights
  wh <- ifelse(X[, 1] > 0, 20, 1)
  fh <- krls(X, y, weights = wh, nthreads = 1)
  expect_equal(unname(fh$std$X_means[1]), sum(wh * X[, 1]) / sum(wh), tolerance = 1e-13)
  expect_gt(abs(fh$std$X_means[1] - mean(X[, 1])), 0.3)
  # bagged weighted fits predict with each replicate's own weighted scales
  fb <- krls(X, y, weights = w, n.boot = 3, seed.cv = 1, nthreads = 1)
  expect_true(all(vapply(fb$boot$replicates, function(r) !is.null(r$std), NA)))
  pb <- as.numeric(predict(fb, Xn)$fit)
  one <- function(r) {
    Xs <- sweep(sweep(r$X, 2, r$std$X_means), 2, r$std$X_sds, "/")
    xs <- sweep(sweep(Xn, 2, r$std$X_means), 2, r$std$X_sds, "/")
    K <- exp(-(outer(rowSums(xs^2), rowSums(Xs^2), "+") - 2 * xs %*% t(Xs)) / r$sigma)
    r$std$y_mean + r$std$y_sd * as.numeric(K %*% r$coeffs)
  }
  central <- one(list(X = fb$X, std = fb$std, sigma = fb$sigma, coeffs = fb$coeffs))
  expect_equal(pb, rowMeans(cbind(central, vapply(fb$boot$replicates, one, numeric(6)))),
               tolerance = 1e-9)
  # logistic loss: the columns are standardised with the weights too
  yb <- as.numeric(y > median(y))
  fl <- krls(X, yb, weights = w, loss = "logistic", nthreads = 1)
  expect_equal(unname(fl$std$X_means), unname(colSums(w * X) / sum(w)), tolerance = 1e-13)
  expect_true(all(is.finite(predict(fl, Xn)$fit)))
})

test_that("with weights Looe is sd(y) times the weighted leave-one-out sum of squares", {
  set.seed(50)
  n <- 25
  X <- matrix(rnorm(n * 2), n, 2)
  y <- X[, 1] + rnorm(n, sd = 0.3)
  w <- runif(n, 0.3, 2)
  f <- krls(X, y, weights = w, lambda = 0.3, sigma = 2, nthreads = 1)
  wn <- w / mean(w)
  K <- unname(f$K)
  ys <- (y - f$std$y_mean) / f$std$y_sd
  r <- vapply(seq_len(n), function(i) {
    b <- solve(diag(wn[-i]) %*% K[-i, -i] + 0.3 * diag(n - 1), wn[-i] * ys[-i])
    ys[i] - sum(K[i, -i] * b)
  }, 1)
  expect_equal(f$Looe, f$std$y_sd * sum(wn * r^2), tolerance = 1e-8)
  expect_equal(f$std$y_sd, sqrt(sum(wn * (y - sum(wn * y) / n)^2) / (n - 1)), tolerance = 1e-13)
})
