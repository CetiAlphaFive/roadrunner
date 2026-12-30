# BUG-047 regression test (v0.0.0.9107).
#
# With approx = "nystrom", krls() ignored `lambda`, `L`, `U`, `tol`,
# `lambda.method = "cv"` and `eigtrunc` without a message: a supplied `lambda`
# was replaced by the searched one, and the documentation said L / U / tol give
# an error. Now `lambda` is used as given, `L`, `U`, `tol` bound and stop the
# leave-one-out search, and the two options the route does not have are errors.
# Calls that supply none of them are unchanged bit for bit.

test_that("approx = 'nystrom' uses a supplied lambda as given", {
  set.seed(47)
  n <- 60
  X <- matrix(rnorm(n * 3), n, 3)
  y <- sin(X[, 1]) + 0.5 * X[, 2] + rnorm(n, sd = 0.2)
  f0 <- krls(X, y, approx = "nystrom", nystrom_m = 10, landmark_seed = 1, sigma = 3)
  f <- krls(X, y, approx = "nystrom", nystrom_m = 10, landmark_seed = 1, sigma = 3,
            lambda = 0.5)
  expect_identical(f$lambda, 0.5)
  expect_false(isTRUE(all.equal(f0$lambda, 0.5)))
  # the fit is ridge regression on the Nystrom features with that penalty
  Xs <- scale(X)
  Z <- f$landmarks
  d2 <- outer(rowSums(Xs^2), rowSums(Z^2), "+") - 2 * Xs %*% t(Z)
  Phi <- exp(-d2 / 3) %*% f$W_eigen$vectors %*% diag(as.numeric(f$Dinvsqrt))
  beta <- solve(crossprod(Phi) + 0.5 * diag(10), crossprod(Phi, as.numeric(scale(y))))
  expect_equal(as.numeric(f$fitted), mean(y) + sd(y) * as.numeric(Phi %*% beta),
               tolerance = 1e-8)
  expect_equal(f$Neffective, sum(diag(Phi %*% solve(crossprod(Phi) + 0.5 * diag(10), t(Phi)))),
               tolerance = 1e-8)
})

test_that("approx = 'nystrom' honours L, U, tol and refuses cv and eigtrunc", {
  set.seed(48)
  n <- 60
  X <- matrix(rnorm(n * 3), n, 3)
  y <- sin(X[, 1]) + 0.5 * X[, 2] + rnorm(n, sd = 0.2)
  nys <- function(...) krls(X, y, approx = "nystrom", nystrom_m = 10, landmark_seed = 1,
                            sigma = 3, ...)
  f0 <- nys()
  g <- nys(L = 3, U = 6)
  expect_true(g$lambda >= 3 && g$lambda <= 6)
  expect_false(isTRUE(all.equal(g$lambda, f0$lambda)))
  expect_false(identical(nys(tol = 0.5)$lambda, f0$lambda))
  expect_error(nys(L = 6, U = 3))
  expect_error(nys(lambda.method = "cv", nfold = 3), "not available with approx = 'nystrom'")
  expect_error(nys(eigtrunc = 0.5), "not available with approx = 'nystrom'")
  # nothing supplied: as before
  expect_identical(nys(lambda = NULL, L = NULL, U = NULL, tol = NULL)$coeffs, f0$coeffs)
})
