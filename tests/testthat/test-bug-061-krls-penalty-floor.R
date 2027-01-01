# BUG-061: krls() on a design with few distinct rows (here 11 among 200). The
# lower end of its penalty search was the smallest penalty whose effective
# degrees of freedom stay below a count of large eigenvalues; with 11 nonzero
# eigenvalues, all large, every penalty qualifies, so the search could run to
# 1e-13. There the leave-one-out loss is rounding error and the fit was off by
# 0.24 standard deviations. Found by dev/trust/fuzz.R (seed 90103).

# y is the sum of an effect of x1 and one of x2, much larger when both are 1.
few_rows <- function(seed) {
  n_row <- c(56, 53, 53, 3, 9, 5, 8, 5, 6, 1, 1)
  u <- rep(1:11, n_row)
  x <- cbind(x1 = rep(0:1, c(6, 5)), x2 = c(0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 1),
             a = c(1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0), b = c(0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1))
  m <- c(-0.7, -0.7, -0.7, 3, 2.9, 2.6, 2.6, 2.4, 2.4, 6.7, 6.5)
  set.seed(seed)
  list(x = x[u, ], y = m[u] + rnorm(200))
}

# The ridge fit from the 11 eigenvectors that carry it, free of cancellation.
ridge_fit <- function(fit, y) {
  e <- eigen(fit$K, symmetric = TRUE)
  V <- e$vectors[, 1:11]
  w <- e$values[1:11] / (e$values[1:11] + fit$lambda)
  drop(V %*% (w * crossprod(V, (y - mean(y)) / sd(y)))) * sd(y) + mean(y)
}

test_that("krls() does not choose a penalty at which its fit is rounding error", {
  for (seed in 1:30) {
    d <- few_rows(seed)
    fit <- krls(d$x, d$y, derivative = FALSE, vcov = FALSE)
    expect_lt(max(abs(predict(fit, d$x)$fit - ridge_fit(fit, d$y))), 1e-7 * sd(d$y))
  }
  for (m in c("gcv", "mll", "cv")) {
    fit <- krls(d$x, d$y, lambda.method = m, seed.cv = 1, derivative = FALSE, vcov = FALSE)
    expect_lt(max(abs(predict(fit, d$x)$fit - ridge_fit(fit, d$y))), 1e-7 * sd(d$y))
  }
})

test_that("the lower end of the search is limited only when K is singular", {
  eps <- .Machine$double.eps
  # well conditioned: any penalty is safe, down to interpolation
  expect_identical(.krls_lower_penalty(c(3, 2, 1), 3), eps)
  # two zero eigenvalues: the limit, unless the degrees of freedom ask for more
  expect_equal(.krls_lower_penalty(c(3, 2, 1, 0, -1e-16), 3), 3 * sqrt(eps))
  expect_gt(.krls_lower_penalty(c(3, 2, 1, 0, 0), 2), 0.1)
})
