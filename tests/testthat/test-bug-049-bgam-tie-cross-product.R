# test-bug-049-bgam-tie-cross-product.R
#
# Two identical predictors have equal gains in every step, and the rule is that
# the lower index is kept. For a long gaussian run the engine updates the
# right-hand sides B_k'Wu through stored blocks B_k'WB_j, one block per pair,
# read in either direction. With weights the block was formed as
# (w * B_k) * B_j, so the two directions rounded differently, the two gains
# differed in the last bits and the second copy could win the tie: the
# selection path and the coefficients depended on the route (`gram`), which is
# chosen from the number of steps.
#
# Lean: RR.Bgam.cross_transpose, xty_cross_update, not_isBest_of_eq_of_lt.

test_that("a repeated predictor is never kept on the cross-product route", {
  set.seed(31)
  n <- 40
  x <- matrix(round(rnorm(120), 1), n, 3)
  x[, 3] <- x[, 1]
  y <- round(sin(2 * x[, 1]) + 0.5 * x[, 2]^2 + rnorm(n, sd = 0.3), 2)
  yb <- as.numeric(rnorm(n) > 0.5)
  w <- sample(c(0.5, 1, 1, 2, 3.25), n, TRUE)
  fit <- bgam(x, -2.5 * y + 4, mstop = 30, nknots = 5, lambda_method = "fixed",
              lambda_fixed = 2, weights = w, nthreads = 1)
  expect_false(3L %in% fit$selection_path)          # was selected at step 21
  expect_true(all(fit$coefficients[[3]] == 0))

  # the two routes of the engine take the same steps
  Bs <- lapply(fit$base_learners, function(b) b$B_train)
  Ps <- lapply(fit$base_learners, function(b)
    roadrunner:::bgam_knot_penalty_cpp(b$knots, b$degree, b$dpen))
  eng <- function(gram, mstop) roadrunner:::bgam_boost_cpp(
    -2.5 * y + 4, rep(fit$intercept_value, n), Bs, Ps, rep(2, 3), 0.1, mstop, 0L, 1L,
    w_prior = w / mean(w), gram = gram)
  r0 <- eng(0L, 200L); r1 <- eng(1L, 200L)
  expect_identical(r1$selection_path, r0$selection_path)
  expect_false(2L %in% r1$selection_path)
  expect_equal(r1$fitted, r0$fitted, tolerance = 1e-10)
  expect_equal(r1$beta_list, r0$beta_list, tolerance = 1e-8)
  expect_identical(fit$selection_path, as.integer(r0$selection_path)[1:30] + 1L)
})

test_that("the routes agree for repeated predictors in any position, on any thread count", {
  for (seed in 1:6) {
    set.seed(100 + seed)
    n <- 80; p <- 6
    x <- matrix(rnorm(n * p), n, p)
    x[, 4] <- x[, 2]; x[, 6] <- x[, 1]
    y <- sin(2 * x[, 1]) + x[, 2]^2 + 0.5 * x[, 3] + rnorm(n, sd = 0.4)
    w <- runif(n, 0.2, 3)
    # mstop = 20: B'Wu from the residuals; mstop = 150: cross-product updates
    f20 <- bgam(x, y, mstop = 20, weights = w, nthreads = 1)
    f150 <- bgam(x, y, mstop = 150, weights = w, nthreads = 1)
    f150t <- bgam(x, y, mstop = 150, weights = w, nthreads = 2)
    expect_false(any(c(4L, 6L) %in% f20$selection_path))
    expect_false(any(c(4L, 6L) %in% f150$selection_path), info = seed)
    expect_identical(f150$selection_path[1:20], f20$selection_path)
    expect_identical(f150t$selection_path, f150$selection_path)
    expect_identical(f150t$coefficients, f150$coefficients)
  }
})
