# test-bug-040-bgam-cv-weights.R
#
# With autotune = TRUE and prior weights, the cross-validation that chooses
# mstop ignored the weights: the fold models were fitted unweighted and the
# held-out loss was an unweighted mean, so mstop was tuned for a different
# model from the one that was then fitted.

test_that("cross-validation with integer weights equals cross-validation on repeated rows", {
  set.seed(40)
  n <- 150
  xj <- stats::rnorm(n)
  f <- sin(2 * xj)
  reps <- sample(1:3, n, replace = TRUE)
  idx <- rep(seq_len(n), reps)
  fold <- rep_len(1:5, n)
  knots <- c(rep(min(xj), 4L), as.numeric(stats::quantile(xj, c(0.25, 0.5, 0.75))),
             rep(max(xj), 4L))
  b <- bgam_bspline_basis_cpp(xj, knots, 3L)
  pen <- bgam_diff_penalty_cpp(b$K, 2L)
  grid <- c(5L, 15L, 30L)
  for (fam in 0:1) {
    y <- if (fam == 1L) stats::rbinom(n, 1, stats::plogis(f)) else f + stats::rnorm(n)
    f0 <- if (fam == 1L) 0 else mean(y)
    weighted <- bgam_cv_cpp(y, f0, list(b$B), list(pen), 2, 0.1, fam, fold, 5L, grid, 1L,
                            w_prior = as.numeric(reps))
    repeated <- bgam_cv_cpp(y[idx], f0, list(b$B[idx, , drop = FALSE]), list(pen), 2, 0.1, fam,
                            fold[idx], 5L, grid, 1L)
    unweighted <- bgam_cv_cpp(y, f0, list(b$B), list(pen), 2, 0.1, fam, fold, 5L, grid, 1L)
    expect_equal(weighted, repeated, tolerance = 1e-8)
    expect_gt(max(abs(weighted - unweighted)), 1e-4)
  }
})

test_that("bgam() passes the weights to the cross-validation", {
  set.seed(41)
  n <- 200
  x <- matrix(stats::rnorm(n * 3), n, 3)
  y <- sin(2 * x[, 1]) + x[, 2]^2 + stats::rnorm(n)
  w <- ifelse(x[, 1] > 0, 5, 0.2)
  fit_w <- bgam(x, y, weights = w, seed.cv = 1, mstop_max = 60)
  fit_u <- bgam(x, y, seed.cv = 1, mstop_max = 60)
  expect_gt(max(abs(fit_w$cv$cv_loss[1:3] - fit_u$cv$cv_loss[1:3])), 1e-4)
  # Unit weights change nothing.
  fit_c <- bgam(x, y, weights = rep(1, n), seed.cv = 1, mstop_max = 60)
  expect_equal(fit_c$cv$cv_loss, fit_u$cv$cv_loss, tolerance = 1e-8)
  expect_identical(fit_c$mstop, fit_u$mstop)
})
