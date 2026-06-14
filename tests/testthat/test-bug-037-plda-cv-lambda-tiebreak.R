# BUG-037 regression test (plda CV lambda tie-break direction).
#
# MAJOR: .plda_cv() broke ties among equal-minimum CV errors with
#   which(err == min(err), arr.ind = TRUE)[1, ]
# which (because `which` walks column-major and the lambda grid is the row
# index, ascending) selects the SMALLEST lambda among the tied minima. The
# parity oracle PenalizedLDA.cv instead takes the LARGEST (sparsest) lambda
# among ties. Integer misclassification counts on a coarse grid make ties
# pervasive, so roadrunner kept far denser discriminants than the oracle at
# identical CV error — anti-parsimonious, defeating the L1 sparsity objective.
#
# Fix: among the tied minima within the chosen K column, pick the LARGEST
# lambda (sparsest). K selection behavior is unchanged.

test_that(".plda_cv picks the largest lambda among tied-minimum CV errors", {
  # Two-class, well-separated so a wide range of lambdas all achieve zero CV
  # error -> a long run of ties on the misclassification grid.
  set.seed(11)
  n_per <- 40L; p <- 6L
  x <- rbind(matrix(rnorm(n_per * p), n_per, p) + 3,
             matrix(rnorm(n_per * p), n_per, p) - 3)
  yint <- as.integer(rep(c(1L, 2L), each = n_per))
  G <- 2L

  grid <- .plda_lambda_grid(x, yint, G)
  cv <- roadrunner:::.plda_cv(x, yint, G, K = 1L, penalty = "L1",
                              pen_code = 0L, lam2 = 0, nfold = 5L,
                              lambda_grid = grid, maxit = 100L, tol = 1e-6,
                              nthreads = 1L, tune_K = FALSE)

  err <- cv$errors
  tied <- which(err == min(err))
  skip_if(length(tied) < 2L, "no CV ties produced by this DGP")

  # The selected lambda must be the LARGEST among the tied minima, i.e. the
  # last tied grid index, not the first.
  expect_equal(cv$lambda, grid[max(tied)])
  expect_gt(cv$lambda, grid[min(tied)])
})

test_that("tie-break upward yields a sparser discriminant at equal CV error", {
  set.seed(11)
  n_per <- 40L; p <- 6L
  x <- rbind(matrix(rnorm(n_per * p), n_per, p) + 3,
             matrix(rnorm(n_per * p), n_per, p) - 3)
  y <- factor(rep(c("a", "b"), each = n_per))

  fit <- plda(x, y, K = 1L, autotune = TRUE, nfold = 5L)
  nz_chosen <- sum(abs(fit$discrim[, 1]) > 1e-8)

  # A fit forced to the smallest tied lambda would be denser. Confirm the
  # autotuned (largest-tied) fit is no denser than the smallest-lambda fit at
  # the same CV error.
  grid <- fit$cv$grid
  err <- fit$cv$errors
  tied <- which(err == min(err))
  skip_if(length(tied) < 2L, "no CV ties produced by this DGP")
  small_fit <- plda(x, y, lambda = grid[min(tied)], K = 1L, autotune = FALSE)
  nz_small <- sum(abs(small_fit$discrim[, 1]) > 1e-8)
  expect_lte(nz_chosen, nz_small)
})
