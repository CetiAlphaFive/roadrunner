# BUG-025 regression test (bgam, F4).
#
# The binomial boosting path (bgam_boost_cpp / BinomialBoostWorker) used only
# the IRLS working weight w = mu(1-mu) and never the prior weight w_prior:
#   rhs    = B_j' (w * u)          # missing w_prior
#   wrss_j = sum(w * diff^2)       # missing w_prior
# So weighted binomial fits were bit-identical to unweighted, and binomial
# bagging (which encodes bootstrap multiplicity as prior weights) silently
# discarded the resampling -> degenerate subagging.
#
# Fix: fold prior weights into the working weights, w_eff = w_prior * mu(1-mu),
# rhs = B_j'(w_eff * u), wrss = sum(w_eff * diff^2) -- mirroring the gaussian
# path which already applies prior weights.

library(testthat)

test_that("weighted binomial bgam differs from unweighted", {
  set.seed(71)
  n <- 200
  x <- matrix(rnorm(n * 2), n, 2)
  colnames(x) <- c("x1", "x2")
  eta <- 0.8 * x[, 1] - 0.5 * x[, 2]
  y <- rbinom(n, 1, plogis(eta))
  w <- runif(n, 0.2, 3)

  f_un <- bgam(x, y, family = "binomial", autotune = FALSE,
               mstop = 60, nu = 0.1, nknots = 8, degree = 3, nthreads = 1)
  f_w <- bgam(x, y, family = "binomial", autotune = FALSE,
              mstop = 60, nu = 0.1, nknots = 8, degree = 3, nthreads = 1,
              weights = w)

  expect_gt(max(abs(f_un$linear.predictors - f_w$linear.predictors)), 1e-6)
})

test_that("binomial boost engine honors prior weights == row duplication", {
  # Engine-level isolation: the boost loop with w_prior = integer reps must
  # reproduce the same selection path / fit as boosting on the physically
  # duplicated rows, given the SAME basis, F0 and lambda (F0/lambda weighting
  # are separate, out-of-scope MINORs). This pins F4: prior weights enter the
  # working response/weights of the binomial boost.
  set.seed(72)
  n <- 60
  xj <- sort(rnorm(n))
  y <- rbinom(n, 1, plogis(0.9 * xj))
  reps <- sample(1:3, n, replace = TRUE)

  degree <- 3L
  knots <- c(rep(min(xj), degree + 1L),
             as.numeric(stats::quantile(xj, seq(0, 1, length.out = 8)[2:7])),
             rep(max(xj), degree + 1L))
  B <- bgam_bspline_basis_cpp(xj, knots, degree)
  DtD <- bgam_diff_penalty_cpp(B$K, 2L)
  lambda <- 5
  F0 <- 0  # identical link-scale init for both paths

  res_w <- bgam_boost_cpp(
    y = as.numeric(y), F0 = rep(F0, n),
    B_list = list(B$B), Bt_list = list(t(B$B)),
    chol_list = list(matrix(0, 1, 1)), DtD_list = list(DtD),
    lambda_vec = lambda, nu = 0.1, mstop = 40L, family = 1L,
    nthreads = 1L, w_prior = as.numeric(reps)
  )

  # Duplicated rows: same basis evaluated on the duplicated predictor.
  idx <- rep(seq_len(n), reps)
  B_dup <- bgam_bspline_basis_cpp(xj[idx], knots, degree)
  res_dup <- bgam_boost_cpp(
    y = as.numeric(y[idx]), F0 = rep(F0, length(idx)),
    B_list = list(B_dup$B), Bt_list = list(t(B_dup$B)),
    chol_list = list(matrix(0, 1, 1)), DtD_list = list(DtD),
    lambda_vec = lambda, nu = 0.1, mstop = 40L, family = 1L,
    nthreads = 1L
  )

  # Accumulated coefficients (hence link-scale predictions) must match.
  expect_equal(as.numeric(res_w$beta_list[[1]]),
               as.numeric(res_dup$beta_list[[1]]), tolerance = 1e-8)
})

test_that("binomial weighted boost still deterministic across threads", {
  set.seed(73)
  n <- 150
  x <- matrix(rnorm(n * 3), n, 3)
  colnames(x) <- paste0("x", 1:3)
  y <- rbinom(n, 1, plogis(x[, 1] - 0.5 * x[, 2]))
  w <- runif(n, 0.5, 2)

  f1 <- bgam(x, y, family = "binomial", autotune = FALSE, mstop = 40,
             nu = 0.1, nknots = 6, degree = 3, nthreads = 1, weights = w)
  f4 <- bgam(x, y, family = "binomial", autotune = FALSE, mstop = 40,
             nu = 0.1, nknots = 6, degree = 3, nthreads = 4, weights = w)
  expect_identical(f1$linear.predictors, f4$linear.predictors)
})
