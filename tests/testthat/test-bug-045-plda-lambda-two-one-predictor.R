# BUG-045: with one predictor, plda(lambda = 2) did not always give zero.
#
# ?plda says that at the top of the default grid (lambda = 2) every coefficient
# is zero and the largest class is predicted, and Lean proves it
# (dev/lean/core/RR/Plda/Step.lean, isStepL1_zero_of_two_le; Rank.lean,
# isStep_zero_of_two_le for the fused penalty). The solver compared the entries
# of B'B beta with the threshold d * lambda / 2. With one predictor the entry
# equals d (Golden.lean, ex1.at_threshold), so at lambda = 2 rounding decided:
# in about a third of data sets the coefficient came back as 1 and all classes
# were predicted. For lambda >= 2 the vectors are now zero by rule, without a
# pass.

test_that("the reported data set: zero coefficient, the largest class predicted", {
  set.seed(1)
  y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
  x <- matrix(rnorm(30) + as.integer(y), 30, 1)
  fit <- plda(x, y, lambda = 2, nthreads = 1L)
  expect_identical(unname(fit$discrim), matrix(0, 1, 2))      # was 1 and -1
  expect_identical(as.character(predict(fit, x)), rep("a", 30))
  expect_equal(unname(predict(fit, x, type = "posterior")),
               matrix(c(15, 9, 6) / 30, 30, 3, byrow = TRUE), tolerance = 1e-12)
})

test_that("one predictor, lambda >= 2: zero in every data set, both penalties", {
  bad <- 0L
  for (seed in 1:300) {
    set.seed(seed)
    y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
    x <- matrix(rnorm(30) + as.integer(y), 30, 1)
    f <- roadrunner:::plda_fit_cpp(x, as.integer(y), 3L, 1L, 2, 0, 0L, 100L, 1e-6, 1L)
    g <- roadrunner:::plda_fit_cpp(x, as.integer(y), 3L, 1L, 2, 0.4, 1L, 100L, 1e-6, 1L)
    if (any(f$discrim != 0) || any(g$discrim != 0)) bad <- bad + 1L
  }
  expect_identical(bad, 0L)                                    # was 116 of 300
})

test_that("a predictor that alone separates the classes is the same equality case", {
  # the leading direction is a coordinate vector, so |B'B beta| = d in one entry
  set.seed(4)
  y <- factor(rep(c("u", "v"), c(12, 8)))
  x <- cbind(rnorm(20) + 3 * as.integer(y), 5, 5)             # two constant columns
  for (lam in c(2, 4)) {
    fit <- plda(x, y, lambda = lam, nthreads = 1L)
    expect_identical(unname(fit$discrim), matrix(0, 3, 1))
    expect_identical(as.character(predict(fit, x)), rep("u", 20))
  }
})

test_that("below 2 nothing changes: the rule starts exactly at 2", {
  set.seed(2)
  y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
  x <- matrix(rnorm(30) + as.integer(y), 30, 1)
  for (lam in c(0.5, 1.9, 2 - 1e-12))
    expect_identical(unname(plda(x, y, lambda = lam, K = 1L, nthreads = 1L)$discrim), matrix(1, 1, 1))
  # cross-validation over the default grid, whose top is exactly 2
  expect_identical(max(roadrunner:::.plda_lambda_grid()), 2)
  fit <- plda(x, y, nfold = 3L, nthreads = 1L)
  expect_lt(fit$lambda, 2)
  expect_identical(fit$cv$errors[length(fit$cv$errors)],
                   mean(y != "a"))                             # the top of the grid predicts the largest class
})

test_that("maxit = 0 still returns the starting direction", {
  set.seed(3)
  y <- factor(rep(c("a", "b", "c"), each = 10))
  x <- matrix(rnorm(90), 30, 3) + as.integer(y)
  f <- roadrunner:::plda_fit_cpp(x, as.integer(y), 3L, 1L, 2, 0, 0L, 0L, 1e-6, 1L)
  expect_equal(sum(f$discrim^2), 1)
})
