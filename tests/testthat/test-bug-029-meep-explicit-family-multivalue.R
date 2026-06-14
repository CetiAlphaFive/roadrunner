# BUG-029 regression test (meep MAJOR M2).
#
# The >2-distinct-value rejection lived ONLY in the auto-detect branch. With an
# EXPLICIT family ("binomial") and a 3-valued vector, meep() skipped the check
# and .meep_to01() mapped the vector to (x == max(unique)) -- silently merging
# two of the three levels into "control". Silent data corruption.
#
# Fix: apply the length(unique(finite)) > 2 rejection to the explicit-family
# path too, for BOTH the outcome `family` and the `treatment_family`.

test_that("explicit treatment_family='binomial' rejects a 3-valued treatment", {
  set.seed(1)
  n <- 60; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- rnorm(n)
  D <- sample(c(0, 1, 2), n, replace = TRUE)   # 3 distinct values

  expect_error(
    meep(X, Y, treatment = D, folds = 3, seed = 1,
         learners = "krls", treatment_family = "binomial", tune = "none"),
    "distinct"
  )
})

test_that("explicit outcome family='binomial' rejects a 3-level outcome", {
  set.seed(2)
  n <- 60; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- sample(c(0, 1, 2), n, replace = TRUE)   # 3 distinct values

  expect_error(
    meep(X, Y, folds = 3, seed = 1,
         learners = "krls", family = "binomial", tune = "none"),
    "distinct"
  )
})

test_that("explicit binomial family still works on genuinely binary input", {
  set.seed(3)
  n <- 120; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- rnorm(n)
  D <- rbinom(n, 1, 0.5)

  expect_no_error(
    meep(X, Y, treatment = D, folds = 3, seed = 1,
         learners = "krls", treatment_family = "binomial",
         tune = "none", calibrate = "none")
  )
})
