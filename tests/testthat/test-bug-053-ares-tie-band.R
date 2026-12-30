# test-bug-053-ares-tie-band.R
#
# Candidates of the forward pass whose scores (drops in the residual sum of
# squares) are equal in exact arithmetic came out of the knot scan differing in
# their last digits, and the scores were compared as they were. So rounding,
# not the documented order (lower predictor, smaller knot, earlier parent),
# picked the winner: with a predictor in the data twice in different units the
# first hinge went to the second copy in 20 of 40 data sets, and a response
# exactly linear in a predictor got a hinge pair at an arbitrary knot instead of
# a linear term. Scores within a relative band of the largest now count as
# tied (1e-9 between the knots of one predictor under one parent, 1e-6 between
# the resulting candidates) and the order decides among them.
#
# Lean: RR.Ares.bandBest, bandBest_isSome, bandBest_perm, bandBest_floor,
# bandBest_eq_firstBest, twoStage_eq_flat, chosen_rss; worked example exD.

test_that("a predictor in two units enters through its first column", {
  wrong <- 0L
  for (seed in 1:40) {
    set.seed(seed)
    x1 <- round(rnorm(30), 1)
    X <- cbind(a = x1, b = 0.3 * x1 + 0.1)
    y <- pmax(x1, 0) + rnorm(30, sd = 0.3)
    m <- ares(X, y, fast.k = 0, nthreads = 1L, auto.linpreds = FALSE)
    wrong <- wrong + any(m$dirs[, "b"] != 0)
  }
  expect_identical(wrong, 0L)                       # was 20
})

test_that("copies in other units never enter an additive fit, in any units and order", {
  for (seed in 1:60) {
    set.seed(seed)
    n <- c(30L, 100L, 500L, 3000L)[seed %% 4L + 1L]
    x1 <- if (seed %% 2L) round(rnorm(n), 1) else rnorm(n)
    x3 <- rnorm(n)
    a <- c(0.3, 1e-3, 7, 1000, 1, 1e5)[seed %% 6L + 1L]
    b <- c(0.1, 0, 50, -3, 1e4)[seed %% 5L + 1L]
    X <- cbind(c = x3, a = x1, a2 = a * x1 + b, c2 = 123 * x3 + 5)
    y <- pmax(x1, 0) + sin(x3) + rnorm(n, sd = 0.3)
    for (fk in c(0L, 20L)) {
      m <- ares(X, y, fast.k = fk, nthreads = 1L, auto.linpreds = seed %% 3L == 0L)
      expect_true(all(m$dirs[, c("a2", "c2")] == 0))
      m2 <- ares(X, y, fast.k = fk, nthreads = 3L, auto.linpreds = seed %% 3L == 0L)
      expect_identical(m2$dirs, m$dirs)             # same fit for any number of threads
      expect_identical(m2$cuts, m$cuts)
      expect_identical(m2$coefficients, m$coefficients)
    }
    # with the copies first they are the ones that enter: the rule is the column order
    m3 <- ares(X[, 4:1], y, fast.k = 0L, nthreads = 1L, auto.linpreds = FALSE)
    expect_true(all(m3$dirs[, c("a", "c")] == 0))
    expect_equal(unname(m3$fitted.values),
                 unname(ares(X, y, fast.k = 0L, nthreads = 1L, auto.linpreds = FALSE)$fitted.values),
                 tolerance = 1e-6)
  }
})

test_that("a response exactly linear in a predictor gets the smallest knot, or a linear term", {
  set.seed(1)
  x <- round(rnorm(40), 1)
  X <- cbind(x = x)
  m <- ares(X, 2 * x + 1, auto.linpreds = FALSE, fast.k = 0, nthreads = 1L)
  expect_equal(unname(m$cuts[2L, 1L]), sort(x)[m$endspan + 1L])   # was -0.1, by rounding
  m <- ares(X, 2 * x + 1, fast.k = 0, nthreads = 1L)
  expect_equal(unname(m$dirs[2L, 1L]), 2L)                         # was a hinge pair at -0.1
  expect_equal(unname(coef(m))[1:2], c(1, 2), tolerance = 1e-10)
})

test_that("a fit without near ties is the one of the build before the change", {
  set.seed(42)
  X <- matrix(rnorm(300 * 4), 300, 4)
  y <- pmax(X[, 1], 0) + sin(2 * X[, 2]) + X[, 1] * X[, 3] + rnorm(300, sd = 0.5)
  m <- ares(X, y, degree = 2, nthreads = 1L)
  # numbers of the build before the change, where they were bit-identical
  expect_identical(m$selected.terms, c(1L, 2L, 4L, 5L, 6L, 7L, 9L, 10L, 11L, 12L, 13L, 14L))
  expect_identical(unname(apply(m$dirs, 1L, paste, collapse = "")),
                   c("0000", "1000", "-1000", "-1020", "1020", "0100", "0-100", "0100", "0100", "0100",
                     "2100", "0100", "0100", "1010", "2100"))
  expect_equal(m$rss, 61.668863923259281, tolerance = 1e-12)
  expect_equal(m$gcv, 0.25098486583950136, tolerance = 1e-12)
  expect_equal(sum(m$cuts), 1.2734306328899521, tolerance = 1e-12)
  expect_equal(sum(m$coefficients), 2.4597767378191762, tolerance = 1e-10)
})
