# test-bug-054-ares-shift-origin.R
#
# A comment in src/ares.cpp said MARS is equivariant to shifts of a predictor.
# That holds for hinges (the knots move along) and for a linear term on its
# own, but not for a linear term (auto.linpreds) inside an interaction: the
# linear term is the predictor measured from 0, so its products with other
# terms, and the rows where it is zero, change with the origin. earth behaves
# the same way. Measuring linear factors from the smallest value or from the
# mean of the predictor would make the fit independent of the origin, but
# both fitted worse on the benchmark (see NEWS), so the behaviour is kept and
# documented (?ares, Details). These tests pin down what is documented.
#
# Lean: RR.Ares.Term.eval_lin_shift, Term.eval_lin_parent_shift,
# lin_zero_rows_shift, shift_changes_fit, shift_changes_size (exE, exF).

sim054 <- function(seed, n = 80L) {
  set.seed(seed)
  X <- matrix(round(rnorm(n * 3L), 1), n, 3L)
  y <- 2 * pmax(X[, 1L] - 0.2, 0) + 0.7 * X[, 2L] * (X[, 1L] > 0) + 0.5 * X[, 3L] + rnorm(n, sd = 0.4)
  list(X = X, y = y)
}

test_that("degree 1, or no auto.linpreds: a shift moves the knots and nothing else", {
  sh <- c(-1, 3, 0.5)
  for (seed in 1:10) for (cs in list(list(1L, TRUE), list(2L, FALSE), list(3L, FALSE))) {
    d <- sim054(seed)
    m <- ares(d$X, d$y, degree = cs[[1L]], auto.linpreds = cs[[2L]], fast.k = 0, nthreads = 1L)
    m2 <- ares(sweep(d$X, 2L, sh, "+"), d$y, degree = cs[[1L]], auto.linpreds = cs[[2L]], fast.k = 0, nthreads = 1L)
    expect_identical(unname(m2$dirs), unname(m$dirs))
    hinge <- abs(m$dirs) == 1L
    expect_equal(unname(m2$cuts)[hinge], unname(m$cuts + rep(sh, each = nrow(m$cuts)))[hinge], tolerance = 1e-12)
    expect_equal(unname(m2$fitted.values), unname(m$fitted.values), tolerance = 1e-7)
  }
})

test_that("a rescaling never changes the fit, linear terms in interactions included", {
  sc <- c(3, 0.25, 10)
  for (seed in 1:10) {
    d <- sim054(seed)
    m <- ares(d$X, d$y, degree = 2L, fast.k = 0, nthreads = 1L)
    m2 <- ares(sweep(d$X, 2L, sc, "*"), d$y, degree = 2L, fast.k = 0, nthreads = 1L)
    expect_identical(unname(m2$dirs), unname(m$dirs))
    expect_equal(unname(m2$fitted.values), unname(m$fitted.values), tolerance = 1e-7)
  }
})

test_that("auto.linpreds with degree 2: the fit depends on the origin, as documented", {
  # the worked example proved in Lean (exE, and exF = exE shifted by (2, 1))
  x <- cbind(c(0, 3, 2, 0, 0, 2, 3, 0, 0, 1), c(1, 0, 0, 0, 2, 3, 1, 2, 1, 1))
  y <- c(0, 1, 1, 0, 2, 8, 5, 1, 0, 1)
  fit <- function(x) ares(x, y, degree = 2L, nk = 5L, penalty = 3, minspan = 1L, endspan = 1L,
                          adjust.endspan = 1L, fast.k = 0, nthreads = 1L)
  m <- fit(x); m2 <- fit(sweep(x, 2L, c(2, 1), "+"))
  expect_identical(unname(m$dirs), rbind(c(0L, 0L), c(0L, 2L), c(1L, 2L), c(-1L, 2L)))
  expect_identical(unname(m2$dirs), unname(m$dirs))
  expect_equal(unname(m$cuts[3L, 1L]), 1)
  expect_equal(unname(m2$cuts[3L, 1L]), 3)                  # the knot moved along
  expect_true(all(m2$cuts[, 2L] == 0))                      # the linear term is still x2 from 0
  expect_equal(length(m$selected.terms), 2L)
  expect_equal(length(m2$selected.terms), 3L)               # another model
  expect_gt(max(abs(m$fitted.values - m2$fitted.values)), 0.1)
  # the cause: the interaction columns are products with x2, resp. x2 + 1
  expect_equal(unname(m2$bx[, 3L]), pmax(x[, 1L] - 1, 0) * (x[, 2L] + 1))
  expect_equal(unname(predict(m, x)), unname(m$fitted.values))
})

test_that("earth depends on the origin in the same situation", {
  skip_if_not_installed("earth")
  n_diff <- 0L
  for (seed in 1:20) {
    d <- sim054(seed, 60L)
    colnames(d$X) <- paste0("x", 1:3)
    e1 <- earth::earth(d$X, d$y, degree = 2)
    e2 <- earth::earth(sweep(d$X, 2L, c(-1, 3, 0.5), "+"), d$y, degree = 2)
    n_diff <- n_diff + (max(abs(fitted(e1) - fitted(e2))) > 1e-6)
    f1 <- earth::earth(d$X, d$y, degree = 2, Auto.linpreds = FALSE)
    f2 <- earth::earth(sweep(d$X, 2L, c(-1, 3, 0.5), "+"), d$y, degree = 2, Auto.linpreds = FALSE)
    expect_equal(fitted(f1), fitted(f2), tolerance = 1e-6)
  }
  expect_gt(n_diff, 5L)
})
