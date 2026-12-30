# BUG-044: logreg() did not detect separation, and ?predict.logreg named
# "response" as the default type while the code defaults to "link".
#
# On quasi-separated data the fit came back as converged, without a warning,
# with coefficients (-74.8, 18.7) and standard errors near 1e4, although no
# maximum-likelihood estimate exists (dev/lean/core/RR/Logreg/Invariance.lean,
# not_isMLE_of_quasiSep). With complete separation the same happened with
# maxit = 100. The fit now carries $separation and warns once; the numbers it
# returns are unchanged. The rules are in dev/lean/core/RR/Logreg/Separation.lean.

warns <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(expr, warning = function(cnd) {
    msgs <<- c(msgs, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = msgs)
}

test_that("quasi-complete separation is flagged and warned about once", {
  r <- warns(logreg(matrix(c(1, 2, 3, 4, 4, 6, 7, 8)), c(0, 0, 0, 0, 1, 1, 1, 1), nthreads = 1))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "quasi-complete separation suspected")
  f <- r$value
  expect_identical(f$separation, "quasi")
  # the numbers are those returned before the fix
  expect_true(f$converged)
  expect_identical(f$iter, 21L)
  expect_equal(unname(f$coefficients), c(-74.8, 18.7), tolerance = 1e-3)
  expect_gt(min(sqrt(diag(f$vcov))), 5e3)
})

test_that("complete separation is flagged whether or not maxit is reached", {
  x <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8))
  y <- c(0, 0, 0, 0, 1, 1, 1, 1)
  r <- warns(logreg(x, y, nthreads = 1))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "did not converge")
  expect_match(r$warnings, "complete separation")
  expect_false(r$value$converged)
  expect_identical(r$value$separation, "complete")
  r <- warns(logreg(x, y, nthreads = 1, maxit = 100))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "complete separation")
  expect_true(r$value$converged)
  expect_identical(r$value$iter, 28L)
  expect_identical(r$value$separation, "complete")
  # the returned coefficients are themselves a separating direction
  expect_true(all((2 * y - 1) * r$value$linear.predictors > 0))
})

test_that("data with an estimate are not flagged and fit as glm() does", {
  set.seed(44)
  for (b in c(0.5, 2, 8)) {
    x <- matrix(stats::rnorm(500 * 3), 500)
    y <- stats::rbinom(500, 1, stats::plogis(b * x[, 1] - b * x[, 3]))
    r <- warns(logreg(x, y, nthreads = 1))
    expect_length(r$warnings, 0L)
    expect_identical(r$value$separation, "none")
    # glm() warns "fitted probabilities numerically 0 or 1 occurred" at b = 8
    # although the estimate exists; logreg() tests for separation instead
    g <- suppressWarnings(stats::glm(y ~ x, family = stats::binomial()))
    expect_equal(unname(r$value$coefficients), unname(stats::coef(g)), tolerance = 1e-5)
  }
  f <- logreg(vs ~ wt + drat + gear, data = mtcars, nthreads = 1)
  expect_identical(f$separation, "none")
  # the thread count does not change the flag
  x <- cbind(rep(0:1, c(300, 100)), stats::rnorm(400))
  y <- stats::rbinom(400, 1, 0.5)
  y[x[, 1] == 1] <- 1
  f1 <- suppressWarnings(logreg(x, y, nthreads = 1))
  f2 <- suppressWarnings(logreg(x, y, nthreads = 2))
  expect_identical(f1$separation, "quasi")
  expect_identical(f1$separation, f2$separation)
  expect_identical(f1$coefficients, f2$coefficients)
})

test_that("predict.logreg() defaults to the link scale, as documented", {
  f <- logreg(matrix(c(0, 0, 0, 1, 1, 1, 1)), c(1, 0, 0, 1, 1, 1, 0), nthreads = 1)
  nd <- matrix(c(0, 1, 3))
  expect_identical(predict(f, nd), predict(f, nd, type = "link"))
  expect_equal(as.numeric(predict(f, nd)), log(c(1 / 2, 3, 108)), tolerance = 1e-6)
  expect_equal(as.numeric(predict(f, nd, type = "response")), c(1 / 3, 3 / 4, 108 / 109),
               tolerance = 1e-6)
})
