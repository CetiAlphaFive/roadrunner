# test-ols-engine.R
# The least-squares engine: the normal-equations route with one refinement
# step for well-conditioned designs, the QR route for the rest, and the same
# result for every thread count.

.ols_design <- function(n, p, kind = "plain", seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  if (kind == "shift") x <- sweep(x, 2, seq(0, 40, length.out = p), "+")
  if (kind == "scale") x <- sweep(x, 2, 10^seq(-4, 4, length.out = p), "*")
  if (kind == "collinear") x[, p] <- x[, 1] + 1e-5 * stats::rnorm(n)
  list(x = x, y = drop(x %*% seq_len(p)) + stats::rnorm(n), w = stats::runif(n, 0.2, 3))
}

test_that("coefficients, residuals and hat values match lm on every kind of design", {
  for (kind in c("plain", "shift", "scale", "collinear")) {
    d <- .ols_design(400L, 5L, kind)
    for (wts in list(NULL, d$w)) {
      fit <- ols(d$x, d$y, weights = wts)
      ref <- if (is.null(wts)) stats::lm(d$y ~ d$x) else stats::lm(d$y ~ d$x, weights = wts)
      tol <- if (kind == "collinear") 1e-5 else 1e-9
      expect_equal(unname(fit$coefficients), unname(stats::coef(ref)), tolerance = tol)
      expect_equal(fit$residuals, unname(stats::residuals(ref)), tolerance = 1e-8)
      expect_equal(fit$hatvalues, unname(stats::hatvalues(ref)), tolerance = 1e-7)
      expect_equal(unname(fit$vcov), unname(stats::vcov(ref)), tolerance = if (kind == "collinear") 1e-4 else 1e-8)
      expect_equal(fit$sigma, summary(ref)$sigma, tolerance = 1e-9)
      expect_identical(fit$rank, 6L)
    }
  }
})

test_that("the engine returns the same fit for every thread count", {
  # Enough rows for several chunks.
  d <- .ols_design(30000L, 6L)
  xi <- cbind(1, d$x)
  for (wts in list(numeric(0), d$w)) {
    one <- ols_fit_cpp(xi, d$y, wts, 1L)
    expect_identical(one, ols_fit_cpp(xi, d$y, wts, 4L))
    expect_identical(one, ols_fit_cpp(xi, d$y, wts, 0L))
  }
  expect_identical(ols(d$x, d$y, nthreads = 1L)$coefficients, ols(d$x, d$y, nthreads = 4L)$coefficients)
  expect_error(ols(d$x, d$y, nthreads = NA), "nthreads")
})

test_that("unit weights and no weights give the same fit", {
  d <- .ols_design(500L, 4L)
  xi <- cbind(1, d$x)
  expect_equal(ols_fit_cpp(xi, d$y, numeric(0), 1L), ols_fit_cpp(xi, d$y, rep(1, 500L), 1L),
               tolerance = 1e-12)
})

test_that("columns in very different units are not mistaken for a deficient design", {
  # ols() compared each pivot with the largest pivot, so a column in small
  # units looked dependent; lm() compares it with the column's own length.
  d <- .ols_design(300L, 4L)
  x <- d$x
  x[, 2] <- x[, 2] * 1e-9
  x[, 4] <- x[, 4] * 1e9
  fit <- ols(x, d$y)
  ref <- stats::lm.fit(cbind(1, x), d$y)
  expect_equal(unname(fit$coefficients), unname(ref$coefficients), tolerance = 1e-8)
  expect_equal(fit$fitted.values, unname(ref$fitted.values), tolerance = 1e-9)
  # Still an error when a column in small units is truly dependent.
  expect_error(ols(cbind(x, x[, 2] * 3), d$y), "rank-deficient")
})

test_that("a rank-deficient design is still an error, and a near-deficient one is fitted", {
  d <- .ols_design(200L, 4L)
  x_dup <- cbind(d$x, d$x[, 1] + d$x[, 2])
  expect_error(ols(x_dup, d$y), "rank-deficient")
  x_const <- cbind(d$x, 3)
  expect_error(ols(x_const, d$y), "rank-deficient")
  # Two columns that differ by one part in 1e5: full rank, far too
  # ill-conditioned for the normal equations.
  x_near <- cbind(d$x, d$x[, 1] + 1e-5 * stats::rnorm(200L))
  fit <- ols(x_near, d$y)
  ref <- stats::lm.fit(cbind(1, x_near), d$y)
  expect_equal(fit$fitted.values, unname(ref$fitted.values), tolerance = 1e-8)
})

test_that("robust covariance matrices match their definition", {
  d <- .ols_design(300L, 3L)
  for (wts in list(NULL, d$w)) {
    fit <- ols(d$x, d$y, weights = wts)
    w <- if (is.null(wts)) rep(1, 300L) else wts
    xw <- fit$X * sqrt(w)
    ew <- fit$residuals * sqrt(w)
    bread <- solve(crossprod(xw))
    h <- rowSums((xw %*% bread) * xw)
    meat <- function(cf) crossprod(xw * (ew * sqrt(cf)))
    expect_equal(unname(.ols_vcov(fit, "HC0")), unname(bread %*% meat(rep(1, 300L)) %*% bread),
                 tolerance = 1e-9)
    expect_equal(unname(.ols_vcov(fit, "HC1")),
                 unname(bread %*% meat(rep(300 / (300 - 4), 300L)) %*% bread), tolerance = 1e-9)
    expect_equal(unname(.ols_vcov(fit, "HC2")), unname(bread %*% meat(1 / (1 - h)) %*% bread),
                 tolerance = 1e-9)
    expect_equal(unname(.ols_vcov(fit, "HC3")), unname(bread %*% meat(1 / (1 - h)^2) %*% bread),
                 tolerance = 1e-9)
  }
})

test_that("the clean-data check of the shared helper keeps its answers", {
  x <- matrix(c(1, 2, 3, 4, 5, 6), 3, 2)
  expect_null(.rr_na_action_x(x, prefix = "t")$na.medians)
  expect_error(.rr_na_action_x(replace(x, 2, Inf), prefix = "t"), "NaN or")
  expect_error(.rr_na_action_x(replace(x, 2, NaN), prefix = "t"), "NaN or")
  expect_warning(r <- .rr_na_action_x(replace(x, 2, NA), prefix = "t"), "median-imputed")
  expect_identical(r$x[2, 1], 2)
  # Finite values whose sum overflows are still clean.
  big <- matrix(c(1e308, 1e308, 1e308, 1), 2, 2)
  expect_identical(.rr_na_action_x(big, prefix = "t")$x, big)
  # The response of a model frame carries no names.
  mf <- stats::model.frame(y ~ a, data.frame(y = c(1.5, 2.5), a = 1:2))
  expect_identical(.rr_model_response(mf), c(1.5, 2.5))
  expect_null(.rr_model_response(stats::model.frame(~ a, data.frame(a = 1:2))))
})
