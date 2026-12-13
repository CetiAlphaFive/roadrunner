# test-logreg-engine.R
# The logistic engine: Fisher scoring on chunked sums for well-conditioned
# designs, the QR route for the rest, and the same result for every thread
# count.

.logreg_design <- function(n, p, kind = "plain", seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  eta <- drop(x %*% (seq_len(p) / p)) - 0.3
  if (kind == "shift") x <- sweep(x, 2, seq(0, 30, length.out = p), "+")
  if (kind == "scale") x <- sweep(x, 2, 10^seq(-4, 4, length.out = p), "*")
  if (kind == "collinear") x[, p] <- x[, 1] + 1e-5 * stats::rnorm(n)
  list(x = x, y = stats::rbinom(n, 1, stats::plogis(eta)), w = stats::runif(n, 0.2, 3))
}

test_that("coefficients, deviance and covariance match glm on every kind of design", {
  for (kind in c("plain", "shift", "scale", "collinear")) {
    d <- .logreg_design(500L, 4L, kind)
    for (wts in list(NULL, d$w)) {
      fit <- logreg(d$x, d$y, weights = wts)
      ref <- suppressWarnings(stats::glm(d$y ~ d$x, family = stats::binomial(), weights = wts,
                                         control = stats::glm.control(epsilon = 1e-12)))
      tol <- if (kind == "collinear") 1e-3 else 1e-6
      expect_equal(unname(fit$coefficients), unname(stats::coef(ref)), tolerance = tol)
      expect_equal(fit$deviance, stats::deviance(ref), tolerance = 1e-8)
      expect_equal(fit$fitted.values, unname(stats::fitted(ref)), tolerance = 1e-6)
      if (kind != "collinear")
        expect_equal(unname(fit$vcov), unname(stats::vcov(ref)), tolerance = 1e-5)
      expect_true(fit$converged)
    }
  }
})

test_that("the engine returns the same fit for every thread count", {
  # Enough rows for several chunks.
  d <- .logreg_design(30000L, 6L)
  xi <- cbind(1, d$x)
  for (wts in list(rep(1, 30000L), d$w)) {
    one <- logreg_fit_cpp(xi, as.numeric(d$y), wts, 25L, 1e-8, TRUE, 1L)
    expect_identical(one, logreg_fit_cpp(xi, as.numeric(d$y), wts, 25L, 1e-8, TRUE, 4L))
    expect_identical(one, logreg_fit_cpp(xi, as.numeric(d$y), wts, 25L, 1e-8, TRUE, 0L))
  }
  f1 <- logreg(d$x, d$y, nthreads = 1L)
  f4 <- logreg(d$x, d$y, nthreads = 4L)
  f1$call <- f4$call <- NULL
  expect_identical(f1, f4)
  expect_error(logreg(d$x, d$y, nthreads = NA), "nthreads")
})

test_that("separation and rank deficiency behave as before", {
  d <- .logreg_design(200L, 2L)
  ysep <- as.numeric(d$x[, 1] > 0)
  expect_warning(fs <- logreg(d$x, ysep), "did not converge|separation")
  expect_true(all(fs$fitted.values[ysep == 1] > 0.99))
  expect_error(logreg(cbind(d$x, d$x[, 1] + d$x[, 2]), d$y), "rank-deficient")
  # Columns in very different units are not mistaken for a deficient design.
  x <- d$x
  x[, 1] <- x[, 1] * 1e-9
  fit <- logreg(x, d$y)
  ref <- suppressWarnings(stats::glm.fit(cbind(1, x), d$y, family = stats::binomial()))
  expect_equal(fit$fitted.values, unname(ref$fitted.values), tolerance = 1e-6)
  expect_error(logreg(cbind(x, x[, 1] * 3), d$y), "rank-deficient")
})

test_that("deviance residuals follow their definition", {
  d <- .logreg_design(300L, 3L)
  fit <- logreg(d$x, d$y, weights = d$w)
  mu <- fit$fitted.values
  unit <- -2 * d$w * ifelse(d$y == 1, log(mu), log(1 - mu))
  expect_equal(fit$residuals, sign(d$y - mu) * sqrt(unit), tolerance = 1e-12)
  expect_equal(sum(fit$residuals^2), fit$deviance, tolerance = 1e-10)
})

test_that("bootstrap replicates of ols and logreg do not depend on the thread count", {
  # Few replicates on many rows (threads inside a replicate) and many on few
  # (replicates side by side).
  for (cs in list(c(30000L, 2L), c(400L, 12L))) {
    d <- .logreg_design(cs[1], 5L, seed = 3L)
    yc <- drop(d$x %*% c(1, -1, 0.5, 0, 2)) + stats::rnorm(cs[1])
    o1 <- ols(d$x, yc, weights = d$w, n.boot = cs[2], seed = 5, nthreads = 1L)$boot$coefficients
    l1 <- logreg(d$x, d$y, n.boot = cs[2], seed = 5, nthreads = 1L)$boot$coefficients
    expect_false(anyNA(o1))
    expect_false(anyNA(l1))
    for (th in c(4L, 0L)) {
      expect_identical(o1, ols(d$x, yc, weights = d$w, n.boot = cs[2], seed = 5,
                               nthreads = th)$boot$coefficients)
      expect_identical(l1, logreg(d$x, d$y, n.boot = cs[2], seed = 5,
                                  nthreads = th)$boot$coefficients)
    }
  }
  # A replicate is the fit of its resample: the rows drawn, weighted by how often.
  d <- .logreg_design(300L, 3L, seed = 4L)
  yc <- drop(d$x %*% c(1, -1, 0.5)) + stats::rnorm(300L)
  set.seed(9)
  idx <- sample.int(300L, 300L, replace = TRUE)
  mult <- tabulate(idx, 300L)
  keep <- mult > 0
  xi <- cbind(1, d$x)
  ref <- ols_fit_cpp(xi[keep, ], yc[keep], as.numeric(mult[keep]), 1L)$coefficients
  expect_identical(drop(ols_boot_cpp(xi, yc, rep(1, 300L), idx, 1L, 2L)), drop(ref))
  refl <- logreg_fit_cpp(xi[keep, ], as.numeric(d$y[keep]), as.numeric(mult[keep]), 25L, 1e-8,
                         TRUE, 1L)$coefficients
  expect_identical(drop(logreg_boot_cpp(xi, as.numeric(d$y), rep(1, 300L), idx, 1L, 25L, 1e-8,
                                        TRUE, 2L)), drop(refl))
})
