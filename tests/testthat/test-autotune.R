# `autotune` is deprecated: it warns and hands over to `tune`.

at_data <- function(n = 120, p = 3) {
  set.seed(20)
  x <- matrix(rnorm(n * p), n, dimnames = list(NULL, letters[seq_len(p)]))
  list(x = x, y = sin(2 * x[, 1]) + 0.5 * x[, 2] + rnorm(n, sd = 0.3))
}

test_that("ares(autotune = TRUE) warns and gives the fit of `tune`", {
  d <- at_data()
  expect_warning(f <- ares(d$x, d$y, autotune = TRUE, autotune.speed = "fast", nfold = 4, seed.cv = 2),
                 "deprecated.*tune = TRUE")
  g <- ares(d$x, d$y, tune = rr_tune_control(folds = 4, seed = 2))
  expect_identical(f$coefficients, g$coefficients)
  expect_s3_class(f$tuning, "rr_tune")
  expect_identical(f$autotune$degree, f$tuning$best$degree)
  expect_identical(f$autotune$grid, f$tuning$trials)
  expect_null(g$autotune)
  expect_no_warning(h <- ares(d$x, d$y, autotune = FALSE))
  expect_null(h$tuning)
  df <- data.frame(d$x, y = d$y)
  expect_warning(f2 <- ares(y ~ ., df, autotune = TRUE, nfold = 4, seed.cv = 2), "deprecated")
  expect_equal(unname(f2$coefficients), unname(f$coefficients))
  # `tune` wins when both are given
  expect_no_warning(b <- ares(d$x, d$y, autotune = TRUE, tune = rr_tune_control(folds = 4, seed = 2)))
  expect_identical(b$coefficients, g$coefficients)
})

test_that("krls(autotune = TRUE) warns and gives the fit of `tune`", {
  d <- at_data()
  old <- function(...) suppressWarnings(krls(d$x, d$y, autotune = TRUE, seed.cv = 2, derivative = FALSE, vcov = FALSE, ...))
  expect_warning(krls(d$x, d$y, autotune = TRUE), "deprecated.*tune = TRUE")
  expect_equal(old()$fitted, krls(d$x, d$y, tune = rr_tune_control(seed = 2), derivative = FALSE, vcov = FALSE)$fitted)
  grid <- c(8, 1, 2, 4)
  f <- old(autotune.grid = grid, autotune.speed = "fast", autotune.nthreads = 1, autotune.warmstart = FALSE)
  expect_true(f$sigma %in% grid)
  expect_true(all(grid %in% f$tuning$trials$sigma))
  p <- old(autotune.grid = c(0.5, 1, 2), whichkernel = "poly2")
  expect_true(p$poly_c %in% c(0.5, 1, 2))
  expect_error(old(autotune.grid = c(-1, 2)), "positive")
  expect_error(old(autotune.grid = c(-1, 2), whichkernel = "poly2"), ">= 0")
  expect_error(old(autotune.grid = 2), "two values")
  expect_error(old(autotune.grid = c(1, NA)), "finite")
  # `subset` is applied before the search
  w <- rep(c(1, 2), 60)
  s <- krls(d$x[1:80, ], d$y[1:80], weights = w[1:80], tune = rr_tune_control(seed = 2), derivative = FALSE, vcov = FALSE)
  expect_equal(old(subset = 1:80, weights = w)$fitted, s$fitted)
})

test_that("bgam() and plda() warn about `autotune` and still follow it", {
  d <- at_data()
  expect_no_warning(b <- bgam(d$x, d$y, seed.cv = 1))
  expect_warning(b1 <- bgam(d$x, d$y, autotune = TRUE, seed.cv = 1), "deprecated.*leave it out")
  expect_identical(b1$mstop, b$mstop)
  expect_warning(b2 <- bgam(d$x, d$y, autotune = FALSE, mstop = 7), "deprecated")
  expect_equal(b2$mstop, 7)
  g <- factor(d$y > 0)
  expect_no_warning(p <- plda(d$x, g))
  expect_warning(p1 <- plda(d$x, g, autotune = TRUE), "deprecated.*leave it out")
  expect_identical(p1$lambda, p$lambda)
  expect_warning(p2 <- plda(d$x, g, autotune = FALSE, lambda = 0.2), "deprecated")
  expect_equal(p2$lambda, 0.2)
})

test_that("meep() tunes ares and krls through `tune`, without a warning", {
  d <- at_data(100)
  run <- function(tune, ...) meep(d$x, d$y, folds = 2, learners = c("ares", "krls", "bgam"), tune = tune, seed = 1, ...)
  expect_no_warning(m <- run("once", krls_args = list(autotune.speed = "fast")))
  expect_s3_class(m$tuning$gaussian$krls, "rr_tune")
  expect_identical(m$frozen_hyperparams$gaussian$ares, m$tuning$gaussian$ares$best)
  expect_true(is.numeric(m$frozen_hyperparams$gaussian$bgam$mstop))
  expect_no_warning(p <- run("per_fold"))
  expect_length(p$fold_failures, 0)
  expect_true(all(is.finite(predict(p, d$x[1:3, ]))))
  expect_no_warning(n <- run("none", bgam_args = list(mstop_max = 30L)))
  expect_null(n$tuning)
  # bgam chooses mstop in each fold with "per_fold", and runs all steps with "none"
  spec <- roadrunner:::.meep_learner_specs(bgam_args = list(mstop_max = 30L), nthreads = 1L)$bgam
  steps <- function(hp) spec$fit(d$x, d$y, "gaussian", NULL, hp)$mstop
  expect_equal(steps(list()), 30)
  expect_equal(steps(list(mstop = 9)), 9)
  expect_equal(steps(list(.choose = TRUE)), bgam(d$x, d$y, mstop_max = 30L, seed.cv = 1)$mstop)
})

test_that("mars_backward_only_cpp matches mars_fit_cpp on the same forward", {
  set.seed(20260510)
  n <- 200; p <- 5
  x <- matrix(stats::runif(n * p), n, p)
  y <- 5 * x[, 1] + 3 * x[, 2] + stats::rnorm(n)
  # Plain forward + GCV-backward.
  fit_full <- roadrunner:::mars_fit_cpp(
    x, y, 2L, 21L, 3, 0.001, 0L, 0L, 1L, 0L, 10L, 1.0,
    21L, 0L, 0L, 1L, 0L, 0L
  )
  # Backward-only on the same dirs/cuts with the same penalty.
  fit_back <- roadrunner:::mars_backward_only_cpp(
    x, y, fit_full$dirs, fit_full$cuts,
    3.0, 21L, 1L, 0L, 0L
  )
  expect_equal(fit_back$rss, fit_full$rss, tolerance = 1e-10)
  expect_equal(fit_back$gcv, fit_full$gcv, tolerance = 1e-10)
  expect_equal(fit_back$selected.terms, fit_full$selected.terms)
  expect_equal(unname(fit_back$coefficients),
               unname(fit_full$coefficients), tolerance = 1e-10)
})
