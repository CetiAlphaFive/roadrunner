# test-bug-051-bgam-weighted-df.R
#
# With lambda_method = "df" the penalty of a base-learner was calibrated on
# the unweighted Gram matrix B'B also when the fit had weights, while the
# steps use B'WB. The smoother a weighted fit applies, B (B'WB + lambda P)^-1
# B'W, then did not have df_target degrees of freedom (far fewer for a
# predictor the weights depend on), and integer weights were not the same as
# repeated rows. The calibration now uses B'WB, as mboost does.
#
# Lean: RR.Bgam.trace_smoother_weighted, df_weightScale, repeated_rows.

smoother_df <- function(fit, j, w) {
  bl <- fit$base_learners[[j]]
  B <- bl$B_train
  P <- roadrunner:::bgam_knot_penalty_cpp(bl$knots, bl$degree, bl$dpen)
  S <- B %*% solve(crossprod(B, w * B) + bl$lambda * P, t(B * w))
  sum(diag(S))
}

test_that("the weighted smoother has df_target degrees of freedom", {
  set.seed(51)
  n <- 300
  x <- matrix(runif(n * 3, -2, 2), n, 3)
  y <- sin(2 * x[, 1]) + rnorm(n, sd = 0.3)
  w <- exp(-1.8 * x[, 1])                      # precision weights that depend on x1
  for (df in c(3, 4, 6)) {
    fit <- bgam(x, y, weights = w, mstop = 5, df_target = df, nthreads = 1)
    for (j in 1:3)
      expect_equal(smoother_df(fit, j, w / mean(w)), df, tolerance = 1e-5)
    # the scale of the weights does not matter
    f2 <- bgam(x, y, weights = 50 * w, mstop = 5, df_target = df, nthreads = 1)
    expect_equal(vapply(f2$base_learners, function(b) b$lambda, 1),
                 vapply(fit$base_learners, function(b) b$lambda, 1), tolerance = 1e-10)
  }
  # without weights: the unweighted smoother, as before
  f0 <- bgam(x, y, mstop = 5, nthreads = 1)
  f1 <- bgam(x, y, mstop = 5, weights = rep(3, n), nthreads = 1)
  expect_equal(smoother_df(f0, 1, rep(1, n)), 4, tolerance = 1e-5)
  expect_equal(f1$base_learners[[1]]$lambda, f0$base_learners[[1]]$lambda, tolerance = 1e-10)
  expect_identical(f1$selection_path, f0$selection_path)
})

test_that("integer weights are repeated rows when lambda is calibrated from df_target", {
  set.seed(52)
  n <- 120
  x <- matrix(runif(n * 3, -2, 2), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  k <- 1L + rpois(n, exp(0.7 * x[, 1]))        # counts that depend on a predictor
  rows <- rep(seq_len(n), k)
  y <- sin(2 * x[, 1]) + 0.5 * x[, 2]^2 + rnorm(n, sd = 0.3)
  yb <- rbinom(n, 1, plogis(2 * sin(2 * x[, 1])))
  newx <- matrix(runif(60, -2.5, 2.5), 20, 3, dimnames = list(NULL, c("a", "b", "c")))
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "gaussian") y else yb
    fw <- bgam(x, yy, family = fam, weights = k, mstop = 60, nthreads = 1)
    fr <- bgam(x[rows, ], yy[rows], family = fam, mstop = 60, nthreads = 1)
    expect_identical(fw$selection_path, fr$selection_path, info = fam)
    expect_equal(vapply(fw$base_learners, function(b) b$lambda, 1) * mean(k),
                 vapply(fr$base_learners, function(b) b$lambda, 1), tolerance = 1e-6)
    expect_equal(fw$coefficients, fr$coefficients, tolerance = 1e-6, info = fam)
    expect_equal(predict(fw, newx), predict(fr, newx), tolerance = 1e-6, info = fam)
    expect_equal(fw$loss_path, fr$loss_path, tolerance = 1e-7, info = fam)
  }
  # a fixed lambda is taken on the scale of weights with mean one: the same fit
  # needs lambda / mean(k)
  fw <- bgam(x, y, weights = k, mstop = 40, lambda_method = "fixed", lambda_fixed = 50 / mean(k),
             nthreads = 1)
  fr <- bgam(x[rows, ], y[rows], mstop = 40, lambda_method = "fixed", lambda_fixed = 50,
             nthreads = 1)
  expect_identical(fw$selection_path, fr$selection_path)
  expect_equal(fw$coefficients, fr$coefficients, tolerance = 1e-8)
})

test_that("a bagged replicate is the fit on its bootstrap sample", {
  set.seed(53)
  n <- 80
  x <- matrix(rnorm(n * 2), n, 2)
  y <- x[, 1]^2 + rnorm(n, sd = 0.3)
  fit <- bgam(x, y, mstop = 30, n.boot = 2, seed = 7, nthreads = 1)
  set.seed(7)
  idx <- sample.int(n, n, replace = TRUE)      # the first resample of the bagging loop
  direct <- bgam(x[sort(idx), ], y[sort(idx)], mstop = 30, nthreads = 1)
  b1 <- fit$boot$fits[[1]]
  expect_identical(b1$selection_path, direct$selection_path)
  expect_equal(predict(b1, x), predict(direct, x), tolerance = 1e-6)
})

test_that("a weighted fit is the weighted fit of mboost with the same definition of df", {
  skip_if_not_installed("mboost")
  set.seed(54)
  n <- 300
  X <- matrix(runif(n * 3, -2, 2), n, 3, dimnames = list(NULL, c("x1", "x2", "x3")))
  y <- sin(2 * X[, 1]) + 0.5 * X[, 2]^2 + rnorm(n, sd = 0.4)
  w <- exp(-1.8 * X[, 1])
  w <- w / mean(w)
  fit <- bgam(X, y, weights = w, mstop = 100, nthreads = 1)
  old <- options(mboost_dftraceS = TRUE)       # df = tr(S), as in bgam()
  on.exit(options(old), add = TRUE)
  bbs <- mboost::bbs
  mb <- mboost::gamboost(
    y ~ bbs(x1, knots = 20, degree = 3, differences = 2) +
      bbs(x2, knots = 20, degree = 3, differences = 2) +
      bbs(x3, knots = 20, degree = 3, differences = 2),
    data = data.frame(y = y, X), weights = w,
    control = mboost::boost_control(mstop = 100, nu = 0.1))
  mb_eta <- predict(mb, type = "link")[, 1]
  # before: correlation 0.96 and a root mean squared difference of 0.27 on such data
  expect_identical(fit$selection_path, as.integer(mboost::selected(mb)))
  expect_equal(fit$linear.predictors, unname(mb_eta), tolerance = 1e-6)
})
