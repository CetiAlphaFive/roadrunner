# BUG-058 regression test (left open by BUG-047; from the Lean specification of krls()).
#
# With approx = "nystrom", krls() returned before `n.boot`, `varmod`, `trace` and an explicit
# `derivative = TRUE` were looked at, and predict() on such a fit ignored `type = "class"` and
# the column names of `newdata`, and answered `se.fit = TRUE` / `interval = "pint"` with a
# message about `vcov` / `varmod` that did not apply. Now:
#   * `n.boot` bags Nystrom fits (the landmarks of the central fit, rows redrawn);
#   * `varmod = "const"` and `interval = "pint"`, `se.fit`, `type = "class"`, the column
#     names of `newdata` and `trace` work as on the exact route;
#   * `derivative = TRUE` given explicitly is an error (the route has no marginal effects);
#   * `$Looe` is returned.
# Calls that use none of them are unchanged bit for bit ($Looe is one more element).
# Lean: a Nystrom fit is kernel ridge on C W^-1 C' (`nys_kernel`, `nys_alpha_dual`,
# `nys_pred` in dev/lean/core/RR/Krls/Nystrom.lean); a bootstrap replicate is that fit on
# the drawn rows; `ridge_loo` is the loss behind `$Looe`.

nys_data <- function(n = 80, seed = 58) {
  set.seed(seed)
  X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  y <- sin(X[, 1]) + 0.5 * X[, 2] + rnorm(n, sd = 0.3)
  Xn <- matrix(rnorm(15 * 3), 15, 3, dimnames = list(NULL, c("a", "b", "c")))
  list(X = X, y = y, Xn = Xn, n = n)
}
gk <- function(A, B, sigma)
  exp(-(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B)) / sigma)

test_that("n.boot bags Nystrom fits: same landmarks, rows redrawn, seeds as documented", {
  d <- nys_data()
  f0 <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3)
  set.seed(99); before <- .Random.seed
  f <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3,
            n.boot = 4, seed.cv = 7)
  expect_identical(.Random.seed, before)        # neither seed touches the caller's stream
  # the central fit is the fit without bagging
  for (nm in names(f0)) if (nm != "call") expect_identical(f[[nm]], f0[[nm]], info = nm)
  expect_identical(f$boot$n.boot, 4L)
  expect_length(f$boot$replicates, 4L)
  # the rows drawn are those of the exact route with the same seed.cv
  fe <- krls(d$X, d$y, sigma = 3, lambda = 0.5, n.boot = 4, seed.cv = 7,
             derivative = FALSE, vcov = FALSE)
  expect_identical(f$boot$idx, fe$boot$idx)
  # same call, same fit; another seed.cv, other samples, same landmarks
  g <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3,
            n.boot = 4, seed.cv = 7)
  expect_identical(g$boot, f$boot)
  h <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3,
            n.boot = 4, seed.cv = 8)
  expect_false(identical(h$boot$idx, f$boot$idx))
  expect_identical(h$landmarks, f$landmarks)

  Z_raw <- roadrunner:::get_landmarks(f)
  for (b in 1:4) {
    R <- f$boot$replicates[[b]]
    idx <- f$boot$idx[[b]]
    Xb <- d$X[idx, ]; yb <- d$y[idx]
    # the replicate's landmarks are the same points, in its own standardised coordinates
    expect_equal(sweep(sweep(R$landmarks, 2, R$X_sds, `*`), 2, R$X_means, `+`),
                 unname(Z_raw), tolerance = 1e-12)
    expect_identical(R$lambda, f$lambda)
    expect_identical(R$sigma, f$sigma)
    # it is kernel ridge on C W^-1 C' of the drawn rows (nys_alpha_dual): alpha = W^-1 C' c
    Xs <- scale(Xb); ys <- as.numeric(scale(yb))
    C <- gk(Xs, R$landmarks, 3); W <- gk(R$landmarks, R$landmarks, 3)
    cc <- solve(C %*% solve(W, t(C)) + f$lambda * diag(d$n), ys)
    expect_equal(as.numeric(R$coeffs), as.numeric(solve(W, crossprod(C, cc))), tolerance = 1e-6)
    # and the Nystrom fit to those rows with those landmarks, sigma and lambda
    fb <- krls(Xb, yb, approx = "nystrom", landmarks = Z_raw, sigma = 3, lambda = f$lambda)
    expect_equal(as.numeric(R$coeffs), as.numeric(fb$coeffs), tolerance = 1e-8)
  }

  # predict(): the mean of the central prediction and those of the replicates
  p <- predict(f, d$Xn)
  byhand <- cbind(predict(f0, d$Xn)$fit, vapply(f$boot$replicates, function(R) {
    Xn <- scale(d$Xn, center = R$X_means, scale = R$X_sds)
    as.numeric(gk(Xn, R$landmarks, 3) %*% as.numeric(R$coeffs)) * R$y_sd + R$y_mean
  }, numeric(nrow(d$Xn))))
  expect_equal(as.numeric(p$fit), rowMeans(byhand), tolerance = 1e-10)
  expect_equal(p$bag_sd, apply(byhand, 1, sd), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(as.numeric(p$fit), as.numeric(predict(f0, d$Xn)$fit))))
  # without newdata: the bag mean at the training rows (as on the exact route, BUG-017)
  expect_equal(as.numeric(predict(f)$fit), as.numeric(predict(f, d$X)$fit), tolerance = 1e-12)
  expect_null(predict(f0, d$Xn)$bag_sd)
  # n.boot = 0 is no bagging
  expect_null(krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5,
                   n.boot = 0)$boot)
})

test_that("varmod, se.fit and prediction intervals work on the Nystrom route", {
  d <- nys_data()
  f <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3,
            varmod = "const")
  expect_identical(f$varmod$type, "const")
  expect_equal(f$varmod$effdf, f$Neffective)
  expect_equal(f$varmod$df, d$n - f$Neffective)
  expect_equal(f$varmod$sigma_hat, sqrt(sum((d$y - f$fitted)^2) / (d$n - f$Neffective)))
  # se.fit: sd(y)^2 k(x, Z) vcov_alpha k(Z, x)
  p <- predict(f, d$Xn, se.fit = TRUE)
  Kz <- gk(scale(d$Xn, center = f$X_means, scale = f$X_sds), f$landmarks, 3)
  V <- sd(d$y)^2 * Kz %*% f$vcov_alpha %*% t(Kz)
  expect_equal(as.numeric(p$se.fit), sqrt(diag(V)), tolerance = 1e-10)
  expect_equal(unname(p$vcov.fit), unname(V), tolerance = 1e-10)
  expect_true(all(p$se.fit > 0))
  # the interval: fit -+ t * sqrt(se^2 + sigma_hat^2)
  pi <- predict(f, d$Xn, interval = "pint", level = 0.9)
  half <- qt(0.95, f$varmod$df) * sqrt(as.numeric(p$se.fit)^2 + f$varmod$sigma_hat^2)
  expect_equal(unname(pi[, "fit"]), as.numeric(p$fit))
  expect_equal(unname(pi[, "upr"] - pi[, "fit"]), half, tolerance = 1e-10)
  expect_equal(unname(pi[, "fit"] - pi[, "lwr"]), half, tolerance = 1e-10)
  # at the training rows, without newdata
  p0 <- predict(f, se.fit = TRUE)
  expect_equal(as.numeric(p0$fit), as.numeric(f$fitted), tolerance = 1e-10)
  expect_equal(p0$se.fit, predict(f, d$X, se.fit = TRUE)$se.fit)
  expect_equal(nrow(predict(f, interval = "pint")), d$n)
  # most training rows are inside their 95% interval
  pin <- predict(f, interval = "pint")
  expect_gt(mean(d$y >= pin[, "lwr"] & d$y <= pin[, "upr"]), 0.85)
  # what is missing is named
  f_nov <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5,
                vcov = FALSE, derivative = FALSE, varmod = "const")
  expect_error(predict(f_nov, d$Xn, se.fit = TRUE), "vcov = TRUE")
  expect_error(predict(f_nov, d$Xn, interval = "pint"), "vcov = TRUE")
  f_nom <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5)
  expect_error(predict(f_nom, d$Xn, interval = "pint"), "varmod = 'const'")
  expect_null(f_nom$varmod)
})

test_that("with every row a landmark the Nystrom route is the exact route, se.fit included", {
  set.seed(3)
  n <- 25
  X <- matrix(rnorm(n * 2), n, 2); y <- X[, 1] - X[, 2]^2 + rnorm(n, sd = 0.3)
  Xn <- matrix(rnorm(12), 6, 2)
  fe <- krls(X, y, sigma = 1, lambda = 0.4, varmod = "const")
  fn <- krls(X, y, sigma = 1, lambda = 0.4, varmod = "const", approx = "nystrom",
             landmarks = seq_len(n), nystrom_eps = 1e-14)
  pe <- predict(fe, Xn, se.fit = TRUE); pn <- predict(fn, Xn, se.fit = TRUE)
  expect_equal(as.numeric(pn$fit), as.numeric(pe$fit), tolerance = 1e-6)
  expect_equal(as.numeric(pn$se.fit), as.numeric(pe$se.fit), tolerance = 1e-5)
  expect_equal(fn$varmod$sigma_hat, fe$varmod$sigma_hat, tolerance = 1e-6)
  expect_equal(unname(predict(fn, Xn, interval = "pint")),
               unname(predict(fe, Xn, interval = "pint")), tolerance = 1e-5)
  expect_equal(fn$Looe, fe$Looe, tolerance = 1e-6)
})

test_that("$Looe of a Nystrom fit is sd(y) times looLoss of kernel ridge on C W^-1 C'", {
  d <- nys_data()
  f <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3)
  Xs <- scale(d$X); ys <- as.numeric(scale(d$y))
  C <- gk(Xs, f$landmarks, 3); W <- gk(f$landmarks, f$landmarks, 3)
  Gi <- solve(C %*% solve(W, t(C)) + f$lambda * diag(d$n))
  expect_equal(f$Looe, sd(d$y) * sum((as.numeric(Gi %*% ys) / diag(Gi))^2), tolerance = 1e-6)
  f2 <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, sigma = 3,
             lambda = 0.7)
  Gi <- solve(C %*% solve(W, t(C)) + 0.7 * diag(d$n))
  expect_equal(f2$Looe, sd(d$y) * sum((as.numeric(Gi %*% ys) / diag(Gi))^2), tolerance = 1e-6)
})

test_that("predict() on a Nystrom fit: type = 'class' and the column names of newdata", {
  d <- nys_data()
  yb <- as.numeric(d$y > median(d$y))
  f <- krls(d$X, yb, approx = "nystrom", nystrom_m = 12, landmark_seed = 5)
  pr <- as.numeric(predict(f, d$Xn, type = "prob")$fit)
  cl <- predict(f, d$Xn, type = "class")$fit
  expect_identical(as.numeric(cl), as.numeric(pr > 0.5))
  expect_true(all(cl %in% c(0, 1)))
  expect_identical(as.numeric(predict(f, type = "class")$fit),
                   as.numeric(predict(f, type = "prob")$fit > 0.5))
  # the same answers as the exact route gives for its own fit
  fe <- krls(d$X, yb)
  expect_identical(as.numeric(predict(fe, d$Xn, type = "class")$fit),
                   as.numeric(predict(fe, d$Xn, type = "prob")$fit > 0.5))
  # columns in another order are put back; other names are an error (as on the exact route)
  p <- predict(f, d$Xn)$fit
  expect_identical(predict(f, d$Xn[, c("c", "a", "b")])$fit, p)
  bad <- d$Xn; colnames(bad) <- c("a", "b", "z")
  expect_error(predict(f, bad), "colnames\\(newdata\\) do not match")
  expect_error(predict(fe, bad), "colnames\\(newdata\\) do not match")
  expect_identical(predict(f, unname(d$Xn))$fit, p)      # no names: by position
  expect_error(predict(f, d$Xn, type = "variance"), "not supported for Nystrom")
})

test_that("derivative and trace on the Nystrom route", {
  d <- nys_data()
  expect_error(krls(d$X, d$y, approx = "nystrom", derivative = TRUE),
               "marginal effects .* are not available with approx = 'nystrom'")
  expect_error(krls(y ~ a + b, data = data.frame(d$X, y = d$y), approx = "nystrom",
                    derivative = TRUE), "not available with approx = 'nystrom'")
  f <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5)
  expect_null(f$derivatives); expect_null(f$avgderivatives)
  g <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5,
            derivative = FALSE, binary = FALSE)
  for (nm in names(f)) if (nm != "call") expect_identical(g[[nm]], f[[nm]], info = nm)
  expect_output(krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5,
                     trace = 2), "Lambda that minimizes Loo-Loss is:")
  expect_silent(krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5))
})

test_that("what the Nystrom route does not have is an error, never ignored", {
  d <- nys_data()
  nys <- function(...) krls(d$X, d$y, approx = "nystrom", nystrom_m = 12, landmark_seed = 5, ...)
  expect_error(nys(weights = rep(1, d$n)), "does not yet support `weights`")
  expect_error(nys(eigtrunc = 0.1), "eigtrunc is not available")
  expect_error(nys(lambda.method = "cv"), "'cv' is not available")
  expect_error(nys(lambda.method = "gcv"), "'gcv' is not supported")
  expect_error(nys(lambda.method = "mll"), "'mll' is not supported")
  expect_error(nys(ard = "cheap"), "incompatible with approx = 'nystrom'")
  expect_error(nys(sigma = c(1, 2, 3)), "per-feature sigma")
  expect_error(nys(whichkernel = "linear"), "incompatible with whichkernel")
  expect_error(krls(d$X, as.numeric(d$y > 0), approx = "nystrom", loss = "logistic"),
               "not supported with approx = 'nystrom'")
})
