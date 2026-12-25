# enet(family = "gaussian"): the gaussian elastic net, cross-validated on the
# squared error. Parity with glmnet / cv.glmnet(family = "gaussian") (skipped
# without glmnet) with thresh = 1e-14 on both sides; a closed-form ridge check
# that needs no glmnet; determinism, input checks and the print / predict
# wording.

gauss_data <- function(seed = 1, n = 100, p = 8, weights = FALSE) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p)
  y <- x[, 1] - 0.5 * x[, 2] + rnorm(n)
  list(x = x, y = y, w = if (weights) runif(n, 0.5, 2) else NULL,
       foldid = sample(rep_len(1:5, n)))
}

compare_gauss <- function(d, alpha, tol_beta = 1e-5, ...) {
  g <- glmnet::glmnet(d$x, d$y, alpha = alpha, weights = d$w,
                      control = list(thresh = 1e-14), ...)
  cg <- glmnet::cv.glmnet(d$x, d$y, alpha = alpha, weights = d$w, foldid = d$foldid,
                          lambda = g$lambda, control = list(thresh = 1e-14), ...)
  e <- enet(d$x, d$y, family = "gaussian", alpha = alpha, weights = d$w,
            foldid = d$foldid, thresh = 1e-14, nthreads = 2, ...)
  expect_identical(length(e$lambda), length(g$lambda))
  expect_lt(max(abs(e$lambda / g$lambda - 1)), 1e-10)
  expect_equal(e$nulldev, g$nulldev, tolerance = 1e-12)
  # at alpha = 0 glmnet's first solution is essentially null (|beta| ~ 1e-36);
  # enet() solves it exactly (see the closed-form test below)
  k <- seq_along(g$lambda)
  if (alpha == 0) k <- k[-1L]
  B <- as.matrix(g$beta)
  expect_lt(max(abs(e$beta[, k] - B[, k])) / max(1, abs(B)), tol_beta)
  expect_lt(max(abs(e$a0[k] - g$a0[k])) / max(1, abs(B)), tol_beta)
  expect_lt(max(abs(e$dev.ratio[k] - g$dev.ratio[k])), tol_beta)
  expect_lt(max(abs(e$cvm - cg$cvm)), 1e-6 * max(1, max(cg$cvm)))
  expect_lt(max(abs(e$cvsd - cg$cvsd)), 1e-6 * max(1, max(cg$cvsd)))
  expect_identical(e$lambda.min, e$lambda[cg$index[1]])
  expect_identical(e$lambda.1se, e$lambda[cg$index[2]])
  for (s in c("lambda.min", "lambda.1se")) {
    pg <- predict(cg, d$x, s = s)[, 1]
    expect_lt(max(abs(predict(e, d$x, s = s) - pg)), 1e-5)
  }
  invisible(e)
}

test_that("gaussian enet matches glmnet for alpha 0, 0.5 and 1, with and without weights", {
  skip_if_not_installed("glmnet")
  for (w in c(FALSE, TRUE)) for (sd in 1:2) for (a in c(0, 0.5, 1))
    compare_gauss(gauss_data(sd, weights = w), a)
})

test_that("gaussian enet matches glmnet without an intercept and without standardising", {
  skip_if_not_installed("glmnet")
  d <- gauss_data(3, n = 80, p = 10, weights = TRUE)
  d$x <- d$x + 1
  d$y <- d$y + 2
  for (a in c(0, 0.5, 1)) {
    compare_gauss(d, a, tol_beta = 1e-5, intercept = FALSE)
    compare_gauss(d, a, tol_beta = 1e-5, standardize = FALSE)
    compare_gauss(d, a, tol_beta = 1e-5, intercept = FALSE, standardize = FALSE)
  }
})

test_that("gaussian enet with more columns than rows uses the 1e-2 lambda ratio and matches glmnet", {
  skip_if_not_installed("glmnet")
  set.seed(4)
  x <- matrix(rnorm(30 * 50), 30, 50)
  y <- x[, 1] + rnorm(30)
  e <- enet(x, y, family = "gaussian", alpha = 1, seed = 1, nthreads = 1)
  g <- glmnet::glmnet(x, y)
  expect_identical(length(e$lambda), length(g$lambda))
  expect_lt(max(abs(e$lambda / g$lambda - 1)), 1e-10)
  expect_equal(min(e$lambda) / max(e$lambda), 1e-2, tolerance = 1e-10)
})

test_that("gaussian ridge solves the penalised normal equations (no glmnet needed)", {
  d <- gauss_data(5, n = 60, p = 5, weights = TRUE)
  e <- enet(d$x, d$y, family = "gaussian", alpha = 0, weights = d$w,
            foldid = d$foldid, thresh = 1e-14, nthreads = 1)
  wn <- d$w / sum(d$w)
  m <- colSums(wn * d$x)
  s <- sqrt(colSums(wn * sweep(d$x, 2, m)^2))
  z <- sweep(sweep(d$x, 2, m), 2, s, "/")
  yb <- sum(wn * d$y)
  sy <- sqrt(sum(wn * (d$y - yb)^2))
  for (k in c(2L, 20L, 60L)) {
    A <- crossprod(z * wn, z) + diag(e$lambda[k] / sy, 5)
    b <- solve(A, crossprod(z * wn, d$y - yb)) / s
    expect_equal(unname(e$beta[, k]), as.numeric(b), tolerance = 1e-8)
    expect_equal(unname(e$a0[k]), yb - sum(m * b), tolerance = 1e-8)
  }
  # the first ridge lambda is solved, not recorded as the null model
  expect_true(all(e$beta[, 1] != 0))
  expect_gt(e$dev.ratio[1], 0)
})

test_that("gaussian lasso solution satisfies the KKT conditions", {
  d <- gauss_data(6, n = 80, p = 10)
  e <- enet(d$x, d$y, family = "gaussian", alpha = 1, foldid = d$foldid,
            thresh = 1e-14, nthreads = 1)
  wn <- rep(1 / 80, 80)
  m <- colMeans(d$x)
  s <- sqrt(colMeans(sweep(d$x, 2, m)^2))
  z <- sweep(sweep(d$x, 2, m), 2, s, "/")
  for (k in c(10L, 30L, length(e$lambda))) {
    b <- e$beta[, k] * s
    r <- d$y - e$a0[k] - drop(d$x %*% e$beta[, k])
    gr <- colSums(wn * z * r)
    on <- b != 0
    expect_lt(max(abs(gr[on] - e$lambda[k] * sign(b[on]))), 1e-7)
    expect_true(all(abs(gr[!on]) <= e$lambda[k] + 1e-7))
    expect_lt(abs(sum(r)), 1e-8)
  }
})

test_that("a gaussian fit has the documented shape and CV choice", {
  d <- gauss_data(7)
  e <- enet(d$x, d$y, family = "gaussian", foldid = d$foldid, nthreads = 1)
  expect_identical(e$family, "gaussian")
  expect_s3_class(e, "enet")
  expect_identical(names(e)[match("alpha", names(e)) + 1L], "family")
  expect_identical(e$index[["min"]], which.min(e$cvm))
  expect_lte(e$cvm[e$index[["1se"]]], e$cvm[e$index[["min"]]] + e$cvsd[e$index[["min"]]])
  expect_identical(e$cvup, e$cvm + e$cvsd)
  expect_true(all(e$dev.ratio >= 0 & e$dev.ratio <= 1))
  expect_null(e$y.levels)
  # the CV curve is the weighted mean squared error of held-out rows
  lam <- e$lambda[7L]
  err <- numeric(5)
  for (k in 1:5) {
    tr <- d$foldid != k
    ek <- enet(d$x[tr, ], d$y[tr], family = "gaussian", lambda = e$lambda,
               seed = 1, nthreads = 1, foldid = d$foldid[tr], thresh = 1e-7)
    ek <- predict(ek, d$x[!tr, ], s = lam)
    err[k] <- sum((d$y[!tr] - ek)^2)
  }
  expect_equal(e$cvm[7L], sum(err) / 100, tolerance = 1e-6)
})

test_that("gaussian results are byte-identical for any nthreads", {
  d <- gauss_data(8, n = 120, p = 12, weights = TRUE)
  a <- enet(d$x, d$y, family = "gaussian", weights = d$w, foldid = d$foldid, nthreads = 1)
  b <- enet(d$x, d$y, family = "gaussian", weights = d$w, foldid = d$foldid, nthreads = 4)
  a$nthreads_used <- b$nthreads_used <- NULL
  a$call <- b$call <- NULL
  expect_identical(a, b)
})

test_that("a gaussian fit skips constant columns and reports constant y", {
  d <- gauss_data(9, n = 60, p = 4)
  x <- cbind(d$x, 1)
  e <- enet(x, d$y, family = "gaussian", foldid = d$foldid, nthreads = 1)
  expect_true(all(e$beta[5, ] == 0))
  expect_error(enet(d$x, rep(2, 60), family = "gaussian", nthreads = 1), "constant")
  # a fold whose training rows have a constant y
  y <- c(rep(0, 45), rnorm(15))
  fid <- c(rep(2:3, length.out = 45), rep(1L, 15))   # fold 1 holds every varying row
  expect_error(enet(matrix(rnorm(180), 60, 3), y, family = "gaussian", foldid = fid,
                    nthreads = 1), "fold")
})

test_that("gaussian input validation", {
  d <- gauss_data(10)
  expect_error(enet(d$x, factor(rbinom(100, 1, .5)), family = "gaussian"),
               "family = \"gaussian\" needs a numeric y")
  expect_error(enet(d$x, replace(d$y, 3, NA), family = "gaussian"), "NA")
  expect_error(enet(d$x, replace(d$y, 3, Inf), family = "gaussian"), "non-finite")
  expect_error(enet(d$x[1:2, ], d$y[1:2], family = "gaussian"), "at least three")
  expect_error(enet(d$x, d$y, family = "tweedie"), "should be one of")
  # a logical y is taken as 0/1
  yl <- d$y > 0
  e <- enet(d$x, yl, family = "gaussian", foldid = d$foldid, nthreads = 1)
  e2 <- enet(d$x, as.numeric(yl), family = "gaussian", foldid = d$foldid, nthreads = 1)
  expect_identical(e$beta, e2$beta)
  # the binomial error points at the gaussian family, which is also the default
  expect_error(enet(d$x, d$y, family = "binomial"), "\"gaussian\"")
  expect_identical(enet(d$x, d$y, seed = 1)$family, "gaussian")
})

test_that("gaussian predict, print and summary", {
  d <- gauss_data(11)
  e <- enet(d$x, d$y, family = "gaussian", foldid = d$foldid, nthreads = 1)
  p1 <- predict(e, d$x[1:6, ])
  expect_identical(p1, predict(e, d$x[1:6, ], type = "link"))
  expect_equal(unname(p1), unname(e$a0[e$index[["min"]]] +
    drop(d$x[1:6, ] %*% e$beta[, e$index[["min"]]])), tolerance = 1e-12)
  expect_error(predict(e, d$x, type = "class"), "binomial")
  expect_output(print(e), "Elastic-net linear regression, alpha = 0.5")
  expect_output(print(e), "mean squared error")
  expect_output(print(summary(e)), "CV mean squared error")
  expect_identical(summary(e)$family, "gaussian")
})

test_that("gaussian enet via the formula and data-frame interfaces", {
  df <- data.frame(y = mtcars$mpg, mtcars[c("wt", "hp", "qsec")], g = factor(mtcars$cyl))
  e <- enet(y ~ ., data = df, family = "gaussian", seed = 1, nthreads = 1, alpha = 1)
  expect_identical(e$family, "gaussian")
  pr <- predict(e, df[1:4, ])
  expect_length(pr, 4L)
  e2 <- enet(df[-1], df$y, family = "gaussian", seed = 1, nthreads = 1, alpha = 1)
  expect_length(predict(e2, df[1:4, -1]), 4L)
})

test_that("binomial fits are unchanged and old objects without a family act as binomial", {
  set.seed(12)
  x <- matrix(rnorm(200 * 5), 200, 5)
  y <- rbinom(200, 1, plogis(x[, 1]))
  e <- enet(x, y, seed = 1, nthreads = 1)
  expect_identical(e$family, "binomial")
  old <- e
  old$family <- NULL
  expect_identical(predict(old, x[1:5, ]), predict(e, x[1:5, ]))
  expect_identical(capture.output(print(old)), capture.output(print(e)))
  expect_output(print(old), "Elastic-net logistic regression")
  expect_match(capture.output(print(summary(old)))[1L], "logistic")
  expect_error(enet(x, y, family = "binomial", alpha = 2), "alpha")
})
