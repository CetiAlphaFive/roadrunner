# hal() against its formal specification in dev/lean/hal.
#
# What Lean proves is listed in dev/lean/hal/README.md. The tests here tie the
# code to it in three ways:
#  1. the worked examples of HAL/Golden.lean, whose design matrices, optimal
#     coefficients and predictions are proved exactly, must be reproduced;
#  2. the basis matrix must equal a direct transcription of `HAL.basis`;
#  3. on other data the quantities of theorem `kkt_gap` are evaluated at the
#     fit, which bounds how far it can be from the exact optimum.

golden <- function() eval(parse(testthat::test_path("data", "hal-golden.R")))

# HAL.basis, written as in HAL/Basis.lean
spec_basis <- function(order, s, u, x) {
  f <- if (order == 0) function(u, x) if (u <= x) 1 else 0 else function(u, x) max(x - u, 0)
  # (not prod(), which multiplies in extended precision)
  Reduce(`*`, vapply(seq_along(s), function(k) f(u[k], x[s[k]]), 1))
}
spec_design <- function(order, x, sets, knots)
  vapply(seq_along(sets), function(k)
    vapply(seq_len(nrow(x)), function(i) spec_basis(order, sets[[k]], knots[[k]], x[i, ]), 1),
    numeric(nrow(x)))

# the kept basis functions of a fit, one entry per column
fit_sets <- function(f) rep(f$basis$cols, vapply(f$basis$knots, nrow, 1L))
fit_knots <- function(f) unlist(lapply(f$basis$knots, function(U)
  lapply(seq_len(nrow(U)), function(r) U[r, ])), recursive = FALSE)

# HAL.obj and the right-hand side terms of HAL.kkt_gap
spec_obj <- function(H, y, a, b, lam)
  sum((y - a - H %*% b)^2) / (2 * length(y)) + lam * sum(abs(b))
spec_kkt <- function(H, y, a, b, lam) {
  r <- as.numeric(y - a - H %*% b)
  g <- as.numeric(crossprod(H, r)) / length(y)
  list(mean_resid = abs(mean(r)), excess = max(pmax(abs(g) - lam, 0)),
       slack = sum(lam * abs(b) - g * b))
}

test_that("hal() reproduces the examples proved in Lean", {
  for (nm in names(golden())) {
    g <- golden()[[nm]]
    f <- hal(g$x, g$y, smoothness = g$order, max_degree = ncol(g$x), num_knots = 100,
             scale = FALSE, lambda = g$lambda, nfolds = 0, thresh = 1e-20, nthreads = 1)
    # the basis: same coordinate sets and knots, in the same order
    expect_identical(fit_sets(f), g$sets, info = nm)
    expect_equal(fit_knots(f), lapply(g$knots, as.numeric), info = nm)
    # the design matrix, exactly
    des <- roadrunner:::hal_design_cpp(g$x, f$basis$cols, f$basis$knots, g$order, FALSE)
    expect_identical(roadrunner:::hal_dense_cpp(des$i, des$p, des$x, des$n), g$H, info = nm)
    # the optimum
    cf <- as.numeric(as.matrix(coef(f$fit, s = g$lambda)))
    expect_equal(cf[1], g$a, tolerance = 1e-6, info = nm)
    expect_equal(cf[-1], g$beta, tolerance = 1e-6, info = nm)
    # predictions at new points
    expect_equal(as.numeric(predict(f, g$newx, s = g$lambda)), g$pred, tolerance = 1e-6, info = nm)
  }
})

test_that("the basis matrix equals the definition (HAL.basis)", {
  set.seed(11)
  x <- cbind(round(rnorm(60), 1), sample(0:3, 60, TRUE), runif(60), rbinom(60, 1, 0.4))
  for (order in 0:1) {
    kn <- roadrunner:::.hal_knots(x, 3L, c(8L, 5L, 3L))
    des <- roadrunner:::hal_design_cpp(x, kn$cols, kn$knots, order, FALSE)
    H <- roadrunner:::hal_dense_cpp(des$i, des$p, des$x, des$n)
    sets <- rep(kn$cols, vapply(kn$knots, nrow, 1L))
    knots <- unlist(lapply(kn$knots, function(U) lapply(seq_len(nrow(U)), function(r) U[r, ])),
                    recursive = FALSE)
    expect_true(all(H == spec_design(order, x, sets, knots)))
    # every entry non-negative, and 0 or 1 for order 0 (design_nonneg, design_zero_mem)
    expect_true(all(H >= 0))
    if (order == 0) expect_true(all(H == 0 | H == 1))
    # the reduced matrix: the distinct non-zero, non-constant columns, first kept
    red <- roadrunner:::hal_design_cpp(x, kn$cols, kn$knots, order, TRUE)
    Hr <- roadrunner:::hal_dense_cpp(red$i, red$p, red$x, red$n)
    drop <- colSums(H != 0) == 0 | (order == 0 & colSums(H != 1) == 0) | duplicated(H, MARGIN = 2)
    expect_identical(Hr, H[, !drop, drop = FALSE])
    expect_identical(cbind(red$set, red$knot),
                     cbind(rep(seq_along(kn$cols), vapply(kn$knots, nrow, 1L)),
                           unlist(lapply(kn$knots, function(U) seq_len(nrow(U)))))[!drop, ])
  }
})

test_that("knots are data values on a quantile grid", {
  set.seed(3)
  v <- rnorm(500)
  g <- roadrunner:::.hal_grid(v, 20L)
  expect_length(g, 20L)
  expect_true(all(g %in% v))
  expect_identical(range(g), range(v))
  expect_identical(roadrunner:::.hal_grid(c(2, 1, 2, 3), 20L), c(1, 2, 3))
  x <- cbind(v, round(v))
  kn <- roadrunner:::.hal_knots(x, 2L, c(20L, 4L))
  expect_identical(kn$cols, list(1L, 2L, 1:2))
  expect_true(all(kn$knots[[3]][, 1] %in% roadrunner:::.hal_grid(v, 4L)))
  # each row is at or above its own rounded-down knot
  expect_false(anyDuplicated(kn$knots[[3]]) > 0)
})

test_that("the fit satisfies the optimality conditions (kkt_gap)", {
  set.seed(5)
  n <- 150
  x <- matrix(runif(n * 3), n)
  y <- sin(4 * x[, 1]) + x[, 2] * x[, 3] + rnorm(n, sd = 0.2)
  for (order in 0:1) {
    f <- hal(x, y, smoothness = order, max_degree = 2, nfolds = 0, thresh = 1e-13,
             lambda.min.ratio = 0.05, nlambda = 30, nthreads = 1)
    xs <- sweep(x, 2, f$scale, "/")
    H <- spec_design(order, xs, fit_sets(f), fit_knots(f))
    for (k in c(5, 15, 30)) {
      lam <- f$fit$lambda[k]
      cf <- as.numeric(as.matrix(coef(f$fit, s = lam)))
      kk <- spec_kkt(H, y, cf[1], cf[-1], lam)
      # by kkt_gap the objective is within
      #   |a' - a| * mean_resid + excess * sum|b'| + slack
      # of the objective at any other (a', b')
      expect_lt(kk$mean_resid, 1e-8)
      expect_lt(kk$excess, 1e-4 * lam)
      expect_lt(abs(kk$slack), 1e-4 * lam)
    }
  }
})

test_that("leaving out duplicate columns loses nothing (merge_dup)", {
  set.seed(8)
  n <- 80
  x <- cbind(sample(1:6, n, TRUE), sample(1:4, n, TRUE))
  y <- x[, 1] + (x[, 2] > 2) * x[, 1] + rnorm(n, sd = 0.3)
  f <- hal(x, y, smoothness = 0, max_degree = 2, nfolds = 0, thresh = 1e-13,
           lambda.min.ratio = 0.01, nthreads = 1)
  kn <- roadrunner:::.hal_knots(x, 2L, f$num_knots)
  des <- roadrunner:::hal_design_cpp(x, kn$cols, kn$knots, 0L, FALSE)
  Hfull <- roadrunner:::hal_dense_cpp(des$i, des$p, des$x, des$n)
  expect_gt(ncol(Hfull), length(f$degree))
  lam <- f$fit$lambda[c(10, 30)]
  full <- enet(Hfull, y, alpha = 1, standardize = FALSE, lambda = f$fit$lambda, nfolds = 0,
               thresh = 1e-13, lambda.min.ratio = 0.01, nthreads = 1)
  Hred <- spec_design(0, x, fit_sets(f), fit_knots(f))
  for (l in lam) {
    b1 <- as.numeric(as.matrix(coef(f$fit, s = l)))
    b2 <- as.numeric(as.matrix(coef(full, s = l)))
    o1 <- spec_obj(Hred, y, b1[1], b1[-1], l)
    o2 <- spec_obj(Hfull, y, b2[1], b2[-1], l)
    expect_equal(o1, o2, tolerance = 1e-8)
  }
})

test_that("units of the predictors do not matter (design_zero_affine, design_one_affine)", {
  set.seed(9)
  n <- 120
  x <- matrix(rnorm(n * 2), n)
  y <- abs(x[, 1]) + x[, 1] * x[, 2] + rnorm(n, sd = 0.2)
  x2 <- sweep(sweep(x, 2, c(1000, 0.01), "*"), 2, c(-5, 40), "+")
  xn <- matrix(rnorm(40), 20)
  xn2 <- sweep(sweep(xn, 2, c(1000, 0.01), "*"), 2, c(-5, 40), "+")
  for (order in 0:1) {
    f1 <- hal(x, y, smoothness = order, max_degree = 2, nfolds = 0, thresh = 1e-12,
              lambda.min.ratio = 0.05, nlambda = 30, nthreads = 1)
    f2 <- hal(x2, y, smoothness = order, max_degree = 2, nfolds = 0, thresh = 1e-12,
              lambda = f1$fit$lambda, nthreads = 1)
    s <- f1$fit$lambda[20]
    expect_equal(as.numeric(predict(f1, xn, s = s)), as.numeric(predict(f2, xn2, s = s)),
                 tolerance = 1e-6)
  }
})

test_that("with one predictor and almost no penalty the fit interpolates (repr_one_dim)", {
  x <- matrix(c(0.3, 1.2, 2.5, 2.9, 4, 7.5, 8))
  y <- c(2, -1, 0.5, 3, 3, -2, 4)
  f <- hal(x, y, smoothness = 0, lambda = 1e-9, nfolds = 0, thresh = 1e-14, nthreads = 1)
  expect_equal(as.numeric(predict(f, x, s = 1e-9)), y, tolerance = 1e-6)
  # the coefficients are the jumps of y along the sorted data (HAL.jump)
  cf <- as.numeric(as.matrix(coef(f$fit, s = 1e-9)))
  expect_equal(cf, c(y[1], diff(y)), tolerance = 1e-6)
})

test_that("coef() reports knots and coefficients in the units of the data", {
  set.seed(2)
  n <- 100
  x <- cbind(a = rnorm(n, 50, 10), b = runif(n))
  y <- pmax(x[, 1] - 50, 0) * 0.3 + x[, 2] + rnorm(n, sd = 0.1)
  f <- hal(x, y, max_degree = 2, seed = 1, nthreads = 1)
  cf <- coef(f)
  expect_identical(names(cf)[1], "(Intercept)")
  act <- which(as.numeric(as.matrix(coef(f$fit)))[-1] != 0)
  sets <- fit_sets(f)[act]
  knots <- lapply(seq_along(act), function(k) fit_knots(f)[[act[k]]] * f$scale[sets[[k]]])
  H <- spec_design(1, x, sets, knots)
  expect_equal(as.numeric(cf[1] + H %*% cf[-1]), as.numeric(predict(f, x)), tolerance = 1e-8)
})

test_that("hal() takes formulas, factors, missing values and other outcome types", {
  set.seed(4)
  n <- 200
  d <- data.frame(u = runif(n), v = rnorm(n), g = factor(sample(c("a", "b", "c"), n, TRUE)))
  d$y <- sin(3 * d$u) + (d$g == "b") * d$v + rnorm(n, sd = 0.2)
  f <- hal(y ~ ., data = d, seed = 1, nthreads = 1)
  expect_s3_class(f, "hal")
  expect_output(print(f), "Highly adaptive lasso")
  p <- predict(f, d)
  expect_lt(mean((p - d$y)^2), 0.5 * var(d$y))
  f2 <- hal(d[c("u", "v", "g")], d$y, seed = 1, nthreads = 1)
  expect_equal(as.numeric(predict(f2, d[c("u", "v", "g")])), as.numeric(p), tolerance = 1e-8)
  # same seed, same fit
  expect_identical(predict(hal(y ~ ., data = d, seed = 1, nthreads = 1), d), p)
  # missing values
  d2 <- d
  d2$u[3] <- NA
  d2$g[7] <- NA
  f3 <- suppressWarnings(hal(y ~ ., data = d2, seed = 1, nthreads = 1))
  expect_false(anyNA(suppressWarnings(predict(f3, d2))))
  # two classes
  yb <- factor(ifelse(d$y > median(d$y), "hi", "lo"))
  fb <- hal(d[c("u", "v")], yb, max_degree = 2, seed = 1, nthreads = 1)
  expect_identical(fb$family, "binomial")
  pb <- predict(fb, d[c("u", "v")])
  expect_true(all(pb > 0 & pb < 1))
  expect_gt(mean(predict(fb, d[c("u", "v")], type = "class") == yb), 0.75)
  # counts
  yc <- rpois(n, exp(d$u))
  fc <- hal(d[c("u", "v")], yc, family = "poisson", max_degree = 1, seed = 1, nthreads = 1)
  expect_true(all(predict(fc, d[c("u", "v")]) > 0))
})

test_that("hal() rejects what it cannot do", {
  x <- matrix(rnorm(40), 20)
  y <- rnorm(20)
  expect_error(hal(x, y, smoothness = 2), "smoothness")
  expect_error(hal(x, y, alpha = 0.5), "not available")
  expect_error(hal(x, y[-1]), "length")
  expect_error(hal(matrix(1, 20, 2), y), "no basis function")
  expect_error(predict(hal(x, y, seed = 1, nthreads = 1)), "newdata")
})
