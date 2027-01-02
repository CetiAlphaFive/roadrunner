# mlp(): interface, inputs, reproducibility. The mathematics is tested against
# the Lean specification in test-lean-mlp.R.

sim <- function(n = 300L, seed = 1L) {
  set.seed(seed)
  x <- data.frame(a = rnorm(n), b = runif(n), g = factor(sample(c("u", "v", "w"), n, TRUE)))
  y <- sin(2 * x$a) + 2 * x$b + (x$g == "v") + rnorm(n, sd = 0.2)
  list(x = x, y = y)
}

test_that("mlp fits a smooth function better than a linear model", {
  set.seed(1)
  x <- matrix(runif(1200, -2, 2), 400L, 3L)
  f <- function(x) sin(2 * x[, 1L]) + x[, 2L] * x[, 3L]
  y <- f(x) + rnorm(400, sd = 0.1)
  xt <- matrix(runif(3000, -2, 2), 1000L, 3L)
  for (solver in c("lbfgs", "adam")) {
    fit <- suppressWarnings(mlp(x, y, hidden = 32L, solver = solver, max_iter = 300L, seed = 1,
                                nthreads = 1L))
    expect_s3_class(fit, "mlp")
    rmse <- sqrt(mean((predict(fit, xt) - f(xt))^2))
    lin <- sqrt(mean((cbind(1, xt) %*% stats::lm.fit(cbind(1, x), y)$coefficients - f(xt))^2))
    expect_lt(rmse, 0.5 * lin)
    expect_true(all(diff(fit$loss_curve) < 0) || solver == "adam")
  }
})

test_that("the fit is fixed by the seed and does not depend on the threads", {
  d <- sim()
  for (solver in c("lbfgs", "adam")) {
    a <- suppressWarnings(mlp(d$x, d$y, hidden = c(8L, 4L), solver = solver, max_iter = 15L,
                              seed = 7, nthreads = 1L))
    b <- suppressWarnings(mlp(d$x, d$y, hidden = c(8L, 4L), solver = solver, max_iter = 15L,
                              seed = 7, nthreads = 3L))
    expect_identical(a$weights, b$weights)
    expect_identical(a$biases, b$biases)
    set.seed(7)
    c1 <- suppressWarnings(mlp(d$x, d$y, hidden = c(8L, 4L), solver = solver, max_iter = 15L,
                               nthreads = 1L))
    expect_identical(a$weights, c1$weights)
    other <- suppressWarnings(mlp(d$x, d$y, hidden = c(8L, 4L), solver = solver, max_iter = 15L,
                                  seed = 8, nthreads = 1L))
    expect_false(identical(a$weights, other$weights))
  }
  # `seed` leaves the caller's random numbers alone
  set.seed(3); r1 <- runif(1)
  set.seed(3); invisible(suppressWarnings(mlp(d$x, d$y, hidden = 4L, max_iter = 2L, seed = 1)))
  expect_identical(runif(1), r1)
})

test_that("data frames, factors, formulas and matrices give the same fit", {
  d <- sim()
  df <- cbind(d$x, y = d$y)
  a <- suppressWarnings(mlp(d$x, d$y, hidden = 6L, max_iter = 20L, seed = 2, nthreads = 1L))
  b <- suppressWarnings(mlp(y ~ ., df, hidden = 6L, max_iter = 20L, seed = 2, nthreads = 1L))
  mm <- stats::model.matrix(~ ., d$x)[, -1L]
  m <- suppressWarnings(mlp(mm, d$y, hidden = 6L, max_iter = 20L, seed = 2, nthreads = 1L))
  expect_equal(predict(a, d$x), predict(b, df), tolerance = 1e-12)
  expect_equal(unname(predict(a, d$x)), unname(predict(m, mm)), tolerance = 1e-12)
  expect_equal(predict(a, d$x[5:1, ]), predict(a, d$x)[5:1], ignore_attr = TRUE)
  expect_error(predict(a), "newdata")
  expect_output(print(a), "Neural network \\(gaussian\\)")
})

test_that("weights act as repeated rows", {
  d <- sim(120L)
  x <- stats::model.matrix(~ ., d$x)[, -1L]
  w <- rep(c(1, 2, 3), 40L)
  rep_rows <- rep(seq_len(120L), w)
  init <- list(weights = list(matrix(0.1, 5L, 4L), matrix(0.2, 1L, 5L)),
               biases = list(rep(0.1, 5L), 0))
  a <- suppressWarnings(mlp(x, d$y, hidden = 5L, weights = w, init = init, max_iter = 10L,
                            nthreads = 1L))
  b <- suppressWarnings(mlp(x[rep_rows, ], d$y[rep_rows], hidden = 5L, init = init,
                            max_iter = 10L, nthreads = 1L))
  expect_equal(a$weights, b$weights, tolerance = 1e-8)
  expect_equal(a$loss, b$loss, tolerance = 1e-10)
})

test_that("missing values are imputed or dropped as in the other learners", {
  d <- sim()
  d$x$a[c(3, 10)] <- NA
  d$x$g[5] <- NA
  w <- testthat::capture_warnings(fit <- mlp(d$x, d$y, hidden = 4L, max_iter = 5L, seed = 1,
                                             nthreads = 1L))
  expect_true(any(grepl("imputed", w)))
  expect_equal(fit$nobs, 300L)
  p <- suppressWarnings(predict(fit, d$x))
  expect_false(anyNA(p))
  fo <- suppressWarnings(mlp(d$x, d$y, hidden = 4L, max_iter = 5L, seed = 1, na.action = "omit",
                             nthreads = 1L))
  expect_equal(fo$nobs, 297L)
})

test_that("classification: two classes and several", {
  set.seed(2)
  x <- matrix(rnorm(600), 300L, 2L)
  yb <- x[, 1L] + rnorm(300, sd = 0.5) > 0
  for (y in list(yb, as.numeric(yb), factor(ifelse(yb, "t", "f")))) {
    fit <- suppressWarnings(mlp(x, y, hidden = 5L, max_iter = 30L, seed = 1, nthreads = 1L))
    expect_identical(fit$family, "binomial")
    p <- predict(fit, x)
    expect_true(all(p > 0 & p < 1))
    expect_gt(stats::cor(p, as.numeric(yb)), 0.6)
    expect_s3_class(predict(fit, x, type = "class"), "factor")
  }
  y3 <- factor(sample(c("a", "b", "c"), 300L, TRUE))
  f3 <- suppressWarnings(mlp(x, y3, hidden = 5L, max_iter = 10L, seed = 1, nthreads = 1L))
  expect_identical(f3$family, "multinomial")
  expect_identical(colnames(predict(f3, x)), c("a", "b", "c"))
  expect_identical(dim(coef(f3)$weights[[2L]]), c(3L, 5L))
  expect_error(predict(mlp(x, x[, 1L], hidden = 2L, max_iter = 1L) |> suppressWarnings(), x,
                       type = "class"), "class")
})

test_that("no hidden layer is the linear model", {
  set.seed(4)
  x <- matrix(rnorm(400), 100L, 4L)
  y <- drop(x %*% c(1, -2, 0.5, 0)) + 3 + rnorm(100, sd = 0.1)
  fit <- mlp(x, y, hidden = integer(0), alpha = 0, tol = 1e-14, max_iter = 500L, nthreads = 1L) |>
    suppressWarnings()
  ls <- stats::lm.fit(cbind(1, x), y)$coefficients
  cf <- coef(fit)
  expect_equal(c(cf$biases[[1L]], cf$weights[[1L]]), unname(ls), tolerance = 1e-5,
               ignore_attr = TRUE)
})

test_that("bad arguments are refused", {
  x <- matrix(rnorm(40), 20L, 2L)
  y <- rnorm(20)
  expect_error(mlp(x, y[-1L]), "length")
  expect_error(mlp(x, y, hidden = 0L), "hidden")
  expect_error(mlp(x, y, alpha = -1), "alpha")
  expect_error(mlp(x, y, weights = rep(-1, 20L)), "weights")
  expect_error(mlp(x, y, weights = rep(0, 20L)), "zero")
  expect_error(mlp(x, y, family = "binomial"), "two classes")
  expect_error(mlp(x, y, learning_rate = 0, solver = "adam"), "learning_rate")
  expect_error(mlp(x, y, foo = 1), "unknown")
  expect_error(mlp(x, y, init = list(weights = list(), biases = list())), "init")
  expect_error(mlp(x, c(y[-1L], NA)), "missing")
  fit <- expect_no_warning(mlp(x, y, hidden = 3L, max_iter = 1L, nthreads = 1L))
  expect_false(fit$converged)
  expect_output(print(fit), "stopped at max_iter")
  expect_true(mlp(x, y, hidden = integer(0), max_iter = 500L, nthreads = 1L)$converged)
  expect_error(predict(fit, matrix(0, 2L, 3L)), "column")
})

test_that("the default penalty is 1 for L-BFGS and acts alike on a row under Adam", {
  set.seed(4)
  x <- matrix(rnorm(300), 100)
  y <- x[, 1] + rnorm(100)
  expect_identical(mlp(x, y, max_iter = 2L, nthreads = 1L)$alpha, 1)
  expect_identical(mlp(x, y, max_iter = 2L, alpha = 1e-4, nthreads = 1L)$alpha, 1e-4)
  expect_identical(mlp(x, y, max_iter = 2L, solver = "adam", batch_size = 25L, nthreads = 1L)$alpha, 0.25)
  expect_identical(mlp(x, y, max_iter = 2L, solver = "adam", nthreads = 1L)$alpha, 1)   # one batch
  expect_identical(.mlp_default_alpha(30000L, "auto"), 200 / 30000)
  expect_identical(.mlp_default_alpha(20000L, "auto"), 1)
  # a small noisy table: the default generalises better than hardly any penalty
  set.seed(5)
  xn <- matrix(rnorm(2000 * 3), 2000)
  yn <- xn[, 1] + rnorm(2000)
  f1 <- mlp(x, y, seed = 1, nthreads = 1L)
  f0 <- mlp(x, y, alpha = 1e-4, seed = 1, nthreads = 1L)
  expect_lt(mean((predict(f1, xn) - yn)^2), mean((predict(f0, xn) - yn)^2))
})
