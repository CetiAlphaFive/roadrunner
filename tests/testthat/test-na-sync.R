make_xy <- function(n = 60, p = 3, seed = 1) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p,
              dimnames = list(NULL, paste0("v", seq_len(p))))
  y <- as.numeric(x %*% rep(1, p) + stats::rnorm(n))
  list(x = x, y = y)
}

test_that("ols impute fills median and stores na.medians", {
  d <- make_xy(); d$x[5, 2] <- NA
  expect_warning(fit <- ols(d$x, d$y, na.action = "impute"), "median-imputed")
  expect_false(is.null(fit$na.medians))
  expect_equal(length(fit$coefficients), ncol(d$x) + 1L)
})

test_that("ols omit drops rows", {
  d <- make_xy(); d$x[5, 2] <- NA
  expect_warning(fit <- ols(d$x, d$y, na.action = "omit"), "dropped 1")
  expect_equal(fit$n, 59L)
})

test_that("ols rejects NaN/Inf in x and non-finite y", {
  d <- make_xy(); d$x[5, 2] <- Inf
  expect_error(ols(d$x, d$y), "NaN or \\+/-Inf")
  d2 <- make_xy(); d2$y[5] <- NA
  expect_error(ols(d2$x, d2$y), "y contains")
})

test_that("ols predict preserves newdata length (impute fit)", {
  d <- make_xy(); d$x[5, 2] <- NA
  fit <- suppressWarnings(ols(d$x, d$y, na.action = "impute"))
  nd <- d$x[1:4, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 4L)
  expect_false(anyNA(pr))
})

test_that("ols predict NA-outs omit-fit rows with NA newdata", {
  d <- make_xy(); d$x[5, 2] <- NA
  fit <- suppressWarnings(ols(d$x, d$y, na.action = "omit"))
  nd <- d$x[1:4, , drop = FALSE]; nd[2, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 4L)
  expect_true(is.na(pr[2]))
})

make_xy_bin <- function(n = 80, p = 3, seed = 2) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p,
              dimnames = list(NULL, paste0("v", seq_len(p))))
  eta <- as.numeric(x %*% rep(0.8, p))
  y <- stats::rbinom(n, 1, stats::plogis(eta))
  list(x = x, y = y)
}

test_that("logreg impute fills median and stores na.medians", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  expect_warning(fit <- logreg(d$x, d$y, na.action = "impute"),
                 "median-imputed")
  expect_false(is.null(fit$na.medians))
})

test_that("logreg omit drops rows; NaN/Inf x and NA y hard-stop", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  expect_warning(fit <- logreg(d$x, d$y, na.action = "omit"), "dropped 1")
  expect_equal(fit$n, 79L)
  d2 <- make_xy_bin(); d2$x[7, 1] <- Inf
  expect_error(logreg(d2$x, d2$y), "NaN or \\+/-Inf")
  d3 <- make_xy_bin(); d3$y[7] <- NA
  expect_error(logreg(d3$x, d3$y), "y contains")
})

test_that("logreg predict preserves newdata length", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  fit <- suppressWarnings(logreg(d$x, d$y, na.action = "impute"))
  nd <- d$x[1:5, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "response"))
  expect_length(pr, 5L)
  expect_false(anyNA(pr))
})

test_that("logreg predict NA-outs omit-fit rows with NA newdata", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  fit <- suppressWarnings(logreg(d$x, d$y, na.action = "omit"))
  nd <- d$x[1:5, , drop = FALSE]; nd[2, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 5L)
  expect_true(is.na(pr[2]))
})

test_that("bgam impute fills median; omit drops; y/x finite enforced", {
  d <- make_xy(n = 80); d$x[6, 2] <- NA
  expect_warning(fit <- bgam(d$x, d$y, autotune = FALSE, mstop = 50L,
                             na.action = "impute"), "median-imputed")
  expect_false(is.null(fit$na.medians))
  d2 <- make_xy(n = 80); d2$x[6, 2] <- NA
  expect_warning(fit2 <- bgam(d2$x, d2$y, autotune = FALSE, mstop = 50L,
                              na.action = "omit"), "dropped 1")
  expect_equal(fit2$n, 79L)
  d3 <- make_xy(n = 80); d3$x[6, 2] <- Inf
  expect_error(bgam(d3$x, d3$y, autotune = FALSE, mstop = 50L),
               "NaN or \\+/-Inf")
})

test_that("bgam predict preserves newdata length (impute fit)", {
  d <- make_xy(n = 80); d$x[6, 2] <- NA
  fit <- suppressWarnings(bgam(d$x, d$y, autotune = FALSE, mstop = 50L,
                               na.action = "impute"))
  nd <- d$x[1:5, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 5L)
  expect_false(anyNA(pr))
})
