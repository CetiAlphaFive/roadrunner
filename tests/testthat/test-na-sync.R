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
