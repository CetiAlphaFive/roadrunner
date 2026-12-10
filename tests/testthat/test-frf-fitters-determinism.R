# The grf-style forests do not depend on the number of threads, and survive saveRDS().

no_threads <- function(f) {  # a fit records its call and the number of threads it was given
  f$num.threads <- NULL
  f$call <- NULL
  if (is.list(f$forests)) f$forests <- lapply(f$forests, no_threads)
  f
}
fit_both <- function(fun, ...) {
  list(no_threads(fun(..., num.threads = 1)), no_threads(fun(..., num.threads = 4)))
}

test_that("the grf-style fitters are identical at 1 and 4 threads", {
  set.seed(21)
  n <- 80
  x <- data.frame(a = rnorm(n), b = rnorm(n), f = factor(sample(letters[1:3], n, TRUE)))
  x$a[3] <- NA
  y <- x$b + (x$f == "a") + rnorm(n)
  xn <- as.matrix(x[, c("a", "b")])
  xn[3, 1] <- 0
  cl <- rep(1:16, each = 5)
  fits <- list(
    fit_both(probability_frf, X = x, Y = factor(y > 0.5), num.trees = 20, seed = 3),
    fit_both(quantile_frf, X = x, Y = y, num.trees = 20, compute.oob.predictions = TRUE,
             seed = 3),
    fit_both(survival_frf, X = x, Y = abs(y), D = rep(0:1, n / 2), num.trees = 20,
             clusters = cl, seed = 3),
    fit_both(multi_regression_frf, X = x, Y = cbind(y, x$b), num.trees = 20, seed = 3),
    fit_both(ll_regression_frf, X = xn, Y = y, num.trees = 20, enable.ll.split = TRUE,
             ll.split.cutoff = 0, seed = 3),
    fit_both(boosted_regression_frf, X = xn, Y = y, num.trees = 20, boost.steps = 2, seed = 3)
  )
  for (f in fits) {
    expect_identical(f[[1]], f[[2]])
    new <- if (inherits(f[[1]], c("ll_regression_frf", "boosted_regression_frf"))) xn else x
    expect_identical(predict(f[[1]], new[1:5, ], num.threads = 1),
                     predict(f[[2]], new[1:5, ], num.threads = 4))
  }
})

test_that("seed = NULL draws the seed from R's RNG, and a fit survives saveRDS()", {
  x <- matrix(rnorm(160), 80, 2)
  y <- x[, 1] + rnorm(80)
  set.seed(5)
  q1 <- quantile_frf(x, y, num.trees = 10, num.threads = 1)
  set.seed(5)
  q4 <- quantile_frf(x, y, num.trees = 10, num.threads = 4)
  expect_identical(q1$forest, q4$forest)
  expect_identical(q1$seed, q4$seed)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(q1, f)
  expect_identical(predict(readRDS(f), x[1:5, ], num.threads = 2),
                   predict(q1, x[1:5, ], num.threads = 1))
})
