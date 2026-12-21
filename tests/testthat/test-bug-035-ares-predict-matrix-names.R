# BUG-035 regression test (M4).
#
# predict.ares() matched a matrix `newdata` purely by column COUNT and
# used the columns positionally. A named matrix whose columns were
# reordered relative to the training design silently produced garbage
# predictions.
#
# Fix: when the matrix has column names, validate and reorder them against
# object$namesx (mirroring the data-frame path). An unnamed matrix stays
# positional. Missing/extra named columns error clearly.

test_that("predict.ares reorders named matrix columns to the training design", {
  set.seed(1)
  n <- 200
  x <- matrix(runif(n * 4), n, 4)
  colnames(x) <- c("a", "b", "c", "d")
  y <- 3 * x[, "a"] - 2 * x[, "b"] + x[, "c"] + rnorm(n)
  fit <- ares(x, y, nthreads = 2)

  newx <- matrix(runif(10 * 4), 10, 4)
  colnames(newx) <- c("a", "b", "c", "d")
  p_correct <- predict(fit, newx)

  # Reorder columns; predictions must match the correctly-ordered ones.
  perm <- c("c", "a", "d", "b")
  newx_perm <- newx[, perm]
  p_perm <- predict(fit, newx_perm)
  expect_equal(p_perm, p_correct)

  # Cross-check against the data-frame path.
  p_df <- predict(fit, as.data.frame(newx_perm))
  expect_equal(p_perm, p_df)
})

test_that("named matrix missing a training column errors clearly", {
  set.seed(2)
  n <- 120
  x <- matrix(runif(n * 3), n, 3)
  colnames(x) <- c("a", "b", "c")
  y <- x[, "a"] + x[, "b"] + rnorm(n)
  fit <- ares(x, y, nthreads = 2)

  bad <- matrix(runif(5 * 3), 5, 3)
  colnames(bad) <- c("a", "b", "z")   # 'c' missing, 'z' extra
  expect_error(predict(fit, bad), "missing|unexpected")
})

test_that("unnamed matrix stays positional (back-compat)", {
  set.seed(3)
  n <- 120
  x <- matrix(runif(n * 3), n, 3)
  colnames(x) <- c("a", "b", "c")
  y <- x[, "a"] - x[, "b"] + rnorm(n)
  fit <- ares(x, y, nthreads = 2)

  newx <- matrix(runif(6 * 3), 6, 3)   # no colnames
  expect_no_error(predict(fit, newx))
  # Wrong column count still errors.
  expect_error(predict(fit, matrix(runif(6 * 2), 6, 2)), "columns")
})

test_that("named matrix may carry columns dropped as constant at fit time", {
  set.seed(4)
  x <- cbind(a = rnorm(200), b = rnorm(200), c = rep(0:1, c(150, 50)))
  y <- x[, "a"] + rnorm(200)
  fit <- suppressWarnings(ares(x[1:150, ], y[1:150], nthreads = 2))  # c constant here
  expect_identical(fit$dropped, "c")
  expect_no_error(p <- predict(fit, x[151:200, ]))
  expect_equal(p, predict(fit, x[151:200, c("a", "b")]))
})
