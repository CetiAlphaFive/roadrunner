# enet(): thread-count invariance and seeding.

strip_enet <- function(f) {
  f$call <- NULL
  f$nthreads_used <- NULL
  f
}

test_that("enet is byte-identical at 1 and 4 threads", {
  set.seed(11)
  n <- 150
  p <- 40
  x <- matrix(rnorm(n * p), n, p)
  y <- rbinom(n, 1, plogis(x[, 1] - x[, 3]))
  w <- runif(n, 0.5, 2)
  f1 <- enet(x, y, weights = w, seed = 7, nthreads = 1)
  f4 <- enet(x, y, weights = w, seed = 7, nthreads = 4)
  expect_identical(strip_enet(f1), strip_enet(f4))
  expect_identical(predict(f1, x), predict(f4, x))
  # a supplied lambda sequence and the option route to the thread count
  lam <- f1$lambda[seq(1, 40, by = 3)]
  g1 <- enet(x, y, lambda = lam, alpha = 1, seed = 7, nthreads = 1)
  old <- options(roadrunner.nthreads = 3L)
  on.exit(options(old))
  g3 <- enet(x, y, lambda = lam, alpha = 1, seed = 7)
  expect_identical(g3$nthreads_used, 3L)
  expect_identical(strip_enet(g1), strip_enet(g3))
})

test_that("repeated fits at mixed thread counts are identical", {
  # n and p not multiples of the vector width, so every remainder loop runs
  set.seed(12)
  n <- 97
  p <- 13
  x <- matrix(rnorm(n * p), n, p)
  y <- rbinom(n, 1, plogis(x[, 2] - x[, 5]))
  ref <- enet(x, y, seed = 5, nthreads = 1)
  pref <- predict(ref, x, s = c(ref$lambda.min, ref$lambda[3]))
  for (nt in c(2L, 6L, 1L, 3L, 4L, 1L)) {
    f <- enet(x, y, seed = 5, nthreads = nt)
    expect_identical(strip_enet(f), strip_enet(ref))
    expect_identical(predict(f, x, s = c(f$lambda.min, f$lambda[3])), pref)
  }
})

test_that("seed = NULL takes one draw from R's stream; a fixed seed takes none", {
  set.seed(3)
  x <- matrix(rnorm(100 * 5), 100, 5)
  y <- rbinom(100, 1, plogis(x[, 1]))
  set.seed(42)
  a <- enet(x, y, nthreads = 1)
  ra <- runif(1)
  set.seed(42)
  b <- enet(x, y, nthreads = 2)
  expect_identical(strip_enet(a), strip_enet(b))
  set.seed(42)
  invisible(sample.int(.Machine$integer.max, 1L))
  expect_identical(runif(1), ra)
  set.seed(1)
  s0 <- .Random.seed
  f <- enet(x, y, seed = 99, nthreads = 1)
  expect_identical(.Random.seed, s0)
  expect_identical(f$foldid, enet(x, y, seed = 99, nthreads = 1)$foldid)
  expect_identical(sort(tabulate(f$foldid)), c(20L, 20L, 20L, 20L, 20L))
  enet(x, y, foldid = rep_len(1:4, 100), nthreads = 1)
  expect_identical(.Random.seed, s0)
})
