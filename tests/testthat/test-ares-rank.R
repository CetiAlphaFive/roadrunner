# ares() must never return a rank-deficient selected basis. On this simulated design (a slider-like integer
# predictor in [-100, 100] with ties and two kinks, plus predictors on very different scales) the forward pass admits
# both mirror hinges of two knots on x1 (four hinges and the intercept are exactly linearly dependent), which used to
# give coefficients near 1e12 and predictions near 1e14 without any message.

sim_ares_rank <- function(seed, n = 530L, p = 36L) {
  set.seed(seed)
  X <- sweep(matrix(rnorm(n * p), n, p), 2L, 10^runif(p, -1, 2), "*")
  X[, 2L] <- rnorm(n, 40000, 5000)
  s <- round(pmin(pmax(rnorm(n, 0, 55), -100), 100))
  s[sample(n, 20L)] <- -100
  X[, 1L] <- s
  X[, 3L] <- rbinom(n, 1L, 0.3)
  f <- 0.04 * pmax(s + 78, 0) - 0.09 * pmax(s - 11, 0) + 0.5 * X[, 3L] + 0.3 * scale(X[, 4L])[, 1L] + 1e-4 * X[, 2L]
  colnames(X) <- paste0("x", seq_len(p))
  list(X = X, y = f + rnorm(n, sd = 0.8))
}

test_that("ares() returns a full-rank basis with bounded coefficients and predictions", {
  for (seed in c(1477L, 1482L, 1024L, 393L)) {
    d <- sim_ares_rank(seed)
    m <- ares(d$X, d$y, nthreads = 2L)
    expect_equal(qr(m$bx)$rank, ncol(m$bx))
    expect_lt(max(abs(m$coefficients)), 1e3)
    expect_lt(max(abs(m$fitted.values)), 1e3)
    expect_lt(max(abs(predict(m, d$X))), 1e3)
    expect_equal(length(m$coefficients), ncol(m$bx))
    expect_equal(length(m$selected.terms), ncol(m$bx))
    expect_lt(sd(m$residuals), sd(d$y))
  }
})

test_that("the rank backstop drops dependent hinges and leaves full-rank fits alone", {
  d <- sim_ares_rank(1477L)
  m <- ares(d$X, d$y, nthreads = 2L)
  bx <- cbind(m$bx, dep = m$bx[, 2L] + 2 * m$bx[, 3L])
  fake <- list(bx = bx, coefficients = c(m$coefficients, dep = 1e12), selected.terms = c(m$selected.terms, 99L))
  out <- roadrunner:::.ares_drop_dependent(fake, d$y)
  expect_equal(colnames(out$bx), colnames(m$bx))
  expect_equal(out$selected.terms, m$selected.terms)
  expect_equal(unname(out$coefficients), unname(m$coefficients), tolerance = 1e-6)
  same <- roadrunner:::.ares_drop_dependent(m, d$y)
  expect_identical(same$coefficients, m$coefficients)
  w <- runif(nrow(bx), 0.5, 2)
  outw <- roadrunner:::.ares_drop_dependent(fake, d$y, w)
  expect_equal(colnames(outw$bx), colnames(m$bx))
})
