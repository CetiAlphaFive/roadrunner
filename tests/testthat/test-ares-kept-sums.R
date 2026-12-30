# The knot scan keeps sums between forward steps. A pair scanned in every step (fast.k = 0)
# or caught up after several steps (a small fast.k) must give an exact least-squares fit.
test_that("the forward pass keeps its sums right over many steps", {
  set.seed(8)
  n <- 700
  x <- matrix(runif(n * 6), n, 6, dimnames = list(NULL, paste0("x", 1:6)))
  y <- 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + rnorm(n)
  for (fk in c(0, 3, 20)) {
    f1 <- ares(x, y, degree = 2, nk = 61, fast.k = fk, nthreads = 1)
    f2 <- ares(x, y, degree = 2, nk = 61, fast.k = fk, nthreads = 2)
    expect_identical(f1$coefficients, f2$coefficients)
    expect_identical(f1$cuts, f2$cuts)
    r <- y - predict(f1, x)
    expect_equal(sum(r^2), f1$rss, tolerance = 1e-8)
    expect_equal(sum(r^2), sum(lm.fit(f1$bx, y)$residuals^2), tolerance = 1e-8)
  }
})
