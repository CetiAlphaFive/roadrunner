# Sparse least-squares designs of more than 256 columns are solved on their cross products
# when they have enough nonzero cells; the fit is that of the dense matrix.
test_that("a wide sparse x gives the fit of the dense one", {
  skip_if_not_installed("Matrix")
  set.seed(3)
  n <- 900
  p <- 300
  xs <- Matrix::rsparsematrix(n, p, 0.1)
  y <- as.numeric(xs[, 1:8] %*% rep(1, 8)) + 3 + rnorm(n)
  w <- runif(n)
  id <- rep(1:3, length.out = n)
  for (a in c(0.5, 1)) {
    fs <- enet(xs, y, family = "gaussian", alpha = a, foldid = id, weights = w, thresh = 1e-14, nthreads = 2)
    fd <- enet(as.matrix(xs), y, family = "gaussian", alpha = a, foldid = id, weights = w, thresh = 1e-14,
               nthreads = 2)
    k <- seq_len(min(length(fs$lambda), length(fd$lambda)))
    expect_equal(fs$lambda[k], fd$lambda[k], tolerance = 1e-10)
    expect_equal(fs$cvm[k], fd$cvm[k], tolerance = 1e-6)
    expect_equal(as.numeric(coef(fs, s = "lambda.min")), as.numeric(coef(fd, s = "lambda.min")),
                 tolerance = 1e-5)
  }
})
