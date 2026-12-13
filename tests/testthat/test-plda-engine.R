test_that("plda_wcsd_cpp returns within-class sd with divisor n", {
  set.seed(1)
  x <- matrix(rnorm(40), 20, 2)
  g <- rep(1:2, each = 10)
  got <- roadrunner:::plda_wcsd_cpp(x, g, 2L)
  expect_length(got, 2L)
  ref <- vapply(1:2, function(j) {
    ss <- sum(tapply(seq_len(20), g, function(ix) sum((x[ix, j] - mean(x[ix, j]))^2)))
    sqrt(ss / 20)
  }, numeric(1))
  expect_equal(got, ref, tolerance = 1e-10)
})

test_that("plda_softthresh_cpp soft-thresholds and is exported for testing", {
  expect_equal(roadrunner:::plda_softthresh_cpp(c(-3, -0.5, 0.5, 3), 1),
               c(-2, 0, 0, 2), tolerance = 1e-12)
})

# A plain R version of the fit that forms the p x p matrix B' P B, to check
# the engine, which never forms it.
.plda_dense_ref <- function(x, y, G, K, lambda, maxit, tol) {
  n <- nrow(x)
  p <- ncol(x)
  mu <- colMeans(x)
  ss <- numeric(p)
  for (g in seq_len(G)) {
    xg <- x[y == g, , drop = FALSE]
    ss <- ss + colSums(sweep(xg, 2, colMeans(xg))^2)
  }
  sdw <- sqrt(ss / n)
  sdw[sdw < 1e-12] <- 1
  xs <- sweep(sweep(x, 2, mu), 2, sdw, "/")
  cm <- t(vapply(seq_len(G), function(g) colMeans(xs[y == g, , drop = FALSE]), numeric(p)))
  b <- cm * sqrt(tabulate(y, G) / n)
  discrim <- matrix(0, p, K)
  for (k in seq_len(K)) {
    proj <- diag(G)
    if (k > 1L) {
      sv <- svd(b %*% discrim[, seq_len(k - 1L), drop = FALSE])
      u <- sv$u[, sv$d > 1e-10, drop = FALSE]
      proj <- proj - u %*% t(u)
    }
    btp <- t(b) %*% proj
    sv <- svd(btp)
    d <- sv$d[1]^2
    beta <- sv$u[, 1]
    a <- btp %*% b
    crit <- function(v) drop(t(v) %*% a %*% v) - d * lambda * sum(abs(v))
    cr <- crit(beta)
    for (it in seq_len(maxit)) {
      nc <- length(cr)
      if (nc >= 4L && abs(cr[nc] - cr[nc - 1L]) / max(0.001, cr[nc]) <= tol) break
      if (sum(abs(beta)) == 0) break
      tmp <- drop(a %*% beta)
      pr <- sign(tmp) * pmax(abs(tmp) - d * lambda / 2, 0)
      nn <- sqrt(sum(pr^2))
      beta <- if (nn > 0) pr / nn else pr
      cr <- c(cr, crit(beta))
    }
    discrim[, k] <- beta
  }
  list(discrim = discrim, mu = mu, sdw = sdw, cmeans = cm)
}

test_that("the engine matches a dense R version of the fit, up to sign", {
  set.seed(11)
  n <- 150L
  p <- 40L
  y <- rep(1:4, length.out = n)
  x <- matrix(stats::rnorm(n * p), n, p)
  for (g in 1:4) x[y == g, (g - 1) * 4 + 1:4] <- x[y == g, (g - 1) * 4 + 1:4] + 1.5
  x <- sweep(x, 2, 10^seq(-2, 2, length.out = p), "*") + 5
  for (lam in c(0.01, 0.1)) {
    ref <- .plda_dense_ref(x, y, 4L, 3L, lam, 200L, 1e-9)
    got <- plda_fit_cpp(x, y, 4L, 3L, lam, 0, 0L, 200L, 1e-9, 2L)
    for (k in 1:3) {
      a <- got$discrim[, k]
      b <- ref$discrim[, k]
      if (sum(a * b) < 0) a <- -a
      expect_equal(a, b, tolerance = 1e-7)
    }
    expect_equal(drop(got$mu), ref$mu, tolerance = 1e-12)
    expect_equal(drop(got$sdw), ref$sdw, tolerance = 1e-12)
    expect_equal(got$cmeans, ref$cmeans, tolerance = 1e-10)
  }
  pr <- plda_prep_cpp(x, y, 4L, 3L)
  expect_identical(pr$cmeans, plda_fit_cpp(x, y, 4L, 1L, 0.1, 0, 0L, 50L, 1e-6)$cmeans)
})

test_that("the sign of a discriminant vector is fixed, and threads do not change a fit", {
  set.seed(12)
  n <- 400L
  p <- 300L
  y <- factor(sample(c("a", "b", "c"), n, TRUE))
  x <- matrix(stats::rnorm(n * p), n, p)
  x[y == "a", 1:6] <- x[y == "a", 1:6] - 2
  f1 <- plda(x, y, lambda = 0.05, K = 2L, autotune = FALSE, nthreads = 1L)
  expect_gt(f1$discrim[which.max(abs(f1$discrim[, 1])), 1], 0)
  # The same data with every predictor negated: the vector changes sign with
  # the data, so the rule is tied to the fit and not to the library.
  f2 <- plda(-x, y, lambda = 0.05, K = 2L, autotune = FALSE, nthreads = 1L)
  expect_gt(f2$discrim[which.max(abs(f2$discrim[, 1])), 1], 0)
  expect_equal(abs(f1$discrim), abs(f2$discrim), tolerance = 1e-10)
  for (pen in c("L1", "fused")) {
    args <- list(x, y, penalty = pen, lambda2 = if (pen == "fused") 0.05 else NULL)
    c1 <- do.call(plda, c(args, nthreads = 1L))
    c5 <- do.call(plda, c(args, nthreads = 5L))
    c1$call <- c5$call <- NULL
    c1$nthreads_used <- c5$nthreads_used <- NULL
    c1$cv$nthreads_used <- c5$cv$nthreads_used <- NULL
    expect_identical(c1, c5)
  }
})
