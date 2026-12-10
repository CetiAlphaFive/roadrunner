# enet(): a tiny case recomputed in plain R from the definitions.

test_that("path, optimality and CV curve match plain-R recomputation", {
  set.seed(5)
  n <- 40
  x <- cbind(rnorm(n), runif(n), rnorm(n, 3))
  y <- rbinom(n, 1, plogis(x[, 1] - 0.5))
  alpha <- 0.5
  fid <- rep_len(1:4, n)
  fit <- enet(x, y, alpha = alpha, foldid = fid, thresh = 1e-14, nthreads = 1)
  L <- length(fit$lambda)

  # standardisation (divisor n), lambda_max and the log-linear sequence
  m <- colMeans(x)
  s <- sqrt(colMeans(sweep(x, 2, m)^2))
  xs <- sweep(sweep(x, 2, m), 2, s, "/")
  lmax <- max(abs(crossprod(xs, y - mean(y)))) / n / alpha
  expect_equal(fit$lambda, lmax * 1e-4^((seq_len(L) - 1) / 99), tolerance = 1e-12)

  # optimality (KKT) conditions on the standardised scale at every lambda
  for (k in seq_len(L)) {
    b <- fit$beta[, k] * s
    lam <- fit$lambda[k]
    pr <- plogis(fit$a0[k] + drop(x %*% fit$beta[, k]))
    g <- drop(crossprod(xs, y - pr)) / n - lam * (1 - alpha) * b
    viol <- ifelse(b != 0, abs(g - lam * alpha * sign(b)), pmax(abs(g) - lam * alpha, 0))
    expect_lt(max(viol, abs(mean(y - pr))), 1e-7)
  }

  # fraction of null deviance explained
  k <- min(20L, L)
  pr <- plogis(fit$a0[k] + drop(x %*% fit$beta[, k]))
  dev <- -2 * mean(y * log(pr) + (1 - y) * log(1 - pr))
  nulldev <- -2 * mean(y * log(mean(y)) + (1 - y) * log(1 - mean(y)))
  expect_equal(fit$dev.ratio[k], 1 - dev / nulldev, tolerance = 1e-10)

  # CV curve: each training fold's own path, interpolated linearly in lambda
  # (constant beyond its ends) at the full-data lambdas, scored on the fold
  dev_fold <- matrix(0, 4, L)
  for (f in 1:4) {
    tr <- fid != f
    fk <- enet(x[tr, ], y[tr], alpha = alpha, foldid = rep_len(1:3, sum(tr)),
               thresh = 1e-14, nthreads = 1)
    B <- rbind(fk$a0, fk$beta)
    Bi <- apply(B, 1, function(b) approx(fk$lambda, b, xout = fit$lambda, rule = 2)$y)
    p_te <- pmin(pmax(plogis(cbind(1, x[!tr, ]) %*% t(Bi)), 1e-5), 1 - 1e-5)
    dev_fold[f, ] <- colMeans(-2 * (y[!tr] * log(p_te) + (1 - y[!tr]) * log(1 - p_te)))
  }
  nk <- tabulate(fid)
  cvm <- colSums(dev_fold * nk) / n
  cvsd <- sqrt(colSums(sweep(dev_fold, 2, cvm)^2 * nk) / n / 3)
  expect_equal(fit$cvm, cvm, tolerance = 1e-10)
  expect_equal(fit$cvsd, cvsd, tolerance = 1e-8)
  imin <- which.min(cvm)
  expect_identical(fit$lambda.min, fit$lambda[imin])
  expect_identical(fit$lambda.1se, fit$lambda[min(which(cvm <= cvm[imin] + cvsd[imin]))])
})

test_that("a ridge fit at a given lambda minimises the penalised deviance", {
  set.seed(6)
  n <- 50
  x <- cbind(rnorm(n), rnorm(n, sd = 2))
  y <- rbinom(n, 1, plogis(1 + x[, 1]))
  w <- runif(n, 0.5, 1.5)
  lam <- 0.05
  fit <- enet(x, y, alpha = 0, lambda = lam, weights = w, foldid = rep_len(1:3, n),
              thresh = 1e-14, nthreads = 1)
  s <- sqrt(colSums(w * sweep(x, 2, colSums(w * x) / sum(w))^2) / sum(w))
  obj <- function(b) {
    eta <- b[1] + drop(x %*% b[-1])
    -sum(w * (y * eta - log1p(exp(eta)))) / sum(w) + lam / 2 * sum((b[-1] * s)^2)
  }
  grad <- function(b) {
    r <- w * (y - plogis(b[1] + drop(x %*% b[-1]))) / sum(w)
    -c(sum(r), colSums(x * r)) + c(0, lam * b[-1] * s^2)
  }
  opt <- optim(c(0, 0, 0), obj, grad, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 1000))
  # optim itself is accurate to about 1e-7 here
  expect_equal(unname(coef(fit, s = lam)), opt$par, tolerance = 1e-5)
})
