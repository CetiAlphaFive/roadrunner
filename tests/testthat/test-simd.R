# The vector kernels (src/rr_simd_kernels.h) are built for the default target
# and for AVX2. Both builds, and every thread count, must give the same bits.

with_default_build <- function(code) {
  rr_simd_use_cpp(FALSE)
  on.exit(rr_simd_use_cpp(TRUE))
  force(code)
}

strip <- function(fit) {
  fit$call <- fit$terms <- fit$nthreads_used <- NULL
  fit
}

test_that("ols() is identical in both builds, for every column count and remainder", {
  set.seed(1)
  for (p in c(1:9, 14L)) {
    n <- 200L + p
    x <- matrix(rnorm(n * p), n, p)
    y <- rnorm(n) + x[, 1]
    w <- runif(n, 0.5, 2)
    a <- strip(ols(x, y, weights = w, nthreads = 1))
    b <- strip(with_default_build(ols(x, y, weights = w, nthreads = 1)))
    expect_identical(a, b)
    lf <- stats::lm.wfit(cbind(1, x), y, w)
    expect_equal(unname(a$coefficients), unname(lf$coefficients), tolerance = 1e-10)
    expect_equal(a$hatvalues, stats::hat(lf$qr), tolerance = 1e-10)
  }
})

test_that("logreg() and enet() are identical in both builds and for every thread count", {
  set.seed(2)
  n <- 1003L
  x <- matrix(rnorm(n * 11), n, 11)
  y <- rbinom(n, 1, plogis(x[, 1] - 0.5 * x[, 2]))
  fid <- sample(rep_len(1:5, n))
  expect_identical(strip(logreg(x, y, nthreads = 1)),
                   strip(with_default_build(logreg(x, y, nthreads = 1))))
  for (fam in c("binomial", "gaussian")) {
    yy <- if (fam == "binomial") y else y + x[, 3]
    for (a in c(0, 0.5, 1)) {
      f <- function(nt) strip(enet(x, yy, alpha = a, foldid = fid, family = fam, nthreads = nt))
      ref <- f(1)
      expect_identical(ref, f(3))
      expect_identical(ref, with_default_build(f(1)))
    }
  }
})

test_that("enet() solves the KKT conditions with any number of active columns", {
  # The coordinates are updated in blocks of four; one to nine columns cover
  # every block remainder, with and without an intercept.
  set.seed(3)
  n <- 501L
  for (p in 1:9) for (int in c(TRUE, FALSE)) {
    x <- matrix(rnorm(n * p), n, p)
    y <- rbinom(n, 1, plogis(0.3 + x %*% rep(0.4, p)))
    lam <- 0.02
    f <- enet(x, y, alpha = 0.5, lambda = c(0.1, lam), standardize = FALSE, intercept = int,
              foldid = rep_len(1:5, n), thresh = 1e-14, nthreads = 1)
    b <- f$beta[, 2]
    r <- y - plogis(f$a0[[2]] + drop(x %*% b))
    g <- drop(crossprod(x, r)) / n - 0.5 * lam * b
    expect_lt(max(abs(g[b != 0] - 0.5 * lam * sign(b[b != 0])), 0), 1e-7)
    expect_true(all(abs(g[b == 0]) <= 0.5 * lam + 1e-7))
    if (int) expect_lt(abs(mean(r)), 1e-7)
  }
})

test_that("the elementwise functions and the finite check are right", {
  x <- c(seq(-690, 690, length.out = 5001), -1e-300, 0, 1e-10)
  p <- c(1e-9, 1e-5, seq(0.001, 0.999, length.out = 997), 1 - 1e-9)
  chk <- function() {
    m <- rr_simd_math_cpp(x, p)
    expect_lt(max(abs(m$sigmoid / (1 / (1 + exp(-x))) - 1)), 1e-15)
    expect_lt(max(abs(m$log / log(p) - 1)), 1e-15)
    for (n in c(0L, 1L, 15L, 16L, 17L, 4096L, 5000L)) {
      z <- rep(.Machine$double.xmax, n)
      expect_true(rr_all_finite_cpp(z))
      for (bad in list(NA_real_, NaN, Inf, -Inf)) for (at in unique(c(1L, n)[n > 0])) {
        z2 <- z
        z2[at] <- bad
        expect_false(rr_all_finite_cpp(z2))
      }
    }
    m
  }
  expect_identical(chk(), with_default_build(chk()))
})

test_that("boosted_trees() is identical in both builds and for every thread count", {
  set.seed(4)
  n <- 6000L
  d <- data.frame(x1 = rnorm(n), x2 = round(rnorm(n), 1), x3 = runif(n),
                  f1 = factor(sample(letters[1:12], n, TRUE)),
                  f2 = factor(sample(300L, n, TRUE)),
                  f3 = factor(sample(c("a", "b"), n, TRUE)))
  d$x1[sample(n, 100)] <- NA
  eta <- ifelse(is.na(d$x1), 0, d$x1) + (as.integer(d$f1) %% 3) * (as.integer(d$f2) %% 2) + d$x3
  ys <- list(eta + rnorm(n), factor(ifelse(eta + rnorm(n) > 1, "yes", "no")))
  w <- runif(n, 0.5, 2)
  for (y in ys) for (depth in c(3L, 8L)) for (bt in c("Bayesian", "MVS")) {
    f <- function(nt) {
      m <- boosted_trees(d, y, iterations = 25, depth = depth, bootstrap_type = bt, weights = w,
                         seed = 9, nthreads = nt)
      predict(m, d, type = "response", nthreads = 1)
    }
    ref <- f(1)
    expect_identical(ref, f(3))
    expect_identical(ref, with_default_build(f(1)))
  }
})

test_that("enet() least squares paths solve the KKT conditions with few and with many predictors", {
  # Up to 256 predictors (and no more than rows) the path is solved on the
  # predictors' cross products, above that on the rows.
  set.seed(5)
  n <- 400L
  for (p in c(1L, 3L, 40L, 256L, 257L, 450L)) for (int in c(TRUE, FALSE)) for (a in c(0.3, 1)) {
    x <- matrix(rnorm(n * p), n, p)
    y <- 1 + drop(x[, seq_len(min(p, 5L)), drop = FALSE] %*% rep(0.5, min(p, 5L))) + rnorm(n)
    w <- runif(n, 0.5, 2)
    w <- w / sum(w)
    lam <- 0.1
    f <- enet(x, y, family = "gaussian", weights = w, alpha = a, lambda = c(0.4, 0.2, lam), standardize = FALSE,
              intercept = int, foldid = rep_len(1:5, n), thresh = 1e-14, nthreads = 1)
    b <- f$beta[, 3]
    r <- y - f$a0[[3]] - drop(x %*% b)
    # as in glmnet, the ridge part is relative to the standard deviation of y
    sy <- sqrt(sum(w * (y - int * sum(w * y))^2))
    g <- drop(crossprod(x, w * r)) - (1 - a) * lam / sy * b
    expect_true(any(b != 0))
    expect_lt(max(abs(g[b != 0] - a * lam * sign(b[b != 0]))), 1e-6)
    expect_true(all(abs(g[b == 0]) <= a * lam + 1e-6))
    if (int) expect_lt(abs(sum(w * r)), 1e-7)
  }
})

test_that("the CV curve of enet() least squares is that of separate fits to the training rows", {
  # The folds share their cross products; a fold whose training rows have a
  # column far from its overall mean is fitted from the rows instead.
  set.seed(6)
  n <- 600L
  x <- matrix(rnorm(n * 8), n, 8)
  y <- 2 + x[, 1] - 0.5 * x[, 2] + 0.3 * x[, 3] + rnorm(n)
  fid <- rep_len(1:5, n)
  far <- x
  far[, 3] <- far[, 3] + 1000 * (fid == 1)
  lam <- c(0.5, 0.1, 0.01)
  for (xx in list(x, far)) for (int in c(TRUE, FALSE)) {
    f <- function(rows, fold, nt = 1) {
      enet(xx[rows, ], y[rows], family = "gaussian", lambda = lam, intercept = int,
           foldid = fold, thresh = 1e-14, nthreads = nt)
    }
    full <- f(seq_len(n), fid)
    mse <- sapply(1:5, function(k) {
      tr <- which(fid != k)
      m <- f(tr, rep_len(1:5, length(tr)))
      e <- y[-tr] - sweep(xx[-tr, ] %*% as.matrix(m$beta), 2, m$a0, "+")
      colMeans(e^2)
    })
    expect_equal(as.numeric(full$cvm), as.numeric(rowMeans(mse)), tolerance = 1e-7)
    expect_identical(strip(full), strip(f(seq_len(n), fid, 3)))
  }
})

test_that("multinomial enet() is identical in both builds, and its probabilities are right", {
  set.seed(21)
  for (n in c(201L, 302L, 403L, 200L)) {             # every remainder of four rows
    x <- matrix(rnorm(n * 5), n, 5)
    eta <- cbind(x[, 1], -x[, 2], 0.5 * x[, 3], 0)
    y <- factor(apply(eta + matrix(-log(-log(runif(4 * n))), n), 1, which.max))
    for (type in c("ungrouped", "grouped")) {
      f <- function() strip(enet(x, y, family = "multinomial", alpha = 0.7, nfolds = 0,
                                 type.multinomial = type, nthreads = 1))
      a <- f()
      expect_identical(a, with_default_build(f()))
      # the deviance the engine reports, from predicted probabilities in plain R
      k <- length(a$lambda)
      p <- predict(a, x, s = a$lambda[k], type = "response")
      p <- matrix(p, n)
      dev <- -2 * sum(log(p[cbind(seq_len(n), as.integer(y))]))
      null <- -2 * sum(log(as.numeric(prop.table(table(y)))[as.integer(y)]))
      expect_equal(a$dev.ratio[k], 1 - dev / null, tolerance = 1e-9)
    }
  }
})
