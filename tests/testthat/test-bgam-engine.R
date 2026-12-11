# test-bgam-engine.R
# The pieces of the boosting engine: the banded basis, the two ways of
# keeping the gaussian right-hand sides up to date, cross-validation inside
# the engine, and the set-up helpers.

.engine_setup <- function(n = 300L, p = 4L, seed = 1L, nknots = 6L, degree = 3L) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p)
  f <- sin(2 * x[, 1]) + x[, 2]^2 - 0.5 * x[, 3]
  dense <- vector("list", p)
  band <- vector("list", p)
  pen <- vector("list", p)
  for (j in seq_len(p)) {
    xj <- x[, j]
    probs <- seq(0, 1, length.out = nknots + 2L)[seq(2L, nknots + 1L)]
    knots <- c(rep(min(xj), degree + 1L), as.numeric(stats::quantile(xj, probs)),
               rep(max(xj), degree + 1L))
    b <- bgam_bspline_basis_cpp(xj, knots, degree)
    dense[[j]] <- b$B
    band[[j]] <- list(off = b$off, val = b$val, K = b$K)
    pen[[j]] <- bgam_diff_penalty_cpp(b$K, 2L)
  }
  list(x = x, y = f + stats::rnorm(n), yb = stats::rbinom(n, 1, stats::plogis(f)),
       w = stats::runif(n, 0.3, 2), dense = dense, band = band, pen = pen,
       lambda = rep(3, p), n = n, p = p)
}

test_that("the banded form of the basis reproduces the design matrix", {
  set.seed(2)
  for (degree in 1:5) {
    x <- c(stats::rnorm(80), -3, 3)
    knots <- c(rep(min(x), degree + 1L), stats::quantile(x, c(0.2, 0.5, 0.7)),
               rep(max(x), degree + 1L))
    b <- bgam_bspline_basis_cpp(x, knots, degree)
    expect_identical(dim(b$val), c(degree + 1L, length(x)))
    rebuilt <- matrix(0, length(x), b$K)
    for (i in seq_along(x))
      rebuilt[i, b$off[i] + seq_len(degree + 1L)] <- b$val[, i]
    expect_identical(rebuilt, b$B)
    expect_equal(rowSums(b$B), rep(1, length(x)), tolerance = 1e-12)
    expect_true(all(b$B >= 0))
  }
})

test_that("the engine gives the same fit from the dense and the banded basis", {
  s <- .engine_setup()
  for (fam in 0:1) {
    yy <- if (fam == 1L) s$yb else s$y
    a <- bgam_boost_cpp(yy, rep(0, s$n), s$dense, s$pen, s$lambda, 0.1, 30L, fam, 1L)
    b <- bgam_boost_cpp(yy, rep(0, s$n), s$band, s$pen, s$lambda, 0.1, 30L, fam, 1L)
    expect_identical(a, b)
  }
})

test_that("gaussian fits agree with and without cross-product updates", {
  s <- .engine_setup()
  for (wts in list(NULL, s$w)) {
    direct <- bgam_boost_cpp(s$y, rep(mean(s$y), s$n), s$band, s$pen, s$lambda, 0.1,
                             130L, 0L, 1L, w_prior = wts, gram = 0L)
    cross <- bgam_boost_cpp(s$y, rep(mean(s$y), s$n), s$band, s$pen, s$lambda, 0.1,
                            130L, 0L, 1L, w_prior = wts, gram = 1L)
    expect_identical(direct$selection_path, cross$selection_path)
    expect_equal(direct$beta_list, cross$beta_list, tolerance = 1e-9)
    expect_equal(direct$fitted, cross$fitted, tolerance = 1e-9)
    expect_equal(direct$loss_path, cross$loss_path, tolerance = 1e-9)
  }
})

test_that("the gram matrix and the gain match their dense definitions", {
  s <- .engine_setup(n = 120L, p = 3L)
  B <- s$dense[[1L]]
  expect_equal(bgam_gram_cpp(s$band[[1L]]), crossprod(B), tolerance = 1e-12)
  expect_equal(bgam_gram_cpp(s$band[[1L]], s$w), crossprod(B * sqrt(s$w)), tolerance = 1e-12)
  expect_equal(bgam_gram_cpp(B), bgam_gram_cpp(s$band[[1L]]))

  # One step picks the base-learner with the smallest weighted residual sum
  # of squares, and moves by nu times its penalised least-squares fit.
  u <- s$y - mean(s$y)
  rss <- beta <- vector("list", s$p)
  for (j in seq_len(s$p)) {
    Bj <- s$dense[[j]]
    beta[[j]] <- solve(crossprod(Bj * sqrt(s$w)) + s$lambda[j] * s$pen[[j]],
                       crossprod(Bj, s$w * u))
    rss[[j]] <- sum(s$w * (u - Bj %*% beta[[j]])^2)
  }
  best <- which.min(unlist(rss))
  one <- bgam_boost_cpp(s$y, rep(mean(s$y), s$n), s$band, s$pen, s$lambda, 0.1, 1L, 0L, 1L,
                        w_prior = s$w)
  expect_identical(one$selection_path, best - 1L)
  expect_equal(as.numeric(one$beta_list[[best]]), 0.1 * as.numeric(beta[[best]]), tolerance = 1e-9)
})

test_that("cross-validation in the engine matches fold-by-fold refits", {
  s <- .engine_setup(n = 200L, p = 3L)
  fold <- rep_len(1:4, s$n)
  grid <- c(5L, 12L, 20L)
  for (fam in 0:1) {
    yy <- if (fam == 1L) s$yb else s$y
    f0 <- if (fam == 1L) stats::qlogis(mean(yy)) else mean(yy)
    cv <- bgam_cv_cpp(yy, f0, s$band, s$pen, s$lambda, 0.1, fam, fold, 4L, grid, 1L)
    expect_identical(dim(cv), c(4L, 3L))
    for (k in c(1L, 3L)) {
      tr <- fold != k
      for (gi in seq_along(grid)) {
        fit <- bgam_boost_cpp(yy[tr], rep(f0, sum(tr)),
                              lapply(s$dense, function(b) b[tr, , drop = FALSE]),
                              s$pen, s$lambda, 0.1, grid[gi], fam, 1L)
        eta <- bgam_predict_cpp(lapply(s$dense, function(b) b[!tr, , drop = FALSE]),
                                fit$beta_list, f0)
        loss <- if (fam == 1L) {
          mu <- pmax(1e-10, pmin(1 - 1e-10, stats::plogis(eta)))
          -2 * mean(yy[!tr] * log(mu) + (1 - yy[!tr]) * log(1 - mu))
        } else {
          mean((yy[!tr] - eta)^2)
        }
        expect_equal(cv[k, gi], loss, tolerance = 1e-9)
      }
    }
    expect_identical(cv, bgam_cv_cpp(yy, f0, s$band, s$pen, s$lambda, 0.1, fam, fold, 4L, grid, 4L))
  }
})

test_that("threaded runs give the fit of the serial run", {
  # Large enough for every threaded part to use threads: the scan over
  # predictors (gaussian and binomial) and the cross-product blocks.
  s <- .engine_setup(n = 30000L, p = 12L, nknots = 20L)
  for (fam in 0:1) {
    yy <- if (fam == 1L) s$yb else s$y
    one <- bgam_boost_cpp(yy, rep(0, s$n), s$band, s$pen, s$lambda, 0.1, 4L, fam, 1L, gram = 0L)
    four <- bgam_boost_cpp(yy, rep(0, s$n), s$band, s$pen, s$lambda, 0.1, 4L, fam, 4L, gram = 0L)
    expect_identical(one, four)
  }
  one <- bgam_boost_cpp(s$y, rep(0, s$n), s$band, s$pen, s$lambda, 0.1, 4L, 0L, 1L, gram = 1L)
  four <- bgam_boost_cpp(s$y, rep(0, s$n), s$band, s$pen, s$lambda, 0.1, 4L, 0L, 4L, gram = 1L)
  expect_identical(one, four)
  # And through bgam(), with folds side by side.
  x <- s$x[1:3000, 1:4]
  f1 <- bgam(x, s$y[1:3000], seed.cv = 1, mstop_max = 40, nthreads = 1L)
  f4 <- bgam(x, s$y[1:3000], seed.cv = 1, mstop_max = 40, nthreads = 4L)
  f1$call <- f4$call <- NULL
  expect_identical(f1, f4)
})

test_that("the knot quantiles are those of quantile()", {
  set.seed(3)
  for (x in list(stats::rnorm(101), round(stats::rnorm(40), 1), c(0, 0, 1, 1, 1, 2), stats::runif(10))) {
    for (k in c(1L, 4L, 20L)) {
      probs <- seq(0, 1, length.out = k + 2L)[seq(2L, k + 1L)]
      expect_identical(.bgam_quantile7(x, probs), as.numeric(stats::quantile(x, probs)))
    }
  }
  expect_null(names(.bgam_quantile7(c(a = 1, b = 3, c = 2), 0.5)))
})

test_that("the penalty calibration reaches the target degrees of freedom", {
  s <- .engine_setup(n = 250L, p = 3L, nknots = 12L)
  set.seed(4)
  designs <- list(s$dense[[1L]], s$dense[[2L]])
  xd <- sample(1:6, 250L, replace = TRUE)   # few distinct values: singular B'B
  kd <- c(rep(1, 4L), as.numeric(stats::quantile(xd, seq(0, 1, length.out = 8L)[2:7])), rep(6, 4L))
  designs[[3L]] <- bgam_bspline_basis_cpp(xd, kd, 3L)$B
  for (B in designs) {
    G <- crossprod(B)
    P <- bgam_diff_penalty_cpp(ncol(B), 2L)
    mu <- bgam_pencil_cpp(G, P)
    expect_length(mu, ncol(B))
    for (lam in c(0.01, 1, 250)) {
      expect_equal(sum(mu / (mu + lam * (1 - mu))), sum(diag(solve(G + lam * P, G))),
                   tolerance = 1e-8)
    }
    lam <- .bgam_lambda_from_df(G, P, 4)
    expect_equal(sum(diag(solve(G + lam * P, G))), 4, tolerance = 1e-6)
  }
  expect_identical(.bgam_lambda_from_df(crossprod(designs[[1L]]),
                                        bgam_diff_penalty_cpp(ncol(designs[[1L]]), 2L), 1e3), 0)
})
