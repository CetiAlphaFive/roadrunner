# lda() and qda() against computations from the definitions, and their
# reproducibility.

gauss_post <- function(x, means, covs, prior) {
  # Posterior of a Gaussian class model: covs is a list of covariance matrices.
  s <- vapply(seq_along(prior), function(g) {
    d <- sweep(x, 2, means[g, ])
    -0.5 * rowSums((d %*% solve(covs[[g]])) * d) -
      0.5 * as.numeric(determinant(covs[[g]])$modulus) + log(prior[g])
  }, numeric(nrow(x)))
  s <- matrix(s, nrow(x))
  e <- exp(s - apply(s, 1, max))
  e / rowSums(e)
}

test_that("lda: pooled covariance and posterior match a by-hand computation", {
  set.seed(21)
  n <- 15
  x <- matrix(rnorm(n * 2), n, 2)
  y <- factor(rep(c("r", "s", "t"), each = 5))
  x[y == "s", 1] <- x[y == "s", 1] + 2
  x[y == "t", 2] <- x[y == "t", 2] - 2
  prior <- c(0.2, 0.3, 0.5)
  fit <- lda(x, y, prior = prior)
  m <- rbind(colMeans(x[1:5, ]), colMeans(x[6:10, ]), colMeans(x[11:15, ]))
  expect_equal(unname(fit$means), m, tolerance = 1e-14)
  xc <- x - m[as.integer(y), ]
  W <- crossprod(xc) / (n - 3)        # pooled within-class covariance
  S <- fit$scaling
  expect_equal(t(S) %*% W %*% S, diag(2), tolerance = 1e-12, ignore_attr = TRUE)
  xn <- matrix(rnorm(8), 4, 2)
  by_hand <- gauss_post(xn, m, list(W, W, W), prior)
  expect_lt(max(abs(predict(fit, xn) - by_hand)), 1e-13)
})

test_that("qda: per-class covariances and posterior match a by-hand computation", {
  set.seed(22)
  x <- matrix(rnorm(24), 12, 2)
  y <- factor(rep(1:3, each = 4))
  x[y == 2, ] <- x[y == 2, ] * 3 + 1
  fit <- qda(x, y)
  covs <- lapply(1:3, function(g) stats::cov(x[y == g, ]))
  m <- t(vapply(1:3, function(g) colMeans(x[y == g, ]), numeric(2)))
  for (g in 1:3) {
    Sg <- fit$scaling[, , g]
    expect_equal(t(Sg) %*% covs[[g]] %*% Sg, diag(2), tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(Sg[2, 1], 0)                        # upper triangular
    expect_equal(unname(fit$ldet[g]), 0.5 * as.numeric(determinant(covs[[g]])$modulus),
                 tolerance = 1e-12)
  }
  xn <- matrix(rnorm(10), 5, 2)
  expect_lt(max(abs(predict(fit, xn) - gauss_post(xn, m, covs, rep(1 / 3, 3)))), 1e-13)
})

test_that("predictions are byte-identical across thread counts and refits", {
  set.seed(23)
  n <- 8000
  p <- 40
  x <- matrix(rnorm(n * p), n, p)
  y <- factor(sample(c("a", "b", "c"), n, TRUE))
  x[, 1] <- x[, 1] + as.integer(y)
  xc <- cbind(x, x[, 1] + x[, 2] + 1e-6 * rnorm(n))   # takes the collinear path
  # Large enough for qda to fit its classes in parallel and for both
  # predictions to run their row blocks in parallel at nthreads = 4.
  l1 <- lda(x, y, nthreads = 1)
  l4 <- lda(x + 0, y, nthreads = 4)
  expect_identical(l1$scaling, l4$scaling)
  expect_identical(predict(l1, x), predict(l4, x))
  c1 <- suppressWarnings(lda(xc, y, nthreads = 1))
  c4 <- suppressWarnings(lda(xc + 0, y, nthreads = 4))
  expect_identical(c1$scaling, c4$scaling)
  expect_identical(predict(c1, xc), predict(c4, xc))
  q1 <- qda(x, y, nthreads = 1)
  q4 <- qda(x + 0, y, nthreads = 4)
  expect_identical(q1$scaling, q4$scaling)
  expect_identical(q1$ldet, q4$ldet)
  expect_identical(predict(q1, x), predict(q4, x))
  expect_identical(predict(qda(x, y, nthreads = 1), x), predict(q1, x))
})

test_that("fits use no random numbers and leave the RNG stream alone", {
  # lda() and qda() have no random component, so there is no seed: a repeated
  # fit after set.seed() is the same fit, and the stream is not advanced.
  set.seed(5)
  x <- matrix(rnorm(200), 50, 4)
  y <- factor(rep(1:2, 25))
  set.seed(9)
  state <- .Random.seed
  f1 <- lda(x, y)
  q1 <- qda(x, y)
  expect_identical(.Random.seed, state)
  set.seed(9)
  expect_identical(predict(lda(x, y), x), predict(f1, x))
  expect_identical(predict(qda(x, y), x), predict(q1, x))
})

test_that("posterior rows sum to one and follow the prior far from the data", {
  set.seed(24)
  x <- matrix(rnorm(300), 100, 3)
  y <- factor(rep(1:4, 25))
  fit <- lda(x, y)
  post <- predict(fit, x)
  expect_equal(rowSums(post), rep(1, 100), tolerance = 1e-14)
  # Classes with identical means: the posterior is the prior.
  x0 <- x - rowsum(x, y)[as.integer(y), ] / 25
  f0 <- lda(x0, y, prior = c(0.1, 0.2, 0.3, 0.4))
  expect_equal(unname(predict(f0, x0[1:3, ])), matrix(c(0.1, 0.2, 0.3, 0.4), 3, 4, byrow = TRUE),
               tolerance = 1e-10)
})
