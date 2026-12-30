# BUG-046: a discriminant vector beyond the rank of the between-class matrix
# was not zero.
#
# When more vectors are asked for than the between-class matrix has rank, the
# deflated matrix is zero in exact arithmetic and the extra vector is zero
# (dev/lean/core/RR/Plda/Deflate.lean, deflated_eq_zero_of_span). The solver
# tested `d > 0` for this, and rounding left d near 1e-31 times the leading
# one: the extra vector then repeated an earlier direction, which counted that
# direction twice in the distances and changed the predictions. With one
# predictor, three classes and the default K = 2 this happened in 38 of 40
# data sets.
#
# Now (RR/Plda/Rank.lean): the rank is at most min(p, G - 1), so later vectors
# are zero by rule (deflated_eq_zero_of_rank); below that bound a d that is at
# most 1e-20 times the first d, plus an allowance for the centring of the
# predictors, is treated as zero (Negligible).

eng <- function(x, y, G, K, lam, lam2 = 0, pen = 0L)
  roadrunner:::plda_fit_cpp(x, as.integer(y), as.integer(G), as.integer(K), lam, lam2, pen,
                            100L, 1e-6, 1L)$discrim

test_that("one predictor, three classes, default K = 2: the second vector is zero", {
  changed <- 0L
  for (seed in 1:40) {
    set.seed(seed)
    y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
    x <- matrix(rnorm(30) + as.integer(y), 30, 1)
    fit <- plda(x, y, lambda = 0.1, nthreads = 1L)
    expect_identical(fit$K, 2L)                              # K is kept as asked
    expect_identical(unname(fit$discrim), matrix(c(1, 0), 1, 2))
    fit1 <- plda(x, y, lambda = 0.1, K = 1L, nthreads = 1L)
    if (!identical(predict(fit, x), predict(fit1, x)) ||
        !identical(predict(fit, x, type = "posterior"), predict(fit1, x, type = "posterior")))
      changed <- changed + 1L
  }
  expect_identical(changed, 0L)                              # predictions differed in 34 of 40
})

test_that("K above the number of predictors: zero columns, the others untouched", {
  for (seed in 1:10) {
    set.seed(100 + seed)
    G <- 5L; p <- 2L
    y <- rep(seq_len(G), each = 8)
    x <- matrix(rnorm(40 * p), 40, p) + matrix(rnorm(G * p), G, p)[y, ]
    for (pen in 0:1) {
      D <- eng(x, y, G, 4L, 0.05, 0.1, pen)
      expect_true(all(D[, 3:4] == 0))
      expect_identical(D[, 1:2], eng(x, y, G, 2L, 0.05, 0.1, pen))
      expect_true(all(colSums(D[, 1:2]^2) > 0))
    }
  }
})

test_that("rank below min(p, G - 1): constant and repeated predictors, classes with the same rows", {
  for (shift in c(0, 1e3, 1e6)) for (n in c(40L, 2000L)) {
    set.seed(7)
    y <- rep(1:4, length.out = n)
    x1 <- rnorm(n) + y + shift
    x <- cbind(x1, 2 * x1, 7, 0.5 * x1 - 3)                  # rank one
    D <- eng(x, y, 4L, 3L, 0.1)
    expect_true(all(D[, 2:3] == 0), info = paste(shift, n))
    expect_equal(D[, 1], c(1, 1, 0, 1) / sqrt(3), tolerance = 1e-6, info = paste(shift, n))
  }
  # the last class has the rows of the first: three distinct class means, rank two
  set.seed(8)
  xb <- matrix(rnorm(30 * 5), 30, 5) + rep(1:3, each = 10)
  xb <- xb + matrix(rnorm(15), 3, 5)[rep(1:3, each = 10), ]
  x <- rbind(xb, xb[1:10, ]); y <- c(rep(1:3, each = 10), rep(4L, 10))
  for (sc in list(c(1, 0), c(1e-3, 1e6), c(1e5, -1e9))) {
    D <- eng(x * sc[1] + sc[2], y, 4L, 3L, 0.05)
    expect_true(all(D[, 3] == 0), info = sc[2])
    expect_true(all(colSums(D[, 1:2]^2) > 0), info = sc[2])
  }
})

test_that("a small but real direction is kept", {
  # third direction with between-class variance about 1e-10 of the leading one
  set.seed(9)
  y <- rep(1:4, each = 25)
  m <- rbind(c(3, 0, 0), c(-3, 0, 0), c(0, 2, 3e-5), c(0, -2, -3e-5))
  x <- matrix(rnorm(300), 100, 3) + m[y, ]
  x[, 3] <- m[y, 3] + 1e-5 * rep(c(1, -1, -1, 1, 0), 20)     # tiny within- and between-class spread
  D <- eng(x, y, 4L, 3L, 1e-4)
  expect_true(all(colSums(D^2) > 0.99))
  expect_equal(qr(D)$rank, 3L)
})

test_that("cross-validation no longer counts a repeated direction as a new K", {
  set.seed(1)
  y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
  x <- matrix(rnorm(30) + as.integer(y), 30, 1)
  folds <- { set.seed(0L); f <- integer(30); for (g in 1:3) { ig <- which(as.integer(y) == g)
    f[ig] <- sample(rep_len(1:3, length(ig))) }; f }
  r <- roadrunner:::plda_cv_inner_cpp(x, as.integer(y), as.integer(folds), 3L, 3L, 2L,
                                      roadrunner:::.plda_lambda_grid(), 0, 0L, 100L, 1e-6, 1L)
  expect_identical(r$err[, 1], r$err[, 2])                   # K = 2 adds nothing with one predictor
  fit <- plda(x, y, nfold = 3L, nthreads = 1L)
  expect_identical(fit$K, 1L)                                # ties go to the smallest K
})
