# test-bug-060-ares-exact-fit.R
#
# When the model reproduces the response (y exactly linear in a predictor, an
# exact hinge function, tiny n), the residual sum of squares is rounding error,
# about 1e-30 of the total sum of squares, and two tests of it against zero
# were decided by rounding:
#   * the forward pass stopped on "the best candidate lowers the residual sum of
#     squares by nothing", so a candidate that "lowered" 4e-29 to 3.9e-29 was
#     added before the pass stopped on `thresh` (one junk term or pair);
#   * the backward pass chose among the exactly fitted sizes by GCV values that
#     differed in rounding only, and returned the junk term in some cases
#     (y = 1 + x / 2 on 8 rows: intercept, x and a hinge at 4).
# The same happened to a response that was not fitted exactly once every knot
# was in the model (a predictor with few distinct values): a candidate with a
# reduction of 1e-16 of the total was added.
# A sum of squares now counts as zero when it is at most 1e-14 of the total sum
# of squares about the mean: the forward pass stops when the residual sum of
# squares is that small, a candidate with so small a reduction is no
# improvement, and of the sizes fitted exactly the smallest is returned.
#
# Lean: RR.Ares.step, stepRaw, step_exact, step_no_gain, step_some,
# step_eq_stepRaw, stepRaw_of_rss_zero; pickSizeTol, pickSizeTol_exact,
# pickSizeTol_rss_le, pickSizeTol_gcv_le, pickSizeTol_eq_pickSize; worked
# example exG (exG.step_2, exG.raw_2, exG.pick, exG.pick_raw).

terms_of <- function(m) {
  d <- m$dirs[m$selected.terms, , drop = FALSE]
  cu <- m$cuts[m$selected.terms, , drop = FALSE]
  sort(vapply(seq_len(nrow(d)), function(i) {
    j <- which(d[i, ] != 0)
    if (!length(j)) "1" else paste(sprintf("%d:%d:%.10g", j, d[i, j], cu[i, j]), collapse = "*")
  }, ""))
}
is_exact <- function(m) m$rss <= 1e-14 * m$rss.per.subset[1L]
# the sizes below the returned one do not fit exactly: it is the smallest
is_smallest <- function(m) {
  k <- length(m$selected.terms)
  k == 1L || all(m$rss.per.subset[seq_len(k - 1L)] > 1e-14 * m$rss.per.subset[1L])
}
exact_data <- function(seed, n = 60L) {
  set.seed(seed)
  X <- cbind(x1 = round(runif(n, -2, 2), 2), x2 = round(runif(n, -2, 2), 2), x3 = round(rnorm(n), 2))
  list(X = X, k1 = sort(X[, 1L])[n %/% 2L], k2 = sort(X[, 2L])[n %/% 3L], w = runif(n, 0.2, 3))
}

test_that("an exactly linear response gets one linear term or one hinge pair, and nothing else", {
  for (seed in 1:25) {
    d <- exact_data(seed, c(20L, 60L, 500L)[seed %% 3L + 1L])
    y <- 1 + 2 * d$X[, 1L]
    for (w in list(NULL, d$w)) for (deg in 1:2) {
      m <- ares(d$X, y, weights = w, degree = deg, nthreads = 1L)
      expect_equal(unname(m$dirs), rbind(c(0, 0, 0), c(2, 0, 0)), ignore_attr = TRUE)  # forward pass: no junk
      expect_equal(as.integer(m$selected.terms), 1:2)
      expect_equal(unname(coef(m)), c(1, 2), tolerance = 1e-10)
      m <- ares(d$X, y, weights = w, degree = deg, auto.linpreds = FALSE, nthreads = 1L)
      expect_equal(unname(m$dirs), rbind(c(0, 0, 0), c(1, 0, 0), c(-1, 0, 0)), ignore_attr = TRUE)
      expect_equal(as.integer(m$selected.terms), 1:3)
      expect_true(is_exact(m))
    }
  }
})

test_that("an exact hinge is returned alone; two exact hinges with nothing else", {
  runs <- reached <- 0L
  for (seed in 1:25) {
    d <- exact_data(seed)
    h1 <- pmax(0, d$X[, 1L] - d$k1); h2 <- pmax(0, d$k2 - d$X[, 2L])
    for (w in list(NULL, d$w)) for (al in c(TRUE, FALSE)) {
      # every data value may be a knot
      m <- ares(d$X, 2 + 3 * h1, weights = w, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
      expect_identical(terms_of(m), sort(c("1", sprintf("1:1:%.10g", d$k1))))
      expect_equal(nrow(m$dirs), 3L)                    # the pair of the knot, no further step
      expect_equal(unname(coef(m)), c(2, 3), tolerance = 1e-10)
      m <- ares(d$X, 0.1 + 0.3 * h2, weights = w, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
      expect_identical(terms_of(m), sort(c("1", sprintf("2:-1:%.10g", d$k2))))
      # two hinges in different predictors: the first step cannot hit a knot
      # exactly, so the forward pass holds more terms than the answer needs
      # (and now and then stops on `thresh` before the fit is exact)
      y2 <- 1 + 2 * h1 - 1.5 * h2
      m <- ares(d$X, y2, weights = w, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
      m0 <- ares(d$X, y2, weights = w, minspan = 1L, endspan = 1L, auto.linpreds = al, pmethod = "none",
                 nthreads = 1L)
      expect_identical(m0$dirs, m$dirs)
      runs <- runs + 1L
      if (m0$rss > 1e-14 * m$rss.per.subset[1L]) next
      reached <- reached + 1L
      expect_true(is_exact(m))
      expect_true(is_smallest(m))
      expect_equal(unname(predict(m, d$X)), y2, tolerance = 1e-9)
    }
  }
  expect_gte(reached, 0.9 * runs)
})

test_that("with the knots where the truth has them the answer is the truth", {
  # the sum of two hinges on a grid where the greedy first step lands on a true knot
  x1 <- rep(0:9, each = 6L); x2 <- rep(0:5, 10L)
  X <- cbind(a = x1, b = x2)
  y <- 1 + 2 * pmax(0, x1 - 4) + 0.01 * pmax(0, x2 - 2)
  for (al in c(TRUE, FALSE)) for (w in list(NULL, 1 + (seq_along(y) %% 4))) {
    m <- ares(X, y, weights = w, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
    expect_identical(terms_of(m), sort(c("1", "1:1:4", "2:1:2")))
    expect_equal(unname(coef(m))[order(m$selected.terms)], c(1, 2, 0.01), tolerance = 1e-9)
  }
})

test_that("the answer does not depend on the order of the rows or the number of threads", {
  for (seed in 1:15) {
    d <- exact_data(seed)
    ys <- list(1 + 2 * d$X[, 1L], 2 + 3 * pmax(0, d$X[, 1L] - d$k1),
               1 + 2 * pmax(0, d$X[, 1L] - d$k1) - 1.5 * pmax(0, d$k2 - d$X[, 2L]))
    for (y in ys) for (al in c(TRUE, FALSE)) {
      m <- ares(d$X, y, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
      o <- sample(nrow(d$X))
      mo <- ares(d$X[o, ], y[o], minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = 1L)
      expect_identical(m$dirs, mo$dirs)
      expect_identical(m$cuts, mo$cuts)
      expect_identical(m$selected.terms, mo$selected.terms)
      for (nt in c(2L, 4L)) {
        mt <- ares(d$X, y, minspan = 1L, endspan = 1L, auto.linpreds = al, nthreads = nt)
        expect_identical(mt[c("dirs", "cuts", "selected.terms", "coefficients", "rss.per.subset")],
                         m[c("dirs", "cuts", "selected.terms", "coefficients", "rss.per.subset")])
      }
    }
  }
})

test_that("very small n", {
  # 8 rows, y = 1 + x / 2: was intercept + x + h(x - 4)
  X <- cbind(a = c(1, 2, 4, 7, 11, 12, 15, 20), b = c(3, 1, 4, 1, 5, 9, 2, 6))
  m <- ares(X, 1 + 0.5 * X[, 1L], nthreads = 1L)
  expect_equal(unname(m$dirs), rbind(c(0, 0), c(2, 0)), ignore_attr = TRUE)
  expect_equal(unname(coef(m)), c(1, 0.5), tolerance = 1e-12)
  m <- ares(X, 1 + 0.5 * X[, 1L], auto.linpreds = FALSE, nthreads = 1L)
  expect_equal(nrow(m$dirs), 3L)
  expect_true(is_exact(m))
  # 5 rows
  X <- cbind(a = c(1, 2, 4, 7, 11), b = c(3, 1, 4, 1, 5))
  m <- ares(X, 2 * X[, 1L], nthreads = 1L)
  expect_equal(unname(m$dirs), rbind(c(0, 0), c(2, 0)), ignore_attr = TRUE)
  expect_equal(unname(coef(m)), c(0, 2), tolerance = 1e-12)
  # a size whose GCV is infinite is not returned for its zero residual sum of
  # squares: 5 rows, a pair (3 terms, 5 effective parameters)
  m <- ares(X, 2 * X[, 1L], auto.linpreds = FALSE, nthreads = 1L)
  expect_equal(nrow(m$dirs), 3L)
  expect_identical(m$gcv.per.subset[3L], Inf)
  expect_equal(length(m$selected.terms), 2L)
  # 3 rows: no eligible knot
  m <- ares(cbind(a = c(1, 2, 4)), c(1, 3, 2), nthreads = 1L)
  expect_equal(as.integer(m$selected.terms), 1L)
})

test_that("a constant response in the engine is the intercept alone", {
  # ares() refuses a constant response before the engine is called (BUG-007);
  # the engine itself, and a response constant up to its last digit
  set.seed(4)
  X <- matrix(rnorm(120), 40L, 3L)
  for (y in list(rep(3, 40L), rep(0, 40L), rep(-1e6, 40L))) {
    f <- roadrunner:::mars_fit_cpp(X, y, 1L, 21L, 2, 0.001, 0L, 0L, 2L, 1L, 20L, 1, 21L, 0L, 0L, 1L, 0L, 0L)
    expect_equal(nrow(f$dirs), 1L)
    expect_equal(as.integer(f$selected.terms), 1L)
    expect_equal(unname(f$coefficients), y[1L])
  }
  y <- rep(3, 40L); y[7L] <- 3 + 4.440892e-16
  m <- ares(X, y, nthreads = 1L)
  expect_true(all(is.finite(coef(m))))
  expect_equal(unname(predict(m, X)), y, tolerance = 1e-12)
})

test_that("a candidate with a reduction at the level of rounding is not added", {
  # not an exact fit: a 0/1 response on a predictor with 19 values. Once the
  # useful knots are in, the best candidate lowers the residual sum of squares
  # by about 1e-16 of the total; it was added as a 12th term
  X <- as.matrix(cars[, 1L, drop = FALSE])
  y <- as.numeric(cars$dist > median(cars$dist))
  m <- ares(X, y, nthreads = 1L)
  expect_equal(nrow(m$dirs), 11L)
  expect_equal(as.integer(m$selected.terms), c(1L, 4L, 10L))
})

test_that("a response that is not fitted exactly is fitted as by the rules without the tolerance", {
  # step_eq_stepRaw, pickSizeTol_eq_pickSize: the size is the GCV rule's, and
  # the forward pass ends by `thresh` or `nk`, far above the tolerance
  for (seed in 1:20) {
    set.seed(seed)
    n <- 120L
    X <- matrix(round(rnorm(n * 3L), 1), n, 3L)
    y <- sin(X[, 1L]) + pmax(0, X[, 2L]) + rnorm(n, sd = c(1e-3, 0.3)[seed %% 2L + 1L])
    m <- ares(X, y, degree = 1L + seed %% 2L, nthreads = 1L)
    r <- m$rss.per.subset
    expect_gt(min(r) / r[1L], 1e-10)
    g <- m$gcv.per.subset
    expect_equal(length(m$selected.terms), max(which(g == min(g))))
  }
})
