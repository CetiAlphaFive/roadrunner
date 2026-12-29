# The faster routes of hal() through the path fitter (src/hal_scan.h, hal_sums.h,
# hal_paths.h, hal_cols.h, hal_eta.h, hal_bits.h, and the descent on cross
# products in enet_path.h).
#
# hal() hands the fitter the nonzero cells and the coordinate sets of its basis
# as attributes of the matrix. The same matrix without them is solved by the
# ordinary route of enet(), so the two fits must agree.

friedman <- function(n, p, seed) {
  set.seed(seed)
  x <- matrix(runif(n * p), n)
  y <- 10 * sin(pi * x[, 1] * x[, 2]) + 5 * x[, p] + rnorm(n)
  list(x = x, y = y)
}

# hal() and the ordinary route on the same basis
both <- function(d, smoothness, max_degree, num_knots, nthreads, ...) {
  f <- hal(d$x, d$y, smoothness = smoothness, max_degree = max_degree, num_knots = num_knots,
           seed = 1, nthreads = nthreads, ...)
  des <- roadrunner:::hal_design_cpp(sweep(d$x, 2, f$scale, "/"), f$basis$cols, f$basis$knots,
                                     as.integer(smoothness), FALSE)
  H <- roadrunner:::hal_dense_cpp(des$i, des$p, des$x, des$n)
  # (with hal()'s defaults where they are not enet()'s)
  e <- enet(H, d$y, alpha = 1, standardize = FALSE, lambda.min.ratio = 1e-4, nfolds = 10,
            seed = 1, nthreads = nthreads, ...)
  list(hal = f$fit, plain = e, H = H)
}

expect_same_fit <- function(b, info) {
  expect_equal(b$hal$lambda, b$plain$lambda, tolerance = 1e-10, info = info)
  expect_equal(b$hal$cvm, b$plain$cvm, tolerance = 1e-8, info = info)
  expect_equal(b$hal$lambda.min, b$plain$lambda.min, tolerance = 1e-10, info = info)
  expect_equal(as.matrix(coef(b$hal, s = b$plain$lambda)),
               as.matrix(coef(b$plain, s = b$plain$lambda)), tolerance = 1e-7,
               ignore_attr = TRUE, info = info)
}

# name, rows, predictors, smoothness, degree, knots
shapes <- list(
  # at most four columns per row: descent on the cross products
  list("cross products, ramps", 400, 3, 1, 2, c(40, 20)),
  # columns^2 / rows at most 800 with indicators: the same
  list("cross products, indicators", 400, 3, 0, 2, c(20, 10)),
  # above that: descent on bits, X b by coordinate set or from the bits
  list("bits, grid sums", 400, 3, 0, 2, c(40, 20)),
  list("bits, rows not a multiple of eight", 403, 3, 0, 2, c(60, 30)),
  # more columns than that: descent on the rows, sums on the knot grid
  list("grid sums, ramps", 120, 4, 1, 3, c(30, 15, 6)),
  # knot grids larger than the data: sparse dot products
  list("dot products, indicators", 120, 4, 0, 3, c(100, 50, 25)),
  # few enough columns for the ordinary cross products
  list("small basis", 300, 2, 1, 1, 50))

test_that("the fast routes give the fit of the ordinary route", {
  for (s in shapes) {
    d <- friedman(s[[2]], s[[3]], 21)
    for (nt in 1:2) {
      b <- both(d, s[[4]], s[[5]], s[[6]], nt)
      expect_same_fit(b, paste(s[[1]], nt))
    }
  }
})

test_that("they agree with weights, without an intercept and on given lambdas", {
  d <- friedman(400, 3, 22)
  w <- rep(c(1, 2, 0.5, 1), 100)
  expect_same_fit(both(d, 1, 2, c(40, 20), 2, weights = w), "weights")
  expect_same_fit(both(d, 1, 2, c(40, 20), 2, intercept = FALSE), "no intercept")
  expect_same_fit(both(d, 0, 2, c(40, 20), 2, lambda = c(1, 0.3, 0.1, 0.03)), "lambdas")
})

test_that("fold paths beside the full-data path do not depend on the threads", {
  # little noise: the full-data path stops early, and folds have to stop with it
  set.seed(23)
  x <- matrix(runif(360), 120)
  y <- as.numeric(x[, 1] > 0.5) + 2 * x[, 2] + rnorm(120, sd = 0.01)
  fit <- function(nt, ...) {
    f <- hal(x, y, smoothness = 0, max_degree = 2, seed = 1, nthreads = nt, ...)$fit
    f$nthreads_used <- NULL  # the one entry that should differ
    f
  }
  one <- fit(1)
  expect_lt(length(one$lambda), 100)
  for (nt in c(2, 4)) expect_identical(fit(nt), one)
  expect_identical(fit(3, dfmax = 10), fit(1, dfmax = 10))
})

test_that("fits that hang on exact zeros and weighted fits agree on indicators", {
  d <- friedman(400, 3, 24)
  w <- rep(c(1, 2, 0.5, 1), 100)
  expect_same_fit(both(d, 0, 2, c(40, 20), 2, weights = w), "weights")
  expect_same_fit(both(d, 0, 2, c(40, 20), 2, intercept = FALSE), "no intercept")
  expect_same_fit(both(d, 0, 2, c(40, 20), 2, dfmax = 20), "dfmax")
  expect_same_fit(both(d, 0, 2, c(40, 20), 2, relax = TRUE), "relax")
})

test_that("fits on bits do not depend on the threads", {
  d <- friedman(403, 3, 25)
  fit <- function(nt) {
    f <- hal(d$x, d$y, smoothness = 0, max_degree = 2, seed = 1, nthreads = nt)$fit
    f$nthreads_used <- NULL
    f
  }
  one <- fit(1)
  for (nt in c(2, 4)) expect_identical(fit(nt), one)
})

test_that("attributes that do not describe the matrix are ignored", {
  d <- friedman(150, 3, 26)
  for (s in 0:1) {
    b <- both(d, s, 2, c(20, 10), 1)
    f <- hal(d$x, d$y, smoothness = s, max_degree = 2, num_knots = c(20, 10), seed = 1)
    z <- sweep(d$x, 2, f$scale, "/")
    des <- roadrunner:::hal_design_cpp(z, f$basis$cols, f$basis$knots, s, FALSE)
    plain <- function(H) enet(H, d$y, standardize = FALSE, seed = 1, nthreads = 1)
    given <- function(H, cells, sets) {
      attr(H, "rr_hal_cells") <- cells
      attr(H, "rr_hal_sets") <- sets
      plain(H)
    }
    cells <- des[c("i", "p", "x")]
    sets <- list(z, f$basis$cols, f$basis$knots, s)
    H <- b$H
    ref <- plain(H)
    same <- function(e, r, info) {
      expect_equal(e$cvm, r$cvm, tolerance = 1e-8, info = info)
      expect_equal(as.matrix(coef(e)), as.matrix(coef(r)), tolerance = 1e-7, info = info)
    }
    same(given(H, cells, sets), ref, "right attributes")
    # row numbers and offsets out of range
    bad <- cells; bad$i[5] <- 150L
    same(given(H, bad, sets), ref, "row too large")
    bad <- cells; bad$i[5] <- -1L
    same(given(H, bad, sets), ref, "negative row")
    bad <- cells; bad$p[3] <- bad$p[2] - 1
    same(given(H, bad, sets), ref, "offsets go back")
    # the matrix changed after the attributes were made
    R <- H[150:1, ]
    same(given(R, cells, sets), plain(R), "rows reversed")
    C <- H[, ncol(H):1]
    same(given(C, cells, sets), plain(C), "columns reversed")
    # sets of other predictors
    bad <- sets; bad[[1]] <- z[, 3:1]
    same(given(H, cells, bad), ref, "other predictors")
    bad <- sets; bad[[2]][[1]] <- 9L
    same(given(H, cells, bad), ref, "no such predictor")
  }
})
