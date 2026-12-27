# test-bug-041-real-data-stress.R
#
# Failures found by running every fitter on 56 real data sets (raw columns,
# held-out rows). Each block is the smallest case that shows the failure.

d41 <- local({
  set.seed(41)
  n <- 120
  d <- data.frame(x = rnorm(n), z = runif(n))
  d$y <- d$x^2 + d$z + rnorm(n) / 10
  d$b <- factor(ifelse(d$y > stats::median(d$y), "b", "a"))
  d$o <- cut(d$x, c(-Inf, -0.7, 0, 0.7, Inf), labels = c("p", "q", "r", "s"),
             ordered_result = TRUE)
  d
})

# The regression and the two-class fitters that build a numeric design.
reg41 <- list(
  ares = function(...) ares(..., nthreads = 1),
  krls = function(...) krls(..., nthreads = 1),
  ols  = function(...) ols(..., singular.ok = TRUE, nthreads = 1),
  bgam = function(...) bgam(..., seed.cv = 1, nthreads = 1),
  enet = function(...) enet(..., seed = 1, nthreads = 1),
  bart = function(...) bart(..., seed = 1, n.samples = 20, n.burn = 20, nthreads = 1))
cls41 <- list(
  logreg = function(...) logreg(..., singular.ok = TRUE, nthreads = 1),
  plda   = function(...) plda(..., lambda = 0.01, autotune = FALSE, nthreads = 1),
  lda    = function(...) lda(..., nthreads = 1))
pred41 <- function(fit, newdata) {
  p <- if (inherits(fit, "plda")) predict(fit, newdata, type = "posterior") else
    predict(fit, newdata)
  if (is.list(p)) p <- p$fit
  unname(as.matrix(p))
}

test_that("scale(), poly() keep their training basis in predict()", {
  small <- d41[1:5, ]
  for (nm in names(c(reg41, cls41))) {
    f <- if (nm %in% names(reg41)) y ~ scale(x) + poly(z, 2) else b ~ scale(x) + poly(z, 2)
    fit <- suppressWarnings(c(reg41, cls41)[[nm]](f, data = d41))
    expect_equal(pred41(fit, small), pred41(fit, d41)[1:5, , drop = FALSE],
                 tolerance = 1e-8, info = nm)
  }
  # and the fit itself is that of lm()
  expect_equal(as.numeric(predict(ols(y ~ scale(x) + poly(z, 2), data = d41), small)),
               as.numeric(predict(lm(y ~ scale(x) + poly(z, 2), data = d41), small)),
               tolerance = 1e-8)
})

test_that("ordered factors predict, also from character or plain factor newdata", {
  as_chr <- function(d) { d$o <- as.character(d$o); d }
  as_fac <- function(d) { d$o <- factor(as.character(d$o)); d }
  for (nm in names(c(reg41, cls41))) {
    fitter <- c(reg41, cls41)[[nm]]
    yv <- if (nm %in% names(reg41)) d41$y else d41$b
    f <- if (nm %in% names(reg41)) y ~ o + z else b ~ o + z
    for (fit in list(suppressWarnings(fitter(d41[c("o", "z")], yv)),
                     suppressWarnings(fitter(f, data = d41)))) {
      p <- pred41(fit, d41)
      expect_equal(pred41(fit, as_chr(d41)), p, info = nm)
      expect_equal(pred41(fit, as_fac(d41)), p, info = nm)
    }
  }
})

test_that("columns of newdata are matched by name", {
  X <- d41[c("x", "z")]
  for (nm in names(c(reg41, cls41))) {
    yv <- if (nm %in% names(reg41)) d41$y else d41$b
    fit <- suppressWarnings(c(reg41, cls41)[[nm]](X, yv))
    p <- pred41(fit, X)
    expect_equal(pred41(fit, X[2:1]), p, info = nm)
    expect_equal(pred41(fit, cbind(X[2:1], junk = "k")), p, info = nm)
    expect_equal(pred41(fit, as.matrix(X)[, 2:1]), p, info = nm)
    expect_equal(pred41(fit, unname(as.matrix(X))), p, info = nm)
    expect_error(pred41(fit, X["x"]), "missing columns|lacks column", info = nm)
  }
  fit <- qda(X, d41$b)
  expect_equal(predict(fit, X[2:1]), predict(fit, X))
  sp <- Matrix::Matrix(as.matrix(X), sparse = TRUE)
  fit <- enet(sp, d41$y, seed = 1)
  expect_equal(predict(fit, sp[, 2:1]), predict(fit, sp))
})

test_that("meep matches newdata by name and refuses missing columns", {
  X <- d41[c("x", "z")]
  fit <- suppressWarnings(meep(X, d41$b, learners = c("plda", "logreg"), seed = 1))
  p <- predict(fit, X)
  expect_equal(predict(fit, X[2:1]), p)
  expect_equal(predict(fit, cbind(X, junk = 1)), p)
  expect_error(predict(fit, X["x"]), "missing columns: z")
  expect_error(predict(fit, as.matrix(X)[, 1, drop = FALSE]), "1 column")
  chr <- suppressWarnings(meep(X, as.character(d41$b), learners = c("plda", "logreg"), seed = 1))
  expect_equal(predict(chr, X), p)
})

test_that("a constant column beside a factor does not break ares' predict", {
  X <- data.frame(k = 1, d41[c("o", "x")])
  X$o <- factor(as.character(X$o))
  fit <- suppressWarnings(ares(X, d41$y))
  expect_equal(predict(fit, X), as.numeric(fit$fitted.values), tolerance = 1e-10)
})

test_that("a factor with one level is a constant, not a contrasts error", {
  X <- data.frame(one = factor("k"), d41[c("x", "z")])
  for (nm in setdiff(names(c(reg41, cls41)), c("krls", "lda"))) {
    yv <- if (nm %in% names(reg41)) d41$y else d41$b
    fit <- suppressWarnings(c(reg41, cls41)[[nm]](X, yv))
    without <- suppressWarnings(c(reg41, cls41)[[nm]](X[-1], yv))
    expect_length(pred41(fit, X[1:3, ]), length(pred41(without, X[1:3, ])))
    if (nm != "bart")
      expect_equal(pred41(fit, X), pred41(without, X), tolerance = 1e-6, info = nm)
  }
  # krls() and lda() refuse constant columns, and say which
  expect_error(krls(X, d41$y), "constant\\(s\\): one")
  expect_error(lda(X, d41$b), "one constant")
})

test_that("logical and date columns are numbers, and zero rows are allowed", {
  X <- data.frame(l = d41$x > 0, m = d41$z > 0.5)
  Xd <- data.frame(day = as.Date("2020-01-01") + seq_len(nrow(d41)), z = d41$z)
  for (nm in names(c(reg41, cls41))) {
    yv <- if (nm %in% names(reg41)) d41$y else d41$b
    fitter <- c(reg41, cls41)[[nm]]
    expect_equal(pred41(suppressWarnings(fitter(X, yv)), X),
                 pred41(suppressWarnings(fitter(X + 0, yv)), X + 0), info = nm)
    fit <- suppressWarnings(fitter(Xd, yv))
    expect_equal(pred41(fit, Xd),
                 pred41(suppressWarnings(fitter(transform(Xd, day = as.numeric(day)), yv)),
                        transform(Xd, day = as.numeric(day))), info = nm)
    expect_identical(nrow(pred41(fit, Xd[0, ])), 0L, info = nm)
  }
  fit <- ferns(Xd, d41$b, seed = 1)
  expect_length(predict(fit, Xd[1:4, ]), 4L)
  expect_error(ols(data.frame(d41["x"], q = I(as.list(d41$z))), d41$y), "not numeric: q")
})

test_that("duplicated column names are refused", {
  X <- d41[c("x", "z")]
  names(X) <- c("x", "x")
  expect_error(ols(X, d41$y), "duplicated column names: x")
  expect_error(lda(X, d41$b), "duplicated column names: x")
})

test_that("krls first differences equal the definition", {
  set.seed(42)
  X <- cbind(a = rbinom(70, 1, 0.3), v = rnorm(70), c = ifelse(runif(70) < 0.1, 5, 2))
  y <- X[, "a"] * X[, "v"] + rnorm(70) / 4
  for (args in list(list(), list(sigma = 0.01), list(whichkernel = "linear"))) {
    fit <- do.call(krls, c(list(X, y), args))
    for (j in c("a", "c")) {
      X1 <- X0 <- X
      X1[, j] <- max(X[, j])
      X0[, j] <- min(X[, j])
      p <- predict(fit, rbind(X1, X0), se.fit = TRUE)
      h <- rep(c(1, -1) / 70, each = 70)
      expect_equal(unname(fit$derivatives[, j]), p$fit[1:70] - p$fit[71:140], tolerance = 1e-8)
      expect_equal(unname(fit$avgderivatives[, j]), sum(h * p$fit), tolerance = 1e-8)
      expect_equal(unname(fit$var.avgderivatives[, j]),
                   2 * drop(t(h) %*% p$vcov.fit %*% h), tolerance = 1e-8)
    }
  }
})

test_that("ll_regression_frf corrects on the numeric predictors when there are factors", {
  X <- data.frame(o = factor(as.character(d41$o)), d41[c("x", "z")])
  fit <- ll_regression_frf(X, d41$y, num.trees = 20, num.threads = 1, seed = 1)
  expect_identical(predict(fit, X),
                   predict(fit, X, linear.correction.variables = 2:3))
})

test_that("boosted_trees explains formula terms it cannot use", {
  expect_error(boosted_trees(y ~ x * z, data = d41), "interaction terms")
  expect_error(boosted_trees(y ~ poly(x, 2), data = d41), "is a matrix")
  fit <- boosted_trees(d41[c("x", "z")], d41$y, iterations = 5, seed = 1)
  expect_error(predict(fit, data.frame(x = factor("a"), z = 1)), "was numeric in training")
})

test_that("ares() fits do not depend on the units of the data", {
  set.seed(5)
  n <- 300
  x <- rnorm(n)
  z <- runif(n)
  y <- sin(2 * x) + z^2 + rnorm(n) / 5
  r2 <- function(f, y) 1 - sum((y - f)^2) / sum((y - mean(y))^2)
  for (alp in c(FALSE, TRUE)) for (deg in 1:2) {
    fit <- function(x, y) {
      X <- cbind(x = x, z = z)
      f <- ares(X, y, degree = deg, auto.linpreds = alp, nthreads = 2)
      p <- predict(f, X)
      expect_equal(as.numeric(p), as.numeric(f$fitted.values), tolerance = 1e-6)
      expect_equal(f$rss, sum((y - f$fitted.values)^2), tolerance = 1e-5)
      r2(f$fitted.values, y)
    }
    base <- fit(x, y)
    for (k in 10^c(-15, -8, -5, 7, 15)) {
      expect_gt(fit(x * k, y), base - 0.01)
      expect_gt(fit(x, y * k), base - 0.01)
    }
    for (o in 10^c(6, 9)) {
      expect_gt(fit(x + o, y), base - 0.01)
      expect_gt(fit(x, y + o), base - 0.01)
    }
  }
})

test_that("ares() maps knots back to data values and tunes in odd units", {
  set.seed(6)
  n <- 200
  t0 <- 1.7e9 + sort(sample(1e5, n))
  z <- rnorm(n)
  y <- 1e12 * (abs(t0 - t0[90]) / 2e4 + z + rnorm(n) / 5)
  X <- cbind(t0 = t0, z = z)
  f <- ares(X, y, nthreads = 2)
  k <- f$cuts[abs(f$dirs[, 1]) == 1, 1]
  expect_true(all(k %in% t0))
  for (g in list(ares(X, y, autotune = TRUE, nthreads = 2),
                 ares(X, y, pmethod = "cv", nfold = 3, nthreads = 2),
                 ares(X, y, weights = runif(n), nthreads = 2))) {
    expect_gt(cor(predict(g, X), y)^2, 0.9)
  }
})

test_that("means encoding takes blank levels, dates and levels with only missing values", {
  set.seed(7)
  n <- 120
  d <- data.frame(g = factor(sample(c("", "a", "b", "c"), n, TRUE)),
                  z = rnorm(n), day = as.Date("2024-01-01") + sample(300, n),
                  when = as.POSIXct("2024-01-01", tz = "UTC") + 1e5 * runif(n))
  d$z[d$g == "b"] <- NA
  y <- as.numeric(d$g) + rnorm(n) / 5
  e <- rr_encode_factors(d, "means")
  expect_true(all(is.finite(e$x[!is.na(d$z), ])))
  expect_false(any(is.nan(e$x)))
  expect_equal(e$x, rr_encode_apply(d, e$encoding_info)$x)
  expect_equal(unname(e$x[d$g == "", "g_mean_z"][1]), mean(d$z[d$g == ""]))
  expect_false(any(is.nan(rr_encode_factors(d, "means", folds = rep(1:3, 40))$x)))
  for (enc in c("means", "integer", "auto")) {
    f <- suppressWarnings(ares(d, y, encoding = enc, nthreads = 2))
    expect_true(all(is.finite(predict(f, d))))
  }
  d2 <- transform(d, empty = NA_real_)
  expect_error(suppressWarnings(ares(d2, y, encoding = "means")), "entirely NA.*empty")
  m <- suppressWarnings(meep(d, y, rbinom(n, 1, 0.5), learners = c("ares", "ols"),
                             folds = 2, nthreads = 2))
  expect_s3_class(m, "meep")
})

test_that("zero rows of newdata work beside a one-level factor", {
  set.seed(8)
  d <- data.frame(g = factor(rep("only", 60)), h = factor(rep(c("u", "v"), 30)),
                  z = rnorm(60))
  y <- d$z + rnorm(60) / 5
  for (fn in list(ares, ols, enet, bgam, bart)) {
    f <- suppressWarnings(fn(d, y, nthreads = 2))
    expect_length(as.numeric(predict(f, d[0, ])), 0L)
  }
})

test_that("ares() does not mistake a column in tiny units for a constant", {
  x <- cbind(a = 1e-18 * (1:50), b = rep(c(1, 2), 25))
  expect_no_warning(f <- ares(x, sqrt(1:50), nthreads = 2))
  expect_gt(cor(f$fitted.values, sqrt(1:50)), 0.99)
})

test_that("ares() finds a strong trend in a handful of rows", {
  # the automatic endspan used to leave no knot to try, so the fit was a constant
  for (n in c(8, 12, 16)) {
    set.seed(n)
    x <- cbind(a = seq_len(n), b = rnorm(n))
    y <- 3 * x[, 1] + rnorm(n) / 10
    expect_gt(cor(ares(x, y, nthreads = 2)$fitted.values, y)^2, 0.95)
  }
})
