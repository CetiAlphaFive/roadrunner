# svm(): interface, agreement with e1071 (LIBSVM), reproducibility.
# The link to the Lean specification is in test-lean-svm.R.

sim_svm <- function(n = 300, p = 5, seed = 1) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", seq_len(p))))
  f <- x[, 1] * x[, 2] + sin(2 * x[, 3]) + 0.5 * x[, 4]
  list(x = x, f = f, y2 = factor(ifelse(f + 0.6 * rnorm(n) > 0, "yes", "no")),
       y4 = cut(f + 0.6 * rnorm(n), c(-Inf, -1, 0, 1, Inf), labels = c("a", "b", "c", "d")),
       z = f + 0.4 * rnorm(n))
}

# e1071's own fitter, fetched directly: inside the test environment a call to
# the generic e1071::svm() would find roadrunner's svm.default first.
e_svm <- function(...) getFromNamespace("svm.default", "e1071")(...)

test_that("two classes: same fit as e1071 for every kernel", {
  skip_if_not_installed("e1071")
  d <- sim_svm()
  for (kernel in c("rbf", "linear", "polynomial")) {
    ek <- if (kernel == "rbf") "radial" else kernel
    a <- svm(d$x, d$y2, kernel = kernel, cost = 2, coef0 = 1, tol = 1e-6, nthreads = 1)
    b <- e_svm(d$x, d$y2, kernel = ek, cost = 2, coef0 = 1, tolerance = 1e-6)
    expect_equal(sort(a$index), sort(b$index), info = kernel)
    da <- as.numeric(predict(a, d$x, type = "decision"))
    db <- as.numeric(attr(predict(b, d$x, decision.values = TRUE), "decision.values"))
    # e1071 takes the class of the first row as the positive one
    sgn <- if (b$labels[1] == 1L) 1 else -1
    expect_equal(da, sgn * db, tolerance = 1e-4, info = kernel)
    expect_equal(as.character(predict(a, d$x)), as.character(predict(b, d$x)), info = kernel)
  }
})

test_that("four classes: same machines and classes as e1071", {
  skip_if_not_installed("e1071")
  d <- sim_svm(400)
  a <- svm(d$x, d$y4, cost = 3, tol = 1e-6, nthreads = 2)
  b <- e_svm(d$x, d$y4, cost = 3, tolerance = 1e-6)
  expect_equal(nrow(a$pairs), 6L)
  expect_equal(sort(a$index), sort(b$index))
  pa <- predict(a, d$x); pb <- predict(b, d$x)
  expect_gte(mean(as.character(pa) == as.character(pb)), 0.995)
  expect_identical(levels(pa), levels(d$y4))
  expect_equal(a$fitted, pa)
})

test_that("regression: same fit as e1071", {
  skip_if_not_installed("e1071")
  d <- sim_svm()
  for (kernel in c("rbf", "linear")) {
    ek <- if (kernel == "rbf") "radial" else kernel
    a <- svm(d$x, d$z, kernel = kernel, cost = 2, epsilon = 0.2, tol = 1e-6, nthreads = 1)
    b <- e_svm(d$x, d$z, kernel = ek, cost = 2, epsilon = 0.2, tolerance = 1e-6)
    expect_equal(predict(a, d$x), as.numeric(predict(b, d$x)), tolerance = 1e-4, info = kernel)
    expect_equal(a$fitted, predict(a, d$x), tolerance = 1e-8)
    expect_equal(a$residuals, d$z - a$fitted)
  }
})

test_that("a fit does not depend on the number of threads, the build or the cache", {
  set.seed(2)
  n <- 1500
  x <- matrix(rnorm(n * 80), n)
  y <- factor(sign(x[, 1] + x[, 2]^2 - 1 + rnorm(n, sd = 0.5)))
  z <- x[, 1] + rnorm(n)
  a1 <- svm(x, y, nthreads = 1); a4 <- svm(x, y, nthreads = 4)
  expect_identical(a1$coefs, a4$coefs)
  expect_identical(a1$intercept, a4$intercept)
  expect_identical(predict(a1, x[1:200, ], type = "decision"),
                   predict(a4, x[1:200, ], type = "decision"))
  r1 <- svm(x, z, nthreads = 1); r4 <- svm(x, z, nthreads = 4)
  expect_identical(r1$coefs, r4$coefs)
  small <- svm(x, y, nthreads = 1, cache = 0.05)       # a handful of rows only
  expect_identical(small$coefs, a1$coefs)
  on <- roadrunner:::rr_simd_use_cpp(FALSE)
  b1 <- tryCatch(svm(x, y, nthreads = 1), finally = roadrunner:::rr_simd_use_cpp(TRUE))
  expect_identical(b1$coefs, a1$coefs)
  expect_identical(b1$intercept, a1$intercept)
})

test_that("shrinking changes the route, not the answer", {
  d <- sim_svm(1500, 6, seed = 3)
  for (y in list(d$y2, d$z)) {
    a <- svm(d$x, y, tol = 1e-7, shrinking = TRUE, nthreads = 1)
    b <- svm(d$x, y, tol = 1e-7, shrinking = FALSE, nthreads = 1)
    expect_true(a$converged && b$converged)
    expect_lte(a$gap, 1e-7)
    expect_equal(a$objective, b$objective, tolerance = 1e-7)
    expect_equal(as.numeric(predict(a, d$x[1:50, ], type = if (is.factor(y)) "decision" else "response")),
                 as.numeric(predict(b, d$x[1:50, ], type = if (is.factor(y)) "decision" else "response")),
                 tolerance = 1e-4)
  }
})

test_that("formula, data frame and matrix input agree; factors are expanded", {
  d <- sim_svm(200)
  df <- data.frame(d$x, g = factor(sample(c("u", "v", "w"), 200, TRUE)), y = d$y2)
  f1 <- svm(y ~ ., data = df, nthreads = 1)
  f2 <- svm(df[, setdiff(names(df), "y")], df$y, nthreads = 1)
  expect_equal(length(f1$xbar), 7L)
  expect_equal(predict(f1, df), predict(f2, df[, setdiff(names(df), "y")]))
  expect_equal(predict(f1, df), f1$fitted)
  # numeric only: formula against matrix
  df2 <- data.frame(d$x, z = d$z)
  g1 <- svm(z ~ ., data = df2, nthreads = 1)
  g2 <- svm(d$x, d$z, nthreads = 1)
  expect_equal(predict(g1, df2), predict(g2, d$x), tolerance = 1e-12)
  expect_output(print(f1), "Support vector machine")
  expect_output(print(g1), "regression")
})

test_that("scaling: predictions do not depend on the units of x or of y", {
  d <- sim_svm(200)
  x2 <- sweep(d$x, 2, c(10, 0.1, 3, 1000, 1), "*") + 5
  a <- svm(d$x, d$y2, tol = 1e-9, nthreads = 1); b <- svm(x2, d$y2, tol = 1e-9, nthreads = 1)
  expect_equal(predict(a, d$x, type = "decision"), predict(b, x2, type = "decision"),
               tolerance = 1e-6)
  r <- svm(d$x, d$z, tol = 1e-9, nthreads = 1)
  r2 <- svm(d$x, 100 * d$z + 7, tol = 1e-9, nthreads = 1)
  expect_equal(100 * predict(r, d$x) + 7, predict(r2, d$x), tolerance = 1e-6)
  # a constant column is centred only
  xc <- cbind(d$x, k = 3)
  cfit <- svm(xc, d$y2, tol = 1e-9, nthreads = 1)
  expect_equal(unname(cfit$x.scale[6]), 1)
  expect_equal(as.numeric(predict(cfit, xc, type = "decision")),
               as.numeric(predict(svm(d$x, d$y2, gamma = 1 / 6, tol = 1e-9, nthreads = 1), d$x,
                                  type = "decision")), tolerance = 1e-6)
})

test_that("weights are costs: weight 2 is the row twice; weight 0 leaves it out", {
  d <- sim_svm(120)
  w <- rep(1, 120); w[1:30] <- 2
  a <- svm(d$x, d$y2, weights = w, scale = FALSE, tol = 1e-10, nthreads = 1)
  b <- svm(d$x[c(1:120, 1:30), ], d$y2[c(1:120, 1:30)], scale = FALSE, tol = 1e-10, nthreads = 1)
  expect_equal(a$objective, b$objective, tolerance = 1e-8)
  expect_equal(predict(a, d$x, type = "decision"), predict(b, d$x, type = "decision"),
               tolerance = 1e-5)
  w0 <- rep(1, 120); w0[1:10] <- 0
  c1 <- svm(d$x, d$z, weights = w0, scale = FALSE, nthreads = 1)
  c2 <- svm(d$x[-(1:10), ], d$z[-(1:10)], scale = FALSE, nthreads = 1)
  expect_identical(c1$coefs, c2$coefs)
  expect_true(all(c1$index > 10))
  # class weights
  cw <- svm(d$x, d$y2, class.weights = c(yes = 5), tol = 1e-8, nthreads = 1)
  un <- svm(d$x, d$y2, tol = 1e-8, nthreads = 1)
  expect_gt(sum(predict(cw, d$x) == "yes"), sum(predict(un, d$x) == "yes"))
  bal <- svm(d$x, d$y2, class.weights = "balanced", nthreads = 1)
  expect_equal(unname(bal$class.weights), as.numeric(120 / (2 * table(d$y2))))
})

test_that("missing values, unused levels and bad input", {
  d <- sim_svm(150)
  xm <- d$x; xm[3, 2] <- NA
  expect_warning(f <- svm(xm, d$y2, nthreads = 1), "median-imputed")
  xn <- d$x[1:5, ]; xn[2, 1] <- NA
  expect_warning(pf <- predict(f, xn), "median-imputed")
  expect_false(anyNA(pf))
  g <- svm(d$x, d$y2, nthreads = 1)
  expect_warning(pg <- predict(g, xn), "NA predictions")
  expect_true(is.na(pg[2]) && !anyNA(pg[-2]))
  expect_warning(h <- svm(xm, d$y2, na.action = "omit", nthreads = 1), "dropped")
  expect_equal(h$N, 149L)
  y3 <- factor(as.character(d$y2), levels = c("no", "maybe", "yes"))
  expect_warning(u <- svm(d$x, y3, nthreads = 1), "no rows")
  expect_identical(levels(predict(u, d$x)), levels(y3))
  expect_error(svm(d$x, d$y2, cost = 0), "cost")
  expect_error(svm(d$x, d$y2, gamma = -1), "gamma")
  expect_error(svm(d$x, d$y2[-1]), "length")
  expect_error(svm(d$x, factor(rep("a", 150))), "two classes")
  expect_error(svm(d$x, d$y2, kernel = "polynomial", coef0 = -1), "coef0")
  expect_error(svm(d$x, d$y2, weights = rep(-1, 150)), "weights")
  expect_error(predict(g, d$x[, 1:3]), "column")
  expect_error(predict(svm(d$x, d$z, nthreads = 1), d$x, type = "votes"), "regression")
  expect_warning(svm(d$x, d$y2, max.iter = 3, nthreads = 1), "max.iter")
})

test_that("separable data and duplicated rows", {
  x <- rbind(cbind(c(0, 0, 1, 1), c(0, 1, 0, 1)), cbind(c(0, 0, 1, 1), c(0, 1, 0, 1)) + 5)
  y <- factor(rep(c("l", "r"), each = 4))
  f <- svm(x, y, kernel = "linear", scale = FALSE, cost = 100, tol = 1e-10, nthreads = 1)
  expect_equal(as.character(predict(f, x)), as.character(y))
  dv <- as.numeric(predict(f, x, type = "decision"))
  expect_true(all(abs(dv) >= 1 - 1e-8))                 # the margin is empty
  expect_equal(min(abs(dv)), 1, tolerance = 1e-8)
  xx <- x[rep(1:8, 3), ]; yy <- y[rep(1:8, 3)]
  f3 <- svm(xx, yy, kernel = "linear", scale = FALSE, cost = 100, tol = 1e-10, nthreads = 1)
  expect_equal(as.numeric(f3$w), as.numeric(f$w), tolerance = 1e-7)
  expect_equal(f3$intercept, f$intercept, tolerance = 1e-7)
})
