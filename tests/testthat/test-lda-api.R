# Interface, argument checking and degenerate inputs for lda() and qda().

lda_toy <- function(n = 90, p = 3, K = 3, seed = 1) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("v", seq_len(p))))
  y <- factor(rep(letters[seq_len(K)], length.out = n))
  x[, 1] <- x[, 1] + as.integer(y)
  list(x = x, y = y)
}

test_that("bad arguments stop with clear messages", {
  d <- lda_toy()
  x <- d$x
  y <- d$y
  expect_error(lda(x, y, tol = 0), "`tol` must be a single positive number")
  expect_error(lda(x, y, tol = c(1e-4, 1e-5)), "`tol`")
  for (f in list(lda, qda)) {
    expect_error(f(x, y, prior = c(0.5, 0.5)), "`prior` has length 2; it needs one entry per level of `y` \\(3\\)")
    expect_error(f(x, y, prior = c(1.2, -0.1, -0.1)), "non-negative and sum to 1")
    expect_error(f(x, y, prior = c(0.5, 0.5, 0.5)), "non-negative and sum to 1")
    expect_error(f(x, y, prior = c(0.5, NA, 0.5)), "without missing values")
    expect_error(f(x, y[-1]), "`y` has length 89 but `x` has 90 rows")
    y_na <- y
    y_na[3] <- NA
    expect_error(f(x, y_na), "missing class labels")
    expect_error(f(x, y, nthreads = -1), "`nthreads` must be a single non-negative integer")
    expect_error(f(matrix(letters[1:6], 3), factor(1:3)), "`x` must be numeric")
    x_inf <- x
    x_inf[2, 2] <- Inf
    expect_error(f(x_inf, y), "NaN or \\+/-Inf")
    expect_error(f(x, factor(rep("a", nrow(x)))), "at least two classes")
  }
  # The documented tolerance on the prior sum: five decimal places.
  expect_silent(lda(x, y, prior = c(0.5, 0.25, 0.25 + 4e-6)))
  expect_error(lda(x, y, prior = c(0.5, 0.25, 0.25 + 6e-6)), "sum to 1")
  fit <- lda(x, y)
  expect_error(predict(fit), "`newdata` is required")
  expect_error(predict(fit, x[, 1:2]), "has 2 column\\(s\\); the fit expects 3")
  expect_error(predict(qda(x, y), x[, 1:2]), "the fit expects 3")
})

test_that("a predictor constant within classes stops lda, governed by tol", {
  d <- lda_toy()
  x <- d$x
  x[, 2] <- as.integer(d$y)             # constant within every class
  expect_error(lda(x, d$y), "predictor\\(s\\) v2 constant within classes")
  x2 <- d$x
  x2[, 3] <- x2[, 3] * 1e-5             # within-class sd about 1e-5
  expect_error(lda(x2, d$y), "v3 constant within classes")
  expect_s3_class(lda(x2, d$y, tol = 1e-7), "lda_rr")
})

test_that("collinear predictors make lda warn and drop the dependent direction", {
  d <- lda_toy()
  xc <- cbind(d$x, v4 = d$x[, 1] + d$x[, 2])
  expect_warning(fit <- lda(xc, d$y), "predictors are collinear; 3 of 4 within-class directions kept")
  expect_identical(fit$rank, 3L)
  post <- predict(fit, xc)
  expect_true(all(is.finite(post)))
  expect_equal(rowSums(post), rep(1, nrow(xc)), tolerance = 1e-12)
})

test_that("qda stops on a class with too few rows or a singular covariance", {
  d <- lda_toy(p = 3)
  keep <- c(which(d$y != "c"), which(d$y == "c")[1:3])   # class c has p = 3 rows
  expect_error(qda(d$x[keep, ], d$y[keep]), "at least p \\+ 1 = 4 rows; too few in: c")
  keep4 <- c(which(d$y != "c"), which(d$y == "c")[1:4])
  expect_s3_class(qda(d$x[keep4, ], d$y[keep4]), "qda_rr")
  x <- d$x
  x[d$y == "b", 2] <- 3                 # constant within class b only
  expect_error(qda(x, d$y), "covariance matrix of class b is singular")
  expect_error(qda(cbind(d$x, d$x[, 1] - d$x[, 2]), d$y), "class a is singular")
})

test_that("an empty class level is dropped by lda with a warning and stops qda", {
  d <- lda_toy()
  y4 <- factor(as.character(d$y), levels = c("a", "b", "c", "d"))
  expect_warning(fit <- lda(d$x, y4), "class level\\(s\\) d have no rows")
  expect_identical(colnames(predict(fit, d$x)), c("a", "b", "c"))
  expect_identical(levels(predict(fit, d$x, type = "class")), c("a", "b", "c", "d"))
  expect_warning(fitp <- lda(d$x, y4, prior = rep(0.25, 4)), "no rows")
  expect_equal(unname(fitp$prior), rep(0.25, 3))
  expect_error(qda(d$x, y4), "too few in: d")
})

test_that("formula and x / y interfaces agree for K = 2 and K = 3", {
  for (K in 2:3) {
    d <- lda_toy(K = K, seed = K)
    df <- data.frame(d$x, cls = d$y)
    for (f in list(lda, qda)) {
      a <- f(d$x, d$y)
      b <- f(cls ~ ., data = df)
      expect_equal(unname(predict(a, d$x)), unname(predict(b, df)), tolerance = 1e-14)
      expect_identical(predict(a, d$x, type = "class"), predict(b, df, type = "class"))
      expect_identical(dim(predict(b, df)), c(nrow(df), K))
    }
  }
  # Terms that are not plain numeric columns go through the model matrix.
  d <- lda_toy()
  df <- data.frame(d$x, cls = d$y)
  df$v3 <- as.integer(round(10 * df$v3))
  xm <- cbind(df$v1, df$v2^2, df$v3)
  for (f in list(lda, qda)) {
    a <- f(xm, d$y)
    b <- f(cls ~ v1 + I(v2^2) + v3, data = df)
    expect_equal(unname(predict(a, xm)), unname(predict(b, df)), tolerance = 1e-14)
  }
  # A factor term fitted through the model matrix is never read back as a
  # plain numeric column at predict time.
  df$g <- factor(ifelse(df$v2 > 0, "hi", "lo"))
  fg <- lda(cls ~ v1 + g, data = df)
  nd <- df
  nd$g <- as.numeric(nd$g == "hi")
  # model.frame() also warns that `g` is not a factor; the error is what counts.
  expect_error(suppressWarnings(predict(fg, nd)), "fitted with type")
})

test_that("factor and ordered predictors work through data frames and formulas", {
  set.seed(4)
  n <- 120
  df <- data.frame(a = rnorm(n), b = rnorm(n),
                   f = factor(sample(c("u", "v", "w"), n, TRUE)),
                   o = factor(sample(c("lo", "mid", "hi"), n, TRUE),
                              levels = c("lo", "mid", "hi"), ordered = TRUE))
  y <- factor(sample(c("p", "q"), n, TRUE))
  df$a <- df$a + (y == "q")
  for (f in list(lda, qda)) {
    a <- f(df, y)
    b <- f(cls ~ ., data = cbind(df, cls = y))
    expect_equal(predict(a, df), predict(b, df), tolerance = 1e-12)
    nd <- df[1:3, ]
    nd$f <- as.character(nd$f)
    nd$f[2] <- "zz"
    expect_error(predict(a, nd), "level\\(s\\) not seen in training")
    expect_error(predict(b, nd), "new levels zz")
  }
})

test_that("missing predictors follow na.action at fit and predict time", {
  d <- lda_toy()
  x <- d$x
  x[c(2, 5), 1] <- NA
  expect_warning(fit <- lda(x, d$y), "median-imputed 2 NA")
  expect_named(fit$na.medians, colnames(x))
  expect_warning(post <- predict(fit, x), "median-imputed")
  expect_true(all(is.finite(post)))
  expect_warning(fo <- qda(x, d$y, na.action = "omit"), "dropped 2 incomplete")
  expect_identical(fo$N, nrow(x) - 2L)
  expect_warning(po <- predict(fo, x), "will return NA")
  expect_true(all(is.na(po[c(2, 5), ])))
  expect_true(all(is.finite(po[-c(2, 5), ])))
  expect_warning(cl <- predict(fo, x, type = "class"), "will return NA")
  expect_true(all(is.na(cl[c(2, 5)])))
})

test_that("class predictions, print and summary", {
  d <- lda_toy()
  fit <- lda(d$x, d$y, prior = c(0.5, 0.5, 0))
  cl <- predict(fit, d$x, type = "class")
  expect_s3_class(cl, "factor")
  expect_identical(levels(cl), levels(d$y))
  expect_false(any(cl == "c"))
  expect_true(all(predict(fit, d$x)[, "c"] == 0))
  q <- qda(d$x, d$y)
  expect_output(print(fit), "Linear discriminant analysis")
  expect_output(print(q), "Quadratic discriminant analysis")
  expect_s3_class(summary(fit), "summary.lda_rr")
  expect_output(print(summary(fit)), "Discriminant dimensions")
  expect_output(print(summary(q)), "Half log-determinant")
})

test_that("fits survive a saveRDS round trip", {
  d <- lda_toy()
  for (fit in list(lda(cls ~ ., data = data.frame(d$x, cls = d$y)), qda(d$x, d$y))) {
    path <- tempfile(fileext = ".rds")
    saveRDS(fit, path)
    back <- readRDS(path)
    unlink(path)
    nd <- data.frame(d$x)
    expect_identical(predict(back, nd), predict(fit, nd))
  }
})

test_that("plain formulas keep the terms and levels model.frame() would give", {
  # Formulas of plain numeric columns are framed without model.frame(); the
  # stored terms and xlevels must still be exactly model.frame()'s.
  d <- lda_toy()
  df <- data.frame(d$x, cls = d$y)
  df$v3 <- as.integer(round(10 * df$v3))
  for (f in list(cls ~ ., cls ~ v2 + v1, cls ~ . - v3, cls ~ 0 + v1 + v3)) {
    mf <- stats::model.frame(f, df, na.action = stats::na.pass)
    for (fit in list(lda(f, data = df), qda(f, data = df))) {
      expect_true(isTRUE(fit$plain_terms))
      expect_identical(fit$terms, attr(mf, "terms"))
      expect_identical(fit$xlevels, stats::.getXlevels(attr(mf, "terms"), mf))
    }
  }
})
