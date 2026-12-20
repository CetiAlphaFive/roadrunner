# singular.ok = TRUE for ols() and logreg(): aliased columns are dropped as
# lm() / glm() do (pivoted QR), the default stays an error, and a full-rank
# design is fitted exactly as before.

alias_data <- function(n = 120, seed = 1) {
  set.seed(seed)
  x <- data.frame(a = rbinom(n, 1, .4), b = rbinom(n, 1, .3), z = rnorm(n))
  x$b <- x$b * (1 - x$a)
  x$cc <- 1 - x$a - x$b                    # exact alias of the intercept, a and b
  x$z2 <- 2 * x$z                          # exact multiple of z
  y <- 1 + x$a + 0.5 * x$b + x$z + rnorm(n)
  list(x = x, y = y, yb = rbinom(n, 1, plogis(0.3 + x$a - x$z)))
}

test_that("ols errors by default and drops aliased columns with singular.ok = TRUE", {
  d <- alias_data()
  expect_error(ols(d$x, d$y), "rank-deficient")
  expect_error(ols(d$x, d$y), "singular.ok = TRUE")
  expect_error(ols(d$x, d$y, singular.ok = NA), "singular.ok")
  fit <- ols(d$x, d$y, singular.ok = TRUE)
  ref <- stats::lm(y ~ a + b + z + cc + z2, data = cbind(d$x, y = d$y))
  expect_identical(names(coef(fit)), names(coef(ref)))
  expect_identical(is.na(coef(fit)), is.na(coef(ref)))
  expect_equal(coef(fit)[!is.na(coef(fit))], coef(ref)[!is.na(coef(ref))], tolerance = 1e-8)
  expect_identical(unname(fit$aliased), unname(is.na(coef(ref))))
  expect_setequal(fit$dropped, c("cc", "z2"))
  expect_identical(fit$rank, 4L)
  expect_identical(fit$p, 6L)
  expect_equal(fit$df.residual, ref$df.residual)
  expect_equal(fit$sigma, summary(ref)$sigma, tolerance = 1e-8)
  expect_equal(unname(fit$fitted.values), unname(fitted(ref)), tolerance = 1e-8)
  expect_identical(ncol(fit$X), 4L)
  expect_identical(dim(fit$vcov), c(4L, 4L))
  expect_equal(unname(sqrt(diag(fit$vcov))),
               unname(summary(ref)$coefficients[, "Std. Error"]), tolerance = 1e-7)
})

test_that("ols with singular.ok predicts, summarises and prints like lm", {
  d <- alias_data()
  fit <- ols(d$x, d$y, singular.ok = TRUE)
  ref <- stats::lm(y ~ a + b + z + cc + z2, data = cbind(d$x, y = d$y))
  nd <- d$x[1:10, ]
  expect_equal(unname(predict(fit, nd)), unname(predict(ref, nd)), tolerance = 1e-8)
  expect_equal(unname(predict(fit, as.matrix(nd))), unname(predict(ref, nd)), tolerance = 1e-8)
  expect_equal(unname(predict(fit)), unname(fitted(ref)), tolerance = 1e-8)
  pi <- predict(fit, nd, interval = "prediction", se.fit = TRUE)
  expect_equal(unname(pi[, "fit"]), unname(predict(ref, nd)), tolerance = 1e-8)
  pr <- predict(ref, nd, interval = "prediction", se.fit = TRUE)$fit
  expect_equal(unname(pi[, "lwr"]), unname(pr[, "lwr"]), tolerance = 1e-6)
  s <- summary(fit)
  sr <- summary(ref)$coefficients
  expect_identical(rownames(s$coefficients), names(coef(fit)))
  expect_true(all(is.na(s$coefficients[c("cc", "z2"), ])))
  expect_equal(s$coefficients[rownames(sr), "Estimate"], sr[, "Estimate"], tolerance = 1e-8)
  expect_equal(s$r.squared, summary(ref)$r.squared, tolerance = 1e-8)
  expect_equal(s$fstatistic$numdf, 3)
  expect_no_error(capture.output(print(fit), print(s)))
  expect_no_error(summary(fit, robust = "HC3"))
  # rows with a missing predictor are imputed from the stored medians
  xm <- d$x
  xm$z[c(3, 9)] <- NA
  fitna <- suppressWarnings(ols(xm, d$y, singular.ok = TRUE))
  nd2 <- nd
  nd2$z[2] <- NA
  p2 <- suppressWarnings(predict(fitna, nd2))
  expect_false(anyNA(p2))
})

test_that("ols with singular.ok = TRUE on a full-rank design is the default fit", {
  set.seed(2)
  x <- matrix(rnorm(200 * 4), 200, 4)
  y <- rnorm(200)
  w <- runif(200, .5, 2)
  a <- ols(x, y, weights = w, nthreads = 1)
  b <- ols(x, y, weights = w, nthreads = 1, singular.ok = TRUE)
  for (nm in setdiff(names(a), c("call", "singular.ok")))
    expect_identical(a[[nm]], b[[nm]], info = nm)
  expect_false(any(a$aliased))
  expect_null(a$dropped)
})

test_that("weighted ols and bagging with aliased columns", {
  d <- alias_data(seed = 3)
  w <- runif(nrow(d$x), .5, 2)
  fit <- ols(d$x, d$y, weights = w, singular.ok = TRUE)
  ref <- stats::lm(y ~ a + b + z + cc + z2, data = cbind(d$x, y = d$y), weights = w)
  expect_equal(coef(fit)[!is.na(coef(fit))], coef(ref)[!is.na(coef(ref))], tolerance = 1e-8)
  bag <- ols(d$x, d$y, singular.ok = TRUE, n.boot = 12, seed = 1)
  expect_identical(dim(bag$boot$coefficients), c(6L, 12L))
  expect_true(all(is.na(bag$boot$coefficients[c("cc", "z2"), ])))
  expect_false(anyNA(bag$boot$coefficients[c("(Intercept)", "a", "b", "z"), ]))
  expect_length(predict(bag, d$x[1:5, ]), 5L)
})

test_that("ols with the formula interface and singular.ok", {
  d <- alias_data(seed = 4)
  df <- cbind(d$x, y = d$y)
  fit <- ols(y ~ a + b + z + cc + z2, data = df, singular.ok = TRUE)
  ref <- stats::lm(y ~ a + b + z + cc + z2, data = df)
  expect_equal(unname(predict(fit, df[1:5, ])), unname(predict(ref, df[1:5, ])), tolerance = 1e-8)
  expect_error(ols(y ~ a + b + z + cc + z2, data = df), "rank-deficient")
})

test_that("a design with more columns than rows needs n > rank with singular.ok", {
  set.seed(5)
  x <- matrix(rnorm(5 * 3), 5, 3)
  x <- cbind(x, x[, 1], x[, 2], x[, 3], 1:5, 1:5 * 2)       # rank 4 of 8 columns
  y <- rnorm(5)
  expect_error(ols(x, y), "more observations")
  expect_error(ols(x, y, singular.ok = TRUE), "more observations than independent")
})

test_that("logreg errors by default and drops aliased columns with singular.ok = TRUE", {
  d <- alias_data()
  expect_error(logreg(d$x, d$yb), "rank-deficient")
  expect_error(logreg(d$x, d$yb), "singular.ok = TRUE")
  fit <- logreg(d$x, d$yb, singular.ok = TRUE)
  ref <- suppressWarnings(stats::glm(yb ~ a + b + z + cc + z2, family = binomial,
                                     data = cbind(d$x, yb = d$yb)))
  expect_identical(is.na(coef(fit)), is.na(coef(ref)))
  expect_equal(coef(fit)[!is.na(coef(fit))], coef(ref)[!is.na(coef(ref))], tolerance = 1e-6)
  expect_setequal(fit$dropped, c("cc", "z2"))
  expect_identical(fit$rank, 4L)
  expect_equal(fit$df.residual, ref$df.residual)
  expect_equal(fit$aic, ref$aic, tolerance = 1e-6)
  nd <- d$x[1:10, ]
  expect_equal(unname(predict(fit, nd, type = "response")),
               unname(predict(ref, nd, type = "response")), tolerance = 1e-6)
  se <- predict(fit, nd, type = "link", se.fit = TRUE)
  expect_equal(as.numeric(se), as.numeric(predict(fit, nd, type = "link")))
  expect_true(all(is.finite(attr(se, "se.fit"))))
  s <- summary(fit)
  expect_true(all(is.na(s$coefficients[c("cc", "z2"), ])))
  expect_no_error(capture.output(print(fit), print(s)))
  bag <- logreg(d$x, d$yb, singular.ok = TRUE, n.boot = 8, seed = 2)
  expect_true(all(is.na(bag$boot$coefficients[c("cc", "z2"), ])))
  expect_length(predict(bag, d$x[1:4, ], type = "response"), 4L)
})

test_that("logreg with singular.ok = TRUE on a full-rank design is the default fit", {
  set.seed(6)
  x <- matrix(rnorm(300 * 3), 300, 3)
  y <- rbinom(300, 1, plogis(x[, 1]))
  a <- logreg(x, y, nthreads = 1)
  b <- logreg(x, y, nthreads = 1, singular.ok = TRUE)
  for (nm in setdiff(names(a), c("call", "singular.ok")))
    expect_identical(a[[nm]], b[[nm]], info = nm)
})
