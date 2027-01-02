# The direct routes for plain numeric columns (R/utils-design.R, src/linear.cpp)
# give what model.matrix() and the general predict() code give.

plain_data <- function(n = 60L, seed = 1L) {
  set.seed(seed)
  d <- data.frame(y = rnorm(n), a = rnorm(n), b = sample.int(9L, n, TRUE), `c d` = runif(n),
                  e = rnorm(n), g = rexp(n), h = rnorm(n), check.names = FALSE)
  d$z <- as.integer(d$a + rnorm(n) > 0)
  d
}

test_that(".rr_plain_matrix() is model.matrix(), or declines", {
  d <- plain_data()
  d$f <- factor(rep(c("u", "v"), 30))
  d$l <- d$a > 0
  d$m <- cbind(d$a, d$b)
  d$b[3] <- NA
  rownames(d) <- paste0("r", seq_len(nrow(d)))
  same <- function(f, data = d) {
    mf <- model.frame(f, data, na.action = na.pass)
    x <- roadrunner:::.rr_plain_matrix(attr(mf, "terms"), mf)
    expect_identical(x, model.matrix(attr(mf, "terms"), mf))
  }
  same(y ~ a + b + e)
  same(y ~ b + a - 1)
  same(y ~ log(g) + sqrt(g) + a)
  same(~ a + b)
  same(y ~ a + b, d[7L, ])
  same(y ~ a + b, plain_data())
  declines <- function(f) {
    mf <- model.frame(f, d, na.action = na.pass)
    expect_null(roadrunner:::.rr_plain_matrix(attr(mf, "terms"), mf))
  }
  for (f in list(y ~ a + f, y ~ a * b, y ~ a + l, y ~ m, y ~ poly(a, 2), y ~ I(a^2), y ~ 1, y ~ `c d`,
                 y ~ a + offset(b))) declines(f)
})

test_that("predictions from plain numbers equal the general route", {
  general <- function(fit, nd, ...) {
    testthat::with_mocked_bindings(predict(fit, nd, ...), .rr_plain_eta = function(...) NULL,
                                   .package = "roadrunner")
  }
  d <- plain_data()
  nd <- plain_data(2500L, 2L)
  nd$a <- 0 + nd$a
  named <- nd[1:20, ]
  rownames(named) <- paste0("r", 1:20)
  vars <- c("a", "b", "e", "g", "h")
  x <- as.matrix(d[vars])
  fits <- list(ols(y ~ a + b + e + g + h, d), ols(y ~ h + b - 1, d), ols(x, d$y), ols(d[vars], d$y),
               ols(unname(x), d$y), ols(x, d$y, intercept = FALSE),
               logreg(z ~ a + b + e + g + h, d), logreg(x, d$z),
               logreg(x, factor(ifelse(d$z == 1, "yes", "no"))))
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    types <- if (inherits(fit, "logreg")) c("link", "response", "class") else "response"
    data <- list(nd, nd[5L, ], named, nd[rev(seq_along(nd))])
    if (is.null(fit$terms)) {
      m <- as.matrix(nd[vars])
      data <- c(data, list(m, unname(m), m[1L, , drop = FALSE], m[, rev(vars)], as.matrix(named[vars])))
      if (i == 5L) data <- data[c(5L, 6L, 7L, 9L)]           # a fit without names
    }
    for (j in seq_along(data)) for (type in types) {
      info <- paste(i, j, type)
      a <- predict(fit, data[[j]], type = type)
      b <- general(fit, data[[j]], type = type)
      expect_identical(attributes(a), attributes(b), info = info)
      expect_equal(a, b, tolerance = 1e-13, info = info)
    }
  }
  fit <- fits[[1L]]
  expect_false(is.null(roadrunner:::.rr_plain_eta(fit, nd)))
  expect_false(is.null(roadrunner:::.rr_plain_eta(fits[[3L]], as.matrix(nd[vars]))))
  # left to the general route
  bad <- nd
  bad$a[7L] <- NA
  expect_null(roadrunner:::.rr_plain_eta(fit, bad))
  expect_warning(p <- predict(fit, bad), "NA predictions")
  expect_true(is.na(p[[7L]]) && !anyNA(p[-7L]))
  bad$a <- factor(bad$b)
  expect_null(roadrunner:::.rr_plain_eta(fit, bad))
  expect_null(roadrunner:::.rr_plain_eta(ols(y ~ log(g) + a, d), nd))
  expect_null(roadrunner:::.rr_plain_eta(fit, nd[c("a", "b")]))
  expect_error(predict(fit, nd[c("a", "b")]))
})
