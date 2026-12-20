# Tests for predict() on bart fits whose training data frame has an ORDERED factor (default one-hot encoding).
# Bug: predict(fit, newdata) failed with "subscript out of bounds" (orderedness was dropped when newdata was rebuilt).

ord_lv <- c("lo", "mid", "hi", "top", "x5", "x6")
ord_mk <- function(n, seed, L, na = FALSE) {
  set.seed(seed); o <- factor(sample(ord_lv[1:L], n, TRUE), levels = ord_lv[1:L], ordered = TRUE)
  d <- data.frame(x = stats::rnorm(n), u = factor(sample(letters[1:4], n, TRUE)), lg = sample(c(TRUE, FALSE), n, TRUE), o = o)
  eta <- d$x + (d$u == "b") + d$lg + 0.4 * as.integer(o); d$y <- eta + stats::rnorm(n); d$yb <- as.numeric(eta + stats::rnorm(n) > stats::median(eta))
  if (na) { d$o[sample(n, 10)] <- NA; d$x[sample(n, 10)] <- NA }
  d
}
ord_fit <- function(d, resp = "y", ...) suppressWarnings(bart(d[c("x", "u", "lg", "o")], d[[resp]], n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 5, ...))

test_that("predict works for ordered factors (2, 3, 6 levels; gaussian and binomial) and equals fitted", {
  base <- { d <- ord_mk(120, 1, 4); d$o <- factor(as.character(d$o), levels = levels(d$o)); f <- ord_fit(d); max(abs(predict(f, d[c("x", "u", "lg", "o")], nthreads = 1) - f$fitted.values)) }
  for (L in c(2, 3, 6)) for (resp in c("y", "yb")) {
    d <- ord_mk(120, L, L); f <- ord_fit(d, resp); X <- d[c("x", "u", "lg", "o")]
    p <- predict(f, X, nthreads = 1)
    expect_lt(max(abs(p - f$fitted.values)), max(1e-9, 10 * base), label = paste(L, resp))
    expect_length(predict(f, X[1, ], nthreads = 1), 1L)
    expect_true(all(is.finite(predict(f, X[as.character(X$o) %in% ord_lv[1:2], ], nthreads = 1))))
  }
})

test_that("ordered, unordered and character newdata give identical predictions", {
  for (L in c(3, 6)) {
    d <- ord_mk(120, 20 + L, L); f <- ord_fit(d); X <- d[c("x", "u", "lg", "o")]
    Xu <- X; Xu$o <- factor(as.character(X$o), levels = levels(X$o)); Xc <- X; Xc$o <- as.character(X$o)
    p <- predict(f, X, nthreads = 1)
    expect_identical(predict(f, Xu, nthreads = 1), p); expect_identical(predict(f, Xc, nthreads = 1), p)
  }
})

test_that("missing values in the ordered column work under impute and na.learn", {
  d <- ord_mk(150, 7, 3, na = TRUE); X <- d[c("x", "u", "lg", "o")]
  for (nal in c("impute", "na.learn")) for (resp in c("y", "yb")) {
    f <- ord_fit(d, resp, na.action = nal)
    p <- suppressWarnings(predict(f, X, nthreads = 1)); expect_true(all(is.finite(p)), label = paste(nal, resp))
    expect_lt(max(abs(p - f$fitted.values)), 1e-9)
  }
})

test_that("the fit equals the fit on the polynomial-contrast numeric columns (bit level)", {
  set.seed(2); n <- 120; o <- factor(sample(1:4, n, TRUE), ordered = TRUE); x <- stats::rnorm(n); y <- x + as.integer(o) + stats::rnorm(n)
  P <- stats::contr.poly(4)[as.integer(o), ]; dn <- data.frame(x = x, P); names(dn) <- c("x", "o.L", "o.Q", "o.C")
  f1 <- bart(data.frame(x = x, o = o), y, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 1)
  f2 <- bart(dn, y, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 1)
  expect_identical(f1$fitted.values, f2$fitted.values)
  expect_identical(predict(f1, data.frame(x = x[1:5], o = o[1:5]), nthreads = 1), predict(f2, dn[1:5, ], nthreads = 1))
})

test_that("an unseen level is still reported; formula interface and native encoding work", {
  d <- ord_mk(120, 3, 3); f <- ord_fit(d); nd <- d[1:3, c("x", "u", "lg", "o")]
  nd$o <- as.character(nd$o); nd$o[1] <- "zzz"
  expect_error(predict(f, nd, nthreads = 1), "not seen in training")
  ff <- bart(y ~ x + u + o, data = d, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 5)
  expect_lt(max(abs(predict(ff, d, nthreads = 1) - ff$fitted.values)), 1e-9)
  fn <- ord_fit(d, encoding = "native"); expect_lt(max(abs(predict(fn, d[c("x", "u", "lg", "o")], nthreads = 1) - fn$fitted.values)), 1e-9)
})

test_that("formula interface: ordered, unordered and character newdata give identical predictions", {
  for (L in c(2, 3, 6)) for (nal in c("impute", "na.learn")) for (resp in c("y", "yb")) {
    d <- ord_mk(120, 40 + L, L, na = TRUE); nd <- ord_mk(30, 60 + L, L, na = TRUE)
    f <- suppressWarnings(bart(stats::as.formula(paste(resp, "~ x + u + o")), data = d, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 5, na.action = nal))
    P <- function(z) suppressWarnings(predict(f, z, nthreads = 1))
    po <- P(nd); nu <- nd; nu$o <- factor(as.character(nd$o), levels = levels(nd$o)); nc <- nd; nc$o <- as.character(nd$o)
    lab <- paste(L, nal, resp)
    expect_identical(P(nu), po, label = lab); expect_identical(P(nc), po, label = lab)
    expect_lt(max(abs(P(d) - f$fitted.values), na.rm = TRUE), 1e-9, label = lab)
  }
  d <- ord_mk(120, 3, 3); f <- bart(y ~ x + u + o + o:x, data = d, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 5)
  nc <- d[1:6, ]; nc$o <- as.character(nc$o); expect_identical(predict(f, nc, nthreads = 1), predict(f, d[1:6, ], nthreads = 1))
  nc$o[1] <- "zzz"; expect_error(predict(f, nc, nthreads = 1), "zzz")
})
