# squares = , interactions = in enet()

exp_data <- function(n = 200, seed = 1) {
  set.seed(seed)
  d <- data.frame(a = rnorm(n), b = rexp(n), f = factor(sample(c("u", "v", "w"), n, TRUE)),
                  z = rbinom(n, 1, 0.4))
  d$y <- d$a^2 + d$a * d$b + 2 * d$z * (d$f == "v") + rnorm(n, sd = 0.3)
  d
}

test_that("the added columns are those made by hand, with twice the penalty", {
  d <- exp_data()
  X <- as.matrix(d[c("a", "b", "z")])
  w <- runif(200, 0.5, 2)
  fold <- rep_len(1:5, 200)
  e <- enet(X, d$y, squares = TRUE, interactions = TRUE, weights = w, foldid = fold)
  cn <- sweep(X, 2, colSums(X * w) / sum(w))
  Z <- cbind(X, cn[, "a"]^2, cn[, "b"]^2, cn[, "a"] * cn[, "b"], cn[, "a"] * cn[, "z"],
             cn[, "b"] * cn[, "z"])
  colnames(Z) <- c("a", "b", "z", "a^2", "b^2", "a:b", "a:z", "b:z")
  h <- enet(Z, d$y, penalty.factor = c(1, 1, 1, 2, 2, 2, 2, 2), weights = w, foldid = fold)
  expect_equal(coef(e), coef(h), tolerance = 1e-10)
  expect_equal(e$cvm, h$cvm, tolerance = 1e-10)
  expect_equal(predict(e, X), predict(h, Z), tolerance = 1e-10)
  expect_equal(e$xnames, c("a", "b", "z"))
  skip_if_not_installed("glmnet")
  g <- glmnet::glmnet(Z, d$y, alpha = 0.5, weights = w, lambda = e$lambda,
                      penalty.factor = c(1, 1, 1, 2, 2, 2, 2, 2), thresh = 1e-14)
  e2 <- enet(X, d$y, squares = TRUE, interactions = TRUE, weights = w, nfolds = 0, lambda = e$lambda,
             thresh = 1e-14)
  expect_equal(unname(as.matrix(e2$beta)), unname(as.matrix(g$beta)), tolerance = 1e-6)
})

test_that("only useful columns are added", {
  d <- exp_data()
  e <- enet(y ~ ., d, squares = TRUE, interactions = TRUE, seed = 1)
  # no squares of two-valued columns, no fv:fw
  expect_equal(e$expansion$names, c("a^2", "b^2", "a:b", "a:fv", "a:fw", "a:z", "b:fv", "b:fw",
                                    "b:z", "fv:z", "fw:z"))
  expect_named(coef(e), c("(Intercept)", e$xnames, e$expansion$names))
  expect_lt(min(e$cvm), min(enet(y ~ ., d, seed = 1)$cvm) / 5)
  expect_equal(enet(y ~ ., d, squares = TRUE, seed = 1)$expansion$names, c("a^2", "b^2"))
  # a term of the formula is not added again, whichever way round
  f <- enet(y ~ b * a + z, d, interactions = TRUE, seed = 1)
  expect_equal(sum(f$expansion$names %in% c("a:b", "b:a")), 0)
  # indicators that are never 1 together, constant columns, one column
  x <- cbind(u = d$f == "u", v = d$f == "v", k = 1) + 0
  expect_null(enet(x, d$y, squares = TRUE, interactions = TRUE, seed = 1)$expansion)
  expect_equal(enet(cbind(q = d$a), d$y, squares = TRUE, interactions = TRUE, seed = 1)$expansion$names, "q^2")
  expect_null(enet(x, d$y, seed = 1)$expansion)
  expect_error(enet(x, d$y, squares = NA), "squares")
  expect_error(enet(x, d$y, interactions = "all"), "interactions")
  expect_error(enet(matrix(rnorm(500 * 20), 20), rnorm(20), interactions = TRUE), "124,750")
})

test_that("predictions hold the added columns to the range seen in training", {
  d <- exp_data()
  e <- enet(y ~ a + b, d, squares = TRUE, interactions = TRUE, seed = 1)
  nd <- data.frame(a = c(max(d$a), 1000), b = 1)
  p <- predict(e, nd)
  expect_equal(p[[2]] - p[[1]], coef(e)[["a"]] * (1000 - max(d$a)), tolerance = 1e-8)
  # a single row, and rows by themselves, as all rows
  expect_equal(unname(predict(e, d[7, ])), unname(predict(e, d)[7]))
})

test_that("every way to give x predicts alike", {
  d <- exp_data()
  e1 <- enet(y ~ ., d, squares = TRUE, interactions = TRUE, seed = 1)
  e2 <- enet(d[1:4], d$y, squares = TRUE, interactions = TRUE, seed = 1)
  expect_equal(unname(predict(e1, d)), unname(predict(e2, d[1:4])))
  d2 <- d
  d2$a[3:6] <- NA
  e3 <- suppressWarnings(enet(d2[1:4], d$y, squares = TRUE, interactions = TRUE, seed = 1))
  expect_false(anyNA(suppressWarnings(predict(e3, d2[1:4]))))
  skip_if_not_installed("Matrix")
  X <- as.matrix(d[c("a", "b", "z")]) * (abs(d$a) > 0.6)
  S <- Matrix::Matrix(X, sparse = TRUE)
  s <- enet(S, d$y, squares = TRUE, interactions = TRUE, seed = 1)
  expect_s4_class(s$beta, "dgCMatrix")
  # nothing is subtracted for a sparse x
  Z <- cbind(X, X[, 1]^2, X[, 2]^2, X[, 1] * X[, 2], X[, 1] * X[, 3], X[, 2] * X[, 3])
  h <- enet(unname(Z), d$y, penalty.factor = rep(1:2, c(3, 5)), seed = 1)
  expect_equal(unname(coef(s)), unname(coef(h)), tolerance = 1e-6)
  expect_equal(as.numeric(predict(s, S)), as.numeric(predict(s, X)), tolerance = 1e-10)
  far <- X
  far[1, ] <- c(50, 50, 1)
  expect_equal(as.numeric(predict(s, Matrix::Matrix(far, sparse = TRUE))), as.numeric(predict(s, far)),
               tolerance = 1e-10)
  m <- enet(X, d$y, squares = TRUE, interactions = TRUE, seed = 1)
  expect_equal(as.numeric(predict(m, S)), as.numeric(predict(m, X)), tolerance = 1e-10)
})

test_that("penalties, exclusions and limits of the predictors carry over", {
  d <- exp_data()
  fit <- function(...) enet(y ~ ., d, squares = TRUE, interactions = TRUE, seed = 1, ...)
  pf <- fit(penalty.factor = c(a = 0, b = 3, "a^2" = 5))$penalty.factor
  pf <- pf / pf[["z"]]
  expect_equal(pf[c("a", "b", "a^2", "b^2", "a:b", "a:z", "fv:z")],
               c(a = 0, b = 3, "a^2" = 5, "b^2" = 6, "a:b" = 6, "a:z" = 2, "fv:z" = 2))
  b <- coef(fit(exclude = "f"))
  expect_true(all(b[grepl("fv|fw", names(b))] == 0))
  b <- coef(fit(exclude = c("a", "b:z")))
  expect_true(all(b[c("a", "a^2", "a:b", "a:z", "b:z")] == 0))
  expect_true(all(coef(fit(exclude = 1))[c("a", "a^2")] == 0))
  b <- coef(fit(lower.limits = 0, upper.limits = c("a^2" = 0.2)))
  expect_true(all(b[c("a", "b", "fv", "fw", "z")] >= 0))
  expect_lte(b[["a^2"]], 0.2)
  expect_error(fit(exclude = "nope"), "names no predictor")
  expect_error(fit(penalty.factor = c(nope = 2)), "names no predictor")
  expect_s3_class(fit(penalty.factor = "adaptive"), "enet")
  expect_length(fit(penalty.factor = function(x) seq_len(ncol(x)))$penalty.factor, 16)
})

test_that("the other families, methods and helpers work with added columns", {
  d <- exp_data()
  X <- d[c("a", "b", "z")]
  s <- function(y, ...) enet(X, y, squares = TRUE, interactions = TRUE, seed = 1, ...)
  y3 <- cut(d$y, c(-Inf, 0, 2, Inf), labels = c("l", "m", "h"))
  m <- s(y3)
  expect_equal(dim(coef(m)), c(9, 3))
  expect_equal(dim(predict(m, X)), c(200, 3))
  b <- s(d$y > 1, relax = TRUE)
  expect_true(all(predict(b, X) >= 0 & predict(b, X) <= 1))
  expect_true("a^2" %in% predict(b, type = "nonzero"))
  expect_type(enet_assess(b, X, d$y > 1)$auc, "double")
  g <- s(d$y)
  expect_output(print(g), "3 predictors, with 2 squares and 3 interactions")
  expect_output(print(enet(X, d$y, squares = TRUE, nfolds = 0)), "with 2 squares")
  expect_output(print(summary(g)), "a:b")
  at <- mean(g$lambda[10:11])
  ex <- predict(g, X, s = at, exact = TRUE, x = X, y = d$y)
  expect_equal(unname(ex), unname(predict(s(d$y, lambda = c(g$lambda, at)), X, s = at)), tolerance = 1e-5)
  expect_equal(unname(coef(s(d$y, nthreads = 1))), unname(coef(s(d$y, nthreads = 4))), tolerance = 0)
  expect_identical(lasso(y ~ a + b, d, squares = TRUE, seed = 1)$expansion$names, c("a^2", "b^2"))
  skip_if_not_installed("survival")
  h <- s(survival::Surv(exp(-d$a^2 / 2) * rexp(200), rep(1, 200)))
  expect_equal(nrow(predict(h, X, type = "survival", times = 1:2 / 10)), 200)
})

test_that("tuning tries squares and interactions, each with its switch", {
  d <- exp_data()
  ct <- rr_tune_control(trials = 12, seed = 1)
  f <- enet(y ~ ., d, tune = ct)
  expect_true(f$tuning$best$squares && f$tuning$best$interactions)
  expect_true(f$squares && f$interactions)
  expect_lt(f$tuning$value, f$tuning$default_value / 3)
  g <- enet(y ~ ., d, tune = ct, interactions = FALSE)
  expect_false("interactions" %in% names(g$tuning$trials))
  expect_false(any(grepl(":", g$expansion$names)))
  h <- enet(y ~ ., d, tune = ct, squares = FALSE, interactions = FALSE)
  expect_null(h$expansion)
  expect_named(rr_tune_space("enet", d[1:4], d$y), c("alpha", "relax", "squares", "interactions"))
  # nothing to square, nothing to multiply, or far too much of it
  z <- matrix(rbinom(400, 1, 0.5), 200)
  expect_named(rr_tune_space("enet", z, d$y), c("alpha", "relax", "interactions"))
  expect_named(rr_tune_space("enet", z[, 1, drop = FALSE], d$y), c("alpha", "relax"))
  w <- matrix(rnorm(200 * 120), 200)
  expect_named(rr_tune_space("enet", w, d$y), c("alpha", "relax", "squares"))
  v <- enet(d[1:4], d$y, tune = rr_tune_control(trials = 8, seed = 1, validation = 0.25))
  expect_s3_class(v$tuning, "rr_tune")
  expect_type(predict(v, d), "double")
})
