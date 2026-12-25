# enet() against glmnet::cv.glmnet() for every family, with the same folds and
# both converged to 1e-13. Differences seen when these were written: below 3e-6
# in a coefficient, 5e-7 in the CV curve.

fam_data <- function(seed = 3, n = 150, p = 12) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n)
  x[, 2] <- x[, 1] + 0.5 * rnorm(n)
  eta <- x[, 1] - 0.7 * x[, 3] + 0.4 * x[, 5]
  gum <- matrix(-log(-log(runif(3 * n))), n)
  list(x = x, eta = eta, w = runif(n, 0.5, 2), foldid = rep_len(1:5, n),
       offset = rnorm(n, sd = 0.3), pf = c(0, 2, 1, 1, 0, rep(1, p - 5)),
       gaussian = eta + rnorm(n), binomial = rbinom(n, 1, plogis(eta)),
       poisson = rpois(n, exp(0.5 * eta)),
       multinomial = factor(letters[max.col(cbind(eta, x[, 4], -eta / 2) + gum)]),
       mgaussian = cbind(eta + rnorm(n), x[, 4] + rnorm(n), 3 * x[, 1] + rnorm(n)),
       time = ceiling(rexp(n) * exp(-0.5 * eta) * 10), status = rbinom(n, 1, 0.7),
       start = rexp(n) * 2, strata = sample(3, n, TRUE))
}

quiet <- function(expr) suppressWarnings(expr)

glmnet_new <- function() {
  skip_if_not_installed("glmnet", "5.0")
}

stack_beta <- function(b) if (is.list(b)) do.call(rbind, lapply(b, as.matrix)) else as.matrix(b)

expect_same_fit <- function(e, g, tol = 1e-4, path = TRUE) {
  gf <- if (is.null(g$glmnet.fit)) g else g$glmnet.fit
  L <- min(length(e$lambda), length(gf$lambda))
  if (path) expect_identical(length(e$lambda), length(gf$lambda))
  k <- seq_len(L)
  expect_lt(max(abs(e$lambda[k] / gf$lambda[k] - 1)), 1e-8)
  expect_lt(max(abs(stack_beta(e$beta)[, k] - stack_beta(gf$beta)[, k])), tol)
  if (!is.null(gf$a0))
    expect_lt(max(abs(matrix(e$a0, ncol = length(e$lambda))[, k] -
                        matrix(gf$a0, ncol = length(gf$lambda))[, k])), tol)
  expect_lt(max(abs(e$dev.ratio[k] - gf$dev.ratio[k])), 1e-5)
  expect_equal(e$nulldev, gf$nulldev, tolerance = 1e-8)
  if (!is.null(g$cvm)) {
    expect_lt(max(abs(e$cvm[k] - g$cvm[k])), 1e-5)
    expect_lt(max(abs(e$cvsd[k] - g$cvsd[k])), 1e-5)
    expect_identical(unname(e$index[1]), g$index[1, 1])
    expect_identical(unname(e$index[2]), g$index[2, 1])
  }
}

ctl <- list(thresh = 1e-13, maxit = 1e6)

test_that("poisson and multinomial paths and CV curves match cv.glmnet", {
  glmnet_new()
  d <- fam_data()
  for (f in c("poisson", "multinomial")) for (a in c(1, 0.4)) {
    g <- quiet(glmnet::cv.glmnet(d$x, d[[f]], family = f, alpha = a, foldid = d$foldid,
                                 weights = d$w, control = ctl))
    e <- enet(d$x, d[[f]], family = f, alpha = a, foldid = d$foldid, weights = d$w,
              thresh = 1e-13, nthreads = 2)
    expect_same_fit(e, g)
    pg <- predict(g, d$x[1:9, ], s = "lambda.min", type = "response")
    expect_lt(max(abs(as.vector(predict(e, d$x[1:9, ])) - as.vector(pg))), 1e-6)
  }
})

test_that("grouped multinomial and multi-response least squares match cv.glmnet", {
  glmnet_new()
  d <- fam_data()
  g <- quiet(glmnet::cv.glmnet(d$x, d$multinomial, family = "multinomial", foldid = d$foldid,
                               type.multinomial = "grouped", control = ctl))
  e <- enet(d$x, d$multinomial, alpha = 1, type.multinomial = "grouped", foldid = d$foldid,
            thresh = 1e-13, maxit = 1e6, nthreads = 2)
  expect_same_fit(e, g)
  lam <- exp(seq(1, -4, length.out = 30))
  for (std in c(FALSE, TRUE)) {
    g <- quiet(glmnet::cv.glmnet(d$x, d$mgaussian, family = "mgaussian", lambda = lam,
                                 foldid = d$foldid, standardize.response = std, control = ctl))
    e <- enet(d$x, d$mgaussian, alpha = 1, lambda = lam, foldid = d$foldid,
              standardize.response = std, thresh = 1e-13, nthreads = 2)
    expect_same_fit(e, g)
  }
})

test_that("Cox paths match glmnet with ties, truncation, strata and an offset", {
  glmnet_new()
  skip_if_not_installed("survival")
  d <- fam_data()
  right <- survival::Surv(d$time, d$status)
  count <- survival::Surv(d$start, d$start + d$time, d$status)
  g <- quiet(glmnet::cv.glmnet(d$x, right, family = "cox", cox.ties = "breslow",
                               foldid = d$foldid, weights = d$w, control = ctl))
  e <- enet(d$x, right, alpha = 1, cox.ties = "breslow", foldid = d$foldid, weights = d$w,
            thresh = 1e-13, nthreads = 2)
  expect_identical(e$family, "cox")
  expect_same_fit(e, g)
  for (ties in c("breslow", "efron")) {
    g <- quiet(glmnet::glmnet(d$x, count, family = "cox", cox.ties = ties, weights = d$w, control = ctl))
    e <- enet(d$x, count, alpha = 1, nfolds = 0, cox.ties = ties, weights = d$w, thresh = 1e-13)
    expect_same_fit(e, g)
    g <- quiet(glmnet::glmnet(d$x, glmnet::stratifySurv(count, d$strata), family = "cox",
                              cox.ties = ties, offset = d$offset, control = ctl))
    e <- enet(d$x, count, alpha = 1, nfolds = 0, cox.ties = ties, strata = d$strata,
              offset = d$offset, thresh = 1e-13)
    expect_same_fit(e, g)
  }
})

test_that("glm families match glmnet's, compiled or through their R functions", {
  glmnet_new()
  d <- fam_data()
  set.seed(9)
  yg <- rgamma(150, 2, 2 / exp(d$eta / 2))
  cases <- list(list(Gamma(link = "log"), yg), list(binomial(link = "probit"), d$binomial),
                list(binomial(link = "cloglog"), d$binomial),
                list(quasi(link = "log", variance = "mu"), d$poisson))
  if (requireNamespace("MASS", quietly = TRUE))
    cases <- c(cases, list(list(MASS::negative.binomial(2), d$poisson)))
  for (k in cases) {
    g <- quiet(glmnet::cv.glmnet(d$x, k[[2]], family = k[[1]], foldid = d$foldid,
                                 control = list(thresh = 1e-12, epsnr = 1e-12)))
    e <- enet(d$x, k[[2]], family = k[[1]], alpha = 1, foldid = d$foldid, thresh = 1e-13,
              nthreads = 2)
    expect_same_fit(e, g)
  }
})

test_that("counts of two classes match cv.glmnet", {
  glmnet_new()
  d <- fam_data()
  set.seed(4)
  y <- cbind(no = rpois(150, 3), yes = rpois(150, 3 * exp(d$eta / 2)) + 1)
  g <- quiet(glmnet::cv.glmnet(d$x, y, family = "binomial", foldid = d$foldid, control = ctl))
  e <- enet(d$x, y, family = "binomial", alpha = 1, foldid = d$foldid, thresh = 1e-13)
  expect_same_fit(e, g)
  expect_identical(levels(predict(e, d$x, type = "class")), c("no", "yes"))
})

test_that("an unpenalised fit is that of glm() and coxph()", {
  d <- fam_data(p = 6)
  df <- data.frame(d$x)
  for (fam in list(poisson(), Gamma(link = "log"), binomial(link = "probit"))) {
    y <- switch(fam$family, poisson = d$poisson, Gamma = exp(d$gaussian / 3), d$binomial)
    m <- glm(y ~ ., data = df, family = fam, offset = d$offset, control = list(epsilon = 1e-14))
    e <- enet(d$x, y, family = fam, lambda = 0, nfolds = 0, offset = d$offset, thresh = 1e-15,
              maxit = 1e6)
    expect_equal(unname(coef(e)), unname(coef(m)), tolerance = 1e-6)
    expect_equal(e$nulldev * (1 - e$dev.ratio), m$deviance, tolerance = 1e-8)
  }
  skip_if_not_installed("survival")
  s <- survival::Surv(d$start, d$start + d$time, d$status)
  for (ties in c("efron", "breslow")) {
    strata <- survival::strata
    m <- survival::coxph(s ~ d$x + strata(d$strata), ties = ties)
    e <- enet(d$x, s, lambda = 0, nfolds = 0, strata = d$strata, cox.ties = ties, thresh = 1e-15,
              maxit = 1e6)
    expect_equal(unname(coef(e)[-1]), unname(coef(m)), tolerance = 1e-6)
  }
})

test_that("survival curves are those of survfit()", {
  skip_if_not_installed("survival")
  d <- fam_data(p = 5)
  df <- data.frame(d$x, time = d$time, status = d$status)
  s <- survival::Surv(d$time, d$status)
  for (ties in c("efron", "breslow")) {
    e <- enet(d$x, s, alpha = 1, lambda = 1e-12, foldid = d$foldid, cox.ties = ties, thresh = 1e-15,
              maxit = 1e6)
    m <- survival::coxph(survival::Surv(time, status) ~ X1 + X2 + X3 + X4 + X5, df, ties = ties)
    sf <- summary(survival::survfit(m, newdata = df[1:3, ]), times = c(2, 5, 12))$surv
    expect_equal(unname(predict(e, d$x[1:3, ], type = "survival", times = c(2, 5, 12))),
                 unname(t(sf)), tolerance = 1e-6)
  }
  expect_error(predict(e, d$x, s = 0.1, type = "survival"), "lambda.min")
  z <- predict(e, d$x, type = "link")
  expect_equal(enet_assess(e, d$x, s)$C, survival::concordance(s ~ I(-z))$concordance)
})

test_that("a sparse x gives the fit of the dense one", {
  skip_if_not_installed("Matrix")
  d <- fam_data()
  set.seed(8)
  xs <- Matrix::rsparsematrix(150, 30, 0.15)
  xs[, 3] <- 0
  xd <- as.matrix(xs)
  y <- list(gaussian = d$gaussian, binomial = d$binomial, poisson = d$poisson,
            multinomial = d$multinomial, mgaussian = d$mgaussian,
            cox = cbind(time = d$time, status = d$status))
  for (f in names(y)) for (relax in c(FALSE, TRUE)) {
    fit <- function(x) enet(x, y[[f]], family = f, foldid = d$foldid, relax = relax, nthreads = 2)
    a <- fit(xs)
    b <- fit(xd)
    expect_s4_class(if (is.list(a$beta)) a$beta[[1]] else a$beta, "dgCMatrix")
    expect_equal(stack_beta(a$beta), stack_beta(b$beta), tolerance = 1e-8)
    expect_equal(a$cvm, b$cvm, tolerance = 1e-8)
    expect_identical(a$index, b$index)
    expect_identical(a$df, b$df)
    expect_equal(predict(a, xs), predict(b, xd), tolerance = 1e-8)
  }
})

test_that("fits of every family are identical for any number of threads", {
  d <- fam_data()
  y <- list(poisson = d$poisson, multinomial = d$multinomial, mgaussian = d$mgaussian,
            cox = cbind(time = d$time, status = d$status))
  for (f in names(y)) {
    a <- enet(d$x, y[[f]], family = f, seed = 1, relax = TRUE, nthreads = 1)
    b <- enet(d$x, y[[f]], family = f, seed = 1, relax = TRUE, nthreads = 4)
    a$call <- b$call <- a$nthreads_used <- b$nthreads_used <- NULL
    expect_identical(a, b)
  }
})

test_that("the family follows from the response", {
  d <- fam_data()
  f <- function(y) enet(d$x, y, nfolds = 0, nlambda = 5)$family
  expect_identical(f(d$gaussian), "gaussian")
  expect_identical(f(d$binomial), "binomial")
  expect_identical(f(d$binomial == 1), "binomial")
  expect_identical(f(d$multinomial), "multinomial")
  expect_identical(f(d$mgaussian), "mgaussian")
  expect_error(enet(d$x, -d$poisson, family = "poisson"), "non-negative")
  expect_error(enet(d$x, d$poisson, family = "cox"), "Surv")
  expect_error(enet(d$x, 0 * d$poisson, family = "poisson"), "zero counts")
  expect_error(enet(d$x, cbind(time = d$time, status = 0), family = "cox"), "no events")
})
