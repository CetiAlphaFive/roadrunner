# Penalty factors, limits, relaxed fits, measures and the tools around a fit.

opt_data <- function(n = 120, p = 10) {
  set.seed(21)
  x <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("v", seq_len(p))))
  eta <- x[, 1] - 0.6 * x[, 2] + 0.4 * x[, 3]
  list(x = x, eta = eta, y = eta + rnorm(n), b = rbinom(n, 1, plogis(eta)),
       w = runif(n, 0.5, 2), foldid = rep_len(1:5, n), off = rnorm(n, sd = 0.4))
}
ctl <- list(thresh = 1e-13)
glmnet_new <- function() skip_if_not_installed("glmnet", "5.0")

test_that("penalty factors, exclusions, limits and offsets match cv.glmnet", {
  glmnet_new()
  d <- opt_data()
  pf <- c(1, 0, 2, 1, 1, 0.5, 1, 1, 1, 1)
  y <- list(gaussian = d$y, binomial = d$b, poisson = round(exp(d$eta / 2)))
  lam <- exp(seq(1, -6, length.out = 30))
  for (f in names(y)) for (a in c(1, 0.3, 0)) {
    g <- suppressWarnings(glmnet::cv.glmnet(
      d$x, y[[f]], family = f, alpha = a, lambda = lam, foldid = d$foldid, weights = d$w,
      penalty.factor = pf, exclude = 5, lower.limits = -0.3, upper.limits = 0.5,
      offset = d$off, control = ctl))
    e <- enet(d$x, y[[f]], family = f, alpha = a, lambda = lam, foldid = d$foldid, weights = d$w,
              penalty.factor = pf, exclude = "v5", lower.limits = -0.3, upper.limits = 0.5,
              offset = d$off, thresh = 1e-13, maxit = 1e6)
    expect_lt(max(abs(e$beta - as.matrix(g$glmnet.fit$beta))), 1e-5)
    expect_lt(max(abs(e$cvm - g$cvm)), 1e-6)
    expect_identical(e$lambda.min, g$lambda.min)
    expect_true(all(e$beta >= -0.3 & e$beta <= 0.5))
    expect_true(all(e$beta["v5", ] == 0))
    expect_true(all(e$beta["v2", ] != 0))
  }
  # generated lambdas start where the first penalised predictor enters
  g <- glmnet::glmnet(d$x, d$y, penalty.factor = pf, control = ctl)
  e <- enet(d$x, d$y, alpha = 1, penalty.factor = pf, nfolds = 0, thresh = 1e-13)
  expect_equal(e$lambda, g$lambda, tolerance = 1e-10)
})

test_that("a grouped update with limits solves its problem", {
  d <- opt_data()
  Y <- cbind(d$y, -d$y + d$eta, d$x[, 4])
  lam <- 0.1
  e <- enet(d$x, Y, alpha = 0.7, lambda = lam, nfolds = 0, standardize = FALSE,
            upper.limits = 0.2, lower.limits = -0.35, thresh = 1e-15)
  B <- coef(e)
  loss <- function(B) {
    R <- Y - cbind(1, d$x) %*% B
    b <- B[-1, ]
    sum(R^2) / 2 / nrow(Y) + lam * (0.15 * sum(b^2) + 0.7 * sum(sqrt(rowSums(b^2))))
  }
  expect_true(all(B[-1, ] <= 0.2 & B[-1, ] >= -0.35))
  base <- loss(B)
  set.seed(1)
  for (i in 1:300) {
    A <- B + matrix(rnorm(length(B), sd = 10^runif(1, -5, -1)), nrow(B)) * rbinom(length(B), 1, 0.3)
    A[-1, ] <- pmin(pmax(A[-1, ], -0.35), 0.2)
    expect_gte(loss(A), base - 1e-12)
  }
})

test_that("relaxed fits are least squares and glm refits, and CV matches glmnet", {
  d <- opt_data()
  lam <- exp(seq(0, -4, length.out = 20))
  e <- enet(d$x, d$b, alpha = 1, relax = TRUE, lambda = lam, foldid = d$foldid, thresh = 1e-13)
  act <- which(e$beta[, 12] != 0)
  m <- glm(d$b ~ d$x[, act], family = binomial, control = list(epsilon = 1e-14))
  expect_equal(unname(c(e$relaxed$a0[12], e$relaxed$beta[act, 12])), unname(coef(m)), tolerance = 1e-7)
  s <- e$lambda[12]
  expect_equal(coef(e, s = s, gamma = 0.25), 0.25 * coef(e, s = s, gamma = 1) + 0.75 * coef(e, s = s, gamma = 0))
  expect_equal(coef(e), coef(e, s = e$lambda.min, gamma = e$gamma.min))
  expect_error(coef(enet(d$x, d$y, seed = 1), gamma = 0), "relax")
  glmnet_new()
  y <- list(gaussian = d$y, binomial = d$b,
            multinomial = factor(findInterval(d$y, c(-0.7, 0.7))), mgaussian = cbind(d$y, d$eta + d$off))
  for (f in names(y)) {
    g <- suppressWarnings(glmnet::cv.glmnet(d$x, y[[f]], family = f, relax = TRUE, lambda = lam,
                                            foldid = d$foldid, control = list(thresh = 1e-12)))
    e <- enet(d$x, y[[f]], family = f, alpha = 1, relax = TRUE, lambda = lam, foldid = d$foldid,
              thresh = 1e-12)
    cv <- vapply(g$relaxed$statlist, function(z) unname(z$cvm), numeric(length(lam)))
    expect_lt(max(abs(cv - e$relaxed$cvm)), 1e-4)
  }
})

test_that("every measure matches cv.glmnet", {
  glmnet_new()
  d <- opt_data()
  for (m in c("mse", "mae", "class", "auc")) for (gr in c(TRUE, FALSE)) {
    g <- suppressWarnings(glmnet::cv.glmnet(d$x, d$b, family = "binomial", type.measure = m,
                                            grouped = gr, foldid = d$foldid, weights = d$w, control = ctl))
    e <- enet(d$x, d$b, alpha = 1, type.measure = m, grouped = gr, foldid = d$foldid, weights = d$w,
              thresh = 1e-13)
    expect_lt(max(abs(e$cvm - g$cvm)), 1e-6)
    expect_lt(max(abs(e$cvsd - g$cvsd)), 1e-6)
    expect_equal(c(e$lambda.min, e$lambda.1se), c(g$lambda.min, g$lambda.1se))
  }
  g <- glmnet::cv.glmnet(d$x, d$b, family = "binomial", alignment = "fraction", keep = TRUE,
                         foldid = d$foldid, control = ctl)
  e <- enet(d$x, d$b, alpha = 1, alignment = "fraction", keep = TRUE, foldid = d$foldid, thresh = 1e-13)
  expect_lt(max(abs(e$cvm - g$cvm)), 1e-6)
  expect_lt(max(abs(e$fit.preval - g$fit.preval)), 1e-4)
  expect_warning(enet(d$x, d$b, type.measure = "auc", nfolds = 20, seed = 1), "fewer folds")
  expect_error(enet(d$x, d$y, type.measure = "auc"), "does not apply")
})

test_that("alpha is chosen on common folds", {
  d <- opt_data()
  e <- enet(d$x, d$y, alpha = c(0, 0.5, 1), foldid = d$foldid)
  one <- lapply(c(0, 0.5, 1), function(a) enet(d$x, d$y, alpha = a, foldid = d$foldid))
  expect_equal(e$alpha.cv$cvm, vapply(one, function(z) min(z$cvm), 1))
  best <- which.min(e$alpha.cv$cvm)
  expect_identical(e$alpha, c(0, 0.5, 1)[best])
  expect_identical(e$beta, one[[best]]$beta)
  expect_error(enet(d$x, d$y, alpha = c(0, 1), nfolds = 0), "cross-validation")
})

test_that("ridge() and lasso() are enet() at the ends", {
  d <- opt_data()
  expect_identical(lasso(d$x, d$y, seed = 1)$beta, enet(d$x, d$y, alpha = 1, seed = 1)$beta)
  r <- roadrunner::ridge(mpg ~ wt + factor(cyl), data = mtcars, seed = 1)
  expect_identical(r$alpha, 0)
  expect_identical(length(predict(r, mtcars)), 32L)
  expect_error(lasso(d$x, d$y, alpha = 0.5), "alpha is 1")
})

test_that("adaptive and function penalties are worked out within each fold", {
  d <- opt_data()
  rows <- list()
  pf <- function(x, y) {
    rows[[length(rows) + 1L]] <<- nrow(x)
    1 / abs(drop(cor(x, y)))
  }
  e <- enet(d$x, d$y, alpha = 1, penalty.factor = pf, foldid = d$foldid)
  expect_identical(unlist(rows), c(120L, rep(96L, 5)))
  v <- 1 / abs(drop(cor(d$x, d$y)))
  expect_equal(unname(e$penalty.factor), unname(v * 10 / sum(v)))
  # the fold paths too: compare with fits by hand
  k <- d$foldid == 2
  lam <- e$lambda[c(5, 20)]
  sq <- vapply(1:5, function(j) {
    k <- d$foldid == j
    f <- enet(d$x[!k, ], d$y[!k], alpha = 1, lambda = e$lambda, nfolds = 0,
              penalty.factor = 1 / abs(drop(cor(d$x[!k, ], d$y[!k]))))
    colMeans((d$y[k] - predict(f, d$x[k, ], s = lam))^2)
  }, numeric(2))
  expect_equal(unname(rowMeans(sq)), e$cvm[c(5, 20)], tolerance = 1e-6)
  a <- lasso(d$x, d$y, penalty.factor = "adaptive", seed = 1)
  expect_lt(a$penalty.factor[["v1"]], a$penalty.factor[["v7"]])
})

test_that("named penalties reach the columns of a factor", {
  df <- data.frame(y = rnorm(90), g = factor(rep(c("a", "b", "c"), 30)), z = rnorm(90), u = rnorm(90))
  for (e in list(enet(y ~ g + z + u, df, penalty.factor = c(g = 0), exclude = "u", seed = 1),
                 enet(df[-1], df$y, penalty.factor = c(g = 0), exclude = "u", seed = 1))) {
    expect_true(all(e$beta[c("gb", "gc"), ] != 0))
    expect_true(all(e$beta["u", ] == 0))
  }
  expect_error(enet(df[-1], df$y, penalty.factor = c(nope = 0)), "names no predictor")
  expect_error(enet(df[-1], df$y, penalty.factor = 0), "supply `lambda`")
  expect_error(enet(df[-1], df$y, lower.limits = 1), "at most 0")
  expect_warning(enet(df[-1], df$y, penalty.factr = 1), "unused argument")
})

test_that("offset() and strata() terms are found again by predict()", {
  e <- enet(cyl ~ wt + hp + offset(log(disp)), mtcars, family = "poisson", seed = 1)
  x <- as.matrix(mtcars[c("wt", "hp")])
  m <- enet(x, mtcars$cyl, family = "poisson", offset = log(mtcars$disp), seed = 1)
  expect_equal(predict(e, mtcars), predict(m, x, newoffset = log(mtcars$disp)))
  expect_error(predict(m, x), "newoffset")
  skip_if_not_installed("survival")
  lung <- survival::lung[!is.na(survival::lung$ph.ecog), ]
  Surv <- survival::Surv
  f <- enet(Surv(time, status == 2) ~ age + ph.ecog + survival::strata(sex), lung, foldid = rep_len(1:5, 227))
  g <- enet(as.matrix(lung[c("age", "ph.ecog")]), Surv(lung$time, lung$status == 2),
            strata = lung$sex, foldid = rep_len(1:5, 227))
  expect_equal(unname(f$beta), unname(g$beta))
  expect_equal(unname(predict(f, lung[1:4, ], type = "survival", times = c(100, 400))),
               unname(predict(g, as.matrix(lung[1:4, c("age", "ph.ecog")]), type = "survival",
                              times = c(100, 400), newstrata = lung$sex[1:4])))
})

test_that("exact = TRUE refits at the requested lambda", {
  d <- opt_data()
  e <- enet(d$x, d$b, alpha = 1, seed = 1, thresh = 1e-13)
  s <- mean(e$lambda[10:11])
  ref <- enet(d$x, d$b, alpha = 1, nfolds = 0, lambda = s, thresh = 1e-13)
  expect_equal(unname(coef(e, s = s, exact = TRUE, x = d$x, y = d$b)), unname(coef(ref)[]), tolerance = 1e-5)
  expect_error(coef(e, s = s, exact = TRUE), "training data")
  expect_error(coef(e, s = s, exact = TRUE, x = d$x[-1, ], y = d$b[-1]), "those of the fit")
})

test_that("paths without cross-validation, dfmax and pmax", {
  d <- opt_data()
  e <- enet(d$x, d$y, alpha = 1, nfolds = 0)
  expect_null(e$cvm)
  expect_identical(dim(predict(e, d$x)), c(120L, length(e$lambda)))
  expect_error(coef(e, s = "lambda.min"), "not cross-validated")
  expect_output(print(e), "not cross-validated")
  s <- enet(d$x, d$y, alpha = 1, nfolds = 0, dfmax = 3)
  expect_lt(length(s$lambda), length(e$lambda))
  expect_true(all(s$df[-length(s$df)] <= 3))
  expect_warning(q <- enet(d$x, d$y, alpha = 1, nfolds = 0, pmax = 3), "pmax")
  expect_lte(sum(rowSums(q$beta != 0) > 0), 3)
  r <- enet(d$x, d$y, nfolds = 0, lambda.min.ratio = 0.1, nlambda = 10)
  expect_equal(r$lambda[10] / r$lambda[1], 0.1)
})

test_that("enet_assess(), enet_confusion() and enet_roc() agree with glmnet and the CV curve", {
  d <- opt_data()
  e <- enet(d$x, d$b, alpha = 1, foldid = d$foldid)
  p <- predict(e, d$x)
  a <- enet_assess(e, d$x, d$b)
  expect_equal(a$mse, 2 * mean((d$b - p)^2))
  expect_equal(a$class, mean((p > 0.5) != d$b))
  roc <- enet_roc(e, d$x, d$b)
  h <- c(0, roc$TPR)
  expect_equal(sum(diff(c(0, roc$FPR)) * (h[-1] + h[-length(h)]) / 2), a$auc)
  tab <- enet_confusion(e, d$x, d$b)
  expect_equal(1 - sum(diag(tab)) / sum(tab), a$class)
  f3 <- factor(findInterval(d$y, c(-0.7, 0.7)), labels = c("lo", "mid", "hi"))
  m <- enet(d$x, f3, alpha = 1, foldid = d$foldid)
  expect_equal(enet_assess(m, d$x, f3)$class, mean(predict(m, d$x, type = "class") != f3))
  glmnet_new()
  g <- glmnet::glmnet(d$x, f3, family = "multinomial", lambda = m$lambda, control = ctl)
  z <- glmnet::assess.glmnet(g, d$x, f3, s = m$lambda.min)
  t <- enet_assess(enet(d$x, f3, alpha = 1, lambda = m$lambda, nfolds = 0, thresh = 1e-13),
                   d$x, f3, s = m$lambda.min)
  for (k in c("deviance", "class", "mse", "mae")) expect_equal(t[[k]], as.vector(z[[k]]), tolerance = 1e-6)
})

test_that("plots draw for each kind of fit", {
  d <- opt_data()
  f <- tempfile(fileext = ".pdf")
  pdf(f)
  on.exit({ dev.off(); unlink(f) })
  e <- enet(d$x, d$y, seed = 1, relax = TRUE)
  expect_invisible(plot(e))
  for (v in c("lambda", "norm", "dev")) expect_invisible(plot(e, "path", v, label = TRUE))
  m <- enet(d$x, factor(findInterval(d$y, c(-0.7, 0.7))), seed = 1)
  expect_invisible(plot(m, "path"))
  expect_invisible(plot(m, "path", response = "1"))
  expect_error(plot(m, "path", response = "9"), "no such")
})
