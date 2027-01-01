# mlp() and svm() in rr_tune() and meep().

wire_data <- function(n = 200, seed = 21) {
  set.seed(seed)
  x <- matrix(rnorm(n * 4), n, dimnames = list(NULL, paste0("x", 1:4)))
  pr <- stats::plogis(1.5 * x[, 1] - x[, 2]^2 + 0.5)
  d <- as.numeric(runif(n) < pr)
  list(x = x, d = d, z = factor(ifelse(d == 1, "b", "a")),
       y = sin(x[, 1]) + x[, 2]^2 + 0.5 * d + rnorm(n, sd = 0.3),
       m = factor(sample(c("u", "v", "w"), n, TRUE)))
}

test_that("rr_tune() tunes svm() for numbers and classes", {
  d <- wire_data()
  t1 <- rr_tune("svm", d$x, d$y, trials = 5, folds = 3, seed = 1, args = list(nthreads = 1))
  expect_setequal(names(t1$best), c("cost", "gamma", "epsilon"))
  expect_s3_class(t1$fit, "svm_rr")
  expect_identical(t1$metric, "rmse")
  t2 <- rr_tune("svm", d$x, d$z, trials = 5, folds = 3, seed = 1, args = list(nthreads = 1))
  expect_setequal(names(t2$best), c("cost", "gamma"))
  expect_identical(t2$metric, "error")
  # the first trial is svm()'s own default
  expect_equal(unlist(t2$trials[1L, c("cost", "gamma")]), c(cost = 1, gamma = 1 / 4))
  t3 <- rr_tune("svm", d$x, d$z, trials = 4, folds = 3, seed = 1,
                args = list(nthreads = 1, probability = TRUE))
  expect_identical(t3$metric, "logloss")
  expect_false(is.null(t3$fit$prob))
  t4 <- rr_tune("svm", d$x, d$m, trials = 3, folds = 3, seed = 1,
                args = list(nthreads = 1, kernel = "linear"))
  expect_identical(names(t4$best), "cost")
  # same seed, same search
  t5 <- rr_tune("svm", d$x, d$z, trials = 5, folds = 3, seed = 1, args = list(nthreads = 1))
  expect_identical(t2$best, t5$best)
})

test_that("rr_tune() tunes mlp() for numbers and classes", {
  d <- wire_data()
  a <- list(nthreads = 1, max_iter = 40)
  t1 <- rr_tune("mlp", d$x, d$y, trials = 4, folds = 3, seed = 1, args = a)
  expect_setequal(names(t1$best), c("hidden", "alpha", "activation"))
  expect_s3_class(t1$fit, "mlp")
  t2 <- rr_tune("mlp", d$x, d$z, trials = 3, folds = 3, seed = 1, args = a)
  expect_identical(t2$metric, "logloss")
  t3 <- rr_tune("mlp", d$x, d$m, trials = 3, folds = 3, seed = 1, args = a)
  expect_identical(t3$fit$family, "multinomial")
  t4 <- rr_tune("mlp", d$x, d$d, trials = 3, folds = 3, seed = 1, args = c(a, list(family = "binomial")))
  expect_identical(t4$fit$family, "binomial")
  t5 <- rr_tune("mlp", d$x, d$y, trials = 4, folds = 3, seed = 1, args = a)
  expect_identical(t1$best, t5$best)
  expect_equal(predict(t1$fit, d$x), predict(t5$fit, d$x))
  expect_error(rr_tune("mlp", d$x, d$y, trials = 2, args = list(init = list())), "init")
})

test_that("`tune =` in svm() and mlp() returns the tuned fit", {
  d <- wire_data(120)
  ct <- rr_tune_control(trials = 3, folds = 3, seed = 2)
  s <- svm(d$x, d$z, tune = ct, cost = 2, nthreads = 1)
  expect_s3_class(s, "svm_rr")
  expect_identical(s$cost, 2)                       # a setting that was given stays
  expect_identical(names(s$tuning$best), "gamma")
  df <- data.frame(y = d$y, d$x)
  m <- mlp(y ~ ., df, tune = ct, max_iter = 30, nthreads = 1)
  expect_s3_class(m, "mlp")
  expect_false(is.null(m$tuning))
})

test_that("meep() takes mlp and svm for continuous and binary nuisances", {
  d <- wire_data()
  reg <- meep_learners()
  expect_true(all(c("mlp", "svm") %in% reg$learner))
  expect_true(all(reg$gaussian[reg$learner %in% c("mlp", "svm")]))
  expect_true(all(reg$binomial[reg$learner %in% c("mlp", "svm")]))
  a <- list(max_iter = 60)
  f1 <- meep(d$x, d$y, d$d, learners = c("ols", "logreg", "mlp", "svm"), seed = 3, nthreads = 1,
             mlp_args = a)
  f2 <- meep(d$x, d$y, d$d, learners = c("ols", "logreg", "mlp", "svm"), seed = 3, nthreads = 2,
             mlp_args = a)
  expect_s3_class(f1, "meep")
  expect_true(length(f1$ensemble_weights) >= 2L)
  for (nm in names(f1$ensemble_weights)) {
    expect_true(all(c("mlp", "svm") %in% names(f1$ensemble_weights[[nm]])))
    expect_false(anyNA(f1$ensemble_weights[[nm]]))
  }
  expect_length(f1$fold_failures, 0L)
  # the same fit again, on another number of threads
  expect_equal(f1$ensemble_weights, f2$ensemble_weights)
  expect_equal(predict(f1, d$x), predict(f2, d$x))
  # the propensity is a probability
  e <- f1$oof_matrix$treatment[, c("mlp", "svm")]
  expect_true(all(e >= 0 & e <= 1))
  expect_true(all(e[, "svm"] > 0 & e[, "svm"] < 1))
  expect_gt(stats::cor(e[, "svm"], d$d), 0.2)
  expect_gt(stats::cor(e[, "mlp"], d$d), 0.2)
  o <- f1$oof_matrix$outcome[, c("mlp", "svm")]
  expect_true(all(is.finite(o)))
  # weights reach both
  w <- rep(c(1, 2), 100)
  f3 <- meep(d$x, d$y, d$d, learners = c("mlp", "svm"), seed = 3, nthreads = 1, weights = w,
             mlp_args = a)
  expect_s3_class(f3, "meep")
  f3b <- meep(d$x, d$y, d$d, learners = c("mlp", "svm"), seed = 3, nthreads = 1, mlp_args = a)
  for (l in c("mlp", "svm"))
    expect_false(isTRUE(all.equal(f3$oof_matrix$outcome[, l], f3b$oof_matrix$outcome[, l])))
  # user arguments reach the learners
  f4 <- meep(d$x, d$y, d$d, learners = c("ols", "logreg", "svm"), seed = 3, nthreads = 1,
             svm_args = list(kernel = "linear"))
  expect_s3_class(f4, "meep")
})

test_that("meep(tune.control = ) tunes mlp and svm", {
  skip_on_cran()
  d <- wire_data(150)
  f <- meep(d$x, d$y, d$d, learners = c("ols", "logreg", "svm", "mlp"), seed = 4, nthreads = 1,
            mlp_args = list(max_iter = 30),
            tune.control = rr_tune_control(trials = 3, folds = 3))
  expect_s3_class(f, "meep")
  expect_true(all(is.finite(unlist(f$ensemble_weights))))
  expect_true(all(c("mlp", "svm") %in% names(f$ensemble_weights$outcome)))
})
