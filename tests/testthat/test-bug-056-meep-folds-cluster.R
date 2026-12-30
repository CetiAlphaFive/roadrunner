# BUG-056 regression test (found by the Lean specification of meep()).
#
# With a `folds` vector, `cluster` was not looked at in cross-fitting:
# meep(X, y, folds = rep_len(1:3, 30), cluster = rep(1:10, each = 3)) put every
# cluster in three folds without a word, although `cluster` is documented to
# keep each cluster in one fold.
#
# Fix: a fold vector given with `cluster` must be constant within every cluster
# (`RespectsClusters` of dev/lean/core/RR/Meep/Crossfit.lean, the hypothesis of
# `oof_honest_cluster`); otherwise meep() stops and names a cluster.

test_that("a fold vector that splits a cluster is refused", {
  set.seed(56)
  n <- 60
  X <- matrix(rnorm(n * 3), n, 3)
  y <- X[, 1] + rnorm(n)
  cl <- rep(sprintf("site%02d", 1:20), each = 3)
  expect_error(meep(X, y, folds = rep_len(1:3, n), cluster = cl, learners = "ols", tune = "none"),
               "puts cluster 'site01' in more than one fold \\(folds 1, 2, 3\\); 19 more clusters are split")
  one <- rep(rep_len(1:4, 20), each = 3); one[5] <- 4L     # row 5 (site02, fold 2) moved to fold 4
  expect_error(meep(X, y, folds = one, cluster = cl, learners = "ols", tune = "none"),
               "puts cluster 'site02' in more than one fold \\(folds 2, 4\\)\\. With")
  expect_error(meep(X, y, folds = one, cluster = cl[-1], learners = "ols", tune = "none"),
               "`cluster` must have length n = 60")
  # the treatment and arm models use the same folds: refused as well
  d <- rbinom(n, 1, 0.5)
  expect_error(meep(X, y, treatment = d, folds = one, cluster = cl, learners = "ols", tune = "none"),
               "more than one fold")
})

test_that("a fold vector that keeps clusters together is used as given", {
  set.seed(57)
  n <- 60
  X <- matrix(rnorm(n * 3), n, 3)
  y <- X[, 1] + rnorm(n)
  cl <- rep(1:20, each = 3)
  f <- rep(sample(rep_len(1:4, 20)), each = 3)
  fit <- meep(X, y, folds = f, cluster = cl, learners = c("ols", "ares"), tune = "none", seed = 1)
  expect_identical(fit$folds, as.integer(f))
  expect_identical(fit$cluster, cl)
  expect_true(all(tapply(fit$folds, cl, function(v) length(unique(v))) == 1L))
  # same cross-fit as without `cluster` (it has nothing else to do with tune = "none")
  ref <- meep(X, y, folds = f, learners = c("ols", "ares"), tune = "none", seed = 1)
  expect_equal(fit$y_hat_oof, ref$y_hat_oof)
  # the result of folds = K with clusters, fed back as a vector, is accepted and agrees
  k <- meep(X, y, folds = 4, cluster = cl, learners = "ols", tune = "none", seed = 3)
  again <- meep(X, y, folds = k$folds, cluster = cl, learners = "ols", tune = "none", seed = 3)
  expect_equal(again$y_hat_oof, k$y_hat_oof)
  # shuffled rows and labels of any type
  o <- sample(n)
  fit_o <- meep(X[o, ], y[o], folds = f[o], cluster = as.character(cl)[o], learners = "ols", tune = "none")
  expect_identical(fit_o$folds, as.integer(f[o]))
})

test_that("with a fold vector, `cluster` still reaches the tuning", {
  set.seed(58)
  n <- 80
  X <- matrix(rnorm(n * 3), n, 3)
  y <- X[, 1]^2 + rnorm(n)
  cl <- rep(1:20, each = 4)
  f <- rep(rep_len(1:2, 20), each = 4)
  # built-in tunable learner: the control handed to it carries the clusters of its rows
  m <- meep(X, y, folds = f, cluster = cl, learners = "ares", tune = "per_fold",
            tune.control = rr_tune_control(trials = 2), seed = 1)
  expect_identical(m$folds, as.integer(f))
  expect_true(all(is.finite(m$y_hat_oof)))
  hp <- roadrunner:::.meep_tune_hp(rr_tune_control(trials = 2), cl[f != 1])
  expect_identical(hp$tune$cluster, cl[f != 1])
})
