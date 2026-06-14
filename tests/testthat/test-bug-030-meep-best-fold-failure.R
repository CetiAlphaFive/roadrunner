# BUG-030 regression test (meep MAJOR M3).
#
# ensemble = "best" sets a single learner's weight to 1. If that learner failed
# on one fold, the whole fold's *_hat_oof was NA -- even though OTHER learners
# produced predictions for those rows. The silent NAs propagated downstream
# into causal_forest(Y.hat=, W.hat=) with no warning.
#
# Fix: when the best learner is missing for some rows, fall back per-row to the
# surviving learners (renormalize over the available learners for those rows,
# like the average / stack paths) and emit a warning(). Never return silent NA
# OOF rows.

test_that("ensemble='best' falls back per-row when the best learner fails a fold", {
  set.seed(1)
  n <- 90; p <- 3
  X <- matrix(rnorm(n * p), n, p)
  rownames(X) <- as.character(seq_len(n))   # carry original row ids
  Y <- X[, 1] + 0.5 * X[, 2] + rnorm(n, sd = 0.3)

  # "good": an OLS fit that is the best on OOF loss everywhere it runs, but is
  # rigged to ERROR on exactly ONE fold -- the fold whose training set excludes
  # row id "1". "backup" is a noisier mean predictor (worse OOF -> never the
  # "best") that always succeeds, so it survives on the failed fold's rows.
  good <- list(
    fit = function(X, y, family, weights, hp) {
      if (!("1" %in% rownames(as.matrix(X))))
        stop("rigged failure on the fold that holds out row 1")
      df <- as.data.frame(X); df$.y <- y
      lm(.y ~ ., data = df)
    },
    predict = function(model, newX, family) {
      as.numeric(predict(model, newdata = as.data.frame(newX)))
    }
  )
  backup <- list(
    fit = function(X, y, family, weights, hp) list(mu = mean(y)),
    predict = function(model, newX, family)
      rep(model$mu, nrow(as.matrix(newX)))
  )

  folds <- build_folds(n, 3L, seed = 5)

  expect_warning(
    fit <- meep(X, Y, folds = folds,
                learners = list(good = good, backup = backup),
                ensemble = "best", tune = "none", calibrate = "none"),
    "fall|surviv|fail|best|missing",
    ignore.case = TRUE
  )

  # No silent NA rows in the combined OOF despite the best learner failing a
  # fold -- the surviving learner fills those rows.
  expect_false(anyNA(fit$y_hat_oof))
  # "good" must remain the chosen (best) learner; backup only fills the gap.
  expect_equal(unname(which.max(fit$ensemble_weights$outcome)), 1L)
})
