# BUG-038 regression test (v0.0.0.9063).
#
# plda.default() did `x <- as.matrix(x); if (!is.numeric(x)) stop(...)`, so a
# data.frame with factor / character columns was rejected with
# "plda: `x` must be numeric." This meant meep() silently dropped the plda
# learner whenever X contained factors.
#
# Fix: expand factor / character columns to a numeric model matrix via
# model.matrix(~ ., x) (dropping the intercept), store factor_info on the fit,
# and replay the same expansion in predict.plda(). Numeric-matrix fits store
# factor_info = NULL and behave exactly as before.

make_factor_df <- function(n = 80L, seed = 11L) {
  set.seed(seed)
  data.frame(
    z1 = rnorm(n),
    f1 = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
    z2 = rnorm(n),
    f2 = factor(sample(c("lo", "hi"), n, replace = TRUE)),
    stringsAsFactors = TRUE
  )
}

test_that("plda() fits a data.frame with factor columns (no 'must be numeric')", {
  df <- make_factor_df()
  y <- factor(rep(c("g1", "g2"), length.out = nrow(df)))
  expect_no_error(fit <- plda(df, y, autotune = FALSE, lambda = 0.1))
  # discrim rows == number of expanded model-matrix columns (intercept dropped).
  enc <- stats::model.matrix(~ ., df)[, -1, drop = FALSE]
  expect_equal(nrow(fit$discrim), ncol(enc))
  expect_false(is.null(fit$factor_info))
})

test_that("numeric-matrix fit stores factor_info = NULL (back-compat)", {
  set.seed(3)
  x <- matrix(rnorm(40 * 4), 40, 4)
  y <- factor(rep(c(1, 2), each = 20))
  fit <- plda(x, y, autotune = FALSE, lambda = 0.1)
  expect_null(fit$factor_info)
})

test_that("predict.plda on a factor df equals predict on the manual encoding", {
  df <- make_factor_df()
  y <- factor(rep(c("g1", "g2"), length.out = nrow(df)))
  enc <- stats::model.matrix(~ ., df)[, -1, drop = FALSE]

  fit_df  <- plda(df, y, autotune = FALSE, lambda = 0.1)
  fit_mat <- plda(enc, y, autotune = FALSE, lambda = 0.1)

  newdf  <- make_factor_df(n = 25L, seed = 99L)
  newenc <- stats::model.matrix(~ ., newdf)[, -1, drop = FALSE]

  cls_df  <- predict(fit_df, newdata = newdf, type = "class")
  cls_mat <- predict(fit_mat, newdata = newenc, type = "class")
  expect_equal(as.character(cls_df), as.character(cls_mat))

  post_df  <- predict(fit_df, newdata = newdf, type = "posterior")
  post_mat <- predict(fit_mat, newdata = newenc, type = "posterior")
  expect_equal(unname(post_df), unname(post_mat))
})

test_that("predict.plda errors on out-of-vocabulary factor levels", {
  df <- make_factor_df()
  y <- factor(rep(c("g1", "g2"), length.out = nrow(df)))
  fit <- plda(df, y, autotune = FALSE, lambda = 0.1)
  bad <- df[1:5, ]
  bad$f1 <- factor(c("a", "b", "c", "z", "a"))  # 'z' unseen in training
  expect_error(predict(fit, newdata = bad), "level")
})

test_that("meep() keeps plda on a factor data.frame (binary y)", {
  df <- make_factor_df(n = 120L, seed = 7L)
  set.seed(7)
  y <- rbinom(nrow(df), 1L, 0.5)
  fit <- meep(y, X = df, learners = "plda", folds = 3L,
              tune = "none", calibrate = "none")
  # No plda fold failure mentioning the old "must be numeric" rejection.
  ff <- fit$fold_failures
  if (length(ff)) {
    msgs <- vapply(ff, function(e) as.character(e$message %||% ""), character(1L))
    expect_false(any(grepl("must be numeric", msgs)))
  }
  # plda contributed a non-NA OOF column for the outcome nuisance.
  om <- fit$oof_matrix$outcome
  expect_true("plda" %in% colnames(om))
  expect_false(all(is.na(om[, "plda"])))
})
