# Per-learner smart factor-encoding defaults in meep (encoding = "per_learner").
# Rule: binary factor -> onehot (0/1) for all learners; >=3-level factor ->
# means for the flexible learners (krls/ares/bgam) and onehot for the linear
# ones (ols/logreg/plda); onehot fallback when no numeric covariate exists.

test_that(".meep_smart_encoding_spec returns NULL for numeric-only X", {
  expect_null(.meep_smart_encoding_spec(matrix(rnorm(20), 10, 2), "krls"))
  expect_null(.meep_smart_encoding_spec(
    data.frame(a = rnorm(10), b = rnorm(10)), "krls"))
})

test_that(".meep_smart_encoding_spec: binary factor -> onehot for every learner", {
  df <- data.frame(z = rnorm(20), b = factor(sample(c("y", "n"), 20, TRUE)))
  for (lr in c("krls", "ares", "bgam", "ols", "logreg", "plda"))
    expect_equal(.meep_smart_encoding_spec(df, lr)$b, "onehot")
})

test_that(".meep_smart_encoding_spec: 3-level -> means flexible, onehot linear", {
  df <- data.frame(z = rnorm(30), g = factor(sample(c("a", "b", "c"), 30, TRUE)))
  for (lr in c("krls", "ares", "bgam"))
    expect_equal(.meep_smart_encoding_spec(df, lr)$g, "means")
  for (lr in c("ols", "logreg", "plda"))
    expect_equal(.meep_smart_encoding_spec(df, lr)$g, "onehot")
})

test_that(".meep_smart_encoding_spec: 3-level, no numeric -> onehot (means impossible)", {
  df <- data.frame(g = factor(sample(c("a", "b", "c"), 30, TRUE)),
                   h = factor(sample(c("x", "y", "z"), 30, TRUE)))
  expect_equal(.meep_smart_encoding_spec(df, "krls")$g, "onehot")
})

test_that("meep(encoding='per_learner') default runs on a factor df, yields OOF", {
  set.seed(1)
  n <- 120
  df <- data.frame(z1 = rnorm(n), g = factor(sample(letters[1:4], n, TRUE)),
                   z2 = rnorm(n))
  y <- df$z1 + df$z2 + rnorm(n)
  fit <- meep(y, X = df, learners = c("krls", "ols", "ares"), folds = 3,
              tune = "none", calibrate = "none")
  om <- fit$oof_matrix$outcome
  expect_true(all(c("krls", "ares", "ols") %in% colnames(om)))
  expect_false(all(is.na(om[, "krls"])))
  expect_false(all(is.na(om[, "ols"])))
})
