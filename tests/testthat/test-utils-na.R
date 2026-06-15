test_that(".rr_na_action_x imputes column medians and stores them", {
  x <- matrix(c(1, 2, NA, 4, 10, 20, 30, 40), ncol = 2,
              dimnames = list(NULL, c("a", "b")))
  expect_warning(out <- .rr_na_action_x(x, y = 1:4, na.action = "impute",
                                        prefix = "t"),
                 "median-imputed")
  expect_equal(unname(out$x[3, 1]), stats::median(c(1, 2, 4)))
  expect_equal(unname(out$na.medians[1]), stats::median(c(1, 2, 4)))
  expect_identical(colnames(out$x), c("a", "b"))
  expect_false(anyNA(out$x))
  expect_length(out$y, 4L)
})

test_that(".rr_na_action_x omit drops incomplete rows and subsets y/weights", {
  x <- matrix(c(1, NA, 3, 4, 5, 6), ncol = 2)
  expect_warning(out <- .rr_na_action_x(x, y = 1:3, weights = c(1, 1, 1),
                                        na.action = "omit", prefix = "t",
                                        min_rows = 1L),
                 "dropped 1")
  expect_equal(nrow(out$x), 2L)
  expect_length(out$y, 2L)
  expect_length(out$weights, 2L)
  expect_null(out$na.medians)
})

test_that(".rr_na_action_x rejects NaN/Inf in x", {
  x <- matrix(c(1, Inf, 3, 4), ncol = 2)
  expect_error(.rr_na_action_x(x, na.action = "impute", prefix = "t"),
               "NaN or \\+/-Inf")
})

test_that(".rr_na_action_x errors on entirely-NA column under impute", {
  x <- matrix(c(NA, NA, 3, 4), ncol = 2)
  expect_error(.rr_na_action_x(x, na.action = "impute", prefix = "t"),
               "entirely NA")
})

test_that(".rr_na_action_x omit aborts below min_rows", {
  x <- matrix(c(1, NA, NA, 4, 5, 6), ncol = 2)
  expect_error(suppressWarnings(
    .rr_na_action_x(x, y = 1:3, na.action = "omit", prefix = "t",
                    min_rows = 3L)),
    "fewer than 3 rows")
})

test_that(".rr_na_impute_newdata uses stored medians", {
  xn <- matrix(c(1, NA, 3, 4), ncol = 2)
  expect_warning(out <- .rr_na_impute_newdata(xn, na.medians = c(7, 7),
                                              prefix = "p"),
                 "median-imputed")
  expect_equal(out$x[2, 1], 7)
  expect_false(any(out$na_rows_mask))
})

test_that(".rr_na_impute_newdata flags omit-path rows for NA-out", {
  xn <- matrix(c(1, NA, 3, 4), ncol = 2)
  expect_warning(out <- .rr_na_impute_newdata(xn, na.medians = NULL,
                                              prefix = "p"),
                 "no medians stored")
  expect_true(out$na_rows_mask[2])
  expect_equal(out$x[2, 1], 0)
})

test_that(".rr_na_df_x imputes numeric columns only", {
  df <- data.frame(a = c(1, NA, 3), f = factor(c("x", "y", "x")))
  expect_warning(out <- .rr_na_df_x(df, na.action = "impute", prefix = "t"),
                 "median-imputed")
  expect_equal(out$df$a[2], stats::median(c(1, 3)))
  expect_equal(unname(out$na.medians["a"]), stats::median(c(1, 3)))
})

test_that(".rr_na_df_x omit drops rows and returns keep mask", {
  df <- data.frame(a = c(1, NA, 3, 4, 5), f = factor(c("x", "y", "x", "y", "x")))
  expect_warning(out <- .rr_na_df_x(df, na.action = "omit", prefix = "t",
                                    min_rows = 1L),
                 "dropped 1")
  expect_equal(nrow(out$df), 4L)
  expect_equal(out$keep, c(TRUE, FALSE, TRUE, TRUE, TRUE))
  expect_null(out$na.medians)
})
