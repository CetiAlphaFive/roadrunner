# BUG-010 regression test.
#
# NA values in factor or character columns of newdata must never drop rows
# (length(predict(fit, newdata)) == nrow(newdata)) and are not an error.
# A fit without missing values stores no fill values, so those rows get NA
# predictions with a warning; a fit that imputed fills them with the stored
# most frequent level.

test_that("predict returns NA rows when newdata has NA in a factor column", {
  set.seed(1)
  df <- data.frame(num = stats::runif(50),
                   cat = factor(sample(c("a", "b"), 50, replace = TRUE)))
  yy <- df$num + (df$cat == "b") + stats::rnorm(50, sd = 0.2)
  fit <- ares(df, yy, nthreads = 2)
  df2 <- df
  df2$cat[1:5] <- NA
  expect_warning(p <- predict(fit, df2), "newdata")
  expect_length(p, nrow(df2))
  expect_true(all(is.na(p[1:5])))
  expect_equal(p[-(1:5)], predict(fit, df[-(1:5), ]))
})

test_that("predict returns NA rows when newdata has NA in a character column", {
  set.seed(2)
  df <- data.frame(num = stats::runif(40),
                   cat = sample(c("A", "B", "C"), 40, replace = TRUE),
                   stringsAsFactors = FALSE)
  yy <- df$num + as.integer(df$cat == "B") + stats::rnorm(40, sd = 0.2)
  fit <- ares(df, yy, nthreads = 2)
  df2 <- df
  df2$cat[c(2, 7, 11)] <- NA_character_
  expect_warning(p <- predict(fit, df2), "newdata")
  expect_length(p, nrow(df2))
  expect_identical(which(is.na(p)), c(2L, 7L, 11L))
})

test_that("a fit that imputed fills a factor NA in newdata with the stored level", {
  set.seed(3)
  df <- data.frame(num = stats::runif(30),
                   grp = factor(sample(c("x", "y"), 30, replace = TRUE)))
  yy <- df$num + (df$grp == "y") + stats::rnorm(30, sd = 0.2)
  df_na <- df
  df_na$grp[c(4, 9)] <- NA
  fit <- suppressWarnings(ares(df_na, yy, nthreads = 2))
  top <- names(which.max(table(df_na$grp)))
  expect_identical(fit$na.modes$grp, top)
  df2 <- df
  df2$grp[1] <- NA
  df_fill <- df2
  df_fill$grp[1] <- top
  expect_warning(p <- predict(fit, df2), "levels stored from training")
  expect_false(anyNA(p))
  expect_equal(p, predict(fit, df_fill))
})

test_that("predict still works when factor columns have no NAs (no regression)", {
  set.seed(4)
  df <- data.frame(num = stats::runif(40),
                   cat = factor(sample(c("a", "b"), 40, replace = TRUE)))
  yy <- df$num + (df$cat == "b") + stats::rnorm(40, sd = 0.2)
  fit <- ares(df, yy, nthreads = 2)
  p <- predict(fit, df)
  expect_equal(length(p), nrow(df))
  expect_true(all(!is.na(p)))
})
