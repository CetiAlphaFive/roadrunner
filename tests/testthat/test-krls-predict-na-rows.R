# krls() predict NA-newdata contract (mirrors BUG-008 for ares).
#
# krls(), like ares(), now handles NA rows in predict() newdata:
#
#   * omit-fit (na.action = "omit", no column medians stored): predicting
#     on newdata with NA rows must WARN ("... will return NA predictions")
#     and set those rows to NA -- not return finite garbage (NaN passed to
#     the kernel collapses silently to a wrong-but-finite value).
#   * impute-fit (na.action = "impute", column medians stored at fit):
#     predict() fills newdata NAs with the stored medians, warns
#     ("median-imputed"), and returns finite predictions for every row.
#
# This pins the contract for the default LS Gaussian-kernel path. There was
# no krls test for it before.

test_that("predict() returns NA for NA newdata rows (omit-fit, LS plain)", {
  set.seed(2)
  x <- matrix(rnorm(120), 40, 3)
  y <- x[, 1] - 0.5 * x[, 2] + rnorm(40) * 0.3
  # Clean training X -> no fit-time NA warning; omit means no medians stored.
  fit <- krls(x, y, na.action = "omit")
  expect_null(fit$na.medians)

  x_pred <- x
  x_pred[c(3, 17), 1] <- NA_real_
  expect_warning(p <- predict(fit, x_pred), "will return NA")

  yhat <- p$fit
  expect_equal(length(yhat), nrow(x_pred))
  expect_true(all(is.na(yhat[c(3, 17)])))
  expect_true(all(is.finite(yhat[-c(3, 17)])))
})

test_that("predict() median-imputes NA newdata rows (impute-fit, LS plain)", {
  set.seed(3)
  x <- matrix(rnorm(120), 40, 3)
  # A training NA forces the fit to stash na.medians (impute branch).
  x[1, 2] <- NA_real_
  y <- rowSums(x, na.rm = TRUE) * 0.3 + rnorm(40) * 0.4
  suppressWarnings(fit <- krls(x, y, na.action = "impute"))
  expect_false(is.null(fit$na.medians))

  x_pred <- x
  x_pred[c(5, 6, 7), 3] <- NA_real_
  expect_warning(p <- predict(fit, x_pred), "median-imputed")

  yhat <- p$fit
  expect_equal(length(yhat), nrow(x_pred))
  expect_true(all(is.finite(yhat)))
})

test_that("predict(type='variance') returns NA for NA newdata rows (omit-fit)", {
  set.seed(4)
  x <- matrix(rnorm(120), 40, 3)
  y <- x[, 1] - 0.5 * x[, 2] + rnorm(40) * 0.3
  fit <- krls(x, y, na.action = "omit", vcov = TRUE)
  expect_null(fit$na.medians)

  x_pred <- x
  x_pred[c(8, 22), 2] <- NA_real_
  suppressWarnings(v <- predict(fit, x_pred, type = "variance"))

  v <- as.numeric(v)
  expect_equal(length(v), nrow(x_pred))
  expect_true(all(is.na(v[c(8, 22)])))
  expect_true(all(is.finite(v[-c(8, 22)])))
})
