make_xy <- function(n = 60, p = 3, seed = 1) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p,
              dimnames = list(NULL, paste0("v", seq_len(p))))
  y <- as.numeric(x %*% rep(1, p) + stats::rnorm(n))
  list(x = x, y = y)
}

test_that("ols impute fills median and stores na.medians", {
  d <- make_xy(); d$x[5, 2] <- NA
  expect_warning(fit <- ols(d$x, d$y, na.action = "impute"), "median-imputed")
  expect_false(is.null(fit$na.medians))
  expect_equal(length(fit$coefficients), ncol(d$x) + 1L)
})

test_that("ols omit drops rows", {
  d <- make_xy(); d$x[5, 2] <- NA
  expect_warning(fit <- ols(d$x, d$y, na.action = "omit"), "dropped 1")
  expect_equal(fit$n, 59L)
})

test_that("ols rejects NaN/Inf in x and non-finite y", {
  d <- make_xy(); d$x[5, 2] <- Inf
  expect_error(ols(d$x, d$y), "NaN or \\+/-Inf")
  d2 <- make_xy(); d2$y[5] <- NA
  expect_error(ols(d2$x, d2$y), "y contains")
})

test_that("ols predict preserves newdata length (impute fit)", {
  d <- make_xy(); d$x[5, 2] <- NA
  fit <- suppressWarnings(ols(d$x, d$y, na.action = "impute"))
  nd <- d$x[1:4, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 4L)
  expect_false(anyNA(pr))
})

test_that("ols predict NA-outs omit-fit rows with NA newdata", {
  d <- make_xy(); d$x[5, 2] <- NA
  fit <- suppressWarnings(ols(d$x, d$y, na.action = "omit"))
  nd <- d$x[1:4, , drop = FALSE]; nd[2, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 4L)
  expect_true(is.na(pr[2]))
})

make_xy_bin <- function(n = 80, p = 3, seed = 2) {
  set.seed(seed)
  x <- matrix(stats::rnorm(n * p), n, p,
              dimnames = list(NULL, paste0("v", seq_len(p))))
  eta <- as.numeric(x %*% rep(0.8, p))
  y <- stats::rbinom(n, 1, stats::plogis(eta))
  list(x = x, y = y)
}

test_that("logreg impute fills median and stores na.medians", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  expect_warning(fit <- logreg(d$x, d$y, na.action = "impute"),
                 "median-imputed")
  expect_false(is.null(fit$na.medians))
})

test_that("logreg omit drops rows; NaN/Inf x and NA y hard-stop", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  expect_warning(fit <- logreg(d$x, d$y, na.action = "omit"), "dropped 1")
  expect_equal(fit$n, 79L)
  d2 <- make_xy_bin(); d2$x[7, 1] <- Inf
  expect_error(logreg(d2$x, d2$y), "NaN or \\+/-Inf")
  d3 <- make_xy_bin(); d3$y[7] <- NA
  expect_error(logreg(d3$x, d3$y), "y contains")
})

test_that("logreg predict preserves newdata length", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  fit <- suppressWarnings(logreg(d$x, d$y, na.action = "impute"))
  nd <- d$x[1:5, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "response"))
  expect_length(pr, 5L)
  expect_false(anyNA(pr))
})

test_that("logreg predict NA-outs omit-fit rows with NA newdata", {
  d <- make_xy_bin(); d$x[7, 1] <- NA
  fit <- suppressWarnings(logreg(d$x, d$y, na.action = "omit"))
  nd <- d$x[1:5, , drop = FALSE]; nd[2, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 5L)
  expect_true(is.na(pr[2]))
})

test_that("bgam impute fills median; omit drops; y/x finite enforced", {
  d <- make_xy(n = 80); d$x[6, 2] <- NA
  expect_warning(fit <- bgam(d$x, d$y, autotune = FALSE, mstop = 50L,
                             na.action = "impute"), "median-imputed")
  expect_false(is.null(fit$na.medians))
  d2 <- make_xy(n = 80); d2$x[6, 2] <- NA
  expect_warning(fit2 <- bgam(d2$x, d2$y, autotune = FALSE, mstop = 50L,
                              na.action = "omit"), "dropped 1")
  expect_equal(fit2$n, 79L)
  d3 <- make_xy(n = 80); d3$x[6, 2] <- Inf
  expect_error(bgam(d3$x, d3$y, autotune = FALSE, mstop = 50L),
               "NaN or \\+/-Inf")
})

test_that("bgam predict preserves newdata length (impute fit)", {
  d <- make_xy(n = 80); d$x[6, 2] <- NA
  fit <- suppressWarnings(bgam(d$x, d$y, autotune = FALSE, mstop = 50L,
                               na.action = "impute"))
  nd <- d$x[1:5, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 5L)
  expect_false(anyNA(pr))
})

# ---- plda (Task 7) ---------------------------------------------------------

make_xy_cls <- function(n = 90, p = 4, seed = 3) {
  set.seed(seed)
  g <- rep(1:3, length.out = n)
  x <- matrix(stats::rnorm(n * p), n, p,
              dimnames = list(NULL, paste0("v", seq_len(p))))
  x <- x + g * 0.6
  list(x = x, y = factor(g))
}

test_that("plda no longer hard-rejects NA in x; imputes by default", {
  d <- make_xy_cls(); d$x[8, 2] <- NA
  expect_warning(fit <- plda(d$x, d$y, autotune = FALSE, lambda = 0.1),
                 "median-imputed")
  expect_false(is.null(fit$na.medians))
})

test_that("plda omit drops rows; NaN/Inf x and NA y still hard-stop", {
  d <- make_xy_cls(); d$x[8, 2] <- NA
  expect_warning(fit <- plda(d$x, d$y, autotune = FALSE, lambda = 0.1,
                             na.action = "omit"), "dropped 1")
  d2 <- make_xy_cls(); d2$x[8, 2] <- Inf
  expect_error(plda(d2$x, d2$y, autotune = FALSE, lambda = 0.1),
               "NaN or \\+/-Inf")
  d3 <- make_xy_cls(); d3$y[8] <- NA
  expect_error(plda(d3$x, d3$y, autotune = FALSE, lambda = 0.1),
               "missing class labels")
})

test_that("plda predict preserves newdata length (impute fit)", {
  d <- make_xy_cls(); d$x[8, 2] <- NA
  fit <- suppressWarnings(plda(d$x, d$y, autotune = FALSE, lambda = 0.1))
  nd <- d$x[1:6, , drop = FALSE]; nd[1, 1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 6L)
})

test_that("plda factor-df fit with training NA: predict medians align (not misindexed)", {
  set.seed(7)
  n <- 120
  g <- rep(1:3, length.out = n)
  df <- data.frame(
    f = factor(sample(c("a", "b"), n, replace = TRUE)),  # factor BEFORE numeric
    z = rnorm(n) + g * 0.5,
    y = factor(g)
  )
  df$z[5] <- NA   # TRAINING NA in the numeric column -> medians get stored
  fit <- suppressWarnings(
    plda(df[, c("f", "z")], df$y, autotune = FALSE, lambda = 0.1))
  expect_false(is.null(fit$na.medians))             # medians stored (training had NA)
  # predict newdata with NA in the numeric column z
  nd <- df[1:6, c("f", "z")]
  nd$z[1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 6L)
  expect_false(is.na(pr[1]))   # imputed via the correctly-aligned median, not NA/garbage
})

test_that("plda factor-df fit WITHOUT training NA matches other learners (predict NA-outs newdata NA)", {
  set.seed(8)
  n <- 120
  g <- rep(1:3, length.out = n)
  df <- data.frame(
    f = factor(sample(c("a", "b"), n, replace = TRUE)),
    z = rnorm(n) + g * 0.5,
    y = factor(g)
  )
  fit <- plda(df[, c("f", "z")], df$y, autotune = FALSE, lambda = 0.1)
  expect_null(fit$na.medians)                       # no training NA -> no medians
  nd <- df[1:6, c("f", "z")]; nd$z[1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 6L)
  expect_true(is.na(pr[1]))                         # NA-out, consistent with ols/logreg
})

# ---------------------------------------------------------------------------
# ols / logreg / bgam factor-df + training-NA expansion (na.pass fix)
# ---------------------------------------------------------------------------

make_fdf <- function(n = 90, seed = 11) {
  set.seed(seed)
  g <- rep(1:3, length.out = n)
  data.frame(
    f = factor(sample(c("a", "b"), n, replace = TRUE)),  # factor before numeric
    z = rnorm(n) + g * 0.4,
    gnum = g
  )
}

test_that("ols factor-df with training NA: impute fits, predict length preserved", {
  df <- make_fdf(); df$z[5] <- NA
  fit <- suppressWarnings(ols(df[, c("f", "z")], df$gnum, na.action = "impute"))
  expect_false(is.null(fit$na.medians))
  nd <- df[1:6, c("f", "z")]; nd$z[1] <- NA
  pr <- suppressWarnings(predict(fit, nd))
  expect_length(pr, 6L)
  expect_false(is.na(pr[1]))
})

test_that("ols factor-df omit drops the NA row (y subset, no length error)", {
  df <- make_fdf(); df$z[5] <- NA
  fit <- suppressWarnings(ols(df[, c("f", "z")], df$gnum, na.action = "omit"))
  expect_equal(fit$n, 89L)
})

test_that("logreg factor-df with training NA: impute fits", {
  df <- make_fdf(); df$z[5] <- NA
  yb <- as.integer(df$gnum > 1)
  fit <- suppressWarnings(logreg(df[, c("f", "z")], yb, na.action = "impute"))
  expect_false(is.null(fit$na.medians))
})

test_that("bgam factor-df with training NA: impute fits", {
  df <- make_fdf(); df$z[5] <- NA
  fit <- suppressWarnings(bgam(df[, c("f", "z")], df$gnum, autotune = FALSE,
                               mstop = 30L, na.action = "impute"))
  expect_false(is.null(fit$na.medians))
})

test_that("plda formula newdata with NA preserves length (na.pass in terms branch)", {
  set.seed(31)
  n <- 120
  g <- rep(1:3, length.out = n)
  df <- data.frame(
    f = factor(sample(c("a", "b"), n, replace = TRUE)),
    z = rnorm(n) + g * 0.5,
    y = factor(g)
  )
  fit <- plda(y ~ f + z, data = df, autotune = FALSE, lambda = 0.1)
  nd <- df[1:6, c("f", "z")]; nd$z[1] <- NA
  pr <- suppressWarnings(predict(fit, nd, type = "class"))
  expect_length(pr, 6L)
})

test_that("ols formula fit imputes newdata predictor NA with correct median (not intercept)", {
  set.seed(21)
  n <- 80
  a <- rnorm(n, mean = 10, sd = 2)
  b <- rnorm(n)
  y <- 1 + 0.5 * a - b + rnorm(n)
  a[5] <- NA                      # training NA in predictor a
  df <- data.frame(y = y, a = a, b = b)
  fit <- suppressWarnings(ols(y ~ a + b, data = df, na.action = "impute"))
  med_a <- stats::median(df$a, na.rm = TRUE)
  # newdata: row 1 has NA in a -> must be imputed with med_a, NOT 1.0 (intercept)
  nd <- data.frame(a = c(NA, 12), b = c(0.3, -0.4))
  pr <- suppressWarnings(predict(fit, nd))
  # reference: predict with a manually set to med_a
  nd_ref <- data.frame(a = c(med_a, 12), b = c(0.3, -0.4))
  pr_ref <- predict(fit, nd_ref)
  expect_equal(pr[1], pr_ref[1], tolerance = 1e-8)
})

test_that("logreg formula fit imputes newdata predictor NA with correct median", {
  set.seed(22)
  n <- 100
  a <- rnorm(n, mean = 10, sd = 2)
  b <- rnorm(n)
  yb <- rbinom(n, 1, stats::plogis(0.4 * (a - 10) - b))
  a[5] <- NA
  df <- data.frame(y = yb, a = a, b = b)
  fit <- suppressWarnings(logreg(y ~ a + b, data = df, na.action = "impute"))
  med_a <- stats::median(df$a, na.rm = TRUE)
  nd <- data.frame(a = c(NA, 12), b = c(0.3, -0.4))
  pr <- suppressWarnings(predict(fit, nd, type = "response"))
  nd_ref <- data.frame(a = c(med_a, 12), b = c(0.3, -0.4))
  pr_ref <- predict(fit, nd_ref, type = "response")
  expect_equal(pr[1], pr_ref[1], tolerance = 1e-8)
})

test_that("meep exposes na.action as a real formal (not swallowed by ...)", {
  expect_true("na.action" %in% names(formals(meep)))
})

test_that("meep na.action actually reaches learners: impute vs omit OOF differs", {
  # Genuine guard (not a smoke test): one X row carries an NA. meep cross-fits,
  # so the NA row sits in some fold's *training* set. Under na.action="omit"
  # that fold drops the row (smaller n -> different coefficients -> different
  # OOF predictions for every row scored by that fold's model); under "impute"
  # the row is kept (median-filled). If meep stopped forwarding na.action both
  # branches would fall back to the default "impute" and the two OOF outcome
  # matrices would be byte-identical -- making this assertion fail. Verified
  # empirically: removing the passthrough makes the matrices identical.
  d <- make_xy(n = 60, p = 3)
  d$x[10, 2] <- NA
  set.seed(99)
  trt <- stats::rbinom(60, 1, 0.5)
  common <- list(treatment = trt, folds = 3L,
                 learners = c("ols", "logreg"),
                 tune = "none", calibrate = "none", seed = 1)
  fit_imp <- suppressWarnings(
    do.call(meep, c(list(d$x, d$y), common, list(na.action = "impute"))))
  fit_omit <- suppressWarnings(
    do.call(meep, c(list(d$x, d$y), common, list(na.action = "omit"))))

  oi <- fit_imp$oof_matrix$outcome[, "ols"]
  oo <- fit_omit$oof_matrix$outcome[, "ols"]
  shared <- is.finite(oi) & is.finite(oo)
  # OOF outcome predictions must materially differ between strategies.
  expect_gt(max(abs(oi[shared] - oo[shared])), 1e-6)
  expect_false(isTRUE(all.equal(fit_imp$oof_matrix$outcome,
                                fit_omit$oof_matrix$outcome)))
})

test_that("meep user *_args na.action overrides the meep-level value (no dup error)", {
  d <- make_xy(n = 120, p = 3)
  d$x[10, 2] <- NA
  trt <- stats::rbinom(120, 1, 0.5)
  # meep-level na.action = "impute" but ols_args overrides to "omit": must not
  # raise the do.call duplicate-named-arg error; ols learner stays alive.
  fit <- suppressWarnings(
    meep(d$x, d$y, treatment = trt, folds = 3L,
         learners = c("ols", "logreg"),
         tune = "none", calibrate = "none",
         na.action = "impute",
         ols_args = list(na.action = "omit"), seed = 1))
  expect_true("ols" %in% colnames(fit$oof_matrix$outcome))
  expect_true(any(is.finite(fit$oof_matrix$outcome[, "ols"])))
})
