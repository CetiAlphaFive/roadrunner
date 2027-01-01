# Bug-sweep regression tests (REQ-20261220-bug-sweep).
#   A  meep(folds = <vector>, seed = s) is reproducible for ares/krls
#   B  unknown learner names are an error, never a silent drop
#   C  ols()/logreg() with an empty factor level (direct and inside meep)
#   D  extra.learners = "BART" (dbarts) with missing predictors fails cleanly
# Quick by default; heavier cells need ARES_FULL_TESTS=1 (see helper-slow.R).

.bs_data <- function(n = 120, seed = 42) {
  set.seed(seed)
  X <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, c("x1", "x2", "x3")))
  D <- stats::rbinom(n, 1, stats::plogis(0.5 * X[, 1]))
  Y <- X[, 1] + 0.5 * X[, 2]^2 + D + stats::rnorm(n)
  list(X = X, D = D, Y = Y, n = n)
}
.bs_oof <- function(f) f[c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "ensemble_weights")]
# MKL (threaded BLAS) is not bit-reproducible run to run (~1e-15 here), so
# "same result" means equal to 1e-8.  The unfixed bug moves the out-of-fold
# vectors by O(0.1-1), i.e. eight orders of magnitude more.
.bs_same <- function(a, b) testthat::expect_equal(a, b, tolerance = 1e-8)


# Collect the warnings of an expression (so a test can assert on them exactly
# instead of letting them leak into the reporter).
.bs_warns <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(value = v, warnings = w)
}

# ---- A ---------------------------------------------------------------------
test_that("A: fold vector + seed is reproducible with ares/krls (once), whatever the RNG state", {
  d <- .bs_data(); fv <- rep_len(1:3, d$n)[order((seq_len(d$n) * 7919) %% 1013)]
  run <- function(pre) { set.seed(pre); stats::runif(pre)
    suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = fv, learners = c("ares", "krls"),
                          tune = "once", seed = 7, calibrate = "none")) }
  f1 <- run(1); f2 <- run(999)
  .bs_same(.bs_oof(f1), .bs_oof(f2))
  .bs_same(predict(f1, d$X[1:8, ], nuisance = "outcome"),
           predict(f2, d$X[1:8, ], nuisance = "outcome"))
})

test_that("A: fold vector + seed is reproducible with ares/krls (per_fold) [full]", {
  skip_if_quick()
  d <- .bs_data(); fv <- rep_len(1:3, d$n)[order((seq_len(d$n) * 7919) %% 1013)]
  run <- function(pre) { set.seed(pre); stats::runif(pre)
    suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = fv, tune = "per_fold",
                          learners = c("ares", "krls"), seed = 7, calibrate = "none")) }
  .bs_same(.bs_oof(run(1)), .bs_oof(run(999)))
  # default learner set too
  run2 <- function(pre) { set.seed(pre); stats::runif(pre)
    suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = fv, seed = 8, calibrate = "none")) }
  .bs_same(.bs_oof(run2(3)), .bs_oof(run2(4)))
})

test_that("A: scalar folds with a seed are unaffected by the RNG state", {
  d <- .bs_data()
  run <- function(pre) { set.seed(pre); stats::runif(pre)
    suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = c("ares", "krls"),
                          seed = 5, calibrate = "none")) }
  .bs_same(.bs_oof(run(1)), .bs_oof(run(77)))
})

# ---- B ---------------------------------------------------------------------
test_that("B: an unknown learner name is an error naming it and listing valid names", {
  d <- .bs_data()
  e <- tryCatch(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = c("ols", "bart", "kruls"),
                     seed = 1, tune = "none"), error = function(e) conditionMessage(e))
  expect_type(e, "character")
  expect_match(e, "unknown learner", fixed = TRUE)
  expect_match(e, "kruls", fixed = TRUE)
  expect_match(e, "valid names", fixed = TRUE)
  expect_match(e, "\"krls\"", fixed = TRUE)
  e2 <- tryCatch(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = c("ols", "zzz", "qqq"),
                      seed = 1, tune = "none"), error = function(e) conditionMessage(e))
  expect_match(e2, "zzz", fixed = TRUE); expect_match(e2, "qqq", fixed = TRUE)
})

test_that("B: unique partial matches of learner names still work", {
  d <- .bs_data()
  full <- suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = "ares",
                                seed = 1, calibrate = "none"))
  part <- suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = "ar",
                                seed = 1, calibrate = "none"))
  .bs_same(.bs_oof(full), .bs_oof(part))
})

# ---- C ---------------------------------------------------------------------
.bs_factor_data <- function() {
  set.seed(5); n <- 150
  f <- factor(sample(c("a", "b", "c"), n, TRUE), levels = c("a", "b", "c", "d"))  # "d" has no rows
  x1 <- stats::rnorm(n)
  list(df = data.frame(x1 = x1, f = f),
       y = 1 + x1 + as.integer(f) * 0.5 + stats::rnorm(n),
       yb = stats::rbinom(n, 1, stats::plogis(0.5 * x1 + (f == "b"))),
       new = data.frame(x1 = c(0.3, -0.2, 1), f = factor(c("a", "b", "c"), levels = c("a", "b", "c", "d"))))
}

test_that("C: ols() with a declared empty level fits and agrees with lm", {
  z <- .bs_factor_data()
  fit <- ols(z$df, z$y)
  p <- as.numeric(predict(fit, z$new))
  expect_true(all(is.finite(p)))
  dd <- z$df; dd$f <- droplevels(dd$f); dd$y <- z$y
  nd <- z$new; nd$f <- factor(as.character(nd$f), levels = levels(dd$f))
  expect_equal(p, as.numeric(predict(stats::lm(y ~ ., dd), nd)), tolerance = 1e-8)
  # a row carrying the empty level predicts finitely
  r <- .bs_warns(as.numeric(predict(fit, data.frame(x1 = 0.5, f = factor("d", levels = levels(z$df$f))))))
  expect_true(is.finite(r$value))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "1 row(s) have a level of 'f' (\"d\") with no training rows", fixed = TRUE)
  # ... and equals the prediction at the reference level
  pref <- as.numeric(predict(fit, data.frame(x1 = 0.5, f = factor("a", levels = levels(z$df$f)))))
  expect_equal(r$value, pref, tolerance = 1e-12)
})

test_that("C: logreg() with a declared empty level fits and agrees with glm", {
  z <- .bs_factor_data()
  fit <- logreg(z$df, z$yb)
  p <- as.numeric(predict(fit, z$new, type = "response"))
  expect_true(all(is.finite(p)))
  dd <- z$df; dd$f <- droplevels(dd$f); dd$y <- z$yb
  nd <- z$new; nd$f <- factor(as.character(nd$f), levels = levels(dd$f))
  expect_equal(p, as.numeric(predict(stats::glm(y ~ ., stats::binomial(), dd), nd, type = "response")),
               tolerance = 1e-6)
})

test_that("C: ols()/logreg() with the first level absent from the data fit and agree with lm/glm", {
  z <- .bs_factor_data(); s <- z$df$f != "a"
  p1 <- as.numeric(predict(ols(z$df[s, ], z$y[s]), z$new[2:3, ]))
  dd <- z$df[s, ]; dd$f <- droplevels(dd$f); dd$y <- z$y[s]
  nd <- z$new[2:3, ]; nd$f <- factor(as.character(nd$f), levels = levels(dd$f))
  expect_equal(p1, as.numeric(predict(stats::lm(y ~ ., dd), nd)), tolerance = 1e-8)
  p2 <- as.numeric(predict(logreg(z$df[s, ], z$yb[s]), z$new[2:3, ], type = "response"))
  dd$y <- z$yb[s]
  expect_equal(p2, as.numeric(predict(stats::glm(y ~ ., stats::binomial(), dd), nd, type = "response")),
               tolerance = 1e-6)
})

test_that("C: complete-level fits are unchanged (columns and predictions)", {
  set.seed(8); n <- 100
  df <- data.frame(x1 = stats::rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  y <- df$x1 + as.integer(df$f) + stats::rnorm(n)
  fit <- ols(df, y)
  expect_equal(as.numeric(predict(fit, df)), as.numeric(stats::fitted(stats::lm(y ~ x1 + f, cbind(df, y = y)))),
               tolerance = 1e-8)
  expect_equal(length(stats::coef(fit)), 4L)
})

test_that("C: meep() with ols/logreg survives a declared empty factor level", {
  set.seed(9); n <- 200
  X <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                  f = factor(sample(c("a", "b", "c"), n, TRUE), levels = c("a", "b", "c", "d")))
  D <- stats::rbinom(n, 1, 0.5); y <- X$x1 + stats::rnorm(n) + 0.5 * D
  r <- .bs_warns(meep(X, y, treatment = D, folds = 4L, learners = c("ols", "logreg"),
                      tune = "none", seed = 3, calibrate = "none"))
  fit <- r$value
  expect_lte(length(r$warnings), 1L)   # a declared level that is never used triggers no warning
  expect_true(all(is.finite(fit$y_hat_oof)))
  expect_true(all(is.finite(fit$mu0_hat_oof))); expect_true(all(is.finite(fit$mu1_hat_oof)))
  expect_true(all(is.finite(predict(fit, X[1:10, ], nuisance = "outcome"))))
})

test_that("C: meep() with a level only in the treated arm / first level missing in control [full]", {
  skip_if_quick()
  set.seed(9); n <- 300
  xx <- matrix(stats::rnorm(n * 2), n, 2, dimnames = list(NULL, c("x1", "x2")))
  D <- stats::rbinom(n, 1, 0.5)
  for (kind in c("treated_only", "first_missing_control")) {
    f <- factor(sample(c("a", "b", "c"), n, TRUE))
    if (kind == "treated_only") f[D == 0 & f == "c"] <- "b" else f[D == 0 & f == "a"] <- "b"
    X <- data.frame(xx, f = factor(as.character(f), levels = c("a", "b", "c")))
    y <- xx[, 1] + stats::rnorm(n) + 0.5 * D
    r <- .bs_warns(meep(X, y, treatment = D, folds = 5L, learners = c("ols", "logreg"),
                        tune = "none", seed = 3, calibrate = "none"))
    fit <- r$value
    # "treated_only": every row of level c is treated, so the propensity has no
    # maximum-likelihood estimate and logreg() says so in each fold.
    sep <- grepl("^logreg: quasi-complete separation", r$warnings)
    expect_lte(sum(!sep), 1L, label = kind)
    expect_lte(sum(sep), 5L, label = kind)
    expect_true(all(is.finite(fit$mu0_hat_oof)), info = kind)
    expect_true(all(is.finite(fit$y_hat_oof)), info = kind)
  }
})

# ---- D ---------------------------------------------------------------------
.bs_has_dbarts_guard <- function() {
  ns <- asNamespace("roadrunner")
  any(vapply(ls(ns, all.names = TRUE), function(n) {
    f <- get(n, ns); is.function(f) && any(grepl("cannot use missing predictor", deparse(f), fixed = TRUE))
  }, logical(1)))
}

test_that("D: extra.learners = 'BART' with complete data fits", {
  skip_if_not_installed("dbarts")
  d <- .bs_data(100)
  fit <- suppressWarnings(meep(d$X, d$Y, treatment = d$D, folds = 3L, learners = c("ols", "logreg"),
                               extra.learners = "BART", tune = "none", seed = 1, calibrate = "none"))
  expect_true(all(is.finite(fit$y_hat_oof)))
})

test_that("D: extra.learners = 'BART' with missing predictors is a recorded failure, not a crash", {
  skip_if_not_installed("dbarts")
  skip_if_not(.bs_has_dbarts_guard(), "this build lacks the dbarts missing-data guard (input crashes R)")
  d <- .bs_data(100)
  Xn <- d$X; Xn[1:6, 2] <- NA
  Xf <- data.frame(Xn, g = factor(sample(letters[1:3], d$n, TRUE))); Xf$g[1:5] <- NA
  for (X in list(Xn, Xf)) {
    fit <- suppressWarnings(meep(X, d$Y, treatment = d$D, folds = 3L, learners = c("ols", "logreg"),
                                 extra.learners = "BART", tune = "none", seed = 1, calibrate = "none"))
    msgs <- unlist(lapply(fit$fold_failures, `[[`, "reason"))
    expect_true(any(grepl("cannot use missing predictor values", msgs, fixed = TRUE)))
    expect_true(all(is.finite(fit$y_hat_oof)))   # the non-BART learners carry the fit
  }
})

# ---- C, formula interface --------------------------------------------------
.bs_fdata <- function() {
  set.seed(5); n <- 160
  f <- factor(sample(c("a", "b", "c"), n, TRUE), levels = c("a", "b", "c", "d"))
  df <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), f = f)
  df$y <- 1 + df$x1 - 0.5 * df$x2 + as.integer(f) * 0.5 + stats::rnorm(n)
  df$yb <- stats::rbinom(n, 1, stats::plogis(0.5 * df$x1 + (f == "b")))
  df
}
.bs_fcheck <- function(form, kind, data, keep = rep(TRUE, nrow(data))) {
  fm <- stats::as.formula(form)
  nd <- data.frame(x1 = c(0.3, -0.2, 1, 0.5), x2 = c(0, 0.1, -1, 0.2),
                   f = factor(c("a", "b", "c", "d"), levels = levels(data$f)))
  fit <- if (kind == "ols") ols(fm, data = data[keep, ]) else logreg(fm, data = data[keep, ])
  d2 <- data[keep, ]; d2$f <- droplevels(d2$f)
  ref <- if (kind == "ols") stats::lm(fm, d2) else suppressWarnings(stats::glm(fm, stats::binomial(), d2))
  tol <- if (kind == "ols") 1e-8 else 1e-6
  expect_equal(as.numeric(stats::fitted(fit)), as.numeric(stats::fitted(ref)), tolerance = tol)
  nd2 <- nd; nd2$f <- factor(as.character(nd$f), levels = levels(d2$f))
  pr <- as.numeric(stats::predict(ref, nd2, type = "response")); ok <- !is.na(pr)
  pw <- .bs_warns(as.numeric(predict(fit, nd, type = "response")))
  pn <- pw$value
  expect_length(pn, 4L)
  # rows at a level with no training rows (always "d", plus any level dropped by
  # subsetting) give exactly ONE warning naming the column; none otherwise
  absent <- setdiff(levels(data$f), as.character(unique(d2$f)))
  expect_length(pw$warnings, if (any(as.character(nd$f) %in% absent)) 1L else 0L)
  if (length(pw$warnings)) expect_match(pw$warnings, "with no training rows; predicted at the reference level", fixed = TRUE)
  expect_equal(pn[ok], pr[ok], tolerance = tol)
  invisible(pn)
}
test_that("C(formula): declared empty level, first level empty, interactions, subset", {
  df <- .bs_fdata()
  for (kind in c("ols", "logreg")) {
    y <- if (kind == "ols") "y" else "yb"
    .bs_fcheck(paste(y, "~ x1 + x2 + f"), kind, df)
    .bs_fcheck(paste(y, "~ x1 + x2 + f"), kind, df, keep = df$f != "a")
    .bs_fcheck(paste(y, "~ x1 + f:x1"), kind, df)
    .bs_fcheck(paste(y, "~ x1 * f"), kind, df)
    .bs_fcheck(paste(y, "~ x1 + x2 + f"), kind, df, keep = df$f != "c")
  }
})
test_that("C(formula): subset= argument with an absent level fits", {
  df <- .bs_fdata()
  fit <- ols(y ~ x1 + f, data = df, subset = df$f != "c")
  expect_true(all(is.finite(stats::fitted(fit))))
  pw <- .bs_warns(predict(fit, df[1:5, ]))
  expect_true(all(is.finite(pw$value)))
  expect_lte(length(pw$warnings), 1L)
})
test_that("C(formula): a design rank-deficient for another reason still errors", {
  df <- .bs_fdata(); df$x3 <- 2 * df$x1
  expect_error(ols(y ~ x1 + x3 + f, data = df), "rank-deficient")
  expect_error(logreg(yb ~ x1 + x3, data = df), "rank-deficient")
})

# ---- C, warnings for rows at a level with no training rows -----------------
test_that("C(warn): direct predict() gives exactly one warning, value = reference level", {
  df <- .bs_fdata(); lv <- levels(df$f)
  fits <- list(ols_xy = ols(df[c("x1", "f")], df$y), logreg_xy = logreg(df[c("x1", "f")], df$yb),
               ols_formula = ols(y ~ x1 + f, data = df), logreg_formula = logreg(yb ~ x1 + f, data = df))
  nd_ok <- data.frame(x1 = c(0.3, -0.2, 1), f = factor(c("a", "b", "c"), levels = lv))
  nd3 <- data.frame(x1 = c(0.1, 0.2, 0.3, -0.5), f = factor(c("d", "d", "d", "a"), levels = lv))
  ndref <- nd3; ndref$f <- factor("a", levels = lv)
  for (nm in names(fits)) {
    m <- fits[[nm]]
    expect_length(.bs_warns(predict(m, nd_ok, type = "response"))$warnings, 0L)
    r <- .bs_warns(predict(m, nd3, type = "response"))
    expect_length(r$warnings, 1L)
    expect_match(r$warnings, "3 row(s) have a level of 'f' (\"d\") with no training rows; predicted at the reference level", fixed = TRUE)
    expect_identical(as.numeric(r$value), as.numeric(suppressWarnings(predict(m, nd3, type = "response"))))
    expect_equal(as.numeric(r$value), as.numeric(suppressWarnings(predict(m, ndref, type = "response"))), tolerance = 1e-12)
    # a level never declared at all still errors
    bad <- nd_ok; bad$f <- factor(c("a", "zz", "c"))
    expect_error(suppressWarnings(predict(m, bad, type = "response")))
  }
})

.bs_empty_fold_data <- function() {
  set.seed(9); n <- 240
  X <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), f = factor(sample(c("a", "b", "c"), n, TRUE)))
  D <- stats::rbinom(n, 1, 0.5); folds <- rep_len(1:4, n)
  X$f[which(folds == 1)[1:6]] <- NA
  X$f <- factor(ifelse(is.na(X$f), "d", as.character(X$f)), levels = c("a", "b", "c", "d"))
  list(X = X, D = D, folds = folds, y = X$x1 + stats::rnorm(n) + 0.5 * D)
}
test_that("C(warn): meep() gives ONE summary warning for a level absent from a training fold/arm", {
  z <- .bs_empty_fold_data()
  r <- .bs_warns(meep(z$X, z$y, treatment = z$D, folds = z$folds, learners = c("ols", "logreg"),
                      tune = "none", seed = 2, calibrate = "none"))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "out-of-fold prediction(s) at the reference level (nuisance(s)", fixed = TRUE)
  expect_match(r$warnings, "no rows in the training fold or arm", fixed = TRUE)
  expect_length(r$value$fold_failures, 0L)
  expect_true(all(is.finite(r$value$y_hat_oof)))
  expect_true(all(is.finite(r$value$mu0_hat_oof))); expect_true(all(is.finite(r$value$mu1_hat_oof)))
  # no such level -> no such warning
  z$X$f <- factor(ifelse(z$X$f == "d", "a", as.character(z$X$f)), levels = c("a", "b", "c"))
  r0 <- .bs_warns(meep(z$X, z$y, treatment = z$D, folds = z$folds, learners = c("ols", "logreg"),
                       tune = "none", seed = 2, calibrate = "none"))
  expect_length(r0$warnings, 0L)
})
test_that("C(warn): predict.meep() gives at most one warning", {
  z <- .bs_empty_fold_data(); X <- z$X
  Xt <- X; Xt$f[Xt$f == "d"] <- "a"; Xt$f <- factor(as.character(Xt$f), levels = levels(X$f))
  fit <- suppressWarnings(meep(Xt, z$y, treatment = z$D, folds = z$folds, learners = c("ols", "logreg"),
                               tune = "none", seed = 2, calibrate = "none"))
  r <- .bs_warns(predict(fit, X[X$f == "d", ][1:4, ], nuisance = "outcome"))
  expect_length(r$warnings, 1L)
  expect_match(r$warnings, "new-data prediction(s) at the reference level", fixed = TRUE)
  expect_true(all(is.finite(r$value)))
})
