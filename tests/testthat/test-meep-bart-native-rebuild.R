# Additional tests (tester, rebuild on 0.0.0.9090): meep()'s bart learner, native missing values by default.
# Public interface only. Quick-mode safe (no skip_if_quick); small data, small bart settings.

rb_n3 <- 0L
rb_ba <- list(n.trees = 10, n.samples = 60, n.burn = 30)

rb_data <- function(n = 150) {
  set.seed(31)
  X <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), x3 = stats::rnorm(n),
                  f4 = factor(sample(letters[1:4], n, TRUE)),
                  ch = sample(c("p", "q", "r"), n, TRUE), stringsAsFactors = FALSE)
  X$o <- factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"), ordered = TRUE)
  D <- stats::rbinom(n, 1, .5)
  y <- X$x1 + .5 * X$x2^2 + D + c(0, 1, -1, 2)[as.integer(X$f4)] + stats::rnorm(n, 0, .5)
  Xna <- X
  set.seed(5)
  for (v in c("x1", "x2")) Xna[[v]][sample.int(n, 12)] <- NA
  Xna$f4[sample.int(n, 8)] <- NA; Xna$ch[sample.int(n, 8)] <- NA
  Xnum <- as.matrix(X[, c("x1", "x2", "x3")]); Xnum[sample.int(n, 10), 1] <- NA
  list(X = X, Xna = Xna, Xnum = Xnum, D = D, y = y, w = stats::runif(n, .5, 2), f = rep(1:5, length.out = n), n = n)
}

rb_run <- function(X, d, ..., bart_args = rb_ba, nuisances = "outcome") {
  msg <- character(); wrn <- character()
  fit <- withCallingHandlers(
    roadrunner::meep(X, d$y, d$D, folds = d$f, seed = 9, nthreads = 1, calibrate = "none", tune = "none",
                     bart_args = bart_args, nuisances = nuisances, learners = "bart", ...),
    message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(fit = fit, msg = msg, wrn = wrn)
}
rb_keep <- function(r) sub("\n$", "", grep("keeps median imputation", r$msg, value = TRUE))
rb_hand <- function(X, y, folds, arm = NULL) {
  out <- rep(NA_real_, length(y))
  for (k in sort(unique(folds))) {
    te <- which(folds == k); tr <- which(folds != k); if (!is.null(arm)) tr <- tr[arm[tr]]
    m <- roadrunner::bart(x = X[tr, , drop = FALSE], y = y[tr], seed = 9, nthreads = 1, n.trees = rb_ba$n.trees,
                          n.samples = rb_ba$n.samples, n.burn = rb_ba$n.burn, na.action = "na.learn")
    out[te] <- as.numeric(predict(m, X[te, , drop = FALSE], type = "response"))
  }
  out
}

test_that("R3 ordered factor next to a categorical NA stays native and equals the hand loop", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  r <- rb_run(d$Xna, d, nuisances = c("outcome", "mu0"))
  expect_length(r$msg, 0L)
  expect_false(any(grepl("median-imputed|Missing values in X", r$wrn)))
  expect_true(r$fit$learner_info$bart$na_native)
  expect_length(r$fit$fold_failures, 0L)
  expect_identical(as.numeric(r$fit$y_hat_oof), rb_hand(d$Xna, d$y, d$f))
  expect_identical(as.numeric(r$fit$mu0_hat_oof), rb_hand(d$Xna, d$y, d$f, arm = d$D == 0))
  nd <- d$Xna[1:8, ]; nd$x1[1:3] <- NA; nd$f4[4:5] <- NA; nd$o[6] <- NA
  for (ff in c("eager", "lazy")) {
    rr <- rb_run(d$Xna, d, final_fit = ff)
    p <- suppressWarnings(predict(rr$fit, newdata = nd, nuisance = "outcome"))
    expect_true(all(is.finite(p)) && length(p) == 8L, info = ff)
  }
})

test_that("R5a numcut >= 255 with NAs keeps imputation: exactly one message, same numbers as the legacy call", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  for (nm in c("Xnum", "Xna")) {
    r <- rb_run(d[[nm]], d, bart_args = c(rb_ba, list(numcut = 255)))
    k <- rb_keep(r)
    expect_length(r$msg, 1L); expect_length(k, 1L)
    expect_match(k, "^meep: bart keeps median imputation for this call \\(numcut above 254, which na.learn does not take\\); see fit\\$learner_info\\$bart$")
    expect_false(r$fit$learner_info$bart$na_native)
    leg <- rb_run(d[[nm]], d, bart_args = c(rb_ba, list(numcut = 255, na.action = "impute")))
    expect_length(rb_keep(leg), 0L)
    expect_identical(r$fit$y_hat_oof, leg$fit$y_hat_oof)
  }
  # no NA: no message, numbers equal the same call
  r0 <- rb_run(d$X, d, bart_args = c(rb_ba, list(numcut = 255)))
  expect_length(r0$msg, 0L)
})

test_that("R5b non-one-hot encoding with a categorical NA keeps imputation with one message", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  pat <- "^meep: bart keeps median imputation for this call \\(an encoding other than one-hot with a categorical NA\\); see fit\\$learner_info\\$bart$"
  cases <- list(means = list(encoding = "means"), integer = list(encoding = "integer"),
                spec = list(encoding = "onehot", encoding_spec = list(f4 = "means")))
  for (nm in names(cases)) {
    r <- do.call(rb_run, c(list(d$Xna, d), cases[[nm]]))
    expect_equal(length(r$msg), 1L, info = nm); expect_match(rb_keep(r), pat, info = nm)
    expect_false(r$fit$learner_info$bart$na_native, info = nm)
    r0 <- do.call(rb_run, c(list(d$X, d), cases[[nm]]))      # no NA anywhere: no message
    expect_equal(length(r0$msg), 0L, info = nm)
  }
  # only numeric NA: stays native, no message
  rn <- rb_run(d$Xnum, d, encoding = "means")
  expect_length(rn$msg, 0L); expect_true(rn$fit$learner_info$bart$na_native)
})

test_that("R6 explicit na.action = 'omit' / bart_args na.action = 'impute' use the old path silently", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  r1 <- rb_run(d$Xna, d, bart_args = c(rb_ba, list(na.action = "impute")))
  expect_length(r1$msg, 0L); expect_false(r1$fit$learner_info$bart$na_native)
  expect_true(any(grepl("median-imputed", r1$wrn)))
  r2 <- rb_run(d$Xna, d, na.action = "omit")
  expect_length(r2$msg, 0L); expect_false(r2$fit$learner_info$bart$na_native)
  r3 <- withCallingHandlers(
    roadrunner::meep(d$Xnum, d$y, d$D, folds = d$f, seed = 9, nthreads = 1, calibrate = "none", tune = "none",
                     learners = c("ols", "bart"), bart_args = rb_ba, nuisances = "outcome", na.action = "omit"),
    message = function(m) invokeRestart("muffleMessage"), warning = function(w) invokeRestart("muffleWarning"))
  expect_false(r3$learner_info$bart$na_native)
})

test_that("R7 a user all-onehot encoding_spec with a categorical NA does not error and stays native", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  spec <- list(f4 = "onehot", ch = "onehot", o = "onehot")
  r <- expect_no_error(rb_run(d$Xna, d, bart_args = c(rb_ba, list(encoding_spec = spec))))
  expect_length(r$msg, 0L); expect_true(r$fit$learner_info$bart$na_native)
  expect_true(all(is.finite(r$fit$y_hat_oof)))
  expect_no_error(rb_run(d$Xna, d, bart_args = c(rb_ba, list(encoding = "onehot"))))
})

test_that("R8 at most one message per meep() call across nuisances, arms and folds", {
  skip_if_not_installed("dbarts")
  d <- rb_data()
  r <- rb_run(d$Xnum, d, nuisances = c("outcome", "mu0", "mu1"), bart_args = c(rb_ba, list(numcut = 255)))
  expect_length(r$msg, 1L)
  r2 <- rb_run(d$Xna, d, nuisances = c("outcome", "mu0", "mu1"), encoding = "means")
  expect_length(r2$msg, 1L)
  r3 <- withCallingHandlers(
    roadrunner::meep(d$Xnum, d$y, d$D, folds = d$f, seed = 9, nthreads = 1, calibrate = "none", tune = "none",
                     learners = c("bart", "ols"), ensemble = "stack", bart_args = c(rb_ba, list(numcut = 255)),
                     nuisances = c("outcome", "mu0", "mu1"), na.action = "impute"),
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) { if (grepl("keeps median imputation", conditionMessage(m))) rb_n3 <<- rb_n3 + 1L; invokeRestart("muffleMessage") })
  expect_identical(rb_n3, 1L)
})

