# S6: error surfacing
d <- mn_data(200, 5, 6)
bad <- list(fit = function(X, y, family, weights, hp) stop("boom-xyz-17"),
            predict = function(model, newX, family) 0)

test_that("S6.1/S6.6 all learners fail: original message and legacy prefix", {
  e <- tryCatch(roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(bad = bad), folds = d$f,
                                 seed = 1, tune = "none", calibrate = "none"), error = function(e) conditionMessage(e))
  expect_type(e, "character")
  expect_match(e, "every learner failed on fold", fixed = TRUE)
  expect_match(e, "boom-xyz-17", fixed = TRUE)
  expect_match(e, "^meep: every learner failed on fold")
})

test_that("S6.2 partial failure keeps the message", {
  fit <- roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(good = mn_ols_adapter(), bad = bad),
                          folds = d$f, seed = 1, tune = "none", calibrate = "none", nuisances = c("outcome", "mu0"))
  ff <- fit$fold_failures
  expect_length(ff, 2 * 5)
  expect_true(all(vapply(ff, function(z) identical(z$learner, "bad"), TRUE)))
  expect_true(all(vapply(ff, function(z) grepl("boom-xyz-17", z$reason, fixed = TRUE), TRUE)))
  for (nm in names(fit$ensemble_weights)) expect_equal(unname(fit$ensemble_weights[[nm]]["bad"]), 0)
  expect_true(any(grepl("boom-xyz-17", capture.output(print(summary(fit))), fixed = TRUE)))
})

test_that("S6.3 predict-stage error", {
  badp <- list(fit = mn_ols_adapter()$fit, predict = function(model, newX, family) stop("pred-boom"))
  fit <- roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(good = mn_ols_adapter(), bp = badp),
                          folds = d$f, seed = 1, tune = "none", calibrate = "none", nuisances = "outcome")
  reasons <- vapply(fit$fold_failures, function(z) z$reason, "")
  expect_true(length(reasons) > 0)
  expect_true(all(startsWith(reasons, "predict:")))
  expect_true(all(grepl("pred-boom", reasons, fixed = TRUE)))
  e <- tryCatch(roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(bp = badp), folds = d$f, seed = 1,
                                 tune = "none", calibrate = "none", nuisances = "outcome"),
                error = function(e) conditionMessage(e))
  expect_match(e, "pred-boom", fixed = TRUE)
})

test_that("S6.4 real learner message reaches the caller", {
  m <- tryCatch(roadrunner::frf(x = d$X, y = d$Y, num.trees = -5), error = function(e) conditionMessage(e))
  expect_type(m, "character")
  e <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = "frf", frf_args = list(num.trees = -5),
                        folds = d$f, seed = 1), error = function(e) conditionMessage(e))
  expect_type(e, "character")
  first <- strsplit(m, "(?<=[.!?])\\s", perl = TRUE)[[1]][1]
  expect_true(grepl(m, e, fixed = TRUE) || grepl(first, e, fixed = TRUE))
})

test_that("S6.7 predict warnings only for named / eager learners; lazy legacy stays silent", {
  fail_full <- list(fit = function(X, y, family, weights, hp) {
                      if (nrow(X) == 200L) stop("full-boom")
                      stats::lm.fit(cbind(1, as.matrix(X)), y)$coefficients },
                    predict = mn_ols_adapter()$predict)
  fit <- roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(good = mn_ols_adapter(), fb = fail_full),
                          folds = d$f, seed = 1, tune = "none", calibrate = "none", nuisances = "outcome")
  # legacy lazy path: no condition at all expected on predict (as on the released build)
  expect_no_warning(predict(fit, d$X[1:10, ], nuisance = "outcome"))
})

test_that("U1 misspelt learner names: error names the token and lists the valid names", {
  for (tok in c("fr", "bar", "boost", "zzz")) {
    m <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = tok, folds = d$f), error = function(e) conditionMessage(e))
    expect_type(m, "character")
    expect_match(m, tok, fixed = TRUE)
    for (nm in c("frf", "bart", "tabpfn")) expect_match(m, nm, fixed = TRUE)
  }
})

test_that("U1 inputs that worked before behave as before (legacy partial matching)", {
  a <- mn_meep(d$X, d$Y, d$D, learners = c("ar", "ols"), folds = d$f, seed = 1, nuisances = "outcome")
  set.seed(1); b <- mn_meep(d$X, d$Y, d$D, learners = c("ares", "ols"), folds = d$f, seed = 1, nuisances = "outcome")
  expect_identical(a$learners, b$learners)
  expect_identical(colnames(a$oof_matrix$outcome), c("ares", "ols"))
})

test_that("U2 verbose: no 'froze hyperparameters' line for never-tuned learners", {
  skip_if_not_installed("dbarts")
  for (lr in c("frf", "bart", "boosted_trees")) {
    out <- capture.output(
      mn_meep(d$X, d$Y, d$D, learners = lr, folds = d$f, seed = 1, nuisances = "outcome", tune = "once", verbose = TRUE),
      type = "message")
    out <- c(out, capture.output(
      mn_meep(d$X, d$Y, d$D, learners = lr, folds = d$f, seed = 1, nuisances = "outcome", tune = "once", verbose = TRUE)))
    expect_false(any(grepl("froze hyperparameters", out)), info = lr)
  }
  out <- capture.output(
    mn_meep(d$X, d$Yb, d$D, learners = "enet", folds = d$f, seed = 1, nuisances = "outcome", tune = "once", verbose = TRUE))
  expect_false(any(grepl("froze hyperparameters", out)))
})

test_that("U2 verbose: tuned legacy learners still report freezing", {
  skip_if_quick()
  msgs <- character()
  withCallingHandlers(
    suppressWarnings(mn_meep(d$X, d$Y, d$D, learners = "ares", folds = d$f, seed = 1, nuisances = "outcome",
                             tune = "once", verbose = TRUE)),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  o <- capture.output(suppressWarnings(mn_meep(d$X, d$Y, d$D, learners = "ares", folds = d$f, seed = 1,
                                               nuisances = "outcome", tune = "once", verbose = TRUE)))
  expect_true(any(grepl("froze hyperparameters for learner ares", c(msgs, o))))
})
