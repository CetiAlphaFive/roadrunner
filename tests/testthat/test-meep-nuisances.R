# S1: choosing nuisances
d <- mn_data(300, 5, 1)
arms <- function(...) mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("mu0", "mu1"),
                              folds = d$f, seed = 11, ...)

test_that("S1.1 arms only", {
  fit <- arms()
  expect_identical(names(fit$oof_matrix), c("mu0", "mu1"))
  expect_identical(fit$nuisances, c("mu0", "mu1"))
  expect_null(fit$y_hat_oof); expect_null(fit$d_hat_oof)
  expect_null(fit$y_resid); expect_null(fit$d_resid)
  expect_length(fit$mu0_hat_oof, d$n); expect_length(fit$mu1_hat_oof, d$n)
  expect_false(anyNA(fit$mu0_hat_oof)); expect_false(anyNA(fit$mu1_hat_oof))
  expect_identical(names(fit$ensemble_weights), c("mu0", "mu1"))
  expect_identical(unique(as.character(fit$learner_cv_perf$nuisance)), c("mu0", "mu1"))
  expect_identical(fit$folds, d$f)
})

test_that("S1.2 subset consistency and order irrelevance", {
  a <- arms()
  b <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = "mu1", folds = d$f, seed = 11)
  expect_identical(b$mu1_hat_oof, a$mu1_hat_oof)
  cc <- arms(); cc2 <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("mu1", "mu0"),
                               folds = d$f, seed = 11)
  expect_identical(cc2$mu0_hat_oof, cc$mu0_hat_oof)
  expect_identical(cc2$mu1_hat_oof, cc$mu1_hat_oof)
  expect_identical(cc2$nuisances, cc$nuisances)
  expect_identical(cc2$oof_matrix, cc$oof_matrix)
  expect_identical(cc2$ensemble_weights, cc$ensemble_weights)
})

test_that("S1.3 default equals explicit full set; arms unchanged by adding nuisances", {
  skip_if_quick()
  def <- mn_meep(d$X, d$Y, d$D, learners = "frf", folds = d$f, seed = 11)
  full <- mn_meep(d$X, d$Y, d$D, learners = "frf", folds = d$f, seed = 11,
                  nuisances = c("outcome", "treatment", "mu0", "mu1"))
  for (nm in c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "y_resid", "d_resid",
               "oof_matrix", "ensemble_weights"))
    expect_identical(full[[nm]], def[[nm]], info = nm)
  a <- arms()
  expect_identical(def$mu0_hat_oof, a$mu0_hat_oof)
  expect_identical(def$mu1_hat_oof, a$mu1_hat_oof)
})

test_that("S1.4 outcome only / treatment only / no arms", {
  skip_if_quick()
  o <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = "outcome", folds = d$f, seed = 11)
  expect_null(o$d_hat_oof); expect_null(o$mu0_hat_oof); expect_null(o$mu1_hat_oof)
  o0 <- mn_meep(d$X, d$Y, NULL, learners = "frf", folds = d$f, seed = 11)
  expect_identical(o$y_hat_oof, o0$y_hat_oof)
  ot <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("outcome", "treatment"),
                folds = d$f, seed = 11)
  nv <- mn_meep(d$X, d$Y, d$D, learners = "frf", arm_models = "never", folds = d$f, seed = 11)
  for (nm in c("y_hat_oof", "d_hat_oof", "y_resid", "d_resid", "oof_matrix", "ensemble_weights"))
    expect_identical(ot[[nm]], nv[[nm]], info = nm)
})

test_that("S1.5 known-propensity route yields a sane AIPW score", {
  skip_if_quick()
  dd <- mn_data(600, 5, 51)
  fit <- mn_meep(dd$X, dd$Y, dd$D, learners = "frf", nuisances = c("mu0", "mu1"),
                 folds = dd$f, seed = 11)
  phi <- fit$mu1_hat_oof - fit$mu0_hat_oof +
    dd$D * (dd$Y - fit$mu1_hat_oof) / dd$e - (1 - dd$D) * (dd$Y - fit$mu0_hat_oof) / (1 - dd$e)
  expect_true(all(is.finite(phi)))
  expect_lt(abs(mean(phi) - 1), 0.5)
})

test_that("S1.6 invalid nuisances are errors that name the problem", {
  e <- function(...) mn_meep(d$X, d$Y, ..., folds = d$f, seed = 1, learners = "ols")
  expect_error(e(treatment = NULL, nuisances = "mu0"), "mu0|treatment")
  expect_error(e(treatment = NULL, nuisances = "treatment"), "treatment")
  expect_error(e(treatment = d$D, nuisances = "foo"), "foo|nuisances")
  expect_error(e(treatment = d$D, nuisances = character(0)), "nuisances")
  expect_error(e(treatment = d$D, nuisances = c("outcome", "outcome")), "outcome|duplicate|nuisances")
  expect_error(e(treatment = d$D, nuisances = "mu0", arm_models = "never"), "arm_models|mu0")
  dc <- d$X[, 1] + rnorm(d$n)
  expect_error(mn_meep(d$X, d$Y, dc, learners = "ols", nuisances = "mu1", folds = d$f, seed = 1),
               "binary|mu1|treatment")
  expect_error(e(treatment = d$D, nuisances = 1), "nuisances")
})

test_that("S1.7 methods on an arms-only fit", {
  fit <- arms()
  out <- capture.output(print(fit))
  expect_true(any(grepl("mu0", out))); expect_true(any(grepl("mu1", out)))
  expect_false(any(grepl("^\\s*outcome\\s*:", out)))
  s <- capture.output(print(summary(fit)))
  expect_false(any(grepl("^\\s*[0-9]*\\s*outcome\\s+[A-Za-z_]+\\s+[0-9.]+", s)))
  expect_false(any(grepl("^\\s*outcome\\s*:", s)))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(fit))
  p1 <- predict(fit, newdata = d$X[1:20, ], nuisance = "mu1")
  expect_true(is.numeric(p1)); expect_length(p1, 20); expect_true(all(is.finite(p1)))
  p0 <- predict(fit, newdata = d$X[1:20, ], nuisance = "mu0")
  expect_identical(predict(fit, newdata = d$X[1:20, ]), p0)
  expect_error(predict(fit, d$X[1:5, ], nuisance = "outcome"), "not fitted")
})

test_that("S1.8 calibration with arms", {
  skip_if_quick()
  fb <- function(cal) mn_meep(d$X, d$Yb, d$D, learners = "frf", nuisances = c("mu0", "mu1"),
                              folds = d$f, seed = 11, calibrate = cal)
  fi <- fb("isotonic"); b <- fi$calibrate_bounds
  for (v in c("mu0_hat_oof", "mu1_hat_oof")) expect_true(all(fi[[v]] >= b[1] & fi[[v]] <= b[2]), info = v)
  fn <- fb("none")
  for (v in c("mu0_hat_oof", "mu1_hat_oof")) expect_true(all(fn[[v]] >= 0 & fn[[v]] <= 1), info = v)
  expect_true(length(fn$calibrators) == 0 || all(vapply(fn$calibrators, is.null, TRUE)))
})

test_that("S1.9 cluster and scalar folds with arms only", {
  skip_if_quick()
  cl <- rep(seq_len(60), each = 5)
  fa <- function() mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("mu0", "mu1"),
                           cluster = cl, folds = 5, seed = 3)
  a <- fa(); b <- fa()
  expect_true(all(tapply(a$folds, cl, function(z) length(unique(z))) == 1))
  expect_identical(a$mu0_hat_oof, b$mu0_hat_oof); expect_identical(a$mu1_hat_oof, b$mu1_hat_oof)
  expect_identical(a$folds, b$folds)
})

test_that("F2 only the documented names are added to the fit object", {
  fit <- arms()
  expect_true(all(c("nuisances", "final_fit", "learner_info") %in% names(fit)))
  expect_false("nuisances_arg" %in% names(fit))
  legacy <- c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "y_resid", "d_resid", "folds",
              "oof_matrix", "ensemble_weights", "learner_cv_perf", "learners", "family", "treatment_family",
              "tune", "calibrate", "calibrate_bounds", "calibrators", "ensemble", "arm_models", "n", "p",
              "frozen_hyperparams", "fold_failures", "cluster", "weights", "seed", "call")
  expect_true(all(legacy %in% names(fit)))
  extra <- setdiff(names(fit), legacy)
  expect_identical(sort(extra[!startsWith(extra, ".")]), sort(c("nuisances", "final_fit", "learner_info")))
})
