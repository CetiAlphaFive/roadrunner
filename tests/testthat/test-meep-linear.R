# ============================================================================
#  Tests for meep() with the linear learners ols() and logreg()
# ============================================================================
#
# Phase 3 of the ols()/logreg() feature: meep() integration. As of
# v0.0.0.9054 ols and logreg are DEFAULT meep() learners, applied per
# nuisance by family (ols = gaussian, logreg = binomial). They carry NO
# hyperparameters, so `tune` ("once"/"per_fold"/"none") is a no-op: every
# fold is a plain refit. These tests verify registration, OOF honesty,
# stacking, determinism, graceful degradation, and the family-aware
# per-nuisance learner filtering.

# ----------------------------------------------------------------------------
#  Helper DGPs
# ----------------------------------------------------------------------------

.meep_lin_dgp <- function(n = 300, p = 4, seed = 1) {
  set.seed(seed)
  X <- matrix(runif(n * p), n, p)
  # genuinely linear mean so ols is well specified
  y <- 1 + 0.8 * X[, 1] - 0.5 * X[, 2] + 0.3 * X[, 3] + rnorm(n, sd = 0.3)
  list(X = X, y = y)
}

# ----------------------------------------------------------------------------
#  Test 1 -- learners = c("ols", "logreg"): registration + OOF basics
# ----------------------------------------------------------------------------

test_that("meep registers ols/logreg as learners and produces OOF predictions", {
  set.seed(101)
  n <- 320; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.7 * X[, 1] - 0.4 * X[, 2] + rnorm(n, sd = 0.3)

  # ols = gaussian outcome learner; logreg = binomial treatment learner.
  fit <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), tune = "none", seed = 101))

  expect_s3_class(fit, "meep")
  expect_identical(fit$learners, c("ols", "logreg"))
  expect_length(fit$y_hat_oof, n)
  expect_true(all(is.finite(fit$y_hat_oof)))

  # outcome OOF is gaussian (ols); treatment OOF is a propensity in [0, 1].
  expect_true(all(is.finite(fit$d_hat_oof)))
  expect_true(all(fit$d_hat_oof >= 0 & fit$d_hat_oof <= 1))

  # every nuisance OOF matrix carries both learner columns.
  for (nm in names(fit$oof_matrix))
    expect_identical(colnames(fit$oof_matrix[[nm]]),
                     c("ols", "logreg"))

  # exact residual identity still holds.
  expect_equal(fit$y_resid, y - fit$y_hat_oof, tolerance = 0)
})

# ----------------------------------------------------------------------------
#  Test 2 -- the default learners
# ----------------------------------------------------------------------------

test_that("default learners: enet, ares, bgam, frf, boosted_trees, on every nuisance", {
  d <- .meep_lin_dgp(n = 200, p = 3, seed = 102)
  tr <- rbinom(200, 1, 0.5)
  w <- runif(200, 0.5, 1.5)
  # observation weights work with the default learners
  fit <- meep(d$X, d$y, treatment = tr, folds = 4L, tune = "none", seed = 102, weights = w)
  five <- c("enet", "ares", "bgam", "frf", "boosted_trees")
  expect_identical(fit$learners, five)
  expect_identical(meep_learners()$learner[meep_learners()$default], c("ares", "bgam", "frf", "boosted_trees", "enet"))
  expect_length(fit$fold_failures, 0L)
  for (nm in names(fit$oof_matrix)) {
    expect_identical(colnames(fit$oof_matrix[[nm]]), five)
    expect_true(all(is.finite(fit$oof_matrix[[nm]])), info = nm)
  }
})

# ----------------------------------------------------------------------------
#  Test 3 -- mixed learners c("ares", "ols")
# ----------------------------------------------------------------------------

test_that("meep mixes ares and ols learners and stacks them", {
  d <- .meep_lin_dgp(n = 360, p = 4, seed = 103)
  fit <- meep(d$X, d$y, folds = 5L,
              learners = c("ares", "ols"), ensemble = "stack",
              tune = "none", seed = 103)

  expect_identical(fit$learners, c("ares", "ols"))
  w <- fit$ensemble_weights$outcome
  expect_named(w, c("ares", "ols"))
  expect_true(all(w >= -1e-8))
  expect_equal(sum(w), 1, tolerance = 1e-6)

  # on a genuinely linear DGP ols should carry meaningful weight.
  expect_gt(w["ols"], 0.2)
})

# ----------------------------------------------------------------------------
#  Test 4 -- OOF honesty / leakage probe with the linear learners
# ----------------------------------------------------------------------------

test_that("ols/logreg OOF columns are honest: held-out y permutation is inert", {
  d <- .meep_lin_dgp(n = 320, p = 4, seed = 104)
  X <- d$X; y <- d$y

  fit0 <- meep(X, y, folds = 4L, learners = c("ols"),
               ensemble = "average", tune = "none", seed = 77)
  folds <- fit0$folds
  te <- which(folds == 1L)

  # permuting y inside the held-out fold cannot move that fold's OOF: the
  # model that predicts fold 1 was trained on folds 2..K.
  y_held <- y
  y_held[te] <- sample(y[te])
  fit_a <- meep(X, y_held, folds = folds, learners = c("ols"),
                ensemble = "average", tune = "none", seed = 77)
  expect_equal(fit_a$oof_matrix$outcome[te, "ols"],
               fit0$oof_matrix$outcome[te, "ols"], tolerance = 1e-10)

  # permuting y in a training fold MUST move fold 1's OOF.
  tr2 <- which(folds == 2L)
  y_tr <- y
  y_tr[tr2] <- sample(y[tr2])
  fit_b <- meep(X, y_tr, folds = folds, learners = c("ols"),
                ensemble = "average", tune = "none", seed = 77)
  expect_false(isTRUE(all.equal(fit_b$oof_matrix$outcome[te, "ols"],
                                fit0$oof_matrix$outcome[te, "ols"],
                                tolerance = 1e-6)))
})

# ----------------------------------------------------------------------------
#  Test 5 -- tune is a no-op for ols/logreg (no hyperparameters)
# ----------------------------------------------------------------------------

test_that("tune = 'once' froze nothing for ols/logreg and matches tune = 'none'", {
  set.seed(105)
  n <- 320; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.7 * X[, 1] - 0.4 * X[, 2] + rnorm(n, sd = 0.3)

  fit_once <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), tune = "once", seed = 105))
  fit_none <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), tune = "none", seed = 105))

  # ols/logreg have no hyperparameters: freezing must produce empty lists.
  # frozen_hyperparams is keyed by family then learner (BUG-028 / M1), so
  # flatten over families and assert every per-learner entry is empty.
  per_learner <- unlist(fit_once$frozen_hyperparams, recursive = FALSE)
  expect_true(all(vapply(per_learner,
                         function(z) length(z) == 0L, logical(1L))))

  # with no hyperparameters to freeze, tune = "once" and tune = "none"
  # produce byte-identical OOF predictions.
  expect_equal(fit_once$y_hat_oof, fit_none$y_hat_oof, tolerance = 0)
  expect_equal(fit_once$d_hat_oof, fit_none$d_hat_oof, tolerance = 0)

  # per_fold is likewise a no-op for these learners.
  fit_pf <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), tune = "per_fold", seed = 105))
  expect_equal(fit_pf$y_hat_oof, fit_none$y_hat_oof, tolerance = 0)
})

# ----------------------------------------------------------------------------
#  Test 6 -- determinism: nthreads = 1 byte-identical to nthreads = 4
# ----------------------------------------------------------------------------

test_that("meep with ols/logreg learners is byte-identical across thread counts", {
  set.seed(106)
  n <- 360; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.8 * X[, 1] - 0.5 * X[, 2] + rnorm(n, sd = 0.3)

  RcppParallel::setThreadOptions(numThreads = 1L)
  fit1 <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), ensemble = "stack",
         tune = "none", seed = 106))

  RcppParallel::setThreadOptions(numThreads = 4L)
  fit4 <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), ensemble = "stack",
         tune = "none", seed = 106))
  RcppParallel::setThreadOptions(numThreads = 1L)

  expect_identical(fit1$y_hat_oof, fit4$y_hat_oof)
  expect_identical(fit1$d_hat_oof, fit4$d_hat_oof)
  expect_identical(fit1$ensemble_weights$outcome,
                   fit4$ensemble_weights$outcome)
})

# ----------------------------------------------------------------------------
#  Test 7 -- predict.meep() works with the linear learners
# ----------------------------------------------------------------------------

test_that("predict.meep refits ols/logreg on full data for new rows", {
  set.seed(107)
  n <- 320; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.7 * X[, 1] - 0.4 * X[, 2] + rnorm(n, sd = 0.3)
  fit <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L,
         learners = c("ols", "logreg"), tune = "none", seed = 107))

  Xnew <- matrix(runif(20 * p), 20, p)
  py <- predict(fit, Xnew, nuisance = "outcome")
  pd <- predict(fit, Xnew, nuisance = "treatment")
  expect_length(py, 20L)
  expect_true(all(is.finite(py)))
  expect_true(all(pd >= 0 & pd <= 1))
})

# ----------------------------------------------------------------------------
#  Test 8 -- graceful degradation: a learner that errors on a fold -> NA col
# ----------------------------------------------------------------------------

# small ares adapter mirroring the package's built-in ares spec, used by the
# graceful-degradation test below (a list of learners bypasses the registry).
.meep_test_ares_spec <- function() {
  list(
    fit = function(X, y, family, weights, hp) ares(x = X, y = y),
    predict = function(model, newX, family)
      as.numeric(predict(model, newdata = newX, type = "response"))
  )
}

test_that("a failing ols fold yields an NA column and renormalized weights", {
  d <- .meep_lin_dgp(n = 240, p = 3, seed = 108)

  # adapter wrapping ols() that throws on fold 2 to exercise the
  # graceful-degradation path; ares is the surviving learner.
  flaky <- local({
    function() {
      list(
        fit = function(X, y, family, weights, hp) {
          if (abs(nrow(X) - 180L) <= 2L)  # ~3 of 4 folds -> ~180 train rows
            stop("synthetic ols fold failure")
          ols(x = X, y = y)
        },
        predict = function(model, newX, family)
          as.numeric(predict(model, newdata = newX, type = "response"))
      )
    }
  })()

  fit <- meep(d$X, d$y, folds = 4L,
              learners = list(ares = .meep_test_ares_spec(),
                              ols_flaky = flaky),
              ensemble = "average", tune = "none", seed = 108)

  # at least one fold's ols column is NA; ares still covers every row.
  oof <- fit$oof_matrix$outcome
  expect_true(anyNA(oof[, "ols_flaky"]))
  expect_true(all(is.finite(oof[, "ares"])))
  expect_true(all(is.finite(fit$y_hat_oof)))
  expect_gt(length(fit$fold_failures), 0L)
})

# ----------------------------------------------------------------------------
#  Test 9 -- gaussian and binary learners together: gaussian outcome uses ols, excludes logreg
# ----------------------------------------------------------------------------

test_that("five learners: gaussian outcome fits ols, skips logreg cleanly", {
  d <- .meep_lin_dgp(n = 280, p = 4, seed = 201)
  fit <- meep(d$X, d$y, folds = 4L, tune = "none", seed = 201,
              learners = c("ares", "krls", "ols", "logreg", "plda"))

  expect_identical(fit$learners,
                   c("ares", "krls", "ols", "logreg", "plda"))

  oof <- fit$oof_matrix$outcome
  expect_identical(colnames(oof),
                   c("ares", "krls", "ols", "logreg", "plda"))
  # ols applies to a gaussian nuisance -> its OOF column is populated.
  expect_true(all(is.finite(oof[, "ols"])))
  # logreg/plda do NOT apply to a gaussian nuisance -> all-NA columns.
  expect_true(all(is.na(oof[, "logreg"])))
  expect_true(all(is.na(oof[, "plda"])))

  # an inapplicable learner is skipped, not failed: no fold_failures entry
  # naming logreg, and logreg is absent from learner_cv_perf.
  ff_learners <- vapply(fit$fold_failures,
                        function(z) z$learner, character(1L))
  expect_false("logreg" %in% ff_learners)
  expect_false("logreg" %in% fit$learner_cv_perf$learner)
  expect_true("ols" %in% fit$learner_cv_perf$learner)

  # the ensemble excludes the all-NA logreg column entirely.
  expect_equal(unname(fit$ensemble_weights$outcome["logreg"]), 0)
})

# ----------------------------------------------------------------------------
#  Test 10 -- gaussian and binary learners together: binary outcome + binary treatment use logreg
# ----------------------------------------------------------------------------

test_that("five learners: binary nuisances fit logreg, skip ols cleanly", {
  set.seed(202)
  n <- 320; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- rbinom(n, 1, plogis(0.6 * X[, 1] - 0.4 * X[, 2]))

  fit <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L, tune = "none", seed = 202,
         learners = c("ares", "krls", "ols", "logreg", "plda")))

  expect_identical(fit$family, "binomial")
  expect_identical(fit$treatment_family, "binomial")

  # every nuisance here is binomial: logreg applies, ols does not.
  for (nm in names(fit$oof_matrix)) {
    oof <- fit$oof_matrix[[nm]]
    expect_true(all(is.finite(oof[, "logreg"])),
                info = paste("logreg populated for", nm))
    expect_true(all(is.na(oof[, "ols"])),
                info = paste("ols skipped for", nm))
  }

  # ols inapplicable everywhere -> no fold_failures entry, absent from perf.
  ff_learners <- vapply(fit$fold_failures,
                        function(z) z$learner, character(1L))
  expect_false("ols" %in% ff_learners)
  expect_false("ols" %in% fit$learner_cv_perf$learner)
})

# ----------------------------------------------------------------------------
#  Test 11 -- family mixing: gaussian Y + binary D resolves per nuisance
# ----------------------------------------------------------------------------

test_that("learners mix per nuisance: ols for Y/mu0/mu1, logreg for D", {
  set.seed(203)
  n <- 400; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  # continuous (gaussian) outcome, binary treatment -> arm models engage.
  y <- 1 + 0.8 * X[, 1] - 0.5 * X[, 2] + 0.6 * D + rnorm(n, sd = 0.3)

  fit <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L, tune = "none", seed = 203,
         learners = c("ares", "krls", "ols", "logreg", "plda")))

  expect_identical(fit$family, "gaussian")
  expect_identical(fit$treatment_family, "binomial")
  # arm_models = "auto" + binary D -> mu0/mu1 nuisances present.
  expect_true(all(c("outcome", "treatment", "mu0", "mu1") %in%
                    names(fit$oof_matrix)))

  # gaussian nuisances: ols active, logreg skipped (all-NA).
  for (nm in c("outcome", "mu0", "mu1")) {
    oof <- fit$oof_matrix[[nm]]
    expect_true(all(is.finite(oof[, "ols"])),
                info = paste("ols active for", nm))
    expect_true(all(is.na(oof[, "logreg"])),
                info = paste("logreg skipped for", nm))
  }
  # binomial treatment nuisance: logreg active, ols skipped (all-NA).
  oof_d <- fit$oof_matrix$treatment
  expect_true(all(is.finite(oof_d[, "logreg"])))
  expect_true(all(is.na(oof_d[, "ols"])))

  # ares/krls are family-agnostic: populated on every nuisance.
  for (nm in names(fit$oof_matrix)) {
    oof <- fit$oof_matrix[[nm]]
    expect_true(all(is.finite(oof[, "ares"])),
                info = paste("ares active for", nm))
    expect_true(all(is.finite(oof[, "krls"])),
                info = paste("krls active for", nm))
  }

  # no fold_failures entries from family-inapplicable skips: every logged
  # failure (if any) names a learner that WAS applicable to that nuisance.
  for (z in fit$fold_failures) {
    if (z$nuisance == "treatment")
      expect_true(z$learner != "ols")
    else
      expect_true(z$learner != "logreg")
  }
})

# ----------------------------------------------------------------------------
#  Test 12 -- empty applicable set: explicit incompatible learner errors
# ----------------------------------------------------------------------------

test_that("learners='ols' with a binary outcome errors with a clear message", {
  set.seed(204)
  n <- 200; p <- 3
  X <- matrix(runif(n * p), n, p)
  y <- rbinom(n, 1, plogis(X[, 1] - 0.5))

  expect_error(
    meep(X, y, folds = 4L, learners = "ols", tune = "none", seed = 204),
    "no applicable learner for nuisance 'outcome'")
  # the message names the family and the cause.
  expect_error(
    meep(X, y, folds = 4L, learners = "ols", tune = "none", seed = 204),
    "binomial")
})

test_that("learners='logreg' with a gaussian outcome errors clearly", {
  d <- .meep_lin_dgp(n = 200, p = 3, seed = 205)
  expect_error(
    meep(d$X, d$y, folds = 4L, learners = "logreg",
         tune = "none", seed = 205),
    "no applicable learner for nuisance 'outcome'")
})

# ----------------------------------------------------------------------------
#  Test 13 -- determinism with the DEFAULT learner set
# ----------------------------------------------------------------------------

test_that("meep with default learners is byte-identical across thread counts", {
  set.seed(206)
  n <- 360; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.8 * X[, 1] - 0.5 * X[, 2] + 0.6 * D + rnorm(n, sd = 0.3)

  RcppParallel::setThreadOptions(numThreads = 1L)
  fit1 <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L, ensemble = "stack",
         tune = "none", seed = 206))

  RcppParallel::setThreadOptions(numThreads = 4L)
  fit4 <- suppressWarnings(
    meep(X, y, treatment = D, folds = 4L, ensemble = "stack",
         tune = "none", seed = 206))
  RcppParallel::setThreadOptions(numThreads = 1L)

  expect_identical(fit1$y_hat_oof, fit4$y_hat_oof)
  expect_identical(fit1$d_hat_oof, fit4$d_hat_oof)
  expect_identical(fit1$mu0_hat_oof, fit4$mu0_hat_oof)
  expect_identical(fit1$mu1_hat_oof, fit4$mu1_hat_oof)
  # The out-of-fold predictions above are exactly identical, so any real thread
  # dependence in the learners is caught by the exact checks.  The stacking
  # weights are an NNLS solve on those identical inputs; with a threaded BLAS
  # (MKL) the solve is reproducible only to ~3e-14 (measured worst 2.9e-14 over
  # 12 repeats), so compare structure exactly and values to 1e-12.
  expect_identical(lapply(fit1$ensemble_weights, names),
                   lapply(fit4$ensemble_weights, names))
  expect_identical(names(fit1$ensemble_weights), names(fit4$ensemble_weights))
  expect_lt(max(abs(unlist(fit1$ensemble_weights) -
                    unlist(fit4$ensemble_weights))), 1e-12)
})

# ----------------------------------------------------------------------------
#  Test 14 -- the `nthreads` argument
# ----------------------------------------------------------------------------

test_that("meep passes nthreads to its learners and the fit does not depend on it", {
  set.seed(306)
  n <- 300; p <- 4
  X <- matrix(runif(n * p), n, p)
  D <- rbinom(n, 1, plogis(X[, 1] - 0.5))
  y <- 1 + 0.8 * X[, 1] - 0.5 * X[, 2] + 0.6 * D + rnorm(n, sd = 0.3)
  fit <- function(th, ...) suppressWarnings(
    meep(X, y, treatment = D, folds = 3L, learners = c("ols", "logreg", "plda"),
         tune = "none", seed = 306, nthreads = th, ...))
  f1 <- fit(1L)
  f3 <- fit(3L)
  f0 <- fit(0L)
  for (nm in c("y_hat_oof", "d_hat_oof", "ensemble_weights")) {
    expect_identical(f1[[nm]], f3[[nm]])
    expect_identical(f1[[nm]], f0[[nm]])
  }
  # A learner's own argument list wins.
  f2 <- fit(3L, ols_args = list(nthreads = 1L))
  expect_identical(f1$y_hat_oof, f2$y_hat_oof)
  expect_error(meep(X, y, treatment = D, nthreads = -1), "nthreads")
  expect_error(meep(X, y, treatment = D, nthreads = c(1, 2)), "nthreads")
})
