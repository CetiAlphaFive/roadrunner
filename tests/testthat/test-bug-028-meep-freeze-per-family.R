# BUG-028 regression test (meep MAJOR M1).
#
# meep(tune = "once") autotuned each learner ONCE on the full data using the
# OUTCOME family and froze a single per-learner hyperparameter set. That set
# was then spliced into EVERY nuisance, including the propensity model -- even
# when the propensity is a different family (binomial) than the outcome
# (gaussian). For krls, sigma/lambda tuned by least-squares LOO on a continuous
# Y are incomparable to the penalty scale of a logistic propensity fit, so the
# propensity nuisance was systematically mis-tuned.
#
# Fix: freeze hyperparameters PER NUISANCE FAMILY. Family-agnostic learners
# (ares/krls/bgam) get a frozen set for each family they are applied to. The
# frozen structure is keyed so .meep_pick_hp can select the set matching the
# nuisance family being fit.

test_that("meep(tune='once') freezes hyperparameters per nuisance family", {
  skip_if_quick()
  set.seed(11)
  n <- 200; p <- 4
  X <- matrix(rnorm(n * p), n, p)
  g <- X[, 1]^2 + 0.5 * X[, 3]
  D <- rbinom(n, 1, plogis(0.8 * X[, 1] - 0.5 * X[, 2]))   # binary treatment
  Y <- 1.0 * D + g + rnorm(n, sd = 0.5)                    # continuous outcome

  fit <- meep(X, Y, treatment = D, folds = 3, seed = 7,
              learners = c("krls"), tune = "once",
              calibrate = "none")

  fr <- fit$frozen_hyperparams
  expect_false(is.null(fr))

  # The frozen structure must distinguish families: there must be a krls
  # hyperparameter set for the gaussian (outcome) family AND a separate one for
  # the binomial (treatment) family. They are tuned on different objective
  # scales, so a single shared set is the bug.
  g_hp <- .meep_pick_hp("once", fr, "krls", X, Y, "gaussian", NULL,
                        list(), list())
  b_hp <- .meep_pick_hp("once", fr, "krls", X, D, "binomial", NULL,
                        list(), list())

  expect_true(is.list(g_hp))
  expect_true(is.list(b_hp))
  # Both should carry krls hp (sigma/lambda) -- non-empty.
  expect_true(length(g_hp) > 0L)
  expect_true(length(b_hp) > 0L)
  # The two sets must come from two tunes: one of Y by squared error, one of D
  # with the logistic loss. The kernel width is what the search chooses (lambda
  # is chosen anew in every fit, so it is not frozen).
  expect_true(is.numeric(g_hp$sigma) && is.numeric(b_hp$sigma))
  expect_false(isTRUE(all.equal(g_hp$sigma, b_hp$sigma)))
})

test_that("meep(tune='once') propensity quality not degraded vs tune='none'", {
  skip_if_quick()
  set.seed(21)
  n <- 300; p <- 4
  X <- matrix(rnorm(n * p), n, p)
  D <- rbinom(n, 1, plogis(1.2 * X[, 1] - 0.8 * X[, 2] + 0.5 * X[, 3]))
  Y <- 1.0 * D + X[, 1]^2 + rnorm(n, sd = 0.5)

  f_once <- meep(X, Y, treatment = D, folds = 4, seed = 3,
                 learners = c("krls"), tune = "once", calibrate = "none")
  f_none <- meep(X, Y, treatment = D, folds = 4, seed = 3,
                 learners = c("krls"), tune = "none", calibrate = "none")

  dev <- function(f) {
    p <- pmin(pmax(f$d_hat_oof, 1e-9), 1 - 1e-9)
    mean(-2 * (D * log(p) + (1 - D) * log(1 - p)))
  }
  # With outcome-frozen hp spliced into the propensity fit, deviance blows up.
  # Per-family freezing keeps tune="once" within a small factor of tune="none".
  expect_lt(dev(f_once), 1.5 * dev(f_none))
})
