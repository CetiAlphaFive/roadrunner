# S7: eager final fit
d <- mn_data(300, 5, 7)
newX <- local({ set.seed(70); rbind(d$X[1:50, ], matrix(rnorm(50 * 5), 50, 5, dimnames = list(NULL, colnames(d$X)))) })
compare_modes <- function(learners, tol_exact = TRUE, ..., tune = "none") {
  args <- list(X = d$X, y = d$Y, treatment = d$D, learners = learners, folds = d$f, seed = 5, tune = tune,
               calibrate = "none", frf_args = list(num.trees = 100), bart_args = list(n.samples = 200, n.burn = 100))
  # meep's seed now governs ares/krls autotune; set.seed per call is kept so both fits start from the same R state
  set.seed(99); fl <- do.call(roadrunner::meep, c(args, list(final_fit = "lazy"), list(...)))
  set.seed(99); fe <- do.call(roadrunner::meep, c(args, list(final_fit = "eager"), list(...)))
  list(l = fl, e = fe)
}

test_that("S7.1 eager equals lazy (frf + ols)", {
  r <- compare_modes(c("frf", "ols"), nuisances = c("outcome", "mu0", "mu1"))
  expect_identical(r$e$final_fit, "eager"); expect_identical(r$l$final_fit, "lazy")
  for (nm in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "y_resid", "oof_matrix", "ensemble_weights"))
    expect_identical(r$e[[nm]], r$l[[nm]], info = nm)
  for (nu in r$l$nuisances)
    expect_equal(predict(r$e, newX, nuisance = nu), predict(r$l, newX, nuisance = nu), tolerance = 1e-10, info = nu)
})

test_that("S7.1 eager equals lazy (bart; ares/krls/ols/logreg default tuning)", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  r <- compare_modes("bart", nuisances = c("outcome", "mu1"))
  for (nm in c("y_hat_oof", "mu1_hat_oof", "oof_matrix", "ensemble_weights")) expect_identical(r$e[[nm]], r$l[[nm]], info = nm)
  for (nu in r$l$nuisances) expect_identical(predict(r$e, newX, nuisance = nu), predict(r$l, newX, nuisance = nu), info = nu)
  r2 <- suppressWarnings(compare_modes(c("ares", "krls", "ols", "logreg"), tune = "once"))
  for (nm in c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "y_resid", "oof_matrix", "ensemble_weights"))
    expect_equal(r2$e[[nm]], r2$l[[nm]], tolerance = 1e-12, info = nm)
  for (nu in r2$l$nuisances)
    expect_equal(predict(r2$e, newX, nuisance = nu), predict(r2$l, newX, nuisance = nu), tolerance = 1e-10, info = nu)
})

test_that("S7.2 eager does not refit at predict; lazy refits once per nuisance", {
  rec <- new.env(); rec$n <- 0L
  ad <- list(a = mn_ols_adapter(rec))
  run <- function(ff) roadrunner::meep(d$X, d$Y, treatment = d$D, learners = ad, folds = d$f, seed = 1,
                                       tune = "none", calibrate = "none", final_fit = ff)
  fe <- run("eager"); c0 <- rec$n
  for (nu in fe$nuisances) { predict(fe, newX[1:10, ], nuisance = nu); predict(fe, newX[11:30, ], nuisance = nu) }
  expect_identical(rec$n, c0)
  rec$n <- 0L
  fl <- run("lazy"); c1 <- rec$n
  predict(fl, newX[1:10, ], nuisance = "outcome")
  expect_gt(rec$n, c1)
  c2 <- rec$n
  predict(fl, newX[11:30, ], nuisance = "outcome")
  expect_identical(rec$n, c2)
})

test_that("S7.3 arm-only eager equals a direct frf on the arm", {
  fe <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("mu0", "mu1"), folds = d$f, seed = 11,
                final_fit = "eager")
  for (a in 0:1) {
    m <- roadrunner::frf(x = d$X[d$D == a, ], y = d$Y[d$D == a], seed = 11, num.trees = 100)
    expect_identical(predict(fe, newX, nuisance = paste0("mu", a)), as.numeric(predict(m, newX)$predictions))
  }
})

# Only meaningful with ensemble = "average": under "stack" a zero-weight learner is not refit.
test_that("S7.4 eager failure recorded; predict warns and still returns finite values", {
  fail_full <- list(fit = function(X, y, family, weights, hp) {
                      if (nrow(X) == 300L) stop("final-boom")
                      stats::lm.fit(cbind(1, as.matrix(X)), y)$coefficients },
                    predict = mn_ols_adapter()$predict)
  fit <- roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(good = mn_ols_adapter(), fb = fail_full),
                          folds = d$f, seed = 1, tune = "none", calibrate = "none", nuisances = "outcome",
                          ensemble = "average", final_fit = "eager")
  ff <- Filter(function(z) is.na(z$fold), fit$fold_failures)
  expect_gte(length(ff), 1)
  expect_true(all(vapply(ff, function(z) grepl("final fit", z$reason) && grepl("final-boom", z$reason), TRUE)))
  expect_warning(p <- predict(fit, newX, nuisance = "outcome"), "final-boom")
  expect_true(all(is.finite(p)))
})

test_that("S7.5 round trip through saveRDS", {
  fe <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = c("mu0", "mu1"), folds = d$f, seed = 11,
                final_fit = "eager")
  p0 <- predict(fe, newX, nuisance = "mu1")
  tmp <- tempfile(fileext = ".rds"); on.exit(unlink(tmp), add = TRUE)
  saveRDS(fe, tmp); fe2 <- readRDS(tmp)
  expect_identical(predict(fe2, newX, nuisance = "mu1"), p0)
})
