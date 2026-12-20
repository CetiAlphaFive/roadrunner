# S10 and the tabpfn parts of S2.6, S4.1, S5.6, S6.5, S7.5, S7.6 (never in the quick suite; need the Python backend)
d <- mn_data(200, 5, 10)
tp <- function(X, y, ..., args = list()) mn_meep(X, y, d$D, learners = "tabpfn", seed = 3, folds = 3, tabpfn_args = args, ...)

test_that("S2.6 / S10.4 weights with tabpfn are refused before any fit", {
  skip_if_quick(); skip_if_no_tabpfn()
  t0 <- Sys.time()
  e <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = "tabpfn", weights = d$w, folds = 3, seed = 1),
                error = function(e) conditionMessage(e))
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  expect_match(e, "weights", ignore.case = TRUE); expect_match(e, "tabpfn")
  expect_lt(el, 2)
  e2 <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = c("frf", "tabpfn"), weights = d$w, folds = 3, seed = 1),
                 error = function(e) conditionMessage(e))
  expect_match(e2, "weights", ignore.case = TRUE)
  e3 <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = c("ols", "tabpfn"), weights = d$w, folds = 3, seed = 1),
                 error = function(e) conditionMessage(e))
  expect_match(e3, "tabpfn"); expect_match(e3, "weights", ignore.case = TRUE)
})

test_that("S10.1 gaussian, four nuisances, tune does not multiply fits; S5.6 seed", {
  skip_if_quick(); skip_if_no_tabpfn()
  a <- tp(d$X, d$Y, tune = "once", calibrate = "none")
  for (v in c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) expect_true(all(is.finite(a[[v]])), info = v)
  fh <- a$frozen_hyperparams$gaussian$tabpfn
  expect_true(is.null(fh) || length(fh) == 0)
  # tune once vs none, two-fold arms-only
  o1 <- mn_meep(d$X[1:120, ], d$Y[1:120], d$D[1:120], learners = "tabpfn", nuisances = c("mu0", "mu1"),
                folds = rep_len(1:2, 120), seed = 3, tune = "once", calibrate = "none")
  o2 <- mn_meep(d$X[1:120, ], d$Y[1:120], d$D[1:120], learners = "tabpfn", nuisances = c("mu0", "mu1"),
                folds = rep_len(1:2, 120), seed = 3, tune = "none", calibrate = "none")
  expect_identical(o1$mu0_hat_oof, o2$mu0_hat_oof); expect_identical(o1$mu1_hat_oof, o2$mu1_hat_oof)
  # S5.6: seed
  b <- tp(d$X, d$Y, nuisances = c("outcome", "mu1"), tune = "none", calibrate = "none")
  b2 <- tp(d$X, d$Y, nuisances = c("outcome", "mu1"), tune = "none", calibrate = "none")
  expect_identical(b$y_hat_oof, b2$y_hat_oof); expect_identical(b$mu1_hat_oof, b2$mu1_hat_oof)
  cc <- mn_meep(d$X, d$Y, d$D, learners = "tabpfn", seed = 4, folds = 3, nuisances = c("outcome", "mu1"),
                tune = "none", calibrate = "none")
  expect_false(identical(b$y_hat_oof, cc$y_hat_oof))
})

test_that("S10.2 binary outcome and treatment stay in [0,1]", {
  skip_if_quick(); skip_if_no_tabpfn()
  a <- tp(d$X, d$Yb, nuisances = c("outcome", "treatment", "mu1"), tune = "none", calibrate = "none")
  for (v in c("y_hat_oof", "d_hat_oof", "mu1_hat_oof")) expect_true(all(is.finite(a[[v]]) & a[[v]] >= 0 & a[[v]] <= 1), info = v)
})

test_that("S10.3 / S4.1 / S7.6 raw NA and factors, predict with raw newdata, eager", {
  skip_if_quick(); skip_if_no_tabpfn()
  expect_no_warning(a <- tp(d$Xna, d$Y, nuisances = c("outcome", "mu0", "mu1"), tune = "none",
                            calibrate = "none", final_fit = "eager"))
  for (v in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) expect_true(all(is.finite(a[[v]])), info = v)
  expect_length(a$fold_failures, 0)
  p <- predict(a, newdata = d$Xna[1:40, ], nuisance = "outcome")
  expect_true(all(is.finite(p)))
  p1 <- predict(a, newdata = d$Xna[1:40, ], nuisance = "mu1")
  expect_true(all(is.finite(p1)))
  # S7.5 round trip
  tmp <- tempfile(fileext = ".rds"); on.exit(unlink(tmp), add = TRUE)
  saveRDS(a, tmp); a2 <- readRDS(tmp)
  p1b <- predict(a2, newdata = d$Xna[1:40, ], nuisance = "mu1")
  expect_true(all(is.finite(p1b))); expect_equal(p1b, p1, tolerance = 1e-8)
  # filled-by-hand data differs (NAs were used, not filled)
  Xf <- d$Xna
  for (v in c("x1", "x2")) Xf[[v]][is.na(Xf[[v]])] <- stats::median(Xf[[v]], na.rm = TRUE)
  Xf$g <- as.character(Xf$g); Xf$g[is.na(Xf$g)] <- "a"; Xf$g <- factor(Xf$g, levels = levels(d$Xdf$g))
  b <- tp(Xf, d$Y, nuisances = "outcome", tune = "none", calibrate = "none")
  expect_false(identical(a$y_hat_oof, b$y_hat_oof))
})

test_that("S10.5 stacked frf + bart + tabpfn, arms only", {
  skip_if_quick(); skip_if_no_tabpfn(); skip_if_not_installed("dbarts")
  a <- mn_meep(d$X, d$Y, d$D, learners = c("frf", "bart", "tabpfn"), nuisances = c("mu0", "mu1"),
               folds = 3, seed = 3, tune = "none", calibrate = "none")
  for (nu in c("mu0", "mu1")) {
    w <- a$ensemble_weights[[nu]]
    expect_identical(names(w), c("frf", "bart", "tabpfn")); expect_equal(sum(w), 1, tolerance = 1e-12)
  }
})

test_that("S6.5 tabpfn error message is surfaced", {
  skip_if_quick(); skip_if_no_tabpfn()
  m <- tryCatch(tabpfn::tab_pfn(d$X[1:60, ], d$Y[1:60], not_an_argument = 1), error = function(e) conditionMessage(e))
  e <- tryCatch(tp(d$X, d$Y, nuisances = "outcome", args = list(not_an_argument = 1)), error = function(e) conditionMessage(e))
  expect_type(m, "character"); expect_type(e, "character")
  first <- strsplit(m, "\n")[[1]][1]
  expect_true(grepl(first, e, fixed = TRUE) || grepl(m, e, fixed = TRUE))
})
