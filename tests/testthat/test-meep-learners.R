# S2: learners by name
d <- mn_data(300, 5, 2)
oofs <- function(fit) fit[c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "y_resid", "d_resid")]

test_that("S2.1a bart end to end, gaussian outcome, four nuisances", {
  skip_if_not_installed("dbarts")
  fit <- mn_meep(d$X, d$Y, d$D, learners = "bart", seed = 21, folds = d$f)
  for (v in c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) {
    expect_length(fit[[v]], d$n); expect_true(all(is.finite(fit[[v]])), info = v)
  }
  expect_equal(fit$y_resid, d$Y - fit$y_hat_oof, tolerance = 1e-12)
  expect_equal(fit$d_resid, d$D - fit$d_hat_oof, tolerance = 1e-12)
  expect_true(all(fit$d_hat_oof > 0 & fit$d_hat_oof < 1))
})

test_that("S2.1b bart binary outcome stays in [0,1]", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  fit <- mn_meep(d$X, d$Yb, d$D, learners = "bart", seed = 21, folds = d$f)
  for (v in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) expect_true(all(fit[[v]] >= 0 & fit[[v]] <= 1), info = v)
  expect_true("bart" %in% colnames(fit$oof_matrix$outcome))
})

test_that("S2.1c bart with factor columns", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  fit <- mn_meep(d$Xdf, d$Y, d$D, learners = "bart", seed = 21, folds = d$f)
  expect_true(all(is.finite(fit$y_hat_oof))); expect_true(all(is.finite(fit$mu1_hat_oof)))
})

test_that("S2.1d bart weights rules", {
  skip_if_not_installed("dbarts")
  ok <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = c("mu0", "mu1"), weights = d$w,
                seed = 21, folds = d$f)
  expect_true(all(is.finite(ok$mu1_hat_oof)))
  expect_error(mn_meep(d$X, d$Yb, d$D, learners = "bart", nuisances = c("mu0", "mu1"),
                       weights = d$w, seed = 21, folds = d$f), "(?s)bart.*gaussian|gaussian.*bart", perl = TRUE)
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "treatment",
                       weights = d$w, seed = 21, folds = d$f), "bart")
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "bart", weights = d$w, seed = 21, folds = d$f), "bart")
})

test_that("S2.1e bart thread counts give identical results", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  r <- lapply(c(1, 2, 4), function(k) mn_meep(d$X, d$Y, d$D, learners = "bart", seed = 21,
                                                folds = d$f, nthreads = k))
  for (i in 2:3) {
    expect_identical(oofs(r[[i]]), oofs(r[[1]]))
    expect_identical(r[[i]]$ensemble_weights, r[[1]]$ensemble_weights)
  }
})

test_that("S2.1f bart seed behaviour", {
  skip_if_not_installed("dbarts")
  a <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "outcome", seed = 21, folds = d$f)
  b <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "outcome", seed = 21, folds = d$f)
  cc <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "outcome", seed = 22, folds = d$f)
  expect_identical(a$y_hat_oof, b$y_hat_oof)
  expect_false(identical(a$y_hat_oof, cc$y_hat_oof))
})

test_that("S2.1g bart_args reach the fit", {
  skip_if_not_installed("dbarts")
  a <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "outcome", seed = 21, folds = d$f)
  b <- mn_meep(d$X, d$Y, d$D, learners = "bart", nuisances = "outcome", seed = 21, folds = d$f,
               bart_args = list(n.samples = 200, n.burn = 100, n.trees = 50))
  expect_false(identical(a$y_hat_oof, b$y_hat_oof))
})

test_that("S2.2 frf, boosted_trees, enet by name", {
  for (lr in c("frf", "boosted_trees")) {
    g <- mn_meep(d$X, d$Y, d$D, learners = lr, seed = 5, folds = d$f)
    expect_true(all(vapply(oofs(g)[1:4], function(z) all(is.finite(z)), TRUE)), info = lr)
    expect_identical(colnames(g$oof_matrix$outcome), lr)
    gw <- mn_meep(d$X, d$Y, d$D, learners = lr, seed = 5, folds = d$f, weights = d$w)
    expect_false(identical(g$y_hat_oof, gw$y_hat_oof), info = lr)
    b <- mn_meep(d$X, d$Yb, d$D, learners = lr, seed = 5, folds = d$f)
    for (v in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "d_hat_oof"))
      expect_true(all(is.finite(b[[v]]) & b[[v]] >= 0 & b[[v]] <= 1), info = paste(lr, v))
    expect_identical(colnames(b$oof_matrix$outcome), lr)
  }
  skip_if_quick()
  e <- mn_meep(d$X, d$Yb, d$D, learners = "enet", seed = 5, folds = d$f)
  for (v in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "d_hat_oof"))
    expect_true(all(is.finite(e[[v]]) & e[[v]] >= 0 & e[[v]] <= 1), info = v)
  expect_identical(colnames(e$oof_matrix$outcome), "enet")
  ew <- mn_meep(d$X, d$Yb, d$D, learners = "enet", seed = 5, folds = d$f, weights = d$w)
  expect_false(identical(e$y_hat_oof, ew$y_hat_oof))
  g <- mn_meep(d$X, d$Y, d$D, learners = "enet", seed = 5, folds = d$f)
  expect_true(all(is.finite(g$y_hat_oof)))
  t <- mn_meep(d$X, d$Y, d$D, learners = "enet", nuisances = "treatment", seed = 5, folds = d$f)
  expect_true(all(is.finite(t$d_hat_oof)))
})

test_that("S2.3 stacked and mixed sets", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  s <- mn_meep(d$X, d$Y, d$D, learners = c("frf", "bart", "ols"), nuisances = c("outcome", "mu0"),
               seed = 3, folds = d$f)
  w <- s$ensemble_weights$outcome
  expect_identical(names(w), c("frf", "bart", "ols"))
  expect_true(all(w >= 0)); expect_equal(sum(w), 1, tolerance = 1e-12)
  expect_identical(colnames(s$oof_matrix$outcome), c("frf", "bart", "ols"))
  a <- mn_meep(d$X, d$Y, d$D, learners = c("frf", "bart", "boosted_trees", "ares"), ensemble = "average",
               nuisances = "outcome", seed = 3, folds = d$f)
  expect_equal(unname(a$ensemble_weights$outcome), rep(0.25, 4), tolerance = 1e-12)
  alone <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = "outcome", seed = 3, folds = d$f)
  s1 <- mn_meep(d$X, d$Y, d$D, learners = c("bart", "frf"), nuisances = "outcome", seed = 3, folds = d$f)
  s2 <- mn_meep(d$X, d$Y, d$D, learners = c("frf", "bart"), nuisances = "outcome", seed = 3, folds = d$f)
  expect_identical(unname(alone$oof_matrix$outcome[, "frf"]), unname(s1$oof_matrix$outcome[, "frf"]))
  for (nm in c("frf", "bart"))
    expect_identical(unname(s1$oof_matrix$outcome[, nm]), unname(s2$oof_matrix$outcome[, nm]))
})

test_that("S2.4 name resolution", {
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "fr", folds = d$f))
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "bar", folds = d$f))
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "boost", folds = d$f))
  a <- mn_meep(d$X, d$Y, d$D, learners = "frf", nuisances = "outcome", seed = 1, folds = d$f)
  b <- mn_meep(d$X, d$Y, d$D, learners = c("frf", "frf"), nuisances = "outcome", seed = 1, folds = d$f)
  expect_identical(a$y_hat_oof, b$y_hat_oof); expect_identical(a$oof_matrix, b$oof_matrix)
  skip_if_not_installed("dbarts")
  expect_error(mn_meep(d$X, d$Y, d$D, learners = "bart", extra.learners = "BART", folds = d$f),
               "(?s)BART.*bart|bart.*BART", perl = TRUE)
  x <- mn_meep(d$X, d$Y, d$D, learners = "ols", extra.learners = "BART", nuisances = "outcome",
               seed = 4, folds = d$f, bart_args = list(ndpost = 50, nskip = 20))
  expect_true("bart" %in% colnames(x$oof_matrix$outcome))
  y <- mn_meep(d$X, d$Y, d$D, learners = "ols", extra.learners = "BART", nuisances = "outcome",
               seed = 4, folds = d$f, bart_args = list(ndpost = 50, nskip = 20, ntree = 10))
  expect_false(identical(x$oof_matrix$outcome, y$oof_matrix$outcome))
})

test_that("S2.5 tune does not touch the new names", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  for (lr in c("frf", "bart", "boosted_trees", "enet")) {
    yy <- if (lr == "enet") d$Yb else d$Y
    r <- lapply(c("once", "per_fold", "none"), function(tn)
      suppressWarnings(mn_meep(d$X, yy, d$D, learners = lr, seed = 2, folds = d$f, tune = tn,
                               nuisances = c("outcome", "mu0"))))
    expect_identical(oofs(r[[1]]), oofs(r[[3]]), info = lr)
    expect_identical(oofs(r[[2]]), oofs(r[[3]]), info = lr)
    fh <- unlist(lapply(r, function(z) z$frozen_hyperparams))
    expect_false(any(grepl(lr, names(fh))), info = lr)
  }
})

test_that("S2.6 weights rules", {
  expect_error(mn_meep(d$X, d$Yb, d$D, learners = "plda", weights = d$w, folds = d$f))
})
