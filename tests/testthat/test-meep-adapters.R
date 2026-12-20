# Amendment 1 (leader, from review): user adapter lists keep legacy behaviour whatever their names;
# two documented differences from 0.0.0.9085 are pinned; two messages.
d <- mn_data(150, 3, 81)
# deterministic adapters (no lm), so results do not depend on the BLAS
ad_split <- function() list(fit = function(X, y, family, weights, hp) { s <- X[, 1] > 0; c(mean(y[s]), mean(y[!s])) },
                            predict = function(model, newX, family) ifelse(newX[, 1] > 0, model[1], model[2]))
ad_mean <- function() list(fit = function(X, y, family, weights, hp) mean(y),
                           predict = function(model, newX, family) rep(model, nrow(newX)))
run <- function(L, y, ...) suppressWarnings(roadrunner::meep(d$X, y, treatment = d$D, learners = L, folds = d$f,
                                                           seed = 1, tune = "none", calibrate = "none", ...))

test_that("R1 adapters named like built-in new learners are the user's adapters", {
  for (nm in c("enet", "frf", "bart", "boosted_trees", "tabpfn")) for (y in list(d$Y, d$Yb)) {
    a <- run(setNames(list(ad_split()), nm), y)
    expect_identical(colnames(a$oof_matrix$outcome), nm)
    for (v in c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) expect_true(all(is.finite(a[[v]])), info = paste(nm, v))
    m <- run(setNames(list(ad_split(), ad_mean()), c(nm, "other")), y)
    expect_identical(colnames(m$oof_matrix$outcome), c(nm, "other"))
    expect_true(all(is.finite(m$oof_matrix$outcome)), info = nm)
    expect_true(all(is.finite(m$oof_matrix$mu1)), info = nm)
    # numbers come from the adapter: the split-mean adapter's column is not the global mean
    expect_false(isTRUE(all.equal(m$oof_matrix$outcome[, nm], m$oof_matrix$outcome[, "other"])))
  }
})

test_that("R1 legacy naming rule for adapter lists: ols skipped for binary, logreg/plda for continuous", {
  # a skipped adapter keeps its (all-NA) column and gets weight 0; an applicable one is fitted
  skipped <- function(nm, y) {
    fit <- run(setNames(list(ad_split(), ad_mean()), c(nm, "other")), y)
    m <- fit$oof_matrix$outcome
    list(na = all(is.na(m[, nm])), w = unname(fit$ensemble_weights$outcome[nm]), other_ok = !anyNA(m[, "other"]))
  }
  for (case in list(list("ols", "Yb", TRUE), list("ols", "Y", FALSE), list("logreg", "Y", TRUE), list("logreg", "Yb", FALSE),
                    list("plda", "Y", TRUE), list("plda", "Yb", FALSE), list("zed", "Y", FALSE), list("zed", "Yb", FALSE))) {
    r <- skipped(case[[1]], d[[case[[2]]]])
    expect_identical(r$na, case[[3]], info = paste(case[1:2], collapse = "/"))
    if (case[[3]]) expect_equal(r$w, 0)
    expect_true(r$other_ok)
  }
})

test_that("R2a c('ols','logreg','frf') now fits frf as a third learner", {
  fit <- run(c("ols", "logreg", "frf"), d$Y, frf_args = list(num.trees = 50))
  expect_true("frf" %in% colnames(fit$oof_matrix$outcome))
  expect_true("frf" %in% colnames(fit$oof_matrix$treatment))
  expect_false(anyNA(fit$oof_matrix$outcome[, "frf"]))
  expect_false(anyNA(fit$oof_matrix$treatment[, "frf"]))
  expect_false(anyNA(fit$oof_matrix$outcome[, "ols"]))      # applicable to the continuous outcome
  expect_true(all(is.na(fit$oof_matrix$outcome[, "logreg"])))  # binary-only, skipped
})

test_that("R2b adapters naming seed / nthreads receive them; others are called as before", {
  rec <- new.env(); rec$seed <- list(); rec$nt <- list(); rec$plain <- integer(); rec$pnt <- list()
  a_seed <- list(fit = function(X, y, family, weights, hp, seed) { rec$seed[[length(rec$seed) + 1L]] <- seed; mean(y) },
                 predict = function(model, newX, family) rep(model, nrow(newX)))
  a_nt <- list(fit = function(X, y, family, weights, hp, nthreads) { rec$nt[[length(rec$nt) + 1L]] <- nthreads; mean(y) },
               predict = function(model, newX, family, nthreads) { rec$pnt[[length(rec$pnt) + 1L]] <- nthreads; rep(model, nrow(newX)) })
  a_plain <- list(fit = function(X, y, family, weights, hp) { rec$plain <- c(rec$plain, nargs()); mean(y) },
                  predict = function(model, newX, family) rep(model, nrow(newX)))
  roadrunner::meep(d$X, d$Y, treatment = d$D, learners = list(a_seed = a_seed, a_nt = a_nt, a_plain = a_plain),
                   folds = d$f, seed = 7, nthreads = 2, tune = "none", calibrate = "none")
  expect_gt(length(rec$seed), 0); expect_true(all(vapply(rec$seed, function(z) isTRUE(z == 7), TRUE)))
  expect_gt(length(rec$nt), 0);   expect_true(all(vapply(rec$nt, function(z) isTRUE(z == 2), TRUE)))
  expect_true(all(vapply(rec$pnt, function(z) isTRUE(z == 2), TRUE)))
  expect_gt(length(rec$plain), 0); expect_true(all(rec$plain == 5L))
})

test_that("R3a omit error names the non-native learner (ols), not the external forest", {
  skip_if_not_installed("ranger")
  Xn <- d$X; Xn[sample(nrow(Xn), 10), 1] <- NA
  m <- tryCatch(roadrunner::meep(Xn, d$Y, treatment = d$D, learners = c("frf", "ols"), extra.learners = "forest",
                                 na.action = "omit", folds = d$f, seed = 1), error = function(e) conditionMessage(e))
  expect_type(m, "character")
  expect_match(m, "omit", fixed = TRUE); expect_match(m, "ols", fixed = TRUE)
  non_native <- sub("(?s).*non-native learners \\(([^)]*)\\).*", "\\1", m, perl = TRUE)
  expect_false(grepl("forest", non_native, fixed = TRUE))
})

test_that("R3b enet serves a continuous outcome; a learner that cannot (logreg) gives the informative error", {
  m <- mn_meep(d$X, d$Y, d$D, learners = "enet", nuisances = "outcome", folds = d$f, seed = 1)
  expect_false(anyNA(m$y_hat_oof))
  expect_length(m$fold_failures, 0L)
  m <- tryCatch(mn_meep(d$X, d$Y, d$D, learners = "logreg", nuisances = "outcome", folds = d$f, seed = 1),
                error = function(e) conditionMessage(e))
  expect_match(m, "no applicable learner", fixed = TRUE)
  expect_match(m, "logreg", fixed = TRUE)
  expect_match(m, "binary", fixed = TRUE)
  expect_match(m, "continuous", fixed = TRUE)
})
