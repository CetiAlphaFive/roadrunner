# BUG-057 regression test (left open by BUG-056; from the Lean specification of meep()).
#
# meep(cluster = ) keeps clusters whole in its own folds, but the cross-validation that
# bgam() (of mstop), plda() (of lambda and K) and enet() / lasso / ridge (of lambda) run
# inside their own fit drew its folds over the rows. Rows of one cluster then sat on both
# sides of an inner fold: the held-out loss was too low and the choice went to the most
# flexible fit.
#
# Fix: bgam() and plda() take `cluster` and deal whole clusters into their folds
# (.rr_cluster_folds(), which calls meep's build_folds()); meep() passes the clusters of
# the rows of every fit to them, and gives enet() a `foldid` built the same way.
# Lean (dev/lean/core/RR/Meep/Inner.lean): `subFold`, `subFold_respects`, `card_subFold`,
# `inner_honest_cluster`, `nested_inner_honest`, `inner_cluster_leak`; golden `exL`.

# rows of a cluster are exact copies of each other: a leak is plain to see
dup_data <- function(G = 40, m = 6, p = 4, seed = 1) {
  set.seed(seed)
  xc <- matrix(rnorm(G * p), G, p)
  yc <- 0.3 * xc[, 1] + rnorm(G)
  cl <- rep(seq_len(G), each = m)
  list(x = xc[cl, ], y = yc[cl], yb = as.numeric(yc[cl] > 0), cl = cl, G = G, m = m)
}
whole <- function(fold, cl) all(tapply(fold, cl, function(v) length(unique(v))) == 1L)

test_that("bgam(): folds over the rows leak between copies, folds over clusters do not", {
  d <- dup_data()
  # the folds bgam() draws without `cluster` (the lines of .bgam_cv_mstop) split clusters
  set.seed(1); ord <- sample.int(length(d$y)); rowfold <- integer(length(d$y))
  rowfold[ord] <- rep_len(1:5, length(d$y))
  expect_false(whole(rowfold, d$cl))
  f_row <- bgam(d$x, d$y, seed.cv = 1, nthreads = 1)
  expect_identical(f_row$cv, bgam(d$x, d$y, foldid = rowfold, nthreads = 1)$cv)
  expect_null(f_row$cv$foldid)
  # the copy of a held-out row is in the fitting part: the held-out loss falls to the
  # end of the grid and the largest mstop is chosen
  expect_identical(f_row$mstop, 300L)
  f_cl <- bgam(d$x, d$y, seed.cv = 1, nthreads = 1, cluster = d$cl)
  expect_lt(f_cl$mstop, 100L)
  expect_gt(min(f_cl$cv$cv_loss), 2 * min(f_row$cv$cv_loss))
  # the folds used: constant within clusters, eight clusters each (card_subFold)
  expect_true(whole(f_cl$cv$foldid, d$cl))
  expect_identical(as.integer(table(tapply(f_cl$cv$foldid, d$cl, `[`, 1L))), rep(8L, 5L))
  # the same as handing those folds over
  f_id <- bgam(d$x, d$y, foldid = f_cl$cv$foldid, nthreads = 1)
  expect_identical(f_id$mstop, f_cl$mstop)
  expect_identical(f_id$cv$cv_loss, f_cl$cv$cv_loss)
  expect_identical(f_id$coefficients, f_cl$coefficients)
  # binomial: not stratified, clusters whole
  b_row <- bgam(d$x, d$yb, family = "binomial", seed.cv = 1)
  b_cl <- bgam(d$x, d$yb, family = "binomial", seed.cv = 1, cluster = d$cl)
  expect_identical(b_row$mstop, 300L)
  expect_lt(b_cl$mstop, 100L)
  expect_true(whole(b_cl$cv$foldid, d$cl))
  # labels of any type; the threads do not matter
  f_chr <- bgam(d$x, d$y, seed.cv = 1, nthreads = 2, cluster = paste0("site", d$cl))
  expect_identical(f_chr$cv, f_cl$cv)
  expect_identical(f_chr$coefficients, f_cl$coefficients)
})

test_that("plda(): folds over the rows leak between copies, folds over clusters do not", {
  set.seed(1)
  G <- 40; m <- 6; p <- 30
  xc <- matrix(rnorm(G * p), G, p); ycl <- rep(0:1, G / 2); xc[, 1] <- xc[, 1] + 0.8 * ycl
  cl <- rep(seq_len(G), each = m)
  x <- xc[cl, ]; y <- factor(ycl[cl])
  p_row <- plda(x, y, nthreads = 1)
  p_cl <- plda(x, y, nthreads = 1, cluster = cl)
  expect_null(p_row$cv$foldid)
  expect_true(whole(p_cl$cv$foldid, cl))
  expect_identical(as.integer(table(tapply(p_cl$cv$foldid, cl, `[`, 1L))), rep(8L, 5L))
  # with copies on both sides the error is far too low and a small penalty wins
  expect_lt(min(p_row$cv$errors), 0.5 * min(p_cl$cv$errors))
  expect_lt(p_row$lambda, p_cl$lambda)
  # the error of the cluster folds is that of the same folds handed to the engine
  ref <- roadrunner:::plda_cv_inner_cpp(x, as.integer(y), p_cl$cv$foldid, 5L,
                                        2L, 1L, p_cl$cv$grid, 0, 0L, 100L, 1e-6, 1L)
  expect_equal(as.numeric(ref$err[, 1]) / nrow(x), as.numeric(p_cl$cv$errors))
  p_thr <- plda(x, y, nthreads = 2, cluster = cl)
  expect_identical(p_thr$cv$errors, p_cl$cv$errors)
  expect_identical(p_thr$discrim, p_cl$discrim)
})

test_that("cluster: fewer clusters than folds, rows dropped, and what is refused", {
  d <- dup_data(G = 12, m = 5)
  # three clusters, nfold = 5: every cluster is a fold
  cl3 <- rep(1:3, each = 20)
  f <- bgam(d$x, d$y, cluster = cl3, seed.cv = 2, mstop_max = 50)
  expect_identical(length(unique(f$cv$foldid)), 3L)
  expect_true(whole(f$cv$foldid, cl3))
  # rows dropped for a missing predictor: the clusters follow their rows
  xn <- d$x; xn[c(3, 17), 2] <- NA
  fo <- suppressWarnings(bgam(xn, d$y, cluster = d$cl, seed.cv = 2, na.action = "omit", mstop_max = 50))
  expect_length(fo$cv$foldid, 58L)
  expect_true(whole(fo$cv$foldid, d$cl[-c(3, 17)]))
  yf <- factor(d$yb)
  po <- suppressWarnings(plda(xn, yf, cluster = d$cl, na.action = "omit"))
  expect_true(whole(po$cv$foldid, d$cl[-c(3, 17)]))
  # no cross-validation: `cluster` changes nothing
  a <- bgam(d$x, d$y, mstop = 40); b <- bgam(d$x, d$y, mstop = 40, cluster = d$cl)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  a <- plda(d$x, yf, lambda = 0.1); b <- plda(d$x, yf, lambda = 0.1, cluster = d$cl)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  expect_error(bgam(d$x, d$y, cluster = d$cl, foldid = rep_len(1:3, 60)), "`cluster` or `foldid`, not both")
  expect_error(bgam(d$x, d$y, cluster = d$cl[-1]), "one value per row")
  expect_error(bgam(d$x, d$y, cluster = replace(d$cl, 2, NA)), "no missing values")
  expect_error(bgam(d$x, d$y, cluster = rep(1, 60)), "at least 2 clusters \\(got 1\\)")
  expect_error(bgam(d$x, d$y, cluster = d$cl, tune = TRUE), "give the clusters to rr_tune\\(\\)")
  expect_error(plda(d$x, yf, cluster = d$cl[-1]), "one value per row")
  expect_error(plda(d$x, yf, cluster = rep(1, 60)), "at least 2 clusters \\(got 1\\)")
  expect_error(plda(d$x, yf, cluster = d$cl, tune = TRUE), "give the clusters to rr_tune\\(\\)")
  # a fold that would hold every row of a class
  expect_error(plda(d$x, factor(rep(c("a", "b"), each = 30)), cluster = rep(1:2, each = 30)),
               "holds every row of class")
})

# every call of the inner fold dealer while `expr` runs: who called, with which clusters,
# and the folds it returned
record_inner <- function(expr) {
  calls <- list()
  orig <- roadrunner:::.rr_cluster_folds
  testthat::local_mocked_bindings(
    .rr_cluster_folds = function(cluster, nfold, prefix, min_folds = 2L) {
      f <- orig(cluster, nfold, prefix, min_folds)
      calls[[length(calls) + 1L]] <<- list(prefix = prefix, cluster = cluster, fold = f)
      f
    }, .package = "roadrunner")
  value <- force(expr)
  list(value = value, calls = calls)
}

test_that("meep(cluster = ) gives bgam, plda and enet inner folds that keep clusters whole", {
  set.seed(5)
  G <- 30; m <- 6; n <- G * m
  cl <- rep(sprintf("c%02d", seq_len(G)), each = m)
  xc <- matrix(rnorm(G * 4), G, 4)
  X <- xc[rep(seq_len(G), each = m), ] + matrix(rnorm(n * 4, sd = 0.01), n, 4)
  d <- rbinom(n, 1, plogis(X[, 1]))
  y <- X[, 1] + d + rep(rnorm(G), each = m) + rnorm(n, sd = 0.1)
  L <- c("ols", "logreg", "bgam", "plda", "lasso")
  for (tn in c("per_fold", "none", "once")) {
    r <- record_inner(meep(X, y, treatment = d, learners = L, tune = tn, folds = 3,
                           cluster = cl, seed = 7, final_fit = "eager"))
    fit <- r$value
    expect_length(fit$fold_failures, 0L)
    who <- vapply(r$calls, `[[`, "", "prefix")
    # bgam cross-validates in the folds with "per_fold" and on all rows with "once"; plda
    # in the folds unless its settings are frozen; enet in every fit
    expect_identical(sort(unique(who)),
                     switch(tn, per_fold = c("bgam", "enet", "plda"), none = c("enet", "plda"),
                            once = c("bgam", "enet", "plda")))
    # the row sets a learner can be given: the rows outside an outer fold, those of them
    # in an arm, all rows, an arm
    sets <- list(seq_len(n), which(d == 0), which(d == 1))
    for (k in 1:3) sets <- c(sets, list(which(fit$folds != k), which(fit$folds != k & d == 0),
                                        which(fit$folds != k & d == 1)))
    for (cc in r$calls) {
      # the clusters handed over are those of one of these row sets, in row order
      expect_true(any(vapply(sets, function(s) identical(cl[s], cc$cluster), NA)))
      expect_true(whole(cc$fold, cc$cluster))                        # subFold_respects
      per_fold <- table(tapply(cc$fold, cc$cluster, `[`, 1L))        # card_subFold
      expect_lte(max(per_fold) - min(per_fold), 1L)
    }
    if (tn == "once") {
      # all rows: one call each for bgam (both families) and plda
      expect_identical(sum(who == "bgam"), 2L)
      expect_identical(sum(who == "plda"), 1L)
    } else {
      # the final fits (all rows and the arms) are among the calls: plda for the treatment
      expect_true(any(vapply(r$calls, function(cc) cc$prefix == "plda" && length(cc$cluster) == n, NA)))
    }
  }
  # without clusters the dealer is never called, with rr_tune() neither for bgam and plda
  r <- record_inner(meep(X, y, treatment = d, learners = L, tune = "per_fold", folds = 3, seed = 7))
  expect_length(r$calls, 0L)
  r <- record_inner(suppressWarnings(meep(X, y, learners = c("ols", "bgam"), tune = "per_fold", folds = 3, cluster = cl,
                         seed = 7, tune.control = rr_tune_control(trials = 3L, folds = 2L))))
  expect_length(r$calls, 0L)
  expect_length(r$value$fold_failures, 0L)
})

test_that("meep(): the settings chosen change as they should, and predict() refits with the clusters", {
  d <- dup_data(G = 36, m = 5, seed = 3)
  n <- length(d$y)
  # tune = "once": mstop frozen from all rows. Without the clusters the copies leak.
  f_cl <- meep(d$x, d$y, learners = c("ols", "bgam"), tune = "once", folds = 3, cluster = d$cl, seed = 1)
  f_no <- meep(d$x, d$y, learners = c("ols", "bgam"), tune = "once", folds = 3, seed = 1)
  expect_identical(f_no$frozen_hyperparams$gaussian$bgam$mstop, 300L)
  expect_lt(f_cl$frozen_hyperparams$gaussian$bgam$mstop, 100L)
  # predict(): the refit of plda on all rows cross-validates with the clusters
  tr <- rep(rep(0:1, each = 5), length.out = n)
  fp <- meep(d$x, d$y, treatment = tr, learners = c("logreg", "plda"), tune = "none", folds = 3,
             cluster = d$cl, seed = 1, ensemble = "average", nuisances = "treatment")
  pr <- predict(fp, d$x[1:5, ], nuisance = "treatment")
  expect_true(all(is.finite(pr)))
  refit <- fp$.full_fits[["treatment::plda"]]
  expect_s3_class(refit, "plda")
  expect_true(whole(refit$cv$foldid, d$cl))
  # the user's own folds for bgam win over the clusters
  ff <- meep(d$x, d$y, learners = c("ols", "bgam"), tune = "once", folds = 3, cluster = d$cl, seed = 1,
             bgam_args = list(foldid = rep_len(1:4, n)))
  expect_identical(ff$frozen_hyperparams$gaussian$bgam$mstop,
                   bgam(d$x, d$y, foldid = rep_len(1:4, n))$mstop)
})

test_that("meep(): enet gets a foldid from the clusters, seeded, and leaves the random stream alone", {
  d <- dup_data(G = 30, m = 4, seed = 9)
  n <- length(d$y)
  set.seed(99); before <- .Random.seed
  specs <- roadrunner:::.meep_learner_specs(seed = 4L)
  m1 <- specs$lasso$fit(d$x, d$y, "gaussian", NULL, list(cluster = d$cl))
  expect_identical(.Random.seed, before)
  expect_true(whole(m1$foldid, d$cl))
  expect_identical(m1$nfolds, 5L)
  m2 <- specs$lasso$fit(d$x, d$y, "gaussian", NULL, list(cluster = d$cl))
  expect_identical(m1$foldid, m2$foldid)
  expect_identical(m1$lambda.min, m2$lambda.min)
  # the dealing is build_folds() on the clusters, from the seed
  expect_identical(m1$foldid, roadrunner:::build_folds(n, 5L, cluster = d$cl, seed = 4L))
  # the user's own folds, or no cross-validation, are left as they are
  own <- rep_len(1:3, n)
  specs2 <- roadrunner:::.meep_learner_specs(seed = 4L, enet_args = list(foldid = own))
  expect_identical(specs2$lasso$fit(d$x, d$y, "gaussian", NULL, list(cluster = d$cl))$foldid, own)
  specs3 <- roadrunner:::.meep_learner_specs(seed = 4L, enet_args = list(nfolds = 0, lambda = 0.1))
  expect_null(specs3$ridge$fit(d$x, d$y, "gaussian", NULL, list(cluster = d$cl))$foldid)
  # with copies, row folds choose a smaller penalty than cluster folds
  row <- specs$lasso$fit(d$x, d$y, "gaussian", NULL, list())
  expect_false(whole(row$foldid, d$cl))
  expect_lte(row$lambda.min, m1$lambda.min)
})
