# BUG-059 regression test (from the cluster work on meep(), BUG-057).
#
# krls() chooses lambda by the leave-one-out error, computed without refitting as
# c_i / Ginv_ii. When rows come in clusters (repeated measurements, copies), the other rows
# of a cluster inform the held-out prediction of each row: the error is too low and a
# penalty that is too small is chosen. Inside meep(cluster = ) this was the same leak that
# BUG-057 closed for bgam(), plda() and enet().
#
# Fix: krls(cluster = ) leaves whole clusters out. For the rows B of a cluster the
# residuals in the fit without B are (Ginv_BB)^-1 c_B, again without refitting; the search
# minimises the sum of their squares and `$Looe` reports it. meep() passes the clusters of
# the rows of every fit; rr_tune() does the same for the fits it makes.
# Lean (dev/lean/core/RR/Krls/Block.lean): `lco_resid`, `lcoCoef_stat`, `lco_resid_coef`,
# `lco_honest`, `lco_unique`, `lcoLoss_eq_looLoss`, `lco_twist` (weights), `ridge_lco`
# (the Nystrom route); golden `exE`, `exF`, `exG`.

cl_data <- function(G = 30, m = 4, seed = 59, sw = 0.2) {
  set.seed(seed)
  xc <- matrix(rnorm(G * 3), G, 3)
  cl <- rep(seq_len(G), each = m)
  X <- xc[cl, ] + sw * matrix(rnorm(G * m * 3), G * m, 3)
  y <- sin(X[, 1]) + 0.5 * X[, 2] + rnorm(G)[cl] + rnorm(G * m, sd = 0.3)
  list(X = X, y = y, cl = cl, n = G * m, G = G)
}
gk <- function(A, B, sigma)
  exp(-(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B)) / sigma)
# R copy of the block shortcut (`IsLcoResid`): e_B = (Ginv_BB)^-1 c_B
block_resid <- function(K, y, lam, cl) {
  Gi <- solve(K + lam * diag(nrow(K)))
  cc <- as.numeric(Gi %*% y)
  e <- numeric(length(y))
  for (g in unique(cl)) {
    B <- which(cl == g)
    e[B] <- solve(Gi[B, B, drop = FALSE], cc[B])
  }
  e
}
# the refit without each cluster, evaluated on it
refit_resid <- function(K, y, lam, cl, w = rep(1, length(y))) {
  e <- numeric(length(y))
  for (g in unique(cl)) {
    B <- which(cl == g); A <- which(cl != g)
    cA <- solve(diag(w[A]) %*% K[A, A] + lam * diag(length(A)), w[A] * y[A])
    e[B] <- y[B] - K[B, A, drop = FALSE] %*% cA
  }
  e
}

test_that("the block formula is the refit without each cluster, and $Looe adds its squares", {
  d <- cl_data()
  f <- krls(d$X, d$y, cluster = d$cl, sigma = 3, derivative = FALSE, vcov = FALSE)
  expect_identical(f$loo_unit, "cluster")
  Xs <- scale(d$X); ys <- as.numeric(scale(d$y))
  K <- gk(Xs, Xs, 3)
  e_block <- block_resid(K, ys, f$lambda, d$cl)
  e_refit <- refit_resid(K, ys, f$lambda, d$cl)
  expect_equal(e_block, e_refit, tolerance = 1e-9)
  expect_equal(f$Looe, sd(d$y) * sum(e_refit^2), tolerance = 1e-9)
  # the engine's residuals, row by row
  lco <- roadrunner:::.krls_lco_prep(f$V, d$cl)
  expect_equal(roadrunner:::.krls_lco_resid(f$dvals, lco, f$Vty, f$lambda), e_refit,
               tolerance = 1e-9)
  # they are not the leave-one-out residuals, which are smaller here
  loo <- as.numeric(solve(K + f$lambda * diag(d$n), ys)) / diag(solve(K + f$lambda * diag(d$n)))
  expect_gt(sum(e_refit^2), 1.2 * sum(loo^2))
  # a supplied lambda is used as given; $Looe is still the leave-cluster-out sum
  f1 <- krls(d$X, d$y, cluster = d$cl, sigma = 3, lambda = 0.8, derivative = FALSE, vcov = FALSE)
  f0 <- krls(d$X, d$y, sigma = 3, lambda = 0.8, derivative = FALSE, vcov = FALSE)
  expect_identical(f1$coeffs, f0$coeffs)
  expect_identical(f1$fitted, f0$fitted)
  expect_equal(f1$Looe, sd(d$y) * sum(refit_resid(K, ys, 0.8, d$cl)^2), tolerance = 1e-9)
  expect_gt(f1$Looe, f0$Looe)
  # the order of the rows and the labels do not matter
  o <- sample(d$n)
  fo <- krls(d$X[o, ], d$y[o], cluster = paste0("site", d$cl)[o], sigma = 3,
             derivative = FALSE, vcov = FALSE)
  expect_equal(fo$lambda, f$lambda, tolerance = 1e-6)
  expect_equal(fo$Looe, f$Looe, tolerance = 1e-6)
  # unequal clusters, some of one row
  cl2 <- c(rep(1, 7), 2, 3, rep(4:20, length.out = d$n - 9))
  f2 <- krls(d$X, d$y, cluster = cl2, sigma = 3, lambda = 0.5, derivative = FALSE, vcov = FALSE)
  expect_equal(f2$Looe, sd(d$y) * sum(refit_resid(K, ys, 0.5, cl2)^2), tolerance = 1e-9)
})

test_that("the lambda chosen minimises the leave-cluster-out loss", {
  d <- cl_data()
  f <- krls(d$X, d$y, cluster = d$cl, sigma = 3, derivative = FALSE, vcov = FALSE)
  f_row <- krls(d$X, d$y, sigma = 3, derivative = FALSE, vcov = FALSE)
  Xs <- scale(d$X); ys <- as.numeric(scale(d$y)); K <- gk(Xs, Xs, 3)
  loss <- function(lam) sum(block_resid(K, ys, lam, d$cl)^2)
  grid <- exp(seq(log(f$lambda / 50), log(f$lambda * 50), length.out = 81))
  expect_lte(loss(f$lambda), min(vapply(grid, loss, 0)) * (1 + 1e-4))
  # the leave-one-out choice is another, smaller penalty, with a larger loss
  expect_lt(f_row$lambda, f$lambda)
  expect_gt(loss(f_row$lambda), loss(f$lambda))
  # L and U bound the search as without clusters
  fb <- krls(d$X, d$y, cluster = d$cl, sigma = 3, L = 0.05, U = 0.2, derivative = FALSE, vcov = FALSE)
  expect_gte(fb$lambda, 0.05); expect_lte(fb$lambda, 0.2)
})

test_that("one row per cluster is leave-one-out: the fit without `cluster`, bit for bit", {
  d <- cl_data(G = 20, m = 3)
  a <- krls(d$X, d$y)
  b <- krls(d$X, d$y, cluster = sample(d$n))
  a$call <- b$call <- NULL
  expect_identical(a, b)
  an <- krls(d$X, d$y, approx = "nystrom", landmark_seed = 1)
  bn <- krls(d$X, d$y, approx = "nystrom", landmark_seed = 1, cluster = seq_len(d$n))
  an$call <- bn$call <- NULL
  expect_identical(an, bn)
  # `cluster = NULL` is the default
  expect_null(a$loo_unit)
})

test_that("exact copies: leave-one-out interpolates them, leave-cluster-out does not", {
  set.seed(4)
  G <- 40; m <- 5
  xc <- matrix(rnorm(G * 3), G, 3); cl <- rep(seq_len(G), each = m)
  X <- xc[cl, ]
  y <- sin(2 * xc[cl, 1]) + rnorm(G)[cl] + rnorm(G * m, sd = 0.05)
  f_row <- krls(X, y, derivative = FALSE, vcov = FALSE)
  f_cl <- krls(X, y, cluster = cl, derivative = FALSE, vcov = FALSE)
  # with a copy of the held-out row in the fit, a small penalty reproduces its cluster
  expect_lt(f_row$lambda, f_cl$lambda / 20)
  expect_gt(f_row$R2, 0.9)
  expect_lt(f_cl$R2, f_row$R2 - 0.2)
  # new clusters from the same process: the cluster-level choice predicts them better
  set.seed(5)
  Xt <- matrix(rnorm(3000), 1000, 3); ft <- sin(2 * Xt[, 1])
  rmse <- function(f) sqrt(mean((predict(f, Xt)$fit - ft)^2))
  expect_lt(rmse(f_cl), 0.7 * rmse(f_row))
  # the Nystrom route, the same landmarks
  n_row <- krls(X, y, approx = "nystrom", landmarks = seq(1, G * m, by = m))
  n_cl <- krls(X, y, approx = "nystrom", landmarks = seq(1, G * m, by = m), cluster = cl)
  expect_lt(n_row$lambda, n_cl$lambda / 5)
  expect_lt(rmse(n_cl), rmse(n_row))
})

test_that("weights: the squares are weighted, and the block shortcut is the weighted refit", {
  d <- cl_data(G = 24, m = 3, seed = 2)
  set.seed(8); w <- runif(d$n, 0.5, 2)
  f <- krls(d$X, d$y, cluster = d$cl, weights = w, sigma = 3, derivative = FALSE, vcov = FALSE)
  wn <- w / mean(w)
  Xs <- scale(d$X, center = f$std$X_means, scale = f$std$X_sds)
  ys <- (d$y - f$std$y_mean) / f$std$y_sd
  K <- gk(Xs, Xs, 3)
  e <- refit_resid(K, ys, f$lambda, d$cl, wn)
  expect_equal(f$Looe, f$std$y_sd * sum(wn * e^2), tolerance = 1e-8)
  # the engine works on D K D and returns sqrt(w) times the residual (lco_twist)
  lco <- roadrunner:::.krls_lco_prep(f$V, d$cl)
  expect_equal(roadrunner:::.krls_lco_resid(f$dvals, lco, f$Vty, f$lambda), sqrt(wn) * e,
               tolerance = 1e-8)
  loss <- function(lam) sum(wn * refit_resid(K, ys, lam, d$cl, wn)^2)
  grid <- exp(seq(log(f$lambda / 30), log(f$lambda * 30), length.out = 41))
  expect_lte(loss(f$lambda), min(vapply(grid, loss, 0)) * (1 + 1e-4))
})

test_that("the Nystrom route leaves whole clusters out of kernel ridge on C W^-1 C'", {
  d <- cl_data()
  f <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 15, landmark_seed = 2, sigma = 3,
            cluster = d$cl)
  f_row <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 15, landmark_seed = 2, sigma = 3)
  expect_identical(f$loo_unit, "cluster")
  expect_identical(f$landmarks, f_row$landmarks)
  Xs <- scale(d$X); ys <- as.numeric(scale(d$y))
  C <- gk(Xs, f$landmarks, 3); W <- gk(f$landmarks, f$landmarks, 3)
  Kt <- C %*% solve(W, t(C))
  loss <- function(lam) sum(refit_resid(Kt, ys, lam, d$cl)^2)
  expect_equal(f$Looe, sd(d$y) * loss(f$lambda), tolerance = 1e-6)
  # the smoother-matrix form the engine uses (ridge_lco) is the same system
  S <- Kt %*% solve(Kt + f$lambda * diag(d$n)); r <- ys - as.numeric(S %*% ys)
  e_hat <- numeric(d$n)
  for (g in unique(d$cl)) {
    B <- which(d$cl == g)
    e_hat[B] <- solve(diag(length(B)) - S[B, B], r[B])
  }
  expect_equal(e_hat, block_resid(Kt, ys, f$lambda, d$cl), tolerance = 1e-7)
  grid <- exp(seq(log(f$lambda / 30), log(f$lambda * 30), length.out = 41))
  expect_lte(loss(f$lambda), min(vapply(grid, loss, 0)) * (1 + 1e-4))
  expect_lt(f_row$lambda, f$lambda)
  # a supplied lambda: the same fit, $Looe by clusters
  g1 <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 15, landmark_seed = 2, sigma = 3,
             lambda = 0.6, cluster = d$cl)
  g0 <- krls(d$X, d$y, approx = "nystrom", nystrom_m = 15, landmark_seed = 2, sigma = 3,
             lambda = 0.6)
  expect_identical(g1$coeffs, g0$coeffs)
  expect_equal(g1$Looe, sd(d$y) * loss(0.6), tolerance = 1e-6)
})

test_that("lambda.method = 'cv' deals whole clusters into its folds", {
  d <- cl_data(G = 30, m = 4, sw = 0)        # exact copies within clusters
  calls <- list()
  orig <- roadrunner:::.rr_cluster_folds
  testthat::local_mocked_bindings(
    .rr_cluster_folds = function(cluster, nfold, prefix, min_folds = 2L) {
      f <- orig(cluster, nfold, prefix, min_folds)
      calls[[length(calls) + 1L]] <<- list(prefix = prefix, cluster = cluster, fold = f)
      f
    }, .package = "roadrunner")
  grid <- 10^seq(-4, 2, length.out = 13)
  f_cl <- krls(d$X, d$y, lambda.method = "cv", nfold = 5, seed.cv = 1, cluster = d$cl,
               lambda.grid = grid, derivative = FALSE, vcov = FALSE)
  expect_length(calls, 1L)
  expect_identical(calls[[1]]$prefix, "krls")
  expect_true(all(tapply(calls[[1]]$fold, d$cl, function(v) length(unique(v))) == 1L))
  f_row <- krls(d$X, d$y, lambda.method = "cv", nfold = 5, seed.cv = 1,
                lambda.grid = grid, derivative = FALSE, vcov = FALSE)
  expect_length(calls, 1L)
  expect_lt(f_row$lambda, f_cl$lambda)
  expect_lt(min(f_row$cv$mean_mse), 0.5 * min(f_cl$cv$mean_mse))
  # the logistic loss: `cluster` with cross-validation only
  yb <- as.numeric(d$y > median(d$y))
  b <- krls(d$X, yb, loss = "logistic", lambda.method = "cv", nfold = 3, seed.cv = 1,
            cluster = d$cl, derivative = FALSE, vcov = FALSE)
  expect_length(calls, 2L)
  expect_true(all(tapply(calls[[2]]$fold, d$cl, function(v) length(unique(v))) == 1L))
  expect_error(krls(d$X, yb, loss = "logistic", cluster = d$cl, derivative = FALSE, vcov = FALSE),
               "used by lambda.method = 'cv'")
})

test_that("cluster: rows dropped, subsets, ARD, and what is refused", {
  d <- cl_data(G = 20, m = 3)
  Xs <- function(X) scale(X)
  # rows dropped for a missing predictor: the clusters follow their rows
  xn <- d$X; xn[c(3, 17), 2] <- NA
  fo <- suppressWarnings(krls(xn, d$y, cluster = d$cl, sigma = 3, lambda = 0.5,
                              na.action = "omit", derivative = FALSE, vcov = FALSE))
  keep <- -c(3, 17)
  K <- gk(Xs(d$X[keep, ]), Xs(d$X[keep, ]), 3)
  expect_equal(fo$Looe, sd(d$y[keep]) *
                 sum(refit_resid(K, as.numeric(scale(d$y[keep])), 0.5, d$cl[keep])^2),
               tolerance = 1e-9)
  # subset: `cluster` has one value per row of X, like `weights`
  sub <- 7:60
  fs <- krls(d$X, d$y, cluster = d$cl, subset = sub, sigma = 3, derivative = FALSE, vcov = FALSE)
  fd <- krls(d$X[sub, ], d$y[sub], cluster = d$cl[sub], sigma = 3, derivative = FALSE, vcov = FALSE)
  expect_identical(fs$lambda, fd$lambda)
  expect_identical(fs$Looe, fd$Looe)
  # ard = "cheap": both passes leave clusters out
  fa <- krls(d$X, d$y, cluster = d$cl, ard = "cheap")
  expect_identical(fa$loo_unit, "cluster")
  expect_false(identical(fa$lambda, krls(d$X, d$y, ard = "cheap")$lambda))
  # bagging keeps the lambda of the central fit
  fbag <- krls(d$X, d$y, cluster = d$cl, sigma = 3, n.boot = 2, seed.cv = 1,
               derivative = FALSE, vcov = FALSE)
  expect_identical(fbag$boot$replicates[[1]]$lambda, fbag$lambda)
  # refused
  expect_error(krls(d$X, d$y, cluster = d$cl[-1]), "one value per row")
  expect_error(krls(d$X, d$y, cluster = replace(d$cl, 2, NA)), "no missing values")
  expect_error(krls(d$X, d$y, cluster = rep(1, d$n)), "at least two clusters \\(got 1\\)")
  expect_error(krls(d$X, d$y, cluster = d$cl, lambda.method = "gcv"), "leaves no rows out")
  expect_error(krls(d$X, d$y, cluster = d$cl, lambda.method = "mll"), "leaves no rows out")
  expect_error(krls(d$X, d$y, cluster = d$cl[sub], subset = sub), "one value per row")
  # the formula interface
  df <- data.frame(d$X, y = d$y)
  ff <- krls(y ~ X1 + X2 + X3, data = df, cluster = d$cl, sigma = 3, derivative = FALSE, vcov = FALSE)
  expect_equal(ff$lambda, krls(d$X, d$y, cluster = d$cl, sigma = 3, derivative = FALSE,
                               vcov = FALSE)$lambda)
})

# every use of the leave-cluster-out engine while `expr` runs: the cluster codes it was given
record_lco <- function(expr) {
  calls <- list()
  orig <- roadrunner:::.krls_lco_prep
  testthat::local_mocked_bindings(
    .krls_lco_prep = function(V, g) {
      calls[[length(calls) + 1L]] <<- g
      orig(V, g)
    }, .package = "roadrunner")
  value <- force(expr)
  list(value = value, calls = calls)
}

test_that("krls(tune = , cluster = ) hands the clusters to rr_tune(), which hands them to every fit", {
  d <- cl_data(G = 24, m = 4, sw = 0)
  ctl <- rr_tune_control(trials = 3L, folds = 3L, seed = 1L)
  r <- record_lco(krls(d$X, d$y, tune = ctl, cluster = d$cl, derivative = FALSE, vcov = FALSE))
  f <- r$value
  expect_identical(f$loo_unit, "cluster")
  # every fit left whole clusters out: those of its rows (two of three folds, or all)
  sizes <- vapply(r$calls, length, 1L)
  expect_true(all(sizes %in% c(d$n, d$n * 2 / 3)))
  expect_true(d$n %in% sizes)
  for (g in r$calls) expect_true(all(tabulate(g) == 4L))
  # the same through rr_tune() itself
  r2 <- record_lco(rr_tune("krls", d$X, d$y, cluster = d$cl, control = ctl,
                           args = list(derivative = FALSE, vcov = FALSE)))
  expect_identical(r2$value$fit$lambda, f$lambda)
  expect_gt(length(r2$calls), 3L)
  # without clusters the engine is never used
  r0 <- record_lco(krls(d$X, d$y, tune = ctl, derivative = FALSE, vcov = FALSE))
  expect_length(r0$calls, 0L)
  expect_lt(r0$value$lambda, f$lambda)
})

test_that("meep(cluster = ) makes krls leave whole clusters out in every fit", {
  set.seed(5)
  G <- 30; m <- 4; n <- G * m
  cl <- rep(sprintf("c%02d", seq_len(G)), each = m)
  xc <- matrix(rnorm(G * 3), G, 3)
  X <- xc[rep(seq_len(G), each = m), ]
  d <- rep(rep(0:1, each = m), length.out = n)
  y <- X[, 1] + d + rep(rnorm(G), each = m) + rnorm(n, sd = 0.1)
  codes <- function(v) match(v, unique(v))
  for (tn in c("none", "once", "per_fold")) {
    r <- record_lco(meep(X, y, treatment = d, learners = c("ols", "krls"), tune = tn, folds = 3,
                         cluster = cl, seed = 7, final_fit = "eager", ensemble = "average",
                         nuisances = c("outcome", "mu0", "mu1"),
                         tune.control = if (tn != "none") rr_tune_control(trials = 2L, folds = 2L)))
    fit <- r$value
    expect_length(fit$fold_failures, 0L)
    expect_gt(length(r$calls), 3L)
    # the fits of the outer folds and the final fits: the clusters of their rows, in order
    sets <- list(seq_len(n), which(d == 0), which(d == 1))
    for (k in 1:3) sets <- c(sets, list(which(fit$folds != k), which(fit$folds != k & d == 0),
                                        which(fit$folds != k & d == 1)))
    want <- lapply(sets, function(s) codes(cl[s]))
    hit <- vapply(want, function(w) any(vapply(r$calls, identical, NA, w)), NA)
    if (tn == "none") expect_true(all(hit)) else expect_true(any(hit))
    for (g in r$calls) expect_true(all(tabulate(g) == m))      # whole clusters, always
  }
  # without clusters: never; a binomial nuisance (logistic loss) keeps its own rule
  r <- record_lco(meep(X, y, learners = c("ols", "krls"), tune = "none", folds = 3, seed = 7))
  expect_length(r$calls, 0L)
  rb <- record_lco(meep(X, y, treatment = d, learners = c("logreg", "krls"), tune = "none",
                        folds = 3, cluster = cl, seed = 7, nuisances = "treatment"))
  expect_length(rb$calls, 0L)
  expect_length(rb$value$fold_failures, 0L)
  # a criterion that leaves no rows out is left as the user set it
  rg <- record_lco(meep(X, y, learners = c("ols", "krls"), tune = "none", folds = 3, cluster = cl,
                        seed = 7, krls_args = list(lambda.method = "gcv")))
  expect_length(rg$calls, 0L)
  expect_length(rg$value$fold_failures, 0L)
  # the penalty chosen: with the clusters it is far larger (the copies no longer leak)
  specs <- roadrunner:::.meep_learner_specs()
  m_cl <- specs$krls$fit(X, y, "gaussian", NULL, list(cluster = cl))
  m_row <- specs$krls$fit(X, y, "gaussian", NULL, list())
  expect_identical(m_cl$loo_unit, "cluster")
  expect_gt(m_cl$lambda, 10 * m_row$lambda)
})
