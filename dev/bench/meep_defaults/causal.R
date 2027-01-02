## Does a better nuisance fit help the effect estimate? Partially linear model, 400 rows, true
## effect 0.5, five folds, residual-on-residual slope. One meep() call per data set fits every
## learner needed; the three stacks are rebuilt from its out-of-fold matrices.
suppressMessages(library(roadrunner)); library(parallel); ns <- asNamespace("roadrunner")
designs <- list(
  smooth = function(n) {
    X <- matrix(runif(n * 10), n)
    D <- sin(pi * X[, 1]) + X[, 2]^2 + .5 * X[, 4] + rnorm(n, sd = .5)
    list(X, D, .5 * D + 2 * sin(pi * X[, 1] * X[, 2]) + 4 * (X[, 3] - .5)^2 + 2 * X[, 4] + rnorm(n))
  },
  linear = function(n) {
    X <- matrix(rnorm(n * 30), n)
    D <- drop(X[, 1:4] %*% c(.6, -.4, .3, .3)) + rnorm(n)
    list(X, D, .5 * D + drop(X[, 1:6] %*% c(.8, -.5, .4, 0, .5, .3)) + rnorm(n))
  },
  steps = function(n) {
    X <- matrix(rnorm(n * 8), n)
    D <- .8 * (X[, 1] > 0) * (X[, 2] > 0) - .5 * (X[, 3] > .5) + rnorm(n, sd = .7)
    list(X, D, .5 * D + 1.5 * (X[, 1] > 0) * (X[, 2] > 0) + (X[, 3] > .5) * X[, 4] + rnorm(n))
  },
  binary = function(n) {
    X <- matrix(rnorm(n * 6), n)
    D <- rbinom(n, 1, plogis(sin(1.5 * X[, 1]) + .4 * X[, 2]^2 - .4 + .5 * X[, 3]))
    list(X, D, .5 * D + 1.5 * sin(1.5 * X[, 1]) + .5 * X[, 2]^2 + .7 * X[, 3] + rnorm(n))
  })
sets <- list(old = c("ares", "krls", "ols", "logreg", "plda"),
             forest_boosting_enet = c("frf", "boosted_trees", "enet"),
             new = c("enet", "ares", "bgam", "frf", "boosted_trees"))
all <- unique(unlist(sets))
grid <- expand.grid(r = 1:80, d = names(designs), stringsAsFactors = FALSE)
grid <- grid[!(grid$d == "binary" & grid$r > 48), ]   # krls is slow on a binary treatment
residual <- function(Z, y, binary) {
  Z <- Z[, colSums(is.finite(Z)) > 0, drop = FALSE]
  p <- ns$.meep_apply_weights(Z, ns$.meep_combine(Z, y, "stack", NULL, NULL))
  if (binary) p <- ns$.meep_apply_calibrator(ns$.meep_isotonic_calibrator(p, y), p)
  y - p
}
one <- function(i) {
  set.seed(1000 + i); n <- 400
  z <- designs[[grid$d[i]]](n); f <- sample(rep_len(1:5, n))
  m <- suppressWarnings(suppressMessages(meep(z[[1]], z[[3]], treatment = z[[2]], folds = f, learners = all,
                                              nuisances = c("outcome", "treatment"), seed = i, nthreads = 1)))
  do.call(rbind, lapply(names(sets), function(s) {
    u <- residual(m$oof_matrix$outcome[, sets[[s]]], z[[3]], FALSE)
    v <- residual(m$oof_matrix$treatment[, sets[[s]]], z[[2]], grid$d[i] == "binary")
    th <- sum(u * v) / sum(v^2); e <- u - th * v
    data.frame(design = grid$d[i], learners = s, estimate = th, se = sqrt(sum(e^2 * v^2)) / sum(v^2))
  }))
}
R <- do.call(rbind, mclapply(seq_len(nrow(grid)), one, mc.cores = 4, mc.preschedule = FALSE))
a <- aggregate(cbind(bias = estimate - .5, rmse = (estimate - .5)^2, coverage = abs(estimate - .5) < 1.96 * se) ~
                 learners + design, R, mean)
a$rmse <- sqrt(a$rmse); print(a, digits = 3)
