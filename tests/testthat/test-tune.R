tune_data <- function(n = 160L) {
  set.seed(11)
  x <- data.frame(a = rnorm(n), b = rnorm(n), c = runif(n), g = factor(sample(letters[1:3], n, TRUE)))
  y <- x$a * x$b + sin(3 * x$c) + (x$g == "a") + rnorm(n, sd = 0.3)
  list(x = x, y = y, z = factor(ifelse(y > stats::median(y), "yes", "no")),
       m = cut(y, 3, labels = c("lo", "mid", "hi")))
}

test_that("values go to coordinates of the engine and back", {
  sp <- roadrunner:::.tune_as_space(list(a = rr_num(0.01, 10, log = TRUE), b = rr_int(2, 9),
                                         c = rr_cat("x", "y", TRUE), d = c(5, 1, 3),
                                         e = rr_int(1, 1e6, log = TRUE)))
  for (nm in names(sp)) {
    code <- roadrunner:::.tune_code(sp[[nm]])
    v <- switch(nm, a = 0.5, b = 7L, c = "y", d = 3, e = 1234L)
    expect_equal(roadrunner:::.tune_value(sp[[nm]], code, roadrunner:::.tune_unit(sp[[nm]], code, v)), v)
  }
  # whole numbers are equally likely, the ends included
  code <- roadrunner:::.tune_code(rr_int(1, 4))
  u <- roadrunner:::tune_design_cpp(1L, 0L, list(numeric(0)), TRUE, 1, matrix(0, 0, 1))
  expect_true(u >= 0 && u <= 1)
  expect_equal(code$at, c(0.125, 0.375, 0.625, 0.875))
})

test_that("bad options and spaces are refused", {
  expect_error(rr_num(1, 1), "lower < upper")
  expect_error(rr_num(0, 1, log = TRUE), "positive")
  expect_error(rr_int(1, 2.5), "whole")
  expect_error(rr_cat("a"), "two or more")
  expect_error(rr_tune_control("best"), "method")
  expect_error(rr_tune_control(trials = 0), "trials")
  expect_error(rr_tune_control(metric = "r2"), "metric")
  expect_error(rr_tune_control(space = list(1:3)), "name")
  d <- tune_data()
  expect_error(rr_tune("lasso", d$x, d$y), "lambda")
  expect_error(rr_tune("ols", d$x, d$y), "cannot|not a learner")
  expect_error(rr_tune("ares", d$x, d$y, ntrials = 4), "unknown option")
  expect_error(rr_tune("ares", d$x, d$y, space = list(depth = 1:3)), "no argument")
  expect_error(rr_tune("ares", d$x, d$y, args = list(degree = 1), space = list(degree = 1:2)), "both")
  expect_error(rr_tune("ares", d$x, d$y, args = list(autotune = TRUE)), "autotune")
  expect_error(rr_tune("cart", d$x, d$z, metric = "rmse"), "numeric")
  expect_error(rr_tune("ares", d$x, d$y, metric = "auc"), "two classes")
  expect_error(rr_tune("cart", d$x, d$z, weights = rep(1, 160)), "weights")
  expect_error(rr_tune("ares", d$x, replace(d$y, 1, NA)), "missing")
})

test_that("a proposal method finds the minimum of a smooth function", {
  f <- function(u) (u[1] - 0.3)^2 + 2 * (u[2] - 0.7)^2 + c(0.2, 0, 0.4)[u[3] + 1]
  kind <- c(0L, 0L, 3L)
  snap <- rep(list(numeric(0)), 3)
  worst <- c(0.02, 0.002, 0.02)    # TPE, GP, forest
  for (m in 0:2) {
    U <- roadrunner:::tune_design_cpp(10L, kind, snap, TRUE, 1, matrix(0, 0, 3))
    y <- apply(U, 1, f)
    while (length(y) < 50) {
      P <- roadrunner:::tune_propose_cpp(U, y, kind, snap, m, 2L, 1, length(y))
      expect_true(all(P[, 1:2] >= 0 & P[, 1:2] <= 1) && all(P[, 3] %in% 0:2))
      U <- rbind(U, P)
      y <- c(y, apply(P, 1, f))
    }
    expect_lt(min(y), worst[m + 1])
    expect_false(anyDuplicated(U) > 0)
  }
})

test_that("constant and extreme losses do not break the models", {
  snap <- rep(list(numeric(0)), 2)
  U <- roadrunner:::tune_design_cpp(8L, c(0L, 0L), snap, TRUE, 1, matrix(0, 0, 2))
  for (y in list(rep(1, 8), c(rep(0, 7), 1e300), 1:8 * 1e-300, c(-1e12, 1:7)))
    for (m in 0:2)
      expect_true(all(is.finite(roadrunner:::tune_propose_cpp(U, y, c(0L, 0L), snap, m, 3L, 1, 8L))))
})

test_that("every learner is tuned, and improves on or keeps its defaults", {
  d <- tune_data()
  bin <- list(family = "binomial")
  runs <- list(
    list("boosted_trees", d$y, list(iterations = 60)), list("boosted_trees", d$z, list(iterations = 60)),
    list("frf", d$y, list()), list("frf", d$m, list()),
    list("bart", d$y, list(n.samples = 50, n.burn = 30)), list("bart", d$z, c(bin, n.samples = 50, n.burn = 30)),
    list("ares", d$y, list()), list("ares", d$z, bin),
    list("krls", d$y, list()), list("krls", as.numeric(d$z) - 1, list(loss = "logistic")),
    list("bgam", d$y, list()), list("bgam", d$z, bin),
    list("enet", d$y, list()), list("enet", d$z, list()), list("enet", d$m, list()),
    list("plda", d$m, list()), list("cart", d$m, list()), list("cart", d$z, list()),
    list("ferns", d$m, list()))
  for (r in runs) {
    tn <- rr_tune(r[[1]], d$x, r[[2]], args = r[[3]], trials = 6, folds = 3, seed = 2)
    expect_s3_class(tn, "rr_tune")
    expect_length(tn$errors, 0)
    expect_lte(tn$trials$loss[match(tn$value, tn$trials$value)], tn$trials$loss[1])
    expect_equal(tn$trials$status[1], "done")
    p <- if (r[[1]] == "krls") predict(tn, d$x[1:5, ])$fit else predict(tn, d$x[1:5, ])
    expect_false(anyNA(unlist(p)))
    expect_output(print(tn), r[[1]])
  }
})

test_that("the loss of boosted_trees is that of fits made one by one", {
  d <- tune_data()
  fo <- rep_len(1:3, 160)
  a <- list(depth = 3, rsm = 0.8)
  for (y in list(d$y, d$z)) {
    tn <- rr_tune("boosted_trees", d$x, y, args = a, folds = fo, trials = 4, seed = 5, race = FALSE,
                  space = list(learning_rate = c(0.05, 0.2), l2_leaf_reg = c(1, 5)), fit = FALSE)
    row <- tn$trials[3, ]
    H <- sapply(1:3, function(k) {
      f <- boosted_trees(d$x[fo != k, ], y[fo != k], depth = 3, rsm = 0.8, iterations = 2000,
                         learning_rate = row$learning_rate, l2_leaf_reg = row$l2_leaf_reg,
                         max_ctr_complexity = 4, eval_set = list(d$x[fo == k, ], y[fo == k]),
                         early_stopping_rounds = 50, seed = 5)
      h <- f$eval_metric
      c(h, rep(h[length(h)], 2000 - length(h)))
    })
    if (is.numeric(y)) H <- H^2
    expect_equal(row$loss, min(H %*% tabulate(fo) / 160), tolerance = 1e-12)
  }
})

test_that("the loss of bart is that of fits made one by one", {
  d <- tune_data()
  fo <- rep_len(1:2, 160)
  tn <- rr_tune("bart", d$x, d$y, args = list(n.samples = 40, n.burn = 20, n.chains = 2), folds = fo,
                space = list(k = c(1, 3), n.trees = c(20, 40)), seed = 9, fit = FALSE)
  row <- tn$trials[2, ]
  e <- sapply(1:2, function(k) {
    f <- bart(d$x[fo != k, ], d$y[fo != k], n.samples = 40, n.burn = 20, n.chains = 2, k = row$k,
              n.trees = row$n.trees, seed = 9)
    mean((predict(f, d$x[fo == k, ]) - d$y[fo == k])^2)
  })
  expect_equal(row$loss, mean(e), tolerance = 1e-12)
})

test_that("whole-data losses match their definition", {
  d <- tune_data(100)
  x <- as.matrix(d$x[1:3])
  tn <- rr_tune("krls", x, d$y, trials = 3, seed = 1, fit = FALSE)
  f <- krls(x, d$y, sigma = tn$trials$sigma[2], derivative = FALSE, vcov = FALSE)
  loo <- vapply(1:100, function(i) {     # leave-one-out by hand, with y scaled on all rows
    K <- f$K[-i, -i]
    ys <- (d$y - mean(d$y)) / sd(d$y)
    a <- solve(K + diag(f$lambda, 99), ys[-i])
    (ys[i] - sum(f$K[i, -i] * a))^2 * var(d$y)
  }, 1)
  expect_equal(tn$trials$loss[2], mean(loo), tolerance = 1e-6)

  tn <- rr_tune("frf", d$x, d$z, trials = 3, seed = 1, fit = FALSE)
  t2 <- tn$trials[2, ]
  f <- frf(x = d$x, y = d$z, probability = TRUE, num.trees = 250, mtry = t2$mtry, splitrule = t2$splitrule,
           min.node.size = t2$min.node.size, sample.fraction = t2$sample.fraction, seed = 1)
  expect_equal(t2$value, mean((f$probabilities[, "yes"] - (d$z == "yes"))^2))
})

test_that("the result does not depend on threads or R's generator", {
  d <- tune_data()
  go <- function(l, y, th, ...) {
    tn <- rr_tune(l, d$x, y, args = stats::setNames(list(th), if (l == "frf") "num.threads" else "nthreads"),
                  trials = 9, seed = 4, fit = FALSE, ...)
    tn$trials[names(tn$trials) != "seconds"]
  }
  set.seed(1)
  s0 <- .Random.seed
  for (l in c("boosted_trees", "frf", "bart", "ares", "krls")) {
    a <- go(l, d$y, 1L)
    set.seed(NULL)
    expect_identical(a, go(l, d$y, 3L))
  }
  assign(".Random.seed", s0, envir = globalenv())
  for (l in c("boosted_trees", "frf", "bart", "cart")) {
    rr_tune(l, d$x, if (l == "cart") d$z else d$y, trials = 2, seed = 4, fit = FALSE)
    expect_identical(.Random.seed, s0)
  }
})

test_that("supplied arguments stay fixed in the fitters, formula or not", {
  d <- tune_data()
  ct <- rr_tune_control(trials = 5, folds = 3, seed = 3)
  d$x$g <- as.integer(d$x$g)
  f <- ares(d$x, d$y, degree = 2, tune = ct)
  expect_s3_class(f, "ares")
  expect_equal(f$degree, 2)
  expect_false("degree" %in% names(f$tuning$best))
  df <- data.frame(d$x, y = d$y, z = d$z)
  f2 <- ares(y ~ a + b + c + g, data = df, degree = 2, tune = ct)
  expect_equal(f2$tuning$best, f$tuning$best)
  expect_equal(predict(f2, df[1:4, ]), predict(f, d$x[1:4, ]))
  # the same fit as with the settings given
  g <- do.call(ares, c(list(d$x, d$y, degree = 2), f$tuning$best))
  expect_equal(predict(g, d$x), predict(f, d$x))
  b <- boosted_trees(z ~ a + b + c + g, data = df, iterations = 30, tune = ct)
  expect_equal(b$iterations, 30)
  expect_equal(b$learning_rate, b$tuning$best$learning_rate)
  expect_s3_class(predict(b, df, type = "class"), "factor")
  r <- frf(z ~ a + b + c + g, data = df, mtry = 2, tune = ct)
  expect_equal(r$mtry, 2)
  expect_equal(r$num.trees, 500)
  expect_equal(r$min.node.size, r$tuning$best$min.node.size)
  for (h in list(cart(z ~ a + b + c, df, tune = ct), ferns(z ~ a + b + c, df, tune = ct),
                 plda(z ~ a + b + c, df, tune = ct), enet(z ~ a + b + c, df, tune = ct),
                 bgam(y ~ a + b + c, df, tune = ct), krls(y ~ a + b + c, df, tune = ct),
                 bart(y ~ a + b + c, df, n.samples = 30, tune = ct))) {
    expect_s3_class(h$tuning, "rr_tune")
    expect_true(is.call(h$call))
    expect_lt(object.size(h$call), 10000)
  }
  expect_message(l <- ridge(d$x, d$y, tune = TRUE, squares = FALSE, interactions = FALSE), "fixed")
  expect_null(l$tuning)
  expect_null(ares(d$x, d$y, tune = FALSE)$tuning)
  expect_error(ares(d$x, d$y, tune = "warp"), "tune")
})

test_that("each method runs; grid covers the grid; small spaces are searched completely", {
  d <- tune_data()
  for (m in c("random", "sobol", "tpe", "gp", "forest", "hyperband")) {
    tn <- rr_tune("cart", d$x, d$z, method = m, trials = 12, folds = 3, seed = 1)
    expect_equal(tn$method, m)
    if (m != "hyperband") expect_equal(nrow(tn$trials), 12)
  }
  tn <- rr_tune("cart", d$x, d$z, method = "grid", grid.levels = c(cp = 4, maxdepth = 2), folds = 3, seed = 1)
  expect_equal(nrow(tn$trials) - 1, 4 * 2 * 3)
  tn <- rr_tune("cart", d$x, d$z, space = list(cp = c(0.01, 0.05), maxdepth = 1:4), seed = 1, race = FALSE)
  expect_equal(tn$method, "grid")
  expect_equal(nrow(unique(tn$trials[c("cp", "maxdepth")])), 8)
  expect_equal(nrow(tn$trials), 8)
})

test_that("hyperband uses shares of the rows and picks a setting scored on all of them", {
  d <- tune_data(2500)
  for (l in list(list("cart", d$z), list("frf", d$y))) {
    tn <- rr_tune(l[[1]], d$x, l[[2]], method = "hyperband", trials = 12, folds = 3, seed = 1,
                  args = if (l[[1]] == "frf") list(num.trees = 30) else list())
    expect_true(any(tn$trials$rows < 0.2))
    best <- tn$trials[match(tn$value, tn$trials$value), ]
    expect_equal(best$rows, 1)
    expect_equal(best$status, "done")
  }
})

test_that("clusters stay together, given folds are used, weights count", {
  d <- tune_data()
  cl <- rep(1:20, each = 8)
  tn <- rr_tune("ares", d$x, d$y, cluster = cl, trials = 3, seed = 1)
  expect_true(all(tapply(tn$folds, cl, function(v) length(unique(v))) == 1))
  tn <- rr_tune("frf", d$x, d$y, cluster = cl, trials = 3, seed = 1)
  expect_length(tn$folds, 160)
  fo <- rep(c("u", "v", "w", "v"), 40)
  tn <- rr_tune("cart", d$x, d$z, folds = fo, trials = 2, seed = 1)
  expect_equal(tn$folds, as.integer(factor(fo)))
  w <- rep(c(1, 5), 80)
  tn <- rr_tune("ares", d$x, d$y, folds = rep(1:2, each = 80), weights = w, trials = 2, seed = 1)
  e <- sapply(1:2, function(k) {
    tr <- rep(1:2, each = 80) != k
    f <- ares(d$x[tr, ], d$y[tr], weights = w[tr], degree = tn$trials$degree[1],
              penalty = tn$trials$penalty[1], nk = tn$trials$nk[1])
    weighted.mean((predict(f, d$x[!tr, ]) - d$y[!tr])^2, w[!tr])
  })
  expect_equal(tn$trials$loss[1], mean(e))
})

test_that("failures are recorded, and an all-failing search says why", {
  d <- tune_data()
  l <- list(fit = function(x, y, weights, k) if (k > 2) stop("k too big") else mean(y) + k,
            predict = function(object, newdata) rep(object, nrow(newdata)))
  tn <- rr_tune(l, d$x, d$y, space = list(k = 1:6), seed = 1)
  expect_equal(sort(unique(tn$trials$k[tn$trials$status == "failed"])), 3:6)
  expect_true(all(tn$errors == "k too big"))
  expect_true(tn$best$k <= 2)
  expect_equal(predict(tn, d$x[1:2, ]), rep(mean(d$y) + tn$best$k, 2))
  expect_error(rr_tune(l, d$x, d$y, space = list(k = 3:6), seed = 1), "k too big")
})

test_that("metrics agree with their definitions", {
  y <- c(0, 0, 1, 1, 1)
  p <- c(0.2, 0.6, 0.6, 0.7, 0.9)
  w <- rep(1, 5)
  m <- function(nm, task) roadrunner:::.tune_metric(nm, task, "logloss")
  expect_equal(m("auc", "bin")$loss(y, p, w), 1 - 5.5 / 6)
  expect_equal(m("logloss", "bin")$loss(y, p, w), -mean(log(ifelse(y == 1, p, 1 - p))))
  expect_equal(m("brier", "bin")$loss(y, p, w), mean((y - p)^2))
  expect_equal(m("error", "bin")$loss(y, p, w), 0.2)
  P <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6))
  expect_equal(m("error", "multi")$loss(c(1, 2), P, c(1, 3)), 0.75)
  expect_equal(m("brier", "multi")$loss(1:2, P, 1:2), (0.14 + 2 * (0.01 + 0.49 + 0.36)) / 3)
  expect_equal(m(function(y, p, w) 3, "bin")$loss(y, p, w), 3)
  d <- tune_data()
  tn <- rr_tune("ares", d$x, d$y, trials = 2, seed = 1, metric = function(y, p, w) mean(abs(y - p)))
  t2 <- rr_tune("ares", d$x, d$y, trials = 2, seed = 1, metric = "mae")
  expect_equal(tn$trials$loss, t2$trials$loss)
})

test_that("meep tunes every learner that has settings, per family", {
  d <- tune_data(200)
  set.seed(2)
  tr <- rbinom(200, 1, plogis(d$x$a))
  lr <- c("ares", "enet", "frf", "boosted_trees", "bart", "plda", "ols", "logreg", "lasso", "krls", "bgam")
  ct <- rr_tune_control(trials = 3, folds = 3, space = list(ares = list(degree = 1:2)))
  m <- meep(d$x, d$y, tr, folds = 2, learners = lr, seed = 1, tune.control = ct,
            boosted_trees_args = list(iterations = 20), bart_args = list(n.samples = 20, n.burn = 10),
            frf_args = list(num.trees = 50, mtry = 2))
  expect_null(m$fold_failures[["x"]])
  expect_length(m$fold_failures, 0)
  expect_setequal(names(m$tuning$gaussian), setdiff(lr, c("plda", "ols", "logreg", "lasso")))
  expect_setequal(names(m$tuning$binomial), setdiff(lr, c("ols", "logreg", "lasso")))
  expect_equal(names(m$tuning$gaussian$ares$space), "degree")
  expect_false("mtry" %in% names(m$tuning$binomial$frf$best))
  expect_equal(m$frozen_hyperparams$gaussian$frf, m$tuning$gaussian$frf$best)
  expect_true(all(is.finite(m$y_hat_oof)) && all(is.finite(m$d_hat_oof)))
  # the frozen settings are the ones the learner is fitted with
  te <- m$folds == 1
  f <- do.call(ares, c(list(d$x[!te, ], d$y[!te], encoding_spec = list(g = "means"), nthreads = 1),
                       m$frozen_hyperparams$gaussian$ares))
  expect_equal(unname(m$oof_matrix$outcome[te, "ares"]), as.numeric(predict(f, d$x[te, ])))
  expect_true(all(is.finite(predict(m, d$x[1:3, ]))))
  # the same again: meep's seed governs the search
  m2 <- meep(d$x, d$y, tr, folds = 2, learners = "frf", seed = 1, tune.control = ct,
             frf_args = list(num.trees = 50, mtry = 2))
  expect_equal(m2$tuning$gaussian$frf$best, m$tuning$gaussian$frf$best)
})

test_that("meep tunes per fold with clusters, and refuses what it cannot do", {
  d <- tune_data(150)
  cl <- rep(1:30, 5)
  ct <- rr_tune_control("random", trials = 3, folds = 3)
  m <- meep(d$x, d$y, folds = 2, learners = c("ares", "frf"), tune = "per_fold", cluster = cl, seed = 1,
            tune.control = ct, frf_args = list(num.trees = 30), final_fit = "eager")
  expect_length(m$fold_failures, 0)
  expect_true(all(is.finite(predict(m, d$x[1:3, ]))))
  expect_error(meep(d$x, d$y, tune = "none", tune.control = TRUE), "none")
  expect_error(meep(d$x, d$y, tune.control = rr_tune_control(space = list(degree = 1:2))), "learner")
  expect_error(meep(d$x, d$y, tune.control = rr_tune_control(folds = rep(1:2, 75))), "number")
  # `autotune` in ares_args is dropped: meep's own `tune` decides
  expect_silent(meep(d$x, d$y, learners = c("ares", "ols"), folds = 2, ares_args = list(autotune = TRUE),
                     tune.control = ct, seed = 1))
})

test_that("print.rr_tune_control() shows the search space, also by learner", {
  expect_output(print(rr_tune_control(space = list(ares = list(degree = 1:2), frf = list(mtry = 1:3)))),
                "search spaces for ares, frf")
  expect_output(print(rr_tune_control(space = list(degree = 1:2, penalty = rr_num(1, 6)))),
                "degree: one of 1, 2.*penalty: number from 1 to 6")
})

# ---- validation sets ----------------------------------------------------------------

vd <- local({
  set.seed(11)
  n <- 240
  x <- data.frame(a = rnorm(n), b = rnorm(n), g = factor(sample(letters[1:3], n, TRUE)))
  m <- sin(2 * x$a) + x$b * (x$g == "a")
  list(x = x, y = m + rnorm(n, sd = 0.3), cl = factor(ifelse(m + rnorm(n) > 0.2, "yes", "no")),
       v = seq_len(n) %in% sample(n, 60), n = n)
})

test_that("a validation set scores a trial as one fit on the other rows does", {
  v <- vd$v
  r <- rr_tune("ares", vd$x, vd$y, trials = 6, validation = v, seed = 1)
  expect_true(all(r$trials$folds == 1L))
  p <- r$trials[3L, ]
  f <- ares(vd$x[!v, ], vd$y[!v], degree = p$degree, penalty = p$penalty, nk = p$nk)
  expect_equal(p$loss, mean((predict(f, vd$x[v, ]) - vd$y[v])^2), tolerance = 1e-3)
  expect_equal(r$validation, list(which(v)))
  # the final fit uses all rows, or only the others
  all <- do.call(ares, c(list(vd$x, vd$y), r$best))
  expect_equal(predict(r, vd$x), predict(all, vd$x))
  r2 <- rr_tune("ares", vd$x, vd$y, trials = 6, validation = v, refit = FALSE, seed = 1)
  expect_equal(r2$best, r$best)
  expect_equal(predict(r2, vd$x), predict(do.call(ares, c(list(vd$x[!v, ], vd$y[!v]), r$best)), vd$x))
  # a set of its own is the same search, and stays out of the fit
  r3 <- rr_tune("ares", vd$x[!v, ], vd$y[!v], trials = 6, seed = 1,
                validation = list(vd$x[v, c("g", "b", "a")], vd$y[v]))
  expect_equal(r3$trials$loss, r$trials$loss)
  expect_equal(predict(r3, vd$x), predict(r2, vd$x))
  expect_output(print(r3), "a validation set of 60 rows")
})

test_that("the validation set chooses rounds and lambda", {
  v <- vd$v
  tr <- !v
  r <- rr_tune("bgam", vd$x, vd$y, trials = 1, validation = v, refit = FALSE, seed = 1)
  loss <- function(m) mean((predict(bgam(vd$x[tr, ], vd$y[tr], mstop = m), vd$x[v, ]) - vd$y[v])^2)
  expect_lt(loss(r$best$mstop), min(loss(10L), loss(r$best$mstop + 300L)) + 1e-3)
  e <- rr_tune("enet", vd$x, vd$y, args = list(alpha = 1), trials = 1, validation = v,
               space = list(nlambda = c(50, 100)), refit = FALSE, seed = 1)
  f <- enet(vd$x[tr, ], vd$y[tr], alpha = 1, nfolds = 0, nlambda = e$best$nlambda)
  ls <- vapply(f$lambda, function(s) mean((predict(f, vd$x[v, ], s = s) - vd$y[v])^2), 1)
  expect_equal(min(e$trials$loss), min(ls), tolerance = 1e-6)
  expect_equal(e$best$lambda, f$lambda[which.min(ls)])
})

test_that("boosted_trees() tunes on its eval_set", {
  v <- vd$v
  ev <- list(vd$x[v, ], vd$y[v])
  ctl <- rr_tune_control(trials = 5, seed = 3)
  f <- boosted_trees(vd$x[!v, ], vd$y[!v], eval_set = ev, seed = 3, tune = ctl)
  expect_match(f$tuning$folds, "60 rows")
  mse <- mean((predict(f, vd$x[v, ]) - vd$y[v])^2)
  expect_equal(mse, min(f$tuning$trials$loss), tolerance = 1e-6)
  # the first trial is the fit without tuning
  f0 <- boosted_trees(vd$x[!v, ], vd$y[!v], eval_set = ev, seed = 3, early_stopping_rounds = 50)
  expect_equal(f$tuning$trials$loss[1L], mean((predict(f0, vd$x[v, ]) - vd$y[v])^2), tolerance = 1e-3)
  # iterations is an upper limit with an eval_set
  g <- boosted_trees(vd$x[!v, ], vd$y[!v], eval_set = ev, iterations = 40, seed = 3, tune = ctl)
  expect_lte(g$tuning$best$iterations, 40)
  expect_error(boosted_trees(vd$x, vd$y, eval_set = ev, tune = rr_tune_control(validation = 0.2)), "not both")
  expect_error(boosted_trees(vd$x, vd$y, eval_set = ev, tune = rr_tune_control(repeats = 2)), "eval_set")
})

test_that("a random validation set keeps proportions and clusters", {
  w <- rr_tune("cart", vd$x, vd$cl, trials = 3, validation = 0.25, seed = 5)$validation[[1L]]
  expect_equal(length(w), 60, tolerance = 0.02)
  expect_equal(mean(vd$cl[w] == "yes"), mean(vd$cl == "yes"), tolerance = 0.05)
  id <- rep(1:40, each = 6)
  w <- rr_tune("cart", vd$x, vd$cl, trials = 3, validation = 0.25, cluster = id, seed = 5)$validation[[1L]]
  expect_equal(length(intersect(id[w], id[-w])), 0)
  expect_equal(length(w), 60)
  r <- rr_tune("cart", vd$x, vd$cl, trials = 3, validation = TRUE, repeats = 3, race = FALSE, seed = 5)
  expect_length(unique(r$validation), 3)
  expect_equal(lengths(r$validation), rep(48L, 3), tolerance = 0.05)
  expect_true(all(r$trials$folds == 3L))
  s <- .Random.seed
  a <- frf(x = vd$x, y = vd$cl, tune = rr_tune_control(trials = 4, validation = 0.2, seed = 2), num.threads = 1)
  b <- frf(x = vd$x, y = vd$cl, tune = rr_tune_control(trials = 4, validation = 0.2, seed = 2), num.threads = 2)
  expect_identical(a$tuning$trials$loss, b$tuning$trials$loss)
  expect_identical(s, .Random.seed)
})

test_that("weights of a validation set enter the loss", {
  v <- vd$v
  w <- seq_len(60) / 60
  r <- rr_tune("ares", vd$x[!v, ], vd$y[!v], trials = 1, space = list(degree = 1:2), seed = 1,
               validation = list(x = vd$x[v, ], y = vd$y[v], weights = w))
  f <- ares(vd$x[!v, ], vd$y[!v])
  expect_equal(r$trials$loss[1L], weighted.mean((predict(f, vd$x[v, ]) - vd$y[v])^2, w), tolerance = 1e-6)
})

test_that("validation is checked", {
  expect_error(rr_tune_control(validation = 2), "share")
  expect_error(rr_tune_control(validation = c(TRUE, TRUE)), "share")
  expect_error(rr_tune_control(validation = 0.2, folds = 3), "not both")
  expect_error(rr_tune_control(validation = vd$v, repeats = 2), "repeats")
  expect_error(rr_tune_control(refit = FALSE), "validation")
  expect_null(rr_tune_control(validation = FALSE)$validation)
  expect_output(print(rr_tune_control(validation = 0.2)), "validation on 20% of the rows")
  tn <- function(v, y = vd$y) rr_tune("ares", vd$x, y, trials = 2, validation = v, seed = 1)
  expect_error(tn(c(TRUE, FALSE)), "one value per row")
  expect_error(tn(list(vd$x[1:2], vd$y)), "lacks column")
  expect_error(tn(list(vd$x, vd$y[1:3])), "one value per row")
  expect_error(tn(list(vd$x, as.character(vd$y))), "another type")
  expect_error(tn(list(transform(vd$x, a = "k"), vd$y)), "column a")
  expect_error(rr_tune("cart", vd$x, vd$cl, trials = 2, validation = list(vd$x, rep("maybe", vd$n))),
               "class that y lacks")
})

test_that("meep() tunes on a validation share", {
  D <- as.integer(vd$cl == "yes")
  m <- suppressWarnings(meep(vd$x[1:2], vd$y, treatment = D, learners = "ares", folds = 2, seed = 1,
                             tune.control = rr_tune_control(trials = 4, validation = 0.25)))
  expect_match(m$tuning$gaussian$ares$folds, "validation set of 60")
  expect_error(meep(vd$x[1:2], vd$y, learners = "ares", tune.control = rr_tune_control(validation = vd$v)),
               "share")
})

test_that("the enet loss on a validation set is that of the returned fit", {
  set.seed(1)
  x <- matrix(rnorm(900), 300)
  y <- x[, 1] + rnorm(300)
  v <- rep(c(TRUE, FALSE, FALSE, FALSE), 75)
  r <- rr_tune("enet", x, y, validation = v, refit = FALSE, trials = 2, seed = 1)
  expect_equal(r$value, sqrt(mean((predict(r, x[v, ]) - y[v])^2)), tolerance = 1e-4)
  y3 <- cut(y, 3, labels = c("a", "b", "c"))
  r <- rr_tune("enet", x, y3, validation = v, refit = FALSE, trials = 2, seed = 1)
  p <- matrix(predict(r, x[v, ], type = "response"), 75)
  expect_equal(r$value, -mean(log(p[cbind(1:75, as.integer(y3[v]))])), tolerance = 1e-3)
})

test_that("with refit = TRUE the final fit also learns from a separate set", {
  v <- vd$v
  o <- c(which(!v), which(v))
  w <- rep(c(1, 2), length.out = vd$n)
  r <- rr_tune("ares", vd$x[!v, ], vd$y[!v], weights = w[!v], trials = 2, seed = 1, refit = TRUE,
               validation = list(x = vd$x[v, ], y = vd$y[v], weights = w[v]))
  f <- do.call(ares, c(list(vd$x[o, ], vd$y[o], weights = w[o]), r$best))
  expect_equal(as.numeric(predict(r, vd$x)), as.numeric(predict(f, vd$x)))
  expect_error(rr_tune("ares", vd$x[!v, ], vd$y[!v], trials = 2,
                       validation = list(x = vd$x[v, ], y = vd$y[v], weights = -w[v])), "non-negative")
})

test_that("a separate set may be a data frame, matched by column name and type", {
  set.seed(3)
  d <- data.frame(a = rnorm(120), g = factor(sample(c("u", "v", "w"), 120, TRUE)))
  y <- d$a + (d$g == "u") + rnorm(120, sd = 0.2)
  tr <- 1:90
  tn <- function(v, x = d[tr, ], yv = y[-tr])
    rr_tune("ares", x, y[tr], trials = 2, seed = 1, validation = list(v, yv))
  r <- tn(d[-tr, 2:1])
  expect_equal(r$value, sqrt(mean((predict(r, d[-tr, ]) - y[-tr])^2)))
  expect_equal(tn(d[-tr, ], yv = data.frame(y = y[-tr]))$value, r$value)
  expect_equal(tn(d[-tr, ], yv = matrix(y[-tr]))$value, r$value)
  expect_error(tn(d[-tr, "a", drop = FALSE]), "lacks column")
  expect_error(tn(transform(d[-tr, ], g = as.integer(g))), "category in x and a number")
  expect_error(tn(d$a[-tr]), "matrix or data frame")
  expect_error(tn(d[0, ], yv = numeric()), "no rows")
  m <- unname(cbind(d$a, rnorm(120)))
  expect_error(tn(m[-tr, 1, drop = FALSE], x = m[tr, ]), "has 1 columns, x has 2")
  expect_equal(tn(as.data.frame(m[-tr, ]), x = m[tr, ])$value, tn(m[-tr, ], x = m[tr, ])$value)
})

test_that("a control says which validation set it uses, and eval_set rules out folds", {
  expect_output(print(rr_tune_control(validation = vd$v)), "validation on 60 of the rows")
  expect_output(print(rr_tune_control(validation = list(vd$x, vd$y))), paste("validation on", vd$n, "separate rows"))
  expect_error(boosted_trees(vd$x, vd$y, eval_set = list(vd$x, vd$y), tune = rr_tune_control(repeats = 2)),
               "folds")
  expect_error(rr_tune("cart", vd$x, vd$cl, trials = 2, validation = 0.2, cluster = rep(1, vd$n)), "two clusters")
})

test_that("ares() trials that share a forward pass score as separate fits do", {
  d <- tune_data(160)
  grid <- list(degree = 1:2, penalty = c(1, 3), nk = c(9, 15, 41))
  run <- function(y, fam, ...) {
    r <- rr_tune("ares", d$x, y, list(family = fam),
                 control = rr_tune_control("grid", folds = 3, seed = 4, space = c(grid, list(...))))$trials
    if (!is.null(r$thresh)) r <- r[r$thresh == 0.001, ]
    r[order(r$degree, r$penalty, r$nk), ]
  }
  for (fam in c("gaussian", "binomial", "poisson")) {
    y <- switch(fam, gaussian = d$y, binomial = as.numeric(d$y > 0), poisson = round(exp(d$y / sd(d$y))))
    s <- run(y, fam)
    a <- run(y, fam, thresh = c(0.001, 0.002))       # `thresh` makes every trial a fit of its own
    a <- a[match(paste(s$degree, s$penalty, s$nk), paste(a$degree, a$penalty, a$nk)), ]
    done <- s$status == "done" & a$status %in% "done"
    expect_gt(sum(done), 5)
    expect_equal(s$value[done], a$value[done], tolerance = 1e-8)
  }
})

test_that("ares() keeps its defaults when the gain of a trial rests on one fold", {
  rests <- roadrunner:::.tune_rests_on_one
  expect_true(rests(c(5, -0.1, 0, 0, -0.2)))
  expect_false(rests(c(5, 0.2, 0.1, 0, -0.1)))
  set.seed(3)
  x <- matrix(rnorm(80 * 4), 80)
  kept <- vapply(1:12, function(i) {
    r <- rr_tune("ares", x, rnorm(80), control = rr_tune_control(seed = i))
    if (isTRUE(r$kept_defaults)) {
      expect_equal(r$value, r$default_value)
      expect_output(print(r), "defaults are kept")
    }
    isTRUE(r$kept_defaults)
  }, NA)
  expect_true(any(kept))
})

test_that("krls() tunes a width for each column", {
  set.seed(8)
  x <- matrix(rnorm(150 * 6), 150)
  y <- sin(2 * x[, 1]) + 0.5 * x[, 2] + rnorm(150, sd = 0.2)
  f <- krls(x, y, tune = rr_tune_control(trials = 12, seed = 1), derivative = FALSE, vcov = FALSE)
  expect_true("ard.alpha" %in% names(f$tuning$trials))
  expect_identical(f$tuning$best$ard, "cheap")
  expect_gt(length(unique(f$sigma_vec)), 1)
  # the settings found give the same fit on their own
  g <- do.call(krls, c(list(x, y, derivative = FALSE, vcov = FALSE), f$tuning$best))
  expect_equal(g$fitted, f$fitted)
  # no widths to scale with a single column, or when `ard` is given
  one <- rr_tune_space("krls", x[, 1, drop = FALSE], y)
  expect_false("ard.alpha" %in% names(one))
  expect_false("ard.alpha" %in% names(rr_tune_space("krls", x, y, list(ard = "none"))))
  expect_equal(krls(x, y, ard = "cheap", ard.alpha = 0)$fitted, krls(x, y)$fitted)
})

test_that("krls() takes the widest of the kernels that score alike", {
  L <- roadrunner:::.tune_learners$krls
  P <- list(list(sigma = 1), list(sigma = 5), list(sigma = 20), list(sigma = 90))
  expect_equal(L$prefer(P, c(1, 1.005, 1.009, 1.02), 1L), 3L)
  expect_equal(L$prefer(P, c(1, NA, 1.2, 1.3), 1L), 1L)
  expect_equal(L$prefer(list(list(poly_c = 1), list(poly_c = 2)), c(1.001, 1), 2L), 2L)
  # pure noise is not reproduced
  set.seed(4005)
  x <- matrix(rnorm(2000), 200)
  f <- krls(x, rnorm(200), tune = rr_tune_control(seed = 1), derivative = FALSE, vcov = FALSE)
  expect_lt(f$R2, 0.5)
})

test_that("enet() is relaxed only for a clear gain", {
  L <- roadrunner:::.tune_learners$enet
  P <- list(list(relax = FALSE), list(relax = TRUE), list(relax = FALSE))
  expect_equal(L$prefer(P, c(1, 0.97, 1.2), 2L), 1L)
  expect_equal(L$prefer(P, c(1, 0.80, 1.2), 2L), 2L)
  expect_equal(L$prefer(P, c(1, 1.10, 0.9), 3L), 3L)
  set.seed(5)
  x <- matrix(rnorm(200 * 30), 200)
  y <- 3 * x[, 1] - 2 * x[, 2] + rnorm(200)
  f <- enet(x, y, tune = rr_tune_control(trials = 8, seed = 1))
  expect_true(all(c("alpha", "relax") %in% names(f$tuning$best)))
  expect_length(rr_tune_space("enet", x, y, list(alpha = 0, squares = FALSE, interactions = FALSE)), 0)
  expect_named(rr_tune_space("enet", x, y, list(alpha = 0)), c("squares", "interactions"))
  P <- list(list(relax = FALSE), list(squares = TRUE), list(squares = TRUE, interactions = TRUE))
  expect_equal(L$prefer(P, c(1, 0.90, 0.88), 3L), 2L)
  expect_equal(L$prefer(P, c(1, 0.97, 0.80), 3L), 3L)
})
