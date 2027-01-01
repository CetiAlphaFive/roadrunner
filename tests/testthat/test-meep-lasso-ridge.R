# meep(): lasso / ridge / gaussian enet by name, the warning for a learner that
# cannot serve a nuisance, and containment of a misbehaving learner in the
# stacking step.

lr_data <- function(n = 240, p = 6, seed = 1) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  d <- rbinom(n, 1, plogis(0.6 * X[, 1]))
  y <- X[, 1] - 0.7 * X[, 2] + 0.5 * d + rnorm(n)
  yb <- rbinom(n, 1, plogis(X[, 1] - 0.5 * X[, 2]))
  list(X = X, d = d, y = y, yb = yb, folds = sample(rep_len(1:4, n)))
}

lr_meep <- function(X, y, ...) {
  suppressWarnings(meep(X, y, tune = "none", calibrate = "none", seed = 1,
                        nthreads = 1, ...))
}

test_that("the registry has 17 tokens with lasso and ridge after enet", {
  reg <- .meep_registry()
  expect_identical(reg$learner, c("ares", "krls", "ols", "logreg", "plda", "bgam",
                                  "frf", "bart", "boosted_trees", "enet", "lasso",
                                  "ridge", "mlp", "svm", "tabpfn", "forest", "BART"))
  expect_identical(reg$channel, c(rep("learners", 15L), rep("extra.learners", 2L)))
  for (nm in c("enet", "lasso", "ridge")) {
    r <- reg[reg$learner == nm, ]
    expect_true(all(unlist(r[c("gaussian", "binomial", "weights_gaussian",
                               "weights_binomial", "seed", "thread_invariant")])), info = nm)
    expect_false(any(unlist(r[c("na_native", "factor_native", "tuned", "default")])), info = nm)
    expect_true(is.na(r$package))
  }
  expect_true(all(c("lasso", "ridge") %in% meep_learners()$learner))
  expect_true(all(c("lasso", "ridge") %in% .meep_new_learner_names))
})

test_that("lasso, ridge and enet sit side by side in one gaussian stack", {
  d <- lr_data()
  m <- lr_meep(d$X, d$y, d$d, learners = c("lasso", "ridge", "enet"), folds = d$folds)
  expect_identical(m$learners, c("lasso", "ridge", "enet"))
  expect_length(m$fold_failures, 0L)
  expect_true(all(c("outcome", "treatment") %in% names(m$ensemble_weights)))
  for (nm in names(m$ensemble_weights)) {
    expect_equal(sum(m$ensemble_weights[[nm]]), 1)
    expect_identical(names(m$ensemble_weights[[nm]]), c("lasso", "ridge", "enet"))
  }
  oof <- m$oof_matrix$outcome
  expect_false(anyNA(oof))
  expect_gt(max(abs(oof[, "lasso"] - oof[, "ridge"])), 1e-3)
  expect_gt(max(abs(oof[, "lasso"] - oof[, "enet"])), 1e-3)
  # each column is the fixed-alpha enet fit on the training folds
  alphas <- c(lasso = 1, ridge = 0, enet = 0.5)
  for (ln in names(alphas)) for (k in 1:2) {
    tr <- m$folds != k
    f <- enet(d$X[tr, ], d$y[tr], family = "gaussian", alpha = alphas[[ln]],
              seed = 1, nthreads = 1, na.action = "impute", encoding = "onehot")
    expect_equal(unname(oof[!tr, ln]), unname(predict(f, d$X[!tr, ])), tolerance = 1e-10,
                 info = paste(ln, k))
  }
  # the binomial treatment nuisance uses the logistic family
  ob <- m$oof_matrix$treatment
  expect_true(all(ob >= 0 & ob <= 1))
  f <- enet(d$X[m$folds != 1, ], d$d[m$folds == 1 | TRUE][m$folds != 1], alpha = 1,
            seed = 1, nthreads = 1)
  expect_equal(unname(ob[m$folds == 1, "lasso"]),
               unname(predict(f, d$X[m$folds == 1, ])), tolerance = 1e-10)
})

test_that("enet_args: lasso and ridge own alpha, enet takes it", {
  d <- lr_data(seed = 2)
  m <- lr_meep(d$X, d$y, learners = c("lasso", "ridge", "enet"), folds = d$folds,
               enet_args = list(alpha = 0.2, nfolds = 3))
  tr <- m$folds != 1
  f <- function(a) predict(enet(d$X[tr, ], d$y[tr], family = "gaussian", alpha = a,
                                seed = 1, nthreads = 1, nfolds = 3), d$X[!tr, ])
  expect_equal(unname(m$oof_matrix$outcome[!tr, "lasso"]), unname(f(1)), tolerance = 1e-10)
  expect_equal(unname(m$oof_matrix$outcome[!tr, "ridge"]), unname(f(0)), tolerance = 1e-10)
  expect_equal(unname(m$oof_matrix$outcome[!tr, "enet"]), unname(f(0.2)), tolerance = 1e-10)
})

test_that("enet now serves a gaussian nuisance and takes weights; lasso and ridge serve binary ones", {
  d <- lr_data(seed = 3)
  w <- runif(nrow(d$X), .5, 2)
  m <- lr_meep(d$X, d$y, learners = c("enet", "lasso", "ridge"), folds = d$folds, weights = w)
  expect_length(m$fold_failures, 0L)
  expect_false(anyNA(m$oof_matrix$outcome))
  mb <- lr_meep(d$X, d$yb, learners = c("lasso", "ridge"), folds = d$folds)
  expect_true(all(mb$oof_matrix$outcome >= 0 & mb$oof_matrix$outcome <= 1))
  expect_identical(mb$family, "binomial")
  # the predict() refit works for both families
  p <- suppressWarnings(predict(m, d$X[1:5, ]))
  expect_false(anyNA(unlist(p)))
})

test_that("a learner that cannot serve a nuisance is named in one warning", {
  d <- lr_data(seed = 4)
  expect_warning(
    meep(d$X, d$y, d$d, learners = c("lasso", "ols"), folds = d$folds, tune = "none",
         calibrate = "none", seed = 1, nthreads = 1),
    "learner 'ols' cannot serve nuisance\\(s\\) 'treatment' \\(binomial\\).*weight 0.*'logreg'")
  w <- NULL
  withCallingHandlers(
    meep(d$X, d$y, d$d, learners = c("lasso", "ols"), folds = d$folds, tune = "none",
         calibrate = "none", seed = 1, nthreads = 1),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(grep("cannot serve", w), 1L)
  # a continuous outcome with plda and logreg named
  expect_warning(
    meep(d$X, d$y, learners = c("lasso", "plda"), folds = d$folds, tune = "none",
         calibrate = "none", seed = 1, nthreads = 1),
    "learner 'plda' cannot serve nuisance\\(s\\) 'outcome' \\(gaussian\\).*'ols'")
  # two skipped learners: one warning naming both
  w <- NULL
  withCallingHandlers(
    meep(d$X, d$y, learners = c("lasso", "logreg", "plda"), folds = d$folds,
         tune = "none", calibrate = "none", seed = 1, nthreads = 1),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  g <- grep("cannot serve", w, value = TRUE)
  expect_length(g, 1L)
  expect_match(g, "'logreg'")
  expect_match(g, "'plda'")
})

test_that("the family warning is not given for defaults, the ols/logreg pair, or adapter lists", {
  d <- lr_data(seed = 5)
  quiet <- function(...) {
    w <- NULL
    withCallingHandlers(meep(d$X, d$y, d$d, folds = d$folds, tune = "none",
                             calibrate = "none", seed = 1, nthreads = 1, ...),
      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    sum(grepl("cannot serve", w))
  }
  expect_identical(quiet(), 0L)                                    # default learners
  expect_identical(quiet(learners = c("lasso", "ols", "logreg")), 0L)
  expect_identical(quiet(learners = c("lasso", "ols", "plda")), 0L)
  one <- function() list(fit = function(X, y, family, weights, hp) mean(y),
                         predict = function(model, newX, family) rep(model, nrow(newX)))
  ad <- list(m = one(), ols = one())
  expect_identical(quiet(learners = ad), 0L)
  # an ols stack on a binary-only call is still an error, with its own text
  expect_error(meep(d$X, d$yb, learners = "ols", folds = d$folds, tune = "none",
                    seed = 1), "no applicable learner.*all family-incompatible")
})

# ---- containment in the stacking step ---------------------------------------

test_that(".meep_nnls survives an out-of-fold column with extreme values", {
  set.seed(3)
  n <- 1000
  b <- rnorm(n)
  good <- b + rnorm(n, sd = 0.5)
  for (huge in c(1e2, 1e6, 1e8, 1e10, 1e12)) {
    bad <- good
    bad[order(b, decreasing = TRUE)[1:3]] <- huge
    M <- cbind(good = good, bad = bad)
    wv <- expect_no_error(.meep_nnls(M, b))
    expect_true(all(is.finite(wv)) && all(wv >= 0))
    expect_gt(wv[1], 0.5)
  }
  # an exactly duplicated column
  M <- cbind(a = good, b = good, c = rnorm(n))
  wv <- .meep_nnls(M, b)
  expect_true(all(is.finite(wv)) && all(wv >= 0))
  # a well-conditioned problem with a positive solution is the least-squares one
  M2 <- cbind(good, b + rnorm(n))
  expect_equal(.meep_nnls(M2, b), unname(coef(lm(b ~ M2 - 1))), tolerance = 1e-8)
})

test_that(".meep_solve_scaled returns finite answers or stops", {
  M <- matrix(c(1e20, 0, 0, 1), 2)
  expect_true(all(is.finite(.meep_solve_scaled(M, c(1e10, 1)))))
  Z <- matrix(c(1, 1, 1, 1), 2)                       # singular: pseudo-inverse
  s <- .meep_solve_scaled(Z, c(2, 2))
  expect_equal(sum(s), 2, tolerance = 1e-6)
  expect_error(.meep_solve_scaled(matrix(NA_real_, 2, 2), c(1, 1)), "singular")
  expect_equal(.meep_solve_scaled(diag(c(0, 2)), c(1, 4)), c(0, 2))
})

test_that(".meep_combine ignores rows with an infinite prediction and degrades to equal weights on a solver failure", {
  set.seed(4)
  n <- 100
  resp <- rnorm(n)
  OOF <- cbind(a = resp + rnorm(n, sd = .3), b = resp + rnorm(n, sd = .6))
  OOF[5, "a"] <- Inf
  wv <- .meep_combine(OOF, resp, "stack", NULL, c(1, 1))
  expect_true(all(is.finite(wv)))
  expect_equal(sum(wv), 1)
  expect_null(attr(wv, "stack_error"))
  testthat::local_mocked_bindings(.meep_nnls = function(...) stop("boom"))
  expect_warning(w2 <- .meep_combine(OOF, resp, "stack", NULL, c(1, 1), label = "outcome"),
                 "stacking weights for nuisance 'outcome' could not be computed \\(boom\\).*equal weights")
  expect_equal(as.numeric(w2), c(0.5, 0.5))
  expect_identical(attr(w2, "stack_error"), "boom")
  expect_warning(.meep_combine(OOF, resp, "stack", NULL, c(1, 1)),
                 "stacking weights could not be computed")
})

test_that("meep survives a solver failure in the stack and logs it", {
  d <- lr_data(seed = 6)
  testthat::local_mocked_bindings(.meep_nnls = function(...) stop("boom"))
  expect_warning(
    m <- meep(d$X, d$y, learners = c("lasso", "ridge"), folds = d$folds, tune = "none",
              seed = 1, nthreads = 1),
    "stacking weights for nuisance 'outcome'")
  expect_equal(as.numeric(m$ensemble_weights$outcome), c(0.5, 0.5))
  ff <- Filter(function(z) identical(z$learner, "(stack)"), m$fold_failures)
  expect_length(ff, 1L)
  expect_identical(ff[[1]]$nuisance, "outcome")
  expect_true(is.na(ff[[1]]$fold))
  expect_identical(ff[[1]]$reason, "boom")
  expect_false(anyNA(m$y_hat_oof))
})

# a learner adapter whose predictions misbehave on a few rows
misbehaving <- function(value, rows = 1:3) list(
  fit = function(X, y, family, weights, hp) mean(y),
  predict = function(model, newX, family) {
    out <- rep(model, nrow(newX))
    out[intersect(rows, seq_along(out))] <- value
    out
  })
good_adapter <- function() list(
  fit = function(X, y, family, weights, hp) stats::lm.fit(cbind(1, X), y)$coefficients,
  predict = function(model, newX, family) drop(cbind(1, newX) %*% model))

test_that("a learner with extreme or non-finite out-of-fold predictions cannot kill the fit and is reported", {
  d <- lr_data(seed = 7)
  for (v in list(1e10, 1e15, Inf, -Inf, NaN, NA_real_)) {
    m <- suppressWarnings(meep(d$X, d$y, learners = list(good = good_adapter(),
                                                         bad = misbehaving(v)),
                               folds = d$folds, tune = "none", seed = 1))
    ff <- Filter(function(z) identical(z$learner, "bad"), m$fold_failures)
    expect_gt(length(ff), 0L, label = format(v))
    expect_match(ff[[1]]$reason, "^predict: ")
    expect_true(all(is.finite(m$y_hat_oof)))
    expect_lt(max(abs(m$y_hat_oof)), 1e3)
    expect_equal(sum(m$ensemble_weights$outcome), 1)
    # the offending values are NA in the learner's column, never passed on
    expect_lt(max(abs(m$oof_matrix$outcome[, "bad"]), na.rm = TRUE), 1e3)
  }
  m <- meep(d$X, d$y, learners = list(good = good_adapter(), bad = misbehaving(1e10)),
            folds = d$folds, tune = "none", seed = 1)
  ff <- m$fold_failures
  expect_match(ff[[1]]$reason, "absurdly large")
  expect_identical(ff[[1]]$nuisance, "outcome")
  expect_identical(vapply(ff, `[[`, integer(1), "fold"), 1:4)
  expect_identical(sum(is.na(m$oof_matrix$outcome[, "bad"])), 12L)
})

test_that("a learner whose predictions are all non-finite is a fold failure", {
  d <- lr_data(seed = 8)
  m <- suppressWarnings(meep(d$X, d$y, learners = list(
    good = good_adapter(), dead = misbehaving(NaN, rows = 1:1000)),
    folds = d$folds, tune = "none", seed = 1))
  dead <- Filter(function(z) identical(z$learner, "dead"), m$fold_failures)
  expect_length(dead, 4L)
  expect_match(dead[[1]]$reason, "non-finite predictions")
  expect_identical(unname(m$ensemble_weights$outcome[["dead"]]), 0)
  # when it is the only learner, the usual all-learners-failed error
  expect_error(suppressWarnings(meep(d$X, d$y, learners = list(
    dead = misbehaving(NaN, rows = 1:1000)), folds = d$folds, tune = "none")),
    "every learner failed")
})

test_that("meep ols survives exact aliases that used to remove it from every fold", {
  set.seed(9)
  n <- 300
  X <- as.data.frame(matrix(rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4))))
  X$a <- rbinom(n, 1, 0.4)
  X$b <- rbinom(n, 1, 0.3) * (1 - X$a)
  X$cc <- 1 - X$a - X$b
  y <- X$x1 + 0.5 * X$a + rnorm(n)
  m <- suppressWarnings(meep(X, y, learners = c("ols", "lasso"), folds = 4L, tune = "none",
                             calibrate = "none", seed = 1, nthreads = 1))
  expect_length(Filter(function(z) identical(z$learner, "ols"), m$fold_failures), 0L)
  expect_false(anyNA(m$oof_matrix$outcome[, "ols"]))
  # the user can still ask for the old behaviour
  m2 <- suppressWarnings(meep(X, y, learners = c("ols", "lasso"), folds = 4L, tune = "none",
                              calibrate = "none", seed = 1, nthreads = 1,
                              ols_args = list(singular.ok = FALSE)))
  expect_length(Filter(function(z) identical(z$learner, "ols"), m2$fold_failures), 4L)
  expect_match(m2$fold_failures[[1]]$reason, "rank-deficient")
  # logreg too, on a binary outcome
  yb <- rbinom(n, 1, plogis(X$x1))
  m3 <- suppressWarnings(meep(X, yb, learners = c("logreg", "lasso"), folds = 4L,
                              tune = "none", calibrate = "none", seed = 1, nthreads = 1))
  expect_length(Filter(function(z) identical(z$learner, "logreg"), m3$fold_failures), 0L)
})

test_that("the three simulated aliased structures run through meep with lasso and ridge", {
  skip_on_cran()
  for (st in c("A", "B", "ABC")) {
    set.seed(10)
    n <- 360
    d <- rbinom(n, 1, 1 / 3)
    X <- as.data.frame(matrix(rnorm(n * 12), n, 12, dimnames = list(NULL, paste0("x", 1:12))))
    if (grepl("A", st)) {
      a <- rbinom(n, 1, .4); b <- rbinom(n, 1, .3) * (1 - a)
      cc <- 1 - a - b
      flip <- which(d == 0 & runif(n) < 0.05); cc[flip] <- 1 - cc[flip]
      X$x1 <- a; X$x2 <- b; X$x3 <- cc
    }
    if (grepl("B", st) || st == "ABC") {
      v <- numeric(n); v[sample(which(d == 1), 3L)] <- 1; X$x4 <- v
    }
    if (st == "ABC") for (j in 10:12) X[sample(n, 6L), j] <- NA
    y <- 0.5 * X$x5 + 0.3 * X$x6^2 + 0.3 * d + rnorm(n)
    m <- suppressWarnings(meep(X, y, d, learners = c("frf", "ols", "ares", "lasso", "ridge"),
                               frf_args = list(num.trees = 60), folds = 4L, tune = "none",
                               calibrate = "none", seed = 1, nthreads = 2))
    expect_s3_class(m, "meep")
    expect_false(anyNA(m$y_hat_oof), info = st)
    expect_false(anyNA(m$oof_matrix$outcome[, "ols"]), info = st)
    ols_fail <- Filter(function(z) identical(z$learner, "ols") && z$nuisance != "treatment",
                       m$fold_failures)
    expect_length(ols_fail, 0L)
  }
})
