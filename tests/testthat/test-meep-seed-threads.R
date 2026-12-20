# S3 (reference identity with a hand-written fold loop), S5 (seeds and threads)
d500 <- mn_data(500, 10, 31)

ref_loop <- function(dd, y, seed = 11, weights = NULL, binary = FALSE, X = dd$X) {
  n <- nrow(X); f <- dd$f; D <- dd$D
  mu <- list(mu0 = rep(NA_real_, n), mu1 = rep(NA_real_, n))
  for (k in sort(unique(f))) for (a in 0:1) {
    tr <- which(f != k & D == a); te <- which(f == k)
    Xtr <- if (is.data.frame(X)) X[tr, , drop = FALSE] else X[tr, ]
    Xte <- if (is.data.frame(X)) X[te, , drop = FALSE] else X[te, ]
    args <- list(x = Xtr, y = if (binary) factor(y[tr], levels = c(0, 1)) else y[tr],
                 num.trees = 100, seed = seed)
    if (binary) args$probability <- TRUE
    if (!is.null(weights)) args$sample.weights <- weights[tr]
    m <- do.call(roadrunner::frf, args)
    pr <- if (binary) predict(m, Xte, type = "prob")$predictions[, "1"] else predict(m, Xte)$predictions
    mu[[paste0("mu", a)]][te] <- as.numeric(pr)
  }
  mu
}
meep_arms <- function(dd, y, X = dd$X, ...) {
  mn_meep(X, y, dd$D, learners = "frf", nuisances = c("mu0", "mu1"), folds = dd$f, seed = 11, ...)
}

test_that("S3.1 frf arms-only equals a hand-written fold loop (gaussian)", {
  fit <- meep_arms(d500, d500$Y)
  mu <- ref_loop(d500, d500$Y)
  expect_identical(fit$mu0_hat_oof, mu$mu0)
  expect_identical(fit$mu1_hat_oof, mu$mu1)
})

test_that("S3.2 same at nthreads 1 and 4", {
  skip_if_quick()
  mu <- ref_loop(d500, d500$Y)
  for (k in c(1, 4)) {
    fit <- meep_arms(d500, d500$Y, nthreads = k)
    expect_identical(fit$mu0_hat_oof, mu$mu0, info = k)
    expect_identical(fit$mu1_hat_oof, mu$mu1, info = k)
  }
})

test_that("S3.3 with weights", {
  dd <- mn_data(200, 5, 33)
  fit <- meep_arms(dd, dd$Y, weights = dd$w)
  mu <- ref_loop(dd, dd$Y, weights = dd$w)
  expect_identical(fit$mu0_hat_oof, mu$mu0); expect_identical(fit$mu1_hat_oof, mu$mu1)
})

test_that("S3.4 binary outcome", {
  dd <- mn_data(200, 5, 34)
  fit <- meep_arms(dd, dd$Yb)
  mu <- ref_loop(dd, dd$Yb, binary = TRUE)
  expect_identical(fit$mu0_hat_oof, mu$mu0); expect_identical(fit$mu1_hat_oof, mu$mu1)
})

test_that("S3.5 raw missing values and factors, no warning", {
  dd <- mn_data(200, 5, 35)
  expect_no_warning(fit <- meep_arms(dd, dd$Y, X = dd$Xna))
  mu <- ref_loop(dd, dd$Y, X = dd$Xna)
  expect_identical(fit$mu0_hat_oof, mu$mu0); expect_identical(fit$mu1_hat_oof, mu$mu1)
})

test_that("S3.6 seed NULL follows R's RNG", {
  dd <- mn_data(200, 5, 36)
  go <- function() { set.seed(9); meep_arms(dd, dd$Y, seed = NULL) }
  a <- go(); b <- go()
  expect_identical(a$mu0_hat_oof, b$mu0_hat_oof); expect_identical(a$mu1_hat_oof, b$mu1_hat_oof)
})

test_that("S3.7 R's RNG is left alone with user folds", {
  dd <- mn_data(200, 5, 37)
  set.seed(5); a <- runif(1)
  lrn <- c("frf", if (requireNamespace("dbarts", quietly = TRUE)) "bart", "boosted_trees")
  if (!nzchar(Sys.getenv("ARES_FULL_TESTS"))) lrn <- "frf"
  for (l in lrn) {
    set.seed(5)
    mn_meep(dd$X, dd$Y, dd$D, learners = l, nuisances = c("mu0", "mu1"), folds = dd$f, seed = 3)
    b <- runif(1)
    expect_equal(a, b, info = l)
  }
})

# ---- S5 -------------------------------------------------------------------
test_that("S5.1 thread-count invariance (frf, boosted_trees, bart, enet; gaussian and binary)", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  dd <- mn_data(250, 5, 51)
  chk <- function(learners, y, ...) {
    r <- lapply(list(1, 2, 4, NULL), function(k)
      mn_meep(dd$X, y, dd$D, learners = learners, folds = dd$f, seed = 8, nthreads = k, ...))
    for (i in 2:4) {
      expect_identical(r[[i]][c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")],
                       r[[1]][c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")],
                       info = paste(learners, collapse = "+"))
      expect_identical(r[[i]]$oof_matrix, r[[1]]$oof_matrix)
      expect_identical(r[[i]]$ensemble_weights, r[[1]]$ensemble_weights)
    }
  }
  for (l in c("frf", "boosted_trees", "bart")) { chk(l, dd$Y); chk(l, dd$Yb) }
  chk("enet", dd$Yb)
  chk(c("frf", "bart", "boosted_trees"), dd$Y)
})

test_that("S5.2 adapters receive seed and threads as declared", {
  dd <- mn_data(200, 5, 52)
  rec <- new.env(); rec$a1 <- list(); rec$a2 <- integer(); rec$a3 <- list(); rec$p1 <- list()
  pred <- function(model, newX, family) { model[is.na(model)] <- 0; as.numeric(cbind(1, as.matrix(newX)) %*% model) }
  a1 <- list(fit = function(X, y, family, weights, hp, seed, nthreads) {
               rec$a1[[length(rec$a1) + 1L]] <- list(seed = if (missing(seed)) "<missing>" else seed,
                                                    nthreads = if (missing(nthreads)) "<missing>" else nthreads)
               stats::lm.fit(cbind(1, as.matrix(X)), y)$coefficients },
             predict = function(model, newX, family, nthreads) {
               rec$p1[[length(rec$p1) + 1L]] <- if (missing(nthreads)) "<missing>" else nthreads
               pred(model, newX, family) })
  a2 <- list(fit = function(X, y, family, weights, hp) {
               rec$a2 <- c(rec$a2, nargs()); stats::lm.fit(cbind(1, as.matrix(X)), y)$coefficients },
             predict = pred)
  a3 <- list(fit = function(X, y, family, weights, hp, ...) {
               rec$a3 <- c(rec$a3, list(names(list(...)))); stats::lm.fit(cbind(1, as.matrix(X)), y)$coefficients },
             predict = pred)
  fit <- roadrunner::meep(dd$X, dd$Y, treatment = dd$D, learners = list(a1 = a1, a2 = a2, a3 = a3),
                          seed = 7, nthreads = 3, folds = dd$f, tune = "none", calibrate = "none")
  nfit <- 4 * 5
  expect_length(rec$a1, nfit)
  expect_true(all(vapply(rec$a1, function(z) isTRUE(z$seed == 7) && isTRUE(z$nthreads == 3), TRUE)))
  expect_length(rec$a2, nfit); expect_true(all(rec$a2 == 5L))
  expect_length(rec$a3, nfit); expect_true(all(vapply(rec$a3, function(z) length(z) == 0L, TRUE)))
  expect_true(all(vapply(rec$p1, function(z) isTRUE(z == 3), TRUE)))
  # NULL seed / nthreads: arguments not supplied
  rec$a1 <- list()
  roadrunner::meep(dd$X, dd$Y, treatment = dd$D, learners = list(a1 = a1), seed = NULL, nthreads = NULL,
                   folds = dd$f, tune = "none", calibrate = "none")
  expect_true(all(vapply(rec$a1, function(z) identical(z$seed, "<missing>") && identical(z$nthreads, "<missing>"), TRUE)))
})

test_that("S5.3 a fit does not depend on the nuisances requested or learner order", {
  skip_if_quick()
  dd <- mn_data(250, 5, 53)
  a <- mn_meep(dd$X, dd$Y, dd$D, learners = "frf", nuisances = "mu1", folds = dd$f, seed = 6)
  b <- mn_meep(dd$X, dd$Y, dd$D, learners = c("ols", "frf"), folds = dd$f, seed = 6)
  expect_identical(a$mu1_hat_oof, unname(b$oof_matrix$mu1[, "frf"]))
})

test_that("S5.4 seed validation", {
  dd <- mn_data(200, 5, 54)
  go <- function(s) mn_meep(dd$X, dd$Y, dd$D, learners = "frf", nuisances = "mu1", folds = dd$f, seed = s)
  expect_error(go(1.5))
  expect_identical(go(7)$mu1_hat_oof, go(7L)$mu1_hat_oof)
  expect_no_error(go(NULL))
})

test_that("S5.5 a user-supplied seed in frf_args wins", {
  dd <- mn_data(200, 5, 55)
  a <- mn_meep(dd$X, dd$Y, dd$D, learners = "frf", nuisances = "mu1", folds = dd$f, seed = 11,
               frf_args = list(num.trees = 100, seed = 99))
  b <- mn_meep(dd$X, dd$Y, dd$D, learners = "frf", nuisances = "mu1", folds = dd$f, seed = 99)
  expect_identical(a$mu1_hat_oof, b$mu1_hat_oof)
})
