# Independent tests (tester) for meep()'s bart learner: native missing values, opt-in native factors.
# Uses only the public interface. Quick-mode safe (no skip_if_quick); small settings.

mbn_ba <- list(n.trees = 20, n.samples = 100, n.burn = 50)
mbn_seed <- 9L

mbn_meep <- function(X, y, treatment, ..., bart_args = mbn_ba, folds, nuisances = "outcome") {
  roadrunner::meep(X, y, treatment, folds = folds, seed = mbn_seed, nthreads = 1, calibrate = "none",
                   tune = "none", bart_args = bart_args, nuisances = nuisances, ...)
}

# Hand-written fold loop over bart() for one nuisance.
mbn_hand <- function(X, y, folds, fam = "gaussian", w = NULL, arm = NULL, nat = FALSE, ...) {
  n <- length(y); out <- rep(NA_real_, n)
  for (k in sort(unique(folds))) {
    te <- which(folds == k); tr <- which(folds != k)
    if (!is.null(arm)) tr <- tr[arm[tr]]
    a <- list(x = X[tr, , drop = FALSE], y = y[tr], family = fam, seed = mbn_seed, nthreads = 1,
              n.trees = mbn_ba$n.trees, n.samples = mbn_ba$n.samples, n.burn = mbn_ba$n.burn,
              na.action = "na.learn")
    if (!is.null(w)) a$weights <- w[tr]
    if (nat) a$encoding <- "native"
    m <- do.call(roadrunner::bart, c(a, list(...)))
    out[te] <- as.numeric(predict(m, X[te, , drop = FALSE], type = "response"))
  }
  out
}

mbn_dfdata <- function() {
  set.seed(9); n <- 250
  X <- matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("x", 1:4)))
  D <- stats::rbinom(n, 1, .5)
  f4 <- factor(sample(letters[1:4], n, TRUE))
  df <- data.frame(X, f2 = factor(sample(c("a", "b"), n, TRUE)), f4 = f4,
                   ch = sample(c("p", "q", "r"), n, TRUE), lg = sample(c(TRUE, FALSE), n, TRUE),
                   stringsAsFactors = FALSE)
  y <- X[, 1] + .5 * X[, 2]^2 + D + c(0, 1, -1, 2)[as.integer(f4)] + stats::rnorm(n, 0, .5)
  w <- stats::runif(n, .5, 2)
  dna <- df; set.seed(4)
  for (v in c("x1", "x2")) dna[[v]][sample.int(n, round(.1 * n))] <- NA
  dna$f4[sample.int(n, round(.05 * n))] <- NA; dna$ch[sample.int(n, round(.05 * n))] <- NA
  mna <- X
  for (v in 1:4) mna[sample.int(n, round(.1 * n)), v] <- NA
  list(df = df, dna = dna, mna = mna, X = X, D = D, y = y, w = w, f = rep(1:5, length.out = n), n = n)
}
mbn_asfac <- function(X) { for (v in names(X)) if (is.character(X[[v]])) X[[v]] <- factor(X[[v]], levels = sort(unique(X[[v]]))); X }

test_that("B1 capability table: bart row and nothing else changed", {
  tb <- roadrunner::meep_learners()
  b <- tb[tb$learner == "bart", ]
  expect_true(b$na_native); expect_false(b$factor_native)
  expect_identical(names(tb)[1:3], c("learner", "channel", "gaussian"))
  nat <- tb$learner[tb$na_native]; fac <- tb$learner[tb$factor_native]
  expect_setequal(nat, c("frf", "bart", "boosted_trees", "tabpfn", "forest"))
  expect_setequal(fac, c("frf", "boosted_trees", "tabpfn", "forest"))
  expect_identical(tb$learner, c("ares","krls","ols","logreg","plda","bgam","frf","bart","boosted_trees","enet","lasso","ridge","mlp","svm","tabpfn","forest","BART"))
  expect_type(tb$na_native, "logical"); expect_type(tb$factor_native, "logical")
})

test_that("4.1 default bart with NAs equals hand loop over bart(na.action = 'na.learn')", {
  skip_if_not_installed("dbarts")
  d <- mbn_dfdata()
  for (nm in c("dna", "mna")) {
    X <- d[[nm]]
    r <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, nuisances = c("outcome", "mu0", "mu1")))
    expect_false(any(grepl("median-imputed|Missing values in X", r$warnings)), info = nm)
    fit <- r$value
    expect_length(fit$fold_failures, 0L)
    expect_true(all(is.finite(fit$y_hat_oof)) && all(is.finite(fit$mu0_hat_oof)) && all(is.finite(fit$mu1_hat_oof)), info = nm)
    expect_identical(as.numeric(fit$y_hat_oof), mbn_hand(X, d$y, d$f), info = nm)
    expect_identical(as.numeric(fit$mu0_hat_oof), mbn_hand(X, d$y, d$f, arm = d$D == 0), info = nm)
    expect_identical(as.numeric(fit$mu1_hat_oof), mbn_hand(X, d$y, d$f, arm = d$D == 1), info = nm)
    fd <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, nuisances = NULL))
    expect_false(any(grepl("median-imputed|Missing values in X", fd$warnings)), info = nm)
    expect_identical(as.numeric(fd$value$d_hat_oof), mbn_hand(X, d$D, d$f, fam = "binomial"), info = nm)
    expect_identical(as.numeric(fd$value$y_hat_oof), mbn_hand(X, d$y, d$f), info = nm)
    # weights
    rw <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, nuisances = c("outcome", "mu0", "mu1"), weights = d$w))
    expect_false(any(grepl("median-imputed|Missing values in X", rw$warnings)), info = nm)
    expect_identical(as.numeric(rw$value$y_hat_oof), mbn_hand(X, d$y, d$f, w = d$w), info = nm)
    expect_identical(as.numeric(rw$value$mu0_hat_oof), mbn_hand(X, d$y, d$f, w = d$w, arm = d$D == 0), info = nm)
    expect_identical(as.numeric(rw$value$mu1_hat_oof), mbn_hand(X, d$y, d$f, w = d$w, arm = d$D == 1), info = nm)
  }
})

test_that("4.2/default: no 'Missing values' warning from default bart on mn_data()$Xna", {
  skip_if_not_installed("dbarts")
  dd <- mn_data()
  r <- mn_collect(mn_meep(dd$Xna, dd$Y, dd$D, learners = "bart", seed = 1, folds = dd$f, nuisances = c("outcome", "mu0")))
  expect_false(any(grepl("Missing values", r$warnings)))
  expect_true(all(is.finite(r$value$y_hat_oof)))
})

test_that("4.3/4.4/4.6 overrides keep the legacy path and report it", {
  d <- mbn_dfdata(); X <- d$dna
  r1 <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, bart_args = c(mbn_ba, list(na.action = "impute"))))
  expect_true(any(grepl("median-imputed", r1$warnings)))
  expect_false(r1$value$learner_info$bart$na_native)
  r3 <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, na.action = "omit"))
  expect_false(r3$value$learner_info$bart$na_native)
  r2 <- mn_collect(mbn_meep(X, d$y, d$D, learners = c("ols", "bart"), folds = d$f, na.action = "omit"))
  expect_false(r2$value$learner_info$bart$na_native)
  # 4.4 explicit impute does not force the legacy path
  a <- mbn_meep(X, d$y, d$D, learners = c("ols", "bart"), folds = d$f)
  b <- mn_collect(mbn_meep(X, d$y, d$D, learners = c("ols", "bart"), folds = d$f, na.action = "impute"))$value
  expect_true(a$learner_info$bart$na_native); expect_true(b$learner_info$bart$na_native)
  expect_identical(a$oof_matrix$outcome[, "bart"], b$oof_matrix$outcome[, "bart"])
  # 4.6 legacy-keeping cases
  for (arg in list(list(encoding = "means"), list(encoding = "integer"),
                   list(encoding = "onehot", encoding_spec = list(f4 = "means")))) {
    r <- mn_collect(do.call(mbn_meep, c(list(X, d$y, d$D, learners = "bart", folds = d$f), arg)))
    expect_false(r$value$learner_info$bart$na_native, info = paste(names(arg), collapse = ","))
    expect_length(r$value$fold_failures, 0L)
  }
  r <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, bart_args = c(mbn_ba, list(numcut = 255))))
  expect_false(r$value$learner_info$bart$na_native)
  for (en in c("onehot", "per_learner")) {
    r <- mn_collect(mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, encoding = en))
    expect_true(r$value$learner_info$bart$na_native, info = en)
    expect_length(r$value$fold_failures, 0L)
    expect_false(any(grepl("median-imputed|Missing values in X", r$warnings)))
  }
})

test_that("4.5 mixed sets and the omit rule", {
  skip_if_not_installed("ranger")
  d <- mbn_dfdata()
  for (nm in c("dna", "mna")) {
    X <- d[[nm]]
    for (lr in list(c("frf", "bart"), c("bart", "ols", "frf"))) for (en in c("stack", "average")) {
      cw <- mn_collect(mbn_meep(X, d$y, d$D, learners = lr, ensemble = en, folds = d$f))
      fit <- cw$value
      if (!"ols" %in% lr) expect_false(any(grepl("median-imputed|Missing values in X", cw$warnings)), info = paste(lr, collapse = "+"))
      expect_true(all(is.finite(fit$oof_matrix$outcome)))
      w <- fit$ensemble_weights$outcome
      expect_true(all(w >= 0)); expect_lt(abs(sum(w) - 1), 1e-12)
      expect_length(fit$fold_failures, 0L)
    }
    expect_error(mbn_meep(X, d$y, d$D, learners = c("frf", "bart"), folds = d$f, na.action = "omit"), "bart.*omit|omit.*bart")
  }
  expect_no_error(mbn_meep(d$X, d$y, d$D, learners = c("frf", "bart"), folds = d$f, na.action = "omit"))
})

test_that("4.7 predict() with missing values, lazy and eager", {
  d <- mbn_dfdata(); X <- d$dna
  X$x3 <- d$X[, 3]
  nd <- X[1:10, ]; nd$x1[1:10] <- NA
  nd2 <- X[1:10, ]; nd2$x3[1:5] <- NA
  fe <- mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, nuisances = c("outcome", "mu0"), final_fit = "eager")
  fl <- mbn_meep(X, d$y, d$D, learners = "bart", folds = d$f, nuisances = c("outcome", "mu0"), final_fit = "lazy")
  for (nu in c("outcome", "mu0")) {
    pe <- predict(fe, newdata = nd, nuisance = nu); pl <- predict(fl, newdata = nd, nuisance = nu)
    expect_true(all(is.finite(pe))); expect_identical(pe, pl)
    w <- mn_collect(predict(fe, newdata = nd2, nuisance = nu))
    expect_true(all(is.finite(w$value))); expect_true(any(grepl("had none in training", w$warnings)), info = nu)
    expect_identical(w$value, suppressWarnings(predict(fl, newdata = nd2, nuisance = nu)))
  }
})

test_that("4.9 seed, threads, RNG state", {
  d <- mbn_dfdata(); X <- d$dna
  f <- function(seed = 9, nt = 1) roadrunner::meep(X, d$y, d$D, learners = "bart", folds = d$f, seed = seed, nthreads = nt,
                                                   calibrate = "none", tune = "none", bart_args = mbn_ba, nuisances = "outcome")
  a <- f(); b <- f()
  expect_identical(a$oof_matrix, b$oof_matrix)
  expect_false(identical(f(1)$y_hat_oof, f(2)$y_hat_oof))
  expect_identical(a$y_hat_oof, f(9, 3)$y_hat_oof); expect_identical(a$oof_matrix, f(9, 3)$oof_matrix)
  set.seed(5); expect_silent(invisible(f())) ; v1 <- stats::runif(1)
  set.seed(5); v0 <- stats::runif(1)
  set.seed(5); invisible(f()); v2 <- stats::runif(1)
  expect_identical(v1, v0); expect_identical(v2, v0)
})

test_that("4.10 weights with binary treatment and default nuisances still error", {
  d <- mbn_dfdata()
  expect_error(mbn_meep(d$dna, d$y, d$D, learners = "bart", folds = d$f, weights = d$w, nuisances = NULL), "bart.*gaussian|gaussian.*bart")
})

test_that("5.1 default keeps one-hot (factor_native FALSE)", {
  d <- mbn_dfdata()
  fit <- mbn_meep(d$df, d$y, d$D, learners = "bart", folds = d$f)
  expect_false(fit$learner_info$bart$factor_native); expect_true(fit$learner_info$bart$na_native)
})

test_that("5.2/5.3 opt-in native factors; hand-loop equality; matrix X accepted", {
  skip_if_not_installed("dbarts")
  set.seed(100); n <- 400
  g <- factor(sample(paste0("g", sprintf("%02d", 1:12)), n, TRUE)); eff <- stats::rnorm(12)
  X <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), g = g)
  y <- X$x1 + eff[as.integer(g)] + stats::rnorm(n, 0, .5); D <- stats::rbinom(n, 1, .5); f <- rep(1:5, length.out = n)
  nat <- c(mbn_ba, list(encoding = "native"))
  fn <- mbn_meep(X, y, D, learners = "bart", folds = f, nuisances = c("outcome", "mu0"), bart_args = nat)
  fd <- mbn_meep(X, y, D, learners = "bart", folds = f, nuisances = c("outcome", "mu0"))
  expect_length(fn$fold_failures, 0L); expect_true(all(is.finite(fn$y_hat_oof)))
  expect_true(fn$learner_info$bart$factor_native); expect_false(fd$learner_info$bart$factor_native)
  expect_false(identical(fn$y_hat_oof, fd$y_hat_oof))
  expect_identical(as.numeric(fn$y_hat_oof), mbn_hand(X, y, f, nat = TRUE))
  expect_identical(as.numeric(fn$mu0_hat_oof), mbn_hand(X, y, f, arm = D == 0, nat = TRUE))
  # character columns: same as factors built over the whole X
  d <- mbn_dfdata()
  fc <- mbn_meep(d$df, d$y, d$D, learners = "bart", folds = d$f, bart_args = nat)
  expect_true(fc$learner_info$bart$factor_native)
  expect_identical(as.numeric(fc$y_hat_oof), mbn_hand(mbn_asfac(d$df), d$y, d$f, nat = TRUE))
  # matrix X: argument accepted, same as default
  fm1 <- mbn_meep(d$X, d$y, d$D, learners = "bart", folds = d$f, bart_args = nat)
  fm0 <- mbn_meep(d$X, d$y, d$D, learners = "bart", folds = d$f)
  expect_identical(fm1$oof_matrix, fm0$oof_matrix)
})

test_that("5.5 native factors plus missing values equal the hand loop", {
  skip_if_not_installed("dbarts")
  d <- mbn_dfdata(); nat <- c(mbn_ba, list(encoding = "native"))
  fit <- mn_collect(mbn_meep(d$dna, d$y, d$D, learners = "bart", folds = d$f, bart_args = nat))
  expect_length(fit$value$fold_failures, 0L)
  expect_false(any(grepl("median-imputed|Missing values in X", fit$warnings)))
  expect_true(fit$value$learner_info$bart$na_native); expect_true(fit$value$learner_info$bart$factor_native)
  expect_identical(as.numeric(fit$value$y_hat_oof), mbn_hand(mbn_asfac(d$dna), d$y, d$f, nat = TRUE))
})

test_that("5.7 encoding_spec inside bart_args errors", {
  d <- mbn_dfdata()
  expect_error(mbn_meep(d$df, d$y, d$D, learners = "bart", folds = d$f,
                        bart_args = c(mbn_ba, list(encoding = "native", encoding_spec = list(f4 = "means")))), "encoding_spec")
})
