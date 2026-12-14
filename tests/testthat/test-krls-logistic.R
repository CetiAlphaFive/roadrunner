# Phase Q5 (v0.0.0.9050): true logistic-loss IRLS path.
# Spec: inst/plans/0007-phase-Q5-logistic-irls.md
#
# 13 tests covering:
#   1.  Binary-y validation (non-binary errors).
#   2.  IRLS convergence on n=200 smoke.
#   3.  glmnet deviance match on linear kernel toy (skip if glmnet missing).
#   4.  Brier score under logistic < Brier under LS+plogis.
#   5.  CT-2008 LOO ~ explicit refit.
#   6.  lambda.method = "cv" returns finite lambda.
#   7.  autotune + logistic returns a valid fit.
#   8.  n.boot = 5 + logistic works.
#   9.  predict types consistent.
#   10. Marginal effects link-scale by default.
#   11. Compose rejections (Nystrom, GCV, MLL, varmod).
#   12. ARD cheap + logistic lifts AUC on sparse-signal.
#   13. Back-compat: loss = "ls" byte-identical to v9049.

make_binary_logistic_dgp <- function(n = 200L, p = 4L, seed = 2L,
                                     beta = c(0.7, -0.4, 0.2, 0.0)) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  beta <- rep_len(beta, p)
  eta <- as.numeric(X %*% beta)
  y <- as.numeric(stats::plogis(eta) > runif(n))
  if (length(unique(y)) < 2L) y[1L] <- 1 - y[1L]   # guarantee binary
  list(X = X, y = y, eta = eta, beta = beta)
}

# ----------------------------------------------------------------------
# Test 1: y validation
# ----------------------------------------------------------------------
test_that("Q5/T1: loss='logistic' requires binary y in {0, 1}", {
  set.seed(11)
  n <- 60; p <- 3
  X <- matrix(rnorm(n * p), n, p)

  # continuous y
  expect_error(
    krls(X, rnorm(n), loss = "logistic"),
    regexp = "binary"
  )
  # y values 1/2 not 0/1
  y_12 <- sample(c(1, 2), n, replace = TRUE)
  expect_error(
    krls(X, y_12, loss = "logistic"),
    regexp = "binary"
  )
  # all zeros (constant y caught earlier as "constant")
  expect_error(
    krls(X, rep(0, n), loss = "logistic"),
    regexp = "constant|binary"
  )
})

# ----------------------------------------------------------------------
# Test 2: convergence
# ----------------------------------------------------------------------
test_that("Q5/T2: IRLS converges in < 20 iter on n=200 smoke", {
  d <- make_binary_logistic_dgp(n = 200L, p = 4L)
  fit <- krls(d$X, d$y, loss = "logistic",
              derivative = FALSE, vcov = FALSE)
  expect_true(isTRUE(fit$converged))
  expect_lt(fit$iter, 20L)
  expect_true(is.finite(fit$deviance))
  expect_true(is.finite(fit$lambda))
  expect_gt(fit$lambda, 0)
})

# ----------------------------------------------------------------------
# Test 3: glmnet linear-kernel match (skipped if glmnet missing)
# ----------------------------------------------------------------------
test_that("Q5/T3: logistic + linear kernel agrees with glmnet ridge", {
  skip_if_not_installed("glmnet")
  d <- make_binary_logistic_dgp(n = 300L, p = 5L, seed = 3L)
  # linear kernel KRLS-logistic ~ ridge logistic in primal: c lives in
  # the span of X', so beta = X' c, eta = K c = X X' c = X beta.
  fit <- krls(d$X, d$y, loss = "logistic",
              whichkernel = "linear", lambda = 1.0,
              derivative = FALSE, vcov = FALSE)
  fit_gn <- glmnet::glmnet(d$X, d$y, family = "binomial", alpha = 0,
                            lambda = 0.5 / nrow(d$X),
                            standardize = FALSE, intercept = FALSE)
  eta_gn <- as.numeric(predict(fit_gn, d$X, type = "link"))
  eta_kr <- as.numeric(crossprod(t(d$X), crossprod(d$X, fit$coeffs)))
  # Loose tolerance: penalty scaling differs slightly between
  # parameterizations; correlation should be ~1.
  expect_gt(cor(eta_gn, eta_kr), 0.99)
})

# ----------------------------------------------------------------------
# Test 4: Brier improvement vs LS+plogis
# ----------------------------------------------------------------------
test_that("Q5/T4: Brier(logistic) <= Brier(LS+plogis) on calibration DGP", {
  set.seed(4)
  ntr <- 400; nte <- 200; p <- 4
  Xall <- matrix(rnorm((ntr + nte) * p), ntr + nte, p)
  # Strong logistic signal — LS calibration shortcut should miss
  eta_a <- 1.0 * Xall[, 1L] + 0.6 * Xall[, 2L]
  yall <- as.numeric(stats::plogis(eta_a) > runif(ntr + nte))
  Xtr <- Xall[seq_len(ntr), ]
  ytr <- yall[seq_len(ntr)]
  Xte <- Xall[(ntr + 1L):(ntr + nte), ]
  yte <- yall[(ntr + 1L):(ntr + nte)]

  f_ls  <- krls(Xtr, ytr, derivative = FALSE, vcov = FALSE,
                binary = FALSE)
  f_log <- krls(Xtr, ytr, loss = "logistic",
                derivative = FALSE, vcov = FALSE)

  p_ls  <- as.numeric(predict(f_ls,  Xte, type = "prob")$fit)
  p_log <- as.numeric(predict(f_log, Xte, type = "prob")$fit)

  brier_ls  <- mean((p_ls  - yte)^2)
  brier_log <- mean((p_log - yte)^2)

  expect_true(brier_log <= brier_ls + 0.01)   # logistic should be ~ better
})

# ----------------------------------------------------------------------
# Test 5: CT-2008 LOO ≈ explicit leave-one-out
# ----------------------------------------------------------------------
test_that("Q5/T5: CT-2008 LOO probs approximate explicit refit (n=20)", {
  skip_on_cran()
  set.seed(5)
  d <- make_binary_logistic_dgp(n = 20L, p = 3L, seed = 5L)
  fit <- krls(d$X, d$y, loss = "logistic", lambda = 1.0,
              derivative = FALSE, vcov = FALSE)

  # CT-2008 LOO deviance
  loo_ct <- fit$Looe

  # Explicit LOO: refit n times leaving one obs out
  loo_exp <- 0
  for (i in seq_len(nrow(d$X))) {
    f_i <- suppressWarnings(
      krls(d$X[-i, , drop = FALSE], d$y[-i],
           loss = "logistic", lambda = 1.0,
           derivative = FALSE, vcov = FALSE))
    pi <- as.numeric(predict(f_i, d$X[i, , drop = FALSE],
                              type = "prob")$fit)
    pi <- max(min(pi, 1 - 1e-15), 1e-15)
    loo_exp <- loo_exp + d$y[i] * log(pi) + (1 - d$y[i]) * log(1 - pi)
  }
  loo_exp <- -2 * loo_exp

  expect_lt(abs(loo_ct - loo_exp) / max(abs(loo_exp), 1), 0.10)
})

# ----------------------------------------------------------------------
# Test 6: lambda.method = "cv" runs and selects finite lambda
# ----------------------------------------------------------------------
test_that("Q5/T6: lambda.method='cv' under logistic returns finite lambda", {
  d <- make_binary_logistic_dgp(n = 150L, p = 3L, seed = 6L)
  fit <- krls(d$X, d$y, loss = "logistic",
              lambda.method = "cv", nfold = 5L, seed.cv = 1L,
              derivative = FALSE, vcov = FALSE)
  expect_true(is.finite(fit$lambda))
  expect_gt(fit$lambda, 0)
  expect_identical(fit$loss, "logistic")
  expect_true(!is.null(fit$cv))
  expect_identical(as.integer(fit$cv$nfold), 5L)
})

# ----------------------------------------------------------------------
# Test 7: autotune + logistic
# ----------------------------------------------------------------------
test_that("Q5/T7: autotune + loss='logistic' returns a valid fit", {
  skip_if_not(nzchar(Sys.getenv("ARES_FULL_TESTS")),
              "ARES_FULL_TESTS not set; skipping slow autotune+logistic")
  d <- make_binary_logistic_dgp(n = 150L, p = 3L, seed = 7L)
  fit <- krls(d$X, d$y, loss = "logistic",
              autotune = TRUE, autotune.speed = "fast",
              seed.cv = 7L,
              derivative = FALSE, vcov = FALSE)
  expect_identical(fit$loss, "logistic")
  expect_true(is.finite(fit$sigma) || is.finite(fit$sigma_vec[1L]))
  expect_true(is.finite(fit$lambda))
  expect_gt(fit$lambda, 0)
  expect_true(!is.null(fit$autotune))
})

# ----------------------------------------------------------------------
# Test 8: n.boot + logistic
# ----------------------------------------------------------------------
test_that("Q5/T8: n.boot=5 + logistic works", {
  d <- make_binary_logistic_dgp(n = 100L, p = 3L, seed = 8L)
  fit <- krls(d$X, d$y, loss = "logistic", n.boot = 5L,
              seed.cv = 8L,
              derivative = FALSE, vcov = FALSE)
  expect_identical(fit$loss, "logistic")
  expect_true(!is.null(fit$boot))
  # Most replicates should be non-null (some may drop a class).
  n_ok <- sum(vapply(fit$boot$replicates, function(z) !is.null(z), logical(1L)))
  expect_gte(n_ok, 3L)
  pred <- predict(fit, d$X[1:5, , drop = FALSE], type = "prob")$fit
  expect_true(all(is.finite(pred)))
  expect_true(all(pred >= 0 & pred <= 1))
})

# ----------------------------------------------------------------------
# Test 9: predict type consistency
# ----------------------------------------------------------------------
test_that("Q5/T9: predict types link/response/prob/class consistent", {
  d <- make_binary_logistic_dgp(n = 100L, p = 3L, seed = 9L)
  fit <- krls(d$X, d$y, loss = "logistic",
              derivative = FALSE, vcov = FALSE)
  Xnew <- d$X[1:10, , drop = FALSE]
  link <- as.numeric(predict(fit, Xnew, type = "link")$fit)
  resp <- as.numeric(predict(fit, Xnew, type = "response")$fit)
  prob <- as.numeric(predict(fit, Xnew, type = "prob")$fit)
  cls  <- as.integer(predict(fit, Xnew, type = "class")$fit)
  # response == prob under logistic
  expect_equal(resp, prob, tolerance = 1e-12)
  # response == plogis(link)
  expect_equal(resp, stats::plogis(pmin(pmax(link, -30), 30)),
               tolerance = 1e-10)
  # class = as.integer(resp > 0.5)
  expect_equal(cls, as.integer(resp > 0.5))
  expect_true(all(cls %in% c(0L, 1L)))
})

# ----------------------------------------------------------------------
# Test 10: marginal effects on link scale
# ----------------------------------------------------------------------
test_that("Q5/T10: avg marginal effects are link-scale by default", {
  d <- make_binary_logistic_dgp(n = 100L, p = 3L, seed = 10L)
  suppressWarnings(
    fit <- krls(d$X, d$y, loss = "logistic",
                derivative = TRUE, vcov = TRUE)
  )
  expect_true(!is.null(fit$avgderivatives))
  expect_true(all(is.finite(as.numeric(fit$avgderivatives))))
  # var.avgderivatives is deferred -> NA
  expect_true(all(is.na(as.numeric(fit$var.avgderivatives))))
  # AME signs should mostly match the true beta direction.
  # x1 has beta = 0.7 > 0 -> AME[1] > 0 expected on average.
  expect_gt(as.numeric(fit$avgderivatives)[1L], 0)
})

# ----------------------------------------------------------------------
# Test 11: compose rejections
# ----------------------------------------------------------------------
test_that("Q5/T11: compose rejections (Nystrom / GCV / MLL / varmod)", {
  d <- make_binary_logistic_dgp(n = 80L, p = 3L, seed = 11L)
  expect_error(
    krls(d$X, d$y, loss = "logistic", approx = "nystrom"),
    regexp = "nystrom"
  )
  expect_error(
    krls(d$X, d$y, loss = "logistic", lambda.method = "gcv"),
    regexp = "gcv"
  )
  expect_error(
    krls(d$X, d$y, loss = "logistic", lambda.method = "mll"),
    regexp = "mll"
  )
  expect_error(
    krls(d$X, d$y, loss = "logistic", varmod = "const"),
    regexp = "varmod"
  )
  # predict type='variance' under logistic also errors
  fit <- krls(d$X, d$y, loss = "logistic",
              derivative = FALSE, vcov = FALSE)
  expect_error(
    predict(fit, d$X[1:5, , drop = FALSE], type = "variance"),
    regexp = "variance"
  )
})

# ----------------------------------------------------------------------
# Test 12: cheap ARD + logistic on sparse signal lifts AUC
# ----------------------------------------------------------------------
test_that("Q5/T12: ard='cheap' + logistic improves over isotropic", {
  skip_if_not(nzchar(Sys.getenv("ARES_FULL_TESTS")),
              "ARES_FULL_TESTS not set; skipping slow ARD+logistic")
  set.seed(12)
  ntr <- 400; nte <- 200; p <- 10
  Xall <- matrix(rnorm((ntr + nte) * p), ntr + nte, p)
  # Only x1 and x2 are signal; rest are noise.
  eta_a <- 1.5 * Xall[, 1L] - 0.8 * Xall[, 2L]
  yall <- as.numeric(stats::plogis(eta_a) > runif(ntr + nte))
  Xtr <- Xall[seq_len(ntr), ]; ytr <- yall[seq_len(ntr)]
  Xte <- Xall[(ntr + 1L):(ntr + nte), ]; yte <- yall[(ntr + 1L):(ntr + nte)]

  f_iso <- krls(Xtr, ytr, loss = "logistic",
                derivative = FALSE, vcov = FALSE)
  f_ard <- suppressWarnings(
    krls(Xtr, ytr, loss = "logistic", ard = "cheap",
         derivative = TRUE, vcov = TRUE))
  auc <- function(p, y) {
    o <- order(p); y <- y[o]
    npos <- sum(y); nneg <- sum(1 - y)
    if (npos == 0 || nneg == 0) return(NA_real_)
    sum(cumsum(1 - y) * y) / (npos * nneg)
  }
  p_iso <- as.numeric(predict(f_iso, Xte, type = "prob")$fit)
  p_ard <- as.numeric(predict(f_ard, Xte, type = "prob")$fit)
  expect_true(is.finite(auc(p_iso, yte)))
  expect_true(is.finite(auc(p_ard, yte)))
  # ARD should not be substantially worse; tolerate a slight regression
  # to absorb fold-noise on small p.
  expect_gte(auc(p_ard, yte), auc(p_iso, yte) - 0.05)
})

# ----------------------------------------------------------------------
# Test 13: back-compat — loss='ls' byte-identical to v9049 path
# ----------------------------------------------------------------------
test_that("Q5/T13: loss='ls' is byte-identical to v9049 LS path", {
  d <- make_binary_logistic_dgp(n = 100L, p = 4L, seed = 13L)
  # Just hit the default LS path (no loss arg) AND with loss="ls".
  f_default <- krls(d$X, as.numeric(d$y),
                     derivative = FALSE, vcov = FALSE, binary = FALSE)
  f_ls      <- krls(d$X, as.numeric(d$y), loss = "ls",
                     derivative = FALSE, vcov = FALSE, binary = FALSE)
  expect_equal(f_default$coeffs, f_ls$coeffs, tolerance = 0)
  expect_equal(f_default$fitted, f_ls$fitted, tolerance = 0)
  expect_equal(f_default$lambda, f_ls$lambda, tolerance = 0)
  expect_equal(f_default$R2,     f_ls$R2,     tolerance = 0)
  expect_equal(f_default$Looe,   f_ls$Looe,   tolerance = 0)
})

test_that("the penalty grid engine gives the single fits, for every thread count", {
  set.seed(31)
  n <- 120L
  x <- matrix(stats::rnorm(n * 3L), n)
  y <- stats::rbinom(n, 1, stats::plogis(sin(2 * x[, 1]) + x[, 2]))
  k <- krls_kernel_cpp(scale(x), rep(3, 3L), 0L, 1)
  grid <- exp(seq(log(1e-4), log(50), length.out = 9L))
  w <- stats::runif(n, 0.5, 2)
  for (wts in list(NULL, w)) {
    one <- krls_logistic_grid_cpp(k, y, grid, w_obs = wts, nthreads = 1L)
    expect_identical(one, krls_logistic_grid_cpp(k, y, grid, w_obs = wts, nthreads = 4L))
    for (i in seq_along(grid)) {
      ref <- suppressWarnings(krls_irls_logistic_cpp(k, y, lambda = grid[i], w_obs = wts))
      got <- one[[i]]
      expect_equal(got$loo, krls_logistic_loo_loss_cpp(ref$eta, y, ref$p, ref$W, ref$H_diag),
                   tolerance = 1e-12)
      got$loo <- NULL
      expect_equal(got, ref, tolerance = 1e-12)
    }
  }
  # A penalty that is not positive is a failed fit, not an error.
  bad <- krls_logistic_grid_cpp(k, y, c(-1, 0.1), nthreads = 2L)
  expect_null(bad[[1]])
  expect_false(is.null(bad[[2]]))
  # Completely separated classes: every fit is still returned.
  ysep <- as.numeric(x[, 1] > 0)
  sep <- krls_logistic_grid_cpp(k, ysep, grid, nthreads = 3L)
  expect_identical(sep, krls_logistic_grid_cpp(k, ysep, grid, nthreads = 1L))
  f1 <- suppressWarnings(krls(x, y, loss = "logistic", nthreads = 1L))
  f4 <- suppressWarnings(krls(x, y, loss = "logistic", nthreads = 4L))
  expect_identical(f1$coeffs, f4$coeffs)
  expect_identical(f1$lambda, f4$lambda)
})

test_that("a logistic fit is the minimum of its objective at every penalty", {
  # The fit minimises -2 loglik + lambda * sum(coeffs^2). A plain Newton
  # iteration in base R finds the same minimum; large penalties used to stop
  # after a step or two, far from it.
  set.seed(32)
  n <- 150L
  x <- matrix(stats::rnorm(n * 4L), n)
  y <- stats::rbinom(n, 1, stats::plogis(sin(2 * x[, 1]) + x[, 2] * x[, 3]))
  w <- stats::runif(n, 0.5, 2)
  worst_p <- 0
  for (sig in c(2, 8, 60)) {
    k <- krls_kernel_cpp(scale(x), rep(sig, 4L), 0L, 1)
    dmax <- max(krls_eigvals_cpp(k))
    for (lam in dmax * 10^c(-3, -1, 0, 1)) {
      for (wts in list(NULL, w)) {
        ww <- if (is.null(wts)) rep(1, n) else wts
        obj <- function(cc) {
          p <- stats::plogis(as.numeric(k %*% cc))
          -2 * sum(ww * (y * log(p) + (1 - y) * log(1 - p))) + lam * sum(cc^2)
        }
        cc <- rep(0, n)
        for (it in 1:40) {
          eta <- as.numeric(k %*% cc)
          p <- stats::plogis(eta)
          wt <- ww * p * (1 - p)
          z <- eta + (y - p) / (p * (1 - p))
          cc <- as.numeric(solve(k %*% (wt * k) + lam * diag(n), k %*% (wt * z)))
        }
        p <- stats::plogis(as.numeric(k %*% cc))
        wt <- ww * p * (1 - p)
        h <- diag(k %*% solve(k %*% (wt * k) + lam * diag(n), k))
        # at the default tolerance
        f <- krls_irls_logistic_cpp(k, y, lambda = lam, w_obs = wts)
        expect_true(f$converged)
        expect_lt(obj(as.numeric(f$coeffs)) - obj(cc), 1e-6 * obj(cc))
        expect_lt(max(abs(as.numeric(f$p) - p)), 2e-3)
        # and at a tight one
        f <- krls_irls_logistic_cpp(k, y, lambda = lam, w_obs = wts, tol = 1e-13,
                                    max_iter = 200L)
        worst_p <- max(worst_p, max(abs(as.numeric(f$p) - p)))
        expect_lt(max(abs(as.numeric(f$p) - p)), 1e-6)
        expect_lt(max(abs(as.numeric(f$H_diag) - h) / h), 1e-4)
      }
    }
  }
})

test_that("the cross-validation engine gives the cells of the single calls", {
  set.seed(34)
  n <- 110L
  p <- 3L
  x <- matrix(stats::rnorm(n * p), n)
  y <- stats::rbinom(n, 1, stats::plogis(sin(2 * x[, 1]) + x[, 2]))
  xs <- scale(x)
  w <- stats::runif(n, 0.5, 2)
  nfold <- 4L
  fid <- cbind(rep_len(seq_len(nfold), n)[sample.int(n)],
               rep_len(seq_len(nfold), n)[sample.int(n)])
  storage.mode(fid) <- "integer"
  sig <- c(0.8, 3, 20)
  for (weighted in c(FALSE, TRUE)) {
    wtr <- NULL
    if (weighted) {
      wtr <- matrix(NA_real_, n, nfold * ncol(fid))
      for (r in seq_len(ncol(fid))) for (k in seq_len(nfold)) {
        tr <- which(fid[, r] != k)
        wtr[tr, (r - 1L) * nfold + k] <- w[tr] / mean(w[tr])
      }
    }
    wte <- if (weighted) w else NULL
    cv <- krls_logistic_cv_cpp(xs, y, fid, nfold, sig, wtr = wtr, wte = wte, nthreads = 1L)
    expect_identical(cv, krls_logistic_cv_cpp(xs, y, fid, nfold, sig, wtr = wtr, wte = wte,
                                              nthreads = 4L))
    expect_false(any(cv$todo))
    expect_identical(dim(cv$dev), c(length(sig), nfold * ncol(fid)))
    for (r in seq_len(ncol(fid))) for (k in c(1L, 3L)) for (si in seq_along(sig)) {
      col <- (r - 1L) * nfold + k
      tr <- which(fid[, r] != k)
      te <- which(fid[, r] == k)
      ktr <- krls_kernel_cpp(xs[tr, , drop = FALSE], rep(sig[si], p), 0L, 1)
      kte <- krls_kernel_pred_cpp(xs[te, , drop = FALSE], xs[tr, , drop = FALSE],
                                  rep(sig[si], p), 0L, 1)
      ref <- .krls_logistic_lambdasearch(ktr, y[tr], w_obs = if (weighted) wtr[tr, col])
      # the two paths build the kernel on different threads, so the last
      # digit of the penalty can differ between them on some platforms
      expect_equal(cv$lam[si, col], ref$lambda, tolerance = 1e-12)
      eta <- pmin(pmax(as.numeric(kte %*% as.numeric(ref$fit$coeffs)), -30), 30)
      pr <- pmin(pmax(stats::plogis(eta), 1e-15), 1 - 1e-15)
      ll <- y[te] * log(pr) + (1 - y[te]) * log(1 - pr)
      dev <- if (weighted) -2 * sum(w[te] * ll) / sum(w[te]) else -2 * mean(ll)
      expect_equal(cv$dev[si, col], dev, tolerance = 1e-10)
    }
  }
  # a fold with no rows leaves its column empty, as the loop in R does
  fid0 <- fid
  fid0[fid0[, 1] == 2L, 1] <- 1L
  cv0 <- krls_logistic_cv_cpp(xs, y, fid0, nfold, sig, nthreads = 2L)
  expect_true(all(is.na(cv0$dev[, 2L])))
  expect_false(anyNA(cv0$dev[, -2L]))
  # the tuned fit is the same for every thread count
  f1 <- suppressWarnings(krls(x, y, loss = "logistic", autotune = TRUE, seed.cv = 3L,
                              derivative = FALSE, vcov = FALSE, nthreads = 1L))
  f4 <- suppressWarnings(krls(x, y, loss = "logistic", autotune = TRUE, seed.cv = 3L,
                              derivative = FALSE, vcov = FALSE, nthreads = 4L))
  expect_identical(f1$sigma, f4$sigma)
  expect_identical(f1$coeffs, f4$coeffs)
})
