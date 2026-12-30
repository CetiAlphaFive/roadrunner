# lda() and qda() against their formal specification in dev/lean/core/RR/Lda.
#
# What Lean proves is listed in dev/lean/core/README-lda.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Lda/Golden.lean, whose class means, covariance
#     matrices, discriminant coefficients, scores and predicted classes are
#     proved exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions must agree with the C++
#     engine on random data (tied values, repeated rows, unequal classes,
#     supplied priors, dropped directions);
#  3. the proved consequences (scatter decomposition, optimality of the class
#     means, the whitening identities, Fisher's direction, the invariances)
#     are evaluated numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-lda-golden.R")))

# ---- the definitions of RR/Lda/Basic.lean and RR/Lda/Score.lean -------------
# X is the predictor matrix, y an integer vector of classes 1..K.
spec_count <- function(y, g) sum(ifelse(y == g, 1, 0))               # RR.Lda.count
spec_class_sum <- function(X, y, g)                                  # RR.Lda.classSum
  vapply(seq_len(ncol(X)), function(j) sum(ifelse(y == g, X[, j], 0)), 1)
spec_class_mean <- function(X, y, g)                                 # RR.Lda.classMean
  spec_class_sum(X, y, g) / spec_count(y, g)
spec_centred <- function(X, y, i) X[i, ] - spec_class_mean(X, y, y[i])  # RR.Lda.centred
spec_within <- function(X, y) {                                      # RR.Lda.withinScatter
  W <- matrix(0, ncol(X), ncol(X))
  for (i in seq_len(nrow(X))) { d <- spec_centred(X, y, i); W <- W + outer(d, d) }
  W
}
spec_class_scatter <- function(X, y, g) {                            # RR.Lda.classScatter
  W <- matrix(0, ncol(X), ncol(X))
  for (i in seq_len(nrow(X))) if (y[i] == g) { d <- spec_centred(X, y, i); W <- W + outer(d, d) }
  W
}
spec_pooled <- function(X, y, K) (1 / (nrow(X) - K)) * spec_within(X, y)   # RR.Lda.pooledCov
spec_class_cov <- function(X, y, g)                                  # RR.Lda.classCov
  (1 / (spec_count(y, g) - 1)) * spec_class_scatter(X, y, g)
spec_prop_prior <- function(y, g, n) spec_count(y, g) / n            # RR.Lda.propPrior
spec_grand_mean <- function(prior, M)                                # RR.Lda.grandMean
  vapply(seq_len(ncol(M)), function(j) sum(prior * M[, j]), 1)
spec_maha <- function(P, d) sum(d * as.numeric(P %*% d))             # RR.Lda.maha
spec_lda_score <- function(P, M, c, x, g) c[g] - spec_maha(P, x - M[g, ]) / 2   # RR.Lda.ldaScore
spec_lda_coef <- function(P, M, g) as.numeric(P %*% M[g, ])          # RR.Lda.ldaCoef
spec_lda_intercept <- function(P, M, c, g) c[g] - spec_maha(P, M[g, ]) / 2     # RR.Lda.ldaIntercept
spec_lin_score <- function(P, M, c, x, g)                            # RR.Lda.linScore
  spec_lda_intercept(P, M, c, g) + sum(spec_lda_coef(P, M, g) * x)
spec_disc_score <- function(S, xbar, M, c, x, g) {                   # RR.Lda.discScore
  z <- as.numeric((x - xbar) %*% S)
  zg <- as.numeric((M[g, ] - xbar) %*% S)
  c[g] - sum((z - zg)^2) / 2
}
spec_qda_score <- function(P, M, ld, c, x, g)                        # RR.Lda.qdaScore
  c[g] - ld[g] - spec_maha(P[[g]], x - M[g, ]) / 2
spec_qda_score_code <- function(S, M, ld, c, x, g)                   # RR.Lda.qdaScoreCode
  c[g] - ld[g] - sum(as.numeric((x - M[g, ]) %*% S[[g]])^2) / 2
spec_is_pred <- function(s, g)                                       # RR.Lda.IsPred
  all(s <= s[g]) && all(s[seq_len(g - 1L)] < s[g])
spec_pred <- function(s) which(vapply(seq_along(s), function(g) spec_is_pred(s, g), NA))
spec_softmax <- function(s) exp(s) / sum(exp(s))                     # RR.Lda.softmax
spec_affine <- function(A, b, X) t(apply(X, 1, function(x) as.numeric(A %*% x) + b))  # RR.Lda.affine

un <- function(x) { dimnames(x) <- NULL; names(x) <- NULL; x }
rows <- function(X, f) do.call(rbind, lapply(seq_len(nrow(X)), function(t) f(X[t, ])))
class_means <- function(X, y, K) do.call(rbind, lapply(seq_len(K), function(g) spec_class_mean(X, y, g)))

# random data with tied predictor values, a repeated row and unequal classes
rand_data <- function(seed, n = 40L, p = 3L, K = 3L) {
  set.seed(seed)
  y <- c(seq_len(K), sample.int(K, n - K, replace = TRUE, prob = seq_len(K)))
  y <- pmin(y, K)
  centres <- matrix(round(rnorm(K * p), 1), K, p)
  X <- centres[y, , drop = FALSE] + matrix(round(rnorm(n * p), 1), n, p)
  X[n, ] <- X[n - 1L, ]
  y[n] <- y[n - 1L]
  # every class needs p + 1 rows for qda
  while (any(tabulate(y, K) < p + 2L)) {
    g <- which.min(tabulate(y, K)); i <- which(y == which.max(tabulate(y, K)))[1L]; y[i] <- g
  }
  list(X = X, y = y, f = factor(y, levels = seq_len(K)), n = n, p = p, K = K,
       Xnew = matrix(round(rnorm(12 * p, sd = 2), 1), 12, p))
}

# ---- 1. the worked examples -------------------------------------------------

test_that("lda() reproduces the worked examples proved in Lean", {
  for (nm in names(golden())) {
    e <- golden()[[nm]]
    K <- length(e$counts)
    f <- factor(e$y, levels = seq_len(K))
    fit <- lda(e$x, f, nthreads = 1L)
    expect_equal(un(fit$counts), e$counts, info = nm)
    expect_equal(un(fit$means), e$means, tolerance = 1e-12, info = nm)
    expect_equal(un(fit$prior), e$counts / sum(e$counts), tolerance = 1e-14, info = nm)
    # scaling' C scaling = 1 with the proved pooled covariance (scaling_spherical)
    S <- un(fit$scaling)
    expect_equal(t(S) %*% e$pooled %*% S, diag(ncol(S)), tolerance = 1e-10, info = nm)
    # log posterior odds = difference of the linear discriminant functions + log prior odds
    for (prior in list(e$counts / sum(e$counts), rep(1 / K, K), rev(seq_len(K)) / sum(seq_len(K)))) {
      fit <- lda(e$x, f, prior = prior, nthreads = 1L)
      post <- un(predict(fit, e$newx))
      for (g in 2:K) {
        want <- e$lin[, g] - e$lin[, 1] + log(prior[g] / prior[1])
        expect_equal(log(post[, g] / post[, 1]), want, tolerance = 1e-9, info = nm)
        expect_equal(log(post[, g] / post[, 1]), e$score[, g] - e$score[, 1] + log(prior[g] / prior[1]),
                     tolerance = 1e-9, info = nm)
      }
    }
    # with equal priors the proved classes are the code's (ties checked apart)
    fit <- lda(e$x, f, prior = rep(1 / K, K), nthreads = 1L)
    cls <- as.integer(predict(fit, e$newx, type = "class"))
    expect_identical(cls[!e$tie], as.integer(e$pred)[!e$tie], info = nm)
    post <- un(predict(fit, e$newx))
    if (any(e$tie))
      expect_equal(post[e$tie, 1], post[e$tie, 2], tolerance = 1e-12, info = nm)
    # the R copies of the definitions give the proved numbers too
    expect_equal(spec_within(e$x, e$y), e$within, tolerance = 1e-12, info = nm)
    expect_equal(spec_pooled(e$x, e$y, K), e$pooled, tolerance = 1e-12, info = nm)
    expect_equal(solve(e$pooled), e$prec, tolerance = 1e-12, info = nm)
    for (g in seq_len(K)) {
      expect_equal(spec_lda_coef(e$prec, e$means, g), e$coef[g, ], tolerance = 1e-12, info = nm)
      expect_equal(spec_lda_intercept(e$prec, e$means, rep(0, K), g), e$intercept[g],
                   tolerance = 1e-12, info = nm)
    }
    for (t in seq_len(nrow(e$newx)))
      expect_identical(spec_pred(e$score[t, ]), as.integer(e$pred[t]), info = nm)
  }
})

test_that("qda() reproduces the worked examples proved in Lean", {
  for (nm in names(golden())) {
    e <- golden()[[nm]]
    K <- length(e$counts)
    f <- factor(e$y, levels = seq_len(K))
    fit <- qda(e$x, f, nthreads = 1L)
    expect_equal(un(fit$means), e$means, tolerance = 1e-12, info = nm)
    # ldet is half the log-determinant of the class covariance (ldet_eq)
    expect_equal(un(fit$ldet), log(sqrt(e$dets)), tolerance = 1e-10, info = nm)
    for (g in seq_len(K)) {
      Sg <- un(fit$scaling[, , g])
      expect_true(all(Sg[lower.tri(Sg)] == 0), info = nm)
      # S_g S_g' is the inverse class covariance (qda_scaling_inv)
      expect_equal(Sg %*% t(Sg), e$class_prec[[g]], tolerance = 1e-9, info = nm)
      expect_equal(spec_class_cov(e$x, e$y, g), e$class_cov[[g]], tolerance = 1e-12, info = nm)
      expect_equal(det(e$class_cov[[g]]), e$dets[g], tolerance = 1e-12, info = nm)
    }
    for (prior in list(e$counts / sum(e$counts), rep(1 / K, K))) {
      fit <- qda(e$x, f, prior = prior, nthreads = 1L)
      post <- un(predict(fit, e$newx))
      for (g in 2:K) {
        want <- e$qscore[, g] - e$qscore[, 1] - (log(e$dets[g]) - log(e$dets[1])) / 2 +
          log(prior[g] / prior[1])
        ok <- post[, g] > 1e-200 & post[, 1] > 1e-200   # both representable
        expect_true(sum(ok) >= 2L, info = nm)
        expect_equal(log(post[ok, g] / post[ok, 1]), want[ok], tolerance = 1e-9, info = nm)
      }
    }
    # equal priors: the classes are those of the proved scores less half the log
    # of the proved determinants (in exA the determinants are equal, and the
    # classes are the ones proved in Lean)
    fit <- qda(e$x, f, prior = rep(1 / K, K), nthreads = 1L)
    cls <- as.integer(predict(fit, e$newx, type = "class"))
    full <- sweep(e$qscore, 2, log(e$dets) / 2)
    expect_identical(cls[!e$qtie],
                     vapply(which(!e$qtie), function(t) spec_pred(full[t, ]), 1L), info = nm)
    if (length(unique(e$dets)) == 1L)
      expect_identical(cls[!e$qtie], as.integer(e$qpred)[!e$qtie], info = nm)
  }
})

# ---- 2. the definitions against the engine ----------------------------------

test_that("the Lean definitions agree with lda() on random data", {
  cfg <- list(c(40, 3, 3), c(30, 2, 2), c(60, 4, 2), c(50, 2, 4), c(45, 1, 3), c(70, 5, 4))
  for (k in seq_along(cfg)) {
    d <- rand_data(100 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    for (use_prior in c(FALSE, TRUE)) {
      info <- sprintf("config %d, prior %s", k, use_prior)
      prior <- if (use_prior) rev(seq_len(d$K)) / sum(seq_len(d$K)) else
        vapply(seq_len(d$K), function(g) spec_prop_prior(d$y, g, d$n), 1)
      fit <- if (use_prior) lda(d$X, d$f, prior = prior, nthreads = 1L) else lda(d$X, d$f, nthreads = 1L)
      M <- class_means(d$X, d$y, d$K)
      expect_equal(un(fit$counts), vapply(seq_len(d$K), function(g) spec_count(d$y, g), 1), info = info)
      expect_equal(un(fit$means), M, tolerance = 1e-12, info = info)
      expect_equal(un(fit$prior), prior, tolerance = 1e-14, info = info)
      expect_equal(un(fit$xbar), spec_grand_mean(prior, M), tolerance = 1e-12, info = info)
      expect_equal(un(fit$zmeans), sweep(M, 2, spec_grand_mean(prior, M)) %*% un(fit$scaling),
                   tolerance = 1e-10, info = info)
      C <- spec_pooled(d$X, d$y, d$K)
      P <- solve(C)
      S <- un(fit$scaling)
      lp <- log(prior)
      post <- un(predict(fit, d$Xnew))
      # the engine's own formula (discScore) ...
      want_disc <- rows(d$Xnew, function(x)
        spec_softmax(vapply(seq_len(d$K), function(g) spec_disc_score(S, un(fit$xbar), M, lp, x, g), 1)))
      expect_equal(post, want_disc, tolerance = 1e-10, info = info)
      # ... and the direct formula with the full inverse covariance (discScore_eq)
      sc <- rows(d$Xnew, function(x)
        vapply(seq_len(d$K), function(g) spec_lda_score(P, M, lp, x, g), 1))
      expect_equal(post, rows(sc, spec_softmax), tolerance = 1e-8, info = info)
      # hypotheses of discScore_eq: T T' = P - S S' is positive semidefinite and
      # every class mean has the coordinates of xbar along it
      TT <- P - S %*% t(S)
      expect_true(min(eigen((TT + t(TT)) / 2, symmetric = TRUE)$values) > -1e-8 * max(abs(P)), info = info)
      for (g in seq_len(d$K)) {
        dm <- M[g, ] - un(fit$xbar)
        expect_lt(abs(spec_maha(TT, dm)), 1e-8 * (1 + spec_maha(P, dm)))
      }
      # scaling makes the pooled covariance spherical (scaling_spherical)
      expect_equal(t(S) %*% C %*% S, diag(ncol(S)), tolerance = 1e-9, info = info)
      # predicted class: IsPred on the posterior, and on the scores (isPred_softmax)
      cls <- as.integer(predict(fit, d$Xnew, type = "class"))
      expect_identical(cls, vapply(seq_len(nrow(post)), function(t) spec_pred(post[t, ]), 1L), info = info)
      gap <- apply(sc, 1, function(s) diff(sort(s, decreasing = TRUE)[2:1]))
      clear <- gap > 1e-6
      expect_identical(cls[clear], vapply(which(clear), function(t) spec_pred(sc[t, ]), 1L), info = info)
      # the score is linear up to a common term (ldaScore_eq_lin)
      lin <- rows(d$Xnew, function(x)
        vapply(seq_len(d$K), function(g) spec_lin_score(P, M, lp, x, g), 1))
      common <- vapply(seq_len(nrow(d$Xnew)), function(t) spec_maha(P, d$Xnew[t, ]) / 2, 1)
      expect_equal(sc, lin - common, tolerance = 1e-9, info = info)
      expect_equal(rowSums(post), rep(1, nrow(post)), tolerance = 1e-12, info = info)
    }
  }
})

test_that("the Lean definitions agree with qda() on random data", {
  cfg <- list(c(40, 3, 3), c(30, 2, 2), c(60, 4, 2), c(50, 2, 4), c(45, 1, 3))
  for (k in seq_along(cfg)) {
    d <- rand_data(200 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    for (use_prior in c(FALSE, TRUE)) {
      info <- sprintf("config %d, prior %s", k, use_prior)
      prior <- if (use_prior) rev(seq_len(d$K)) / sum(seq_len(d$K)) else
        vapply(seq_len(d$K), function(g) spec_prop_prior(d$y, g, d$n), 1)
      fit <- if (use_prior) qda(d$X, d$f, prior = prior, nthreads = 1L) else qda(d$X, d$f, nthreads = 1L)
      M <- class_means(d$X, d$y, d$K)
      expect_equal(un(fit$means), M, tolerance = 1e-12, info = info)
      Cg <- lapply(seq_len(d$K), function(g) spec_class_cov(d$X, d$y, g))
      Pg <- lapply(Cg, solve)
      Sg <- lapply(seq_len(d$K), function(g) matrix(un(fit$scaling)[, , g], d$p, d$p))
      ld <- un(fit$ldet)
      for (g in seq_len(d$K)) {
        expect_equal(Sg[[g]] %*% t(Sg[[g]]) %*% Cg[[g]], diag(d$p), tolerance = 1e-8, info = info)
        # ldet_eq: R = S_g^-1 is upper triangular with R'R = C_g
        R <- solve(Sg[[g]])
        expect_equal(t(R) %*% R, Cg[[g]], tolerance = 1e-8, info = info)
        expect_equal(sum(log(abs(diag(R)))), ld[g], tolerance = 1e-9, info = info)
        expect_equal(ld[g], log(sqrt(det(Cg[[g]]))), tolerance = 1e-8, info = info)
      }
      lp <- log(prior)
      post <- un(predict(fit, d$Xnew))
      sc_code <- rows(d$Xnew, function(x)
        vapply(seq_len(d$K), function(g) spec_qda_score_code(Sg, M, ld, lp, x, g), 1))
      sc <- rows(d$Xnew, function(x)
        vapply(seq_len(d$K), function(g) spec_qda_score(Pg, M, ld, lp, x, g), 1))
      expect_equal(post, rows(sc_code, spec_softmax), tolerance = 1e-10, info = info)
      expect_equal(sc_code, sc, tolerance = 1e-7, info = info)                # qdaScoreCode_eq
      expect_equal(post, rows(sc, spec_softmax), tolerance = 1e-6, info = info)
      cls <- as.integer(predict(fit, d$Xnew, type = "class"))
      expect_identical(cls, vapply(seq_len(nrow(post)), function(t) spec_pred(post[t, ]), 1L), info = info)
      expect_equal(rowSums(post), rep(1, nrow(post)), tolerance = 1e-12, info = info)
    }
  }
})

test_that("ties go to the first class, and edge cases follow the definitions", {
  obj <- list(classes = c("a", "b", "c"), lev = c("a", "b", "c"))
  nd <- list(mask = NULL)
  post <- rbind(c(0.4, 0.4, 0.2), c(0.2, 0.4, 0.4), c(1, 1, 1) / 3, c(0.25, 0.5, 0.25),
                c(0.5 - 1e-9, 0.5, 1e-9))
  cls <- as.integer(roadrunner:::.da_finish(post, nd, obj, "class"))
  expect_identical(cls, vapply(seq_len(nrow(post)), function(t) spec_pred(post[t, ]), 1L))
  expect_identical(cls, c(1L, 2L, 1L, 2L, 2L))

  # a class with prior zero gets posterior zero; the others follow the direct formula
  d <- rand_data(301, 50, 3, 3)
  prior <- c(0.5, 0, 0.5)
  fit <- lda(d$X, d$f, prior = prior, nthreads = 1L)
  post <- un(predict(fit, d$Xnew))
  M <- class_means(d$X, d$y, d$K)
  P <- solve(spec_pooled(d$X, d$y, d$K))
  want <- rows(d$Xnew, function(x)
    spec_softmax(vapply(seq_len(d$K), function(g) spec_lda_score(P, M, log(prior), x, g), 1)))
  expect_equal(post, want, tolerance = 1e-8)
  expect_identical(post[, 2], rep(0, nrow(post)))

  # a level without rows is dropped: the fit is the fit on the classes present
  f4 <- factor(d$y, levels = 1:4)
  expect_warning(fit4 <- lda(d$X, f4, nthreads = 1L), "no rows")
  fit3 <- lda(d$X, d$f, nthreads = 1L)
  expect_equal(un(predict(fit4, d$Xnew)), un(predict(fit3, d$Xnew)), tolerance = 1e-12)
  expect_identical(levels(predict(fit4, d$Xnew, type = "class")), as.character(1:4))

  # collinear predictors: lda drops a direction and still uses its own formula
  Xc <- cbind(d$X, d$X[, 1] + d$X[, 2])
  expect_warning(fitc <- lda(Xc, d$f, nthreads = 1L), "collinear")
  expect_identical(fitc$rank, 3L)
  newc <- cbind(d$Xnew, d$Xnew[, 1] + d$Xnew[, 2])
  Mc <- class_means(Xc, d$y, d$K)
  lp <- log(un(fitc$prior))
  want <- rows(newc, function(x)
    spec_softmax(vapply(seq_len(d$K), function(g)
      spec_disc_score(un(fitc$scaling), un(fitc$xbar), Mc, lp, x, g), 1)))
  expect_equal(un(predict(fitc, newc)), want, tolerance = 1e-10)
  # on rows that satisfy the same linear relation it is the fit without the extra column
  expect_equal(un(predict(fitc, newc)), un(predict(fit3, d$Xnew)), tolerance = 1e-6)
  expect_error(qda(Xc, d$f, nthreads = 1L), "singular")
})

# ---- 3. the proved consequences, numerically --------------------------------

test_that("class means and scatter matrices have the proved properties", {
  d <- rand_data(401, 60, 3, 4)
  M <- class_means(d$X, d$y, d$K)
  cnt <- vapply(seq_len(d$K), function(g) spec_count(d$y, g), 1)
  W <- spec_within(d$X, d$y)
  # fiber_centred
  for (g in seq_len(d$K))
    expect_equal(colSums(d$X[d$y == g, , drop = FALSE] - M[rep(g, cnt[g]), , drop = FALSE]),
                 rep(0, d$p), tolerance = 1e-12)
  # total_scatter, about the overall mean and about an arbitrary point
  for (a in list(colMeans(d$X), c(0.3, -1, 2))) {
    Tot <- crossprod(sweep(d$X, 2, a))
    B <- matrix(0, d$p, d$p)
    for (g in seq_len(d$K)) B <- B + cnt[g] * outer(M[g, ] - a, M[g, ] - a)
    expect_equal(Tot, W + B, tolerance = 1e-10)
  }
  # classScatter_sum
  expect_equal(Reduce(`+`, lapply(seq_len(d$K), function(g) spec_class_scatter(d$X, d$y, g))), W,
               tolerance = 1e-12)
  # withinSS_eq / withinSS_le: other centres do worse by exactly sum n_g |m_g - c_g|^2
  set.seed(402)
  ss <- function(cc) sum((d$X - cc[d$y, , drop = FALSE])^2)
  for (r in 1:5) {
    cc <- M + matrix(rnorm(d$K * d$p, sd = 0.3), d$K, d$p)
    expect_equal(ss(cc), sum(diag(W)) + sum(cnt * rowSums((M - cc)^2)), tolerance = 1e-10)
    expect_gte(ss(cc), ss(M))
  }
  # grandMean_propPrior, count_sum, propPrior_sum
  pr <- vapply(seq_len(d$K), function(g) spec_prop_prior(d$y, g, d$n), 1)
  expect_equal(spec_grand_mean(pr, M), colMeans(d$X), tolerance = 1e-12)
  expect_equal(sum(cnt), d$n)
  expect_equal(sum(pr), 1)
  expect_equal(un(lda(d$X, d$f, nthreads = 1L)$xbar), colMeans(d$X), tolerance = 1e-12)
  # maha_withinScatter_nonneg
  for (r in 1:5) expect_gte(spec_maha(W, rnorm(d$p)), 0)
})

test_that("for two classes the rule is a threshold along Fisher's direction", {
  d <- rand_data(501, 50, 3, 2)
  prior <- c(0.3, 0.7)
  fit <- lda(d$X, d$f, prior = prior, nthreads = 1L)
  M <- class_means(d$X, d$y, 2L)
  C <- spec_pooled(d$X, d$y, 2L)
  P <- solve(C)
  w <- as.numeric(P %*% (M[2, ] - M[1, ]))
  # the single discriminant direction is Fisher's direction up to scale
  s <- un(fit$scaling)[, 1]
  expect_equal(s / sqrt(sum(s^2)) * sign(sum(s * w)), w / sqrt(sum(w^2)), tolerance = 1e-9)
  # lda_two_class
  lhs <- vapply(seq_len(nrow(d$Xnew)), function(t)
    sum(w * (d$Xnew[t, ] - (M[1, ] + M[2, ]) / 2)), 1)
  thr <- log(prior[1]) - log(prior[2])
  cls <- as.integer(predict(fit, d$Xnew, type = "class"))
  clear <- abs(lhs - thr) > 1e-8
  expect_identical(cls[clear], ifelse(lhs > thr, 2L, 1L)[clear])
  post <- un(predict(fit, d$Xnew))
  expect_equal(log(post[, 2] / post[, 1]), lhs - thr, tolerance = 1e-8)        # log_softmax_div
  # fisher_rayleigh, fisher_rayleigh_eq
  dm <- M[2, ] - M[1, ]
  best <- spec_maha(P, dm)
  set.seed(502)
  for (r in 1:20) {
    v <- rnorm(d$p)
    expect_lte(sum(v * dm)^2, spec_maha(C, v) * best * (1 + 1e-12))
  }
  expect_equal(sum(w * dm)^2, spec_maha(C, w) * best, tolerance = 1e-10)
})

test_that("fits and predictions have the proved invariances", {
  d <- rand_data(601, 48, 3, 3)
  fl <- lda(d$X, d$f, nthreads = 1L)
  fq <- qda(d$X, d$f, nthreads = 1L)
  pl <- un(predict(fl, d$Xnew)); pq <- un(predict(fq, d$Xnew))
  cl <- as.integer(predict(fl, d$Xnew, type = "class"))
  cq <- as.integer(predict(fq, d$Xnew, type = "class"))

  # row order (*_perm)
  set.seed(602)
  o <- sample.int(d$n)
  expect_equal(spec_within(d$X[o, ], d$y[o]), spec_within(d$X, d$y), tolerance = 1e-12)
  expect_equal(un(predict(lda(d$X[o, ], d$f[o], nthreads = 1L), d$Xnew)), pl, tolerance = 1e-10)
  expect_equal(un(predict(qda(d$X[o, ], d$f[o], nthreads = 1L), d$Xnew)), pq, tolerance = 1e-10)

  # class relabelling (*_relabel): the posterior columns are permuted
  perm <- c(3L, 1L, 2L)                       # new label of old class g
  f2 <- factor(perm[d$y], levels = 1:3)
  expect_equal(spec_within(d$X, perm[d$y]), spec_within(d$X, d$y), tolerance = 1e-12)
  expect_equal(un(predict(lda(d$X, f2, nthreads = 1L), d$Xnew))[, perm], pl, tolerance = 1e-10)
  expect_equal(un(predict(qda(d$X, f2, nthreads = 1L), d$Xnew))[, perm], pq, tolerance = 1e-10)

  # invertible affine change of predictors (*_affine)
  A <- matrix(c(2, 1, 0, -1, 3, 1, 0.5, 0, -2), 3, 3)
  b <- c(10, -3, 0.5)
  XA <- spec_affine(A, b, d$X); NA_ <- spec_affine(A, b, d$Xnew)
  M <- class_means(d$X, d$y, d$K)
  expect_equal(class_means(XA, d$y, d$K), spec_affine(A, b, M), tolerance = 1e-10)   # classMean_affine
  expect_equal(spec_within(XA, d$y), A %*% spec_within(d$X, d$y) %*% t(A), tolerance = 1e-10)
  expect_equal(spec_pooled(XA, d$y, d$K), A %*% spec_pooled(d$X, d$y, d$K) %*% t(A), tolerance = 1e-10)
  for (g in seq_len(d$K))
    expect_equal(spec_class_cov(XA, d$y, g), A %*% spec_class_cov(d$X, d$y, g) %*% t(A), tolerance = 1e-10)
  flA <- lda(XA, d$f, nthreads = 1L)
  fqA <- qda(XA, d$f, nthreads = 1L)
  expect_equal(un(predict(flA, NA_)), pl, tolerance = 1e-8)                  # ldaScore_affine
  expect_equal(un(predict(fqA, NA_)), pq, tolerance = 1e-8)                  # qda_posterior_affine
  expect_identical(as.integer(predict(flA, NA_, type = "class")), cl)
  expect_identical(as.integer(predict(fqA, NA_, type = "class")), cq)        # qda_isPred_affine
  # log_sqrt_det_affine: every ldet moves by log |det A|
  expect_equal(un(fqA$ldet) - un(fq$ldet), rep(log(abs(det(A))), d$K), tolerance = 1e-9)
  # maha_affine
  P <- solve(spec_pooled(d$X, d$y, d$K)); Ai <- solve(A)
  v <- c(0.3, -1.2, 2)
  expect_equal(spec_maha(t(Ai) %*% P %*% Ai, as.numeric(A %*% v)), spec_maha(P, v), tolerance = 1e-10)

  # softmax_add_const, softmax_sum
  s <- c(-3, 0.5, 2)
  expect_equal(spec_softmax(s + 7), spec_softmax(s), tolerance = 1e-14)
  expect_equal(sum(spec_softmax(s)), 1)
})
