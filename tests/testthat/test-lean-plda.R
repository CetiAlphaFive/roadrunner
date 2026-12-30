# plda() against its formal specification in dev/lean/core/RR/Plda.
#
# What Lean proves is listed in dev/lean/core/README-plda.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Plda/Golden.lean, whose standardisation,
#     between-class matrices, eigenpairs, passes of the iteration, fixed point,
#     deflated matrix, fusion steps, scores and predicted classes are proved
#     exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions, run as the algorithm the
#     Lean describes, must agree with the C++ engine on random data (tied
#     values, repeated rows, unequal classes, both penalties, several vectors);
#  3. the proved consequences (the update maximises the minorised criterion,
#     monotone ascent, the fixed-point conditions, the zero solution for
#     lambda >= 2, the projection identities of the deflation, the
#     invariances) are evaluated numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-plda-golden.R")))

# ---- the definitions of RR/Plda/*.lean ---------------------------------------
# X is the predictor matrix, y an integer vector of classes 1..G.
spec_mu <- function(X) colSums(X) / nrow(X)                            # RR.Plda.mu
spec_class_mean <- function(X, y, g)                                   # RR.Lda.classMean
  colSums(X[y == g, , drop = FALSE]) / sum(y == g)
spec_wvar <- function(X, y) {                                          # RR.Plda.wvar
  ss <- numeric(ncol(X))
  for (i in seq_len(nrow(X))) ss <- ss + (X[i, ] - spec_class_mean(X, y, y[i]))^2
  ss / nrow(X)
}
spec_zscore <- function(m, s, x) (x - m) / s                           # RR.Plda.zscore
spec_std_mean <- function(X, y, s, g)                                  # RR.Plda.stdMean
  spec_zscore(spec_mu(X), s, spec_class_mean(X, y, g))
spec_prior <- function(y, g) sum(y == g) / length(y)                   # RR.Lda.propPrior
spec_bmat <- function(rt, M) rt * M                                    # RR.Plda.bmat
spec_between <- function(pi, M) {                                      # RR.Plda.between
  A <- matrix(0, ncol(M), ncol(M))
  for (g in seq_len(nrow(M))) A <- A + pi[g] * outer(M[g, ], M[g, ])
  A
}
spec_maha <- function(A, b) sum(b * as.numeric(A %*% b))               # RR.Lda.maha
spec_l1 <- function(b) sum(abs(b))                                     # RR.Plda.l1
spec_tv <- function(b) sum(abs(b[-1] - b[-length(b)]))                 # RR.Plda.tv, neighbours
spec_pen <- function(t1, t2, b) t1 * spec_l1(b) + t2 * spec_tv(b)      # RR.Plda.pen
spec_crit <- function(A, d, lam, lam2, b)                              # RR.Plda.crit
  spec_maha(A, b) - d * spec_pen(lam, lam2, b)
spec_soft <- function(tau, u)                                          # RR.Enet.soft
  if (abs(u) - tau > 0) (if (u >= 0) abs(u) - tau else -(abs(u) - tau)) else 0
spec_softv <- function(tau, u) vapply(u, function(v) spec_soft(tau, v), 1)   # RR.Plda.softv
spec_dtr <- function(t) c(0, t) - c(t, 0)                              # RR.Plda.dtr, neighbours
# RR.Plda.TVCert for lo = j, hi = j + 1; t is determined by u and z
spec_tv_t <- function(tau2, u, z) (cumsum(z - u) / tau2)[-length(u)]
spec_tvcert <- function(tau2, u, z, t, tol = 1e-9) {
  dz <- z[-1] - z[-length(z)]
  sc <- tol * (1 + max(abs(u)))
  all(abs(t) <= 1 + tol) && all(abs(t * dz - abs(dz)) <= sc) &&
    all(abs(u - (z + tau2 * spec_dtr(t))) <= sc)
}
# the fusion step is taken from the engine; its certificate is checked apart
spec_fuse <- function(u, tau2) as.numeric(roadrunner:::plda_tv1d_cpp(u, tau2))
# one pass of the loop: RR.Plda.IsStep (IsStepL1 when fused = FALSE)
spec_pass_q <- function(A, d, lam, lam2, b, fused) {
  u <- as.numeric(A %*% b)
  z <- if (fused) spec_fuse(u, d * lam2 / 2) else u
  spec_softv(d * lam / 2, z)
}
spec_pass <- function(A, d, lam, lam2, b, fused) {
  q <- spec_pass_q(A, d, lam, lam2, b, fused)
  nn <- sqrt(sum(q^2))
  if (nn > 0) q / nn else q
}
spec_proj <- function(U) {                                             # RR.Plda.proj
  P <- diag(nrow(U))
  for (k in seq_len(ncol(U))) {
    uu <- sum(U[, k]^2)
    if (uu > 0) P <- P - outer(U[, k], U[, k]) / uu
  }
  P
}
spec_deflated <- function(B, U) t(B) %*% spec_proj(U) %*% B            # RR.Plda.deflated
spec_score <- function(D, M, c, z, g)                                  # RR.Plda.score
  c[g] - sum((as.numeric(z %*% D) - as.numeric(M[g, ] %*% D))^2) / 2
spec_is_pred <- function(s, g)                                         # RR.Lda.IsPred
  all(s <= s[g]) && all(s[seq_len(g - 1L)] < s[g])
spec_pred <- function(s) which(vapply(seq_along(s), function(g) spec_is_pred(s, g), NA))
spec_softmax <- function(s) exp(s) / sum(exp(s))                       # RR.Lda.softmax
spec_lead <- function(A) {                                             # RR.Plda.IsLead, SignOK
  ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
  v <- ev$vectors[, 1]
  if (v[which.max(abs(v))] < 0) v <- -v
  list(d = ev$values[1], v = v)
}

# The algorithm of plda_solve as the Lean describes it, with the stopping rule
# of the code. Returns the vectors and, for each, the criterion after every pass.
spec_fit <- function(X, y, G, K, lam, lam2 = 0, fused = FALSE, maxit = 100L, tol = 1e-6) {
  s <- sqrt(spec_wvar(X, y))
  M <- do.call(rbind, lapply(seq_len(G), function(g) spec_std_mean(X, y, s, g)))
  pi <- vapply(seq_len(G), function(g) spec_prior(y, g), 1)
  B <- spec_bmat(sqrt(pi), M)
  A <- spec_between(pi, M)
  D <- matrix(0, ncol(X), K)
  out <- list(mu = spec_mu(X), sdw = s, M = M, pi = pi, B = B, A = A, Ak = list(), d = numeric(K),
              crits = list())
  for (k in seq_len(K)) {
    Ak <- A
    if (k > 1L) {
      # any mutually orthogonal vectors with the span of B beta_1 .. B beta_{k-1}
      # (proj_eq_of_span)
      U <- qr.Q(qr(B %*% D[, seq_len(k - 1L), drop = FALSE]))
      Ak <- spec_deflated(B, U)
    }
    ld <- spec_lead(Ak)
    out$Ak[[k]] <- Ak
    out$d[k] <- ld$d
    if (!(ld$d > 1e-9 * max(1, max(abs(A))))) next
    b <- ld$v
    crits <- spec_crit(Ak, ld$d, lam, lam2, b)
    for (iter in seq_len(maxit)) {
      nc <- length(crits)
      if (nc >= 4L && abs(crits[nc] - crits[nc - 1L]) / max(0.001, crits[nc]) <= tol) break
      if (all(b == 0)) break
      b <- spec_pass(Ak, ld$d, lam, lam2, b, fused)
      crits <- c(crits, spec_crit(Ak, ld$d, lam, lam2, b))
    }
    D[, k] <- b
    out$crits[[k]] <- crits
  }
  out$discrim <- D
  out
}

eng_fit <- function(X, y, G, K, lam, lam2 = 0, fused = FALSE, maxit = 100L, tol = 1e-6)
  roadrunner:::plda_fit_cpp(X, as.integer(y), as.integer(G), as.integer(K), lam, lam2,
                            as.integer(fused), as.integer(maxit), tol, 1L)

un <- function(x) { dimnames(x) <- NULL; names(x) <- NULL; x }
unit_ball <- function(p) { b <- rnorm(p); b / sqrt(sum(b^2)) * runif(1)^(1 / p) }

# random data with tied predictor values, a repeated row and unequal classes
rand_data <- function(seed, n = 40L, p = 4L, G = 3L, sep = 1) {
  set.seed(seed)
  y <- c(rep(seq_len(G), 2L), sample.int(G, n - 2L * G, replace = TRUE, prob = seq_len(G)))
  centres <- matrix(round(sep * rnorm(G * p), 1), G, p)
  X <- centres[y, , drop = FALSE] + matrix(round(rnorm(n * p), 1), n, p)
  X[n, ] <- X[n - 1L, ]
  y[n] <- y[n - 1L]
  X <- sweep(X, 2, c(1, 10, 0.1, 3, 1, 2, 5, 1)[seq_len(p)], `*`)
  list(X = X, y = y, f = factor(y, levels = seq_len(G)), n = n, p = p, G = G,
       Xnew = matrix(round(rnorm(15 * p, sd = 2), 1), 15, p))
}

# ---- 1. the worked examples -------------------------------------------------

test_that("plda() reproduces example ex2 proved in Lean (fixed point of the iteration)", {
  e <- golden()$ex2
  prep <- roadrunner:::plda_prep_cpp(e$x, as.integer(e$y), 2L, 1L)
  expect_equal(un(as.numeric(prep$mu)), e$mu, tolerance = 1e-14)
  expect_equal(un(as.numeric(prep$sdw)), e$sdw, tolerance = 1e-14)
  expect_equal(un(prep$cmeans), e$cmeans, tolerance = 1e-14)
  # the R copies of the definitions give the proved numbers
  expect_equal(spec_mu(e$x), e$mu)
  expect_equal(sqrt(spec_wvar(e$x, e$y)), e$sdw)
  expect_equal(spec_between(e$prior, e$cmeans), e$between)
  expect_equal(as.numeric(e$between %*% e$delta), e$d * e$delta)          # ex2.eig
  expect_equal(spec_softv(e$d * e$lambda / 2, as.numeric(e$between %*% e$b)), e$c * e$b)  # ex2.soft_eq
  expect_equal(spec_crit(e$between, e$d, e$lambda, 0, e$b), e$crit)       # ex2.crit_eq
  # the engine converges to the proved fixed point
  f <- eng_fit(e$x, e$y, 2L, 1L, e$lambda, maxit = 100000L, tol = 1e-15)
  expect_equal(drop(f$discrim), e$b, tolerance = 1e-8)
  expect_equal(drop(eng_fit(e$x, e$y, 2L, 1L, e$lambda)$discrim), e$b, tolerance = 1e-4)
  # with a negligible penalty the vector is the leading eigenvector delta / |delta|
  f0 <- eng_fit(e$x, e$y, 2L, 1L, 0)
  expect_equal(drop(f0$discrim), e$delta / sqrt(sum(e$delta^2)), tolerance = 1e-12)
  # scores: log posterior odds = score difference + log prior odds
  fit <- plda(e$x, factor(e$y), lambda = e$lambda, K = 1L, maxit = 100000L, tol = 1e-15,
              nthreads = 1L)
  expect_equal(un(fit$prior), e$prior)
  post <- un(predict(fit, e$newx, type = "posterior"))
  want <- e$score[, 2] - e$score[, 1] + log(e$prior[2] / e$prior[1])
  expect_equal(log(post[, 2] / post[, 1]), want, tolerance = 1e-6)
  cls <- as.integer(predict(fit, e$newx))
  expect_identical(cls, vapply(seq_len(nrow(e$newx)), function(t)
    spec_pred(e$score[t, ] + log(e$prior)), 1L))
  # lambda = 2: zero vector (ex2.zero), and the largest class is predicted
  fit2 <- plda(e$x, factor(e$y), lambda = 2, nthreads = 1L)
  expect_identical(un(fit2$discrim), matrix(0, 3, 1))
  expect_identical(as.integer(predict(fit2, e$newx)), rep(2L, nrow(e$newx)))
})

test_that("plda() reproduces example ex4 proved in Lean (passes, deflation, classes)", {
  e <- golden()$ex4
  prep <- roadrunner:::plda_prep_cpp(e$x, as.integer(e$y), 4L, 1L)
  expect_equal(un(as.numeric(prep$mu)), e$mu, tolerance = 1e-14)
  expect_equal(un(as.numeric(prep$sdw)), e$sdw, tolerance = 1e-14)
  expect_equal(un(prep$cmeans), e$cmeans, tolerance = 1e-14)
  expect_equal(spec_between(e$prior, e$cmeans), e$between)
  B <- spec_bmat(sqrt(e$prior), e$cmeans)
  expect_equal(t(B) %*% B, e$between)                                     # ex4.BtB
  expect_equal(as.numeric(e$between %*% e$v1), e$d1 * e$v1)               # ex4.lead
  expect_equal(spec_lead(e$between)$d, e$d1)
  # lambda = 0: the two vectors are the proved eigenvectors, signs included
  f0 <- eng_fit(e$x, e$y, 4L, 2L, 0)
  expect_equal(un(f0$discrim), cbind(e$v1, e$v2), tolerance = 1e-12)
  expect_equal(spec_deflated(B, B %*% cbind(e$v1)), e$between2)           # ex4.A2_eq
  expect_equal(as.numeric(e$between2 %*% e$v2), e$d2 * e$v2)              # ex4.lead2
  expect_equal(spec_deflated(B, B %*% cbind(e$v1, e$v2)), matrix(0, 3, 3))  # ex4.nothing_left
  # one pass from v1, lasso and fused
  f1 <- eng_fit(e$x, e$y, 4L, 1L, e$lambda, maxit = 1L)
  expect_equal(drop(f1$discrim), e$q1 / sqrt(sum(e$q1^2)), tolerance = 1e-13)
  expect_equal(spec_pass_q(e$between, e$d1, e$lambda, 0, e$v1, FALSE), e$q1)
  ff <- eng_fit(e$x, e$y, 4L, 1L, e$lambda, e$lambda2, fused = TRUE, maxit = 1L)
  expect_equal(drop(ff$discrim), e$qf / sqrt(sum(e$qf^2)), tolerance = 1e-13)
  u <- as.numeric(e$between %*% e$v1)
  expect_equal(spec_fuse(u, e$d1 * e$lambda2 / 2), e$zf)
  expect_true(spec_tvcert(e$d1 * e$lambda2 / 2, u, e$zf, e$tf))           # ex4.pass_fused_cert
  expect_equal(spec_softv(e$d1 * e$lambda / 2, e$zf), e$qf)               # ex4.pass_fused
  # lambda = 2: zero (ex4.pass_zero); equal priors, so the first class
  fz <- eng_fit(e$x, e$y, 4L, 3L, 2)
  expect_identical(un(fz$discrim), matrix(0, 3, 3))
  fitz <- plda(e$x, factor(e$y), lambda = 2, nthreads = 1L)
  expect_identical(as.integer(predict(fitz, e$newx)), rep(1L, nrow(e$newx)))
  # scores and classes with one and two vectors (equal priors: no shift)
  for (K in 1:2) {
    sc <- if (K == 1L) e$score1 else e$score2
    pred <- if (K == 1L) e$pred1 else e$pred2
    tie <- if (K == 1L) e$tie1 else e$tie2
    fit <- plda(e$x, factor(e$y), lambda = 1e-12, K = K, nthreads = 1L)
    expect_equal(un(fit$discrim), cbind(e$v1, e$v2)[, seq_len(K), drop = FALSE], tolerance = 1e-9)
    z <- sweep(sweep(e$newx, 2, e$mu), 2, e$sdw, `/`)
    D <- cbind(e$v1, e$v2)[, seq_len(K), drop = FALSE]
    for (t in seq_len(nrow(z))) for (g in 1:4)
      expect_equal(spec_score(D, e$cmeans, rep(0, 4), z[t, ], g), sc[t, g])
    post <- un(predict(fit, e$newx, type = "posterior"))
    ok <- sc - apply(sc, 1, max) > -200        # representable posteriors
    want <- t(apply(sc, 1, spec_softmax))
    expect_equal(post[ok], want[ok], tolerance = 1e-7)
    cls <- as.integer(predict(fit, e$newx))
    expect_identical(cls[!tie], as.integer(pred)[!tie])
    for (t in seq_len(nrow(sc))) expect_identical(spec_pred(sc[t, ]), as.integer(pred[t]))
  }
})

test_that("the fusion step reproduces the examples proved in Lean", {
  for (nm in names(golden()$tv)) {
    e <- golden()$tv[[nm]]
    z <- as.numeric(roadrunner:::plda_tv1d_cpp(e$u, e$lambda))
    expect_equal(z, e$z, tolerance = 1e-14, info = nm)
    expect_true(spec_tvcert(e$lambda, e$u, e$z, e$t), info = nm)           # <nm>.cert
    expect_equal(spec_tv_t(e$lambda, e$u, e$z), e$t, tolerance = 1e-12, info = nm)
    expect_equal(as.numeric(roadrunner:::plda_softthresh_cpp(z, e$lambda1)), e$q,
                 tolerance = 1e-14, info = nm)                               # <nm>.soft_eq
    expect_equal(spec_softv(e$lambda1, e$z), e$q, info = nm)
    # flsa_min: q minimises the fused-lasso signal approximation objective
    obj <- function(b) sum((b - e$u)^2) / 2 + spec_pen(e$lambda1, e$lambda, b)
    set.seed(7)
    ok <- vapply(1:50, function(r) {
      b <- e$q + rnorm(length(e$q), sd = c(0.01, 0.3, 2)[1 + r %% 3])
      obj(e$q) + sum((b - e$q)^2) / 2 <= obj(b) + 1e-10
    }, NA)
    expect_true(all(ok), info = nm)
  }
})

# ---- 2. the definitions against the engine ----------------------------------

test_that("the standardisation and the between-class matrix follow the Lean definitions", {
  cfg <- list(c(40, 4, 3), c(30, 2, 2), c(60, 5, 4), c(50, 1, 3), c(45, 3, 5))
  for (k in seq_along(cfg)) {
    d <- rand_data(100 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    prep <- roadrunner:::plda_prep_cpp(d$X, as.integer(d$y), d$G, 1L)
    s <- sqrt(spec_wvar(d$X, d$y))
    M <- do.call(rbind, lapply(seq_len(d$G), function(g) spec_std_mean(d$X, d$y, s, g)))
    pi <- vapply(seq_len(d$G), function(g) spec_prior(d$y, g), 1)
    expect_equal(un(as.numeric(prep$mu)), spec_mu(d$X), tolerance = 1e-12, info = k)
    expect_equal(un(as.numeric(prep$sdw)), s, tolerance = 1e-12, info = k)
    expect_equal(as.numeric(roadrunner:::plda_wcsd_cpp(d$X, as.integer(d$y), d$G)), s,
                 tolerance = 1e-12, info = k)
    expect_equal(un(prep$cmeans), M, tolerance = 1e-10, info = k)
    # stdMean_centred, bmat_transpose_mul, maha_between
    expect_lt(max(abs(colSums(pi * M))), 1e-10)
    B <- spec_bmat(sqrt(pi), M)
    A <- spec_between(pi, M)
    expect_equal(t(B) %*% B, A, tolerance = 1e-12, info = k)
    b <- rnorm(d$p)
    expect_equal(spec_maha(A, b), sum(pi * as.numeric(M %*% b)^2), tolerance = 1e-12, info = k)
    # total_var, between_diag
    tot <- colSums(sweep(d$X, 2, spec_mu(d$X))^2) / d$n
    cm <- do.call(rbind, lapply(seq_len(d$G), function(g) spec_class_mean(d$X, d$y, g)))
    expect_equal(tot, s^2 + colSums(pi * sweep(cm, 2, spec_mu(d$X))^2), tolerance = 1e-12, info = k)
    expect_equal(diag(A), tot / s^2 - 1, tolerance = 1e-10, info = k)
    # the problem in the units of the data: maha_between_orig, l1_orig, norm_orig
    raw <- sweep(cm, 2, spec_mu(d$X))
    expect_equal(spec_maha(A, b), spec_maha(spec_between(pi, raw), b / s), tolerance = 1e-10)
    expect_equal(spec_l1(b), sum(s * abs(b / s)), tolerance = 1e-12)
    expect_equal(sum(b^2), sum(s^2 * (b / s)^2), tolerance = 1e-12)
  }
})

test_that("the algorithm of the Lean specification agrees with the engine (L1)", {
  cfg <- list(c(40, 4, 3, 2), c(30, 2, 2, 1), c(60, 5, 4, 3), c(50, 6, 3, 2), c(45, 3, 3, 2),
              c(36, 8, 2, 1))
  for (k in seq_along(cfg)) {
    d <- rand_data(200 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    for (lam in c(0.02, 0.15, 0.6, 1.2)) {
      info <- sprintf("config %d, lambda %g", k, lam)
      K <- cfg[[k]][4]
      sp <- spec_fit(d$X, d$y, d$G, K, lam)
      en <- eng_fit(d$X, d$y, d$G, K, lam)
      expect_equal(un(en$discrim), sp$discrim, tolerance = 1e-7, info = info)
      # every vector has unit length or is zero (isStep_norm)
      nn <- colSums(un(en$discrim)^2)
      expect_true(all(abs(nn - 1) < 1e-12 | nn == 0), info = info)
      # monotone ascent (mm_ascent_l1) along the passes
      for (cr in sp$crits) expect_true(all(diff(cr) >= -1e-10 * (1 + abs(cr[1]))), info = info)
      # the fit through plda()
      fit <- plda(d$X, d$f, lambda = lam, K = K, nthreads = 1L)
      expect_equal(un(fit$discrim), un(en$discrim), info = info)
    }
  }
})

test_that("the algorithm of the Lean specification agrees with the engine (fused)", {
  cfg <- list(c(40, 5, 3, 2), c(30, 3, 2, 1), c(60, 8, 4, 2), c(50, 6, 3, 1))
  for (k in seq_along(cfg)) {
    d <- rand_data(300 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    for (lam in c(0.02, 0.3)) for (lam2 in c(0, 0.05, 0.4)) {
      info <- sprintf("config %d, lambda %g, lambda2 %g", k, lam, lam2)
      K <- cfg[[k]][4]
      sp <- spec_fit(d$X, d$y, d$G, K, lam, lam2, fused = TRUE)
      en <- eng_fit(d$X, d$y, d$G, K, lam, lam2, fused = TRUE)
      expect_equal(un(en$discrim), sp$discrim, tolerance = 1e-7, info = info)
      for (cr in sp$crits) expect_true(all(diff(cr) >= -1e-10 * (1 + abs(cr[1]))), info = info)  # mm_ascent
      # lambda2 = 0 is the lasso fit (isStep_of_l1, crit_lam2_zero)
      if (lam2 == 0)
        expect_equal(un(en$discrim), un(eng_fit(d$X, d$y, d$G, K, lam)$discrim), tolerance = 1e-12,
                     info = info)
      fit <- plda(d$X, d$f, lambda = lam, K = K, penalty = "fused", lambda2 = lam2, nthreads = 1L)
      expect_equal(un(fit$discrim), un(en$discrim), info = info)
    }
  }
})

test_that("the fusion step returns a vector with a certificate (TVCert)", {
  set.seed(11)
  for (r in 1:120) {
    N <- sample(c(1L, 2L, 3L, 5L, 12L, 40L), 1L)
    u <- if (r %% 3 == 0) round(rnorm(N), 0) else rnorm(N, sd = 3)    # ties in the input
    lam <- c(0.01, 0.3, 1, 5, 50)[1 + r %% 5]
    z <- as.numeric(roadrunner:::plda_tv1d_cpp(u, lam))
    if (N > 1L) expect_true(spec_tvcert(lam, u, z, spec_tv_t(lam, u, z), tol = 1e-8), info = r)
    expect_equal(sum(z), sum(u), tolerance = 1e-10, info = r)
    # tv_min, by perturbation
    obj <- function(b) sum((b - u)^2) / 2 + lam * spec_tv(b)
    ok <- vapply(1:5, function(i) {
      b <- z + rnorm(N, sd = 0.2)
      obj(z) + sum((b - z)^2) / 2 <= obj(b) + 1e-9
    }, NA)
    expect_true(all(ok), info = r)
  }
  # weight zero: the input (tvCert_zero)
  u <- c(3, -1, 2)
  expect_identical(as.numeric(roadrunner:::plda_tv1d_cpp(u, 0)), u)
  # soft threshold: the definition, soft_zero_left
  x <- c(-3, -1, -0.5, 0, 0.5, 1, 3)
  expect_equal(as.numeric(roadrunner:::plda_softthresh_cpp(x, 1)), spec_softv(1, x))
  expect_equal(as.numeric(roadrunner:::plda_softthresh_cpp(x, 0)), x)
})

test_that("predict.plda follows the Lean score and the first-largest rule", {
  cfg <- list(c(40, 4, 3, 2), c(30, 2, 2, 1), c(60, 5, 4, 3), c(50, 3, 3, 1))
  for (k in seq_along(cfg)) {
    d <- rand_data(400 + k, cfg[[k]][1], cfg[[k]][2], cfg[[k]][3])
    fit <- plda(d$X, d$f, lambda = 0.1, K = cfg[[k]][4], nthreads = 1L)
    D <- un(fit$discrim); M <- un(fit$cmeans)
    pi <- vapply(seq_len(d$G), function(g) spec_prior(d$y, g), 1)
    expect_equal(un(fit$prior), pi, info = k)
    Z <- t(apply(d$Xnew, 1, function(x) spec_zscore(un(as.numeric(fit$mu)), un(as.numeric(fit$sdw)), x)))
    if (d$p == 1L) Z <- matrix(Z, ncol = 1L)
    sc <- t(vapply(seq_len(nrow(Z)), function(t)
      vapply(seq_len(d$G), function(g) spec_score(D, M, log(pi), Z[t, ], g), 1), numeric(d$G)))
    expect_equal(un(predict(fit, d$Xnew, type = "projection")), Z %*% D, tolerance = 1e-12, info = k)
    post <- un(predict(fit, d$Xnew, type = "posterior"))
    expect_equal(post, t(apply(sc, 1, spec_softmax)), tolerance = 1e-9, info = k)
    cls <- as.integer(predict(fit, d$Xnew))
    expect_identical(cls, vapply(seq_len(nrow(sc)), function(t) spec_pred(sc[t, ]), 1L), info = k)
    # score_mul_orth: a sign change or a rotation of the vectors changes no posterior
    Q <- qr.Q(qr(matrix(rnorm(ncol(D)^2), ncol(D))))
    fr <- fit; fr$discrim <- D %*% Q
    expect_equal(un(predict(fr, d$Xnew, type = "posterior")), post, tolerance = 1e-9, info = k)
    fs <- fit; fs$discrim <- -D
    expect_equal(un(predict(fs, d$Xnew, type = "posterior")), post, tolerance = 1e-12, info = k)
  }
})

test_that("the cross-validation errors are those of the Lean rule on each fold", {
  d <- rand_data(501, 48L, 4L, 3L)
  set.seed(3)
  folds <- integer(d$n)
  for (g in seq_len(d$G)) { ig <- which(d$y == g); folds[ig] <- sample(rep_len(1:3, length(ig))) }
  grid <- c(0.05, 0.3, 1, 2)
  K <- 2L
  res <- roadrunner:::plda_cv_inner_cpp(d$X, as.integer(d$y), as.integer(folds), 3L, d$G, K, grid,
                                        0, 0L, 100L, 1e-6, 1L)
  want <- matrix(0, length(grid), K)
  for (f in 1:3) {
    tr <- folds != f
    pi <- vapply(seq_len(d$G), function(g) spec_prior(d$y[tr], g), 1)
    for (li in seq_along(grid)) {
      en <- eng_fit(d$X[tr, ], d$y[tr], d$G, K, grid[li])
      mu <- as.numeric(en$mu); s <- as.numeric(en$sdw)
      for (k in seq_len(K)) {
        D <- un(en$discrim)[, seq_len(k), drop = FALSE]
        for (i in which(!tr)) {
          sc <- vapply(seq_len(d$G), function(g)
            spec_score(D, un(en$cmeans), log(pi), spec_zscore(mu, s, d$X[i, ]), g), 1)
          want[li, k] <- want[li, k] + (spec_pred(sc) != d$y[i])
        }
      }
    }
  }
  expect_identical(un(res$err), want)
  expect_true(res$ok)
})

# ---- 3. the proved consequences at the fit ----------------------------------

test_that("a pass maximises the minorised criterion over the unit ball (step_max)", {
  set.seed(21)
  for (k in 1:6) {
    d <- rand_data(600 + k, 40L, 5L, 3L)
    sp <- spec_fit(d$X, d$y, d$G, 1L, 0.2)
    A <- sp$A; dd <- sp$d[1]
    for (fused in c(FALSE, TRUE)) {
      lam <- 0.2; lam2 <- if (fused) 0.15 else 0
      b <- unit_ball(d$p); b <- b / sqrt(sum(b^2))
      u <- as.numeric(A %*% b)
      q <- spec_pass_q(A, dd, lam, lam2, b, fused)
      bn <- spec_pass(A, dd, lam, lam2, b, fused)
      val <- function(x) sum(x * u) - spec_pen(dd * lam / 2, dd * lam2 / 2, x)
      expect_equal(val(bn), sqrt(sum(q^2)), tolerance = 1e-10)             # step_value
      expect_true(all(replicate(200, val(unit_ball(d$p))) <= val(bn) + 1e-10))   # step_max
      # minorise: the tangent at b lies below the quadratic form
      expect_true(all(replicate(20, {
        x <- unit_ball(d$p)
        2 * sum(x * u) - spec_maha(A, b) <= spec_maha(A, x) + 1e-10
      })))
      # mm_ascent from an arbitrary point of the unit ball
      expect_gte(spec_crit(A, dd, lam, lam2, bn), spec_crit(A, dd, lam, lam2, b) - 1e-10)
      # the fusion step inside the pass has a certificate
      if (fused) {
        z <- spec_fuse(u, dd * lam2 / 2)
        expect_true(spec_tvcert(dd * lam2 / 2, u, z, spec_tv_t(dd * lam2 / 2, u, z), tol = 1e-8))
      }
    }
  }
})

test_that("the converged fit satisfies the fixed-point conditions", {
  set.seed(22)
  for (k in 1:5) {
    d <- rand_data(700 + k, 50L, 6L, 3L)
    for (fused in c(FALSE, TRUE)) {
      lam <- c(0.1, 0.4)[1 + k %% 2]; lam2 <- if (fused) 0.1 else 0
      info <- sprintf("data %d, fused %s", k, fused)
      en <- eng_fit(d$X, d$y, d$G, 1L, lam, lam2, fused, maxit = 20000L, tol = 1e-15)
      sp <- spec_fit(d$X, d$y, d$G, 1L, lam, lam2, fused, maxit = 1L)
      A <- sp$A; dd <- sp$d[1]
      b <- drop(un(en$discrim))
      expect_equal(sum(b^2), 1, tolerance = 1e-12, info = info)
      # the loop does not move it (IsStep b b)
      expect_equal(spec_pass(A, dd, lam, lam2, b, fused), b, tolerance = 1e-6, info = info)
      u <- as.numeric(A %*% b)
      # fixed_stationary
      expect_true(all(replicate(200, {
        x <- unit_ball(d$p)
        2 * sum((x - b) * u) <= dd * (spec_pen(lam, lam2, x) - spec_pen(lam, lam2, b)) + 1e-5
      })), info = info)
      # fixed_l1_kkt, entry by entry
      if (!fused) {
        tau <- dd * lam / 2
        cc <- sqrt(sum(spec_softv(tau, u)^2))
        nz <- b != 0
        expect_equal(u[nz], cc * b[nz] + tau * sign(b[nz]), tolerance = 1e-6, info = info)
        expect_true(all(abs(u[!nz]) <= tau + 1e-8), info = info)
      }
      # abs_mulVec_le: no entry of A b exceeds d
      expect_true(all(abs(u) <= dd * (1 + 1e-12)), info = info)
    }
  }
})

test_that("for lambda >= 2 every coefficient is zero and the largest class is predicted", {
  for (k in 1:8) {
    d <- rand_data(800 + k, 40L, c(2L, 3L, 5L, 8L)[1 + k %% 4], c(2L, 3L, 4L)[1 + k %% 3])
    for (lam in c(2, 2.5, 10)) {
      en <- eng_fit(d$X, d$y, d$G, d$G - 1L, lam)
      expect_true(all(en$discrim == 0), info = k)                      # isStepL1_zero_of_two_le
    }
    fit <- plda(d$X, d$f, lambda = 2, nthreads = 1L)
    pi <- vapply(seq_len(d$G), function(g) spec_prior(d$y, g), 1)
    # isPred_zero, isPred_log: the first of the largest classes
    expect_identical(as.integer(predict(fit, d$Xnew)), rep(spec_pred(pi), nrow(d$Xnew)), info = k)
    expect_equal(un(predict(fit, d$Xnew, type = "posterior")),
                 matrix(pi, nrow(d$Xnew), d$G, byrow = TRUE), tolerance = 1e-12, info = k)
    # the top of the default grid is exactly 2
    expect_identical(max(roadrunner:::.plda_lambda_grid()), 2)
    # just below 2 something can survive: the bound is sharp only at 2
    sp <- spec_fit(d$X, d$y, d$G, 1L, 2)
    expect_true(max(abs(sp$A %*% spec_lead(sp$A)$v)) <= sp$d[1] * (1 + 1e-12), info = k)
  }
})

test_that("with one predictor lambda = 2 gives zero (the entry of A b equals the threshold)", {
  # isStepL1_zero_of_two_le, isStep_zero_of_two_le. With p = 1, |A b| = d exactly
  # (ex1.at_threshold); rounding used to leave it above d in a third of data sets.
  bad <- 0L
  for (seed in 1:60) {
    set.seed(seed)
    y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
    x <- matrix(rnorm(30) + as.integer(y), 30, 1)
    for (lam in c(2, 2.5)) for (pen in c("L1", "fused")) {
      fit <- plda(x, y, lambda = lam, K = 1L, penalty = pen,
                  lambda2 = if (pen == "fused") 0.3 else NULL, nthreads = 1L)
      if (any(fit$discrim != 0) || any(predict(fit, x) != "a")) bad <- bad + 1L
    }
    # just below 2 the single coefficient survives: the rule starts at 2
    expect_identical(un(plda(x, y, lambda = 2 - 1e-9, K = 1L, nthreads = 1L)$discrim), matrix(1, 1, 1))
  }
  expect_identical(bad, 0L)
  # the fused penalty: zero for lambda >= 2 with several predictors too
  for (k in 1:6) {
    d <- rand_data(820 + k, 40L, c(2L, 5L, 8L)[1 + k %% 3], 3L)
    for (lam2 in c(0.05, 1)) {
      en <- eng_fit(d$X, d$y, d$G, 2L, 2, lam2, fused = TRUE)
      expect_true(all(en$discrim == 0), info = k)
      # tvCert_abs_le: the fusion step stays within the range of its input
      sp <- spec_fit(d$X, d$y, d$G, 1L, 0)
      u <- as.numeric(sp$A %*% sp$discrim[, 1])
      z <- spec_fuse(u, sp$d[1] * lam2 / 2)
      expect_lte(max(abs(z)), max(abs(u)) * (1 + 1e-12))
    }
  }
})

test_that("plda() reproduces example ex1 proved in Lean (one predictor, three classes)", {
  e <- golden()$ex1
  y <- factor(e$y)
  pr <- roadrunner:::plda_prep_cpp(e$x, as.integer(e$y), 3L, 1L)
  expect_equal(as.numeric(pr$mu), e$mu)                                    # ex1.mu_eq
  expect_equal(un(as.numeric(pr$sdw)), e$sdw)                             # ex1.sd_ok
  expect_equal(un(pr$cmeans), e$cmeans)                                   # ex1.M_eq
  expect_equal(spec_between(e$prior, e$cmeans), e$between)                # ex1.A_eq
  expect_identical(drop(e$between) * 1, e$d * 2 / 2)                      # ex1.at_threshold
  # ex1.zero, ex1.zero_fused: zero at lambda = 2; the first of the two largest classes
  for (pen in c("L1", "fused")) {
    f2 <- plda(e$x, y, lambda = 2, penalty = pen, lambda2 = if (pen == "fused") 0.5 else NULL,
               nthreads = 1L)
    expect_identical(un(f2$discrim), matrix(0, 1, 2), info = pen)
    expect_identical(as.integer(predict(f2, e$newx)), rep(2L, nrow(e$newx)), info = pen)
  }
  # ex1.nothing_left: the between-class matrix has rank one, the second vector is zero
  B <- sqrt(e$prior) * e$cmeans
  expect_equal(spec_deflated(B, B %*% matrix(1, 1, 1)), matrix(0, 1, 1))
  fit <- plda(e$x, y, lambda = 0.5, nthreads = 1L)                        # K = 2 by default
  expect_identical(fit$K, 2L)
  expect_identical(un(fit$discrim), matrix(c(1, 0), 1, 2))
  # ex1.score_eq, ex1.score2_eq: the scores are those of the single vector
  post <- un(predict(fit, e$newx, type = "posterior"))
  want <- sweep(e$score, 2, log(e$prior), `+`)
  expect_equal(log(post) - log(post[, 1]), want - want[, 1], tolerance = 1e-10)
  expect_identical(as.integer(predict(fit, e$newx)),
                   vapply(seq_len(nrow(e$newx)), function(t) spec_pred(want[t, ]), 1L))
  expect_identical(predict(fit, e$newx), predict(plda(e$x, y, lambda = 0.5, K = 1L, nthreads = 1L), e$newx))
})

test_that("the deflation is the orthogonal projection the Lean describes", {
  set.seed(31)
  for (k in 1:5) {
    d <- rand_data(900 + k, 60L, 5L, 4L)
    sp <- spec_fit(d$X, d$y, d$G, 3L, 0.1)
    B <- sp$B; A <- sp$A; D <- sp$discrim
    U <- qr.Q(qr(B %*% D[, 1:2]))
    P <- spec_proj(U)
    expect_equal(P, t(P), tolerance = 1e-12)                                  # proj_transpose
    expect_equal(P %*% P, P, tolerance = 1e-12)                               # proj_idem
    expect_lt(max(abs(P %*% B %*% D[, 1:2])), 1e-12)                          # proj_mulVec_self
    # proj_eq_of_span: another orthogonal basis of the same span
    U2 <- U %*% matrix(c(cos(1), sin(1), -sin(1), cos(1)), 2)
    expect_equal(spec_proj(U2), P, tolerance = 1e-12)
    # deflated_eq
    A3 <- spec_deflated(B, U)
    want <- A
    for (j in 1:2) want <- want - outer(drop(t(B) %*% U[, j]), drop(t(B) %*% U[, j])) / sum(U[, j]^2)
    expect_equal(A3, want, tolerance = 1e-12)
    # deflated_one: the second vector needs only A and the first vector
    b1 <- D[, 1]
    A2 <- A - outer(drop(A %*% b1), drop(A %*% b1)) / spec_maha(A, b1)
    expect_equal(spec_deflated(B, B %*% D[, 1, drop = FALSE]), A2, tolerance = 1e-12)
    expect_equal(sp$Ak[[2]], A2, tolerance = 1e-10)
    # deflated_prev, deflated_nonneg, deflated_le
    expect_lt(max(abs(A2 %*% b1)), 1e-10)
    ev <- eigen((A3 + t(A3)) / 2, symmetric = TRUE)$values
    expect_gt(min(ev), -1e-10)
    expect_gt(min(eigen(A - (A3 + t(A3)) / 2, symmetric = TRUE)$values), -1e-10)
    # the engine uses this matrix: its later vectors are those of the specification
    en <- eng_fit(d$X, d$y, d$G, 3L, 0.1)
    expect_equal(un(en$discrim), D, tolerance = 1e-7)
    # the first k vectors do not depend on how many are asked for
    expect_equal(un(eng_fit(d$X, d$y, d$G, 2L, 0.1)$discrim), un(en$discrim)[, 1:2], tolerance = 0)
  }
  # deflated_eq_zero_of_span: with one predictor nothing is left after one vector
  d <- rand_data(950, 40L, 1L, 3L)
  sp <- spec_fit(d$X, d$y, d$G, 2L, 0.1)
  expect_lt(max(abs(sp$Ak[[2]])), 1e-12)
  expect_identical(sp$discrim[, 2], 0)
})

test_that("a vector beyond the rank of the between-class matrix is zero", {
  # rank below min(p, G - 1): decided by the level below which d is rounding error
  e <- golden()$ex4                    # rank two: ex4.nothing_left proves the third vector is zero
  f <- eng_fit(e$x, e$y, 4L, 3L, 0)
  expect_identical(f$discrim[, 3], c(0, 0, 0))
  expect_equal(un(f$discrim[, 1:2]), cbind(e$v1, e$v2), tolerance = 1e-12)
  # K above min(p, G - 1): decided by the rank bound (rank_bmat_le_card,
  # rank_bmat_lt_card, deflated_eq_zero_of_rank), nothing is computed
  set.seed(1)
  y <- factor(rep(c("a", "b", "c"), c(15, 9, 6)))
  x <- matrix(rnorm(30) + as.integer(y), 30, 1)
  fit <- plda(x, y, lambda = 0.1, nthreads = 1L)           # K = 2 by default
  expect_identical(fit$discrim[1, 2], 0)
  expect_identical(predict(fit, x), predict(plda(x, y, lambda = 0.1, K = 1L, nthreads = 1L), x))
  for (k in 1:10) {
    p <- c(1L, 2L, 3L)[1 + k %% 3]; G <- p + 2L + k %% 2
    d <- rand_data(960 + k, 60L, p, G)
    for (fused in c(FALSE, TRUE)) {
      en <- eng_fit(d$X, d$y, G, G - 1L, 0.05, 0.1, fused)
      expect_true(all(en$discrim[, -seq_len(p)] == 0), info = k)
      # the first p vectors are those of a fit that asks for p
      expect_identical(en$discrim[, seq_len(p), drop = FALSE],
                       eng_fit(d$X, d$y, G, p, 0.05, 0.1, fused)$discrim, info = k)
      # isStep_mulVec_ne_zero, not_mem_span_of_deflated_ne_zero: the vectors that
      # are not zero give linearly independent B beta
      sp <- spec_fit(d$X, d$y, G, 1L, 0)
      nz <- which(colSums(abs(en$discrim)) > 0)
      expect_identical(qr(sp$B %*% en$discrim[, nz, drop = FALSE])$rank, length(nz), info = k)
    }
    # rank_bmat_le_card, rank_bmat_stdMean_lt_card
    sp <- spec_fit(d$X, d$y, G, 1L, 0)
    expect_lte(qr(sp$B)$rank, min(p, G - 1L))
    expect_lt(max(abs(colSums(sqrt(sp$pi) * sp$B))), 1e-12)
  }
  # negligible_iff_eq_zero: the level is far below any eigenvalue that is not
  # rounding error, so full-rank fits are untouched
  d <- rand_data(990, 60L, 5L, 4L)
  sp <- spec_fit(d$X, d$y, 4L, 3L, 0)
  expect_gt(min(sp$d) / sp$d[1], 1e-6)
  expect_equal(un(eng_fit(d$X, d$y, 4L, 3L, 0)$discrim), sp$discrim, tolerance = 1e-7)
})

test_that("two classes: rank one, and Fisher's direction with a diagonal covariance", {
  for (k in 1:4) {
    d <- rand_data(1000 + k, 40L, 4L, 2L)
    sp <- spec_fit(d$X, d$y, 2L, 1L, 0)
    delta <- sp$M[1, ] - sp$M[2, ]
    # between_two, rank_one_mulVec, two_class_lead
    expect_equal(sp$A, sp$pi[1] * sp$pi[2] * outer(delta, delta), tolerance = 1e-12)
    expect_equal(sp$d[1], sp$pi[1] * sp$pi[2] * sum(delta^2), tolerance = 1e-12)
    en <- eng_fit(d$X, d$y, 2L, 1L, 0)
    b <- drop(un(en$discrim))
    sgn <- sign(delta[which.max(abs(delta))])
    expect_equal(b, sgn * delta / sqrt(sum(delta^2)), tolerance = 1e-12)
    # lead_max: no vector of the unit ball has a larger criterion
    expect_true(all(replicate(50, spec_maha(sp$A, unit_ball(d$p))) <= spec_maha(sp$A, b) + 1e-12))
    # two_class_orig: in the units of the data the direction is (m1 - m2) / s^2
    cm <- rbind(spec_class_mean(d$X, d$y, 1L), spec_class_mean(d$X, d$y, 2L))
    w <- (cm[1, ] - cm[2, ]) / sp$sdw^2
    expect_equal(b / sp$sdw, sgn * w / sqrt(sum(delta^2)), tolerance = 1e-12)
    # fisher_diag: w maximises (v . dm)^2 / (sum s^2 v^2)
    dm <- cm[1, ] - cm[2, ]
    ratio <- function(v) sum(v * dm)^2 / sum(sp$sdw^2 * v^2)
    expect_equal(ratio(w), sum(dm^2 / sp$sdw^2), tolerance = 1e-12)
    expect_true(all(replicate(50, ratio(rnorm(d$p))) <= ratio(w) * (1 + 1e-12)))
  }
})

test_that("row order, class names and units do not matter", {
  for (k in 1:4) {
    d <- rand_data(1100 + k, 45L, 4L, 3L, sep = 1.5)
    for (fused in c(FALSE, TRUE)) {
      pen <- if (fused) "fused" else "L1"
      fit0 <- plda(d$X, d$f, lambda = 0.15, penalty = pen, lambda2 = if (fused) 0.1 else NULL,
                   nthreads = 1L, tol = 1e-12, maxit = 5000L)
      refit <- function(X, f) plda(X, f, lambda = 0.15, penalty = pen,
                                   lambda2 = if (fused) 0.1 else NULL, nthreads = 1L,
                                   tol = 1e-12, maxit = 5000L)
      post0 <- un(predict(fit0, d$Xnew, type = "posterior"))
      # mu_perm, wvar_perm, stdMean_perm
      set.seed(k)
      o <- sample.int(d$n)
      fp <- refit(d$X[o, ], d$f[o])
      expect_equal(un(fp$sdw), un(fit0$sdw), tolerance = 1e-12)
      expect_equal(un(fp$discrim), un(fit0$discrim), tolerance = 1e-8)
      # between_relabel, score_relabel
      perm <- c(3L, 1L, 2L)
      f2 <- factor(perm[d$y], levels = 1:3)
      fr <- refit(d$X, f2)
      expect_equal(un(fr$cmeans)[perm, ], un(fit0$cmeans), tolerance = 1e-12)
      expect_equal(un(fr$discrim), un(fit0$discrim), tolerance = 1e-6)
      expect_equal(un(predict(fr, d$Xnew, type = "posterior"))[, perm], post0, tolerance = 1e-6)
      # stdMean_rescale, wvar_rescale, zscore_rescale, score_rescale
      a <- c(2, 0.5, 10, 3); b <- c(1, -4, 0, 100)
      Xs <- sweep(sweep(d$X, 2, a, `*`), 2, b, `+`)
      fs <- refit(Xs, d$f)
      expect_equal(un(fs$sdw), a * un(fit0$sdw), tolerance = 1e-12)
      expect_equal(un(fs$cmeans), un(fit0$cmeans), tolerance = 1e-9)
      expect_equal(un(fs$discrim), un(fit0$discrim), tolerance = 1e-7)
      Xn <- sweep(sweep(d$Xnew, 2, a, `*`), 2, b, `+`)
      expect_equal(un(predict(fs, Xn, type = "posterior")), post0, tolerance = 1e-7)
      # stdMean_rescale_neg: predictors with their sign flipped (lasso only: the
      # fused penalty compares neighbouring coefficients, signs included)
      if (!fused) {
        a2 <- c(-1, 1, -2, 1)
        fn <- refit(sweep(d$X, 2, a2, `*`), d$f)
        expect_equal(un(fn$cmeans), sweep(un(fit0$cmeans), 2, sign(a2), `*`), tolerance = 1e-9)
        expect_equal(abs(un(fn$discrim)), abs(un(fit0$discrim)), tolerance = 1e-7)
        expect_equal(un(predict(fn, sweep(d$Xnew, 2, a2, `*`), type = "posterior")), post0,
                     tolerance = 1e-7)
      }
    }
  }
})

test_that("a predictor constant within the classes gets the documented stand-in scale", {
  # Not part of the Lean specification (there `s` is any positive scale):
  # sd_all / 30 when the within-class sd is zero, 1 when the predictor is constant.
  y <- rep(1:2, each = 5)
  X <- cbind(c(1, 2, 3, 4, 5, 2, 3, 4, 5, 6), 4 * y, 7)
  prep <- roadrunner:::plda_prep_cpp(X, as.integer(y), 2L, 1L)
  s <- as.numeric(prep$sdw)
  expect_equal(s[1], sqrt(spec_wvar(X, y)[1]), tolerance = 1e-14)
  expect_equal(s[2], sqrt(sum((X[, 2] - mean(X[, 2]))^2) / 10) / 30, tolerance = 1e-14)
  expect_identical(s[3], 1)
  expect_equal(un(prep$cmeans), rbind(spec_std_mean(X, y, s, 1L), spec_std_mean(X, y, s, 2L)),
               tolerance = 1e-12)
})
