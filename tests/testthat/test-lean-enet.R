# enet(), ridge() and lasso() against their formal specification in
# dev/lean/core/RR/Enet.
#
# What Lean proves is listed in dev/lean/core/README-enet.md. The tests here
# tie the code to it in three ways:
#  1. the worked examples of RR/Enet/Golden.lean, whose coefficients are proved
#     to be the global optimum, must be reproduced;
#  2. line-by-line R copies of the Lean definitions (objective, gradient,
#     coordinate update, standardisation) must agree with the C++ engine on
#     random data (ties, weights, penalty factors, limits, every solver route);
#  3. the proved consequences (KKT conditions and the bound of `kkt_gap`, fixed
#     point of the update, the changes of scale, the invariances, the ridge
#     closed form, lambda_max) are evaluated numerically at the fit.
#
# Coordinate descent stops when v_j * change^2 < thresh * (null deviance), so
# the coefficients are only accurate to about sqrt(thresh): the fits here use
# thresh = 1e-26.

golden <- function() eval(parse(testthat::test_path("data", "lean-enet-golden.R")))
tight <- 1e-26

# ---- the definitions of RR/Enet/Basic.lean (and RR/Ols/Basic.lean) ----------
# X is the full design: the intercept, when there is one, is its first column.
spec_fit <- function(X, beta)                       # RR.Ols.fit
  vapply(seq_len(nrow(X)), function(i) sum(X[i, ] * beta), 1)
spec_resid <- function(X, y, beta) y - spec_fit(X, beta)             # RR.Ols.resid
spec_wrss <- function(w, X, y, beta) sum(w * spec_resid(X, y, beta)^2)  # RR.Ols.wrss
spec_score <- function(w, X, y, beta, j = seq_len(ncol(X))) {         # RR.Ols.score
  r <- spec_resid(X, y, beta)
  vapply(j, function(k) sum(w * X[, k] * r), 1)
}
spec_gram <- function(w, X, j, k) sum(w * X[, j] * X[, k])           # RR.Ols.gram
spec_xty <- function(w, X, y)                                         # RR.Ols.xty
  vapply(seq_len(ncol(X)), function(j) sum(w * X[, j] * y), 1)
spec_pen <- function(p1, p2, beta) sum(p1 * abs(beta) + p2 / 2 * beta^2)  # RR.Enet.pen
spec_obj <- function(w, X, y, p1, p2, beta)                           # RR.Enet.obj
  1 / 2 * spec_wrss(w, X, y, beta) + spec_pen(p1, p2, beta)
spec_dgrad <- function(w, X, y, p2, beta)                             # RR.Enet.dgrad
  spec_score(w, X, y, beta) - p2 * beta
# the two sums on the right-hand side of RR.Enet.kkt_gap, for a competitor b
spec_gap <- function(w, X, y, p1, p2, beta, b = rep(1, length(beta))) {
  d <- spec_dgrad(w, X, y, p2, beta)
  sum(pmax(abs(d) - p1, 0) * abs(b)) + sum(p1 * abs(beta) - d * beta)
}

# ---- RR/Enet/Coord.lean: -Inf and Inf stand for "no limit" ---------------------
spec_clip <- function(lo, hi, b) if (hi < b) hi else if (b < lo) lo else b  # RR.Enet.clip
spec_update1 <- function(lo, hi, p, c, u) {                           # RR.Enet.update1
  if (0 < abs(u) - p)
    spec_clip(lo, hi, (if (0 <= u) abs(u) - p else -(abs(u) - p)) / c)
  else 0
}
spec_cd_new <- function(lo, hi, w, X, y, p1, p2, beta, j) {            # RR.Enet.cdNew
  v <- spec_gram(w, X, j, j)
  spec_update1(lo[j], hi[j], p1[j], v + p2[j], spec_score(w, X, y, beta, j) + v * beta[j])
}
# cdStep over every coefficient, repeated until nothing moves
spec_cd <- function(q, beta = rep(0, ncol(q$X)), tol = 1e-15, maxit = 20000L) {
  for (it in seq_len(maxit)) {
    move <- 0
    for (j in seq_along(beta)) {
      b <- spec_cd_new(q$lo, q$hi, q$w, q$X, q$y, q$p1, q$p2, beta, j)
      move <- max(move, abs(b - beta[j]))
      beta[j] <- b
    }
    if (move < tol) return(beta)
  }
  stop("spec_cd did not converge")
}

# ---- RR/Enet/Path.lean and RR/Enet/Scale.lean ---------------------------------
spec_p1 <- function(alpha, lam, v) alpha * lam * v                    # RR.Enet.enetP1
spec_p2 <- function(alpha, lam, sy, v) (1 - alpha) * lam / sy * v     # RR.Enet.enetP2
spec_wmean <- function(w, x) sum(w * x)                               # RR.Enet.wmean
spec_wvar <- function(w, x) sum(w * (x - spec_wmean(w, x))^2)         # RR.Enet.wvar
spec_add_icpt <- function(x) cbind(1, x)                              # RR.Enet.addIcpt
spec_std_design <- function(c, s, x)                                  # RR.Enet.stdDesign
  spec_add_icpt(sweep(sweep(x, 2, c, "-"), 2, s, "/"))
spec_unstd <- function(c, s, g)                                       # RR.Enet.unstd
  c(g[1] - sum(c * (g[-1] / s)), g[-1] / s)

# The problem enet() solves for these arguments, in the terms of the Lean:
# `std` on the standardised predictors, `orig` on the predictors as given
# (RR.Enet.obj_unstd, RR.Enet.obj_colScale), and the map between the two.
spec_problem <- function(x, y, weights = NULL, alpha, lambda, intercept = TRUE,
                         standardize = TRUE, penalty.factor = NULL, lower.limits = -Inf,
                         upper.limits = Inf, family = "gaussian") {
  x <- as.matrix(x)
  p <- ncol(x)
  w <- if (is.null(weights)) rep(1, nrow(x)) else weights
  w <- w / sum(w)
  cen <- if (intercept) apply(x, 2, function(col) spec_wmean(w, col)) else rep(0, p)
  s <- if (standardize) sqrt(apply(x, 2, function(col) spec_wvar(w, col))) else rep(1, p)
  v <- if (is.null(penalty.factor)) rep(1, p) else rep_len(penalty.factor, p)
  if (any(v != 1)) v <- v * p / sum(v)
  sy <- if (family != "gaussian") 1
        else if (intercept) sqrt(spec_wvar(w, y)) else sqrt(sum(w * y^2))
  lo <- rep_len(lower.limits, p)
  hi <- rep_len(upper.limits, p)
  p1 <- spec_p1(alpha, lambda, v)
  p2 <- spec_p2(alpha, lambda, sy, v)
  if (intercept) {
    std <- list(X = spec_std_design(cen, s, x), p1 = c(0, p1), p2 = c(0, p2),
                lo = c(-Inf, lo * s), hi = c(Inf, hi * s))      # stdBox
    orig <- list(X = spec_add_icpt(x), p1 = c(0, p1 * s), p2 = c(0, p2 * s^2),  # scaleP
                 lo = c(-Inf, lo), hi = c(Inf, hi))
    unstd <- function(g) spec_unstd(cen, s, g)
  } else {
    std <- list(X = sweep(x, 2, s, "/"), p1 = p1, p2 = p2, lo = lo * s, hi = hi * s)
    orig <- list(X = x, p1 = p1 * s, p2 = p2 * s^2, lo = lo, hi = hi)
    unstd <- function(g) g / s
  }
  std$w <- orig$w <- w
  std$y <- orig$y <- y
  list(std = std, orig = orig, unstd = unstd, scale = s, v = v, sy = sy)
}

# ---- RR/Enet/Logistic.lean ---------------------------------------------------------
spec_sigmoid <- function(t) exp(t) / (1 + exp(t))                     # RR.Enet.sigmoid
spec_softplus <- function(t) log(1 + exp(t))                          # RR.Enet.softplus
spec_nll <- function(w, X, y, beta) {                                 # RR.Enet.nll
  eta <- spec_fit(X, beta)
  sum(w * (spec_softplus(eta) - y * eta))
}
spec_obj_l <- function(w, X, y, p1, p2, beta)                         # RR.Enet.objL
  spec_nll(w, X, y, beta) + spec_pen(p1, p2, beta)
spec_prob <- function(X, beta) spec_sigmoid(spec_fit(X, beta))        # RR.Enet.prob
spec_grad_l <- function(w, X, y, beta)                                # RR.Enet.gradL
  vapply(seq_len(ncol(X)), function(j) sum(w * X[, j] * (y - spec_prob(X, beta))), 1)
spec_irls_w <- function(w, p) w * (p * (1 - p))                       # RR.Enet.irlsW
spec_irls_z <- function(eta, y, p) eta + (y - p) / (p * (1 - p))      # RR.Enet.irlsZ

# ---- helpers -----------------------------------------------------------------------
fit_enet <- function(x, y, ..., family = "gaussian")
  enet(x, y, family = family, nfolds = 0, thresh = tight, nthreads = 1, ...)
# intercept (when fitted) and coefficients at the l-th lambda
coefs <- function(f, l = 1L, intercept = TRUE)
  c(if (intercept) unname(f$a0[l]), unname(as.matrix(f$beta)[, l]))

# random data with tied predictor values and repeated rows
rand_data <- function(seed, n = 40L, p = 5L) {
  set.seed(seed)
  x <- matrix(round(stats::rnorm(n * p), 1), n, p)
  x[2, ] <- x[1, ]
  x[5, ] <- x[1, ]
  x[, 2] <- round(x[, 2])
  beta <- rep_len(c(1, -1, 0, 0.5, 0), p)
  list(x = x, y = round(drop(x %*% beta) + stats::rnorm(n), 2),
       w = sample(c(0.5, 1, 1, 2, 3.25), n, replace = TRUE))
}

settings <- list(
  list(alpha = 0.5),
  list(alpha = 1, standardize = FALSE),
  list(alpha = 0.3, intercept = FALSE, penalty.factor = c(1, 2, 0.5, 3, 1)),
  list(alpha = 0, intercept = FALSE, standardize = FALSE),
  list(alpha = 0.7, penalty.factor = c(0, 1, 2, 1, 1)),
  list(alpha = 1, lower.limits = c(-Inf, -0.2, 0, -Inf, -1), upper.limits = c(0.4, Inf, Inf, 0.1, 1)),
  list(alpha = 0.5, intercept = FALSE, lower.limits = 0)
)

test_that("enet() reproduces the examples proved in Lean", {
  g <- golden()
  for (nm in c("exA", "exB", "exC", "exD", "exE")) {
    e <- g[[nm]]
    f <- fit_enet(e$x, e$y, alpha = e$alpha, lambda = e$lambda, intercept = e$intercept,
                  standardize = e$standardize, weights = e$w,
                  penalty.factor = e$penalty.factor, lower.limits = e$lower.limits,
                  upper.limits = e$upper.limits)
    expect_equal(coefs(f, 1L, e$intercept), e$coef, tolerance = 1e-10, info = nm)
    expect_equal(unname(drop(predict(f, e$x, s = e$lambda))), e$fitted, tolerance = 1e-10,
                 info = nm)
    expect_equal(f$dev.ratio, e$dev.ratio, tolerance = 1e-10, info = nm)
    expect_identical(unname(as.matrix(f$beta)[, 1] == 0),
                     (if (e$intercept) e$coef[-1] else e$coef) == 0, info = nm)
  }
  # the wrappers
  e <- g$exA
  f <- lasso(e$x, e$y, family = "gaussian", lambda = e$lambda, standardize = FALSE,
             nfolds = 0, thresh = tight, nthreads = 1)
  expect_equal(coefs(f), e$coef, tolerance = 1e-10)
  e <- g$exE
  f <- ridge(e$x, e$y, family = "gaussian", lambda = e$lambda, standardize = FALSE,
             nfolds = 0, thresh = tight, nthreads = 1)
  expect_equal(coefs(f), e$coef, tolerance = 1e-10)
})

test_that("a sparse x gives the proved answers too", {
  skip_if_not_installed("Matrix")
  g <- golden()
  for (nm in c("exA", "exB", "exD")) {
    e <- g[[nm]]
    f <- fit_enet(Matrix::Matrix(e$x, sparse = TRUE), e$y, alpha = e$alpha, lambda = e$lambda,
                  standardize = e$standardize, weights = e$w,
                  penalty.factor = e$penalty.factor, lower.limits = e$lower.limits,
                  upper.limits = e$upper.limits)
    expect_equal(coefs(f), e$coef, tolerance = 1e-10, info = nm)
  }
})

test_that("the R copies of the Lean definitions reproduce the examples", {
  g <- golden()
  for (nm in c("exA", "exB", "exC", "exD", "exE")) {
    e <- g[[nm]]
    q <- spec_problem(e$x, e$y, e$w, e$alpha, e$lambda, e$intercept, e$standardize,
                      e$penalty.factor, e$lower.limits, e$upper.limits)
    o <- q$orig
    expect_equal(o$p1, e$p1, tolerance = 1e-13, info = nm)
    expect_equal(o$p2, e$p2, tolerance = 1e-13, info = nm)
    expect_equal(c(if (e$intercept) 1, q$scale), e$scale, tolerance = 1e-13, info = nm)
    expect_equal(c(if (e$intercept) 0, q$v), e$v, tolerance = 1e-13, info = nm)
    if (e$alpha < 1) expect_equal(q$sy, e$sy, tolerance = 1e-13, info = nm)
    expect_equal(spec_fit(o$X, e$coef), e$fitted, tolerance = 1e-13, info = nm)
    expect_equal(spec_wrss(o$w, o$X, o$y, e$coef), e$wrss, tolerance = 1e-13, info = nm)
    expect_equal(spec_obj(o$w, o$X, o$y, o$p1, o$p2, e$coef), e$obj, tolerance = 1e-13,
                 info = nm)
    # `cd_fixed`: no update moves the proved optimum
    new <- vapply(seq_along(e$coef), function(j)
      spec_cd_new(o$lo, o$hi, o$w, o$X, o$y, o$p1, o$p2, e$coef, j), 1)
    expect_equal(new, e$coef, tolerance = 1e-13, info = nm)
    # coordinate descent by the definitions, on the standardised problem, ends there
    expect_equal(q$unstd(spec_cd(q$std)), e$coef, tolerance = 1e-10, info = nm)
  }
  # exA: null model, gradient there, one cycle of updates and its objective values
  e <- g$exA
  pth <- g$exA_path
  o <- spec_problem(e$x, e$y, NULL, e$alpha, e$lambda, standardize = FALSE)$orig
  expect_equal(spec_score(o$w, o$X, o$y, pth$null), pth$score_null, tolerance = 1e-13)
  expect_equal(max(abs(pth$score_null[-1])), pth$lambda_max)
  b <- pth$null
  expect_equal(spec_obj(o$w, o$X, o$y, o$p1, o$p2, b), pth$obj[1], tolerance = 1e-13)
  for (k in seq_along(pth$order)) {
    j <- pth$order[k] + 1
    b[j] <- spec_cd_new(o$lo, o$hi, o$w, o$X, o$y, o$p1, o$p2, b, j)
    expect_equal(b, pth$cycle[k, ], tolerance = 1e-13)
    expect_equal(spec_obj(o$w, o$X, o$y, o$p1, o$p2, b), pth$obj[k + 1], tolerance = 1e-13)
  }
  # exE: the closed form
  e <- g$exE
  o <- spec_problem(e$x, e$y, NULL, e$alpha, e$lambda, standardize = FALSE)$orig
  G <- outer(1:3, 1:3, Vectorize(function(j, k) spec_gram(o$w, o$X, j, k)))
  expect_equal(solve(G + diag(o$p2)), g$exE_ridge$A, tolerance = 1e-12)
  expect_equal(drop(g$exE_ridge$A %*% spec_xty(o$w, o$X, o$y)), e$coef, tolerance = 1e-13)
})

test_that("lambda_max and the null model are those of the Lean (exA.lamMax)", {
  g <- golden()
  e <- g$exA
  f <- enet(e$x, e$y, family = "gaussian", alpha = 1, standardize = FALSE, nfolds = 0,
            nlambda = 5, thresh = tight, nthreads = 1)
  expect_equal(f$lambda[1], g$exA_path$lambda_max, tolerance = 1e-13)
  expect_equal(coefs(f, 1L), g$exA_path$null, tolerance = 1e-13)
  # just below lambda_max the null model is no longer optimal
  f <- fit_enet(e$x, e$y, alpha = 1, standardize = FALSE,
                lambda = g$exA_path$lambda_max * c(1.5, 1, 0.99))
  expect_identical(unname(f$df), c(0, 0, 1))
})

test_that("coordinate descent by the Lean definitions agrees with the engine", {
  for (seed in 1:2) {
    d <- rand_data(seed)
    for (k in seq_along(settings)) {
      a <- settings[[k]]
      a$lambda <- if (seed == 1) 0.15 else 0.04
      a$weights <- if (k %% 2) d$w
      icpt <- !identical(a$intercept, FALSE)
      f <- do.call(fit_enet, c(list(d$x, d$y), a))
      q <- do.call(spec_problem, c(list(d$x, d$y), a))
      expect_equal(coefs(f, 1L, icpt), q$unstd(spec_cd(q$std)), tolerance = 1e-9,
                   info = paste(seed, k))
    }
  }
})

test_that("every solver route satisfies the optimality conditions (kkt_gap, cd_fixed_iff)", {
  skip_if_not_installed("Matrix")
  check <- function(x, y, a, info) {
    icpt <- !identical(a$intercept, FALSE)
    lams <- c(0.4, 0.15, 0.04)
    f <- do.call(fit_enet, c(list(x, y, lambda = lams), a))
    for (l in seq_along(lams)) {
      q <- do.call(spec_problem, c(list(as.matrix(x), y, lambda = lams[l]), a))
      o <- q$orig
      b <- coefs(f, l, icpt)
      free <- all(is.infinite(c(o$lo, o$hi)))
      # the right-hand side of kkt_gap (no limits): zero at an exact solution
      if (free) expect_lt(abs(spec_gap(o$w, o$X, o$y, o$p1, o$p2, b)), 1e-9)
      # a fixed point of the update, on the original scale ...
      new <- vapply(seq_along(b), function(j)
        spec_cd_new(o$lo, o$hi, o$w, o$X, o$y, o$p1, o$p2, b, j), 1)
      expect_equal(new, b, tolerance = 1e-9, info = info)
      # ... which is the code's update on the standardised scale (isMin_unstd)
      s <- q$std
      gam <- if (icpt) c(b[1] + sum(spec_wmean_cols(o$w, as.matrix(x)) * b[-1]), q$scale * b[-1])
             else q$scale * b
      expect_equal(q$unstd(gam), b, tolerance = 1e-12, info = info)
      expect_equal(spec_fit(s$X, gam), spec_fit(o$X, b), tolerance = 1e-10, info = info)  # fit_unstd
      expect_equal(spec_obj(s$w, s$X, s$y, s$p1, s$p2, gam),
                   spec_obj(o$w, o$X, o$y, o$p1, o$p2, b), tolerance = 1e-10,
                   info = info)                                        # obj_unstd
      # screen_isMin / not_isMin_of_violation: zero coefficients pass the KKT check
      zero <- b == 0
      if (free)
        expect_true(all(abs(spec_score(o$w, o$X, o$y, b))[zero] <= o$p1[zero] + 1e-9), info = info)
      # the code's R^2 is 1 - wrss / null deviance
      expect_equal(f$dev.ratio[l], 1 - spec_wrss(o$w, o$X, o$y, b) / q$sy^2, tolerance = 1e-9,
                   info = info)
    }
  }
  spec_wmean_cols <- function(w, x) apply(x, 2, function(col) spec_wmean(w, col))
  d <- rand_data(3)
  wide <- rand_data(4, n = 12L, p = 20L)   # fewer rows than columns: not the cross-product route
  xs <- Matrix::Matrix(d$x * (abs(d$x) > 0.4), sparse = TRUE)
  for (k in seq_along(settings)) {
    a <- settings[[k]]
    check(d$x, d$y, c(a, list(weights = d$w)), paste("dense", k))
    check(xs, d$y, a, paste("sparse", k))
    a$penalty.factor <- if (!is.null(a$penalty.factor)) rep_len(a$penalty.factor, 20)
    if (length(a$lower.limits) > 1) a$lower.limits <- rep_len(a$lower.limits, 20)
    if (length(a$upper.limits) > 1) a$upper.limits <- rep_len(a$upper.limits, 20)
    check(wide$x, wide$y, a, paste("wide", k))
  }
})

test_that("each update lowers the objective by at least c / 2 * change^2 (cd_decrease)", {
  d <- rand_data(5)
  for (a in settings[c(1, 3, 6)]) {
    q <- do.call(spec_problem, c(list(d$x, d$y, d$w, lambda = 0.1), a))$std
    beta <- rep(0, ncol(q$X))
    for (it in 1:3) for (j in seq_along(beta)) {
      before <- spec_obj(q$w, q$X, q$y, q$p1, q$p2, beta)
      old <- beta[j]
      beta[j] <- spec_cd_new(q$lo, q$hi, q$w, q$X, q$y, q$p1, q$p2, beta, j)
      cj <- spec_gram(q$w, q$X, j, j) + q$p2[j]
      after <- spec_obj(q$w, q$X, q$y, q$p1, q$p2, beta)
      expect_lte(after + cj / 2 * (old - beta[j])^2, before + 1e-12)
      # cd_exact: no other allowed value of the coefficient does better
      for (b in c(old, 0, beta[j] + c(-0.1, 0.1))) {
        if (b < q$lo[j] || b > q$hi[j]) next
        other <- replace(beta, j, b)
        expect_lte(after + cj / 2 * (b - beta[j])^2,
                   spec_obj(q$w, q$X, q$y, q$p1, q$p2, other) + 1e-12)
      }
    }
  }
})

test_that("the fit beats nearby coefficient vectors by the proved margin (kkt_lower)", {
  d <- rand_data(6)
  set.seed(60)
  for (a in settings[c(1, 2, 5, 6)]) {
    f <- do.call(fit_enet, c(list(d$x, d$y, lambda = 0.1), a))
    o <- do.call(spec_problem, c(list(d$x, d$y, lambda = 0.1), a))$orig
    b <- coefs(f)
    at <- spec_obj(o$w, o$X, o$y, o$p1, o$p2, b)
    for (rep in 1:5) {
      b2 <- pmin(pmax(b + stats::rnorm(length(b), sd = 0.2), o$lo), o$hi)
      dlt <- b2 - b
      curv <- 1 / 2 * sum(o$w * spec_fit(o$X, dlt)^2) + sum(o$p2 / 2 * dlt^2)  # RR.Enet.curv
      expect_lte(at + curv, spec_obj(o$w, o$X, o$y, o$p1, o$p2, b2) + 1e-9)
    }
  }
})

test_that("changes of scale and order act as proved", {
  d <- rand_data(7)
  x <- d$x; y <- d$y; w <- d$w
  lam <- c(0.3, 0.05)
  base <- fit_enet(x, y, alpha = 0.5, lambda = lam, weights = w)
  b <- cbind(coefs(base, 1L), coefs(base, 2L))
  both <- function(f) cbind(coefs(f, 1L), coefs(f, 2L))
  # enet_yScale: a * y at a * lambda gives a * coefficients
  f <- fit_enet(x, 7 * y, alpha = 0.5, lambda = 7 * lam, weights = w)
  expect_equal(both(f), 7 * b, tolerance = 1e-9)
  # obj_weightScale: only the proportions of the weights matter
  f <- fit_enet(x, y, alpha = 0.5, lambda = lam, weights = 3.5 * w)
  expect_equal(both(f), b, tolerance = 1e-9)
  # obj_rowEquiv
  o <- sample(nrow(x))
  f <- fit_enet(x[o, ], y[o], alpha = 0.5, lambda = lam, weights = w[o])
  expect_equal(both(f), b, tolerance = 1e-9)
  # obj_fiber: integer weights are repeated rows
  k <- sample(1:3, nrow(x), replace = TRUE)
  rows <- rep(seq_len(nrow(x)), k)
  f1 <- fit_enet(x, y, alpha = 0.5, lambda = lam, weights = k)
  f2 <- fit_enet(x[rows, ], y[rows], alpha = 0.5, lambda = lam)
  expect_equal(both(f2), both(f1), tolerance = 1e-9)
  # obj_colPerm, with penalty factors
  pf <- c(1, 2, 0.5, 3, 1)
  s <- c(3, 1, 5, 2, 4)
  f1 <- fit_enet(x, y, alpha = 0.5, lambda = lam, weights = w, penalty.factor = pf)
  f2 <- fit_enet(x[, s], y, alpha = 0.5, lambda = lam, weights = w, penalty.factor = pf[s])
  expect_equal(both(f2), both(f1)[c(1, s + 1), ], tolerance = 1e-9)
  # obj_unstd: standardize = TRUE is standardize = FALSE on columns scaled by hand
  wn <- w / sum(w)
  sc <- sqrt(apply(x, 2, function(col) spec_wvar(wn, col)))
  f <- fit_enet(sweep(x, 2, sc, "/"), y, alpha = 0.5, lambda = lam, weights = w,
                standardize = FALSE)
  expect_equal(both(f), b * c(1, sc), tolerance = 1e-9)
  # a constant column is left out with a zero coefficient
  f <- fit_enet(cbind(x, 2), y, alpha = 0.5, lambda = lam, weights = w)
  expect_equal(both(f), rbind(b, 0), tolerance = 1e-12)
})

test_that("ridge() is the closed form and least squares on augmented data", {
  d <- rand_data(8)
  lam <- 0.2
  for (icpt in c(TRUE, FALSE)) {
    f <- ridge(d$x, d$y, family = "gaussian", lambda = lam, weights = d$w, intercept = icpt,
               nfolds = 0, thresh = tight, nthreads = 1)
    b <- coefs(f, 1L, icpt)
    o <- spec_problem(d$x, d$y, d$w, 0, lam, intercept = icpt)$orig
    expect_true(all(o$p1 == 0))
    P <- ncol(o$X)
    G <- outer(seq_len(P), seq_len(P), Vectorize(function(j, k) spec_gram(o$w, o$X, j, k)))
    # ridge_isMin_iff_eq
    expect_equal(b, drop(solve(G + diag(o$p2), spec_xty(o$w, o$X, o$y))), tolerance = 1e-9)
    # ridge_isMin_iff: X'W(y - Xb) = p2 * b
    expect_equal(spec_score(o$w, o$X, o$y, b), o$p2 * b, tolerance = 1e-10)
    # ridge_isMin_iff_isOLS: one extra row per penalised coefficient, weight p2
    pen <- which(o$p2 > 0)
    aug <- ols(rbind(o$X, diag(P)[pen, , drop = FALSE]), c(o$y, rep(0, length(pen))),
               weights = c(o$w, o$p2[pen]), intercept = FALSE, nthreads = 1)
    expect_equal(unname(aug$coefficients), b, tolerance = 1e-9)
    # ridge_obj_eq_aug
    expect_equal(spec_obj(o$w, o$X, o$y, o$p1, o$p2, b), aug$rss / 2, tolerance = 1e-10)
  }
})

test_that("the generated lambda sequence starts where the null model stops being optimal", {
  d <- rand_data(9)
  for (a in list(list(alpha = 1), list(alpha = 0.4, penalty.factor = c(0, 1, 2, 1, 1)),
                 list(alpha = 0.6, intercept = FALSE, standardize = FALSE))) {
    f <- do.call(enet, c(list(d$x, d$y, family = "gaussian", weights = d$w, nfolds = 0,
                              nlambda = 4, thresh = tight, nthreads = 1), a))
    icpt <- !identical(a$intercept, FALSE)
    b <- coefs(f, 1L, icpt)
    q <- do.call(spec_problem, c(list(d$x, d$y, d$w, lambda = f$lambda[1]), a))
    o <- q$orig
    pen <- o$p1 > 0
    expect_true(all(b[pen] == 0))
    g <- spec_score(o$w, o$X, o$y, b)
    expect_lt(max(abs(g[!pen]), 0), 1e-10)             # stationary in the unpenalised ones
    # lamMax_spec: lambda_max = max |g_j| / (v_j * s_j) / alpha
    vs <- (c(if (icpt) 0, q$v) * c(if (icpt) 1, q$scale))[pen]
    expect_equal(f$lambda[1], max(abs(g[pen]) / vs) / a$alpha, tolerance = 1e-10)
    # null_isMin_iff: every gradient entry within its bound, one of them on it
    expect_true(all(abs(g[pen]) <= o$p1[pen] * (1 + 1e-10)))
    expect_equal(max(abs(g[pen]) / o$p1[pen]), 1, tolerance = 1e-10)
  }
})

test_that("binomial: the Newton step problem and the optimality conditions", {
  d <- rand_data(10, n = 60L)
  set.seed(100)
  y <- stats::rbinom(60, 1, stats::plogis(d$x[, 1] - d$x[, 2]))
  for (a in list(list(alpha = 0.5), list(alpha = 1, weights = d$w),
                 list(alpha = 0.2, penalty.factor = c(0, 1, 2, 1, 1), weights = d$w),
                 list(alpha = 0.5, intercept = FALSE, standardize = FALSE))) {
    icpt <- !identical(a$intercept, FALSE)
    lams <- c(0.08, 0.02)
    f <- do.call(fit_enet, c(list(d$x, y, lambda = lams, family = "binomial"), a))
    for (l in seq_along(lams)) {
      q <- do.call(spec_problem, c(list(d$x, y, lambda = lams[l], family = "binomial"), a))
      o <- q$orig
      b <- coefs(f, l, icpt)
      # KKTL (no limits), in the form of kkt_univ_iff
      dg <- spec_grad_l(o$w, o$X, o$y, b) - o$p2 * b
      expect_true(all(abs(dg) <= o$p1 + 1e-8))
      expect_equal(dg * b, o$p1 * abs(b), tolerance = 1e-8)
      # irls_score: the weighted least-squares problem of the Newton step has
      # the gradient of the log-likelihood
      pr <- spec_prob(o$X, b)
      ww <- spec_irls_w(o$w, pr)
      z <- spec_irls_z(spec_fit(o$X, b), o$y, pr)
      expect_equal(spec_score(ww, o$X, z, b), spec_grad_l(o$w, o$X, o$y, b), tolerance = 1e-12)
      # irls_fixed_point_isMin: the fit solves its own Newton step problem
      new <- vapply(seq_along(b), function(j)
        spec_cd_new(o$lo, o$hi, ww, o$X, z, o$p1, o$p2, b, j), 1)
      expect_equal(new, b, tolerance = 1e-7)
      # logistic_isMin_of_kkt: nearby coefficient vectors are no better
      at <- spec_obj_l(o$w, o$X, o$y, o$p1, o$p2, b)
      for (rep in 1:4) {
        b2 <- b + stats::rnorm(length(b), sd = 0.1)
        expect_lte(at, spec_obj_l(o$w, o$X, o$y, o$p1, o$p2, b2) + 1e-9)
      }
    }
  }
  # softplus_tangent
  for (u in c(-30, -2, 0, 0.5, 3)) for (v in c(-25, -1, 0.2, 4, 30))
    expect_lte(spec_softplus(u) + spec_sigmoid(u) * (v - u), spec_softplus(v) + 1e-12)
})
