# svm() against its formal specification in dev/lean/core/RR/Svm.
#
# What Lean proves is listed in dev/lean/core/README-svm.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Svm/Golden.lean, whose solutions, intercepts,
#     decision values, objective values, solver steps and votes are proved
#     exactly, must be reproduced;
#  2. line-by-line R copies of the Lean definitions (the selection rule, the
#     step, the intercept) must agree with the C++ solver step for step on
#     random problems;
#  3. the proved consequences (feasibility, the optimality conditions up to
#     the tolerance, the bound of the stopping rule, weak and strong duality,
#     the descent of every step) are evaluated numerically at the fit.

golden <- function() eval(parse(testthat::test_path("data", "lean-svm-golden.R")))

# ---- the definitions of RR/Svm/Basic.lean ------------------------------------
mulVec <- function(A, v) as.numeric(A %*% v)
spec_dual <- function(Q, p, a) sum(a * mulVec(Q, a)) / 2 + sum(p * a)      # RR.Svm.dual
spec_grad <- function(Q, p, a) mulVec(Q, a) + p                           # RR.Svm.grad
spec_feas <- function(y, C, a, tol = 0)                                    # RR.Svm.Feas
  all(a >= 0) && all(a <= C) && abs(sum(y * a)) <= tol
spec_up <- function(y, C, a) (y == 1 & a < C) | (y == -1 & a > 0)          # RR.Svm.up
spec_low <- function(y, C, a) (y == 1 & a > 0) | (y == -1 & a < C)         # RR.Svm.low
spec_viol <- function(Q, p, y, a) -(y * spec_grad(Q, p, a))               # RR.Svm.viol
spec_kktEps <- function(Q, p, y, C, a, rho, eps) {                         # RR.Svm.KKTeps
  g <- spec_grad(Q, p, a) + rho * y
  all(g[a < C] >= -eps) && all(g[a > 0] <= eps)
}

# ---- RR/Svm/Smo.lean, Select.lean --------------------------------------------
spec_eta <- function(Q, y, i, j) Q[i, i] + Q[j, j] - 2 * y[i] * y[j] * Q[i, j]   # eta
spec_roomUp <- function(y, C, a, i) if (y[i] == 1) C[i] - a[i] else a[i]         # roomUp
spec_roomLow <- function(y, C, a, j) if (y[j] == 1) a[j] else C[j] - a[j]        # roomLow
spec_stepLen <- function(Q, p, y, C, a, i, j) {                                  # stepLen
  v <- spec_viol(Q, p, y, a)
  e <- spec_eta(Q, y, i, j)
  r <- min(spec_roomUp(y, C, a, i), spec_roomLow(y, C, a, j))
  if (e > 0) min((v[i] - v[j]) / e, r) else r
}
spec_smo <- function(Q, p, y, C, a, i, j) {                                      # smo
  t <- spec_stepLen(Q, p, y, C, a, i, j)
  a[i] <- a[i] + t * y[i]
  a[j] <- a[j] - t * y[j]
  a
}
spec_selI <- function(Q, p, y, C, a) {                                           # IsSelI
  v <- spec_viol(Q, p, y, a)
  u <- which(spec_up(y, C, a))
  if (!length(u)) return(NA_integer_)
  u[which.max(v[u])]                       # which.max: the first of the largest
}
spec_selJ <- function(Q, p, y, C, a, i, tau = 1e-12) {                           # IsSelJ
  v <- spec_viol(Q, p, y, a)
  l <- which(spec_low(y, C, a) & v < v[i])
  if (!length(l)) return(NA_integer_)
  sc <- vapply(l, function(k) {                                                  # score
    e <- spec_eta(Q, y, i, k)
    (v[i] - v[k])^2 / (if (e > 0) e else tau)
  }, 0)
  l[which.max(sc)]
}
spec_rho <- function(Q, p, y, C, a) {                       # rho_free_mean, rho_between
  v <- spec_viol(Q, p, y, a)
  free <- a > 0 & a < C
  if (any(free)) return(mean(v[free]))
  (max(v[spec_up(y, C, a)]) + min(v[spec_low(y, C, a)])) / 2
}
# The solver as the code runs it: `steps` steps from zero, or until the
# stopping rule holds. viol is carried from step to step by `grad_step`
# (v - t * (K[i, ] - K[j, ]) with K = y y' Q) instead of being recomputed, in
# the code's order of operations, so that the C++ must agree to the last bit
# and ties are broken the same way. `ok` says whether, at every step, the
# carried viol agreed with its definition and the pair chosen satisfied
# IsSelI and IsSelJ as defined (up to rounding).
spec_solve <- function(Q, p, y, C, tol, steps = Inf, tau = 1e-12) {
  n <- length(p)
  K <- outer(y, y) * Q
  kd <- diag(K)
  a <- numeric(n)
  V <- -y * p
  it <- 0
  ok <- TRUE
  repeat {
    up <- spec_up(y, C, a); low <- spec_low(y, C, a)
    if (!any(up) || !any(low)) break
    m <- max(V[up]); M <- min(V[low])
    if (m - M <= tol || it >= steps) break
    i <- which(up & V == m)[1L]
    b <- m - V
    e <- (kd[i] + kd) - 2 * K[i, ]
    sc <- ifelse(b > 0, (b * b) / ifelse(e > 0, e, tau), -1)
    best <- max(sc[low])
    if (!(best > 0)) break
    j <- which(low & sc == best)[1L]
    # the definitions, evaluated from scratch
    v0 <- spec_viol(Q, p, y, a)
    i0 <- spec_selI(Q, p, y, C, a); j0 <- spec_selJ(Q, p, y, C, a, i)
    sc0 <- function(k) { ee <- spec_eta(Q, y, i, k); (v0[i] - v0[k])^2 / (if (ee > 0) ee else tau) }
    ok <- ok && max(abs(v0 - V)) < 1e-9 && abs(v0[i] - v0[i0]) < 1e-9 &&
      abs(sc0(j) - sc0(j0)) <= 1e-7 * (1 + abs(sc0(j0))) &&
      abs(spec_eta(Q, y, i, j) - e[j]) < 1e-9
    bb <- V[i] - V[j]
    ru <- spec_roomUp(y, C, a, i); rl <- spec_roomLow(y, C, a, j)
    s <- min(ru, rl)
    if (e[j] > 0) s <- min(bb / e[j], s)
    ok <- ok && abs(s - spec_stepLen(Q, p, y, C, a, i, j)) < 1e-9
    if (s == ru) a[i] <- if (y[i] > 0) C[i] else 0 else a[i] <- a[i] + s * y[i]
    if (s == rl) a[j] <- if (y[j] > 0) 0 else C[j] else a[j] <- a[j] - s * y[j]
    V <- V - s * (K[i, ] - K[j, ])
    it <- it + 1
  }
  list(a = a, iter = it, ok = ok)
}

# ---- RR/Svm/Classify.lean, Regress.lean, Multi.lean ---------------------------
spec_svcQ <- function(K, y) outer(y, y) * K                                  # svcQ
spec_hinge <- function(t) pmax(0, 1 - t)                                     # hinge
spec_primal <- function(K, y, C, beta, b)                                    # primal
  sum(beta * mulVec(K, beta)) / 2 + sum(C * spec_hinge(y * (mulVec(K, beta) + b)))
spec_epsLoss <- function(eps, r) pmax(0, abs(r) - eps)                       # epsLoss
spec_primalR <- function(K, z, eps, C, beta, b)                              # primalR
  sum(beta * mulVec(K, beta)) / 2 + sum(C * spec_epsLoss(eps, z - mulVec(K, beta) - b))
spec_svrQ <- function(K) {                                                   # svrQ
  s <- rep(c(1, -1), each = nrow(K))
  outer(s, s) * rbind(cbind(K, K), cbind(K, K))
}
spec_votes <- function(win, k) {                                             # votes
  vapply(seq_len(k), function(c) {
    sum(vapply(seq_len(k), function(d)
      (c < d && isTRUE(win[c, d])) || (d < c && identical(win[d, c], FALSE)), NA))
  }, 0L)
}
spec_pred <- function(v) which(v == max(v))[1L]                              # IsPred
kern <- function(kernel, gamma = 1, coef0 = 0, degree = 3) switch(kernel,
  linear = function(u, v) sum(u * v),                                        # linKer
  polynomial = function(u, v) (gamma * sum(u * v) + coef0)^degree,           # polyKer
  rbf = function(u, v) exp(-gamma * sum((u - v)^2)))
kmat <- function(ker, X) {                                                   # kmat
  n <- nrow(X)
  K <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) K[i, j] <- ker(X[i, ], X[j, ])
  K
}
two <- function(y) factor(ifelse(y > 0, "pos", "neg"), levels = c("pos", "neg"))
qp <- function(Q, p, y, C, tol = 1e-12, max_iter = 0, shrinking = FALSE)
  roadrunner:::svm_qp_cpp(Q, p, y, C, tol, max_iter, shrinking)

# ============================ 1. worked examples ==============================

test_that("exA: the linear two-class fit and the whole run of the solver", {
  e <- golden()$exA
  fit <- svm(e$x, two(e$y), kernel = "linear", cost = 1, scale = FALSE, tol = 0, nthreads = 1)
  a <- numeric(length(e$y)); a[fit$index] <- abs(fit$coefs[, 1])
  expect_equal(a, e$a, tolerance = 1e-12)
  expect_equal(fit$intercept, e$rho, tolerance = 1e-12)
  coef <- numeric(length(e$y)); coef[fit$index] <- fit$coefs[, 1]
  expect_equal(coef, e$coef, tolerance = 1e-12)
  expect_equal(as.numeric(fit$w), e$w, tolerance = 1e-12)
  expect_equal(fit$objective, e$dual, tolerance = 1e-12)
  expect_equal(fit$iterations, length(e$trace))
  expect_true(fit$converged)
  expect_equal(as.numeric(predict(fit, e$x, type = "decision")), e$dec, tolerance = 1e-12)
  expect_equal(as.numeric(predict(fit, e$newx, type = "decision")), e$decnew, tolerance = 1e-12)
  expect_equal(predict(fit, e$newx), two(e$decnew))
  off <- e$dec != 0                        # two rows sit exactly on the boundary
  expect_equal(fit$fitted[off], two(e$dec)[off])
  # the regularised hinge loss of the fit is minus the dual objective
  expect_equal(spec_primal(e$K, e$y, e$C, coef, fit$intercept), -e$dual, tolerance = 1e-12)
  # every step of the run
  Q <- spec_svcQ(e$K, e$y); p <- rep(-1, length(e$y))
  a <- numeric(length(e$y))
  for (s in seq_along(e$trace)) {
    st <- e$trace[[s]]
    expect_identical(spec_selI(Q, p, e$y, e$C, a), as.integer(st$i))
    expect_identical(spec_selJ(Q, p, e$y, e$C, a, st$i), as.integer(st$j))
    a <- spec_smo(Q, p, e$y, e$C, a, st$i, st$j)
    expect_equal(a, st$a, tolerance = 1e-13)
    eng <- qp(Q, p, e$y, e$C, tol = 0, max_iter = s)
    expect_equal(eng$alpha, st$a, tolerance = 1e-13)
    expect_equal(eng$obj, st$dual, tolerance = 1e-13)
  }
})

test_that("exB: polynomial kernel, scaled data, a cost per row", {
  e <- golden()$exB
  cw <- c(pos = e$class_weights[1], neg = e$class_weights[2])
  fit <- svm(e$x, two(e$y), kernel = "polynomial", degree = 2, gamma = 1, coef0 = 1,
             cost = e$cost, class.weights = cw, weights = e$weights, tol = 1e-13, nthreads = 1)
  expect_equal(unname(fit$xbar), e$mu, tolerance = 1e-14)
  expect_equal(unname(fit$x.scale), e$s, tolerance = 1e-14)
  coef <- numeric(length(e$y)); coef[fit$index] <- fit$coefs[, 1]
  expect_equal(coef, e$coef, tolerance = 1e-9)
  expect_equal(fit$intercept, e$rho, tolerance = 1e-9)
  expect_equal(fit$objective, e$dual, tolerance = 1e-10)
  expect_equal(as.numeric(predict(fit, e$x, type = "decision")), e$dec, tolerance = 1e-9)
  expect_equal(as.numeric(predict(fit, e$newx, type = "decision")), e$decnew, tolerance = 1e-9)
  # the kernel matrix of the scaled rows
  xs <- sweep(sweep(e$x, 2, e$mu), 2, e$s, "/")
  expect_equal(kmat(kern("polynomial", 1, 1, 2), xs), e$K, tolerance = 1e-13)
})

test_that("exC: regression", {
  e <- golden()$exC
  fit <- svm(e$x, e$z, kernel = "linear", cost = e$C[1], epsilon = e$eps, scale = FALSE,
             tol = 1e-13, nthreads = 1)
  beta <- numeric(length(e$z)); beta[fit$index] <- fit$coefs[, 1]
  expect_equal(beta, e$beta, tolerance = 1e-10)
  expect_equal(fit$intercept, e$rho, tolerance = 1e-10)
  expect_equal(fit$fitted, e$fit, tolerance = 1e-10)
  expect_equal(fit$objective, e$dual, tolerance = 1e-10)
  expect_equal(as.numeric(fit$w), e$w, tolerance = 1e-10)
  expect_equal(predict(fit, e$newx), e$pred, tolerance = 1e-10)
  expect_equal(spec_primalR(e$K, e$z, e$eps, e$C, beta, fit$intercept), -e$dual,
               tolerance = 1e-10)
  # the two coordinates per row, through the solver's own interface
  n <- length(e$z)
  s <- rep(c(1, -1), each = n)
  eng <- qp(spec_svrQ(e$K), c(e$eps - e$z, e$eps + e$z), s, c(e$C, e$C), tol = 1e-13)
  expect_equal(eng$alpha, c(e$al, e$ar), tolerance = 1e-10)
  expect_equal(eng$rho, e$rho, tolerance = 1e-10)
})

test_that("exD: three classes, the machines of the pairs and the vote", {
  e <- golden()$exD
  y <- factor(c("a", "b", "c")[e$cls])
  fit <- svm(e$x, y, kernel = "linear", cost = 1, scale = FALSE, tol = 1e-13, nthreads = 1)
  expect_equal(unname(fit$pairs), rbind(c(1L, 2L), c(1L, 3L), c(2L, 3L)))
  dn <- predict(fit, e$newx, type = "decision")
  for (q in 1:3) {
    pe <- e$pairs[[q]]
    coef <- numeric(nrow(e$x)); coef[fit$index] <- fit$coefs[, q]
    expect_equal(coef[pe$idx], pe$coef, tolerance = 1e-10)
    expect_true(all(coef[-pe$idx] == 0))
    expect_equal(fit$intercept[q], pe$rho, tolerance = 1e-10)
    expect_equal(fit$objective[q], pe$dual, tolerance = 1e-10)
    expect_equal(unname(fit$w[, q]), pe$w, tolerance = 1e-10)
    expect_equal(unname(dn[, q]), pe$decnew, tolerance = 1e-10)
  }
  expect_equal(unname(predict(fit, e$newx, type = "votes")), e$votes)
  expect_equal(as.integer(predict(fit, e$newx)), e$pred)
  # the three-way tie goes to the first class
  tie <- which(apply(e$votes, 1, function(v) all(v == 1)))
  expect_true(length(tie) >= 1L)
  expect_true(all(e$pred[tie] == 1L))
  # the R copy of the vote
  for (r in seq_len(nrow(e$newx))) {
    win <- matrix(NA, 3, 3)
    win[1, 2] <- dn[r, 1] > 0; win[1, 3] <- dn[r, 2] > 0; win[2, 3] <- dn[r, 3] > 0
    v <- spec_votes(win, 3L)
    expect_equal(v, e$votes[r, ])
    expect_equal(spec_pred(v), e$pred[r])
  }
})

# ================== 2. the definitions against the C++ solver =================

rand_problem <- function(seed, n = 14, p = 3, kernel = "rbf", ties = FALSE) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n)
  if (ties) X <- round(X)                   # repeated rows, a singular kernel matrix
  y <- sample(rep(c(1, -1), length.out = n))
  K <- kmat(kern(kernel, 0.5, 1, 2), X)
  C <- runif(n, 0.3, 2)
  list(X = X, y = y, K = K, C = C, Q = spec_svcQ(K, y), p = rep(-1, n))
}

test_that("the solver takes the steps of the specification, one by one", {
  for (seed in 1:6) for (kernel in c("rbf", "polynomial", "linear")) {
    d <- rand_problem(seed, kernel = kernel, ties = seed %% 2 == 0)
    ref <- spec_solve(d$Q, d$p, d$y, d$C, tol = 1e-3)
    eng <- qp(d$Q, d$p, d$y, d$C, tol = 1e-3)
    expect_true(ref$ok, info = paste(seed, kernel))
    expect_equal(eng$iter, ref$iter, info = paste(seed, kernel))
    expect_identical(eng$alpha, ref$a, info = paste(seed, kernel))
    expect_equal(eng$rho, spec_rho(d$Q, d$p, d$y, d$C, ref$a), tolerance = 1e-9)
    expect_equal(eng$grad, spec_grad(d$Q, d$p, eng$alpha), tolerance = 1e-9)
    expect_equal(eng$obj, spec_dual(d$Q, d$p, eng$alpha), tolerance = 1e-10)
    for (k in c(1, 2, 3, 5, 8)) {
      refk <- spec_solve(d$Q, d$p, d$y, d$C, tol = 0, steps = k)
      engk <- qp(d$Q, d$p, d$y, d$C, tol = 0, max_iter = k)
      expect_identical(engk$alpha, refk$a, info = paste(seed, kernel, k))
    }
  }
})

test_that("the regression problem takes the steps of the specification", {
  for (seed in 1:4) {
    set.seed(100 + seed)
    n <- 10
    X <- matrix(rnorm(n * 2), n)
    z <- X[, 1] + rnorm(n, sd = 0.3)
    K <- kmat(kern("rbf", 0.7), X)
    Q <- spec_svrQ(K); p <- c(0.1 - z, 0.1 + z); s <- rep(c(1, -1), each = n); C <- rep(1.5, 2 * n)
    ref <- spec_solve(Q, p, s, C, tol = 1e-4)
    eng <- qp(Q, p, s, C, tol = 1e-4)
    expect_true(ref$ok)
    expect_equal(eng$iter, ref$iter)
    expect_identical(eng$alpha, ref$a)
    # svm() builds the same problem from the data (its kernel values differ
    # from R's in the last bit, so the solutions are compared, not the steps)
    tight <- qp(Q, p, s, C, tol = 1e-12)
    fit <- svm(X, z, gamma = 0.7, cost = 1.5, epsilon = 0.1, scale = FALSE, tol = 1e-12,
               shrinking = FALSE, nthreads = 1)
    beta <- numeric(n); beta[fit$index] <- fit$coefs[, 1]
    expect_equal(beta, tight$alpha[1:n] - tight$alpha[n + 1:n], tolerance = 1e-8)
    expect_equal(fit$intercept, tight$rho, tolerance = 1e-8)
    expect_equal(fit$objective, tight$obj, tolerance = 1e-10)
  }
})

test_that("every step keeps the point feasible and lowers the objective (smo_feas, smo_lt)", {
  d <- rand_problem(11, n = 16)
  prev <- 0
  for (k in 1:25) {
    eng <- qp(d$Q, d$p, d$y, d$C, tol = 0, max_iter = k)
    if (eng$iter < k) break
    expect_true(spec_feas(d$y, d$C, eng$alpha, tol = 1e-12))
    expect_lt(eng$obj, prev)
    prev <- eng$obj
  }
})

test_that("every step of the block phase is a step of the specification on a violating pair", {
  # with shrinking and 1,000 coordinates or more the solver starts inside small
  # blocks; stopping it after k and k + 1 steps shows step k + 1
  for (kernel in c("rbf", "linear")) {
    d <- rand_problem(61, n = 1000, kernel = kernel)
    run <- function(k) qp(d$Q, d$p, d$y, d$C, tol = 1e-3, max_iter = k, shrinking = TRUE)
    total <- run(0)
    expect_true(total$converged)
    for (k in unique(round(c(1:12, seq(20, total$iter - 2, length.out = 25))))) {
      one <- run(k); two <- run(k + 1)
      expect_equal(c(one$iter, two$iter), c(k, k + 1))
      expect_true(spec_feas(d$y, d$C, two$alpha, tol = 1e-9))
      expect_lt(two$obj, one$obj)                                       # smo_lt
      moved <- which(one$alpha != two$alpha)
      expect_length(moved, 2L)
      v <- spec_viol(d$Q, d$p, d$y, one$alpha)
      i <- moved[which.max(v[moved])]; j <- setdiff(moved, i)
      expect_true(spec_up(d$y, d$C, one$alpha)[i] && spec_low(d$y, d$C, one$alpha)[j])
      expect_gt(v[i], v[j])
      expect_equal(two$alpha, spec_smo(d$Q, d$p, d$y, d$C, one$alpha, i, j), tolerance = 1e-9)
      expect_equal(one$grad, spec_grad(d$Q, d$p, one$alpha), tolerance = 1e-9)
    }
  }
})

# ================== 3. the proved consequences, at the fit ====================

test_that("at the stop: optimality up to tol, and the bound on the objective (stop_near)", {
  for (seed in 1:5) for (tol in c(1e-2, 1e-5)) for (shrinking in c(FALSE, TRUE)) {
    d <- rand_problem(20 + seed, n = 60, p = 4)
    eng <- qp(d$Q, d$p, d$y, d$C, tol = tol, shrinking = shrinking)
    expect_true(eng$converged)
    expect_true(spec_feas(d$y, d$C, eng$alpha, tol = 1e-10))
    v <- spec_viol(d$Q, d$p, d$y, eng$alpha)
    gap <- max(v[spec_up(d$y, d$C, eng$alpha)]) - min(v[spec_low(d$y, d$C, eng$alpha)])
    expect_lte(gap, tol + 1e-10)
    expect_true(spec_kktEps(d$Q, d$p, d$y, d$C, eng$alpha, eng$rho, tol + 1e-10))
    best <- qp(d$Q, d$p, d$y, d$C, tol = 1e-12)
    expect_lte(eng$obj, best$obj + tol * sum(d$C) + 1e-10)
    expect_gte(eng$obj, best$obj - 1e-10)
  }
})

test_that("weak and strong duality for classification (weak_duality, strong_duality)", {
  for (seed in 1:4) {
    d <- rand_problem(40 + seed, n = 40, p = 3)
    eng <- qp(d$Q, d$p, d$y, d$C, tol = 1e-12)
    coef <- eng$alpha * d$y
    expect_equal(spec_primal(d$K, d$y, d$C, coef, eng$rho), -eng$obj, tolerance = 1e-8)
    set.seed(seed)
    for (r in 1:20) {
      beta <- coef + rnorm(40, sd = 0.3); b <- eng$rho + rnorm(1, sd = 0.3)
      expect_gte(spec_primal(d$K, d$y, d$C, beta, b), -eng$obj - 1e-9)
    }
  }
})

test_that("weak and strong duality for regression (weak_duality_svr, strong_duality_svr)", {
  set.seed(7)
  n <- 40
  X <- matrix(rnorm(n * 3), n); z <- sin(X[, 1]) + rnorm(n, sd = 0.2)
  fit <- svm(X, z, gamma = 0.4, cost = 2, epsilon = 0.15, scale = FALSE, tol = 1e-12,
             nthreads = 1)
  K <- kmat(kern("rbf", 0.4), X)
  beta <- numeric(n); beta[fit$index] <- fit$coefs[, 1]
  C <- rep(2, n)
  expect_equal(sum(beta), 0, tolerance = 1e-10)                  # sum_beta
  expect_equal(spec_primalR(K, z, 0.15, C, beta, fit$intercept), -fit$objective,
               tolerance = 1e-8)
  r <- z - mulVec(K, beta) - fit$intercept
  expect_true(all(beta[abs(r) < 0.15 - 1e-8] == 0))              # tube_inside
  for (k in 1:20) {
    b2 <- beta + rnorm(n, sd = 0.2)
    expect_gte(spec_primalR(K, z, 0.15, C, b2, fit$intercept + rnorm(1, sd = 0.2)),
               -fit$objective - 1e-9)
  }
})

test_that("exchanging the classes changes the sign of the decision values (svc_flip)", {
  set.seed(3)
  X <- matrix(rnorm(120), 40); y <- sign(X[, 1] + rnorm(40, sd = 0.5))
  f1 <- svm(X, two(y), tol = 1e-10, nthreads = 1)
  f2 <- svm(X, two(-y), tol = 1e-10, nthreads = 1)
  expect_equal(f1$index, f2$index)
  expect_equal(f1$coefs, -f2$coefs, tolerance = 1e-7, ignore_attr = TRUE)
  expect_equal(f1$intercept, -f2$intercept, tolerance = 1e-7)
})

test_that("only support vectors enter a decision value (decNew_support)", {
  set.seed(5)
  X <- matrix(rnorm(200), 50); y <- sign(X[, 1] * X[, 2] + rnorm(50, sd = 0.3))
  fit <- svm(X, two(y), gamma = 0.5, scale = FALSE, tol = 1e-8, nthreads = 1)
  ker <- kern("rbf", 0.5)
  xn <- matrix(rnorm(12), 3)
  ref <- vapply(1:3, function(r)
    sum(vapply(seq_along(fit$index), function(s)
      fit$coefs[s, 1] * ker(xn[r, ], X[fit$index[s], ]), 0)) + fit$intercept, 0)
  expect_equal(as.numeric(predict(fit, xn, type = "decision")), ref, tolerance = 1e-12)
})
