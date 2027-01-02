# mlp() against its formal specification in dev/lean/core/RR/Mlp.
#
# What Lean proves is listed in dev/lean/core/README-mlp.md. The tests here
# tie the code to it in three ways:
#  1. the worked examples of RR/Mlp/Golden.lean (outputs, objective, every
#     entry of the gradient, an L-BFGS direction, a line search, Adam's
#     averages), proved exactly on the rationals, must be reproduced;
#  2. line-by-line R copies of the Lean definitions, put together into the
#     two training loops the C++ runs, must agree with the engine on random
#     data (every family and activation, weights, both solvers);
#  3. the proved consequences (the backward pass is the derivative, descent
#     directions, decreasing objective, the symmetries, standardisation) are
#     evaluated numerically.

golden <- function() eval(parse(testthat::test_path("data", "lean-mlp-golden.R")))

flat <- function(net, sizes) roadrunner:::.mlp_flatten(net, sizes)
unflat <- function(theta, sizes) roadrunner:::.mlp_unflatten(theta, sizes)
ACT <- c(relu = 0L, tanh = 1L, logistic = 2L, identity = 3L)
FAM <- c(gaussian = 0L, binomial = 1L, multinomial = 2L)

# ---- the definitions of RR/Mlp/*.lean ----------------------------------------
# A network is list(weights = list(W1, ...), biases = list(b1, ...)); W has a
# row per unit and a column per input, as `Layer.W j k`.
spec_lin <- function(W, b, a)                       # RR.Mlp.Layer.lin
  vapply(seq_along(b), function(j) b[j] + sum(W[j, ] * a), 1)
spec_relu <- function(x) max(x, 0)                  # RR.Mlp.relu
spec_relu_d <- function(x) if (0 < x) 1 else 0      # RR.Mlp.relu'
spec_sigmoid <- function(t) exp(t) / (1 + exp(t))   # RR.Enet.sigmoid
spec_softplus <- function(t) log(1 + exp(t))        # RR.Enet.softplus
# activation and its derivative as a function of the pre-activation
spec_act <- list(
  relu = list(f = spec_relu, d = spec_relu_d),
  tanh = list(f = tanh, d = function(x) 1 - tanh(x)^2),               # hasDerivAt_tanh
  logistic = list(f = spec_sigmoid,
                  d = function(x) spec_sigmoid(x) * (1 - spec_sigmoid(x))),  # hasDerivAt_sigmoid
  identity = list(f = function(x) x, d = function(x) 1))
spec_eval <- function(act, net, a) {                # RR.Mlp.eval
  L <- length(net$weights)
  for (l in seq_len(L)) {
    z <- spec_lin(net$weights[[l]], net$biases[[l]], a)
    if (l == L) return(z)
    a <- vapply(z, act$f, 1)
  }
}
spec_outer <- function(d, a) list(W = outer(d, a), b = d)             # Layer.outer
spec_pull <- function(W, d)                         # Layer.pull
  vapply(seq_len(ncol(W)), function(k) sum(d * W[, k]), 1)
spec_back <- function(act, net, a, delta) {         # RR.Mlp.back
  W <- net$weights[[1L]]
  b <- net$biases[[1L]]
  if (length(net$weights) == 1L) {
    o <- spec_outer(delta, a)
    return(list(net = list(weights = list(o$W), biases = list(o$b)), input = spec_pull(W, delta)))
  }
  z <- spec_lin(W, b, a)
  rest <- list(weights = net$weights[-1L], biases = net$biases[-1L])
  r <- spec_back(act, rest, vapply(z, act$f, 1), delta)
  d <- r$input * vapply(z, act$d, 1)
  o <- spec_outer(d, a)
  list(net = list(weights = c(list(o$W), r$net$weights), biases = c(list(o$b), r$net$biases)),
       input = spec_pull(W, d))
}
spec_dot <- function(G, D)                          # RR.Mlp.dot
  sum(mapply(function(a, b) sum(a * b), G$weights, D$weights)) +
    sum(mapply(function(a, b) sum(a * b), G$biases, D$biases))
spec_sqW <- function(net) sum(vapply(net$weights, function(W) sum(W * W), 1))   # sqW
spec_line <- function(N, D, t)                      # RR.Mlp.line
  list(weights = Map(function(a, b) a + t * b, N$weights, D$weights),
       biases = Map(function(a, b) a + t * b, N$biases, D$biases))
spec_lse <- function(o) log(sum(exp(o)))            # RR.Mlp.lse
spec_softmax <- function(o) exp(o) / sum(exp(o))    # RR.Mlp.softmax
spec_loss <- list(                                  # sqLoss, binLoss, mnLoss and their deltas
  gaussian = list(l = function(o, y) sum((o - y)^2 / 2), d = function(o, y) o - y),
  binomial = list(l = function(o, y) spec_softplus(o[1]) - y[1] * o[1],
                  d = function(o, y) spec_sigmoid(o[1]) - y[1]),
  multinomial = list(l = function(o, y) spec_lse(o) - sum(y * o),
                     d = function(o, y) spec_softmax(o) - y))
spec_obj <- function(act, loss, alpha, w, x, y, net) {                # RR.Mlp.obj
  s <- 0
  for (i in seq_len(nrow(x))) s <- s + w[i] * loss$l(spec_eval(act, net, x[i, ]), y[i, ])
  (s + alpha / 2 * spec_sqW(net)) / sum(w)
}
spec_grad <- function(act, loss, alpha, w, x, y, net) {               # RR.Mlp.grad
  acc <- lapply(net, function(part) lapply(part, function(v) v * 0))
  for (i in seq_len(nrow(x))) {
    g <- spec_back(act, net, x[i, ], loss$d(spec_eval(act, net, x[i, ]), y[i, ]))$net
    acc <- spec_line(acc, g, w[i])
  }
  wpart <- list(weights = net$weights, biases = lapply(net$biases, function(b) b * 0))
  acc <- spec_line(acc, wpart, alpha)
  lapply(acc, function(part) lapply(part, function(v) v / sum(w)))
}
spec_vdot <- function(u, v) sum(u * v)              # RR.Mlp.vdot
spec_two_loop <- function(gamma, ps, q) {           # RR.Mlp.twoLoop (pairs newest first)
  if (!length(ps)) return(gamma * q)
  s <- ps[[1L]]$s
  y <- ps[[1L]]$y
  rho <- 1 / spec_vdot(y, s)
  a <- rho * spec_vdot(s, q)
  r <- spec_two_loop(gamma, ps[-1L], q - a * y)
  r + (a - rho * spec_vdot(y, r)) * s
}
spec_hop <- function(gamma, ps, v) {                # RR.Mlp.Hop
  if (!length(ps)) return(gamma * v)
  s <- ps[[1L]]$s
  y <- ps[[1L]]$y
  rho <- 1 / spec_vdot(y, s)
  u <- spec_hop(gamma, ps[-1L], v - (rho * spec_vdot(s, v)) * y)
  (u - (rho * spec_vdot(y, u)) * s) + (rho * spec_vdot(s, v)) * s
}
spec_direction <- function(gamma, ps, g) -spec_two_loop(gamma, ps, g)  # RR.Mlp.direction
spec_push <- function(mem, eps, s, y, ps) {         # RR.Mlp.push
  if (eps * spec_vdot(y, y) < spec_vdot(y, s)) utils::head(c(list(list(s = s, y = y)), ps), mem)
  else ps
}
spec_armijo <- function(f, x, d, g, c, t)           # RR.Mlp.Armijo
  f(x + t * d) <= f(x) + c * t * spec_vdot(g, d)
spec_backtrack <- function(ok, k, t) {              # RR.Mlp.backtrack
  if (k == 0L) return(if (ok(t)) t else NULL)
  if (ok(t)) t else spec_backtrack(ok, k - 1L, t / 2)
}
spec_adam_m <- function(b1, gs) Reduce(function(m, g) b1 * m + (1 - b1) * g, gs, 0)     # adamM
spec_adam_v <- function(b2, gs) Reduce(function(v, g) b2 * v + (1 - b2) * g^2, gs, 0)   # adamV
spec_adam_step <- function(lr, b1, b2, eps, gs) {   # RR.Mlp.adamStep
  t <- length(gs)
  -(lr * sqrt(1 - b2^t) / (1 - b1^t) * spec_adam_m(b1, gs) / (sqrt(spec_adam_v(b2, gs)) + eps))
}

# ---- the two training loops of src/mlp.cpp, from the definitions above -------
spec_lbfgs <- function(fg, theta, max_iter, tol, memory = 10L, max_ls = 30L) {
  cur <- fg(theta)
  f <- cur$objective
  g <- cur$gradient
  ps <- list()
  curve <- f
  iter <- 0L
  status <- 0L
  dirs <- numeric(0)
  while (iter < max_iter) {
    if (max(abs(g)) <= 0) { status <- 1L; break }
    gamma <- if (length(ps)) spec_vdot(ps[[1L]]$y, ps[[1L]]$s) / spec_vdot(ps[[1L]]$y, ps[[1L]]$y)
             else 1
    d <- spec_direction(gamma, ps, g)
    gd <- spec_vdot(g, d)
    dirs <- c(dirs, gd)
    t0 <- if (length(ps)) 1 else min(1, 1 / sqrt(spec_vdot(g, g)))
    step <- spec_backtrack(function(t) {
      fn <- fg(theta + t * d)$objective
      is.finite(fn) && fn <= f + 1e-4 * t * gd
    }, max_ls, t0)
    if (is.null(step)) { status <- 2L; break }
    new <- fg(theta + step * d)
    iter <- iter + 1L
    ps <- spec_push(memory, 1e-10, step * d, new$gradient - g, ps)
    rel <- (f - new$objective) / max(abs(f), abs(new$objective), 1)
    theta <- theta + step * d
    f <- new$objective
    g <- new$gradient
    curve <- c(curve, f)
    if (rel <= tol) { status <- 1L; break }
  }
  list(theta = theta, loss_curve = curve, iterations = iter, status = status, gd = dirs)
}
spec_adam <- function(fg_rows, theta, w, perms, batch_size, tol, n_iter_no_change,
                      lr = 1e-3, b1 = 0.9, b2 = 0.999, eps = 1e-8) {
  n <- nrow(perms)
  hist <- vector("list", length(theta))
  curve <- numeric(0)
  best <- Inf
  no_improve <- 0L
  status <- 0L
  G <- NULL
  for (e in seq_len(ncol(perms))) {
    acc <- 0
    for (start in seq(1L, n, by = batch_size)) {
      rows <- perms[start:min(n, start + batch_size - 1L), e]
      cur <- fg_rows(theta, rows)
      acc <- acc + cur$objective * sum(w[rows])
      G <- cbind(G, cur$gradient)
      theta <- theta + vapply(seq_along(theta),
                              function(j) spec_adam_step(lr, b1, b2, eps, G[j, ]), 1)
    }
    loss <- acc / sum(w)
    curve <- c(curve, loss)
    no_improve <- if (loss > best - tol) no_improve + 1L else 0L
    if (loss < best) best <- loss
    if (no_improve > n_iter_no_change) { status <- 1L; break }
  }
  list(theta = theta, loss_curve = curve, iterations = length(curve), status = status)
}
ctrl <- function(max_iter = 200, tol = 1e-7, memory = 10, batch = 200, lr = 1e-3, b1 = 0.9,
                 b2 = 0.999, eps = 1e-8, nic = 10, shuffle = 1, seed = 1)
  c(max_iter, tol, memory, 0, 30, batch, lr, b1, b2, eps, nic, shuffle, seed)

make_data <- function(n, p, family, k = 3L, seed = 1L) {
  set.seed(seed)
  x <- matrix(round(rnorm(n * p), 2), n, p)
  x[2L, ] <- x[1L, ]                               # a repeated row
  w <- round(runif(n, 0.5, 2), 2)
  w[3L] <- 0                                       # a row without weight
  y <- switch(family,
    gaussian = matrix(round(x[, 1L] - sin(x[, 2L]) + rnorm(n, sd = 0.3), 2), n, 1L),
    binomial = matrix(as.numeric(x[, 1L] + rnorm(n) > 0), n, 1L),
    multinomial = diag(k)[sample.int(k, n, replace = TRUE), , drop = FALSE])
  list(x = x, y = y, w = w)
}
random_net <- function(sizes, seed = 1L) {
  set.seed(seed)
  unflat(round(runif(sum(sizes[-length(sizes)] * sizes[-1L]) + sum(sizes[-1L]), -1, 1), 3), sizes)
}

# ---- 1. the worked examples ---------------------------------------------------
test_that("the worked examples are reproduced by the R copies and by the engine", {
  g <- golden()
  for (nm in c("exA", "exB")) {
    e <- g[[nm]]
    th <- flat(e$net, e$sizes)
    # the R copies of the Lean definitions
    out <- t(vapply(seq_len(nrow(e$x)), function(i) spec_eval(spec_act$relu, e$net, e$x[i, ]),
                    numeric(ncol(e$y))))
    if (ncol(e$y) == 1L) out <- t(out)
    expect_equal(out, e$out, tolerance = 1e-14, info = nm)
    expect_equal(spec_obj(spec_act$relu, spec_loss$gaussian, e$alpha, e$w, e$x, e$y, e$net),
                 e$obj, tolerance = 1e-14, info = nm)
    sg <- spec_grad(spec_act$relu, spec_loss$gaussian, e$alpha, e$w, e$x, e$y, e$net)
    expect_equal(flat(sg, e$sizes), flat(e$grad, e$sizes), tolerance = 1e-14, info = nm)
    b <- spec_back(spec_act$relu, e$net, e$x[1L, ], e$delta)
    expect_equal(flat(b$net, e$sizes), flat(e$back, e$sizes), tolerance = 1e-14, info = nm)
    expect_equal(b$input, e$back_input, tolerance = 1e-14, info = nm)
    # the engine
    expect_equal(roadrunner:::mlp_predict_cpp(e$x, e$sizes, 0L, th, 1L), e$out,
                 tolerance = 1e-14, info = nm)
    eg <- roadrunner:::mlp_grad_cpp(e$x, e$y, e$w, e$sizes, 0L, 0L, e$alpha, th, integer(0), 1L)
    expect_equal(eg$objective, e$obj, tolerance = 1e-14, info = nm)
    expect_equal(eg$gradient, flat(e$grad, e$sizes), tolerance = 1e-13, info = nm)
    # the backward pass of one row: weight 1 on the first row, no penalty, and a
    # response chosen so that output minus response is `delta`
    w1 <- c(1, rep(0, nrow(e$x) - 1L))
    y1 <- e$y
    y1[1L, ] <- e$out[1L, ] - e$delta
    eb <- roadrunner:::mlp_grad_cpp(e$x, y1, w1, e$sizes, 0L, 0L, 0, th, integer(0), 1L)
    expect_equal(eb$gradient, flat(e$back, e$sizes), tolerance = 1e-13, info = nm)
  }
  L <- g$exL
  ps <- lapply(seq_len(nrow(L$S)), function(i) list(s = L$S[i, ], y = L$Y[i, ]))
  expect_equal(spec_two_loop(L$gamma, ps, L$q), L$r, tolerance = 1e-14)
  expect_equal(spec_hop(L$gamma, ps, L$q), L$r, tolerance = 1e-14)       # twoLoop_eq
  Tt <- g$exT
  ok <- function(t) spec_armijo(function(v) v^2, Tt$x, Tt$d, Tt$g, Tt$c, t)
  expect_equal(spec_backtrack(ok, 30L, Tt$t0), Tt$step)
  M <- g$exM
  expect_equal(spec_adam_m(M$beta1, M$g), M$m, tolerance = 1e-14)
  expect_equal(spec_adam_v(M$beta2, M$g), M$v, tolerance = 1e-14)
})

# ---- 2. the engine against the definitions ------------------------------------
test_that("objective, gradient and outputs agree with the definitions", {
  for (family in names(FAM)) for (act in names(ACT)) {
    d <- make_data(40L, 3L, family)
    sizes <- c(3L, 4L, 3L, ncol(d$y))
    net <- random_net(sizes, seed = 7L)
    th <- flat(net, sizes)
    info <- paste(family, act)
    e <- roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, ACT[[act]], FAM[[family]], 0.3, th,
                                   integer(0), 1L)
    expect_equal(e$objective,
                 spec_obj(spec_act[[act]], spec_loss[[family]], 0.3, d$w, d$x, d$y, net),
                 tolerance = 1e-13, info = info)
    sg <- spec_grad(spec_act[[act]], spec_loss[[family]], 0.3, d$w, d$x, d$y, net)
    expect_equal(e$gradient, flat(sg, sizes), tolerance = 1e-12, info = info)
    out <- t(vapply(seq_len(nrow(d$x)), function(i) spec_eval(spec_act[[act]], net, d$x[i, ]),
                    numeric(ncol(d$y))))
    if (ncol(d$y) == 1L) out <- t(out)
    expect_equal(roadrunner:::mlp_predict_cpp(d$x, sizes, ACT[[act]], th, 1L), out,
                 tolerance = 1e-13, info = info)
    # a mini-batch is the same objective over its rows
    rows <- c(5L, 9L, 2L, 30L, 31L)
    eb <- roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, ACT[[act]], FAM[[family]], 0.3, th,
                                    rows - 1L, 1L)
    expect_equal(eb$objective,
                 spec_obj(spec_act[[act]], spec_loss[[family]], 0.3, d$w[rows],
                          d$x[rows, , drop = FALSE], d$y[rows, , drop = FALSE], net),
                 tolerance = 1e-13, info = info)
  }
})

test_that("no hidden layer and many rows: the definitions still hold, on any number of threads", {
  d <- make_data(3000L, 4L, "multinomial")
  for (sizes in list(c(4L, 3L), c(4L, 8L, 3L))) {
    net <- random_net(sizes, seed = 3L)
    th <- flat(net, sizes)
    e1 <- roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 0L, 2L, 0.1, th, integer(0), 1L)
    e3 <- roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 0L, 2L, 0.1, th, integer(0), 3L)
    expect_identical(e1, e3)
    rows <- 1:60
    sub <- roadrunner:::mlp_grad_cpp(d$x[rows, ], d$y[rows, ], d$w[rows], sizes, 0L, 2L, 0.1, th,
                                     integer(0), 1L)
    sg <- spec_grad(spec_act$relu, spec_loss$multinomial, 0.1, d$w[rows], d$x[rows, ],
                    d$y[rows, ], net)
    expect_equal(sub$gradient, flat(sg, sizes), tolerance = 1e-12)
    expect_identical(roadrunner:::mlp_predict_cpp(d$x, sizes, 0L, th, 1L),
                     roadrunner:::mlp_predict_cpp(d$x, sizes, 0L, th, 3L))
  }
})

test_that("the L-BFGS loop of the engine is the loop of the definitions", {
  for (family in names(FAM)) {
    d <- make_data(60L, 3L, family, seed = 4L)
    sizes <- c(3L, 5L, ncol(d$y))
    th0 <- flat(random_net(sizes, seed = 11L), sizes) / 2
    fg <- function(th) roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 1L, FAM[[family]], 0.05,
                                                 th, integer(0), 1L)
    for (mem in c(10L, 2L)) {
      ref <- spec_lbfgs(fg, th0, max_iter = 12L, tol = 1e-9, memory = mem)
      eng <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 1L, FAM[[family]], 0.05, th0, 0L,
                                      ctrl(max_iter = 12, tol = 1e-9, memory = mem), 1L)
      info <- paste(family, mem)
      expect_identical(eng$iterations, ref$iterations, info = info)
      expect_identical(eng$status, ref$status, info = info)
      expect_equal(eng$loss_curve, ref$loss_curve, tolerance = 1e-9, info = info)
      expect_equal(eng$theta, ref$theta, tolerance = 1e-7, info = info)
      # descent: every direction points downhill; armijo_decrease: every step lowers the objective
      expect_true(all(ref$gd < 0), info = info)
      expect_true(all(diff(eng$loss_curve) < 0), info = info)
    }
  }
  # the stopping rule is met on an easy problem
  d <- make_data(60L, 3L, "gaussian", seed = 4L)
  sizes <- c(3L, 1L)
  fg <- function(th) roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 0L, 0L, 0.05, th,
                                               integer(0), 1L)
  ref <- spec_lbfgs(fg, rep(0.1, 4L), max_iter = 100L, tol = 1e-10)
  eng <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 0L, 0L, 0.05, rep(0.1, 4L), 0L,
                                  ctrl(max_iter = 100, tol = 1e-10), 1L)
  expect_identical(eng$status, 1L)
  expect_identical(eng$iterations, ref$iterations)
  expect_equal(eng$theta, ref$theta, tolerance = 1e-8)
  expect_lt(max(abs(fg(eng$theta)$gradient)), 1e-5)
})

test_that("the Adam loop of the engine is the loop of the definitions", {
  for (family in names(FAM)) {
    d <- make_data(50L, 3L, family, seed = 5L)
    sizes <- c(3L, 4L, ncol(d$y))
    th0 <- flat(random_net(sizes, seed = 12L), sizes) / 2
    fg_rows <- function(th, rows)
      roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 0L, FAM[[family]], 0.05, th, rows - 1L, 1L)
    perms <- roadrunner:::mlp_perm_cpp(99L, 50L, 6L) + 1L
    expect_true(all(apply(perms, 2L, function(v) identical(sort(v), 1:50))))
    expect_false(identical(perms[, 1L], perms[, 2L]))
    ref <- spec_adam(fg_rows, th0, d$w, perms, batch_size = 16L, tol = 1e-4,
                     n_iter_no_change = 10L, lr = 0.01)
    eng <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 0L, FAM[[family]], 0.05, th0, 1L,
                                    ctrl(max_iter = 6, tol = 1e-4, batch = 16, lr = 0.01,
                                         seed = 99), 1L)
    expect_identical(eng$iterations, ref$iterations, info = family)
    expect_equal(eng$loss_curve, ref$loss_curve, tolerance = 1e-10, info = family)
    expect_equal(eng$theta, ref$theta, tolerance = 1e-9, info = family)
  }
  # without shuffling the rows are taken in order; the stopping rule
  d <- make_data(50L, 3L, "gaussian", seed = 5L)
  sizes <- c(3L, 4L, 1L)
  th0 <- flat(random_net(sizes, seed = 12L), sizes) / 2
  fg_rows <- function(th, rows)
    roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 0L, 0L, 0.05, th, rows - 1L, 1L)
  perms <- matrix(1:50, 50L, 12L)
  ref <- spec_adam(fg_rows, th0, d$w, perms, batch_size = 50L, tol = 0.5, n_iter_no_change = 2L)
  eng <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 0L, 0L, 0.05, th0, 1L,
                                  ctrl(max_iter = 12, tol = 0.5, batch = 50, nic = 2, shuffle = 0),
                                  1L)
  expect_identical(ref$status, 1L)
  expect_identical(eng$status, 1L)
  expect_identical(eng$iterations, ref$iterations)
  expect_equal(eng$theta, ref$theta, tolerance = 1e-10)
  # adam_first, adamStep_first: the first step is lr g / (|g| + eps / sqrt(1 - beta2)), of
  # length lr but for eps, and zero where the gradient is zero
  one <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 0L, 0L, 0.05, th0, 1L,
                                  ctrl(max_iter = 1, batch = 50, lr = 0.01, shuffle = 0), 1L)
  g0 <- fg_rows(th0, 1:50)$gradient
  expect_lt(max(abs(one$theta - th0 + 0.01 * g0 / (abs(g0) + 1e-8 / sqrt(1 - 0.999)))), 1e-15)
  expect_true(all(abs(one$theta - th0) <= 0.01))
})

# ---- 3. what is proved, evaluated numerically ---------------------------------
test_that("the backward pass is the transpose of the forward-mode derivative, and the derivative", {
  for (family in names(FAM)) for (act in c("tanh", "logistic", "relu")) {
    d <- make_data(25L, 3L, family, seed = 6L)
    sizes <- c(3L, 4L, 3L, ncol(d$y))
    net <- random_net(sizes, seed = 21L)
    D <- random_net(sizes, seed = 22L)
    f <- function(t) spec_obj(spec_act[[act]], spec_loss[[family]], 0.2, d$w, d$x, d$y,
                              spec_line(net, D, t))
    g <- spec_grad(spec_act[[act]], spec_loss[[family]], 0.2, d$w, d$x, d$y, net)
    h <- 1e-5
    # hasDerivAt_obj: d/dt obj(N + t D) = <grad N, D>
    expect_equal((f(h) - f(-h)) / (2 * h), spec_dot(g, D), tolerance = 1e-6,
                 info = paste(family, act))
  }
  # adjoint, with a moving input: <back, D> + <back_input, da> = <delta, tan>
  sizes <- c(3L, 4L, 2L)
  net <- random_net(sizes, seed = 31L)
  D <- random_net(sizes, seed = 32L)
  a <- c(0.3, -1.2, 0.7)
  da <- c(1, 0.5, -2)
  delta <- c(0.4, -1.1)
  b <- spec_back(spec_act$tanh, net, a, delta)
  h <- 1e-6
  tan <- (spec_eval(spec_act$tanh, spec_line(net, D, h), a + h * da) -
            spec_eval(spec_act$tanh, spec_line(net, D, -h), a - h * da)) / (2 * h)
  expect_equal(spec_dot(b$net, D) + sum(b$input * da), sum(delta * tan), tolerance = 1e-7)
})

test_that("the gradient's output biases are the weighted mean of fitted minus observed", {
  # outBias_grad, and sum_delta_eq_zero at a fit
  for (family in names(FAM)) {
    d <- make_data(80L, 3L, family, seed = 8L)
    sizes <- c(3L, 6L, ncol(d$y))
    th0 <- flat(random_net(sizes, seed = 9L), sizes) / 2
    k <- ncol(d$y)
    fit <- roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, 1L, FAM[[family]], 0.01, th0, 0L,
                                    ctrl(max_iter = 2000, tol = 0), 1L)
    for (th in list(th0, fit$theta)) {
      o <- roadrunner:::mlp_predict_cpp(d$x, sizes, 1L, th, 1L)
      delta <- t(vapply(seq_len(nrow(o)), function(i) spec_loss[[family]]$d(o[i, ], d$y[i, ]),
                        numeric(k)))
      if (k == 1L) delta <- t(delta)
      g <- roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, 1L, FAM[[family]], 0.01, th,
                                     integer(0), 1L)$gradient
      expect_lt(max(abs(utils::tail(g, k) - as.numeric(crossprod(d$w, delta)) / sum(d$w))),
                1e-13, label = family)
    }
    expect_lt(max(abs(crossprod(d$w, delta))) / sum(d$w), 1e-4)
  }
})

test_that("the BFGS matrix: secant equation, symmetry, positive definiteness", {
  set.seed(3)
  k <- 6L
  ps <- lapply(1:4, function(i) {
    s <- rnorm(k)
    y <- s + 0.3 * rnorm(k)
    if (sum(s * y) <= 0) y <- -y
    list(s = s, y = y)
  })
  u <- rnorm(k)
  v <- rnorm(k)
  expect_equal(spec_two_loop(0.7, ps, v), spec_hop(0.7, ps, v), tolerance = 1e-12)   # twoLoop_eq
  expect_equal(spec_hop(0.7, ps, ps[[1L]]$y), ps[[1L]]$s, tolerance = 1e-12)         # Hop_secant
  expect_equal(sum(u * spec_hop(0.7, ps, v)), sum(v * spec_hop(0.7, ps, u)),
               tolerance = 1e-12)                                                    # Hop_symm
  for (i in 1:20) {
    z <- rnorm(k)
    expect_gt(sum(z * spec_hop(0.7, ps, z)), 0)                                      # Hop_pos
    expect_lt(sum(z * spec_direction(0.7, ps, z)), 0)                                # descent
  }
  # push: a pair without curvature is dropped, memory is cut to the newest
  expect_length(spec_push(3L, 1e-10, ps[[1L]]$s, -ps[[1L]]$y, ps), 4L)
  expect_length(spec_push(3L, 1e-10, ps[[1L]]$s, ps[[1L]]$y, ps), 3L)
})

test_that("softmax and the losses", {
  o <- c(0.3, -2, 1.7, 0.3)
  p <- spec_softmax(o)
  expect_true(all(p > 0))
  expect_equal(sum(p), 1)
  expect_equal(spec_softmax(o + 123.4), p, tolerance = 1e-12)       # softmax_shift
  expect_identical(order(p), order(o))                              # softmax_le_iff
  expect_equal(spec_softmax(c(0, 0.8))[2L], spec_sigmoid(0.8))      # softmax_two
  expect_equal(spec_lse(c(0, 0.8)), spec_softplus(0.8))             # lse_two
  y <- c(0, 0, 1, 0)
  expect_equal(spec_loss$multinomial$l(o, y), -log(p[3L]))          # mnLoss_eq
  expect_gte(spec_loss$multinomial$l(o, y), 0)
  expect_equal(spec_loss$binomial$l(0.8, 1),
               spec_loss$multinomial$l(c(0, 0.8), c(0, 1)))         # binLoss_eq_mnLoss
  # Adam: closed forms of the averages, zero gradients, scale invariance
  expect_equal(spec_adam_m(0.9, rep(2, 5L)), (1 - 0.9^5) * 2)       # adamM_const
  expect_equal(spec_adam_v(0.99, rep(2, 5L)), (1 - 0.99^5) * 4)
  expect_identical(spec_adam_step(0.1, 0.9, 0.999, 1e-8, rep(0, 4L)), 0)            # adamStep_zeros
  gs <- c(0.3, -1, 2, 0.5)
  expect_equal(spec_adam_step(0.1, 0.9, 0.999, 0, 7 * gs),
               spec_adam_step(0.1, 0.9, 0.999, 0, gs))              # adamStep_scale
  expect_lte(spec_adam_step(0.1, 0.9, 0.999, 1e-8, abs(gs)), 0)     # adamStep_nonpos
})

test_that("symmetries of the network", {
  sizes <- c(3L, 5L, 4L, 2L)
  net <- random_net(sizes, seed = 41L)
  x <- matrix(rnorm(30), 10L, 3L)
  pred <- function(net, act, x) roadrunner:::mlp_predict_cpp(x, sizes, ACT[[act]],
                                                             flat(net, sizes), 1L)
  # eval_permHidden: reorder the units of the first hidden layer
  e <- c(3L, 1L, 5L, 2L, 4L)
  perm <- net
  perm$weights[[1L]] <- net$weights[[1L]][e, ]
  perm$biases[[1L]] <- net$biases[[1L]][e]
  perm$weights[[2L]] <- net$weights[[2L]][, e]
  for (act in names(ACT)) expect_equal(pred(perm, act, x), pred(net, act, x), tolerance = 1e-13)
  # eval_rescale_relu: scale what goes into a unit by c > 0 and what comes out by 1 / c
  cc <- c(0.5, 3, 1, 7, 0.2)
  sc <- net
  sc$weights[[1L]] <- net$weights[[1L]] * cc
  sc$biases[[1L]] <- net$biases[[1L]] * cc
  sc$weights[[2L]] <- sweep(net$weights[[2L]], 2L, cc, "/")
  expect_equal(pred(sc, "relu", x), pred(net, "relu", x), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(pred(sc, "tanh", x), pred(net, "tanh", x))))
  # eval_signflip_tanh
  sg <- c(1, -1, -1, 1, -1)
  fl <- net
  fl$weights[[1L]] <- net$weights[[1L]] * sg
  fl$biases[[1L]] <- net$biases[[1L]] * sg
  fl$weights[[2L]] <- sweep(net$weights[[2L]], 2L, sg, "*")
  expect_equal(pred(fl, "tanh", x), pred(net, "tanh", x), tolerance = 1e-13)
  # eval_identity: with the identity activation the network is one affine map
  W <- net$weights[[3L]] %*% net$weights[[2L]] %*% net$weights[[1L]]
  b <- net$biases[[3L]] + net$weights[[3L]] %*% (net$biases[[2L]] +
                                                   net$weights[[2L]] %*% net$biases[[1L]])
  expect_equal(pred(net, "identity", x), sweep(x %*% t(W), 2L, as.numeric(b), "+"),
               tolerance = 1e-12)
})

test_that("mlp(): standardising is a change of the first and last layer", {
  # eval_inAffine, eval_outAffine: coef() gives the network in the units of the data
  set.seed(5)
  x <- cbind(rnorm(150, 50, 10), runif(150, 0, 1000), rbinom(150, 1, 0.3))
  y <- 3 + 0.1 * x[, 1L] + sin(x[, 2L] / 100) + x[, 3L] + rnorm(150, sd = 0.2)
  xn <- cbind(rnorm(20, 50, 10), runif(20, 0, 1000), rbinom(20, 1, 0.3))
  for (act in c("relu", "tanh")) {
    fit <- mlp(x, y, hidden = c(6L, 4L), activation = act, max_iter = 40L, seed = 3, nthreads = 1L) |>
      suppressWarnings()
    raw <- coef(fit)
    out <- vapply(seq_len(nrow(xn)), function(i) spec_eval(spec_act[[act]], raw, xn[i, ]), 1)
    expect_equal(out, unname(predict(fit, xn)), tolerance = 1e-10)
    std <- coef(fit, standardized = TRUE)
    z <- sweep(sweep(xn, 2L, fit$x_center, "-"), 2L, fit$x_scale, "/")
    out2 <- vapply(seq_len(nrow(z)), function(i) spec_eval(spec_act[[act]], std, z[i, ]), 1)
    expect_equal(out2 * fit$y_scale + fit$y_center, unname(predict(fit, xn)), tolerance = 1e-12)
    # the objective mlp() reports is the specification's, in the standardised units
    w <- rep(1, 150)
    ys <- matrix((y - fit$y_center) / fit$y_scale, ncol = 1L)
    xs <- sweep(sweep(x, 2L, fit$x_center, "-"), 2L, fit$x_scale, "/")
    expect_equal(fit$loss, spec_obj(spec_act[[act]], spec_loss$gaussian, fit$alpha, w, xs, ys, std),
                 tolerance = 1e-12)
  }
})

test_that("mlp(): classes, probabilities and the largest output", {
  set.seed(6)
  x <- matrix(rnorm(400), 200L, 2L)
  y3 <- factor(c("a", "b", "c")[1L + (x[, 1L] + rnorm(200) > 0) + (x[, 2L] + rnorm(200) > 0.5)])
  fit <- suppressWarnings(mlp(x, y3, hidden = 8L, max_iter = 60L, seed = 1, nthreads = 1L))
  link <- predict(fit, x, type = "link")
  prob <- predict(fit, x)
  expect_equal(unname(prob), unname(t(apply(link, 1L, function(o) spec_softmax(o - max(o))))),
               tolerance = 1e-12)                                    # softmax_shift
  expect_equal(unname(rowSums(prob)), rep(1, 200L))
  # softmax_le_iff: the predicted class has the largest output
  expect_identical(as.character(predict(fit, x, type = "class")),
                   fit$classes[max.col(link, "first")])
  yb <- factor(ifelse(x[, 1L] + x[, 2L] + rnorm(200, sd = 0.3) > 0, "yes", "no"))
  fb <- suppressWarnings(mlp(x, yb, hidden = 8L, max_iter = 60L, seed = 1, nthreads = 1L))
  eta <- predict(fb, x, type = "link")
  expect_equal(predict(fb, x), spec_sigmoid(eta), tolerance = 1e-12)
  # half_lt_prob_iff (RR.Logreg): probability above one half exactly when the output is positive
  expect_identical(as.character(predict(fb, x, type = "class")), ifelse(eta > 0, "yes", "no"))
  expect_gt(mean(predict(fb, x, type = "class") == yb), 0.85)
})

test_that("the vector build and the default build of the engine return the same bits", {
  on.exit(roadrunner:::rr_simd_use_cpp(TRUE))
  for (family in names(FAM)) for (act in c("relu", "tanh")) {
    d <- make_data(303L, 7L, family, seed = 13L)
    for (sizes in list(c(7L, 13L, 9L, ncol(d$y)), c(7L, 6L, ncol(d$y)), c(7L, ncol(d$y)))) {
      th <- flat(random_net(sizes, seed = 14L), sizes)
      run <- function() list(
        roadrunner:::mlp_grad_cpp(d$x, d$y, d$w, sizes, ACT[[act]], FAM[[family]], 0.1, th,
                                  integer(0), 2L),
        roadrunner:::mlp_predict_cpp(d$x, sizes, ACT[[act]], th, 1L),
        roadrunner:::mlp_fit_cpp(d$x, d$y, d$w, sizes, ACT[[act]], FAM[[family]], 0.1, th, 0L,
                                 ctrl(max_iter = 5), 1L)$theta)
      roadrunner:::rr_simd_use_cpp(TRUE)
      a <- run()
      roadrunner:::rr_simd_use_cpp(FALSE)
      b <- run()
      expect_identical(a, b, info = paste(family, act, length(sizes)))
    }
  }
})

test_that("every kernel width: gradient and outputs agree with the definitions, in both builds", {
  on.exit(roadrunner:::rr_simd_use_cpp(TRUE))
  # widths on both sides of the vector lengths, of the 2-to-7 and 8-or-more
  # branches and of the 64 columns turned at a time; row counts that leave every
  # remainder of a block of sixteen
  nets <- list(c(1L, 1L), c(2L, 9L), c(5L, 1L, 2L), c(3L, 17L, 7L), c(9L, 8L, 11L), c(4L, 70L, 5L),
               c(13L, 10L, 23L, 1L), c(6L, 2L, 66L, 3L))
  rows <- c(1L, 3L, 4L, 15L, 16L, 17L, 21L, 30L)
  for (i in seq_along(nets)) for (act in names(ACT)) {
    sizes <- nets[[i]]
    k <- sizes[length(sizes)]
    n <- rows[i]
    set.seed(40L + i)
    x <- matrix(rnorm(n * sizes[1L]), n)
    x[sample(length(x), length(x) %/% 4L)] <- 0
    y <- matrix(rnorm(n * k), n)
    w <- c(1.5, 0, 0.7)[1L + (seq_len(n) - 1L) %% 3L]
    net <- random_net(sizes, seed = i)
    th <- flat(net, sizes)
    sg <- flat(spec_grad(spec_act[[act]], spec_loss$gaussian, 0.2, w, x, y, net), sizes)
    so <- matrix(vapply(seq_len(n), function(r) spec_eval(spec_act[[act]], net, x[r, ]), numeric(k)),
                 n, k, byrow = TRUE)
    for (vec in c(TRUE, FALSE)) {
      roadrunner:::rr_simd_use_cpp(vec)
      info <- paste(paste(sizes, collapse = "-"), act, vec)
      e <- roadrunner:::mlp_grad_cpp(x, y, w, sizes, ACT[[act]], 0L, 0.2, th, integer(0), 1L)
      expect_equal(e$gradient, sg, tolerance = 1e-12, info = info)
      expect_equal(roadrunner:::mlp_predict_cpp(x, sizes, ACT[[act]], th, 1L), so,
                   tolerance = 1e-13, info = info)
    }
  }
})

test_that("tanh and the logistic function of the engine are those of R, over their whole range", {
  on.exit(roadrunner:::rr_simd_use_cpp(TRUE))
  v <- c(0, 10^seq(-300, 2.9, length.out = 400), seq(0.01, 40, length.out = 801), 707.9, 708.1, 1e300, Inf)
  v <- c(v, -v)
  sizes <- c(1L, 1L, 1L)                            # out = act(x)
  th <- flat(list(weights = list(matrix(1), matrix(1)), biases = list(0, 0)), sizes)
  for (vec in c(TRUE, FALSE)) {
    roadrunner:::rr_simd_use_cpp(vec)
    f <- function(act) roadrunner:::mlp_predict_cpp(matrix(v), sizes, act, th, 1L)[, 1L]
    a <- f(1L)
    expect_lt(max(abs(a - tanh(v)) / pmax(abs(tanh(v)), 1e-300)), 1e-15)
    b <- f(2L)
    ref <- stats::plogis(v)
    ok <- v > -700                                  # below, the result is a tiny number or 0
    expect_lt(max(abs(b - ref)[ok] / ref[ok]), 1e-15)
    expect_true(all(b[!ok] >= 0 & b[!ok] < 1e-300))
  }
})
