# ares() against its formal specification in dev/lean/core/RR/Ares.
#
# What Lean proves is listed in dev/lean/core/README-ares.md. The tests here tie
# the code to it in three ways:
#  1. the worked examples of RR/Ares/Golden.lean, whose forward steps, backward
#     steps, GCV values, coefficients and predictions are proved exactly, must
#     be reproduced;
#  2. line-by-line R copies of the Lean definitions (candidate knots, the pair
#     score, the candidate order, the auto.linpreds rule, appending a column,
#     the stopping rules, the deletion shortcut, GCV and the size selection)
#     must give the same fit as the C++ engine on random data with tied
#     predictor values, weights, interactions and all the controls;
#  3. the proved consequences (the forward state is a least-squares fit, a
#     score is a drop in the residual sum of squares, the running-sum formulas
#     of the knot scan, the deletion shortcut, the invariances) are checked
#     numerically.
#
# The Lean definitions are exact: "this column is in the span" is `= 0` there.
# In floating point the copies use the code's own tolerances for those tests
# (`spec_tol`); nothing else differs.

golden <- function() eval(parse(testthat::test_path("data", "lean-ares-golden.R")))

# ---- RR/Ares/Hinge.lean ------------------------------------------------------
# A term is a row of `dirs` (0 unused, 1 and -1 the two hinges, 2 linear) with
# a row of `cuts`, as in the fit: Factor.none / pos / neg / lin.
spec_hinge_p <- function(x, t) pmax(0, x - t)                         # RR.Ares.hingeP
spec_hinge_m <- function(x, t) pmax(0, t - x)                         # RR.Ares.hingeM
spec_factor_eval <- function(d, t, x)                                 # RR.Ares.Factor.eval
  if (d == 0) rep(1, length(x)) else if (d == 1) spec_hinge_p(x, t) else
    if (d == -1) spec_hinge_m(x, t) else x - t
spec_col <- function(X, d, ct) {                                      # RR.Ares.col, Term.eval
  out <- rep(1, nrow(X))
  for (j in seq_len(ncol(X))) out <- out * spec_factor_eval(d[j], ct[j], X[, j])
  out
}
spec_degree <- function(d) sum(d != 0)                                # RR.Ares.Term.degree

# ---- RR/Ares/Project.lean ----------------------------------------------------
spec_tol <- 1e-10                                    # kSpanTol of src/ares.cpp
spec_ip <- function(w, u, v) sum(w * u * v)                           # RR.Ares.ip
spec_perp <- function(w, Q, c) {                                      # RR.Ares.perp
  out <- c
  for (q in Q) out <- out - spec_ip(w, q, c) / spec_ip(w, q, q) * q
  out
}
spec_perp_ip <- function(w, Q, a, b) {                                # RR.Ares.perpIp
  s <- spec_ip(w, a, b)
  for (q in Q) s <- s - spec_ip(w, q, a) * spec_ip(w, q, b) / spec_ip(w, q, q)
  s
}
spec_gain <- function(w, Q, r, c) {                                   # RR.Ares.gain
  u <- spec_perp(w, Q, c)
  d <- spec_ip(w, u, u)
  if (d <= spec_tol * spec_ip(w, c, c)) 0 else spec_ip(w, u, r)^2 / d
}
spec_gain1 <- function(w, Q, r, c) {                                  # RR.Ares.gain1
  d <- spec_perp_ip(w, Q, c, c)
  if (d <= spec_tol * spec_ip(w, c, c)) 0 else spec_ip(w, c, r)^2 / d
}
# RR.Ares.gs2; `zp`, `zm` are the values at or below which the code treats
# pp and mm (and what is left of mm) as zero.
spec_gs2 <- function(pr, mr, pp, mm, pm, zp = 0, zm = 0) {
  if (pp <= zp) return(if (mm <= zm) 0 else mr^2 / mm)
  e <- mm - pm / pp * pm
  pr^2 / pp + (if (e <= zm) 0 else (mr - pm / pp * pr)^2 / e)
}
spec_scan_gain <- function(w, Q, r, cp, cm, tiny = 0)                 # RR.Ares.scanGain
  spec_gs2(spec_ip(w, cp, r), spec_ip(w, cm, r), spec_perp_ip(w, Q, cp, cp),
           spec_perp_ip(w, Q, cm, cm), spec_perp_ip(w, Q, cp, cm),
           max(tiny, spec_tol * spec_ip(w, cp, cp)), max(tiny, spec_tol * spec_ip(w, cm, cm)))
spec_push <- function(w, Q, c) {                                      # RR.Ares.push
  u <- spec_perp(w, Q, c)
  if (spec_ip(w, u, u) <= spec_tol * spec_ip(w, c, c)) Q else c(Q, list(u))
}
spec_rss <- function(w, Q, y) { r <- spec_perp(w, Q, y); spec_ip(w, r, r) }   # RR.Ares.rss
spec_gs <- function(w, cols) Reduce(function(Q, c) spec_push(w, Q, c), cols, list())  # RR.Ares.gs

# ---- RR/Ares/Forward.lean ----------------------------------------------------
spec_first_best <- function(lt, l) {                                  # RR.Ares.firstBest
  if (!length(l)) return(NULL)
  b <- l[[1L]]
  for (c in l[-1L]) if (lt(c, b)) b <- c
  b
}
spec_better <- function(a, b)                                         # RR.Ares.better
  b$red < a$red || (a$red == b$red && (a$var < b$var ||
    (a$var == b$var && (a$cut < b$cut || (a$cut == b$cut && a$parent < b$parent)))))
# The rule with a tie band (RR.Ares.tieFloor, maxRed, prefer, bandBest): among
# the candidates whose score is within `tol` of the largest, the preferred one.
spec_tie_floor <- function(tol, M) M - tol * abs(M)
spec_max_red <- function(l) if (length(l)) max(vapply(l, function(c) c$red, 0)) else 0
spec_prefer <- function(a, b)
  a$var < b$var || (a$var == b$var && (a$cut < b$cut || (a$cut == b$cut && a$parent < b$parent)))
spec_band_best <- function(tol, l) {
  fl <- spec_tie_floor(tol, spec_max_red(l))
  spec_first_best(spec_prefer, Filter(function(c) fl <= c$red, l))
}
spec_knot_tol <- 1e-9                                # kKnotTieTol of src/ares.cpp
spec_tie_tol <- 1e-6                                 # kTieTol
spec_exact_tol <- 1e-14                              # kExactTol
spec_knot_pos <- function(xs, es, ms) {                               # RR.Ares.knotPos (from 0)
  n <- length(xs)
  if (n < 2 * es + 3) return(integer(0))
  out <- integer(0); last <- NA
  for (k in seq(es, n - es - 1L)) {
    if (is.na(last)) { out <- c(out, k); last <- k }
    else if (k - last < ms) next
    else if (xs[k + 1L] == xs[last + 1L]) next
    else if (xs[k + 1L] == xs[n]) break
    else { out <- c(out, k); last <- k }
  }
  out
}
spec_knots <- function(xs, es, ms) xs[spec_knot_pos(xs, es, ms) + 1L]  # RR.Ares.knots
spec_elig_vals <- function(X, par, v) sort(X[par != 0, v])            # RR.Ares.eligVals
spec_scan_pair <- function(w, X, S, m, v, es, ms) {                   # RR.Ares.scanPair
  par <- spec_col(X, S$dirs[m, ], S$cuts[m, ])
  xs <- spec_elig_vals(X, par, v)
  ks <- spec_knots(xs, es, ms)
  if (!length(ks)) return(list())
  # the code's absolute floor for "zero", from the spread about the median
  x0 <- xs[length(xs) %/% 2L + 1L]
  tiny <- max(1e-12, 1e-12 * sum(w * par^2 * (X[, v] - x0)^2))
  lapply(ks, function(t) list(
    red = spec_scan_gain(w, S$Q, S$r, par * spec_hinge_p(X[, v], t), par * spec_hinge_m(X[, v], t), tiny),
    var = v, cut = t, parent = m, boundary = t == ks[1L] || t == ks[length(ks)]))
}
spec_pair_groups <- function(P, w, X, S) {                            # RR.Ares.pairGroups
  out <- list()
  for (m in seq_len(nrow(S$dirs))) {
    dg <- spec_degree(S$dirs[m, ])
    if (dg < P$degree) for (v in which(S$dirs[m, ] == 0))
      out <- c(out, list(spec_scan_pair(w, X, S, m, v, if (dg >= 1) P$adjust * P$endspan else P$endspan, P$minspan)))
  }
  out
}
spec_cands <- function(P, w, X, S) do.call(c, c(list(list()), spec_pair_groups(P, w, X, S)))  # RR.Ares.cands
spec_pair_winners <- function(P, w, X, S)                             # RR.Ares.pairWinners
  Filter(Negate(is.null), lapply(spec_pair_groups(P, w, X, S), function(g) spec_band_best(P$knotTol, g)))
spec_choose <- function(P, w, X, S) spec_band_best(P$tieTol, spec_pair_winners(P, w, X, S))  # RR.Ares.choose
spec_append <- function(w, X, S, d, ct) {                             # RR.Ares.State.append
  c <- spec_col(X, d, ct)
  u <- spec_perp(w, S$Q, c)
  u <- spec_perp(w, S$Q, u)        # the code projects twice; exact arithmetic needs once
  uu <- spec_ip(w, u, u)
  if (uu <= spec_tol * spec_ip(w, c, c)) return(S)
  list(dirs = rbind(S$dirs, d), cuts = rbind(S$cuts, ct), Q = c(S$Q, list(u)),
       r = S$r - spec_ip(w, u, S$r) / uu * u)
}
spec_use_linear <- function(auto_lin, boundary, gl, red, rss, n, M)   # RR.Ares.useLinear
  auto_lin && boundary && gl > 0 &&
    (red - gl <= 1e-9 * rss || (red - gl) * (n - M - 2) <= 16 * max(rss - red, 0))
spec_emit <- function(w, X, S, m, v, cut, lin) {                      # RR.Ares.emit
  d <- S$dirs[m, ]; ct <- S$cuts[m, ]
  upd <- function(s, t) { d[v] <- s; ct[v] <- t; list(d, ct) }
  if (lin) { a <- upd(2, 0); return(spec_append(w, X, S, a[[1L]], a[[2L]])) }
  a <- upd(1, cut); b <- upd(-1, cut)
  spec_append(w, X, spec_append(w, X, S, a[[1L]], a[[2L]]), b[[1L]], b[[2L]])
}
spec_step_raw <- function(P, w, X, rss0, S) {                         # RR.Ares.stepRaw
  b <- spec_choose(P, w, X, S)
  if (is.null(b) || b$red <= 0) return(NULL)
  par <- spec_col(X, S$dirs[b$parent, ], S$cuts[b$parent, ])
  rss <- spec_ip(w, S$r, S$r)
  gl <- spec_gain1(w, S$Q, S$r, par * X[, b$var])
  S2 <- spec_emit(w, X, S, b$parent, b$var, b$cut,
                  spec_use_linear(P$autoLin, b$boundary, gl, b$red, rss, nrow(X), nrow(S$dirs)))
  if (nrow(S2$dirs) == nrow(S$dirs)) return(NULL)
  list(S = S2, go = P$thresh <= (rss - spec_ip(w, S2$r, S2$r)) / rss0, best = b)
}
spec_step <- function(P, w, X, rss0, S) {                             # RR.Ares.step
  if (spec_ip(w, S$r, S$r) <= P$exactTol * rss0) return(NULL)        # fitted exactly
  b <- spec_choose(P, w, X, S)
  if (is.null(b) || b$red <= P$exactTol * rss0) return(NULL)         # no improvement
  spec_step_raw(P, w, X, rss0, S)
}
spec_nk_cap <- function(nk, n) if (min(nk, n - 1) < 3) min(3, n - 1) else min(nk, n - 1)  # RR.Ares.nkCap
spec_init <- function(w, X, y) {                                      # RR.Ares.State.init
  one <- rep(1, nrow(X))
  list(dirs = matrix(0, 1L, ncol(X)), cuts = matrix(0, 1L, ncol(X)), Q = list(one),
       r = spec_perp(w, list(one), y))
}
spec_rss_start <- function(w, y) {                                    # RR.Ares.rssStart
  r <- spec_perp(w, list(rep(1, length(y))), y)
  if (spec_ip(w, r, r) <= 0) 1 else spec_ip(w, r, r)
}
spec_forward <- function(P, w, X, y) {                                # RR.Ares.forwardFit
  S <- spec_init(w, X, y)
  rss0 <- spec_rss_start(w, y)
  trace <- list()
  while (nrow(S$dirs) + 1 < P$nk) {
    st <- spec_step(P, w, X, rss0, S)
    if (is.null(st)) break
    S <- st$S
    trace[[length(trace) + 1L]] <- st$best
    if (!st$go) break
  }
  S$trace <- trace
  S
}

# ---- RR/Ares/Backward.lean ---------------------------------------------------
spec_eff_params <- function(pen, m) m + pen * (m - 1) / 2             # RR.Ares.effParams
spec_gcv_den <- function(n, pen, m) 1 - spec_eff_params(pen, m) / n   # RR.Ares.gcvDen
spec_gcv <- function(n, pen, m, rss) {                                # RR.Ares.gcv (Inf for none)
  d <- spec_gcv_den(n, pen, m)
  if (d > 0) rss / (n * d^2) else Inf
}
spec_gcv_cap <- function(nprune, M) if (nprune > 0 && nprune < M) nprune else M   # RR.Ares.gcvCap
spec_pick_size <- function(cap, M, sizes, gcvs) {                     # RR.Ares.pickSize
  best <- c(M, Inf)
  for (i in seq_along(sizes)) if (sizes[i] <= cap && gcvs[i] < best[2L]) best <- c(sizes[i], gcvs[i])
  best
}
# RR.Ares.isExact, pickSizeTol: `sizes` from the full model down, with their
# residual sums of squares; the smallest exactly fitted size if there is one.
spec_is_exact <- function(n, pen, tol, cap, size, rss)
  size <= cap && spec_gcv_den(n, pen, size) > 0 && rss <= tol
spec_pick_size_tol <- function(n, pen, tol, cap, M, sizes, rss) {
  ex <- which(vapply(seq_along(sizes), function(i) spec_is_exact(n, pen, tol, cap, sizes[i], rss[i]), NA))
  if (length(ex)) { i <- ex[length(ex)]; return(c(sizes[i], spec_gcv(n, pen, sizes[i], rss[i]))) }
  spec_pick_size(cap, M, sizes, vapply(seq_along(sizes), function(i) spec_gcv(n, pen, sizes[i], rss[i]), 0))
}
spec_argmin_first <- function(l) {                                    # RR.Ares.argminFirst
  b <- 1L
  for (i in seq_along(l)) if (l[i] < l[b]) b <- i
  b
}
spec_del_incs <- function(A, beta) (beta^2 / diag(A))[-1L]            # RR.Ares.delIncs
# The backward pass: the term to remove by RR.Ares.backChoice, on the design of
# the surviving terms (RR.Ares.designF).
spec_backward <- function(w, X, y, S, pen, nprune) {
  n <- nrow(X); M <- nrow(S$dirs); cur <- seq_len(M)
  sets <- vector("list", M); betas <- vector("list", M); rss <- numeric(M)
  repeat {
    B <- vapply(cur, function(t) spec_col(X, S$dirs[t, ], S$cuts[t, ]), numeric(n))
    A <- solve(crossprod(B * sqrt(w)))
    beta <- drop(A %*% crossprod(B, w * y))
    m <- length(cur)
    sets[[m]] <- cur; betas[[m]] <- beta; rss[m] <- sum(w * (y - B %*% beta)^2)
    if (m == 1L) break
    cur <- cur[-(spec_argmin_first(spec_del_incs(A, beta)) + 1L)]
  }
  gcvs <- vapply(seq_len(M), function(m) spec_gcv(n, pen, m, rss[m]), 0)
  best <- spec_pick_size_tol(n, pen, spec_exact_tol * rss[1L], spec_gcv_cap(nprune, M), M,
                             rev(seq_len(M)), rev(rss))
  raw <- spec_pick_size(spec_gcv_cap(nprune, M), M, rev(seq_len(M)), rev(gcvs))
  list(sets = sets, betas = betas, rss = rss, gcv = gcvs, size = best[1L], raw_size = raw[1L])
}

# The automatic spans (formulas with logarithms; inputs of the Lean definitions).
spec_auto_endspan <- function(p, n) {
  es <- max(1, floor(3 - log2(0.05 / p)))
  if (n < 2 * es + 3) max(1, (n - 3) %/% 2) else es
}
spec_auto_minspan <- function(p, n) max(1, floor(-log2(-(1 / (p * n)) * log(1 - 0.05)) / 2.5))

# The whole fit as the definitions give it. Weights are rescaled to mean 1, as
# ares() does before the engine sees them.
spec_ares <- function(X, y, w = NULL, degree = 1L, nk = NULL, penalty = NULL, thresh = 0.001,
                      minspan = 0L, endspan = 0L, adjust = 2L, auto_lin = TRUE, nprune = NULL) {
  n <- nrow(X); p <- ncol(X)
  w <- if (is.null(w)) rep(1, n) else w / mean(w)
  if (is.null(nk)) nk <- min(200L, max(20L, 2L * p)) + 1L
  if (is.null(penalty)) penalty <- if (degree > 1L) 3 else 2
  if (is.null(nprune)) nprune <- nk
  P <- list(degree = degree, nk = spec_nk_cap(nk, n), thresh = thresh,
            minspan = if (minspan > 0) minspan else spec_auto_minspan(p, n),
            endspan = if (endspan > 0) endspan else spec_auto_endspan(p, n),
            adjust = adjust, autoLin = auto_lin, knotTol = spec_knot_tol, tieTol = spec_tie_tol,
            exactTol = spec_exact_tol)
  S <- spec_forward(P, w, X, y)
  B <- spec_backward(w, X, y, S, penalty, nprune)
  sel <- B$sets[[B$size]]
  list(dirs = S$dirs, cuts = S$cuts, selected = sel, coef = B$betas[[B$size]], rss = B$rss,
       gcv = B$gcv, state = S, w = w, P = P, trace = S$trace, raw_size = B$raw_size,
       predict = function(Xn) drop(vapply(sel, function(t) spec_col(Xn, S$dirs[t, ], S$cuts[t, ]),
                                          numeric(nrow(Xn))) %*% B$betas[[B$size]]))
}

expect_same_fit <- function(m, s, tol = 1e-7) {
  expect_equal(unname(m$dirs), unname(s$dirs), ignore_attr = TRUE)
  expect_equal(unname(m$cuts), unname(s$cuts), tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(as.integer(m$selected.terms), as.integer(s$selected))
  expect_equal(unname(m$coefficients), unname(s$coef), tolerance = tol)
  expect_equal(m$rss.per.subset, s$rss, tolerance = tol)
  expect_equal(m$gcv.per.subset, s$gcv, tolerance = tol)
}

fit_ares <- function(X, y, w = NULL, ..., fast.k = 0L)
  suppressWarnings(ares(X, y, weights = w, ..., fast.k = fast.k, nthreads = 1L))

sim_ares <- function(seed, n = 40L, p = 3L, digits = 1L) {
  set.seed(seed)
  X <- matrix(round(rnorm(n * p), digits), n, p)
  if (p > 1L) X[, p] <- rbinom(n, 1L, 0.4)
  y <- 2 * pmax(X[, 1L] - 0.2, 0) - pmax(-0.5 - X[, 1L], 0) + (if (p > 1L) 0.7 * X[, 2L] * (X[, 1L] > 0) else 0) +
    0.5 * X[, p] + rnorm(n, sd = 0.4)
  list(X = X, y = y, w = runif(n, 0.5, 2))
}

# ---- 1. the worked examples ---------------------------------------------------

test_that("ares() reproduces the worked examples proved in Lean", {
  for (g in golden()) for (fk in c(0L, 20L)) {
    m <- ares(g$x, g$y, degree = g$degree, nk = g$nk, penalty = g$penalty, thresh = g$thresh,
              minspan = g$minspan, endspan = g$endspan, adjust.endspan = g$adjust, auto.linpreds = g$auto_lin,
              nprune = g$nprune, weights = g$w, fast.k = fk, nthreads = 1L)
    # `exG`: residual sums of squares of the size of the perturbation (1e-13)
    # are differences of numbers near 10, so they carry about 6 digits
    tl <- if (g$exact) 1e-5 else 1e-9
    expect_equal(unname(m$dirs), g$dirs, ignore_attr = TRUE)
    expect_equal(unname(m$cuts), g$cuts, tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(as.numeric(m$selected.terms), g$selected)
    expect_equal(unname(m$coefficients), g$coef, tolerance = 1e-9)
    expect_equal(m$rss.per.subset, g$rss, tolerance = 1e-9)
    expect_equal(m$gcv.per.subset, g$gcv, tolerance = 1e-9)
    expect_equal(m$rss, g$rss[length(g$selected)], tolerance = tl)
    expect_equal(m$gcv, g$gcv[length(g$selected)], tolerance = tl)
    if (g$exact) {
      expect_equal(m$rss.per.subset[-1L], g$rss[-1L], tolerance = tl)
      expect_true(all(m$rss.per.subset[-1L] > 0))
      expect_lt(length(m$selected.terms), g$raw_size)   # the GCV rule alone keeps a term more
      expect_equal(which.min(m$gcv.per.subset), g$raw_size)
    }
    expect_equal(unname(predict(m, g$newx)), g$pred, tolerance = 1e-9)
    # with no pruning the fit is the forward model, whose RSS the forward pass tracked
    m0 <- ares(g$x, g$y, degree = g$degree, nk = g$nk, penalty = g$penalty, thresh = g$thresh,
               minspan = g$minspan, endspan = g$endspan, adjust.endspan = g$adjust, auto.linpreds = g$auto_lin,
               pmethod = "none", weights = g$w, fast.k = fk, nthreads = 1L)
    expect_equal(m0$rss, g$forward_rss[length(g$forward_rss)], tolerance = tl)
    expect_equal(nrow(m0$dirs), g$forward_terms[length(g$forward_terms)])
  }
})

test_that("the R copies of the Lean definitions reproduce the worked examples step by step", {
  for (g in golden()) {
    s <- spec_ares(g$x, g$y, g$w, degree = g$degree, nk = g$nk, penalty = g$penalty, thresh = g$thresh,
                   minspan = g$minspan, endspan = g$endspan, adjust = g$adjust, auto_lin = g$auto_lin,
                   nprune = g$nprune)
    tl <- if (g$exact) 1e-5 else 1e-9
    expect_equal(unname(s$dirs), g$dirs, ignore_attr = TRUE)
    expect_equal(unname(s$cuts), g$cuts, ignore_attr = TRUE)
    expect_equal(s$selected, g$selected)
    expect_equal(s$raw_size, g$raw_size)
    expect_equal(s$coef, g$coef, tolerance = 1e-9)
    expect_equal(s$rss, g$rss, tolerance = 1e-9)
    expect_equal(s$gcv, g$gcv, tolerance = 1e-9)
    expect_equal(s$predict(g$newx), g$pred, tolerance = 1e-9)
    expect_equal(vapply(s$trace, function(b) b$red, 0), g$step_red, tolerance = 1e-9)
    expect_equal(vapply(s$trace, function(b) b$var, 0), g$step_var)
    expect_equal(vapply(s$trace, function(b) b$cut, 0), g$step_cut)
    expect_equal(vapply(s$trace, function(b) b$parent, 0), g$step_parent)
    expect_equal(spec_rss_start(s$w, g$y), g$rss0, tolerance = 1e-12)
    # replay the forward pass: scores of all candidates and the RSS after every step
    S <- spec_init(s$w, g$x, g$y)
    for (k in seq_along(g$cand_red)) {
      expect_equal(spec_ip(s$w, S$r, S$r), g$forward_rss[k], tolerance = tl)
      expect_equal(nrow(S$dirs), g$forward_terms[k])
      expect_equal(vapply(spec_cands(s$P, s$w, g$x, S), function(c) c$red, 0), g$cand_red[[k]],
                   tolerance = max(tl, 1e-8))
      st <- spec_step(s$P, s$w, g$x, g$rss0, S)
      # the step without the tolerance (stepRaw): the same step, except where the
      # response is fitted exactly, where it would add a term
      raw <- spec_step_raw(s$P, s$w, g$x, g$rss0, S)
      expect_equal(if (is.null(raw)) 0L else nrow(raw$S$dirs), g$raw_terms[k])
      if (!is.null(st)) expect_equal(nrow(st$S$dirs), g$raw_terms[k])
      else if (g$exact) expect_gt(g$raw_terms[k], nrow(S$dirs))
      if (!is.null(st)) S <- st$S
    }
  }
})

# ---- 2. the definitions against the engine on random data ----------------------

test_that("the engine agrees with the R copies of the Lean definitions on random data", {
  cases <- list(
    list(seed = 1L, n = 40L, p = 3L, degree = 1L),
    list(seed = 2L, n = 60L, p = 3L, degree = 2L, weights = TRUE),
    list(seed = 3L, n = 30L, p = 2L, degree = 2L, minspan = 3L, endspan = 2L),
    list(seed = 4L, n = 50L, p = 4L, degree = 1L, auto_lin = FALSE, weights = TRUE, nk = 9L),
    list(seed = 5L, n = 45L, p = 3L, degree = 2L, thresh = 0.02, nprune = 4L),
    list(seed = 6L, n = 35L, p = 1L, degree = 1L, minspan = 1L, endspan = 1L, thresh = 0),
    list(seed = 7L, n = 60L, p = 4L, degree = 3L, penalty = 4, adjust = 1L, nk = 11L),
    list(seed = 8L, n = 25L, p = 2L, degree = 1L, digits = 0L, minspan = 2L, weights = TRUE),
    list(seed = 9L, n = 80L, p = 3L, degree = 2L, penalty = 0, nk = 13L),
    list(seed = 10L, n = 40L, p = 3L, degree = 1L, fast.k = 20L),
    list(seed = 11L, n = 50L, p = 2L, degree = 2L, auto_lin = FALSE, endspan = 3L, nprune = 5L)
  )
  for (cs in cases) {
    arg <- function(nm, default) if (is.null(cs[[nm]])) default else cs[[nm]]
    d <- sim_ares(cs$seed, cs$n, cs$p, arg("digits", 1L))
    w <- if (isTRUE(cs$weights)) d$w else NULL
    nk <- arg("nk", 15L)
    m <- fit_ares(d$X, d$y, w, degree = cs$degree, nk = nk, penalty = cs$penalty, thresh = arg("thresh", 0.001),
                  minspan = arg("minspan", 0L), endspan = arg("endspan", 0L), adjust.endspan = arg("adjust", 2L),
                  auto.linpreds = arg("auto_lin", TRUE), nprune = arg("nprune", nk), fast.k = arg("fast.k", 0L))
    s <- spec_ares(d$X, d$y, w, degree = cs$degree, nk = nk, penalty = cs$penalty, thresh = arg("thresh", 0.001),
                   minspan = arg("minspan", 0L), endspan = arg("endspan", 0L), adjust = arg("adjust", 2L),
                   auto_lin = arg("auto_lin", TRUE), nprune = arg("nprune", nk))
    expect_same_fit(m, s)
    expect_equal(m$endspan, s$P$endspan)
    expect_equal(m$minspan, s$P$minspan)
    xn <- matrix(rnorm(15L * cs$p, sd = 3), 15L, cs$p)
    expect_equal(unname(predict(m, xn)), s$predict(xn), tolerance = 1e-7)
  }
})

test_that("exact ties between candidates go to the lower predictor index", {
  # bandBest: scores equal in exact arithmetic differ in their last digits in
  # floating point; within the band the rule decides, not rounding
  for (seed in 1:40) {
    set.seed(seed)
    x1 <- round(rnorm(30), 1)
    X <- cbind(a = x1, b = 0.3 * x1 + 0.1)      # the same predictor in other units
    y <- pmax(x1, 0) + rnorm(30, sd = 0.3)
    for (nt in 1:2) {
      m <- ares(X, y, fast.k = 0, nthreads = nt, auto.linpreds = FALSE)
      expect_equal(unname(which(m$dirs[2L, ] != 0)), 1L)
      expect_true(all(m$dirs[, 2L] == 0))       # degree 1: the copy never enters
    }
    s <- spec_ares(X, y, auto_lin = FALSE)
    expect_same_fit(m, s)
  }
})

test_that("exact ties between knots go to the smaller knot", {
  # every knot fits an exactly linear response exactly: the first stage of the
  # rule (pairWinners, band knotTol) takes the smallest, which is an outermost
  # knot, so auto.linpreds enters the predictor as a linear term
  for (seed in 1:20) {
    set.seed(seed)
    n <- c(30L, 200L, 2000L)[seed %% 3L + 1L]
    x <- if (seed %% 2L) round(rnorm(n), 1) else 50 * rnorm(n) + 20
    X <- cbind(x = x, z = rnorm(n))
    m <- ares(X, 2 * x + 1, auto.linpreds = FALSE, fast.k = 0, nthreads = 1L)
    expect_equal(unname(m$cuts[2L, 1L]), sort(x)[m$endspan + 1L])
    m <- ares(X, 2 * x + 1, fast.k = 0, nthreads = 1L)
    expect_equal(unname(m$dirs[2L, ]), c(2L, 0L))
    expect_equal(unname(predict(m, rbind(c(100, 0), c(-100, 3)))), c(201, -199), tolerance = 1e-8)
  }
})

test_that("the rule with a tie band has the properties proved for it", {
  mk <- function(red, var, cut, parent) list(red = red, var = var, cut = cut, parent = parent, boundary = FALSE)
  l <- list(mk(5, 3L, 0.2, 1L), mk(5 * (1 - 5e-7), 2L, 0.7, 1L), mk(5 * (1 - 2e-6), 1L, 0.1, 1L), mk(1, 1L, 0, 1L))
  b <- spec_band_best(1e-6, l)
  expect_identical(b, l[[2L]])                               # within the band: the lower predictor
  expect_identical(spec_band_best(0, l), l[[1L]])            # no band: the largest score
  expect_gte(b$red, spec_tie_floor(1e-6, spec_max_red(l)))   # bandBest_floor
  set.seed(77)
  for (i in 1:200) {
    k <- sample(2:8, 1)
    l <- lapply(seq_len(k), function(j) mk(sample(c(1, 2, 2 * (1 - 3e-7), 2 * (1 - 1e-4)), 1), sample(3L, 1), j / 10, sample(2L, 1)))
    b <- spec_band_best(1e-6, l)
    expect_true(any(vapply(l, identical, NA, b)))            # bandBest_mem
    expect_gte(b$red, spec_tie_floor(1e-6, spec_max_red(l))) # bandBest_floor
    expect_identical(spec_band_best(1e-6, l[sample(k)]), b)  # bandBest_perm
    # bandBest_eq_firstBest: exactly tied or separated scores
    l2 <- lapply(l, function(c) { c$red <- if (c$red >= 2 * (1 - 1e-6)) 2 else c$red; c })
    expect_identical(spec_band_best(1e-6, l2), spec_first_best(spec_better, l2))
    expect_identical(spec_band_best(0, l), spec_first_best(spec_better, l))   # separated_zero
  }
  # twoStage_eq_flat on a real step: the two stages give the exact rule when nothing is close
  d <- sim_ares(61L, 40L, 3L, digits = 3L)
  s <- spec_ares(d$X, d$y, d$w, degree = 2L, nk = 7L)
  S <- spec_init(s$w, d$X, d$y)
  expect_identical(spec_choose(s$P, s$w, d$X, S), spec_first_best(spec_better, spec_cands(s$P, s$w, d$X, S)))
  # twoStage_red, chosen_rss: the chosen score is within the bands of every candidate's
  b <- spec_choose(s$P, s$w, d$X, s$state)
  reds <- vapply(spec_cands(s$P, s$w, d$X, s$state), function(c) c$red, 0)
  expect_true(all((1 - spec_tie_tol) * (1 - spec_knot_tol) * reds <= b$red))
})

test_that("a shift of the predictors changes nothing without linear terms in interactions", {
  # Term.eval_rescale, knots_map, Term.eval_lin_shift: with degree 1, or without
  # auto.linpreds, the knots move along and the model spans the same space
  for (cs in list(list(degree = 1L, al = TRUE), list(degree = 2L, al = FALSE), list(degree = 3L, al = FALSE))) {
    d <- sim_ares(51L, 50L, 3L)
    sh <- c(-1, 3, 0.5)
    m <- fit_ares(d$X, d$y, d$w, degree = cs$degree, nk = 11L, auto.linpreds = cs$al)
    m2 <- fit_ares(sweep(d$X, 2L, sh, "+"), d$y, d$w, degree = cs$degree, nk = 11L, auto.linpreds = cs$al)
    expect_equal(unname(m2$dirs), unname(m$dirs))
    hinge <- m$dirs == 1L | m$dirs == -1L
    expect_equal(unname(m2$cuts)[hinge], unname(m$cuts + rep(sh, each = nrow(m$cuts)))[hinge], tolerance = 1e-12)
    expect_equal(unname(m2$fitted.values), unname(m$fitted.values), tolerance = 1e-7)
    expect_equal(m2$selected.terms, m$selected.terms)
  }
})

test_that("with auto.linpreds and degree >= 2 the fit depends on the origin of a predictor", {
  # Documented behaviour, proved by example in Lean (shift_changes_fit,
  # shift_changes_size on exE and exF): a linear term is the predictor measured
  # from 0, so its products with other terms, and the rows where it is zero,
  # change when the predictor is shifted. earth does the same.
  g <- golden()
  expect_equal(g$exF$x, sweep(g$exE$x, 2L, c(2, 1), "+"))
  expect_equal(g$exF$y, g$exE$y)
  fit <- function(e) ares(e$x, e$y, degree = e$degree, nk = e$nk, penalty = e$penalty, thresh = e$thresh,
                          minspan = e$minspan, endspan = e$endspan, adjust.endspan = e$adjust,
                          auto.linpreds = e$auto_lin, nprune = e$nprune, fast.k = 0, nthreads = 1L)
  mE <- fit(g$exE); mF <- fit(g$exF)
  expect_true(any(mE$dirs == 2L & rowSums(mE$dirs != 0) >= 2L))    # a linear factor inside an interaction
  expect_equal(length(mE$selected.terms), 2L)
  expect_equal(length(mF$selected.terms), 3L)
  expect_gt(abs(min(mE$rss.per.subset) - min(mF$rss.per.subset)), 0.5)
  expect_gt(max(abs(mE$fitted.values - mF$fitted.values)), 0.1)
  # the linear factor itself is unchanged by the shift: it is still x, from 0
  expect_true(all(mF$cuts[mF$dirs == 2L] == 0))
})

# ---- 3. proved consequences, checked numerically -------------------------------

test_that("hinge identities and the running-sum formulas of the knot scan hold", {
  set.seed(21)
  x <- round(rnorm(50), 1); t <- 0.3; a <- rnorm(50)
  expect_equal(spec_hinge_p(x, t) - spec_hinge_m(x, t), x - t)             # hingeP_sub_hingeM
  expect_equal(spec_hinge_p(x, t) + spec_hinge_m(x, t), abs(x - t))        # hingeP_add_hingeM
  expect_equal(spec_hinge_p(x, t) * spec_hinge_m(x, t), rep(0, 50))        # hingeP_mul_hingeM
  expect_equal(spec_hinge_p(3 * x + 1, 3 * t + 1), 3 * spec_hinge_p(x, t)) # hingeP_affine
  expect_equal(spec_hinge_p(-2 * x + 1, -2 * t + 1), 2 * spec_hinge_m(x, t))  # hingeP_affine_neg
  u <- -0.4                                                                  # hingeP_knot_ge
  expect_equal(spec_hinge_p(x[x >= t], u), spec_hinge_p(x[x >= t], t) + (t - u))
  # rows equal to the knot may be put on either side (sum_mul_hingeP, sum_mul_hingeM and squares)
  for (L in list(x < t, x <= t)) {
    H <- !L
    expect_equal(sum(a * spec_hinge_m(x, t)), t * sum(a[L]) - sum(a[L] * x[L]))
    expect_equal(sum(a * spec_hinge_p(x, t)), sum(a[H] * x[H]) - t * sum(a[H]))
    expect_equal(sum(a * spec_hinge_m(x, t)^2), t^2 * sum(a[L]) - 2 * t * sum(a[L] * x[L]) + sum(a[L] * x[L]^2))
    expect_equal(sum(a * spec_hinge_p(x, t)^2), sum(a[H] * x[H]^2) - 2 * t * sum(a[H] * x[H]) + t^2 * sum(a[H]))
  }
  k <- which(x == t)[1L]; L <- x < t                                         # sum_high
  expect_equal(sum(a[!L & seq_along(x) != k]), sum(a) - sum(a[L]) - a[k])
})

test_that("scores are drops in the residual sum of squares of real refits", {
  d <- sim_ares(31L, 40L, 3L)
  w <- d$w / mean(d$w)
  s <- spec_ares(d$X, d$y, d$w, degree = 2L, nk = 7L)
  S <- s$state
  B <- vapply(seq_len(nrow(S$dirs)), function(t) spec_col(d$X, S$dirs[t, ], S$cuts[t, ]), numeric(40L))
  rss_of <- function(B) sum(w * stats::lm.wfit(B, d$y, w)$residuals^2)
  # State.Valid: Q orthogonal, one column per term, r the least-squares residual
  G <- vapply(S$Q, function(a) vapply(S$Q, function(b) spec_ip(w, a, b), 0), numeric(length(S$Q)))
  expect_lt(max(abs(G[upper.tri(G)])), 1e-9)
  expect_equal(length(S$Q), nrow(S$dirs))
  expect_equal(S$r, unname(stats::lm.wfit(B, d$y, w)$residuals), tolerance = 1e-9)
  expect_equal(spec_ip(w, S$r, S$r), rss_of(B), tolerance = 1e-9)           # Valid.exists_isOLS
  expect_equal(spec_rss(w, spec_gs(w, asplit(B, 2L)), d$y), rss_of(B), tolerance = 1e-9)  # gs_span, rss_congr
  par <- B[, 2L]; v <- 2L
  for (t in c(-0.5, 0.1, 0.8)) {
    cp <- par * spec_hinge_p(d$X[, v], t); cm <- par * spec_hinge_m(d$X[, v], t)
    drop2 <- rss_of(B) - rss_of(cbind(B, cp, cm))
    expect_equal(spec_scan_gain(w, S$Q, S$r, cp, cm), drop2, tolerance = 1e-8)   # Valid.scanGain_eq_rss
    expect_equal(spec_gain(w, S$Q, S$r, cp) + spec_gain(w, spec_push(w, S$Q, cp), S$r, cm), drop2,
                 tolerance = 1e-8)                                              # scanGain_eq, pairGain
    expect_equal(spec_scan_gain(w, S$Q, S$r, cm, cp), drop2, tolerance = 1e-8)   # pairGain_comm
    expect_equal(spec_gain1(w, S$Q, S$r, cp), rss_of(B) - rss_of(cbind(B, cp)), tolerance = 1e-8)  # gain1_eq, rss_push
    expect_equal(spec_gain1(w, S$Q, S$r, 5 * cp), spec_gain1(w, S$Q, S$r, cp), tolerance = 1e-9)   # gain_smul_col
    # the linear term never beats the pair (gain_le_pairGain, Term.eval_lin)
    expect_lte(spec_gain1(w, S$Q, S$r, par * d$X[, v]), drop2 + 1e-9)
    expect_equal(spec_perp_ip(w, S$Q, cp, cm), spec_ip(w, spec_perp(w, S$Q, cp), spec_perp(w, S$Q, cm)),
                 tolerance = 1e-9)                                              # ip_perp_perp
  }
  expect_equal(spec_gain1(w, S$Q, S$r, B[, 3L]), 0)          # a column of the model gains nothing
})

test_that("the forward model is a least-squares fit and its RSS never increases", {
  d <- sim_ares(32L, 60L, 3L)
  rss <- vapply(c(3L, 5L, 7L, 11L, 15L), function(nk)
    fit_ares(d$X, d$y, d$w, degree = 2L, nk = nk, pmethod = "none", thresh = 0)$rss, 0)
  expect_true(all(diff(rss) <= 1e-9))                                        # rss_push_le, append_rss_le
  m <- fit_ares(d$X, d$y, d$w, degree = 2L, nk = 11L, pmethod = "none", thresh = 0)
  w <- d$w / mean(d$w)
  expect_equal(m$rss, sum(w * stats::lm.wfit(m$bx, d$y, w)$residuals^2), tolerance = 1e-8)
  expect_equal(qr(m$bx)$rank, ncol(m$bx))                    # dependent columns were not appended
})

test_that("the returned coefficients solve the normal equations; the deletion shortcut is exact", {
  for (wt in c(FALSE, TRUE)) {
    d <- sim_ares(33L, 50L, 3L)
    w <- if (wt) d$w / mean(d$w) else rep(1, 50L)
    m <- fit_ares(d$X, d$y, if (wt) d$w, degree = 2L, nk = 13L)
    B <- unname(m$bx); beta <- unname(m$coefficients)
    r <- d$y - drop(B %*% beta)
    expect_lt(max(abs(crossprod(B, w * r))), 1e-8)                          # Ols.Normal, hence IsOLS
    expect_equal(m$rss, sum(w * r^2), tolerance = 1e-9)
    A <- solve(crossprod(B * sqrt(w)))
    expect_true(all(diag(A) > 0))                                            # inv_diag_pos
    refit <- function(B) sum(w * stats::lm.wfit(B, d$y, w)$residuals^2)
    inc <- vapply(seq_len(ncol(B)), function(j) refit(B[, -j, drop = FALSE]) - m$rss, 0)
    expect_equal(beta^2 / diag(A), inc, tolerance = 1e-7)                   # del_rss_dropCol
    j <- 2L                                                                  # del_rss: the updated coefficients
    b <- beta - beta[j] / A[j, j] * A[, j]
    expect_equal(b[j], 0, tolerance = 1e-10)
    expect_equal(b[-j], unname(stats::lm.wfit(B[, -j, drop = FALSE], d$y, w)$coefficients), tolerance = 1e-7)
    # the backward path: each size is the one above without the cheapest term
    L <- length(m$rss.per.subset)
    expect_true(all(diff(m$rss.per.subset) <= 1e-9))                         # delInc_nonneg
    # GCV and the size selection
    pen <- m$penalty
    expect_equal(m$gcv.per.subset, vapply(seq_len(L), function(k) spec_gcv(50L, pen, k, m$rss.per.subset[k]), 0),
                 tolerance = 1e-10)
    expect_equal(length(m$selected.terms), which.min(m$gcv.per.subset))      # pickSize_spec
    expect_equal(m$gcv, min(m$gcv.per.subset))
  }
})

test_that("GCV facts and the size rule", {
  n <- 30L; pen <- 3
  den <- vapply(1:8, function(m) spec_gcv_den(n, pen, m), 0)
  expect_true(all(diff(den) < 0))                                            # gcvDen_lt
  expect_lt(spec_gcv(n, pen, 3L, 5), spec_gcv(n, pen, 4L, 5))                # gcvVal_drop_lt
  expect_lt(spec_gcv(n, pen, 3L, 5), spec_gcv(n, pen, 3L, 6))                # gcvVal_mono_rss
  expect_equal(spec_gcv(n, pen, 3L, 7 * 5), 7 * spec_gcv(n, pen, 3L, 5))     # gcvVal_smul
  expect_equal(spec_gcv(n, pen, 3L, 5) < spec_gcv(n, pen, 5L, 4),            # gcvVal_lt_iff
               5 * den[5L]^2 < 4 * den[3L]^2)
  expect_identical(spec_gcv(10L, 3, 5L, 1), Inf)                             # gcv = none
  # pickSize: smallest GCV within the cap; the larger model on a tie; sizes over the cap never win
  expect_equal(spec_pick_size(5L, 5L, 5:1, c(Inf, 3, 2, 2, 4))[1L], 3)
  expect_equal(spec_pick_size(2L, 5L, 5:1, c(1, 3, 2, 2.5, 4))[1L], 2)
  expect_equal(spec_argmin_first(c(3, 1, 2, 1)), 2L)                         # argminFirst
  # pickSizeTol: the smallest size within the cap whose RSS is within the tolerance
  # (pickSizeTol_exact), whatever the GCV values; the GCV rule when there is none
  # (pickSizeTol_eq_pickSize) or the tolerance is negative (pickSizeTol_neg)
  rs <- c(2e-9, 1e-9, 3e-9, 4, 50)                                           # sizes 5:1
  gv <- vapply(1:5, function(i) spec_gcv(n, pen, (5:1)[i], rs[i]), 0)
  expect_equal(spec_pick_size(5L, 5L, 5:1, gv)[1L], 4)
  expect_equal(spec_pick_size_tol(n, pen, 1e-8, 5L, 5L, 5:1, rs), c(3, gv[3L]))
  expect_equal(spec_pick_size_tol(n, pen, 1e-8, 2L, 5L, 5:1, rs)[1L], 2)     # none within the cap
  expect_equal(spec_pick_size_tol(n, pen, 1e-10, 5L, 5L, 5:1, rs), spec_pick_size(5L, 5L, 5:1, gv))
  expect_equal(spec_pick_size_tol(n, pen, -1, 5L, 5L, 5:1, rs), spec_pick_size(5L, 5L, 5:1, gv))
  expect_equal(spec_pick_size_tol(n, pen, 1e-8, 5L, 5L, 5:1, c(0, 0, 0, 0, 0))[1L], 1)
  # a size with an infinite GCV (here 5) is not returned for its zero RSS
  expect_equal(spec_pick_size_tol(10L, 3, 0.1, 5L, 5L, 5:1, c(0, 0, 7, 7, 7))[1L], 4)
  expect_equal(spec_pick_size_tol(10L, 3, 0.1, 5L, 5L, 5:1, c(0, 6, 7, 7, 7))[1L],
               spec_pick_size(5L, 5L, 5:1, vapply(1:5, function(i) spec_gcv(10L, 3, (5:1)[i], c(0, 6, 7, 7, 7)[i]), 0))[1L])
  for (i in 1:200) {                                                         # pickSizeTol_rss_le, _gcv_le
    M <- sample(2:8, 1L); r <- sort(c(runif(M - 1L) * 10^sample(-12:0, M - 1L, TRUE), 20), decreasing = TRUE)   # by size
    tol <- 10^sample(-10:-2, 1L)
    cap <- sample(M, 1L); b <- spec_pick_size_tol(40L, 2, tol, cap, M, M:1, rev(r))
    ex <- which(r[seq_len(cap)] <= tol)
    if (length(ex)) {
      expect_equal(b[1L], min(ex))
      expect_true(all(r[b[1L]] <= r + tol))
      g <- vapply(1:M, function(m) spec_gcv(40L, 2, m, r[m]), 0)
      expect_true(all(b[2L] <= g + tol / (40 * spec_gcv_den(40L, 2, b[1L])^2)))
    } else expect_equal(b, spec_pick_size(cap, M, M:1, rev(vapply(1:M, function(m) spec_gcv(40L, 2, m, r[m]), 0))))
  }
  # nprune caps the returned size in the engine as in pickSize
  d <- sim_ares(34L, 50L, 3L)
  m <- fit_ares(d$X, d$y, nk = 15L)
  for (np in 1:4) {
    mp <- fit_ares(d$X, d$y, nk = 15L, nprune = np)
    g <- m$gcv.per.subset[seq_len(np)]
    expect_equal(length(mp$selected.terms), max(which(g == min(g))))
  }
})

test_that("candidate knots: data values, span rules, and how they move with the data", {
  set.seed(41)
  xs <- sort(round(rnorm(40), 1))
  for (es in 1:3) for (ms in 1:4) {
    pos <- spec_knot_pos(xs, es, ms)
    ks <- spec_knots(xs, es, ms)
    expect_true(all(ks %in% xs))                                             # knots_subset
    expect_true(all(pos >= es & pos < length(xs) - es))
    expect_true(all(diff(pos) >= ms) && all(diff(ks) > 0))
    expect_equal(spec_knots(sort(2.5 * xs - 1), es, ms), 2.5 * ks - 1)       # sortAsc_map, knots_map
  }
  expect_length(spec_knots(c(1, 2, 3, 4), 1L, 1L), 0L)                       # fewer than 2 * es + 3 rows
  expect_equal(spec_knots(c(0, 0, 0, 0, 1, 1, 1), 2L, 1L), 0)                # a 0/1 column has the knot 0
  expect_equal(spec_knots(c(0, 0, 1, 1, 1, 1, 1), 2L, 1L), 1)                # the largest value only if alone
})

test_that("the fit does not depend on the units of y, of x, or of the weights", {
  d <- sim_ares(51L, 50L, 3L)
  f <- function(X = d$X, y = d$y, w = d$w) fit_ares(X, y, w, degree = 2L, nk = 11L)
  m <- f()
  # y -> a y + b (perp_add_span, gain_smul_resid, better_red_scale, useLinear_scale, gcv_smul)
  for (a in c(3, -0.5)) {
    m2 <- f(y = a * d$y + 7)
    expect_equal(m2$dirs, m$dirs); expect_equal(m2$cuts, m$cuts)
    expect_equal(m2$selected.terms, m$selected.terms)
    expect_equal(unname(m2$coefficients), unname(a * m$coefficients + c(7, rep(0, length(m$coefficients) - 1L))),
                 tolerance = 1e-7)
    expect_equal(m2$rss.per.subset, a^2 * m$rss.per.subset, tolerance = 1e-7)
    expect_equal(m2$gcv.per.subset, a^2 * m$gcv.per.subset, tolerance = 1e-7)
  }
  # x -> s x + c with s > 0: knots move along, fitted values stay (Term.eval_rescale, knots_map,
  # gain_smul_col). A shift is covered only where no linear factor is a parent of an interaction
  # (see the skipped test below): pure rescaling, or hinges only, or an additive model.
  sc <- c(4, 0.25, 2); sh <- c(-1, 3, 0.5)
  for (v in list(list(sh = c(0, 0, 0), args = list(degree = 2L)),
                 list(sh = sh, args = list(degree = 2L, auto.linpreds = FALSE)),
                 list(sh = sh, args = list(degree = 1L)))) {
    g <- function(X) do.call(fit_ares, c(list(X, d$y, d$w, nk = 11L), v$args))
    m1 <- g(d$X)
    m3 <- g(sweep(sweep(d$X, 2L, sc, "*"), 2L, v$sh, "+"))
    expect_equal(unname(m3$dirs), unname(m1$dirs))
    hinge <- m1$dirs == 1 | m1$dirs == -1
    expect_equal((sweep(sweep(m1$cuts, 2L, sc, "*"), 2L, v$sh, "+"))[hinge], m3$cuts[hinge], tolerance = 1e-10)
    expect_equal(m3$selected.terms, m1$selected.terms)
    expect_equal(m3$rss.per.subset, m1$rss.per.subset, tolerance = 1e-7)
    expect_equal(unname(m3$fitted.values), unname(m1$fitted.values), tolerance = 1e-7)
  }
  # weights -> c weights (ip_smul_weight, gain_smul_weight; ares() rescales them to mean 1)
  m4 <- f(w = 5 * d$w)
  expect_equal(m4$dirs, m$dirs); expect_equal(m4$cuts, m$cuts)
  expect_equal(unname(m4$coefficients), unname(m$coefficients), tolerance = 1e-8)
  expect_equal(m4$rss.per.subset, m$rss.per.subset, tolerance = 1e-8)
  # order of the rows (ip_rowEquiv; the knots depend only on the sorted values)
  o <- sample(50L)
  m5 <- f(X = d$X[o, ], y = d$y[o], w = d$w[o])
  expect_equal(m5$dirs, m$dirs); expect_equal(m5$cuts, m$cuts)
  expect_equal(unname(m5$coefficients), unname(m$coefficients), tolerance = 1e-7)
})

test_that("predictions are the basis at the new points times the coefficients, linear beyond the data", {
  d <- sim_ares(52L, 50L, 3L)
  m <- fit_ares(d$X, d$y, degree = 1L, nk = 11L)
  xn <- matrix(rnorm(30, sd = 2), 10L, 3L)
  B <- vapply(m$selected.terms, function(t) spec_col(xn, m$dirs[t, ], m$cuts[t, ]), numeric(10L))
  expect_equal(unname(predict(m, xn)), drop(B %*% m$coefficients), tolerance = 1e-10)   # Ols.fit on designF
  expect_equal(unname(predict(m, d$X)), unname(m$fitted.values), tolerance = 1e-10)
  # beyond the largest knot every hinge is a straight line (hingeP_of_ge, hingeM_of_ge)
  far <- max(abs(d$X)) + c(1, 2, 3, 4)
  ray <- unname(cbind(far, 0, 0))
  expect_lt(max(abs(diff(predict(m, ray), differences = 2L))), 1e-9)
})

test_that("a non-gaussian family keeps the terms and refits a GLM on the selected basis", {
  d <- sim_ares(53L, 80L, 3L)
  yb <- as.numeric(d$y > median(d$y))
  mg <- fit_ares(d$X, yb, nk = 9L)
  mb <- fit_ares(d$X, yb, nk = 9L, family = "binomial")
  expect_equal(mb$dirs, mg$dirs); expect_equal(mb$cuts, mg$cuts)
  expect_equal(mb$selected.terms, mg$selected.terms)
  g <- suppressWarnings(stats::glm.fit(mb$bx, yb, family = stats::binomial(), intercept = FALSE,
                                       control = list(maxit = 50L, epsilon = 1e-8)))
  expect_equal(unname(mb$coefficients), unname(g$coefficients), tolerance = 1e-8)
  # the logistic score equations hold at the fit (RR.Logreg: the minimiser of the log-loss)
  pr <- stats::plogis(drop(mb$bx %*% mb$coefficients))
  if (isTRUE(mb$glm$converged)) expect_lt(max(abs(crossprod(mb$bx, yb - pr))), 1e-4)
})
