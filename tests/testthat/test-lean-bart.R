# bart(): the code against its Lean specification (dev/lean/core/RR/Bart/).
#
# bart() is a sampler; the specification is the algebra that makes it target the right
# posterior: the conditional distribution and marginal likelihood of a leaf, the prior of a
# tree, the acceptance ratio of every move, the draw of the residual variance, and the
# scaling of the response. The C++ has no entry point that returns an acceptance ratio, so
# the tests are
#  1. R copies of the Lean definitions (prefix `lf_`, same names) reproduce the worked
#     examples proved in RR/Bart/Golden.lean;
#  2. the chain those copies define on two tiny problems (22 and 9 trees, every transition
#     probability written out from the Lean ratios) satisfies detailed balance, and the
#     C++ sampler run on those problems has its transition frequencies and its visit
#     frequencies, for both proposals, with and without weights; the leaf values it stores
#     are draws from the conditional distribution of the Lean;
#  3. with a predictor that has no cut the tree never changes, and the draws of sigma
#     (gaussian) and of the latent variable (probit) are checked against the exact
#     posterior by one-dimensional integration;
#  4. stored trees of ordinary fits satisfy the invariants, and predictions are the sums of
#     the stored leaf values mapped back to the response;
#  5. the proved invariance under y -> a y + b.

source(test_path("data", "lean-bart-golden.R"), local = TRUE)
G <- lean_bart_golden

# ---- R copies of the Lean definitions (same names) ---------------------------------
# RR/Bart/Leaf.lean; `s` is a vector of row indices
lf_sw <- function(w, s) sum(w[s])
lf_sr <- function(w, r, s) sum(w[s] * r[s])
lf_srr <- function(w, r, s) sum(w[s] * r[s]^2)
lf_quad <- function(s2, tau, w, r, s, mu) sum(w[s] * (r[s] - mu)^2) / s2 + mu^2 / tau
lf_mu_mean <- function(s2, tau, sw, sr) tau * sr / (s2 + tau * sw)
lf_mu_var <- function(s2, tau, sw) s2 * tau / (s2 + tau * sw)
lf_ml_pre <- function(s2, tau, sw) s2 / (s2 + tau * sw)
lf_ml_exp <- function(s2, tau, sw, sr) tau * sr^2 / (2 * s2 * (s2 + tau * sw))
lf_split_exp <- function(s2, tau, swL, srL, swR, srR)
  lf_ml_exp(s2, tau, swL, srL) + lf_ml_exp(s2, tau, swR, srR) - lf_ml_exp(s2, tau, swL + swR, srL + srR)
lf_split_pre <- function(s2, tau, swL, swR)
  lf_ml_pre(s2, tau, swL) * lf_ml_pre(s2, tau, swR) / lf_ml_pre(s2, tau, swL + swR)
lf_marg <- function(s2, tau, sw, sr) sqrt(lf_ml_pre(s2, tau, sw)) * exp(lf_ml_exp(s2, tau, sw, sr))
# `logm`: the expression of bart_logm in src/bart.cpp
lf_logm <- function(sw, sr, s2, tau) 0.5 * log(s2 / (s2 + tau * sw)) + 0.5 * tau * sr * sr / (s2 * (s2 + tau * sw))
# RR/Bart/Scale.lean, Sigma.lean
lf_y_scale <- function(lo, hi) if (hi - lo > 0) hi - lo else 1
lf_y_shift <- function(lo, hi) lo + 1 / 2 * lf_y_scale(lo, hi)
lf_to_scaled <- function(shift, scale, y) (y - shift) / scale
lf_from_scaled <- function(shift, scale, f) shift + scale * f
lf_leaf_var <- function(c, k, m) (c / k)^2 / m
lf_lambda_of <- function(sig, qc, nu) sig^2 * qc / nu
lf_post_scale <- function(nu, lam, n, sse) (nu * lam + sse) / (nu + n)
lf_draw_s2 <- function(nu, lam, sse, c) (nu * lam + sse) / c
lf_sic_kernel <- function(nu, t2, x) x^(-(nu / 2 + 1)) * exp(-(nu * t2) / (2 * x))
lf_lik_kernel <- function(n, sse, x) x^(-(n / 2)) * exp(-sse / (2 * x))
# RR/Bart/Model.lean: bins, trees, the sum of trees. A tree is list(leaf = TRUE, mu = ) or
# list(leaf = FALSE, var = , cut = , l = , r = ), predictors and cuts numbered from 0.
lf_bin_of <- function(cuts, x) sum(cuts < x)
lf_goes_left <- function(var, cut, xb) xb[var + 1L] <= cut
lf_tree_fit <- function(t, xb) {
  while (!t$leaf) t <- if (lf_goes_left(t$var, t$cut, xb)) t$l else t$r
  t$mu
}
lf_forest_fit <- function(ts, xb) sum(vapply(ts, lf_tree_fit, 0, xb = xb))
lf_resp_draw <- function(shift, scale, ts, xb) lf_from_scaled(shift, scale, lf_forest_fit(ts, xb))
# RR/Bart/Prior.lean. A box is list(lo = , hi = ); a setup S is list(q = function(d), p = ,
# max.depth = , x = matrix of bins, m = function(rows)).
lf_box_root <- function(ncut) list(lo = integer(length(ncut)), hi = as.integer(ncut))
lf_box_left <- function(b, var, cut) { b$hi[var + 1L] <- min(b$hi[var + 1L], cut); b }
lf_box_right <- function(b, var, cut) { b$lo[var + 1L] <- max(b$lo[var + 1L], cut + 1L); b }
lf_ncuts <- function(b, var) b$hi[var + 1L] - b$lo[var + 1L]
lf_navail <- function(p, b) sum(b$lo[seq_len(p)] < b$hi[seq_len(p)])
lf_valid <- function(p, b, var, cut) var < p && b$lo[var + 1L] <= cut && cut < b$hi[var + 1L]
lf_growable <- function(S, b, d) lf_navail(S$p, b) > 0 && d < S$max.depth
lf_leaf_prior <- function(S, b, d) if (lf_growable(S, b, d)) 1 - S$q(d) else 1
lf_rule_prior <- function(S, b, var) 1 / lf_navail(S$p, b) * (1 / lf_ncuts(b, var))
lf_prior <- function(S, t, b, d) {
  if (t$leaf) return(lf_leaf_prior(S, b, d))
  S$q(d) * lf_rule_prior(S, b, t$var) * lf_prior(S, t$l, lf_box_left(b, t$var, t$cut), d + 1) *
    lf_prior(S, t$r, lf_box_right(b, t$var, t$cut), d + 1)
}
lf_rows_l <- function(S, var, cut, s) s[S$x[s, var + 1L] <= cut]
lf_rows_r <- function(S, var, cut, s) s[!(S$x[s, var + 1L] <= cut)]
lf_lik <- function(S, t, s) {
  if (t$leaf) return(S$m(s))
  lf_lik(S, t$l, lf_rows_l(S, t$var, t$cut, s)) * lf_lik(S, t$r, lf_rows_r(S, t$var, t$cut, s))
}
lf_sum_leaves <- function(S, f, t, s) {
  if (t$leaf) return(f(s))
  lf_sum_leaves(S, f, t$l, lf_rows_l(S, t$var, t$cut, s)) + lf_sum_leaves(S, f, t$r, lf_rows_r(S, t$var, t$cut, s))
}
lf_target <- function(S, ncut, s, t) lf_prior(S, t, lf_box_root(ncut), 0) * lf_lik(S, t, s)
lf_num_grow <- function(S, t, b, d) {
  if (t$leaf) return(as.integer(lf_growable(S, b, d)))
  lf_num_grow(S, t$l, lf_box_left(b, t$var, t$cut), d + 1) + lf_num_grow(S, t$r, lf_box_right(b, t$var, t$cut), d + 1)
}
lf_is_nog <- function(t) !t$leaf && t$l$leaf && t$r$leaf
lf_num_nog <- function(t) if (t$leaf) 0L else lf_is_nog(t) + lf_num_nog(t$l) + lf_num_nog(t$r)
# paths: logical vectors, TRUE = left
lf_sub_at <- function(t, path) { for (s in path) t <- if (s) t$l else t$r; t }
lf_replace_at <- function(t, path, u) {
  if (!length(path)) return(u)
  if (path[1L]) t$l <- lf_replace_at(t$l, path[-1L], u) else t$r <- lf_replace_at(t$r, path[-1L], u)
  t
}
lf_parent_nog <- function(t, path) length(path) > 0 && lf_is_nog(lf_sub_at(t, path[-length(path)]))
# RR/Bart/Moves.lean
lf_split_w <- function(S, b, d, s, var, cut)
  lf_leaf_prior(S, lf_box_left(b, var, cut), d + 1) * lf_leaf_prior(S, lf_box_right(b, var, cut), d + 1) *
    (S$m(lf_rows_l(S, var, cut, s)) * S$m(lf_rows_r(S, var, cut, s)))
lf_size_ok <- function(S, min.leaf, s, var, cut)
  min.leaf <= length(lf_rows_l(S, var, cut, s)) && min.leaf <= length(lf_rows_r(S, var, cut, s))
lf_cut_w <- function(S, min.leaf, b, d, s, var, cut)
  if (lf_size_ok(S, min.leaf, s, var, cut)) lf_split_w(S, b, d, s, var, cut) else 0
lf_cuts_of <- function(b, var) if (lf_ncuts(b, var) > 0) seq.int(b$lo[var + 1L], b$hi[var + 1L] - 1L) else integer(0)
lf_cut_sum <- function(S, min.leaf, b, d, s, var)
  sum(vapply(lf_cuts_of(b, var), function(c) lf_cut_w(S, min.leaf, b, d, s, var, c), 0))
lf_p_fwd <- function(p.grow, t) if (lf_num_nog(t) == 0) 1 else p.grow
lf_grow_ratio <- function(p.prune, p.fwd, nG, nWnew, qd, W, mP) p.prune / nWnew / p.fwd * nG * (qd / (1 - qd)) * (W / mP)
lf_prune_ratio <- function(p.rev, p.prune, nGnew, nW, qd, W, mP) p.rev / nGnew / p.prune * nW * ((1 - qd) / qd) * (mP / W)
lf_switch_ratio <- function(S1, C1, S2, C2) (S2 / C2) / (S1 / C1)
lf_change_ratio <- function(W, W2) W2 / W
# the prior factor of a child as the code computes it (leafPrior_left, leafPrior_right)
lf_leaf_prior_code <- function(S, b, d, used_up)
  if (d + 1 < S$max.depth) (if (used_up) (if (1 < lf_navail(S$p, b)) 1 - S$q(d + 1) else 1) else 1 - S$q(d + 1)) else 1

# ---- helpers of the tests (not in the Lean) ------------------------------------------
leaf <- function(mu = NA_real_) list(leaf = TRUE, mu = mu)
node <- function(var, cut, l = leaf(), r = leaf()) list(leaf = FALSE, var = var, cut = cut, l = l, r = r)
# stored form of a tree (BartStore): preorder, var * 256 + cut for a split, -1 for a leaf
decode <- function(code, mu = NULL, right = NULL) {
  pos <- 0L
  rec <- function() {
    pos <<- pos + 1L
    at <- pos
    if (code[at] < 0L) return(leaf(if (is.null(mu)) NA_real_ else mu[at]))
    l <- rec()
    if (!is.null(right) && right[at] != pos + 1L) stop("`right` does not point at the right child")
    r <- rec()
    node(code[at] %/% 256L, code[at] %% 256L, l, r)
  }
  t <- rec()
  if (pos != length(code)) stop("stored tree has trailing nodes")
  t
}
encode <- function(t) if (t$leaf) -1L else c(as.integer(t$var * 256L + t$cut), encode(t$l), encode(t$r))
key_of <- function(t) paste(encode(t), collapse = ",")
# every node of a tree with what the moves need to know about it
nodes_of <- function(S, t, b, d, s, path = logical(0)) {
  here <- list(list(path = path, box = b, d = d, rows = s, leaf = t$leaf, nog = lf_is_nog(t),
                    var = if (t$leaf) NA else t$var, cut = if (t$leaf) NA else t$cut))
  if (t$leaf) return(here)
  c(here, nodes_of(S, t$l, lf_box_left(b, t$var, t$cut), d + 1, lf_rows_l(S, t$var, t$cut, s), c(path, TRUE)),
    nodes_of(S, t$r, lf_box_right(b, t$var, t$cut), d + 1, lf_rows_r(S, t$var, t$cut, s), c(path, FALSE)))
}
avail_of <- function(S, b) which(b$lo[seq_len(S$p)] < b$hi[seq_len(S$p)]) - 1L

# One step of the sampler on a single tree as the Lean describes it: the distribution of
# the next tree, a named vector over tree keys. `scored`: likelihood proposals.
step_dist <- function(S, cfg, ncut, s0, t, scored) {
  out <- numeric(0)
  add <- function(tr, pr) { k <- key_of(tr); out[k] <<- (if (is.na(out[k])) 0 else out[k]) + pr }
  nd <- nodes_of(S, t, lf_box_root(ncut), 0, s0)
  grow <- Filter(function(z) z$leaf && lf_growable(S, z$box, z$d), nd)
  nogs <- Filter(function(z) z$nog, nd)
  nG <- length(grow); nW <- length(nogs)
  stopifnot(nG == lf_num_grow(S, t, lf_box_root(ncut), 0), nW == lf_num_nog(t))
  pm <- if (nW == 0) c(grow = 1, prune = 0, cut = 0, other = 0)
        else c(grow = cfg$p.grow, prune = cfg$p.prune, cut = if (scored) cfg$p.cut else 0,
               other = 1 - cfg$p.grow - cfg$p.prune - (if (scored) cfg$p.cut else 0))
  mk <- function(z, var, cut) lf_replace_at(t, z$path, node(var, cut))
  wts <- function(z, var) vapply(lf_cuts_of(z$box, var), function(c) lf_cut_w(S, cfg$min.leaf, z$box, z$d, z$rows, var, c), 0)
  # grow
  if (nG == 0) add(t, pm[["grow"]])
  for (z in grow) for (var in avail_of(S, z$box)) {
    pr <- pm[["grow"]] / nG / lf_navail(S$p, z$box)
    cuts <- lf_cuts_of(z$box, var)
    if (!scored) {
      for (c in cuts) {
        p1 <- pr / length(cuts)
        if (!lf_size_ok(S, cfg$min.leaf, z$rows, var, c)) { add(t, p1); next }
        t2 <- mk(z, var, c)
        a <- lf_grow_ratio(cfg$p.prune, lf_p_fwd(cfg$p.grow, t), nG, lf_num_nog(t2), S$q(z$d),
                           lf_split_w(S, z$box, z$d, z$rows, var, c), S$m(z$rows))
        add(t2, p1 * min(1, a)); add(t, p1 * (1 - min(1, a)))
      }
    } else {
      w <- wts(z, var)
      if (sum(w) <= 0) { add(t, pr); next }
      # the ratio does not depend on the cut drawn; nW of the grown tree neither
      a <- lf_grow_ratio(cfg$p.prune, lf_p_fwd(cfg$p.grow, t), nG, lf_num_nog(mk(z, var, cuts[1L])), S$q(z$d),
                         sum(w) / length(cuts), S$m(z$rows))
      for (i in seq_along(cuts)) if (w[i] > 0) add(mk(z, var, cuts[i]), pr * min(1, a) * w[i] / sum(w))
      add(t, pr * (1 - min(1, a)))
    }
  }
  for (z in nogs) {
    t0 <- lf_replace_at(t, z$path, leaf())
    # prune, with the counts as the code computes them
    gl <- lf_growable(S, lf_box_left(z$box, z$var, z$cut), z$d + 1)
    gr <- lf_growable(S, lf_box_right(z$box, z$var, z$cut), z$d + 1)
    W <- if (scored) sum(wts(z, z$var)) / lf_ncuts(z$box, z$var) else lf_split_w(S, z$box, z$d, z$rows, z$var, z$cut)
    a <- lf_prune_ratio(if (length(z$path) == 0) 1 else cfg$p.grow, cfg$p.prune, nG - gl - gr + 1, nW, S$q(z$d), W, S$m(z$rows))
    add(t0, pm[["prune"]] / nW * min(1, a)); add(t, pm[["prune"]] / nW * (1 - min(1, a)))
    redraw <- function(pr) { w <- wts(z, z$var); cuts <- lf_cuts_of(z$box, z$var)
      for (i in seq_along(cuts)) if (w[i] > 0) add(mk(z, z$var, cuts[i]), pr * w[i] / sum(w)) }
    if (scored) {
      redraw(pm[["cut"]] / nW)                                   # cut: a Gibbs step
      for (v2 in avail_of(S, z$box)) {                           # switch
        pr <- pm[["other"]] / nW / lf_navail(S$p, z$box)
        if (v2 == z$var) { redraw(pr); next }
        w1 <- wts(z, z$var); w2 <- wts(z, v2); c2 <- lf_cuts_of(z$box, v2)
        if (sum(w2) <= 0) { add(t, pr); next }
        a <- lf_switch_ratio(sum(w1), lf_ncuts(z$box, z$var), sum(w2), lf_ncuts(z$box, v2))
        for (i in seq_along(c2)) if (w2[i] > 0) add(mk(z, v2, c2[i]), pr * min(1, a) * w2[i] / sum(w2))
        add(t, pr * (1 - min(1, a)))
      }
    } else {
      for (var in avail_of(S, z$box)) for (c in lf_cuts_of(z$box, var)) {   # change
        pr <- pm[["other"]] / nW / lf_navail(S$p, z$box) / lf_ncuts(z$box, var)
        if (!lf_size_ok(S, cfg$min.leaf, z$rows, var, c)) { add(t, pr); next }
        a <- lf_change_ratio(lf_split_w(S, z$box, z$d, z$rows, z$var, z$cut), lf_split_w(S, z$box, z$d, z$rows, var, c))
        add(mk(z, var, c), pr * min(1, a)); add(t, pr * (1 - min(1, a)))
      }
    }
  }
  out
}

# the setup of a tiny problem `g` (exT, exU), with weights `w` (the golden numbers have w = 1)
ex_setup <- function(g, w = rep(1, 8)) {
  list(q = function(d) g$base * (1 + d)^(-g$power), p = 2L, max.depth = g$max.depth, x = g$xb,
       m = function(s) lf_marg(g$s2, g$tau, lf_sw(w, s), lf_sr(w, g$ys, s)))
}
ex_trees <- function(g) lapply(g$trees, function(d) decode(d$code))
ex_cfg <- function(g) list(p.grow = g$p.grow, p.prune = g$p.prune, p.cut = 0.35, min.leaf = g$min.leaf)
ex_kernel <- function(g, S, scored) {
  trees <- ex_trees(g)
  keys <- vapply(trees, key_of, "")
  P <- matrix(0, length(keys), length(keys), dimnames = list(keys, keys))
  for (i in seq_along(trees)) {
    d <- step_dist(S, ex_cfg(g), g$ncut, 1:8, trees[[i]], scored)
    stopifnot(all(names(d) %in% keys))
    P[i, names(d)] <- d
  }
  P
}
ex_target <- function(g, S) {
  tg <- vapply(ex_trees(g), function(t) lf_target(S, g$ncut, 1:8, t), 0)
  tg / sum(tg)
}
# integrated autocorrelation time of a series of draws, for the error of its mean
iat <- function(v) max(1, 1 + 2 * sum(stats::acf(v, lag.max = 30L, plot = FALSE)$acf[-1L]))

# ---- 1. the worked examples ------------------------------------------------------------
test_that("the R copies reproduce the leaf, split and scaling examples of Golden.lean", {
  e <- G$exL; s <- seq_along(e$w)
  expect_equal(c(lf_sw(e$w, s), lf_sr(e$w, e$r, s), lf_srr(e$w, e$r, s)), c(e$sw, e$sr, e$srr), tolerance = 1e-14)
  expect_equal(lf_mu_mean(e$s2, e$tau, e$sw, e$sr), e$mean, tolerance = 1e-14)
  expect_equal(lf_mu_var(e$s2, e$tau, e$sw), e$var, tolerance = 1e-14)
  expect_equal(lf_ml_pre(e$s2, e$tau, e$sw), e$pre, tolerance = 1e-14)
  expect_equal(lf_ml_exp(e$s2, e$tau, e$sw, e$sr), e$ex, tolerance = 1e-14)
  expect_equal(lf_quad(e$s2, e$tau, e$w, e$r, s, e$mu0), e$quad, tolerance = 1e-14)
  # complete_square, and the code's logm against sqrt(pre) * exp(ex)
  expect_equal((e$mu0 - e$mean)^2 / e$var + e$srr / e$s2 - 2 * e$ex, e$quad, tolerance = 1e-14)
  expect_equal(lf_logm(e$sw, e$sr, e$s2, e$tau), 0.5 * log(e$pre) + e$ex, tolerance = 1e-14)
  expect_equal(lf_logm(e$sw, e$sr, e$s2, e$tau), log(lf_marg(e$s2, e$tau, e$sw, e$sr)), tolerance = 1e-14)
  # the textbook forms (muVar_eq_inv_precision, muMean_eq_precision_form)
  expect_equal(e$var, 1 / (e$sw / e$s2 + 1 / e$tau), tolerance = 1e-14)
  expect_equal(e$mean, (e$sr / e$s2) / (e$sw / e$s2 + 1 / e$tau), tolerance = 1e-14)
  # the conditional mean maximises the joint density (quad_min)
  mus <- e$mean + c(-1, -0.1, 0.1, 1)
  expect_true(all(vapply(mus, function(m) lf_quad(e$s2, e$tau, e$w, e$r, s, m), 0) >
                    lf_quad(e$s2, e$tau, e$w, e$r, s, e$mean)))

  e <- G$exP; one <- rep(1, length(e$r))
  L <- which(e$bins <= e$cut); R <- which(!(e$bins <= e$cut))
  expect_equal(c(lf_sw(one, L), lf_sr(one, e$r, L), lf_sw(one, R), lf_sr(one, e$r, R)), c(e$swL, e$srL, e$swR, e$srR), tolerance = 1e-14)
  expect_equal(c(lf_mu_mean(e$s2, e$tau, e$swL, e$srL), lf_mu_var(e$s2, e$tau, e$swL),
                 lf_mu_mean(e$s2, e$tau, e$swR, e$srR), lf_mu_var(e$s2, e$tau, e$swR)),
               c(e$meanL, e$varL, e$meanR, e$varR), tolerance = 1e-14)
  expect_equal(lf_split_pre(e$s2, e$tau, e$swL, e$swR), e$pre, tolerance = 1e-14)
  expect_equal(lf_split_exp(e$s2, e$tau, e$swL, e$srL, e$swR, e$srR), e$ex, tolerance = 1e-13)
  # log_split_ratio: the likelihood part of the code's grow ratio
  la <- lf_logm(e$swL, e$srL, e$s2, e$tau) + lf_logm(e$swR, e$srR, e$s2, e$tau) -
    lf_logm(e$swL + e$swR, e$srL + e$srR, e$s2, e$tau)
  expect_equal(la, 0.5 * log(e$pre) + e$ex, tolerance = 1e-13)
  # cut_weight_eq: the weight of a cut as BartCuts::score computes it
  dl <- e$s2 + e$tau * e$swL; dr <- e$s2 + e$tau * e$swR
  wt <- e$s2 * sqrt(1 / (dl * dr)) * exp(0.5 * e$tau / e$s2 * (e$srL^2 * dr + e$srR^2 * dl) * (1 / (dl * dr)))
  expect_equal(wt, lf_marg(e$s2, e$tau, e$swL, e$srL) * lf_marg(e$s2, e$tau, e$swR, e$srR), tolerance = 1e-13)

  e <- G$exS
  expect_equal(c(lf_y_scale(min(e$y), max(e$y)), lf_y_shift(min(e$y), max(e$y))), c(e$scale, e$shift))
  expect_equal(lf_to_scaled(e$shift, e$scale, e$y), e$ys, tolerance = 1e-15)
  expect_equal(lf_from_scaled(e$shift, e$scale, e$ys), e$y, tolerance = 1e-15)
  y2 <- e$a * e$y + e$b
  expect_equal(c(lf_y_scale(min(y2), max(y2)), lf_y_shift(min(y2), max(y2))), c(e$scale2, e$shift2))
  expect_equal(lf_to_scaled(e$shift2, e$scale2, y2), e$ys, tolerance = 1e-15)
  expect_equal(range(e$ys), c(-0.5, 0.5))
  expect_equal(c(lf_leaf_var(1 / 2, 2, 200), lf_leaf_var(3, 2, 200)), c(e$tau_gaussian, e$tau_binomial), tolerance = 1e-15)
  expect_equal(lf_leaf_var(1 / 2, 2, 200), (0.5 / (2 * sqrt(200)))^2, tolerance = 1e-14)   # the code's expression
  expect_equal(lf_post_scale(e$nu, e$lambda, length(e$y), e$sse), e$post_scale, tolerance = 1e-15)
  expect_equal(lf_draw_s2(e$nu, e$lambda, e$sse, e$chi), e$draw, tolerance = 1e-15)
  expect_equal(e$draw, (e$nu + length(e$y)) * e$post_scale / e$chi, tolerance = 1e-15)       # drawS2_eq
  # sigma_conjugate
  xs <- c(0.05, 0.3, 2)
  expect_equal(lf_sic_kernel(e$nu, e$lambda, xs) * lf_lik_kernel(5, e$sse, xs),
               lf_sic_kernel(e$nu + 5, e$post_scale, xs), tolerance = 1e-13)
  # the package uses this scale and shift
  fit <- bart(cbind(seq_along(e$y)), e$y, n.trees = 3, n.samples = 5, n.burn = 0, seed = 1, nthreads = 1)
  expect_identical(c(fit$scale, fit$shift), c(e$scale, e$shift))
  fitc <- bart(cbind(seq_len(5)), rep(2, 5), n.trees = 3, n.samples = 5, n.burn = 0, seed = 1, nthreads = 1)
  expect_identical(c(fitc$scale, fitc$shift), c(lf_y_scale(2, 2), lf_y_shift(2, 2)))          # constant response
})

test_that("the R copies reproduce every tree of the tiny problems exT and exU", {
  one <- rep(1, 8)
  for (g in list(G$exT, G$exU)) {
    S <- ex_setup(g); root <- lf_box_root(g$ncut)
    Spre <- S; Spre$m <- function(s) lf_ml_pre(g$s2, g$tau, lf_sw(one, s))
    ex <- function(s) lf_ml_exp(g$s2, g$tau, lf_sw(one, s), lf_sr(one, g$ys, s))
    expect_equal(g$tau, lf_leaf_var(1 / 2, 2, 1))
    for (d in g$trees) {
      t <- decode(d$code)
      expect_identical(encode(t), d$code)
      expect_equal(lf_prior(S, t, root, 0), d$prior, tolerance = 1e-13)
      expect_equal(lf_lik(Spre, t, 1:8), d$likpre, tolerance = 1e-13)
      expect_equal(lf_sum_leaves(S, ex, t, 1:8), d$likexp, tolerance = 1e-13)
      expect_identical(c(lf_num_grow(S, t, root, 0), lf_num_nog(t)), c(d$nG, d$nW))
      # gauss_lik_eq: the likelihood is sqrt(prefactor) * exp(exponent)
      expect_equal(lf_lik(S, t, 1:8), sqrt(d$likpre) * exp(d$likexp), tolerance = 1e-13)
    }
  }
  g <- G$exT
  S <- ex_setup(g); root <- lf_box_root(g$ncut)
  Spre <- S; Spre$m <- function(s) lf_ml_pre(g$s2, g$tau, lf_sw(one, s))
  S1 <- S; S1$m <- function(s) 1
  ex <- function(s) lf_ml_exp(g$s2, g$tau, lf_sw(one, s), lf_sr(one, g$ys, s))
  rc <- g$root_cuts
  expect_identical(vapply(0:2, function(c) lf_size_ok(S, g$min.leaf, 1:8, 0L, c), NA), rc$ok)
  expect_equal(vapply(0:2, function(c) lf_cut_w(S1, g$min.leaf, root, 0, 1:8, 0L, c), 0), rc$prior, tolerance = 1e-13)
  expect_equal(vapply(0:2, function(c) lf_cut_w(Spre, g$min.leaf, root, 0, 1:8, 0L, c), 0), rc$w, tolerance = 1e-13)
  expect_equal(vapply(0:2, function(c) ex(lf_rows_l(S, 0L, c, 1:8)) + ex(lf_rows_r(S, 0L, c, 1:8)), 0), rc$ex, tolerance = 1e-13)
  for (gr in g$grows) {
    t <- decode(gr$code); t2 <- lf_replace_at(t, gr$path, node(gr$var, gr$cut))
    expect_identical(encode(t2), gr$code2)
    nd <- Filter(function(z) identical(z$path, gr$path), nodes_of(S, t, root, 0, 1:8))[[1L]]
    rat <- lf_grow_ratio(g$p.prune, lf_p_fwd(g$p.grow, t), lf_num_grow(S, t, root, 0), lf_num_nog(t2), S$q(nd$d),
                         lf_split_w(S1, nd$box, nd$d, nd$rows, gr$var, gr$cut), 1)
    expect_equal(rat, gr$rat, tolerance = 1e-13)
    L <- lf_rows_l(S, gr$var, gr$cut, nd$rows); R <- lf_rows_r(S, gr$var, gr$cut, nd$rows)
    expect_equal(lf_split_pre(g$s2, g$tau, length(L), length(R)), gr$pre, tolerance = 1e-13)
    expect_equal(ex(L) + ex(R) - ex(nd$rows), gr$ex, tolerance = 1e-12)
    # the whole ratio: rational part x sqrt(pre) x exp(ex); the prune is its reciprocal
    a <- lf_grow_ratio(g$p.prune, lf_p_fwd(g$p.grow, t), lf_num_grow(S, t, root, 0), lf_num_nog(t2), S$q(nd$d),
                       lf_split_w(S, nd$box, nd$d, nd$rows, gr$var, gr$cut), S$m(nd$rows))
    expect_equal(a, gr$rat * sqrt(gr$pre) * exp(gr$ex), tolerance = 1e-12)
    expect_equal(gr$prune, 1 / gr$rat, tolerance = 1e-13)
  }
})

# ---- 2. the moves ------------------------------------------------------------------------
test_that("the counts and prior factors of a move are the code's formulas (numNog_grow, numGrow_grow, navail_left)", {
  for (g in list(G$exT, G$exU)) {
  S <- ex_setup(g); root <- lf_box_root(g$ncut)
  for (t in ex_trees(g)) for (z in nodes_of(S, t, root, 0, 1:8)) {
    if (z$leaf && lf_growable(S, z$box, z$d)) for (var in avail_of(S, z$box)) for (c in lf_cuts_of(z$box, var)) {
      t2 <- lf_replace_at(t, z$path, node(var, c))
      # nW_new = nW + 1 - [the parent is a parent of two leaves]
      expect_identical(lf_num_nog(t2), lf_num_nog(t) + 1L - lf_parent_nog(t, z$path))
      bl <- lf_box_left(z$box, var, c); br <- lf_box_right(z$box, var, c)
      # nG_new of the prune that undoes the grow
      expect_identical(lf_num_grow(S, t, root, 0),
                       lf_num_grow(S, t2, root, 0) - lf_growable(S, bl, z$d + 1) - lf_growable(S, br, z$d + 1) + 1L)
      # nav_l, nav_r and the prior that a child stays a leaf
      expect_identical(lf_navail(S$p, bl), lf_navail(S$p, z$box) - (c == z$box$lo[var + 1L]))
      expect_identical(lf_navail(S$p, br), lf_navail(S$p, z$box) - (c + 1L == z$box$hi[var + 1L]))
      expect_identical(lf_leaf_prior(S, bl, z$d + 1), lf_leaf_prior_code(S, z$box, z$d, c == z$box$lo[var + 1L]))
      expect_identical(lf_leaf_prior(S, br, z$d + 1), lf_leaf_prior_code(S, z$box, z$d, c + 1L == z$box$hi[var + 1L]))
      # root only exactly when the path is empty
      expect_identical(lf_num_nog(t) == 0, length(z$path) == 0L)
    }
  }
  }
})

test_that("the chain the Lean ratios define satisfies detailed balance for the target (both proposals, weights)", {
  for (g in list(G$exT, G$exU)) for (w in list(rep(1, 8), c(1, 2, 1, 1 / 2, 2, 1, 3, 1))) {
    S <- ex_setup(g, w)
    pi <- ex_target(g, S)
    for (scored in c(FALSE, TRUE)) {
      P <- ex_kernel(g, S, scored)
      expect_equal(unname(rowSums(P)), rep(1, nrow(P)), tolerance = 1e-13)
      flow <- pi * P                                   # flow[i, j] = pi_i P_ij
      expect_lt(max(abs(flow - t(flow))), 1e-15)      # detailed_balance
      expect_equal(as.numeric(pi %*% P), pi, tolerance = 1e-13)
      # every tree can be reached and left
      expect_true(all(rowSums(P > 0) > 1))
    }
    # the target is the true posterior up to a constant: prior x prod sqrt(pre) exp(ex)
    if (all(w == 1)) {
      tg <- vapply(g$trees, function(d) d$prior * sqrt(d$likpre) * exp(d$likexp), 0)
      expect_equal(ex_target(g, S), tg / sum(tg), tolerance = 1e-12)
    }
  }
})

# The C++ sampler on a tiny problem. One tree, so a sweep is one move; sigdf is so large
# that sigma stays at sigest (to 1e-4), and the stored trees are a Markov chain on the
# trees of the example.
ex_fit <- function(g, scored, w = NULL, n = 150000L, seed = 11L) {
  x <- g$xb + 0
  colnames(x) <- c("a", "b")
  bart(x, g$ys + 0.5, n.trees = 1L, n.samples = n, n.burn = 0L, k = 2, base = g$base, power = g$power,
       max.depth = g$max.depth, min.leaf = g$min.leaf, sigest = sqrt(g$s2), sigdf = 1e10, sigquant = 0.5,
       proposal = if (scored) "likelihood" else "uniform", weights = w, seed = seed, nthreads = 1L)
}
fit_keys <- function(fit) {
  ts <- fit$trees$tree_start
  nn <- diff(ts)
  unname(vapply(split(fit$trees$code, rep.int(seq_along(nn), nn)), paste, "", collapse = ","))
}

test_that("the C++ sampler follows that chain: transition and visit frequencies, leaf values", {
  wts <- c(1, 2, 1, 1 / 2, 2, 1, 3, 1)
  for (cs in list(list(g = G$exT, w = NULL, cells = 60), list(g = G$exT, w = wts, cells = 60),
                  list(g = G$exU, w = NULL, cells = 20)))
  for (scored in c(FALSE, TRUE)) {
    g <- cs$g; w <- cs$w
    lab <- sprintf("%d trees, scored = %s, weights = %s", length(g$trees), scored, !is.null(w))
    ww <- if (is.null(w)) rep(1, 8) else w
    S <- ex_setup(g, ww)
    P <- ex_kernel(g, S, scored); pi <- ex_target(g, S); keys <- rownames(P)
    fit <- ex_fit(g, scored, w)
    expect_equal(c(fit$scale, fit$shift), c(1, 0.5))
    expect_lt(max(abs(fit$sigma^2 / g$s2 - 1)), 1e-3)          # sigma is (all but) fixed
    k <- fit_keys(fit)
    expect_true(all(k %in% keys), info = lab)                  # only trees with min.leaf rows per leaf
    st <- match(k, keys)
    N <- length(st)
    # transitions: the chain starts from the single leaf
    from <- c(match("-1", keys), st[-N])
    cnt <- table(factor(from, seq_along(keys)), factor(st, seq_along(keys)))
    ni <- rowSums(cnt)
    expect_true(all(cnt[P == 0] == 0), info = lab)             # no move the Lean chain cannot make
    E <- ni * P
    big <- E >= 25 & P < 1
    z <- (cnt[big] - E[big]) / sqrt((ni * P * (1 - P))[big])
    expect_gt(sum(big), cs$cells)
    expect_lt(max(abs(z)), 5)
    expect_lt(abs(mean(z^2) - 1), 0.5)                         # z is close to standard normal
    # visits: the exact asymptotic variance of a visit frequency from the kernel
    Z <- solve(diag(length(pi)) - P + matrix(pi, length(pi), length(pi), byrow = TRUE))
    v <- 2 * pi * diag(Z) - pi - pi^2
    zf <- (tabulate(st, length(pi)) / N - pi) / sqrt(v / N)
    expect_lt(max(abs(zf)), 5)
    # leaf values: N(muMean, muVar) given the residual variance (bart_draw_mu)
    ts <- fit$trees$tree_start
    zs <- numeric(0)
    for (j in which(tabulate(st, length(keys)) > 0)) {
      tj <- decode(g$trees[[j]]$code)
      lv <- Filter(function(q) q$leaf, nodes_of(S, tj, lf_box_root(g$ncut), 0, 1:8))
      pos <- which(g$trees[[j]]$code < 0)                       # the leaves, in the order of `lv`
      dj <- which(st == j)
      for (l in seq_along(lv)) {
        mu <- fit$trees$mu[ts[dj] + pos[l]]
        sw <- lf_sw(ww, lv[[l]]$rows); sr <- lf_sr(ww, g$ys, lv[[l]]$rows)
        zs <- c(zs, (mu - lf_mu_mean(g$s2, g$tau, sw, sr)) / sqrt(lf_mu_var(g$s2, g$tau, sw)))
      }
    }
    M <- length(zs)
    expect_lt(abs(mean(zs)), 5 / sqrt(M))
    expect_lt(abs(mean(zs^2) - 1), 5 * sqrt(2 / M))
    expect_lt(abs(mean(abs(zs) < 1.959964) - 0.95), 5 * sqrt(0.95 * 0.05 / M))
  }
})

# ---- 3. sigma and the latent variable, with a tree that cannot change ---------------------
test_that("the draws of sigma and of the leaf value have the exact posterior (sigma_conjugate, joint_eq_marg_mul_posterior)", {
  # few rows and a large sigest, so that the prior of sigma matters
  y <- c(-0.92, 0.41, 1.52, -1.30, 1.39, 1.06)
  n <- length(y)
  w <- c(1, 2, 0.5, 1, 3, 1)
  x <- cbind(rep(1, n))                           # no cut point: every tree stays a single leaf
  for (wt in list(NULL, w)) {
    ww <- if (is.null(wt)) rep(1, n) else wt
    fit <- bart(x, y, n.trees = 1L, n.samples = 60000L, n.burn = 100L, sigest = 4, weights = wt,
                seed = 5L, nthreads = 1L)
    expect_true(all(fit$trees$code == -1L))
    sc <- lf_y_scale(min(y), max(y)); sh <- lf_y_shift(min(y), max(y))
    ys <- lf_to_scaled(sh, sc, y)
    tau <- lf_leaf_var(1 / 2, 2, 1)
    lam <- lf_lambda_of(4 / sc, stats::qchisq(1 - 0.9, 3), 3)
    SW <- lf_sw(ww, 1:n); SR <- lf_sr(ww, ys, 1:n); SRR <- lf_srr(ww, ys, 1:n)
    # density of s2 with the leaf value integrated out, up to a constant; integrals over
    # u = log(s2)
    dens <- function(s2) lf_sic_kernel(3, lam, s2) * lf_lik_kernel(n, SRR, s2) * lf_marg(s2, tau, SW, SR)
    # the same in logs (the kernels overflow for very small s2)
    ldens <- function(s2) -(3 / 2 + 1 + n / 2) * log(s2) - (3 * lam + SRR) / (2 * s2) +
      0.5 * log(lf_ml_pre(s2, tau, SW)) + lf_ml_exp(s2, tau, SW, SR)
    for (s2 in c(0.01, 0.05, 0.5)) expect_equal(exp(ldens(s2)), dens(s2), tolerance = 1e-10)
    l0 <- ldens(stats::optimize(ldens, c(1e-4, 10), maximum = TRUE)$maximum)
    dn <- function(u) exp(ldens(exp(u)) - l0 + u)
    int <- function(h, lo = -12, hi = 8) stats::integrate(h, lo, hi, rel.tol = 1e-10, subdivisions = 500L)$value
    c0 <- int(dn)
    ex <- function(f) int(function(u) dn(u) * f(exp(u))) / c0
    sig <- fit$sigma / sc
    M <- length(sig)
    for (f in list(sqrt, identity)) {
      m1 <- ex(f); sd1 <- sqrt(ex(function(u) f(u)^2) - m1^2)
      expect_lt(abs(mean(f(sig^2)) - m1), 5 * sd1 * sqrt(iat(f(sig^2)) / M))
    }
    # quantiles of sigma^2
    cdf <- function(lq) int(dn, hi = lq) / c0
    for (pr in c(0.1, 0.5, 0.9)) {
      lq <- stats::uniroot(function(q) cdf(q) - pr, c(-11, 7), tol = 1e-12)$root
      expect_lt(abs(mean(log(sig^2) <= lq) - pr), 0.012)
    }
    # the leaf value: its posterior mean is the mean of muMean over the posterior of s2
    mu_bar <- ex(function(u) lf_mu_mean(u, tau, SW, SR))
    mu_sd <- sqrt(ex(function(u) lf_mu_var(u, tau, SW) + lf_mu_mean(u, tau, SW, SR)^2) - mu_bar^2)
    expect_equal(fit$fitted.values, rep(fit$fitted.values[1L], n))
    expect_lt(abs((fit$fitted.values[1L] - sh) / sc - mu_bar), 5 * mu_sd * sqrt(iat(fit$trees$mu) / M))
    expect_equal(mean(fit$trees$mu), (fit$fitted.values[1L] - sh) / sc, tolerance = 1e-10)
  }
})

test_that("probit: the latent-variable sampler has the exact posterior of a single leaf", {
  y <- c(1, 1, 1, 0)                              # few rows, so that the prior of the leaf matters
  x <- cbind(rep(1, length(y)))
  for (off in c(0, 0.4)) {
    fit <- bart(x, y, family = "binomial", n.trees = 1L, n.samples = 40000L, n.burn = 200L, n.thin = 3L,
                offset = off, seed = 7L, nthreads = 1L)
    tau <- lf_leaf_var(3, 2, 1)
    n1 <- sum(y); n0 <- sum(1 - y)
    dn <- function(m) stats::pnorm(off + m)^n1 * stats::pnorm(-(off + m))^n0 * stats::dnorm(m, 0, sqrt(tau))
    c0 <- stats::integrate(dn, -Inf, Inf, rel.tol = 1e-10)$value
    ex <- function(f) stats::integrate(function(m) dn(m) * f(m), -Inf, Inf, rel.tol = 1e-10)$value / c0
    mu <- fit$trees$mu
    M <- length(mu)
    m1 <- ex(identity); s1 <- sqrt(ex(function(m) m^2) - m1^2)
    expect_lt(abs(mean(mu) - m1), 5 * s1 * sqrt(iat(mu) / M))
    expect_lt(abs(stats::sd(mu) / s1 - 1), 0.015)
    expect_lt(abs(fit$fitted.values[1L] - ex(function(m) stats::pnorm(off + m))), 0.004)
    expect_equal(fit$fitted.values[1L], mean(stats::pnorm(off + mu)), tolerance = 1e-10)
    expect_equal(fit$linear.predictors[1L], off + mean(mu), tolerance = 1e-10)
  }
  # latent_sign: the truncated draw puts the latent variable on the side of its response
  lf_latent <- function(y1, f, t) if (y1) f + t else f - t
  b <- -0.4
  for (f in c(-1, 0, 2)) for (t_above in c(1e-9, 0.3, 4)) {
    expect_gt(lf_latent(TRUE, f, (b - f) + t_above), b)
    expect_lt(lf_latent(FALSE, f, (f - b) + t_above), b)
  }
})

# ---- 4. stored trees and predictions of ordinary fits -------------------------------------
check_fit <- function(fit, x, xnew, min.leaf, max.depth) {
  tr <- fit$trees
  ts <- tr$tree_start
  nt <- fit$n.trees; nd <- fit$n.draws
  expect_identical(length(ts), nd * nt + 1L)
  cuts <- fit$cuts
  p <- ncol(x)
  ncut <- lengths(cuts)
  bins <- function(z) { b <- matrix(0L, nrow(z), p)
    for (j in seq_len(p)) b[, j] <- vapply(z[, j], function(v) lf_bin_of(cuts[[j]], v), 0L); b }
  xb <- bins(x); xnb <- bins(xnew)
  S <- list(p = p, max.depth = max.depth, x = xb)
  f_tr <- matrix(0, nd, nrow(x)); f_new <- matrix(0, nd, nrow(xnew))
  vc <- matrix(0L, nd, p)
  ok_rule <- TRUE; ok_leaf <- TRUE; ok_depth <- TRUE
  for (d in seq_len(nd)) {
    trees <- vector("list", nt)
    for (m in seq_len(nt)) {
      i <- (d - 1L) * nt + m
      idx <- (ts[i] + 1L):ts[i + 1L]
      t <- decode(tr$code[idx], tr$mu[idx], tr$right[idx] + 1L)
      trees[[m]] <- t
      for (z in nodes_of(S, t, lf_box_root(ncut), 0, seq_len(nrow(x)))) {
        if (z$leaf) ok_leaf <- ok_leaf && length(z$rows) >= min.leaf
        else {
          ok_rule <- ok_rule && lf_valid(p, z$box, z$var, z$cut)
          ok_depth <- ok_depth && z$d < max.depth
          vc[d, z$var + 1L] <- vc[d, z$var + 1L] + 1L
        }
      }
    }
    f_tr[d, ] <- apply(xb, 1L, function(r) lf_forest_fit(trees, r))
    f_new[d, ] <- apply(xnb, 1L, function(r) lf_forest_fit(trees, r))
  }
  expect_true(ok_rule)      # every rule uses a cut still available in its node
  expect_true(ok_leaf)      # MinLeafOK
  expect_true(ok_depth)
  expect_identical(unname(fit$varcount), vc)
  list(f_tr = f_tr, f_new = f_new)
}

test_that("stored trees satisfy the invariants and predictions are sums of stored leaf values", {
  set.seed(21)
  n <- 60L
  x <- cbind(round(runif(n), 1), sample(0:2, n, TRUE), rnorm(n))      # ties, few values, many values
  y <- 2 * x[, 1] + (x[, 2] == 1) + rnorm(n, sd = 0.3)
  w <- runif(n, 0.5, 2)
  # new rows: some exactly on a cut point, some outside the range
  xnew <- rbind(x[1:4, ], c(0.25, 0.5, 0), c(-1, 3, 5), c(0.35, 1.5, -5))
  for (cfg in list(list(prop = "uniform", w = NULL, ml = 1L, md = 20L, uq = FALSE),
                   list(prop = "likelihood", w = NULL, ml = 3L, md = 2L, uq = FALSE),
                   list(prop = "likelihood", w = w, ml = 1L, md = 20L, uq = TRUE),
                   list(prop = "uniform", w = w, ml = 5L, md = 3L, uq = FALSE))) {
    fit <- bart(x, y, n.trees = 6L, n.samples = 8L, n.burn = 30L, n.thin = 2L, numcut = 10L,
                usequants = cfg$uq, min.leaf = cfg$ml, max.depth = cfg$md, proposal = cfg$prop,
                weights = cfg$w, seed = 4L, nthreads = 1L)
    # the bins of the R code are the Lean's: the number of cut points strictly below
    for (j in 1:3) expect_identical(findInterval(xnew[, j], fit$cuts[[j]], left.open = TRUE),
                                    vapply(xnew[, j], function(v) lf_bin_of(fit$cuts[[j]], v), 0L))
    r <- check_fit(fit, x, xnew, cfg$ml, cfg$md)
    sc <- lf_y_scale(min(y), max(y)); sh <- lf_y_shift(min(y), max(y))
    expect_identical(c(fit$scale, fit$shift), c(sc, sh))
    expect_equal(predict(fit, xnew, type = "draws", nthreads = 1L), lf_from_scaled(sh, sc, r$f_new), tolerance = 1e-12)
    expect_equal(predict(fit, x, type = "draws", nthreads = 1L), lf_from_scaled(sh, sc, r$f_tr), tolerance = 1e-12)
    expect_equal(predict(fit, xnew, nthreads = 1L), colMeans(lf_from_scaled(sh, sc, r$f_new)), tolerance = 1e-12)
    expect_equal(fit$fitted.values, colMeans(lf_from_scaled(sh, sc, r$f_tr)), tolerance = 1e-10)   # postMean; ResidOK
    expect_true(all(fit$sigma > 0))
  }
  # binomial: no scaling; the draws are Phi(offset + sum of leaf values)
  yb <- as.numeric(y > median(y))
  for (prop in c("uniform", "likelihood")) {
    fit <- bart(x, yb, family = "binomial", n.trees = 5L, n.samples = 8L, n.burn = 30L, numcut = 10L,
                offset = 0.2, min.leaf = 2L, proposal = prop, seed = 4L, nthreads = 1L)
    r <- check_fit(fit, x, xnew, 2L, 20L)
    expect_identical(c(fit$scale, fit$shift), c(1, 0))
    expect_equal(predict(fit, xnew, type = "draws", nthreads = 1L), stats::pnorm(0.2 + r$f_new), tolerance = 1e-12)
    expect_equal(predict(fit, xnew, type = "link", nthreads = 1L), 0.2 + colMeans(r$f_new), tolerance = 1e-12)
    expect_equal(fit$fitted.values, colMeans(stats::pnorm(0.2 + r$f_tr)), tolerance = 1e-10)
    expect_equal(fit$linear.predictors, 0.2 + colMeans(r$f_tr), tolerance = 1e-10)
  }
})

# ---- 5. invariance ---------------------------------------------------------------------------
test_that("y -> a y + b with a > 0 gives the same chain (toScaled_affine, fromScaled_affine)", {
  set.seed(8)
  n <- 40L
  x <- cbind(runif(n), runif(n))
  y <- round(4 * x[, 1] + rnorm(n), 0) / 4        # multiples of 1/4: a y + b is exact below
  a <- 8; b <- -3
  for (prop in c("uniform", "likelihood")) {
    f1 <- bart(x, y, n.trees = 5L, n.samples = 20L, n.burn = 20L, sigest = 0.5, proposal = prop, seed = 2L, nthreads = 1L)
    f2 <- bart(x, a * y + b, n.trees = 5L, n.samples = 20L, n.burn = 20L, sigest = a * 0.5, proposal = prop, seed = 2L, nthreads = 1L)
    expect_identical(f2$trees$code, f1$trees$code)
    expect_equal(f2$trees$mu, f1$trees$mu, tolerance = 1e-12)      # the sampler sees the same numbers
    expect_equal(f2$fitted.values, a * f1$fitted.values + b, tolerance = 1e-12)
    expect_equal(f2$sigma, a * f1$sigma, tolerance = 1e-12)
    expect_equal(c(f2$scale, f2$shift), c(a * f1$scale, a * f1$shift + b))
  }
})

test_that("row order: a gaussian fit depends on the rows through leaf sums only; a probit fit does not", {
  # not a theorem of the Lean (which does not model the random stream): with the same seed
  # a gaussian chain is the same up to rounding when the rows are permuted, because every
  # draw depends on the rows through sums over leaves; the latent values of a probit fit
  # are drawn row by row, so that fit changes.
  set.seed(1)
  n <- 80L
  x <- cbind(runif(n), runif(n))
  y <- sin(4 * x[, 1]) + rnorm(n, sd = 0.3)
  o <- sample(n)
  f1 <- bart(x, y, n.trees = 10L, n.samples = 20L, n.burn = 0L, sigest = 0.3, seed = 1L, nthreads = 1L)
  f2 <- bart(x[o, ], y[o], n.trees = 10L, n.samples = 20L, n.burn = 0L, sigest = 0.3, seed = 1L, nthreads = 1L)
  expect_identical(f2$trees$code, f1$trees$code)
  expect_equal(f2$fitted.values, f1$fitted.values[o], tolerance = 1e-10)
  expect_equal(f2$sigma, f1$sigma, tolerance = 1e-10)
  yb <- as.numeric(y > 0)
  b1 <- bart(x, yb, family = "binomial", n.trees = 10L, n.samples = 20L, n.burn = 0L, seed = 1L, nthreads = 1L)
  b2 <- bart(x[o, ], yb[o], family = "binomial", n.trees = 10L, n.samples = 20L, n.burn = 0L, seed = 1L, nthreads = 1L)
  expect_gt(max(abs(b2$fitted.values - b1$fitted.values[o])), 1e-3)
})
