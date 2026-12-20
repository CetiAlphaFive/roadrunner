# Tests for bart(encoding = "native") (native categorical predictors).
# Quick part: contracts, identities, predict-time behaviour (about 10 s).
# Slow part (ARES_FULL_TESTS): acceptance simulations and sampler-correctness checks.

nv_fit <- function(d, y, ..., nt = 10, ns = 30, nb = 20, seed = 3, enc = "native")
  bart(d, y, n.trees = nt, n.samples = ns, n.burn = nb, nthreads = 1, seed = seed, encoding = enc, ...)
nv_rmse <- function(fit, te, mu) sqrt(mean((predict(fit, te, nthreads = 1) - mu)^2))
nv_tstat <- function(P1, P2) {
  w <- mean(c(apply(P1, 1, stats::var), apply(P2, 1, stats::var)))
  sqrt(mean((rowMeans(P1) - rowMeans(P2))^2)) / sqrt(w * (1 / ncol(P1) + 1 / ncol(P2)))
}
# grouping design: f on L levels, group effect, x1..x3 with mean 0.5 * x1
nv_group <- function(n, L, g, e, seed) {
  set.seed(seed); f <- factor(sample(L, n, TRUE), levels = 1:L)
  x <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
  gi <- g[as.integer(f)]; mu <- e[gi] + 0.5 * x[, 1]
  list(d = data.frame(x, f = f), g = gi, mu = mu, y = mu + stats::rnorm(n))
}
nv_A1 <- function(n, seed) nv_group(n, 12, rep(1:3, each = 4), c(2, 0, -2), seed)
nv_A2 <- function(n, seed) nv_group(n, 30, ceiling((1:30) / 6), c(-2, -1, 0, 1, 2), seed)
nv_mix <- function(n, L, seed, bin = FALSE, na = FALSE) {
  set.seed(seed); f <- factor(sample(L, n, TRUE), levels = 1:L); x <- stats::rnorm(n)
  mu <- seq(-1, 1, length = L)[sample(L)][as.integer(f)] + 0.5 * x
  y <- if (bin) as.numeric(mu + stats::rnorm(n) > 0) else mu + stats::rnorm(n)
  if (na) f[sample(n, round(n * .1))] <- NA
  list(d = data.frame(x = x, f = f), y = y)
}
# design D: 6 levels, 20% of rows have f missing completely at random and +2 in the mean
nv_D <- function(n, seed) {
  set.seed(seed); f <- factor(sample(6, n, TRUE), levels = 1:6); x <- stats::rnorm(n); na <- stats::runif(n) < 0.2
  mu <- c(0, 1, 2, 0, -1, 1)[as.integer(f)] + 0.5 * x + 2 * na
  fo <- f; fo[na] <- NA
  list(d = data.frame(x = x, f = fo), mu = mu, y = mu + stats::rnorm(n), f = f, na = na)
}

# ---------------------------------------------------------------- hook
test_that("hook: native is offered, onehot stays first, na.learn still offered", {
  ch <- eval(formals(roadrunner:::bart.default)$encoding)
  expect_true("native" %in% ch)
  expect_identical(ch[1], "onehot")
  expect_true("na.learn" %in% eval(formals(roadrunner:::bart.default)$na.action))
})

# ---------------------------------------------------------------- argument / error contracts
test_that("errors: encoding_spec, matrix newdata, formula terms, missing columns", {
  g <- nv_mix(150, 4, 9); d <- cbind(g$d, x2 = stats::rnorm(150)); d$y <- g$y
  expect_error(nv_fit(g$d, g$y, encoding_spec = list(f = "x")), "encoding_spec cannot be used")
  fit <- nv_fit(g$d, g$y)
  expect_error(predict(fit, as.matrix(g$d[1:3, ])), "newdata must be a data frame with the original columns")
  for (fm in c("y ~ f * x", "y ~ f:x"))
    expect_error(bart(stats::as.formula(fm), data = d, n.trees = 10, n.samples = 20, n.burn = 10, nthreads = 1, encoding = "native"),
                 "can enter the formula only as a main effect")
  fl <- bart(y ~ f + x + log(abs(x2) + 1), data = d, n.trees = 10, n.samples = 20, n.burn = 10, nthreads = 1, encoding = "native")
  expect_true(all(is.finite(predict(fl, d[1:5, ], nthreads = 1))))
  d3 <- cbind(g$d, x2 = d$x2); fit3 <- nv_fit(d3, g$y)
  expect_error(predict(fit3, d3[1:3, c("x", "f")]), "newdata is missing columns")
})

test_that("output contract: native element, one varcount column per data-frame column, varcount.na", {
  g <- nv_mix(300, 12, 10, na = TRUE)
  fit <- nv_fit(g$d, g$y, na.action = "na.learn", ns = 40)
  expect_false(is.null(fit$native))
  expect_identical(colnames(fit$varcount), names(g$d))
  expect_identical(fit$predictor_names, names(g$d))
  expect_equal(fit$p, ncol(g$d))
  expect_false(is.null(fit$varcount.na)); expect_equal(ncol(fit$varcount.na), 1L)
  expect_false(is.null(fit$mia))
  g2 <- nv_mix(300, 12, 10)
  fit2 <- nv_fit(g2$d, g2$y)
  p <- predict(fit2, g2$d[1:20, ], nthreads = 1)
  f <- tempfile(fileext = ".rds"); saveRDS(fit2, f); expect_identical(predict(readRDS(f), g2$d[1:20, ], nthreads = 1), p)
  unlink(f)
  kt <- nv_fit(g2$d, g2$y, keep.trees = FALSE)
  expect_error(predict(kt, g2$d[1:3, ]), "keep.trees = FALSE")
  # a matrix ignores encoding; a non-native fit gains no element
  X <- matrix(stats::rnorm(400), 100, 4)
  yy <- X[, 1] + stats::rnorm(100)
  expect_identical(nv_fit(X, yy)$fitted.values, nv_fit(X, yy, enc = "onehot")$fitted.values)
  expect_null(nv_fit(g2$d, g2$y, enc = "onehot")$native)
})

test_that("print and summary list the factor under its name", {
  g <- nv_mix(200, 5, 11)
  fit <- nv_fit(g$d, g$y)
  o <- capture.output(print(fit))
  expect_true(any(grepl("^\\s+f\\s", o)))
  expect_no_error(capture.output(print(summary(fit))))
})

# ---------------------------------------------------------------- identities (within build)
test_that("G1.14 a two-level factor, logical and two-valued character: native fit == onehot fit", {
  mk <- function(n, seed, na) { set.seed(seed)
    d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n), f2 = factor(sample(c("no", "yes"), n, TRUE)), lg = sample(c(TRUE, FALSE), n, TRUE),
                    ch = sample(c("aa", "bb"), n, TRUE), stringsAsFactors = FALSE)
    eta <- d$x1 + 0.5 * d$x2^2 + (d$f2 == "yes") + d$lg - 0.5 * (d$ch == "bb"); d$y <- eta + stats::rnorm(n); d$yb <- as.numeric(eta + stats::rnorm(n) > stats::median(eta))
    if (na) { d$f2[sample(n, 8)] <- NA; d$x1[sample(n, 8)] <- NA }; d }
  xc <- c("x1", "x2", "f2", "lg", "ch")
  for (na in c(FALSE, TRUE)) for (pr in c("uniform", "likelihood")) for (fam in c("y", "yb")) {
    d <- mk(150, 21, na); dn <- mk(30, 22, na); nal <- if (na) "na.learn" else "impute"
    fa <- nv_fit(d[xc], d[[fam]], enc = "onehot", proposal = pr, na.action = nal); fb <- nv_fit(d[xc], d[[fam]], proposal = pr, na.action = nal)
    lab <- paste(na, pr, fam)
    expect_identical(fa$fitted.values, fb$fitted.values, label = lab); expect_identical(fa$sigma, fb$sigma, label = lab)
    expect_identical(unname(fa$varcount), unname(fb$varcount), label = lab)
    for (k in intersect(c("code", "right", "mu", "tree_start", "mdir"), names(fa$trees))) expect_identical(fa$trees[[k]], fb$trees[[k]], label = paste(lab, k))
    expect_identical(predict(fa, dn[xc], nthreads = 1), predict(fb, dn[xc], nthreads = 1), label = lab)
  }
})

test_that("G1.15 an ordered factor is its level numbers", {
  for (pr in c("uniform", "likelihood")) {
    set.seed(31); n <- 150; fo <- factor(sample(8, n, TRUE), levels = 1:8, ordered = TRUE); x <- stats::rnorm(n); y <- 0.5 * as.integer(fo) + x + stats::rnorm(n)
    set.seed(32); fo2 <- factor(sample(8, 30, TRUE), levels = 1:8, ordered = TRUE); x2 <- stats::rnorm(30)
    fa <- nv_fit(data.frame(x = x, o = fo), y, proposal = pr); fb <- nv_fit(cbind(x = x, o = as.integer(fo)), y, enc = "onehot", proposal = pr)
    expect_identical(fa$fitted.values, fb$fitted.values); expect_identical(fa$sigma, fb$sigma); expect_identical(unname(fa$varcount), unname(fb$varcount))
    pa <- predict(fa, data.frame(x = x2, o = fo2), nthreads = 1)
    expect_identical(pa, predict(fb, cbind(x = x2, o = as.integer(fo2)), nthreads = 1)); expect_true(all(is.finite(pa)))
  }
})


# ---------------------------------------------------------------- G4.4 (amended): wrapper terms in formulas
test_that("G4.4 formula wrappers around a factor/character value are one native attribute", {
  mkw <- function(n, seed) { set.seed(seed)
    d <- data.frame(x = stats::rnorm(n), f = factor(sample(letters[1:5], n, TRUE)), h = factor(sample(c("p", "q", "r", "s"), n, TRUE)), k = sample(c(3L, 5L, 8L, 10L), n, TRUE))
    d$ch <- as.character(d$f); eta <- d$x + c(2, 0, -2, 1, 0)[as.integer(d$f)] + c(0, 1, 0, -1)[as.integer(d$h)]
    d$y <- eta + stats::rnorm(n); d$yb <- as.numeric(eta + stats::rnorm(n) > stats::median(eta)); d }
  D <- mkw(150, 1); N <- mkw(40, 2)
  fw <- function(term, d, resp, ...) bart(stats::as.formula(paste(resp, "~", term, "+ x + h")), data = d, n.trees = 8, n.samples = 20, n.burn = 10, nthreads = 1, seed = 4, encoding = "native", ...)
  W <- list(list("f", function(d) d$f), list("factor(f)", function(d) factor(d$f)), list("as.character(f)", function(d) factor(as.character(d$f))),
            list("I(f)", function(d) d$f), list("factor(k)", function(d) factor(d$k)), list("ch", function(d) factor(d$ch)))
  for (w in W) for (resp in c("y", "yb")) {
    nm <- paste(w[[1]], resp); ref <- D; ref$z <- w[[2]](D)
    a <- fw(w[[1]], D, resp, n.chains = 2); b <- fw("z", ref, resp, n.chains = 2)
    expect_identical(a$fitted.values, b$fitted.values, label = nm); expect_identical(a$sigma, b$sigma, label = nm)
    expect_equal(sum(a$native$cat), 2, label = nm)   # the wrapper term and h
    lv <- levels(ref$z); asz <- function(nd) { r <- nd; r$z <- factor(as.character(switch(w[[1]], "factor(k)" = nd$k, ch = nd$ch, nd$f)), levels = lv); r }
    sub <- N[as.character(N$f) %in% c("a", "c"), ]; reo <- N; reo$f <- factor(as.character(reo$f), levels = rev(levels(reo$f))); ext <- cbind(N, junk = 1, junk2 = "zz")
    for (nd in list(N, sub, N[1, ], reo, ext))
      expect_identical(predict(a, nd, nthreads = 1), predict(b, asz(nd), nthreads = 1), label = nm)
    U <- N[1:4, ]; U$f <- factor(c("Z", as.character(U$f[-1]))); U$ch[1] <- "Z"; U$k[1] <- 99L
    expect_error(predict(a, U, nthreads = 1), "not seen in training", label = nm)
    M <- N; M$f[c(2, 7)] <- NA; M$ch[c(2, 7)] <- NA; M$k[c(2, 7)] <- NA
    expect_identical(suppressWarnings(predict(a, M, nthreads = 1)), suppressWarnings(predict(b, asz(M), nthreads = 1)), label = nm)
  }
  # na.learn: NA in training and at predict time, compared with the bare reference
  Dn <- D; Dn$f[1:12] <- NA; ref <- Dn; ref$z <- Dn$f
  a <- suppressWarnings(fw("I(f)", Dn, "y", na.action = "na.learn")); b <- suppressWarnings(fw("z", ref, "y", na.action = "na.learn"))
  expect_identical(a$fitted.values, b$fitted.values)
  M <- N; M$f[3:4] <- NA; Mz <- M; Mz$z <- M$f
  expect_identical(predict(a, M, nthreads = 1), predict(b, Mz, nthreads = 1))
  # factor inside an interaction stays an error; numeric-valued transformations stay numeric
  for (fm in c("y ~ f:x", "y ~ f*x", "y ~ x + f %in% h", "y ~ factor(f):x", "y ~ I(f):x"))
    expect_error(bart(stats::as.formula(fm), data = D, n.trees = 5, n.samples = 10, n.burn = 5, nthreads = 1, encoding = "native"), "main effect", label = fm)
  fn <- bart(y ~ log(k) + I(x^2) + f, data = D, n.trees = 5, n.samples = 10, n.burn = 5, nthreads = 1, encoding = "native")
  expect_identical(fn$native$type, c("numeric", "numeric", "factor"))
})

# ---------------------------------------------------------------- G2-F unseen levels, character columns
test_that("G2.F unseen level, missing value at predict time, character columns", {
  A <- nv_A1(400, 101); fit <- nv_fit(A$d, A$y, nt = 10, ns = 40, nb = 20)
  nd <- A$d[1:6, ]; nd$f <- factor(c("Z", "Z", as.character(nd$f[3:6])))
  e <- tryCatch(predict(fit, nd), error = function(e) conditionMessage(e))
  expect_match(e, "not seen in training"); expect_match(e, "Z")
  # na.learn fit trained with factor NA: the NA row is finite, no warning
  D <- nv_D(400, 102); fd <- nv_fit(D$d, D$y, nt = 10, ns = 40, nb = 20, na.action = "na.learn")
  nd2 <- D$d[1:6, ]; nd2$f[1:2] <- NA
  expect_no_warning(p <- predict(fd, nd2, nthreads = 1)); expect_true(all(is.finite(p)))
  # na.learn fit without NA in f: finite, exactly one warning
  f0 <- nv_fit(A$d, A$y, nt = 10, ns = 40, nb = 20, na.action = "na.learn"); nd3 <- A$d[1:6, ]; nd3$f[1:2] <- NA
  w <- character(); p <- withCallingHandlers(predict(f0, nd3, nthreads = 1), warning = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleWarning") })
  expect_equal(length(w), 1L); expect_match(w, "had none in training"); expect_true(all(is.finite(p)))
  # character column == the factor made by factor()
  Ac <- A; Ac$d$f <- as.character(Ac$d$f); Af <- A; Af$d$f <- factor(as.character(Af$d$f))
  fc <- nv_fit(Ac$d, A$y, nt = 10, ns = 40, nb = 20); ff <- nv_fit(Af$d, A$y, nt = 10, ns = 40, nb = 20)
  expect_identical(fc$fitted.values, ff$fitted.values)
  expect_identical(predict(fc, Ac$d[1:10, ], nthreads = 1), predict(ff, Af$d[1:10, ], nthreads = 1))
  expect_identical(predict(fc, Af$d[1:10, ], nthreads = 1), predict(ff, Ac$d[1:10, ], nthreads = 1))
})

# ---------------------------------------------------------------- G3.1 predict == fitted
test_that("G3.1 predict on the training frame equals the fitted values; threads agree", {
  for (L in c(5, 12)) for (pr in c("uniform", "likelihood")) {
    g <- nv_mix(200, L, L); fit <- nv_fit(g$d, g$y, nt = 15, ns = 30, proposal = pr)
    p1 <- predict(fit, g$d, nthreads = 1)
    expect_lt(max(abs(p1 - fit$fitted.values)), 1e-9)
    expect_identical(p1, predict(fit, g$d, nthreads = 3))
  }
  g <- nv_mix(200, 12, 7, bin = TRUE, na = TRUE); fit <- nv_fit(g$d, g$y, nt = 15, ns = 30, na.action = "na.learn")
  expect_lt(max(abs(predict(fit, g$d, nthreads = 1) - fit$fitted.values)), 1e-9)
})

# ---------------------------------------------------------------- G3.7 level counts
test_that("G3.7 declared levels: unobserved level predicts, 256 levels error", {
  set.seed(71); n <- 300
  f4 <- factor(sample(3, n, TRUE), levels = 1:4); d <- data.frame(x = stats::rnorm(n), f = f4)
  fit <- nv_fit(d, stats::rnorm(n))
  p <- predict(fit, data.frame(x = 0, f = factor("4", levels = 1:4)), nthreads = 1); expect_true(is.finite(p))
  expect_error(predict(fit, data.frame(x = 0, f = factor("Q")), nthreads = 1), "not seen in training")
  n <- 800; g <- data.frame(x = stats::rnorm(n), f = factor(sample(256, n, TRUE), levels = 1:256))
  expect_error(nv_fit(g, stats::rnorm(n), nt = 3, ns = 10, nb = 5), "255")
})

# ================================================================ slow part
test_that("A1: a grouping effect on 12 levels, native vs onehot (reduced replications)", {
  skip_if_quick()
  R <- 6; res <- lapply(c(10, 50), function(nt) do.call(rbind, lapply(1:R, function(r) {
    tr <- nv_A1(400, 100 + r); te <- nv_A1(1000, 900 + r)
    fo <- bart(tr$d, tr$y, n.trees = nt, n.samples = 300, n.burn = 200, seed = r, nthreads = 1, encoding = "onehot")
    fn <- bart(tr$d, tr$y, n.trees = nt, n.samples = 300, n.burn = 200, seed = r, nthreads = 1, encoding = "native")
    vc <- fo$varcount
    data.frame(onehot = nv_rmse(fo, te$d, te$mu), native = nv_rmse(fn, te$d, te$mu),
               sp_onehot = mean(rowSums(vc[, !(colnames(vc) %in% paste0("x", 1:3))])), sp_native = mean(fn$varcount[, "f"])) })))
  lim <- c(0.92, 0.95); need <- ceiling(0.7 * R)
  for (i in 1:2) { d <- res[[i]]; ra <- mean(d$native / d$onehot)
    a <- ra <= lim[i] && sum(d$native < d$onehot) >= need
    b <- ra <= 1.03 && mean(d$sp_native) <= 0.5 * mean(d$sp_onehot)
    expect_true(a || b, label = sprintf("A1 nt=%d ratio %.3f better %d/%d", c(10, 50)[i], ra, sum(d$native < d$onehot), R)) }
})

test_that("B: where one-hot is adequate native is no worse beyond noise", {
  skip_if_quick()
  R <- 8; genB <- function(seed, n = 300) { set.seed(seed); f <- factor(sample(3, n, TRUE), levels = 1:3); x <- matrix(stats::rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
    mu <- c(0, 0, 1.5)[as.integer(f)] + 0.7 * x[, 1] - 0.5 * x[, 2]; list(d = data.frame(x, f = f), mu = mu, y = mu + stats::rnorm(n)) }
  for (nt in c(10, 50)) {
    ratio <- vapply(1:R, function(r) { tr <- genB(100 + r); te <- genB(900 + r, 1000)
      nv_rmse(bart(tr$d, tr$y, n.trees = nt, n.samples = 500, n.burn = 200, seed = r, nthreads = 1, encoding = "native"), te$d, te$mu) /
        nv_rmse(bart(tr$d, tr$y, n.trees = nt, n.samples = 500, n.burn = 200, seed = r, nthreads = 1, encoding = "onehot"), te$d, te$mu) }, 0)
    expect_lte(mean(ratio), 1.08); expect_lte(sum(ratio > 1.25), 1L)
  }
})

test_that("C: a factor is one attribute in the selection prior (noise outcome)", {
  skip_if_quick()
  share <- function(L, pr, r) { set.seed(100 + r); n <- 300; d <- data.frame(matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("z", 1:4))), f = factor(sample(L, n, TRUE), levels = 1:L))
    fit <- bart(d, stats::rnorm(n), n.trees = 20, n.samples = 400, n.burn = 200, seed = r, nthreads = 1, encoding = "native", proposal = pr); sum(fit$varcount[, "f"]) / sum(fit$varcount) }
  s20 <- vapply(1:4, function(r) share(20, "likelihood", r), 0); s6 <- vapply(1:4, function(r) share(6, "uniform", r), 0)
  expect_gte(mean(s20), 0.03); expect_lte(mean(s20), 0.40); expect_true(all(s20 <= 0.55))
  expect_gte(mean(s6), 0.05); expect_lte(mean(s6), 0.45)
})

test_that("D: a missing factor value under na.learn", {
  skip_if_quick()
  R <- 4; rr <- do.call(rbind, lapply(1:R, function(r) { tr <- nv_D(400, 100 + r); te <- nv_D(1000, 900 + r)
    w <- character(); fn <- withCallingHandlers(nv_fit(tr$d, tr$y, nt = 50, ns = 300, nb = 200, seed = r, na.action = "na.learn"), warning = function(m) { w <<- c(w, conditionMessage(m)); invokeRestart("muffleWarning") })
    fo <- nv_fit(tr$d, tr$y, nt = 50, ns = 300, nb = 200, seed = r, na.action = "na.learn", enc = "onehot"); fi <- suppressWarnings(nv_fit(tr$d, tr$y, nt = 50, ns = 300, nb = 200, seed = r))
    allna <- te$d; allna$f[] <- NA; p <- predict(fn, allna, nthreads = 1)
    data.frame(n = nv_rmse(fn, te$d, te$mu), o = nv_rmse(fo, te$d, te$mu), i = suppressWarnings(nv_rmse(fi, te$d, te$mu)), nw = length(w), fin = all(is.finite(p)),
               gap = abs(mean(p) - mean(c(0, 1, 2, 0, -1, 1)[as.integer(te$f)] + 0.5 * te$d$x + 2))) }))
  expect_lte(mean(rr$n), 1.10 * mean(rr$o)); expect_lte(mean(rr$n), 0.85 * mean(rr$i))
  expect_true(all(rr$nw == 0)); expect_true(all(rr$fin)); expect_true(all(rr$gap < 0.5))
})

test_that("G3.2 level recovery", {
  skip_if_quick()
  lv <- function(n, mu, sd, seed) { set.seed(seed); f <- factor(sample(length(mu), n, TRUE), levels = seq_along(mu)); list(d = data.frame(f = f), y = mu[as.integer(f)] + stats::rnorm(n, sd = sd)) }
  mu5 <- c(-1.5, -0.5, 0, 0.7, 1.8); set.seed(99); mu12 <- sample(seq(-2, 2, length = 12))
  for (pr in c("uniform", "likelihood")) { g <- lv(3000, mu5, 0.3, 11); fit <- nv_fit(g$d, g$y, nt = 50, ns = 300, nb = 100, proposal = pr)
    expect_lt(max(abs(predict(fit, data.frame(f = factor(1:5, levels = 1:5)), nthreads = 1) - mu5)), 0.1) }
  g <- lv(4000, mu12, 0.3, 12); fit <- nv_fit(g$d, g$y, nt = 50, ns = 300, nb = 100, proposal = "likelihood")
  expect_lt(max(abs(predict(fit, data.frame(f = factor(1:12, levels = 1:12)), nthreads = 1) - mu12)), 0.2)
  set.seed(13); pr5 <- stats::pnorm(c(-1, -0.4, 0.1, 0.5, 1.1)); f <- factor(sample(5, 4000, TRUE), levels = 1:5)
  fit <- nv_fit(data.frame(f = f), stats::rbinom(4000, 1, pr5[as.integer(f)]), nt = 50, ns = 300, nb = 100, proposal = "likelihood")
  expect_lt(max(abs(predict(fit, data.frame(f = factor(1:5, levels = 1:5)), nthreads = 1) - pr5)), 0.05)
})

test_that("G3.3 label invariance and G3.4 proposal agreement", {
  skip_if_quick()
  lv <- function(n, mu, sd, seed) { set.seed(seed); f <- factor(sample(length(mu), n, TRUE), levels = seq_along(mu)); list(d = data.frame(f = f), y = mu[as.integer(f)] + stats::rnorm(n, sd = sd)) }
  mu5 <- c(-1.5, -0.5, 0, 0.7, 1.8); set.seed(99); mu12 <- sample(seq(-2, 2, length = 12))
  for (cfg in list(list(mu = mu5, n = 3000, pr = "auto"), list(mu = mu12, n = 4000, pr = "likelihood"))) {
    g <- lv(cfg$n, cfg$mu, 0.3, 21); te <- lv(500, cfg$mu, 0.3, 22)$d; set.seed(23); perm <- sample(levels(g$d$f))
    pf <- function(f) factor(as.character(f), levels = perm)
    P1 <- sapply(1:6, function(s) predict(nv_fit(g$d, g$y, nt = 50, ns = 300, nb = 100, proposal = cfg$pr, seed = s), te, nthreads = 1))
    P2 <- sapply(1:6, function(s) predict(nv_fit(data.frame(f = pf(g$d$f)), g$y, nt = 50, ns = 300, nb = 100, proposal = cfg$pr, seed = s), data.frame(f = pf(te$f)), nthreads = 1))
    expect_lte(nv_tstat(P1, P2), 2.5)
  }
  g <- lv(600, mu5, 0.3, 31); te <- lv(300, mu5, 0.3, 32)$d
  P <- lapply(c("uniform", "likelihood"), function(pr) sapply(1:6, function(s) predict(nv_fit(g$d, g$y, nt = 30, ns = 1000, nb = 500, proposal = pr, seed = s), te, nthreads = 1)))
  expect_lte(nv_tstat(P[[1]], P[[2]]), 2.5)
})

test_that("G3.9 guided search agrees with the prior-draw proposal on noise", {
  skip_if_quick()
  for (L in c(10, 20)) { set.seed(900 + L); n <- 300; d <- data.frame(matrix(stats::rnorm(n * 4), n, 4, dimnames = list(NULL, paste0("z", 1:4))), f = factor(sample(L, n, TRUE), levels = 1:L)); y <- stats::rnorm(n)
    te <- data.frame(matrix(stats::rnorm(500 * 4), 500, 4, dimnames = list(NULL, paste0("z", 1:4))), f = factor(sample(L, 500, TRUE), levels = 1:L))
    out <- lapply(c("uniform", "likelihood"), function(pr) { fits <- lapply(1:6, function(s) nv_fit(d, y, nt = 20, ns = 600, nb = 300, proposal = pr, seed = s))
      list(sh = mean(vapply(fits, function(f) mean(f$varcount[, "f"]) / mean(rowSums(f$varcount)), 0)), P = sapply(fits, predict, newdata = te, nthreads = 1)) })
    expect_lte(abs(out[[1]]$sh - out[[2]]$sh), 0.08); expect_gte(min(out[[1]]$sh, out[[2]]$sh), 0.03); expect_lte(max(out[[1]]$sh, out[[2]]$sh), 0.45)
    expect_lte(nv_tstat(out[[1]]$P, out[[2]]$P), 2.5) }
})
