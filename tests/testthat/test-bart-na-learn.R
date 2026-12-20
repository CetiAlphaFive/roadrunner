# Tests for bart(na.action = "na.learn") (native missing values, MIA).
# Quick part: contracts, determinism, predict-time behaviour, regression constants.
# Slow part (ARES_FULL_TESTS): acceptance simulations and sampler-correctness checks.

nl_fit <- function(x, y, ..., na = "na.learn", nt = 15, ns = 30, nb = 20, seed = 3)
  suppressWarnings(bart(x, y, n.trees = nt, n.samples = ns, n.burn = nb, nthreads = 1, seed = seed, na.action = na, ...))
nl_friedman <- function(n, p = 5) { x <- matrix(stats::runif(n * p), n, p); list(x = x, f = 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - .5)^2 + 10 * x[, 4] + 5 * x[, 5]) }
nl_mcar <- function(n = 300, p = 5, cols = 1:2, pr = .15, seed = 1) {
  set.seed(seed); d <- nl_friedman(n, p); x <- d$x
  for (j in cols) x[stats::runif(n) < pr, j] <- NA
  list(x = x, y = d$f + stats::rnorm(n), f = d$f)
}
nl_sb <- function(n, bin = FALSE, cont = FALSE) {
  x1 <- stats::runif(n); x2 <- if (cont) stats::runif(n) else stats::rbinom(n, 1, .5); x3 <- stats::runif(n); M <- stats::rbinom(n, 1, .35)
  f <- if (bin) stats::pnorm(-1 + 1.5 * x1 + 1.0 * x2 * (1 - M) + 2.5 * M + x3) else 5 * x1 + 3 * x2 * (1 - M) + 6 * M + 3 * x3
  x2o <- x2; x2o[M == 1] <- NA
  list(x = cbind(x1, x2o, x3), f = f)
}
nl_rmse <- function(a, b) sqrt(mean((a - b)^2))

# ---------------------------------------------------------------- hook (section 0 / G6.9)
test_that("G6.9 meep hook: na.learn is offered, impute stays first", {
  for (f in list(roadrunner:::bart.default, roadrunner:::bart.formula)) {
    ch <- eval(formals(f)$na.action)
    expect_true("na.learn" %in% ch)
    expect_identical(ch[1], "impute")
  }
})

# ---------------------------------------------------------------- G6 error / argument contracts
test_that("G6.1 unknown na.action lists the allowed values", {
  d <- nl_mcar()
  expect_error(bart(d$x, d$y, na.action = "foo"), "impute.*omit.*na.learn")
})
test_that("G6.2 numcut limit applies to na.learn only", {
  d <- nl_mcar(n = 100)
  expect_error(bart(d$x, d$y, numcut = 255, na.action = "na.learn"), "numcut must be at most 254")
  expect_no_error(nl_fit(d$x, d$y, numcut = 254, nt = 5, ns = 10, nb = 5))
  expect_no_error(nl_fit(d$x, d$y, numcut = 255, na = "impute", nt = 5, ns = 10, nb = 5))
})
test_that("G6.3 NaN/Inf in x, NA in y or weights are errors", {
  d <- nl_mcar(n = 100); x <- d$x; x[5, 3] <- NaN
  expect_error(bart(x, d$y, na.action = "na.learn"), "NaN or \\+/-Inf")
  x[5, 3] <- Inf
  expect_error(bart(x, d$y, na.action = "na.learn"), "NaN or \\+/-Inf")
  y <- d$y; y[4] <- NA
  expect_error(bart(d$x, y, na.action = "na.learn"), "missing or non-finite")
  w <- stats::runif(100); w[2] <- NA
  expect_error(bart(d$x, d$y, weights = w, na.action = "na.learn"))
})
test_that("G6.4 weights: binomial still an error, gaussian weights with NA fit", {
  d <- nl_mcar(n = 100); set.seed(2)
  expect_error(bart(d$x, stats::rbinom(100, 1, .5), family = "binomial", weights = stats::runif(100)), "weights are supported for family='gaussian' only")
  f <- nl_fit(d$x, d$y, weights = stats::runif(100, .5, 2), nt = 8, ns = 15, nb = 10)
  expect_true(all(is.finite(f$fitted.values)))
})
test_that("G6.5 factor NA needs onehot; numeric NA under 'means' never silently imputed", {
  set.seed(5); n <- 100
  df <- data.frame(a = stats::runif(n), g = factor(sample(letters[1:3], n, TRUE))); df$g[5] <- NA; y <- stats::rnorm(n)
  expect_error(bart(df, y, na.action = "na.learn", encoding = "means"), "onehot")
  expect_error(bart(df, y, na.action = "na.learn", encoding = "integer"), "onehot")
  expect_no_error(nl_fit(df, y, nt = 8, ns = 15, nb = 10))
  df2 <- data.frame(a = stats::runif(n), b = stats::runif(n), g = factor(sample(letters[1:3], n, TRUE))); df2$a[1:12] <- NA
  f <- nl_fit(df2, y, encoding = "means", nt = 8, ns = 15, nb = 10)
  expect_null(f$na.medians)
  expect_true(any(grepl("\\.NA$", colnames(f$varcount.na))))
})
test_that("G6.6 degenerate missingness patterns fit and predict", {
  set.seed(6); n <- 60; base <- function() matrix(stats::runif(n * 3), n, 3); y <- stats::rnorm(n)
  chk <- function(x, y, ..., xn = NULL) {
    f <- nl_fit(x, y, nt = 8, ns = 15, nb = 10, ...)
    expect_true(all(is.finite(f$fitted.values))); expect_equal(ncol(f$varcount), ncol(x))
    p <- predict(f, if (is.null(xn)) x else xn); expect_true(all(is.finite(p)))
  }
  x <- base(); x[, 2] <- NA; chk(x, y)                      # column entirely NA
  x <- base(); x[-7, 2] <- NA; chk(x, y)                    # one observed value
  x <- base(); x[11, 1] <- NA; chk(x, y)                    # single NA
  x <- base(); x[-3, 3] <- NA; chk(x, y, min.leaf = 1)      # all but one NA
  set.seed(7); x <- matrix(stats::runif(36), 12, 3); x[stats::runif(36) < .3] <- NA; chk(x, stats::rnorm(12), min.leaf = 1)  # n = 12, 30% NA
})
test_that("G6.7 keep.trees = FALSE", {
  d <- nl_mcar(n = 100)
  f <- nl_fit(d$x, d$y, keep.trees = FALSE, nt = 8, ns = 15, nb = 10)
  expect_equal(length(predict(f)), 100)
  expect_error(predict(f, d$x), "keep.trees = FALSE")
})
test_that("G6.8 print and summary", {
  d <- nl_mcar(n = 100); f <- nl_fit(d$x, d$y, nt = 8, ns = 15, nb = 10)
  expect_output(print(f), "na.learn")
  s <- summary(f)
  expect_true(any(grepl("\\.NA$", names(s$split.share))))
})
test_that("G6.10 na.action is stored as used", {
  d <- nl_mcar(n = 100)
  expect_identical(nl_fit(d$x, d$y, nt = 8, ns = 15, nb = 10)$na.action, "na.learn")
  expect_identical(suppressWarnings(bart(d$x, d$y, n.trees = 8, n.samples = 15, n.burn = 10))$na.action, "impute")
  f <- nl_fit(d$x, d$y, nt = 8, ns = 15, nb = 10)
  expect_equal(length(f$fitted.values), 100); expect_null(f$na.dropped); expect_null(f$na.medians)
})

# ---------------------------------------------------------------- C1 predict / in-sample consistency
test_that("C1 in-sample fitted values equal predict() on the training matrix (two fits)", {
  d <- nl_mcar(n = 150)
  for (fam in c("gaussian", "binomial")) {
    y <- if (fam == "gaussian") d$y else as.numeric(d$f > stats::median(d$f)) * (stats::runif(150) < .85)
    f <- nl_fit(d$x, y, family = fam, n.chains = 2, proposal = if (fam == "gaussian") "uniform" else "likelihood", nt = 10, ns = 20, nb = 15)
    expect_equal(as.numeric(predict(f, d$x)), as.numeric(f$fitted.values), tolerance = 1e-8)
  }
})

# ---------------------------------------------------------------- C2 complete data: na.learn == impute
test_that("C2 complete data: na.learn equals impute draw for draw (three fits)", {
  set.seed(9); d <- nl_friedman(150); y <- d$f + stats::rnorm(150); yb <- stats::rbinom(150, 1, stats::pnorm((d$f - mean(d$f)) / stats::sd(d$f)))
  cases <- list(list(y, "gaussian", 1, "uniform"), list(yb, "binomial", 2, "uniform"), list(y, "gaussian", 1, "likelihood"))
  for (cs in cases) {
    a <- nl_fit(d$x, cs[[1]], family = cs[[2]], n.chains = cs[[3]], proposal = cs[[4]], na = "na.learn", nt = 10, ns = 20, nb = 10)
    b <- nl_fit(d$x, cs[[1]], family = cs[[2]], n.chains = cs[[3]], proposal = cs[[4]], na = "impute", nt = 10, ns = 20, nb = 10)
    for (nm in c("fitted.values", "sigma", "varcount", "accept", "linear.predictors")) expect_identical(a[[nm]], b[[nm]])
    nd <- d$x[1:20, ]
    expect_identical(predict(a, nd), predict(b, nd)); expect_identical(predict(a, nd, type = "draws"), predict(b, nd, type = "draws"))
    expect_null(a$varcount.na)
  }
})

# ---------------------------------------------------------------- G4 determinism (quick versions, n = 150)
nl_same <- function(a, b) {
  all(vapply(c("fitted.values", "sigma", "varcount", "varcount.na", "accept"), function(k) identical(a[[k]], b[[k]]), NA))
}
test_that("G4.1 same seed identical; different seed differs", {
  d <- nl_mcar(n = 150)
  a <- nl_fit(d$x, d$y); b <- nl_fit(d$x, d$y); c <- nl_fit(d$x, d$y, seed = 4)
  expect_true(nl_same(a, b)); expect_false(nl_same(a, c))
})
test_that("G4.2 results do not depend on nthreads (1, 2, 4) for chains 1, 2, 4", {
  d <- nl_mcar(n = 150)
  for (ch in c(1, 2, 4)) {
    r <- lapply(c(1, 2, 4), function(th) suppressWarnings(bart(d$x, d$y, n.trees = 10, n.samples = 20, n.burn = 10, n.chains = ch, nthreads = th, seed = 3, na.action = "na.learn")))
    expect_true(nl_same(r[[1]], r[[2]])); expect_true(nl_same(r[[1]], r[[3]]))
  }
})
test_that("G4.4 predict is identical across nthreads", {
  d <- nl_mcar(n = 150); f <- nl_fit(d$x, d$y); nd <- d$x[1:40, ]; nd[2, 4] <- NA
  p1 <- suppressWarnings(predict(f, nd, nthreads = 1)); p4 <- suppressWarnings(predict(f, nd, nthreads = 4))
  expect_identical(p1, p4)
  expect_identical(suppressWarnings(predict(f, nd, type = "draws", nthreads = 1)), suppressWarnings(predict(f, nd, type = "draws", nthreads = 4)))
})

# ---------------------------------------------------------------- G5 predict-time behaviour
test_that("G5.1 predict with NA in trained-missing columns", {
  set.seed(51); d <- nl_friedman(300); y <- d$f + stats::rnorm(300); x <- d$x; x[stats::runif(300) < .2, 1] <- NA; x[stats::runif(300) < .2, 2] <- NA
  f <- nl_fit(x, y, nt = 20, ns = 40, nb = 20)
  nd <- matrix(stats::runif(30 * 5), 30, 5); nds <- list(nd, nd, nd, nd); nds[[1]][3, 1] <- NA; nds[[2]][4, 2] <- NA; nds[[3]][5, 1:2] <- NA
  for (z in nds) {
    p <- predict(f, z); expect_true(all(is.finite(p))); expect_equal(length(p), 30)
    dr <- predict(f, z, type = "draws"); expect_equal(dim(dr), c(f$n.draws, 30))
    expect_equal(as.numeric(colMeans(dr)), as.numeric(p), tolerance = 1e-12)
    ci <- predict(f, z, interval = "credible"); expect_true(all(c("fit", "lwr", "upr") %in% colnames(ci)))
    expect_true(all(ci[, "lwr"] <= ci[, "fit"] + 1e-12 & ci[, "fit"] <= ci[, "upr"] + 1e-12))
  }
  clean <- setdiff(1:30, 3:5)
  expect_equal(as.numeric(predict(f, nds[[3]])[clean]), as.numeric(predict(f, nd)[clean]))
  expect_equal(as.numeric(predict(f, nds[[1]])[clean]), as.numeric(predict(f, nd)[clean]))
})
test_that("G5.2 missing value in a column with none in training: one warning, bounded", {
  set.seed(52); d <- nl_friedman(300); y <- d$f + stats::rnorm(300); x <- d$x; x[stats::runif(300) < .2, 1] <- NA; x[stats::runif(300) < .2, 2] <- NA
  f <- nl_fit(x, y, nt = 20, ns = 40, nb = 20)
  nd <- matrix(stats::runif(20 * 5), 20, 5); nd[2, 4] <- NA; nd[5, 4] <- NA
  w <- character(); p <- withCallingHandlers(predict(f, nd), warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_equal(length(w), 1); expect_match(w, "had none in training")
  R <- diff(range(y)); expect_true(all(is.finite(p) & p >= min(y) - .5 * R & p <= max(y) + .5 * R))
  nd2 <- nd; nd2[, 4] <- stats::runif(20); nd2[3, 1] <- NA
  expect_no_warning(predict(f, nd2))
})
test_that("G5.4 predict(fit) returns the fitted values, all rows", {
  d <- nl_mcar(n = 120); f <- nl_fit(d$x, d$y)
  expect_identical(as.numeric(predict(f)), as.numeric(f$fitted.values)); expect_equal(length(predict(f)), 120)
})
test_that("G5.5 data-frame and formula interfaces with factor NA", {
  set.seed(55); n <- 200; df <- data.frame(z = stats::runif(n), g = factor(sample(c("a", "b", "c"), n, TRUE)), w = stats::runif(n))
  df$y <- 3 * df$z + 2 * (df$g == "b") + stats::rnorm(n, 0, .5); df$g[stats::runif(n) < .15] <- NA; df$z[stats::runif(n) < .15] <- NA
  f <- suppressWarnings(bart(y ~ ., df, n.trees = 15, n.samples = 30, n.burn = 20, nthreads = 1, seed = 2, na.action = "na.learn"))
  expect_equal(ncol(f$varcount), length(f$predictor_names))  # one column per design column (formula: treatment contrasts z, gb, gc, w)
  expect_equal(ncol(f$varcount), 4)
  nm <- colnames(f$varcount.na); expect_true(all(grepl("\\.NA$", nm)))
  expect_equal(sum(grepl("g", nm)), 1)  # one indicator for g, not one per level column
  nd <- data.frame(z = c(NA, .3, .5), g = factor(c("a", NA, "c"), levels = levels(df$g)), w = c(.2, .4, NA))
  p <- suppressWarnings(predict(f, nd)); expect_true(all(is.finite(p)))
  bad <- data.frame(z = .3, g = factor("zzz"), w = .2)
  expect_error(suppressWarnings(predict(f, bad)), "not seen in training")
})
test_that("G5.6 saveRDS roundtrip predicts identically", {
  d <- nl_mcar(n = 120); f <- nl_fit(d$x, d$y); tf <- tempfile(fileext = ".rds"); saveRDS(f, tf); g <- readRDS(tf); unlink(tf)
  nd <- d$x[1:10, ]; nd[1, 1] <- NA
  expect_identical(predict(f, nd), predict(g, nd))
})

# ---------------------------------------------------------------- E1 indicator prior (exact)
test_that("E1 an all-constant column with NA behaves as a constant plus an explicit 0/1 indicator column, draw for draw", {
  n <- 200
  for (cs in 1:3) for (pp in c("uniform", "likelihood")) for (fam in c("gaussian", "binomial")) for (seed in 1:3) {
    set.seed(100 * cs + seed); x1 <- stats::runif(n); x3 <- stats::runif(n); na2 <- stats::runif(n) < .3; na4 <- if (cs == 2) na2 else stats::runif(n) < .3
    lin <- x1 + 2 * na2 + (cs > 1) * na4
    y <- if (fam == "gaussian") lin + stats::rnorm(n) else stats::rbinom(n, 1, stats::pnorm(lin - mean(lin)))
    x2 <- ifelse(na2, NA, 1); x4 <- ifelse(na4, NA, 1)
    XA <- if (cs == 1) cbind(x1, x2, x3) else cbind(x1, x2, x3, x4)
    XB <- switch(cs, cbind(x1, 1, x3, na2 * 1), cbind(x1, 1, x3, 1, na2 * 1), cbind(x1, 1, x3, 1, na2 * 1, na4 * 1))
    ia <- sample(n, 20); p <- ncol(XA)
    g <- function(...) bart(..., family = fam, n.chains = 2, nthreads = 1, n.trees = 15, n.samples = 30, n.burn = 20, proposal = pp, seed = seed, sigest = if (fam == "gaussian") 1 else NULL)
    A <- g(XA, y, na.action = "na.learn"); B <- g(XB, y); q <- ncol(A$varcount.na)
    lab <- paste("case", cs, pp, fam, "seed", seed)
    expect_identical(A$fitted.values, B$fitted.values, label = lab)
    expect_identical(A$sigma, B$sigma, label = lab); expect_identical(A$accept, B$accept, label = lab)
    expect_identical(predict(A, XA[ia, , drop = FALSE]), predict(B, XB[ia, , drop = FALSE]), label = lab)
    expect_identical(predict(A, XA[ia, , drop = FALSE], type = "draws"), predict(B, XB[ia, , drop = FALSE], type = "draws"), label = lab)
    expect_identical(unname(A$varcount), unname(B$varcount[, 1:p, drop = FALSE]), label = lab)
    expect_identical(unname(A$varcount.na), unname(B$varcount[, p + seq_len(q), drop = FALSE]), label = lab)
  }
})

# ---------------------------------------------------------------- regression: complete-data numbers of release 0.0.0.9085
test_that("regression: complete-data fits equal release 0.0.0.9085 constants", {
  set.seed(2024); n <- 120; x <- matrix(stats::runif(n * 4), n, 4); f <- 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - .5)^2 + 10 * x[, 4]
  yg <- f + stats::rnorm(n); yb <- stats::rbinom(n, 1, stats::pnorm((f - mean(f)) / stats::sd(f)))
  fit <- function(y, fam, ch) bart(x, y, family = fam, n.trees = 20, n.samples = 30, n.burn = 20, n.chains = ch, nthreads = 1, seed = 11)
  a <- fit(yg, "gaussian", 1); expect_equal(a$fitted.values[1:5], c(14.734075822038593, 5.8576478608051969, 17.555826170853145, 10.533815991744882, 18.968860391352173), tolerance = 1e-10)
  expect_equal(a$sigma[1:3], c(1.3493873635501472, 1.402089235868379, 1.4056676767670042), tolerance = 1e-10)
  a <- fit(yg, "gaussian", 3); expect_equal(a$fitted.values[1:5], c(15.306087744312439, 6.7366588385190296, 17.286462701232406, 10.227449047852588, 18.875712302913158), tolerance = 1e-10)
  expect_equal(a$sigma[1:3], c(1.3493873635501472, 1.402089235868379, 1.4056676767670042), tolerance = 1e-10)
  a <- fit(yb, "binomial", 1); expect_equal(a$fitted.values[1:5], c(0.83809519615609818, 0.16273034095443545, 0.70369600138312505, 0.51796913689360513, 0.97091889573810053), tolerance = 1e-10)
  a <- fit(yb, "binomial", 3); expect_equal(a$fitted.values[1:5], c(0.84782337248676842, 0.13154225399254876, 0.79612529441608415, 0.60971518482253551, 0.93716918806725347), tolerance = 1e-10)
})

# ================================================================ slow part
test_that("S-A (acceptance a): MCAR, na.learn no worse than impute", {
  skip_if_quick()
  one <- function(r) {
    set.seed(1000 + r); d <- nl_friedman(400, 6); x <- d$x; y <- d$f + stats::rnorm(400); dt <- nl_friedman(1000, 6); xt <- dt$x
    for (j in 1:4) { x[stats::runif(400) < .2, j] <- NA; xt[stats::runif(1000) < .2, j] <- NA }
    fit <- function(na) suppressWarnings(bart(x, y, n.trees = 50, n.samples = 200, n.burn = 100, nthreads = 1, seed = r, na.action = na))
    a <- fit("na.learn"); b <- fit("impute"); pa <- suppressWarnings(predict(a, xt)); pb <- suppressWarnings(predict(b, xt))
    c(nl_rmse(pa, dt$f), nl_rmse(pb, dt$f), all(is.finite(c(pa, pb, a$fitted.values))))
  }
  m <- t(vapply(1:12, one, numeric(3))); dd <- m[, 1] - m[, 2]
  expect_true(all(m[, 3] == 1)); expect_lte(mean(dd) + 2 * stats::sd(dd) / sqrt(12), 0.10 * mean(m[, 2]))
})
nl_sb_sim <- function(R, bin, cont, n) vapply(1:R, function(r) {
  set.seed(2000 + r + 100 * cont + 1000 * bin); d <- nl_sb(n, bin, cont); dt <- nl_sb(1000, bin, cont)
  y <- if (bin) stats::rbinom(n, 1, d$f) else d$f + stats::rnorm(n); fam <- if (bin) "binomial" else "gaussian"
  fit <- function(na) suppressWarnings(bart(d$x, y, family = fam, n.trees = 50, n.samples = 200, n.burn = 100, nthreads = 1, seed = r, na.action = na))
  a <- fit("na.learn"); b <- fit("impute")
  c(nl_rmse(predict(a, dt$x), dt$f), nl_rmse(predict(b, dt$x), dt$f), mean(a$varcount.na[, 1]))
}, numeric(3))
test_that("S-B (acceptance b), gaussian", {
  skip_if_quick()
  m <- nl_sb_sim(12, FALSE, FALSE, 400)
  expect_lte(mean(m[1, ]) / mean(m[2, ]), 0.50); expect_gte(mean(m[1, ] < m[2, ]), 0.85); expect_gte(mean(m[3, ]), 2)
})
test_that("S-B-binomial", {
  skip_if_quick()
  m <- nl_sb_sim(8, TRUE, FALSE, 600)
  expect_lte(mean(m[1, ]) / mean(m[2, ]), 0.70); expect_gte(mean(m[1, ] < m[2, ]), 0.80)
})
test_that("S-B2 continuous column (weaker)", {
  skip_if_quick()
  m <- nl_sb_sim(8, FALSE, TRUE, 400)
  expect_lte(mean(m[1, ]) / mean(m[2, ]), 0.90); expect_gte(mean(m[1, ] < m[2, ]), 0.70)
})
test_that("S-C (a): learned direction for a new row with missing x2 is equivalent to the fill-by-constant plus indicator stand-in", {
  skip_if_quick()
  one <- function(r) {
    set.seed(3000 + r); n <- 500; x <- matrix(stats::rnorm(n * 3), n, 3); y <- x[, 1] + x[, 2] + stats::rnorm(n, 0, .3); x[x[, 2] > 0 & stats::runif(n) < .6, 2] <- NA
    a <- suppressWarnings(bart(x, y, n.trees = 50, n.samples = 300, n.burn = 100, nthreads = 1, seed = r, na.action = "na.learn"))
    xf <- cbind(x[, 1], ifelse(is.na(x[, 2]), 5, x[, 2]), x[, 3], as.numeric(is.na(x[, 2])))
    s <- suppressWarnings(bart(xf, y, n.trees = 50, n.samples = 300, n.burn = 100, nthreads = 1, seed = r))
    p <- as.data.frame(predict(a, matrix(c(0, NA, 0), 1), interval = "credible"))
    c(p$fit, p$lwr, p$upr, as.numeric(predict(s, matrix(c(0, 5, 0, 1), 1))))
  }
  m <- t(vapply(1:10, one, numeric(4))); d <- m[, 1] - m[, 4]
  expect_lte(abs(mean(m[, 1]) - sqrt(2 / pi)), 0.20)
  expect_gte(mean(m[, 2] <= sqrt(2 / pi) & m[, 3] >= sqrt(2 / pi)), 0.5)
  expect_lte(abs(mean(d)), 0.10); expect_lte(stats::sd(d) / sqrt(length(d)), 0.06)
})
test_that("S-C3 (b): median imputation cannot reach the target, na.learn does", {
  skip_if_quick()
  one <- function(r) {
    set.seed(6000 + r); n <- 500; x <- cbind(stats::rnorm(n), stats::rbinom(n, 1, .5), stats::rnorm(n)); y <- x[, 1] + 3 * x[, 2] + stats::rnorm(n, 0, .3); x[x[, 2] == 1 & stats::runif(n) < .6, 2] <- NA
    a <- suppressWarnings(bart(x, y, n.trees = 50, n.samples = 300, n.burn = 100, nthreads = 1, seed = r, na.action = "na.learn"))
    b <- suppressWarnings(bart(x, y, n.trees = 50, n.samples = 300, n.burn = 100, nthreads = 1, seed = r))
    nd <- matrix(c(0, NA, 0), 1); p <- as.data.frame(predict(a, nd, interval = "credible"))
    c(p$fit, p$lwr, p$upr, as.numeric(suppressWarnings(predict(b, nd))))
  }
  m <- t(vapply(1:8, one, numeric(4)))
  expect_lte(abs(mean(m[, 1]) - 3), 0.25)
  expect_gte(mean(abs(m[, 1] - 3) < abs(m[, 4] - 3)), 0.90)
  expect_gte(mean(m[, 2] <= 3 & m[, 3] >= 3), 0.5)
  expect_lt(mean(m[, 4]), 2.0)
})
test_that("S-C2: both signs of the learned direction", {
  skip_if_quick()
  one <- function(r) {
    set.seed(4000 + r); vapply(1:2, function(s) {
      gen <- function(n) { x <- cbind(stats::runif(n), stats::runif(n)); hi <- if (s == 1) x[, 1] > .5 else x[, 1] < .5; y <- 4 * hi + stats::rnorm(n, 0, .3); x[hi & stats::runif(n) < .5, 1] <- NA; list(x = x, y = y) }
      d <- gen(400); a <- suppressWarnings(bart(d$x, d$y, n.trees = 50, n.samples = 200, n.burn = 100, nthreads = 1, seed = r, na.action = "na.learn"))
      t <- gen(3000); xt <- t$x[is.na(t$x[, 1]), , drop = FALSE][1:300, , drop = FALSE]; mean(predict(a, xt))
    }, numeric(1))
  }
  m <- t(vapply(1:8, one, numeric(2)))
  expect_gte(mean(m[, 1] >= 3.4 & m[, 1] <= 4.6), 0.9); expect_gte(mean(m[, 2] >= 3.4 & m[, 2] <= 4.6), 0.9)
})
test_that("G4.3 large-n determinism across threads (n = 4300), gaussian, binomial, weights", {
  skip_if_quick()
  set.seed(43); n <- 4300; d <- nl_friedman(n, 6); x <- d$x; for (j in 1:2) x[stats::runif(n) < .15, j] <- NA
  yg <- d$f + stats::rnorm(n); yb <- stats::rbinom(n, 1, stats::pnorm((d$f - mean(d$f)) / stats::sd(d$f))); w <- stats::runif(n, .5, 2)
  go <- function(y, fam, pp, ch, th, wt = NULL) suppressWarnings(bart(x, y, family = fam, proposal = pp, weights = wt, n.trees = 10, n.samples = 20, n.burn = 10, n.chains = ch, nthreads = th, seed = 3, na.action = "na.learn"))
  for (pp in c("uniform", "likelihood")) expect_true(nl_same(go(yg, "gaussian", pp, 1, 1), go(yg, "gaussian", pp, 1, 4)))
  expect_true(nl_same(go(yg, "gaussian", "auto", 1, 1, w), go(yg, "gaussian", "auto", 1, 4, w)))
  expect_true(nl_same(go(yb, "binomial", "auto", 1, 1), go(yb, "binomial", "auto", 1, 4)))
  expect_true(nl_same(go(yg, "gaussian", "auto", 2, 2), go(yg, "gaussian", "auto", 2, 4)))
})
test_that("C3 agreement with fill-by-constant plus indicator; C4 coverage", {
  skip_if_quick()
  one <- function(r) {
    set.seed(5000 + r)
    gen <- function(n) { x1 <- stats::runif(n); x2 <- sample(seq(.1, 1, by = .1), n, TRUE); x3 <- stats::runif(n); M <- stats::rbinom(n, 1, .35); f <- 5 * x1 + 3 * x2 * (1 - M) + 6 * M + 3 * x3; x2o <- x2; x2o[M == 1] <- NA; list(x1 = x1, x2o = x2o, x3 = x3, M = M, f = f) }
    d <- gen(400); y <- d$f + stats::rnorm(400); t <- gen(500)
    A <- bart(cbind(d$x1, d$x2o, d$x3), y, n.trees = 50, n.samples = 200, n.burn = 100, nthreads = 1, seed = r, na.action = "na.learn")
    fill <- function(q) cbind(q$x1, ifelse(is.na(q$x2o), 5, q$x2o), q$x3, q$M)
    B <- bart(fill(d), y, n.trees = 50, n.samples = 200, n.burn = 100, nthreads = 1, seed = r)
    xa <- cbind(t$x1, t$x2o, t$x3); pa <- predict(A, xa); pb <- predict(B, fill(t)); ca <- predict(A, xa[1:300, ], interval = "credible")
    c(nl_rmse(pa, t$f), nl_rmse(pb, t$f), stats::cor(pa, pb), mean(ca[, "lwr"] <= t$f[1:300] & ca[, "upr"] >= t$f[1:300]))
  }
  m <- t(vapply(1:10, one, numeric(4)))
  expect_gte(mean(m[, 1]) / mean(m[, 2]), 0.80); expect_lte(mean(m[, 1]) / mean(m[, 2]), 1.25)
  expect_gte(mean(m[, 3]), 0.97); expect_gte(mean(m[, 4]), 0.75)
})
