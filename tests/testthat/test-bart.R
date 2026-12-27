# test-bart.R
# bart(): the sampler against quantities that are known exactly, the
# determinism contract, predict(), and the interface.

.bart_friedman <- function(n, p = 5L, seed = 1L) {
  set.seed(seed)
  x <- matrix(stats::runif(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  f <- 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + 5 * x[, 5]
  list(x = x, f = f, y = f + stats::rnorm(n))
}

# Number of leaves of every stored tree.
.bart_leaves <- function(fit) {
  st <- fit$trees$tree_start
  vapply(seq_len(length(st) - 1L),
         function(i) sum(fit$trees$code[(st[i] + 1L):st[i + 1L]] < 0), numeric(1))
}

# Exact prior distribution of the number of leaves of a tree: a node at
# depth d with a cut point left splits with probability base * (1 + d)^-power,
# on a predictor drawn uniformly from those with a cut left and a cut drawn
# uniformly from that predictor's cuts. lo/hi: available cuts [lo, hi) of
# each predictor.
.bart_prior_leaves <- function(lo, hi, d, maxd, base, power, kmax) {
  av <- which(hi > lo)
  out <- numeric(kmax)
  ps <- if (length(av) && d < maxd) base * (1 + d)^(-power) else 0
  out[1L] <- 1 - ps
  if (ps > 0) {
    acc <- numeric(kmax)
    for (v in av) {
      nc <- hi[v] - lo[v]
      for (cut in seq(lo[v], hi[v] - 1L)) {
        hl <- hi
        hl[v] <- cut
        lr <- lo
        lr[v] <- cut + 1L
        pl <- .bart_prior_leaves(lo, hl, d + 1L, maxd, base, power, kmax)
        pr <- .bart_prior_leaves(lr, hi, d + 1L, maxd, base, power, kmax)
        cv <- numeric(kmax)
        for (i in which(pl > 0)) for (j in which(pr > 0))
          if (i + j <= kmax) cv[i + j] <- cv[i + j] + pl[i] * pr[j]
        acc <- acc + cv / (length(av) * nc)
      }
    }
    out <- out + ps * acc
  }
  out
}

test_that("with a flat likelihood the sampler returns draws from the tree prior", {
  # A full 4 x 3 grid, so every tree the prior allows has rows in each leaf;
  # weights near zero take the data out of the posterior.
  lev <- c(4L, 3L)
  x <- as.matrix(expand.grid(seq_len(lev[1L]), seq_len(lev[2L])))
  x <- x[rep(seq_len(nrow(x)), 6L), ]
  n <- nrow(x)
  set.seed(1)
  y <- stats::rnorm(n)
  exact <- .bart_prior_leaves(c(0L, 0L), lev - 1L, 0L, 3L, 0.95, 2, 8L)
  expect_equal(sum(exact), 1, tolerance = 1e-12)

  for (pp in c("uniform", "likelihood")) {
    fit <- bart(x, y, proposal = pp, weights = rep(1e-12, n), sigest = 1, n.trees = 1,
                n.chains = 2, n.samples = 60000, n.burn = 100, max.depth = 3, seed = 1)
    got <- as.numeric(prop.table(table(factor(.bart_leaves(fit), 1:8))))
    expect_lt(max(abs(got - exact)), 0.03)      # under 0.013 over 30 seeds

    # The same with several trees: each one follows the prior.
    fit3 <- bart(x, y, proposal = pp, weights = rep(1e-12, n), sigest = 1, n.trees = 3,
                 n.chains = 1, n.samples = 30000, n.burn = 100, max.depth = 3, seed = 2)
    got3 <- as.numeric(prop.table(table(factor(.bart_leaves(fit3), 1:8))))
    expect_lt(max(abs(got3 - exact)), 0.03)
  }
})

test_that("the sampler reproduces an exactly computed posterior over tree structures", {
  # One tree, one predictor with three values (two cut points), depth at most
  # 2, and sigma pinned by a very large sigdf. The tree is a single node (T0);
  # split at the first cut (A) or the second (B) with both children leaves;
  # or split twice, which separates the three values whichever cut comes
  # first. With the leaf values integrated out the posterior probability of
  # each is prior times the product of the marginal likelihoods of its
  # leaves. This exercises the data-dependent part of every move.
  set.seed(4)
  g <- rep(1:3, each = 8)
  n <- length(g)
  y <- c(0, 0.6, 1.4)[g] + stats::rnorm(n)
  x <- matrix(g, ncol = 1)
  set.seed(9)
  wv <- stats::runif(n, 0.3, 3)
  exact_post <- function(fit, w) {
    ys <- (y - fit$shift) / fit$scale
    tau <- (0.5 / fit$k)^2
    s2 <- (fit$sigest / fit$scale)^2 * stats::qchisq(1 - fit$sigquant, fit$sigdf) / fit$sigdf
    lm <- function(idx) {
      sw <- sum(w[idx])
      sr <- sum(w[idx] * ys[idx])
      0.5 * log(s2 / (s2 + tau * sw)) + 0.5 * tau * sr^2 / (s2 * (s2 + tau * sw))
    }
    ps0 <- 0.95          # split probability at depth 0
    ps1 <- 0.95 / 4      # and at depth 1
    lp <- c(log(1 - ps0) + lm(g %in% 1:3),
            log(ps0 / 2) + lm(g == 1) + log(1 - ps1) + lm(g %in% 2:3),
            log(ps0 / 2) + log(1 - ps1) + lm(g %in% 1:2) + lm(g == 3),
            log(ps0) + log(ps1) + lm(g == 1) + lm(g == 2) + lm(g == 3))
    p <- exp(lp - max(lp))
    p / sum(p)
  }
  structures <- function(fit) {
    st <- fit$trees$tree_start
    size <- diff(st)
    root <- fit$trees$code[st[-length(st)] + 1L]
    kind <- ifelse(size == 1L, 1L, ifelse(size == 3L, ifelse(root %% 256L == 0L, 2L, 3L), 4L))
    as.numeric(prop.table(table(factor(kind, 1:4))))
  }
  for (pp in c("uniform", "likelihood")) {
    for (wt in list(NULL, wv)) {
      fit <- bart(x, y, proposal = pp, weights = wt, sigest = 1, sigdf = 1e8, n.trees = 1,
                  n.chains = 2, n.samples = 40000, n.burn = 200, max.depth = 2, seed = 1)
      expect_lt(stats::sd(fit$sigma), 1e-3)
      want <- exact_post(fit, if (is.null(wt)) rep(1, n) else wt)
      # Over 30 seeds the largest difference is 0.015.
      expect_lt(max(abs(structures(fit) - want)), 0.03)
    }
  }
})

test_that("a model that cannot split is the conjugate normal model", {
  # A constant predictor has no cut point: one tree, one leaf, and the fit is
  # y = mu + noise with mu ~ N(0, tau). Given sigma the mean of mu is
  # tau * sum(y) / (sigma^2 + n * tau); averaged over the sigma draws this
  # must match the mean of the draws of mu.
  set.seed(2)
  n <- 40
  y <- 3 + stats::rnorm(n)
  x <- matrix(1, n, 1)
  fit <- bart(x, y, n.trees = 1, n.samples = 20000, n.burn = 100, seed = 3)
  expect_true(all(.bart_leaves(fit) == 1))
  mu <- fit$trees$mu                       # scaled leaf value of each draw
  ys <- (y - fit$shift) / fit$scale
  s2 <- (fit$sigma / fit$scale)^2
  tau <- (0.5 / (fit$k * sqrt(1)))^2
  # Over 30 seeds the relative errors stay within 0.009 and 0.016.
  expect_equal(mean(mu), mean(tau * sum(ys) / (s2 + n * tau)), tolerance = 0.03)
  expect_equal(stats::var(mu), mean(s2 * tau / (s2 + n * tau)) +
                 stats::var(tau * sum(ys) / (s2 + n * tau)), tolerance = 0.06)
  # Fitted values and predictions are that one leaf value on the y scale.
  expect_equal(fit$fitted.values, rep(fit$shift + fit$scale * mean(mu), n), tolerance = 1e-10)
  expect_equal(predict(fit, x[1:3, , drop = FALSE]), fit$fitted.values[1:3], tolerance = 1e-10)
})

test_that("a seed fixes the fit, whatever the thread count", {
  d <- .bart_friedman(300L)
  args <- list(d$x, d$y, n.trees = 20, n.samples = 30, n.burn = 20, n.chains = 3)
  f1 <- do.call(bart, c(args, seed = 7, nthreads = 1))
  f2 <- do.call(bart, c(args, seed = 7, nthreads = 3))
  f3 <- do.call(bart, c(args, seed = 7, nthreads = 0))
  f1$call <- f2$call <- f3$call <- NULL
  expect_identical(f1, f2)
  expect_identical(f1, f3)
  f4 <- do.call(bart, c(args, seed = 8, nthreads = 1))
  expect_false(isTRUE(all.equal(f1$fitted.values, f4$fitted.values)))
  # Without a seed the draws follow R's generator.
  set.seed(11)
  g1 <- do.call(bart, args)
  set.seed(11)
  g2 <- do.call(bart, args)
  expect_identical(g1$fitted.values, g2$fitted.values)
  # The chains differ from each other.
  expect_false(isTRUE(all.equal(f1$sigma[1:30], f1$sigma[31:60])))
  # The same holds for likelihood-drawn cuts.
  l1 <- do.call(bart, c(args, seed = 7, nthreads = 1, proposal = "likelihood"))
  l2 <- do.call(bart, c(args, seed = 7, nthreads = 3, proposal = "likelihood"))
  l1$call <- l2$call <- NULL
  expect_identical(l1, l2)
  expect_false(isTRUE(all.equal(l1$fitted.values, f1$fitted.values)))
  # predict() does not depend on the thread count either.
  expect_identical(predict(f1, d$x, interval = "credible", nthreads = 1),
                   predict(f1, d$x, interval = "credible", nthreads = 4))
})

test_that("large fits, whose row passes use threads, do not depend on the thread count", {
  # From 4,096 rows the passes over the rows run in chunks on the threads of
  # the chain; with several chains each chain gets a share of the threads.
  d <- .bart_friedman(9000L)
  for (pp in c("uniform", "likelihood")) {
    args <- list(d$x, d$y, n.trees = 15, n.samples = 12, n.burn = 8, proposal = pp, seed = 4)
    f1 <- do.call(bart, c(args, nthreads = 1))
    f4 <- do.call(bart, c(args, nthreads = 4))
    f1$call <- f4$call <- NULL
    expect_identical(f1, f4)
  }
  yb <- as.numeric(d$y > stats::median(d$y))
  argb <- list(d$x, yb, family = "binomial", n.trees = 15, n.samples = 10, n.burn = 5,
               n.chains = 2, seed = 4)
  b1 <- do.call(bart, c(argb, nthreads = 1))
  b6 <- do.call(bart, c(argb, nthreads = 6))
  b1$call <- b6$call <- NULL
  expect_identical(b1, b6)
  w <- stats::runif(9000L, 0.5, 2)
  w1 <- bart(d$x, d$y, weights = w, n.trees = 15, n.samples = 10, n.burn = 5, seed = 4,
             nthreads = 1)
  w3 <- bart(d$x, d$y, weights = w, n.trees = 15, n.samples = 10, n.burn = 5, seed = 4,
             nthreads = 3)
  expect_identical(w1$fitted.values, w3$fitted.values)
  expect_identical(w1$trees, w3$trees)
})

test_that("unit weights give the unweighted fit, and weights matter", {
  d <- .bart_friedman(200L)
  a <- bart(d$x, d$y, n.trees = 10, n.samples = 20, n.burn = 10, seed = 1)
  b <- bart(d$x, d$y, n.trees = 10, n.samples = 20, n.burn = 10, seed = 1, weights = rep(1, 200))
  expect_identical(a$fitted.values, b$fitted.values)
  expect_identical(a$trees, b$trees)
  w <- ifelse(d$x[, 1] > 0.5, 10, 0.1)
  cw <- bart(d$x, d$y, n.trees = 10, n.samples = 20, n.burn = 10, seed = 1, weights = w)
  expect_false(isTRUE(all.equal(a$fitted.values, cw$fitted.values)))
  expect_error(bart(d$x, d$y, weights = c(-1, rep(1, 199))), "strictly positive")
})

test_that("predictions from the stored trees reproduce the fitted values", {
  d <- .bart_friedman(250L)
  fit <- bart(d$x, d$y, n.trees = 30, n.samples = 40, n.burn = 20, n.chains = 2, seed = 5)
  # The fitted values are accumulated from the residuals during sampling;
  # predict() walks the stored trees. They are the same numbers.
  expect_equal(predict(fit, d$x), fit$fitted.values, tolerance = 1e-9)
  dr <- predict(fit, d$x[1:6, ], type = "draws")
  expect_identical(dim(dr), c(80L, 6L))
  expect_equal(colMeans(dr), fit$fitted.values[1:6], tolerance = 1e-9)
  ci <- predict(fit, d$x[1:6, ], interval = "credible", level = 0.9)
  expect_identical(colnames(ci), c("fit", "lwr", "upr"))
  expect_equal(ci[, "lwr"], apply(dr, 2, stats::quantile, 0.05, names = FALSE), tolerance = 1e-10)
  expect_equal(ci[, "upr"], apply(dr, 2, stats::quantile, 0.95, names = FALSE), tolerance = 1e-10)
  set.seed(1)
  pi <- predict(fit, d$x[1:6, ], interval = "prediction", level = 0.9)
  expect_true(all(pi[, "upr"] - pi[, "lwr"] > ci[, "upr"] - ci[, "lwr"]))
  expect_identical(predict(fit), fit$fitted.values)
  expect_identical(dim(fit$varcount), c(80L, 5L))
  expect_length(fit$sigma, 80L)
  # A fit without trees keeps its fitted values but cannot predict.
  lean <- bart(d$x, d$y, n.trees = 30, n.samples = 40, n.burn = 20, n.chains = 2, seed = 5,
               keep.trees = FALSE)
  expect_identical(lean$fitted.values, fit$fitted.values)
  expect_error(predict(lean, d$x), "keep.trees")
})

test_that("the fit recovers a smooth function and its noise level", {
  d <- .bart_friedman(500L, seed = 3L)
  te <- .bart_friedman(500L, seed = 4L)
  fit <- bart(d$x, d$y, n.trees = 100, n.samples = 150, n.burn = 100, n.chains = 2, seed = 1)
  ci <- predict(fit, te$x, interval = "credible")
  rmse <- sqrt(mean((ci[, "fit"] - te$f)^2))
  # Over 30 seeds: RMSE 0.57 to 0.69 (the sd of f is about 4.8), coverage
  # 0.95 to 0.99, mean sigma 0.86 to 0.92, split share 0.61 to 0.74.
  expect_lt(rmse, 1.1)
  expect_gt(mean(te$f >= ci[, "lwr"] & te$f <= ci[, "upr"]), 0.85)
  expect_equal(mean(fit$sigma), 1, tolerance = 0.3)
  # The five predictors that matter take nearly all the splits.
  d2 <- .bart_friedman(500L, p = 10L, seed = 3L)
  fit2 <- bart(d2$x, d2$y, n.trees = 100, n.samples = 100, n.burn = 100, seed = 1)
  share <- colSums(fit2$varcount) / sum(fit2$varcount)
  expect_gt(sum(share[1:5]), 0.45)
  # Likelihood-drawn cuts fit the same function.
  fl <- bart(d$x, d$y, n.trees = 100, n.samples = 150, n.burn = 100, n.chains = 2, seed = 1,
             proposal = "likelihood")
  expect_lt(sqrt(mean((predict(fl, te$x) - te$f)^2)), 1.1)
  expect_gt(stats::cor(predict(fl, te$x), ci[, "fit"]), 0.98)
  expect_error(bart(d$x, d$y, proposal = "nope"), "should be one of")
  # "auto" picks by the number of rows.
  expect_identical(fit$proposal, "uniform")
  big <- .bart_friedman(4000L)
  fb <- bart(big$x, big$y, n.trees = 5, n.samples = 5, n.burn = 5, seed = 1)
  expect_identical(fb$proposal, "likelihood")
  expect_output(print(fit2), "bart fit")
  expect_output(print(summary(fit2)), "Share of splits")
})

test_that("binomial fits return probabilities on both scales", {
  set.seed(6)
  n <- 400
  x <- matrix(stats::runif(n * 3), n, 3)
  pr <- stats::pnorm(4 * (x[, 1] - 0.5))
  y <- stats::rbinom(n, 1, pr)
  fit <- bart(x, y, family = "binomial", n.trees = 50, n.samples = 100, n.burn = 50, seed = 1)
  p <- predict(fit, x)
  expect_true(all(p > 0 & p < 1))
  expect_equal(p, fit$fitted.values, tolerance = 1e-9)
  expect_lt(sqrt(mean((p - pr)^2)), 0.15)      # 0.077 to 0.091 over 30 seeds
  lk <- predict(fit, x, type = "link")
  expect_equal(lk, fit$linear.predictors, tolerance = 1e-9)
  # The mean probability is not the probability at the mean link.
  expect_gt(stats::cor(stats::pnorm(lk), p), 0.99)
  expect_null(fit$sigma)
  # Factor and logical responses; the second level is the event.
  ff <- bart(x, factor(ifelse(y == 1, "yes", "no")), family = "binomial", n.trees = 50,
             n.samples = 100, n.burn = 50, seed = 1)
  expect_identical(ff$fitted.values, fit$fitted.values)
  expect_error(bart(x, y + 1, family = "binomial"), "binary")
  expect_error(bart(x, rep(1, n), family = "binomial"), "single class")
  expect_error(predict(fit, x, interval = "prediction"), "gaussian")
  # An offset moves the starting point, not the fitted probabilities by much.
  fo <- bart(x, y, family = "binomial", offset = stats::qnorm(mean(y)), n.trees = 50,
             n.samples = 100, n.burn = 50, seed = 1)
  expect_gt(stats::cor(fo$fitted.values, fit$fitted.values), 0.98)
})

test_that("formula, data-frame and matrix interfaces agree, and factors work", {
  d <- .bart_friedman(200L)
  df <- data.frame(y = d$y, d$x)
  small <- list(n.trees = 15, n.samples = 20, n.burn = 10, seed = 2)
  fm <- do.call(bart, c(list(d$x, d$y), small))
  ff <- do.call(bart, c(list(y ~ ., data = df), small))
  fd <- do.call(bart, c(list(df[, -1], d$y), small))
  expect_identical(ff$fitted.values, fm$fitted.values)
  expect_identical(fd$fitted.values, fm$fitted.values)
  expect_equal(predict(ff, df[1:5, ]), predict(fm, d$x[1:5, ]))
  expect_s3_class(ff, "bart_rr")

  df$g <- factor(sample(c("a", "b", "c"), 200, replace = TRUE))
  df$y <- df$y + 3 * (df$g == "c")
  fg <- do.call(bart, c(list(y ~ ., data = df), small))
  expect_true(all(c("gb", "gc") %in% colnames(fg$varcount)))
  expect_length(predict(fg, df[1:4, ]), 4L)
  bad <- df[1:2, ]
  bad$g <- factor(c("a", "zzz"))
  expect_error(predict(fg, bad), "not seen in training")
  # A two-valued column has exactly one cut point.
  expect_length(fg$cuts$gb, 1L)
})

test_that("missing predictor values follow the shared rules", {
  d <- .bart_friedman(200L)
  x <- d$x
  x[c(3, 50), 2] <- NA
  small <- list(n.trees = 15, n.samples = 20, n.burn = 10, seed = 2)
  expect_warning(fi <- do.call(bart, c(list(x, d$y), small)), "median-imputed")
  expect_length(fi$fitted.values, 200L)
  xn <- d$x[1:4, ]
  xn[2, 1] <- NA
  expect_false(anyNA(suppressWarnings(predict(fi, xn))))
  expect_warning(fo <- do.call(bart, c(list(x, d$y, na.action = "omit"), small)), "dropped")
  expect_length(fo$fitted.values, 198L)
  # After a fit without missing values, a row with one predicts NA.
  fc <- do.call(bart, c(list(d$x, d$y), small))
  expect_identical(is.na(suppressWarnings(predict(fc, xn))), c(FALSE, TRUE, FALSE, FALSE))
  expect_error(bart(d$x, replace(d$y, 1, NA)), "missing or non-finite")
})

test_that("cut points and bins follow their definitions", {
  # Few distinct values: midpoints.
  expect_identical(.bart_cuts(c(0, 1, 1, 0), 100L), 0.5)
  expect_identical(.bart_cuts(c(3, 1, 2, 2), 100L), c(1.5, 2.5))
  expect_identical(.bart_cuts(rep(2, 5), 100L), numeric(0))
  expect_identical(.bart_cuts(1:20, 100L), 1:19 + 0.5)
  # More than 20: an even grid even when midpoints would do; with usequants,
  # the midpoints.
  expect_equal(.bart_cuts(1:21, 4L), c(5, 9, 13, 17))
  expect_equal(.bart_cuts(1:41, 100L), 1 + 40 * (1:100) / 101)
  expect_identical(.bart_cuts(1:41, 100L, usequants = TRUE), 1:40 + 0.5)
  # Many distinct values: an even grid strictly inside the range, or quantiles.
  x <- c(0, 10, stats::runif(500, 0, 10))
  g <- .bart_cuts(x, 4L)
  expect_equal(g, c(2, 4, 6, 8))
  q <- .bart_cuts(x, 4L, usequants = TRUE)
  expect_equal(q, as.numeric(stats::quantile(x, (1:4) / 5)))
  # A bin is the number of cut points below the value; "x <= cut" is "bin < index".
  xb <- .bart_bin(cbind(x), list(g))
  expect_identical(as.integer(xb), as.integer(findInterval(x, g, left.open = TRUE)))
  expect_true(all((x <= g[2]) == (xb[, 1] <= 1L)))
  # The stored trees name only cut points that exist.
  d <- .bart_friedman(150L)
  fit <- bart(d$x, d$y, n.trees = 10, n.samples = 10, n.burn = 10, numcut = 7L, seed = 1)
  code <- fit$trees$code[fit$trees$code >= 0]
  expect_true(all(code %% 256L < 7L))
  expect_true(all(code %/% 256L < 5L))
  expect_error(bart(d$x, d$y, numcut = 300L), "at most 255")
  expect_error(bart(d$x, d$y, n.trees = 0), "n.trees")
  expect_error(bart(d$x, d$y, base = 1.5), "base")
})
