# Simulation-based calibration of bart() (Talts et al. 2018, arXiv:1804.06788).
#
# Draw a forest (and sigma) from the prior, draw data from that forest, fit
# bart() with the same prior, and note the rank of each true value among the
# posterior draws. If, and only if, the sampler targets the right posterior,
# are the ranks uniform for every quantity looked at. One wrong acceptance
# ratio, prior constant or leaf draw bends them.
#
# The prior is written here from its description in ?bart and
# dev/lean/core/README-bart.md, in plain R, and shares no code with bart().
#
#   Rscript dev/trust/bart_sbc.R [replicates per design] [cores] [seed]
#
# The chains are long and thinned hard: ranks also bend when a chain has not
# mixed, and that is not what is tested here.
#
# Exits with status 1 when a design fails, or when the control (a fit with a
# deliberately wrong prior, which must be caught) passes.
suppressMessages(library(roadrunner))
arg <- as.integer(commandArgs(TRUE))
R <- if (length(arg) >= 1) arg[1] else 2000L
cores <- if (length(arg) >= 2) arg[2] else 2L
seed <- if (length(arg) >= 3) arg[3] else 1L
L <- 99L                                  # posterior draws kept per fit
m <- 3L; base <- 0.95; power <- 2         # few trees: the chains mix fast

# ---- the prior ---------------------------------------------------------------
# An attribute is list(type = "num", ncut), list(type = "cat", nlev); `na` says
# that it has missing values. A missingness indicator is a "num" with one cut.
# `st` holds what is still available: c(lo, hi) of the cuts, or the level set.
avail <- function(a, s) if (a$type == "num") s[2] > s[1] else length(s) >= 2L
draw_tree <- function(att, st, codes, rows, depth, tau) {
  ok <- which(mapply(avail, att, st))
  if (!length(ok) || runif(1) >= base * (1 + depth)^(-power))
    return(list(fit = replace(numeric(nrow(codes)), rows, rnorm(1, 0, sqrt(tau))),
                splits = 0L, valid = length(rows) > 0L))
  v <- ok[sample.int(length(ok), 1)]
  a <- att[[v]]; sl <- sr <- st; z <- codes[rows, v]
  if (a$type == "num") {
    cut <- st[[v]][1] + sample.int(st[[v]][2] - st[[v]][1], 1) - 1L
    left <- z <= cut; sl[[v]][2] <- cut; sr[[v]][1] <- cut + 1L
  } else {                                # a uniform split into two non-empty groups
    lev <- st[[v]]
    repeat { g <- runif(length(lev)) < 0.5; if (any(g) && !all(g)) break }
    left <- z %in% lev[g]; left[is.na(z)] <- NA
    sl[[v]] <- lev[g]; sr[[v]] <- lev[!g]
  }
  if (a$na) left[is.na(left)] <- runif(1) < 0.5
  l <- draw_tree(att, sl, codes, rows[left], depth + 1, tau)
  r <- draw_tree(att, sr, codes, rows[!left], depth + 1, tau)
  list(fit = l$fit + r$fit, splits = 1L + l$splits + r$splits, valid = l$valid && r$valid)
}
draw_forest <- function(att, codes, tau) {  # a tree with an empty leaf has prior 0
  st <- lapply(att, function(a) if (a$type == "num") c(0L, a$ncut) else seq_len(a$nlev))
  f <- 0; s <- 0L
  for (j in seq_len(m)) {
    repeat { t <- draw_tree(att, st, codes, seq_len(nrow(codes)), 0, tau); if (t$valid) break }
    f <- f + t$fit; s <- s + t$splits
  }
  list(f = f, splits = s)
}

# ---- one replicate -------------------------------------------------------------
rank_of <- function(truth, draws)           # ties broken at random
  sum(draws < truth) + sample.int(sum(draws == truth) + 1L, 1) - 1L
one <- function(i, d, wrong = FALSE) {
  set.seed(seed * 1e6 + i)
  n <- 25L                                # little data, for the same reason
  x1 <- sample(6L, n, TRUE); x1[1:6] <- 1:6; x2 <- sample(4L, n, TRUE); x2[1:4] <- 1:4
  g <- sample(d$nlev, n, TRUE); g[seq_len(d$nlev)] <- seq_len(d$nlev)
  if (d$na) { x1[7:12] <- NA; g[11:15] <- NA }
  gauss <- d$family == "gaussian"
  if (gauss) { x1 <- c(x1, x1[1:2]); x2 <- c(x2, x2[1:2]); g <- c(g, g[1:2]) }
  codes <- cbind(x1 - 1L, x2 - 1L)
  att <- list(list(type = "num", ncut = 5L, na = d$na), list(type = "num", ncut = 3L, na = FALSE))
  x <- data.frame(x1 = x1 / 2, x2 = x2 * 3)
  if (d$native) {
    codes <- cbind(codes, g); x$g <- factor(g, seq_len(d$nlev))
    att <- c(att, list(list(type = "cat", nlev = d$nlev, na = d$na)))
  }
  if (d$na) for (v in if (d$native) c(1, 3) else 1) {   # one indicator per pattern
    codes <- cbind(codes, as.integer(is.na(codes[, v])))
    att <- c(att, list(list(type = "num", ncut = 1L, na = FALSE)))
  }
  arg <- list(x, n.trees = m, n.samples = L, n.burn = 2000L, n.thin = 100L, base = base,
              power = power, proposal = d$proposal, nthreads = 1L, seed = seed * 1e5 + i,
              family = d$family, encoding = if (d$native) "native" else "onehot",
              na.action = if (d$na) "na.learn" else "impute")
  if (gauss) {
    # bart() scales its prior by the range of y. Two extra rows with y = -A, A
    # and a weight of almost zero fix that range before the data are drawn.
    # They add nothing to the fit, but each adds 1 to the degrees of freedom
    # of sigma^2, so the prior of sigma^2 to draw from has nu + 2 of them.
    A <- 60; k <- 30; nu <- 8; sigest <- 4
    lambda <- sigest^2 * qchisq(0.1, nu) / nu
    s2 <- nu * lambda / rchisq(1, nu + 2)
    tr <- draw_forest(att, codes, (A / (k * sqrt(m)))^2)
    w <- c(rexp(n) + 0.2, 1e-12, 1e-12)
    y <- c((tr$f + rnorm(n + 2) * sqrt(s2 / w))[seq_len(n)], -A, A)
    if (max(abs(y)) > A) return(NULL)       # dropping by y alone keeps ranks uniform
    arg <- c(arg, list(y = y, weights = w, k = if (wrong) 2 * k else k,
                       sigdf = nu, sigquant = 0.9, sigest = sigest))
  } else {
    k <- 3
    tr <- draw_forest(att, codes, (3 / (k * sqrt(m)))^2)
    y <- as.integer(runif(n) < pnorm(tr$f))
    if (all(y == y[1])) return(NULL)        # one class: bart() refuses
    arg <- c(arg, list(y = y, k = if (wrong) 2 * k else k))
  }
  fit <- suppressWarnings(do.call(bart, arg))
  dr <- predict(fit, x[c(1, 2, 20), , drop = FALSE], type = "draws")
  tf <- if (gauss) tr$f else pnorm(tr$f)
  spl <- rowSums(fit$varcount) + if (is.null(fit$varcount.na)) 0 else rowSums(fit$varcount.na)
  c(f1 = rank_of(tf[1], dr[, 1]), f2 = rank_of(tf[2], dr[, 2]), f20 = rank_of(tf[20], dr[, 3]),
    splits = rank_of(tr$splits, spl), if (gauss) c(sigma = rank_of(sqrt(s2), fit$sigma)))
}

# ---- the designs ---------------------------------------------------------------
designs <- expand.grid(proposal = c("uniform", "likelihood"), native = c(FALSE, TRUE),
                       na = c(FALSE, TRUE), family = c("gaussian", "binomial"),
                       stringsAsFactors = FALSE)
designs$nlev <- 5L
designs <- rbind(designs, data.frame(proposal = "likelihood", native = TRUE, na = c(FALSE, TRUE),
                                     family = "gaussian", nlev = 10L))  # over 8: guided proposal
check <- function(d, wrong = FALSE) {
  r <- parallel::mclapply(seq_len(R), one, d = d, wrong = wrong, mc.cores = cores)
  bad <- vapply(r, inherits, TRUE, "try-error")
  if (any(bad)) stop(r[[which(bad)[1]]])
  r <- do.call(rbind, r)
  p <- apply(r, 2, function(z)
    suppressWarnings(chisq.test(tabulate(z %/% 10L + 1L, 10L))$p.value))
  cover <- colMeans(r >= 5 & r < 95)
  list(p = p, cover = cover)
}
fails <- 0L
limit <- 0.01 / (5 * nrow(designs))
cat(sprintf("%d data sets per design; p-values of uniform ranks (fails below %.1e)\n", R, limit))
report <- function(lab, z)
  cat(sprintf("%-42s", lab), paste(names(z$p), sprintf("%.3f", z$p)),
      sprintf("| 90%% intervals cover %.1f-%.1f%%\n", 100 * min(z$cover), 100 * max(z$cover)))
for (i in seq_len(nrow(designs))) {
  d <- designs[i, ]
  z <- check(d)
  report(paste(d$family, d$proposal, if (d$native) paste0("factor(", d$nlev, ")"),
               if (d$na) "missing"), z)
  if (any(z$p < limit)) { cat("   ^ FAILED\n"); fails <- fails + 1L }
}
z <- check(designs[1, ], wrong = TRUE)
report("control: wrong prior, must be caught", z)
if (all(z$p >= limit)) { cat("   ^ FAILED: the check has no power\n"); fails <- fails + 1L }
if (fails) quit(status = 1)
cat("All designs pass and the control was caught.\n")
