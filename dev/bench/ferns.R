# Benchmark ferns() against rFerns::rFerns().
#
#   Rscript dev/bench/ferns.R [timing|agreement|ordered|all]
#
# Part 1 (timing): per-call time of the fit (which includes the out-of-bag
# scores) and of prediction on new rows, for n = 300, 1000, 5000, p = 10 and
# 40 (half numeric, half 5-level factors), K = 2 and 4 classes, 500 ferns of
# depth 5, at 1 and 4 threads. Each figure is the median over 20 runs of a
# system.time() loop of `reps` calls, divided by `reps`.
#
# Part 2 (agreement): over 200 seeds, the out-of-bag accuracy and the mean
# (over rows) of the largest class score, out of bag and on a held-out set,
# for both packages on iris and on a simulated two-class set, with a
# Wilcoxon rank-sum and a Kolmogorov-Smirnov test of each pair.
#
# Part 3 (ordered): over 60 seeds, out-of-bag accuracy of rFerns and of
# ferns() with ordered = "subset" (the default) and "threshold", on n = 400
# rows with one 6-level ordered factor and two noise numerics, when the class
# depends on the level monotonically, alternately (odd vs even levels), or not
# at all.
#
# Needs roadrunner and rFerns installed; no other packages.

suppressPackageStartupMessages({
  library(roadrunner)
  library(rFerns)
})
what <- commandArgs(trailingOnly = TRUE)
what <- if (length(what)) what[1] else "all"

make_data <- function(n, p, K, seed = 1) {
  set.seed(seed)
  x <- as.data.frame(matrix(rnorm(n * p), n, p))
  fac <- seq(2, p, by = 2)
  for (j in fac) x[[j]] <- factor(sample(letters[1:5], n, TRUE))
  eta <- x[[1]] + 0.5 * x[[3]] + (x[[2]] %in% c("a", "b"))
  cut <- stats::quantile(eta + rnorm(n, sd = 0.5), probs = seq(0, 1, length.out = K + 1))
  y <- cut(eta + rnorm(n, sd = 0.5), breaks = c(-Inf, cut[2:K], Inf), labels = LETTERS[1:K])
  list(x = x, y = factor(y))
}

per_call <- function(f, runs = 20L) {
  t1 <- system.time(f())[["elapsed"]]
  reps <- max(1L, as.integer(ceiling(0.02 / max(t1, 1e-4))))
  tt <- vapply(seq_len(runs), function(i) {
    system.time(for (r in seq_len(reps)) f())[["elapsed"]]
  }, numeric(1))
  1000 * stats::median(tt) / reps
}

timing <- function() {
  rows <- list()
  for (n in c(300L, 1000L, 5000L)) for (p in c(10L, 40L)) for (K in c(2L, 4L)) {
    d <- make_data(n, p, K)
    nd <- make_data(n, p, K, seed = 2)$x
    for (th in c(1L, 4L)) {
      fit_rr <- function() ferns(d$x, d$y, ferns = 500, depth = 5, nthreads = th)
      fit_rf <- function() rFerns(d$x, d$y, ferns = 500, depth = 5, threads = th)
      m_rr <- fit_rr()
      m_rf <- fit_rf()
      pr_rr <- function() predict(m_rr, nd, type = "scores")
      pr_rf <- function() predict(m_rf, nd, scores = TRUE)
      r <- data.frame(n = n, p = p, K = K, threads = th,
                      fit_ferns = per_call(fit_rr), fit_rFerns = per_call(fit_rf),
                      pred_ferns = per_call(pr_rr), pred_rFerns = per_call(pr_rf))
      rows[[length(rows) + 1L]] <- r
      print(r, row.names = FALSE, digits = 3)
    }
  }
  tab <- do.call(rbind, rows)
  tab$fit_ratio <- tab$fit_rFerns / tab$fit_ferns
  tab$pred_ratio <- tab$pred_rFerns / tab$pred_ferns
  cat("\nPer-call time in ms (median of 20 runs); ratio = rFerns / ferns\n")
  print(tab, row.names = FALSE, digits = 3)
  invisible(tab)
}

agreement <- function(nseed = 200L) {
  set.seed(10)
  n <- 400
  two <- data.frame(a = rnorm(n), b = rnorm(n), c = runif(n),
                    f = factor(sample(c("p", "q", "r"), n, TRUE)))
  two_y <- factor(ifelse(two$a + two$b + (two$f == "p") + rnorm(n, sd = 0.5) > 0.3,
                         "yes", "no"))
  ir <- seq(1, 150, by = 2)
  sets <- list(
    iris = list(x = iris[ir, 1:4], y = iris$Species[ir], nx = iris[-ir, 1:4]),
    two_class = list(x = two[1:200, ], y = two_y[1:200], nx = two[201:400, ])
  )
  mean_max <- function(s) mean(apply(s, 1, max), na.rm = TRUE)
  for (nm in names(sets)) {
    d <- sets[[nm]]
    res <- matrix(NA_real_, nseed, 6, dimnames = list(NULL, c(
      "acc_ferns", "acc_rFerns", "oobmax_ferns", "oobmax_rFerns", "newmax_ferns", "newmax_rFerns")))
    for (s in seq_len(nseed)) {
      f <- ferns(d$x, d$y, ferns = 500, depth = 5, seed = s, nthreads = 1)
      set.seed(s)
      m <- rFerns(d$x, d$y, ferns = 500, depth = 5, threads = 1)
      res[s, ] <- c(1 - f$oob_error, 1 - m$oobErr,
                    mean_max(f$oob_scores), mean_max(as.matrix(predict(m, scores = TRUE))),
                    mean_max(predict(f, d$nx, type = "scores")),
                    mean_max(as.matrix(predict(m, d$nx, scores = TRUE))))
    }
    cat(sprintf("\n%s: %d seeds, 500 ferns of depth 5\n", nm, nseed))
    for (q in c("acc", "oobmax", "newmax")) {
      a <- res[, paste0(q, "_ferns")]
      b <- res[, paste0(q, "_rFerns")]
      w <- suppressWarnings(stats::wilcox.test(a, b))
      k <- suppressWarnings(stats::ks.test(a, b))
      cat(sprintf("  %-7s ferns %.4f (sd %.4f)  rFerns %.4f (sd %.4f)  Wilcoxon p = %.3f  KS p = %.3f\n",
                  q, mean(a), stats::sd(a), mean(b), stats::sd(b), w$p.value, k$p.value))
    }
  }
}

ordered_study <- function(nseed = 60L, n = 400L) {
  prob <- list(monotone = seq(0.2, 0.8, length.out = 6),
               alternating = rep(c(0.8, 0.2), 3),
               noise = rep(0.5, 6))
  cat("\nOrdered factor with 6 levels, n = 400, 500 ferns of depth 5, OOB accuracy over",
      nseed, "seeds: mean (sd)\n")
  for (sig in names(prob)) {
    acc <- matrix(NA_real_, nseed, 3, dimnames = list(NULL, c("rFerns", "subset", "threshold")))
    for (s in seq_len(nseed)) {
      set.seed(1000 + s)
      o <- factor(sample(1:6, n, TRUE), levels = 1:6, ordered = TRUE)
      x <- data.frame(o = o, z1 = rnorm(n), z2 = rnorm(n))
      y <- factor(ifelse(runif(n) < prob[[sig]][as.integer(o)], "yes", "no"))
      set.seed(s)
      acc[s, "rFerns"] <- 1 - rFerns(x, y, ferns = 500, depth = 5, threads = 1)$oobErr
      acc[s, "subset"] <- 1 - ferns(x, y, ferns = 500, depth = 5, ordered = "subset",
                                    seed = s, nthreads = 1)$oob_error
      acc[s, "threshold"] <- 1 - ferns(x, y, ferns = 500, depth = 5, ordered = "threshold",
                                       seed = s, nthreads = 1)$oob_error
    }
    cat(sprintf("  %-11s rFerns %.3f (%.3f)  subset %.3f (%.3f)  threshold %.3f (%.3f)\n", sig,
                mean(acc[, 1]), stats::sd(acc[, 1]), mean(acc[, 2]), stats::sd(acc[, 2]),
                mean(acc[, 3]), stats::sd(acc[, 3])))
  }
}

if (what %in% c("timing", "all")) timing()
if (what %in% c("agreement", "all")) agreement()
if (what %in% c("ordered", "all")) ordered_study()
