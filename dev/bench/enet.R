# Benchmark and agreement study: enet() against glmnet::cv.glmnet().
#
# Run from the package root with roadrunner and glmnet installed:
#   Rscript dev/bench/enet.R            # speed table and agreement study
#   Rscript dev/bench/enet.R speed      # speed table only
#   Rscript dev/bench/enet.R agree      # agreement study only
#
# Speed: the call served is enet(x, y, alpha = 0.5, nfolds = 5, nthreads = 1)
# followed by predict(fit, x, s = "lambda.min", type = "response"), against
# cv.glmnet(x, y, family = "binomial", alpha = 0.5, nfolds = 5) and its
# predict(); x is a main-effects (p = 20) or model.matrix(~ .^2) design (p = 6,
# 45, 55, 210 from 3, 9, 10, 20 covariates); n = 300, 1000, 3000 with p = 6
# and 45 cover the typical use (a few hundred to a few thousand rows, 5 to 50
# columns, refitted many times). "call" columns time that whole call
# with the folds drawn at random; the fit columns give both packages the same
# foldid and time enet() on 1, 2, 4 and 8 threads (cv.glmnet runs on one
# thread: its parallel option needs a foreach backend). Times are per call,
# the median of 20 timed batches (each batch long enough for system.time to
# resolve it).
#
# Agreement: over 50 simulated data sets, the lambda.min chosen by each, and
# predictions at lambda.min, at glmnet's default convergence threshold and at
# a tight one (1e-12 on both sides); and the convergence error of each, at the
# same lambda, against glmnet's path converged to 1e-15.

suppressPackageStartupMessages({
  library(roadrunner)
  library(glmnet)
})

args <- commandArgs(trailingOnly = TRUE)
what <- if (length(args)) args[1] else "all"

make_data <- function(n, p, seed) {
  set.seed(seed)
  if (p == 20) {
    x <- matrix(rnorm(n * 20), n, 20)
  } else {
    k <- (sqrt(8 * p + 1) - 1) / 2  # k covariates give k + k(k - 1) / 2 columns
    d <- as.data.frame(matrix(rnorm(n * k), n, k))
    x <- model.matrix(~ .^2, d)[, -1]
  }
  eta <- 0.6 * x[, 1] - 0.5 * x[, 2] + 0.4 * x[, 3] + 0.3 * x[, ncol(x)]
  list(x = x, y = rbinom(n, 1, plogis(eta)), foldid = sample(rep_len(1:5, n)))
}

# Median per-call time over `reps` batches of calls to `f`.
time_call <- function(f, reps = 20L) {
  t1 <- system.time(f())[["elapsed"]]
  b <- max(1L, ceiling(0.05 / max(t1, 1e-4)))
  tt <- vapply(seq_len(reps), function(r) {
    system.time(for (i in seq_len(b)) f())[["elapsed"]] / b
  }, numeric(1))
  stats::median(tt)
}

speed_table <- function() {
  rows <- list()
  shapes <- rbind(expand.grid(p = c(6, 45), n = c(300, 1000, 3000)),
                  expand.grid(p = c(20, 55, 210), n = c(300, 1000, 5000)))
  for (r in seq_len(nrow(shapes))) {
    n <- shapes$n[r]
    p <- shapes$p[r]
    d <- make_data(n, p, seed = n + p)
    x <- d$x
    y <- d$y
    fid <- d$foldid
    g <- cv.glmnet(x, y, family = "binomial", alpha = 0.5, foldid = fid)
    e <- enet(x, y, alpha = 0.5, foldid = fid, nthreads = 1)
    fit_t <- function(nt) time_call(function() enet(x, y, alpha = 0.5, foldid = fid, nthreads = nt))
    rows[[length(rows) + 1L]] <- data.frame(
      n = n, p = ncol(x),
      glmnet_call = time_call(function() {
        f <- cv.glmnet(x, y, family = "binomial", alpha = 0.5, nfolds = 5)
        predict(f, x, s = "lambda.min", type = "response")
      }),
      enet_call = time_call(function() {
        f <- enet(x, y, alpha = 0.5, nfolds = 5, nthreads = 1)
        predict(f, x, s = "lambda.min", type = "response")
      }),
      glmnet_fit = time_call(function() cv.glmnet(x, y, family = "binomial", alpha = 0.5,
                                                  foldid = fid)),
      enet_fit_1t = fit_t(1L), enet_fit_2t = fit_t(2L), enet_fit_4t = fit_t(4L),
      enet_fit_8t = fit_t(8L),
      glmnet_pred = time_call(function() predict(g, x, s = "lambda.min", type = "response")),
      enet_pred = time_call(function() predict(e, x, s = "lambda.min", type = "response")))
    cat(sprintf("n = %4d, p = %3d done\n", n, ncol(x)))
  }
  tab <- do.call(rbind, rows)
  tab$call_speedup <- tab$glmnet_call / tab$enet_call
  ms <- setdiff(names(tab), c("n", "p", "call_speedup"))
  out <- tab
  out[ms] <- lapply(tab[ms], function(v) sprintf("%.2f", 1000 * v))
  out$call_speedup <- sprintf("%.1f", tab$call_speedup)
  cat("\nPer-call times in milliseconds (median of 20 batches)\n\n")
  cat("|", paste(names(out), collapse = " | "), "|\n")
  cat("|", paste(rep("---", ncol(out)), collapse = " | "), "|\n")
  for (i in seq_len(nrow(out)))
    cat("|", paste(out[i, ], collapse = " | "), "|\n")
  invisible(tab)
}

agreement <- function(nsets = 50L) {
  res <- NULL
  for (s in seq_len(nsets)) {
    d <- make_data(n = 300, p = 55, seed = 1000 + s)
    x <- d$x
    y <- d$y
    fid <- d$foldid
    # reference: glmnet's path converged tightly
    ref <- glmnet(x, y, family = "binomial", alpha = 0.5, control = list(thresh = 1e-15))
    for (thr in c(1e-7, 1e-12)) {
      g <- cv.glmnet(x, y, family = "binomial", alpha = 0.5, foldid = fid,
                     control = list(thresh = thr))
      e <- enet(x, y, alpha = 0.5, foldid = fid, thresh = thr, nthreads = 1)
      p_g <- predict(g, x, s = "lambda.min", type = "response")[, 1]
      p_e <- predict(e, x, s = "lambda.min")
      # predictions at glmnet's lambda.min from both paths: convergence error only
      p_same <- predict(e, x, s = g$lambda.min)
      # convergence error of each against the tightly converged path, at the same lambda
      p_ref <- predict(ref, x, s = g$lambda.min, type = "response")[, 1]
      p_g_own <- predict(g$glmnet.fit, x, s = g$lambda.min, type = "response")[, 1]
      res <- rbind(res, data.frame(
        set = s, thresh = thr,
        same_length = length(e$lambda) == length(g$lambda),
        lambda_rel = max(abs(e$lambda[1] / g$lambda[1] - 1)),
        min_same = e$index[["min"]] == g$index[1],
        min_diff = e$index[["min"]] - g$index[1],
        se_same = e$index[["1se"]] == g$index[2],
        pred_max = max(abs(p_e - p_g)),
        pred_same_lambda = max(abs(p_same - p_g)),
        err_glmnet = max(abs(p_g_own - p_ref)),
        err_enet = max(abs(p_same - p_ref))))
    }
  }
  for (thr in c(1e-7, 1e-12)) {
    r <- res[res$thresh == thr, ]
    cat(sprintf("\nthresh = %g on both sides, %d data sets (n = 300, p = 55)\n", thr, nrow(r)))
    cat(sprintf("  same path length:        %d / %d\n", sum(r$same_length), nrow(r)))
    cat(sprintf("  same lambda.min index:   %d / %d\n", sum(r$min_same), nrow(r)))
    if (any(!r$min_same))
      cat("    index differences:", paste(r$min_diff[!r$min_same], collapse = ", "), "\n")
    cat(sprintf("  same lambda.1se index:   %d / %d\n", sum(r$se_same), nrow(r)))
    cat(sprintf("  max |p_enet - p_glmnet| at each one's lambda.min: median %.2e, max %.2e\n",
                stats::median(r$pred_max), max(r$pred_max)))
    cat(sprintf("  max |p_enet - p_glmnet| at glmnet's lambda.min:   median %.2e, max %.2e\n",
                stats::median(r$pred_same_lambda), max(r$pred_same_lambda)))
    cat(sprintf("  error against glmnet at thresh 1e-15, same lambda: glmnet median %.2e max %.2e;",
                stats::median(r$err_glmnet), max(r$err_glmnet)),
        sprintf("enet median %.2e max %.2e\n", stats::median(r$err_enet), max(r$err_enet)))
    cat(sprintf("  enet error / glmnet error: median %.2f, max %.2f\n",
                stats::median(r$err_enet / r$err_glmnet), max(r$err_enet / r$err_glmnet)))
  }
  invisible(res)
}

if (what %in% c("all", "speed")) speed_table()
if (what %in% c("all", "agree")) agreement()
