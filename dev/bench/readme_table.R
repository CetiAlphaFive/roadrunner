## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its figures (man/figures/README-speed.png at one thread, README-speed-threads.png
## at the highest thread count): a race with one lane per learner, showing how far the one
## reference package it is named with has got when roadrunner finishes. README-accuracy.png
## compares their held-out errors. Needs the png package.
##
## Run from the package source directory:  Rscript dev/bench/readme_table.R
## Environment: CSV (input), PNG (chart file), MD (table file; default stdout).
csv <- Sys.getenv("CSV", "dev/bench/readme_bench.csv")
png_file <- Sys.getenv("PNG", "man/figures/README-speed.png")
md_file <- Sys.getenv("MD", "")
d <- utils::read.csv(csv, stringsAsFactors = FALSE)

secs <- function(s) {
  ifelse(s >= 10, sprintf("%.0f s", s),
    ifelse(s >= 1, sprintf("%.1f s", s),
      ifelse(s >= 0.01, sprintf("%.0f ms", s * 1e3),
        ifelse(s >= 0.001, sprintf("%.1f ms", s * 1e3), sprintf("%.2f ms", s * 1e3)))))
}
times <- function(x) ifelse(x >= 9.95, sprintf("%.0f×", x), ifelse(x < 0.995, sprintf("%.2f×", x), sprintf("%.1f×", x)))
pair <- function(ours, ref) sprintf("%s / %s (%s)", secs(ours), secs(ref), times(ref / ours))

## The function each learner is compared with.
ref_fun <- c(ares = "earth::earth()", krls = "KRLS::krls()", plda = "penalizedLDA::PenalizedLDA()", ols = "stats::lm()",
             logreg = "stats::glm()", bgam = "mboost::gamboost()", bart = "dbarts::bart()", frf = "ranger::ranger()",
             boosted_trees = "catboost::catboost.train()", ferns = "rFerns::rFerns()", enet = "glmnet::cv.glmnet()",
             hal = "hal9001::fit_hal()", svm = "e1071::svm()", mlp = "nnet::nnet()", cart = "rpart::rpart()",
             lda = "MASS::lda()", qda = "MASS::qda()", meep = "SuperLearner::SuperLearner()")
## The name of each algorithm, for the figure.
algo <- c(ares = "MARS", krls = "Kernel Least Squares", plda = "Penalized LDA", ols = "Linear Regression",
          logreg = "Logistic Regression", bgam = "Boosted GAM", bart = "Bayesian Trees (BART)", frf = "Random Forest",
          boosted_trees = "Boosted Trees", ferns = "Random Ferns", enet = "Elastic Net", hal = "Highly Adaptive Lasso",
          svm = "Support Vector Machine", mlp = "Neural Network", cart = "Classification Tree",
          lda = "Linear Discriminant", qda = "Quadratic Discriminant", meep = "Stacked Ensemble")
tasks <- unique(d$task)
hi <- max(d$threads)
get <- function(tn, pkg_is_ours, th, col) {
  r <- d[d$task == tn & (d$package == "roadrunner") == pkg_is_ours & d$threads == th, ]
  if (nrow(r)) r[[col]][1] else NA_real_
}
rows <- lapply(tasks, function(tn) {
  o <- d[d$task == tn & d$package == "roadrunner", ][1, ]
  r <- d[d$task == tn & d$package != "roadrunner", ][1, ]
  ## a reference without a thread option was also timed at the high count if the BLAS is threaded
  ref_hi <- max(d$threads[d$task == tn & d$package != "roadrunner"])
  fit_hi <- if (o$threaded) {
    paste0(pair(get(tn, TRUE, hi, "fit_s"), get(tn, FALSE, ref_hi, "fit_s")), if (!r$threaded) " †" else "")
  } else {
    "one thread only"
  }
  ref_name <- ref_fun[[sub("[()]+$", "", o$fitter)]]
  data.frame(
    task = tn, regression = o$metric == "MSE", fitter = o$fitter, ref = ref_name, what = o$what,
    size = sprintf("%s × %d", format(o$n_train, big.mark = ","), o$p),
    fit1 = pair(get(tn, TRUE, 1L, "fit_s"), get(tn, FALSE, 1L, "fit_s")),
    fit_hi = fit_hi,
    acc = sprintf("%s: %s / %s", o$metric, formatC(o$value, digits = 3, format = "fg", flag = "#"),
                  formatC(r$value, digits = 3, format = "fg", flag = "#")),
    speedup = get(tn, FALSE, 1L, "fit_s") / get(tn, TRUE, 1L, "fit_s"),
    speedup_hi = if (o$threaded) get(tn, FALSE, ref_hi, "fit_s") / get(tn, TRUE, hi, "fit_s") else NA_real_,
    ref_serial = !r$threaded,
    metric = o$metric, err = o$value, err_ref = r$value,
    stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)

md <- c(
  sprintf("| Fitter | Reference | Task | Rows × columns | Fit, 1 thread | Fit, %d threads | Accuracy |", hi),
  "|:---|:---|:---|:---|---:|---:|:---|",
  sprintf("| `%s` | `%s` | %s | %s | %s | %s | %s |", tab$fitter, tab$ref, tab$what, tab$size,
          tab$fit1, tab$fit_hi, tab$acc))
if (nzchar(md_file)) writeLines(md, md_file) else writeLines(md)

## ---- figure -----------------------------------------------------------------
## A race: every lane is as long as the reference package's fit, and the bar is how far it
## has got when roadrunner finishes (roadrunner's time / its time, a linear scale). A bar that
## ran past the finish line would be a fit where roadrunner is slower.
if (anyDuplicated(tab[c("fitter", "regression")]))
  stop("the figure takes one classification and one regression task per learner; run readme_bench.R with TASKS=main")
avg <- sort(tapply(log2(tab$speedup), tab$fitter, mean))    # slowest at the bottom, same order in every figure
n <- length(avg)
## colours of the hex logo: the bird's dark plumage and the gold of the lettering
sage <- "#ABBB8B"; ink <- "#3B1F1F"; sand <- "#DCD2A6"
col <- c(classification = "#5B2A2A", regression = "#F2B91D")
bare <- sub("[()]+$", "", names(avg))
bird <- png::readPNG("dev/bench/roadrunner_bird.png")       # cut from man/figures/roadrunner_hex.png

race <- function(file, speedup, threads, marked = character()) {
  spd <- sapply(names(col), function(k) {
    t <- tab$regression == (k == "regression")
    speedup[t][match(names(avg), tab$fitter[t])]
  })
  wd <- 2000; yl <- c(-3.3, n + 4.4); ht <- round(84 * diff(yl))
  grDevices::png(file, width = wd, height = ht, res = 220, type = "cairo")
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(0, 0, 0, 0), bg = sage, family = "sans")
  graphics::plot(NA, xlim = c(0, 100), ylim = yl, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  txt <- function(x, y, label, cex, adj = 0.5, font = 1) {
    graphics::text(x, y, label, adj = c(adj, 0.5), cex = cex, font = font, col = ink)
  }
  x0 <- 35; end <- 81; bottom <- 0.35; top <- n + 0.65
  ## the finish line sits at the right end, or further left if a reference beat roadrunner
  slow <- min(speedup)
  finish <- x0 + (end - x0) / (if (slow < 1) 1.12 / slow else 1)
  at <- function(share) x0 + (finish - x0) * share
  graphics::rect(x0, bottom, end, top, col = sand, border = NA)
  graphics::segments(x0, 0:n + 0.5, end, col = sage, lwd = 2)
  sq <- seq(bottom, top, length.out = 45)                   # the chequered finish line
  for (m in 0:1) {
    graphics::rect(finish + 0.75 * m, sq[-45], finish + 0.75 * (m + 1), sq[-1], border = NA,
                   col = ifelse((1:44 + m) %% 2 == 1, "white", ink))
  }
  graphics::segments(x0, bottom, x0, top, col = ink, lwd = 3)
  for (i in seq_len(n)) {
    two <- !anyNA(spd[i, ])
    for (k in names(col)) if (!is.na(s <- spd[i, k])) {
      y <- i + if (two) c(classification = 0.21, regression = -0.21)[[k]] else 0
      graphics::rect(x0, y - 0.17, at(1 / s), y + 0.17, col = col[[k]], border = ink, lwd = 1.2)
      txt(at(1 / s) + 0.8, y, times(s), 0.72, adj = 0, font = 2)
    }
  }
  ## y axis: the algorithm, then the two functions
  txt(x0 - 1, n + 1.72, "Algorithm", 1, adj = 1, font = 2)
  txt(x0 - 1, n + 1.1, "roadrunner vs other package", 0.76, adj = 1)
  txt(x0 - 1, seq_len(n) + 0.19, algo[bare], 0.92, adj = 1, font = 2)
  txt(x0 - 1, seq_len(n) - 0.23, paste0(bare, " vs ", sub("[()]+$", "", ref_fun[bare]), ifelse(names(avg) %in% marked, "\u2020", "")),
      0.68, adj = 1)
  ## x axis
  graphics::segments(at(0:4 / 4), bottom, at(0:4 / 4), bottom - 0.16, col = ink, lwd = 2)
  txt(at(0:4 / 4), -0.15, c("Start", "25%", "50%", "75%", "Finish"), 0.86, font = 2)
  txt(at(0.5), -1, "How far the other package has got", 1, font = 2)
  txt(at(0.5), -1.75, "30\u00d7 means it takes 30 times as long to fit", 0.76)
  if (length(marked)) txt(at(0.5), -2.45, "\u2020 has no thread option of its own", 0.76)
  ## the legend, on the track's empty top right: the biggest speed-ups (shortest bars) are up there
  graphics::rect(finish - 17.5, n - 1.3, finish - 1.6, n + 0.3, col = "#F6EFD9", border = ink, lwd = 1.5)
  ky <- n + c(-0.12, -0.88)
  graphics::rect(finish - 16.6, ky - 0.2, finish - 14.4, ky + 0.2, col = col, border = ink, lwd = 1.2)
  txt(finish - 13.5, ky, c("Classification", "Regression"), 0.84, adj = 0)
  bw <- 16.6; bh <- bw / 100 * wd * nrow(bird) / ncol(bird) / ht * diff(yl); by <- (n + 1) / 2 - 2.3
  graphics::rasterImage(bird, 82.9, by, 82.9 + bw, by + bh)
  txt(91.2, by - 0.9, "roadrunner\nfinishes here", 0.84, font = 2)
  txt(3, n + 3.65, "When roadrunner crosses the finish line...", 1.6, adj = 0, font = 2)
  txt(3, n + 2.65, sprintf("...this is how far the other package has got, with %s.", threads), 1.08, adj = 0)
  cat("wrote", file, "\n", file = stderr())
}
race(png_file, tab$speedup, "one thread each")
race(sub("[.]png$", "-threads.png", png_file), tab$speedup_hi, sprintf("up to %d threads each", hi), unique(tab$fitter[tab$ref_serial]))

## ---- accuracy figure --------------------------------------------------------
## Held-out error against the reference's, as a lollipop from a centre line that means "the
## same". To the right roadrunner's error is lower. All three measures are errors.
accuracy <- function(file) {
  gain <- 100 * (1 - tab$err / tab$err_ref)
  f <- names(sort(tapply(gain, tab$fitter, mean)))          # most gained on top
  b <- sub("[()]+$", "", f)
  n <- length(f)
  wd <- 2000; yl <- c(-3.3, n + 4.4); ht <- round(84 * diff(yl))
  grDevices::png(file, width = wd, height = ht, res = 220, type = "cairo")
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(0, 0, 0, 0), bg = sage, family = "sans")
  graphics::plot(NA, xlim = c(0, 100), ylim = yl, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  txt <- function(x, y, label, cex, adj = 0.5, font = 1) {
    graphics::text(x, y, label, adj = c(adj, 0.5), cex = cex, font = font, col = ink)
  }
  x0 <- 35; end <- 80; mid <- (x0 + end) / 2; bottom <- 0.35; top <- n + 0.65
  lim <- max(4, 2 * ceiling(1.25 * max(abs(gain)) / 2))     # the same reach on both sides
  at <- function(g) mid + g / lim * (end - x0) / 2
  graphics::rect(x0, bottom, end, top, col = sand, border = NA)
  graphics::segments(x0, 0:n + 0.5, end, col = sage, lwd = 2)
  graphics::segments(mid, bottom, mid, top, col = ink, lwd = 3)
  for (j in seq_len(nrow(tab))) {
    i <- match(tab$fitter[j], f); k <- if (tab$regression[j]) "regression" else "classification"
    two <- sum(tab$fitter == tab$fitter[j]) == 2L
    y <- i + if (two) c(classification = 0.21, regression = -0.21)[[k]] else 0
    g <- gain[j]; same <- abs(g) < 0.05
    graphics::segments(mid, y, at(g), y, col = ink, lwd = 9, lend = 1)
    graphics::segments(mid, y, at(g), y, col = col[[k]], lwd = 6, lend = 1)
    graphics::points(at(g), y, pch = 21, bg = col[[k]], col = ink, cex = 1.45, lwd = 1.4)
    txt(at(g) + if (g < 0 && !same) -1.3 else 1.3, y, if (same) "same" else sprintf("%.1f%%", abs(g)), 0.72,
        adj = if (g < 0 && !same) 1 else 0, font = if (same) 1 else 2)
    v <- formatC(c(tab$err[j], tab$err_ref[j]), digits = 3, format = "fg", flag = "#")
    txt(end + 1.2, y, sprintf("%s vs %s", v[1], v[2]), 0.7, adj = 0, font = 2)
    txt(98.8, y, c(MSE = "MSE", "log loss" = "log loss", misclassification = "wrong")[[tab$metric[j]]], 0.66, adj = 1)
  }
  txt(x0 - 1, n + 1.72, "Algorithm", 1, adj = 1, font = 2)
  txt(x0 - 1, n + 1.1, "roadrunner vs other package", 0.76, adj = 1)
  txt(x0 - 1, seq_len(n) + 0.19, algo[b], 0.92, adj = 1, font = 2)
  txt(x0 - 1, seq_len(n) - 0.23, paste(b, "vs", sub("[()]+$", "", ref_fun[b])), 0.68, adj = 1)
  txt(c((x0 + mid) / 2, (mid + end) / 2), n + 1.1, c("\u2190 Other more accurate", "roadrunner more accurate \u2192"), 0.8, font = 2)
  txt(end + 1.2, n + 1.72, "Test error", 1, adj = 0, font = 2)
  txt(end + 1.2, n + 1.1, "roadrunner vs other", 0.76, adj = 0)
  tk <- lim * c(-1, -0.5, 0, 0.5, 1)
  graphics::segments(at(tk), bottom, at(tk), bottom - 0.16, col = ink, lwd = 2)
  txt(at(tk), -0.15, ifelse(tk == 0, "Same", sprintf("%g%%", abs(tk))), 0.86, font = 2)
  txt(mid, -1, "Difference in test error", 1, font = 2)
  txt(mid, -1.75, "Measured on new rows that neither package saw", 0.76)
  txt(mid, -2.45, "wrong = share of rows put in the wrong class", 0.76)
  graphics::rect(end - 17.1, 0.72, end - 1.2, 2.32, col = "#F6EFD9", border = ink, lwd = 1.5)
  ky <- 1.52 + c(0.38, -0.38)
  graphics::points(rep(end - 15.3, 2), ky, pch = 21, bg = col, col = ink, cex = 1.6, lwd = 1.4)
  txt(end - 13.5, ky, c("Classification", "Regression"), 0.84, adj = 0)
  bw <- 11; bh <- bw / 100 * wd * nrow(bird) / ncol(bird) / ht * diff(yl)
  graphics::rasterImage(bird, 87, n + 2.05, 87 + bw, n + 2.05 + bh)
  txt(3, n + 3.65, "Faster, and just as accurate", 1.6, adj = 0, font = 2)
  txt(3, n + 2.65, sprintf("roadrunner's error is lower or within %s%% in all %d comparisons.",
                           formatC(ceiling(max(0, -gain)), format = "d"), nrow(tab)), 1.08, adj = 0)
  cat("wrote", file, "\n", file = stderr())
}
accuracy(sub("speed[.]png$", "accuracy.png", png_file))
