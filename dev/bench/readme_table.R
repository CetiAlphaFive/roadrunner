## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its figure (man/figures/README-speed.png): a race with one lane per learner,
## showing how far the one reference package it is named with has got, at one thread, when
## roadrunner finishes. The table also has the highest thread count. Needs the png package.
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
avg <- sort(tapply(log2(tab$speedup), tab$fitter, mean))    # slowest at the bottom
n <- length(avg)
## colours of the hex logo: the bird's dark plumage and the gold of the lettering
sage <- "#ABBB8B"; ink <- "#3B1F1F"; sand <- "#DCD2A6"
col <- c(classification = "#5B2A2A", regression = "#F2B91D")
spd <- sapply(names(col), function(k) {
  t <- tab[tab$regression == (k == "regression"), ]
  t$speedup[match(names(avg), t$fitter)]
})
wd <- 2000; ht <- 440 + 70 * n; yl <- c(-1.6, n + 4.2)
grDevices::png(png_file, width = wd, height = ht, res = 220, type = "cairo")
graphics::par(mar = c(0, 0, 0, 0), bg = sage, family = "sans")
graphics::plot(NA, xlim = c(0, 100), ylim = yl, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
x0 <- 29; end <- 80; bottom <- 0.35; top <- n + 0.65
## the finish line sits at the right end, or further left if a reference beat roadrunner
finish <- x0 + (end - x0) / max(1, 1.12 / min(tab$speedup) * (min(tab$speedup) < 1))
at <- function(share) x0 + (finish - x0) * share
graphics::rect(x0, bottom, end, top, col = sand, border = NA)
graphics::segments(x0, 0:n + 0.5, end, col = sage, lwd = 2)
sq <- seq(bottom, top, length.out = 45)                     # the chequered finish line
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
    graphics::text(at(1 / s) + 0.7, y, times(s), adj = c(0, 0.5), cex = 0.6, font = 2, col = ink)
  }
}
bare <- sub("[()]+$", "", names(avg))
graphics::text(x0 - 1, seq_len(n) + 0.19, algo[bare], adj = c(1, 0.5), cex = 0.8, font = 2, col = ink)
graphics::text(x0 - 1, seq_len(n) - 0.22, paste(bare, "vs", sub("[()]+$", "", ref_fun[bare])), adj = c(1, 0.5), cex = 0.58,
               col = ink)
bird <- png::readPNG("dev/bench/roadrunner_bird.png")       # cut from man/figures/roadrunner_hex.png
bw <- 17.4
bh <- bw / 100 * wd * nrow(bird) / ncol(bird) / ht * diff(yl)
by <- (n + 1) / 2 - 2.3
graphics::rasterImage(bird, 82, by, 82 + bw, by + bh)
graphics::text(90.7, by - 0.9, "roadrunner\nfinishes here", cex = 0.8, font = 2, col = ink)
graphics::text(3, n + 3.3, "When roadrunner crosses the finish line...", adj = c(0, 0.5), cex = 1.35, font = 2, col = ink)
graphics::text(3, n + 1.9, "...this is how far the other package has got. Shorter is slower.", adj = c(0, 0.5), cex = 0.9, col = ink)
## the legend, on the track's empty top right: the biggest speed-ups (shortest bars) are up there
graphics::rect(finish - 17.5, n - 1.3, finish - 2, n + 0.3, col = "#F6EFD9", border = ink, lwd = 1.5)
ky <- n + c(-0.12, -0.88)
graphics::rect(finish - 16.4, ky - 0.2, finish - 14.2, ky + 0.2, col = col, border = ink, lwd = 1.2)
graphics::text(finish - 13.3, ky, c("Classification", "Regression"), adj = c(0, 0.5), cex = 0.78, col = ink)
graphics::text(at(c(0, 0.5, 1)), -0.25, c("start", "halfway", "finish"), cex = 0.68, col = ink)
graphics::text(x0, -1.05, "Numbers: how many times longer the other package takes to fit, one thread", adj = c(0, 0.5),
               cex = 0.62, col = ink)
invisible(grDevices::dev.off())
cat("wrote", png_file, "\n", file = stderr())
