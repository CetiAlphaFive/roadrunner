## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its figure (man/figures/README-speed.png): one row per learner, its fit
## speed-up over the one reference package it is named with, classification on the left and
## regression on the right, both at one thread. The table also has the highest thread count.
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
## Learners are ordered by their average speed-up and keep the same row and colour in both
## panels. The colours are those of a greater roadrunner, bird and desert: they tell
## neighbouring rows apart and carry no other meaning. A bar left of the line is a slower fit.
if (anyDuplicated(tab[c("fitter", "regression")]))
  stop("the figure takes one classification and one regression task per learner; run readme_bench.R with TASKS=main")
avg <- sort(tapply(log2(tab$speedup), tab$fitter, mean))
n <- length(avg)
ink <- "#1f2328"; muted <- "#656d76"; grid <- "#e4e7eb"
bird <- c(eye_blue = "#2F7FB8", eye_orange = "#E2622B", leg_blue = "#86BBD0", back_brown = "#6B4A35",
          iris_gold = "#E3A91C", tail_green = "#4F7F5B", breast_buff = "#CDB083", eye_red = "#B23A2E")
cols <- rev(rep(bird, length.out = n))
low <- min(1, tab$speedup); top <- max(tab$speedup)
ticks <- 2^(floor(log2(low)):ceiling(log2(top)))
xlim <- log2(c(if (low < 1) 0.85 * low else 1, 2 * top))
panel <- function(t, main, labels) {
  x <- log2(t$speedup[match(names(avg), t$fitter)])
  graphics::plot(NA, xlim = xlim, ylim = c(0.4, n + 0.6), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  graphics::mtext(main, side = 3, line = 0.6, adj = 0, at = 0, font = 2, cex = 1.05, col = ink)
  graphics::segments(log2(ticks), 0.4, log2(ticks), n + 0.6, col = grid)
  ok <- which(!is.na(x))
  graphics::rect(0, ok - 0.3, x[ok], ok + 0.3, col = cols[ok], border = NA)
  graphics::text(pmax(x[ok], 0), ok, paste0(" ", times(2^x[ok])), adj = c(0, 0.5), cex = 0.85, col = ink)
  graphics::segments(0, 0.4, 0, n + 0.6, col = ink, lwd = 1.5)
  graphics::axis(1, at = log2(ticks), labels = paste0(ifelse(ticks < 1, paste0("1/", 1 / ticks), ticks), "\u00d7"),
                 tick = FALSE, line = -0.8, cex.axis = 0.8, col.axis = muted)
  if (labels) {
    fn <- sub("[()]+$", "", names(avg))
    graphics::mtext(paste("vs", sub("[()]+$", "", ref_fun[fn])), side = 2, at = seq_len(n), las = 1, line = 10.6, adj = 0,
                    cex = 0.82, col = muted)
    graphics::mtext(paste0("roadrunner::", fn), side = 2, at = seq_len(n), las = 1, line = 11, cex = 0.82, col = ink)
  }
}
grDevices::png(png_file, width = 2400, height = 280 + 58 * n, res = 240, type = "cairo")
graphics::layout(matrix(1:2, nrow = 1), widths = c(20 + 15, 1.5 + 15))
graphics::par(oma = c(1.6, 0, 0, 0), family = "sans", mar = c(1.6, 19.5, 2.2, 0.5))
panel(tab[!tab$regression, ], "Classification", TRUE)
graphics::par(mar = c(1.6, 0.5, 2.2, 1))
panel(tab[tab$regression, ], "Regression", FALSE)
graphics::mtext("How many times faster roadrunner fits, one thread (log scale)", side = 1, outer = TRUE, line = 0.4,
                cex = 0.85, col = muted)
invisible(grDevices::dev.off())
cat("wrote", png_file, "\n", file = stderr())
