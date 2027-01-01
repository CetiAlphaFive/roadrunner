## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its figure (man/figures/README-speed.png): one row per learner, its fit
## speed-up over the one reference package it is named with at one thread, as a dot for
## classification and a diamond for regression. The table also has the highest thread count.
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
## A dot plot (Cleveland; Jacoby 2006): on a log scale position can be read, bar length cannot.
## One row per learner, ordered by average speed-up; colour and shape both tell the task.
if (anyDuplicated(tab[c("fitter", "regression")]))
  stop("the figure takes one classification and one regression task per learner; run readme_bench.R with TASKS=main")
avg <- sort(tapply(log2(tab$speedup), tab$fitter, mean))
n <- length(avg)
ink <- "#1f2328"; muted <- "#656d76"; grid <- "#eceff2"; rule <- "#c9ced4"
## the blue and orange of the skin around a roadrunner's eye
col <- c(classification = "#2F7FB8", regression = "#E2622B"); shp <- c(classification = 21, regression = 23)
spd <- sapply(names(col), function(k) {
  t <- tab[tab$regression == (k == "regression"), ]
  t$speedup[match(names(avg), t$fitter)]
})
low <- min(1, tab$speedup); top <- max(tab$speedup)
ticks <- 2^(ceiling(log2(low)):floor(log2(top)))
xlim <- log2(c(0.95 * low, 1.25 * top))
yes <- min(tab$speedup) > 1
head <- if (yes) {
  sprintf("roadrunner fits %s to %s faster than the reference package", times(min(tab$speedup)), times(top))
} else {
  sprintf("roadrunner fits faster than the reference package in %d of %d comparisons", sum(tab$speedup > 1), nrow(tab))
}
grDevices::png(png_file, width = 2000, height = 400 + 62 * n, res = 240, type = "cairo")
graphics::par(mar = c(2.6, 15.7, 3.5, 0.6), family = "sans", xpd = NA)
graphics::plot(NA, xlim = xlim, ylim = c(0.3, n + 0.7), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
y <- seq_len(n)
graphics::segments(xlim[1], y, xlim[2], y, col = grid, lwd = 1.2)
graphics::segments(0, 0.3, 0, n + 0.7, col = muted, lwd = 1.3, lty = 2)
both <- which(rowSums(!is.na(spd)) == 2L)
graphics::segments(log2(spd[both, 1]), both, log2(spd[both, 2]), both, col = rule, lwd = 3.5)
for (k in names(col)) {
  x <- log2(spd[, k])
  graphics::points(x, y, pch = shp[[k]], bg = col[[k]], col = "white", cex = 1.7, lwd = 1)
  other <- log2(spd[, setdiff(names(col), k)])
  left <- !is.na(other) & x < other                # the lower of two values is labelled on its left
  for (i in which(!is.na(x))) {
    l <- times(2^x[i]); at <- x[i] + if (left[i]) -0.11 else 0.11
    w <- graphics::strwidth(l, cex = 0.72) * if (left[i]) -1 else 1
    graphics::rect(at, i - 0.3, at + w, i + 0.3, col = "white", border = NA)    # keep the row line off the number
    graphics::text(at, i, l, adj = c(if (left[i]) 1 else 0, 0.5), cex = 0.72, col = ink)
  }
}
graphics::mtext(ifelse(ticks == 1, "same speed", paste0(ifelse(ticks < 1, paste0("1/", 1 / ticks), ticks), "\u00d7")), side = 1,
                at = log2(ticks), line = 0, cex = 0.75, col = muted)
graphics::mtext("Times faster to fit, one thread (log scale)", side = 1, at = mean(xlim), line = 1.2, cex = 0.75, col = muted)
lab <- graphics::grconvertX(0.02, "ndc", "user"); ref <- graphics::grconvertX(0.157, "ndc", "user")
graphics::text(lab, y, names(avg), adj = c(0, 0.5), cex = 0.78, font = 2, col = ink)
graphics::text(ref, y, paste("vs", sub("[()]+$", "", ref_fun[sub("[()]+$", "", names(avg))])), adj = c(0, 0.5), cex = 0.74,
               col = muted)
graphics::text(lab, graphics::grconvertY(0.966, "ndc", "user"), head, adj = c(0, 0.5), cex = 1, font = 2, col = ink)
ky <- graphics::grconvertY(0.918, "ndc", "user"); kx <- lab + 0.05
for (k in names(col)) {
  graphics::points(kx, ky, pch = shp[[k]], bg = col[[k]], col = "white", cex = 1.6)
  nm <- paste0(toupper(substr(k, 1, 1)), substring(k, 2))
  graphics::text(kx + 0.11, ky, nm, adj = c(0, 0.5), cex = 0.8, col = ink)
  kx <- kx + 0.11 + graphics::strwidth(nm, cex = 0.8) + 0.3
}
invisible(grDevices::dev.off())
cat("wrote", png_file, "\n", file = stderr())
