## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its chart (man/figures/README-speed.png).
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
times <- function(x) ifelse(x >= 10, sprintf("%.0f×", x), sprintf("%.1f×", x))
pair <- function(ours, ref) sprintf("%s / %s (%s)", secs(ours), secs(ref), times(ref / ours))

tasks <- unique(d$task)
hi <- max(d$threads)
get <- function(tn, pkg_is_ours, th, col) {
  r <- d[d$task == tn & (d$package == "roadrunner") == pkg_is_ours & d$threads == th, ]
  if (nrow(r)) r[[col]][1] else NA_real_
}
rows <- lapply(tasks, function(tn) {
  o <- d[d$task == tn & d$package == "roadrunner", ][1, ]
  r <- d[d$task == tn & d$package != "roadrunner", ][1, ]
  ref_hi <- if (r$threaded) hi else 1L
  fit_hi <- if (o$threaded) {
    paste0(pair(get(tn, TRUE, hi, "fit_s"), get(tn, FALSE, ref_hi, "fit_s")), if (!r$threaded) " †" else "")
  } else {
    "one thread only"
  }
  ref_name <- if (r$package == "stats") if (grepl("logistic", o$what)) "`glm()`" else "`lm()`" else r$package
  data.frame(
    task = tn, fitter = o$fitter, ref = ref_name, what = o$what,
    size = sprintf("%s × %d", format(o$n_train, big.mark = ","), o$p),
    fit1 = pair(get(tn, TRUE, 1L, "fit_s"), get(tn, FALSE, 1L, "fit_s")),
    fit_hi = fit_hi,
    pred1 = pair(get(tn, TRUE, 1L, "predict_s"), get(tn, FALSE, 1L, "predict_s")),
    acc = sprintf("%s: %s / %s", o$metric, formatC(o$value, digits = 3, format = "fg", flag = "#"),
                  formatC(r$value, digits = 3, format = "fg", flag = "#")),
    speedup = get(tn, FALSE, 1L, "fit_s") / get(tn, TRUE, 1L, "fit_s"),
    stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)

md <- c(
  sprintf("| Fitter | Reference | Task | Rows × columns | Fit, 1 thread | Fit, %d threads | Predict, 1 thread | Accuracy, roadrunner / reference |", hi),
  "|:---|:---|:---|:---|---:|---:|---:|:---|",
  sprintf("| `%s` | %s | %s | %s | %s | %s | %s | %s |", tab$fitter, tab$ref, tab$what, tab$size,
          tab$fit1, tab$fit_hi, tab$pred1, tab$acc))
if (nzchar(md_file)) writeLines(md, md_file) else writeLines(md)

## ---- chart: fit speed-up at one thread, ranked, log scale from 1x -----------
ink <- "#191919"; ink2 <- "#666666"; grid <- "#e6e6e6"; blue <- "#257de0"
tb <- tab[order(tab$speedup), ]
lab <- sprintf("%s  vs %s", sub("\\(\\)$", "()", tb$fitter), gsub("`", "", tb$ref))
dup <- tb$fitter %in% tb$fitter[duplicated(tb$fitter)]
lab[dup] <- sprintf("%s  vs %s, %s", tb$fitter[dup], gsub("`", "", tb$ref[dup]),
                    sub("^(honest )?forest, ", "\\1", tb$what[dup]))
n <- nrow(tb)
grDevices::png(png_file, width = 1800, height = 110 + 62 * n, res = 200, type = "cairo")
graphics::par(mar = c(3.2, 19, 2.6, 4.5), family = "sans", col.axis = ink2, fg = ink2, cex = 0.8)
lo <- min(1, 2^floor(log2(min(tb$speedup)))); up <- 2^ceiling(log2(max(tb$speedup)))
graphics::plot(NA, xlim = log2(c(lo, up)), ylim = c(0.4, n + 0.6), axes = FALSE, xlab = "", ylab = "",
               xaxs = "i", yaxs = "i")
ticks <- 2^seq(log2(lo), log2(up))
graphics::abline(v = log2(ticks), col = grid, lwd = 1)
graphics::axis(1, at = log2(ticks), labels = paste0(ticks, "×"), tick = FALSE, line = -0.6)
h <- 0.27
for (i in seq_len(n)) {
  x1 <- log2(tb$speedup[i])
  r <- min(0.06 * diff(log2(c(lo, up))) / 8, abs(x1) / 2) * sign(x1)
  a <- seq(-pi / 2, pi / 2, length.out = 12)
  graphics::polygon(c(0, x1 - r, x1 - r + r * cos(a), x1 - r, 0),
                    c(i - h, i - h, i + h * sin(a), i + h, i + h), col = blue, border = NA)
  graphics::text(max(x1, 0), i, paste0(" ", times(tb$speedup[i])), adj = c(0, 0.5), col = ink, xpd = NA)
}
graphics::abline(v = 0, col = ink2, lwd = 1.5)
graphics::axis(2, at = seq_len(n), labels = lab, las = 1, tick = FALSE, line = -0.4, col.axis = ink)
graphics::title(main = "Fitting time of the reference package divided by roadrunner's, one thread",
                adj = 0, col.main = ink, font.main = 1, cex.main = 1.05, line = 1.2)
graphics::mtext("right of 1×: roadrunner is faster; log scale", side = 1, line = 1.9, adj = 0, col = ink2, cex = 0.75)
invisible(grDevices::dev.off())
cat("wrote", png_file, "\n", file = stderr())
