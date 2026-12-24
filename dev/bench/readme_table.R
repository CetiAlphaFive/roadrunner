## Turns dev/bench/readme_bench.csv into the README's comparison table (printed as
## markdown) and its figure (man/figures/README-speed.png): fit speed-up at one thread
## on the left and at the highest thread count on the right.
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
  ref_name <- if (r$package == "stats") if (grepl("logistic", o$what)) "`glm()`" else "`lm()`" else r$package
  data.frame(
    task = tn, fitter = o$fitter, ref = ref_name, what = o$what,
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
  sprintf("| `%s` | %s | %s | %s | %s | %s | %s |", tab$fitter, tab$ref, tab$what, tab$size,
          tab$fit1, tab$fit_hi, tab$acc))
if (nzchar(md_file)) writeLines(md, md_file) else writeLines(md)

## ---- figure: same look as plot.meep() (base graphics, its palette, black borders) ----
pal <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#999999")
tb <- tab[order(tab$speedup), ]
n <- nrow(tb)
cols <- rev(rep(pal, length.out = n))
lab <- sprintf("%s vs %s", tb$fitter, gsub("`", "", tb$ref))
dup <- tb$fitter %in% tb$fitter[duplicated(tb$fitter)]
lab[dup] <- sprintf("%s, %s", lab[dup],
                    sub("^elastic-net (.*), 5-fold CV$", "\\1", sub("^boosted trees, (4 factors, )?", "",
                      sub("^(honest )?forest, ", "\\1", tb$what[dup]))))
top <- max(c(tb$speedup, tb$speedup_hi), na.rm = TRUE)
low <- min(c(0.5, tb$speedup, tb$speedup_hi), na.rm = TRUE)
ticks <- 2^(floor(log2(low)):ceiling(log2(top)))
xlim <- log2(c(0.8 * low, 2.6 * top))
panel <- function(x, main, labels, star, note) {
  graphics::plot(NA, xlim = xlim, ylim = c(0.4, n + 0.6), axes = FALSE, xlab = "", ylab = "",
                 xaxs = "i", yaxs = "i", main = main)
  ok <- !is.na(x)
  graphics::rect(0, which(ok) - 0.38, log2(x[ok]), which(ok) + 0.38, col = cols[ok], border = "black")
  graphics::abline(v = 0, lty = 2, col = "red")
  graphics::text(pmax(log2(x[ok]), 0), which(ok), paste0(" ", times(x[ok]), ifelse(star[ok], "\u2020", "")),
                 adj = c(0, 0.5), cex = 0.85)
  if (any(!ok)) graphics::text(0, which(!ok), paste0(" ", note), adj = c(0, 0.5), cex = 0.85, col = "gray40")
  graphics::axis(1, at = log2(ticks), labels = ifelse(ticks < 1, paste0("1/", 1 / ticks), ticks))
  graphics::axis(2, at = seq_len(n), labels = if (labels) lab else FALSE, las = 1, cex.axis = 0.85)
  graphics::box()
}
grDevices::png(png_file, width = 1200, height = 240 + 27 * n, res = 120, type = "cairo")
## margins are in lines of 24 px: the widths give both panels the same plotting width
graphics::layout(matrix(1:2, nrow = 1), widths = c(762, 438))
graphics::par(oma = c(2.6, 0, 0, 0))
graphics::par(mar = c(3, 14.5, 2.6, 0.6))
panel(tb$speedup, "1 thread", TRUE, rep(FALSE, n), "")
graphics::par(mar = c(3, 0.6, 2.6, 1))
panel(tb$speedup_hi, sprintf("%d threads", hi), FALSE, tb$ref_serial, "no thread option")
graphics::mtext("Fit time of the reference package / fit time of roadrunner (log scale)", side = 1,
                outer = TRUE, line = 0.2, cex = 0.9)
graphics::mtext("\u2020 the reference package has no thread option; only the math library (BLAS) can use the extra threads", side = 1, outer = TRUE,
                line = 1.5, cex = 0.8, col = "gray40")
invisible(grDevices::dev.off())
cat("wrote", png_file, "\n", file = stderr())
