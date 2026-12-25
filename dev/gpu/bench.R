# Usage: Rscript bench.R <threads> <reps> <rows> [rows ...]; run from dev/gpu after build.sh.
# GPU forest against frf(), exact and with max.bins = 255, on the same data. Appends to bench.csv.
HERE <- "."; source("gpu.R"); suppressMessages(library(roadrunner))
a <- as.numeric(commandArgs(TRUE)); th <- a[1]; reps <- a[2]; p <- 20
gen <- function(n) { x <- matrix(rnorm(n * p), n)
  list(x = x, y = 10*sin(pi*x[,1]*x[,2]) + 20*(x[,3]-.5)^2 + 10*x[,4] + 5*x[,5] + rnorm(n, sd = 5)) }
invisible(gpu_forest(gen(1000)$x, rnorm(1000), 2)); for (m in c(4, 6)) invisible(gpu_forest(gen(1000)$x, rnorm(1000), 2, mtry = m))  # compile first
for (n in a[-(1:2)]) {
  B <- if (n <= 1e5) 500 else 100
  set.seed(1); d <- gen(n + 20000); i <- 1:n; te <- n + 1:20000; x <- d$x[i, ]; xt <- d$x[te, ]
  for (task in c("regression", "classification")) {
    cls <- task == "classification"; y <- if (cls) as.numeric(d$y > median(d$y)) else d$y; yt <- y[te]; y <- y[i]
    yf <- if (cls) factor(y) else y
    fit <- list(gpu = function(r) gpu_forest(x, y, B, mtry = if (cls) 4 else 6, min.node = if (cls) 1 else 5, seed = r, prof = r == reps),
      exact = function(r) frf(x = x, y = yf, num.trees = B, num.threads = th, seed = r, oob.error = FALSE),
      bins255 = function(r) frf(x = x, y = yf, num.trees = B, num.threads = th, seed = r, oob.error = FALSE, max.bins = 255))
    tm <- list(); er <- list()
    for (r in 1:reps) for (k in names(fit)) {  # interleaved
      tm[[k]] <- c(tm[[k]], system.time(f <- fit[[k]](r))[[3]])
      q <- if (k == "gpu") gpu_pred(f, xt, cls) else predict(f, xt)$predictions
      if (cls) q <- if (k == "gpu") q > .5 else as.numeric(as.character(q))
      er[[k]] <- c(er[[k]], mean((q - yt)^2)); rm(f); gc(FALSE)
    }
    for (k in names(fit)) { row <- data.frame(n, p, trees = B, task, method = k, threads = th, median_s = median(tm[[k]]), min_s = min(tm[[k]]), max_s = max(tm[[k]]), test_error = mean(er[[k]]))
      print(row, row.names = FALSE); write.table(row, "bench.csv", sep = ",", append = file.exists("bench.csv"), col.names = !file.exists("bench.csv"), row.names = FALSE) }
  }
}
