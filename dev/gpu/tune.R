# Histogram size: least number of bins, and draws per bin; mtry = 1 is a check (nodes and error should look sane).
HERE <- "."; source("gpu.R"); set.seed(1); n <- 5e5; x <- matrix(rnorm(n * 20), n); y <- 20*(x[,3]-.5)^2 + 10*x[,4] + rnorm(n)
for (b in list(c(1024, 1), c(512, 2), c(256, 4), c(256, 16))) { invisible(gpu_forest(x[1:1000,], y[1:1000], 2, bins = b[1], draws.per.bin = b[2]))
  t <- sapply(1:3, function(i) system.time(gpu_forest(x, y, 100, bins = b[1], draws.per.bin = b[2], prof = i == 3))[[3]]); cat("bins", b, "s", t, "\n") }
g <- gpu_forest(x[1:20000,], y[1:20000], 100, mtry = 1); cat("mtry 1: nodes", gpu_nodes(g), "mse", mean((gpu_pred(g, x[1:20000,]) - y[1:20000])^2), "\n")
