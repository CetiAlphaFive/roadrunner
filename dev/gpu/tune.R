# Work-group size and small-node size; mtry = 1 is a check (nodes and error should look sane).
HERE <- "."; source("gpu.R"); set.seed(1); n <- 5e5; x <- matrix(rnorm(n * 20), n); y <- 20*(x[,3]-.5)^2 + 10*x[,4] + rnorm(n)
for (S in c(256, 128)) for (L in c(32, 64, 128)) { invisible(gpu_forest(x[1:1000,], y[1:1000], 2, S = S, L = L))
  t <- sapply(1:3, function(i) system.time(gpu_forest(x, y, 100, S = S, L = L, prof = i == 3))[[3]]); cat("S", S, "L", L, "s", t, "\n") }
g <- gpu_forest(x[1:20000,], y[1:20000], 100, mtry = 1); cat("mtry 1: nodes", gpu_nodes(g), "mse", mean((gpu_pred(g, x[1:20000,]) - y[1:20000])^2), "\n")
