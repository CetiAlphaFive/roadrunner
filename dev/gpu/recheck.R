# Usage: Rscript recheck.R <rows>. Classification time by seed: deep chains of nodes must not make it vary.
HERE <- "."; source("gpu.R"); n <- as.numeric(commandArgs(TRUE)[1]); p <- 20; set.seed(1); N <- n + 20000; x <- matrix(rnorm(N * p), N)
y <- 10*sin(pi*x[,1]*x[,2]) + 20*(x[,3]-.5)^2 + 10*x[,4] + 5*x[,5] + rnorm(N, sd = 5); y <- as.numeric(y > median(y)); i <- 1:n; x <- x[i, ]
invisible(gpu_forest(x[1:1000, ], y[1:1000], 2, mtry = 4))
for (s in 1:4) cat("seed", s, "s", system.time(gpu_forest(x, y[i], 100, mtry = 4, min.node = 1, seed = s, prof = TRUE))[[3]], "\n")
