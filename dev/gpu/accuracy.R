# Usage: Rscript accuracy.R <rows> <datasets>. Error against the noiseless truth, GPU and exact frf().
HERE <- "."; source("gpu.R"); suppressMessages(library(roadrunner))
a <- as.numeric(commandArgs(TRUE)); n <- a[1]; p <- 20; r <- NULL
for (s in 1:a[2]) { set.seed(s); N <- n + 40000; x <- matrix(rnorm(N * p), N)
  f <- 10*sin(pi*x[,1]*x[,2]) + 20*(x[,3]-.5)^2 + 10*x[,4] + 5*x[,5]; y <- f + rnorm(N, sd = 5); i <- 1:n; m <- median(y); cl <- as.numeric(y > m)
  g <- function(b, d) mean((gpu_pred(gpu_forest(x[i,], y[i], 200, seed = s, bins = b, draws.per.bin = d), x[-i,]) - f[-i])^2)
  r <- rbind(r, c(reg_1024.1 = g(1024, 1), reg_256.16 = g(256, 16), reg_gpu = mean((gpu_pred(gpu_forest(x[i,], y[i], 200, seed = s), x[-i,]) - f[-i])^2),
    reg_frf = mean((predict(frf(x = x[i,], y = y[i], num.trees = 200, seed = s, num.threads = 8, oob.error = FALSE), x[-i,])$predictions - f[-i])^2),
    cls_gpu = mean((gpu_pred(gpu_forest(x[i,], cl[i], 200, mtry = 4, min.node = 1, seed = s), x[-i,], TRUE) > .5) != cl[-i]),
    cls_frf = mean(predict(frf(x = x[i,], y = factor(cl[i]), num.trees = 200, seed = s, num.threads = 8, oob.error = FALSE), x[-i,])$predictions != cl[-i]))) }
print(colMeans(r)); for (k in setdiff(colnames(r), c("reg_frf", "cls_frf"))) { z <- log(r[, k] / r[, paste0(substr(k, 1, 3), "_frf")]); cat(k, "relative difference", round(100 * mean(z), 2), "% se", round(100 * sd(z) / sqrt(length(z)), 2), "\n") }
