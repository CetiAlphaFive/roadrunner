# Timing of cart() against rpart(method = "class") -- not a test.
#
# 1. The repeated-refit call: the formula interface on a data frame of 300,
#    1000 and 3000 rows with 6 numeric, 2 factor and 2 ordered columns and two
#    classes, cart(T ~ ., data, cp = 0.01, minbucket = 7, nthreads = 1),
#    then predict(fit, newdata, type = "prob"); against rpart(T ~ ., data,
#    method = "class", control = rpart.control(cp = 0.01, minbucket = 7,
#    xval = 0)), which grows the same tree, and its predict(type = "prob").
# 2. Shapes n = 300, 1000, 5000, 50000; p = 10, 40; K = 2, 4 (numeric
#    predictors, the classes cut from a noisy linear score into K equal-width
#    bins), x / y interface: the fit and the prediction (type = "prob" on n
#    new rows) of cart(x, y, minbucket = 7) at nthreads = 1, 2, 4, 8, and
#    rpart0 -- rpart with xval = 0 as above,
#    rpart  -- the same call with rpart's default xval = 10 (cross-validation
#              does not change the tree at a fixed cp but costs time).
# Each entry is the median over `reps` runs of the time per call; a run times
# a batch of calls long enough (about 50 ms) for the clock's resolution.
#
# Run from the package root with roadrunner and rpart installed:
#   Rscript dev/bench/cart.R            # full tables
#   Rscript dev/bench/cart.R quick      # n <= 5000 only

library(roadrunner)
library(rpart)

args <- commandArgs(TRUE)
quick <- "quick" %in% args
reps <- 20L
threads <- c(1L, 2L, 4L, 8L)

time_per_call <- function(fun, reps) {
  t1 <- system.time(fun())[["elapsed"]]
  batch <- max(1L, as.integer(ceiling(0.05 / max(t1, 1e-4))))
  runs <- vapply(seq_len(reps), function(r) {
    system.time(for (b in seq_len(batch)) fun())[["elapsed"]] / batch
  }, numeric(1L))
  stats::median(runs) * 1e3
}

mixed_data <- function(n, seed) {
  set.seed(seed)
  d <- data.frame(matrix(stats::rnorm(n * 6), n, 6))
  d$f1 <- factor(sample(c("a", "b", "c", "d"), n, TRUE))
  d$f2 <- factor(sample(c("u", "v", "w", "x", "y", "z"), n, TRUE))
  d$o1 <- factor(sample(1:5, n, TRUE), levels = 1:5, labels = c("vl", "l", "m", "h", "vh"),
                 ordered = TRUE)
  d$o2 <- factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"), ordered = TRUE)
  s <- d$X1 + 0.8 * d$X2 + (d$f1 %in% c("a", "c")) + 0.3 * as.integer(d$o1) + stats::rnorm(n)
  d$T <- factor(cut(s, 2, labels = c("t1", "t2")))
  d
}

make_data <- function(n, p, K, seed) {
  set.seed(seed)
  x <- as.data.frame(matrix(stats::rnorm(n * p), n, p))
  s <- x[[1L]] + 0.8 * x[[2L]] - 0.6 * x[[3L]] + stats::rnorm(n)
  y <- factor(cut(s, K, labels = paste0("c", seq_len(K))))
  list(x = x, y = y, d = cbind(x, y = y))
}

ctl0 <- rpart.control(cp = 0.01, minbucket = 7, xval = 0)
ctl10 <- rpart.control(cp = 0.01, minbucket = 7)

# ---- 1. the repeated-refit call -----------------------------------------------
head_out <- list()
for (n in c(300L, 1000L, 3000L)) {
  d <- mixed_data(n, 1L)
  nd <- mixed_data(n, 2L)
  f <- cart(T ~ ., data = d, cp = 0.01, minbucket = 7, nthreads = 1)
  r <- rpart(T ~ ., data = d, method = "class", control = ctl0)
  head_out[[length(head_out) + 1L]] <- data.frame(
    n = n,
    fit_cart = time_per_call(function() cart(T ~ ., data = d, cp = 0.01, minbucket = 7, nthreads = 1), reps),
    pred_cart = time_per_call(function() predict(f, nd, type = "prob"), reps),
    both_cart = time_per_call(function() {
      predict(cart(T ~ ., data = d, cp = 0.01, minbucket = 7, nthreads = 1), nd, type = "prob")
    }, reps),
    fit_rpart0 = time_per_call(function() rpart(T ~ ., data = d, method = "class", control = ctl0), reps),
    pred_rpart = time_per_call(function() predict(r, nd, type = "prob"), reps)
  )
}
cat("repeated-refit call, milliseconds per call (median of", reps, "runs)\n")
print(do.call(rbind, head_out), row.names = FALSE, digits = 3)

# ---- 2. shapes, threads ------------------------------------------------------
shapes <- expand.grid(K = c(2L, 4L), p = c(10L, 40L), n = c(300L, 1000L, 5000L, 50000L))
if (quick) shapes <- shapes[shapes$n <= 5000L, ]
out <- vector("list", nrow(shapes))
for (i in seq_len(nrow(shapes))) {
  n <- shapes$n[i]
  p <- shapes$p[i]
  K <- shapes$K[i]
  tr <- make_data(n, p, K, seed = i)
  te <- make_data(n, p, K, seed = 1000L + i)
  r0 <- rpart(y ~ ., data = tr$d, method = "class", control = ctl0)
  row <- data.frame(n = n, p = p, K = K)
  for (nt in threads) {
    f <- cart(tr$x, tr$y, minbucket = 7, nthreads = nt)
    row[[paste0("fit_", nt)]] <- time_per_call(function() cart(tr$x, tr$y, minbucket = 7, nthreads = nt), reps)
    row[[paste0("pred_", nt)]] <- time_per_call(function() predict(f, te$x), reps)
  }
  # same tree as rpart (node numbers, split variables, node sizes); an exact tie
  # between equally good splits can be resolved differently (see ?cart)
  row$same <- identical(f$frame$node, as.integer(rownames(r0$frame))) &&
    identical(f$frame$var, as.character(r0$frame$var)) && identical(f$frame$n, r0$frame$n)
  row$fit_rpart0 <- time_per_call(function() rpart(y ~ ., data = tr$d, method = "class", control = ctl0), reps)
  row$fit_rpart <- time_per_call(function() rpart(y ~ ., data = tr$d, method = "class", control = ctl10),
                                 if (n >= 50000L) 5L else reps)
  row$pred_rpart <- time_per_call(function() predict(r0, te$x, type = "prob"), reps)
  out[[i]] <- row
  print(row, row.names = FALSE, digits = 3)
}
cat("\nshapes, milliseconds per call (median of", reps, "runs; rpart with xval = 10 at n = 50000: 5 runs)\n")
print(do.call(rbind, out), row.names = FALSE, digits = 3)
