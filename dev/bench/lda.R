# dev/bench/lda.R -- per-call cost of lda() / qda() against MASS::lda() / MASS::qda().
#
# Run from the package root with roadrunner and MASS installed:
#
#   MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript dev/bench/lda.R [out.csv]
#
# MASS does its linear algebra in R's BLAS / LAPACK; pin those to one thread as
# above for a single-thread comparison (a multithreaded BLAS makes these small
# problems slower and much noisier). roadrunner calls no BLAS; its fits and
# predictions are timed at nthreads = 1, 2, 4 and 8.
#
# Calls timed, with K classes, equal priors and a data frame `data` holding the
# predictors and the class factor `T`:
#   lda x / y     lda(x, y, prior = rep(1/K, K), tol = 1e-5, nthreads = t)
#                 MASS::lda(x, grouping = y, prior = rep(1/K, K), tol = 1e-5)
#   lda formula   lda(T ~ ., data, prior = rep(1/K, K), nthreads = t)
#                 MASS::lda(T ~ ., data, prior = rep(1/K, K))
#   qda formula   qda(T ~ ., data, prior = rep(1/K, K), nthreads = t)
#                 MASS::qda(T ~ ., data, prior = rep(1/K, K))
#   predict       predict(fit, newdata) (roadrunner: the posterior matrix;
#                 MASS: predict(fit, newdata)$posterior), with newdata the
#                 predictor matrix for the x / y fit and a data frame otherwise.
# Each cell is the median over 20 runs of the per-call time in milliseconds;
# a run repeats the call enough times to last about 20 ms.

suppressPackageStartupMessages(library(roadrunner))
stopifnot(requireNamespace("MASS", quietly = TRUE))

per_call_ms <- function(f, runs = 20L) {
  clock <- function(expr) {
    t0 <- as.double(Sys.time())
    expr
    as.double(Sys.time()) - t0
  }
  f()
  one <- clock(for (i in 1:3) f()) / 3
  inner <- max(1L, as.integer(ceiling(0.02 / max(one, 1e-6))))
  t <- vapply(seq_len(runs), function(r) clock(for (i in seq_len(inner)) f()) / inner, numeric(1))
  stats::median(t) * 1e3
}

threads <- c(1L, 2L, 4L, 8L)
shapes <- expand.grid(K = c(2L, 4L), p = c(10L, 55L), n = c(300L, 1000L, 5000L))
acc <- new.env()
acc$rows <- list()
for (s in seq_len(nrow(shapes))) {
  n <- shapes$n[s]
  p <- shapes$p[s]
  K <- shapes$K[s]
  set.seed(n + p + K)
  y <- factor(sample(paste0("c", seq_len(K)), n, TRUE))
  x <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  x[, 1:3] <- x[, 1:3] + 0.7 * as.integer(y)
  data <- data.frame(x, T = y)
  newdata <- data.frame(x)
  prior <- rep(1 / K, K)

  m_lda <- MASS::lda(x, grouping = y, prior = prior, tol = 1e-5)
  m_ldf <- MASS::lda(T ~ ., data, prior = prior)
  m_qda <- MASS::qda(T ~ ., data, prior = prior)
  stopifnot(
    max(abs(predict(m_lda, x)$posterior - predict(lda(x, y, prior = prior, tol = 1e-5), x))) < 1e-8,
    max(abs(predict(m_ldf, newdata)$posterior - predict(lda(T ~ ., data, prior = prior), newdata))) < 1e-8,
    max(abs(predict(m_qda, newdata)$posterior - predict(qda(T ~ ., data, prior = prior), newdata))) < 1e-8)
  add <- function(call, impl, nt, ms) {
    acc$rows[[length(acc$rows) + 1L]] <- data.frame(n = n, p = p, K = K, call = call, impl = impl,
                                                    nthreads = nt, ms = ms)
  }
  add("lda x/y fit", "MASS", 1L, per_call_ms(function() MASS::lda(x, grouping = y, prior = prior, tol = 1e-5)))
  add("lda x/y predict", "MASS", 1L, per_call_ms(function() predict(m_lda, x)$posterior))
  add("lda formula fit", "MASS", 1L, per_call_ms(function() MASS::lda(T ~ ., data, prior = prior)))
  add("lda formula predict", "MASS", 1L, per_call_ms(function() predict(m_ldf, newdata)$posterior))
  add("qda formula fit", "MASS", 1L, per_call_ms(function() MASS::qda(T ~ ., data, prior = prior)))
  add("qda formula predict", "MASS", 1L, per_call_ms(function() predict(m_qda, newdata)$posterior))
  for (nt in threads) {
    r_lda <- lda(x, y, prior = prior, tol = 1e-5, nthreads = nt)
    r_ldf <- lda(T ~ ., data, prior = prior, nthreads = nt)
    r_qda <- qda(T ~ ., data, prior = prior, nthreads = nt)
    add("lda x/y fit", "roadrunner", nt,
        per_call_ms(function() lda(x, y, prior = prior, tol = 1e-5, nthreads = nt)))
    add("lda x/y predict", "roadrunner", nt, per_call_ms(function() predict(r_lda, x)))
    add("lda formula fit", "roadrunner", nt,
        per_call_ms(function() lda(T ~ ., data, prior = prior, nthreads = nt)))
    add("lda formula predict", "roadrunner", nt, per_call_ms(function() predict(r_ldf, newdata)))
    add("qda formula fit", "roadrunner", nt,
        per_call_ms(function() qda(T ~ ., data, prior = prior, nthreads = nt)))
    add("qda formula predict", "roadrunner", nt, per_call_ms(function() predict(r_qda, newdata)))
  }
  message(sprintf("done n = %d, p = %d, K = %d", n, p, K))
}
res <- do.call(rbind, acc$rows)
res$col <- ifelse(res$impl == "MASS", "MASS", paste0("rr", res$nthreads))
wide <- reshape(res[, c("n", "p", "K", "call", "col", "ms")], idvar = c("n", "p", "K", "call"),
                timevar = "col", direction = "wide")
names(wide) <- sub("^ms\\.", "", names(wide))
print(format(wide, digits = 3), row.names = FALSE)
out <- commandArgs(TRUE)
if (length(out)) utils::write.csv(res, out[1], row.names = FALSE)
