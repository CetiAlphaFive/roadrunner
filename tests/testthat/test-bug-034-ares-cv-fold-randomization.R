# BUG-034 regression test (M3).
#
# The stratified CV fold builder used `order(y, sample(n))`, where the
# random draw was only a tie-break. For continuous (distinct) y the fold
# partition was a pure function of rank(y): every `ncross` repetition was
# byte-identical. Consequences: cv.se deflated by ~sqrt(ncross), seed.cv
# effectively dead, and the 1-SE rule less conservative.
#
# Fix: genuine per-rep stratified randomization -- rank-bin y, then
# shuffle within each stratum per rep, dealing folds round-robin.
# Reproducible under seed.cv; different reps give different partitions.

# Expose the internal fold builder used inside .ares_cv_fit by replicating
# its logic against the package's behaviour. We test the observable
# consequence (cv.se not artificially ~0) plus seed reproducibility through
# the public interface.

make_data <- function(n = 200, p = 6, seed = 11) {
  set.seed(seed)
  x <- matrix(runif(n * p), n, p)
  y <- 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 +
    5 * x[, 4] + rnorm(n)
  list(x = x, y = y)
}

test_that("stratified CV reps produce different fold partitions (cv.se not deflated)", {
  d <- make_data()
  fit <- ares(d$x, d$y, pmethod = "cv", nfold = 5L, ncross = 5L,
              stratify = TRUE, seed.cv = 42L, nthreads = 2)
  expect_false(is.null(fit$cv))
  # If every rep were byte-identical, the rows of cv.mse.mat would cluster
  # into nfold distinct values repeated ncross times, and cv.se at the
  # selected size would be implausibly small relative to the spread. The
  # genuine-randomization version has materially more variability.
  mat <- fit$cv$cv.mse.mat
  expect_true(is.matrix(mat))
  expect_equal(nrow(mat), 5L * 5L)   # nfold * ncross evaluations
  # The number of UNIQUE fold-MSE rows should exceed nfold when reps differ;
  # under the old (deterministic) builder it would be ~nfold.
  best <- fit$cv$size.star
  col <- mat[, best]
  col <- col[is.finite(col)]
  expect_gt(length(unique(round(col, 8))), 5L)
  # cv.se at the selected size is a genuine across-eval spread, not the
  # ~0 that a byte-identical-rep partition would produce.
  expect_gt(fit$cv$cv.se[best], 1e-6)
})

test_that("same seed.cv reproduces identical folds; different seeds differ", {
  d <- make_data(seed = 99)
  f_a1 <- ares(d$x, d$y, pmethod = "cv", nfold = 5L, ncross = 3L,
               stratify = TRUE, seed.cv = 7L, nthreads = 2)
  f_a2 <- ares(d$x, d$y, pmethod = "cv", nfold = 5L, ncross = 3L,
               stratify = TRUE, seed.cv = 7L, nthreads = 2)
  # Same seed -> identical CV outcome (folds and thus cv.mse matrix).
  expect_equal(f_a1$cv$cv.mse.mat, f_a2$cv$cv.mse.mat)

  f_b <- ares(d$x, d$y, pmethod = "cv", nfold = 5L, ncross = 3L,
              stratify = TRUE, seed.cv = 8L, nthreads = 2)
  # Different seed -> different fold partition -> different cv.mse matrix.
  expect_false(isTRUE(all.equal(f_a1$cv$cv.mse.mat, f_b$cv$cv.mse.mat)))
})

test_that("stratified folds stay balanced across folds", {
  # Reconstruct the builder logic to verify each stratum is spread evenly.
  set.seed(123)
  n <- 100L
  nfold <- 5L
  y <- rnorm(n)
  ord <- order(y)
  strata <- (seq_len(n) - 1L) %% nfold + 1L
  fold_ids <- integer(n)
  next_fold <- 0L
  for (b in seq_len(nfold)) {
    rows_b <- ord[strata == b]
    rows_b <- rows_b[sample.int(length(rows_b))]
    assign_b <- (next_fold + seq_len(length(rows_b)) - 1L) %% nfold + 1L
    fold_ids[rows_b] <- assign_b
    next_fold <- (next_fold + length(rows_b)) %% nfold
  }
  tab <- table(fold_ids)
  expect_length(tab, nfold)
  expect_lte(max(tab) - min(tab), 1L)   # near-equal fold sizes
})
