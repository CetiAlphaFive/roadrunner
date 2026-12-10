# The engine against a by-hand computation, and its invariants.

ferns_leaf_by_hand <- function(fit, x, k) {
  leaf <- numeric(nrow(x))
  for (d in seq_len(fit$depth)) {
    j <- fit$splits$var[d, k]
    v <- x[[j]]
    bit <- if (fit$predictors$kind[j] == 2L) {             # level-subset test
      bitwAnd(bitwShiftR(fit$splits$subset[d, k], as.integer(v) - 1L), 1L) == 1L
    } else {
      as.numeric(if (is.factor(v)) as.integer(v) else v) < fit$splits$threshold[d, k]
    }
    leaf <- leaf + bit * 2^(d - 1)
  }
  leaf + 1
}

test_that("a small fit matches a by-hand computation from the definition", {
  set.seed(3)
  n <- 24
  x <- data.frame(a = round(rnorm(n), 1),
                  b = factor(sample(c("p", "q", "r"), n, TRUE)),
                  i = sample(1:5, n, TRUE),
                  o = factor(sample(c("lo", "mid", "hi"), n, TRUE),
                             levels = c("lo", "mid", "hi"), ordered = TRUE))
  y <- factor(sample(c("A", "B", "C"), n, TRUE))
  C <- 3
  yi <- as.integer(y)
  for (mode in c("subset", "threshold")) {
    fit <- .ferns_fit(.ferns_columns(x, "x", mode), .ferns_response(y, n), ferns = 4L,
                      depth = 3L, seed = 11, nthreads = 1L, keep_inbag = TRUE)
    expect_identical(fit$predictors$kind[4], if (mode == "subset") 2L else 1L)
    expect_true(any(fit$splits$var == 4L))   # the ordered column is tested
    oob <- matrix(0, n, C)
    noob <- integer(n)
    newsum <- matrix(0, n, C)
    for (k in 1:4) {
      for (d in 1:3) {
        j <- fit$splits$var[d, k]
        v <- x[[j]]
        if (j == 1L) {                   # numeric: mean of two observed values
          expect_true(fit$splits$threshold[d, k] %in% (outer(v, v, "+") / 2))
        } else if (j == 2L || (j == 4L && mode == "subset")) {
          # factor, or ordered factor as a subset: one of the 2^(3-1) - 1 partitions
          expect_true(fit$splits$subset[d, k] %in% 1:3)
          expect_true(is.na(fit$splits$threshold[d, k]))
        } else {                         # integer / ordered threshold: one observed value
          expect_true(fit$splits$threshold[d, k] %in% as.integer(v))
        }
      }
      bag <- fit$inbag[, k]
      expect_identical(sum(bag), as.integer(n))
      leaf <- ferns_leaf_by_hand(fit, x, k)
      cnt <- matrix(0, C, 8)
      for (i in seq_len(n)) cnt[yi[i], leaf[i]] <- cnt[yi[i], leaf[i]] + bag[i]
      expect_equal(unname(fit$leaf_counts[, , k]), cnt, ignore_attr = TRUE)
      ny <- rowSums(cnt)
      S <- log(sweep(1 + cnt, 2, colSums(cnt) + C, "/")) - log((1 + ny) / (n + C))
      expect_equal(unname(fit$leaf_scores[, , k]), S, tolerance = 1e-12)
      for (i in which(bag == 0)) {
        oob[i, ] <- oob[i, ] + S[, leaf[i]]
        noob[i] <- noob[i] + 1L
      }
      newsum <- newsum + t(S[, leaf])
    }
    oob[noob == 0, ] <- NA
    expect_identical(fit$oob_n, noob)
    expect_equal(unname(fit$oob_scores), oob, tolerance = 1e-12)
    expect_equal(unname(predict(fit, x, type = "scores")), newsum / 4, tolerance = 1e-12)
    best <- max.col(oob, ties.method = "first")
    expect_identical(as.integer(fit$oob_class), best)
    expect_equal(fit$oob_error, mean(best != as.integer(y), na.rm = TRUE))
  }
})

test_that("an empty leaf scores the log ratio of 1/C to the smoothed class share", {
  x <- data.frame(a = factor(c("u", "u", "v", "v", "u", "v")))
  y <- factor(c("A", "B", "C", "A", "A", "B"))
  fit <- .ferns_fit(.ferns_columns(x, "x"), .ferns_response(y, 6L), ferns = 1L,
                    depth = 2L, seed = 1, nthreads = 1L, keep_inbag = TRUE)
  # both levels test the same two-level factor: leaves 2 and 3 are empty
  expect_identical(colSums(fit$leaf_counts[, , 1])[2:3], c(0, 0))
  ny <- unname(rowSums(fit$leaf_counts[, , 1]))
  expect_equal(unname(fit$leaf_scores[, 2, 1]), log(1 / 3) - log((1 + ny) / (6 + 3)),
               tolerance = 1e-14)
})

test_that("fits and predictions are byte-identical at 1 and 4 threads", {
  set.seed(5)
  n <- 700
  x <- data.frame(a = rnorm(n), b = factor(sample(letters[1:6], n, TRUE)),
                  c = sample(1:9, n, TRUE),
                  d = factor(sample(c("x", "y", "z"), n, TRUE), ordered = TRUE))
  y <- factor(sample(c("A", "B", "C"), n, TRUE))
  f1 <- ferns(x, y, ferns = 60, depth = 4, seed = 9, nthreads = 1)
  f4 <- ferns(x, y, ferns = 60, depth = 4, seed = 9, nthreads = 4)
  expect_identical(f4$nthreads_used, 4L)
  drop <- c("call", "nthreads_used")
  expect_identical(f1[setdiff(names(f1), drop)], f4[setdiff(names(f4), drop)])
  # predict() runs on the fit's thread count: 1 for f1, 4 for f4
  expect_identical(predict(f1, x, type = "scores"), predict(f4, x, type = "scores"))
  # deep ferns use the wide out-of-bag buffer in the threaded path
  d1 <- ferns(x[1:150, ], y[1:150], ferns = 4, depth = 15, seed = 2, nthreads = 1)
  d2 <- ferns(x[1:150, ], y[1:150], ferns = 4, depth = 15, seed = 2, nthreads = 2)
  expect_identical(d1$oob_scores, d2$oob_scores)
  expect_identical(d1$oob_n, d2$oob_n)
})

test_that("seed = NULL draws from R's stream; an integer seed leaves it alone", {
  x <- iris[1:4]
  y <- iris$Species
  set.seed(42)
  a <- ferns(x, y, ferns = 20, nthreads = 1)
  set.seed(42)
  b <- ferns(x, y, ferns = 20, nthreads = 1)
  expect_identical(a$oob_scores, b$oob_scores)
  expect_identical(a$seed, b$seed)
  set.seed(1)
  before <- .Random.seed
  c1 <- ferns(x, y, ferns = 20, seed = 7, nthreads = 2)
  expect_identical(.Random.seed, before)
  c2 <- ferns(x, y, ferns = 20, seed = 7, nthreads = 1)
  expect_identical(c1$leaf_scores, c2$leaf_scores)
  expect_false(identical(c1$leaf_scores, a$leaf_scores))
})

test_that("a row in every bootstrap sample gets NA out-of-bag scores", {
  x <- data.frame(a = c(1, 2, 3))
  y <- factor(c("A", "B", "A"))
  fit <- ferns(x, y, ferns = 1, depth = 1, seed = 2, nthreads = 1)
  never <- fit$oob_n == 0L
  expect_true(any(never))
  expect_true(all(is.na(fit$oob_scores[never, ])))
  expect_true(all(is.na(fit$oob_class[never])))
  expect_false(anyNA(fit$oob_scores[!never, ]))
})

test_that("the threaded paths match the serial ones above the serial cutoff", {
  set.seed(14)
  n <- 3000
  x <- data.frame(a = rnorm(n), b = factor(sample(letters[1:6], n, TRUE)))
  y <- factor(sample(c("A", "B", "C", "D", "E"), n, TRUE))
  # depth 14 with five classes needs the wide out-of-bag buffer
  d1 <- ferns(x, y, ferns = 12, depth = 14, seed = 3, nthreads = 1)
  d3 <- ferns(x, y, ferns = 12, depth = 14, seed = 3, nthreads = 3)
  expect_identical(d1$oob_scores, d3$oob_scores)
  expect_identical(d1$oob_n, d3$oob_n)
  expect_identical(predict(d1, x, type = "scores"), predict(d3, x, type = "scores"))
})

test_that("fits of 8192 rows or more are the same for any number of threads", {
  set.seed(15)
  n <- 8200
  x <- data.frame(a = rnorm(n), b = factor(sample(letters[1:5], n, TRUE)), c = runif(n))
  x$c[seq(1, n, 13)] <- NA
  y <- factor(sample(c("A", "B", "C"), n, TRUE))
  f1 <- ferns(x, y, ferns = 16, depth = 5, seed = 5, nthreads = 1)
  f3 <- ferns(x, y, ferns = 16, depth = 5, seed = 5, nthreads = 3)
  expect_identical(f1$leaf_scores, f3$leaf_scores)
  expect_identical(f1$oob_scores, f3$oob_scores)
  expect_identical(f1$oob_n, f3$oob_n)
  # a row is left out of a bootstrap sample with probability about exp(-1)
  expect_gt(mean(f1$oob_n) / 16, 0.34)
  expect_lt(mean(f1$oob_n) / 16, 0.40)
})
