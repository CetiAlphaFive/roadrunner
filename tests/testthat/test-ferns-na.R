# Missing predictor values fail every test; thresholds come from observed rows.

ferns_leaf_na <- function(fit, x, k) {
  leaf <- numeric(nrow(x))
  for (d in seq_len(fit$depth)) {
    j <- fit$splits$var[d, k]
    v <- x[[j]]
    bit <- if (fit$predictors$kind[j] == 2L) {             # level-subset test
      bitwAnd(bitwShiftR(fit$splits$subset[d, k], as.integer(v) - 1L), 1L) == 1L
    } else {
      as.numeric(if (is.factor(v)) as.integer(v) else v) < fit$splits$threshold[d, k]
    }
    bit[is.na(bit)] <- FALSE                 # a missing value fails the test
    leaf <- leaf + bit * 2^(d - 1)
  }
  leaf + 1
}

test_that("fits with missing values match a by-hand computation", {
  set.seed(4)
  n <- 30
  x <- data.frame(a = round(rnorm(n), 1),
                  b = factor(sample(c("p", "q", "r"), n, TRUE)),
                  i = sample(1:5, n, TRUE))
  x$a[c(2, 5, 9, 17)] <- c(NA, NaN, NA, NA)
  x$b[c(3, 9, 20)] <- NA
  x$i[c(1, 11)] <- NA
  y <- factor(sample(c("A", "B"), n, TRUE))
  fit <- .ferns_fit(.ferns_columns(x, "x"), .ferns_response(y, n), ferns = 6L,
                    depth = 3L, seed = 5, nthreads = 1L, keep_inbag = TRUE)
  C <- 2
  yi <- as.integer(y)
  oob <- matrix(0, n, C)
  noob <- integer(n)
  newsum <- matrix(0, n, C)
  for (k in 1:6) {
    for (d in 1:3) {
      j <- fit$splits$var[d, k]
      v <- x[[j]][!is.na(x[[j]])]          # thresholds use observed values only
      if (j == 1L) expect_true(fit$splits$threshold[d, k] %in% (outer(v, v, "+") / 2))
      if (j == 3L) expect_true(fit$splits$threshold[d, k] %in% v)
    }
    bag <- fit$inbag[, k]
    leaf <- ferns_leaf_na(fit, x, k)
    cnt <- matrix(0, C, 8)
    for (i in seq_len(n)) cnt[yi[i], leaf[i]] <- cnt[yi[i], leaf[i]] + bag[i]
    expect_equal(unname(fit$leaf_counts[, , k]), cnt, ignore_attr = TRUE)
    S <- unname(fit$leaf_scores[, , k])
    for (i in which(bag == 0)) {
      oob[i, ] <- oob[i, ] + S[, leaf[i]]
      noob[i] <- noob[i] + 1L
    }
    newsum <- newsum + t(S[, leaf])
  }
  oob[noob == 0, ] <- NA
  expect_identical(fit$oob_n, noob)
  expect_equal(unname(fit$oob_scores), oob, tolerance = 1e-12)
  expect_equal(unname(predict(fit, x, type = "scores")), newsum / 6, tolerance = 1e-12)
})

test_that("a row missing every predictor lands in the leaf of failed tests", {
  set.seed(6)
  n <- 80
  x <- data.frame(a = rnorm(n), b = factor(sample(letters[1:4], n, TRUE)),
                  o = factor(sample(c("lo", "hi"), n, TRUE), levels = c("lo", "hi"), ordered = TRUE))
  x$a[1:8] <- NA
  x$b[5:12] <- NA
  y <- factor(ifelse(is.na(x$a) | x$a > 0, "yes", "no"))
  fit <- ferns(x, y, ferns = 40, depth = 4, seed = 3, nthreads = 1)
  expect_false(anyNA(fit$oob_scores[fit$oob_n > 0, ]))
  nd <- data.frame(a = NA_real_, b = factor(NA, levels = letters[1:4]),
                   o = factor(NA, levels = c("lo", "hi"), ordered = TRUE))
  want <- rowMeans(fit$leaf_scores[, 1, ])
  expect_equal(drop(predict(fit, nd, type = "scores")), want, tolerance = 1e-12)
  # missingness is usable as signal
  expect_lt(fit$oob_error, 0.2)
})

test_that("a predictor with no observed value gives tests every row fails", {
  set.seed(8)
  n <- 40
  x <- data.frame(a = rnorm(n), none = NA_real_, nf = factor(rep(NA, n), levels = c("u", "v")),
                  n0 = factor(rep(NA, n)))
  y <- factor(rep(c("A", "B"), 20))
  fit <- .ferns_fit(.ferns_columns(x, "x"), .ferns_response(y, n), ferns = 30L,
                    depth = 3L, seed = 2, nthreads = 1L, keep_inbag = TRUE)
  on_none <- matrix(fit$splits$var %in% 2:4, 3)
  expect_true(any(fit$splits$var == 2L))
  expect_true(all(is.na(fit$splits$threshold[fit$splits$var == 2L])))
  yi <- as.integer(y)
  for (k in seq_len(fit$ferns)) {
    leaf <- ferns_leaf_na(fit, x, k)
    for (d in which(on_none[, k])) expect_true(all(bitwAnd(leaf - 1, 2^(d - 1)) == 0))
    cnt <- matrix(0, 2, 8)
    for (i in seq_len(n)) cnt[yi[i], leaf[i]] <- cnt[yi[i], leaf[i]] + fit$inbag[i, k]
    expect_equal(unname(fit$leaf_counts[, , k]), cnt, ignore_attr = TRUE)
  }
  expect_false(anyNA(predict(fit, x, type = "scores")))
})

test_that("fits with missing values are byte-identical at 1 and 4 threads", {
  set.seed(9)
  n <- 700
  x <- data.frame(a = rnorm(n), b = factor(sample(letters[1:5], n, TRUE)),
                  c = sample(1:9, n, TRUE), l = runif(n) < 0.3)
  for (j in 1:4) x[[j]][sample(n, 60)] <- NA
  y <- factor(sample(c("A", "B", "C"), n, TRUE))
  f1 <- ferns(x, y, ferns = 50, depth = 5, seed = 4, nthreads = 1)
  f4 <- ferns(x, y, ferns = 50, depth = 5, seed = 4, nthreads = 4)
  drop <- c("call", "nthreads_used")
  expect_identical(f1[setdiff(names(f1), drop)], f4[setdiff(names(f4), drop)])
  expect_identical(predict(f1, x, type = "scores"), predict(f4, x, type = "scores"))
})

test_that("integer and double storage of the same values give the same tests", {
  set.seed(12)
  n <- 60
  x <- data.frame(a = round(rnorm(n) * 3, 1), b = sample(-3:3, n, TRUE))
  y <- factor(sample(c("A", "B"), n, TRUE))
  fit <- ferns(x, y, ferns = 40, depth = 3, seed = 1, nthreads = 1)
  v <- c(-4L, -1L, 0L, 2L, 5L, NA, .Machine$integer.max, -.Machine$integer.max)
  as_int <- data.frame(a = v, b = rev(v))
  as_dbl <- data.frame(a = as.double(v), b = as.double(rev(v)))
  expect_identical(predict(fit, as_int, type = "scores"), predict(fit, as_dbl, type = "scores"))
})
