# A tiny tree recomputed in plain R from the definitions: Gini improvement
# n_A * I(A) - n_L * I(L) - n_R * I(R) with I = 1 - sum p_k^2, the split point
# at the midpoint, the side with the smaller mean class index on the left, and
# a split kept only if it lowers the misclassification count by more than
# cp * R(root).

gini_n <- function(cnt) sum(cnt) - sum(cnt^2) / sum(cnt)
risk <- function(cnt) sum(cnt) - max(cnt)

test_that("root split of a numeric predictor, by hand", {
  x <- c(2.5, 1, 7, 4, 3, 9, 6, 5, 8, 10, 11, 12)
  y <- factor(c("a", "a", "b", "a", "a", "b", "b", "a", "a", "b", "b", "b"))
  K <- nlevels(y)
  o <- order(x)
  xs <- x[o]
  ys <- as.integer(y)[o]
  tot <- tabulate(ys, K)
  best <- -Inf
  for (i in 1:(length(x) - 1)) {
    if (xs[i] == xs[i + 1]) next
    cl <- tabulate(ys[1:i], K)
    imp <- gini_n(tot) - gini_n(cl) - gini_n(tot - cl)
    if (imp > best) {
      best <- imp
      cut <- (xs[i] + xs[i + 1]) / 2
      low <- cl
    }
  }
  high <- tot - low
  low_left <- sum(seq_len(K) * low) / sum(low) < sum(seq_len(K) * high) / sum(high)
  fit <- cart(data.frame(x = x), y, cp = 0, minsplit = 2, minbucket = 1, maxdepth = 1)
  fr <- fit$frame
  expect_identical(fr$var[1], "x")
  expect_equal(fr$cut[1], cut)
  expect_equal(fr$improve[1], best)
  expect_identical(fr$left[1], if (low_left) sprintf("< %.7g", cut) else sprintf(">= %.7g", cut))
  expect_identical(unname(fr$counts[2, ]), if (low_left) low else high)
  expect_identical(unname(fr$counts[3, ]), if (low_left) high else low)
  # the class probabilities are the leaf proportions
  expect_equal(unname(fr$prob[2, ]), unname(fr$counts[2, ] / fr$n[2]))

  # pruning: the split lowers the risk by d; it is kept iff d > cp * R(root)
  d <- risk(tot) - risk(low) - risk(high)
  thr <- d / risk(tot)
  expect_identical(nrow(cart(data.frame(x = x), y, cp = thr * 0.999, minsplit = 2,
                             minbucket = 1, maxdepth = 1)$frame), 3L)
  expect_identical(nrow(cart(data.frame(x = x), y, cp = thr * 1.001, minsplit = 2,
                             minbucket = 1, maxdepth = 1)$frame), 1L)
})

test_that("a split that lowers only the impurity survives through its subtree", {
  # XOR: neither root split lowers the misclassification count, the two
  # second-level splits do; with cp = 0 the whole subtree is kept
  x1 <- rep(c(0, 0, 1, 1), times = c(5, 3, 3, 4))
  x2 <- rep(c(0, 1, 0, 1), times = c(5, 3, 3, 4))
  y <- factor(ifelse(x1 == x2, "s", "d"))
  fit <- cart(data.frame(x1, x2), y, cp = 0, minsplit = 2, minbucket = 1)
  leaves <- fit$frame$var == "<leaf>"
  expect_true(all(fit$frame$loss[leaves] == 0))
  root <- fit$frame$counts[1, ]
  # subtree complexity (risk decrease per split) of the root
  thr <- (risk(root) - sum(fit$frame$loss[leaves])) / (sum(!leaves)) / risk(root)
  expect_identical(nrow(fit$frame), 7L)
  expect_identical(nrow(cart(data.frame(x1, x2), y, cp = thr * 0.999, minsplit = 2, minbucket = 1)$frame), 7L)
  expect_identical(nrow(cart(data.frame(x1, x2), y, cp = thr * 1.001, minsplit = 2, minbucket = 1)$frame), 1L)
})

test_that("unordered factor with three classes: best of all level subsets, by hand", {
  g <- factor(rep(c("p", "q", "r", "s"), times = c(5, 4, 6, 5)))
  y <- factor(c("a", "a", "a", "b", "c",  "b", "b", "b", "a",
                "c", "c", "c", "c", "b", "a",  "a", "b", "a", "a", "a"))
  K <- nlevels(y)
  tot <- tabulate(as.integer(y), K)
  lev <- levels(g)
  best <- -Inf
  for (m in 1:(2^(length(lev) - 1) - 1)) {
    inset <- lev[bitwAnd(m, 2^(seq_along(lev) - 1)) > 0]
    cl <- tabulate(as.integer(y)[g %in% inset], K)
    imp <- gini_n(tot) - gini_n(cl) - gini_n(tot - cl)
    if (imp > best + 1e-12) {
      best <- imp
      bset <- inset
    }
  }
  fit <- cart(data.frame(g = g), y, cp = 0, minsplit = 2, minbucket = 1, maxdepth = 1)
  fr <- fit$frame
  expect_equal(fr$improve[1], best)
  sides <- list(strsplit(fr$left[1], ",")[[1]], strsplit(fr$right[1], ",")[[1]])
  expect_true(any(vapply(sides, setequal, logical(1L), bset)))
})
