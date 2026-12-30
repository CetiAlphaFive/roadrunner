# The split searches of the survival and quantile forests pass over thresholds that cannot
# win. Here the root split of a tree is compared with a search over every threshold. There is
# one predictor, because grf-style forests draw the number of predictors tried at random.

root_split <- function(fit) {
  tr <- get_tree(fit, 1)
  nd <- tr$nodes[[1]]
  c(var = nd$split_variable, value = nd$split_value)
}

# The best (variable, midpoint) over all thresholds of all columns; stat(left) gives the
# criterion of a logical vector, NA when the split is not allowed.
search_all <- function(x, stat) {
  best <- c(var = NA, value = NA)
  top <- -Inf
  for (j in seq_len(ncol(x))) {
    v <- sort(unique(x[, j]))
    for (k in seq_len(length(v) - 1L)) {
      s <- stat(x[, j] <= v[k])
      if (!is.na(s) && s > top * (1 + 1e-12)) {
        top <- s
        best <- c(var = j, value = (v[k] + v[k + 1L]) / 2)
      }
    }
  }
  best
}

# squared logrank statistic
logrank2 <- function(time, status, left) {
  num <- den <- 0
  for (t in sort(unique(time[status == 1]))) {
    risk <- time >= t
    n <- sum(risk)
    if (n < 2) next
    d <- sum(risk & time == t & status == 1)
    n1 <- sum(risk & left)
    num <- num + sum(time == t & status == 1 & left) - n1 * d / n
    den <- den + n1 / n * (1 - n1 / n) * (n - d) / (n - 1) * d
  }
  if (den > 0) num^2 / den else NA
}

test_that("survival forests split at the largest logrank statistic", {
  for (s in 1:12) {
    set.seed(s)
    n <- 90
    x <- matrix(rnorm(n), n, 1)
    if (s %% 2 == 0) x <- round(x * 3) / 3
    tm <- rexp(n, exp(x[, 1]))
    tm <- if (s > 3) ceiling(tm * 5) / 5 else tm
    d <- rbinom(n, 1, 0.7)
    fit <- survival_frf(x, tm, d, num.trees = 1, sample.fraction = 1, honesty = FALSE, mtry = 1,
                        min.node.size = 60, alpha = 0.05, seed = s, num.threads = 1)
    mf <- max(ceiling(n * 0.05), 1)
    want <- search_all(x, function(left) {
      if (sum(d[left]) < mf || sum(d[!left]) < mf) NA else logrank2(tm, d, left)
    })
    expect_equal(root_split(fit), want)
  }
})

test_that("quantile forests split at the largest criterion", {
  qs <- c(0.1, 0.5, 0.9)
  for (s in 1:12) {
    set.seed(10 + s)
    n <- 120
    x <- matrix(rnorm(n), n, 1)
    if (s %% 2 == 0) x <- round(x * 3) / 3
    y <- x[, 1] * rnorm(n) + x[, 1]
    fit <- quantile_frf(x, y, quantiles = qs, num.trees = 1, sample.fraction = 1, honesty = FALSE,
                        mtry = 1, min.node.size = 80, alpha = 0.05, seed = s, num.threads = 1)
    cls <- findInterval(y, sort(y)[ceiling(n * qs)], left.open = TRUE) + 1L
    want <- search_all(x, function(left) {
      if (min(sum(left), sum(!left)) < ceiling(0.05 * n)) return(NA)
      sum(tabulate(cls[left], 4)^2) / sum(left) + sum(tabulate(cls[!left], 4)^2) / sum(!left)
    })
    expect_equal(root_split(fit), want)
  }
})
