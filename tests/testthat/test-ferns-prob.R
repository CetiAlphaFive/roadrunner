# predict.ferns(type = "prob"): scores calibrated on the out-of-bag scores.

ferns_prob_data <- function(n, classes = 2L, seed = 1) {
  set.seed(seed)
  x <- matrix(rnorm(n * 6), n, dimnames = list(NULL, paste0("x", 1:6)))
  eta <- cbind(0, x[, 1] + 0.5 * x[, 2], if (classes == 3L) x[, 3] - x[, 1])
  p <- exp(eta) / rowSums(exp(eta))
  y <- factor(apply(p, 1, function(q) sample.int(classes, 1L, prob = q)), levels = seq_len(classes),
              labels = letters[seq_len(classes)])
  list(x = as.data.frame(x), y = y)
}
ferns_logloss <- function(p, y) -mean(log(p[cbind(seq_along(y), as.integer(y))]))

test_that("type = \"prob\" returns a probability matrix and leaves the other types alone", {
  d <- ferns_prob_data(400, 3L)
  fit <- ferns(d$x, d$y, ferns = 100, seed = 1, nthreads = 1)
  nd <- d$x[1:25, ]
  expect_s3_class(predict(fit, nd), "factor")
  expect_identical(predict(fit, nd, type = "scores"), predict(fit, nd, "scores"))
  for (cal in c("logistic", "isotonic")) {
    p <- predict(fit, nd, type = "prob", calibration = cal)
    expect_identical(dim(p), c(25L, 3L))
    expect_identical(colnames(p), levels(d$y))
    expect_equal(rowSums(p), rep(1, 25), tolerance = 1e-12)
    expect_true(all(p > 0 & p < 1))
  }
  expect_identical(predict(fit, nd, type = "prob"), predict(fit, nd, type = "prob", calibration = "logistic"))
  expect_error(predict(fit, nd, type = "prob", calibration = "beta"))
})

test_that("with two classes the probability rises with the score difference", {
  d <- ferns_prob_data(600)
  fit <- ferns(d$x, d$y, ferns = 150, seed = 2, nthreads = 1)
  nd <- ferns_prob_data(300, seed = 9)$x
  s <- predict(fit, nd, type = "scores")
  o <- order(s[, 2] - s[, 1])
  for (cal in c("logistic", "isotonic")) {
    p <- predict(fit, nd, type = "prob", calibration = cal)
    expect_equal(p[, 1], 1 - p[, 2], tolerance = 1e-12)
    expect_false(is.unsorted(p[o, 2]))
  }
})

test_that("calibrated probabilities beat the base rate and the uncalibrated scores on new rows", {
  for (classes in 2:3) {
    d <- ferns_prob_data(1500, classes)
    te <- ferns_prob_data(3000, classes, seed = 7)
    fit <- ferns(d$x, d$y, ferns = 300, seed = 3, nthreads = 1)
    prior <- as.numeric(table(d$y)) / length(d$y)
    base <- ferns_logloss(matrix(prior, nrow(te$x), classes, byrow = TRUE), te$y)
    z <- exp(sweep(predict(fit, te$x, type = "scores"), 2, log(prior), "+"))
    raw <- ferns_logloss(z / rowSums(z), te$y)
    for (cal in c("logistic", "isotonic")) {
      ll <- ferns_logloss(predict(fit, te$x, type = "prob", calibration = cal), te$y)
      expect_lt(ll, base)
      expect_lt(ll, raw)
    }
  }
})

test_that("perfectly separated classes give finite probabilities without a warning", {
  d <- iris
  d$Species <- factor(d$Species == "setosa", labels = c("other", "setosa"))
  fit <- ferns(Species ~ ., data = d, ferns = 200, seed = 1, nthreads = 1)
  for (cal in c("logistic", "isotonic")) {
    expect_no_warning(p <- predict(fit, d, type = "prob", calibration = cal))
    expect_true(all(is.finite(p)))
    expect_true(all(p > 0 & p < 1))
    expect_gt(min(p[d$Species == "setosa", "setosa"]), 0.5)
    expect_lt(max(p[d$Species == "other", "setosa"]), 0.5)
  }
  fit3 <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
  expect_no_warning(p3 <- predict(fit3, iris, type = "prob"))
  expect_true(all(is.finite(p3)))
})

test_that("without newdata the out-of-bag rows are calibrated and never-out-of-bag rows are NA", {
  for (k in c(1L, 3L, 100L)) {
    fit <- ferns(Species ~ ., data = iris, ferns = k, seed = 1, nthreads = 1)
    for (cal in c("logistic", "isotonic")) {
      p <- predict(fit, type = "prob", calibration = cal)
      expect_identical(dim(p), c(150L, 3L))
      expect_identical(is.na(p[, 1]), fit$oob_n == 0L)
      ok <- fit$oob_n > 0L
      expect_equal(rowSums(p[ok, , drop = FALSE]), rep(1, sum(ok)), tolerance = 1e-12)
      expect_true(all(is.finite(predict(fit, iris, type = "prob", calibration = cal))))
    }
  }
})

test_that("the fit is not changed by asking for probabilities", {
  d <- ferns_prob_data(300)
  fit <- ferns(d$x, d$y, ferns = 50, seed = 4, nthreads = 1)
  before <- fit
  invisible(predict(fit, d$x, type = "prob"))
  expect_identical(fit, before)
  expect_identical(names(fit), names(ferns(d$x, d$y, ferns = 50, seed = 4, nthreads = 1)))
})

test_that("neither calibration reverses the order of the scores", {
  set.seed(6)
  m <- rnorm(400)
  pos <- stats::runif(400) < stats::plogis(-1.5 * m)     # scores that point the wrong way
  m_new <- seq(-2, 2, length.out = 9)
  pl <- .ferns_cal_logistic(m, pos, m_new)
  expect_equal(pl, rep(pl[1], 9))
  expect_equal(pl[1], mean(pos), tolerance = 0.01)
  pi <- .ferns_cal_isotonic(m, pos, m_new)
  expect_false(is.unsorted(pi))
  pos2 <- stats::runif(400) < stats::plogis(1.5 * m)
  pl2 <- .ferns_cal_logistic(m, pos2, m_new)
  expect_true(all(diff(pl2) > 0))
})
