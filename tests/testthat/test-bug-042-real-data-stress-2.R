# Problems found by fitting 1,578 tables from CRAN packages (0.0.0.9101).

test_that("ares() does not depend on the order of the rows", {
  # Dummies and a time stamp that nearly repeats another column: once x has a
  # linear trend in the basis, the second hinge of each pair is redundant, and
  # rounding used to decide whether it was kept.
  set.seed(1)
  n <- 300
  day <- sort(runif(n, 0, 60))
  g <- sample(6, n, TRUE)
  x <- cbind(outer(g, 2:6, "==") * 1, time = 1.4e9 + 86400 * round(day),
             day = day, z = rnorm(n), id = 2e8 + sample(1e5, n))
  colnames(x)[1:5] <- paste0("g", 2:6)
  y <- 5 * sin(day / 6) + g + x[, "z"]^2 + rnorm(n)
  for (degree in 1:2) {
    fit <- ares(x, y, degree = degree, nthreads = 1)
    for (s in 1:4) {
      set.seed(s)
      i <- sample(n)
      other <- ares(x[i, ], y[i], degree = degree, nthreads = 1)
      expect_equal(other$gcv, fit$gcv, tolerance = 1e-6)
      expect_equal(predict(other, x), predict(fit, x), tolerance = 1e-5)
    }
  }
})

test_that("ares() keeps a sensible RSS on nearly collinear bases", {
  # A step function of few levels that the basis can fit exactly: the running
  # RSS went negative.
  set.seed(2)
  v <- sample(seq(4, 15, by = 0.1), 400, TRUE)
  x <- cbind(a = v, b = v + 1e-6 * rnorm(400), c = 1e4 + v)
  y <- (v - 4) / 11
  out <- capture.output(fit <- ares(x, y, trace = 2, nthreads = 1))
  rss <- as.numeric(sub(".*rss=([^ ]+) .*", "\\1", grep("^forward step", out, value = TRUE)))
  expect_true(all(rss >= 0))
  expect_gte(fit$rss, 0)
})

test_that("a binomial ares() goes past a variable whose only knot is not linear", {
  # Values -1, 0, 1 leave 0 as the only knot. The V shape there was replaced by
  # a straight line, and the forward pass stopped after that one term.
  set.seed(3)
  n <- 1500
  x <- matrix(sample(-1:1, n * 6, TRUE), n, dimnames = list(NULL, letters[1:6]))
  eta <- 3 * abs(x[, 1]) - 3 * abs(x[, 2]) + 2 * x[, 3] + 2 * abs(x[, 4]) - 1.4
  y <- rbinom(n, 1, plogis(2 * eta))
  tr <- 1:1000
  fit <- ares(x[tr, ], y[tr], family = "binomial", nthreads = 1)
  used <- colnames(x)[colSums(fit$dirs[fit$selected.terms, , drop = FALSE] != 0) > 0]
  expect_true(all(c("a", "b", "c", "d") %in% used))
  p <- predict(fit, x[-tr, ], type = "response")
  bayes <- mean((eta[-tr] > 0) != y[-tr])
  expect_lt(mean((p > 0.5) != y[-tr]), bayes + 0.05)
  # A 0/1 column, where the pair adds nothing, still enters as a linear term.
  z <- cbind(u = rbinom(n, 1, 0.5), v = runif(n))
  lin <- ares(z, 3 * z[, 1] + rnorm(n) / 5, auto.linpreds = TRUE, nthreads = 1)
  expect_true(2 %in% lin$dirs[, "u"])
})

test_that("bgam() does not depend on the overall size of the weights", {
  set.seed(4)
  n <- 300
  x <- cbind(a = runif(n), b = rnorm(n))
  y <- 20 + 3 * sin(6 * x[, 1]) + x[, 2] + rnorm(n) / 3
  yb <- rbinom(n, 1, plogis(2 * sin(6 * x[, 1])))
  w <- runif(n, 0.2, 3)
  for (fam in c("gaussian", "binomial")) {
    yy <- if (fam == "gaussian") y else yb
    p <- function(w) predict(bgam(x, yy, weights = w, family = fam, mstop = 50, seed.cv = 1, nthreads = 1), x)
    for (k in c(1e-6, 1e4)) expect_equal(p(k * w), p(w), tolerance = 1e-8)
    expect_equal(p(rep(7, n)), p(NULL), tolerance = 1e-8)
  }
})

test_that("bgam() starts from the weighted mean", {
  set.seed(5)
  n <- 400
  g <- rep(0:1, each = n / 2)
  y <- 10 * g + rnorm(n)
  w <- ifelse(g == 1, 9, 1)
  x <- cbind(z = rnorm(n))
  p <- predict(bgam(x, y, weights = w, mstop = 1, nu = 0.01, nthreads = 1), x)
  expect_equal(mean(p), weighted.mean(y, w), tolerance = 0.02)
})

test_that("frf() tries at least two variables per split", {
  set.seed(6)
  n <- 400
  x <- data.frame(a = runif(n), b = runif(n), c = runif(n), d = runif(n))
  y <- 10 * x$a + rnorm(n) / 10
  fit <- frf(x = x, y = y, num.trees = 100, seed = 1, num.threads = 1)
  expect_equal(fit$mtry, 2)
  expect_equal(frf(x = x[1:3], y = factor(y > 5), num.trees = 5, seed = 1, num.threads = 1)$mtry, 2)
  expect_equal(frf(x = x[1], y = y, num.trees = 5, seed = 1, num.threads = 1)$mtry, 1)
  # Regression: the larger of ceiling(sqrt(p)) and floor(p / 3).
  mtry_of <- function(p, y) {
    frf(x = matrix(runif(n * p), n), y = y, num.trees = 5, seed = 1, num.threads = 1)$mtry
  }
  p <- c(1, 2, 3, 4, 5, 9, 10, 15, 30)
  expect_equal(vapply(p, mtry_of, 1, y = y), c(1, 2, 2, 2, 3, 3, 4, 5, 10))
  expect_equal(vapply(p, mtry_of, 1, y = factor(y > 5)), c(1, 2, 2, 2, 2, 3, 3, 3, 5))
  one <- frf(x = x, y = y, num.trees = 100, seed = 1, num.threads = 1, mtry = 1)
  expect_lt(fit$prediction.error, 0.7 * one$prediction.error)
})

test_that("frf_many() keeps the default mtry of frf()", {
  set.seed(8)
  x <- data.frame(a = runif(200), b = runif(200), c = runif(200))
  y <- factor(x$a + rnorm(200) / 5 > 0.5)
  many <- frf_many(x, y, seeds = 1, num.trees = 50, num.threads = 1)
  one <- frf(x = x, y = y, seed = 1, num.trees = 50, probability = TRUE, num.threads = 1)
  expect_equal(unname(many[, , 1]), unname(one$probabilities))
})

test_that("plda() handles a column that is constant within every class in any units", {
  set.seed(7)
  y <- factor(rep(1:5, each = 30))
  x <- cbind(a = rnorm(150), dose = c(0, 1, 2, 4, 8)[y], b = rnorm(150))
  post <- lapply(c(1e-6, 1, 1000, 1e6), function(k) {
    set.seed(1)
    fit <- plda(x * k, y, nthreads = 1)
    expect_lt(mean(as.character(predict(fit, x * k, type = "class")) != y), 0.05)
    predict(fit, x * k, type = "posterior")
  })
  for (p in post[-1]) expect_equal(p, post[[1]], tolerance = 1e-6)
})
