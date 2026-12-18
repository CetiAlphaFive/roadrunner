# boosted_trees(): engine arithmetic, categorical handling, determinism, interface.

bt_data <- function(n = 600L, seed = 1L) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = runif(n),
                  g = factor(sample(letters[1:6], n, TRUE)),
                  h = factor(sample(sprintf("L%02d", 1:25), n, TRUE)),
                  u = sample(c("p", "q"), n, TRUE), stringsAsFactors = FALSE)
  eff <- stats::setNames(seq(-1.5, 1.5, length.out = 25), sprintf("L%02d", 1:25))
  f <- d$x1 + 2 * (d$g %in% c("a", "b")) + eff[d$h] + (d$u == "p") * d$x1
  list(d = d, f = as.numeric(f), y = as.numeric(f) + rnorm(n))
}
quiet <- list(random_strength = 0, bootstrap_type = "No")

test_that("one tree on one binary column has the closed-form leaf values", {
  set.seed(3)
  n <- 500L
  x <- data.frame(x = rep(c(0, 1), c(150, 350)))
  y <- 2 * x$x + rnorm(n)
  for (l2 in c(3, 10)) {
    f <- boosted_trees(x, y, iterations = 1, depth = 1, learning_rate = 1, l2_leaf_reg = l2,
                       random_strength = 0, bootstrap_type = "No", seed = 1, nthreads = 1)
    r <- y - mean(y)
    want <- mean(y) + tapply(r, x$x, sum) / (tapply(r, x$x, length) + l2)
    expect_equal(predict(f, data.frame(x = c(0, 1))), as.numeric(want), tolerance = 1e-12)
  }
  # a weight of 2 on every row is the unweighted fit (the penalty follows the mean weight)
  f1 <- boosted_trees(x, y, iterations = 5, depth = 1, learning_rate = 0.5,
                      random_strength = 0, bootstrap_type = "No", seed = 1, nthreads = 1)
  f2 <- boosted_trees(x, y, iterations = 5, depth = 1, learning_rate = 0.5, weights = rep(2, n),
                      random_strength = 0, bootstrap_type = "No", seed = 1, nthreads = 1)
  expect_equal(predict(f2, x), predict(f1, x), tolerance = 1e-12)
})

test_that("without its random parts a fit reproduces CatBoost's predictions", {
  ref <- readRDS(system.file("testdata", "boosted-trees-reference.rds", package = "roadrunner"))
  a <- c(ref$args, list(seed = 1L, nthreads = 1L))
  f <- do.call(boosted_trees, c(list(ref$d, ref$y), a))
  expect_equal(predict(f, ref$d), ref$rmse, tolerance = 1e-5)
  fb <- do.call(boosted_trees, c(list(ref$d, factor(ref$yb)), a))
  expect_equal(predict(fb, ref$d, type = "link"), ref$logloss, tolerance = 1e-5)
  # target statistics, combinations and the model-size penalty, rows in their own order
  a <- c(ref$cargs, list(seed = 1L, nthreads = 1L))
  fc <- do.call(boosted_trees, c(list(ref$dc, ref$yc), a))
  expect_equal(predict(fc, ref$dc), ref$crmse, tolerance = 1e-5)
  expect_true(any(lengths(lapply(fc$model$projections, function(p) c(p$cats, p$fs_feature))) > 1L))
  fcb <- do.call(boosted_trees, c(list(ref$dc, factor(ref$ycb)), a))
  expect_equal(predict(fcb, ref$dc, type = "link"), ref$clogloss, tolerance = 1e-5)
  # ordered boosting, rows in their own order
  a <- c(ref$oargs, list(seed = 1L, nthreads = 1L))
  fo <- do.call(boosted_trees, c(list(ref$d, ref$y), a))
  expect_equal(predict(fo, ref$d), ref$ormse, tolerance = 1e-5)
  fob <- do.call(boosted_trees, c(list(ref$d, factor(ref$yb)), a))
  expect_equal(predict(fob, ref$d, type = "link"), ref$ologloss, tolerance = 1e-5)
})

test_that("a fit is the same for every thread count and every repeat", {
  z <- bt_data(500L, 2L)
  for (y in list(z$y, factor(z$y > 0))) {
    f1 <- boosted_trees(z$d, y, iterations = 40, seed = 11, nthreads = 1)
    f4 <- boosted_trees(z$d, y, iterations = 40, seed = 11, nthreads = 4)
    expect_identical(f1$model, f4$model)
    expect_identical(f1$importance, f4$importance)
    expect_identical(predict(f1, z$d, nthreads = 1), predict(f4, z$d, nthreads = 4))
    expect_identical(boosted_trees(z$d, y, iterations = 40, seed = 11, nthreads = 4)$model, f4$model)
    expect_false(identical(boosted_trees(z$d, y, iterations = 40, seed = 12, nthreads = 1)$model, f1$model))
  }
})

test_that("categorical predictors carry their signal and new levels are handled", {
  z <- bt_data(1500L, 4L)
  te <- bt_data(2000L, 40L)
  f <- boosted_trees(z$d, z$y, iterations = 300, seed = 1, nthreads = 2)
  expect_lt(sqrt(mean((predict(f, te$d) - te$f)^2)), 0.6)
  # against a fit that cannot see the categorical columns
  fnum <- boosted_trees(z$d[c("x1", "x2")], z$y, iterations = 300, seed = 1, nthreads = 2)
  expect_gt(sqrt(mean((predict(fnum, te$d) - te$f)^2)), 1.0)
  expect_equal(sum(f$importance), 100)
  expect_true(all(f$importance >= 0))
  expect_identical(names(f$importance), names(z$d))
  # the two-level column is split by level, the others by target statistics
  expect_true(any(f$model$splits[, 1] == 1L))
  expect_true(any(f$model$splits[, 1] == 2L))
  expect_gt(length(f$model$projections), 2L)   # combinations were used
  # a level never seen, and a missing value, score like one another
  nd <- te$d[1:3, ]
  nd$h <- c("L01", "never", NA)
  p <- predict(f, nd)
  expect_true(all(is.finite(p)))
  nd2 <- nd
  nd2$h[3] <- "another"
  expect_identical(predict(f, nd2)[3], p[3])
  nd$x1[1] <- NA
  expect_true(is.finite(predict(f, nd)[1]))
})

test_that("a column of row identifiers does not leak the response", {
  z <- bt_data(1200L, 5L)
  te <- bt_data(2000L, 50L)
  z$d$id <- sprintf("id%05d", seq_len(nrow(z$d)))
  te$d$id <- sprintf("new%05d", seq_len(nrow(te$d)))
  with_id <- boosted_trees(z$d, z$y, iterations = 300, seed = 1, nthreads = 2)
  without <- boosted_trees(z$d[names(z$d) != "id"], z$y, iterations = 300, seed = 1, nthreads = 2)
  e1 <- sqrt(mean((predict(with_id, te$d) - te$f)^2))
  e0 <- sqrt(mean((predict(without, te$d) - te$f)^2))
  expect_lt(e1, 1.2 * e0)
})

test_that("a two-level factor split by level is the numeric 0/1 column", {
  set.seed(6)
  n <- 400L
  d <- data.frame(x = rnorm(n), u = factor(sample(c("p", "q"), n, TRUE)))
  y <- d$x + (d$u == "q") + rnorm(n)
  a <- c(list(iterations = 30, depth = 3, learning_rate = 0.2, seed = 1, nthreads = 1), quiet)
  f1 <- do.call(boosted_trees, c(list(d, y), a))
  f2 <- do.call(boosted_trees, c(list(data.frame(x = d$x, u = as.numeric(d$u == "q")), y), a))
  expect_equal(predict(f1, d), predict(f2, data.frame(x = d$x, u = as.numeric(d$u == "q"))),
               tolerance = 1e-12)
})

test_that("missing numeric values go below every value", {
  set.seed(8)
  n <- 500L
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$x[sample(n, 80)] <- NA
  y <- ifelse(is.na(d$x), 3, d$x) + rnorm(n, sd = 0.3)
  f <- boosted_trees(d, y, iterations = 200, seed = 1, nthreads = 1)
  expect_lt(abs(mean(predict(f, data.frame(x = NA_real_, z = 0))) - 3), 0.3)
  expect_lt(abs(predict(f, data.frame(x = -1, z = 0)) + 1), 0.4)
})

test_that("binary classification returns probabilities, links and classes", {
  z <- bt_data(800L, 9L)
  y <- factor(ifelse(z$f + rnorm(800L) > 0.5, "yes", "no"), levels = c("no", "yes"))
  f <- boosted_trees(z$d, y, iterations = 150, seed = 1, nthreads = 2)
  expect_identical(f$loss_function, "Logloss")
  p <- predict(f, z$d)
  expect_true(all(p > 0 & p < 1))
  expect_equal(p, 1 / (1 + exp(-predict(f, z$d, type = "link"))))
  cls <- predict(f, z$d, type = "class")
  expect_identical(levels(cls), c("no", "yes"))
  expect_gt(mean(cls == y), 0.8)
  # a 0/1 numeric response needs the loss to be named
  fn <- boosted_trees(z$d, as.numeric(y == "yes"), loss_function = "Logloss", iterations = 150,
                      seed = 1, nthreads = 2)
  expect_equal(predict(fn, z$d), p)
  expect_error(boosted_trees(z$d, factor(sample(letters[1:3], 800L, TRUE))), "two values")
})

test_that("an evaluation set tracks the loss and stops early", {
  z <- bt_data(600L, 10L)
  te <- bt_data(600L, 11L)
  f <- boosted_trees(z$d, z$y, iterations = 400, learning_rate = 0.3, eval_set = list(te$d, te$y),
                     early_stopping_rounds = 20, seed = 1, nthreads = 2)
  expect_lt(f$iterations, 400L)
  expect_identical(f$iterations, f$best_iteration)
  expect_identical(which.min(f$eval_metric), f$best_iteration)
  expect_equal(sqrt(mean((predict(f, te$d) - te$y)^2)), min(f$eval_metric), tolerance = 1e-10)
  g <- boosted_trees(z$d, z$y, iterations = 60, learning_rate = 0.3, eval_set = list(te$d, te$y),
                     use_best_model = FALSE, seed = 1, nthreads = 2)
  expect_identical(g$iterations, 60L)
  expect_length(g$eval_metric, 60L)
  # the first trees of a longer fit are the shorter fit
  expect_equal(predict(g, te$d, ntree_end = 10L),
               predict(boosted_trees(z$d, z$y, iterations = 10, learning_rate = 0.3, seed = 1,
                                     nthreads = 2), te$d))
})

test_that("the formula interface, a matrix and the checks", {
  z <- bt_data(300L, 12L)
  dd <- cbind(z$d, y = z$y)
  f1 <- boosted_trees(y ~ ., dd, iterations = 30, seed = 1, nthreads = 1)
  f2 <- boosted_trees(z$d, z$y, iterations = 30, seed = 1, nthreads = 1)
  expect_identical(predict(f1, dd), predict(f2, z$d))
  m <- as.matrix(z$d[c("x1", "x2")])
  fm <- boosted_trees(m, z$y, iterations = 20, seed = 1, nthreads = 1)
  expect_identical(predict(fm, m), predict(boosted_trees(z$d[c("x1", "x2")], z$y, iterations = 20,
                                                         seed = 1, nthreads = 1), z$d))
  # a numeric column named in cat_features is categorical
  d3 <- data.frame(k = sample(1:5, 300L, TRUE), x = rnorm(300L))
  fc <- boosted_trees(d3, z$y, cat_features = "k", iterations = 10, seed = 1, nthreads = 1)
  expect_identical(fc$info$is_cat, c(TRUE, FALSE))
  expect_output(print(f2), "Boosted trees")
  expect_error(boosted_trees(z$d, z$y, depth = 0), "depth")
  expect_error(boosted_trees(z$d, z$y, iterations = 10, grow_policy = "Lossguide"), "unknown argument")
  expect_error(boosted_trees(z$d, z$y[-1]), "length")
  expect_error(predict(f2, z$d[c("x1", "x2")]), "lacks column")
  expect_error(boosted_trees(z$d, z$y, subsample = 2), "subsample")
})

test_that("the automatic learning rate follows rows and iterations", {
  expect_equal(.bt_learning_rate(1000, 1000, "RMSE"), 0.0409, tolerance = 5e-3)
  expect_equal(.bt_learning_rate(20000, 500, "RMSE"), 0.1155, tolerance = 5e-3)
  expect_equal(.bt_learning_rate(1000, 1000, "Logloss"), 0.0103, tolerance = 1e-2)
  expect_identical(.bt_learning_rate(1e5, 100, "RMSE"), 0.5)
  expect_equal(.bt_learning_rate(5000, 1000, "RMSE", eval = TRUE), 0.065559, tolerance = 1e-3)
  expect_equal(.bt_learning_rate(5000, 1000, "Logloss", eval = TRUE), 0.047158, tolerance = 1e-3)
  z <- bt_data(300L, 13L)
  expect_identical(boosted_trees(z$d, z$y, iterations = 5, l2_leaf_reg = 3, seed = 1, nthreads = 1)$learning_rate, 0.03)
  # combinations are off below 200 iterations unless asked for
  expect_identical(boosted_trees(z$d, z$y, iterations = 5, seed = 1, nthreads = 1)$params$max_ctr_complexity, 1L)
  expect_identical(boosted_trees(z$d, z$y, iterations = 200, seed = 1, nthreads = 1)$params$max_ctr_complexity, 4L)
})

test_that("prediction is a plain sum over the stored symmetric trees, deep ones included", {
  set.seed(2)
  n <- 2000L
  x <- data.frame(a = rnorm(n), b = runif(n), c = rnorm(n))
  y <- x$a + sin(4 * x$b) + rnorm(n, sd = 0.3)
  xt <- data.frame(a = rnorm(300L), b = runif(300L), c = rnorm(300L))
  xt$a[c(3, 70)] <- NA
  for (depth in c(3L, 10L)) {
    m <- boosted_trees(x, y, iterations = 20L, depth = depth, seed = 1, nthreads = 2)
    mod <- m$model
    X <- as.matrix(xt)
    f <- rep(mod$bias, nrow(X))
    si <- 0L
    li <- 0
    for (d in mod$tree_depth) {
      leaf <- numeric(nrow(X))
      for (k in seq_len(d)) {
        s <- mod$splits[si + k, ]   # type, column, kind, border (numeric: type 0)
        expect_identical(s[1], 0L)
        v <- X[, s[2] + 1L]
        leaf <- leaf + (!is.na(v) & v > mod$borders[[s[2] + 1L]][s[4] + 1L]) * 2^(k - 1L)
      }
      f <- f + mod$leaf_values[li + leaf + 1]
      si <- si + d
      li <- li + 2^d
    }
    for (th in c(1L, 3L)) expect_identical(predict(m, xt, nthreads = th), f)
  }
})

test_that("a categorical column predicts the same as a factor, as text, or with its levels reordered", {
  z <- bt_data(1200L, 6L)
  te <- bt_data(500L, 60L)$d
  te$h <- as.character(te$h)
  te$h[c(2, 9)] <- NA
  te$h[5] <- "unseen"
  for (depth in c(6L, 9L)) {
    f <- boosted_trees(z$d, z$y, iterations = 40, depth = depth, max_ctr_complexity = 2L, seed = 1, nthreads = 2)
    p <- predict(f, te, nthreads = 1)
    tf <- te
    tf$h <- factor(tf$h, levels = c("zz", rev(sort(unique(te$h)))))
    tf$u <- factor(tf$u)
    tf$g <- as.character(tf$g)
    expect_identical(predict(f, tf, nthreads = 4), p)
    expect_identical(predict(f, te, nthreads = 3), p)
    expect_identical(predict(f, te[7, ], nthreads = 2), p[7])
    expect_identical(predict(f, te, ntree_end = 5, nthreads = 2),
                     predict(boosted_trees(z$d, z$y, iterations = 5, depth = depth, max_ctr_complexity = 2L,
                                           learning_rate = f$learning_rate, seed = 1, nthreads = 1), te))
  }
})

test_that("ordered boosting is the same for every thread count and returns ordered fits", {
  set.seed(4)
  n <- 3000L
  d <- data.frame(a = rnorm(n), b = runif(n), g = factor(sample(letters[1:9], n, TRUE)))
  d$a[sample(n, 200L)] <- NA
  eta <- sin(2 * ifelse(is.na(d$a), 0, d$a)) + (as.integer(d$g) %% 3) * 0.6
  y <- eta + rnorm(n, sd = 0.5)
  yb <- factor(rbinom(n, 1, plogis(eta - 0.6)))
  args <- list(iterations = 60L, boosting_type = "Ordered", seed = 9L)
  f1 <- do.call(boosted_trees, c(list(d, y), args, list(nthreads = 1L)))
  f3 <- do.call(boosted_trees, c(list(d, y), args, list(nthreads = 3L)))
  expect_identical(predict(f1, d, type = "link"), predict(f3, d, type = "link"))
  expect_identical(f1$ordered_fitted, f3$ordered_fitted)
  expect_length(f1$ordered_fitted, n)
  expect_true(cor(f1$ordered_fitted, eta) > 0.5)
  fp <- boosted_trees(d, y, iterations = 60L, seed = 9L, nthreads = 1L)
  expect_null(fp$ordered_fitted)
  expect_false(identical(predict(fp, d), predict(f1, d)))
  fb <- do.call(boosted_trees, c(list(d, yb), args, list(nthreads = 2L)))
  expect_true(all(fb$ordered_fitted > 0 & fb$ordered_fitted < 1))
  expect_identical(predict(fb, d, type = "link"),
                   predict(do.call(boosted_trees, c(list(d, yb), args, list(nthreads = 1L))), d, type = "link"))
  # without categorical predictors the permutations still order the rows
  fn1 <- boosted_trees(d[c("a", "b")], y, iterations = 30L, boosting_type = "Ordered", seed = 2L, nthreads = 1L)
  fn3 <- boosted_trees(d[c("a", "b")], y, iterations = 30L, boosting_type = "Ordered", seed = 2L, nthreads = 3L)
  expect_identical(predict(fn1, d, type = "link"), predict(fn3, d, type = "link"))
})
