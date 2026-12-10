# frf introspection: forest weights, trees, split counts, treeInfo, deforest, merge_forests.

frf_introspect_data <- function() {
  set.seed(21)
  x <- data.frame(a = rnorm(90), b = runif(90), f = factor(sample(letters[1:3], 90, TRUE)))
  x$a[c(4, 17)] <- NA
  y <- ifelse(is.na(x$a), 0, x$a) + (x$f == "b") + rnorm(90, sd = 0.3)
  list(x = x, y = y)
}

test_that("the introspection tools check their arguments", {
  d <- frf_introspect_data()
  fit <- frf(x = d$x, y = d$y, num.trees = 6, keep.data = TRUE, seed = 1, num.threads = 1)
  expect_error(get_tree(fit, 7), "index, 7 is not valid")
  expect_error(get_tree(fit, 1.5), "not valid")
  expect_error(get_tree(list(num.trees = 3), 1), "must be an frf fit")
  expect_error(treeInfo(fit, 0), "'tree' must be a tree number")
  expect_error(treeInfo(fit, 9), "only 6 trees")
  expect_error(get_leaf_node(list(), d$x), "get_tree")
  expect_error(split_frequencies(fit, 0), "max.depth")
  expect_error(variable_importance(fit, decay.exponent = NA), "decay.exponent")
  expect_error(deforest(fit, 7), "which.trees")
  expect_error(deforest(fit, 1:6), "at least one tree")
  expect_error(merge_forests(c(fit, fit)), "non-empty list of frf fits")
  expect_error(merge_forests(list(fit), compute.oob.predictions = NA),
               "compute.oob.predictions")
  other <- frf(x = d$x[1:60, ], y = d$y[1:60], num.trees = 6, keep.data = TRUE, seed = 1,
               num.threads = 1)
  expect_error(merge_forests(list(fit, other)), "same data")
  nodata <- frf(x = d$x, y = d$y, num.trees = 6, seed = 1, num.threads = 1)
  expect_error(merge_forests(list(nodata, nodata)), "keep.data = TRUE")
  noforest <- frf(x = d$x, y = d$y, num.trees = 6, seed = 1, num.threads = 1,
                  write.forest = FALSE)
  expect_error(treeInfo(noforest), "write.forest = FALSE")
  if (requireNamespace("Matrix", quietly = TRUE)) {
    expect_error(get_forest_weights(nodata), "keep.data = TRUE")
    corrected <- frf(x = d$x, y = d$y, num.trees = 6, keep.data = TRUE, seed = 1,
                     num.threads = 1, importance = "impurity_corrected")
    expect_error(get_forest_weights(corrected), "impurity_corrected")
  }
})

test_that("forest weights reproduce the predictions and do not depend on threads", {
  skip_if_not_installed("Matrix")
  d <- frf_introspect_data()
  x <- d$x[, c("a", "b")]
  x$a[is.na(x$a)] <- 0
  fit <- frf(x = x, y = d$y, num.trees = 30, keep.data = TRUE, seed = 3, num.threads = 1)
  w1 <- get_forest_weights(fit, x[1:10, ], num.threads = 1)
  w4 <- get_forest_weights(fit, x[1:10, ], num.threads = 4)
  expect_identical(w1, w4)
  expect_equal(Matrix::rowSums(w1), rep(1, 10))
  expect_equal(as.vector(w1 %*% d$y), predict(fit, x[1:10, ])$predictions)
  oob <- get_forest_weights(fit, num.threads = 2)
  has <- Matrix::rowSums(oob) > 0
  expect_equal(as.vector(oob %*% d$y)[has], fit$predictions[has])
})

test_that("get_tree() and get_leaf_node() agree with the forest", {
  d <- frf_introspect_data()
  fit <- frf(x = d$x, y = d$y, num.trees = 5, keep.data = TRUE, seed = 4, num.threads = 1)
  tr <- get_tree(fit, 2)
  expect_s3_class(tr, "frf_tree")
  expect_identical(tr$columns, c("a", "b", "f"))
  leaf <- get_leaf_node(tr, d$x)
  ## the same leaves as predict(type = "terminalNodes"), in breadth-first numbering
  tn <- getTerminalNodeIDs(fit, d$x)[, 2]
  expect_identical(tr$node.id[leaf], tn)
  ## a leaf's value is the mean of its estimation rows (by hand), as is its leaf_stats
  rows <- get_leaf_node(tr, d$x, node.id = FALSE)
  k <- as.integer(names(rows)[1])
  nd <- tr$nodes[[k]]
  expect_true(nd$is_leaf)
  expect_equal(nd$value, mean(d$y[nd$samples]))
  expect_equal(unname(nd$leaf_stats), round(mean(d$y[nd$samples]), 2))
  expect_identical(get_tree(fit, 2), tr)
  out <- capture.output(print(tr))
  expect_match(out[1], "frf tree object")
})

test_that("split_frequencies(), variable_importance() and treeInfo() count by hand", {
  d <- frf_introspect_data()
  fit <- frf(x = d$x, y = d$y, num.trees = 8, seed = 5, num.threads = 1)
  sf <- split_frequencies(fit, 2)
  roots <- vapply(1:8, function(t) treeInfo(fit, t)$splitvarName[1], "")
  expect_equal(sf[1, ], c(a = sum(roots == "a"), b = sum(roots == "b"), f = sum(roots == "f")))
  vi <- variable_importance(fit, decay.exponent = 2, max.depth = 2)
  sh <- sf / rowSums(sf)
  expect_equal(as.vector(vi), as.vector((sh[1, ] + sh[2, ] / 4) / 1.25))
  expect_identical(rownames(vi), c("a", "b", "f"))
  ti <- treeInfo(fit, 1)
  expect_named(ti, c("nodeID", "leftChild", "rightChild", "splitvarID", "splitvarName",
                     "splitval", "terminal", "prediction", "naLeft"))
  expect_identical(ti$nodeID, seq_len(nrow(ti)) - 1L)
  expect_true(all(is.na(ti$prediction[!ti$terminal])))
})

test_that("variable_importance() on an honest, tuned, clustered regression forest", {
  set.seed(22)
  X <- matrix(rnorm(400), 100, 4, dimnames = list(NULL, paste0("v", 1:4)))
  Y <- X[, 1] + rnorm(100)
  cl <- rep_len(1:10, 100)
  fit <- suppressMessages(
    frf(x = X, y = Y, honesty = TRUE, tune.parameters = "all", seed = 1, clusters = cl,
        keep.data = TRUE, num.trees = 20, tune.num.trees = 10, tune.num.reps = 12,
        tune.num.draws = 20, num.threads = 2)
  )
  vi <- variable_importance(fit)
  expect_identical(dim(vi), c(4L, 1L))
  expect_identical(rownames(vi), colnames(fit$X.orig))
  fit1 <- suppressMessages(
    frf(x = X, y = Y, honesty = TRUE, tune.parameters = "all", seed = 1, clusters = cl,
        keep.data = TRUE, num.trees = 20, tune.num.trees = 10, tune.num.reps = 12,
        tune.num.draws = 20, num.threads = 1)
  )
  expect_identical(variable_importance(fit1), vi)
})

test_that("deforest() and merge_forests() keep and combine trees", {
  d <- frf_introspect_data()
  f1 <- frf(x = d$x, y = d$y, num.trees = 10, keep.data = TRUE, seed = 6, num.threads = 1)
  f2 <- frf(x = d$x, y = d$y, num.trees = 7, keep.data = TRUE, seed = 7, num.threads = 1)
  expect_warning(df <- deforest(f1, 6:10), "deforestation")
  expect_s3_class(df, "deforest.frf")
  expect_true(all(is.na(df$predictions)))
  expect_identical(predict(df, d$x)$predictions, predict(f1, d$x, num.trees = 5)$predictions)
  expect_output(print(df), "deforested")
  m <- merge_forests(list(f1, f2))
  expect_identical(m$num.trees, 17L)
  p <- (10 * predict(f1, d$x)$predictions + 7 * predict(f2, d$x)$predictions) / 17
  expect_equal(predict(m, d$x)$predictions, p)
  expect_identical(predict(deforest(m, 11:17, warn = FALSE), d$x)$predictions,
                   predict(f1, d$x)$predictions)
  m0 <- merge_forests(list(f1, f2), compute.oob.predictions = FALSE)
  expect_null(m0$predictions)
  expect_identical(m0$forest, m$forest)
})

test_that("a grf forest is handed to grf's function of the same name", {
  skip_if_not_installed("grf")
  set.seed(23)
  X <- matrix(rnorm(200), 50, 4)
  g <- grf::regression_forest(X, X[, 1] + rnorm(50), num.trees = 10, seed = 1, num.threads = 1)
  expect_identical(variable_importance(g), grf::variable_importance(g))
  expect_identical(get_tree(g, 2), grf::get_tree(g, 2))
})
