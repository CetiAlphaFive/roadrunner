# frf importance_pvalues(): Janitza and Altmann p-values.

test_that("importance_pvalues() checks its arguments", {
  fit <- frf(Species ~ ., data = iris, num.trees = 10, seed = 1, num.threads = 1)
  expect_error(importance_pvalues(fit), "No variable importance found")
  expect_error(importance_pvalues(list()), "frf or holdoutRF fit")
  imp <- frf(Species ~ ., data = iris, num.trees = 10, importance = "impurity", seed = 1,
             num.threads = 1)
  expect_error(importance_pvalues(imp), "Impurity variable importance found")
  expect_error(importance_pvalues(imp, "altmann"), "Formula and data required")
  expect_error(importance_pvalues(imp, "altmann", formula = Species ~ ., data = iris, seed = 2),
               "'seed' is set by importance_pvalues")
  h <- structure(list(variable.importance = c(a = -1, b = 2), importance.mode = "permutation",
                      treetype = "Classification"), class = "holdoutRF")
  expect_error(importance_pvalues(h, "altmann"), "not available for holdoutRF")
})

test_that("Janitza p-values match the null sample by hand", {
  vi <- c(a = -0.2, b = 0, c = 0.1, d = 0.3, e = -0.1, f = 0.15)
  h <- structure(list(variable.importance = vi, importance.mode = "permutation",
                      treetype = "Classification"), class = "holdoutRF")
  expect_warning(p <- importance_pvalues(h), "Only few negative importance values")
  null <- c(-0.2, -0.1, 0.2, 0.1, 0)
  expect_identical(dimnames(p), list(names(vi), c("importance", "pvalue")))
  expect_equal(p[, "importance"], vi)
  expect_equal(p[, "pvalue"], vapply(vi, function(v) mean(null >= v), 0))
  h$variable.importance <- c(a = 1, b = 2)
  expect_error(importance_pvalues(h), "No negative importance values")
})

test_that("Altmann p-values are reproducible and do not depend on threads", {
  fit <- frf(Species ~ ., data = iris, num.trees = 10, importance = "permutation", seed = 3,
             num.threads = 1)
  p1 <- importance_pvalues(fit, "altmann", num.permutations = 3, formula = Species ~ .,
                           data = iris, num.threads = 1)
  p4 <- importance_pvalues(fit, "altmann", num.permutations = 3, formula = "Species ~ .",
                           data = iris, num.threads = 4)
  expect_identical(p1, p4)
  expect_identical(p1[, "importance"], fit$variable.importance)
  expect_true(all(p1[, "pvalue"] %in% (1:4 / 4)))
})
