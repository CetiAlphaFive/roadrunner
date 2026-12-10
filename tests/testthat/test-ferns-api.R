# Interface, inputs and methods of ferns().

test_that("ferns returns a well-formed fit", {
  fit <- ferns(iris[1:4], iris$Species, ferns = 30, depth = 3, seed = 1, nthreads = 1)
  expect_s3_class(fit, "ferns")
  expect_identical(fit$classes, levels(iris$Species))
  expect_identical(dim(fit$leaf_scores), c(3L, 8L, 30L))
  expect_identical(dim(fit$splits$var), c(3L, 30L))
  expect_identical(dim(fit$oob_scores), c(150L, 3L))
  expect_identical(colnames(fit$oob_scores), levels(iris$Species))
  expect_s3_class(predict(fit), "factor")
  expect_identical(predict(fit), fit$oob_class)
  expect_identical(predict(fit, type = "scores"), fit$oob_scores)
  expect_true(fit$oob_error >= 0 && fit$oob_error <= 1)
  expect_output(print(fit), "30 ferns of depth 3")
  s <- summary(fit)
  expect_s3_class(s, "summary.ferns")
  expect_identical(dim(s$confusion), c(3L, 3L))
  expect_output(print(s), "OOB confusion matrix")
})

test_that("formula and x/y interfaces agree", {
  a <- ferns(Species ~ ., data = iris, ferns = 25, seed = 3, nthreads = 1)
  b <- ferns(iris[1:4], iris$Species, ferns = 25, seed = 3, nthreads = 1)
  expect_identical(a$oob_scores, b$oob_scores)
  expect_identical(a$leaf_scores, b$leaf_scores)
  expect_identical(predict(a, iris[c(1, 60, 120), ], type = "scores"),
                   predict(b, iris[c(1, 60, 120), ], type = "scores"))
  m <- ferns(as.matrix(iris[1:4]), iris$Species, ferns = 25, seed = 3, nthreads = 1)
  expect_identical(m$oob_scores, b$oob_scores)
  expect_identical(predict(m, as.matrix(iris[1:5, 1:4])), predict(b, iris[1:5, ]))
  expect_error(ferns(~ Sepal.Length, data = iris), "left-hand side")
})

test_that("two classes and factor, ordered, integer and character predictors work", {
  set.seed(2)
  n <- 120
  x <- data.frame(num = rnorm(n), fac = factor(sample(c("a", "b", "c", "d"), n, TRUE)),
                  ord = factor(sample(c("lo", "mid", "hi"), n, TRUE),
                               levels = c("lo", "mid", "hi"), ordered = TRUE),
                  int = sample(1:6, n, TRUE), lgl = runif(n) < 0.5,
                  chr = sample(c("u", "v"), n, TRUE), stringsAsFactors = FALSE)
  y <- factor(ifelse(x$fac %in% c("a", "b") & x$num > 0, "yes", "no"))
  fit <- ferns(x, y, ferns = 200, depth = 3, seed = 4, nthreads = 1)
  expect_identical(fit$ordered, "subset")
  expect_identical(fit$predictors$kind, c(0L, 2L, 2L, 1L, 1L, 2L))
  thr <- ferns(x, y, ferns = 20, depth = 3, ordered = "threshold", seed = 4, nthreads = 1)
  expect_identical(thr$ordered, "threshold")
  expect_identical(thr$predictors$kind, c(0L, 2L, 1L, 1L, 1L, 2L))
  expect_error(ferns(x, y, ordered = "levels"), "should be one of")
  expect_identical(fit$predictors$levels[[6]], c("u", "v"))
  expect_identical(fit$predictors$nlev, c(0L, 4L, 3L, 0L, 0L, 2L))
  expect_lt(fit$oob_error, 0.25)
  p <- predict(fit, x[1:10, ], type = "scores")
  expect_identical(dim(p), c(10L, 2L))
  expect_identical(colnames(p), c("no", "yes"))
  # factor levels are matched by label, and characters are accepted
  x2 <- x[1:10, ]
  x2$fac <- factor(as.character(x2$fac), levels = c("d", "c", "b", "a"))
  x2$ord <- as.character(x2$ord)
  x2$chr <- factor(x2$chr)
  expect_identical(predict(fit, x2, type = "scores"), p)
  # columns are matched by name
  expect_identical(predict(fit, x[1:10, rev(names(x))], type = "scores"), p)
})

test_that("an unseen factor level at predict is an error", {
  x <- data.frame(f = factor(rep(c("a", "b", "c"), 10)), z = 1:30)
  y <- factor(rep(c("A", "B"), 15))
  fit <- ferns(x, y, ferns = 10, seed = 1, nthreads = 1)
  nd <- data.frame(f = factor(c("a", "e")), z = 1:2)
  expect_error(predict(fit, nd), "not seen in training: e")
  expect_error(predict(fit, data.frame(z = 1:2)), "missing columns: f")
  expect_error(predict(fit, data.frame(f = 1:2, z = 1:2)), "must be a factor")
  expect_error(predict(fit, data.frame(f = factor("a"), z = "1")), "must be numeric")
})

test_that("missing classes are an error; missing predictors and Inf are accepted", {
  x <- data.frame(a = c(1, NA, 3, NaN), b = factor(c("u", NA, "u", "v")))
  y <- factor(c("A", "B", "A", "B"))
  expect_error(ferns(x["a"], factor(c("A", NA, "A", "B"))), "y has missing")
  fit <- ferns(x, y, ferns = 5, seed = 1, nthreads = 1)
  expect_s3_class(fit, "ferns")
  expect_false(anyNA(predict(fit, data.frame(a = NA_real_, b = NA), type = "scores")))
  m <- ferns(as.matrix(x["a"]), y, ferns = 5, seed = 1, nthreads = 1)
  expect_false(anyNA(predict(m, matrix(NA_real_, 2, 1, dimnames = list(NULL, "a")),
                             type = "scores")))
  x$a[1] <- Inf
  expect_s3_class(ferns(x, y, ferns = 5, seed = 1, nthreads = 1), "ferns")
})

test_that("argument and input errors are clear", {
  x <- iris[1:4]
  y <- iris$Species
  expect_error(ferns(list(a = 1:3), factor(1:3)), "data frame or a numeric matrix")
  expect_error(ferns(x, y[-1]), "must equal nrow")
  expect_error(ferns(x, factor(rep("a", 150))), "at least two classes")
  expect_error(ferns(x, y, ferns = 0), "`ferns` must be a whole number")
  expect_error(ferns(x, y, ferns = 2.5), "`ferns` must be a whole number")
  expect_error(ferns(x, y, depth = 0), "`depth` must be a whole number from 1 to 16")
  expect_error(ferns(x, y, depth = 17), "`depth`")
  expect_error(ferns(x, y, seed = "a"), "`seed`")
  expect_error(ferns(x, y, seed = 1.5), "`seed`")
  expect_error(ferns(x, y, nthreads = -1), "`nthreads`")
  expect_error(ferns(x[0], y), "no columns")
  big <- data.frame(f = factor(rep(seq_len(31), 2)))
  expect_error(ferns(big, factor(rep(c("A", "B"), 31))), "at most 30")
  big$f <- factor(big$f, ordered = TRUE)
  # an ordered factor with more than 30 levels is split by threshold in either mode
  expect_identical(ferns(big, factor(rep(c("A", "B"), 31)), ferns = 3, seed = 1)$predictors$kind, 1L)
  bad <- data.frame(a = 1:4)
  bad$z <- complex(4)
  expect_error(ferns(bad, factor(c("A", "B", "A", "B"))), "unsupported type")
})

test_that("unused levels of y are dropped", {
  y <- factor(iris$Species, levels = c("setosa", "none", "versicolor", "virginica"))
  fit <- ferns(iris[1:4], y, ferns = 10, seed = 1, nthreads = 1)
  expect_identical(fit$classes, levels(iris$Species))
  expect_identical(levels(predict(fit, iris[1:3, ])), levels(iris$Species))
})

test_that("a fit survives saveRDS and still predicts", {
  fit <- ferns(Species ~ ., data = iris, ferns = 20, seed = 8, nthreads = 1)
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(fit, f)
  back <- readRDS(f)
  expect_identical(predict(back, iris, type = "scores"), predict(fit, iris, type = "scores"))
  expect_identical(predict(back), predict(fit))
})
