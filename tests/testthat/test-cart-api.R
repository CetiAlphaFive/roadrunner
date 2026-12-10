test_that("cart returns a well-formed fit", {
  fit <- cart(Species ~ ., data = iris)
  expect_s3_class(fit, "cart")
  fr <- fit$frame
  expect_s3_class(fr, "data.frame")
  expect_identical(fr$node[1:3], c(1L, 2L, 3L))
  expect_identical(fr$var[1], "Petal.Length")
  expect_identical(fr$n[1], 150L)
  expect_identical(colnames(fr$counts), levels(iris$Species))
  expect_equal(rowSums(fr$prob), rep(1, nrow(fr)))
  expect_identical(fr$left[1], "< 2.45")
  expect_identical(fr$right[1], ">= 2.45")
  expect_identical(fit$control, list(cp = 0.01, minsplit = 20L, minbucket = 7L, maxdepth = 30L))
  expect_length(fit$where, 150L)
})

test_that("formula and x / y interfaces give the same tree", {
  f1 <- cart(Species ~ ., data = iris, cp = 0.001, minbucket = 2)
  f2 <- cart(iris[1:4], iris$Species, cp = 0.001, minbucket = 2)
  f3 <- cart(as.matrix(iris[1:4]), iris$Species, cp = 0.001, minbucket = 2)
  expect_identical(f1$frame, f2$frame)
  expect_identical(f2$frame, f3$frame)
  expect_identical(predict(f1, iris), predict(f2, iris))
  expect_identical(predict(f2, iris), predict(f3, as.matrix(iris[1:4])))
  expect_identical(predict(f1, type = "class"), predict(f1, iris, type = "class"))
})

test_that("only minbucket given sets minsplit to 3 * minbucket", {
  expect_identical(cart(iris[1:4], iris$Species, minbucket = 7)$control$minsplit, 21L)
  expect_identical(cart(iris[1:4], iris$Species, minsplit = 9)$control$minbucket, 3L)
})

test_that("argument and input errors are clear", {
  x <- iris[1:4]
  y <- iris$Species
  expect_error(cart(x, y[-1]), "length\\(y\\)")
  yna <- y
  yna[3] <- NA
  expect_error(cart(x, yna), "missing class labels")
  expect_error(cart(list(a = 1:3), factor(1:3)), "data frame or a numeric matrix")
  expect_error(cart(x, y, cp = NA), "cp")
  expect_error(cart(x, y, minsplit = 0), "minsplit")
  expect_error(cart(x, y, minsplit = 10, minbucket = 2.5), "minbucket")
  expect_error(cart(x, y, maxdepth = 31), "maxdepth")
  expect_error(cart(x, y, nthreads = -1), "nthreads")
  expect_error(cart(x, y, xval = 0), "unused argument")
  expect_error(cart(data.frame(d = Sys.Date() + 1:3), factor(1:3)), "unsupported type")
  expect_error(cart(data.frame(a = c(1, Inf, 3)), factor(1:3)), "NaN or \\+/-Inf")
  expect_error(cart(matrix(c(1, NaN, 3)), factor(1:3)), "NaN or \\+/-Inf")
  expect_error(cart(~ Sepal.Length, data = iris), "class labels")
  big <- data.frame(f = factor(rep(sprintf("l%02d", 1:31), 3)))
  expect_error(cart(big, factor(rep(1:3, 31))), "more than 30 levels")
  expect_silent(cart(big, factor(rep(1:2, length.out = 93))))
})

test_that("two and more classes, empty classes, a single class", {
  two <- droplevels(iris[iris$Species != "setosa", ])
  f2 <- cart(Species ~ ., data = two)
  expect_identical(ncol(predict(f2, two)), 2L)
  # an empty level of y stays a class with probability zero
  f3 <- cart(Species ~ ., data = iris[iris$Species != "setosa", ])
  p3 <- predict(f3, two)
  expect_identical(colnames(p3), levels(iris$Species))
  expect_true(all(p3[, "setosa"] == 0))
  expect_identical(unname(p3[, -1]), unname(predict(f2, two)))
  one <- cart(iris[1:50, 1:4], iris$Species[1:50, drop = TRUE])
  expect_identical(nrow(one$frame), 1L)
  expect_true(all(predict(one, iris[1:5, ]) == 1))
})

test_that("stopping rules: maxdepth, minsplit, minbucket, cp", {
  x <- iris[1:4]
  y <- iris$Species
  expect_identical(nrow(cart(x, y, maxdepth = 0)$frame), 1L)
  expect_identical(max(cart(x, y, cp = 0, maxdepth = 1)$frame$node), 3L)
  expect_identical(nrow(cart(x, y, cp = 1)$frame), 1L)
  g <- cart(x, y, cp = 0, minbucket = 20)
  expect_true(all(g$frame$n >= 20L))
  ints <- g$frame$var != "<leaf>"
  expect_true(all(g$frame$n[ints] >= 60L))
})

test_that("factor and ordered predictors split natively", {
  set.seed(1)
  n <- 200
  d <- data.frame(g = factor(sample(c("a", "b", "c", "d"), n, TRUE)),
                  o = factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"),
                             ordered = TRUE),
                  z = rnorm(n))
  d$y <- factor(ifelse(d$g %in% c("a", "d"), "p", ifelse(d$o == "hi", "q", "r")))
  fit <- cart(y ~ ., data = d)
  fr <- fit$frame
  expect_identical(fr$var[1], "g")
  expect_setequal(strsplit(paste(fr$left[1], fr$right[1], sep = ","), ",")[[1]], c("a", "b", "c", "d"))
  expect_true("o" %in% fr$var)
  expect_true(all(is.na(fr$cut[fr$var %in% c("g", "o")])))
  # character columns are unordered factors
  dc <- transform(d, g = as.character(g))
  expect_identical(cart(y ~ ., data = dc)$frame, fr)
  expect_identical(predict(fit, dc), predict(fit, d))
})

test_that("unseen factor levels at predict", {
  d <- data.frame(x = c(1, 1, 1, 1, 1, 1, 9, 9, 9, 9, 9, 9),
                  g = factor(c("u", "u", "v", "v", "v", "u", "w", "w", "w", "w", "w", "w")),
                  y = factor(c("a", "a", "b", "b", "b", "a", "c", "c", "c", "c", "c", "c")))
  fit <- cart(y ~ x + g, data = d, cp = 0, minsplit = 2, minbucket = 1)
  # level w never occurs in the node split on g: the observation stops there
  node2 <- which(fit$frame$var == "g")
  p <- predict(fit, data.frame(x = 1, g = factor("w", levels = c("u", "v", "w"))))
  expect_identical(unname(p[1, ]), unname(fit$frame$prob[node2, ]))
  expect_error(predict(fit, data.frame(x = 1, g = "zz")), "out-of-vocabulary")
})

test_that("missing values: impute and omit", {
  x <- iris[1:4]
  x$Sepal.Width[c(3, 70)] <- NA
  x$f <- factor(rep(c("s", "t", "u"), 50))
  x$f[c(5, 9)] <- NA
  expect_warning(expect_warning(fi <- cart(x, iris$Species), "median-imputed"), "most frequent")
  expect_identical(names(fi$na.medians), names(iris)[1:4])
  expect_identical(fi$na.modes[["f"]], "s")
  expect_warning(expect_warning(fo <- cart(x, iris$Species, na.action = "omit"), "dropped"), "dropped")
  expect_identical(fo$frame$n[1], 146L)
  nd <- x[1:6, ]
  expect_warning(p <- predict(fi, nd), "imputed")
  expect_false(anyNA(p))
  expect_warning(p <- predict(fo, nd), "NA predictions")
  expect_true(all(is.na(p[c(3, 5), ])))
  expect_false(anyNA(p[-c(3, 5), ]))
  xm <- as.matrix(iris[1:4])
  xm[2, 1] <- NA
  expect_warning(fm <- cart(xm, iris$Species), "median-imputed")
  expect_warning(pm <- predict(fm, xm[1:3, ]), "median-imputed")
  expect_false(anyNA(pm))
})

test_that("saveRDS round trip, then predict", {
  fit <- cart(Species ~ ., data = iris, cp = 0.001)
  f <- tempfile(fileext = ".rds")
  saveRDS(fit, f)
  back <- readRDS(f)
  unlink(f)
  expect_identical(predict(back, iris), predict(fit, iris))
  expect_identical(predict(back, iris, type = "class"), predict(fit, iris, type = "class"))
})

test_that("print and summary", {
  fit <- cart(Species ~ ., data = iris)
  out <- capture.output(print(fit))
  expect_true(any(grepl("2) Petal.Length < 2.45 50 0 setosa", out, fixed = TRUE)))
  expect_true(any(grepl("\\*$", out)))
  s <- summary(fit)
  expect_s3_class(s, "summary.cart")
  expect_identical(s$nleaves, 3L)
  expect_equal(s$error, 6 / 150)
  expect_output(print(s), "misclassification")
})

test_that("integer and logical predictors give the same tree and predictions as doubles", {
  set.seed(11)
  n <- 300
  d <- data.frame(i1 = sample(1:20, n, TRUE), l1 = sample(c(TRUE, FALSE), n, TRUE),
                  d1 = rnorm(n), f1 = factor(sample(c("a", "b", "c"), n, TRUE)))
  y <- factor(ifelse(d$i1 + 3 * d$l1 + 4 * (d$f1 == "b") + rnorm(n, sd = 3) > 13, "hi", "lo"))
  dd <- transform(d, i1 = as.double(i1), l1 = as.double(l1))
  fi <- cart(d, y, cp = 0.001, minbucket = 3)
  fd <- cart(dd, y, cp = 0.001, minbucket = 3)
  expect_identical(fi$frame, fd$frame)
  expect_identical(predict(fi, d), predict(fd, dd))
  expect_identical(predict(fi, d), predict(fi, dd))
  expect_identical(cart(y ~ ., data = cbind(d, y = y), cp = 0.001, minbucket = 3)$frame, fi$frame)
})
