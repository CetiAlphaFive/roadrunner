test_that("cart is byte-identical at 1 and 4 threads (parallel search, partition, predict)", {
  set.seed(11)
  n <- 4000
  x <- as.data.frame(matrix(rnorm(n * 12), n, 12))
  x$g <- factor(sample(letters[1:5], n, TRUE))
  x$o <- factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"), ordered = TRUE)
  s <- x$V1 + x$V2 - x$V3 + (x$g %in% c("a", "c")) + rnorm(n)
  y <- factor(cut(s, 3, labels = c("u", "v", "w")))
  f1 <- cart(x, y, cp = 0.001, nthreads = 1L)
  f4 <- cart(x, y, cp = 0.001, nthreads = 4L)
  expect_identical(f1$frame, f4$frame)
  expect_identical(f1$where, f4$where)
  expect_gt(nrow(f1$frame), 15L)
  nd <- x[rep(seq_len(n), 6), ]
  expect_identical(predict(f1, nd), predict(f4, nd))
  expect_identical(predict(f1, nd, type = "class"), predict(f4, nd, type = "class"))
})

test_that("cart uses no random numbers: refits agree and the RNG state is untouched", {
  set.seed(5)
  st <- .Random.seed
  a <- cart(Species ~ ., data = iris, cp = 0)
  b <- cart(Species ~ ., data = iris, cp = 0)
  expect_identical(.Random.seed, st)
  expect_identical(a$frame, b$frame)
})
