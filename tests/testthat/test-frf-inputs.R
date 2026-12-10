# frf(): missing values, factor predictors and the probability-forest call shape.

na_data <- function(n = 120) {
  set.seed(21)
  x <- data.frame(num = rnorm(n),
                  f = factor(sample(c("a", "b", "c"), n, TRUE)),
                  o = factor(sample(c("lo", "mid", "hi"), n, TRUE),
                             levels = c("lo", "mid", "hi"), ordered = TRUE),
                  ch = sample(c("u", "v"), n, TRUE),
                  stringsAsFactors = FALSE)
  y <- factor(ifelse(x$num + (x$f == "b") + rnorm(n) > 0.3, "yes", "no"))
  x$num[c(3, 10, 50)] <- NA
  x$f[c(5, 60)] <- NA
  x$o[7] <- NA
  list(x = x, y = y)
}

test_that("missing values and factors are handled natively", {
  d <- na_data()
  fit <- frf(x = d$x, y = d$y, num.trees = 30, seed = 4, num.threads = 1)
  expect_identical(unname(fit$col_types), c("numeric", "factor", "ordinal", "factor"))
  expect_identical(fit$xlevels$f, c("a", "b", "c"))
  p <- predict(fit, d$x)$predictions
  expect_false(anyNA(p))
  expect_identical(levels(p), levels(d$y))
  # an unseen level is treated as missing
  nd <- d$x[1:4, ]
  nd$f <- as.character(nd$f)
  nd2 <- nd
  nd$f[2] <- "zzz"
  nd2$f[2] <- NA
  expect_identical(predict(fit, nd)$predictions, predict(fit, nd2)$predictions)
  # na.omit drops incomplete rows, na.fail stops
  fo <- frf(x = d$x, y = d$y, na.action = "na.omit", num.trees = 10, seed = 4,
            num.threads = 1)
  expect_identical(fo$num.samples, sum(stats::complete.cases(d$x)))
  expect_s3_class(fo$na.action, "omit")
  expect_error(frf(x = d$x, y = d$y, na.action = "na.fail", num.threads = 1), "na.fail")
})

test_that("the probability-forest call shape works as documented", {
  d <- na_data()
  fit <- frf(x = d$x, y = d$y, num.threads = 2, oob.error = TRUE, write.forest = TRUE,
             num.trees = 100, probability = TRUE, splitrule = "extratrees", seed = 9)
  pr <- fit$probabilities
  expect_identical(dim(pr), c(nrow(d$x), 2L))
  expect_identical(colnames(pr), levels(d$y))
  ok <- !is.na(pr[, 1])
  expect_equal(unname(rowSums(pr[ok, ])), rep(1, sum(ok)))
  pp <- predict(fit, d$x, type = "prob", num.threads = 2)$predictions
  expect_identical(colnames(pp), levels(d$y))
  expect_equal(unname(rowSums(pp)), rep(1, nrow(d$x)))
  expect_identical(predictions(fit), fit$predictions)
  no <- frf(x = d$x, y = d$y, num.threads = 2, oob.error = FALSE, write.forest = FALSE,
            num.trees = 20, probability = TRUE, splitrule = "extratrees", seed = 9)
  expect_null(no$probabilities)
  expect_null(no$forest)
  expect_true(utils::packageVersion("roadrunner") >= "0.0.0.9071")
})
