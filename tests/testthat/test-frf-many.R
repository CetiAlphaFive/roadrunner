# frf_many(): one forest per label vector, identical to frf() fit by fit.

many_data <- function(n = 120) {
  set.seed(21)
  xm <- matrix(rnorm(n * 5), n, dimnames = list(NULL, paste0("v", 1:5)))
  xd <- data.frame(xm, f = factor(sample(letters[1:4], n, TRUE)),
                   ch = sample(c("u", "w"), n, TRUE), stringsAsFactors = FALSE)
  xd$v2[sample(n, 10)] <- NA
  xd$f[sample(n, 6)] <- NA
  y2 <- factor(ifelse(xm[, 1] + rnorm(n) > 0, "t", "c"))
  y3 <- factor(sample(c("a", "b", "z"), n, TRUE))
  perm <- function(y) data.frame(r1 = y, r2 = sample(y), r3 = sample(y), r4 = sample(y))
  list(xm = xm, xd = xd, Y2 = perm(y2), Y3 = perm(y3), seeds = c(7, 2147483647, 1, 314159))
}

test_that("each slice is the out-of-bag output of frf(), for every thread count", {
  d <- many_data()
  nt <- 10L  # few trees, so that some rows are never out of bag
  saw_na <- FALSE
  for (xn in c("xm", "xd")) for (yn in c("Y2", "Y3")) for (rule in c("gini", "extratrees"))
    for (rep in c(TRUE, FALSE)) for (prob in c(TRUE, FALSE)) {
      x <- d[[xn]]
      Y <- d[[yn]]
      ref <- lapply(seq_along(Y), function(b)
        frf(x = x, y = Y[[b]], seed = d$seeds[b], num.trees = nt, splitrule = rule,
            replace = rep, probability = prob, write.forest = FALSE,
            num.threads = 1L)$probabilities)
      for (th in c(1L, 2L, 6L)) {
        got <- frf_many(x, Y, seeds = d$seeds, num.trees = nt, splitrule = rule,
                        replace = rep, probability = prob, num.threads = th)
        expect_identical(dim(got), c(nrow(x), nlevels(Y[[1L]]), length(Y)))
        expect_identical(dimnames(got), list(NULL, levels(Y[[1L]]), names(Y)))
        for (b in seq_along(Y))
          expect_identical(unname(got[, , b]), unname(ref[[b]]))
        saw_na <- saw_na || anyNA(got)
      }
    }
  expect_true(saw_na)
})

test_that("the other arguments are passed on as frf() takes them", {
  d <- many_data()
  x <- d$xd
  Y <- d$Y3
  for (a in list(list(mtry = 3), list(min.node.size = c(2, 3, 4)), list(min.bucket = 3),
                 list(max.depth = 3), list(replace = FALSE, sample.fraction = 0.3),
                 list(max.bins = 4), list(splitrule = "extratrees", num.random.splits = 3),
                 list(respect.unordered.factors = "ignore"), list(na.action = "na.omit"))) {
    ref <- lapply(seq_along(Y), function(b)
      do.call(frf, c(list(x = x, y = Y[[b]], seed = d$seeds[b], num.trees = 10L,
                          probability = TRUE, num.threads = 1L), a))$probabilities)
    got <- do.call(frf_many, c(list(x = x, y = Y, seeds = d$seeds, num.trees = 10L,
                                    num.threads = 3L), a))
    for (b in seq_along(Y)) expect_identical(unname(got[, , b]), unname(ref[[b]]))
  }
  om <- frf_many(x, Y, seeds = d$seeds, num.trees = 5L, na.action = "na.omit")
  expect_identical(nrow(om), sum(stats::complete.cases(x)))
  expect_s3_class(attr(om, "na.action"), "omit")
  expect_error(frf_many(x, Y, num.trees = 5L, na.action = "na.fail"), "missing values")
})

test_that("seeds follow R's random numbers as frf() does, and a matrix of labels works", {
  d <- many_data()
  Y <- d$Y2
  B <- length(Y)
  set.seed(5)
  g0 <- frf_many(d$xm, Y, num.trees = 10L, num.threads = 2L)
  after <- .Random.seed
  set.seed(5)
  s <- vapply(seq_len(B), function(b) as.double(sample.int(.Machine$integer.max, 1L)), 0)
  expect_identical(after, .Random.seed)
  expect_identical(g0, frf_many(d$xm, Y, seeds = s, num.trees = 10L, num.threads = 2L))
  # a single frf() fit draws one number, and an explicit seed gives the same forest
  set.seed(9)
  f0 <- frf(x = d$xm, y = Y[[1L]], num.trees = 10L, probability = TRUE, num.threads = 1L)
  after <- .Random.seed
  set.seed(9)
  s1 <- sample.int(.Machine$integer.max, 1L)
  expect_identical(after, .Random.seed)
  f1 <- frf(x = d$xm, y = Y[[1L]], num.trees = 10L, probability = TRUE, num.threads = 1L,
            seed = s1)
  expect_identical(f0$forest, f1$forest)
  expect_identical(f0$probabilities, f1$probabilities)

  m <- vapply(Y, as.character, character(nrow(Y)))
  expect_identical(frf_many(d$xm, m, seeds = s, num.trees = 10L, num.threads = 2L), g0)
  expect_identical(unname(frf_many(d$xm, Y[[2L]], seeds = s[2L], num.trees = 10L)[, , 1L]),
                   unname(g0[, , 2L]))
  old <- options(roadrunner.nthreads = 2L)
  on.exit(options(old), add = TRUE)
  expect_identical(frf_many(d$xm, Y, seeds = s, num.trees = 10L), g0)
})

test_that("what would differ between the fits is refused", {
  d <- many_data()
  y <- d$Y2[[1L]]
  expect_error(frf_many(d$xd, d$Y2, respect.unordered.factors = "order"), "order")
  expect_error(frf_many(d$xm, list(y, d$Y3[[1L]])), "same levels")
  expect_error(frf_many(d$xm, list(y, replace(y, 3L, NA))), "missing values in y")
  expect_error(frf_many(d$xm, d$Y2, seeds = 1:3), "seeds")
  expect_error(frf_many(d$xm, d$Y2, splitrule = "hellinger"), "splitrule")
  expect_error(frf_many(d$xm, d$Y2, sample.fraction = c(0.5, 0.5)), "sample.fraction")
  expect_error(frf_many(d$xm, d$Y2, min.bucket = c(1, 1)), "min.bucket")
  expect_error(frf_many(d$xm[1:10, ], d$Y2), "different numbers")
  expect_error(frf_many(d$xm, 1:3), "must be a factor")
})
