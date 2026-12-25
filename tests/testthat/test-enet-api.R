# enet(): interface, input checks, predict / coef / print methods.

enet_data <- function(n = 120, p = 6, seed = 1) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  y <- rbinom(n, 1, plogis(x[, 1] - x[, 2]))
  list(x = x, y = y, foldid = rep_len(1:5, n))
}

test_that("enet returns a well-formed fit", {
  d <- enet_data()
  fit <- enet(d$x, d$y, foldid = d$foldid, nthreads = 1)
  expect_s3_class(fit, "enet")
  L <- length(fit$lambda)
  expect_true(L > 5 && L <= 100)
  expect_true(all(diff(fit$lambda) < 0))
  expect_equal(dim(fit$beta), c(6L, L))
  expect_length(fit$cvm, L)
  expect_length(fit$cvsd, L)
  expect_identical(fit$lambda.min, fit$lambda[fit$index[["min"]]])
  expect_identical(fit$lambda.1se, fit$lambda[fit$index[["1se"]]])
  expect_true(fit$lambda.1se >= fit$lambda.min)
  expect_true(all(fit$beta[, 1] == 0))
  expect_identical(fit$foldid, d$foldid)
})

test_that("enet rejects bad input with clear messages", {
  d <- enet_data()
  x <- d$x
  y <- d$y
  expect_error(enet(letters[1:10], 1:10), "numeric matrix")
  expect_error(enet(x, y[-1]), "length\\(y\\)")
  expect_error(enet(x, rep(1:3, 40), family = "binomial"), "binomial")
  expect_error(enet(x, factor(rep(c("a", "b", "c"), 40)), family = "binomial"),
               "3 classes.*binomial")
  expect_error(enet(x, replace(y, 3, NA)), "y contains NA")
  expect_error(enet(x, c(1, rep(0, 119))), "at least two observations")
  expect_error(enet(x, y, alpha = 1.5), "alpha")
  expect_error(enet(x, y, nfolds = 2), "nfolds")
  expect_error(enet(x, y, nfolds = 500), "exceeds")
  expect_error(enet(x, y, foldid = rep(1:2, 60)), "three distinct")
  expect_error(enet(x, y, foldid = 1:3), "one non-missing value per row")
  expect_error(enet(x, y, weights = rep(-1, 120)), "strictly positive")
  expect_error(enet(x, y, lambda = c(0.1, -1)), "lambda")
  expect_error(enet(x, y, nlambda = 0), "nlambda")
  expect_error(enet(x, y, seed = 1.5), "seed")
  expect_error(enet(x, y, nthreads = -1), "nthreads")
  expect_error(enet(x, y, thresh = 0), "thresh")
  expect_error(enet(replace(x, 5, Inf), y), "NaN or \\+/-Inf")
  expect_error(enet(matrix(1, 120, 2), y), "constant")
  # a training fold with a single class
  expect_error(enet(x, c(1, 1, rep(0, 118)), foldid = c(1, 1, rep(2:4, length.out = 118))),
               "single class")
})

test_that("factor, logical and 0/1 responses give the same fit", {
  d <- enet_data()
  f01 <- enet(d$x, d$y, foldid = d$foldid, nthreads = 1)
  ff <- enet(d$x, factor(d$y, labels = c("no", "yes")), foldid = d$foldid, nthreads = 1)
  fl <- enet(d$x, d$y == 1, foldid = d$foldid, nthreads = 1)
  expect_identical(f01$beta, ff$beta)
  expect_identical(f01$cvm, fl$cvm)
  cls <- predict(ff, d$x[1:5, ], type = "class")
  expect_s3_class(cls, "factor")
  expect_identical(levels(cls), c("no", "yes"))
  expect_true(all(predict(f01, d$x[1:5, ], type = "class") %in% 0:1))
})

test_that("formula and x/y interfaces agree, including factor and ordered predictors", {
  set.seed(2)
  n <- 120
  df <- data.frame(a = rnorm(n), b = rnorm(n),
                   g = factor(sample(c("u", "v", "w"), n, TRUE)),
                   o = factor(sample(c("lo", "mid", "hi"), n, TRUE),
                              levels = c("lo", "mid", "hi"), ordered = TRUE))
  y <- rbinom(n, 1, plogis(df$a + (df$g == "w") - 0.5 * as.integer(df$o)))
  fid <- rep_len(1:4, n)
  ff <- enet(y ~ ., data = cbind(y = y, df), foldid = fid, nthreads = 1)
  fd <- enet(df, y, foldid = fid, nthreads = 1)
  xm <- model.matrix(~ ., df)[, -1]
  fm <- enet(xm, y, foldid = fid, nthreads = 1)
  expect_identical(rownames(ff$beta), colnames(xm))
  expect_true(any(grepl("^o\\.[LQ]$", rownames(ff$beta))))
  expect_identical(unname(ff$beta), unname(fm$beta))
  expect_identical(unname(fd$beta), unname(fm$beta))
  expect_identical(ff$cvm, fm$cvm)
  nd <- df[1:7, ]
  expect_equal(unname(predict(ff, nd)), unname(predict(fm, xm[1:7, ])))
  expect_equal(unname(predict(fd, nd)), unname(predict(fm, xm[1:7, ])))
  # unseen factor level at predict
  bad <- nd
  bad$g <- factor(c("z", as.character(bad$g[-1])))
  expect_error(predict(fd, bad), "out-of-vocabulary")
  expect_error(predict(ff, bad), "new level")
  # the formula's intercept term sets the default
  f0 <- enet(y ~ 0 + a + b, data = cbind(y = y, df), foldid = fid, nthreads = 1)
  expect_false(f0$intercept)
  expect_true(all(f0$a0 == 0))
})

test_that("missing predictors are imputed or omitted, and predict follows", {
  d <- enet_data()
  x <- d$x
  x[c(3, 50), 2] <- NA
  expect_warning(fi <- enet(x, d$y, foldid = d$foldid, nthreads = 1), "median-imputed")
  expect_length(fi$na.medians, ncol(x))
  xr <- x
  xr[is.na(xr)] <- median(x[, 2], na.rm = TRUE)
  expect_identical(fi$beta, enet(xr, d$y, foldid = d$foldid, nthreads = 1)$beta)
  expect_warning(fo <- enet(x, d$y, foldid = d$foldid, na.action = "omit", nthreads = 1),
                 "dropped 2")
  expect_identical(fo$foldid, d$foldid[-c(3, 50)])
  expect_identical(fo$nobs, 118L)
  nd <- d$x[1:3, ]
  nd[2, 1] <- NA
  expect_warning(pi <- predict(fi, nd), "median-imputed")
  expect_false(anyNA(pi))
  expect_warning(po <- predict(fo, nd), "NA predictions")
  expect_true(is.na(po[2]) && !anyNA(po[-2]))
})

test_that("predict types, numeric s and coef are consistent", {
  d <- enet_data()
  fit <- enet(d$x, d$y, foldid = d$foldid, nthreads = 1)
  eta <- predict(fit, d$x, type = "link")
  expect_equal(predict(fit, d$x), plogis(eta))
  cf <- coef(fit)
  expect_named(cf, c("(Intercept)", colnames(d$x)))
  expect_equal(eta, drop(cbind(1, d$x) %*% cf))
  expect_equal(coef(fit, s = fit$lambda.1se), coef(fit, s = "lambda.1se"))
  s <- c(fit$lambda[4], fit$lambda[9])
  m <- predict(fit, d$x[1:4, ], s = s, type = "link")
  expect_equal(dim(m), c(4L, 2L))
  # a lambda between two path values is linear interpolation of the coefficients
  mid <- (fit$lambda[7] + fit$lambda[8]) / 2
  expect_equal(coef(fit, s = mid), (coef(fit, s = fit$lambda[7]) + coef(fit, s = fit$lambda[8])) / 2)
  expect_equal(coef(fit, s = 10 * fit$lambda[1]), coef(fit, s = fit$lambda[1]))
  expect_error(predict(fit), "newdata")
  expect_error(predict(fit, d$x[, 1:3]), "column")
})

test_that("print, summary and saveRDS round trip work", {
  d <- enet_data()
  fit <- enet(d$x, d$y, foldid = d$foldid, nthreads = 1)
  expect_output(print(fit), "lambda values")
  expect_output(print(summary(fit)), "Nonzero coefficients")
  f <- tempfile(fileext = ".rds")
  on.exit(unlink(f))
  saveRDS(fit, f)
  back <- readRDS(f)
  expect_identical(predict(back, d$x), predict(fit, d$x))
})
