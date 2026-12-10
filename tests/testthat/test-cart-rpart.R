# cart() against rpart(method = "class") on complete data: the same tree
# (node numbers, split variables, split points or level sets, node sizes, class
# counts) and the same class probabilities.

rp_nodes <- function(f) {
  fr <- f$frame
  leaf <- fr$var == "<leaf>"
  # the primary split of each internal node opens its block of rows in `splits`
  start <- cumsum(c(1L, ifelse(leaf, 0L, 1L + fr$ncompete + fr$nsurrogate)[-nrow(fr)]))
  K <- (ncol(fr$yval2) - 2L) / 2L
  xl <- attr(f, "xlevels")
  left <- rep(NA_character_, nrow(fr))
  for (i in which(!leaf)) {
    r <- f$splits[start[i], ]
    v <- as.character(fr$var[i])
    left[i] <- if (abs(r[["ncat"]]) == 1) {
      sprintf(if (r[["ncat"]] < 0) "< %.7g" else ">= %.7g", r[["index"]])
    } else {
      paste(xl[[v]][f$csplit[r[["index"]], ] == 1L], collapse = ",")
    }
  }
  data.frame(node = as.integer(rownames(fr)), var = as.character(fr$var), n = fr$n,
             left = left, counts = I(unname(fr$yval2[, 2:(K + 1), drop = FALSE])))
}

cart_nodes <- function(fit) {
  fr <- fit$frame
  data.frame(node = fr$node, var = fr$var, n = fr$n, left = fr$left, counts = I(unname(fr$counts)))
}

expect_same_tree <- function(form, data, newdata = data, ...) {
  rpart <- getExportedValue("rpart", "rpart")
  rpart.control <- getExportedValue("rpart", "rpart.control")
  fit <- cart(form, data = data, ...)
  ref <- rpart(form, data = data, method = "class", control = rpart.control(..., xval = 0))
  expect_equal(cart_nodes(fit), rp_nodes(ref), ignore_attr = TRUE)
  expect_equal(unname(predict(fit, newdata)), unname(predict(ref, newdata, type = "prob")),
               tolerance = 1e-12)
  invisible(fit)
}

test_that("iris: the same tree as rpart (default controls, minbucket only, cp = 0)", {
  skip_if_not_installed("rpart")
  expect_same_tree(Species ~ ., iris)
  expect_same_tree(Species ~ ., iris, cp = 0.01, minbucket = 7)
  expect_same_tree(Species ~ ., iris, cp = 0, minsplit = 2, minbucket = 1)
})

test_that("two classes with a factor and tied counts (infert)", {
  skip_if_not_installed("rpart")
  inf <- transform(infert, case = factor(case, labels = c("control", "case")))
  form <- case ~ education + age + parity + induced + spontaneous
  expect_same_tree(form, inf)
  expect_same_tree(form, inf, cp = 0.001, minbucket = 5)
})

test_that("ordered factors (esoph, one row per subject)", {
  skip_if_not_installed("rpart")
  es <- esoph[rep(seq_len(nrow(esoph)), esoph$ncases + esoph$ncontrols), 1:3]
  es$y <- factor(unlist(mapply(function(a, b) rep(c("case", "control"), c(a, b)),
                               esoph$ncases, esoph$ncontrols)))
  expect_same_tree(y ~ agegp + alcgp + tobgp, es, cp = 0.002)
})

test_that("ties in the predictors (mtcars)", {
  skip_if_not_installed("rpart")
  mt <- transform(mtcars, gear = factor(gear))
  expect_same_tree(gear ~ mpg + cyl + disp + hp + wt + carb + am, mt, minsplit = 6, cp = 0)
})

test_that("four classes: numeric predictors (state) and factor subsets (simulated)", {
  skip_if_not_installed("rpart")
  st <- data.frame(state.x77, region = state.region)
  expect_same_tree(region ~ ., st, minsplit = 4, minbucket = 2, cp = 0)
  set.seed(42)
  n <- 600
  d <- data.frame(g = factor(sample(c("a", "b", "c", "d", "e"), n, TRUE)),
                  h = factor(sample(c("u", "v", "w"), n, TRUE)), z = rnorm(n),
                  o = factor(sample(c("lo", "mid", "hi"), n, TRUE), levels = c("lo", "mid", "hi"),
                             ordered = TRUE))
  d$y <- factor(ifelse(d$g %in% c("a", "c"), ifelse(d$z > 0, "k1", "k2"),
                       ifelse(d$h == "u", "k3", sample(c("k4", "k1"), n, TRUE))))
  nd <- d[sample(n, 200), ]
  nd$z <- rnorm(200)
  expect_same_tree(y ~ ., d, newdata = nd, cp = 0.002)
})

test_that("a level absent at a node stops there, as in rpart", {
  skip_if_not_installed("rpart")
  d <- data.frame(x = rep(c(1, 9), each = 6),
                  g = factor(c("u", "u", "v", "v", "v", "u", "w", "w", "w", "w", "w", "w")),
                  y = factor(c("a", "a", "b", "b", "b", "a", "c", "c", "c", "c", "c", "c")))
  nd <- data.frame(x = c(1, 1, 9), g = factor(c("w", "u", "v"), levels = levels(d$g)))
  expect_same_tree(y ~ x + g, d, newdata = nd, cp = 0, minsplit = 2, minbucket = 1)
})
