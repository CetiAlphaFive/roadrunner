# meep() uses the package's own learners: ranger and dbarts are gone, and lda, qda, cart,
# ferns and hal are available by name.
d <- mn_data(240, 4, 7)
classifiers <- c("lda", "qda", "cart", "ferns")

test_that("extra.learners and forest_args stop with a pointer to frf and bart", {
  expect_error(meep(d$X, d$Y, extra.learners = "forest"), "frf.*bart")
  expect_error(meep(d$X, d$Y, forest_args = list(num.trees = 10)), "frf.*bart")
  expect_error(meep(d$X, d$Y, learners = "forest"), "unknown learner")
})

test_that("neither package is used or suggested", {
  desc <- utils::packageDescription("roadrunner")
  deps <- paste(desc$Imports, desc$Suggests, desc$Depends, desc$LinkingTo)
  expect_false(grepl("\\b(ranger|dbarts)\\b", deps))
})

test_that("lda, qda, cart, ferns and hal equal a hand-written fold loop", {
  prob <- function(l, fit, nd) switch(l, lda = , qda = predict(fit, nd, type = "posterior")[, "1"],
                                      hal = as.numeric(predict(fit, nd)),
                                      predict(fit, nd, type = "prob")[, "1"])
  for (l in c(classifiers, "hal")) {
    m <- mn_meep(d$X, d$Yb, NULL, learners = l, folds = d$f, seed = 3)
    expect_length(m$fold_failures, 0L)
    by_hand <- numeric(d$n)
    for (k in 1:5) {
      tr <- d$f != k
      a <- list(x = d$X[tr, ], y = if (l == "hal") d$Yb[tr] else factor(d$Yb[tr], levels = 0:1))
      if (l == "ferns") a$seed <- 3
      if (l == "hal") a <- c(a, list(family = "binomial", seed = 3))
      by_hand[!tr] <- unname(prob(l, do.call(l, a), d$X[!tr, ]))
    }
    expect_equal(as.numeric(m$y_hat_oof), by_hand, tolerance = 1e-12, info = l)
    expect_true(all(is.finite(predict(m, d$X[1:7, ]))), info = l)
  }
})

test_that("hal serves a continuous nuisance, with weights", {
  a <- mn_meep(d$X, d$Y, NULL, learners = "hal", folds = d$f, seed = 3)
  b <- mn_meep(d$X, d$Y, NULL, learners = "hal", folds = d$f, seed = 3, weights = d$w)
  expect_true(all(is.finite(a$y_hat_oof)))
  expect_false(identical(a$y_hat_oof, b$y_hat_oof))
})

test_that("hal keeps clusters together in its own cross-validation", {
  cl <- rep(1:60, each = 4)
  args <- list(family = "gaussian")
  sp <- .meep_learner_specs(seed = 1)$hal
  fit <- sp$fit(d$X, d$Y, "gaussian", NULL, list(cluster = cl))
  f2 <- hal(d$X, d$Y, family = "gaussian", seed = 1,
            foldid = .meep_seeded(1, .rr_cluster_folds(cl, 10L, "hal", min_folds = 3L)))
  expect_identical(fit$lambda.min, f2$lambda.min)
})

test_that("the classifiers are left out of a continuous nuisance", {
  expect_warning(m <- mn_meep(d$X, d$Y, NULL, learners = c("frf", "cart"), folds = d$f, seed = 1),
                 "'cart' cannot serve")
  expect_true(all(is.na(m$oof_matrix$outcome[, "cart"])))
  # a partner for the other family is there: nothing to say
  w <- mn_collect(mn_meep(d$X, d$Y, NULL, learners = c("ols", "lda"), folds = d$f, seed = 1))$warnings
  expect_false(any(grepl("cannot serve", w)))
  expect_error(mn_meep(d$X, d$Y, NULL, learners = "ferns", folds = d$f), "no applicable learner")
})

test_that("missing values and factors: cart and ferns take factors, ferns missing values", {
  for (l in c(classifiers, "hal")) {
    m <- suppressWarnings(mn_meep(d$Xna, d$Yb, NULL, learners = l, folds = d$f, seed = 1))
    expect_length(m$fold_failures, 0L)
    expect_true(all(is.finite(m$y_hat_oof)), info = l)
  }
})

test_that("ferns predicts a fold whose missing values had no counterpart in training", {
  for (X in list(d$X, d$Xdf)) {
    X[which(d$f == 1)[1:3], 2] <- NA
    m <- mn_meep(X, d$Yb, NULL, learners = "ferns", folds = d$f, seed = 1)
    expect_length(m$fold_failures, 0L)
    expect_true(all(is.finite(m$y_hat_oof)))
  }
})

test_that("tune.control reaches cart and ferns", {
  skip_if_quick()
  m <- meep(d$X, d$Yb, learners = c("cart", "ferns"), folds = d$f, seed = 1,
            tune.control = rr_tune_control(trials = 6, folds = 3, seed = 1))
  expect_identical(names(m$tuning$binomial), c("cart", "ferns"))
  expect_length(m$fold_failures, 0L)
})
