# S9: meep_learners()
cols <- c("learner", "gaussian", "binomial", "weights_gaussian", "weights_binomial",
          "na_native", "factor_native", "seed", "thread_invariant", "tuned", "tunable", "package", "installed", "default")
tb <- roadrunner::meep_learners()
row <- function(nm) tb[tb$learner == nm, , drop = FALSE]

test_that("S9.1 shape of the table", {
  expect_identical(class(tb), "data.frame")
  expect_identical(names(tb), cols)  # spec order: ..., package, installed, default
  expect_identical(tb$learner, c("ares", "krls", "ols", "logreg", "plda", "bgam", "frf", "bart",
                                 "boosted_trees", "enet", "lasso", "ridge", "mlp", "svm",
                                 "lda", "qda", "cart", "ferns", "hal", "tabpfn"))
  expect_true(is.character(tb$learner) && is.character(tb$package))
  for (v in setdiff(cols, c("learner", "package"))) {
    expect_type(tb[[v]], "logical"); expect_false(anyNA(tb[[v]]), info = v)
  }
  expect_identical(rownames(tb), as.character(1:20))
  expect_false(anyDuplicated(tb$learner) > 0)
})

test_that("S9.2 cell values", {
  f <- row("frf")
  expect_true(all(unlist(f[c("gaussian", "binomial", "weights_gaussian", "weights_binomial", "na_native",
                             "factor_native", "seed", "thread_invariant")])))
  expect_false(f$tuned)
  b <- row("bart")
  expect_true(b$weights_gaussian); expect_false(b$weights_binomial)
  expect_true(b$na_native); expect_false(b$factor_native)
  bt <- row("boosted_trees"); expect_true(bt$na_native && bt$factor_native)
  tp <- row("tabpfn")
  expect_false(tp$weights_gaussian); expect_false(tp$weights_binomial)
  expect_true(tp$na_native && tp$factor_native); expect_false(tp$thread_invariant)
  expect_identical(tp$package, "tabpfn")
  pl <- row("plda"); expect_true(pl$binomial); expect_false(pl$gaussian)
  expect_false(pl$weights_gaussian); expect_false(pl$weights_binomial)
  expect_true(row("ols")$gaussian); expect_false(row("ols")$binomial)
  expect_true(row("logreg")$binomial); expect_false(row("logreg")$gaussian)
  for (nm in c("enet", "lasso", "ridge")) { expect_true(row(nm)$binomial, info = nm); expect_true(row(nm)$gaussian, info = nm) }
  for (nm in c("ares", "krls", "bgam", "ols", "logreg", "plda")) {
    expect_false(row(nm)$na_native, info = nm); expect_false(row(nm)$factor_native, info = nm)
  }
  for (nm in c("lda", "qda", "cart", "ferns")) {
    r <- row(nm); expect_true(r$binomial, info = nm)
    expect_false(r$gaussian || r$weights_gaussian || r$weights_binomial, info = nm)
  }
  h <- row("hal"); expect_true(h$gaussian && h$binomial && h$weights_gaussian && h$weights_binomial)
  expect_setequal(tb$learner[tb$default], eval(formals(roadrunner::meep)$learners))
  own <- tb$learner[tb$learner != "tabpfn"]
  expect_true(all(tb$installed[tb$learner %in% own]))
  expect_identical(row("tabpfn")$installed, requireNamespace("tabpfn", quietly = TRUE))
  # every learner except tabpfn is the package's own
  expect_identical(tb$learner[!is.na(tb$package)], "tabpfn")
})

test_that("S9.3 installed filter, determinism", {
  ti <- roadrunner::meep_learners(installed = TRUE)
  expect_identical(ti$learner, tb$learner[tb$installed])
  expect_identical(nrow(roadrunner::meep_learners(installed = FALSE)), 20L)
  expect_identical(roadrunner::meep_learners(), roadrunner::meep_learners())
})

test_that("S9.4 table agrees with behaviour (small sweep)", {
  skip_if_quick()
  d <- mn_data(120, 4, 94)
  ok <- tb[tb$installed & tb$learner != "tabpfn", ]
  run <- function(l, y, nu, ..., X = d$X) suppressWarnings(mn_meep(X, y, d$D, learners = l, nuisances = nu,
                                                               folds = d$f, seed = 3, ...))
  for (l in ok$learner) {
    if (ok$gaussian[ok$learner == l]) expect_no_error(run(l, d$Y, "outcome"))
    else expect_error(run(l, d$Y, "outcome"), info = l)
    if (ok$binomial[ok$learner == l]) expect_no_error(run(l, d$Yb, "outcome"))
    else expect_error(run(l, d$Yb, "outcome"), info = l)
    for (fam in c("gaussian", "binomial")) {
      if (!ok[[fam]][ok$learner == l]) next
      y <- if (fam == "gaussian") d$Y else d$Yb
      wf <- ok[[paste0("weights_", fam)]][ok$learner == l]
      if (wf) expect_no_error(run(l, y, "outcome", weights = d$w))
      else expect_error(run(l, y, "outcome", weights = d$w), info = paste(l, fam))
    }
    # NA behaviour
    ya <- if (ok$gaussian[ok$learner == l]) d$Y else d$Yb
    if (ok$na_native[ok$learner == l]) expect_length(mn_collect(mn_meep(d$Xna, ya, d$D, learners = l, nuisances = "outcome", folds = d$f, seed = 3))$warnings, 0)
    else expect_true(any(grepl("issing", mn_collect(mn_meep(d$Xna, ya, d$D, learners = l, nuisances = "outcome",
                                                         folds = d$f, seed = 3))$warnings)), info = l)
  }
  for (l in ok$learner[ok$seed]) {
    y <- if (ok$gaussian[ok$learner == l]) d$Y else d$Yb
    a <- run(l, y, "outcome"); b <- run(l, y, "outcome")
    cc <- suppressWarnings(mn_meep(d$X, y, d$D, learners = l, nuisances = "outcome", folds = d$f, seed = 4))
    expect_identical(a$y_hat_oof, b$y_hat_oof, info = l)
    expect_false(identical(a$y_hat_oof, cc$y_hat_oof), info = l)
  }
  for (l in ok$learner[ok$thread_invariant]) {
    y <- if (ok$gaussian[ok$learner == l]) d$Y else d$Yb
    a <- run(l, y, "outcome", nthreads = 1); b <- run(l, y, "outcome", nthreads = 3)
    expect_identical(a$y_hat_oof, b$y_hat_oof, info = l)
  }
})
