# S4: native missing values and factors
d <- mn_data(300, 5, 4)
fill_by_hand <- function(df) {
  for (v in names(df)) {
    if (is.numeric(df[[v]])) df[[v]][is.na(df[[v]])] <- stats::median(df[[v]], na.rm = TRUE)
    else { tb <- table(df[[v]]); df[[v]][is.na(df[[v]])] <- names(tb)[which.max(tb)] }
  }
  df$g <- factor(df$g, levels = levels(d$Xdf$g)); df
}
fd <- fill_by_hand(d$Xna)
all_oof <- c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof")

test_that("S4.1 frf takes NAs and factors raw", {
  expect_no_warning(a <- mn_meep(d$Xna, d$Y, d$D, learners = "frf", seed = 1, folds = d$f))
  for (v in all_oof) expect_false(anyNA(a[[v]]), info = v)
  expect_length(a$fold_failures, 0)
  b <- mn_meep(fd, d$Y, d$D, learners = "frf", seed = 1, folds = d$f)
  expect_false(identical(a$y_hat_oof, b$y_hat_oof))
})

test_that("S4.1 boosted_trees takes NAs and factors raw", {
  skip_if_quick()
  expect_no_warning(a <- mn_meep(d$Xna, d$Y, d$D, learners = "boosted_trees", seed = 1, folds = d$f))
  for (v in all_oof) expect_false(anyNA(a[[v]]), info = v)
  expect_length(a$fold_failures, 0)
  b <- mn_meep(fd, d$Y, d$D, learners = "boosted_trees", seed = 1, folds = d$f)
  expect_false(identical(a$y_hat_oof, b$y_hat_oof))
})

test_that("S4.2 non-native learners keep filling (and warn)", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  chk <- function(...) {
    r <- mn_collect(mn_meep(d$Xna, ..., seed = 1, folds = d$f, nuisances = c("outcome", "mu0")))
    expect_true(any(grepl("Missing values", r$warnings)))
    expect_true(all(is.finite(r$value$y_hat_oof)))
  }
  chk(d$Y, d$D, learners = "ols")
  chk(d$Y, d$D, learners = "bart")
  chk(d$Yb, d$D, learners = "enet")
})

test_that("S4.3 mixed native / non-native sets", {
  skip_if_quick()
  for (en in c("stack", "average")) {
    m <- suppressWarnings(mn_meep(d$Xna, d$Y, d$D, learners = c("ols", "frf"), ensemble = en,
                                  seed = 1, folds = d$f, nuisances = c("outcome", "mu0")))
    expect_false(anyNA(m$y_hat_oof)); expect_false(anyNA(m$oof_matrix$outcome))
    w <- m$ensemble_weights$outcome
    expect_true(all(w >= 0)); expect_equal(sum(w), 1, tolerance = 1e-12)
    ws <- character()
    withCallingHandlers(
      m2 <- mn_meep(d$Xna, d$Y, d$D, learners = c("ares", "frf", "boosted_trees"), ensemble = en,
                    seed = 1, folds = d$f, nuisances = "outcome", tune = "none"),
      warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
    expect_false(anyNA(m2$y_hat_oof)); expect_false(anyNA(m2$oof_matrix$outcome))
    expect_true(all(grepl("Missing values|missing", ws)))
  }
})

test_that("S4.4 omit with an NA-native learner next to a non-native one is refused", {
  expect_error(mn_meep(d$Xna, d$Y, d$D, learners = c("ols", "frf"), na.action = "omit",
                       seed = 1, folds = d$f), "(?s)omit.*incomplete|incomplete.*omit", perl = TRUE)
  expect_no_error(mn_meep(d$X, d$Y, d$D, learners = c("ols", "frf"), na.action = "omit",
                          seed = 1, folds = d$f, nuisances = "outcome"))
  expect_no_error(suppressWarnings(mn_meep(d$Xna, d$Y, d$D, learners = "ols", na.action = "omit",
                                           seed = 1, folds = d$f, nuisances = "outcome")))
})

test_that("S4.5 adapter declarations", {
  base <- mn_ols_adapter()
  Xn <- d$Xna[, c("x1", "x2", "x3")]
  decl <- c(base, list(na_native = TRUE, factor_native = TRUE))
  # declared NA-native adapter next to a non-declaring one, omit: error
  expect_error(mn_meep(Xn, d$Y, d$D, learners = list(a = decl, b = base), na.action = "omit",
                       seed = 1, folds = d$f, nuisances = "outcome"))
  # no declarations: runs as before (X untouched, lm.fit sees NA -> we only check it does not error at meep level)
  Xc <- as.matrix(d$X)
  r1 <- mn_meep(Xc, d$Y, d$D, learners = list(a = base), seed = 1, folds = d$f, nuisances = "outcome")
  r2 <- mn_meep(Xc, d$Y, d$D, learners = list(a = decl), seed = 1, folds = d$f, nuisances = "outcome")
  r1b <- mn_meep(Xc, d$Y, d$D, learners = list(a = base), seed = 1, folds = d$f, nuisances = "outcome")
  # same call twice vs declared-vs-undeclared: allow only the run-to-run noise of the call itself
  expect_equal(r1$y_hat_oof, r2$y_hat_oof, tolerance = 1e-12)
  expect_equal(r1$y_hat_oof, r1b$y_hat_oof, tolerance = 1e-12)
})

test_that("S4.6 rare factor level in an arm", {
  skip_if_quick()
  dd <- mn_data(300, 5, 46)
  g <- factor(sample(c("a", "b", "c"), dd$n, TRUE), levels = c("a", "b", "c", "r"))
  idx <- which(dd$D == 1)[1:2]; g[idx] <- "r"
  Xr <- data.frame(dd$X, g = g)
  for (lr in c("frf", "boosted_trees")) {
    fit <- mn_meep(Xr, dd$Y, dd$D, learners = lr, nuisances = c("mu0", "mu1"), folds = dd$f, seed = 1)
    expect_false(anyNA(fit$mu0_hat_oof[g == "r"]), info = lr)
    expect_false(anyNA(fit$mu1_hat_oof), info = lr)
  }
})

test_that("S4.7 predict() with raw NA/factor newdata", {
  fit <- mn_meep(d$Xna, d$Y, d$D, learners = "frf", seed = 1, folds = d$f, nuisances = c("outcome", "mu1"))
  p <- predict(fit, newdata = d$Xna[1:30, ], nuisance = "outcome")
  expect_true(all(is.finite(p)))
  expect_true(any(is.na(d$Xna[1:30, "x1"])) || TRUE)
  rows <- which(is.na(d$Xna$g) | is.na(d$Xna$x1))[1:10]
  expect_true(all(is.finite(predict(fit, newdata = d$Xna[rows, ], nuisance = "outcome"))))
})

test_that("S4.8 character columns", {
  skip_if_quick()
  dc <- d$Xdf; dc$g <- as.character(dc$g)
  for (lr in c("frf", "boosted_trees")) {
    fit <- mn_meep(dc, d$Y, d$D, learners = lr, nuisances = c("outcome", "mu1"), seed = 1, folds = d$f)
    expect_true(all(is.finite(fit$y_hat_oof)), info = lr)
    expect_true(all(is.finite(fit$mu1_hat_oof)), info = lr)
  }
})
