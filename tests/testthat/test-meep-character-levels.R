# Character columns in meep() keep the levels of the whole X; NA out-of-fold warning.
# Self-contained (own data builders); heavy cases behind skip_if_quick().

cl_data <- function(case = c("arm", "fold"), type = c("character", "factor"), n = 200, seed = 1) {
  case <- match.arg(case); type <- match.arg(type)
  set.seed(seed)
  x1 <- stats::rnorm(n); x2 <- stats::rnorm(n); D <- stats::rbinom(n, 1, 0.5)
  y <- x1 + D + stats::rnorm(n, sd = 0.5); yb <- stats::rbinom(n, 1, stats::plogis(x1 + 0.7 * D))
  fo <- rep(1:5, length.out = n)
  g <- sample(c("p", "q", "r"), n, TRUE)
  g[if (case == "arm") which(D == 1)[1:3] else which(fo == 1)[1:3]] <- "z"
  gg <- if (type == "factor") factor(g, levels = sort(unique(g))) else g
  list(X = data.frame(x1, x2, g = gg, stringsAsFactors = FALSE), y = y, yb = yb, D = D, fo = fo, n = n)
}
cl_meep <- function(d, learners, arms = TRUE, y = d$y, ...) {
  suppressWarnings(roadrunner::meep(d$X, y, treatment = d$D, learners = learners, folds = d$fo, seed = 1, nthreads = 1,
    calibrate = "none", tune = "none", nuisances = if (arms) c("outcome", "mu0", "mu1") else "outcome",
    frf_args = list(num.trees = 50), bart_args = list(n.trees = 20, n.samples = 100),
    boosted_trees_args = list(iterations = 30), ...))
}
cl_fields <- c("y_hat_oof", "d_hat_oof", "mu0_hat_oof", "mu1_hat_oof", "oof_matrix")
cl_ok <- function(fit, info = "") {
  expect_false(any(grepl("out-of-vocabulary", vapply(fit$fold_failures, function(z) z$reason, ""))), info = info)
  for (v in c("y_hat_oof", "mu0_hat_oof", "mu1_hat_oof")) if (!is.null(fit[[v]])) expect_true(all(is.finite(fit[[v]])), info = paste(info, v))
}

test_that("C1 character column with a level missing from a fold or arm: frf and boosted_trees", {
  for (case in c("arm", "fold")) {
    d <- cl_data(case)
    for (l in c("frf", "boosted_trees")) cl_ok(cl_meep(d, l), paste(case, l))
  }
})

test_that("C1 / 3.1 encoder learners complete with character levels absent from a fold or arm", {
  skip_if_quick(); skip_if_not_installed("dbarts")
  for (case in c("arm", "fold")) for (arms in c(TRUE, FALSE)) {
    d <- cl_data(case)
    for (l in c("bgam", "bart")) cl_ok(cl_meep(d, l, arms), paste(case, arms, l))
    cl_ok(cl_meep(d, "enet", arms, y = d$yb), paste(case, arms, "enet"))
    cl_ok(cl_meep(d, c("ols", "bart"), arms, ensemble = "average"), paste(case, arms, "ols+bart"))
    cl_ok(cl_meep(d, c("frf", "bart"), arms, ensemble = "stack"), paste(case, arms, "frf+bart"))
    cl_ok(cl_meep(d, c("bart", "bgam"), arms, ensemble = "stack"), paste(case, arms, "bart+bgam"))
    cl_ok(cl_meep(d, c("bart", "bgam"), arms, ensemble = "average"), paste(case, arms, "bart+bgam avg"))
    ws <- character()
    withCallingHandlers(roadrunner::meep(d$X, d$y, treatment = d$D, learners = "bart", folds = d$fo, seed = 1, nthreads = 1,
          calibrate = "none", tune = "none", bart_args = list(n.trees = 20, n.samples = 100)),
          warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
    expect_false(any(grepl("level", ws)))
  }
})

test_that("3.1 default learners and forest next to ols", {
  skip_if_quick(); skip_if_not_installed("ranger")
  d <- cl_data("arm")
  set.seed(7); cl_ok(cl_meep(d, c("ares", "krls", "ols", "logreg", "plda"), FALSE), "default")
  cl_ok(cl_meep(d, "ols", TRUE, extra.learners = "forest", forest_args = list(num.trees = 50, seed = 1)), "ols+forest")
})

test_that("3.2 character equals factor with sorted levels", {
  skip_if_not_installed("dbarts")
  for (case in c("arm", "fold")) {
    dc <- cl_data(case, "character"); df <- cl_data(case, "factor")
    for (l in list("bart", "frf", "boosted_trees", c("ols", "bart"), "bgam")) {
      if (identical(l, "bgam") && !nzchar(Sys.getenv("ARES_FULL_TESTS"))) next
      ens <- if (length(l) > 1) "average" else "stack"
      a <- cl_meep(dc, l, TRUE, ensemble = ens); b <- cl_meep(df, l, TRUE, ensemble = ens)
      expect_identical(a[cl_fields], b[cl_fields], info = paste(case, paste(l, collapse = "+")))
    }
    a <- cl_meep(dc, "enet", TRUE, y = dc$yb); b <- cl_meep(df, "enet", TRUE, y = df$yb)
    expect_identical(a[cl_fields], b[cl_fields], info = paste(case, "enet"))
  }
})

test_that("3.3 eager and lazy predictions agree on character data", {
  skip_if_not_installed("dbarts")
  d <- cl_data("arm"); nd <- d$X[1:20, ]
  for (l in c("bart", "frf")) {
    lz <- cl_meep(d, l, TRUE, final_fit = "lazy"); eg <- cl_meep(d, l, TRUE, final_fit = "eager")
    for (nu in c("outcome", "mu0", "mu1")) expect_identical(predict(lz, nd, nuisance = nu), predict(eg, nd, nuisance = nu), info = paste(l, nu))
  }
  skip_if_quick()
  set.seed(3); lz <- cl_meep(d, c("ols", "bgam"), FALSE, final_fit = "lazy")
  set.seed(3); eg <- cl_meep(d, c("ols", "bgam"), FALSE, final_fit = "eager")
  expect_equal(predict(lz, nd, nuisance = "outcome"), predict(eg, nd, nuisance = "outcome"), tolerance = 1e-10)
})

test_that("3.4 predict() aligns character columns to the training levels", {
  skip_if_not_installed("dbarts")
  d <- cl_data("arm", "character"); dfc <- cl_data("arm", "factor")
  nd <- d$X[1:20, ]
  for (l in c("bart", "frf")) {
    fit <- cl_meep(d, l, FALSE); fitf <- cl_meep(dfc, l, FALSE)
    a <- predict(fit, nd, nuisance = "outcome")
    expect_true(all(is.finite(a)), info = l)
    expect_identical(a, predict(fitf, dfc$X[1:20, ], nuisance = "outcome"), info = l)             # (a)
    lev <- levels(dfc$X$g)
    expect_identical(predict(fit, transform(nd, g = factor(g, levels = lev)), nuisance = "outcome"), a, info = l)        # (b) same levels
    expect_identical(predict(fit, transform(nd, g = factor(g, levels = rev(lev))), nuisance = "outcome"), a, info = l)   # (b) reordered
    sub <- d$X[d$X$g == "p", ][1:5, ]
    expect_identical(predict(fit, transform(sub, g = factor(g)), nuisance = "outcome"),                                     # (b) subset of levels
                     predict(fit, sub, nuisance = "outcome"), info = l)
    p_rows <- nd$g == "p"                                                                                                  # (d)
    expect_identical(predict(fit, nd[p_rows, ], nuisance = "outcome"), a[p_rows], info = l)
  }
})

test_that("3.4c an unseen level is not silently mapped (bart: NA with a prediction-failed warning)", {
  skip_if_not_installed("dbarts")
  d <- cl_data("arm", "character"); nd <- d$X[1:20, ]; nd$g[3] <- "new"
  fit <- cl_meep(d, "bart", FALSE)
  ws <- character()
  r <- withCallingHandlers(tryCatch(predict(fit, nd, nuisance = "outcome"), error = function(e) conditionMessage(e)),
                           warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (is.character(r)) expect_match(r, "level|new") else {
    expect_false(is.finite(r[3]))
    expect_true(any(grepl("prediction failed", ws) & grepl("bart", ws)))
  }
})

test_that("3.4e matrix or missing column newdata: same as before (warning, no finite value)", {
  skip_if_not_installed("dbarts")
  d <- cl_data("arm", "character"); fit <- cl_meep(d, "frf", FALSE)
  ws <- character()
  r <- withCallingHandlers(predict(fit, d$X[1:5, c("x1", "x2")], nuisance = "outcome"),
                           warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(all(is.na(r))); expect_true(any(grepl("prediction failed", ws)))
})

test_that("3.5 no-op inputs run (matrix, numeric+factor, one-valued character, ordered, logical)", {
  d <- cl_data("arm", "factor"); n <- d$n
  set.seed(5)
  variants <- list(matrix = as.matrix(d$X[, c("x1", "x2")]), fac = d$X,
                   one = transform(d$X, g = "only"), ord = transform(d$X, g = factor(g, ordered = TRUE)),
                   lgl = transform(d$X, g = sample(c(TRUE, FALSE), n, TRUE)))
  for (nm in names(variants)) {
    fit <- suppressWarnings(roadrunner::meep(variants[[nm]], d$y, treatment = d$D, learners = "frf", folds = d$fo, seed = 1,
                       calibrate = "none", tune = "none", nuisances = "outcome", frf_args = list(num.trees = 30)))
    expect_true(all(is.finite(fit$y_hat_oof)), info = nm)
  }
})

test_that("3.6 adapters still receive character columns as character", {
  d <- cl_data("arm", "character"); rec <- new.env(); rec$cls <- character()
  ad <- list(fit = function(X, y, family, weights, hp) { rec$cls <- c(rec$cls, class(X$g)); mean(y) },
             predict = function(model, newX, family) { rec$cls <- c(rec$cls, class(newX$g)); rep(model, nrow(newX)) })
  roadrunner::meep(d$X, d$y, treatment = d$D, learners = list(a = ad), folds = d$fo, seed = 1, calibrate = "none",
                   tune = "none", nuisances = "outcome")
  expect_gt(length(rec$cls), 0); expect_true(all(rec$cls == "character"))
})

# ---- C4: warning for NA out-of-fold values -------------------------------------------------
cl_partial <- function(ens) {
  set.seed(2); n <- 300; x1 <- stats::rnorm(n); D <- stats::rbinom(n, 1, 0.5); y <- 2 * x1 + D + stats::rnorm(n, sd = 0.1)
  fo <- rep(1:5, length.out = n); X <- data.frame(x1 = x1, x2 = stats::rnorm(n)); cnt <- 0L
  good <- list(fit = function(X, y, family, weights, hp) mean(y), predict = function(model, newX, family) rep(model, nrow(newX)))
  flaky <- list(fit = function(X, y, family, weights, hp) { cnt <<- cnt + 1L; if (cnt %% 5L == 2L) stop("simulated failure")
                  if (family == "binomial") mean(y) else stats::lm.fit(cbind(1, X$x1), y)$coefficients },
                predict = function(model, newX, family) if (length(model) == 1L) rep(model, nrow(newX)) else as.numeric(cbind(1, newX$x1) %*% model))
  ws <- character()
  fit <- withCallingHandlers(roadrunner::meep(X, y, treatment = D, learners = list(a = good, b = flaky), ensemble = ens,
                         folds = fo, seed = 1, calibrate = "none", tune = "none"),
                         warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(fit = fit, ws = ws)
}

test_that("5.1 stack: one 'no prediction' warning per nuisance with NA out-of-fold rows", {
  r <- cl_partial("stack"); np <- r$ws[grepl("no prediction", r$ws)]
  na_by <- c(outcome = sum(is.na(r$fit$y_hat_oof)), treatment = sum(is.na(r$fit$d_hat_oof)),
             mu0 = sum(is.na(r$fit$mu0_hat_oof)), mu1 = sum(is.na(r$fit$mu1_hat_oof)))
  affected <- names(na_by)[na_by > 0]
  expect_gt(length(affected), 0); expect_identical(sort(affected), sort(c("outcome", "mu1")))
  expect_length(np, length(affected))
  for (nu in affected) {
    w <- np[grepl(paste0("nuisance '", nu, "'"), np, fixed = TRUE)]
    expect_length(w, 1)
    expect_match(w, paste0(na_by[[nu]], " out-of-fold row"), fixed = TRUE)
    expect_match(w, "Learner fit(s) failed for this nuisance", fixed = TRUE)
    expect_match(w, "learner(s) 'b', fold(s) 2", fixed = TRUE)
    expect_match(w, "no other learner", fixed = TRUE)
  }
  expect_equal(na_by[["outcome"]], 60)
})

test_that("5.2 average and best", {
  r <- cl_partial("average")
  expect_false(anyNA(r$fit$y_hat_oof)); expect_false(any(grepl("no prediction", r$ws)))
  b <- cl_partial("best")
  expect_true(any(grepl("filled from surviving learners", b$ws)))
  expect_false(any(grepl("nuisance 'outcome': .*no prediction", b$ws)))   # outcome rows were all filled
})

test_that("5.3 healthy calls and skipped-for-family learners add no warning", {
  d <- cl_data("arm", "factor")
  ws <- character()
  withCallingHandlers(roadrunner::meep(d$X, d$y, treatment = d$D, learners = c("ols", "logreg"), folds = d$fo, seed = 1,
                                       calibrate = "none", tune = "none", nuisances = c("outcome", "treatment")),
                      warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("no prediction", ws)))
  ws <- character()
  withCallingHandlers(cl_meep(d, "frf", TRUE), warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_length(ws, 0)
})

test_that("5.3b na.action = 'omit' with NA predictors and no learner failure raises no 'no prediction' warning", {
  set.seed(9); n <- 150
  x1 <- stats::rnorm(n); x2 <- stats::rnorm(n); D <- stats::rbinom(n, 1, 0.5); y <- x1 + D + stats::rnorm(n, sd = 0.5)
  X <- data.frame(x1, x2); X$x1[sample.int(n, 12)] <- NA
  for (lr in list(c("ares", "krls"), c("ols", "ares"))) {
    ws <- character()
    fit <- withCallingHandlers(
      roadrunner::meep(X, y, treatment = D, learners = lr, na.action = "omit", folds = rep(1:3, length.out = n), seed = 1,
                       calibrate = "none", tune = "none", ensemble = if (identical(lr, c("ols", "ares"))) "best" else "stack"),
      warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
    expect_length(fit$fold_failures, 0)
    expect_true(anyNA(fit$y_hat_oof))                   # rows dropped by omit are NA by design
    expect_false(any(grepl("no prediction", ws)), info = paste(lr, collapse = "+"))
  }
})
