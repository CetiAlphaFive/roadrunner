# Shared simulated data and small-setting helpers for the test-meep-*.R files
# added with the nuisances / learners-by-name upgrade of meep().

mn_data <- function(n = 300, p = 5, seed = 1) {
  set.seed(seed)
  X <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  e <- stats::plogis(0.5 * X[, 1])
  D <- stats::rbinom(n, 1, e)
  Y <- X[, 1] + 0.5 * X[, 2]^2 + D * (1 + 0.5 * X[, 3]) + stats::rnorm(n)
  Yb <- stats::rbinom(n, 1, stats::plogis(0.8 * X[, 1] - 0.5 * X[, 2] + 0.7 * D))
  w <- stats::runif(n, 0.5, 2)
  f <- rep_len(1:5, n)[sample.int(n)]
  g <- factor(sample(letters[1:4], n, TRUE))
  Xdf <- data.frame(X, g = g)
  Xna <- Xdf
  for (v in c("x1", "x2")) Xna[[v]][sample.int(n, round(0.1 * n))] <- NA
  Xna$g[sample.int(n, round(0.05 * n))] <- NA
  list(X = X, e = e, D = D, Y = Y, Yb = Yb, w = w, f = f, Xdf = Xdf, Xna = Xna, n = n, p = p)
}

# Small, fast, deterministic meep call: user folds, fixed seed, no tuning, no calibration.
mn_meep <- function(X, y, treatment, ...) {
  dots <- list(...)
  base <- list(X = X, y = y, treatment = treatment, tune = "none", calibrate = "none",
               frf_args = list(num.trees = 100),
               bart_args = list(n.samples = 200, n.burn = 100),
               boosted_trees_args = list(iterations = 50))
  base[names(dots)] <- dots
  do.call(roadrunner::meep, base)
}

mn_same <- function(a, b) identical(a, b)

# Adapter over least squares; records fits into environment `rec`.
mn_ols_adapter <- function(rec = NULL) {
  list(fit = function(X, y, family, weights, hp) {
          if (!is.null(rec)) rec$n <- rec$n + 1L
          Z <- cbind(1, as.matrix(X)); stats::lm.fit(Z, y)$coefficients
        },
       predict = function(model, newX, family) {
          model[is.na(model)] <- 0
          as.numeric(cbind(1, as.matrix(newX)) %*% model)
        })
}

# Evaluate expr, returning the value and every warning message it raised.
mn_collect <- function(expr) {
  ws <- character()
  val <- withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value = val, warnings = ws)
}
