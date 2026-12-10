## Identity check: roadrunner's frf() against the frf package.
##
## Usage (from anywhere):
##   Rscript dev/frf/parity.R <library with frf> <library with roadrunner>
##
## Build frf at the commit in dev/frf/UPSTREAM.  Both packages are loaded in one R session.
## They define methods for the same classes ("frf", "frf.prediction"), so every function is
## called through its namespace (FRF$..., RR$...) and S3 dispatch is never left to chance.
##
## For each case below, the fit is made with each package at 1 and at 4 threads.  Compared
## with identical(): every field of the fit except the call; the printed fit; warnings,
## messages and errors; and the output of each prediction, accessor and print method.  The
## roadrunner fit is also saved with saveRDS(), read back and predicted with again.  Prints
## "PARITY OK" and the number of comparisons, or the comparisons that differ (exit status 1).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("usage: Rscript dev/frf/parity.R <library with frf> <library with roadrunner>")
FRF <- asNamespace(loadNamespace("frf", lib.loc = args[[1L]]))
RR <- asNamespace(loadNamespace("roadrunner", lib.loc = args[[2L]]))
cat("frf", format(packageVersion("frf", lib.loc = args[[1L]])), "from", args[[1L]], "\n")
cat("roadrunner", format(packageVersion("roadrunner", lib.loc = args[[2L]])), "from",
    args[[2L]], "\n")

## ---- comparison bookkeeping ----
n_cmp <- 0L
fails <- character()
same <- function(a, b, what) {
  n_cmp <<- n_cmp + 1L
  if (!identical(a, b)) fails <<- c(fails, what)
  invisible(NULL)
}

## value, warnings, messages and error of an expression, for comparison
cap <- function(expr) {
  w <- character()
  m <- character()
  v <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(error = conditionMessage(e)),
                                                 class = "parity_error")),
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      m <<- c(m, conditionMessage(c))
      invokeRestart("muffleMessage")
    })
  list(value = v, warnings = w, messages = m)
}
is_err <- function(r) inherits(r$value, "parity_error")
strip_call <- function(fit) {
  if (is.list(fit)) fit$call <- NULL
  fit
}

## ---- data ----
set.seed(20261208)
n <- 160L
X <- matrix(rnorm(n * 5L), n, 5L, dimnames = list(NULL, paste0("x", 1:5)))
eta <- X[, 1L] + 0.5 * X[, 2L]^2 - X[, 3L]
y_reg <- eta + rnorm(n)
y2 <- factor(ifelse(eta + rnorm(n) > 0, "yes", "no"))
y3 <- cut(eta + rnorm(n), c(-Inf, -0.5, 0.7, Inf), labels = c("lo", "mid", "hi"))
y01 <- plogis(eta + rnorm(n, sd = 0.5))
y_cnt <- rpois(n, exp(0.4 * eta))
df <- data.frame(x1 = X[, 1L], x2 = X[, 2L],
                 f = factor(sample(c("a", "b", "c", "d"), n, TRUE)),
                 o = factor(sample(c("s", "m", "l"), n, TRUE), levels = c("s", "m", "l"),
                            ordered = TRUE),
                 ch = sample(c("u", "v", "w"), n, TRUE),
                 lg = runif(n) > 0.4,
                 stringsAsFactors = FALSE)
df_na <- df
df_na$x1[sample(n, 15L)] <- NA
df_na$f[sample(n, 10L)] <- NA
df_na$o[sample(n, 10L)] <- NA
X_na <- X
X_na[sample(length(X), 40L)] <- NA
dat <- data.frame(y = y_reg, X)
dat2 <- data.frame(y = y2, df)
new_df <- df_na[1:12, ]
new_df$f <- as.character(new_df$f)
new_df$f[3L] <- "zz"  # an unseen level: missing at predict
s_time <- rexp(n, exp(0.5 * X[, 1L]))
s_cens <- rexp(n, 0.4)
y_surv <- structure(cbind(time = pmin(s_time, s_cens), status = as.numeric(s_time <= s_cens)),
                    type = "right", class = "Surv")
dat_s <- data.frame(time = y_surv[, 1L], status = y_surv[, 2L], X[, 1:3])
## (no poly(): it goes through R's BLAS, which with some BLAS builds is not bitwise
## reproducible from call to call; that would show here as a difference)
f_trans <- y ~ log(abs(x1) + 1) + I(x2^2) + x3:x4 + sqrt(abs(x5))
f_plain <- y ~ .
inbag_list <- lapply(1:20, function(t) rpois(n, 1))
cw_hold <- c(rep(0, 30L), rep(1, n - 30L))

## ---- cases ----
## each: name, args (to frf()), seedless (TRUE: seed = NULL under set.seed), preds (a list
## of lists of predict() arguments; `data` is filled in where named "data")
P_resp <- list(list(data = "X"), list())
cases <- list(
  list("regression", list(x = X, y = y_reg, num.trees = 30), P_resp),
  list("regression formula", list(formula = f_plain, data = dat, num.trees = 30),
       list(list(data = "dat"), list(data = "dat", type = "terminalNodes"),
            list(data = "dat", predict.all = TRUE), list(data = "dat", num.trees = 7))),
  list("regression transformed formula", list(formula = f_trans, data = dat, num.trees = 30),
       list(list(data = "dat"), list())),
  list("classification 2-class", list(x = X, y = y2, num.trees = 30),
       list(list(data = "X"), list(data = "X", type = "prob"), list(),
            list(type = "prob"), list(data = "X", predict.all = TRUE))),
  list("classification 3-class", list(x = df, y = y3, num.trees = 30),
       list(list(data = "df"), list(data = "df", type = "prob"),
            list(data = "df", type = "terminalNodes"))),
  list("probability", list(x = X, y = y3, probability = TRUE, num.trees = 30),
       list(list(data = "X"), list(data = "X", type = "prob"), list(type = "prob"),
            list(data = "X", predict.all = TRUE))),
  list("probability weights + variance",
       list(x = X, y = y2, probability = TRUE, num.trees = 30, replace = FALSE,
            sample.fraction = 0.5, ci.group.size = 2, sample.weights = runif(n)),
       list(list(data = "X", type = "prob"), list(data = "X", estimate.variance = TRUE))),
  list("extratrees regression", list(x = X, y = y_reg, splitrule = "extratrees",
                                     num.random.splits = 3, num.trees = 30), P_resp),
  list("extratrees classification",
       list(x = df_na, y = y2, splitrule = "extratrees", num.trees = 30),
       list(list(data = "new_df"), list(data = "new_df", type = "prob"))),
  list("honesty regression", list(x = X, y = y_reg, honesty = TRUE, replace = FALSE,
                                  sample.fraction = 0.5, num.trees = 30), P_resp),
  list("honesty classification no prune",
       list(x = X, y = y3, honesty = TRUE, honesty.prune.leaves = FALSE,
            honesty.fraction = 0.6, num.trees = 30),
       list(list(data = "X"), list(data = "X", type = "prob"))),
  list("grf options", list(x = X, y = y_reg, alpha = 0.1, imbalance.penalty = 0.5,
                           poisson.mtry = TRUE, min.bucket = 3, max.depth = 6,
                           num.trees = 30), P_resp),
  list("sample.weights", list(x = X, y = y_reg, sample.weights = runif(n), num.trees = 30),
       P_resp),
  list("clusters + variance",
       list(x = X, y = y_reg, clusters = rep(1:40, each = 4), replace = FALSE,
            sample.fraction = 0.5, ci.group.size = 2, num.trees = 30),
       list(list(data = "X", estimate.variance = TRUE), list(estimate.variance = TRUE))),
  list("equalized clusters",
       list(x = X, y = y_reg, clusters = rep(1:32, each = 5), equalize.cluster.weights = TRUE,
            replace = FALSE, num.trees = 30), P_resp),
  list("tuning", list(x = X, y = y_reg, tune.parameters = "all", tune.num.trees = 10,
                      tune.num.reps = 8, tune.num.draws = 40, num.trees = 30),
       list(list(data = "X"))),
  list("case.weights", list(x = X, y = y2, case.weights = runif(n), num.trees = 30),
       list(list(data = "X"))),
  list("holdout", list(x = X, y = y_reg, case.weights = cw_hold, holdout = TRUE,
                       num.trees = 30), P_resp),
  list("class.weights", list(x = X, y = y3, class.weights = c(1, 2, 0.5), num.trees = 30),
       list(list(data = "X"))),
  list("class-wise sampling",
       list(x = X, y = y3, sample.fraction = c(0.3, 0.2, 0.4), min.bucket = c(1, 2, 1),
            num.trees = 30), list(list(data = "X"), list())),
  list("class-wise min.node.size",
       list(x = X, y = y3, min.node.size = c(2, 5, 3), num.trees = 30), list(list(data = "X"))),
  list("ranger options",
       list(x = X, y = y_reg, split.select.weights = c(0.2, 1, 1, 0.5, 1),
            always.split.variables = "x5", node.stats = TRUE, keep.inbag = TRUE,
            num.trees = 30), P_resp),
  list("regularization", list(x = X, y = y2, regularization.factor = 0.5,
                              regularization.usedepth = TRUE, num.trees = 20),
       list(list(data = "X"))),
  list("manual inbag", list(x = X, y = y_reg, inbag = inbag_list, num.trees = 20), P_resp),
  list("NA regression", list(x = X_na, y = y_reg, num.trees = 30),
       list(list(data = "X_na"), list())),
  list("NA factors", list(x = df_na, y = y_reg, num.trees = 30),
       list(list(data = "new_df"), list(data = "df_na"), list())),
  list("na.omit", list(x = df_na, y = y3, na.action = "na.omit", num.trees = 30),
       list(list(data = "df"))),
  list("na.fail", list(x = df_na, y = y3, na.action = "na.fail", num.trees = 30), list()),
  list("ruf ignore", list(x = df, y = y_reg, respect.unordered.factors = "ignore",
                          num.trees = 30), list(list(data = "df"))),
  list("ruf order", list(x = df, y = y3, respect.unordered.factors = "order",
                         num.trees = 30), list(list(data = "new_df"))),
  list("max.bins", list(x = X, y = y_reg, max.bins = 16, num.trees = 30), P_resp),
  list("importance impurity", list(x = df, y = y3, importance = "impurity", num.trees = 30),
       list()),
  list("importance permutation",
       list(x = X, y = y_reg, importance = "permutation", scale.permutation.importance = TRUE,
            local.importance = TRUE, num.trees = 30), list()),
  list("importance permutation classification",
       list(x = X, y = y2, importance = "permutation", num.trees = 30), list()),
  list("importance corrected", list(x = X, y = y_reg, importance = "impurity_corrected",
                                    num.trees = 30), list(list(data = "X"))),
  list("quantreg", list(x = X, y = y_reg, quantreg = TRUE, keep.inbag = TRUE, num.trees = 40),
       list(list(data = "X", type = "quantiles"),
            list(data = "X", type = "quantiles", quantiles = c(0.25, 0.75)),
            list(data = "X", type = "quantiles", what = function(v) mean(v)),
            list(type = "quantiles"))),
  list("standard errors", list(x = X, y = y_reg, keep.inbag = TRUE, num.trees = 40),
       list(list(data = "X", type = "se"), list(data = "X", type = "se", se.method = "jack"))),
  list("standard errors probability",
       list(x = X, y = y2, probability = TRUE, keep.inbag = TRUE, num.trees = 40),
       list(list(data = "X", type = "se"))),
  list("local linear", list(x = X, y = y_reg, keep.data = TRUE, num.trees = 30),
       list(list(data = "X", linear.correction.variables = 1:2),
            list(data = "X", linear.correction.variables = 1:3, ll.lambda = 0.1,
                 ll.weight.penalty = TRUE))),
  list("maxstat", list(x = X, y = y_reg, splitrule = "maxstat", alpha = 0.5, minprop = 0.1,
                       num.trees = 30), P_resp),
  list("beta", list(x = X, y = y01, splitrule = "beta", num.trees = 30), P_resp),
  list("poisson", list(x = X, y = y_cnt, splitrule = "poisson", poisson.tau = 2,
                       num.trees = 30), P_resp),
  list("hellinger", list(x = X, y = y2, splitrule = "hellinger", num.trees = 30),
       list(list(data = "X"))),
  list("gini + variance named", list(x = X, y = y3, splitrule = "gini", num.trees = 20),
       list(list(data = "X"))),
  list("dependent.variable.name", list(data = dat2, dependent.variable.name = "y",
                                       num.trees = 20), list(list(data = "dat2"))),
  list("numeric classification", list(x = X, y = as.integer(y3) * 10L, classification = TRUE,
                                      num.trees = 20), list(list(data = "X"), list())),
  list("character response", list(x = X, y = as.character(y2), num.trees = 20),
       list(list(data = "X"))),
  list("hex seed", list(x = X, y = y_reg, seed = "0x00000000deadbeef", num.trees = 20),
       P_resp),
  list("seed NULL", list(x = df_na, y = y2, num.trees = 20), list(list(data = "new_df")), TRUE),
  list("write.forest FALSE", list(x = X, y = y_reg, write.forest = FALSE, num.trees = 20),
       list(list(), list(data = "X"))),
  list("debug", list(x = X[1:40, ], y = y_reg[1:40], num.trees = 3, .debug = TRUE), list()),
  list("survival logrank", list(x = X, y = y_surv, num.trees = 30),
       list(list(data = "X"), list(), list(data = "X", type = "terminalNodes"))),
  list("survival formula C", list(formula = survival::Surv(time, status) ~ ., data = dat_s,
                                  splitrule = "C", num.trees = 20), list(list(data = "dat_s"))),
  list("survival extratrees", list(x = X, y = y_surv, splitrule = "extratrees",
                                   importance = "permutation", time.interest = 15,
                                   num.trees = 20), list(list(data = "X"))),
  list("survival maxstat", list(x = X, y = y_surv, splitrule = "maxstat", num.trees = 20),
       list(list(data = "X"))),
  list("survival status name", list(data = dat_s, dependent.variable.name = "time",
                                    status.variable.name = "status", num.trees = 20),
       list(list(data = "dat_s"))),
  ## a probability forest by extremely randomized trees through the x / y interface
  list("probability extratrees, x / y",
       list(x = df_na, y = y3, num.trees = 100, probability = TRUE, splitrule = "extratrees",
            oob.error = TRUE, write.forest = TRUE),
       list(list(data = "new_df", type = "prob"), list(data = "df_na", type = "prob")), TRUE),
  list("probability extratrees, x / y, no OOB",
       list(x = X_na, y = y2, num.trees = 100, probability = TRUE, splitrule = "extratrees",
            oob.error = FALSE, write.forest = TRUE),
       list(list(data = "X_na", type = "prob")), TRUE),
  ## argument errors
  list("error: bad mtry", list(x = X, y = y_reg, mtry = -1), list()),
  list("error: bad na.action", list(x = X, y = y_reg, na.action = "impute"), list()),
  list("error: gini for regression", list(x = X, y = y_reg, splitrule = "gini"), list()),
  list("error: bad importance", list(x = X, y = y_reg, importance = "gain"), list()),
  list("error: no data", list(num.trees = 10), list()),
  list("error: bad seed", list(x = X, y = y_reg, seed = 1.5), list()),
  list("error: NA in y", list(x = X, y = replace(y_reg, 3L, NA)), list())
)

data_env <- environment()
run_fit <- function(ns, a, threads, seedless) {
  a$num.threads <- threads
  if (isTRUE(seedless)) set.seed(99L) else if (is.null(a$seed)) a$seed <- 7L
  cap(do.call(ns$frf, a))
}
pred_call <- function(ns, fit, p, threads) {
  if (!is.null(p$data)) p$data <- get(p$data, envir = data_env)
  p$num.threads <- threads
  cap(do.call(ns$predict.frf, c(list(fit), p)))
}
pred_label <- function(p) {
  if (!length(p)) return("oob")
  paste(names(p), vapply(p, function(v) if (is.function(v)) "<fn>" else
    paste(format(v), collapse = ","), ""), sep = "=", collapse = " ")
}

rds <- tempfile(fileext = ".rds")
for (cs in cases) {
  name <- cs[[1L]]
  a <- cs[[2L]]
  preds <- cs[[3L]]
  seedless <- length(cs) >= 4L && isTRUE(cs[[4L]])
  for (th in c(1L, 4L)) {
    tag <- paste0("[", name, ", ", th, " thread", if (th > 1L) "s", "] ")
    ff <- run_fit(FRF, a, th, seedless)
    rf <- run_fit(RR, a, th, seedless)
    same(is_err(ff), is_err(rf), paste0(tag, "error status"))
    same(ff$warnings, rf$warnings, paste0(tag, "fit warnings"))
    same(ff$messages, rf$messages, paste0(tag, "fit messages"))
    if (is_err(ff) || is_err(rf)) {
      same(ff$value, rf$value, paste0(tag, "error message"))
      next
    }
    fv <- ff$value
    rv <- rf$value
    same(class(fv), class(rv), paste0(tag, "class"))
    same(names(fv), names(rv), paste0(tag, "field names"))
    for (nm in setdiff(union(names(fv), names(rv)), "call"))
      same(fv[[nm]], rv[[nm]], paste0(tag, "field ", nm))
    same(capture.output(FRF$print.frf(fv)), capture.output(RR$print.frf(rv)), paste0(tag, "print"))
    same(cap(FRF$importance.frf(fv)), cap(RR$importance.frf(rv)), paste0(tag, "importance()"))
    same(cap(FRF$predictions.frf(fv)), cap(RR$predictions.frf(rv)), paste0(tag, "predictions()"))
    same(cap(FRF$timepoints.frf(fv)), cap(RR$timepoints.frf(rv)), paste0(tag, "timepoints()"))
    if (!is.null(fv$tuning.output))
      same(capture.output(FRF$print.frf_tuning_output(fv$tuning.output)),
           capture.output(RR$print.frf_tuning_output(rv$tuning.output)),
           paste0(tag, "print tuning output"))
    saveRDS(rv, rds)
    rv2 <- readRDS(rds)
    for (p in preds) {
      lab <- paste0(tag, "predict(", pred_label(p), ")")
      fp <- pred_call(FRF, fv, p, th)
      rp <- pred_call(RR, rv, p, th)
      same(fp, rp, lab)
      same(fp, pred_call(RR, rv2, p, th), paste0(lab, " after saveRDS"))
      if (!is_err(fp) && !is_err(rp)) {
        same(capture.output(FRF$print.frf.prediction(fp$value)),
             capture.output(RR$print.frf.prediction(rp$value)), paste0(lab, " print"))
        same(cap(FRF$as.data.frame.frf.prediction(fp$value)),
             cap(RR$as.data.frame.frf.prediction(rp$value)), paste0(lab, " as.data.frame"))
        same(cap(FRF$predictions.frf.prediction(fp$value)),
             cap(RR$predictions.frf.prediction(rp$value)), paste0(lab, " predictions()"))
        same(cap(FRF$timepoints.frf.prediction(fp$value)),
             cap(RR$timepoints.frf.prediction(rp$value)), paste0(lab, " timepoints()"))
      }
    }
  }
}

## errors raised inside the engine and unwound through each package's registration layer:
## a worker thread that throws (a test hook), and an R error from the C++ side (a bad option);
## then a normal fit, to show that the session is intact
engine_errors <- list(list(frf.debug.fail_tree = 0), list(frf.max.bitset.bytes = -1))
for (op in engine_errors) {
  for (th in c(1L, 4L)) {
    tag <- paste0("[engine error ", names(op), ", ", th, " thread", if (th > 1L) "s", "] ")
    old <- options(op)
    ff <- cap(FRF$frf(x = df_na, y = y2, num.trees = 10, seed = 1, num.threads = th))
    rf <- cap(RR$frf(x = df_na, y = y2, num.trees = 10, seed = 1, num.threads = th))
    options(old)
    same(c(is_err(ff), is_err(rf)), c(TRUE, TRUE), paste0(tag, "both stop"))
    same(ff, rf, paste0(tag, "condition"))
  }
}
ff <- cap(FRF$frf(x = df_na, y = y2, num.trees = 10, seed = 1, num.threads = 4L))$value
rf <- cap(RR$frf(x = df_na, y = y2, num.trees = 10, seed = 1, num.threads = 4L))$value
same(strip_call(ff), strip_call(rf), "[after engine errors] a normal fit")

## the forest does not depend on the number of threads (roadrunner alone)
for (cs in cases[1:6]) {
  r1 <- run_fit(RR, cs[[2L]], 1L, FALSE)$value
  r4 <- run_fit(RR, cs[[2L]], 4L, FALSE)$value
  same(r1$forest, r4$forest, paste0("[", cs[[1L]], "] forest at 1 vs 4 threads"))
  same(r1$predictions, r4$predictions, paste0("[", cs[[1L]], "] OOB at 1 vs 4 threads"))
}

## ==== grf-style fitters: probability_frf, quantile_frf, survival_frf,
## ==== multi_regression_frf, ll_regression_frf, boosted_regression_frf
## each: name, fitter, args, preds (lists of predict() arguments; a character `newdata` names
## a data object), seedless (TRUE: seed = NULL under set.seed).  The fit and every prediction
## are compared as for frf() above; methods are called through each namespace by class.
set.seed(20261209)
sw_g <- runif(n)
cl_g <- rep(seq_len(n / 8L), each = 8L)
Ymr <- cbind(a = y_reg, b = y01)
s_y <- as.vector(y_surv[, 1L])
s_d <- as.vector(y_surv[, 2L])
X10 <- X[1:10, ]
dfna_y <- df_na[, c("x1", "x2", "f", "o")]
dfna_new <- dfna_y[1:10, ]
P_new <- list(list(), list(newdata = "X10"))
g_cases <- list(
  list("probability_frf", "probability_frf", list(X = X, Y = y3, num.trees = 40),
       list(list(), list(newdata = "X10"), list(newdata = "X10", estimate.variance = TRUE),
            list(estimate.variance = TRUE))),
  list("probability_frf weights + clusters", "probability_frf",
       list(X = X, Y = y2, num.trees = 40, sample.weights = sw_g, clusters = cl_g,
            ci.group.size = 4, honesty = FALSE), P_new),
  list("probability_frf no OOB + frf options", "probability_frf",
       list(X = dfna_y, Y = y2, num.trees = 20, compute.oob.predictions = FALSE,
            max.bins = 16), list(list(), list(newdata = "dfna_new"))),
  list("probability_frf unused level", "probability_frf",
       list(X = X, Y = factor(y2, levels = c("no", "yes", "zz")), num.trees = 20), P_new),
  list("probability_frf error: Y not a factor", "probability_frf",
       list(X = X, Y = as.character(y2)), list()),
  list("quantile_frf", "quantile_frf",
       list(X = X, Y = y_reg, num.trees = 40, compute.oob.predictions = TRUE),
       list(list(), list(quantiles = c(0.25, 0.75)), list(newdata = "X10"),
            list(newdata = "X10", quantiles = 0.5))),
  list("quantile_frf regression splitting + clusters", "quantile_frf",
       list(X = X, Y = y_reg, num.trees = 40, regression.splitting = TRUE, clusters = cl_g,
            quantiles = c(0.9, 0.1, 0.5, 0.1)), P_new),
  list("quantile_frf NA + factors", "quantile_frf",
       list(X = dfna_y, Y = y_reg, num.trees = 40, honesty = FALSE, mtry = 2),
       list(list(newdata = "dfna_new"))),
  list("quantile_frf na.omit", "quantile_frf",
       list(X = dfna_y, Y = y_reg, num.trees = 20, na.action = "na.omit",
            compute.oob.predictions = TRUE), list(list(), list(newdata = "dfna_new"))),
  list("quantile_frf error: bad quantiles", "quantile_frf",
       list(X = X, Y = y_reg, quantiles = c(0, 0.5)), list()),
  list("survival_frf", "survival_frf", list(X = X, Y = s_y, D = s_d, num.trees = 40),
       list(list(), list(newdata = "X10"), list(newdata = "X10", failure.times = c(0.5, 1, 2)),
            list(newdata = "X10", prediction.times = "time", failure.times = seq(0.2, 2, 0.2)),
            list(prediction.type = "Nelson-Aalen"))),
  list("survival_frf weights, fast logrank, Nelson-Aalen", "survival_frf",
       list(X = X, Y = s_y, D = s_d, num.trees = 40, sample.weights = sw_g,
            fast.logrank = TRUE, prediction.type = "Nelson-Aalen", clusters = cl_g),
       list(list(), list(newdata = "X10"), list(newdata = "X10", prediction.type = "Kaplan-Meier"))),
  list("survival_frf NA + factors, given grid", "survival_frf",
       list(X = dfna_y, Y = s_y, D = s_d, num.trees = 40, failure.times = c(0.3, 0.8, 1.5),
            compute.oob.predictions = FALSE), list(list(), list(newdata = "dfna_new"))),
  list("survival_frf error: bad status", "survival_frf",
       list(X = X, Y = s_y, D = s_d + 1), list()),
  list("multi_regression_frf", "multi_regression_frf",
       list(X = X, Y = Ymr, num.trees = 40),
       list(list(), list(newdata = "X10"), list(newdata = "X10", drop = TRUE))),
  list("multi_regression_frf one outcome, equalized clusters", "multi_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40, clusters = cl_g, equalize.cluster.weights = TRUE),
       list(list(), list(newdata = "X10", drop = TRUE))),
  list("multi_regression_frf NA + factors, na.omit, weights", "multi_regression_frf",
       list(X = dfna_y, Y = unname(Ymr), num.trees = 40, na.action = "na.omit",
            sample.weights = sw_g),
       list(list(), list(newdata = "dfna_new"))),
  list("ll_regression_frf", "ll_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40),
       list(list(), list(newdata = "X10"), list(newdata = "X10", estimate.variance = TRUE),
            list(newdata = "X10", linear.correction.variables = 1:2, ll.lambda = 0.5,
                 ll.weight.penalty = TRUE))),
  list("ll_regression_frf ll split", "ll_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40, enable.ll.split = TRUE,
            ll.split.variables = c(1, 3), ll.split.weight.penalty = TRUE),
       list(list(newdata = "X10"), list(newdata = "X10", estimate.variance = TRUE))),
  list("ll_regression_frf ll split, cutoff 0", "ll_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40, enable.ll.split = TRUE, ll.split.cutoff = 0),
       list(list(newdata = "X10"))),
  list("ll_regression_frf tuned", "ll_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40, tune.parameters = c("mtry", "min.node.size"),
            tune.num.trees = 10, tune.num.reps = 10, tune.num.draws = 50),
       list(list(newdata = "X10"))),
  list("ll_regression_frf error: tuning with the ll split", "ll_regression_frf",
       list(X = X, Y = y_reg, enable.ll.split = TRUE, tune.parameters = "all"), list()),
  list("boosted_regression_frf (honest, tuned, clustered)", "boosted_regression_frf",
       list(X = X, Y = y_reg, honesty = TRUE, tune.parameters = "all", seed = 11,
            clusters = cl_g, num.trees = 40),
       list(list(), list(newdata = "X10"), list(newdata = "X10", boost.predict.steps = 1))),
  list("boosted_regression_frf fixed steps, weights", "boosted_regression_frf",
       list(X = X, Y = y_reg, num.trees = 40, boost.steps = 3, sample.weights = sw_g),
       P_new),
  list("boosted_regression_frf seed = NULL", "boosted_regression_frf",
       list(X = X, Y = y_reg, num.trees = 30, boost.max.steps = 2), P_new, TRUE),
  list("boosted_regression_frf error: boost.error.reduction", "boosted_regression_frf",
       list(X = X, Y = y_reg, boost.error.reduction = 2), list())
)

## the method of `generic` for a fit, from a namespace (the first class with one)
ns_method <- function(ns, generic, obj) {
  for (cl in class(obj)) {
    f <- get0(paste0(generic, ".", cl), envir = ns, inherits = FALSE)
    if (!is.null(f)) return(f)
  }
  stop("no ", generic, " method for ", paste(class(obj), collapse = "/"))
}
## a fit without its calls (boosted fits hold one frf() fit, with its call, per step)
strip_calls <- function(fit) {
  fit <- strip_call(fit)
  if (is.list(fit) && is.list(fit$forests)) fit$forests <- lapply(fit$forests, strip_call)
  fit
}
g_fit <- function(ns, fn, a, threads, seedless) {
  a$num.threads <- threads
  if (isTRUE(seedless)) set.seed(99L) else if (is.null(a$seed)) a$seed <- 7L
  cap(do.call(ns[[fn]], a))
}
g_pred <- function(ns, fit, p, threads) {
  if (is.character(p$newdata)) p$newdata <- get(p$newdata, envir = data_env)
  p$num.threads <- threads
  cap(do.call(ns_method(ns, "predict", fit), c(list(fit), p)))
}
g_label <- function(p) {
  if (!length(p)) return("oob")
  paste(names(p), vapply(p, function(v) paste(format(v), collapse = ","), ""), sep = "=",
        collapse = " ")
}
for (cs in g_cases) {
  name <- cs[[1L]]
  fn <- cs[[2L]]
  seedless <- length(cs) >= 5L && isTRUE(cs[[5L]])
  for (th in c(1L, 4L)) {
    tag <- paste0("[", name, ", ", th, " thread", if (th > 1L) "s", "] ")
    ff <- g_fit(FRF, fn, cs[[3L]], th, seedless)
    rf <- g_fit(RR, fn, cs[[3L]], th, seedless)
    same(is_err(ff), is_err(rf), paste0(tag, "error status"))
    same(ff$warnings, rf$warnings, paste0(tag, "fit warnings"))
    same(ff$messages, rf$messages, paste0(tag, "fit messages"))
    if (is_err(ff) || is_err(rf)) {
      same(ff$value, rf$value, paste0(tag, "error message"))
      next
    }
    fv <- strip_calls(ff$value)
    rv <- strip_calls(rf$value)
    same(class(fv), class(rv), paste0(tag, "class"))
    same(names(fv), names(rv), paste0(tag, "field names"))
    for (nm in union(names(fv), names(rv)))
      same(fv[[nm]], rv[[nm]], paste0(tag, "field ", nm))
    same(capture.output(ns_method(FRF, "print", fv)(fv)),
         capture.output(ns_method(RR, "print", rv)(rv)), paste0(tag, "print"))
    rv <- rf$value
    saveRDS(rv, rds)
    rv2 <- readRDS(rds)
    for (p in cs[[4L]]) {
      lab <- paste0(tag, "predict(", g_label(p), ")")
      fp <- g_pred(FRF, ff$value, p, th)
      rp <- g_pred(RR, rv, p, th)
      same(fp, rp, lab)
      same(fp, g_pred(RR, rv2, p, th), paste0(lab, " after saveRDS"))
    }
  }
}
## the fits do not depend on the number of threads (roadrunner alone)
g_thr <- c("probability_frf", "quantile_frf", "survival_frf", "multi_regression_frf",
           "ll_regression_frf", "ll_regression_frf ll split",
           "boosted_regression_frf (honest, tuned, clustered)")
for (cs in Filter(function(cs) cs[[1L]] %in% g_thr, g_cases)) {
  no_threads <- function(f) {  # the fit records the thread count it was given
    f$num.threads <- NULL
    if (is.list(f$forests)) f$forests <- lapply(f$forests, `[[<-`, "num.threads", NULL)
    f
  }
  r1 <- no_threads(strip_calls(g_fit(RR, cs[[2L]], cs[[3L]], 1L, FALSE)$value))
  r4 <- no_threads(strip_calls(g_fit(RR, cs[[2L]], cs[[3L]], 4L, FALSE)$value))
  same(r1, r4, paste0("[", cs[[1L]], "] fit at 1 vs 4 threads"))
}
## ==== deforest() on the vector-path forests (multi_regression_frf, ll_regression_frf)
## print() dispatched from inside a namespace (the methods call NextMethod())
ns_print <- function(ns, obj) {
  e <- new.env(parent = ns)
  e$obj <- obj
  capture.output(eval(quote(print(obj)), e))
}
d_fits <- c("multi_regression_frf", "multi_regression_frf one outcome, equalized clusters",
            "ll_regression_frf", "ll_regression_frf ll split")
d_args <- list(list(which.trees = c(2, 5:9)), list(which.trees = 1:3, warn = FALSE),
               list(which.trees = NULL), list(which.trees = 0), list(which.trees = 1:40))
for (cs in Filter(function(cs) cs[[1L]] %in% d_fits, g_cases)) {
  for (th in c(1L, 4L)) {
    fv <- g_fit(FRF, cs[[2L]], cs[[3L]], th, FALSE)$value
    rv <- g_fit(RR, cs[[2L]], cs[[3L]], th, FALSE)$value
    for (da in d_args) {
      tag <- paste0("[deforest(", g_label(da), "), ", cs[[1L]], ", ", th, " thread",
                    if (th > 1L) "s", "] ")
      fd <- cap(do.call(ns_method(FRF, "deforest", fv), c(list(fv), da)))
      rd <- cap(do.call(ns_method(RR, "deforest", rv), c(list(rv), da)))
      no_call <- function(r) {
        if (!is_err(r)) r$value <- strip_calls(r$value)
        r
      }
      same(no_call(fd), no_call(rd), paste0(tag, "result"))
      if (is_err(fd) || is_err(rd)) next
      same(ns_print(FRF, fd$value), ns_print(RR, rd$value), paste0(tag, "print"))
      for (p in list(list(), list(newdata = "X10"))) {
        same(g_pred(FRF, fd$value, p, th), g_pred(RR, rd$value, p, th),
             paste0(tag, "predict(", g_label(p), ")"))
      }
    }
  }
}

cat("grf-style fitters:", length(g_cases), "cases\n")

## ==== introspection, tree plots, importance p-values and ranger's wrappers ====
## get_forest_weights(), get_tree(), get_leaf_node(), split_frequencies(),
## variable_importance(), treeInfo(), getTerminalNodeIDs(), deforest(), merge_forests(),
## export_graphviz() and the tree plots, applied by each package to its own fit (grown at 1
## and at 4 threads; the roadrunner fit also after a saveRDS() round trip). Plots are drawn
## on a null device and their returned layouts compared. Fits of the grf-style classes
## (quantile_frf, survival_frf, multi_regression_frf, ll_regression_frf, and the first forest
## of a boosted_regression_frf) are grown with frf and given to both packages. Then
## hshrink(), holdoutRF(), importance_pvalues() and csrf().
## Some of frf's messages name a fit class roadrunner does not have: "frf or <class> fit"
## is shortened to "frf fit" before comparing.
n_util0 <- n_cmp
grDevices::pdf(NULL)
norm_err <- function(r) {
  if (is.list(r) && is_err(r)) r$value$error <- sub(" or [a-z]+_frf fit", " fit", r$value$error)
  r
}
strip_v <- function(r) {
  if (is.list(r$value)) r$value$call <- NULL
  r
}
u_cl <- rep_len(1:20, n)
u_X <- X[1:12, ]
u_fits <- list(
  list("regression formula", list(formula = f_plain, data = dat, num.trees = 12), "dat"),
  list("NA factors", list(x = df_na, y = y_reg, num.trees = 12), "new_df"),
  list("classification NA factors", list(x = df_na, y = y3, num.trees = 12), "new_df"),
  list("probability", list(x = X_na, y = y2, probability = TRUE, num.trees = 12), "u_X"),
  list("node.stats", list(x = df, y = y_reg, node.stats = TRUE, num.trees = 12), "new_df"),
  list("honesty + clusters + CI groups",
       list(x = X, y = y_reg, honesty = TRUE, clusters = u_cl, ci.group.size = 2, replace = FALSE,
            sample.fraction = 0.5, num.trees = 12), "u_X"),
  list("honest clustered regression forest",
       list(x = X, y = y_reg, honesty = TRUE, tune.parameters = "all", tune.num.trees = 10,
            tune.num.reps = 12, tune.num.draws = 20, clusters = u_cl, num.trees = 12), "u_X"),
  list("importance corrected", list(x = X, y = y_reg, importance = "impurity_corrected",
                                    num.trees = 12), "u_X"),
  list("survival", list(x = X[, 1:3], y = y_surv, num.trees = 12), "u_X"),
  list("no stored data", list(x = X, y = y2, num.trees = 12, keep.data = FALSE), "u_X"),
  list("no forest", list(x = X, y = y_reg, num.trees = 12, write.forest = FALSE), "u_X")
)
## the tools applied to a fit; `fit2` is a second fit to merge with it
util_ops <- function(ns, fit, nd, th, fit2) {
  K <- fit$num.trees
  tr <- cap(ns$get_tree(fit, 1L))
  ti <- cap(ns$treeInfo(fit, 2L))
  out <- list(terminal = cap(ns$getTerminalNodeIDs(fit, nd)),
              weights_oob = cap(ns$get_forest_weights(fit, num.threads = th)),
              weights_new = cap(ns$get_forest_weights(fit, nd, num.threads = th)),
              tree1 = tr, treeK = cap(ns$get_tree(fit, K)), tree_bad = cap(ns$get_tree(fit, K + 1)),
              treeInfo = ti, treeInfo_bad = cap(ns$treeInfo(fit, K + 1)),
              split_freq = cap(ns$split_frequencies(fit, 3)),
              var_imp = cap(ns$variable_importance(fit)),
              var_imp_1 = cap(ns$variable_importance(fit, decay.exponent = 1, max.depth = 2)))
  if (!is_err(tr)) {
    out$tree_print <- capture.output(ns$print.frf_tree(tr$value))
    out$leaf_node <- cap(ns$get_leaf_node(tr$value, nd))
    out$leaf_rows <- cap(ns$get_leaf_node(tr$value, nd, node.id = FALSE))
    out$dot <- cap(ns$export_graphviz(tr$value))
    out$dot_na <- cap(ns$export_graphviz(tr$value, include.na.path = TRUE))
    out$plot <- cap(ns$plot.frf_tree(tr$value, main = "tree 1"))
  }
  if (!is_err(ti)) {
    out$dot_info <- cap(ns$export_graphviz(ti$value))
    out$plot_info <- cap(ns$plot_treeinfo(ti$value, include.na.path = TRUE))
  }
  cls <- class(fit)[1L]
  ## (only the classes whose deforest() method roadrunner has)
  dm <- if (exists(paste0("deforest.", cls), envir = RR, inherits = FALSE))
    get(paste0("deforest.", cls), envir = ns, inherits = FALSE)
  if (!is.null(dm)) {
    d <- strip_v(cap(dm(fit, c(1L, 3L))))
    out$deforest <- d
    out$deforest_bad <- cap(dm(fit, 0))
    out$deforest_all <- cap(dm(fit, seq_len(K), warn = FALSE))
    if (!is_err(d)) {
      ## print() dispatched from inside the namespace, since the method calls NextMethod()
      out$deforest_print <- capture.output(eval(quote(print(x)), list(x = d$value), ns))
      if (cls == "frf") out$deforest_predict <- cap(ns$predict.frf(d$value, nd, num.threads = th))
    }
  }
  out$merge <- strip_v(cap(ns$merge_forests(list(fit, fit2))))
  out$merge_no_oob <- strip_v(cap(ns$merge_forests(list(fit, fit2),
                                                   compute.oob.predictions = FALSE)))
  out$merge_bad <- cap(ns$merge_forests(c(fit, fit2)))
  lapply(out, norm_err)
}
same_ops <- function(a, b, tag) {
  same(names(a), names(b), paste0(tag, "tools run"))
  for (nm in intersect(names(a), names(b))) same(a[[nm]], b[[nm]], paste0(tag, nm))
}
for (cs in u_fits) {
  nd <- get(cs[[3L]])
  for (th in c(1L, 4L)) {
    tag <- paste0("[util: ", cs[[1L]], ", ", th, " thread", if (th > 1L) "s", "] ")
    a <- cs[[2L]]
    if (is.null(a$keep.data)) a$keep.data <- TRUE
    a$num.threads <- th
    a$seed <- 7L
    a2 <- replace(a, "seed", list(8L))
    ff <- cap(do.call(FRF$frf, a))$value
    rf <- cap(do.call(RR$frf, a))$value
    same(strip_call(ff), strip_call(rf), paste0(tag, "fit"))
    ff2 <- cap(do.call(FRF$frf, a2))$value
    rf2 <- cap(do.call(RR$frf, a2))$value
    fo <- util_ops(FRF, ff, nd, th, ff2)
    same_ops(fo, util_ops(RR, rf, nd, th, rf2), tag)
    saveRDS(rf, rds)
    same_ops(fo, util_ops(RR, readRDS(rds), nd, th, rf2), paste0(tag, "after saveRDS: "))
  }
}
## the grf-style classes, grown with frf
for (th in c(1L, 4L)) {
  grow <- function(seed) list(
    quantile_frf = FRF$quantile_frf(X, y_reg, num.trees = 12, seed = seed, num.threads = th),
    survival_frf = FRF$survival_frf(X, y_surv[, 1L], y_surv[, 2L], num.trees = 12, seed = seed,
                                    num.threads = th),
    multi_regression_frf = FRF$multi_regression_frf(X, cbind(y_reg, y01), num.trees = 12,
                                                    seed = seed, num.threads = th),
    ll_regression_frf = FRF$ll_regression_frf(X, y_reg, enable.ll.split = TRUE, num.trees = 12,
                                              seed = seed, num.threads = th),
    boosted_first_forest = FRF$boosted_regression_frf(
      X, y_reg, honesty = TRUE, tune.parameters = "all", seed = seed, clusters = u_cl,
      num.trees = 12, num.threads = th)$forests[[1L]])
  g1 <- grow(1L)
  g2 <- grow(2L)
  for (nm in names(g1)) {
    tag <- paste0("[util: ", nm, ", ", th, " thread", if (th > 1L) "s", "] ")
    same_ops(util_ops(FRF, g1[[nm]], u_X, th, g2[[nm]]), util_ops(RR, g1[[nm]], u_X, th, g2[[nm]]),
             tag)
  }
}
## objects that are not fits
for (nm in c("getTerminalNodeIDs", "get_forest_weights", "get_tree", "split_frequencies",
             "variable_importance", "treeInfo", "deforest.frf", "get_leaf_node",
             "export_graphviz", "plot.frf_tree", "plot_treeinfo")) {
  fa <- list(list(num.trees = 3), 1)
  same(norm_err(cap(do.call(FRF[[nm]], fa))), norm_err(cap(do.call(RR[[nm]], fa))),
       paste0("[util] ", nm, " of a non-fit"))
}
same(norm_err(cap(FRF$merge_forests(list(list())))), norm_err(cap(RR$merge_forests(list(list())))),
     "[util] merge_forests of a non-fit")
same(cap(FRF$variable_importance(lm(y ~ ., dat), decay.exponent = NA)),
     cap(RR$variable_importance(lm(y ~ ., dat), decay.exponent = NA)),
     "[util] variable_importance(decay.exponent = NA)")
## a grf forest is handed to grf's function of the same name
if (requireNamespace("grf", quietly = TRUE)) {
  g_rf <- grf::regression_forest(X[1:80, ], y_reg[1:80], num.trees = 20, seed = 1,
                                 num.threads = 1)
  same(cap(FRF$variable_importance(g_rf)), cap(RR$variable_importance(g_rf)),
       "[util] variable_importance of a grf forest")
  same(cap(FRF$split_frequencies(g_rf, max.depth = 2)), cap(RR$split_frequencies(g_rf, max.depth = 2)),
       "[util] split_frequencies of a grf forest")
  same(cap(FRF$get_tree(g_rf, 3)), cap(RR$get_tree(g_rf, 3)), "[util] get_tree of a grf forest")
  same(cap(FRF$get_forest_weights(g_rf, X[1:5, ])), cap(RR$get_forest_weights(g_rf, X[1:5, ])),
       "[util] get_forest_weights of a grf forest")
  same(cap(FRF$get_leaf_node(grf::get_tree(g_rf, 3), X[1:5, ])),
       cap(RR$get_leaf_node(grf::get_tree(g_rf, 3), X[1:5, ])), "[util] get_leaf_node of a grf tree")
}
## hshrink() (its once-per-session message included), holdoutRF(), importance_pvalues(),
## csrf()
for (th in c(1L, 4L)) {
  tag <- paste0("[util, ", th, " thread", if (th > 1L) "s", "] ")
  for (hc in list(list(list(x = X, y = y_reg), u_X),
                  list(list(x = df_na, y = y3, probability = TRUE), new_df),
                  list(list(x = X, y = y2), u_X), list(list(x = X, y = y_surv), u_X))) {
    a <- c(hc[[1L]], list(node.stats = TRUE, num.trees = 12, seed = 3L, num.threads = th))
    ff <- cap(do.call(FRF$frf, a))$value
    rf <- cap(do.call(RR$frf, a))$value
    for (lam in c(0, 4)) {
      lab <- paste0(tag, "hshrink(", lam, ") of ", ff$treetype, if (isTRUE(ff$probability)) " prob")
      fh <- strip_v(cap(FRF$hshrink(ff, lam)))
      rh <- strip_v(cap(RR$hshrink(rf, lam)))
      same(fh, rh, lab)
      if (!is_err(fh) && !is_err(rh))
        same(cap(FRF$predict.frf(fh$value, hc[[2L]], num.threads = th)),
             cap(RR$predict.frf(rh$value, hc[[2L]], num.threads = th)), paste0(lab, " predict"))
    }
    same(cap(FRF$hshrink(ff, -1)), cap(RR$hshrink(rf, -1)), paste0(tag, "hshrink(-1)"))
  }
  same(cap(FRF$hshrink(list(), 1)), cap(RR$hshrink(list(), 1)), paste0(tag, "hshrink(non-fit)"))
  strip_h <- function(r) {
    if (!is_err(r)) r$value$rf1$call <- r$value$rf2$call <- NULL
    r
  }
  d_noise <- data.frame(y = y3, X, noise = y_reg[sample.int(n)])
  hf <- strip_h(cap(FRF$holdoutRF(y ~ ., data = d_noise, num.trees = 12, seed = 5L, num.threads = th)))
  hr <- strip_h(cap(RR$holdoutRF(y ~ ., data = d_noise, num.trees = 12, seed = 5L, num.threads = th)))
  same(hf, hr, paste0(tag, "holdoutRF formula"))
  same(strip_h(cap(FRF$holdoutRF(x = X, y = y_reg, num.trees = 12, seed = 5L, num.threads = th))),
       strip_h(cap(RR$holdoutRF(x = X, y = y_reg, num.trees = 12, seed = 5L, num.threads = th))),
       paste0(tag, "holdoutRF x/y"))
  same(cap(FRF$holdoutRF(y ~ ., data = d_noise, replace = TRUE)),
       cap(RR$holdoutRF(y ~ ., data = d_noise, replace = TRUE)), paste0(tag, "holdoutRF replace"))
  same(cap(FRF$importance_pvalues(hf$value)), cap(RR$importance_pvalues(hr$value)),
       paste0(tag, "importance_pvalues janitza holdoutRF"))
  for (imp in c("impurity", "permutation", "impurity_corrected")) {
    a <- list(formula = y ~ ., data = d_noise, num.trees = 12, importance = imp, seed = 6L,
              num.threads = th)
    ff <- strip_call(cap(do.call(FRF$frf, a))$value)
    rf <- strip_call(cap(do.call(RR$frf, a))$value)
    same(cap(FRF$importance_pvalues(ff)), cap(RR$importance_pvalues(rf)),
         paste0(tag, "importance_pvalues janitza ", imp))
    same(cap(FRF$importance_pvalues(ff, "altmann", num.permutations = 3, formula = y ~ .,
                                    data = d_noise, num.threads = th)),
         cap(RR$importance_pvalues(rf, "altmann", num.permutations = 3, formula = y ~ .,
                                   data = d_noise, num.threads = th)),
         paste0(tag, "importance_pvalues altmann ", imp))
  }
  same(cap(FRF$importance_pvalues(ff, "altmann", formula = "y ~ .", data = d_noise, seed = 1)),
       cap(RR$importance_pvalues(rf, "altmann", formula = "y ~ .", data = d_noise, seed = 1)),
       paste0(tag, "importance_pvalues altmann with seed"))
  same(cap(FRF$importance_pvalues(hf$value, "altmann")), cap(RR$importance_pvalues(hr$value, "altmann")),
       paste0(tag, "importance_pvalues altmann holdoutRF"))
  same(cap(FRF$importance_pvalues(list())), cap(RR$importance_pvalues(list())),
       paste0(tag, "importance_pvalues non-fit"))
  for (cs in list(list(mpg ~ ., mtcars[1:25, ], mtcars[26:30, ]),
                  list(Species ~ ., iris[seq(1, 150, 2), ], iris[c(2, 60, 120), ]))) {
    p1 <- list(num.trees = 10, seed = 1L, num.threads = th)
    p2 <- list(num.trees = 5, seed = 2L, num.threads = th)
    same(cap(FRF$csrf(cs[[1L]], cs[[2L]], cs[[3L]], p1, p2, verbose = TRUE)),
         cap(RR$csrf(cs[[1L]], cs[[2L]], cs[[3L]], p1, p2, verbose = TRUE)),
         paste0(tag, "csrf ", deparse(cs[[1L]])))
  }
}
invisible(grDevices::dev.off())
cat("utilities:", n_cmp - n_util0, "comparisons\n")

if (length(fails)) {
  cat("PARITY FAILED:", length(fails), "of", n_cmp, "comparisons differ\n")
  cat(paste0("  ", fails), sep = "\n")
  quit(status = 1L)
}
cat("PARITY OK:", n_cmp, "comparisons identical\n")
