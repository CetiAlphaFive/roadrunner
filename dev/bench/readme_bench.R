## Speed and accuracy comparison for the README: every roadrunner fitter against the
## package it is usually compared with.
##
## Run from the package source directory:  Rscript dev/bench/readme_bench.R
## Needs the reference packages (earth, KRLS, penalizedLDA, mboost, dbarts, ranger, grf, rFerns,
## glmnet, rpart, MASS, survival, e1071, nnet, hal9001, catboost, xgboost, lightgbm, SuperLearner); a task whose
## reference is not installed is skipped and named at the end. RhpcBLASctl is needed to set
## the thread count of a threaded BLAS.
## Writes dev/bench/readme_bench.csv (one row per task, package and thread count) and
## dev/bench/readme_bench_session.txt (hardware, BLAS, compiler, package versions);
## dev/bench/readme_table.R turns the CSV into the README table and figure.
##
## TASKS=main runs only the tasks shown in the README: at most one classification and one
## regression task per learner, each against one named reference (`main_tasks` below).
##
## Simulated data, one seed. Each fit, and each prediction on the test rows, is timed
## REPS times (default 3) at each thread count; the CSV holds the median elapsed seconds.
## Calls that take less than half a second are repeated inside each timing and the
## time per call is reported. A threaded BLAS (OpenBLAS, MKL) is held to the same thread
## count as the column being timed, for both sides. A package without a thread argument
## is marked threaded = FALSE; it is timed at one thread, and at the higher counts too when
## the BLAS is threaded, since its matrix work can then use the extra threads.
## A run can be extended: with APPEND=1 the tasks named in TASKS replace their rows in OUT.
## Environment: REPS, THREADS (e.g. "1,4"), APPEND, SCALE (multiplies the row counts; use a
## small value for a quick trial), TASKS ("main" or comma-separated task names), OUT.
suppressPackageStartupMessages(library(roadrunner))

reps    <- as.integer(Sys.getenv("REPS", "3"))
threads <- as.integer(strsplit(Sys.getenv("THREADS", "1,4"), ",")[[1]])
scale   <- as.numeric(Sys.getenv("SCALE", "1"))
out_csv <- Sys.getenv("OUT", "dev/bench/readme_bench.csv")
nn <- function(n) max(200L, as.integer(round(n * scale)))
session_txt <- sub("\\.csv$", "_session.txt", out_csv)
have <- function(pkg) requireNamespace(pkg, quietly = TRUE)
ver <- function(pkg) if (pkg == "stats") as.character(getRversion()) else as.character(utils::packageVersion(pkg))
## BLAS threads: set to the column's thread count before each timing. blas_threads is
## FALSE for a BLAS that runs on one thread whatever it is told (R's reference BLAS).
set_blas <- function(th) if (have("RhpcBLASctl")) RhpcBLASctl::blas_set_num_threads(th)
blas_threads <- have("RhpcBLASctl") && {
  set_blas(max(threads))
  isTRUE(RhpcBLASctl::blas_get_num_procs() == max(threads)) && max(threads) > 1L
}
if (!have("RhpcBLASctl"))
  message("RhpcBLASctl is not installed: a threaded BLAS would run at its own default thread count.")
cat(R.version.string, "| roadrunner", ver("roadrunner"), "| reps", reps, "| threads",
    paste(threads, collapse = ","), "| scale", scale, "\n")

## ---- data --------------------------------------------------------------------
set.seed(2026)
gauss <- function(n, p) matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
lin_of <- function(x) x[, 1] + x[, 2] - x[, 3] + 0.5 * x[, 4] * x[, 5]
cls_of <- function(x) factor(as.integer(cut(lin_of(x) + rnorm(nrow(x)), c(-Inf, -0.7, 0.7, Inf))))
bin_of <- function(x) rbinom(nrow(x), 1, plogis(lin_of(x)))
reg_of <- function(x) lin_of(x) + sin(x[, 6]) + rnorm(nrow(x))
## Survival: proportional hazards in lin, independent censoring, follow-up ends at 10;
## times are recorded to 0.1 units, so there are at most 100 distinct times.
surv_of <- function(x) {
  t_event <- rexp(nrow(x), 0.2 * exp(0.5 * lin_of(x)))
  t_cens  <- rexp(nrow(x), 0.05)
  obs <- pmin(t_event, t_cens, 10)
  data.frame(time = ceiling(obs * 10) / 10, status = as.integer(t_event <= pmin(t_cens, 10)))
}
## Friedman's first benchmark function, uniform predictors.
unif <- function(n, p) matrix(runif(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
fried_of <- function(x) 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + 5 * x[, 5] + rnorm(nrow(x))
## Three classes that differ in the mean of the first 20 columns.
shift_x <- function(n, p, y) {
  x <- gauss(n, p)
  k <- seq_len(min(20L, p))
  x[y == 1L, k] <- x[y == 1L, k] + 0.5
  x[y == 3L, k] <- x[y == 3L, k] - 0.5
  x
}

n_big <- nn(20000L); n_test <- nn(20000L); n_surv <- nn(5000L); ntree <- 500L
## forests, ferns, tree: 20 Gaussian predictors
x <- gauss(n_big, 20L); xt <- gauss(n_test, 20L)
ycls <- cls_of(x); ycls_t <- cls_of(xt)
yreg <- reg_of(x); yreg_t <- reg_of(xt)
dcls <- data.frame(y = ycls, x); dcls_t <- data.frame(xt)
xs <- x[seq_len(n_surv), , drop = FALSE]
ds <- cbind(as.data.frame(xs), surv_of(xs)); ds_t <- cbind(as.data.frame(xt), surv_of(xt))
qs <- c(0.1, 0.5, 0.9)
## elastic net, discriminant analysis: 50 Gaussian predictors
x50 <- gauss(n_big, 50L); x50t <- gauss(n_test, 50L)
ybin <- bin_of(x50); ybin_t <- bin_of(x50t)
y50 <- cls_of(x50); y50_t <- cls_of(x50t)
foldid <- sample(rep(1:5, length.out = n_big))
## least squares and logistic regression: 200,000 rows
n_lm <- nn(200000L)
xl <- gauss(n_lm, 20L); dl <- data.frame(y = reg_of(xl), xl); dlb <- data.frame(yb = bin_of(xl), xl)
dl_t <- data.frame(xt); yb_t <- bin_of(xt)
## MARS and boosting
n_mars <- nn(10000L); xm <- unif(n_mars, 10L); ym <- fried_of(xm)
xm_t <- unif(n_test, 10L); ym_t <- fried_of(xm_t)
n_gam <- nn(5000L); xg <- xm[seq_len(n_gam), 1:6]; yg <- ym[seq_len(n_gam)]; dg <- data.frame(y = yg, xg)
xg_t <- xm_t[, 1:6]; dg_t <- data.frame(xg_t)
xb <- xm[seq_len(n_gam), ]                       # BART: the same rows, all 10 predictors
## kernel regularised least squares
n_k <- nn(1500L); n_kt <- nn(2000L); xk <- gauss(n_k, 5L); xk_t <- gauss(n_kt, 5L)
k_of <- function(x) sin(x[, 1]) + 0.5 * x[, 2]^2 + x[, 3] * x[, 4] + rnorm(nrow(x), 0, 0.5)
yk <- k_of(xk); yk_t <- k_of(xk_t)
## penalised discriminant analysis: 500 predictors
n_p <- nn(2000L); yp <- rep(1:3, length.out = n_p); xp <- shift_x(n_p, 500L, yp)
yp_t <- rep(1:3, length.out = n_test %/% 4L); xp_t <- shift_x(length(yp_t), 500L, yp_t)

## gradient boosting with categorical predictors: 10 Gaussian predictors and 4 factors
## with 8, 40, 200 and 1,000 levels
n_bt <- nn(20000L)
eff_bt <- lapply(c(8L, 40L, 200L, 1000L), function(k) rnorm(k, sd = 0.8))
tab_bt <- matrix(rnorm(8 * 40, sd = 0.7), 8)
cat_x <- function(n) {
  d <- as.data.frame(gauss(n, 10L))
  for (j in 1:4) {
    k <- length(eff_bt[[j]])
    d[[paste0("c", j)]] <- factor(sample(k, n, TRUE), levels = seq_len(k))
  }
  d
}
cat_f <- function(d) d$x1 + sin(2 * d$x2) + d$x3 * d$x4 + eff_bt[[1]][d$c1] + eff_bt[[2]][d$c2] +
  eff_bt[[3]][d$c3] + eff_bt[[4]][d$c4] + tab_bt[cbind(as.integer(d$c1), as.integer(d$c2))]
dbt <- cat_x(n_bt); dbt_t <- cat_x(n_test)
ybt <- cat_f(dbt) + rnorm(n_bt); ybt_t <- cat_f(dbt_t) + rnorm(n_test)
fbt <- cat_f(dbt); sbt <- function(f) (f - mean(fbt)) / sd(fbt) * 1.5
ybtb <- rbinom(n_bt, 1, plogis(sbt(fbt))); ybtb_t <- rbinom(n_test, 1, plogis(sbt(cat_f(dbt_t))))
cb_fit <- function(d, y, loss, th) {
  catboost::catboost.train(catboost::catboost.load_pool(d, label = y),
                           params = list(loss_function = loss, thread_count = th, random_seed = 1,
                                         logging_level = "Silent", allow_writing_files = FALSE))
}

## The comparisons below were added later; their data are drawn last so that the data of
## every earlier task stay the same.
## elastic net, continuous outcome: the 50 predictors and folds of the logistic task
yc50 <- reg_of(x50); yc50_t <- reg_of(x50t)
## XGBoost and LightGBM: the same number of trees, learning rate and depth as boosted_trees()
## (1,000 trees, its automatic rate, depth 6). Their own defaults are 100 trees, which is a
## different amount of work. Factors go in natively; the data set is built inside the timed call.
rate_num <- rate_cat <- rate_bin <- NULL
delayedAssign("rate_num", boosted_trees(x, yreg, seed = 1)$learning_rate)
delayedAssign("rate_cat", boosted_trees(dbt, ybt, seed = 1)$learning_rate)
delayedAssign("rate_bin", boosted_trees(dbt, factor(ybtb), seed = 1)$learning_rate)
xgb_fit <- function(d, y, objective, rate, th) {
  xgboost::xgb.train(params = xgboost::xgb.params(objective = objective, learning_rate = rate, max_depth = 6,
                                                  tree_method = "hist", nthread = th, seed = 1),
                     data = xgboost::xgb.DMatrix(d, label = y, nthread = th), nrounds = 1000L, verbose = 0)
}
xgb_pred <- function(m, d, th) predict(m, xgboost::xgb.DMatrix(d, nthread = th))
## LightGBM takes a numeric matrix: factor codes from 0, named as categorical.
lgb_x <- function(d) if (is.matrix(d)) d else {
  vapply(d, function(v) if (is.factor(v)) as.integer(v) - 1 else as.numeric(v), numeric(nrow(d)))
}
lgb_fit <- function(d, y, objective, rate, th) {
  cats <- if (is.data.frame(d)) names(d)[vapply(d, is.factor, NA)]
  pars <- list(objective = objective, learning_rate = rate, max_depth = 6L, num_leaves = 64L,
               num_threads = th, seed = 1L, verbosity = -1L)
  lightgbm::lgb.train(params = pars, nrounds = 1000L, verbose = -1L,
                      data = lightgbm::lgb.Dataset(lgb_x(d), label = y, categorical_feature = cats, params = pars))
}
lgb_pred <- function(m, d, th) predict(m, lgb_x(d), params = list(num_threads = th))
## meep() against SuperLearner: the same five folds and the same four learners at matching
## settings (MARS, least squares, lasso, forest), stacked by non-negative least squares.
n_sl <- nn(5000L); xsl <- x[seq_len(n_sl), , drop = FALSE]; ysl <- yreg[seq_len(n_sl)]
dsl <- data.frame(xsl); dsl_t <- data.frame(xt)
fold_sl <- sample(rep(1:5, length.out = n_sl))
nk_sl <- 41L                                      # both MARS fits: at most 41 terms going forward
sl_env <- function(th, mtry = 4L, node = 5L) {
  e <- new.env(parent = if (have("SuperLearner")) asNamespace("SuperLearner") else globalenv())
  e$SL.lasso5 <- function(...) SuperLearner::SL.glmnet(..., alpha = 1, nfolds = 5)
  e$SL.earth41 <- function(...) SuperLearner::SL.earth(..., nk = nk_sl)
  e$SL.forest <- function(Y, X, newX, family, ...) {
    binary <- family$family == "binomial"
    fit <- ranger::ranger(x = X, y = if (binary) factor(Y) else Y, num.trees = ntree, mtry = mtry, min.node.size = node,
                          probability = binary, num.threads = th, seed = 1)
    pr <- predict(fit, newX, num.threads = th)$predictions
    list(pred = if (binary) pr[, "1"] else pr,
         fit = structure(list(object = fit, verbose = FALSE), class = "SL.ranger"))
  }
  e
}

## Binary outcomes for the learners that had only a regression task, and the data of hal(),
## svm() and mlp(). Friedman's function, uniform predictors: P(y = 1) is logistic in the
## standardised signal.
fried_p <- function(x) plogis(1.5 * (10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 + 10 * x[, 4] + 5 * x[, 5] - 14.4) / 4.9)
ymb <- rbinom(n_mars, 1, fried_p(xm)); ymb_t <- rbinom(n_test, 1, fried_p(xm_t))
ygb <- ymb[seq_len(n_gam)]; dgb <- data.frame(y = factor(ygb), xg)
xsv <- xm[seq_len(n_gam), ]; ysv <- ym[seq_len(n_gam)]; ysvb <- factor(ymb[seq_len(n_gam)])
n_h <- nn(300L); xh <- xm[seq_len(n_h), 1:4]; yh <- ym[seq_len(n_h)]; yhb <- ymb[seq_len(n_h)]
xh_t <- xm_t[seq_len(nn(500L)), 1:4]; yh_t <- ym_t[seq_len(nrow(xh_t))]; yhb_t <- ymb_t[seq_len(nrow(xh_t))]
## meep(), binary outcome: the forest predictors of the continuous row
yslb <- bin_of(xsl); yslb_t <- bin_of(xt)
## neural nets: one hidden layer of 20 logistic units, 200 iterations of a quasi-Newton
## solver, the same weight penalty. nnet() does not scale its inputs, so it gets the
## standardised data that mlp() makes for itself.
net_units <- 20L; net_iter <- 200L; net_alpha <- 1
net_c <- colMeans(xsv); net_s <- apply(xsv, 2, sd); net_x <- function(x) scale(x, net_c, net_s)
net_ym <- mean(ysv); net_ys <- sd(ysv)
net_fit <- function(y, ...) {
  set.seed(1)
  nnet::nnet(net_x(xsv), y, size = net_units, maxit = net_iter, MaxNWts = 1e5, trace = FALSE, ...)
}

## ---- accuracy ----------------------------------------------------------------
err_of <- function(truth) function(pred) mean(as.character(pred) != as.character(truth))
mse_of <- function(truth) function(pred) mean((as.numeric(pred) - truth)^2)
brier <- function(prob) {
  prob <- prob[, levels(ycls_t), drop = FALSE]
  mean(rowSums((prob - outer(as.integer(ycls_t), seq_len(nlevels(ycls_t)), "=="))^2))
}
logloss <- function(p) {
  p <- pmin(pmax(as.numeric(p), 1e-12), 1 - 1e-12)
  -mean(ybin_t * log(p) + (1 - ybin_t) * log(1 - p))
}
logloss_bt <- function(p) {
  p <- pmin(pmax(as.numeric(p), 1e-12), 1 - 1e-12)
  -mean(ybtb_t * log(p) + (1 - ybtb_t) * log(1 - p))
}
logloss_of <- function(truth) function(p) {
  p <- pmin(pmax(as.numeric(p), 1e-12), 1 - 1e-12)
  -mean(truth * log(p) + (1 - truth) * log(1 - p))
}
pinball <- function(q) mean(sapply(seq_along(qs), function(j) {
  u <- yreg_t - q[, j]
  mean(pmax(qs[j] * u, (qs[j] - 1) * u))
}))
## C-index of the predicted restricted mean survival time (area under each predicted
## survival curve up to the last training event time), the same summary for every package.
cindex <- function(r) {
  s <- r[[1]]; times <- r[[2]]
  rmst <- times[1] + as.vector(s[, -ncol(s), drop = FALSE] %*% diff(times))
  survival::concordance(survival::Surv(ds_t$time, ds_t$status) ~ rmst)$concordance
}
top_class <- function(post) colnames(post)[max.col(post, ties.method = "first")]

## ---- tasks -------------------------------------------------------------------
## ours / ref: fit(th) returns a model, pred(m, th) returns what acc() scores.
## threaded = FALSE marks a side with no thread argument (timed at one thread only).
sf <- survival::Surv(time, status) ~ .
## mboost looks its base-learners up by name, so bbs has to be visible here.
if (have("mboost")) bbs <- mboost::bbs
gam_formula <- stats::as.formula(paste("y ~", paste(sprintf(
  "bbs(%s, knots = 20, degree = 3, differences = 2)", colnames(xg)), collapse = " + ")))
task <- function(fitter, ref, what, n, p, metric, ours, theirs, acc,
                 ours_threaded = TRUE, ref_threaded = FALSE) {
  list(fitter = fitter, ref = ref, what = what, n = n, p = p, metric = metric, ours = ours,
       theirs = theirs, acc = acc, ours_threaded = ours_threaded, ref_threaded = ref_threaded)
}
## The boosted_trees() side of the CatBoost, XGBoost and LightGBM rows: timed once per data
## set (same key), then paired with each reference.
bt_side <- function(key, d, y, dt) list(
  key = key,
  fit = function(th) boosted_trees(d, y, seed = 1, nthreads = th),
  pred = function(m, th) predict(m, dt, nthreads = th))
bt_num <- bt_side("num", x, yreg, xt)
bt_cat <- bt_side("cat", dbt, ybt, dbt_t)
bt_bin <- bt_side("bin", dbt, factor(ybtb), dbt_t)
tasks <- list(
  ares = task("ares()", "earth", "MARS regression, degree 2", n_mars, 10L, "MSE",
    list(fit = function(th) ares(xm, ym, degree = 2, nthreads = th),
         pred = function(m, th) predict(m, xm_t)),
    list(fit = function(th) earth::earth(xm, ym, degree = 2),
         pred = function(m, th) predict(m, xm_t)),
    mse_of(ym_t)),
  ares_bin = task("ares()", "earth", "MARS classification, degree 2", n_mars, 10L, "log loss",
    list(fit = function(th) ares(xm, ymb, degree = 2, family = "binomial", nthreads = th),
         pred = function(m, th) predict(m, xm_t)),
    list(fit = function(th) earth::earth(xm, ymb, degree = 2, glm = list(family = stats::binomial())),
         pred = function(m, th) predict(m, xm_t, type = "response")),
    logloss_of(ymb_t)),
  krls = task("krls()", "KRLS", "kernel regularised least squares, exact", n_k, 5L, "MSE",
    list(fit = function(th) krls(xk, yk, approx = "exact", nthreads = th, print.level = 0),
         pred = function(m, th) predict(m, xk_t)$fit),
    list(fit = function(th) KRLS::krls(xk, yk, approx = "none", print.level = 0),
         pred = function(m, th) predict(m, xk_t)$fit),
    mse_of(yk_t)),
  plda = task("plda()", "penalizedLDA", "penalised LDA, L1, K = 2", n_p, 500L, "misclassification",
    list(fit = function(th) plda(xp, yp, K = 2L, lambda = 0.1, nthreads = th),
         pred = function(m, th) predict(m, xp_t, type = "class")),
    list(fit = function(th) penalizedLDA::PenalizedLDA(xp, yp, lambda = 0.1, K = 2, type = "standard"),
         pred = function(m, th) predict(m, xp_t)$ypred[, 2]),
    err_of(yp_t)),
  ols = task("ols()", "stats", "least squares, formula", n_lm, 20L, "MSE",
    list(fit = function(th) ols(y ~ ., dl, nthreads = th),
         pred = function(m, th) predict(m, dl_t)),
    list(fit = function(th) stats::lm(y ~ ., dl),
         pred = function(m, th) predict(m, dl_t)),
    mse_of(yreg_t)),
  logreg = task("logreg()", "stats", "logistic regression, formula", n_lm, 20L, "misclassification",
    list(fit = function(th) logreg(yb ~ ., dlb, nthreads = th),
         pred = function(m, th) as.integer(predict(m, dl_t, type = "response") > 0.5)),
    list(fit = function(th) stats::glm(yb ~ ., dlb, family = stats::binomial()),
         pred = function(m, th) as.integer(predict(m, dl_t, type = "response") > 0.5)),
    err_of(yb_t)),
  bgam = task("bgam()", "mboost", "P-spline boosting, 200 steps", n_gam, 6L, "MSE",
    list(fit = function(th) bgam(xg, yg, mstop = 200, nu = 0.1, nknots = 20,
                                 degree = 3, dpen = 2, nthreads = th),
         pred = function(m, th) predict(m, xg_t)),
    list(fit = function(th) mboost::gamboost(gam_formula, data = dg, family = mboost::Gaussian(),
                                             control = mboost::boost_control(mstop = 200, nu = 0.1)),
         pred = function(m, th) predict(m, dg_t)[, 1]),
    mse_of(ym_t)),
  bgam_bin = task("bgam()", "mboost", "P-spline boosting, 200 steps, binary", n_gam, 6L, "log loss",
    list(fit = function(th) bgam(xg, ygb, family = "binomial", mstop = 200, nu = 0.1, nknots = 20,
                                 degree = 3, dpen = 2, nthreads = th),
         pred = function(m, th) predict(m, xg_t)),
    list(fit = function(th) mboost::gamboost(gam_formula, data = dgb, family = mboost::Binomial(),
                                             control = mboost::boost_control(mstop = 200, nu = 0.1)),
         pred = function(m, th) predict(m, dg_t, type = "response")[, 1]),
    logloss_of(ymb_t)),
  bart = task("bart()", "dbarts", "BART, 4 chains of 250 draws", n_gam, 10L, "MSE",
    list(fit = function(th) bart(xb, yg, n.chains = 4, n.samples = 250, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xm_t, nthreads = th)),
    list(fit = function(th) dbarts::bart(xb, yg, nchain = 4L, ndpost = 250L, nthread = th, keeptrees = TRUE,
                                         verbose = FALSE, seed = 1),
         pred = function(m, th) colMeans(predict(m, xm_t))),
    mse_of(ym_t), ref_threaded = TRUE),
  bart_bin = task("bart()", "dbarts", "BART, 4 chains of 250 draws, binary", n_gam, 10L, "log loss",
    list(fit = function(th) bart(xb, ygb, family = "binomial", n.chains = 4, n.samples = 250, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xm_t, nthreads = th)),
    list(fit = function(th) dbarts::bart(xb, ygb, nchain = 4L, ndpost = 250L, nthread = th, keeptrees = TRUE,
                                         verbose = FALSE, seed = 1),
         pred = function(m, th) colMeans(predict(m, xm_t))),
    logloss_of(ymb_t), ref_threaded = TRUE),
  `frf classification` = task("frf()", "ranger", "forest, classification", n_big, 20L, "misclassification",
    list(fit = function(th) frf(x = x, y = ycls, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    list(fit = function(th) ranger::ranger(x = x, y = ycls, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    err_of(ycls_t), ref_threaded = TRUE),
  `frf regression` = task("frf()", "ranger", "forest, regression", n_big, 20L, "MSE",
    list(fit = function(th) frf(x = x, y = yreg, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    list(fit = function(th) ranger::ranger(x = x, y = yreg, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    mse_of(yreg_t), ref_threaded = TRUE),
  `frf probability` = task("frf()", "ranger", "forest, class probabilities", n_big, 20L, "Brier score",
    list(fit = function(th) frf(x = x, y = ycls, probability = TRUE, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$probabilities),
    list(fit = function(th) ranger::ranger(x = x, y = ycls, probability = TRUE, num.trees = ntree, seed = 1,
                                           num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    brier, ref_threaded = TRUE),
  `frf survival` = task("frf()", "ranger", "forest, survival", n_surv, 20L, "C-index",
    list(fit = function(th) frf(sf, data = ds, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) {
           r <- predict(m, ds_t, num.threads = th)
           list(r$survival, r$unique.death.times)
         }),
    list(fit = function(th) ranger::ranger(sf, data = ds, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) {
           r <- predict(m, ds_t, num.threads = th)
           list(r$survival, r$unique.death.times)
         }),
    cindex, ref_threaded = TRUE),
  `frf honest regression` = task("frf()", "grf", "honest forest, regression", n_big, 20L, "MSE",
    list(fit = function(th) frf(x = x, y = yreg, num.trees = ntree, seed = 1, num.threads = th,
                                honesty = TRUE, replace = FALSE, sample.fraction = 0.5, mtry = 20L,
                                min.node.size = 5, alpha = 0.05, poisson.mtry = TRUE, ci.group.size = 2),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    list(fit = function(th) grf::regression_forest(x, yreg, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    mse_of(yreg_t), ref_threaded = TRUE),
  quantile_frf = task("quantile_frf()", "grf", "forest, quantiles", n_big, 20L, "pinball loss",
    list(fit = function(th) quantile_frf(x, yreg, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    list(fit = function(th) grf::quantile_forest(x, yreg, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    pinball, ref_threaded = TRUE),
  probability_frf = task("probability_frf()", "grf", "honest forest, class probabilities", n_big, 20L,
    "Brier score",
    list(fit = function(th) probability_frf(x, ycls, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    list(fit = function(th) grf::probability_forest(x, ycls, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) predict(m, xt, num.threads = th)$predictions),
    brier, ref_threaded = TRUE),
  survival_frf = task("survival_frf()", "grf", "honest forest, survival", n_surv, 20L, "C-index",
    list(fit = function(th) survival_frf(xs, ds$time, ds$status, num.trees = ntree, seed = 1, num.threads = th),
         pred = function(m, th) {
           r <- predict(m, xt, num.threads = th)
           list(r$predictions, r$failure.times)
         }),
    list(fit = function(th) grf::survival_forest(xs, ds$time, ds$status, num.trees = ntree, seed = 1,
                                                 num.threads = th),
         pred = function(m, th) {
           r <- predict(m, xt, num.threads = th)
           list(r$predictions, r$failure.times)
         }),
    cindex, ref_threaded = TRUE),
  boosted = task("boosted_trees()", "catboost", "boosted trees, 4 factors", n_bt, 14L, "MSE",
    bt_cat,
    list(fit = function(th) cb_fit(dbt, ybt, "RMSE", th),
         pred = function(m, th) catboost::catboost.predict(m, catboost::catboost.load_pool(dbt_t),
                                                           thread_count = th)),
    mse_of(ybt_t), ref_threaded = TRUE),
  boosted_bin = task("boosted_trees()", "catboost", "boosted trees, 4 factors, binary", n_bt, 14L, "log loss",
    bt_bin,
    list(fit = function(th) cb_fit(dbt, ybtb, "Logloss", th),
         pred = function(m, th) catboost::catboost.predict(m, catboost::catboost.load_pool(dbt_t),
                                                           prediction_type = "Probability",
                                                           thread_count = th)),
    logloss_bt, ref_threaded = TRUE),
  boosted_num_xgb = task("boosted_trees()", "xgboost", "boosted trees, numeric", n_big, 20L, "MSE",
    bt_num, list(fit = function(th) xgb_fit(x, yreg, "reg:squarederror", rate_num, th),
                 pred = function(m, th) xgb_pred(m, xt, th)),
    mse_of(yreg_t), ref_threaded = TRUE),
  boosted_num_lgb = task("boosted_trees()", "lightgbm", "boosted trees, numeric", n_big, 20L, "MSE",
    bt_num, list(fit = function(th) lgb_fit(x, yreg, "regression", rate_num, th),
                 pred = function(m, th) lgb_pred(m, xt, th)),
    mse_of(yreg_t), ref_threaded = TRUE),
  boosted_xgb = task("boosted_trees()", "xgboost", "boosted trees, 4 factors", n_bt, 14L, "MSE",
    bt_cat, list(fit = function(th) xgb_fit(dbt, ybt, "reg:squarederror", rate_cat, th),
                 pred = function(m, th) xgb_pred(m, dbt_t, th)),
    mse_of(ybt_t), ref_threaded = TRUE),
  boosted_lgb = task("boosted_trees()", "lightgbm", "boosted trees, 4 factors", n_bt, 14L, "MSE",
    bt_cat, list(fit = function(th) lgb_fit(dbt, ybt, "regression", rate_cat, th),
                 pred = function(m, th) lgb_pred(m, dbt_t, th)),
    mse_of(ybt_t), ref_threaded = TRUE),
  boosted_bin_xgb = task("boosted_trees()", "xgboost", "boosted trees, 4 factors, binary", n_bt, 14L, "log loss",
    bt_bin, list(fit = function(th) xgb_fit(dbt, ybtb, "binary:logistic", rate_bin, th),
                 pred = function(m, th) xgb_pred(m, dbt_t, th)),
    logloss_bt, ref_threaded = TRUE),
  boosted_bin_lgb = task("boosted_trees()", "lightgbm", "boosted trees, 4 factors, binary", n_bt, 14L, "log loss",
    bt_bin, list(fit = function(th) lgb_fit(dbt, ybtb, "binary", rate_bin, th),
                 pred = function(m, th) lgb_pred(m, dbt_t, th)),
    logloss_bt, ref_threaded = TRUE),
  ferns = task("ferns()", "rFerns", "random ferns, 500 of depth 5", n_big, 20L, "misclassification",
    list(fit = function(th) ferns(x = dcls[-1], y = ycls, ferns = 500L, depth = 5L, seed = 1L, nthreads = th),
         pred = function(m, th) predict(m, dcls_t)),
    list(fit = function(th) {
           set.seed(1)
           rFerns::rFerns(x = dcls[-1], y = ycls, ferns = 500L, depth = 5L, threads = th)
         },
         pred = function(m, th) predict(m, dcls_t)),
    err_of(ycls_t), ref_threaded = TRUE),
  enet = task("enet()", "glmnet", "elastic-net logistic, 5-fold CV", n_big, 50L, "log loss",
    list(fit = function(th) enet(x50, ybin, alpha = 0.5, foldid = foldid, nthreads = th),
         pred = function(m, th) predict(m, x50t, s = "lambda.min", type = "response")),
    list(fit = function(th) glmnet::cv.glmnet(x50, ybin, family = "binomial", alpha = 0.5, foldid = foldid),
         pred = function(m, th) predict(m, x50t, s = "lambda.min", type = "response")),
    logloss),
  enet_gaussian = task("enet()", "glmnet", "elastic-net least squares, 5-fold CV", n_big, 50L, "MSE",
    list(fit = function(th) enet(x50, yc50, family = "gaussian", alpha = 0.5, foldid = foldid, nthreads = th),
         pred = function(m, th) predict(m, x50t, s = "lambda.min", type = "response")),
    list(fit = function(th) glmnet::cv.glmnet(x50, yc50, family = "gaussian", alpha = 0.5, foldid = foldid),
         pred = function(m, th) predict(m, x50t, s = "lambda.min", type = "response")),
    mse_of(yc50_t)),
  hal = task("hal()", "hal9001", "highly adaptive lasso, 10-fold CV", n_h, 4L, "MSE",
    list(fit = function(th) hal(xh, yh, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xh_t)),
    list(fit = function(th) { set.seed(1); hal9001::fit_hal(xh, yh) },
         pred = function(m, th) predict(m, new_data = xh_t)),
    mse_of(yh_t)),
  hal_bin = task("hal()", "hal9001", "highly adaptive lasso, 10-fold CV, binary", n_h, 4L, "log loss",
    list(fit = function(th) hal(xh, yhb, family = "binomial", seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xh_t)),
    list(fit = function(th) { set.seed(1); hal9001::fit_hal(xh, yhb, family = "binomial") },
         pred = function(m, th) predict(m, new_data = xh_t)),
    logloss_of(yhb_t)),
  svm = task("svm()", "e1071", "support vector regression, Gaussian kernel", n_gam, 10L, "MSE",
    list(fit = function(th) svm(xsv, ysv, nthreads = th),
         pred = function(m, th) predict(m, xm_t)),
    list(fit = function(th) e1071::svm(xsv, ysv, cachesize = 256),
         pred = function(m, th) predict(m, xm_t)),
    mse_of(ym_t)),
  svm_bin = task("svm()", "e1071", "support vector classification, Gaussian kernel", n_gam, 10L, "misclassification",
    list(fit = function(th) svm(xsv, ysvb, nthreads = th),
         pred = function(m, th) predict(m, xm_t)),
    list(fit = function(th) e1071::svm(xsv, ysvb, cachesize = 256),
         pred = function(m, th) predict(m, xm_t)),
    err_of(ymb_t)),
  mlp = task("mlp()", "nnet", "neural net, 20 hidden units, regression", n_gam, 10L, "MSE",
    list(fit = function(th) mlp(xsv, ysv, hidden = net_units, activation = "logistic", solver = "lbfgs", alpha = net_alpha,
                                max_iter = net_iter, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xm_t, nthreads = th)),
    ## nnet minimises sum(e^2) + decay * sum(w^2), mlp (sum(e^2) + alpha * sum(w^2)) / (2 n)
    list(fit = function(th) net_fit((ysv - net_ym) / net_ys, linout = TRUE, decay = net_alpha),
         pred = function(m, th) predict(m, net_x(xm_t)) * net_ys + net_ym),
    mse_of(ym_t)),
  mlp_bin = task("mlp()", "nnet", "neural net, 20 hidden units, binary", n_gam, 10L, "log loss",
    list(fit = function(th) mlp(xsv, ysvb, hidden = net_units, activation = "logistic", solver = "lbfgs", alpha = net_alpha,
                                max_iter = net_iter, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xm_t, nthreads = th)),
    ## here mlp's loss is sum(log loss) + alpha / 2 * sum(w^2), hence half the decay
    list(fit = function(th) net_fit(ygb, entropy = TRUE, decay = net_alpha / 2),
         pred = function(m, th) predict(m, net_x(xm_t))),
    logloss_of(ymb_t)),
  cart = task("cart()", "rpart", "classification tree", n_big, 20L, "misclassification",
    list(fit = function(th) cart(y ~ ., dcls, nthreads = th),
         pred = function(m, th) predict(m, dcls_t, type = "class")),
    list(fit = function(th) rpart::rpart(y ~ ., dcls, method = "class", xval = 0, maxsurrogate = 0,
                                         maxcompete = 0),
         pred = function(m, th) predict(m, dcls_t, type = "class")),
    err_of(ycls_t)),
  lda = task("lda()", "MASS", "linear discriminant analysis", n_big, 50L, "misclassification",
    list(fit = function(th) lda(x50, y50, nthreads = th),
         pred = function(m, th) top_class(predict(m, x50t))),
    list(fit = function(th) MASS::lda(x50, y50),
         pred = function(m, th) predict(m, x50t)$class),
    err_of(y50_t)),
  qda = task("qda()", "MASS", "quadratic discriminant analysis", n_big, 50L, "misclassification",
    list(fit = function(th) qda(x50, y50, nthreads = th),
         pred = function(m, th) top_class(predict(m, x50t))),
    list(fit = function(th) MASS::qda(x50, y50),
         pred = function(m, th) predict(m, x50t)$class),
    err_of(y50_t)),
  meep = task("meep()", "SuperLearner", "stack of 4 learners, 5 folds", n_sl, 20L, "MSE",
    list(fit = function(th) meep(xsl, ysl, folds = fold_sl, learners = c("ares", "ols", "lasso", "frf"),
                                 tune = "none", final_fit = "eager", seed = 1, nthreads = th,
                                 ares_args = list(degree = 2, penalty = 3, nk = nk_sl),
                                 frf_args = list(num.trees = ntree, mtry = 4L, min.node.size = 5, num.threads = th)),
         pred = function(m, th) predict(m, xt)),
    list(fit = function(th) {
           set.seed(1)
           SuperLearner::SuperLearner(ysl, dsl, SL.library = c("SL.earth41", "SL.lm", "SL.lasso5", "SL.forest"),
                                      cvControl = list(V = 5L, validRows = unname(split(seq_len(n_sl), fold_sl))),
                                      env = sl_env(th))
         },
         pred = function(m, th) predict(m, dsl_t, onlySL = TRUE, num.threads = th)$pred),
    mse_of(yreg_t), ref_threaded = TRUE),
  ## The same stack with the binary versions of its learners: MARS and the forest with a
  ## binomial outcome, logistic regression for least squares, a logistic lasso.
  meep_bin = task("meep()", "SuperLearner", "stack of 4 learners, 5 folds, binary", n_sl, 20L, "log loss",
    list(fit = function(th) meep(xsl, yslb, family = "binomial", folds = fold_sl,
                                 learners = c("ares", "logreg", "lasso", "frf"),
                                 tune = "none", calibrate = "none", final_fit = "eager", seed = 1, nthreads = th,
                                 ares_args = list(degree = 2, penalty = 3, nk = nk_sl),
                                 frf_args = list(num.trees = ntree, mtry = 4L, min.node.size = 10, num.threads = th)),
         pred = function(m, th) predict(m, xt)),
    list(fit = function(th) {
           set.seed(1)
           SuperLearner::SuperLearner(yslb, dsl, family = stats::binomial(),
                                      SL.library = c("SL.earth41", "SL.glm", "SL.lasso5", "SL.forest"),
                                      cvControl = list(V = 5L, validRows = unname(split(seq_len(n_sl), fold_sl))),
                                      env = sl_env(th, node = 10L))
         },
         pred = function(m, th) predict(m, dsl_t, onlySL = TRUE, num.threads = th)$pred),
    logloss_of(yslb_t), ref_threaded = TRUE)
)
## The README's tasks: at most one classification and one regression task per learner.
main_tasks <- c("ares", "ares_bin", "krls", "plda", "ols", "logreg", "bgam", "bgam_bin", "bart", "bart_bin",
                "frf regression", "frf classification", "boosted", "boosted_bin", "ferns", "enet_gaussian", "enet",
                "hal", "hal_bin", "svm", "svm_bin", "mlp", "mlp_bin", "cart", "lda", "qda", "meep", "meep_bin")
only <- Sys.getenv("TASKS")
if (nzchar(only)) {
  only <- if (identical(only, "main")) intersect(names(tasks), main_tasks) else strsplit(only, ",")[[1]]
  if (length(bad <- setdiff(only, names(tasks)))) stop("unknown task(s): ", paste(bad, collapse = ", "))
  all_tasks <- names(tasks)
  tasks <- tasks[only]
} else all_tasks <- names(tasks)

## ---- timing ------------------------------------------------------------------
## Elapsed seconds per call; a call under half a second is repeated to fill about one.
time_call <- function(f) {
  t0 <- proc.time()[["elapsed"]]
  val <- f()
  one <- proc.time()[["elapsed"]] - t0
  if (one >= 0.5) return(list(s = one, val = val))
  k <- 1L
  repeat {
    k <- min(1000L, max(2L, as.integer(ceiling(1 / max(one, 1e-4)))))
    t0 <- proc.time()[["elapsed"]]
    for (i in seq_len(k)) f()
    tot <- proc.time()[["elapsed"]] - t0
    if (tot >= 0.3 || k >= 1000L) break
    one <- tot / k
  }
  list(s = tot / k, val = val)
}
time_one <- function(impl, th) {
  fit_s <- pred_s <- numeric(reps); first <- NULL
  for (r in seq_len(reps)) {
    gc(FALSE)
    a <- time_call(function() impl$fit(th)); m <- a$val
    b <- time_call(function() impl$pred(m, th))
    fit_s[r] <- a$s; pred_s[r] <- b$s
    if (r == 1L) first <- b$val
    rm(m, a, b); gc(FALSE)
  }
  list(fit = stats::median(fit_s), pred = stats::median(pred_s), pr = first)
}

rows <- list(); done <- list(); skipped <- character()
for (tn in names(tasks)) {
  tk <- tasks[[tn]]
  if (!have(tk$ref)) {
    cat(sprintf("%-22s skipped: package %s is not installed\n", tn, tk$ref))
    skipped <- c(skipped, sprintf("%s (%s)", tn, tk$ref))
    next
  }
  ours_pr <- list()
  for (who in c("ours", "theirs")) {
    threaded <- if (who == "ours") tk$ours_threaded else tk$ref_threaded
    pkg <- if (who == "ours") "roadrunner" else tk$ref
    for (th in if (threaded || blas_threads) threads else 1L) {
      key <- if (!is.null(tk[[who]]$key)) paste(tk[[who]]$key, th)
      res <- if (!is.null(key)) done[[key]]
      if (is.null(res)) {
        set_blas(th)
        res <- suppressWarnings(time_one(tk[[who]], th))
        if (!is.null(key)) done[[key]] <- res
      }
      acc <- tk$acc(res$pr)
      if (who == "ours") ours_pr[[as.character(th)]] <- res$pr
      rows[[length(rows) + 1L]] <- data.frame(
        task = tn, fitter = tk$fitter, what = tk$what, package = pkg, version = ver(pkg),
        n_train = tk$n, p = tk$p, threads = th, threaded = threaded, reps = reps,
        fit_s = signif(res$fit, 4), predict_s = signif(res$pred, 4),
        metric = tk$metric, value = signif(acc, 5))
      cat(sprintf("%-22s %-10s threads %d  fit %9.4fs  predict %8.4fs  %s %.4f\n",
                  tn, pkg, th, res$fit, res$pred, tk$metric, acc))
    }
  }
  if (length(ours_pr) > 1L)
    cat(sprintf("%-22s roadrunner predictions identical across thread counts: %s\n", tn,
                all(vapply(ours_pr[-1], identical, NA, ours_pr[[1]]))))
}
res <- do.call(rbind, rows)
if (Sys.getenv("APPEND") == "1" && file.exists(out_csv)) {
  old <- utils::read.csv(out_csv, stringsAsFactors = FALSE)
  res <- rbind(old[!old$task %in% res$task, ], res)
  res <- res[order(match(res$task, all_tasks)), ]
}
utils::write.csv(res, out_csv, row.names = FALSE)
cat("wrote", out_csv, "\n")

## ---- hardware and versions -----------------------------------------------------
proc_field <- function(file, field) {
  l <- if (file.exists(file)) grep(paste0("^", field), readLines(file, warn = FALSE), value = TRUE) else character()
  if (length(l)) trimws(sub("^[^:]*:", "", l[1])) else "unknown"
}
r_config <- function(v) paste(system2(file.path(R.home("bin"), "R"), c("CMD", "config", v), stdout = TRUE), collapse = " ")
cxx <- r_config("CXX17")
pkgs <- c("roadrunner", "Rcpp", "RcppArmadillo", "RcppParallel", "RhpcBLASctl",
          setdiff(unique(res$package), c("roadrunner", "stats")), "survival")
pkgs <- unique(pkgs[vapply(pkgs, have, NA)])
s_info <- utils::sessionInfo()
writeLines(c(
  paste("date:", format(Sys.Date())),
  paste("cpu:", proc_field("/proc/cpuinfo", "model name")),
  paste("logical cpus:", parallel::detectCores()),
  paste("memory:", proc_field("/proc/meminfo", "MemTotal")),
  paste("platform:", R.version$platform), paste("os:", s_info$running),
  paste("r:", R.version.string), paste("blas:", basename(s_info$BLAS)), paste("lapack:", basename(s_info$LAPACK)),
  paste("lapack version:", La_version()),
  paste("blas threads follow the thread column:", blas_threads),
  paste("compiler:", tryCatch(system(paste(cxx, "--version"), intern = TRUE)[1], error = function(e) cxx)),
  paste("c++ flags:", gsub("-f(debug|macro)-prefix-map=\\S+|-isystem \\S+", "", r_config("CXX17FLAGS"))),
  paste("thread counts:", paste(threads, collapse = ", ")), paste("repetitions:", reps),
  "packages:", paste0("  ", pkgs, " ", vapply(pkgs, ver, "")),
  paste("skipped, reference package not installed:", if (length(skipped)) paste(skipped, collapse = ", ") else "none")
), session_txt)
cat("wrote", session_txt, "\n")
if (length(skipped)) cat("skipped, reference package not installed:", paste(skipped, collapse = ", "), "\n")
