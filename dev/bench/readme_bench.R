## Speed and accuracy comparison for the README: every roadrunner fitter against the
## package it is usually compared with.
##
## Run from the package source directory:  Rscript dev/bench/readme_bench.R
## Needs the reference packages (earth, KRLS, penalizedLDA, mboost, dbarts, ranger, grf, rFerns,
## glmnet, rpart, MASS, survival, catboost); a task whose reference is not installed is skipped.
## Writes dev/bench/readme_bench.csv (one row per task, package and thread count);
## dev/bench/readme_table.R turns it into the README table and figure.
##
## Simulated data, one seed. Each fit, and each prediction on the test rows, is timed
## REPS times (default 3) at each thread count; the CSV holds the median elapsed seconds.
## Calls that take less than half a second are repeated inside each timing and the
## time per call is reported. A package without a thread argument is timed once and
## its row is marked threads = 1.
## Environment: REPS, THREADS (e.g. "1,8"), SCALE (multiplies the row counts; use a
## small value for a quick trial), TASKS (comma-separated task names), OUT.
suppressPackageStartupMessages(library(roadrunner))

reps    <- as.integer(Sys.getenv("REPS", "3"))
threads <- as.integer(strsplit(Sys.getenv("THREADS", "1,8"), ",")[[1]])
scale   <- as.numeric(Sys.getenv("SCALE", "1"))
out_csv <- Sys.getenv("OUT", "dev/bench/readme_bench.csv")
nn <- function(n) max(200L, as.integer(round(n * scale)))
have <- function(pkg) requireNamespace(pkg, quietly = TRUE)
ver <- function(pkg) if (pkg == "stats") as.character(getRversion()) else as.character(utils::packageVersion(pkg))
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
tasks <- list(
  ares = task("ares()", "earth", "MARS regression, degree 2", n_mars, 10L, "MSE",
    list(fit = function(th) ares(xm, ym, degree = 2, nthreads = th),
         pred = function(m, th) predict(m, xm_t)),
    list(fit = function(th) earth::earth(xm, ym, degree = 2),
         pred = function(m, th) predict(m, xm_t)),
    mse_of(ym_t)),
  krls = task("krls()", "KRLS", "kernel regularised least squares, exact", n_k, 5L, "MSE",
    list(fit = function(th) krls(xk, yk, approx = "exact", nthreads = th, print.level = 0),
         pred = function(m, th) predict(m, xk_t)$fit),
    list(fit = function(th) KRLS::krls(xk, yk, approx = "none", print.level = 0),
         pred = function(m, th) predict(m, xk_t)$fit),
    mse_of(yk_t)),
  plda = task("plda()", "penalizedLDA", "penalised LDA, L1, K = 2", n_p, 500L, "misclassification",
    list(fit = function(th) plda(xp, yp, K = 2L, lambda = 0.1, autotune = FALSE, nthreads = th),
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
    list(fit = function(th) bgam(xg, yg, autotune = FALSE, mstop = 200, nu = 0.1, nknots = 20,
                                 degree = 3, dpen = 2, nthreads = th),
         pred = function(m, th) predict(m, xg_t)),
    list(fit = function(th) mboost::gamboost(gam_formula, data = dg, family = mboost::Gaussian(),
                                             control = mboost::boost_control(mstop = 200, nu = 0.1)),
         pred = function(m, th) predict(m, dg_t)[, 1]),
    mse_of(ym_t)),
  bart = task("bart()", "dbarts", "BART, 4 chains of 250 draws", n_gam, 10L, "MSE",
    list(fit = function(th) bart(xb, yg, n.chains = 4, n.samples = 250, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, xm_t, nthreads = th)),
    list(fit = function(th) dbarts::bart(xb, yg, nchain = 4L, ndpost = 250L, nthread = th, keeptrees = TRUE,
                                         verbose = FALSE, seed = 1),
         pred = function(m, th) colMeans(predict(m, xm_t))),
    mse_of(ym_t), ref_threaded = TRUE),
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
    list(fit = function(th) boosted_trees(dbt, ybt, seed = 1, nthreads = th),
         pred = function(m, th) predict(m, dbt_t, nthreads = th)),
    list(fit = function(th) cb_fit(dbt, ybt, "RMSE", th),
         pred = function(m, th) catboost::catboost.predict(m, catboost::catboost.load_pool(dbt_t),
                                                           thread_count = th)),
    mse_of(ybt_t), ref_threaded = TRUE),
  boosted_bin = task("boosted_trees()", "catboost", "boosted trees, 4 factors, binary", n_bt, 14L, "log loss",
    list(fit = function(th) boosted_trees(dbt, factor(ybtb), seed = 1, nthreads = th),
         pred = function(m, th) predict(m, dbt_t, nthreads = th)),
    list(fit = function(th) cb_fit(dbt, ybtb, "Logloss", th),
         pred = function(m, th) catboost::catboost.predict(m, catboost::catboost.load_pool(dbt_t),
                                                           prediction_type = "Probability",
                                                           thread_count = th)),
    function(p) {
      p <- pmin(pmax(as.numeric(p), 1e-12), 1 - 1e-12)
      -mean(ybtb_t * log(p) + (1 - ybtb_t) * log(1 - p))
    }, ref_threaded = TRUE),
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
    err_of(y50_t))
)
only <- Sys.getenv("TASKS")
if (nzchar(only)) tasks <- tasks[strsplit(only, ",")[[1]]]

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

rows <- list()
for (tn in names(tasks)) {
  tk <- tasks[[tn]]
  if (!have(tk$ref)) {
    cat(sprintf("%-22s skipped: package %s is not installed\n", tn, tk$ref))
    next
  }
  ours_pr <- list()
  for (who in c("ours", "theirs")) {
    threaded <- if (who == "ours") tk$ours_threaded else tk$ref_threaded
    pkg <- if (who == "ours") "roadrunner" else tk$ref
    for (th in if (threaded) threads else 1L) {
      res <- suppressWarnings(time_one(tk[[who]], th))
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
utils::write.csv(res, out_csv, row.names = FALSE)
cat("wrote", out_csv, "\n")
