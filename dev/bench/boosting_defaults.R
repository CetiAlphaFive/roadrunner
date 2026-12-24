## XGBoost and LightGBM at their own defaults (100 trees), on the boosting data of
## readme_bench.R, whose rows give them 1,000 trees to match boosted_trees() and CatBoost.
##
## Run from the package source directory:  Rscript dev/bench/boosting_defaults.R
## Prints the median fit seconds of three runs and the held-out error, at the thread
## counts in THREADS (default 1,4).
src <- readLines("dev/bench/readme_bench.R")
i <- grep("^## ---- tasks", src)[1]   # data and helper functions only
eval(parse(text = src[seq_len(i - 1)]))
med <- function(f) { t <- numeric(3); for (k in 1:3) t[k] <- system.time(m <<- f())[["elapsed"]]; median(t) }
xd <- function(d, y, o, th) xgboost::xgb.train(xgboost::xgb.params(objective = o, nthread = th, seed = 1),
  xgboost::xgb.DMatrix(d, label = y, nthread = th), nrounds = 100L, verbose = 0)
ld <- function(d, y, o, th) { cats <- if (is.data.frame(d)) names(d)[vapply(d, is.factor, NA)]
  p <- list(objective = o, num_threads = th, seed = 1L, verbosity = -1L)
  lightgbm::lgb.train(p, lightgbm::lgb.Dataset(lgb_x(d), label = y, categorical_feature = cats, params = p), nrounds = 100L, verbose = -1L) }
sets <- list(num = list(x, yreg, xt, "reg:squarederror", "regression", mse_of(yreg_t)),
             cat = list(dbt, ybt, dbt_t, "reg:squarederror", "regression", mse_of(ybt_t)),
             bin = list(dbt, ybtb, dbt_t, "binary:logistic", "binary", logloss_bt))
for (n in names(sets)) { s <- sets[[n]]; for (th in threads) {
  a <- med(function() xd(s[[1]], s[[2]], s[[4]], th)); cat(n, "xgboost default", th, a, s[[6]](xgb_pred(m, s[[3]], th)), "\n")
  a <- med(function() ld(s[[1]], s[[2]], s[[5]], th)); cat(n, "lightgbm default", th, a, s[[6]](lgb_pred(m, s[[3]], th)), "\n") } }
