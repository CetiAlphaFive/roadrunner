## Writes inst/testdata/boosted-trees-reference.rds: predictions of CatBoost (the R
## package, 1.2.10) on a small problem with its random parts switched off, where
## boosted_trees() reproduces them. Run from the package source directory with the
## catboost package installed:  Rscript dev/boosted_trees/reference.R
suppressPackageStartupMessages(library(catboost))
set.seed(7)
n <- 400L
d <- as.data.frame(matrix(as.numeric(sample(0:9, n * 3L, TRUE)), n))
names(d) <- paste0("x", 1:3)
d$g <- factor(sample(c("u", "v", "w"), n, TRUE))
f0 <- d$x1 + 2 * (d$g == "u") - (d$x3 > 6) * d$x1 / 3
y <- f0 + rnorm(n)
yb <- rbinom(n, 1, plogis(f0 - 5))
args <- list(iterations = 15L, depth = 4L, learning_rate = 0.3, bootstrap_type = "No",
             random_strength = 0, one_hot_max_size = 3L)
fit <- function(label, loss) {
  m <- catboost.train(catboost.load_pool(d, label = label),
                      params = c(args, list(loss_function = loss, logging_level = "Silent",
                                            thread_count = 1L, allow_writing_files = FALSE)))
  as.numeric(catboost.predict(m, catboost.load_pool(d)))
}
## The same with categorical predictors encoded by target statistics: rows in their own
## order (has_time), combinations and the model-size penalty at their defaults.
set.seed(11)
m <- 1200L
dc <- data.frame(x1 = as.numeric(sample(0:9, m, TRUE)),
                 b = factor(sample(30, m, TRUE), levels = 1:30),
                 a = factor(sample(6, m, TRUE), levels = 1:6))
fc <- rnorm(30)[dc$b] + 0.3 * dc$x1 + (as.integer(dc$a) %% 2) * (as.integer(dc$b) %% 3)
yc <- fc + rnorm(m)
ycb <- rbinom(m, 1, plogis(fc - mean(fc)))
cargs <- list(iterations = 20L, depth = 4L, learning_rate = 0.3, bootstrap_type = "No",
              random_strength = 0, has_time = TRUE, max_ctr_complexity = 4L)
fitc <- function(label, loss) {
  mod <- catboost.train(catboost.load_pool(dc, label = label),
                        params = c(cargs, list(loss_function = loss, logging_level = "Silent",
                                               thread_count = 1L, allow_writing_files = FALSE)))
  as.numeric(catboost.predict(mod, catboost.load_pool(dc)))
}
## Ordered boosting on the first problem, rows in their own order.
oargs <- c(args, list(boosting_type = "Ordered", has_time = TRUE))
oargs$iterations <- 8L
oargs$depth <- 3L
fito <- function(label, loss) {
  m <- catboost.train(catboost.load_pool(d, label = label),
                      params = c(oargs, list(loss_function = loss, logging_level = "Silent",
                                             thread_count = 1L, allow_writing_files = FALSE)))
  as.numeric(catboost.predict(m, catboost.load_pool(d)))
}
saveRDS(list(d = d, y = y, yb = yb, args = args, rmse = fit(y, "RMSE"), logloss = fit(yb, "Logloss"),
             oargs = oargs, ormse = fito(y, "RMSE"), ologloss = fito(yb, "Logloss"),
             dc = dc, yc = yc, ycb = ycb, cargs = cargs, crmse = fitc(yc, "RMSE"),
             clogloss = fitc(ycb, "Logloss"),
             catboost = as.character(utils::packageVersion("catboost"))),
        "inst/testdata/boosted-trees-reference.rds", version = 2)
