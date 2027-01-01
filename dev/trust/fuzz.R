# Random testing. Makes small data sets with awkward features (ties, constant
# and duplicated columns, more columns than rows, missing values, factors,
# huge or tiny units, lopsided classes), fits every learner to them and checks
# rules that must hold whatever the data are:
#
#   threads   a fit is bit for bit the same on 1 thread and on 4
#   again     fitting twice with the same seed gives the same predictions
#   rows      a row's prediction does not depend on the other rows asked for
#   finite    predictions are finite; probabilities lie in [0, 1] and add to 1
#   refit     `lm()` gives the same fit as `ols()` where the answer is unique
#
# A fit may refuse a data set with an error that names the learner. A crash, or
# an error from deeper down (an unhandled case), is a failure.
#
#   Rscript dev/trust/fuzz.R [seconds] [first seed] [learners, comma separated]
#
# A failure prints the seed: `Rscript dev/trust/fuzz.R 0 <seed> <learner>` runs
# that one data set again. Exits with status 1 when anything failed.
suppressMessages(library(roadrunner))
arg <- commandArgs(TRUE)
seconds <- if (length(arg) >= 1) as.numeric(arg[1]) else 60
first <- if (length(arg) >= 2) as.integer(arg[2]) else 1L

# ---- random data -----------------------------------------------------------------
one_of <- function(...) { z <- list(...); z[[sample.int(length(z), 1)]] }
chance <- function(p) runif(1) < p
make_data <- function() {
  n <- one_of(12L, 25L, 40L, 80L, 200L)
  p <- one_of(1L, 2L, 3L, 6L, 15L)
  x <- as.data.frame(lapply(seq_len(p), function(j) {
    z <- one_of(rnorm(n), rnorm(n), rexp(n)^3, sample(3L, n, TRUE), rbinom(n, 1, 0.1),
                round(rnorm(n), 1), seq_len(n) + 0)
    if (chance(0.1)) z <- z * one_of(1e-6, 1e6)
    if (chance(0.1)) z + 1e4 else z
  }))
  names(x) <- paste0("x", seq_len(p))
  if (p > 2 && chance(0.15)) x[[p]] <- x[[1]]
  if (chance(0.1)) x[[sample.int(p, 1)]] <- rep(1, n)
  if (chance(0.3)) x$g <- factor(sample(letters[seq_len(one_of(2L, 3L, 8L))], n, TRUE))
  if (chance(0.2)) for (j in seq_len(ncol(x))) if (chance(0.5)) x[sample.int(n, 1 + n %/% 10), j] <- NA
  s <- rowSums(vapply(seq_len(min(3, p)), function(j) {
    z <- x[[j]]; z[is.na(z)] <- 0; if (sd(z) > 0) as.numeric(scale(z)) else z * 0
  }, numeric(n)))
  list(x = x, n = n, s = s,
       reg = (s + rnorm(n)) * one_of(1, 1, 1e-5, 1e5) + one_of(0, 0, 1e3),
       bin = as.integer(s + rlogis(n) > one_of(0, 0, 2)),
       cls = factor(c("a", "b", "c")[1 + (s + rnorm(n) > -0.5) + (s + rnorm(n) > 0.8)]))
}

# ---- the learners: fit(x, y, threads, seed), a numeric matrix of predictions ------
num <- function(p) {
  if (is.list(p) && !is.data.frame(p)) p <- if (!is.null(p$fit)) p$fit else p$predictions
  if (is.factor(p)) p <- as.integer(p)
  unname(as.matrix(p))
}
pr <- function(type = NULL) function(f, x)
  num(if (is.null(type)) predict(f, x) else predict(f, x, type = type))
fitter <- function(name, kinds, ..., type = NULL, prob = character()) {
  fun <- get(name, asNamespace("roadrunner")); extra <- list(...)
  list(kinds = kinds, prob = prob, predict = pr(type), fit = function(x, y, threads, seed) {
    set.seed(seed)                       # for the folds of fitters without `seed`
    do.call(fun, c(list(x, y), extra, list(nthreads = threads)))
  })
}
learners <- list(
  ols = fitter("ols", "reg", singular.ok = TRUE),
  logreg = fitter("logreg", "bin", singular.ok = TRUE, type = "response", prob = "bin"),
  enet = fitter("enet", c("reg", "bin", "cls"), seed = 1L, nlambda = 20L, prob = c("bin", "cls")),
  ares = fitter("ares", "reg", degree = 2L),
  krls = fitter("krls", "reg"),
  bgam = fitter("bgam", "reg", mstop = 50L),
  hal = fitter("hal", "reg", max_degree = 1L, num_knots = 5L, nlambda = 10L, nfolds = 3L, seed = 1L),
  cart = fitter("cart", "cls", prob = "cls"),
  boosted_trees = fitter("boosted_trees", c("reg", "bin"), iterations = 20L, depth = 3L, seed = 1L),
  bart = fitter("bart", c("reg", "bin"), n.trees = 10L, n.samples = 20L, n.burn = 10L, seed = 1L),
  ferns = fitter("ferns", "cls", ferns = 50L, seed = 1L),
  lda = fitter("lda", "cls", prob = "cls"),
  qda = fitter("qda", "cls", prob = "cls"),
  plda = fitter("plda", "cls", lambda = 0.1, K = 1L),
  frf = list(kinds = c("reg", "cls"), prob = "cls",
             predict = function(f, x) {
               p <- predict(f, x)
               num(if (is.null(p$probabilities)) p$predictions else p$probabilities)
             },
             fit = function(x, y, threads, seed)
               frf(x = x, y = y, num.trees = 20, num.threads = threads, seed = seed,
                   probability = is.factor(y))))
if (length(arg) >= 3) learners <- learners[strsplit(arg[3], ",")[[1]]]

# ---- the rules ---------------------------------------------------------------------
refusal <- function(e, name) {           # an error written for the user
  m <- conditionMessage(e)
  grepl(paste0("^(", name, "|roadrunner|rr_|", name, "_fit_cpp|x |y |X |at least one column in X)"), m)
}
check_one <- function(name, seed) {
  L <- learners[[name]]
  set.seed(seed)
  d <- make_data()
  kind <- L$kinds[sample.int(length(L$kinds), 1)]
  y <- d[[kind]]
  fit <- function(threads) suppressWarnings(L$fit(d$x, y, threads, 1L))
  f1 <- tryCatch(fit(1L), error = identity)
  if (inherits(f1, "error"))
    return(if (refusal(f1, name)) "refused" else paste("unhandled error:", conditionMessage(f1)))
  bad <- NULL
  res <- tryCatch(suppressWarnings({
    p1 <- L$predict(f1, d$x)
    if (!identical(p1, L$predict(fit(1L), d$x))) bad <- c(bad, "again")
    if (!identical(p1, L$predict(fit(4L), d$x))) bad <- c(bad, "threads")
    i <- sample.int(d$n, 3)
    a <- p1[i, , drop = FALSE]; b <- L$predict(f1, d$x[i, , drop = FALSE])
    # Not to the last bit: the math library adds in another order for 3 rows than
    # for all, and huge coefficients that cancel (separated classes, a krls()
    # penalty near zero) magnify that. Measured against the largest prediction.
    if (max(abs(a - b)) > 1e-7 * max(abs(p1), 1e-300)) bad <- c(bad, "rows")
    if (!all(is.finite(p1))) bad <- c(bad, "finite")
    else if (kind %in% L$prob && (min(p1) < 0 || max(p1) > 1 + 1e-12 ||
             (ncol(p1) > 1 && max(abs(rowSums(p1) - 1)) > 1e-8))) bad <- c(bad, "probability")
    if (!anyNA(d$x) && name == "ols") {
      dd <- cbind(d$x, .y = y)
      X <- model.matrix(~ ., d$x)
      Z <- scale(X[, -1, drop = FALSE])
      if (ncol(X) < d$n && !anyNA(Z) && kappa(Z) < 1e6) {
        r <- fitted(lm(.y ~ ., dd))
        if (max(abs(r - p1)) > 1e-6 * max(sd(y), 1e-300)) bad <- c(bad, "refit")
      }
    }
    TRUE
  }), error = identity)
  if (inherits(res, "error")) bad <- c(bad, paste("predict error:", conditionMessage(res)))
  if (length(bad)) paste(bad, collapse = ", ") else "ok"
}

count <- matrix(0L, length(learners), 3, dimnames = list(names(learners), c("ok", "refused", "failed")))
t0 <- proc.time()[[3]]
seed <- first
repeat {
  for (name in names(learners)) {
    r <- check_one(name, seed)
    k <- if (r %in% c("ok", "refused")) r else "failed"
    count[name, k] <- count[name, k] + 1L
    if (k == "failed") cat(sprintf("seed %d %s: %s\n", seed, name, r))
  }
  seed <- seed + 1L
  if (proc.time()[[3]] - t0 >= seconds) break
}
print(count)
cat(sprintf("%d data sets, %d fits checked\n", seed - first, sum(count)))
if (any(count[, "failed"] > 0)) quit(status = 1)
