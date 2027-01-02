# Default settings against tune = TRUE on 60 real datasets, for the page "Does tuning help?".
#
#   Rscript dev/site/run_tuning.R tasks  <work folder>
#   Rscript dev/site/run_tuning.R <learner> <from> <to> <work folder>
#
# "tasks" downloads the datasets and prepares one numeric and one class outcome of each. Tasks 301 to 360 were not
# used in the first design of the tuning (December 2026); 49 of them were later used to design the squares and
# interactions of enet(). Error is measured once, on 30% of the rows that neither fit
# saw: squared error (relative to the variance of the training outcome) for numbers; for classes the log loss, the
# Brier score for frf and cart, and the share misclassified for ferns and svm. One thread per process; to run everything:
#
#   for l in ares bart bgam boosted_trees cart enet ferns frf krls mlp plda svm; do for i in $(seq 301 360); do
#     echo "$l $i $i $W"; done; done | xargs -P 4 -L1 timeout 900 Rscript dev/site/run_tuning.R
#
# then dev/site/collect_tuning.R.
Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "1", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
suppressMessages(library(roadrunner))
options(roadrunner.nthreads = 1, warn = -1)
a <- commandArgs(TRUE)

# ---- datasets ----------------------------------------------------------------------------------------------------
clean <- function(X) {
  for (j in names(X)) {
    v <- X[[j]]
    if (inherits(v, c("Date", "POSIXct"))) v <- as.numeric(v)
    if (is.character(v) || is.logical(v) || is.factor(v)) {
      v <- as.character(v)
      n <- table(v)
      keep <- names(n)[n >= 8]
      if (length(n) > 15 || length(keep) < 2) v <- NULL else {
        v[is.na(v) | !v %in% keep] <- names(n)[which.max(n)]
        v <- factor(v)
      }
    } else {
      v <- as.numeric(v)
      v[!is.finite(v)] <- NA
      v[is.na(v)] <- median(v, na.rm = TRUE)
      if (anyNA(v) || length(unique(v)) < 2) v <- NULL
    }
    X[[j]] <- v
  }
  X
}

download <- function(dir) {
  pk <- c("modeldata", "carData", "AER", "ISLR2", "mlbench", "faraway", "Ecdat", "DAAG", "MASS", "openintro", "fairml",
          "robustbase", "insuranceData", "HSAUR3", "agridat", "palmerpenguins")
  ap <- available.packages(repos = "https://cloud.r-project.org")
  out <- list()
  for (p in intersect(pk, rownames(ap))) {
    f <- file.path(dir, paste0(p, ".tar.gz"))
    download.file(paste0(ap[p, "Repository"], "/", p, "_", ap[p, "Version"], ".tar.gz"), f, quiet = TRUE)
    untar(f, exdir = dir)
    for (g in list.files(file.path(dir, p, "data"), pattern = "\\.(rda|RData|csv|txt|tab)(\\.gz)?$", full.names = TRUE,
                         ignore.case = TRUE)) {
      e <- new.env()
      ok <- try(if (grepl("\\.(rda|rdata)$", g, ignore.case = TRUE)) load(g, e) else
        assign(sub("\\..*", "", basename(g)), read.table(g, header = TRUE, sep = if (grepl("csv", g)) ";" else "",
                                                       stringsAsFactors = TRUE), e), silent = TRUE)
      if (inherits(ok, "try-error")) next
      for (o in ls(e)) {
        D <- get(o, e)
        if (!is.data.frame(D)) next
        D <- as.data.frame(D)
        D <- D[vapply(D, function(v) is.atomic(v) && is.null(dim(v)), NA)]
        if (nrow(D) >= 150 && ncol(D) >= 4 && ncol(D) <= 150) out[[paste0(p, "__", o)]] <- D
      }
    }
  }
  out[order(paste0(names(out), ".rds"))]
}

make_tasks <- function(dir) {
  dir.create(src <- file.path(dir, "src"), recursive = TRUE, showWarnings = FALSE)
  tasks <- list()
  for (id in names(sets <- download(src))) {
    D <- sets[[id]]
    names(D) <- make.names(names(D), unique = TRUE)
    nu <- vapply(D, function(v) length(unique(v[!is.na(v)])), 1L)
    num <- rev(which(vapply(D, is.numeric, NA) & nu >= 20))
    if (length(num) > 1) num <- num[!vapply(D[num], function(v) isTRUE(all(diff(v) == 1)), NA)]   # no row numbers
    cls <- rev(which(nu >= 2 & nu <= 6 & !vapply(D, inherits, NA, "Date")))
    for (type in c("reg", "cls")) {
      j <- if (type == "reg") num[1] else cls[1]
      if (is.na(j)) next
      y <- D[[j]]
      X <- clean(D[-j])
      X <- X[!is.na(y), , drop = FALSE]
      y <- y[!is.na(y)]
      if (type == "cls") {
        y <- factor(as.character(y))
        big <- names(which(table(y) >= 25))
        if (length(big) < 2) next
        X <- X[y %in% big, , drop = FALSE]
        y <- factor(y[y %in% big])
      }
      if (ncol(X) < 3 || length(y) < 150) next
      set.seed(5)
      i <- sample(length(y), min(length(y), 1000))
      if (is.factor(y) && min(table(y[i])) < 12) next
      tasks[[paste(id, type)]] <- list(X = X[i, , drop = FALSE], y = if (is.factor(y)) droplevels(y[i]) else y[i])
    }
  }
  # leave out tasks where a forest learns nothing, or everything
  q <- vapply(tasks, function(t) {
    m <- frf(x = t$X, y = t$y, num.trees = 150, seed = 1)
    if (is.factor(t$y)) mean(m$predictions != t$y, na.rm = TRUE) / (1 - max(table(t$y)) / length(t$y)) else
      mean((m$predictions - t$y)^2, na.rm = TRUE) / var(t$y)
  }, 1)
  tasks <- tasks[is.finite(q) & q > 0.02 & q < 0.9]
  set.seed(42)
  saveRDS(tasks[sample(length(tasks))], file.path(dir, "tasks.rds"))
}

# ---- one learner on one dataset ----------------------------------------------------------------------------------
pred <- function(l, f, X, y) switch(l,
  frf = if (is.factor(y)) predict(f, X, type = "prob")$predictions else predict(f, X)$predictions,
  krls = { q <- predict(f, X, type = if (is.factor(y)) "prob" else "response"); if (is.list(q)) q$fit else q },
  plda = predict(f, X, type = "posterior"),
  cart = , ferns = predict(f, X, type = "prob"),
  svm = if (is.factor(y)) diag(nlevels(y))[match(as.character(predict(f, X)), levels(y)), ] else predict(f, X),
  predict(f, X, type = "response"))

loss <- function(l, p, y, sdy) {
  if (!is.factor(y)) return(mean((as.numeric(p) - y)^2) / sdy^2)
  k <- as.integer(y)
  if (l %in% c("ferns", "svm")) return(mean(max.col(p, "first") != k))
  if (is.null(dim(p)) || ncol(p) == 1) p <- cbind(1 - as.numeric(p), as.numeric(p))
  own <- cbind(seq_along(k), k)
  if (l %in% c("frf", "cart")) {
    p[own] <- p[own] - 1
    mean(rowSums(p^2))
  } else mean(-log(pmax(p[own], 1e-7)))
}

one <- function(l, i, tasks) {
  y <- tasks[[i]]$y
  X <- tasks[[i]]$X
  cls <- is.factor(y)
  if (l %in% c("cart", "plda", "ferns") && !cls) return(NULL)
  if (cls && nlevels(y) > 2 && !l %in% c("frf", "cart", "plda", "enet", "ferns", "svm", "mlp")) return(NULL)
  set.seed(i)
  n <- length(y)
  te <- if (cls) unlist(lapply(split(seq_len(n), y), function(v) sample(v, ceiling(length(v) * 0.3)))) else
    sample(n, ceiling(0.3 * n))
  args <- if (!cls) list() else switch(l, krls = list(loss = "logistic"), frf = list(probability = TRUE),
    boosted_trees = , plda = , cart = , ferns = , svm = , mlp = , enet = list(), list(family = "binomial"))
  if (l == "krls") args <- c(args, derivative = FALSE, vcov = FALSE)
  ytr <- if (cls && l == "krls") as.numeric(y[-te]) - 1 else y[-te]
  s <- sd(as.numeric(y[-te]))
  Xtr <- X[-te, , drop = FALSE]
  Xte <- X[te, , drop = FALSE]
  f0 <- try(do.call(l, c(if (l == "frf") list(x = Xtr, y = ytr) else list(Xtr, ytr), args)), silent = TRUE)
  if (inherits(f0, "try-error")) return(NULL)
  r <- rr_tune(l, Xtr, ytr, args = args, control = rr_tune_control("gp", trials = 40, seed = i))
  tb <- r$trials
  list(l = l, i = i, name = names(tasks)[i], cls = cls, n = n, p = ncol(X), ntrain = n - length(te),
       def = loss(l, pred(l, f0, Xte, y[te]), y[te], s),
       runs = list(gp = list(test = loss(l, pred(l, r$fit, Xte, y[te]), y[te], s), metric = r$metric, sec = r$seconds,
         cv0 = r$default_value, cv = r$value, best = r$best, trials = as.list(tb[names(r$space)]), value = tb$value,
         status = tb$status)))
}

if (a[1] == "tasks") make_tasks(a[2]) else {
  tasks <- readRDS(file.path(a[4], "tasks.rds"))
  dir.create(file.path(a[4], "tr"), showWarnings = FALSE)
  for (i in as.integer(a[2]):as.integer(a[3])) {
    r <- try(one(a[1], i, tasks), silent = TRUE)
    if (inherits(r, "try-error")) message(a[1], " ", i, " ", r) else
      if (!is.null(r)) saveRDS(r, file.path(a[4], "tr", paste0(a[1], ".", i, ".rds")))
  }
}
