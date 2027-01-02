# svm() against e1071 and mlp() against nnet on the real datasets of the second stress test (December 2026), for the
# figures "Benchmark against ..." of their pages.
#
#   Rscript dev/site/run_scores_svm_mlp.R get <file with ids, package__dataset> <work folder>
#   Rscript dev/site/run_scores_svm_mlp.R run <part> <parts> <work folder>      (one process per part)
#   Rscript dev/site/run_scores_svm_mlp.R collect <work folder>
#
# Splits and cleaning are those of the other learners' comparison: at most 1,300 rows, a quarter held out, at most 80
# columns, medians for missing numbers. svm() and e1071::svm() run at their defaults, which are the same. The nets have
# 20 logistic units, the same weight penalty and 200 iterations; nnet() gets standardised data, as mlp() makes for itself.
options(warn = -1, roadrunner.nthreads = 1)
a <- commandArgs(TRUE)

if (a[1] == "get") {
  ids <- readLines(a[2]); dir.create(d <- file.path(a[3], "data"), recursive = TRUE, showWarnings = FALSE)
  src <- file.path(a[3], "src"); dir.create(src, showWarnings = FALSE)
  ap <- available.packages(repos = "https://cloud.r-project.org")
  for (p in intersect(unique(sub("__.*", "", ids)), rownames(ap))) {
    f <- file.path(src, paste0(p, ".tar.gz")); want <- sub("^.*?__", "", ids[sub("__.*", "", ids) == p], perl = TRUE)
    if (inherits(try(download.file(paste0(ap[p, "Repository"], "/", p, "_", ap[p, "Version"], ".tar.gz"), f, quiet = TRUE)), "try-error")) next
    untar(f, exdir = src); dd <- file.path(src, p, "data")
    e <- new.env()
    for (g in list.files(dd, full.names = TRUE)) {
      n <- sub("\\..*", "", basename(g)); x <- tolower(sub("^[^.]*\\.", "", basename(g)))
      try(switch(sub("\\.(gz|bz2|xz)$", "", x), rda = , rdata = load(g, e), r = sys.source(g, e, chdir = TRUE),
        txt = , tab = assign(n, read.table(g, header = TRUE, as.is = FALSE), e), csv = assign(n, read.table(g, header = TRUE, sep = ";", as.is = FALSE), e)), silent = TRUE)
    }
    for (o in intersect(want, ls(e))) { D <- try(as.data.frame(get(o, e)), silent = TRUE)
      if (is.data.frame(D)) { D <- D[vapply(D, function(v) is.atomic(v) && is.null(dim(v)), NA)]; if (ncol(D) > 1) saveRDS(D, file.path(d, paste0(p, "__", o, ".rds"))) } }
    unlink(f); unlink(file.path(src, p), recursive = TRUE)
  }
  cat(length(list.files(d)), "of", length(ids), "datasets\n")
}

prep <- function(X, tr) {
  for (j in names(X)) {
    v <- X[[j]]
    if (inherits(v, c("Date", "POSIXct"))) v <- as.numeric(v)
    if (is.character(v) || is.logical(v)) v <- factor(v)
    if (is.factor(v)) {
      v <- factor(v, ordered = FALSE); t <- table(v[tr])
      if (sum(t > 0) > 20 || sum(t >= 5) < 2) v <- NULL else { k <- names(t)[t >= 5]; m <- names(t)[which.max(t)]; v <- as.character(v); v[!v %in% k] <- m; v <- factor(v) }
    } else {
      v <- as.numeric(v); v[!is.finite(v)] <- NA; v[is.na(v)] <- median(v[tr], na.rm = TRUE)
      if (anyNA(v) || length(unique(v[tr])) < 2) v <- NULL
    }
    X[[j]] <- v
  }
  X
}
timed <- function(e) { r <- try({ setTimeLimit(elapsed = 60, transient = TRUE); e }, silent = TRUE); setTimeLimit(); r }
one <- function(id, X, y, type) {
  set.seed(7); ix <- which(!is.na(y) & (if (is.numeric(y)) is.finite(y) else TRUE)); if (length(ix) < 30) return()
  ix <- if (length(ix) > 1300) sample(ix, 1300) else sample(ix)
  X <- X[ix, , drop = FALSE]; y <- y[ix]; n <- length(ix); te <- seq_len(floor(n * 0.25)); tr <- setdiff(seq_len(n), te)
  names(X) <- make.names(names(X), unique = TRUE); if (ncol(X) > 80) X <- X[, round(seq(1, ncol(X), length.out = 80))]
  X <- prep(X, tr); if (!ncol(X)) return()
  if (type == "cls") {
    y <- factor(as.character(y)); k <- names(which(table(y[tr]) >= 8)); if (length(k) < 2) return()
    s <- y %in% k; tr <- tr[s[tr]]; te <- te[s[te]]; y <- factor(y, levels = k)
  }
  if (length(te) < 5) return()
  M <- model.matrix(~ ., X)[, -1, drop = FALSE]; M <- M[, apply(M[tr, , drop = FALSE], 2, function(v) length(unique(v)) > 1), drop = FALSE]
  if (!ncol(M)) return()
  A <- M[tr, , drop = FALSE]; B <- M[te, , drop = FALSE]; ya <- y[tr]; yb <- y[te]; cls <- is.factor(y)
  err <- function(p) if (inherits(p, "try-error")) NA else if (cls) mean(as.character(p) != as.character(yb)) else sqrt(mean((as.numeric(p) - yb)^2)) / sqrt(mean((yb - mean(ya))^2))
  m <- colMeans(A); s <- apply(A, 2, sd); As <- scale(A, m, s); Bs <- scale(B, m, s); lv <- levels(ya)
  net <- function() { set.seed(1)
    f <- function(y, ...) nnet::nnet(As, y, size = 20, maxit = 200, MaxNWts = 1e5, trace = FALSE, ...)
    if (!cls) { sy <- sd(ya); as.numeric(predict(f((ya - mean(ya)) / sy, linout = TRUE, decay = 1), Bs)) * sy + mean(ya) }
    else if (length(lv) == 2) lv[1 + (predict(f(as.integer(ya) - 1L, entropy = TRUE, decay = 0.5), Bs) > 0.5)]
    else lv[max.col(predict(f(nnet::class.ind(ya), softmax = TRUE, decay = 0.5), Bs), "first")] }
  e_svm <- getFromNamespace("svm.default", "e1071")
  data.frame(id, type, n = length(tr), p = ncol(X),
    svm = err(timed(predict(roadrunner::svm(A, ya), B))), e1071 = err(timed(predict(e_svm(A, ya), B))),
    mlp = err(timed(predict(roadrunner::mlp(A, ya, hidden = 20, activation = "logistic", solver = "lbfgs", alpha = 1, seed = 1), B, type = if (cls) "class" else "response"))),
    nnet = err(timed(net())))
}
if (a[1] == "run") {
  RcppParallel::setThreadOptions(1); library(roadrunner)
  f <- list.files(file.path(a[4], "data"), full.names = TRUE); f <- f[seq_along(f) %% as.integer(a[3]) == as.integer(a[2]) %% as.integer(a[3])]; out <- list()
  for (g in f) {
    D <- readRDS(g); id <- sub("\\.rds$", "", basename(g)); nu <- vapply(D, function(v) length(unique(v[!is.na(v)])), 1L)
    r <- rev(which(vapply(D, is.numeric, NA) & nu >= 10)); if (length(r) > 1) r <- r[!vapply(D[r], function(v) isTRUE(all(diff(v) == 1)), NA)]
    k <- rev(which(nu >= 2 & nu <= 8 & !vapply(D, inherits, NA, "Date")))
    if (length(r)) out[[length(out) + 1]] <- try(one(id, D[-r[1]], as.numeric(D[[r[1]]]), "reg"), silent = TRUE)
    if (length(k)) out[[length(out) + 1]] <- try(one(id, D[-k[1]], D[[k[1]]], "cls"), silent = TRUE)
  }
  bad <- vapply(out, inherits, NA, "try-error"); if (any(bad)) print(table(unlist(out[bad])))
  write.csv(do.call(rbind, out[!bad]), file.path(a[4], paste0("part", a[2], ".csv")), row.names = FALSE)
}
if (a[1] == "collect") {
  d <- do.call(rbind, lapply(list.files(a[2], "^part.*csv$", full.names = TRUE), read.csv)); d <- d[order(tolower(d$id), d$type), ]
  for (l in list(c("svm", "e1071"), c("mlp", "nnet"))) {
    g <- d[is.finite(d[[l[1]]]) & is.finite(d[[l[2]]]), ]
    rows <- lapply(seq_len(nrow(g)), function(i) with(g[i, ], list(sub("^.*?__", "", id, perl = TRUE), sub("__.*", "", id), n, p, type, signif(get(l[1]), 4), signif(get(l[2]), 4))))
    writeLines(paste0("(window.RR_SCORES=window.RR_SCORES||{})[\"", l[1], "\"]=", jsonlite::toJSON(list(rows = rows), auto_unbox = TRUE, digits = NA), ";"),
               paste0("pkgdown/assets/learners/scores-", l[1], ".js"))
    q <- pmax(g[[l[1]]], 1e-4) / pmax(g[[l[2]]], 1e-4)
    cat(l, nrow(g), "better", sum(q < 0.95), "worse", sum(q > 1.05), "failed", sum(is.na(d[[l[1]]])), sum(is.na(d[[l[2]]])), "\n")
  }
}
