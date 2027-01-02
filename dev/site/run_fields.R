# Every learner on the 56 datasets of fields.tsv, with default settings.
#   Rscript dev/site/run_fields.R <out folder> [ids ...]
# Each learner is fitted on 75% of at most 1,500 rows and judged on the rest,
# for three random splits. A fit gets 60 seconds on one thread. Results go to
# <out folder>/<id>.csv; collect_fields.R joins them for the website. LEARNERS=meep,frf runs only those.
suppressMessages(library(roadrunner))
options(roadrunner.nthreads = 1, warn = -1); RcppParallel::setThreadOptions(1)
a <- commandArgs(TRUE); tab <- read.delim("dev/site/fields.tsv", quote = "", na.strings = character())

read_set <- function(r) {
  p <- strsplit(r$source, "::")[[1]]
  if (r$id == "federalist") {
    C <- HistData::Federalist_corpus; w <- xtabs(n ~ essay + word, HistData::Federalist_markers)
    return(data.frame(1000 * as.data.frame.matrix(w) / C$n_words, author = C$author)[C$author %in% c("Hamilton", "Madison", "Jay"), ])
  }
  e <- new.env(); suppressWarnings(data(list = p[2], package = p[1], envir = e))
  d <- if (length(ls(e))) get(ls(e)[1], e) else getExportedValue(p[1], p[2])
  if (r$id == "colon") d <- data.frame(t(scale(t(log10(d$X)))), Y = d$Y)
  if (r$id == "nci60") d <- data.frame(d$data, labs = d$labs)
  as.data.frame(d)
}
clean <- function(X, tr) { # as in the 2026 tests: medians, rare levels to the commonest, no factors with over 20 levels
  for (j in names(X)) { v <- X[[j]]
    if (inherits(v, c("Date", "POSIXct"))) v <- as.numeric(v)
    if (!is.numeric(v)) { v <- as.character(v); v[is.na(v)] <- "missing"; t <- table(v[tr]); k <- names(t)[t >= 5]
      if (length(t) > 20 || length(k) < 2) v <- NULL else { v[!v %in% k] <- names(t)[which.max(t)]; v <- factor(v) } }
    else { v <- as.numeric(v); v[!is.finite(v)] <- NA; v[is.na(v)] <- median(v[tr], na.rm = TRUE); if (anyNA(v) || length(unique(v[tr])) < 2) v <- NULL }
    X[[j]] <- v }
  X
}
lab <- function(P) colnames(P)[max.col(P, "first")]
learners <- function(A, B, XA, XB, y, s) { # matrices for most, data frames for those that take factors
  lin <- function(f, ...) f(A, y, seed = s, ...)
  if (inherits(y, "Surv")) { lp <- function(f) as.numeric(predict(f(A, y, family = "cox", seed = s), B, type = "link"))
    return(list(ridge = quote(lp(ridge)), lasso = quote(lp(lasso)), enet = quote(lp(enet)),
      frf = quote({ m <- survival_frf(XA, y[, 1], y[, 2], seed = s); -rowSums(predict(m, XB)$predictions) })) |> lapply(function(q) list(q, environment()))) }
  if (is.factor(y)) {
    z <- as.integer(y) - 1L; h <- function(p) levels(y)[1 + (as.numeric(p) > 0.5)]
    L <- list(ridge = quote(as.character(predict(lin(ridge), B, type = "class"))), lasso = quote(as.character(predict(lin(lasso), B, type = "class"))),
      enet = quote(as.character(predict(lin(enet), B, type = "class"))), cart = quote(as.character(predict(cart(XA, y), XB, type = "class"))),
      frf = quote(as.character(predict(frf(x = XA, y = y, seed = s), XB)$predictions)), ferns = quote(as.character(predict(ferns(XA, y, seed = s), XB))),
      svm = quote(as.character(predict(svm(A, y), B))), mlp = quote(as.character(predict(mlp(A, y, seed = s), B, type = "class"))),
      lda = quote(lab(predict(lda(A, y), B))), qda = quote(lab(predict(qda(A, y), B))), plda = quote({ set.seed(s); as.character(predict(plda(A, y), B)) }))
    if (nlevels(y) == 2) L <- c(L, list(logreg = quote(h(predict(logreg(A, z, singular.ok = TRUE), B, type = "response"))),
      ares = quote(h(predict(ares(A, z, family = "binomial"), B))), krls = quote(h(predict(krls(A, z, derivative = FALSE), B)$fit)),
      bgam = quote(h(predict(bgam(A, z, family = "binomial", seed.cv = s), B))), hal = quote(h(predict(hal(A, z, family = "binomial", seed = s), B))),
      bart = quote(h(predict(bart(XA, z, family = "binomial", seed = s), XB))), boosted_trees = quote(h(predict(boosted_trees(XA, z, loss_function = "Logloss", seed = s), XB))),
      meep = quote(h(predict(meep(as.data.frame(A), z, seed = s), as.data.frame(B), nuisance = "outcome")))))
  } else L <- list(ols = quote(predict(ols(A, y, singular.ok = TRUE), B)), ridge = quote(predict(lin(ridge), B)), lasso = quote(predict(lin(lasso), B)),
      enet = quote(predict(lin(enet), B)), ares = quote(predict(ares(A, y), B)), krls = quote(predict(krls(A, y, derivative = FALSE), B)$fit),
      bgam = quote(predict(bgam(A, y, seed.cv = s), B)), hal = quote(predict(hal(A, y, seed = s), B)),
      svm = quote(predict(svm(A, y), B)), mlp = quote(predict(mlp(A, y, seed = s), B)), frf = quote(predict(frf(x = XA, y = y, seed = s), XB)$predictions),
      bart = quote(predict(bart(XA, y, seed = s), XB)), boosted_trees = quote(predict(boosted_trees(XA, y, seed = s), XB)),
      meep = quote(predict(meep(as.data.frame(A), y, seed = s), as.data.frame(B), nuisance = "outcome")))
  lapply(L, function(q) list(q, environment()))
}
limited <- function(q) { # in a child process, so that a slow fit can be stopped
  j <- parallel::mcparallel({ v <- try(eval(q[[1]], q[[2]]), silent = TRUE); if (inherits(v, "try-error")) v else unname(c(if (is.list(v)) unlist(v) else v)) }, silent = TRUE)
  v <- parallel::mccollect(j, wait = FALSE, timeout = 60)
  if (is.null(v)) { tools::pskill(j$pid, 9); suppressWarnings(parallel::mccollect(j)); return(structure("took over 60 seconds", class = "try-error")) }
  parallel::mccollect(j); v[[1]]
}
for (id in if (length(a) > 1) a[-1] else tab$id) {
  r <- tab[tab$id == id, ]; d <- read_set(r); out <- NULL
  o <- strsplit(r$outcome, "|", fixed = TRUE)[[1]]
  y <- if (r$kind == "surv") survival::Surv(as.numeric(d[[o[1]]]), as.integer(if (grepl("==", o[2])) eval(parse(text = o[2]), d) else d[[o[2]]])) else if (r$outcome %in% names(d)) d[[r$outcome]] else eval(parse(text = r$outcome))
  if (r$kind == "cls") y <- as.character(y) else if (r$kind == "reg") y <- as.numeric(y)
  ok <- if (r$kind == "surv") !is.na(y) & y[, 1] > 0 else if (r$kind == "reg") is.finite(y) else !is.na(y) & y != "NA"
  X <- d[setdiff(names(d), c(strsplit(r$drop, ",")[[1]], o, sub(" *==.*", "", o)))]; names(X) <- make.names(names(X), unique = TRUE)
  if (r$kind == "cls") ok <- ok & y %in% names(which(table(y) >= 5))
  ok <- which(ok)
  for (s in 1:3) {
    set.seed(s); ix <- sample(ok, min(length(ok), 1500)); n <- length(ix); te <- ix[seq_len(max(2, floor(n / 4)))]; tr <- setdiff(ix, te)
    if (r$kind == "cls") { k <- names(which(table(y[tr]) >= 2)); te <- te[y[te] %in% k]; tr <- tr[y[tr] %in% k] }
    Z <- clean(X[c(tr, te), , drop = FALSE], seq_along(tr)); M <- model.matrix(~ ., Z)[, -1, drop = FALSE]
    i <- seq_along(tr); M <- M[, apply(M[i, , drop = FALSE], 2, function(v) length(unique(v)) > 1), drop = FALSE]
    yy <- if (r$kind == "cls") factor(y[tr], levels = sort(unique(y[tr]))) else y[tr]
    score <- function(p) if (r$kind == "surv") survival::concordance(y[te] ~ p, reverse = TRUE)$concordance else if (r$kind == "cls") mean(p != y[te]) else sqrt(mean((as.numeric(p) - y[te])^2) / mean((y[te] - mean(yy))^2))
    Q <- learners(M[i, , drop = FALSE], M[-i, , drop = FALSE], Z[i, , drop = FALSE], Z[-i, , drop = FALSE], yy, s)
    if (nzchar(Sys.getenv("LEARNERS"))) Q <- Q[intersect(names(Q), strsplit(Sys.getenv("LEARNERS"), ",")[[1]])]
    nul <- if (r$kind == "cls") mean(y[te] != names(which.max(table(y[tr])))) else if (r$kind == "surv") 0.5 else 1
    for (l in names(Q)) {
      if (s > 1 && !is.null(out) && any(out$learner == l & out$split == 1 & is.na(out$score))) next
      p <- limited(Q[[l]]); bad <- inherits(p, "try-error") || length(p) != length(te) || anyNA(p)
      out <- rbind(out, data.frame(id, learner = l, split = s, score = if (bad) NA else score(p), null = nul, rows = nrow(d), columns = ncol(X), train = length(tr), why = if (bad) gsub("\\s+", " ", substr(p[1], 1, 150)) else ""))
    }
  }
  write.csv(out, file.path(a[1], paste0(id, ".csv")), row.names = FALSE); cat(id, "\n")
}
