## Rebuild stacks from the stored predictions of run.R and score them on the held-out rows.
## Loss: squared error against the true mean (simulated), against the response (real, continuous)
## or the Brier score (real, binary), each relative to predicting the mean. Writes results.csv.
suppressMessages(library(roadrunner)); ns <- asNamespace("roadrunner")
res <- lapply(list.files(Sys.getenv("OUT", "/tmp/meep-study"), "rds$", full.names = TRUE), readRDS)
mix <- function(P, w) { # as meep() does for a row without some learner's prediction
  k <- w > 0; Q <- P[, k, drop = FALSE]; M <- is.finite(Q); Q[!M] <- 0
  s <- drop(M %*% w[k]); ifelse(s > 0, drop(Q %*% w[k]) / s, NA)
}
loss <- function(r, L) {
  L <- intersect(L, colnames(r$Z)); Z <- r$Z[, L, drop = FALSE]
  w <- ns$.meep_combine(Z, r$y, "stack", NULL, NULL)
  q <- mix(r$P[, L, drop = FALSE], w)
  if (r$fam == "binomial") q <- ns$.meep_apply_calibrator(ns$.meep_isotonic_calibrator(mix(Z, w), r$y), q)
  if (!is.null(r$mt)) mean((q - r$mt)^2, na.rm = TRUE) / var(r$mt)
  else if (r$fam == "binomial") mean((q - r$yt)^2) / mean((mean(r$y) - r$yt)^2)
  else mean((q - r$yt)^2, na.rm = TRUE) / var(r$yt)
}
core <- c("enet", "ares", "bgam", "frf", "boosted_trees"); old <- c("ares", "krls", "ols", "logreg", "plda")
others <- setdiff(unique(unlist(lapply(res, function(r) colnames(r$Z)))), c(core, "hal", "krls"))
sets <- c(list(new = core, old = old, forest_boosting_enet = c("frf", "boosted_trees", "enet")),
          setNames(lapply(core, function(l) setdiff(core, l)), paste0("minus_", core)),
          setNames(lapply(c(others, "krls"), function(l) c(core, l)), paste0("plus_", c(others, "krls"))))
L <- sapply(sets, function(s) sapply(res, loss, s))
S <- sapply(sets, function(s) sapply(res, function(r) sum(r$tm[intersect(s, names(r$tm))])))
## the old default, and the new one with krls, only where krls was run
no_krls <- !sapply(res, function(r) "krls" %in% colnames(r$Z))
L[no_krls, c("old", "plus_krls")] <- S[no_krls, c("old", "plus_krls")] <- NA
id <- do.call(rbind, lapply(res, function(r)
  data.frame(task = r$g$nm, kind = r$g$kind, family = r$fam, rows = r$n, columns = r$p, seed = r$g$seed)))
colnames(S) <- paste0("seconds_", colnames(S))
write.csv(cbind(id, signif(L, 5), round(S[, c("seconds_new", "seconds_old", "seconds_plus_bart")], 2)),
          "results.csv", row.names = FALSE)
d <- log(L / L[, "new"]); task <- paste(id$task, id$family)
summ <- function(v) {  # geometric mean error ratio to the new default; tasks are the units
  u <- tapply(v, task, mean, na.rm = TRUE); u <- u[is.finite(u)]; se <- sd(u) / sqrt(length(u))
  c(ratio = exp(mean(u)), lo = exp(mean(u) - 1.96 * se), hi = exp(mean(u) + 1.96 * se), runs = sum(is.finite(v)))
}
print(round(t(apply(d, 2, summ)), 3))
cat("old more than 5% worse:", mean(d[, "old"] > log(1.05), na.rm = TRUE),
    " more than 5% better:", mean(d[, "old"] < -log(1.05), na.rm = TRUE), "\n")
grp <- paste(id$family, ifelse(id$rows > 600, "over 600 rows", "up to 600 rows"))
k <- !no_krls
print(aggregate(S[k, c("seconds_new", "seconds_old")], list(group = grp[k]), median))
