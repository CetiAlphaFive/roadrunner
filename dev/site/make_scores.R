# Turns the results of the two real-data tests (December 2026) into the files
# the website reads, pkgdown/assets/learners/scores-<learner>.js.
#
#   Rscript dev/site/make_scores.R <stress-test folder> <pr21-fixed-comparison.json>
#
# Round one: 56 datasets, one per field, roadrunner 0.0.0.9100.
# Round two: 1,633 datasets from 292 CRAN packages, 0.0.0.9101.
a <- commandArgs(TRUE)
one <- read.csv(file.path(a[1], "accuracy.csv")); sets <- read.csv(file.path(a[1], "datasets.csv"))
two <- jsonlite::fromJSON(a[2], simplifyVector = FALSE)

key <- c(ols = "ols", logreg = "logreg", lasso = "lasso", ares = "ares", krls = "krls", plda = "plda",
         bgam = "bgam", frf = "frf", ferns = "ferns", cart = "cart", bart = "bart", bt = "boosted_trees",
         lda = "lda", qda = "qda")
for (k in names(key)) {
  r2 <- lapply(Filter(function(r) !is.null(r$m[[k]]), two), function(r)
    list(r$d, r$k, r$n, r$p, r$t, r$m[[k]][[1]], r$m[[k]][[2]]))
  o <- merge(one[one$fitter == k & one$reference != "null" & one$outcome != "surv", ], sets, by = "dataset")
  r1 <- lapply(seq_len(nrow(o)), function(i) with(o[i, ], list(sub(".*::", "", source), sub("::.*", "", source),
    rows, columns, if (outcome.x %in% c("reg", "count")) "reg" else "cls", error_roadrunner, error_reference)))
  rows <- Filter(function(r) is.numeric(r[[6]]) && is.numeric(r[[7]]) && !anyNA(c(r[[6]], r[[7]])), c(r1, r2))
  js <- jsonlite::toJSON(list(rows = rows), auto_unbox = TRUE, digits = NA)
  writeLines(paste0("(window.RR_SCORES=window.RR_SCORES||{})[\"", key[[k]], "\"]=", js, ";"),
             paste0("pkgdown/assets/learners/scores-", key[[k]], ".js"))
  cat(k, length(rows), "\n")
}
