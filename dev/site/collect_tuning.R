# Results of run_tuning.R -> pkgdown/assets/learners/tuning.js (every search, for the interactive figure) and
# vignettes/learners/_tuning.csv (the counts in the text).   Rscript dev/site/collect_tuning.R <work folder>
L <- lapply(Sys.glob(file.path(commandArgs(TRUE)[1], "tr", "*.rds")), readRDS)
L <- Filter(function(r) !is.null(r$runs$gp) && is.finite(r$def) && is.finite(r$runs$gp$test), L)
ord <- c("boosted_trees", "frf", "bart", "ares", "krls", "svm", "mlp", "bgam", "enet", "cart", "plda", "ferns")
L <- L[order(match(vapply(L, `[[`, "", "l"), ord), vapply(L, `[[`, 1, "i"))]
short <- function(v) if (is.numeric(v)) signif(v, 3) else as.character(v)
rec <- lapply(L, function(r) {
  q <- r$runs$gp
  id <- strsplit(sub(" (reg|cls)$", "", r$name), "__")[[1]]
  done <- substr(ifelse(q$status == "dropped", "x", q$status), 1, 1)
  v <- replace(q$value, done != "d", Inf)
  # the search's own choice, which need not be the smallest loss (see ?rr_tune)
  hit <- Reduce(`&`, lapply(intersect(names(q$trials), names(q$best)), function(k)
    vapply(q$trials[[k]], function(z) isTRUE(all.equal(short(z), short(q$best[[k]][[1]]), tolerance = 1e-3)), NA)))
  b <- if (any(hit & done == "d")) which(hit & done == "d")[1] else which.min(v)
  list(l = r$l, d = id[2], pkg = id[1], cls = r$cls, n = r$ntrain, p = r$p,
       def = signif(r$def, 4), got = signif(q$test, 4),
       m = q$metric, sec = signif(q$sec, 2), b = b - 1, t = lapply(q$trials, short), v = signif(q$value, 4),
       s = paste(done, collapse = ""))
})
writeLines(paste0("window.RR_TUNING=", jsonlite::toJSON(rec, auto_unbox = TRUE, digits = NA, na = "null"), ";"),
           "pkgdown/assets/learners/tuning.js")
one <- function(r) data.frame(learner = r$l, dataset = r$d, package = r$pkg, classes = r$cls, rows = r$n,
                              columns = r$p, default = r$def, tuned = r$got, seconds = r$sec)
write.csv(do.call(rbind, lapply(rec, one)), "vignettes/learners/_tuning.csv", row.names = FALSE)
cat(length(rec), "searches\n")
