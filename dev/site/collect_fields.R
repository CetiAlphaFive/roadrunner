# Joins the results of run_fields.R into vignettes/learners/_fields.csv.
#   Rscript dev/site/collect_fields.R <folder with the results>
d <- do.call(rbind, lapply(list.files(commandArgs(TRUE)[1], "[.]csv$", full.names = TRUE), read.csv))
tab <- read.delim("dev/site/fields.tsv", quote = "", na.strings = character())
m <- do.call(rbind, lapply(split(d, paste(d$id, d$learner)), function(g) # a learner counts when all its splits worked
  if (anyNA(g$score) || nrow(g) < 3) NULL else data.frame(id = g$id[1], learner = g$learner[1], score = signif(mean(g$score), 4),
    null = signif(mean(g$null), 4), rows = g$rows[1], columns = g$columns[1])))
m <- merge(m, tab[c("id", "field", "source", "kind", "question")], by = "id")
m <- m[order(tolower(m$field), m$learner), ]
write.csv(m, "vignettes/learners/_fields.csv", row.names = FALSE)
cat(length(unique(m$id)), "datasets,", nrow(m), "results\n")
bad <- unique(d[is.na(d$score), c("id", "learner", "why")]); print(bad, row.names = FALSE, right = FALSE)
