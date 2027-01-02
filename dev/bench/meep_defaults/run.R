## One meep() call per learner and task, keeping its out-of-fold and test predictions, so that any
## stack can be rebuilt afterwards (analyse.R). Run from this folder:
##   OUT=/tmp/meep-study Rscript run.R          # every learner; about 10 minutes on 4 cores
##   OUT=/tmp/meep-study KRLS=1 Rscript run.R   # krls on the larger continuous tasks; 20 minutes
## krls is left out above 600 rows in the first pass and hal above 600 rows or 10 columns (slow).
source("tasks.R"); suppressMessages(library(roadrunner)); library(parallel)
out <- Sys.getenv("OUT", "/tmp/meep-study"); krls_pass <- nzchar(Sys.getenv("KRLS"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
grid <- rbind(expand.grid(kind = "sim", nm = names(sims), fam = c("gaussian", "binomial"), n = c(300, 1500),
                          seed = 1:2, stringsAsFactors = FALSE),
              expand.grid(kind = "real", nm = names(real), fam = NA, n = NA, seed = 1:2, stringsAsFactors = FALSE))
all <- meep_learners(); all <- all[all$learner != "tabpfn", ]
one <- function(i) {
  s <- grid[i, ]
  f <- file.path(out, sprintf("%s_%s_%s_%s_%d.rds", s$kind, s$nm, s$fam, s$n, s$seed))
  r <- if (file.exists(f)) readRDS(f)
  d <- if (s$kind == "sim") mk_sim(s$nm, s$fam, s$n, s$seed) else mk_real(s$nm, s$seed)
  fam <- if (is.null(d$fam)) s$fam else d$fam
  n <- length(d$y)
  if (krls_pass) {
    if (is.null(r) || n <= 600 || fam != "gaussian" || s$seed != 1) return()
    L <- "krls"
  } else {
    if (!is.null(r)) return()
    L <- all$learner[all[[fam]]]
    if (n > 600) L <- setdiff(L, c("hal", "krls"))
    if (ncol(d$X) > 10) L <- setdiff(L, "hal")
    r <- list(g = s, fam = fam, n = n, p = ncol(d$X), y = d$y, yt = d$yt, mt = d$mt, Z = NULL, P = NULL,
              tm = c(), er = list())
  }
  set.seed(99 + s$seed); folds <- sample(rep_len(1:5, n))
  for (l in L) {
    t0 <- proc.time()[3]
    m <- try(suppressWarnings(suppressMessages(meep(d$X, d$y, folds = folds, learners = l, family = fam, seed = 1,
                                                    nthreads = 1, calibrate = "none"))), TRUE)
    if (inherits(m, "try-error")) { r$er[[l]] <- as.character(m); next }
    r$tm[l] <- proc.time()[3] - t0
    add <- function(M, v) { M <- cbind(M, v); colnames(M)[ncol(M)] <- l; M }
    r$Z <- add(r$Z, m$oof_matrix$outcome[, 1])
    r$P <- add(r$P, suppressWarnings(predict(m, d$Xt)))
    if (length(m$fold_failures)) r$er[[l]] <- m$fold_failures
  }
  saveRDS(r, f)
}
invisible(mclapply(seq_len(nrow(grid)), one, mc.cores = 4, mc.preschedule = FALSE))
