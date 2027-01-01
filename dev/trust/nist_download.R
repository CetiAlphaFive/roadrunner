# Downloads the linear-regression sets of NIST's Statistical Reference Datasets
# (https://www.itl.nist.gov/div898/strd/, public domain) and writes the data and
# the certified values, as printed by NIST, to tests/testthat/data/nist-strd.R.
# Run from the package root: Rscript dev/trust/nist_download.R
sets <- c("Norris", "Pontius", "NoInt1", "NoInt2", "Filip", "Longley",
          paste0("Wampler", 1:5))
degree <- c(Norris = 1, Pontius = 2, NoInt1 = 1, NoInt2 = 1, Filip = 10,
            Longley = NA, Wampler1 = 5, Wampler2 = 5, Wampler3 = 5,
            Wampler4 = 5, Wampler5 = 5)
base <- "https://www.itl.nist.gov/div898/strd/lls/data/LINKS/DATA/"
read_set <- function(s) {
  tx <- readLines(paste0(base, s, ".dat"), warn = FALSE)
  nums <- function(z) as.numeric(strsplit(trimws(z), "[[:space:]]+")[[1]])
  b <- grep("^[[:space:]]+B[0-9]+[[:space:]]+[-0-9.]", tx, value = TRUE)
  b <- do.call(rbind, lapply(sub("^[[:space:]]+B[0-9]+", "", b), nums))
  sd <- grep("Standard Deviation[[:space:]]+[0-9.]+", tx, value = TRUE)
  r2 <- grep("R-Squared[[:space:]]+[0-9.]+", tx, value = TRUE)
  start <- max(grep("^Data:", tx)) + 1
  d <- tx[start:length(tx)]
  d <- do.call(rbind, lapply(d[nzchar(trimws(d))], nums))
  list(degree = unname(degree[s]), intercept = !grepl("NoInt", s),
       y = d[, 1], x = unname(d[, -1, drop = FALSE]),
       coef = b[, 1], se = b[, 2],
       sigma = as.numeric(sub(".*Deviation[[:space:]]+", "", sd[1])),
       r2 = as.numeric(sub(".*R-Squared[[:space:]]+", "", r2[1])))
}
nist <- lapply(stats::setNames(sets, sets), read_set)
con <- file("tests/testthat/data/nist-strd.R", "w")
writeLines(c("# Written by dev/trust/nist_download.R; do not edit by hand.",
             "# Source: NIST Statistical Reference Datasets, linear regression,",
             "# https://www.itl.nist.gov/div898/strd/lls/lls.shtml"), con)
dput(nist, con, control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17"))
close(con)
