# Package load hooks. We do not change global thread defaults at load time —
# `ares()` sets RcppParallel thread options per-call.
.onLoad <- function(libname, pkgname) {
  invisible()
}

# Thread count of a fitter. 0 (or less) means the value of
# getOption("roadrunner.nthreads") when that is a positive number, else
# every thread RcppParallel reports.
.rr_threads <- function(nthreads, who) {
  nthreads <- suppressWarnings(as.integer(nthreads))
  if (length(nthreads) != 1L || is.na(nthreads))
    stop(who, ": nthreads must be a single integer.", call. = FALSE)
  if (nthreads <= 0L) {
    opt <- suppressWarnings(as.integer(getOption("roadrunner.nthreads", 0L)))
    nthreads <- if (length(opt) == 1L && !is.na(opt) && opt > 0L) opt
                else RcppParallel::defaultNumThreads()
  }
  nthreads
}
