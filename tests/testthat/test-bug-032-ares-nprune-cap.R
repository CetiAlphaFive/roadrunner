# BUG-032 regression test (M1).
#
# `nprune` was a silent no-op in the MARS engine: it was passed to
# mars_fit_cpp but cast to (void) and never enforced, so the GCV-best
# backward subset could (and did) exceed the requested term cap --
# `ares(x, y, nprune = 2)` returned ~11 terms.
#
# Fix: enforce the cap in the C++ backward GCV selection -- the chosen
# subset may contain at most `nprune` terms (intercept inclusive). The
# default `nprune = nk` (no cap) path must be byte-identical.

make_friedman <- function(n = 200, p = 8, seed = 1) {
  set.seed(seed)
  x <- matrix(runif(n * p), n, p)
  y <- 10 * sin(pi * x[, 1] * x[, 2]) + 20 * (x[, 3] - 0.5)^2 +
    10 * x[, 4] + 5 * x[, 5] + rnorm(n)
  list(x = x, y = y)
}

test_that("ares() honours nprune as a maximum-terms cap", {
  d <- make_friedman()
  for (k in c(2L, 3L, 5L)) {
    fit <- ares(d$x, d$y, nprune = k, nthreads = 2)
    n_terms <- length(fit$coefficients)
    expect_lte(n_terms, k)
  }
})

test_that("uncapped ares() can exceed a small nprune (cap actually bites)", {
  d <- make_friedman()
  fit_full <- ares(d$x, d$y, nthreads = 2)
  # The unconstrained GCV model on Friedman-1 keeps well more than 2 terms;
  # this is what makes the nprune=2 cap a real constraint.
  expect_gt(length(fit_full$coefficients), 2L)
})

test_that("default ares() (no nprune) is unchanged by the cap logic", {
  d <- make_friedman(seed = 7)
  # nprune = NULL -> nk default -> no cap. Compare against an explicit
  # nprune >= the unconstrained model size: identical coefficients.
  fit_default <- ares(d$x, d$y, nthreads = 2)
  big <- max(20L, length(fit_default$coefficients) + 5L)
  fit_bigcap <- ares(d$x, d$y, nprune = big, nthreads = 2)
  expect_equal(unname(fit_bigcap$coefficients),
               unname(fit_default$coefficients))
  expect_equal(fit_bigcap$selected.terms, fit_default$selected.terms)
})

test_that("nprune cap is deterministic across thread counts", {
  d <- make_friedman(seed = 3)
  f1 <- ares(d$x, d$y, nprune = 4L, nthreads = 1)
  f8 <- ares(d$x, d$y, nprune = 4L, nthreads = 8)
  expect_identical(f1$selected.terms, f8$selected.terms)
  expect_equal(unname(f1$coefficients), unname(f8$coefficients))
})
