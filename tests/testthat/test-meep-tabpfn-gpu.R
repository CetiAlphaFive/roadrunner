# GPU-memory regression test for meep(learners = "tabpfn").
# Opt-in only: runs when ROADRUNNER_GPU_TESTS=1, tabpfn + reticulate are installed and CUDA is available.
# Otherwise it skips before Python is ever started (CI / CRAN never import Python here).
skip_if_no_gpu_tests <- function() {
  testthat::skip_if(!identical(Sys.getenv("ROADRUNNER_GPU_TESTS"), "1"), "ROADRUNNER_GPU_TESTS != 1")
  testthat::skip_if_not_installed("tabpfn")
  testthat::skip_if_not_installed("reticulate")
  testthat::skip_if_not(reticulate::py_module_available("torch"), "python torch not available")
  torch <- reticulate::import("torch")
  testthat::skip_if_not(isTRUE(torch$cuda$is_available()), "CUDA not available")
}

test_that("meep(tabpfn) keeps GPU memory near one fit's worth and frees it after the call (lazy)", {
  skip_if_no_gpu_tests()
  gib <- 2^30
  torch <- reticulate::import("torch")
  d <- mn_data(100, 5, 10)
  torch$cuda$empty_cache(); torch$cuda$reset_peak_memory_stats()
  base <- torch$cuda$memory_allocated()
  fit <- meep(d$X, d$Y, d$D, learners = "tabpfn", folds = 3, seed = 3, tune = "none", calibrate = "none",
              nuisances = c("outcome", "treatment", "mu0", "mu1"), final_fit = "lazy")
  after <- torch$cuda$memory_allocated() - base
  peak  <- torch$cuda$max_memory_allocated() - base
  expect_true(all(is.finite(fit$y_hat_oof)))
  expect_lt(peak / gib, 2)          # 12 out-of-fold fits, peak stays ~one fit
  expect_lt(after / gib, 0.1)       # nothing kept after the call with the lazy final fit
  p <- predict(fit, d$X[1:10, ], nuisance = "outcome")
  expect_length(p, 10); expect_true(all(is.finite(p)))
})
