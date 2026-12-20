# Skip unless the CRAN package 'tabpfn' and its Python backend can fit a tiny model.
skip_if_no_tabpfn <- function() {
  testthat::skip_if_not_installed("tabpfn")
  # Never let reticulate/uv start downloading a Python environment during tests.
  py <- Sys.getenv("RETICULATE_PYTHON")
  if (!nzchar(py) || !file.exists(py)) testthat::skip("RETICULATE_PYTHON not set to an existing interpreter")
  ok <- getOption("meep_test_tabpfn_ok", NULL)
  if (is.null(ok)) {
    fit <- tryCatch(
      tabpfn::tab_pfn(data.frame(a = stats::rnorm(40), b = stats::rnorm(40)), stats::rnorm(40),
                      control = tabpfn::control_tab_pfn(device = "cpu", random_state = 1L)),
      error = function(e) NULL)
    ok <- !is.null(fit)
    options(meep_test_tabpfn_ok = ok)
  }
  if (!ok) testthat::skip("tabpfn Python backend not available")
}
