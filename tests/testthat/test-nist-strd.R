# ols() against the certified answers of the US National Institute of Standards
# and Technology: the eleven linear-regression sets of its Statistical Reference
# Datasets, made to trip up regression software. NIST computed the values with
# hundreds of digits and certifies them to 15 (written by
# dev/trust/nist_download.R). `digits` is the number of correct digits.

nist <- eval(parse(testthat::test_path("data", "nist-strd.R")))
design <- function(d) {
  X <- if (is.na(d$degree)) d$x else outer(d$x[, 1], seq_len(d$degree), `^`)
  colnames(X) <- paste0("x", seq_len(ncol(X)))
  X
}
digits <- function(got, want) {
  err <- abs(unname(got) - want)
  rel <- ifelse(want == 0, err, err / abs(want))
  min(15, -log10(pmax(rel, 1e-15)))
}
# Required digits. The Wampler sets are fifth-degree polynomials in 0, ..., 20
# with more and more noise, which is where double precision runs out.
need <- list(Norris = c(coef = 11, se = 11), Pontius = c(11, 11), NoInt1 = c(13, 13),
             NoInt2 = c(13, 13), Longley = c(9, 9), Wampler1 = c(8, NA),
             Wampler2 = c(10, NA), Wampler3 = c(8, 9), Wampler4 = c(7, 9),
             Wampler5 = c(5, 9))

test_that("ols() reproduces NIST's certified coefficients, standard errors and sigma", {
  for (s in names(need)) {
    d <- nist[[s]]
    fit <- ols(design(d), d$y, intercept = d$intercept)
    expect_gte(digits(coef(fit), d$coef), need[[s]][[1]], label = paste(s, "coefficients"))
    if (is.na(need[[s]][[2]])) {       # an exact fit: the certified values are 0
      expect_lt(fit$sigma, 1e-7 * max(abs(d$y)), label = paste(s, "sigma"))
    } else {
      expect_gte(digits(sqrt(diag(fit$vcov)), d$se), need[[s]][[2]],
                 label = paste(s, "standard errors"))
      expect_gte(digits(fit$sigma, d$sigma), need[[s]][[2]], label = paste(s, "sigma"))
    }
    expect_gte(digits(summary(fit)$r.squared, d$r2), 9, label = paste(s, "R-squared"))
  }
})

test_that("ols() refuses NIST's Filip set instead of returning wrong digits", {
  # A tenth-degree polynomial, singular to working precision: lm() drops a term.
  d <- nist$Filip
  expect_error(ols(design(d), d$y), "rank-deficient")
  # Centred at its mean and scaled the same model is solvable. Its fit is
  # the certified one, so sigma and R-squared must agree.
  z <- d$x[, 1]
  Z <- outer((z - mean(z)) / max(abs(z - mean(z))), 1:10, `^`)
  fit <- ols(Z, d$y)
  expect_gte(digits(fit$sigma, d$sigma), 9)
  expect_gte(digits(summary(fit)$r.squared, d$r2), 9)
})
