# Tests for the standalone factor-encoding helper (R/utils-encoding.R):
#   rr_encode_factors() (fit) + rr_encode_apply() (predict replay).
# Modes: onehot, means (sufrep E[X_other|G=g]), integer, auto, manual.
# Helper is internal and NOT yet wired into the fitters.

make_factor_df <- function(n = 80L, seed = 11L) {
  set.seed(seed)
  data.frame(
    z1 = rnorm(n),
    f1 = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
    z2 = rnorm(n),
    f2 = factor(sample(c("lo", "hi"), n, replace = TRUE)),
    stringsAsFactors = TRUE
  )
}

strip_mm <- function(m) {
  attr(m, "assign") <- NULL
  attr(m, "contrasts") <- NULL
  m
}

# 1. onehot == model.matrix(~ ., x)[, -1] -----------------------------------
test_that("onehot encoding equals model.matrix(~ ., x)[, -1]", {
  df <- make_factor_df()
  enc <- rr_encode_factors(df, mode = "onehot")
  ref <- strip_mm(stats::model.matrix(~ ., df)[, -1, drop = FALSE])
  expect_equal(enc$x, ref)
  expect_equal(enc$encoding_info$expanded_names, colnames(ref))
})

# 2. onehot replay round-trips ----------------------------------------------
test_that("onehot replay on fresh rows matches manual encoding", {
  df  <- make_factor_df()
  new <- make_factor_df(n = 25L, seed = 99L)
  ei  <- rr_encode_factors(df, mode = "onehot")$encoding_info
  got <- rr_encode_apply(new, ei)$x
  ref <- strip_mm(stats::model.matrix(~ ., new)[, -1, drop = FALSE])
  expect_equal(got, ref)
})

# 3. integer mode -----------------------------------------------------------
test_that("integer mode maps levels to 1..L and replays; OOV errors", {
  df  <- make_factor_df()
  enc <- rr_encode_factors(df, mode = "integer")
  expect_true(all(enc$x[, "f1"] %in% 1:3))
  expect_true(all(enc$x[, "f2"] %in% 1:2))
  expect_equal(unname(enc$x[, "f1"]), as.numeric(match(as.character(df$f1),
                                               levels(df$f1))))
  new <- make_factor_df(n = 10L, seed = 5L)
  got <- rr_encode_apply(new, enc$encoding_info)$x
  expect_equal(unname(got[, "f1"]), as.numeric(match(as.character(new$f1),
                                             levels(df$f1))))
  bad <- df[1:5, ]
  bad$f1 <- factor(c("a", "b", "c", "z", "a"))
  expect_error(rr_encode_apply(bad, enc$encoding_info), "vocabulary")
})

# 4. means in-sample == hand-computed colMeans ------------------------------
test_that("means encoding equals within-level colMeans of numeric covariates", {
  df  <- make_factor_df()
  enc <- rr_encode_factors(df, mode = "means")
  expect_true(all(c("f1_mean_z1", "f1_mean_z2",
                    "f2_mean_z1", "f2_mean_z2") %in% colnames(enc$x)))
  for (lv in levels(df$f1)) {
    rows <- df$f1 == lv
    expect_equal(unique(enc$x[rows, "f1_mean_z1"]),
                 mean(df$z1[rows]))
    expect_equal(unique(enc$x[rows, "f1_mean_z2"]),
                 mean(df$z2[rows]))
  }
})

# 5. means out-of-fold is leakage-free --------------------------------------
test_that("means with folds uses complement-only level means", {
  df    <- make_factor_df(n = 60L, seed = 3L)
  folds <- rep(1:3, length.out = nrow(df))
  enc   <- rr_encode_factors(df, mode = "means", folds = folds)
  # pick a row, recompute its encoded value from the complement fold only
  i  <- 1L
  k  <- folds[i]
  lv <- as.character(df$f1[i])
  tr <- which(folds != k & df$f1 == lv)
  expect_equal(enc$x[i, "f1_mean_z1"], mean(df$z1[tr]))
  # differs from the naive in-sample mean (constructed to be measurable)
  ins <- mean(df$z1[df$f1 == lv])
  expect_false(isTRUE(all.equal(enc$x[i, "f1_mean_z1"], ins)))
  # recipe stores FULL-sample level means, not the per-fold ones
  lm <- enc$encoding_info$encoders$f1$level_means
  expect_equal(lm[lv, "z1"], mean(df$z1[df$f1 == lv]))
})

# 6. means predict uses full-sample means; OOV errors -----------------------
test_that("means replay uses stored full-sample level means; OOV errors", {
  df  <- make_factor_df(n = 60L, seed = 8L)
  ei  <- rr_encode_factors(df, mode = "means", folds = rep(1:3, 20))$encoding_info
  new <- make_factor_df(n = 12L, seed = 21L)
  got <- rr_encode_apply(new, ei)$x
  lm  <- ei$encoders$f1$level_means
  for (lv in levels(df$f1)) {
    rows <- new$f1 == lv
    if (any(rows))
      expect_equal(unique(got[rows, "f1_mean_z1"]), lm[lv, "z1"])
  }
  bad <- new[1:3, ]; bad$f1 <- factor(c("a", "zzz", "b"))
  expect_error(rr_encode_apply(bad, ei), "vocabulary")
})

# 7. means small-level fallback to grand means ------------------------------
test_that("means: levels below min_level_n fall back to grand means", {
  set.seed(1)
  df <- data.frame(z1 = rnorm(20), z2 = rnorm(20),
                   f = factor(c("rare", rep(c("x", "y"), length.out = 19))))
  enc  <- rr_encode_factors(df, mode = "means", min_level_n = 2L)
  lm   <- enc$encoding_info$encoders$f$level_means
  grand <- enc$encoding_info$encoders$f$grand_means
  expect_equal(lm["rare", "z1"], unname(grand["z1"]))
})

# 8. means requires numeric covariates --------------------------------------
test_that("means with no numeric covariates errors", {
  df <- data.frame(f1 = factor(sample(letters[1:3], 30, TRUE)),
                   f2 = factor(sample(c("p", "q"), 30, TRUE)))
  expect_error(rr_encode_factors(df, mode = "means"), "numeric")
})

# 9. auto rule --------------------------------------------------------------
test_that("auto picks onehot for low-card, means for high-card", {
  set.seed(2)
  df <- data.frame(
    z  = rnorm(200),
    lo = factor(sample(letters[1:3], 200, TRUE)),
    hi = factor(sample(paste0("L", 1:20), 200, TRUE))
  )
  cm <- rr_encode_factors(df, mode = "auto")$encoding_info$cat_modes
  expect_equal(cm[["lo"]], "onehot")
  expect_equal(cm[["hi"]], "means")
  # no numeric covariates -> high-card falls to integer
  df2 <- df[, c("lo", "hi")]
  cm2 <- rr_encode_factors(df2, mode = "auto")$encoding_info$cat_modes
  expect_equal(cm2[["hi"]], "integer")
})

# 10. manual non-interactive errors -----------------------------------------
test_that("manual mode errors in a non-interactive session", {
  df <- make_factor_df()
  expect_false(interactive())
  expect_error(rr_encode_factors(df, mode = "manual"), "manual")
  expect_error(rr_encode_factors(df, mode = "manual"), "spec")
})

# 11. spec overrides --------------------------------------------------------
test_that("spec overrides the top-level mode per factor", {
  df  <- make_factor_df()
  enc <- rr_encode_factors(df, mode = "onehot",
                            spec = list(f1 = "integer"))
  cm  <- enc$encoding_info$cat_modes
  expect_equal(cm[["f1"]], "integer")
  expect_equal(cm[["f2"]], "onehot")
  expect_true("f1" %in% colnames(enc$x))      # integer single column
  expect_true("f2lo" %in% colnames(enc$x))    # onehot dummy
})

# 12. all-numeric passthrough ------------------------------------------------
test_that("all-numeric X passes through unchanged", {
  set.seed(4)
  df  <- data.frame(a = rnorm(15), b = rnorm(15))
  enc <- rr_encode_factors(df, mode = "onehot")
  expect_equal(unname(enc$x), unname(as.matrix(df)))
  expect_equal(colnames(enc$x), colnames(df))
  expect_equal(enc$encoding_info$cat_modes, setNames(character(0), character(0)))
})

# 13. character column encodes like its factor equivalent --------------------
test_that("character columns encode identically to factor columns", {
  set.seed(6)
  chr <- sample(c("a", "b", "c"), 40, TRUE)
  d_chr <- data.frame(z = rnorm(40), g = chr, stringsAsFactors = FALSE)
  d_fac <- data.frame(z = rnorm(40), g = factor(chr))
  d_fac$z <- d_chr$z
  expect_equal(rr_encode_factors(d_chr, mode = "onehot")$x,
               rr_encode_factors(d_fac, mode = "onehot")$x)
})

# 14. folds length mismatch errors ------------------------------------------
test_that("folds length mismatch errors", {
  df <- make_factor_df(n = 30L)
  expect_error(rr_encode_factors(df, mode = "means", folds = 1:5),
               "folds")
})

# 15. determinism / order-independence --------------------------------------
test_that("encoding is invariant to row order", {
  df  <- make_factor_df(n = 50L, seed = 12L)
  e1  <- rr_encode_factors(df, mode = "means")
  set.seed(99); perm <- sample(nrow(df))
  e2  <- rr_encode_factors(df[perm, ], mode = "means")
  expect_equal(e1$encoding_info$encoders$f1$level_means,
               e2$encoding_info$encoders$f1$level_means)
  expect_equal(e1$encoding_info$expanded_names,
               e2$encoding_info$expanded_names)
  # re-sorting the permuted encoded matrix reproduces the original
  back <- e2$x[order(perm), ]
  expect_equal(unname(e1$x), unname(back))
})

# 16. manual mode emits pasteable replay code -------------------------------
test_that(".rr_encode_manual_replay_code builds a pasteable spec= block", {
  cm <- c(f1 = "means", f2 = "onehot")
  code <- .rr_encode_manual_replay_code(cm)
  expect_true(grepl("spec = list\\(", code))
  expect_true(grepl('"f1" = "means"', code))
  expect_true(grepl('"f2" = "onehot"', code))
})

# 17. manual mode prints the replay message (mocked interactive) -------------
test_that("manual mode prints replay code in an interactive session", {
  df <- make_factor_df()
  testthat::local_mocked_bindings(.rr_interactive = function() TRUE)
  testthat::local_mocked_bindings(.rr_menu = function(choices, title = "") 2L)
  expect_message(rr_encode_factors(df, mode = "manual"), "spec = list")
  expect_message(rr_encode_factors(df, mode = "manual"), '"f1" = "means"')
})
