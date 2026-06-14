# BUG-036 regression test (plda class priors).
#
# MAJOR: predict.plda() and the C++ CV fold classification rule used plain
# nearest-centroid in discriminant space (argmin squared distance) with NO
# class-prior term. The parity oracle penalizedLDA::Classify uses the LDA
# decision rule -0.5 * d2_g + log(prior_g). On an unbalanced (90/10) problem
# the prior-less rule over-predicts the minority class: measured ~19.65% test
# error vs ~8.2% with priors, with type="posterior" biased toward the minority.
#
# Fix: store $prior (training class proportions) on the fit, add log(prior) to
# the predict decision + posterior, and apply the same prior-weighted rule in
# the C++ CV fold loop using the training-fold class frequencies.

make_unbalanced <- function(seed = 1L, n_maj = 180L, n_min = 20L, p = 8L) {
  set.seed(seed)
  xmaj <- matrix(rnorm(n_maj * p), n_maj, p)
  xmin <- matrix(rnorm(n_min * p), n_min, p)
  # Modest class separation on the first two features.
  xmin[, 1:2] <- xmin[, 1:2] + 1.0
  x <- rbind(xmaj, xmin)
  y <- factor(c(rep("A", n_maj), rep("B", n_min)))
  list(x = x, y = y)
}

test_that("plda() stores $prior equal to training class proportions", {
  d <- make_unbalanced()
  fit <- plda(d$x, d$y, lambda = 0.05, K = 1L, autotune = FALSE)
  expect_false(is.null(fit$prior))
  expect_named(fit$prior, levels(d$y))
  expect_equal(sum(fit$prior), 1, tolerance = 1e-12)
  expect_equal(unname(fit$prior),
               unname(as.numeric(table(d$y)) / length(d$y)),
               tolerance = 1e-12)
})

test_that("posterior probabilities are prior-weighted and normalize to 1", {
  d <- make_unbalanced()
  fit <- plda(d$x, d$y, lambda = 0.05, K = 1L, autotune = FALSE)
  post <- predict(fit, d$x, type = "posterior")
  expect_equal(unname(rowSums(post)), rep(1, nrow(d$x)), tolerance = 1e-10)
  # With a strong 90/10 prior, the mean posterior mass on the majority class
  # must be well above 0.5 (a prior-less rule would not inflate it this way).
  expect_gt(mean(post[, "A"]), 0.6)
})

test_that("prior-aware classification beats the prior-less rule on 90/10 data", {
  tr <- make_unbalanced(seed = 1L)
  te <- make_unbalanced(seed = 99L)
  fit <- plda(tr$x, tr$y, lambda = 0.05, K = 1L, autotune = FALSE)

  pred_new <- predict(fit, te$x, type = "class")
  err_new <- mean(pred_new != te$y)

  # Reconstruct the OLD prior-less rule (argmin d2) from the projections to
  # show the new rule is at least as good (and strictly better here).
  scores  <- roadrunner:::plda_project_cpp(te$x, fit$mu, fit$sdw, fit$discrim)
  cscores <- fit$cmeans %*% fit$discrim
  d2 <- outer(rowSums(scores^2), rowSums(cscores^2), `+`) -
    2 * scores %*% t(cscores)
  old_pred <- factor(fit$classes[max.col(-d2, ties.method = "first")],
                     levels = fit$classes)
  err_old <- mean(old_pred != te$y)

  expect_lt(err_new, err_old)
})

test_that("prior-aware plda matches penalizedLDA::Classify on 90/10 data", {
  skip_if_not_installed("penalizedLDA")
  PenalizedLDA <- getExportedValue("penalizedLDA", "PenalizedLDA")
  Classify <- getExportedValue("penalizedLDA", "Classify")
  tr <- make_unbalanced(seed = 1L)
  te <- make_unbalanced(seed = 99L)
  yint <- as.integer(tr$y)

  ref_fit <- PenalizedLDA(tr$x, yint, xte = te$x, lambda = 0.05, K = 1L,
                          type = "standard")
  ref_pred <- as.integer(ref_fit$ypred[, 1])

  fit <- plda(tr$x, tr$y, lambda = 0.05, K = 1L, autotune = FALSE)
  got_pred <- as.integer(predict(fit, te$x, type = "class"))

  # Discriminant sign is arbitrary; the classification is sign-invariant, so we
  # compare predicted labels directly. Allow a tiny mismatch from boundary ties.
  agree <- mean(got_pred == ref_pred)
  expect_gt(agree, 0.97)
})
