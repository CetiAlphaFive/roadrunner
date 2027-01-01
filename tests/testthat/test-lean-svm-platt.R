# Class probabilities of svm() against dev/lean/core/RR/Svm/Platt.lean.
#
# R copies of the Lean definitions (plattP, tPos, tNeg, plattLoss, plattGa,
# plattGb) are compared with what svm(probability = TRUE) stores and predicts.

platt_data <- function(n = 240, seed = 11) {
  set.seed(seed)
  x <- matrix(rnorm(n * 3), n)
  pr <- stats::plogis(1.2 * x[, 1] - x[, 2]^2 + 0.4)
  list(x = x, z = factor(ifelse(runif(n) < pr, "yes", "no"), levels = c("yes", "no")), pr = pr)
}
spec_sigmoid <- function(t) exp(t) / (1 + exp(t))                      # RR.Enet.sigmoid
spec_softplus <- function(t) log(1 + exp(t))                           # RR.Enet.softplus
spec_loss <- function(w, f, t, a, b) sum(w * (spec_softplus(a * f + b) - t * (a * f + b)))
spec_ga <- function(w, f, t, a, b) sum(w * f * (t - spec_sigmoid(a * f + b)))
spec_gb <- function(w, f, t, a, b) sum(w * (t - spec_sigmoid(a * f + b)))

# decision values of every row from machines fitted without its fold
held_out_decisions <- function(xs, z, w = NULL, ...) {
  pos <- as.integer(z) == 1L
  fold <- integer(length(z))
  for (cl in c(TRUE, FALSE)) fold[pos == cl] <- (seq_len(sum(pos == cl)) - 1L) %% 5L + 1L
  dv <- numeric(length(z))
  for (v in 1:5) {
    tr <- fold != v
    m <- svm(xs[tr, , drop = FALSE], z[tr], scale = FALSE, weights = w[tr], nthreads = 1, ...)
    dv[!tr] <- predict(m, xs[!tr, , drop = FALSE], type = "decision")[, 1L]
  }
  dv
}

test_that("the curve is fitted to decision values of held-out rows, by the Lean loss", {
  d <- platt_data()
  xs <- scale(d$x)
  attributes(xs)[c("scaled:center", "scaled:scale")] <- NULL
  for (kern in c("rbf", "linear")) {
    fit <- svm(xs, d$z, scale = FALSE, probability = TRUE, kernel = kern, nthreads = 1)
    dv <- held_out_decisions(xs, d$z, kernel = kern)
    pos <- d$z == "yes"
    np <- sum(pos); nn <- sum(!pos)
    t <- ifelse(pos, (np + 1) / (np + 2), 1 / (nn + 2))              # tPos, tNeg
    expect_equal(fit$prob$targets, c((np + 1) / (np + 2), 1 / (nn + 2)))
    expect_true(all(t > 0 & t < 1))
    w <- rep(1, length(dv))
    a <- fit$prob$a; b <- fit$prob$b
    expect_true(fit$prob$converged)
    # both derivatives vanish (the hypothesis of platt_isMin_of_stationary)
    expect_lt(abs(spec_ga(w, dv, t, a, b)), 1e-6 * length(dv))
    expect_lt(abs(spec_gb(w, dv, t, a, b)), 1e-6 * length(dv))
    expect_equal(fit$prob$loss, spec_loss(w, dv, t, a, b), tolerance = 1e-10)
    # ... so no other curve has a lower loss
    set.seed(3)
    for (i in 1:20)
      expect_gte(spec_loss(w, dv, t, a + rnorm(1, sd = 0.3), b + rnorm(1, sd = 0.3)),
                 fit$prob$loss - 1e-9)
    # the same minimum by a different route: logistic regression of the targets
    g <- suppressWarnings(stats::glm(t ~ dv, family = stats::quasibinomial(),
                                     control = stats::glm.control(epsilon = 1e-14, maxit = 100)))
    expect_equal(unname(c(b, a)), unname(stats::coef(g)), tolerance = 1e-5)
    # plattLoss_eq_crossEntropy
    p <- spec_sigmoid(a * dv + b)
    expect_equal(spec_loss(w, dv, t, a, b), -sum(t * log(p) + (1 - t) * log(1 - p)), tolerance = 1e-10)
  }
})

test_that("predicted probabilities are the Lean curve of the decision values", {
  d <- platt_data(seed = 5)
  fit <- svm(d$x, d$z, probability = TRUE, nthreads = 1)
  f <- predict(fit, d$x, type = "decision")[, 1L]
  p <- predict(fit, d$x, type = "prob")
  expect_identical(colnames(p), c("yes", "no"))
  expect_equal(p[, "yes"], spec_sigmoid(fit$prob$a * f + fit$prob$b), tolerance = 1e-12)
  expect_equal(p[, "yes"], 1 / (1 + exp(fit$prob$A * f + fit$prob$B)), tolerance = 1e-12)  # plattP_libsvm
  expect_equal(rowSums(p), rep(1, nrow(p)), tolerance = 1e-12)
  expect_true(all(p > 0 & p < 1))                                     # plattP_pos, plattP_lt_one
  expect_gt(fit$prob$a, 0)
  expect_false(is.unsorted(p[order(f), "yes"]))                       # plattP_mono
  expect_identical(p[, "yes"] > 0.5, fit$prob$a * f + fit$prob$b > 0)  # plattP_gt_half_iff
  # the probabilities carry information about the truth
  expect_gt(stats::cor(p[, "yes"], d$pr), 0.8)
  # far out on either side nothing overflows
  big <- rbind(rep(1e6, 3), rep(-1e6, 3))
  expect_true(all(is.finite(predict(fit, big, type = "prob"))))
})

test_that("probability: weights, threads, and what is refused", {
  d <- platt_data(n = 150, seed = 2)
  w <- rep(c(1, 2, 0.5), 50)
  f1 <- svm(d$x, d$z, probability = TRUE, weights = w, nthreads = 1)
  f2 <- svm(d$x, d$z, probability = TRUE, weights = w, nthreads = 2)
  expect_identical(f1$prob, f2$prob)
  xs <- scale(d$x)
  attributes(xs)[c("scaled:center", "scaled:scale")] <- NULL
  f3 <- svm(xs, d$z, scale = FALSE, probability = TRUE, weights = w, nthreads = 1)
  dv <- held_out_decisions(xs, d$z, w)
  pos <- d$z == "yes"
  np <- sum(w[pos]); nn <- sum(w[!pos])
  t <- ifelse(pos, (np + 1) / (np + 2), 1 / (nn + 2))
  expect_lt(abs(spec_ga(w, dv, t, f3$prob$a, f3$prob$b)), 1e-6 * sum(w))
  expect_lt(abs(spec_gb(w, dv, t, f3$prob$a, f3$prob$b)), 1e-6 * sum(w))
  # the fit itself is not changed by asking for probabilities
  f0 <- svm(d$x, d$z, weights = w, nthreads = 1)
  expect_identical(f0$coefs, f1$coefs)
  expect_identical(predict(f0, d$x), predict(f1, d$x))
  expect_error(predict(f0, d$x, type = "prob"), "probability = TRUE")
  expect_error(svm(iris[, 1:4], iris$Species, probability = TRUE), "two classes")
  expect_error(svm(d$x, d$z, probability = NA), "TRUE or FALSE")
  # regression ignores it
  expect_null(svm(d$x, d$pr, probability = TRUE, nthreads = 1)$prob)
})
