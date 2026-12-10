# lda() and qda() against MASS::lda() and MASS::qda(). The reference is called
# with `MASS::` and never attached, since roadrunner's lda() and qda() would
# mask it.

# S3 dispatch starts in the environment the generic is called from, which
# inside these tests also sees roadrunner's own (unexported) lda / qda methods.
# Calling MASS's generics from the global environment keeps the dispatch
# inside MASS; the class check guards against comparing roadrunner with itself.
mass_lda <- function(...) {
  fit <- do.call(MASS::lda, list(...), envir = globalenv())
  stopifnot(inherits(fit, "lda"), !inherits(fit, "lda_rr"))
  fit
}
mass_qda <- function(...) {
  fit <- do.call(MASS::qda, list(...), envir = globalenv())
  stopifnot(inherits(fit, "qda"), !inherits(fit, "qda_rr"))
  fit
}

parity_data <- function(n, p, K, seed) {
  set.seed(seed)
  x <- matrix(rnorm(n * p), n, p)
  y <- factor(rep(paste0("k", seq_len(K)), length.out = n))
  shift <- matrix(rnorm(K * min(p, 3), sd = 0.8), K)
  x[, seq_len(min(p, 3))] <- x[, seq_len(min(p, 3))] + shift[as.integer(y), ]
  list(x = x, y = y, xn = matrix(rnorm(60 * p), 60, p))
}

# Largest posterior difference, and whether the classes agree wherever the
# top two posteriors are not tied.
compare_post <- function(p_ref, p_got) {
  top2 <- t(apply(p_ref, 1, function(r) sort(r, decreasing = TRUE)[1:2]))
  clear <- top2[, 1] - top2[, 2] > 1e-8
  list(diff = max(abs(p_ref - p_got)),
       class_ok = identical(max.col(p_ref, "first")[clear], max.col(p_got, "first")[clear]))
}

# MASS's predicted class against roadrunner's on the rows where MASS's top two
# posteriors differ by more than 1e-4 (MASS breaks closer ties at random).
same_class <- function(ref_pred, got_class) {
  top2 <- t(apply(ref_pred$posterior, 1, function(r) sort(r, decreasing = TRUE)[1:2]))
  clear <- top2[, 1] - top2[, 2] > 1e-4
  identical(levels(ref_pred$class), levels(got_class)) &&
    identical(as.character(ref_pred$class)[clear], as.character(got_class)[clear])
}

test_that("lda posteriors equal MASS::lda for K = 2, 3, 5 and any prior", {
  skip_if_not_installed("MASS")
  for (cfg in list(c(K = 2, p = 2), c(K = 3, p = 10), c(K = 5, p = 50))) {
    K <- cfg[["K"]]
    p <- cfg[["p"]]
    d <- parity_data(60 * K, p, K, seed = K * 100 + p)
    priors <- list(NULL, rep(1 / K, K), seq_len(K) / sum(seq_len(K)))
    for (pr in priors) {
      ref <- if (is.null(pr)) mass_lda(d$x, grouping = d$y, tol = 1e-5)
             else mass_lda(d$x, grouping = d$y, prior = pr, tol = 1e-5)
      got <- lda(d$x, d$y, prior = pr, tol = 1e-5)
      cmp <- compare_post(predict(ref, d$xn)$posterior, predict(got, d$xn))
      expect_lt(cmp$diff, 1e-10)
      expect_true(cmp$class_ok)
      expect_true(same_class(predict(ref, d$xn), predict(got, d$xn, type = "class")))
      expect_equal(unname(got$svd), unname(ref$svd), tolerance = 1e-10)
    }
  }
})

test_that("qda posteriors equal MASS::qda, through the formula interface too", {
  skip_if_not_installed("MASS")
  for (cfg in list(c(K = 2, p = 2), c(K = 3, p = 10), c(K = 5, p = 20))) {
    K <- cfg[["K"]]
    p <- cfg[["p"]]
    d <- parity_data(60 * K, p, K, seed = K * 10 + p)
    df <- data.frame(d$x, cls = d$y)
    nd <- data.frame(d$xn)
    for (pr in list(rep(1 / K, K), rev(seq_len(K)) / sum(seq_len(K)))) {
      ref <- mass_qda(cls ~ ., df, prior = pr)
      got <- qda(cls ~ ., df, prior = pr)
      cmp <- compare_post(predict(ref, nd)$posterior, predict(got, nd))
      expect_lt(cmp$diff, 1e-10)
      expect_true(cmp$class_ok)
      expect_true(same_class(predict(ref, nd), predict(got, nd, type = "class")))
    }
    cmp <- compare_post(predict(mass_qda(d$x, d$y), d$xn)$posterior, predict(qda(d$x, d$y), d$xn))
    expect_lt(cmp$diff, 1e-10)
  }
})

test_that("nearly collinear predictors and dropped discriminants match MASS::lda", {
  skip_if_not_installed("MASS")
  d <- parity_data(150, 5, 3, seed = 31)
  z <- rnorm(150)
  zn <- rnorm(60)
  # Kept (singular value well above tol) and dropped (below tol, with a warning).
  for (eps in c(1e-3, 1e-7)) {
    x <- cbind(d$x, d$x[, 1] + d$x[, 2] + eps * z)
    xn <- cbind(d$xn, d$xn[, 1] + d$xn[, 2] + eps * zn)
    w_ref <- w_got <- 0L
    ref <- withCallingHandlers(mass_lda(x, d$y),
                               warning = function(w) { w_ref <<- w_ref + 1L; invokeRestart("muffleWarning") })
    got <- withCallingHandlers(lda(x, d$y),
                               warning = function(w) { w_got <<- w_got + 1L; invokeRestart("muffleWarning") })
    expect_identical(w_got, w_ref)
    expect_lt(max(abs(predict(ref, xn)$posterior - predict(got, xn))), 1e-9)
  }
  # Class means nearly on a line: the second discriminant falls below tol
  # relative to the first and is dropped by both.
  x0 <- d$x - rowsum(d$x, d$y)[as.integer(d$y), ] / 50
  mu <- cbind(c(1, 2, 3), c(0, 1e-6, 0), 0, 0, 0)
  x1 <- x0 + mu[as.integer(d$y), ]
  ref <- mass_lda(x1, d$y)
  got <- lda(x1, d$y)
  expect_identical(ncol(got$scaling), ncol(ref$scaling))
  expect_identical(ncol(got$scaling), 1L)
  expect_lt(max(abs(predict(ref, d$xn)$posterior - predict(got, d$xn))), 1e-10)
})

test_that("degenerate inputs give MASS's outcome: error, warning or result", {
  skip_if_not_installed("MASS")
  outcome <- function(expr) {
    tryCatch(withCallingHandlers({ expr; "result" },
                                 warning = function(w) invokeRestart("muffleWarning")),
             error = function(e) "error")
  }
  warned <- function(expr) {
    tryCatch({ expr; FALSE }, warning = function(w) TRUE, error = function(e) NA)
  }
  d <- parity_data(90, 4, 3, seed = 41)
  x <- d$x
  y <- d$y
  x_const <- x
  x_const[, 2] <- as.integer(y)
  x_coll <- cbind(x, x[, 1] - x[, 3])
  small <- c(which(y != "k3"), which(y == "k3")[1:4])
  x_sing <- x
  x_sing[y == "k2", 4] <- 1
  y_empty <- factor(as.character(y), levels = c(levels(y), "k4"))
  expect_identical(outcome(lda(x_const, y)), outcome(mass_lda(x_const, y)))
  expect_identical(outcome(qda(x_const, y)), outcome(mass_qda(x_const, y)))
  expect_identical(warned(lda(x_coll, y)), warned(mass_lda(x_coll, y)))
  expect_identical(outcome(qda(x_coll, y)), outcome(mass_qda(x_coll, y)))
  expect_identical(outcome(qda(x[small, ], y[small])), outcome(mass_qda(x[small, ], y[small])))
  expect_identical(outcome(qda(x_sing, y)), outcome(mass_qda(x_sing, y)))
  expect_identical(warned(lda(x, y_empty)), warned(mass_lda(x, y_empty)))
  ref_e <- suppressWarnings(mass_lda(x, y_empty))
  got_e <- suppressWarnings(lda(x, y_empty))
  expect_lt(max(abs(predict(ref_e, d$xn)$posterior - predict(got_e, d$xn))), 1e-10)
  expect_true(same_class(predict(ref_e, d$xn), predict(got_e, d$xn, type = "class")))
  expect_identical(outcome(qda(x, y_empty)), outcome(mass_qda(x, y_empty)))
})
