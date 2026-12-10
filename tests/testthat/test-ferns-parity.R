# Agreement with the rFerns package. Random streams differ, so exact checks
# use fits that do not depend on the random draws.

ferns_first_full_bag <- function(fit_one) {
  # first seed whose single bootstrap sample holds every row exactly once
  for (s in 1:400) {
    f <- fit_one(s)
    if (!is.null(f)) return(f)
  }
  NULL
}

test_that("scores equal rFerns' when the partition and the bag are fixed", {
  skip_if_not_installed("rFerns")
  rFerns <- getExportedValue("rFerns", "rFerns")
  designs <- list(
    list(x = data.frame(a = factor(c("u", "u", "v", "v"))),
         y = factor(c("A", "B", "A", "C")), depth = 1),
    list(x = data.frame(a = factor(c("u", "v", "v", "u", "v"))),
         y = factor(c("A", "A", "B", "A", "B")), depth = 2)
  )
  for (d in designs) {
    # a two-level factor admits one partition, so every fern splits alike;
    # with one fern and every row in the bag once, the scores are fixed
    ref <- ferns_first_full_bag(function(s) {
      set.seed(s)
      m <- rFerns(d$x, d$y, ferns = 1, depth = d$depth, threads = 1)
      if (all(is.na(m$oobScores))) m else NULL
    })
    got <- ferns_first_full_bag(function(s) {
      f <- ferns(d$x, d$y, ferns = 1, depth = d$depth, seed = s, nthreads = 1)
      if (all(f$oob_n == 0L)) f else NULL
    })
    expect_false(is.null(ref))
    expect_false(is.null(got))
    want <- unname(as.matrix(stats::predict(ref, d$x, scores = TRUE)))
    expect_equal(unname(predict(got, d$x, type = "scores")), want, tolerance = 1e-12)
  }
})

test_that("out-of-bag error and score scale agree loosely with rFerns", {
  skip_if_not_installed("rFerns")
  rFerns <- getExportedValue("rFerns", "rFerns")
  set.seed(10)
  n <- 200
  two <- data.frame(a = rnorm(n), b = rnorm(n), c = runif(n),
                    f = factor(sample(c("p", "q", "r"), n, TRUE)))
  two_y <- factor(ifelse(two$a + two$b + (two$f == "p") + rnorm(n, sd = 0.5) > 0.3, "yes", "no"))
  sets <- list(list(x = iris[1:4], y = iris$Species, tol = 0.03),
               list(x = two, y = two_y, tol = 0.05))
  for (d in sets) {
    err_rr <- err_rf <- mx_rr <- mx_rf <- numeric(5)
    for (s in 1:5) {
      f <- ferns(d$x, d$y, ferns = 500, depth = 5, seed = s, nthreads = 2)
      set.seed(s)
      m <- rFerns(d$x, d$y, ferns = 500, depth = 5, threads = 1)
      err_rr[s] <- f$oob_error
      err_rf[s] <- m$oobErr
      mx_rr[s] <- stats::median(apply(f$oob_scores, 1, max))
      mx_rf[s] <- stats::median(apply(as.matrix(stats::predict(m, scores = TRUE)), 1, max))
    }
    expect_lt(abs(mean(err_rr) - mean(err_rf)), d$tol)
    expect_lt(abs(mean(mx_rr) / mean(mx_rf) - 1), 0.25)
  }
})

test_that("ordered factors split by level subset match rFerns on non-monotone signal", {
  skip_if_not_installed("rFerns")
  rFerns <- getExportedValue("rFerns", "rFerns")
  acc <- matrix(NA_real_, 4, 3, dimnames = list(NULL, c("rFerns", "subset", "threshold")))
  for (s in 1:4) {
    set.seed(100 + s)
    n <- 300
    o <- factor(sample(1:6, n, TRUE), levels = 1:6, ordered = TRUE)
    x <- data.frame(o = o, z1 = rnorm(n), z2 = rnorm(n))
    # odd levels against even ones: no threshold on the order separates them
    y <- factor(ifelse(runif(n) < ifelse(as.integer(o) %% 2 == 1, 0.8, 0.2), "yes", "no"))
    set.seed(s)
    acc[s, "rFerns"] <- 1 - rFerns(x, y, ferns = 300, depth = 5, threads = 1)$oobErr
    acc[s, "subset"] <- 1 - ferns(x, y, ferns = 300, depth = 5, seed = s, nthreads = 1)$oob_error
    acc[s, "threshold"] <- 1 - ferns(x, y, ferns = 300, depth = 5, ordered = "threshold",
                                     seed = s, nthreads = 1)$oob_error
  }
  m <- colMeans(acc)
  expect_lt(abs(m[["subset"]] - m[["rFerns"]]), 0.05)
  expect_gt(m[["subset"]] - m[["threshold"]], 0.05)
})
