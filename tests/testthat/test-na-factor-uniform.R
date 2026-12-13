# Missing values and factors behave the same way in every fitter that has
# `na.action = c("impute", "omit")`: ares, krls, ols, logreg, bgam, bart,
# plda, enet, lda, qda and cart, through the formula and the data-frame
# interface.
#
#   * a missing numeric value takes the column median, a missing factor (or
#     character) value the column's most frequent level;
#   * "omit" drops the incomplete rows (and their weights);
#   * a fit that imputed anything stores a fill value for every predictor, so
#     predict() fills missing values in newdata; any other fit returns NA for
#     an incomplete row;
#   * a missing response is an error.

na_reg <- c("ares", "krls", "ols", "bgam", "bart")
na_cls <- c("logreg", "plda", "enet", "lda", "qda", "cart")
na_xv <- c("x1", "x2", "f", "s")

na_data <- function() {
  set.seed(11)
  n <- 180
  f <- sample(rep(c("a", "b", "c"), times = c(54, 72, 54)))   # "b" is the mode, not the reference
  s <- sample(rep(c("u", "v"), times = c(108, 72)))
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), f = factor(f), s = s, stringsAsFactors = FALSE)
  d$y <- d$x1 - 0.5 * d$x2 + (d$f == "b") + 0.5 * (d$s == "v") + rnorm(n)
  d$yb <- factor(ifelse(d$y > stats::median(d$y), "hi", "lo"))
  d
}

na_fit <- function(nm, d, iface, ...) {
  f <- get(nm, envir = asNamespace("roadrunner"))
  resp <- if (nm %in% na_reg) "y" else "yb"
  # fitters that draw cross-validation folds get a fixed seed
  fd <- get(paste0(nm, ".default"), envir = asNamespace("roadrunner"))
  sd <- intersect(c("seed", "seed.cv"), names(formals(fd)))
  extra <- structure(as.list(rep(1, length(sd))), names = sd)
  # a short sampler run keeps the bart fits quick; the seed makes them exact
  if (nm == "bart") extra <- c(extra, list(n.trees = 20, n.samples = 40, n.burn = 20))
  if (iface == "formula") {
    fml <- stats::as.formula(paste(resp, "~ x1 + x2 + f + s"))
    do.call(f, c(list(fml, d), extra, list(...)))
  } else {
    do.call(f, c(list(d[intersect(na_xv, names(d))], d[[resp]]), extra, list(...)))
  }
}

na_pred <- function(m, nd, iface) {
  nd <- if (iface == "formula") nd else nd[intersect(na_xv, names(nd))]
  p <- predict(m, nd)
  if (is.list(p) && !is.data.frame(p)) p <- if (!is.null(p$posterior)) p$posterior else p[[1L]]
  if (is.factor(p)) p <- as.character(p)
  unname(p)
}
na_rows <- function(p) if (is.matrix(p)) rowSums(is.na(p)) > 0 else is.na(p)

for (nm in c(na_reg, na_cls)) for (iface in c("formula", "data frame")) {
  lab <- paste0(nm, " (", iface, ")")

  test_that(paste(lab, "fills a missing factor value with the most frequent level"), {
    d <- na_data()
    nd <- d[151:180, ]
    tr <- d[1:150, ]
    d_na <- tr
    d_na$f[c(3, 9, 27, 41, 77)] <- NA
    d_na$s[c(5, 9, 60)] <- NA
    d_na$x1[c(4, 50, 101)] <- NA
    d_fill <- d_na
    d_fill$f[is.na(d_fill$f)] <- "b"
    d_fill$s[is.na(d_fill$s)] <- "u"
    d_fill$x1[is.na(d_fill$x1)] <- stats::median(d_na$x1, na.rm = TRUE)
    expect_identical(names(which.max(table(d_na$f))), "b")
    w <- capture_warnings(m_na <- na_fit(nm, d_na, iface))
    expect_true(any(grepl("most frequent level", w)))
    expect_true(any(grepl("median-imputed", w)))
    m_fill <- na_fit(nm, d_fill, iface)
    expect_equal(na_pred(m_na, nd, iface), na_pred(m_fill, nd, iface))
  })

  test_that(paste(lab, "breaks a tie between levels by level order"), {
    d <- na_data()[1:150, ]
    d$f <- factor(rep(c("a", "b", "c"), each = 50))
    d$f[c(1, 2, 51, 52, 101:110)] <- NA      # a 48, b 48, c 40
    d_fill <- d
    d_fill$f[is.na(d_fill$f)] <- "a"
    m_na <- suppressWarnings(na_fit(nm, d, iface))
    m_fill <- na_fit(nm, d_fill, iface)
    nd <- na_data()[151:180, ]
    expect_equal(na_pred(m_na, nd, iface), na_pred(m_fill, nd, iface))
  })

  test_that(paste(lab, "omit drops incomplete rows"), {
    d <- na_data()
    nd <- d[151:180, ]
    d_na <- d[1:150, ]
    d_na$f[c(3, 9, 27)] <- NA
    d_na$s[c(5, 60)] <- NA
    d_na$x1[c(4, 50)] <- NA
    cc <- stats::complete.cases(d_na[na_xv])
    w <- capture_warnings(m_om <- na_fit(nm, d_na, iface, na.action = "omit"))
    expect_true(any(grepl("dropped", w)))
    m_cc <- na_fit(nm, d_na[cc, ], iface)
    expect_equal(na_pred(m_om, nd, iface), na_pred(m_cc, nd, iface))
    f <- get(paste0(nm, ".default"), envir = asNamespace("roadrunner"))
    if ("weights" %in% names(formals(f))) {
      w <- seq(0.5, 1.5, length.out = 150)
      m_om <- suppressWarnings(na_fit(nm, d_na, iface, na.action = "omit", weights = w))
      m_cc <- na_fit(nm, d_na[cc, ], iface, weights = w[cc])
      expect_equal(na_pred(m_om, nd, iface), na_pred(m_cc, nd, iface))
    }
  })

  test_that(paste(lab, "a fit that imputed fills every kind of missing value at predict"), {
    d <- na_data()
    tr <- d[1:150, ]
    nd <- d[151:156, ]
    nd$x1[1] <- NA
    nd$f[2] <- NA
    nd$s[3] <- NA
    nd_fill <- nd
    nd_fill$f[2] <- "b"
    nd_fill$s[3] <- "u"
    only_f <- tr
    only_f$f[c(3, 9, 27)] <- NA
    only_x <- tr
    only_x$x1[c(4, 50, 101)] <- NA
    for (case in list(only_f, only_x)) {
      m <- suppressWarnings(na_fit(nm, case, iface))
      nd_fill$x1[1] <- stats::median(case$x1, na.rm = TRUE)
      w <- capture_warnings(p <- na_pred(m, nd, iface))
      expect_true(any(grepl("newdata", w)))
      expect_false(any(na_rows(p)))
      expect_equal(p, na_pred(m, nd_fill, iface))
    }
  })

  test_that(paste(lab, "a fit without missing values returns NA for incomplete rows"), {
    d <- na_data()
    nd <- d[151:156, ]
    nd$x1[1] <- NA
    nd$f[2] <- NA
    nd$s[3] <- NA
    for (act in c("impute", "omit")) {
      m <- na_fit(nm, d[1:150, ], iface, na.action = act)
      w <- capture_warnings(p <- na_pred(m, nd, iface))
      expect_true(any(grepl("NA predictions", w)))
      expect_identical(unname(na_rows(p)), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
      p_ok <- na_pred(m, d[154:156, ], iface)
      expect_equal(if (is.matrix(p)) p[4:6, , drop = FALSE] else p[4:6], p_ok)
    }
  })

  test_that(paste(lab, "a missing response is an error"), {
    d <- na_data()[1:150, ]
    d$y[7] <- NA
    d$yb[7] <- NA
    expect_error(suppressWarnings(na_fit(nm, d, iface)))
  })
}

for (nm in setdiff(c(na_reg, na_cls), "cart")) for (enc in c("means", "integer")) {
  test_that(paste0(nm, " (data frame, encoding = \"", enc, "\") follows the same rules"), {
    d <- na_data()
    d$s <- NULL       # a two-level column gives collinear "means" columns
    nd <- d[151:180, ]
    d_na <- d[1:150, ]
    d_na$f[c(3, 9, 27, 41, 77)] <- NA
    d_fill <- d_na
    d_fill$f[is.na(d_fill$f)] <- "b"
    m_na <- suppressWarnings(na_fit(nm, d_na, "data frame", encoding = enc))
    m_fill <- na_fit(nm, d_fill, "data frame", encoding = enc)
    expect_equal(na_pred(m_na, nd, "data frame"), na_pred(m_fill, nd, "data frame"))
    m_om <- suppressWarnings(na_fit(nm, d_na, "data frame", encoding = enc, na.action = "omit"))
    m_cc <- na_fit(nm, d_na[!is.na(d_na$f), ], "data frame", encoding = enc)
    expect_equal(na_pred(m_om, nd, "data frame"), na_pred(m_cc, nd, "data frame"))
    nd2 <- nd[1:4, ]
    nd2$f[2] <- NA
    p <- suppressWarnings(na_pred(m_cc, nd2, "data frame"))
    expect_identical(unname(na_rows(p)), c(FALSE, TRUE, FALSE, FALSE))
    p <- suppressWarnings(na_pred(m_na, nd2, "data frame"))
    expect_false(any(na_rows(p)))
  })
}

test_that("ares keeps its stored medians aligned when it drops a constant column", {
  set.seed(4)
  x <- cbind(a = rnorm(120), k = 1, b = rnorm(120, 10))
  y <- x[, "a"] + 0.5 * x[, "b"] + rnorm(120, sd = 0.2)
  x[c(3, 30), "b"] <- NA
  m <- suppressWarnings(ares(x, y))
  expect_identical(names(m$na.medians), c("a", "b"))
  nd <- x[101:104, c("a", "b")]
  nd[2, "b"] <- NA
  nd_fill <- nd
  nd_fill[2, "b"] <- stats::median(x[, "b"], na.rm = TRUE)
  expect_equal(suppressWarnings(predict(m, nd)), predict(m, nd_fill))
})
