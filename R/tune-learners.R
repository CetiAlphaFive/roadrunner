# ============================================================================
#  What rr_tune() knows about each learner
# ============================================================================
#
# An entry of .tune_learners:
#   task(y, args)      "reg", "bin", or "class" (two or more classes)
#   auto_metric        metric for classes when none is asked for
#   space(ctx)         default search space for the data
#   start(ctx)         the learner's own default settings, as values of the space
#   defaults(ctx)      optional: arguments to add, so that the held-out fits and the final
#                      fit resolve their data-dependent defaults alike
#   whole(ctx)         optional: can a setting be scored on all rows at once (out of bag,
#                      leave one out, the fitter's own cross-validation)?
#   own_split          TRUE when the fitter's own cross-validation also takes one validation set
#   own_cv             TRUE when `whole` is the fitter's own cross-validation on our folds
#   whole_label        how to describe that in print()
#   score(ctx, P, folds, share)
#                      one list of cells (one per fold) for each setting in P; see
#                      .tune_combine() for what a cell is
#   fit(ctx, x, y, a)  the fit with arguments a
#   weights_arg, seed_arg, threads_arg, refuse, quiet
#                      argument names; `refuse`: arguments that make no sense with tuning;
#                      `quiet`: arguments replaced while searching (costly extras off);
#                      `cap`: numbers that are at most this while searching
#   batch              settings of a grid to score at a time, in place of the control's `batch`
#   prefer(P, loss, best)  optional: the trial to choose, given the settings and losses of all
#   finish(best)       optional: the settings found, as the arguments to report and to fit with
#   steady             TRUE: prefer the defaults to a setting whose gain rests on one fold

.tune_classes <- function(y, args) if (is.numeric(y)) "reg" else "class"
.tune_family <- function(y, args) if (identical(args$family, "binomial")) "bin" else "reg"

# Predictions as the loss takes them: numbers, probabilities of the second class, or a
# matrix with one column per class of the full data.
.tune_align <- function(ctx, p, cols = colnames(p)) {
  if (ctx$task == "reg") return(as.numeric(p))
  if (is.null(dim(p)) || ncol(p) == 1L) return(as.numeric(p))
  if (length(dim(p)) == 3L) {
    cols <- dimnames(p)[[2L]]
    p <- matrix(p, dim(p)[1L], dim(p)[2L])
  }
  if (!is.null(cols)) {
    q <- matrix(0, nrow(p), length(ctx$lev))
    j <- match(cols, ctx$lev)
    q[, j[!is.na(j)]] <- p[, !is.na(j)]
    p <- q
  }
  if (ctx$task == "bin") p[, 2L] else p
}

.tune_loss <- function(ctx, p, rows) {
  ok <- if (is.matrix(p)) !is.na(rowSums(p)) else !is.na(p)
  # a learner that leaves rows with missing predictors unpredicted (na.action = "omit") is
  # scored on the others
  if (!any(ok)) return(NA_real_)
  if (!all(ok)) {
    p <- if (is.matrix(p)) p[ok, , drop = FALSE] else p[ok]
    rows <- rows[ok]
  }
  ctx$metric$loss(ctx$ys[rows], p, ctx$ws[rows])
}

.tune_quietly <- function(expr) suppressWarnings(suppressMessages(expr))

.tune_args <- function(ctx, P, rows = NULL) {
  a <- ctx$args
  q <- ctx$L$quiet
  a[names(q)] <- q
  q <- ctx$L$cap
  for (nm in names(q)) if (is.null(a[[nm]]) || a[[nm]] > q[[nm]]) a[[nm]] <- q[[nm]]
  a[names(P)] <- P
  if (!is.null(ctx$w)) a[[ctx$L$weights_arg]] <- if (is.null(rows)) ctx$w else ctx$w[rows]
  # a learner that leaves whole clusters out inside its own fit (krls) gets those of its rows
  ca <- .tune_cluster_arg(ctx)
  if (!is.null(ca)) a[[ca]] <- if (is.null(rows)) ctx$cluster else ctx$cluster[rows]
  a
}
.tune_cluster_arg <- function(ctx) if (!is.null(ctx$cluster) && is.function(ctx$L$cluster_arg)) ctx$L$cluster_arg(ctx)

# The rows of a trial scored on all rows at once: all of them, or a random share.
.tune_rows <- function(ctx, share) {
  if (share >= 1) return(seq_len(ctx$n))
  sort(order(tune_unif_cpp(ctx$n, ctx$seed, 0L))[seq_len(max(10L, ceiling(share * ctx$n)))])
}

# Fit, predict, score: works for every learner with `fit` and `pred`.
.tune_score_folds <- function(ctx, P, folds, share) {
  lapply(P, function(p) {
    bad <- FALSE
    lapply(folds, function(f) {
      if (bad) return(simpleError("an earlier fold failed"))
      r <- tryCatch(.tune_quietly({
        m <- ctx$L$fit(ctx, ctx$x[f$train, , drop = FALSE], ctx$y[f$train],
                       .tune_args(ctx, p, f$train))
        list(loss = .tune_loss(ctx, .tune_align(ctx, ctx$L$pred(m, ctx$x[f$test, , drop = FALSE], ctx)),
                               f$test))
      }), error = function(e) e)
      if (inherits(r, "error")) bad <<- TRUE
      r
    })
  })
}

.tune_custom <- function(l) {
  list(task = .tune_classes, auto_metric = "logloss", space = function(ctx) list(),
       start = function(ctx) list(), weights_arg = "weights",
       fit = function(ctx, x, y, a) {
         w <- a$weights
         a$weights <- NULL
         m <- do.call(l$fit, c(list(x, y, w), a))
         if (isTRUE(ctx$final)) list(object = m, predict = l$predict) else m
       },
       pred = function(m, x, ctx) l$predict(m, x),
       score = .tune_score_folds)
}

# ---- boosted_trees ------------------------------------------------------------

.tune_bt_score <- function(ctx, P, folds, share) {
  E <- ctx$pre
  # with an `eval_set`, `iterations` is an upper limit, as in a fit without tuning
  given <- (!is.null(ctx$args$iterations) && !isTRUE(ctx$rounds_to_best)) || !is.null(P[[1L]]$iterations)
  pars <- lapply(P, function(p) tryCatch({
    a <- .tune_args(ctx, p)
    if (is.null(a$iterations)) a$iterations <- 2000L
    wait <- if (given) 0L else a$early_stopping_rounds %||% 50L
    a[c("early_stopping_rounds", "weights", "nthreads", "cat_features", "loss_function",
        "use_best_model")] <- NULL
    .bt_params(a, ctx$nfit, E$loss, od_wait = wait)
  }, error = function(e) e))
  ok <- which(!vapply(pars, inherits, NA, "error"))
  K <- length(folds)
  native <- (E$loss == "RMSE" && ctx$metric$name == "rmse") ||
    (E$loss == "Logloss" && ctx$metric$name == "logloss")
  out <- lapply(pars, function(p) if (inherits(p, "error")) rep(list(p), K) else vector("list", K))
  if (!length(ok)) return(out)
  jp <- rep(seq_along(ok), each = K)
  jf <- rep(seq_len(K), length(ok))
  r <- boost_cv_cpp(E$xf, E$xc, E$ccard, E$y, ctx$ws, pars[ok],
                    lapply(folds, function(f) list(f$train - 1L, f$test - 1L)),
                    jp - 1L, jf - 1L, !native, ctx$nthreads)
  for (j in seq_along(jp)) {
    h <- r$history[[j]]
    if (E$loss == "RMSE") h <- h^2
    out[[ok[jp[j]]]][[jf[j]]] <-
      if (native && given) list(loss = h[length(h)])
      else if (native) list(curve = h, at = function(i) list(iterations = as.integer(i)))
      else {
        q <- r$link[[j]]
        if (E$loss == "Logloss") q <- stats::plogis(q)
        list(loss = .tune_loss(ctx, q, folds[[jf[j]]]$test),
             found = if (!given) list(iterations = which.min(h)))
      }
  }
  out
}

# ---- ares: one forward pass for all values of nk and penalty at a degree --------------

.tune_ares_score <- function(ctx, P, folds, share) {
  a <- ctx$args
  own <- c("degree", "nk", "penalty")
  if (!all(names(P[[1L]]) %in% own) || (a$pmethod %||% "backward")[1L] != "backward" ||
      isTRUE(a$nfold > 0))
    return(.tune_score_folds(ctx, P, folds, share))
  p <- .tune_ares_start(ctx)
  get1 <- function(q, nm) as.numeric(q[[nm]] %||% a[[nm]] %||% switch(nm, degree = 1,
    nk = p$nk, penalty = if (get1(q, "degree") > 1) 3 else 2))
  S <- as.data.frame(lapply(stats::setNames(nm = own), function(nm) vapply(P, get1, 1, nm = nm)))
  out <- rep(list(vector("list", length(folds))), length(P))
  for (d in unique(S$degree)) {
    i <- which(S$degree == d)
    for (k in seq_along(folds)) {
      f <- folds[[k]]
      r <- tryCatch(.tune_quietly({
        b <- .tune_args(ctx, list(), f$train)
        b[own] <- NULL
        m <- do.call(ares.default, c(list(x = ctx$x[f$train, , drop = FALSE], y = ctx$y[f$train]), b,
                                     list(degree = d, .path = S[i, c("nk", "penalty")])))
        q <- m$predict(ctx$x[f$test, , drop = FALSE])
        lapply(seq_along(i), function(j) list(loss = .tune_loss(ctx, q[, j], f$test)))
      }), error = function(e) rep(list(e), length(i)))
      for (j in seq_along(i)) out[[i[j]]][[k]] <- r[[j]]
    }
  }
  out
}
.tune_ares_start <- function(ctx) list(
  penalty = if ((ctx$args$degree %||% 1) > 1) 3 else 2,
  nk = min(200, max(20, 2 * ncol(ctx$x))) + 1)

# ---- bart: the fits of a batch side by side ------------------------------------

.tune_bart_score <- function(ctx, P, folds, share) {
  jobs <- expand.grid(f = seq_along(folds), p = seq_along(P))
  call_bart <- function(j, engine) {
    f <- folds[[jobs$f[j]]]
    do.call(bart.default, c(list(x = ctx$x[f$train, , drop = FALSE], y = ctx$y[f$train]),
                            .tune_args(ctx, P[[jobs$p[j]]], f$train), list(.engine = engine)))
  }
  # bart() prepares the arguments of its engine and stops there; the engine runs all fits;
  # then bart() is called again and handed its result.
  a <- lapply(seq_len(nrow(jobs)), function(j) tryCatch(
    .tune_quietly(call_bart(j, function(args)
      stop(structure(class = c("rr_bart_args", "condition"),
                     list(message = "", call = NULL, args = args))))),
    rr_bart_args = function(cn) cn$args, error = function(e) e))
  ok <- which(!vapply(a, inherits, NA, "error"))
  res <- vector("list", length(a))
  res[ok] <- bart_many_cpp(a[ok], ctx$nthreads)
  cells <- lapply(seq_along(a), function(j) {
    if (inherits(a[[j]], "error")) return(a[[j]])
    test <- folds[[jobs$f[j]]]$test
    tryCatch(.tune_quietly({
      m <- call_bart(j, function(args) res[[j]])
      list(loss = .tune_loss(ctx, as.numeric(stats::predict(m, ctx$x[test, , drop = FALSE],
                                                           nthreads = ctx$nthreads)), test))
    }), error = function(e) e)
  })
  unname(split(cells, jobs$p))
}

# ---- learners scored on all rows at once -----------------------------------------

.tune_each_whole <- function(f) function(ctx, P, folds, share) {
  if (!ctx$whole) return(.tune_score_folds(ctx, P, folds, share))
  rows <- .tune_rows(ctx, share)
  lapply(P, function(p) list(tryCatch(.tune_quietly(f(ctx, p, rows)), error = function(e) e)))
}
.tune_sub <- function(ctx, rows) if (length(rows) == ctx$n) ctx$x else ctx$x[rows, , drop = FALSE]

.tune_frf_whole <- function(ctx, p, rows) {
  a <- .tune_args(ctx, p, rows)
  a$write.forest <- FALSE
  if (ctx$task != "reg") a$probability <- TRUE
  for (nm in c("clusters", "case.weights"))
    if (length(a[[nm]]) == ctx$n) a[[nm]] <- a[[nm]][rows]
  m <- ctx$L$fit(ctx, .tune_sub(ctx, rows), ctx$y[rows], a)
  q <- if (ctx$task == "reg") m$predictions else m$probabilities
  if (!is.null(m$na.action)) rows <- rows[-as.integer(m$na.action)]
  list(loss = .tune_loss(ctx, .tune_align(ctx, q), rows))
}

.tune_ferns_whole <- function(ctx, p, rows) {
  m <- ctx$L$fit(ctx, .tune_sub(ctx, rows), ctx$y[rows], .tune_args(ctx, p))
  if (ctx$metric$name == "error")
    return(list(loss = mean(m$oob_class != as.character(ctx$y[rows]), na.rm = TRUE)))
  list(loss = .tune_loss(ctx, .tune_align(ctx, stats::predict(m, type = "prob"), ctx$lev), rows))
}

.tune_krls_whole <- function(ctx, p, rows) {
  y <- ctx$ys[rows]
  m <- ctx$L$fit(ctx, .tune_sub(ctx, rows), y, .tune_args(ctx, p))
  # Looe is the sum of squared leave-one-out errors of y / sd(y), times sd(y)
  y <- as.numeric(m$y)
  list(loss = as.numeric(m$Looe) * stats::sd(y) / length(y))
}

# Are there squares to try for this x, and interactions? The latter not when they would make
# it too large: over 5,000 columns, or 2e7 values.
.tune_enet_added <- function(x) {
  if (is.data.frame(x)) {
    cat <- vapply(x, function(v) is.factor(v) || is.character(v) || is.logical(v), NA)
    p <- sum(vapply(x[cat], function(v) length(unique(v[!is.na(v)])) - 1, 1)) + sum(!cat)
    many <- function(v) length(unique(v[!is.na(v)])) > 2L
    squares <- any(vapply(x[!cat], many, NA))
  } else {
    p <- ncol(x)
    squares <- any(.enet_column_info(if (inherits(x, "sparseMatrix")) .enet_as_csc(x) else x)$values > 2L,
                   na.rm = TRUE)
  }
  k <- p * (p + 3) / 2
  list(squares = squares, interactions = p > 1 && k <= 5000 && k * nrow(x) <= 2e7)
}

# enet()'s measure for a metric, and the factor between the two
.tune_enet_measure <- function(ctx) {
  two <- if (ctx$task == "bin") 0.5 else 1
  switch(ctx$metric$name, rmse = list("mse", 1), mae = if (ctx$task == "reg") list("mae", 1),
         poisson = if (identical(ctx$args$family, "poisson")) list("deviance", 1),
         logloss = list("deviance", 0.5), brier = list("mse", two), error = list("class", 1),
         auc = list("auc", 1))
}
.tune_enet_whole <- function(ctx, p, rows) {
  a <- .tune_args(ctx, p, rows)
  a$foldid <- (a$foldid %||% ctx$foldid)[rows]
  ms <- .tune_enet_measure(ctx)
  a$type.measure <- ms[[1L]]
  # several times faster than enet()'s own 1e-7, for a loss within about 0.1%
  a$thresh <- a$thresh %||% 1e-5
  if (!is.null(a$offset)) a$offset <- a$offset[rows]
  m <- do.call(enet.default, c(list(x = .tune_sub(ctx, rows), y = ctx$y[rows]), a))
  v <- .enet_at_index(m)$cvm[[1L]]
  list(loss = if (ms[[1L]] == "auc") 1 - v else v * ms[[2L]])
}

# A path of lambda from one fit per split; the held-out rows choose the point on it.
.tune_enet_path <- function(ctx, P, folds, share) {
  lapply(P, function(p) {
    lam <- NULL
    lapply(folds, function(f) tryCatch(.tune_quietly({
      a <- .tune_args(ctx, p, f$train)
      a[c("foldid", "type.measure", "keep")] <- NULL
      a$nfolds <- 0L
      if (!is.null(lam)) a$lambda <- lam
      m <- do.call(enet.default, c(list(x = ctx$x[f$train, , drop = FALSE], y = ctx$y[f$train]), a))
      if (is.null(lam)) lam <<- m$lambda
      # one column (or, for three or more classes, one slice) per lambda
      q <- stats::predict(m, ctx$x[f$test, , drop = FALSE], s = m$lambda, type = "response")
      slice <- length(dim(q)) == 3L
      list(curve = vapply(seq_along(m$lambda), function(i)
             .tune_loss(ctx, .tune_align(ctx, if (slice) q[, , i, drop = FALSE] else q[, i]), f$test), 1),
           at = function(i) list(lambda = lam[i]))
    }), error = function(e) e))
  })
}

.tune_bgam_whole <- function(ctx, p, rows) {
  a <- .tune_args(ctx, p, rows)
  a$mstop_max <- a$mstop_max %||% .tune_bgam_max(a$nu %||% 0.1)
  a$foldid <- ctx$foldid[rows]
  m <- do.call(bgam.default, c(list(x = .tune_sub(ctx, rows), y = ctx$y[rows]), a))
  i <- which.min(m$cv$cv_loss)
  v <- m$cv$cv_loss[i]
  list(loss = if (ctx$metric$name == "logloss") v / 2 else v,
       found = list(mstop = as.integer(m$cv$grid[i])))
}
# as many rounds as 800 at the default step size
.tune_bgam_max <- function(nu) as.integer(min(3000, max(200, 10 * round(8 / nu))))

# ---- the table -----------------------------------------------------------------

.tune_plain_fit <- function(name, xname = "x") function(ctx, x, y, a) {
  do.call(.tune_fitter(name), c(stats::setNames(list(x, y), c(xname, "y")), a))
}
.tune_resp <- function(m, x, ctx) stats::predict(m, newdata = x, type = "response")

.tune_learners <- list(
  boosted_trees = list(
    task = function(y, args) {
      l <- args$loss_function
      if (is.null(l)) if (is.numeric(y)) "reg" else "bin"
      else if (identical(l, "Logloss")) "bin" else "reg"
    },
    auto_metric = "logloss",
    defaults = function(ctx) {
      s <- names(ctx$control_space)
      list(learning_rate = if (!is.null(s) && !"learning_rate" %in% s)
             .bt_learning_rate(ctx$nfit, ctx$args$iterations %||% 1000L,
                               if (ctx$task == "reg") "RMSE" else "Logloss", isTRUE(ctx$rounds_to_best)),
           # the default depends on the number of rounds, which is not known yet
           max_ctr_complexity = if (!"max_ctr_complexity" %in% s) 4L)
    },
    prep = function(ctx) {
      enc <- .bt_encode(ctx$x, ctx$args$cat_features)
      if (any(is.infinite(enc$xf))) stop("boosted_trees: x has infinite values.", call. = FALSE)
      list(xf = enc$xf, xc = enc$xc, ccard = as.integer(lengths(enc$info$levels)),
           y = ctx$ys + 0, loss = if (ctx$task == "reg") "RMSE" else "Logloss")
    },
    space = function(ctx) {
      list(learning_rate = rr_num(0.01, 0.3, log = TRUE), depth = rr_int(1, 8),
           l2_leaf_reg = rr_num(0.3, 30, log = TRUE), random_strength = rr_num(0, 3),
           subsample = rr_num(0.5, 1), rsm = rr_num(0.4, 1),
           score_function = rr_cat("Cosine", "L2"))
    },
    start = function(ctx) list(
      learning_rate = .bt_learning_rate(ctx$nfit, 1000, if (ctx$task == "reg") "RMSE" else "Logloss",
                                        isTRUE(ctx$rounds_to_best)),
      subsample = if (ctx$nfit < 125) 1 else 0.8),
    score = .tune_bt_score, fit = .tune_plain_fit("boosted_trees"),
    weights_arg = "weights", seed_arg = "seed", refuse = c("eval_set")),

  frf = list(
    task = .tune_classes, auto_metric = "brier",
    whole = function(ctx) TRUE, whole_label = "out-of-bag rows",
    space = function(ctx) {
      p <- ncol(ctx$x)
      s <- list(mtry = if (p > 1L) rr_int(1, p, log = p > 20L),
                min.node.size = rr_int(1, max(10, min(200, ctx$nfit %/% 10)), log = TRUE),
                sample.fraction = rr_num(0.2, 1),
                splitrule = if (ctx$task == "reg") rr_cat("variance", "extratrees")
                            else rr_cat("gini", "extratrees"))
      s[!vapply(s, is.null, NA)]
    },
    start = function(ctx) {
      p <- ncol(ctx$x)
      reg <- ctx$task == "reg"
      list(mtry = min(p, if (reg) max(ceiling(sqrt(p)), floor(p / 3)) else max(floor(sqrt(p)), 2)),
           min.node.size = if (reg) 5L else if (isTRUE(ctx$args$probability)) 10L else 1L,
           sample.fraction = 1, splitrule = if (reg) "variance" else "gini")
    },
    score = .tune_each_whole(.tune_frf_whole),
    fit = function(ctx, x, y, a) do.call(frf, c(list(x = x, y = y), a)),
    pred = function(m, x, ctx) if (ctx$task == "reg") stats::predict(m, x)$predictions
           else stats::predict(m, x, type = "prob")$predictions,
    weights_arg = "sample.weights", seed_arg = "seed", threads_arg = "num.threads",
    refuse = c("tune.parameters", "inbag", "holdout", "time.interest", "status.variable.name",
               "dependent.variable.name"),
    quiet = list(importance = "none"), cap = list(num.trees = 250)),

  bart = list(
    task = .tune_family, auto_metric = "logloss",
    space = function(ctx) list(k = rr_num(0.7, 7, log = TRUE), power = rr_num(0.5, 4),
                               base = rr_num(0.3, 0.99), n.trees = c(50, 100, 200)),
    start = function(ctx) list(),
    score = .tune_bart_score, fit = .tune_plain_fit("bart"),
    weights_arg = "weights", seed_arg = "seed", cap = list(n.samples = 300L)),

  ares = list(
    task = .tune_family,
    auto_metric = "logloss",
    # 36 settings at most, scored together
    space = function(ctx) {
      nk <- .tune_ares_start(ctx)$nk
      s <- list(degree = if (ncol(ctx$x) > 1L) c(1, 2), penalty = c(1, 1.5, 2, 3, 4, 6),
                nk = unique(pmin(c(round(nk / 2), nk, 2 * nk), 201)))
      s[!vapply(s, is.null, NA)]
    },
    start = .tune_ares_start, batch = Inf, steady = TRUE,
    score = .tune_ares_score, fit = .tune_plain_fit("ares"), pred = .tune_resp,
    weights_arg = "weights", seed_arg = "seed.cv", refuse = "autotune",
    quiet = list(n.boot = 0L, varmod = "none")),

  krls = list(
    task = function(y, args) if (identical(args$loss, "logistic")) "bin" else "reg",
    auto_metric = "logloss",
    whole = function(ctx) ctx$metric$name == "rmse" && is.null(ctx$w) &&
      !identical(ctx$args$approx, "nystrom"),
    whole_label = "leave-one-out",
    # ard.alpha > 0 gives each column a width of its own, 0 the same one to all
    defaults = function(ctx) {
      widths <- if (is.null(ctx$control_space)) .tune_krls_widths(ctx) else "ard.alpha" %in% names(ctx$control_space)
      if (widths) list(ard = "cheap")
    },
    space = function(ctx) {
      if (.tune_krls_poly(ctx)) return(list(poly_c = rr_num(0, 8)))
      if (identical(ctx$args$whichkernel, "linear")) return(list())
      s <- .tune_krls_sigma(ctx)
      c(list(sigma = rr_num(signif(s / 30, 3), signif(s * 10, 3), log = TRUE)),
        if (.tune_krls_widths(ctx)) list(ard.alpha = c(0, 0.5, 1)))
    },
    start = function(ctx) list(sigma = if (!.tune_krls_poly(ctx)) .tune_krls_sigma(ctx), ard.alpha = 0, poly_c = 1),
    # Of the trials within 1% of the best, the one with the widest kernel. With little signal
    # a very narrow kernel scores as well as any: it reproduces the training rows and predicts
    # the mean elsewhere.
    prefer = function(P, loss, best) {
      width <- vapply(P, function(p) as.numeric(p$sigma %||% NA)[1L], 0)
      if (is.na(width[best])) return(best)
      near <- which(!is.na(loss) & loss <= loss[best] + 0.01 * abs(loss[best]))
      near[order(-width[near], loss[near])][1L]
    },
    # `ard` goes with ard.alpha, so that the settings found work on their own
    finish = function(best) {
      if (is.null(best$ard.alpha)) return(best)
      if (best$ard.alpha > 0) return(c(best, list(ard = "cheap")))
      best$ard.alpha <- NULL
      c(best, list(ard = "none"))
    },
    score = .tune_each_whole(.tune_krls_whole), fit = .tune_plain_fit("krls", "X"),
    pred = function(m, x, ctx) {
      p <- stats::predict(m, newdata = x, type = if (ctx$task == "bin") "prob" else "response")
      if (is.list(p)) p$fit else p
    },
    # krls(cluster = ) leaves whole clusters out when it chooses lambda (least squares; not
    # with the criteria that leave no rows out)
    cluster_arg = function(ctx) if (!identical(ctx$args$loss, "logistic") &&
                                    !isTRUE(ctx$args$lambda.method[1L] %in% c("gcv", "mll"))) "cluster",
    weights_arg = "weights", seed_arg = "seed.cv", refuse = c("autotune", "subset"),
    quiet = list(derivative = FALSE, vcov = FALSE, n.boot = 0L, varmod = "none")),

  bgam = list(
    task = .tune_family, auto_metric = "logloss", own_cv = TRUE, own_split = TRUE,
    whole = function(ctx) ctx$metric$name %in% c("rmse", "logloss") && is.null(ctx$args$mstop),
    whole_label = "cross-validation",
    space = function(ctx) c(
      list(nu = rr_num(0.03, 0.3, log = TRUE), df_target = rr_num(2, 8), nknots = rr_int(5, 40, log = TRUE)),
      if (!ctx$whole) list(mstop = rr_int(10, 1000, log = TRUE))),
    start = function(ctx) list(mstop = 100L),
    score = .tune_each_whole(.tune_bgam_whole),
    fit = .tune_plain_fit("bgam"),
    pred = .tune_resp, weights_arg = "weights", refuse = c("autotune", "foldid"),
    quiet = list(n.boot = 0L)),

  enet = list(
    task = function(y, args) {
      f <- args$family
      if (is.null(f)) return(.tune_classes(y, args))
      if (!is.character(f)) stop("rr_tune: enet() can be tuned for families given by name.", call. = FALSE)
      switch(f[1L], gaussian = , poisson = "reg", binomial = , multinomial = "class",
             stop("rr_tune: enet() cannot be tuned for family = \"", f[1L], "\".", call. = FALSE))
    },
    auto_metric = "logloss", own_cv = TRUE,
    whole = function(ctx) !is.null(.tune_enet_measure(ctx)) && is.null(ctx$args$lambda) &&
      (ctx$metric$name != "auc" || ctx$n >= 60),
    whole_label = "cross-validation",
    # relaxing is scored by enet()'s own cross-validation only, which chooses gamma as well
    space = function(ctx) {
      ridge <- identical(as.numeric(ctx$args$alpha), 0)
      add <- .tune_enet_added(ctx$x)
      c(list(alpha = rr_num(0, 1)), if (ctx$whole && !ridge) list(relax = rr_cat(FALSE, TRUE)),
        if (add$squares) list(squares = rr_cat(FALSE, TRUE)),
        if (add$interactions) list(interactions = rr_cat(FALSE, TRUE)))
    },
    # With three or more classes, refits of large active sets take most of the time, and are
    # hardly ever the ones chosen: no more than one coefficient per 10 rows.
    defaults = function(ctx) if (is.null(ctx$args$relax) && length(ctx$lev) > 2L)
      list(maxp = max(10L, ceiling(ctx$n / (10 * (length(ctx$lev) - 1L))))),
    start = function(ctx) list(alpha = 0.5, relax = FALSE, squares = FALSE, interactions = FALSE),
    # Relaxing, squares and interactions each have to earn their place: a trial with more of
    # them is taken only for a loss at least 5% lower.
    prefer = function(P, loss, best) {
      extras <- vapply(P, function(p) sum(unlist(p[c("relax", "squares", "interactions")]) == TRUE), 1L)
      at <- NULL
      for (k in sort(unique(extras[!is.na(loss)]))) {
        i <- which(extras == k & !is.na(loss))
        i <- i[which.min(loss[i])]
        if (is.null(at) || loss[i] < 0.95 * loss[at]) at <- i
      }
      at %||% best
    },
    score = function(ctx, P, folds, share) {
      if (ctx$holdout && is.null(ctx$args$lambda) && is.null(ctx$args$offset))
        return(.tune_enet_path(ctx, P, folds, share))
      if (!ctx$whole && !is.null(ctx$args$offset))
        stop("rr_tune: enet() with an offset can only be tuned by cross-validation, with a metric ",
             "that enet() has itself.", call. = FALSE)
      .tune_each_whole(.tune_enet_whole)(ctx, P, folds, share)
    },
    fit = function(ctx, x, y, a) {
      if (ctx$whole && is.null(a$foldid)) a$foldid <- ctx$foldid
      if (ctx$whole && is.null(a$type.measure)) a$type.measure <- .tune_enet_measure(ctx)[[1L]]
      do.call(enet.default, c(list(x = x, y = y), a))
    },
    pred = .tune_resp, weights_arg = "weights", seed_arg = "seed"),

  plda = list(
    task = function(y, args) "class", auto_metric = "logloss",
    space = function(ctx) {
      K <- min(length(ctx$lev) - 1L, ncol(ctx$x))
      c(list(lambda = rr_num(1e-3, 1.5, log = TRUE)), if (K > 1L) list(K = rr_int(1, K)))
    },
    start = function(ctx) list(lambda = 0.05, K = length(ctx$lev) - 1L),
    score = .tune_score_folds,
    fit = .tune_plain_fit("plda"),
    pred = function(m, x, ctx) stats::predict(m, newdata = x, type = "posterior"),
    refuse = c("autotune", "lambda_grid")),

  cart = list(
    task = function(y, args) "class", auto_metric = "brier",
    space = function(ctx) c(
      list(cp = rr_num(1e-4, 0.1, log = TRUE)),
      if (is.null(ctx$args$minbucket)) list(minsplit = rr_int(2, max(20, min(200, ctx$nfit %/% 5)), log = TRUE)),
      list(maxdepth = rr_int(1, 15))),
    start = function(ctx) list(maxdepth = 15L),
    score = .tune_score_folds, fit = .tune_plain_fit("cart"),
    pred = function(m, x, ctx) stats::predict(m, x, type = "prob")),

  ferns = list(
    task = function(y, args) "class", auto_metric = "error",
    whole = function(ctx) TRUE, whole_label = "out-of-bag rows",
    space = function(ctx) c(list(depth = rr_int(1, 10)),
      if (is.data.frame(ctx$x) && any(vapply(ctx$x, is.ordered, NA)))
        list(ordered = rr_cat("subset", "threshold"))),
    start = function(ctx) list(depth = 5L, ordered = "subset"),
    score = .tune_each_whole(.tune_ferns_whole), fit = .tune_plain_fit("ferns"),
    pred = function(m, x, ctx) {
      if (ctx$metric$name != "error") return(stats::predict(m, x, type = "prob"))
      k <- match(as.character(stats::predict(m, x)), ctx$lev)
      if (ctx$task == "bin") k - 1 else diag(length(ctx$lev))[k, , drop = FALSE]
    },
    seed_arg = "seed"),

  # One hidden layer: its width, the penalty and the activation. Scored fold by fold.
  mlp = list(
    task = function(y, args) {
      f <- args$family
      if (is.null(f)) return(.tune_classes(y, args))
      if (identical(f, "gaussian")) "reg" else if (is.numeric(y)) "bin" else "class"
    },
    auto_metric = "logloss",
    # the penalty from a thousandth of mlp()'s default to 30 times it
    space = function(ctx) {
      a <- .tune_mlp_alpha(ctx)
      list(hidden = rr_int(8, 256, log = TRUE), alpha = rr_num(a / 1000, 30 * a, log = TRUE),
           activation = rr_cat("relu", "tanh"))
    },
    start = function(ctx) list(hidden = 100L, alpha = .tune_mlp_alpha(ctx), activation = "relu"),
    score = .tune_score_folds, fit = .tune_plain_fit("mlp"), pred = .tune_resp,
    weights_arg = "weights", seed_arg = "seed", refuse = "init"),

  # Cost, the kernel's gamma, and for regression the width of the tube. Classes are scored by
  # the error rate; two classes with `probability = TRUE` by their probabilities.
  svm = list(
    task = .tune_classes,
    auto_metric = function(args) if (isTRUE(args$probability)) "logloss" else "error",
    space = function(ctx) {
      g <- .tune_svm_gamma(ctx)
      c(list(cost = rr_num(0.03, 300, log = TRUE)),
        if (!identical(ctx$args$kernel, "linear")) list(gamma = rr_num(g / 30, g * 30, log = TRUE)),
        if (ctx$task == "reg") list(epsilon = rr_num(0.01, 1, log = TRUE)))
    },
    start = function(ctx) list(cost = 1, gamma = .tune_svm_gamma(ctx), epsilon = 0.1),
    score = .tune_score_folds,
    fit = function(ctx, x, y, a) {
      if (ctx$task == "bin" && ctx$metric$name != "error" && is.null(a$probability)) a$probability <- TRUE
      do.call(svm.default, c(list(x = x, y = y), a))
    },
    pred = function(m, x, ctx) {
      if (ctx$task == "reg") return(stats::predict(m, x))
      if (ctx$metric$name != "error") return(stats::predict(m, x, type = "prob"))
      k <- match(as.character(stats::predict(m, x)), ctx$lev)
      if (ctx$task == "bin") k - 1 else diag(length(ctx$lev))[k, , drop = FALSE]
    },
    weights_arg = "weights")
)

# mlp()'s default alpha for the rows of a fit
.tune_mlp_alpha <- function(ctx)
  .mlp_default_alpha(ctx$nfit, ctx$args$solver %||% "auto", ctx$args$batch_size %||% 200L)

# svm()'s default gamma: one over the number of columns after factors are expanded
.tune_svm_gamma <- function(ctx) {
  p <- if (is.data.frame(ctx$x))
    tryCatch(ncol(.da_encode(ctx$x, "onehot", NULL, "svm")$x), error = function(e) ncol(ctx$x))
  else ncol(ctx$x)
  1 / max(1L, p)
}

.tune_krls_sigma <- function(ctx) {
  # krls()'s own default, from a fit with a fixed penalty on at most 300 rows
  r <- .tune_rows(ctx, min(1, 300 / ctx$nfit))
  a <- ctx$args[setdiff(names(ctx$args), c("sigma", "lambda", "ard", "ard.alpha"))]
  a[names(ctx$L$quiet)] <- ctx$L$quiet
  s <- .tune_quietly(do.call(krls.default, c(list(X = .tune_sub(ctx, r), y = ctx$y[r], lambda = 1), a)))$sigma
  s[1L]
}

.tune_krls_poly <- function(ctx) (ctx$args$whichkernel %||% "gaussian") %in% paste0("poly", 1:4)
# May each column get a kernel width of its own?
.tune_krls_widths <- function(ctx) {
  a <- ctx$args
  (a$whichkernel %||% "gaussian") == "gaussian" && (a$approx %||% "exact") == "exact" &&
    (a$ard %||% "cheap") == "cheap" && length(a$sigma) < 2L && ncol(ctx$x) > 1L
}
