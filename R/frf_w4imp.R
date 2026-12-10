## Random forests: ported from the frf package's R/w4imp.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 29: corrected and local importance (frf() side), standard errors (predict side).

## SPEC 29.1 / 29.2: checks, and for "impurity_corrected" the n x 2p engine matrix (x and
## its shadows, one row permutation) with the p-sized options widened to 2p.
w4_prepare <- function(imp_mode, local.importance, xm, fac_k, seed, opts, quantreg) {
  if (!is.logical(local.importance) || length(local.importance) != 1L || is.na(local.importance))
    stop("frf: 'local.importance' must be TRUE or FALSE", call. = FALSE)
  if (local.importance) {
    if (imp_mode != 3L)
      stop("frf: local.importance = TRUE needs importance = \"permutation\"", call. = FALSE)
    opts$local <- TRUE
  }
  if (imp_mode == 4L) {
    p <- ncol(xm)
    if (quantreg)
      stop("frf: quantreg is not supported with importance = \"impurity_corrected\"",
           call. = FALSE)
    if (!is.null(opts$reg_factor))
      stop("frf: regularization is not supported with importance = \"impurity_corrected\"",
           call. = FALSE)
    perm <- frf_cpp_w4_perm(seed, 0L, 0L, nrow(xm))
    xm <- cbind(xm, xm[perm, , drop = FALSE])
    if (length(fac_k)) fac_k <- c(fac_k, fac_k)
    if (!is.null(opts$ssw)) {  # ranger: each weight vector copied for the shadows
      w <- matrix(opts$ssw, p)
      opts$ssw <- as.double(rbind(w, w))
    }
    if (!is.null(opts$always)) opts$always <- c(opts$always, opts$always + p)
    opts$corrected <- p
  }
  list(x = xm, fac_k = fac_k, opts = opts)
}

## SPEC 29.2: the local matrix's dimnames (training rows after na.omit, predictors)
w4_local_names <- function(L, x, omitted, vars) {
  rn <- if (is.null(dim(x))) NULL else rownames(x)
  if (!is.null(rn) && !is.null(omitted)) rn <- rn[-as.integer(omitted)]
  dimnames(L) <- list(rn, vars)
  L
}

## SPEC 29.1: a corrected forest's in-bag rows do not follow its stored splits (a shadow
## split is stored on the real variable), so the SPEC 19.3 regeneration does not apply
w4_regen_ok <- function(object) !identical(object$importance.mode, "impurity_corrected")

## SPEC 29.3: predict(type = "se")
predict_se <- function(object, data, has_data, se.method, num.threads, num.trees) {
  if (!is.character(se.method) || length(se.method) < 1L ||
      !(se.method[1L] %in% c("infjack", "jack")))
    stop("frf: 'se.method' must be \"infjack\" or \"jack\"", call. = FALSE)
  se.method <- se.method[1L]
  classification <- identical(object$treetype, "Classification")
  prob <- classification && isTRUE(object$probability)
  if (se.method == "jack" && classification)
    stop("frf: jackknife standard error prediction currently only available for regression",
         call. = FALSE)
  if (se.method == "infjack" && classification && !prob)
    stop("frf: not a probability forest; set probability = TRUE to use the infinitesimal ",
         "jackknife standard error prediction for classification", call. = FALSE)
  if (is.null(object$inbag.counts))
    stop("frf: no saved inbag counts; set keep.inbag = TRUE when calling frf()", call. = FALSE)
  if (!has_data) stop("frf: type = \"se\" needs 'data'", call. = FALSE)
  if (isTRUE(object$honesty) || !is.null(object$sample.weights) ||
      (!is.null(object$ci.group.size) && object$ci.group.size > 1L))
    stop("frf: type = \"se\" is not supported with honesty, sample.weights or ",
         "ci.group.size > 1", call. = FALSE)
  n_tree <- object$num.trees
  k <- check_count(num.trees, "num.trees", min = 1)
  if (k > n_tree) stop("frf: 'num.trees' must be at most the forest's ", n_tree, " trees", call. = FALSE)
  if (k < n_tree) object <- keep_trees(object, seq_len(k))
  pa <- predict_19(object, data, TRUE, "response", num.threads, FALSE, TRUE, k)$predictions
  inbag <- object$inbag.counts
  inbag <- inbag[rowSums(inbag == 0) > 0, , drop = FALSE]
  if (nrow(inbag) == 0L)
    stop("frf: no OOB observations found; consider increasing num.trees or reducing ",
         "sample.fraction", call. = FALSE)
  storage.mode(inbag) <- "double"
  seed <- if (is.character(object$seed)) object$seed else as.double(object$seed)
  if (!prob) {
    yhat <- rowMeans(pa)
    se <- if (se.method == "jack") sqrt(w4_jack(pa, inbag, yhat)) else
      sqrt(w4_infjack(pa, inbag, TRUE, NULL, seed, 0L))
  } else {
    lev <- object$levels
    m <- dim(pa)[1L]
    yhat <- se <- matrix(NA_real_, m, length(lev), dimnames = list(NULL, lev))
    for (cc in seq_along(lev)) {
      pc <- matrix(pa[, cc, ], m, k)
      yhat[, cc] <- rowMeans(pc)
      se[, cc] <- sqrt(w4_infjack(pc, inbag, TRUE, NULL, seed, cc))
    }
  }
  structure(list(predictions = yhat, se = se, num.trees = k,
                 num.independent.variables = length(object$independent.variable.names),  # SPEC 32.19
                 treetype = object$treetype,
                 num.samples = length(yhat) / max(1L, NCOL(yhat)), type = "se"),
            class = "frf.prediction")
}

## Jackknife-after-bootstrap with ranger's bias correction (variance, before sqrt)
w4_jack <- function(pred, inbag, yhat) {
  B <- ncol(pred)
  oob <- inbag == 0
  n <- nrow(oob)
  oob.count <- rowSums(oob)
  jack.n <- sweep(tcrossprod(pred, oob), 2, oob.count, "/", check.margin = FALSE)
  jack <- (n - 1) / n * rowSums((jack.n - yhat)^2)
  bias <- (exp(1) - 1) * n / B^2 * rowSums((pred - yhat)^2)
  pmax(jack - bias, 0)
}

## ranger's rInfJack (Wager's randomForestCI) in base R; the calibration trees come from
## the SPEC 29.3 stream (class c), not R's sample().  Returns the variances.
w4_infjack <- function(pred, inbag, calibrate, used.trees, seed, c) {
  if (is.null(used.trees)) used.trees <- seq_len(ncol(inbag))
  pred <- pred[, used.trees, drop = FALSE]
  no.replacement <- max(inbag) == 1
  B <- length(used.trees)
  n <- nrow(inbag)
  pc <- pred - rowMeans(pred)
  N <- inbag[, used.trees, drop = FALSE]
  N.avg <- rowMeans(N)
  if (as.numeric(B)^2 > as.numeric(n) * as.numeric(nrow(pred))) {
    C <- tcrossprod(N, pc) - tcrossprod(N.avg, rowSums(pc))
    raw.IJ <- colSums(C^2) / B^2
  } else {
    NTN <- crossprod(N, N)
    T1 <- rowSums(pc * tcrossprod(pc, NTN))
    RS <- rowSums(pc)
    T2 <- RS * as.numeric(tcrossprod(crossprod(N.avg, N), pc))
    T3 <- sum(N.avg^2) * RS^2
    raw.IJ <- as.numeric(T1 - 2 * T2 + T3) / B^2
  }
  N.var <- mean(rowMeans(N^2) - rowMeans(N)^2)
  boot.var <- rowSums(pc^2) / B
  vars <- raw.IJ - n * N.var * boot.var / B
  if (no.replacement) vars <- vars / (1 - mean(inbag))^2
  if (calibrate && length(vars) <= 20L) {
    calibrate <- FALSE
    warning("Sample size <=20, no calibration performed.", call. = FALSE)
  }
  if (calibrate) {
    n.sample <- ceiling(B / 2)
    sub <- used.trees[frf_cpp_w4_perm(seed, 1L, as.integer(c), B)[seq_len(n.sample)]]
    vars.ss <- w4_infjack(pred, inbag, FALSE, sub, seed, c)
    sigma2.ss <- mean((vars.ss - vars)^2)
    delta <- n.sample / B
    sigma2 <- (delta^2 + (1 - delta)^2) / (2 * (1 - delta)^2) * sigma2.ss
    vars <- tryCatch(w4_calibrate_eb(vars, sigma2), error = function(e) {
      warning(sprintf(paste0("Calibration failed with error:\n%sFalling back to ",
                             "non-calibrated variance estimates."), e), call. = FALSE)
      vars
    })
  }
  vars
}

## Wager's empirical-Bayes calibration (ranger's gfit / gbayes / calibrateEB, verbatim
## in effect, including the length(vars >= 200) test, which always interpolates)
w4_gfit <- function(X, sigma, p = 2, nbin = 1000, unif.fraction = 0.1) {
  xvals <- seq(min(min(X) - 2 * stats::sd(X), 0), max(max(X) + 2 * stats::sd(X), stats::sd(X)),
               length.out = nbin)
  binw <- xvals[2] - xvals[1]
  zero.idx <- max(which(xvals <= 0))
  noise.kernel <- stats::dnorm(xvals / sigma) * binw / sigma
  noise.rotate <- if (zero.idx > 1) noise.kernel[c(zero.idx:length(xvals), 1:(zero.idx - 1))]
                  else noise.kernel
  XX <- sapply(1:p, function(j) xvals^j * as.numeric(xvals >= 0))
  neg.loglik <- function(eta) {
    g.eta.raw <- exp(XX %*% eta) * as.numeric(xvals >= 0)
    if ((sum(g.eta.raw) == Inf) || (sum(g.eta.raw) <= 100 * .Machine$double.eps))
      return(1000 * (length(X) + sum(eta^2)))
    g.eta.main <- g.eta.raw / sum(g.eta.raw)
    g.eta <- (1 - unif.fraction) * g.eta.main +
      unif.fraction * as.numeric(xvals >= 0) / sum(xvals >= 0)
    f.eta <- stats::convolve(g.eta, noise.rotate)
    sum(stats::approx(xvals, -log(pmax(f.eta, 0.0000001)), X)$y)
  }
  eta.hat <- stats::nlm(neg.loglik, rep(-1, p))$estimate
  g.eta.raw <- exp(XX %*% eta.hat) * as.numeric(xvals >= 0)
  g.eta.main <- g.eta.raw / sum(g.eta.raw)
  g.eta <- (1 - unif.fraction) * g.eta.main +
    unif.fraction * as.numeric(xvals >= 0) / sum(xvals >= 0)
  data.frame(x = xvals, g = g.eta)
}

w4_gbayes <- function(x0, g.est, sigma) {
  Kx <- stats::dnorm((g.est$x - x0) / sigma)
  post <- Kx * g.est$g
  post <- post / sum(post)
  sum(post * g.est$x)
}

w4_calibrate_eb <- function(vars, sigma2) {
  if (sigma2 <= 0 || min(vars) == max(vars)) return(pmax(vars, 0))
  sigma <- sqrt(sigma2)
  eb.prior <- w4_gfit(vars, sigma)
  calib.x <- unique(stats::quantile(vars, q = seq(0, 1, by = 0.02)))
  calib.y <- sapply(calib.x, function(xx) w4_gbayes(xx, eb.prior, sigma))
  stats::approx(x = calib.x, y = calib.y, xout = vars)$y
}
