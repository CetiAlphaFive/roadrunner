## Random forests: ported from the frf package's R/tune.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 16.7: parameter tuning (grf's tune_forest), with frf's own Gaussian-process
## surrogate (DiceKriging::km's model: Matern 5/2, constant trend, maximum-likelihood ranges
## and variance, known noise variance; its "SK" mean) fitted with stats::optim from
## deterministic starts.  No RNG is used: the designs come from the engine's stream
## mix64(seed64 ^ TAG_TUNE), so .Random.seed is never touched.

tune_all <- c("sample.fraction", "mtry", "min.node.size", "honesty.fraction",
              "honesty.prune.leaves", "alpha", "imbalance.penalty")

## the tuned names, always in the order above (grf keeps a subset in the user's order; the
## design's columns follow this order)
tune_names <- function(tune.parameters, honesty) {
  if (!is.character(tune.parameters) || !length(tune.parameters) || anyNA(tune.parameters))
    stop("frf: 'tune.parameters' must be \"none\", \"all\" or parameter names", call. = FALSE)
  tn <- if (identical(tune.parameters, "all")) tune_all else {
    bad <- setdiff(tune.parameters, tune_all)
    if (length(bad))
      stop("frf: 'tune.parameters' cannot include ", paste0("'", bad, "'", collapse = ", "),
           "; use \"all\" or names among ", paste(tune_all, collapse = ", "), call. = FALSE)
    tune_all[tune_all %in% tune.parameters]
  }
  if (!honesty) tn <- tn[!grepl("^honesty", tn)]
  tn
}

## SPEC 16.7 mapping (grf's get_params_from_draw); u is a matrix with the tuned names
tune_map <- function(u, n, p) {
  out <- lapply(colnames(u), function(nm) {
    v <- u[, nm]
    switch(nm,
      min.node.size = as.integer(floor(2^(v * (log2(n) - 4)))),
      sample.fraction = 0.05 + 0.45 * v,
      mtry = as.integer(ceiling(min(p, sqrt(p) + 20) * v)),
      alpha = v / 4,
      imbalance.penalty = -log(v),
      honesty.fraction = 0.5 + (0.8 - 0.5) * v,
      honesty.prune.leaves = v < 0.5)
  })
  names(out) <- colnames(u)
  out
}

## the parameters of one design row as a named list
tune_row <- function(mapped, i) lapply(mapped, `[`, i)

tune_check_counts <- function(n, name, min) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n != round(n) || n < min)
    stop("frf: '", name, "' must be a whole number >= ", min, call. = FALSE)
  as.integer(n)
}

## Run the tuning.  fit_err(params, trees) trains a forest at the given tuned values (the
## other arguments fixed, G = 1, the call's seed) and returns mean(debiased.error, na.rm =
## TRUE).  defaults: the call's resolved values of the tuned parameters.
tune_run <- function(tn, n, p, seed, fit_err, defaults, num.trees, num.reps, num.draws) {
  num.trees <- tune_check_counts(num.trees, "tune.num.trees", 1)
  num.reps <- tune_check_counts(num.reps, "tune.num.reps", 1)
  num.draws <- tune_check_counts(num.draws, "tune.num.draws", 1)
  P <- length(tn)
  ## SPEC 16.7 export: design (the raw fit-design uniforms), draws (the raw optimisation
  ## uniforms), grid (one row per optimisation draw: the mapped parameters and the predicted
  ## error); frf also keeps the small forests' parameters and errors and the GP fit in
  ## `details`
  design <- draws <- NULL; grid <- NA; det <- list()
  out <- function(status, params, error = NA_real_)
    structure(list(status = status, params = params, error = error, grid = grid,
                   design = design, draws = draws, details = det),
              class = c("frf_tuning_output", "tuning_output"))  # SPEC 32.9
  if (P == 0L) return(out("default", defaults))
  fit.u <- matrix(frf_cpp_tune_uniforms(seed, num.reps * P), num.reps, P, dimnames = list(NULL, tn))
  design <- fit.u
  fit.par <- tune_map(fit.u, n, p)
  errs <- vapply(seq_len(num.reps), function(i) fit_err(tune_row(fit.par, i), num.trees), 0)
  det <- list(fit.params = as.data.frame(fit.par), fit.errors = errs)
  keep <- !is.na(errs)
  if (sum(keep) < 10L) {
    warning("frf: could not tune the forest: fewer than 10 small forests gave a debiased ",
            "error; using the default parameters", call. = FALSE)
    return(out("failure", defaults))
  }
  e <- errs[keep]
  if (stats::sd(e) == 0 || stats::sd(e) / mean(e) < 1e-10) {
    warning("frf: could not tune the forest: the small forests' errors do not vary; using ",
            "the default parameters", call. = FALSE)
    return(out("failure", defaults))
  }
  gp <- tryCatch(gp_fit(fit.u[keep, , drop = FALSE], e, rep(stats::var(e) / 2, length(e))),
                 error = function(err) NULL)
  if (is.null(gp)) {
    warning("frf: could not tune the forest: the Gaussian-process fit failed; using the ",
            "default parameters", call. = FALSE)
    return(out("failure", defaults))
  }
  opt.u <- matrix(frf_cpp_tune_uniforms(seed, num.draws * P), num.draws, P, dimnames = list(NULL, tn))
  surface <- gp_predict(gp, opt.u)
  draws <- opt.u
  opt.par <- tune_map(opt.u, n, p)
  best <- which.min(surface)
  grid <- cbind(data.frame(error = surface), as.data.frame(opt.par))  # grf's columns
  det$chosen <- best
  det$gp <- gp[c("theta", "sigma2", "beta", "loglik")]
  tuned <- tune_row(opt.par, best)
  re <- fit_err(tuned, 4L * num.trees)
  de <- fit_err(defaults, 4L * num.trees)
  det$retrained.error <- re
  det$default.error <- de
  if (is.na(re) || de < re) return(out("default", defaults, de))
  out("tuned", tuned, re)
}

## ---- Gaussian process (DiceKriging::km's model, deterministic starts) ----

gp_corr <- function(A, B, theta) {
  R <- 1
  for (j in seq_along(theta)) {
    d <- abs(outer(A[, j], B[, j], "-")) / theta[j]
    R <- R * (1 + sqrt(5) * d + 5 / 3 * d^2) * exp(-sqrt(5) * d)
  }
  R
}

## concentrated (in the constant trend) log likelihood at par = c(theta, sigma2)
gp_loglik <- function(par, X, y, noise) {
  P <- ncol(X)
  C <- par[P + 1L] * gp_corr(X, X, par[seq_len(P)]) + diag(noise, length(y))
  U <- tryCatch(chol(C), error = function(e) NULL)
  if (is.null(U)) return(-1e300)
  one <- rep(1, length(y))
  ai <- backsolve(U, forwardsolve(t(U), cbind(y, one)))
  beta <- sum(ai[, 2] * y) / sum(ai[, 2])
  r <- y - beta
  q <- sum(r * backsolve(U, forwardsolve(t(U), r)))
  -0.5 * (length(y) * log(2 * pi) + 2 * sum(log(diag(U))) + q)
}

gp_fit <- function(X, y, noise) {
  P <- ncol(X)
  lower <- rep(1e-10, P)
  upper <- 2 * as.vector(diff(apply(X, 2, range)))
  ## km's variance bounds and initial value (kmNuggets.init), without its random draws
  vt <- stats::var(y - mean(y))
  vs <- vt - mean(noise); if (vs <= 1e-20) vs <- vt / 2
  xd <- stats::dist(X); yd <- stats::dist(y - mean(y))
  I <- xd > stats::quantile(xd, 0.5)
  vvt <- 0.5 * mean(yd[I]^2)
  vv <- vvt - mean(noise); if (vv <= 1e-20) vv <- vvt / 2
  v0 <- (vs + vv) / 2
  vup <- vt - min(noise); if (vup <= 1e-20) vup <- vt
  vlo <- vt - max(noise); if (vlo <= 1e-20) vlo <- 1e-20
  vvup <- vvt - min(noise); if (vvup <= 1e-20) vvup <- vvt
  vvlo <- vvt - max(noise); if (vvlo <= 1e-20) vvlo <- 1e-20
  lo <- c(lower, 0.1 * min(vlo, vvlo)); up <- c(upper, 10 * max(vup, vvup))
  ## 20 deterministic starts (a Kronecker sequence) in km's ranges; the best one is refined
  ## with L-BFGS-B, as km
  phi <- (sqrt(c(2, 3, 5, 7, 11, 13, 17, 19, 23)) %% 1)[seq_len(P + 1L)]
  starts <- vapply(seq_len(20), function(s) {
    f <- (s * phi) %% 1
    c(lower + f[seq_len(P)] * (upper - lower), v0 * (0.5 + f[P + 1L]))
  }, numeric(P + 1L))
  ll <- vapply(seq_len(ncol(starts)), function(s) gp_loglik(starts[, s], X, y, noise), 0)
  p0 <- starts[, which.max(ll)]
  o <- stats::optim(p0, function(q) -gp_loglik(q, X, y, noise), method = "L-BFGS-B",
                    lower = lo, upper = up)
  if (!is.finite(o$value) || o$value >= 1e299) stop("frf: GP likelihood")
  par <- o$par
  C <- par[P + 1L] * gp_corr(X, X, par[seq_len(P)]) + diag(noise, length(y))
  U <- chol(C)
  ci <- function(b) backsolve(U, forwardsolve(t(U), b))
  w1 <- ci(rep(1, length(y)))
  beta <- sum(w1 * y) / sum(w1)
  list(X = X, theta = par[seq_len(P)], sigma2 = par[P + 1L], beta = beta,
       alpha = ci(y - beta), loglik = -o$value)
}

## the simple-kriging mean at new points
gp_predict <- function(gp, Xn) {
  as.vector(gp$beta + (gp$sigma2 * gp_corr(Xn, gp$X, gp$theta)) %*% gp$alpha)
}
