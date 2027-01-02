# mlp(): a feed-forward neural network (multilayer perceptron) for tabular
# data. The engine is src/mlp.cpp; the mathematics is specified in Lean in
# dev/lean/core/RR/Mlp (README-mlp.md there).

#' Feed-forward neural network
#'
#' Fits a fully connected feed-forward network (a multilayer perceptron) for a
#' continuous, binary or multi-class outcome. It is meant for tabular data:
#' one or a few hidden layers, as in `nnet::nnet()` or scikit-learn's
#' `MLPRegressor` and `MLPClassifier`.
#'
#' **The model.** Each hidden layer computes `activation(W a + b)` from the
#' layer below; the output layer is linear. The output is the prediction for a
#' continuous outcome, the log-odds for a binary one and one score per class
#' (turned into probabilities by the softmax) for several classes.
#'
#' **What is minimised.** The weighted mean over the rows of half the squared
#' error, or of minus the log-likelihood for classes, plus
#' `alpha / (2 * sum(weights))` times the sum of all squared weights (biases
#' are not penalised). This is scikit-learn's objective, so `alpha` means the
#' same. The default is not scikit-learn's: see `alpha`.
#'
#' **Solvers.** `"lbfgs"` uses all rows at every step (limited-memory BFGS with
#' a backtracking line search). It needs no learning rate, every step lowers
#' the objective, and it is usually the faster and more accurate choice up to
#' some tens of thousands of rows. `"adam"` takes many small steps on
#' mini-batches (Kingma and Ba 2015) and scales to large data.
#'
#' **Standardising.** With `standardize = TRUE` the predictors, and a
#' continuous outcome, are centred and scaled to unit variance before fitting,
#' and the fit is returned in the original units (see [coef.mlp()]).
#' Networks train poorly on unscaled data.
#'
#' **Reproducibility.** The starting weights are drawn with R's random number
#' generator (Glorot and Bengio's uniform rule), so `set.seed()` or `seed`
#' fixes the fit. The fit does not depend on the number of threads.
#'
#' **Checked against a formal specification.** The forward pass,
#' back-propagation, the objective, the L-BFGS direction and the Adam step are
#' defined in the Lean proof assistant in `dev/lean/core/RR/Mlp` of the source
#' repository, with machine-checked proofs, among others that back-propagation
#' returns the gradient of the objective and that every L-BFGS direction
#' points downhill (see `README-mlp.md` there). The package's tests compare
#' `mlp()` with that specification.
#'
#' @param x A numeric matrix or a data frame of predictors (factors are
#'   expanded to indicator columns), or a formula.
#' @param y The response: numeric, a factor, a logical or a 0/1 vector.
#' @param data A data frame, for the formula method.
#' @param hidden The widths of the hidden layers, for example `100` or
#'   `c(64, 32)`. `integer(0)` gives a linear model.
#' @param activation The hidden activation: `"relu"`, `"tanh"`, `"logistic"`
#'   or `"identity"`.
#' @param family `"gaussian"`, `"binomial"` or `"multinomial"`; chosen from
#'   `y` when `NULL`.
#' @param alpha The L2 penalty on the weights. The default, `NULL`, is `1` for
#'   `"lbfgs"`. In a study of 815 prediction tasks from real datasets
#'   (January 2027) that gave clearly lower test error than scikit-learn's
#'   `1e-4` on four tasks in five, because a network of 100 units fits small
#'   tables too closely; the gain fades above a few thousand rows, where the
#'   penalty, which is divided by the number of rows, matters little. For
#'   `"adam"` the default is `batch_size / n` (at most 1) for `n` rows:
#'   Adam, as in scikit-learn, applies the penalty once per batch, which
#'   makes a given `alpha` act `n / batch_size` times as strongly, and the
#'   default undoes that. `alpha = 1e-4` gives the earlier default.
#' @param solver `"lbfgs"` or `"adam"`. The default, `"auto"`, is `"lbfgs"`
#'   up to 20,000 rows and `"adam"` above.
#' @param max_iter The largest number of L-BFGS iterations, or of passes over
#'   the data (epochs) for Adam.
#' @param tol The stopping tolerance. L-BFGS stops when an iteration lowers the
#'   objective by less than `tol` relative to its size (default `1e-7`). Adam
#'   stops when the mean objective of an epoch has not improved by `tol`
#'   (default `1e-4`) for more than `n_iter_no_change` epochs in a row.
#' @param batch_size,learning_rate,beta1,beta2,epsilon,n_iter_no_change,shuffle
#'   Settings of Adam, with scikit-learn's defaults. `batch_size` is never
#'   more than the number of rows.
#' @param memory The number of past steps L-BFGS keeps.
#' @param standardize Centre and scale the predictors (and a continuous
#'   outcome) before fitting.
#' @param weights Non-negative row weights.
#' @param init Starting values, as a list with `weights` and `biases` in the
#'   layout of [coef.mlp()] with `standardized = TRUE`. For tests and warm
#'   starts.
#' @param seed A seed for the starting weights and the order of the rows in
#'   Adam. `NULL` uses R's generator as it is.
#' @param nthreads The number of threads; 0 takes
#'   `getOption("roadrunner.nthreads")` or all cores.
#' @param na.action `"impute"` (missing values are replaced by the column
#'   median, or the most common level) or `"omit"`.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]: the width of one hidden layer,
#'   `alpha` and the activation. An argument you supply keeps your value.
#' @param ... For the formula method, arguments of the default method.
#' @return An object of class `"mlp"`: a list with the fitted `weights` and
#'   `biases` (in the standardised units the network was trained in), the
#'   final objective `loss`, its history `loss_curve`, `iterations`,
#'   `converged` (`FALSE` when the fit stopped at `max_iter`; there is no
#'   warning, and [print()] says so), and what [predict()] needs.
#' @references Kingma, D. P. and Ba, J. (2015). Adam: a method for stochastic
#'   optimization. *ICLR*.
#'
#'   Liu, D. C. and Nocedal, J. (1989). On the limited memory BFGS method for
#'   large scale optimization. *Mathematical Programming* 45, 503-528.
#'
#'   Glorot, X. and Bengio, Y. (2010). Understanding the difficulty of training
#'   deep feedforward neural networks. *AISTATS*.
#' @seealso [predict.mlp()], [coef.mlp()]
#' @examples
#' set.seed(1)
#' x <- matrix(runif(600), 200, 3)
#' y <- sin(2 * pi * x[, 1]) + x[, 2] * x[, 3] + rnorm(200, sd = 0.1)
#' fit <- mlp(x, y, hidden = 16, seed = 1, nthreads = 1)
#' fit
#' head(predict(fit, x))
#' @export
mlp <- function(x, ...) UseMethod("mlp")

#' @rdname mlp
#' @export
mlp.formula <- function(x, data = NULL, ...) {
  formula <- x
  if (is.null(data)) data <- environment(formula)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  dots <- list(...)
  y <- stats::model.response(mf)
  if (is.null(y)) stop("mlp: the formula has no response.", call. = FALSE)
  act <- if (is.null(dots$na.action)) "impute" else match.arg(dots$na.action, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "mlp")
  mf <- nf$df
  xm <- .rr_model_matrix(tt, mf)
  icpt <- match("(Intercept)", colnames(xm), nomatch = 0L)
  if (icpt > 0L) xm <- xm[, -icpt, drop = FALSE]
  if (nf$force) attr(xm, "rr_na_force") <- TRUE
  fit <- do.call(mlp.default, c(list(quote(xm), quote(y)), dots), envir = environment())
  fit$na.modes <- nf$modes
  fit$call <- match.call()
  fit$terms <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit
}

#' @rdname mlp
#' @export
mlp.default <- function(x, y, hidden = 100L,
                        activation = c("relu", "tanh", "logistic", "identity"),
                        family = NULL, alpha = NULL, solver = c("auto", "lbfgs", "adam"),
                        max_iter = 200L, tol = NULL, batch_size = 200L, learning_rate = 1e-3,
                        beta1 = 0.9, beta2 = 0.999, epsilon = 1e-8, n_iter_no_change = 10L,
                        shuffle = TRUE, memory = 10L, standardize = TRUE, weights = NULL,
                        init = NULL, seed = NULL, nthreads = 0L,
                        na.action = c("impute", "omit"), tune = NULL, ...) {
  if (.tune_given(tune))
    return(.tune_from_fitter("mlp", tune, match.call(), environment(), x, y))
  cl <- match.call()
  if (length(list(...)))
    stop("mlp: unknown argument(s): ", paste(names(list(...)), collapse = ", "), ".",
         call. = FALSE)
  activation <- match.arg(activation)
  solver <- match.arg(solver)
  na.action <- match.arg(na.action)
  na_force <- isTRUE(attr(x, "rr_na_force"))
  attr(x, "rr_na_force") <- NULL

  # ---- Predictors -------------------------------------------------------------
  factor_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "mlp")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    enc <- .enet_encode_df(x, "onehot", NULL)
    x <- enc$x
    factor_info <- enc$factor_info
  }
  if (inherits(x, "Matrix")) x <- as.matrix(x)
  if (!is.matrix(x) || !(is.numeric(x) || is.logical(x)))
    stop("mlp: x must be a numeric matrix or a data frame.", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  if (ncol(x) < 1L) stop("mlp: x must have at least one column.", call. = FALSE)
  n0 <- nrow(x)
  if (is.matrix(y) || is.data.frame(y)) {
    if (ncol(y) != 1L) stop("mlp: y must be a vector.", call. = FALSE)
    y <- y[, 1L]
  }
  if (length(y) != n0)
    stop("mlp: length(y) (", length(y), ") must equal nrow(x) (", n0, ").", call. = FALSE)
  if (anyNA(y)) stop("mlp: y has missing values.", call. = FALSE)
  if (!is.null(weights)) {
    if (!is.numeric(weights) || length(weights) != n0)
      stop("mlp: weights must be a numeric vector with one value per row of x.", call. = FALSE)
    if (anyNA(weights) || any(!is.finite(weights)) || any(weights < 0))
      stop("mlp: weights must be finite and not negative.", call. = FALSE)
  }
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  na_medians <- NULL
  if (na_force || anyNA(x)) {
    na_res <- .rr_na_action_x(x, na.action = na.action, prefix = "mlp", min_rows = 3L,
                              force_medians = na_force)
    k <- na_res$keep
    if (!is.null(k)) {
      y <- y[k]
      if (!is.null(weights)) weights <- weights[k]
    }
    x <- na_res$x
    na_medians <- na_res$na.medians
  } else if (!rr_all_finite_cpp(x)) {
    stop("mlp: x contains NaN or +/-Inf values; aborting fit.", call. = FALSE)
  }
  n <- nrow(x)
  p <- ncol(x)
  xnames <- colnames(x)
  if (is.null(xnames)) xnames <- paste0("V", seq_len(p))
  w <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  if (!(sum(w) > 0)) stop("mlp: the weights are all zero.", call. = FALSE)

  # ---- Response ---------------------------------------------------------------
  if (is.null(family)) family <- .enet_guess_family(y)
  family <- match.arg(family, c("gaussian", "binomial", "multinomial"))
  classes <- NULL
  if (family == "gaussian") {
    if (!is.numeric(y)) stop("mlp: a gaussian fit needs a numeric y.", call. = FALSE)
    if (any(!is.finite(y))) stop("mlp: y must be finite.", call. = FALSE)
    ymat <- matrix(as.numeric(y), ncol = 1L)
  } else {
    if (is.logical(y)) y <- factor(y, levels = c(FALSE, TRUE))
    else if (is.numeric(y) && family == "binomial" && all(y == 0 | y == 1))
      y <- factor(y, levels = c(0, 1))
    else if (!is.factor(y)) y <- factor(y)
    else y <- droplevels(y)
    classes <- levels(y)
    if (family == "binomial") {
      if (length(classes) != 2L)
        stop("mlp: a binomial fit needs a y with two classes.", call. = FALSE)
      ymat <- matrix(as.numeric(as.integer(y) == 2L), ncol = 1L)
    } else {
      if (length(classes) < 2L)
        stop("mlp: y needs at least two classes.", call. = FALSE)
      ymat <- matrix(0, n, length(classes))
      ymat[cbind(seq_len(n), as.integer(y))] <- 1
    }
  }
  nout <- ncol(ymat)

  # ---- Settings ---------------------------------------------------------------
  whole <- function(v, name, min) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < min || v != round(v))
      stop("mlp: ", name, " must be a whole number of at least ", min, ".", call. = FALSE)
    as.integer(v)
  }
  number <- function(v, name, lo, hi = Inf, open = FALSE) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < lo || v > hi ||
        (open && (v <= lo || v >= hi)))
      stop("mlp: ", name, " is out of range.", call. = FALSE)
    as.numeric(v)
  }
  if (!is.numeric(hidden) || anyNA(hidden) || any(hidden < 1) || any(hidden != round(hidden)))
    stop("mlp: hidden must hold positive whole numbers.", call. = FALSE)
  hidden <- as.integer(hidden)
  max_iter <- whole(max_iter, "max_iter", 0L)
  if (solver == "auto") solver <- if (n <= 20000L) "lbfgs" else "adam"
  if (is.null(tol)) tol <- if (solver == "lbfgs") 1e-7 else 1e-4
  tol <- number(tol, "tol", 0)
  batch_size <- whole(batch_size, "batch_size", 1L)
  if (is.null(alpha)) alpha <- .mlp_default_alpha(n, solver, batch_size)
  alpha <- number(alpha, "alpha", 0)
  learning_rate <- number(learning_rate, "learning_rate", 0, open = TRUE)
  beta1 <- number(beta1, "beta1", 0, 1)
  beta2 <- number(beta2, "beta2", 0, 1)
  if (beta1 >= 1 || beta2 >= 1) stop("mlp: beta1 and beta2 must be below 1.", call. = FALSE)
  epsilon <- number(epsilon, "epsilon", 0)
  n_iter_no_change <- whole(n_iter_no_change, "n_iter_no_change", 1L)
  memory <- whole(memory, "memory", 1L)
  flag <- function(v, name) {
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("mlp: ", name, " must be TRUE or FALSE.", call. = FALSE)
    v
  }
  flag(shuffle, "shuffle")
  flag(standardize, "standardize")
  threads <- .hal_threads(nthreads)

  # ---- Units ------------------------------------------------------------------
  sw <- sum(w)
  x_center <- rep(0, p)
  x_scale <- rep(1, p)
  y_center <- 0
  y_scale <- 1
  if (standardize) {
    x_center <- as.numeric(crossprod(w, x)) / sw
    x <- sweep(x, 2L, x_center, "-")
    x_scale <- sqrt(as.numeric(crossprod(w, x^2)) / sw)
    x_scale[!is.finite(x_scale) | x_scale <= 0] <- 1
    x <- sweep(x, 2L, x_scale, "/")
    if (family == "gaussian") {
      y_center <- sum(w * ymat[, 1L]) / sw
      y_scale <- sqrt(sum(w * (ymat[, 1L] - y_center)^2) / sw)
      if (!is.finite(y_scale) || y_scale <= 0) y_scale <- 1
      ymat[, 1L] <- (ymat[, 1L] - y_center) / y_scale
    }
  }

  # ---- Starting values and fit ------------------------------------------------
  sizes <- c(p, hidden, nout)
  draw <- function() {
    th <- if (is.null(init)) .mlp_init(sizes, activation) else .mlp_flatten(init, sizes)
    list(theta = th, seed = sample.int(.Machine$integer.max, 1L))
  }
  start <- if (is.null(seed)) draw() else .with_seed(seed, draw())
  eng <- mlp_fit_cpp(x, ymat, w, sizes, .mlp_act(activation), .mlp_fam(family), alpha,
                     start$theta, if (solver == "lbfgs") 0L else 1L,
                     c(max_iter, tol, memory, 0, 30, batch_size, learning_rate, beta1, beta2,
                       epsilon, n_iter_no_change, shuffle, start$seed), threads)
  if (eng$status == 3L || any(!is.finite(eng$theta)))
    stop("mlp: the objective became infinite or undefined",
         if (solver == "adam") "; try a smaller learning_rate." else ".", call. = FALSE)
  net <- .mlp_unflatten(eng$theta, sizes)
  out <- list(
    weights = net$weights, biases = net$biases, sizes = sizes, hidden = hidden,
    activation = activation, family = family, classes = classes, alpha = alpha,
    solver = solver, loss = eng$loss, loss_curve = eng$loss_curve,
    iterations = eng$iterations, converged = eng$status %in% c(1L, 2L), status = eng$status,
    standardize = standardize, x_center = x_center, x_scale = x_scale, y_center = y_center,
    y_scale = y_scale, nobs = n, xnames = xnames, factor_info = factor_info,
    na.medians = na_medians, na.modes = na_modes, na.action = na.action,
    start = list(theta = start$theta, seed = start$seed), call = cl)
  class(out) <- "mlp"
  out
}

# The default penalty: 1 per fit with all rows at every step; Adam divides the
# penalty by the weight of a batch, not of all rows, so its default is scaled to
# act on a row as strongly as 1 does under L-BFGS.
.mlp_default_alpha <- function(n, solver, batch_size = 200L) {
  if (identical(solver, "adam") || (identical(solver, "auto") && n > 20000L))
    min(1, max(1, min(batch_size, n)) / n)
  else 1
}

.mlp_act <- function(a) match(a, c("relu", "tanh", "logistic", "identity")) - 1L
.mlp_fam <- function(f) match(f, c("gaussian", "binomial", "multinomial")) - 1L

# Glorot and Bengio's uniform starting values, as in scikit-learn: weights and
# biases of a layer are uniform on (-b, b), b = sqrt(6 / (inputs + units)), or
# sqrt(2 / (inputs + units)) for the logistic activation.
.mlp_init <- function(sizes, activation) {
  f <- if (activation == "logistic") 2 else 6
  unlist(lapply(seq_len(length(sizes) - 1L), function(l) {
    b <- sqrt(f / (sizes[l] + sizes[l + 1L]))
    c(stats::runif(sizes[l] * sizes[l + 1L], -b, b), stats::runif(sizes[l + 1L], -b, b))
  }))
}

# The parameter vector of the engine: for each layer W (units x inputs, by
# column), then the biases.
.mlp_flatten <- function(net, sizes) {
  nl <- length(sizes) - 1L
  if (!is.list(net) || length(net$weights) != nl || length(net$biases) != nl)
    stop("mlp: init must be a list with `weights` and `biases`, one entry per layer.",
         call. = FALSE)
  unlist(lapply(seq_len(nl), function(l) {
    W <- net$weights[[l]]
    b <- net$biases[[l]]
    if (!is.matrix(W) || nrow(W) != sizes[l + 1L] || ncol(W) != sizes[l] ||
        length(b) != sizes[l + 1L])
      stop("mlp: init has the wrong shape in layer ", l, ".", call. = FALSE)
    c(as.numeric(W), as.numeric(b))
  }))
}

.mlp_unflatten <- function(theta, sizes) {
  nl <- length(sizes) - 1L
  weights <- vector("list", nl)
  biases <- vector("list", nl)
  at <- 0L
  for (l in seq_len(nl)) {
    m <- sizes[l] * sizes[l + 1L]
    weights[[l]] <- matrix(theta[at + seq_len(m)], sizes[l + 1L], sizes[l])
    at <- at + m
    biases[[l]] <- theta[at + seq_len(sizes[l + 1L])]
    at <- at + sizes[l + 1L]
  }
  list(weights = weights, biases = biases)
}

# The numeric predictor matrix of newdata, in the units of the network.
.mlp_newdata <- function(object, newdata) {
  if (inherits(newdata, "Matrix")) newdata <- as.matrix(newdata)
  x <- .enet_newdata_matrix(object, newdata)
  if (!is.double(x)) storage.mode(x) <- "double"
  if (anyNA(x)) x <- .rr_na_impute_newdata(x, object$na.medians, prefix = "mlp")
  else x <- list(x = x, na_rows_mask = NULL)
  na_rows <- x$na_rows_mask
  x <- x$x
  if (object$standardize)
    x <- sweep(sweep(x, 2L, object$x_center, "-"), 2L, object$x_scale, "/")
  list(x = x, na_rows = na_rows)
}

#' Predictions from a neural network
#'
#' @param object A fit from [mlp()].
#' @param newdata A matrix or data frame with the predictors of the fit.
#' @param type `"response"`: the predicted value, or the probability of the
#'   second class, or a matrix of class probabilities for several classes.
#'   `"link"`: the output of the network (log-odds, or class scores).
#'   `"class"`: the most probable class.
#' @param nthreads The number of threads, as for [mlp()].
#' @param ... Not used.
#' @return A vector, or for `"response"` and `"link"` with several classes a
#'   matrix with one column per class.
#' @export
predict.mlp <- function(object, newdata = NULL, type = c("response", "link", "class"),
                        nthreads = 0L, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) stop("mlp: newdata is required.", call. = FALSE)
  if (type == "class" && object$family == "gaussian")
    stop("mlp: type = \"class\" needs a binomial or multinomial fit.", call. = FALSE)
  nd <- .mlp_newdata(object, newdata)
  theta <- .mlp_flatten(object, object$sizes)
  o <- mlp_predict_cpp(nd$x, object$sizes, .mlp_act(object$activation), theta,
                       .hal_threads(nthreads))
  rn <- rownames(nd$x)
  if (object$family == "gaussian") {
    out <- o[, 1L] * object$y_scale + object$y_center
    names(out) <- rn
  } else if (object$family == "binomial") {
    eta <- o[, 1L]
    out <- switch(type, link = eta, response = stats::plogis(eta),
                  class = factor(object$classes[1L + (eta > 0)], levels = object$classes))
    names(out) <- rn
  } else {
    if (type == "link") out <- o
    else if (type == "response") {
      e <- exp(o - apply(o, 1L, max))
      out <- e / rowSums(e)
    } else out <- factor(object$classes[max.col(o, "first")], levels = object$classes)
    if (is.matrix(out)) dimnames(out) <- list(rn, object$classes) else names(out) <- rn
  }
  if (any(nd$na_rows)) {
    if (is.matrix(out)) out[nd$na_rows, ] <- NA else out[nd$na_rows] <- NA
  }
  out
}

#' The weights of a neural network
#'
#' @param object A fit from [mlp()].
#' @param standardized `FALSE` (the default) gives the network in the units of
#'   the data: applied to the raw predictors it returns what
#'   `predict(type = "link")` returns (for a continuous outcome, the
#'   prediction). `TRUE` gives the weights as they were trained, on the
#'   standardised predictors and outcome.
#' @param ... Not used.
#' @return A list with `weights` (one matrix per layer, a row per unit and a
#'   column per input) and `biases` (one vector per layer).
#' @export
coef.mlp <- function(object, standardized = FALSE, ...) {
  W <- object$weights
  b <- object$biases
  if (!standardized && object$standardize) {
    # x -> (x - center) / scale is folded into the first layer, and
    # out -> out * y_scale + y_center into the last (Lean: eval_inAffine,
    # eval_outAffine).
    s <- 1 / object$x_scale
    t <- -object$x_center / object$x_scale
    b[[1L]] <- b[[1L]] + as.numeric(W[[1L]] %*% t)
    W[[1L]] <- sweep(W[[1L]], 2L, s, "*")
    L <- length(W)
    W[[L]] <- W[[L]] * object$y_scale
    b[[L]] <- b[[L]] * object$y_scale + object$y_center
  }
  colnames(W[[1L]]) <- object$xnames
  L <- length(W)
  if (!is.null(object$classes) && object$family == "multinomial") {
    rownames(W[[L]]) <- object$classes
    names(b[[L]]) <- object$classes
  }
  list(weights = W, biases = b)
}

#' @export
print.mlp <- function(x, ...) {
  cat("Neural network (", x$family, ")\n", sep = "")
  p <- length(x$xnames)
  cat(x$nobs, " rows, ", p, " predictor", if (p != 1L) "s", "\n", sep = "")
  if (length(x$hidden))
    cat("Hidden layers: ", paste(x$hidden, collapse = ", "), " (", x$activation, "); ",
        sep = "")
  else cat("No hidden layer; ")
  npar <- sum(lengths(x$weights)) + sum(lengths(x$biases))
  cat(npar, " parameters, alpha = ", format(x$alpha), "\n", sep = "")
  cat("Solver ", x$solver, ": ", x$iterations,
      if (x$solver == "adam") " epoch" else " iteration", if (x$iterations != 1L) "s",
      switch(as.character(x$status), "0" = ", stopped at max_iter",
             "1" = ", converged", "2" = ", stopped: no further decrease found", ""),
      "; objective ", format(x$loss, digits = 5), "\n", sep = "")
  invisible(x)
}
