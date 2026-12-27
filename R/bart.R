# bart -- Bayesian additive regression trees
#
# File layout:
#   1. bart()            -- S3 generic
#   2. bart.formula()    -- formula -> matrix dispatch
#   3. bart.default()    -- validation, cut points and bins, prior
#                           calibration, the sampler (src/bart.cpp)
#   4. .bart_cuts(), .bart_bin()  -- cut points of a predictor, and its bins
#   5. predict.bart_rr(), print.bart_rr(), summary.bart_rr()
#      (class "bart_rr": other packages register methods for class "bart")
#
# Conventions:
#   - C++ engines: bart_fit_cpp, bart_predict_cpp (see src/bart.cpp).
#   - The sampler works on a scaled response: gaussian y is shifted and
#     scaled to [-0.5, 0.5]; a binary response is modelled on the probit
#     scale. `$scale` and `$shift` map the stored leaf values back.
#   - Determinism: each chain has its own random stream derived from `seed`;
#     the result depends on `n.chains`, never on `nthreads`.

# ============================================================================
#  S3 generic
# ============================================================================

#' Bayesian additive regression trees
#'
#' Fits a sum-of-trees model by Markov chain Monte Carlo and returns draws
#' from the posterior distribution of the regression function. Each tree is
#' kept small by its prior, so the fit is a sum of many weak pieces, and the
#' draws give point predictions together with their uncertainty.
#'
#' The model and its priors are those of Chipman, George and McCulloch
#' (2010): a node at depth `d` splits with probability
#' `base * (1 + d)^(-power)`, leaf values are normal with a variance chosen
#' so that the sum of `n.trees` leaves covers the range of the response
#' (`k`), and the residual variance has a scaled inverse chi-squared prior
#' (`sigdf`, `sigquant`). A binary response is modelled by probit regression
#' on a latent normal variable.
#'
#' The sampler is Bayesian backfitting: each sweep makes one
#' Metropolis-Hastings move on every tree (grow a leaf, prune a pair of
#' sibling leaves, or change the rule above one) and redraws its leaf values.
#' With `proposal = "uniform"` a move draws its rule from the prior, as in the
#' classical sampler. With `proposal = "likelihood"` every cut point of the
#' chosen predictor is scored by its marginal likelihood in the same pass
#' over the data and the cut is drawn in proportion (the idea behind the
#' grow-from-root sampler of He and Hahn 2023, used here inside reversible
#' moves). Both target the same posterior. The second costs a fixed amount
#' more per move, which doubles the cost of a sweep on a few hundred rows
#' and matters little on many thousands, and it moves through the posterior
#' faster; on large data, where the classical proposals mix slowly, that
#' shows as a better posterior mean and intervals closer to their nominal
#' coverage for the same number of sweeps. `proposal = "auto"` (the default)
#' therefore uses `"likelihood"` when there are at least 4,000 rows and
#' `"uniform"` otherwise.
#'
#' Arguments and defaults follow `bart()` of the dbarts package where the two
#' have a counterpart (`n.trees` is its `ntree`, `n.samples` its `ndpost`,
#' `n.burn` its `nskip`, `n.thin` its `keepevery`, `n.chains` its `nchain`,
#' `offset` its `binaryOffset`). Two things differ. The trees are kept by
#' default (`keep.trees`), because `predict()` on new data needs them, where
#' dbarts takes the test rows at fit time. And a predictor with at most 20
#' distinct values gets one cut point between each pair of neighbouring values, not
#' `numcut` points of which most coincide, so that the sampler knows when
#' such a predictor has no split left to offer.
#' Several chains (`n.chains = 4`, say) cost little on several threads and
#' give a better posterior mean and better-calibrated intervals than one long
#' chain, because separate chains settle in different regions of the
#' posterior.
#'
#' With `na.action = "na.learn"` the sampler keeps every row and learns where
#' missing predictor values go ("missingness incorporated in attributes",
#' Kapelner and Bleich, arXiv:1306.0618, who study it for BART). The default
#' stays `"impute"`. In plain words: the rule of a split on a predictor that
#' has missing values also names a side, left or right, for the rows whose
#' value is missing; the side is part of the rule, it is a fair coin in the
#' prior, and the sampler learns it together with the cut point. For each
#' distinct pattern of missingness (the set of rows that are missing) there
#' is also one indicator attribute, "is missing", that a tree can split on to
#' separate missing from observed rows; the number of splits on each is
#' returned in `varcount.na`. Cut points are computed from the observed
#' values only, and `numcut` is at most 254 (the code 255 marks a missing
#' value). The indicators enlarge the set of predictors a split is drawn
#' from, so each original predictor is chosen with a smaller probability than
#' in a fit without missing values. Prediction sends a missing value in
#' newdata to the side the stored rule names. A column that had no missing
#' value in training has no learned side: its missing values in newdata go,
#' at every split on that column, to the child that held more training rows
#' (the left one on a tie), with a warning. A split on a column that had
#' missing values in training, but none at that node, keeps the side the
#' sampler holds there; in the prior it is a fair coin, and in a check on
#' pure-noise responses about half of the stored sides pointed right. A
#' categorical predictor with missing values in a data frame needs
#' `encoding = "onehot"` (with `"means"` or `"integer"` it is an error); its
#' missing value is then missing in every indicator column of the factor. A
#' numeric column with missing values also works with `encoding = "means"`. With no
#' missing value in `x` the fit is the same as with `na.action = "impute"`,
#' draw for draw, and fits with `"impute"` or `"omit"` are the same, to the
#' last bit, as in roadrunner 0.0.0.9085. A fit made with `"na.learn"` stores
#' extra tree information and cannot be read by an older roadrunner; fits made
#' by older versions still predict identically. With `"na.learn"`, NaN and
#' infinite values in `x` are errors.
#'
#' With `encoding = "native"` a factor is not expanded into indicator columns.
#' A factor with at least three declared levels is one attribute of the
#' sampler, and a split on it sends some of its levels left and the others
#' right. The prior is uniform over the ways to divide the levels still
#' available at the node (the ones no split above it has already separated)
#' into two non-empty groups, a division counted once, and, when the factor
#' has missing values, over the side the missing rows take. A split on a
#' factor with `m` available levels is therefore charged about `(m - 1) log(2)`
#' nats by the prior, much more than a split on a number: a grouping effect
#' has to earn it. With at most 8 available levels every division is scored by
#' its marginal likelihood and one is drawn in proportion, as the cut points
#' of a number are with `proposal = "likelihood"`. With more, the levels are
#' ordered by the average residual of their rows, the divisions along that
#' order are scored, and a division is drawn from a mixture of those scores
#' (weight 0.9) and the prior (weight 0.1); the acceptance probability of the
#' move is corrected for that proposal, so the target stays the posterior
#' under the uniform prior whatever the ordering. `proposal = "auto"`
#' therefore uses `"likelihood"` whenever a fit has a native factor;
#' `proposal = "uniform"` draws divisions from the prior and may mix slowly
#' with many levels (it targets the same posterior). A declared level with no
#' training row is an ordinary level with no data: the prior sends it to
#' either side; `droplevels()` removes such levels. At most 255 levels are
#' allowed per factor. A two-level factor or a logical column becomes a 0/1
#' column and an ordered factor a column of its level numbers, split by
#' level order, so a fit without an unordered factor of three or more levels
#' is the fit of those numeric columns (for two-level factors and logical
#' columns, the one-hot fit, to the last bit). A character column is turned
#' into a factor with `factor(as.character(x))` first, so its levels are the
#' sorted unique strings. In a formula, any main-effect term whose value is a
#' factor or character vector, including `factor(g)`, `as.character(g)` or
#' `I(f)`, is one native categorical attribute (predict rebuilds it from new
#' data and aligns its levels with training); a factor inside an interaction
#' (`:`, `*`, `%in%`) is an error. A transformation that gives a numeric
#' column is expanded by `model.matrix()` as usual. With `na.action = "na.learn"` a
#' missing factor value is sent by the side the rule names, like a missing
#' number. In `predict()` a level that was not declared in training is an
#' error (set the value to `NA` in a fit made with `"na.learn"` to send it like
#' a missing value); a declared level without training rows follows the side
#' the sampler gave it. Missing factor values in `predict()` from a fit made
#' with the default `na.action = "impute"` are filled as for numeric columns in
#' that mode; the finite prediction with a warning for a column that had no
#' missing values in training applies to `"na.learn"` fits.
#'
#' The default stays `encoding = "onehot"`: calls that do not ask for
#' `"native"`, and every call on a matrix, return the numbers of 0.0.0.9087 to
#' the last bit (checked in 34 cross-build scenarios, and a fit without a
#' native factor gains no element). A fit with a native factor cannot be read
#' by an older version of the package. Other code can test for the option with
#' `"native" %in% eval(formals(roadrunner:::bart.default)$encoding)`. Target
#' statistics are not offered: they use the response to build a predictor,
#' which a posterior sampler that conditions on the predictors cannot do;
#' `encoding = "means"` is the analogue that does not.
#'
#' When it helps, and when it does not. `"native"` is an option to try for a
#' factor with many levels, not a replacement for the default. Held-out root
#' mean squared error against the noiseless truth, native over one-hot, in
#' small simulated designs (not a guarantee for other data):
#'
#' * The effect is a grouping of the levels into three groups (two numeric
#'   covariates, noise sd 1). With 12 levels, 400 rows and 10 replicates the
#'   ratio was 0.74 with 10 trees and 0.93 with 50 trees (native better in
#'   10 and 8 of 10). With 30 levels (five groups), 600 rows and 8 replicates
#'   it was 0.64 with 10 trees and 0.72 with 50 trees (better in 8 of 8 both
#'   times).
#' * One-hot is adequate (3 levels, one of them shifted, 300 rows, 20
#'   replicates): 0.90 with 10 trees and 1.00 with 50 trees.
#' * Pure noise, no effect of the factor: the error of native was 1.15 times
#'   that of one-hot with 6 levels and 1.24 times with 20 levels (10
#'   replicates each).
#'
#' The advantage shrinks as trees are added and can reverse at about a dozen
#' levels with the default number of trees: in an informal check by the
#' author of the change (12 levels, 400 rows, 100 trees, 6 seeds) the error
#' was 0.300 for native and 0.277 for one-hot. The prior charges a split on a
#' factor with many levels more than the few splits that one-hot needs for a
#' small group, so a grouping has to be strong to earn it.
#'
#' In small simulated designs (400 to 600 training rows; 20 or 30 replicates
#' each; evidence for these designs, not a guarantee) the ratio of the
#' held-out root mean squared error of `"na.learn"` to that of `"impute"`,
#' against the noiseless truth, was 1.01 with values missing completely at
#' random. When missingness carried signal it was 0.15 (gaussian), 0.36
#' (binomial, error in the predicted probability) and 0.68 for a milder
#' design in which the filled-in value partly reveals the missingness
#' (continuous column).
#'
#' @param x A numeric matrix or data frame of predictors, or a model
#'   formula when calling the formula method.
#' @param y Response: numeric for `family = "gaussian"`; 0/1, logical or a
#'   two-level factor for `family = "binomial"`.
#' @param data A data frame; used by the formula method only.
#' @param family `"gaussian"` (default) or `"binomial"` (probit link).
#' @param n.trees Number of trees in the sum. Default `200`.
#' @param n.samples Posterior draws kept per chain. Default `1000`.
#' @param n.burn Sweeps discarded at the start of each chain. Default `100`.
#' @param n.chains Number of independent chains. Default `1`.
#' @param n.thin Sweeps per kept draw. Default `1`.
#' @param k Leaf-value prior: the sum of the trees is given a prior standard
#'   deviation of half the range of the response divided by `k`. Default `2`.
#' @param power,base Tree prior: a node at depth `d` splits with probability
#'   `base * (1 + d)^(-power)`. Defaults `2` and `0.95`.
#' @param sigdf,sigquant Prior of the residual variance (gaussian): a scaled
#'   inverse chi-squared distribution with `sigdf` degrees of freedom, placed
#'   so that `sigquant` of its mass lies below the rough estimate `sigest`.
#'   Defaults `3` and `0.9`.
#' @param sigest Rough estimate of the residual standard deviation. Default:
#'   the residual standard deviation of a least-squares fit, or the standard
#'   deviation of `y` when there are too few rows for one.
#' @param numcut Largest number of cut points per predictor (at most 255).
#'   A predictor with at most 20 distinct values gets a cut point between
#'   each pair of neighbouring values. Any other predictor gets `numcut` cut
#'   points, evenly spaced over its range, or at its quantiles when
#'   `usequants = TRUE` (between its values when there are few enough). Default `100`.
#' @param usequants Place the cut points of a predictor with many distinct
#'   values at its quantiles (`TRUE`) or evenly over its range (`FALSE`,
#'   the default).
#' @param offset Binomial fits: the model is
#'   \eqn{P(y = 1) = \Phi(\mathrm{offset} + f(x))}{P(y = 1) = Phi(offset + f(x))}.
#'   Default `0`.
#' @param min.leaf Smallest number of rows in a leaf. Default `1`.
#' @param max.depth Largest depth of a tree; a safeguard, since the prior
#'   makes deep trees very unlikely. Default `20`.
#' @param proposal How a move chooses the cut point of a rule: `"uniform"`,
#'   `"likelihood"`, or `"auto"` (default), which picks by the number of
#'   rows; see Details. The choice made is stored in the fit.
#' @param weights Optional positive weights (gaussian only): the residual
#'   variance of row `i` is `sigma^2 / weights[i]`.
#' @param seed Optional integer seed. With a seed the fit is reproducible and
#'   does not depend on `nthreads`; without one a seed is drawn from R's
#'   random number generator.
#' @param nthreads Number of threads. `0` (the default) uses
#'   `getOption("roadrunner.nthreads")` when that is set and every available
#'   thread otherwise; `1` = serial. Chains run side by side; with 4,096 rows or more the
#'   threads left over (all of them with one chain) share the passes over the
#'   rows inside each chain. The result is identical for every value.
#' @param keep.trees If `TRUE` (default), the sampled trees are stored so
#'   that `predict()` can be called on new data.
#' @param na.action How to handle missing values in `x`: `"impute"` (default)
#'   fills them with column medians, `"omit"` drops incomplete rows, and
#'   `"na.learn"` keeps every row and learns where missing values go
#'   (missingness incorporated in attributes; for BART see Kapelner and
#'   Bleich, arXiv:1306.0618), as `na.action = "na.learn"` does in [frf()].
#'   The default is `"impute"`. See Details.
#' @param encoding,encoding_spec How factor columns of a data frame are
#'   turned into numeric columns; see [rr_encode_factors()]. `encoding =
#'   "native"` keeps each factor as one attribute whose rules divide its levels
#'   into two groups (see Details): an unordered factor with three or more
#'   declared levels is such an attribute, a two-level factor or a logical
#'   column is a 0/1 column, an ordered factor a column of level numbers, and a
#'   character column is first made a factor with `factor(as.character(x))`. It cannot be combined with
#'   `encoding_spec`, and a matrix `x` ignores `encoding`.
#' @param subset Optional subset of rows; used by the formula method only.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... Passed from the formula method to the default method.
#'
#' @return An object of class `"bart_rr"` (the name avoids a clash with the
#'   `"bart"` class of other packages): a list with, among others,
#'   \describe{
#'     \item{`fitted.values`}{Posterior mean of the regression function at
#'       the training rows (a probability for `family = "binomial"`).}
#'     \item{`sigma`}{Draws of the residual standard deviation (gaussian).}
#'     \item{`varcount`}{Matrix with one row per draw and one column per
#'       predictor: how many splits use the predictor.}
#'     \item{`varcount.na`}{`na.action = "na.learn"` fits with missing values
#'       in `x` only: the same for the indicator attributes of missingness,
#'       one column per distinct pattern of missingness (named for the first
#'       column with that pattern, plus `.NA`).}
#'     \item{`mia`}{`na.action = "na.learn"` fits only: the columns with
#'       missing values (`cols`), the groups of columns sharing a pattern
#'       (`groups`), the first column of each group (`rep`) and the names
#'       of the indicators (`names`).}
#'     \item{`trees`}{The stored trees of every draw. With a native factor also
#'       `cix` (for each node, the index of its set of levels, or -1), `catbits`
#'       (the sets, `catw` 32-bit words each; bit `l` of a set: level code `l`
#'       goes left) and `catw`.}
#'     \item{`native`}{`encoding = "native"` fits on a data frame only: `names`
#'       of the columns, their `type`, the declared `levels` of the non-numeric
#'       ones and `cat`, 1 for the columns that are categorical attributes.}
#'     \item{`n.draws`}{Number of posterior draws, `n.samples * n.chains`.}
#'     \item{`accept`}{Acceptance rates of the moves, one row per chain. With
#'       `proposal = "likelihood"`, `change` is the redrawing of a cut and
#'       `switch` the change of a rule's predictor.}
#'   }
#'
#' @references
#' Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART: Bayesian
#' additive regression trees. *The Annals of Applied Statistics*, 4(1),
#' 266--298.
#'
#' He, J. and Hahn, P. R. (2023). Stochastic tree ensembles for regularized
#' nonlinear regression. *Journal of the American Statistical Association*,
#' 118(541), 551--570.
#'
#' Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and
#' polychotomous response data. *Journal of the American Statistical
#' Association*, 88(422), 669--679.
#'
#' Kapelner, A. and Bleich, J. Prediction with missing data via Bayesian
#' additive regression trees. arXiv:1306.0618.
#'
#' @seealso [predict.bart_rr()]
#'
#' @examples
#' set.seed(1)
#' x <- matrix(runif(300 * 4), 300, 4)
#' y <- 10 * sin(pi * x[, 1] * x[, 2]) + 5 * x[, 3] + rnorm(300)
#' fit <- bart(x, y, n.trees = 50, n.samples = 100, n.burn = 50, seed = 1)
#' fit
#' predict(fit, x[1:3, ], interval = "credible")
#'
#' # Missing values: learn where they go
#' xm <- x
#' xm[sample(300, 60), 1] <- NA
#' fitm <- bart(xm, y, n.trees = 50, n.samples = 100, n.burn = 50, seed = 1,
#'              na.action = "na.learn")
#' predict(fitm, xm[1:3, ])
#'
#' # A factor whose effect is a grouping of its levels, kept as one attribute
#' g <- factor(sample(letters[1:12], 300, TRUE))
#' d <- data.frame(g = g, x = x[, 1])
#' yg <- c(-1, 0, 1)[as.integer(g) %% 3 + 1] + d$x + rnorm(300, sd = 0.3)
#' fitg <- bart(d, yg, n.trees = 50, n.samples = 100, n.burn = 50, seed = 1,
#'              encoding = "native")
#' predict(fitg, d[1:3, ])
#'
#' @export
bart <- function(x, ...) UseMethod("bart")

#' @rdname bart
#' @export
bart.formula <- function(x, data = NULL, subset = NULL,
                         na.action = c("impute", "omit", "na.learn"), weights = NULL, ...) {
  na.action <- match.arg(na.action)
  formula <- x
  if (is.null(data)) data <- environment(formula)
  cl <- match.call()

  mfcall <- match.call(expand.dots = FALSE)
  mfcall[[1L]] <- quote(stats::model.frame)
  names(mfcall)[names(mfcall) == "x"] <- "formula"
  mfcall$`...` <- NULL
  mfcall$na.action <- quote(stats::na.pass)
  mf <- eval(mfcall, parent.frame())
  yv <- .rr_model_response(mf)
  if (is.null(yv))
    stop("bart: response variable is missing from formula/data.", call. = FALSE)
  w <- stats::model.weights(mf)

  # encoding = "native": factors enter as columns of a data frame (see
  # .bart_formula_native_frame); everything else below is for the other encodings.
  enc_arg <- list(...)[["encoding"]]
  if (length(enc_arg) == 1L && is.character(enc_arg) &&
      identical(eval(formals(bart.default)$encoding)[pmatch(enc_arg, eval(formals(bart.default)$encoding),
                                                              nomatch = 0L)],
                "native")) {
    xdf <- .bart_formula_native_frame(attr(mf, "terms"), mf)
    out <- bart.default(x = xdf, y = yv, weights = w, na.action = na.action, ...)
    out$call <- cl
    tt <- attr(mf, "terms")
    out$terms <- tt
    out$xlevels <- stats::.getXlevels(tt, mf)
    return(out)
  }

  # Missing factor values are filled here, before the indicator columns exist.
  nf <- if (identical(na.action, "na.learn")) list(df = mf, modes = NULL, force = FALSE)
        else .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = na.action, prefix = "bart")
  mf <- nf$df
  mm <- .rr_model_matrix(attr(mf, "terms"), mf)
  if ("(Intercept)" %in% colnames(mm))
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if (nf$force) attr(mm, "rr_na_force") <- TRUE

  out <- bart.default(x = mm, y = yv, weights = w, na.action = na.action, ...)
  out$na.modes <- nf$modes
  out$call <- cl
  tt <- attr(mf, "terms")   # with "predvars": poly(), scale(), ... keep their basis
  out$terms <- tt
  out$xlevels <- stats::.getXlevels(tt, mf)
  out$xordered <- vapply(names(out$xlevels), function(v) is.ordered(mf[[v]]), logical(1L))
  out
}

#' @rdname bart
#' @export
bart.default <- function(x, y,
                         family    = c("gaussian", "binomial"),
                         n.trees   = 200L,
                         n.samples = 1000L,
                         n.burn    = 100L,
                         n.chains  = 1L,
                         n.thin    = 1L,
                         k         = 2,
                         power     = 2,
                         base      = 0.95,
                         sigdf     = 3,
                         sigquant  = 0.9,
                         sigest    = NULL,
                         numcut    = 100L,
                         usequants = FALSE,
                         offset    = 0,
                         min.leaf  = 1L,
                         max.depth = 20L,
                         proposal  = c("auto", "uniform", "likelihood"),
                         weights   = NULL,
                         seed      = NULL,
                         nthreads  = 0L,
                         keep.trees = TRUE,
                         na.action = c("impute", "omit", "na.learn"),
                         encoding  = c("onehot", "means", "integer", "auto", "native"),
                         encoding_spec = NULL,
                         tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("bart", tune, match.call(), environment(), x, y))
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  cl <- match.call()
  family    <- match.arg(family)
  na.action <- match.arg(na.action)
  encoding  <- match.arg(encoding)
  proposal  <- match.arg(proposal)
  extra <- list(...)
  # Move probabilities: grow, prune, and for proposal = "likelihood" redraw
  # a cut; the rest changes a rule (its predictor too). Not part of the
  # documented interface.
  p_grow  <- if (is.null(extra$p.grow)) 0.25 else extra$p.grow
  p_prune <- if (is.null(extra$p.prune)) 0.25 else extra$p.prune
  p_cut   <- if (is.null(extra$p.cut)) 0.35 else extra$p.cut

  # ---- Predictors -----------------------------------------------------------
  encoding_info <- NULL
  factor_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  mia_on <- identical(na.action, "na.learn")
  native <- NULL
  native_on <- identical(encoding, "native") && is.data.frame(x)
  if (native_on && !is.null(encoding_spec))
    stop("bart: encoding_spec cannot be used with encoding = \"native\".", call. = FALSE)
  if (is.data.frame(x)) {
    if (mia_on) {
      if (!(identical(encoding, "onehot") && is.null(encoding_spec)) && !native_on &&
          any(vapply(x, function(z) .rr_is_cat(z) && anyNA(z), logical(1L))))
        stop("bart: na.action = \"na.learn\" with missing values in a categorical ",
             "column needs encoding = \"onehot\".", call. = FALSE)
      nf <- list(df = x, modes = NULL, force = FALSE, na_rows = NULL)
    } else {
      nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "bart")
    }
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    if (native_on) {
      nd0 <- .bart_native_design(x)
      x <- nd0$x
      native <- nd0$recipe
    } else if (identical(encoding, "onehot") && is.null(encoding_spec)) {
      nm_orig <- names(x)
      is_cat <- vapply(x, function(z) is.factor(z) || is.character(z), logical(1L))
      if (any(is_cat)) {
        for (j in which(is_cat))
          if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
        mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
        xmm <- .rr_model_matrix(stats::terms(mf), mf)
        if ("(Intercept)" %in% colnames(xmm))
          xmm <- xmm[, colnames(xmm) != "(Intercept)", drop = FALSE]
        factor_info <- list(xlevels = lapply(x[is_cat], levels), orig_names = nm_orig,
                            expanded_names = colnames(xmm),
                            ordered = vapply(x[is_cat], is.ordered, logical(1L)))
        x <- xmm
      } else {
        x <- .rr_num_matrix(x, "bart")
        colnames(x) <- nm_orig
      }
    } else {
      enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec, prefix = "bart")
      x <- enc$x
      encoding_info <- enc$encoding_info
    }
  }
  if (!is.matrix(x) || !is.numeric(x))
    stop("bart: x must be a numeric matrix or data frame.", call. = FALSE)
  if (ncol(x) == 0L)
    stop("bart: x must have at least 1 column.", call. = FALSE)
  storage.mode(x) <- "double"

  # ---- Response ---------------------------------------------------------------
  ylevels <- NULL
  if (identical(family, "binomial")) {
    if (is.factor(y)) {
      ylevels <- levels(y)
      if (length(ylevels) != 2L)
        stop("bart: y must be binary (0/1, logical, or 2-level factor) for ",
             "family='binomial'.", call. = FALSE)
      y <- as.numeric(y) - 1
    } else if (is.logical(y)) {
      y <- as.numeric(y)
    } else if (is.numeric(y)) {
      if (!all(y[!is.na(y)] %in% c(0, 1)))
        stop("bart: y must be binary (0/1, logical, or 2-level factor) for ",
             "family='binomial'.", call. = FALSE)
      y <- as.numeric(y)
    } else {
      stop("bart: y must be binary (0/1, logical, or 2-level factor) for ",
           "family='binomial'.", call. = FALSE)
    }
  } else {
    if (!is.numeric(y))
      stop("bart: y must be numeric for family='gaussian'.", call. = FALSE)
    y <- as.numeric(y)
  }
  if (length(y) != nrow(x))
    stop("bart: length(y) must equal nrow(x).", call. = FALSE)
  if (anyNA(y) || any(!is.finite(y)))
    stop("bart: missing or non-finite values in y are not allowed.", call. = FALSE)
  if (!is.null(weights)) {
    if (identical(family, "binomial"))
      stop("bart: weights are supported for family='gaussian' only.", call. = FALSE)
    if (!is.numeric(weights) || length(weights) != length(y))
      stop("bart: weights must be numeric with one value per row.", call. = FALSE)
    if (anyNA(weights) || any(!is.finite(weights)) || any(weights <= 0))
      stop("bart: weights must be strictly positive and finite.", call. = FALSE)
    weights <- as.numeric(weights)
  }

  # ---- Missing values ---------------------------------------------------------
  if (mia_on) {
    # Missing values stay; NaN and Inf are errors, as for the other actions.
    .bart_check_finite(x)
    na_res <- list(x = x, y = y, weights = weights, na.medians = NULL, keep = NULL)
  } else {
    if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
    na_res <- .rr_na_action_x(x, y = y, weights = weights, na.action = na.action,
                              prefix = "bart", min_rows = 3L, force_medians = na_force)
  }
  x <- na_res$x
  y <- na_res$y
  weights <- na_res$weights
  na_medians <- na_res$na.medians
  na_idx <- if (!is.null(na_res$keep)) which(!na_res$keep) else NULL

  n <- nrow(x)
  p <- ncol(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(p))
  nat_cat <- if (!is.null(native)) native$cat else integer(p)
  nat_L <- if (any(nat_cat == 1L)) .bart_native_L(native) else NULL
  if (identical(proposal, "auto"))
    proposal <- if (any(nat_cat == 1L) || n >= 4000L) "likelihood" else "uniform"

  # ---- Settings ---------------------------------------------------------------
  int1 <- function(v, name, min) {
    v <- suppressWarnings(as.integer(v))
    if (length(v) != 1L || is.na(v) || v < min)
      stop("bart: ", name, " must be a single integer >= ", min, ".", call. = FALSE)
    v
  }
  n.trees   <- int1(n.trees, "n.trees", 1L)
  n.samples <- int1(n.samples, "n.samples", 1L)
  n.burn    <- int1(n.burn, "n.burn", 0L)
  n.chains  <- int1(n.chains, "n.chains", 1L)
  n.thin    <- int1(n.thin, "n.thin", 1L)
  numcut    <- int1(numcut, "numcut", 1L)
  min.leaf  <- int1(min.leaf, "min.leaf", 1L)
  max.depth <- int1(max.depth, "max.depth", 1L)
  nthreads  <- .rr_threads(int1(nthreads, "nthreads", 0L), "bart")
  if (numcut > 255L) stop("bart: numcut must be at most 255.", call. = FALSE)
  if (mia_on && numcut > 254L)
    stop("bart: numcut must be at most 254 with na.action = \"na.learn\" ",
         "(the code 255 marks a missing value).", call. = FALSE)
  num1 <- function(v, name, lo, hi) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v <= lo || v >= hi)
      stop("bart: ", name, " must be a single number in (", lo, ", ", hi, ").", call. = FALSE)
    v
  }
  k        <- num1(k, "k", 0, Inf)
  power    <- num1(power, "power", 0, Inf)
  base     <- num1(base, "base", 0, 1)
  sigdf    <- num1(sigdf, "sigdf", 0, Inf)
  sigquant <- num1(sigquant, "sigquant", 0, 1)
  if (n < 2L * min.leaf)
    stop("bart: need at least 2 * min.leaf rows.", call. = FALSE)

  if (is.null(seed)) {
    seed2 <- sample.int(.Machine$integer.max, 2L)
  } else {
    seed <- suppressWarnings(as.integer(seed))
    if (length(seed) != 1L || is.na(seed))
      stop("bart: seed must be a single integer.", call. = FALSE)
    seed2 <- c(seed, 0L)
  }

  # ---- Cut points and bins ------------------------------------------------------
  usequants <- isTRUE(usequants)
  mia <- NULL
  if (mia_on) {
    # Cut points from the observed values; bins with 255 for a missing
    # value; one indicator attribute per pattern of missingness.
    mb <- .bart_mia_bins(x, numcut, usequants,
                         cat_levels = nat_L)
    mia <- mb$mia
    cuts <- mb$cuts
    xbin <- mb$xbin
  } else {
    cuts <- lapply(seq_len(p), function(j)
      if (nat_cat[j] == 1L) .bart_cat_cuts(nat_L[j])
      else .bart_cuts(x[, j], numcut, usequants))
    names(cuts) <- colnames(x)
    xbin <- .bart_bin(x, cuts)
  }
  ncut <- lengths(cuts)

  # ---- Scale of the response and the priors -------------------------------------
  if (identical(family, "gaussian")) {
    rng <- range(y)
    yscale <- rng[2L] - rng[1L]
    if (!(yscale > 0)) yscale <- 1
    shift <- rng[1L] + 0.5 * yscale
    ys <- (y - shift) / yscale
    tau <- (0.5 / (k * sqrt(n.trees)))^2
    if (is.null(sigest)) {
      sigest <- stats::sd(y)
      # na.learn: the design holds the columns with each missing value
      # replaced by the median of its column, and the indicators.
      X_ls <- if (any(nat_cat == 1L)) .bart_native_ls_design(x, native, mia)
              else if (mia_on) .bart_mia_design(x, mia) else x
      if (n > ncol(X_ls) + 5L) {
        # Least squares with the package's own engine, whose sums do not
        # depend on the linear algebra library or its thread count; lm for
        # the designs it does not take (collinear columns).
        w_ls <- if (is.null(weights)) rep(1, n) else weights
        s_ls <- tryCatch(
          sqrt(ols_fit_cpp(cbind(1, X_ls), y, if (is.null(weights)) numeric(0) else w_ls, 1L)$sigma2),
          error = function(e) NA_real_)
        if (!is.finite(s_ls)) {
          ls <- tryCatch(stats::lm.wfit(cbind(1, X_ls), y, w_ls), error = function(e) NULL)
          if (!is.null(ls) && ls$df.residual > 0)
            s_ls <- sqrt(sum(w_ls * ls$residuals^2) / ls$df.residual)
        }
        if (is.finite(s_ls) && s_ls > 0) sigest <- s_ls
      }
    } else {
      sigest <- num1(sigest, "sigest", 0, Inf)
    }
    if (!is.finite(sigest) || sigest <= 0) sigest <- 1
    sig_s <- sigest / yscale
    lambda <- sig_s^2 * stats::qchisq(1 - sigquant, sigdf) / sigdf
    offset <- 0
  } else {
    if (!is.numeric(offset) || length(offset) != 1L || !is.finite(offset))
      stop("bart: offset must be a single finite number.", call. = FALSE)
    if (all(y == y[1L]))
      stop("bart: y has a single class; the probit model is undefined.", call. = FALSE)
    yscale <- 1
    shift <- 0
    ys <- y
    tau <- (3 / (k * sqrt(n.trees)))^2
    sig_s <- 1
    lambda <- 1
    sigest <- NULL
  }

  # rr_tune() gives its own `.engine` to run several fits side by side.
  eng <- (if (is.null(extra$.engine)) bart_fit_cpp else function(...) extra$.engine(list(...)))(
    xbin = xbin, ncut = as.integer(ncut), y = ys, w = weights,
    binary = identical(family, "binomial"),
    ntree = n.trees, nburn = n.burn, nsamp = n.samples,
    thin = n.thin, nchain = n.chains,
    alpha = base, beta = power, tau = tau, nu = sigdf, lambda = lambda,
    sigma = sig_s, offset = offset,
    min_leaf = min.leaf, max_depth = max.depth,
    p_grow = p_grow, p_prune = p_prune, p_cut = p_cut,
    scored = identical(proposal, "likelihood"),
    seed = as.integer(seed2),
    nthreads = nthreads,
    keep_trees = isTRUE(keep.trees),
    miss = if (mia_on) mia$miss else NULL,
    cat = if (any(nat_cat == 1L)) c(as.integer(nat_cat), integer(length(cuts) - p)) else NULL
  )

  varcount <- eng$varcount
  if (mia_on) {
    # The first p columns are the predictors, the rest the indicators.
    colnames(varcount) <- names(cuts)
    varcount_na <- varcount[, p + seq_along(mia$names), drop = FALSE]
    varcount <- varcount[, seq_len(p), drop = FALSE]
  } else {
    colnames(varcount) <- colnames(x)
  }
  accept <- eng$accept
  colnames(accept) <- c("grow", "prune", "change", "switch")

  out <- list(
    fitted.values   = if (identical(family, "binomial")) as.numeric(eng$prob)
                      else shift + yscale * as.numeric(eng$fit),
    linear.predictors = if (identical(family, "binomial")) offset + as.numeric(eng$fit)
                        else NULL,
    sigma           = if (identical(family, "gaussian")) yscale * as.numeric(eng$sigma)
                      else NULL,
    varcount        = varcount,
    accept          = accept,
    trees           = if (isTRUE(keep.trees))
                        c(list(code = eng$code, right = eng$right, mu = eng$mu,
                               tree_start = eng$tree_start),
                          if (mia_on) list(mdir = eng$mdir),
                          if (any(nat_cat == 1L))
                            list(cix = eng$cix, catbits = eng$catbits, catw = eng$catw))
                      else NULL,
    cuts            = cuts,
    numcut          = numcut,
    usequants       = usequants,
    proposal        = proposal,
    family          = family,
    ylevels         = ylevels,
    n.trees         = n.trees,
    n.samples       = n.samples,
    n.burn          = n.burn,
    n.chains        = n.chains,
    n.thin          = n.thin,
    n.draws         = n.samples * n.chains,
    k = k, power = power, base = base, sigdf = sigdf, sigquant = sigquant,
    sigest          = sigest,
    scale           = yscale,
    shift           = shift,
    offset          = offset,
    y               = y,
    weights         = weights,
    n               = n,
    p               = p,
    predictor_names = colnames(x),
    seed            = seed,
    call            = cl,
    terms           = NULL,
    xlevels         = NULL,
    na.dropped      = na_idx,
    na.action       = na.action,
    na.medians      = na_medians,
    na.modes        = na_modes,
    factor_info     = factor_info,
    encoding_info   = encoding_info
  )
  if (mia_on) {
    if (length(mia$names)) out$varcount.na <- varcount_na
    out$mia <- mia[c("cols", "groups", "rep", "names")]
  }
  if (!is.null(native)) out$native <- native
  class(out) <- "bart_rr"
  out
}

# ============================================================================
#  Cut points and bins
# ============================================================================

# Cut points of one predictor. With at most 20 distinct values: the midpoints
# between neighbouring values, so that every cut separates at least one row
# from the rest and a two-valued predictor has one cut. Otherwise `numcut`
# points evenly spaced strictly inside the range of the predictor, or
# (usequants) its quantiles, or the midpoints if there are no more than
# `numcut`. Evenly spaced cuts need not separate rows, but several cuts
# between two neighbouring rows let the averaged trees change gradually there:
# on small data that predicts new rows better than midpoints alone.
.bart_cuts <- function(xj, numcut, usequants = FALSE) {
  u <- unique(sort.int(xj, method = "radix"))
  nu <- length(u)
  if (nu < 2L) return(numeric(0))
  if (nu - 1L <= numcut && (usequants || nu <= 20L))
    return((u[-1L] + u[-nu]) / 2)
  if (usequants) {
    q <- unique(.bgam_quantile7(xj, seq_len(numcut) / (numcut + 1)))
    return(q[q < u[nu]])
  }
  u[1L] + (u[nu] - u[1L]) * seq_len(numcut) / (numcut + 1)
}

# Bins of the columns of x: the number of cut points strictly below each
# value, so that "x <= cuts[c]" is "bin <= c - 1".
.bart_bin <- function(x, cuts) {
  xbin <- matrix(0L, nrow(x), ncol(x))
  for (j in seq_len(ncol(x)))
    if (length(cuts[[j]]))
      xbin[, j] <- findInterval(x[, j], cuts[[j]], left.open = TRUE)
  xbin
}

# ============================================================================
#  Native categorical predictors: encoding = "native"
# ============================================================================

# Cut points of a categorical attribute with L levels: the code c (0 ..
# L - 1) is the bin, so the bins are the codes themselves.
.bart_cat_cuts <- function(L) seq_len(L - 1L) - 0.5

# Number of levels of each categorical column (0 for the others).
.bart_native_L <- function(native) {
  L <- integer(length(native$names))
  i <- native$cat == 1L
  if (any(i)) L[i] <- lengths(native$levels[native$names[i]], use.names = FALSE)
  L
}

# The numeric matrix a data frame becomes for encoding = "native", and the
# recipe (types and levels) that repeats it on new data. A categorical column
# (an unordered factor or character column with at least three declared
# levels) holds the level code 0 .. L - 1; NA stays NA. With `recipe` given
# (predict) the recipe is applied and a level it does not hold is an error.
.bart_native_design <- function(x, recipe = NULL) {
  if (is.null(recipe)) {
    nm <- names(x)
    p <- length(nm)
    type <- character(p)
    lev <- list()
    cat <- integer(p)
    out <- matrix(NA_real_, nrow(x), p, dimnames = list(NULL, nm))
    for (j in seq_len(p)) {
      v <- x[[j]]
      if (is.character(v)) v <- factor(v)
      if (is.factor(v)) {
        L <- nlevels(v)
        if (L > 255L)
          stop("bart: factor \"", nm[j], "\" has ", L, " levels; encoding = \"native\" ",
               "supports at most 255. Collapse rare levels (or droplevels()) or use ",
               "another encoding.", call. = FALSE)
        lev[[nm[j]]] <- levels(v)
        out[, j] <- as.numeric(as.integer(v))
        if (is.ordered(v)) {
          type[j] <- "ordered"
        } else {
          out[, j] <- out[, j] - 1
          if (L >= 3L) { type[j] <- "factor"; cat[j] <- 1L }
          else type[j] <- if (L == 2L) "binary" else "constant"
        }
      } else if (is.logical(v)) {
        type[j] <- "logical"
        out[, j] <- as.numeric(v)
      } else if (is.numeric(v)) {
        type[j] <- "numeric"
        out[, j] <- as.numeric(v)
      } else {
        stop("bart: column \"", nm[j], "\" of x (class ", class(v)[1L],
             ") is not numeric, logical, factor or character.", call. = FALSE)
      }
    }
    return(list(x = out,
                recipe = list(names = nm, type = type, levels = lev, cat = cat)))
  }
  nm <- recipe$names
  if (!is.data.frame(x)) {
    if (any(recipe$type != "numeric"))
      stop("bart: this fit used encoding = \"native\"; newdata must be a data frame ",
           "with the original columns.", call. = FALSE)
    if (is.null(colnames(x)) && ncol(x) == length(nm)) colnames(x) <- nm
    x <- as.data.frame(x, stringsAsFactors = FALSE)
  }
  if (!all(nm %in% names(x)))
    stop("bart: newdata is missing columns: ",
         paste(setdiff(nm, names(x)), collapse = ", "), call. = FALSE)
  out <- matrix(NA_real_, nrow(x), length(nm), dimnames = list(NULL, nm))
  for (j in seq_along(nm)) {
    v <- x[[nm[j]]]
    ty <- recipe$type[j]
    if (ty %in% c("numeric", "logical")) {
      if (!(is.numeric(v) || is.logical(v)))
        stop("bart: newdata column \"", nm[j], "\" must be numeric.", call. = FALSE)
      out[, j] <- as.numeric(v)
    } else {
      lv <- recipe$levels[[nm[j]]]
      s <- as.character(v)
      bad <- setdiff(unique(s[!is.na(s)]), lv)
      if (length(bad))
        stop("bart: newdata has factor level(s) not seen in training: ",
             .rr_name_list(bad), call. = FALSE)
      out[, j] <- match(s, lv) - if (ty == "ordered") 0 else 1
    }
  }
  list(x = out, recipe = recipe)
}

# Design of the least-squares fit that sets the prior guess of sigma when
# some column is a native categorical attribute: such a column is replaced by
# its L - 1 treatment indicators (the first level is the reference; a missing
# value gives zeros); the other columns are as in the fit with one-hot
# encoding.
.bart_native_ls_design <- function(x, native, mia = NULL) {
  na_all <- is.na(x)
  L <- .bart_native_L(native)
  parts <- vector("list", ncol(x))
  for (j in seq_len(ncol(x))) {
    xj <- x[, j]
    if (native$cat[j] == 1L) {
      d <- outer(xj, seq_len(L[j] - 1L), function(a, b) as.numeric(a == b))
      d[is.na(d)] <- 0
      parts[[j]] <- d
    } else {
      if (!is.null(mia) && j %in% mia$cols) {
        na <- is.na(xj)
        if (all(na)) next
        xj[na] <- stats::median(xj[!na])
      }
      parts[[j]] <- matrix(xj, ncol = 1L)
    }
  }
  X <- do.call(cbind, parts)
  if (!is.null(mia))
    for (g in which(mia$ind_cut))
      X <- cbind(X, as.numeric(na_all[, mia$rep[g]]))
  X
}

# Native columns of a formula fit: a factor or character variable that enters
# as a main effect is a native column; every other term is expanded by
# model.matrix as usual (without intercept). Returns the data frame the
# default method takes, its columns in term order, from a model frame `mf`
# and its terms `tt`.
.bart_formula_native_frame <- function(tt, mf) {
  labs <- attr(tt, "term.labels")
  fac <- attr(tt, "factors")
  ord <- attr(tt, "order")
  vars <- rownames(fac)
  resp <- attr(tt, "response")
  if (length(resp) && resp > 0L) vars <- vars[-resp]
  elig <- vars[vapply(vars, function(v) is.factor(mf[[v]]) || is.character(mf[[v]]),
                      logical(1L))]
  is_nat <- logical(length(labs))
  for (v in elig) {
    hit <- which(fac[v, ] > 0L)
    if (!length(hit)) next
    if (any(ord[hit] > 1L) || any(labs[hit] != v))
      stop("bart: with encoding = \"native\" a factor can enter the formula only as a ",
           "main effect; use encoding = \"onehot\" for factors inside interactions.",
           call. = FALSE)
    is_nat[hit] <- TRUE
  }
  mm <- NULL
  asg <- NULL
  if (any(!is_nat)) {
    tt_red <- if (any(is_nat)) stats::drop.terms(tt, which(is_nat), keep.response = FALSE)
              else tt
    mm <- .rr_model_matrix(tt_red, mf)
    asg <- attr(mm, "assign")
    keep <- colnames(mm) != "(Intercept)"
    mm <- mm[, keep, drop = FALSE]
    asg <- asg[keep]
  }
  kept <- which(!is_nat)
  cols <- list()
  for (i in seq_along(labs)) {
    if (is_nat[i]) {
      cols[[labs[i]]] <- mf[[labs[i]]]
    } else {
      for (j in which(asg == match(i, kept))) cols[[colnames(mm)[j]]] <- mm[, j]
    }
  }
  df <- as.data.frame(cols, check.names = FALSE, stringsAsFactors = FALSE,
                      optional = TRUE)
  if (!length(cols)) df <- data.frame(row.names = seq_len(nrow(mf)))
  df
}

# ============================================================================
#  Missing values: na.action = "na.learn"
# ============================================================================

# NaN and +-Inf in x are errors under every na.action (the message is that of
# .rr_na_action_x, which the shared helper cannot give for "na.learn").
.bart_check_finite <- function(x) {
  clean <- is.double(x) && is.finite(sum(x))
  if (!clean && (any(is.nan(x)) || any(is.infinite(x))))
    stop("bart: x contains NaN or +/-Inf values; aborting fit.",
         " (NA is handled via `na.action`; NaN / Inf are not.)", call. = FALSE)
  invisible(NULL)
}

# Cut points, bins and indicator attributes for na.action = "na.learn".
# The columns with a missing value ("MIA columns") are grouped by pattern
# (the set of rows that are missing); each group adds one indicator attribute
# ("is missing"), a one-cut attribute after the p predictors. Cut points of a
# MIA column come from its observed values; its missing values have bin 255.
# Returns the cuts (length p + q, names), the n x (p + q) bins and `mia`:
# cols, groups, rep, names (the indicators) and the engine's `miss` flags.
.bart_mia_bins <- function(x, numcut, usequants, cat_levels = NULL) {
  n <- nrow(x)
  p <- ncol(x)
  na_x <- is.na(x)
  cols <- which(colSums(na_x) > 0L)
  if (length(cols)) {
    key <- vapply(cols, function(j) paste(which(na_x[, j]), collapse = ","), "")
    groups <- unname(split(cols, match(key, unique(key))))
    rep_col <- vapply(groups, function(g) g[1L], 1L)
  } else {
    groups <- list()
    rep_col <- integer(0)
  }
  q <- length(groups)
  ind_names <- if (q) {
    make.unique(c(colnames(x), paste0(colnames(x)[rep_col], ".NA")))[-seq_len(p)]
  } else character(0)

  cuts <- vector("list", p + q)
  xbin <- matrix(0L, n, p + q)
  for (j in seq_len(p)) {
    if (j %in% cols) {
      ok <- !na_x[, j]
      cuts[[j]] <- if (!is.null(cat_levels) && cat_levels[j] > 0L) .bart_cat_cuts(cat_levels[j])
                   else .bart_cuts(x[ok, j], numcut, usequants)
      if (length(cuts[[j]]))
        xbin[ok, j] <- findInterval(x[ok, j], cuts[[j]], left.open = TRUE)
      xbin[!ok, j] <- 255L
    } else {
      cuts[[j]] <- if (!is.null(cat_levels) && cat_levels[j] > 0L) .bart_cat_cuts(cat_levels[j])
                   else .bart_cuts(x[, j], numcut, usequants)
      if (length(cuts[[j]]))
        xbin[, j] <- findInterval(x[, j], cuts[[j]], left.open = TRUE)
    }
  }
  ind_cut <- logical(q)
  for (g in seq_len(q)) {
    ind_cut[g] <- !all(na_x[, rep_col[g]])
    cuts[[p + g]] <- if (ind_cut[g]) 0.5 else numeric(0)
    if (ind_cut[g]) xbin[, p + g] <- as.integer(na_x[, rep_col[g]])
  }
  names(cuts) <- c(colnames(x), ind_names)
  miss <- integer(p + q)
  miss[cols] <- 1L
  list(cuts = cuts, xbin = xbin,
       mia = list(cols = cols, groups = groups, rep = rep_col, names = ind_names,
                  miss = miss, ind_cut = ind_cut))
}

# The design of the least-squares fit that sets the prior guess of sigma
# under na.learn: x with each missing value replaced by the median of its
# column (a column with no observed value is left out) and the indicators.
.bart_mia_design <- function(x, mia) {
  na_all <- is.na(x)
  drop <- logical(ncol(x))
  for (j in mia$cols) {
    na <- is.na(x[, j])
    if (all(na)) drop[j] <- TRUE
    else x[na, j] <- stats::median(x[!na, j])
  }
  x <- x[, !drop, drop = FALSE]
  for (g in which(mia$ind_cut))
    x <- cbind(x, as.numeric(na_all[, mia$rep[g]]))
  x
}

# Bins of new rows for a fit made with na.action = "na.learn": 255 for a
# missing value (NaN too) in any predictor column, the bin of the indicator
# of each group for the indicator attributes.
.bart_bin_mia <- function(x, object) {
  p <- object$p
  cuts <- object$cuts
  rep_col <- object$mia$rep
  xbin <- matrix(0L, nrow(x), p + length(rep_col))
  na_x <- is.na(x)
  for (j in seq_len(p)) {
    ok <- !na_x[, j]
    if (length(cuts[[j]]) && any(ok))
      xbin[ok, j] <- findInterval(x[ok, j], cuts[[j]], left.open = TRUE)
    xbin[!ok, j] <- 255L
  }
  for (g in seq_along(rep_col))
    if (length(cuts[[p + g]]))
      xbin[, p + g] <- findInterval(as.integer(na_x[, rep_col[g]]), cuts[[p + g]],
                                    left.open = TRUE)
  xbin
}

# ============================================================================
#  predict / print / summary
# ============================================================================

# newdata as the numeric matrix the fit was made on (same columns, factors
# expanded and missing values filled the way they were at fit time), and a
# mask of rows whose missing values could not be filled.
.bart_newdata <- function(object, newdata) {
  if (!is.null(object$native)) {
    nat <- object$native
    if (!is.null(object$terms)) {
      tt <- stats::delete.response(object$terms)
      for (vn in names(object$xlevels)) {
        # a bare column, or a main-effect wrapper such as factor(g) evaluated
        # in newdata the way model.frame will evaluate it
        val <- if (vn %in% names(newdata)) newdata[[vn]] else
          tryCatch(eval(str2lang(vn), newdata, environment(object$terms)),
                   error = function(e) NULL)
        if (!is.null(val)) {
          bad <- setdiff(unique(as.character(val)),
                         c(object$xlevels[[vn]], NA_character_))
          if (length(bad))
            stop("bart: newdata has factor level(s) not seen in training: ",
                 .rr_name_list(bad), call. = FALSE)
        }
      }
      mf <- stats::model.frame(tt, newdata, xlev = object$xlevels %||% list(),
                               na.action = stats::na.pass)
      if (is.null(object$mia)) mf <- .rr_na_fill_cat_new(mf, object$na.modes)$df
      newdata <- .bart_native_design(.bart_formula_native_frame(tt, mf), nat)$x
    } else {
      if (is.data.frame(newdata)) {
        if (!all(nat$names %in% names(newdata)))
          stop("bart: newdata is missing columns: ",
               paste(setdiff(nat$names, names(newdata)), collapse = ", "), call. = FALSE)
        if (is.null(object$mia))
          newdata <- .rr_na_fill_cat_new(newdata[, nat$names, drop = FALSE],
                                         object$na.modes)$df
      }
      newdata <- .bart_native_design(newdata, nat)$x
    }
  } else if (is.data.frame(newdata) && !is.null(object$encoding_info)) {
    newdata <- .rr_encode_apply_na(newdata, object, prefix = "bart")
  } else if (is.data.frame(newdata)) {
    if (!is.null(object$terms)) {
      tt <- stats::delete.response(object$terms)
      for (vn in names(object$xlevels)) {
        if (vn %in% names(newdata)) {
          bad <- setdiff(unique(as.character(newdata[[vn]])),
                         c(object$xlevels[[vn]], NA_character_))
          if (length(bad))
            stop("bart: newdata has factor level(s) not seen in training: ",
                 .rr_name_list(bad), call. = FALSE)
        }
      }
      mf <- stats::model.frame(tt, newdata, xlev = object$xlevels %||% list(),
                               na.action = stats::na.pass)
      # a column that was ordered in training is rebuilt as ordered, so unordered
      # or character newdata gets the same contrasts as the fit (fits made before
      # `xordered` was stored keep the old behaviour)
      for (vn in names(object$xordered)[object$xordered])
        if (vn %in% names(mf))
          mf[[vn]] <- factor(as.character(mf[[vn]]), levels = object$xlevels[[vn]], ordered = TRUE)
      mf <- .rr_na_fill_cat_new(mf, object$na.modes)$df
      mm <- .rr_model_matrix(tt, mf)
      if ("(Intercept)" %in% colnames(mm))
        mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
      newdata <- mm
    } else if (!is.null(object$factor_info)) {
      fi <- object$factor_info
      if (!all(fi$orig_names %in% colnames(newdata)))
        stop("bart: newdata is missing columns: ",
             paste(setdiff(fi$orig_names, colnames(newdata)), collapse = ", "), call. = FALSE)
      nd <- .rr_na_fill_cat_new(newdata[, fi$orig_names, drop = FALSE], object$na.modes)$df
      for (jn in names(fi$xlevels)) {
        col_chr <- as.character(nd[[jn]])
        bad <- setdiff(unique(col_chr), c(fi$xlevels[[jn]], NA_character_))
        if (length(bad))
          stop("bart: newdata has factor level(s) not seen in training: ",
               .rr_name_list(bad), call. = FALSE)
        # ordered columns keep their polynomial contrasts (fits made before
        # this was recorded have no `ordered` entry and keep the old rebuild)
        nd[[jn]] <- factor(col_chr, levels = fi$xlevels[[jn]],
                           ordered = isTRUE(fi$ordered[[jn]]))
      }
      mf_nd <- stats::model.frame(~ ., data = nd, na.action = stats::na.pass)
      mm <- .rr_model_matrix(stats::terms(mf_nd), mf_nd)
      newdata <- mm[, fi$expanded_names, drop = FALSE]
    } else {
      pn <- object$predictor_names
      if (!all(pn %in% colnames(newdata)))
        stop("bart: newdata is missing columns: ",
             paste(setdiff(pn, colnames(newdata)), collapse = ", "), call. = FALSE)
      newdata <- .rr_num_matrix(.rr_na_fill_cat_new(newdata[, pn, drop = FALSE], object$na.modes)$df,
                                "bart", "newdata")
    }
  }
  if (is.matrix(newdata) && is.numeric(newdata))
    newdata <- .rr_by_name(newdata, object$predictor_names, "bart")
  else
    stop("bart: newdata must be a numeric matrix or data frame.", call. = FALSE)
  storage.mode(newdata) <- "double"
  if (!is.null(object$mia)) {
    # na.learn: missing values are routed by the stored rules, not filled.
    if (ncol(newdata) != object$p)
      stop("bart: newdata has ", ncol(newdata), " columns; expected ", object$p, ".",
           call. = FALSE)
    return(list(x = newdata, na_mask = logical(nrow(newdata))))
  }
  imp <- .rr_na_impute_newdata(newdata, object$na.medians, prefix = "bart")
  if (ncol(imp$x) != object$p)
    stop("bart: newdata has ", ncol(imp$x), " columns; expected ", object$p, ".",
         call. = FALSE)
  list(x = imp$x, na_mask = imp$na_rows_mask)
}

#' Predictions from a `bart` fit
#'
#' Evaluates the stored posterior draws of the regression function at new
#' rows.
#'
#' @param object An object of class `"bart_rr"`, as returned by [bart()] with
#'   `keep.trees = TRUE`.
#' @param newdata A numeric matrix or data frame with the predictors used in
#'   the fit. With `newdata = NULL` and `type = "response"` the fitted values
#'   stored with the fit are returned.
#'   For a fit made with `na.action = "na.learn"`, missing values are allowed
#'   in any column and are routed by the stored rules; a column that had no
#'   missing value in training gives a warning (see [bart()]).
#' @param type `"response"` (default): the posterior mean of the regression
#'   function, or of the probability that `y = 1` for a binomial fit.
#'   `"link"`: for a binomial fit, the posterior mean on the probit scale.
#'   `"draws"`: a matrix with one row per posterior draw and one column per
#'   row of `newdata`.
#' @param interval `"none"` (default), `"credible"` for an interval for the
#'   regression function, or `"prediction"` (gaussian fits) for an interval
#'   for a new observation, which adds the residual noise of each draw. The
#'   noise is drawn with R's random number generator.
#' @param level Coverage of the interval. Default `0.95`.
#' @param nthreads Number of threads; `0` (the default) = all available,
#'   as in [bart()], `1` = serial. The result does not depend on it.
#' @param ... Unused.
#'
#' @return A numeric vector; with an interval, a matrix with columns `fit`,
#'   `lwr` and `upr`; with `type = "draws"`, a draws-by-rows matrix. Rows of
#'   `newdata` with missing values that cannot be filled give `NA` (never so
#'   for a fit with `na.action = "na.learn"`).
#'
#' @seealso [bart()]
#' @export
predict.bart_rr <- function(object, newdata = NULL,
                         type = c("response", "link", "draws"),
                         interval = c("none", "credible", "prediction"),
                         level = 0.95, nthreads = 0L, ...) {
  type <- match.arg(type)
  interval <- match.arg(interval)
  binary <- identical(object$family, "binomial")
  if (identical(type, "link") && !binary) type <- "response"
  if (identical(interval, "prediction") && binary)
    stop("bart: prediction intervals are available for family='gaussian' only.",
         call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1)
    stop("bart: level must be a single number in (0, 1).", call. = FALSE)

  if (is.null(newdata) && identical(interval, "none") && !identical(type, "draws")) {
    if (identical(type, "link")) return(object$linear.predictors)
    return(object$fitted.values)
  }
  if (is.null(object$trees))
    stop("bart: the fit was made with keep.trees = FALSE and cannot predict.", call. = FALSE)
  if (is.null(newdata))
    stop("bart: newdata is required for intervals and draws.", call. = FALSE)

  nd <- .bart_newdata(object, newdata)
  mia_fit <- !is.null(object$mia)
  if (mia_fit) {
    if (is.null(object$trees$mdir))
      stop("bart: the fit has no stored directions for missing values.", call. = FALSE)
    new_na <- setdiff(which(colSums(is.na(nd$x)) > 0L), object$mia$cols)
    if (length(new_na))
      warning("bart: newdata has missing values in column(s) ",
              paste(object$predictor_names[new_na], collapse = ", "),
              " that had none in training; they are sent, at every split, to the child",
              " with more training rows (left on a tie).", call. = FALSE)
    xbin <- .bart_bin_mia(nd$x, object)
  } else {
    xbin <- .bart_bin(nd$x, object$cuts)
  }
  want_draws <- identical(type, "draws") || identical(interval, "prediction")
  probs <- if (identical(interval, "credible")) c((1 - level) / 2, (1 + level) / 2) else numeric(0)
  tr <- object$trees
  res <- bart_predict_cpp(tr$code, tr$right, tr$mu, tr$tree_start, object$n.trees, xbin,
                          probs, binary, identical(type, "link"), object$offset,
                          object$scale, object$shift, want_draws,
                          .rr_threads(nthreads, "predict.bart_rr"),
                          mdir = if (mia_fit) tr$mdir else NULL,
                          cix = tr$cix, catbits = tr$catbits,
                          catw = if (is.null(tr$cix)) 0L else tr$catw)
  has_na <- length(nd$na_mask) && any(nd$na_mask)

  if (identical(type, "draws")) {
    out <- res$draws
    if (identical(interval, "prediction"))
      out <- out + object$sigma * matrix(stats::rnorm(length(out)), nrow(out))
    if (has_na) out[, nd$na_mask] <- NA_real_
    return(out)
  }
  fit <- as.numeric(res$mean)
  if (identical(type, "link")) fit <- object$offset + fit
  if (has_na) fit[nd$na_mask] <- NA_real_
  if (identical(interval, "none")) return(fit)

  if (identical(interval, "credible")) {
    q <- res$quant
    if (identical(type, "link")) q <- object$offset + q
  } else {
    ynew <- res$draws + object$sigma * matrix(stats::rnorm(length(res$draws)), nrow(res$draws))
    q <- t(apply(ynew, 2L, stats::quantile, probs = c((1 - level) / 2, (1 + level) / 2),
                 names = FALSE))
  }
  out <- cbind(fit = fit, lwr = q[, 1L], upr = q[, 2L])
  if (has_na) out[nd$na_mask, ] <- NA_real_
  out
}

# Split counts of the predictors, and of the indicators of missingness when
# the fit has them.
.bart_all_varcount <- function(object) {
  if (is.null(object$varcount.na)) object$varcount
  else cbind(object$varcount, object$varcount.na)
}

#' @export
print.bart_rr <- function(x, ...) {
  cat("Call:\n")
  print(x$call)
  cat("\nbart fit:  family =", x$family, "\n")
  cat("  n =", x$n, "  p (predictors) =", x$p, "\n")
  cat("  trees =", x$n.trees, "  draws =", x$n.draws,
      paste0("(", x$n.chains, " chain", if (x$n.chains > 1L) "s", " x ", x$n.samples, ")"),
      "  burn-in =", x$n.burn, "\n")
  if (!is.null(x$sigma))
    cat("  residual sd: posterior mean", format(mean(x$sigma), digits = 4),
        " (prior guess", format(x$sigest, digits = 4), ")\n")
  vc <- colMeans(.bart_all_varcount(x))
  if (!is.null(x$mia))
    cat("  missing values: na.learn (", length(x$mia$rep), " indicator(s))\n", sep = "")
  if (!is.null(x$native) && any(x$native$cat == 1L))
    cat("  factors: native level-subset rules (", sum(x$native$cat == 1L),
        " predictor(s))\n", sep = "")
  top <- utils::head(sort(vc / max(sum(vc), 1), decreasing = TRUE), 5L)
  cat("\nShare of splits, top predictors:\n")
  for (nm in names(top)) cat(sprintf("  %-14s %.3f\n", nm, top[[nm]]))
  invisible(x)
}

#' @export
summary.bart_rr <- function(object, ...) {
  vc <- colMeans(.bart_all_varcount(object))
  out <- list(
    call = object$call, family = object$family, n = object$n, p = object$p,
    n.trees = object$n.trees, n.draws = object$n.draws, n.chains = object$n.chains,
    sigma = if (is.null(object$sigma)) NULL
            else c(mean = mean(object$sigma),
                   stats::quantile(object$sigma, c(0.025, 0.975))),
    split.share = sort(vc / max(sum(vc), 1), decreasing = TRUE),
    accept = colMeans(object$accept, na.rm = TRUE)
  )
  if (!is.null(object$native) && any(object$native$cat == 1L))
    out$native_cat <- sum(object$native$cat == 1L)
  class(out) <- "summary.bart_rr"
  out
}

#' @export
print.summary.bart_rr <- function(x, ...) {
  cat("Call:\n")
  print(x$call)
  cat("\nfamily =", x$family, "  n =", x$n, "  p =", x$p, "  trees =", x$n.trees,
      "  draws =", x$n.draws, "\n")
  if (!is.null(x$native_cat))
    cat("  factors: native level-subset rules (", x$native_cat, " predictor(s))\n", sep = "")
  if (!is.null(x$sigma)) {
    cat("\nResidual standard deviation (posterior):\n")
    print(signif(x$sigma, 4))
  }
  cat("\nShare of splits by predictor:\n")
  print(round(utils::head(x$split.share, 10L), 3))
  cat("\nAcceptance rates of the moves:\n")
  print(round(x$accept, 3))
  invisible(x)
}
