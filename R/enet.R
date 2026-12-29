# enet -- elastic-net regression with a cross-validated lambda; ridge() and lasso()
#
# File layout:
#   1. enet(), ridge(), lasso(); enet.formula() turns a formula into a matrix,
#      enet.default() validates and assembles the fit
#   2. the response (.enet_response() and helpers), predictors and penalties
#   3. .enet_engine(), the single call into the C++ engine (src/enet.cpp),
#      which fits the full-data path and the K training-fold paths in parallel
#      and returns the CV curve
#   4. predict / coef / print / summary / plot methods and their helpers
#   5. enet_assess(), enet_confusion(), enet_roc()
#
# Determinism: the folds come from `foldid` or from `seed` (drawn from R's
# stream when NULL); the engine uses no R random numbers, runs each path on one
# thread and reduces the CV curve in fold order, so a fit is byte-identical for
# any `nthreads`.

#' Elastic-net regression with a cross-validated lambda
#'
#' Fits the elastic-net penalised regression path of Friedman, Hastie and
#' Tibshirani (2010) and chooses the penalty `lambda` by K-fold
#' cross-validation. The outcome can be continuous, binary, a count, a class
#' among several, a survival time, several continuous outcomes at once, or
#' anything a [stats::glm()] family describes. [ridge()] and [lasso()] are the
#' two ends of the elastic net. The model minimises, over the intercept
#' \eqn{\beta_0}{b0} and coefficients \eqn{\beta}{b},
#' \deqn{-\frac{1}{\sum_i w_i}\sum_i w_i \ell_i(\beta_0, \beta) +
#'   \lambda\sum_j v_j\left[\frac{1-\alpha}{2}\beta_j^2 + \alpha|\beta_j|\right],}{
#'   -sum_i w_i l_i(b0, b) / sum_i w_i
#'   + lambda * sum_j v_j * ((1 - alpha) / 2 * b_j^2 + alpha * |b_j|),}
#' where \eqn{\ell_i}{l_i} is the log-likelihood of observation \eqn{i}{i} (for
#' a glm family, minus half its deviance), \eqn{v_j}{v_j} the penalty factor of
#' predictor \eqn{j}{j} (1 by default) and, with `standardize = TRUE`, the
#' penalty applies to the coefficients of the standardised predictors.
#' Coefficients are always reported on the original scale.
#'
#' **Families.** `family` is chosen from `y` when it is not given.
#' * `"gaussian"`: least squares for a numeric `y`; see below.
#' * `"binomial"`: logistic regression for two classes, or a two-column matrix
#'   of counts or proportions (the second column is modelled).
#' * `"poisson"`: log-linear regression for counts.
#' * `"multinomial"`: the symmetric multinomial model for a factor, or a matrix
#'   with a column of counts or proportions per class. Each class has its own
#'   coefficients. `type.multinomial = "grouped"` lets a predictor enter for all
#'   classes or none, by the penalty \eqn{\|\beta_j\|_2}{||b_j||_2} on its
#'   coefficients in place of \eqn{|\beta_j|}{|b_j|}.
#' * `"mgaussian"`: least squares for the columns of a numeric matrix together,
#'   with the grouped penalty.
#' * `"cox"`: the Cox proportional hazards model for a `survival::Surv()`
#'   response, right censored or with start and stop times, optionally
#'   stratified. Tied event times are handled as `cox.ties` says.
#' * A family object such as `Gamma(link = "log")`, `binomial(link = "probit")` or
#'   `MASS::negative.binomial(2)`. Common links and variances run in compiled
#'   code; any other family is evaluated through its own R functions, on one
#'   thread. `gaussian()`, `binomial()` and `poisson()` with their default links
#'   are the same as the names in quotes.
#'
#' **Algorithm.** Predictors are centred by their weighted mean (when there is
#' an intercept) and scaled by their weighted standard deviation (divisor the
#' sum of the weights). The `lambda` sequence starts at the smallest value with
#' every coefficient zero, \eqn{\lambda_{max} = \max_j |\sum_i w_i x_{ij}
#' (y_i - \bar y)| / (\sum_i w_i \max(\alpha, 0.001))}{lambda_max = max_j
#' |sum_i w_i x_ij (y_i - ybar)| / (sum_i w_i * max(alpha, 0.001))} for the
#' standardised predictors, and decreases log-linearly over `nlambda` values
#' to \eqn{\lambda_{max}}{lambda_max} times 0.01 when there are fewer
#' observations than columns, else times 0.0001. Each solution is warm-started from the
#' previous one. For each `lambda` an outer Newton loop forms the quadratic
#' approximation to the log-likelihood and an inner coordinate-descent loop
#' solves the penalised weighted least-squares problem, cycling over the
#' nonzero coefficients between full cycles. The sequential strong rule of
#' Tibshirani et al. (2012) with checks of the Karush-Kuhn-Tucker conditions
#' restricts each solve to the predictors that can be active. A fitted
#' probability within \eqn{10^{-9}} of 0 or 1 is set to 0 or 1 in the Newton
#' step. For families other than plain logistic regression a Newton step that
#' raises the objective is halved until it does not. With a generated sequence the path stops early, after at least five
#' values, once the fraction of null deviance explained changes by less than
#' \eqn{10^{-5}} between successive values or exceeds 0.999 (as it will under
#' perfect separation); a supplied `lambda` is fitted in full. A column that
#' is constant gets a zero coefficient for every `lambda`; a column constant
#' on the training rows of one fold is left out of that fold's fit only.
#'
#' **Controlling the penalty.** `penalty.factor` multiplies `lambda` for each
#' predictor. A factor of 0 leaves the predictor unpenalised, so that it is
#' always in the model, and `Inf` (or `exclude`) keeps it out. As in glmnet the
#' factors are rescaled to sum to the number of columns. `penalty.factor =
#' "adaptive"` gives the adaptive lasso of Zou (2006): the factors are the
#' reciprocals of the absolute coefficients of a ridge regression, computed
#' afresh within every training fold so that the cross-validation stays honest.
#' `lower.limits` and `upper.limits` bound the coefficients;
#' `lower.limits = 0` makes them all nonnegative.
#'
#' **Relaxed fits.** With `relax = TRUE` every active set on the path is
#' refitted without penalty, and the cross-validation chooses `lambda` together
#' with the share `gamma` of the penalised fit in a mix of the two linear
#' predictors. The refits are solved directly rather than by coordinate
#' descent (unless coefficients have limits), so they are exact also for
#' strongly correlated predictors.
#'
#' **Squares and interactions.** `squares = TRUE` adds the square of each
#' predictor and `interactions = TRUE` the product of each pair, so that the
#' model can bend and one effect can depend on another, while the penalty drops
#' the terms that do not help. They are named `x1^2` and `x1:x2`. A predictor
#' has its (weighted) mean subtracted first, except in a sparse `x`, so
#' `x1^2` is the coefficient of \eqn{(x_1 - \bar x_1)^2}{(x1 - mean(x1))^2}.
#' Squares of two-valued columns and products of two levels of one factor are
#' left out. An added column has twice the penalty of its predictors (the larger
#' of the two), and is excluded with either of them; `lower.limits` and
#' `upper.limits` do not apply to it. To set these for an added column, use its
#' name. A `penalty.factor` that is a function gets the matrix with all columns.
#' For prediction a value outside the range of the training data counts
#' as the nearest end of that range in the added columns, because squares
#' run away quickly; bounding what a flexible lasso may extrapolate is an idea taken
#' from the hal9001 package (Hejazi, Coyle and van der Laan, 2020). With
#' \eqn{p} predictors there are up to \eqn{p(p-1)/2} products, which takes time and
#' memory when there are hundreds.
#'
#' **Choosing alpha.** With several values of `alpha` each is cross-validated on
#' the same folds and the fit with the best value of the measure is returned;
#' `alpha.cv` holds the comparison.
#'
#' **Cross-validation.** Each training fold is fitted with its own `lambda`
#' sequence (or the supplied `lambda`); its coefficients are interpolated
#' linearly in `lambda` at the full-data values (held constant beyond the
#' ends of its path) to predict the held-out fold. The held-out deviance uses
#' probabilities clamped to \eqn{[10^{-5}, 1 - 10^{-5}]}. `cvm` is the
#' weight-averaged deviance over the folds and `cvsd` its standard error over
#' the folds. `lambda.min` is the `lambda` with the smallest `cvm` and
#' `lambda.1se` the largest `lambda` whose `cvm` is within one `cvsd` of that
#' minimum. These rules are those of `glmnet::cv.glmnet(family = "binomial")`,
#' whose results `enet()` reproduces given the same `foldid`; the same holds
#' for the other families and measures. For `"auc"` and `"C"` larger is better
#' and the rules are turned round. The deviance of a Cox model in a fold is
#' that of all rows minus that of the training rows (`grouped = TRUE`), per
#' unit of weight. Random folds are balanced on the classes of a multinomial
#' outcome and on the events of a Cox model. The full-data
#' path and the folds are fitted in parallel over `nthreads`.
#'
#' **Gaussian family.** With `family = "gaussian"` the response is continuous
#' and the model minimises, in glmnet's scaling,
#' \deqn{\frac{1}{2}\sum_i \tilde w_i (y_i - \beta_0 - z_i^\top\beta)^2 +
#'   \lambda\left[\alpha\|\beta\|_1 + \frac{1-\alpha}{2 s_y}\|\beta\|_2^2\right],}{
#'   sum_i wt_i (y_i - b0 - z_i'b)^2 / 2 + lambda * (alpha * ||b||_1
#'   + (1 - alpha) / (2 s_y) * ||b||_2^2),}
#' where \eqn{\tilde w_i}{wt_i} are the weights rescaled to sum to one,
#' \eqn{z_i}{z_i} the standardised predictors and \eqn{s_y}{s_y} the weighted
#' standard deviation of `y` (about zero without an intercept). The factor
#' \eqn{1/s_y}{1/s_y} on the ridge part is what glmnet's own rescaling of `y`
#' produces: it fits `y / s_y` and reports `lambda` times \eqn{s_y}{s_y}, so
#' the lasso part is the same on both scales and the ridge part is not. The
#' response itself is not standardised and `lambda` is on the scale of `y`.
#' \eqn{\lambda_{max}}{lambda_max} is the binomial formula with the gradient
#' at the weighted mean of `y`. The loss is exactly quadratic, so each `lambda`
#' needs one coordinate-descent solve (no Newton loop). At \eqn{\alpha = 0}{alpha = 0}
#' (ridge) the first `lambda` is not the null model and is solved exactly (the
#' coefficients are small but nonzero, about 2e-3 in a simulated check, and
#' match the closed-form ridge solution); glmnet reports an essentially null
#' first solution there (coefficients near 1e-36), so a path comparison with
#' `glmnet()` at `alpha = 0` should skip index 1. A generated
#' path stops early, after at least five values, once the \eqn{R^2}{R^2} gained
#' between successive values is below \eqn{10^{-5}}{1e-5} of the current
#' \eqn{R^2}{R^2}, or \eqn{R^2}{R^2} exceeds 0.999. Cross-validation
#' proceeds in two stages, as in `cv.glmnet(lambda = fit$lambda)`: the
#' full-data path is fitted first, then each training fold on exactly those
#' `lambda` values (no interpolation); the held-out loss is the weighted
#' squared error, `cvm` its weight-averaged mean over the folds, and `cvsd` the
#' standard error over the folds. `dev.ratio` is \eqn{R^2}{R^2} and `nulldev`
#' is the weighted total sum of squares about the weighted mean (about zero
#' without an intercept). With `intercept = FALSE` and `standardize = TRUE`
#' the scale is still the centred standard deviation, as in glmnet. Given the
#' same `foldid` and a tight `thresh`, coefficients along the path and the
#' CV choice agree with `glmnet::glmnet()` and `glmnet::cv.glmnet()`
#' (`family = "gaussian"`).
#'
#' Missing predictor values follow `na.action`; a missing response is an
#' error.
#'
#' @param x A numeric matrix, a sparse matrix (Matrix package) or a data frame
#'   of predictors, or a model formula for the formula method. A formula may
#'   hold `offset()` and, for a Cox model, `strata()` terms.
#' @param y The response: see the families above. For two classes, a 0/1
#'   numeric vector, a logical vector or a factor (the second level is the
#'   modelled class).
#' @param data A data frame, for the formula method.
#' @param alpha The elastic-net mixing parameter in \[0, 1\]: 1 is the lasso,
#'   0 is ridge regression. Default `0.5`. With several values the best is
#'   chosen by cross-validation.
#' @param nfolds Number of cross-validation folds, at least 3, or 0 to fit the
#'   path without cross-validation. Ignored when `foldid` is given.
#' @param foldid Optional vector of fold labels, one per row (at least three
#'   distinct values). Overrides `nfolds` and `seed`.
#' @param lambda Optional decreasing sequence of penalty values. Default
#'   `NULL` generates `nlambda` values from the data.
#' @param nlambda Number of `lambda` values to generate. Default `100`.
#' @param standardize Logical; standardise the predictors before fitting.
#'   Default `TRUE`.
#' @param intercept Logical; fit an (unpenalised) intercept. Default `TRUE`.
#'   For the formula method the default follows the formula's intercept term.
#' @param weights Optional positive observation weights of length `nrow(x)`.
#' @param seed Seed for the random fold assignment. `NULL` (default) draws one
#'   from R's random number stream, so [set.seed()] reproduces a fit; a whole
#'   number fixes the folds without touching R's stream. Ignored when `foldid`
#'   is given.
#' @param nthreads Number of threads for the fold fits. `0` (the default,
#'   taken from `getOption("roadrunner.nthreads")` when set) uses
#'   `RcppParallel::defaultNumThreads()`. Results are identical for any value.
#' @param thresh Convergence threshold of coordinate descent: a cycle has
#'   converged when no coefficient update changes the weighted least-squares
#'   loss by more than `thresh` times the null deviance. Default `1e-7`.
#' @param maxit Maximum number of coordinate-descent passes over the data,
#'   summed over all `lambda` values of one path. If it is reached the path is
#'   cut at the last converged `lambda`, with a warning. Default `1e5`.
#' @param na.action How missing predictor values are handled. `"impute"`
#'   (default) replaces a missing numeric value with its column median and a
#'   missing factor, character or logical value with the column's most
#'   frequent level; `"omit"` drops the incomplete rows. Either way a warning
#'   is given. A fit that imputed stores a fill value for every predictor and
#'   `predict()` reapplies them to `newdata`; after any other fit a row of
#'   `newdata` with a missing value gets an `NA` prediction. `NaN` and
#'   infinite values are an error, and so is a missing response.
#' @param encoding How factor or character columns of a data-frame `x` are
#'   converted: `"onehot"` (default, treatment dummies as in
#'   [stats::model.matrix()]), `"means"`, `"integer"` or `"auto"`; see
#'   [rr_encode_factors()].
#' @param encoding_spec Optional per-column encoding recipe passed to
#'   [rr_encode_factors()].
#' @param family The outcome type, a name or a family object; see above. The
#'   default `NULL` chooses from `y`: `"cox"` for a `Surv` object,
#'   `"binomial"` for a 0/1 or logical vector or a factor with two levels,
#'   `"multinomial"` for more levels, `"mgaussian"` for a matrix and
#'   `"gaussian"` for any other numeric vector. (Counts are not told from other
#'   numbers: ask for `"poisson"`.)
#' @param offset Optional numbers added to the linear predictor, one per row
#'   (a matrix with a column per class or response for `"multinomial"` and
#'   `"mgaussian"`).
#' @param strata Optional strata of a Cox model, one value per row.
#' @param penalty.factor Penalty factors: one number, one per column, a vector
#'   named by columns (or by the factor they come from; the others get 1), the
#'   word `"adaptive"`, or a function of any of `x`, `y` and `weights` that
#'   returns them. A function is called again on the rows of each training
#'   fold. See above.
#' @param exclude Columns to leave out, by number or name, or a function
#'   returning them, called like `penalty.factor`.
#' @param lower.limits,upper.limits Bounds on the coefficients (on the scale of
#'   `x`): one number, one per column, or a named vector. Lower limits must be
#'   at most 0 and upper limits at least 0.
#' @param lambda.min.ratio Smallest generated `lambda` as a fraction of the
#'   largest; the default is given above.
#' @param dfmax,pmax Optional limits: a generated path ends once a solution has
#'   more than `dfmax` nonzero coefficients, or before more than `pmax`
#'   predictors have ever been nonzero.
#' @param relax Logical; also refit without penalty, see above. Default `FALSE`.
#' @param gamma For `relax = TRUE`, the shares of the penalised fit to
#'   cross-validate, in \[0, 1\].
#' @param maxp Largest active set to refit; default the number of rows minus 3.
#'   Later points of the path keep the last refit.
#' @param type.measure What to cross-validate: `"deviance"`, `"mse"`, `"mae"`
#'   (mean absolute error), `"class"` (misclassification; binomial and
#'   multinomial), `"auc"` (binomial) or `"C"` (Harrell's concordance; cox).
#'   The default is the mean squared error for the gaussian families and the
#'   deviance otherwise.
#' @param grouped Logical; compute the measure and its standard error from one
#'   value per fold (default), or from one value per observation. For a Cox
#'   deviance, `FALSE` uses the partial likelihood within each held-out fold.
#' @param alignment How folds are matched to the full-data path: at the same
#'   `"lambda"` (default) or at the same `"fraction"` of progress along their
#'   own sequences.
#' @param keep Logical; also return `fit.preval`, the linear predictor of every
#'   observation from the fold that held it out.
#' @param type.multinomial `"ungrouped"` (default) or `"grouped"`; see above.
#' @param standardize.response Logical; for `"mgaussian"`, scale each response
#'   to unit variance for the fit. Coefficients are on the original scale.
#' @param cox.ties `"efron"` (default, as in `survival::coxph()`) or
#'   `"breslow"` (the default of glmnet 5.2).
#' @param squares,interactions Logical; add the square of every predictor, and the
#'   product of every pair of predictors, as further columns; see *Squares and
#'   interactions*. Both are `FALSE` by default. With `tune`, both are tried unless you
#'   set them; `FALSE` then keeps them out.
#' @param tune `TRUE`, the name of a search method or [rr_tune_control()] to choose the
#'   settings you leave at their defaults by [rr_tune()]; an argument you supply keeps your
#'   value. The search is returned in `$tuning`. `NULL` (default): no tuning.
#' @param ... Arguments passed to `enet.default()` (formula method); otherwise
#'   an unknown argument gives a warning.
#' @return An object of class `"enet"`: a list with the path (`lambda`,
#'   intercepts `a0`, coefficients `beta` with one column per `lambda`, number
#'   of nonzero coefficients `df`, fraction of null deviance explained
#'   `dev.ratio`, and `nulldev`), the CV curve (`cvm`, `cvsd`, `cvup`, `cvlo`),
#'   `lambda.min`, `lambda.1se`, their positions `index`, the `foldid` used,
#'   and the settings of the fit. For several classes or responses `beta` is a
#'   list with one matrix for each and `a0` a matrix; for a sparse `x` the
#'   matrices are sparse. A relaxed fit has `gamma.min`, `gamma.1se` and
#'   `relaxed`, with the refitted coefficients and the CV curves by `gamma`.
#' @references
#' Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
#' for generalized linear models via coordinate descent. *Journal of
#' Statistical Software* 33(1), 1-22. \doi{10.18637/jss.v033.i01}
#'
#' Tibshirani, R., Bien, J., Friedman, J., Hastie, T., Simon, N., Taylor, J.
#' and Tibshirani, R. J. (2012). Strong rules for discarding predictors in
#' lasso-type problems. *Journal of the Royal Statistical Society B* 74(2),
#' 245-266.
#'
#' Simon, N., Friedman, J., Hastie, T. and Tibshirani, R. (2011).
#' Regularization paths for Cox's proportional hazards model via coordinate
#' descent. *Journal of Statistical Software* 39(5), 1-13.
#' \doi{10.18637/jss.v039.i05}
#'
#' Hejazi, N. S., Coyle, J. R. and van der Laan, M. J. (2020). hal9001: Scalable
#' highly adaptive lasso regression in R. *Journal of Open Source Software*
#' 5(53), 2526. \doi{10.21105/joss.02526}
#'
#' Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal of
#' the American Statistical Association* 101(476), 1418-1429.
#' \doi{10.1198/016214506000000735}
#' @seealso [ridge()], [lasso()], [predict.enet()], [coef.enet()],
#'   [plot.enet()], [enet_assess()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200 * 10), 200, 10)
#' y <- rbinom(200, 1, plogis(x[, 1] - x[, 2]))
#' fit <- enet(x, y, nthreads = 1)
#' fit
#' predict(fit, x[1:5, ])
#' coef(fit, s = "lambda.1se")
#'
#' df <- data.frame(am = factor(mtcars$am), mtcars[c("wt", "hp", "qsec")])
#' fit2 <- enet(am ~ ., data = df, seed = 1, nthreads = 1)
#' predict(fit2, df[1:3, ], type = "class")
#'
#' # a continuous response
#' yc <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
#' fit3 <- enet(x, yc, family = "gaussian", alpha = 1, seed = 1, nthreads = 1)
#' coef(fit3, s = "lambda.1se")
#'
#' # counts, with one predictor left unpenalised and no negative coefficients
#' yp <- rpois(200, exp(0.5 * x[, 1]))
#' fit4 <- enet(x, yp, family = "poisson", penalty.factor = c(0, rep(1, 9)),
#'              lower.limits = 0, seed = 1, nthreads = 1)
#' coef(fit4)
#'
#' # three classes, alpha chosen by cross-validation
#' fit5 <- enet(as.matrix(iris[1:4]), iris$Species, alpha = c(0, 0.5, 1),
#'              seed = 1, nthreads = 1)
#' fit5$alpha.cv
#' @export
enet <- function(x, ...) UseMethod("enet")

#' @rdname enet
#' @export
enet.formula <- function(x, data = NULL, ...) {
  formula <- x
  if (is.null(data)) data <- environment(formula)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  dots <- list(...)
  y <- stats::model.response(mf)
  if (is.null(y))
    stop("enet: the formula has no response.", call. = FALSE)
  # An offset() term is used here and again by predict().
  off <- stats::model.offset(mf)
  if (!is.null(off)) {
    if (!is.null(dots$offset))
      stop("enet: give the offset in the formula or as `offset`, not both.", call. = FALSE)
    dots$offset <- off
  }
  # strata() terms stratify a Cox model; they are not predictors.
  strata_terms <- NULL
  st <- grep("^(survival::)?strata\\(", rownames(attr(tt, "factors")))
  if (length(st)) {
    strata_terms <- rownames(attr(tt, "factors"))[st]
    fac <- attr(tt, "factors")
    if (any(colSums(fac[st, , drop = FALSE] != 0) > 0 & colSums(fac != 0) > 1))
      stop("enet: strata() cannot be part of an interaction.", call. = FALSE)
    dots$strata <- interaction(mf[st], drop = TRUE)
    drop <- which(colSums(fac[st, , drop = FALSE] != 0) > 0)
    if (length(drop) == length(attr(tt, "term.labels")))
      stop("enet: the formula has no predictors.", call. = FALSE)
    env <- environment(tt)
    offs <- rownames(fac)[attr(tt, "offset")]
    rhs <- c(attr(tt, "term.labels")[-drop], offs, if (attr(tt, "intercept") == 0L) "0")
    f2 <- stats::reformulate(rhs, response = tt[[2L]], env = env)
    mf <- stats::model.frame(f2, data, na.action = stats::na.pass)
    tt <- attr(mf, "terms")
  }
  # Missing factor values are filled here, before the indicator columns exist.
  act <- if (is.null(dots$na.action)) "impute" else match.arg(dots$na.action, c("impute", "omit"))
  nf <- .rr_na_fill_cat(mf, .rr_mf_predictors(mf), na.action = act, prefix = "enet")
  mf <- nf$df
  xm <- .rr_model_matrix(tt, mf)
  origin <- gsub("`", "", c("(Intercept)", attr(tt, "term.labels")), fixed = TRUE)[attr(xm, "assign") + 1L]
  icpt <- match("(Intercept)", colnames(xm), nomatch = 0L)
  if (icpt > 0L) {
    xm <- xm[, -icpt, drop = FALSE]
    origin <- origin[-icpt]
  }
  if (nf$force) attr(xm, "rr_na_force") <- TRUE
  attr(xm, "rr_origin") <- origin
  if (is.null(dots$intercept)) dots$intercept <- attr(tt, "intercept") == 1L
  fit <- do.call(enet.default, c(list(quote(xm), quote(y)), dots), envir = environment())
  fit$na.modes <- nf$modes
  fit$call <- match.call()
  fit$terms <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit$offset_in_formula <- !is.null(off)
  fit$strata_terms <- strata_terms
  fit
}

#' @rdname enet
#' @export
enet.default <- function(x, y, alpha = 0.5, nfolds = 5L, foldid = NULL,
                         lambda = NULL, nlambda = 100L, standardize = TRUE,
                         intercept = TRUE, weights = NULL, seed = NULL,
                         nthreads = 0L, thresh = 1e-7, maxit = 100000L,
                         na.action = c("impute", "omit"),
                         encoding = c("onehot", "means", "integer", "auto"),
                         encoding_spec = NULL, family = NULL,
                         offset = NULL, strata = NULL,
                         penalty.factor = NULL, exclude = NULL,
                         lower.limits = -Inf, upper.limits = Inf,
                         lambda.min.ratio = NULL, dfmax = NULL, pmax = NULL,
                         relax = FALSE, gamma = c(0, 0.25, 0.5, 0.75, 1),
                         maxp = NULL,
                         type.measure = c("default", "mse", "deviance", "class",
                                          "auc", "mae", "C"),
                         grouped = TRUE, alignment = c("lambda", "fraction"),
                         keep = FALSE,
                         type.multinomial = c("ungrouped", "grouped"),
                         standardize.response = FALSE,
                         cox.ties = c("efron", "breslow"), squares = FALSE,
                         interactions = FALSE, tune = NULL, ...) {
  if (!is.null(tune) && !identical(tune, FALSE))
    return(.tune_from_fitter("enet", tune, match.call(), environment(), x, y))
  na_force <- isTRUE(attr(x, "rr_na_force"))   # set by the formula method
  origin <- attr(x, "rr_origin")
  attr(x, "rr_origin") <- NULL
  cl <- match.call()
  extra <- names(list(...))
  if (length(extra))
    warning("enet: unused argument(s): ", paste(extra, collapse = ", "), ".", call. = FALSE)
  na.action <- if (identical(na.action, c("impute", "omit"))) "impute" else match.arg(na.action)
  type.multinomial <- match.arg(type.multinomial)
  alignment <- match.arg(alignment)
  cox.ties <- match.arg(cox.ties)
  type.measure <- match.arg(type.measure)

  # ---- Predictors -----------------------------------------------------------
  factor_info <- NULL
  encoding_info <- NULL
  na_modes <- NULL
  na_cat_rows <- NULL
  if (is.data.frame(x)) {
    nf <- .rr_na_fill_cat(x, na.action = na.action, prefix = "enet")
    x <- nf$df
    na_modes <- nf$modes
    na_force <- nf$force
    na_cat_rows <- nf$na_rows
    encoding <- match.arg(encoding)
    enc <- .enet_encode_df(x, encoding, encoding_spec)
    x <- enc$x
    origin <- enc$origin
    factor_info <- enc$factor_info
    encoding_info <- enc$encoding_info
  }
  sparse <- inherits(x, "sparseMatrix")
  if (sparse) {
    x <- .enet_as_csc(x)
  } else {
    if (inherits(x, "Matrix")) x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x))
      stop("enet: x must be a numeric matrix, a sparse matrix or a data frame.",
           call. = FALSE)
    if (!is.double(x)) storage.mode(x) <- "double"
  }
  n <- nrow(x)
  p <- ncol(x)
  if (p < 1L) stop("enet: x must have at least one column.", call. = FALSE)

  # ---- Response -------------------------------------------------------------
  wt <- .enet_weights(weights, n)
  resp <- .enet_response(y, family, n, wt)
  fam <- resp$family
  wt <- resp$w
  if (!is.null(strata)) {
    if (fam != "cox")
      stop("enet: strata are for family = \"cox\".", call. = FALSE)
    if (length(strata) != n || anyNA(strata))
      stop("enet: strata must have one non-missing value per row of x.", call. = FALSE)
    strata <- droplevels(as.factor(strata))
    resp$strata <- as.integer(strata)
    resp$strata_levels <- levels(strata)
  }
  offset <- .enet_offset(offset, n, resp)
  if (!is.null(foldid)) {
    if (length(foldid) != n || anyNA(foldid))
      stop("enet: foldid must have one non-missing value per row of x.",
           call. = FALSE)
  }

  # ---- Missing predictor values -----------------------------------------------
  na_medians <- NULL
  if (length(na_cat_rows)) x[na_cat_rows, 1L] <- NA_real_
  if (sparse) {
    if (anyNA(x@x)) {
      if (any(is.nan(x@x)))
        stop("enet: x contains NaN or +/-Inf values; aborting fit.", call. = FALSE)
      na_res <- .enet_na_sparse(x, na.action)
      x <- na_res$x
      na_medians <- na_res$na.medians
      if (!is.null(na_res$keep)) {
        k <- na_res$keep
        resp <- .enet_rows(resp, k)
        wt <- wt[k]
        if (!is.null(offset)) offset <- offset[k, , drop = FALSE]
        if (!is.null(foldid)) foldid <- foldid[k]
      }
    }
  } else if (na_force || anyNA(x)) {
    na_res <- .rr_na_action_x(x, na.action = na.action, prefix = "enet",
                              min_rows = 3L, force_medians = na_force)
    k <- na_res$keep
    if (!is.null(k)) {
      resp <- .enet_rows(resp, k)
      wt <- wt[k]
      if (!is.null(offset)) offset <- offset[k, , drop = FALSE]
      if (!is.null(foldid)) foldid <- foldid[k]
    }
    x <- na_res$x
    na_medians <- na_res$na.medians
  }
  n <- nrow(x)
  .enet_check_response(resp, n)

  # ---- Settings ------------------------------------------------------------------
  if (!is.numeric(alpha) || !length(alpha) || anyNA(alpha) ||
      any(alpha < 0) || any(alpha > 1))
    stop("enet: alpha must be a number (or several) in [0, 1].", call. = FALSE)
  alpha <- unique(as.numeric(alpha))
  .enet_flag(standardize, "standardize")
  .enet_flag(squares, "squares")
  .enet_flag(interactions, "interactions")
  .enet_flag(intercept, "intercept")
  .enet_flag(relax, "relax")
  .enet_flag(keep, "keep")
  .enet_flag(grouped, "grouped")
  .enet_flag(standardize.response, "standardize.response")
  if (!is.numeric(thresh) || length(thresh) != 1L || is.na(thresh) ||
      thresh <= 0)
    stop("enet: thresh must be a single positive number.", call. = FALSE)
  if (!is.numeric(maxit) || length(maxit) != 1L || is.na(maxit) || maxit < 1)
    stop("enet: maxit must be a positive number.", call. = FALSE)
  if (is.null(lambda)) {
    nlambda <- .enet_count(nlambda, "nlambda", 1L)
    lambda <- numeric(0)
  } else {
    if (!is.numeric(lambda) || !length(lambda) || anyNA(lambda) ||
        any(!is.finite(lambda)) || any(lambda < 0))
      stop("enet: lambda must be a vector of non-negative finite numbers.",
           call. = FALSE)
    lambda <- sort(as.numeric(lambda), decreasing = TRUE)
    nlambda <- length(lambda)
    if (alignment == "fraction") {
      warning("enet: alignment = \"fraction\" needs a generated lambda sequence; ",
              "using \"lambda\".", call. = FALSE)
      alignment <- "lambda"
    }
  }
  if (is.null(lambda.min.ratio)) {
    lambda.min.ratio <- -1
  } else if (!is.numeric(lambda.min.ratio) || length(lambda.min.ratio) != 1L ||
             is.na(lambda.min.ratio) || lambda.min.ratio <= 0 || lambda.min.ratio >= 1) {
    stop("enet: lambda.min.ratio must be a single number between 0 and 1.", call. = FALSE)
  }
  dfmax <- if (is.null(dfmax)) -1L else .enet_count(dfmax, "dfmax", 0L)
  pmax <- if (is.null(pmax)) -1L else .enet_count(pmax, "pmax", 0L)
  maxp <- if (is.null(maxp)) -1L else .enet_count(maxp, "maxp", 1L)
  if (relax) {
    if (!is.numeric(gamma) || !length(gamma) || anyNA(gamma) || any(gamma < 0) || any(gamma > 1))
      stop("enet: gamma must hold numbers in [0, 1].", call. = FALSE)
    gamma <- sort(unique(as.numeric(gamma)))
  } else {
    gamma <- 1
  }

  # ---- Folds -----------------------------------------------------------------------
  cv <- !is.null(foldid) || !identical(as.numeric(nfolds), 0)
  if (!cv) {
    if (length(alpha) > 1L)
      stop("enet: choosing among several alpha values needs cross-validation.",
           call. = FALSE)
    if (keep || type.measure != "default")
      stop("enet: `keep` and `type.measure` need cross-validation (nfolds >= 3).",
           call. = FALSE)
    nfolds <- 0L
    foldid <- rep.int(1L, n)
  } else if (is.null(foldid)) {
    nfolds <- .enet_count(nfolds, "nfolds", 3L)
    if (nfolds > n)
      stop("enet: nfolds (", nfolds, ") exceeds the number of rows (", n, ").",
           call. = FALSE)
    if (is.null(seed)) {
      seed <- sample.int(.Machine$integer.max, 1L)
    } else if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
               seed != round(seed) || abs(seed) > 2^53) {
      stop("enet: seed must be NULL or a single whole number.", call. = FALSE)
    }
    foldid <- .enet_folds(resp, n, nfolds, as.numeric(seed))
  } else {
    fi <- if (is.numeric(foldid)) suppressWarnings(as.integer(foldid)) else NULL
    if (!is.null(fi) && !anyNA(fi) && all(fi == foldid) && min(fi) >= 1L &&
        max(fi) <= length(fi) && all(tabulate(fi) > 0L)) {
      # already labelled 1..K with every fold used: the recoding below is the identity
      nfolds <- max(fi)
      foldid <- fi
    } else {
      ids <- sort(unique(foldid))
      nfolds <- length(ids)
      foldid <- match(foldid, ids)
    }
    if (nfolds < 3L)
      stop("enet: foldid must contain at least three distinct folds.",
           call. = FALSE)
  }
  measure <- if (cv) .enet_measure(type.measure, fam, n, nfolds) else "none"

  # ---- Threads ---------------------------------------------------------------------
  nthreads <- suppressWarnings(as.integer(nthreads))
  if (length(nthreads) != 1L || is.na(nthreads) || nthreads < 0L)
    stop("enet: nthreads must be a single non-negative integer.", call. = FALSE)
  if (nthreads == 0L) {
    opt_nt <- getOption("roadrunner.nthreads", 0L)
    nthreads <- if (!is.null(opt_nt) && opt_nt > 0L) as.integer(opt_nt) else 0L
  }
  nthreads_eff <- if (nthreads <= 0L)
    RcppParallel::defaultNumThreads() else nthreads

  # ---- Penalties and limits ----------------------------------------------------------
  xnames <- colnames(x)
  if (is.null(xnames)) xnames <- paste0("V", seq_len(p))
  if (is.null(origin)) origin <- xnames
  base_names <- xnames
  added <- if (squares || interactions)
    .enet_expansion(x, wt, xnames, origin, squares, interactions)
  if (!is.null(added)) {
    x <- .enet_expand(x, added)
    p <- ncol(x)
    xnames <- c(xnames, added$names)
  }
  lower <- .enet_per_column(lower.limits, "lower.limits", -Inf, base_names, origin, added)
  upper <- .enet_per_column(upper.limits, "upper.limits", Inf, base_names, origin, added)
  if (any(lower > 0) || any(upper < 0))
    stop("enet: lower.limits must be at most 0 and upper.limits at least 0.",
         call. = FALSE)
  set <- list(
    standardize = standardize, intercept = intercept && fam != "cox",
    lambda = lambda, nlambda = as.integer(nlambda),
    lambda.min.ratio = as.numeric(lambda.min.ratio), dfmax = dfmax, pmax = pmax,
    thresh = as.numeric(thresh), maxit = as.numeric(maxit),
    lower = lower, upper = upper, limits = any(is.finite(c(lower, upper))),
    relax = relax, gamma = gamma, maxp = maxp, measure = measure,
    grouped = grouped, keep = keep, by.fraction = alignment == "fraction",
    type.grouped = type.multinomial == "grouped",
    standardize.response = standardize.response, efron = cox.ties == "efron",
    nthreads = as.integer(nthreads_eff))
  pf <- .enet_penalties(penalty.factor, exclude, x, resp, wt, offset, foldid, nfolds,
                        set, base_names, origin, added)
  if (!length(lambda) && any(colSums(pf > 0 & is.finite(pf)) == 0))
    stop("enet: no predictor is penalised, so there is no lambda sequence; ",
         "supply `lambda` (0 for an unpenalised fit).", call. = FALSE)
  set$penalty.factor <- pf

  # ---- Engine ------------------------------------------------------------------------
  maximise <- measure %in% c("auc", "C")
  best <- NULL
  tried <- list()
  for (a in alpha) {
    set$alpha <- a
    eng <- .enet_engine(x, resp, wt, offset, foldid, nfolds, set)
    .enet_check_status(eng, maxit, pmax, fam)
    if (!cv) {
      best <- list(eng = eng, alpha = a)
      break
    }
    ch <- .enet_choose(eng, gamma, maximise)
    tried[[length(tried) + 1L]] <- data.frame(
      alpha = a, lambda.min = ch$lambda[1L], cvm = ch$cvm[1L], cvsd = ch$cvsd[1L])
    if (is.null(best) || (if (maximise) ch$cvm[1L] > best$ch$cvm[1L]
                          else ch$cvm[1L] < best$ch$cvm[1L]))
      best <- list(eng = eng, alpha = a, ch = ch)
  }
  eng <- best$eng
  set$alpha <- best$alpha
  lam <- eng$lambda
  L <- length(lam)
  steps <- paste0("s", seq_len(L) - 1L)
  multi <- fam %in% c("multinomial", "mgaussian")
  shape <- function(b, a) {
    b <- lapply(b, .enet_beta, p = p, xnames = xnames, steps = steps)
    if (multi) {
      names(b) <- resp$y_names
      dimnames(a) <- list(resp$y_names, steps)
    } else {
      b <- b[[1L]]
      a <- a[1L, ]
      names(a) <- steps
    }
    list(beta = b, a0 = a)
  }
  main <- shape(eng$beta, eng$a0)
  fit <- list(lambda = lam)
  if (cv) {
    g1 <- match(1, gamma)
    cols <- if (is.na(g1)) length(gamma) else g1
    fit$cvm <- eng$cvm[, cols]
    fit$cvsd <- eng$cvsd[, cols]
    fit$cvup <- fit$cvm + fit$cvsd
    fit$cvlo <- fit$cvm - fit$cvsd
    fit$lambda.min <- best$ch$lambda[1L]
    fit$lambda.1se <- best$ch$lambda[2L]
    fit$index <- c(min = best$ch$index[1L], `1se` = best$ch$index[2L])
    if (relax) {
      fit$gamma.min <- best$ch$gamma[1L]
      fit$gamma.1se <- best$ch$gamma[2L]
    }
  }
  df <- if (multi) {
    any_nz <- Reduce(`|`, lapply(main$beta, function(b) as.matrix(b) != 0))
    as.numeric(colSums(any_nz))
  } else if (sparse) diff(main$beta@p) + 0 else colSums(main$beta != 0)
  names(df) <- NULL
  if (relax) {
    rl <- shape(eng$beta.relaxed, eng$a0.relaxed)
    fit$relaxed <- list(a0 = rl$a0, beta = rl$beta, dev.ratio = eng$dev.ratio.relaxed,
                        gamma = gamma)
    if (cv) {
      fit$relaxed$cvm <- eng$cvm
      fit$relaxed$cvsd <- eng$cvsd
      dimnames(fit$relaxed$cvm) <- dimnames(fit$relaxed$cvsd) <-
        list(steps, paste0("gamma=", gamma))
    }
  }
  fit <- c(fit, list(
    a0            = main$a0,
    beta          = main$beta,
    df            = df,
    dev.ratio     = eng$dev.ratio,
    nulldev       = eng$nulldev,
    npasses       = eng$npasses,
    foldid        = if (cv) foldid,
    nfolds        = nfolds,
    alpha         = best$alpha,
    family        = fam,
    alpha.cv      = if (length(tried) > 1L) do.call(rbind, tried),
    glm_family    = resp$glm_family,
    type.measure  = if (cv) measure,
    standardize   = standardize,
    intercept     = intercept,
    penalty.factor = if (!all(pf[, 1L] == 1)) stats::setNames(pf[, 1L], xnames),
    offset        = !is.null(offset),
    relax         = relax,
    nobs          = n,
    y.levels      = resp$y_levels,
    y.names       = resp$y_names,
    strata.levels = resp$strata_levels,
    xnames        = base_names,
    squares       = squares,
    interactions  = interactions,
    expansion     = added,
    nthreads_used = eng$nthreads_used,
    call          = cl,
    factor_info   = factor_info,
    encoding_info = encoding_info,
    na.medians    = na_medians,
    na.modes      = na_modes,
    na.action     = na.action,
    settings      = set[setdiff(names(set), c("lambda", "nthreads", "measure", "keep"))]
  ))
  if (keep) {
    dims <- c(n, if (multi) length(resp$y_names), L, if (relax) length(gamma))
    pre <- array(eng$fit.preval, dims)
    if (fam %in% c("gaussian", "mgaussian") && !is.null(offset)) pre <- pre + as.vector(offset)
    fit$fit.preval <- pre
  }
  class(fit) <- "enet"
  if (fam == "cox" && cv) {
    # the baseline hazard at the two chosen lambdas, for survival curves
    ctl <- .enet_cox_ctl(resp, set$efron)
    fit$baseline <- lapply(c(min = "lambda.min", `1se` = "lambda.1se"), function(s) {
      b <- .enet_coef_list(fit, s)[[1L]]
      eta <- .enet_eta(x, b)[, 1L] + if (is.null(offset)) 0 else offset[, 1L]
      enet_baseline_cpp(eta, resp$y, wt, ctl)
    })
  }
  fit
}

#' Ridge and lasso regression
#'
#' `ridge()` is [enet()] with `alpha = 0`: every coefficient is shrunk and none
#' is dropped. `lasso()` is [enet()] with `alpha = 1`: coefficients are shrunk
#' and many are exactly zero. Everything else, the outcome types, the
#' cross-validated penalty and the methods, is as described for [enet()].
#'
#' The survival package has a function `ridge()` too; when it is attached after
#' roadrunner, write `roadrunner::ridge()`.
#'
#' @param x,... Passed to [enet()]: a matrix, sparse matrix or data frame and
#'   the response `y`, or a formula and `data`, then any argument of [enet()]
#'   except `alpha`.
#' @return An object of class `"enet"`.
#' @seealso [enet()], [predict.enet()], [plot.enet()]
#' @examples
#' fit <- lasso(mpg ~ ., data = mtcars, seed = 1, nthreads = 1)
#' coef(fit, s = "lambda.1se")
#'
#' # ridge regression that leaves the weight of the car unpenalised
#' ridge(mpg ~ ., data = mtcars, penalty.factor = c(wt = 0), seed = 1,
#'       nthreads = 1)
#' @export
lasso <- function(x, ...) {
  if ("alpha" %in% names(list(...)))
    stop("lasso: alpha is 1; use enet() to choose it.", call. = FALSE)
  fit <- enet(x, ..., alpha = 1)
  fit$call <- match.call()
  fit
}

#' @rdname lasso
#' @export
ridge <- function(x, ...) {
  if ("alpha" %in% names(list(...)))
    stop("ridge: alpha is 0; use enet() to choose it.", call. = FALSE)
  fit <- enet(x, ..., alpha = 0)
  fit$call <- match.call()
  fit
}

# ---- Response ---------------------------------------------------------------

.enet_families <- c(binomial = 0L, gaussian = 1L, poisson = 2L, cox = 3L, glm = 4L,
                    multinomial = 5L, mgaussian = 6L)

.enet_weights <- function(weights, n) {
  if (is.null(weights)) return(rep(1, n))
  if (!is.numeric(weights) || length(weights) != n)
    stop("enet: weights must be a numeric vector of length nrow(x).",
         call. = FALSE)
  if (anyNA(weights) || any(!is.finite(weights)) || any(weights <= 0))
    stop("enet: weights must be finite and strictly positive.",
         call. = FALSE)
  as.numeric(weights)
}

.enet_is_count <- function(y) is.numeric(y) && !anyNA(y) && all(is.finite(y)) && all(y >= 0)

# The family of a response when none is given.
.enet_guess_family <- function(y) {
  if (inherits(y, "Surv")) return("cox")
  if (is.character(y)) y <- factor(y)
  if (is.factor(y)) return(if (nlevels(droplevels(y)) > 2L) "multinomial" else "binomial")
  if (is.logical(y)) return("binomial")
  if (is.matrix(y) && ncol(y) > 1L) return("mgaussian")
  if (is.numeric(y) && all(y == 0 | y == 1, na.rm = TRUE)) return("binomial")
  "gaussian"
}

# Validates the response and turns it into what the engine takes: a list with
# the family name, y (vector or n x K matrix), the weights (totals of
# multi-column counts multiplied in), and what predict() needs.
.enet_response <- function(y, family, n, w) {
  if (is.data.frame(y)) y <- as.matrix(y)
  if (is.function(family)) family <- family()
  glm_family <- NULL
  if (is.null(family)) {
    fam <- .enet_guess_family(y)
  } else if (inherits(family, "family")) {
    glm_family <- family
    fam <- "glm"
    # the families with an engine of their own
    if (family$family %in% "gaussian" && family$link == "identity") fam <- "gaussian"
    if (family$family %in% c("binomial", "quasibinomial") && family$link == "logit") fam <- "binomial"
    if (family$family %in% c("poisson", "quasipoisson") && family$link == "log") fam <- "poisson"
    if (fam != "glm") glm_family <- NULL
  } else {
    fam <- match.arg(family, setdiff(names(.enet_families), "glm"))
  }
  len <- if (is.matrix(y)) nrow(y) else length(y)
  if (len != n)
    stop("enet: length(y) (", len, ") must equal nrow(x) (", n, ").",
         call. = FALSE)
  r <- list(family = fam, w = w, glm_family = glm_family)
  if (fam != "cox" && inherits(y, "Surv"))
    stop("enet: a survival response needs family = \"cox\".", call. = FALSE)
  if (is.matrix(y) && ncol(y) == 1L && fam != "mgaussian") y <- y[, 1L]
  if (is.character(y)) y <- factor(y)

  if (fam == "gaussian") {
    if (is.logical(y)) y <- as.numeric(y)
    if (!is.numeric(y) || is.matrix(y))
      stop("enet: family = \"gaussian\" needs a numeric y.", call. = FALSE)
    y <- as.numeric(y)
    if (anyNA(y) || any(!is.finite(y)))
      stop("enet: y contains NA or non-finite values.", call. = FALSE)
  } else if (fam == "binomial") {
    if (is.matrix(y)) {
      # counts or proportions of the two classes; the second is modelled
      if (ncol(y) != 2L || !.enet_is_count(y))
        stop("enet: a matrix y for family = \"binomial\" needs two columns of ",
             "counts or proportions.", call. = FALSE)
      r$y_levels <- colnames(y)
      tot <- rowSums(y)
      if (any(tot <= 0))
        stop("enet: every row of y needs a positive total.", call. = FALSE)
      r$w <- w * tot
      y <- as.numeric(y[, 2L] / tot)
    } else if (is.factor(y)) {
      y <- droplevels(y)
      lv <- levels(y)
      if (length(lv) > 2L)
        stop("enet: y has ", length(lv), " classes; family = \"binomial\" takes ",
             "two (use \"multinomial\").", call. = FALSE)
      if (length(lv) < 2L)
        stop("enet: y must have two classes.", call. = FALSE)
      r$y_levels <- lv
      y <- as.numeric(y) - 1
    } else if (is.logical(y)) {
      r$y_levels <- c("FALSE", "TRUE")
      y <- as.numeric(y)
    } else if (is.numeric(y)) {
      if (any(y != 0 & y != 1, na.rm = TRUE))
        stop("enet: a numeric y must be coded 0/1 for family = \"binomial\"; ",
             "for more than two classes use \"multinomial\", for a continuous ",
             "response \"gaussian\".", call. = FALSE)
      y <- as.numeric(y)
    } else {
      stop("enet: y must be a 0/1 numeric vector, a logical vector, a ",
           "two-level factor or a two-column matrix of counts.", call. = FALSE)
    }
    if (anyNA(y)) stop("enet: y contains NA values.", call. = FALSE)
  } else if (fam == "multinomial") {
    if (is.matrix(y)) {
      if (ncol(y) < 2L || !.enet_is_count(y))
        stop("enet: a matrix y for family = \"multinomial\" needs a column of ",
             "counts or proportions per class.", call. = FALSE)
      lv <- colnames(y)
      if (is.null(lv)) lv <- as.character(seq_len(ncol(y)))
      tot <- rowSums(y)
      if (any(tot <= 0))
        stop("enet: every row of y needs a positive total.", call. = FALSE)
      r$w <- w * tot
      y <- unname(y / tot)
    } else {
      f <- droplevels(as.factor(y))
      if (anyNA(f)) stop("enet: y contains NA values.", call. = FALSE)
      lv <- levels(f)
      if (length(lv) < 2L)
        stop("enet: y must have at least two classes.", call. = FALSE)
      y <- diag(length(lv))[as.integer(f), , drop = FALSE]
    }
    storage.mode(y) <- "double"
    r$y_levels <- r$y_names <- lv
  } else if (fam == "mgaussian") {
    if (!is.matrix(y) || !is.numeric(y))
      stop("enet: family = \"mgaussian\" needs a numeric matrix y.", call. = FALSE)
    if (anyNA(y) || any(!is.finite(y)))
      stop("enet: y contains NA or non-finite values.", call. = FALSE)
    storage.mode(y) <- "double"
    r$y_names <- if (is.null(colnames(y))) paste0("y", seq_len(ncol(y))) else colnames(y)
    y <- unname(y)
  } else if (fam == "poisson") {
    if (is.matrix(y) || !.enet_is_count(y))
      stop("enet: family = \"poisson\" needs a non-negative numeric y.", call. = FALSE)
    y <- as.numeric(y)
  } else if (fam == "cox") {
    r <- c(r, .enet_surv(y))
    y <- r$stop
    r$stop <- NULL
  } else {
    # as glm() does: `initialize` checks y, and turns a factor or a matrix of
    # counts into proportions and weights
    env <- list2env(list(family = glm_family, y = y, weights = w, nobs = n, n = NULL, start = NULL,
                         etastart = NULL, mustart = NULL), parent = asNamespace("stats"))
    withCallingHandlers(
      eval(glm_family$initialize, env),
      warning = function(e) invokeRestart("muffleWarning"))
    y <- as.numeric(env$y)
    r$w <- as.numeric(env$weights)
    if (length(y) != n || anyNA(y) || any(!is.finite(y)))
      stop("enet: y contains NA or non-finite values.", call. = FALSE)
    r$glm <- .enet_glm(glm_family, y, r$w)
  }
  r$y <- y
  r
}

# Start, stop and event from a Surv object or a matrix with columns time and
# status.
.enet_surv <- function(y) {
  if (inherits(y, "Surv")) {
    type <- attr(y, "type")
    if (!type %in% c("right", "counting"))
      stop("enet: a Surv response must be right censored or have start and stop ",
           "times.", call. = FALSE)
    m <- unclass(y)
    start <- if (type == "counting") as.numeric(m[, "start"])
    time <- as.numeric(m[, if (type == "counting") "stop" else "time"])
    status <- as.numeric(m[, "status"])
  } else {
    if (!is.matrix(y) || !all(c("time", "status") %in% colnames(y)))
      stop("enet: family = \"cox\" needs a survival::Surv() response, or a matrix ",
           "with columns \"time\" and \"status\".", call. = FALSE)
    start <- NULL
    time <- as.numeric(y[, "time"])
    status <- as.numeric(y[, "status"])
  }
  if (anyNA(time) || anyNA(status) || anyNA(start))
    stop("enet: y contains NA values.", call. = FALSE)
  if (any(!is.finite(time)) || any(!status %in% c(0, 1)))
    stop("enet: survival times must be finite and the status 0 or 1.", call. = FALSE)
  if (!is.null(start) && any(start >= time))
    stop("enet: every start time must be before its stop time.", call. = FALSE)
  list(start = start, stop = time, event = as.integer(status))
}

# How the engine computes a glm family: by link and variance when it knows
# both, else by calling the family's own functions.
.enet_glm <- function(family, y, w) {
  links <- c(identity = 0L, log = 1L, logit = 2L, probit = 3L, cloglog = 4L,
             inverse = 5L, sqrt = 6L, cauchit = 7L)
  variances <- c(gaussian = 0L, poisson = 1L, quasipoisson = 1L, binomial = 2L,
                 quasibinomial = 2L, Gamma = 3L, inverse.gaussian = 4L)
  link <- unname(links[family$link])
  variance <- unname(variances[family$family])
  theta <- 1
  if (is.na(variance) && startsWith(family$family, "Negative Binomial")) {
    th <- get0(".Theta", environment(family$variance), inherits = FALSE)
    if (is.numeric(th) && length(th) == 1L) {
      variance <- 5L
      theta <- th
    }
  }
  at <- suppressWarnings(family$linkfun(sum(w * y) / sum(w)))
  if (!is.finite(at)) at <- 0
  out <- list(link = 0L, variance = 0L, theta = as.numeric(theta), link_at_mean = as.numeric(at))
  if (is.na(link) || is.na(variance)) {
    out$callback <- function(eta, y) {
      bad <- matrix(NaN, length(eta), 4L)
      tryCatch(suppressWarnings({
        if (!is.null(family$valideta) && !family$valideta(eta)) return(bad)
        mu <- family$linkinv(eta)
        if (!is.null(family$validmu) && !family$validmu(mu)) return(bad)
        cbind(mu, family$mu.eta(eta), family$variance(mu),
              family$dev.resids(y, mu, rep(1, length(y))), deparse.level = 0)
      }), error = function(e) bad)
    }
  } else {
    out$link <- link
    out$variance <- variance
  }
  out
}

# Checks that depend on the rows that are left.
.enet_check_response <- function(r, n) {
  if (r$family == "binomial") {
    y <- r$y
    if (all(y == 0 | y == 1) && (sum(y) < 2 || n - sum(y) < 2))
      stop("enet: each class of y needs at least two observations.",
           call. = FALSE)
    return(invisible())
  }
  if (r$family == "gaussian" && length(unique(r$y)) < 2L)
    stop("enet: y is constant; there is nothing to fit.", call. = FALSE)
  if (n < 3L)
    stop("enet: family = \"", r$family, "\" needs at least three observations.",
         call. = FALSE)
  if (r$family == "cox" && !any(r$event == 1L))
    stop("enet: y has no events.", call. = FALSE)
  invisible()
}

# The response restricted to some rows.
.enet_rows <- function(r, k) {
  r$y <- if (is.matrix(r$y)) r$y[k, , drop = FALSE] else r$y[k]
  for (nm in c("w", "start", "event", "strata")) if (!is.null(r[[nm]])) r[[nm]] <- r[[nm]][k]
  r
}

# The offset as a matrix with one column per linear predictor.
.enet_offset <- function(offset, n, resp) {
  if (is.null(offset)) return(NULL)
  K <- max(1L, length(resp$y_names))
  if (!is.numeric(offset) || anyNA(offset) || any(!is.finite(offset)))
    stop("enet: offset must hold finite numbers.", call. = FALSE)
  o <- if (is.matrix(offset)) offset else matrix(offset, ncol = 1L)
  if (nrow(o) != n || ncol(o) != K)
    stop("enet: offset must have one value per row of x",
         if (K > 1L) paste0(" and one column per ", if (resp$family == "multinomial") "class"
                            else "response"), ".", call. = FALSE)
  storage.mode(o) <- "double"
  unname(o)
}

# Random folds of equal size. With several classes, or events among censored
# times, the folds are balanced on them as well: a class missing from a
# training set could not be fitted.
.enet_folds <- function(resp, n, nfolds, seed) {
  by <- switch(resp$family, multinomial = max.col(resp$y, "first"), cox = resp$event, NULL)
  if (is.null(by)) return(enet_folds_cpp(n, nfolds, seed))
  o <- order(by, enet_folds_cpp(n, n, seed))
  id <- integer(n)
  id[o] <- rep_len(seq_len(nfolds), n)
  id
}

# ---- Predictors ---------------------------------------------------------------

# Encode a data-frame `x` to a numeric matrix. The default one-hot path is the
# treatment-dummy expansion of model.matrix(~ ., x) without the intercept and
# keeps the recipe in `factor_info`; other encodings go through
# rr_encode_factors() and keep `encoding_info`.
.enet_encode_df <- function(x, encoding, encoding_spec) {
  factor_info <- NULL
  encoding_info <- NULL
  origin <- NULL
  if (identical(encoding, "onehot") && is.null(encoding_spec)) {
    is_cat <- vapply(x, \(z) is.factor(z) || is.character(z), logical(1L))
    if (any(is_cat)) {
      for (j in which(is_cat))
        if (is.character(x[[j]])) x[[j]] <- factor(x[[j]])
      xlevels <- lapply(x[is_cat], levels)
      mf <- stats::model.frame(~ ., data = x, na.action = stats::na.pass)
      xm <- .rr_model_matrix(stats::terms(mf), mf)
      origin <- c("", attr(stats::terms(mf), "term.labels"))[attr(xm, "assign") + 1L]
      origin <- gsub("`", "", origin[colnames(xm) != "(Intercept)"], fixed = TRUE)
      xm <- xm[, colnames(xm) != "(Intercept)", drop = FALSE]
      factor_info <- list(xlevels = xlevels, orig_names = names(x),
                          is_cat = is_cat, expanded_names = colnames(xm),
                          ordered = vapply(x[is_cat], is.ordered, logical(1L)))
    } else {
      xm <- .rr_num_matrix(x, "enet")
      colnames(xm) <- names(x)
    }
  } else {
    enc <- rr_encode_factors(x, mode = encoding, spec = encoding_spec,
                             prefix = "enet")
    xm <- enc$x
    encoding_info <- enc$encoding_info
  }
  list(x = xm, factor_info = factor_info, encoding_info = encoding_info, origin = origin)
}

.enet_as_csc <- function(x) {
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("enet: a sparse x needs the Matrix package.", call. = FALSE)
  if (!inherits(x, "dgCMatrix"))
    x <- methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  x
}

# .rr_na_action_x() for a sparse matrix; zeros count towards the medians.
.enet_na_sparse <- function(x, na.action) {
  na <- is.na(x@x)
  col <- rep.int(seq_len(ncol(x)), diff(x@p))
  rows <- unique(x@i[na]) + 1L
  if (na.action == "omit") {
    keep <- rep(TRUE, nrow(x))
    keep[rows] <- FALSE
    if (sum(keep) < 3L)
      stop("enet: na.action='omit' left fewer than 3 rows; aborting.", call. = FALSE)
    warning("Missing values in X: dropped ", length(rows), " incomplete row(s).", call. = FALSE)
    return(list(x = x[keep, , drop = FALSE], keep = keep))
  }
  n <- nrow(x)
  med <- vapply(seq_len(ncol(x)), function(j) {
    v <- x@x[seq_len(x@p[j + 1L] - x@p[j]) + x@p[j]]
    zeros <- n - length(v)
    v <- v[!is.na(v)]
    # more than half zeros: the median is zero
    if (zeros > (length(v) + zeros) / 2) return(0)
    stats::median(c(v, numeric(zeros)))
  }, numeric(1L))
  if (anyNA(med))
    stop("enet: na.action='impute' but at least one x column is entirely NA; cannot ",
         "compute median. Drop the column or pass na.action='omit'.", call. = FALSE)
  x@x[na] <- med[col[na]]
  names(med) <- colnames(x)
  warning("Missing values in X: median-imputed ", sum(na), " NA value(s) across ",
          length(rows), " row(s).", call. = FALSE)
  list(x = x, na.medians = med)
}

# One value per column from a single value, a vector of length p, or a named
# vector. A name is that of a column or, for a factor, of the variable its
# columns come from; columns without a name keep the default.
# Squares and products (`added`) keep the default, or for a penalty factor get twice the
# larger one of their two columns, unless they are named themselves.
.enet_per_column <- function(v, name, default, xnames, origin, added = NULL) {
  if (!is.null(added)) {
    all_names <- c(xnames, added$names)
    if (is.numeric(v) && length(v) == length(all_names) && length(v) > 1L &&
        (is.null(names(v)) || identical(names(v), all_names)))
      return(.enet_per_column(as.numeric(v), name, default, all_names, all_names))
    own <- names(v) %in% added$names
    base <- if (all(own)) rep(default, length(xnames)) else v[!own]
    if (is.null(names(v))) base <- v
    base <- .enet_per_column(base, name, default, xnames, origin)
    extra <- rep(default, length(added$names))
    if (name == "penalty.factor") {
      extra <- 2 * pmax(base[added$i], base[added$j])
      extra[extra == 0] <- 2
    }
    extra[match(names(v)[own], added$names)] <- v[own]
    return(c(base, extra))
  }
  p <- length(xnames)
  if (!is.numeric(v) || !length(v) || anyNA(v))
    stop("enet: ", name, " must be numeric, without missing values.", call. = FALSE)
  if (!is.null(names(v)) && !(length(v) == p && identical(names(v), xnames))) {
    out <- rep(default, p)
    bad <- setdiff(names(v), c(xnames, origin))
    if (length(bad))
      stop("enet: ", name, " names no predictor: ", paste(bad, collapse = ", "), ".",
           call. = FALSE)
    for (i in seq_along(v)) out[origin == names(v)[i]] <- v[[i]]
    for (i in seq_along(v)) out[xnames == names(v)[i]] <- v[[i]]
    return(out)
  }
  if (length(v) == 1L) return(rep(as.numeric(v), p))
  if (length(v) != p)
    stop("enet: ", name, " must have length 1 or ", p, " (the number of columns), or be named.",
         call. = FALSE)
  as.numeric(v)
}

.enet_columns <- function(v, xnames, origin, added = NULL) {
  if (is.null(v) || !length(v)) return(integer(0))
  if (!is.null(added)) {
    # a square or product goes with either of its columns
    p <- length(xnames)
    own <- if (is.character(v)) v %in% added$names else rep(FALSE, length(v))
    base <- if (all(own)) integer(0) else .enet_columns(v[!own], xnames, origin)
    return(c(base, p + which(added$i %in% base | added$j %in% base | added$names %in% v[own])))
  }
  if (is.character(v)) {
    bad <- setdiff(v, c(xnames, origin))
    if (length(bad))
      stop("enet: exclude names no predictor: ", paste(bad, collapse = ", "), ".", call. = FALSE)
    return(which(xnames %in% v | origin %in% v))
  }
  if (is.logical(v) && length(v) == length(xnames)) v <- which(v)
  if (!is.numeric(v) || anyNA(v) || any(v != round(v)) || any(v < 1) || any(v > length(xnames)))
    stop("enet: exclude must hold column numbers or names.", call. = FALSE)
  as.integer(v)
}

# Penalty factors as a matrix: one column, or one per fit (full data first)
# when a function derives them from the rows a fit is trained on. Infinite for
# an excluded predictor; rescaled to sum to p, an excluded one counting as 1.
.enet_penalties <- function(pf, exclude, x, resp, w, offset, foldid, nfolds, set, xnames, origin,
                            added = NULL) {
  adaptive <- identical(pf, "adaptive")
  if (is.null(pf)) pf <- 1
  if (is.character(pf) && !adaptive)
    stop("enet: penalty.factor must be numeric, a function or \"adaptive\".", call. = FALSE)
  one <- function(k) {
    rows <- if (k == 0L) NULL else which(foldid != k)
    xk <- if (is.null(rows)) x else x[rows, , drop = FALSE]
    rk <- if (is.null(rows)) resp else .enet_rows(resp, rows)
    wk <- if (is.null(rows)) w else w[rows]
    yk <- .enet_plain_y(rk)
    v <- if (adaptive) {
      .enet_adaptive(xk, rk, wk, if (!is.null(offset)) if (is.null(rows)) offset else offset[rows, , drop = FALSE], set)
    } else if (is.function(pf)) .enet_call(pf, xk, yk, wk) else pf
    v <- .enet_per_column(v, "penalty.factor", 1, xnames, origin, added)
    if (any(v < 0)) stop("enet: penalty factors must not be negative.", call. = FALSE)
    ex <- .enet_columns(if (is.function(exclude)) .enet_call(exclude, xk, yk, wk) else exclude,
                        xnames, origin, added)
    v[ex] <- Inf
    out <- is.infinite(v)
    if (all(out)) stop("enet: every predictor is excluded.", call. = FALSE)
    v[out] <- 1
    if (any(v > 0) && any(v != 1)) v <- v * length(v) / sum(v)
    v[out] <- Inf
    v
  }
  per_fit <- adaptive || is.function(pf) || is.function(exclude)
  fits <- if (per_fit) seq.int(0L, nfolds) else 0L
  matrix(vapply(fits, one, numeric(ncol(x))), nrow = ncol(x))
}

# ---- Squares and interactions --------------------------------------------------

# The recipe for the squares and pairwise products to add to x: the two columns of each
# (`i`, `j`), what is subtracted from a column first (its weighted mean; nothing for a
# sparse x, which would no longer be sparse) and the range of each column in training.
# Left out are squares of two-valued columns, products of two indicators of one factor,
# terms the formula has already, and columns that do not vary.
.enet_expansion <- function(x, w, xnames, origin, squares, interactions) {
  p <- ncol(x)
  sparse <- inherits(x, "sparseMatrix")
  info <- .enet_column_info(x, w)
  center <- if (sparse) numeric(p) else info$mean
  i <- j <- integer(0)
  if (squares) i <- j <- which(info$values > 2L)
  if (interactions) {
    use <- which(info$values > 1L)
    k <- length(use)
    if (k * (k - 1) / 2 > 1e5)
      stop("enet: interactions = TRUE would add ", format(k * (k - 1) / 2, big.mark = ","),
           " columns; the most is 100,000. Use fewer predictors.", call. = FALSE)
    a <- use[rep(seq_len(k), k - seq_len(k))]
    b <- use[sequence(k - seq_len(k), seq_len(k) + 1L)]
    one_factor <- origin[a] == origin[b] & info$values[a] == 2L & info$values[b] == 2L
    i <- c(i, a[!one_factor])
    j <- c(j, b[!one_factor])
  }
  names <- ifelse(i == j, paste0(xnames[i], "^2"), paste0(xnames[i], ":", xnames[j]))
  keep <- !(names %in% xnames | paste0(xnames[j], ":", xnames[i]) %in% xnames | duplicated(names))
  recipe <- list(i = i[keep], j = j[keep], names = names[keep], center = center,
                 lo = info$lo, hi = info$hi)
  if (!length(recipe$i)) return(NULL)
  varies <- if (sparse) .enet_column_info(.enet_products(x, recipe))$values > 1L else
    enet_products_vary_cpp(x, recipe$i, recipe$j, center)
  if (!any(varies)) return(NULL)
  recipe[1:3] <- lapply(recipe[1:3], `[`, varies)
  recipe
}

# Smallest and largest value of each column, whether it has 1, 2 or more (3) values, and
# (not for a sparse x) its weighted mean.
.enet_column_info <- function(x, w = rep(1, nrow(x))) {
  if (!inherits(x, "sparseMatrix")) return(enet_column_info_cpp(x, w))
  n <- nrow(x)
  m <- vapply(seq_len(ncol(x)), function(k) {
    v <- x@x[seq_len(x@p[k + 1L] - x@p[k]) + x@p[k]]
    v <- unique(c(v, if (length(v) < n) 0))
    # zero is always in the range, as it is not stored
    c(min(v, 0), max(v, 0), min(length(v), 3L))
  }, numeric(3L))
  list(lo = m[1L, ], hi = m[2L, ], values = as.integer(m[3L, ]))
}

.enet_products <- function(x, e) {
  if (!inherits(x, "sparseMatrix")) return(enet_products_cpp(x, e$i, e$j, e$center, e$lo, e$hi))
  col <- rep.int(seq_len(ncol(x)), diff(x@p))
  x@x <- pmin(pmax(x@x, e$lo[col]), e$hi[col])
  .enet_as_csc(x[, e$i, drop = FALSE] * x[, e$j, drop = FALSE])
}

# x with the squares and products of a recipe added. A value outside the range seen in
# training counts as the nearest end of it, in the added columns only: a square runs away
# much faster than a straight line.
.enet_expand <- function(x, e) {
  if (is.null(e)) return(x)
  if (inherits(x, "sparseMatrix")) {
    if (any(e$center != 0)) {
      x <- as.matrix(x)
    } else {
      out <- cbind(x, .enet_products(x, e))
      dimnames(out) <- NULL
      return(.enet_as_csc(out))
    }
  }
  unname(cbind(x, .enet_products(x, e)))
}

# Names of the coefficients: the columns of x, then those added to them.
.enet_coef_names <- function(object) c(object$xnames, object$expansion$names)

# The response in the form a user's function expects.
.enet_plain_y <- function(r) {
  if (r$family == "cox") return(cbind(start = r$start, time = r$y, status = r$event))
  if (r$family == "multinomial" && all(r$y == 0 | r$y == 1))
    return(factor(r$y_levels[max.col(r$y, "first")], levels = r$y_levels))
  r$y
}

# Calls a user's function with those of x, y and weights that it takes.
.enet_call <- function(f, x, y, w) {
  given <- list(x = x, y = y, weights = w)
  nm <- names(formals(f))
  if (!"..." %in% nm) given <- given[intersect(names(given), nm)]
  do.call(f, given)
}

# Weights of the adaptive lasso: the reciprocal of the size of the
# (standardised) ridge coefficients, the ridge penalty chosen by its own 5-fold
# cross-validation on the same rows.
.enet_adaptive <- function(x, resp, w, offset, set) {
  n <- nrow(x)
  set <- utils::modifyList(set, list(
    alpha = 0, lambda = numeric(0), nlambda = 50L, relax = FALSE, gamma = 1, keep = FALSE,
    grouped = TRUE, by.fraction = FALSE, dfmax = -1L, pmax = -1L,
    measure = if (resp$family %in% c("gaussian", "mgaussian")) "mse" else "deviance"))
  set$penalty.factor <- matrix(1, ncol(x), 1L)
  k <- min(5L, n)
  eng <- .enet_engine(x, resp, w, offset, .enet_folds(resp, n, k, 1), k, set)
  .enet_check_status(eng, set$maxit, -1L, resp$family)
  at <- .enet_choose(eng, 1, FALSE)$index[1L]
  b2 <- Reduce(`+`, lapply(eng$beta, function(b)
    as.matrix(.enet_beta(b, ncol(x), NULL, NULL)[, at, drop = FALSE])^2))[, 1L]
  size <- sqrt(b2)
  if (set$standardize) {
    m <- as.vector(crossprod(x, w)) / sum(w)
    s2 <- as.vector((if (inherits(x, "Matrix")) Matrix::crossprod(x^2, w) else crossprod(x^2, w))) / sum(w) - m^2
    size <- size * sqrt(pmax(s2, 0))
  }
  if (!any(size > 0)) return(rep(1, ncol(x)))
  1 / pmax(size, max(size) * 1e-6)
}

# ---- Engine -------------------------------------------------------------------

.enet_measures <- c(deviance = 0L, mse = 1L, mae = 2L, class = 3L, auc = 4L, C = 5L)

.enet_measure <- function(m, family, n, nfolds) {
  gauss <- family %in% c("gaussian", "mgaussian")
  ok <- switch(family,
    gaussian = , mgaussian = c("mse", "deviance", "mae"),
    binomial = c("deviance", "mse", "mae", "class", "auc"),
    multinomial = c("deviance", "mse", "mae", "class"),
    cox = c("deviance", "C"), c("deviance", "mse", "mae"))
  if (m == "default") return(if (gauss) "mse" else "deviance")
  if (!m %in% ok)
    stop("enet: type.measure = \"", m, "\" does not apply to family = \"", family,
         "\"; choose one of ", paste0("\"", ok, "\"", collapse = ", "), ".", call. = FALSE)
  if (m %in% c("auc", "C") && n / nfolds < 10) {
    warning("enet: too few observations (< 10) per fold for type.measure = \"", m,
            "\"; using \"deviance\". Alternatively, use fewer folds.", call. = FALSE)
    return("deviance")
  }
  if (gauss && m == "deviance") "mse" else m
}

.enet_cox_ctl <- function(resp, efron)
  list(start = resp$start, event = resp$event, strata = resp$strata, efron = efron)

# The single call into C++. `ctl` holds the family code and what belongs to
# it, the settings of enet.default() (dfmax, pmax, maxp and lambda.min.ratio
# negative when not given) and the penalties.
.enet_engine <- function(x, resp, w, offset, foldid, nfolds, set) {
  y <- resp$y
  gauss <- resp$family %in% c("gaussian", "mgaussian")
  if (gauss && !is.null(offset)) y <- y - as.vector(offset)
  ctl <- set
  ctl$measure <- if (nfolds > 0L) unname(.enet_measures[set$measure]) else 0L
  ctl$family <- unname(.enet_families[resp$family])
  ctl$nfolds <- as.integer(nfolds)
  ctl$nresp <- if (is.matrix(y)) ncol(y) else 1L
  if (!gauss && !is.null(offset)) ctl$offset <- offset
  if (resp$family == "cox") ctl <- c(ctl, .enet_cox_ctl(resp, NULL)[c("start", "event", "strata")])
  if (resp$family == "glm") ctl <- c(ctl, resp$glm)
  enet_fit_cpp(x, y, w, as.integer(foldid), ctl)
}

.enet_flag <- function(v, name) {
  if (!is.logical(v) || length(v) != 1L || is.na(v))
    stop("enet: ", name, " must be TRUE or FALSE.", call. = FALSE)
}

.enet_beta <- function(b, p, xnames, steps) {
  if (is.matrix(b)) {
    if (!is.null(xnames)) dimnames(b) <- list(xnames, steps)
    return(b)
  }
  methods::new(methods::getClass("dgCMatrix", where = asNamespace("Matrix")),
               i = b$i, p = b$p, x = b$x, Dim = c(p, length(b$p) - 1L),
               Dimnames = list(xnames, steps))
}

# The lambda (and gamma) of the best cross-validated value and of the largest
# lambda within one standard error of it. Ties go to the larger lambda, then
# the larger gamma.
.enet_choose <- function(eng, gamma, maximise) {
  L <- length(eng$lambda)
  loss <- if (maximise) -eng$cvm else eng$cvm
  if (all(is.na(loss)))
    stop("enet: the cross-validated measure could not be computed in any fold.", call. = FALSE)
  first <- function(ok) {
    at <- which(ok)
    l <- (at - 1L) %% L + 1L
    g <- (at - 1L) %/% L + 1L
    at[order(l, -g)[1L]]
  }
  i <- first(loss <= min(loss, na.rm = TRUE))
  sd <- eng$cvsd[i]
  j <- first(loss <= loss[i] + if (is.na(sd)) 0 else sd)
  at <- c(i, j)
  l <- (at - 1L) %% L + 1L
  list(index = l, lambda = eng$lambda[l], gamma = gamma[(at - 1L) %/% L + 1L],
       cvm = eng$cvm[at], cvsd = eng$cvsd[at])
}

.enet_count <- function(v, name, min) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || v != round(v) || v < min)
    stop("enet: ", name, " must be a whole number >= ", min, ".", call. = FALSE)
  as.integer(min(v, .Machine$integer.max))
}

# Turn the engine's status codes into errors and warnings (after the parallel
# region, on the main thread).
.enet_check_status <- function(eng, maxit, pmax, family = "binomial") {
  st <- eng$status
  lone <- switch(family, gaussian = , mgaussian = "a constant y",
                 poisson = "only zero counts", cox = "no events",
                 glm = "nothing to fit", "a single class")
  if (st == 2L)
    stop(switch(family,
                gaussian = "enet: y is constant; there is nothing to fit.",
                mgaussian = "enet: a column of y is constant.",
                binomial = "enet: y has a single class.",
                multinomial = "enet: y has an empty class.",
                paste0("enet: y has ", lone, ".")), call. = FALSE)
  if (st == 3L)
    stop("enet: every column of x is constant (or excluded); there is nothing to fit.",
         call. = FALSE)
  if (st == 5L || any(eng$fold_status == 5L))
    stop("enet: the model without predictors cannot be fitted with this family and link",
         if (st != 5L) " in every fold", ".", call. = FALSE)
  if (st == 9L || any(eng$fold_status == 9L))
    stop("enet: the fit failed (out of memory?).", call. = FALSE)
  bad <- which(eng$fold_status == 2L)
  if (length(bad) && lone == "a constant y")
    stop("enet: the training rows of fold ", bad[1L], " have a constant y; ",
         "use fewer folds or a foldid that keeps y varying in every training ",
         "set.", call. = FALSE)
  if (length(bad) && lone == "a single class")
    stop("enet: the training rows of fold ", bad[1L], " hold a single class ",
         "of y or lack one; use fewer folds or a foldid that keeps every class in ",
         "every training set.", call. = FALSE)
  if (length(bad))
    stop("enet: the training rows of fold ", bad[1L], " have ", lone, "; use fewer folds.",
         call. = FALSE)
  if (st == 1L) {
    if (eng$status_at <= 1L)
      stop("enet: no convergence at the first lambda within maxit = ", maxit,
           " passes.", call. = FALSE)
    warning("enet: no convergence at lambda ", eng$status_at, " within maxit = ",
            maxit, " passes; the path stops at the previous lambda.",
            call. = FALSE)
  }
  if (st == 4L) {
    if (eng$status_at <= 1L)
      stop("enet: more than pmax = ", pmax, " predictors enter at the first lambda.",
           call. = FALSE)
    warning("enet: more than pmax = ", pmax, " predictors have entered at lambda ",
            eng$status_at, "; the path stops at the previous lambda.", call. = FALSE)
  }
  nc <- which(eng$fold_status == 3L)
  if (length(nc))
    warning("enet: every column of x is constant on the training rows of fold(s) ",
            paste(nc, collapse = ", "), "; those folds are scored with the ",
            "intercept-only model.", call. = FALSE)
  ff <- which(eng$fold_status == 1L)
  if (length(ff))
    warning("enet: no convergence within maxit = ", maxit, " passes in fold(s) ",
            paste(ff, collapse = ", "), "; their paths stop early.",
            call. = FALSE)
  if (isTRUE(eng$relax_short))
    warning("enet: a relaxed fit did not converge within maxit = ", maxit, " passes.",
            call. = FALSE)
  invisible(NULL)
}

# ---- Coefficients ----------------------------------------------------------------

# Which point(s) of the path `s` and `gamma` mean: values of lambda, of gamma,
# and labels.
.enet_resolve <- function(object, s, gamma = NULL) {
  cv <- !is.null(object$cvm)
  if (is.null(s)) s <- if (cv) "lambda.min" else object$lambda
  if (is.character(s)) {
    s <- match.arg(s, c("lambda.min", "lambda.1se"))
    if (!cv)
      stop("enet: the fit was not cross-validated; give s as a number.", call. = FALSE)
    if (is.null(gamma) && isTRUE(object$relax))
      gamma <- object[[sub("lambda", "gamma", s, fixed = TRUE)]]
    sv <- object[[s]]
    nm <- s
  } else {
    if (!is.numeric(s) || !length(s) || anyNA(s) || any(s < 0))
      stop("enet: s must be \"lambda.min\", \"lambda.1se\" or non-negative ",
           "numbers.", call. = FALSE)
    sv <- as.numeric(s)
    nm <- paste0("s=", format(sv, digits = 6))
  }
  if (is.null(gamma)) gamma <- 1
  if (!is.numeric(gamma) || length(gamma) != 1L || is.na(gamma) || gamma < 0 || gamma > 1)
    stop("enet: gamma must be a single number in [0, 1].", call. = FALSE)
  if (gamma != 1 && !isTRUE(object$relax))
    stop("enet: gamma needs a fit with relax = TRUE.", call. = FALSE)
  list(s = sv, gamma = gamma, names = nm)
}

# Coefficients (intercept first) at the requested `s`: per linear predictor a
# (p + 1) x length(s) matrix. A numeric `s` between two path values is
# interpolated linearly in lambda; beyond the ends of the path the end solution
# is used. With gamma < 1 the relaxed fit is mixed in.
.enet_coef_list <- function(object, s = NULL, gamma = NULL) {
  at <- .enet_resolve(object, s, gamma)
  lam <- object$lambda
  L <- length(lam)
  lo <- integer(length(at$s))
  fr <- numeric(length(at$s))
  for (i in seq_along(at$s)) {
    v <- at$s[i]
    if (L == 1L || v >= lam[1L]) lo[i] <- 1L
    else if (v <= lam[L]) lo[i] <- L
    else {
      j <- max(which(lam >= v))
      lo[i] <- j
      if (lam[j] != v) fr[i] <- (lam[j] - v) / (lam[j] - lam[j + 1L])
    }
  }
  hi <- pmin(lo + 1L, L)
  multi <- is.list(object$beta)
  take <- function(a0, beta) {
    pick <- function(j) rbind(a0[j], as.matrix(beta[, j, drop = FALSE]), deparse.level = 0)
    out <- pick(lo)
    mid <- which(fr > 0)
    if (length(mid)) {
      f <- rep(fr[mid], each = nrow(out))
      out[, mid] <- (1 - f) * out[, mid, drop = FALSE] + f * pick(hi[mid])
    }
    dimnames(out) <- list(c("(Intercept)", .enet_coef_names(object)), at$names)
    out
  }
  K <- if (multi) length(object$beta) else 1L
  out <- lapply(seq_len(K), function(k) {
    part <- function(o) if (multi) take(o$a0[k, ], o$beta[[k]]) else take(o$a0, o$beta)
    if (at$gamma == 1) return(part(object))
    at$gamma * part(object) + (1 - at$gamma) * part(object$relaxed)
  })
  if (multi) names(out) <- names(object$beta)
  out
}

# Linear predictors for a coefficient matrix with the intercept first.
.enet_eta <- function(x, cf) {
  if (inherits(x, "sparseMatrix"))
    return(sweep(as.matrix(x %*% cf[-1L, , drop = FALSE]), 2L, cf[1L, ], "+"))
  enet_link_cpp(x, cf[1L, ], cf[-1L, , drop = FALSE])
}

# Build the numeric predictor matrix for `newdata`, aligned with the training
# columns (formula, data-frame encoding, or positional matrix).
.enet_newdata_matrix <- function(object, newdata) {
  cn <- object$xnames
  if (inherits(newdata, "Matrix")) {
    newdata <- .rr_by_name(newdata, cn, "enet")
    if (ncol(newdata) != length(cn))
      stop("enet: newdata has ", ncol(newdata), " column(s); the fit has ",
           length(cn), ".", call. = FALSE)
    return(if (inherits(newdata, "sparseMatrix")) .enet_as_csc(newdata) else as.matrix(newdata))
  }
  if (is.data.frame(newdata) && !is.null(object$encoding_info)) {
    x <- .rr_encode_apply_na(newdata, object, prefix = "enet")
  } else if (!is.null(object$terms)) {
    tt <- stats::delete.response(object$terms)
    mf <- stats::model.frame(tt, as.data.frame(newdata), xlev = object$xlevels,
                             na.action = stats::na.pass)
    mf <- .rr_na_fill_cat_new(.rr_match_classes(mf, tt), object$na.modes)$df
    x <- .rr_model_matrix(tt, mf)
    miss <- setdiff(cn, colnames(x))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    x <- x[, cn, drop = FALSE]
  } else if (is.data.frame(newdata) && !is.null(object$factor_info)) {
    fi <- object$factor_info
    miss <- setdiff(fi$orig_names, names(newdata))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    nd <- .rr_na_fill_cat_new(newdata[, fi$orig_names, drop = FALSE], object$na.modes)$df
    for (jn in names(fi$xlevels)) {
      col <- as.character(nd[[jn]])
      lev <- fi$xlevels[[jn]]
      if (any(!is.na(col) & !(col %in% lev)))
        stop("enet: out-of-vocabulary factor level(s) in newdata column ", jn,
             ".", call. = FALSE)
      nd[[jn]] <- .rr_relevel(nd[[jn]], lev, fi$ordered[[jn]])
    }
    mf <- stats::model.frame(~ ., data = nd, na.action = stats::na.pass)
    x <- .rr_model_matrix(stats::terms(mf), mf)
    x <- x[, fi$expanded_names, drop = FALSE]
  } else if (is.data.frame(newdata)) {
    miss <- setdiff(cn, names(newdata))
    if (length(miss))
      stop("enet: newdata lacks column(s): ", paste(miss, collapse = ", "),
           call. = FALSE)
    x <- .rr_num_matrix(.rr_na_fill_cat_new(newdata[, cn, drop = FALSE], object$na.modes)$df,
                        "enet", "newdata")
  } else if (is.matrix(newdata) || is.numeric(newdata)) {
    x <- if (is.matrix(newdata)) .rr_by_name(newdata, cn, "enet") else matrix(newdata, nrow = 1L)
    if (ncol(x) != length(cn))
      stop("enet: newdata has ", ncol(x), " column(s); the fit has ",
           length(cn), ".", call. = FALSE)
  } else {
    stop("enet: newdata must be a matrix or a data frame.", call. = FALSE)
  }
  if (!is.numeric(x) && !is.logical(x))
    stop("enet: newdata must be numeric.", call. = FALSE)
  if (!is.double(x)) storage.mode(x) <- "double"
  x
}

#' Predict from an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param newdata A numeric or sparse matrix or a data frame. Columns are
#'   matched by name, and by position when either side has no names.
#' @param s Where on the path to predict: `"lambda.min"` (default; note that
#'   `predict()` for `cv.glmnet` defaults to `"lambda.1se"`), `"lambda.1se"`,
#'   or one or more `lambda` values. A value between two path values is
#'   interpolated linearly in `lambda`; beyond the ends of the path the end
#'   solution is used (see `exact`). For a fit without cross-validation the
#'   default is every `lambda` of the path.
#' @param type
#'   * `"response"` (default): the mean response. Probabilities of the second
#'     class (binomial) or of every class (multinomial), expected counts
#'     (poisson), relative risks (cox), means otherwise;
#'   * `"link"`: the linear predictor;
#'   * `"class"`: the predicted class (binomial and multinomial);
#'   * `"survival"`: survival probabilities (cox) at `times`, from the baseline
#'     hazard of the training data; for `s = "lambda.min"` and `"lambda.1se"`;
#'   * `"coefficients"`: as [coef.enet()];
#'   * `"nonzero"`: the names of the predictors with a nonzero coefficient.
#'
#'   The last two do not need `newdata`.
#' @param gamma For a fit with `relax = TRUE`, how much of the penalised fit to
#'   mix into the unpenalised refit: 1 is the penalised fit, 0 the refit. The
#'   default is the cross-validated choice that goes with `s`, and 1 for a
#'   numeric `s`.
#' @param newoffset Offset for the new rows, needed when the fit had one
#'   (except by an `offset()` term, which is evaluated in `newdata`).
#' @param times For `type = "survival"`, the times; default all event times.
#' @param newstrata For `type = "survival"` and a stratified fit, the stratum of
#'   each new row (found in `newdata` for a fit with a `strata()` term).
#' @param exact For a numeric `s`: `TRUE` refits the model at these `lambda`
#'   values rather than interpolating. The training data must then be passed
#'   again as `x`, `y` and, if used, `weights`, `offset` and `strata`.
#' @param ... The training data for `exact = TRUE`; otherwise unused.
#' @return A vector with one element per row of `newdata` (a factor for
#'   `type = "class"`); with several `s`, a matrix with one column per value.
#'   Fits with several classes or responses give a matrix with one column for
#'   each, and with several `s` an array whose third dimension is `s`
#'   (`"class"` as above). Survival probabilities have one column per time.
#'   Rows with missing predictors that cannot be imputed give `NA`.
#' @examples
#' set.seed(2)
#' x <- matrix(rnorm(150 * 5), 150, 5)
#' y <- rbinom(150, 1, plogis(x[, 1]))
#' fit <- enet(x, y, seed = 1, nthreads = 1)
#' predict(fit, x[1:3, ], type = "link")
#' predict(fit, x[1:3, ], s = fit$lambda[c(5, 10)])
#' predict(fit, type = "nonzero")
#' @export
predict.enet <- function(object, newdata = NULL, s = NULL,
                         type = c("response", "link", "class", "survival",
                                  "coefficients", "nonzero"),
                         gamma = NULL, newoffset = NULL, times = NULL,
                         newstrata = NULL, exact = FALSE, ...) {
  type <- match.arg(type)
  if (exact) object <- .enet_exact(object, s, ...)
  if (type == "coefficients") return(coef(object, s = s, gamma = gamma))
  if (type == "nonzero") {
    cf <- .enet_coef_list(object, s, gamma)
    nz <- Reduce(`|`, lapply(cf, function(b) b[-1L, , drop = FALSE] != 0))
    out <- lapply(seq_len(ncol(nz)), function(j) .enet_coef_names(object)[nz[, j]])
    names(out) <- colnames(nz)
    return(if (length(out) == 1L) out[[1L]] else out)
  }
  # (fits saved before other families existed have none)
  fam <- if (is.null(object$family)) "binomial" else object$family
  if (type == "class" && !fam %in% c("binomial", "multinomial"))
    stop("enet: type = \"class\" needs a binomial or multinomial fit.", call. = FALSE)
  if (type == "survival" && fam != "cox")
    stop("enet: type = \"survival\" needs a cox fit.", call. = FALSE)
  if (is.null(newdata))
    stop("enet: newdata is required.", call. = FALSE)
  cf <- .enet_coef_list(object, s, gamma)
  K <- length(cf)
  x <- .enet_newdata_matrix(object, newdata)
  n <- nrow(x)
  na_rows <- NULL
  if (inherits(x, "sparseMatrix")) {
    if (anyNA(x@x)) {
      if (is.null(object$na.medians)) {
        na_rows <- rep(FALSE, n)
        na_rows[unique(x@i[is.na(x@x)]) + 1L] <- TRUE
        x@x[is.na(x@x)] <- 0
      } else {
        col <- rep.int(seq_len(ncol(x)), diff(x@p))
        x@x[is.na(x@x)] <- object$na.medians[col[is.na(x@x)]]
      }
    }
  } else if (anyNA(x)) {
    imp <- .rr_na_impute_newdata(x, object$na.medians, prefix = "enet")
    x <- imp$x
    na_rows <- imp$na_rows_mask
  }
  x <- .enet_expand(x, object$expansion)
  off <- NULL
  if (isTRUE(object$offset)) {
    if (is.null(newoffset) && isTRUE(object$offset_in_formula)) {
      mf <- stats::model.frame(stats::delete.response(object$terms), as.data.frame(newdata),
                               xlev = object$xlevels, na.action = stats::na.pass)
      newoffset <- stats::model.offset(mf)
    }
    if (is.null(newoffset))
      stop("enet: the fit used an offset; supply newoffset.", call. = FALSE)
    off <- as.matrix(newoffset)
    if (!is.numeric(off) || nrow(off) != n || ncol(off) != K)
      stop("enet: newoffset must have one value per row of newdata",
           if (K > 1L) " and one column per class or response", ".", call. = FALSE)
  }
  eta <- lapply(seq_len(K), function(k) {
    e <- .enet_eta(x, cf[[k]])
    if (!is.null(off)) e <- e + off[, k]
    if (any(na_rows)) e[na_rows, ] <- NA_real_
    dimnames(e) <- list(rownames(x), colnames(cf[[k]]))
    e
  })
  if (type == "survival")
    return(.enet_survival(object, s, gamma, eta[[1L]], times, newstrata, newdata))
  S <- ncol(eta[[1L]])
  as_class <- function(code, lv) {
    if (S > 1L) {
      out <- code
      if (!is.null(lv)) out[] <- lv[code]
      return(out)
    }
    out <- if (is.null(lv)) code[, 1L] else factor(lv[code[, 1L]], levels = lv)
    names(out) <- rownames(x)
    out
  }
  if (K == 1L && !fam %in% c("multinomial", "mgaussian")) {
    eta <- eta[[1L]]
    if (type == "class") {
      cls <- (eta > 0) + 0L
      if (is.null(object$y.levels)) return(as_class(cls, NULL))
      return(as_class(cls + 1L, object$y.levels))
    }
    out <- eta
    if (type == "response")
      out[] <- switch(fam, gaussian = eta, binomial = 1 / (1 + exp(-eta)),
                      poisson = , cox = exp(eta), object$glm_family$linkinv(eta))
    if (S == 1L) return(stats::setNames(out[, 1L], rownames(x)))
    return(out)
  }
  arr <- array(unlist(eta), c(n, S, K), list(rownames(x), colnames(eta[[1L]]), names(cf)))
  if (type == "class") {
    code <- matrix(apply(arr, 2L, function(e) {
      e <- matrix(e, nrow = n)
      ok <- !is.na(e[, 1L])
      out <- rep(NA_integer_, n)
      if (any(ok)) out[ok] <- max.col(e[ok, , drop = FALSE], "first")
      out
    }), n, S, dimnames = dimnames(arr)[1:2])
    return(as_class(code, object$y.levels))
  }
  if (type == "response" && fam == "multinomial") {
    top <- apply(arr, 1:2, max)
    arr <- exp(arr - as.vector(top))
    arr <- arr / as.vector(rowSums(arr, dims = 2L))
  }
  if (S == 1L)
    return(matrix(arr, n, K, dimnames = dimnames(arr)[c(1L, 3L)]))
  aperm(arr, c(1L, 3L, 2L))
}

# Survival curves from the baseline stored for the two chosen lambdas.
.enet_survival <- function(object, s, gamma, eta, times, newstrata, newdata) {
  if (is.null(s)) s <- "lambda.min"
  if (!is.character(s) || is.null(object$baseline) || !is.null(gamma))
    stop("enet: type = \"survival\" is available for s = \"lambda.min\" and ",
         "\"lambda.1se\" of a cross-validated fit.", call. = FALSE)
  base <- object$baseline[[if (match.arg(s, c("lambda.min", "lambda.1se")) == "lambda.min")
    "min" else "1se"]]
  n <- nrow(eta)
  stratum <- rep(1L, n)
  if (!is.null(object$strata.levels)) {
    if (is.null(newstrata) && !is.null(object$strata_terms))
      newstrata <- interaction(lapply(object$strata_terms, function(t)
        eval(str2lang(t), as.data.frame(newdata), environment(object$terms))), drop = TRUE)
    if (is.null(newstrata) || length(newstrata) != n)
      stop("enet: the fit is stratified; supply newstrata, one value per row of newdata.",
           call. = FALSE)
    stratum <- match(as.character(newstrata), object$strata.levels)
    if (anyNA(stratum)) stop("enet: newstrata has a stratum the fit does not.", call. = FALSE)
  }
  if (is.null(times)) times <- sort(unique(base$time))
  if (!is.numeric(times) || anyNA(times))
    stop("enet: times must be numeric.", call. = FALSE)
  out <- matrix(NA_real_, n, length(times), dimnames = list(rownames(eta), format(times, trim = TRUE)))
  for (g in unique(stratum)) {
    b <- base[base$stratum == g, ]
    H <- c(0, cumsum(b$hazard))[findInterval(times, b$time) + 1L]
    at <- which(stratum == g)
    out[at, ] <- exp(-outer(exp(eta[at, 1L]), H))
  }
  out
}

# The fit at the lambda values `s` themselves, from the training data.
.enet_exact <- function(object, s, x, y, weights = NULL, offset = NULL, strata = NULL, ...) {
  if (is.null(s) || is.character(s)) return(object)  # already values of the path
  if (missing(x) || (missing(y) && is.null(object$terms)))
    stop("enet: exact = TRUE needs the training data again, as `x` and `y`.", call. = FALSE)
  .enet_resolve(object, s)
  if (!is.null(object$terms) && is.data.frame(x)) {
    mf <- stats::model.frame(object$terms, x, xlev = object$xlevels, na.action = stats::na.pass)
    if (missing(y)) y <- stats::model.response(mf)
    if (is.null(offset)) offset <- stats::model.offset(mf)
  }
  xm <- .enet_newdata_matrix(object, x)
  if (inherits(xm, "sparseMatrix")) {
    if (anyNA(xm@x)) stop("enet: exact = TRUE needs a sparse x without missing values.", call. = FALSE)
  } else if (anyNA(xm)) {
    xm <- suppressWarnings(.rr_na_impute_newdata(xm, object$na.medians, prefix = "enet"))$x
  }
  xm <- .enet_expand(xm, object$expansion)
  n <- nrow(xm)
  if (n != object$nobs || isTRUE(object$offset) != !is.null(offset) ||
      is.null(object$strata.levels) != is.null(strata))
    stop("enet: x, y, weights, offset and strata must be those of the fit.", call. = FALSE)
  fam <- if (is.null(object$glm_family)) object$family else object$glm_family
  resp <- .enet_response(y, fam, n, .enet_weights(weights, n))
  if (!is.null(strata)) resp$strata <- match(as.character(strata), object$strata.levels)
  set <- object$settings
  set$penalty.factor <- set$penalty.factor[, 1L, drop = FALSE]
  set$lambda <- sort(unique(c(object$lambda, s)), decreasing = TRUE)
  set$nthreads <- 1L
  set$keep <- FALSE
  eng <- .enet_engine(xm, resp, resp$w, .enet_offset(offset, n, resp), rep.int(1L, n), 0L, set)
  .enet_check_status(eng, set$maxit, set$pmax, resp$family)
  steps <- paste0("s", seq_along(eng$lambda) - 1L)
  fill <- function(o, a0, beta) {
    b <- lapply(beta, .enet_beta, p = ncol(xm), xnames = .enet_coef_names(object), steps = steps)
    if (is.list(object$beta)) {
      o$beta <- stats::setNames(b, names(object$beta))
      o$a0 <- a0
    } else {
      o$beta <- b[[1L]]
      o$a0 <- a0[1L, ]
    }
    o
  }
  object <- fill(object, eng$a0, eng$beta)
  if (isTRUE(object$relax)) object$relaxed <- fill(object$relaxed, eng$a0.relaxed, eng$beta.relaxed)
  object$lambda <- eng$lambda
  object
}

#' Coefficients of an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param s `"lambda.min"` (default), `"lambda.1se"`, or one or more `lambda`
#'   values (interpolated linearly between path values). For a fit without
#'   cross-validation the default is every `lambda` of the path.
#' @param gamma For a fit with `relax = TRUE`, the share of the penalised fit
#'   in the mix with the unpenalised refit; see [predict.enet()].
#' @param exact,... As in [predict.enet()]: `exact = TRUE` refits at the given
#'   `s`, with the training data passed again.
#' @return A named vector, intercept first, on the original scale of the
#'   predictors; a matrix with one column per value for several `s`. A fit with
#'   several classes or responses gives a matrix with one column for each, and
#'   for several `s` a list of matrices, one per class or response. The
#'   intercept of a Cox model is zero.
#' @examples
#' set.seed(3)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' fit <- enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1)
#' coef(fit)
#' @importFrom stats coef
#' @export
coef.enet <- function(object, s = NULL, gamma = NULL, exact = FALSE, ...) {
  if (exact) object <- .enet_exact(object, s, ...)
  cf <- .enet_coef_list(object, s, gamma)
  if (length(cf) == 1L && !is.list(object$beta))
    return(if (ncol(cf[[1L]]) == 1L) cf[[1L]][, 1L] else cf[[1L]])
  if (ncol(cf[[1L]]) > 1L) return(cf)
  out <- vapply(cf, function(b) b[, 1L], numeric(nrow(cf[[1L]])))
  dimnames(out) <- list(rownames(cf[[1L]]), names(cf))
  out
}

# Words for print() and summary().
.enet_title <- function(x) {
  fam <- if (is.null(x$family)) "binomial" else x$family
  kind <- if (x$alpha == 1) "Lasso" else if (x$alpha == 0) "Ridge" else "Elastic-net"
  model <- switch(fam, gaussian = "linear regression", binomial = "logistic regression",
                  poisson = "Poisson regression", cox = "Cox regression",
                  multinomial = "multinomial regression",
                  mgaussian = "linear regression, several responses",
                  paste0("regression, family ", x$glm_family$family, "(", x$glm_family$link, ")"))
  paste0(kind, " ", model, ", alpha = ", format(x$alpha))
}

.enet_measure_name <- function(x) {
  fam <- if (is.null(x$family)) "binomial" else x$family
  m <- if (!is.null(x$type.measure)) x$type.measure else if (fam == "gaussian") "mse" else "deviance"
  switch(m, mse = "mean squared error", mae = "mean absolute error",
         class = "misclassification error", auc = "area under the ROC curve",
         C = "concordance",
         switch(fam, cox = "partial likelihood deviance", glm = "deviance",
                paste(fam, "deviance")))
}

#' Print an `enet` fit
#'
#' @param x An `"enet"` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @examples
#' set.seed(4)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' print(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#' @export
print.enet <- function(x, ...) {
  cat(.enet_title(x), "\n", sep = "")
  if (is.null(x$cvm)) {
    cat(length(x$lambda), " lambda values, not cross-validated\n", sep = "")
    .enet_print_added(x)
    cat("\n")
    print(data.frame(Df = x$df, `%Dev` = round(100 * x$dev.ratio, 2),
                     Lambda = signif(x$lambda, 4), check.names = FALSE))
    return(invisible(x))
  }
  cat(x$nfolds, "-fold cross-validation over ", length(x$lambda),
      " lambda values (", .enet_measure_name(x), ")\n", sep = "")
  if (!is.null(x$alpha.cv))
    cat("alpha chosen among ", paste(format(x$alpha.cv$alpha, trim = TRUE), collapse = ", "), "\n", sep = "")
  .enet_print_added(x)
  cat("\n")
  i <- x$index
  ch <- .enet_at_index(x)
  tab <- data.frame(Lambda = x$lambda[i], Index = unname(i),
                    Measure = ch$cvm, SE = ch$cvsd, Nonzero = x$df[i],
                    row.names = c("min", "1se"))
  if (isTRUE(x$relax)) tab <- cbind(Gamma = c(x$gamma.min, x$gamma.1se), tab)
  print(tab, digits = 4)
  invisible(x)
}

.enet_print_added <- function(x) {
  k <- length(x$expansion$i)
  if (!k) return(invisible())
  sq <- sum(x$expansion$i == x$expansion$j)
  cat(length(x$xnames), " predictors, with ",
      paste(c(if (sq) paste(sq, if (sq == 1L) "square" else "squares"),
              if (k > sq) paste(k - sq, if (k - sq == 1L) "interaction" else "interactions")),
            collapse = " and "), "\n", sep = "")
}

# The cross-validated value at the two chosen points.
.enet_at_index <- function(x) {
  if (!isTRUE(x$relax)) return(list(cvm = x$cvm[x$index], cvsd = x$cvsd[x$index]))
  at <- cbind(x$index, match(c(x$gamma.min, x$gamma.1se), x$relaxed$gamma))
  list(cvm = x$relaxed$cvm[at], cvsd = x$relaxed$cvsd[at])
}

#' Summarise an `enet` fit
#'
#' @param object An `"enet"` object.
#' @param ... Unused.
#' @return An object of class `"summary.enet"` holding the coefficients at
#'   `lambda.min` and `lambda.1se` (for several classes or responses, a list
#'   with one matrix for each) and the cross-validation summary.
#' @examples
#' set.seed(5)
#' x <- matrix(rnorm(100 * 4), 100, 4)
#' summary(enet(x, rbinom(100, 1, plogis(x[, 1])), seed = 1, nthreads = 1))
#' @export
summary.enet <- function(object, ...) {
  if (is.null(object$cvm))
    stop("enet: summary() needs a cross-validated fit; see print() and coef().", call. = FALSE)
  a <- .enet_coef_list(object, "lambda.min")
  b <- .enet_coef_list(object, "lambda.1se")
  cf <- Map(function(u, v) cbind(lambda.min = u[, 1L], lambda.1se = v[, 1L]), a, b)
  if (!is.list(object$beta)) cf <- cf[[1L]]
  ch <- .enet_at_index(object)
  dr <- object$dev.ratio[object$index]
  structure(list(call = object$call, alpha = object$alpha,
                 family = if (is.null(object$family)) "binomial" else object$family,
                 glm_family = object$glm_family, type.measure = object$type.measure,
                 nfolds = object$nfolds, nobs = object$nobs,
                 nlambda = length(object$lambda),
                 lambda.min = object$lambda.min,
                 lambda.1se = object$lambda.1se,
                 gamma = if (isTRUE(object$relax)) c(object$gamma.min, object$gamma.1se),
                 cvm = ch$cvm, cvsd = ch$cvsd,
                 dev.ratio = dr,
                 coefficients = cf),
            class = "summary.enet")
}

#' @rdname summary.enet
#' @param x A `"summary.enet"` object.
#' @export
print.summary.enet <- function(x, ...) {
  cat(.enet_title(x), ", ", x$nobs, " observations\n", sep = "")
  cat(x$nfolds, "-fold cross-validation over ", x$nlambda, " lambda values\n",
      sep = "")
  cvlab <- paste("CV", sub("binomial deviance", "deviance", .enet_measure_name(x), fixed = TRUE))
  lab <- c("lambda.min", "lambda.1se")
  for (i in 1:2)
    cat(sprintf("  %s = %.4g  (%s%s %.4g, SE %.4g, deviance explained %.3f)\n",
                lab[i], x[[lab[i]]],
                if (is.null(x$gamma)) "" else sprintf("gamma = %.4g, ", x$gamma[i]),
                cvlab, x$cvm[i], x$cvsd[i], x$dev.ratio[i]))
  show <- function(cf) {
    if (x$family == "cox") cf <- cf[-1L, , drop = FALSE]
    keep <- rowSums(cf != 0) > 0 | rownames(cf) == "(Intercept)"
    print(cf[keep, , drop = FALSE], digits = 4)
  }
  cat("\nNonzero coefficients:\n")
  if (is.list(x$coefficients)) {
    for (k in names(x$coefficients)) {
      cat("\n", k, ":\n", sep = "")
      show(x$coefficients[[k]])
    }
  } else {
    show(x$coefficients)
  }
  invisible(x)
}

#' Plot an `enet` fit
#'
#' The cross-validation curve, or the coefficients along the path.
#'
#' @param x An `"enet"` object.
#' @param which `"cv"`, the cross-validated measure with one standard error
#'   either way (the default for a cross-validated fit), or `"path"`, one line
#'   per coefficient. For a relaxed fit `"cv"` draws one curve per `gamma`.
#' @param xvar For the path: `"lambda"` (default), `"norm"` (the sum of the
#'   absolute coefficients) or `"dev"` (the fraction of deviance explained).
#' @param label Logical; name the coefficients that are largest at the end of
#'   the path.
#' @param response For several classes or responses, which one's coefficients
#'   to draw (name or number); by default all, one plot after the other.
#' @param ... Further graphical parameters.
#' @return `x`, invisibly.
#' @examples
#' fit <- lasso(mpg ~ ., data = mtcars, seed = 1, nthreads = 1)
#' plot(fit)
#' plot(fit, "path", label = TRUE)
#' @export
plot.enet <- function(x, which = c("cv", "path"), xvar = c("lambda", "norm", "dev"),
                      label = FALSE, response = NULL, ...) {
  which <- if (missing(which) && is.null(x$cvm)) "path" else match.arg(which)
  xvar <- match.arg(xvar)
  pal <- grDevices::hcl.colors(8L, "Dark 3")
  args <- list(...)
  draw <- function(f, defaults) do.call(f, utils::modifyList(defaults, args))
  at_l <- -log(pmax(x$lambda, min(c(x$lambda[x$lambda > 0], 1)) * 1e-3))
  if (which == "cv") {
    if (is.null(x$cvm)) stop("enet: the fit was not cross-validated.", call. = FALSE)
    draw(graphics::plot.default, list(
      x = at_l, y = x$cvm, type = "n", xlab = expression(-log(lambda)),
      ylab = .enet_measure_name(x),
      ylim = range(x$cvup, x$cvlo, if (isTRUE(x$relax)) x$relaxed$cvm, na.rm = TRUE)))
    if (isTRUE(x$relax)) {
      g <- x$relaxed$gamma
      cols <- rep_len(pal, length(g))
      for (k in seq_along(g)) graphics::lines(at_l, x$relaxed$cvm[, k], col = cols[k], lwd = 2)
      graphics::legend("topright", legend = paste("gamma =", g), col = cols, lwd = 2, bty = "n")
    } else {
      graphics::segments(at_l, x$cvlo, at_l, x$cvup, col = "grey70")
      graphics::points(at_l, x$cvm, pch = 20, col = pal[1L])
    }
    graphics::abline(v = at_l[x$index], lty = 3)
    ticks <- unique(round(seq(1, length(at_l), length.out = 8)))
    graphics::axis(3, at = at_l[ticks], labels = x$df[ticks], tick = FALSE, line = -0.5)
    return(invisible(x))
  }
  parts <- if (is.list(x$beta)) x$beta else list(x$beta)
  if (!is.null(response)) {
    if (!is.list(x$beta)) stop("enet: the fit has a single response.", call. = FALSE)
    parts <- parts[response]
    if (anyNA(names(parts))) stop("enet: no such class or response.", call. = FALSE)
  }
  for (k in seq_along(parts)) {
    b <- as.matrix(parts[[k]])
    b <- b[rowSums(b != 0) > 0, , drop = FALSE]
    if (!nrow(b)) {
      warning("enet: every coefficient is zero along the path; nothing to draw.", call. = FALSE)
      next
    }
    h <- switch(xvar, lambda = at_l, norm = colSums(abs(b)), dev = x$dev.ratio)
    draw(graphics::matplot, list(
      x = h, y = t(b), type = "l", lty = 1, col = pal,
      xlab = switch(xvar, lambda = expression(-log(lambda)), norm = "Sum of absolute coefficients",
                    dev = "Fraction of deviance explained"),
      ylab = "Coefficient", main = if (is.list(x$beta)) names(parts)[k] else ""))
    graphics::abline(h = 0, col = "grey80")
    if (label) {
      last <- b[, ncol(b)]
      top <- utils::head(order(-abs(last)), 10L)
      graphics::text(h[length(h)], last[top], rownames(b)[top], pos = 2, cex = 0.7)
    }
  }
  invisible(x)
}

#' Assess an `enet` fit on new data
#'
#' `enet_assess()` computes every measure that applies to the outcome,
#' `enet_confusion()` a table of predicted against true classes and
#' `enet_roc()` the points of the ROC curve.
#'
#' @param object An `"enet"` object.
#' @param newdata New predictors, as for [predict.enet()].
#' @param newy Their response, in the form `y` had for the fit.
#' @param weights Optional positive observation weights.
#' @param s,gamma,newoffset Passed to [predict.enet()].
#' @param strata For a stratified Cox model, the stratum of each new row.
#' @return `enet_assess()`: a data frame with one row per `s` and columns among
#'   `deviance`, `mse`, `mae`, `class` (misclassification error), `auc` and `C`
#'   (concordance). Definitions are those of `glmnet::assess.glmnet()`: means
#'   over the observations, the squared and absolute errors of a class
#'   prediction summed over the classes; the deviance of a Cox model is that of
#'   the partial likelihood of the new data. `enet_confusion()`: a table (a
#'   list of tables for several `s`). `enet_roc()`: a data frame with the
#'   columns `FPR`, `TPR` and `threshold` (a list for several `s`).
#' @examples
#' set.seed(6)
#' x <- matrix(rnorm(300 * 5), 300, 5)
#' y <- rbinom(300, 1, plogis(x[, 1]))
#' fit <- lasso(x[1:200, ], y[1:200], seed = 1, nthreads = 1)
#' enet_assess(fit, x[201:300, ], y[201:300])
#' enet_confusion(fit, x[201:300, ], y[201:300])
#' head(enet_roc(fit, x[201:300, ], y[201:300]))
#' @export
enet_assess <- function(object, newdata, newy, weights = NULL, s = NULL, gamma = NULL,
                        newoffset = NULL, strata = NULL) {
  new <- .enet_new_response(object, newy, weights)
  eta <- predict(object, newdata, s = s, type = "link", gamma = gamma, newoffset = newoffset)
  n <- length(new$w)
  K <- if (is.list(object$beta)) length(object$beta) else 1L
  if (length(eta) %% (n * K) != 0L || (if (is.null(dim(eta))) length(eta) else nrow(eta)) != n)
    stop("enet: newdata and newy differ in length.", call. = FALSE)
  if (anyNA(eta)) stop("enet: newdata has missing values that cannot be imputed.", call. = FALSE)
  ctl <- list(family = unname(.enet_families[object$family]), nresp = K)
  if (object$family == "cox") {
    if (!is.null(strata)) new$strata <- as.integer(as.factor(strata))
    ctl <- c(ctl, .enet_cox_ctl(new, object$settings$efron))
  }
  if (object$family == "glm") ctl <- c(ctl, new$glm)
  m <- enet_measure_cpp(as.double(eta), new$y, new$w, ctl)
  colnames(m) <- names(.enet_measures)
  if (object$family %in% c("gaussian", "mgaussian")) m[, "deviance"] <- NA
  m <- as.data.frame(m[, colSums(!is.na(m)) > 0, drop = FALSE])
  rownames(m) <- .enet_resolve(object, s, gamma)$names
  m
}

#' @rdname enet_assess
#' @export
enet_confusion <- function(object, newdata, newy, weights = NULL, s = NULL, gamma = NULL,
                           newoffset = NULL) {
  if (!object$family %in% c("binomial", "multinomial"))
    stop("enet_confusion: the fit must be binomial or multinomial.", call. = FALSE)
  cls <- predict(object, newdata, s = s, type = "class", gamma = gamma, newoffset = newoffset)
  new <- .enet_new_response(object, newy, weights)
  lv <- if (is.null(object$y.levels)) c("0", "1") else object$y.levels
  prob <- if (is.matrix(new$y)) new$y else cbind(1 - new$y, new$y)
  one <- function(p) {
    p <- factor(as.character(p), levels = lv)
    out <- vapply(seq_along(lv), function(k)
      vapply(lv, function(l) sum(new$w[p %in% l] * prob[p %in% l, k]), numeric(1L)),
      numeric(length(lv)))
    as.table(structure(out, dimnames = list(Predicted = lv, True = lv)))
  }
  if (is.matrix(cls)) lapply(stats::setNames(seq_len(ncol(cls)), colnames(cls)), function(j) one(cls[, j]))
  else one(cls)
}

#' @rdname enet_assess
#' @export
enet_roc <- function(object, newdata, newy, weights = NULL, s = NULL, gamma = NULL,
                     newoffset = NULL) {
  if (object$family != "binomial")
    stop("enet_roc: the fit must be binomial.", call. = FALSE)
  p <- predict(object, newdata, s = s, type = "response", gamma = gamma, newoffset = newoffset)
  new <- .enet_new_response(object, newy, weights)
  one <- function(p) {
    o <- order(p, decreasing = TRUE)
    last <- c(diff(p[o]) != 0, TRUE)
    pos <- cumsum((new$w * new$y)[o])
    neg <- cumsum((new$w * (1 - new$y))[o])
    data.frame(FPR = (neg / neg[length(neg)])[last], TPR = (pos / pos[length(pos)])[last],
               threshold = unname(p[o][last]))
  }
  if (is.matrix(p)) lapply(stats::setNames(seq_len(ncol(p)), colnames(p)), function(j) one(p[, j]))
  else one(p)
}

# A new response in the coding of the fit.
.enet_new_response <- function(object, y, weights) {
  if (is.data.frame(y)) y <- as.matrix(y)
  n <- if (is.matrix(y)) nrow(y) else length(y)
  w <- .enet_weights(weights, n)
  if (object$family %in% c("binomial", "multinomial") && !is.matrix(y) && !is.null(object$y.levels)) {
    code <- match(as.character(y), object$y.levels)
    if (anyNA(code)) stop("enet: newy has a class the fit does not.", call. = FALSE)
    y <- if (object$family == "binomial") code - 1 else diag(length(object$y.levels))[code, , drop = FALSE]
  }
  if (object$family == "multinomial" && ncol(y) != length(object$y.levels))
    stop("enet: newy must have one column per class.", call. = FALSE)
  .enet_response(y, if (is.null(object$glm_family)) object$family else object$glm_family, n, w)
}
