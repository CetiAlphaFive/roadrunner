## Random forests: ported from the frf package's R/splitrules.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 30: ranger's maxstat, beta, hellinger and poisson split rules.

rule_codes <- c(maxstat = 1L, beta = 2L, hellinger = 3L, poisson = 4L)

## SPEC 30.1: minprop and poisson.tau (checked when given, or under their rule); returns
## the maxstat significance threshold (alpha, 0.5 when not given), or NULL for other rules.
check_rule_opts <- function(splitrule, alpha, alpha_missing, minprop, poisson.tau,
                            check_all) {
  if (check_all || identical(splitrule, "maxstat"))
    if (!is.numeric(minprop) || length(minprop) != 1L || !is.finite(minprop) ||
        minprop < 0 || minprop > 0.5)
      stop("frf: 'minprop' must be a number in [0, 0.5]", call. = FALSE)
  if (check_all || identical(splitrule, "poisson"))
    if (!is.numeric(poisson.tau) || length(poisson.tau) != 1L || !is.finite(poisson.tau) ||
        poisson.tau <= 0)
      stop("frf: 'poisson.tau' must be a positive number", call. = FALSE)
  if (!identical(splitrule, "maxstat")) return(NULL)
  if (alpha_missing) return(0.5)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
    stop("frf: 'alpha' must be a number in [0, 1] with splitrule = \"maxstat\"", call. = FALSE)
  as.double(alpha)
}

## SPEC 30.1: the rule's errors, given the prepared data; returns the engine options.
frf_rule_check <- function(rule, classification, K, y, xm, fac_k, a) {
  r <- paste0("splitrule \"", rule, "\"")
  if (rule == "hellinger") {
    if (!classification || K != 2L)
      stop("frf: ", r, " is only implemented for binary classification", call. = FALSE)
  } else if (classification) {
    stop("frf: ", r, " is for regression", call. = FALSE)
  }
  if (rule == "beta" && (min(y) < 0 || max(y) > 1))
    stop("frf: ", r, " needs y in [0, 1]", call. = FALSE)
  if (rule == "poisson" && (min(y) < 0 || sum(y) <= 0))
    stop("frf: ", r, " needs y >= 0 and sum(y) > 0", call. = FALSE)
  if (anyNA(xm))
    stop("frf: ", r, " does not support missing values; use na.action = \"na.omit\"",
         call. = FALSE)
  if (rule != "hellinger" && any(fac_k >= 0L))
    stop("frf: unordered factor splitting is not implemented for ", r,
         "; use respect.unordered.factors = \"ignore\"", call. = FALSE)
  bad <- character(0)
  if (!is.null(a$sample.weights)) bad <- c(bad, "sample.weights")
  if (!is.null(a$class.weights)) bad <- c(bad, "class.weights")
  if (!identical(as.numeric(a$imbalance.penalty), 0)) bad <- c(bad, "imbalance.penalty")
  if (!identical(a$tune.parameters, "none")) bad <- c(bad, "tune.parameters")
  if (!all(a$regularization.factor == 1)) bad <- c(bad, "regularization.factor")
  if (rule == "poisson" && isTRUE(a$honesty)) bad <- c(bad, "honesty")
  if (length(bad))
    stop("frf: '", bad[1L], "' is not supported with ", r, call. = FALSE)
  list(split_rule = rule_codes[[rule]], ms_alpha = as.double(a$ms_alpha),
       minprop = as.double(a$minprop), poisson_tau = as.double(a$poisson.tau))
}

## SPEC 30.1 for a survival response: only maxstat (rule code 4).
surv_rule_check <- function(xm, fac_k, regularization.factor = 1) {
  if (!all(regularization.factor == 1))
    stop("frf: 'regularization.factor' is not supported with splitrule \"maxstat\"",
         call. = FALSE)
  if (anyNA(xm))
    stop("frf: splitrule \"maxstat\" does not support missing values; ",
         "use na.action = \"na.omit\"", call. = FALSE)
  if (any(fac_k >= 0L))
    stop("frf: unordered factor splitting is not implemented for splitrule \"maxstat\"; ",
         "use respect.unordered.factors = \"ignore\"", call. = FALSE)
}
