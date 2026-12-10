## Random forests: ported from the frf package's R/extratrees.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 17: splitrule and num.random.splits.  NULL, "variance" (regression) and "gini"
## (classification) are section 5's search; "extratrees" is SPEC 17.  num.random.splits is
## always checked (an integer >= 1) and silently ignored without extratrees.  Not with
## sample.weights (SPEC 16) in v0.6.  Returns the resolved rule, the engine flag and r.
check_splitrule <- function(splitrule, num.random.splits, classification,
                            sample.weights = NULL) {
  ## the defaults, cheaply (tiny fits call this once each)
  if (is.null(splitrule) && identical(num.random.splits, 1))
    return(if (classification) et_default_cls else et_default_reg)
  r <- check_count(num.random.splits, "num.random.splits", min = 1)
  rules <- c("variance", "gini", "extratrees", names(rule_codes))  # SPEC 30
  if (!is.null(splitrule) &&
      (!is.character(splitrule) || length(splitrule) != 1L || !(splitrule %in% rules)))
    stop("frf: 'splitrule' must be NULL, \"variance\", \"gini\", \"extratrees\", ",
         "\"maxstat\", \"beta\", \"hellinger\" or \"poisson\"", call. = FALSE)
  if (!is.null(splitrule) && splitrule %in% names(rule_codes))  # SPEC 30 (checked later)
    return(list(rule = splitrule, et = FALSE, r = r, code = rule_codes[[splitrule]]))
  if (identical(splitrule, "gini") && !classification)
    stop("frf: splitrule = \"gini\" is for classification", call. = FALSE)
  if (identical(splitrule, "variance") && classification)
    stop("frf: splitrule = \"variance\" is for regression", call. = FALSE)
  et <- identical(splitrule, "extratrees")
  if (et && !is.null(sample.weights))
    stop("frf: splitrule = \"extratrees\" does not support 'sample.weights'", call. = FALSE)
  rule <- if (et) "extratrees" else if (classification) "gini" else "variance"
  list(rule = rule, et = et, r = r)
}

et_default_reg <- list(rule = "variance", et = FALSE, r = 1L)
et_default_cls <- list(rule = "gini", et = FALSE, r = 1L)

## SPEC 17.3 debug export: one data.frame per grown node (NULL where nothing was searched),
## one row per candidate; et_bits is a list column.
et_frames <- function(et) {
  lapply(et, function(e) {
    if (is.null(e)) return(NULL)
    bits <- e$et_bits
    e$et_bits <- NULL
    df <- structure(e, class = "data.frame", row.names = .set_row_names(length(e$et_var)))
    df$et_bits <- bits
    df[c("et_var", "et_draw", "et_value", "et_na_left", "et_bits", "et_decrease",
         "et_decrease_pen")]
  })
}
