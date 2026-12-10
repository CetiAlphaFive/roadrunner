## Random forests: ported from the frf package's R/clsamp.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 31: ranger's class-wise sample.fraction and min.bucket.  Reached only when
## length(sample.fraction) > 1 or length(min.bucket) > 1, so the default call pays nothing.

## 31.1: returns list(n_sample, opts = list(cls_ns)) (level order)
clsamp_fraction <- function(sf, classification, K, lev, y_engine, n, replace, a) {
  if (!classification)
    stop("frf: a class-wise 'sample.fraction' is only for classification and probability ",
         "forests", call. = FALSE)
  if (!is.numeric(sf) || anyNA(sf) || any(sf < 0) || any(sf > 1) || !(sum(sf) > 0))
    stop("frf: a class-wise 'sample.fraction' needs values in [0, 1] with a positive sum",
         call. = FALSE)
  if (length(sf) != K)
    stop("frf: a class-wise 'sample.fraction' needs one value per class (expecting ", K,
         " values, provided ", length(sf), ")", call. = FALSE)
  for (nm in c("case.weights", "inbag", "sample.weights", "clusters"))
    if (!is.null(a[[nm]]))
      stop("frf: a class-wise 'sample.fraction' cannot be combined with '", nm, "'",
           call. = FALSE)
  if (!identical(a$ci.group.size, 1) && !identical(a$ci.group.size, 1L))
    stop("frf: a class-wise 'sample.fraction' cannot be combined with ci.group.size > 1",
         call. = FALSE)
  if (!identical(a$tune.parameters, "none"))
    stop("frf: a class-wise 'sample.fraction' cannot be combined with tune.parameters",
         call. = FALSE)
  Nk <- tabulate(y_engine + 1L, K)
  req <- sf * n
  if (!replace && any(req > Nk)) {  # ranger's unrounded test and message
    k <- which(req > Nk)[1L]
    stop("frf: not enough samples in class ", lev[k], "; available: ", Nk[k],
         ", requested: ", req[k], call. = FALSE)
  }
  if (replace && any(sf > 0 & Nk == 0))
    stop("frf: a class-wise 'sample.fraction' is positive for class ",
         lev[which(sf > 0 & Nk == 0)[1L]], ", which has no observations", call. = FALSE)
  ns <- round(req)
  if (sum(ns) < 1)
    stop("frf: the class-wise 'sample.fraction' draws no observation", call. = FALSE)
  if (sum(ns) > .Machine$integer.max)
    stop("frf: 'sample.fraction' is too large", call. = FALSE)
  list(n_sample = sum(ns), opts = list(cls_ns = as.integer(ns)))
}

## 31.2: returns the opts entry (level order)
clsamp_bucket <- function(mb, classification, K, et, a) {
  if (!classification)
    stop("frf: a class-wise 'min.bucket' is only for classification and probability forests",
         call. = FALSE)
  if (!is.numeric(mb) || anyNA(mb) || any(!is.finite(mb)) || any(mb < 0) ||
      any(mb != round(mb)) || any(mb > .Machine$integer.max))
    stop("frf: a class-wise 'min.bucket' needs whole numbers >= 0", call. = FALSE)
  if (length(mb) != K)
    stop("frf: a class-wise 'min.bucket' needs one value per class (expecting ", K,
         " values, provided ", length(mb), ")", call. = FALSE)
  if (!is.null(a$sample.weights))
    stop("frf: a class-wise 'min.bucket' cannot be combined with 'sample.weights'",
         call. = FALSE)
  if (isTRUE(et$et) || identical(et$rule, "hellinger"))
    stop("frf: a class-wise 'min.bucket' is not supported with splitrule \"", et$rule, "\"",
         call. = FALSE)
  if (!identical(a$tune.parameters, "none"))
    stop("frf: a class-wise 'min.bucket' cannot be combined with tune.parameters",
         call. = FALSE)
  list(mbc = as.double(mb))
}
