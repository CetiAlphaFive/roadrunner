## Random forests: ported from the frf package's R/probability.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 20.1: probability = TRUE (a factor y) and the class-specific min.node.size.
## min.node.size arrives resolved to the classification / regression default when it was
## NULL (mns_null); probability forests default to 10 instead.  Returns the flag, the
## min.node.size to store, and the engine's class vector (NULL for a scalar).
check_probability <- function(probability, classification, min.node.size, K, mns_null) {
  if (!is.logical(probability) || length(probability) != 1L || is.na(probability))
    stop("frf: 'probability' must be TRUE or FALSE", call. = FALSE)
  if (probability && !classification)
    stop("frf: probability = TRUE needs a factor, character or logical response",
         call. = FALSE)
  if (probability && mns_null) min.node.size <- 10L
  mnc <- NULL
  if (length(min.node.size) != 1L) {
    if (!classification)
      stop("frf: a vector 'min.node.size' is only valid for classification",
           call. = FALSE)
    if (!is.numeric(min.node.size) || length(min.node.size) != K ||
        any(!is.finite(min.node.size)) || any(min.node.size != round(min.node.size)) ||
        any(min.node.size < 0) || any(min.node.size > .Machine$integer.max))
      stop("frf: a vector 'min.node.size' needs one whole number >= 0 per class (", K,
           " values)", call. = FALSE)
    min.node.size <- as.integer(min.node.size)
    mnc <- as.double(min.node.size)
  } else {
    min.node.size <- check_count(min.node.size, "min.node.size", min = 0)
  }
  list(probability = as.vector(probability), min.node.size = min.node.size, mnc = mnc)
}
