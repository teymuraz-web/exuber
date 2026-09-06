# Normalize the two lag-specification interfaces used by sparse regressions.
# `lag = p` expands to the contiguous set 1:p. A supplied `lagset` is an
# explicit included-lag set: it is validated, converted to integer, sorted, and
# deduplicated. Empty specifications return `integer(0)`. A nonzero `lag` and a
# supplied `lagset` are mutually exclusive. This helper defines input semantics
# only; it performs no model or lag selection.
normalize_lagset <- function(lag = 0L, lagset = NULL) {
  if (!is.null(lagset)) {
    if (!is.numeric(lagset) || anyNA(lagset)) {
      stop("`lagset` must be a numeric vector without missing values.")
    }

    if (any(lagset != as.integer(lagset))) {
      stop("`lagset` must contain integers.")
    }

    lagset <- sort(unique(as.integer(lagset)))

    if (length(lagset) == 0L) {
      return(integer(0))
    }

    if (any(lagset < 1L)) {
      stop("`lagset` must contain positive integers.")
    }

    if (!identical(as.integer(lag), 0L)) {
      stop("Supply either `lag` or `lagset`, not both.")
    }

    return(lagset)
  }

  assert_positive_int(lag, strictly = FALSE)

  lag <- as.integer(lag)

  if (lag == 0L) {
    return(integer(0))
  }

  seq_len(lag)
}
