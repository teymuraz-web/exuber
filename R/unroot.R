# Construct the unit-root-null differenced regression used by bootstrap DGP and
# backward selection. The matrix contains dy, an explicit constant, and only
# the requested `dy_lags<lag>` columns. Embedding is governed by the maximum
# requested lag; no lag selection occurs here.
unroot_adf_null <- function(x, lag = 0L, lagset = NULL) {
  lagset <- normalize_lagset(
    lag = lag,
    lagset = lagset
  )

  maxlag <- if (length(lagset) == 0L) {
    0L
  } else {
    max(lagset)
  }

  dx_all <- embed(diff(x), maxlag + 1L)
  dy <- dx_all[, 1]

  if (length(lagset) == 0L) {
    yxmat <- cbind(
      dy = dy,
      ct = 1
    )
  } else {
    dx_lags <- dx_all[
      ,
      lagset + 1L,
      drop = FALSE
    ]

    yxmat <- cbind(
      dy = dy,
      ct = 1,
      dx_lags
    )

    colnames(yxmat) <- c(
      "dy",
      "ct",
      paste0("dy_lags", lagset)
    )
  }

  yxmat
}


# Construct the ADF differenced regression used by lag-criterion helpers. The
# matrix contains dy, an explicit constant, the lagged level y, and only the
# requested `dy_lags<lag>` columns. It shares normalization and maximum-lag
# alignment with the null design and performs no lag selection.
unroot_adf <- function(x, lag = 0L, lagset = NULL) {
  lagset <- normalize_lagset(
    lag = lag,
    lagset = lagset
  )

  maxlag <- if (length(lagset) == 0L) {
    0L
  } else {
    max(lagset)
  }

  x_embed <- embed(x, maxlag + 2L)
  x_lag <- x_embed[, 2]

  dx_all <- embed(diff(x), maxlag + 1L)
  dy <- dx_all[, 1]

  if (length(lagset) == 0L) {
    yxmat <- cbind(
      dy = dy,
      ct = 1,
      y = x_lag
    )
  } else {
    dx_lags <- dx_all[
      ,
      lagset + 1L,
      drop = FALSE
    ]

    yxmat <- cbind(
      dy = dy,
      ct = 1,
      y = x_lag,
      dx_lags
    )

    colnames(yxmat) <- c(
      "dy",
      "ct",
      "y",
      paste0("dy_lags", lagset)
    )
  }

  yxmat
}

#' @importFrom stats embed
unroot <- function(x, lag = 0) {
  build_design_matrix(x, lag = lag)
}

