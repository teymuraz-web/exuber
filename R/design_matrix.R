# Construct the recursive ADF regression matrix for a requested lag design.
# This helper does not select lags. For a nonempty explicit set it embeds to
# `max(lagset)`, so the maximum lag determines leading row loss, then retains
# only the requested differenced-lag columns as `dx_embed<lag>`. The augmented
# column order is x_lev, ct, x_lag, followed by the selected differences.
build_design_matrix <- function(x,
                                lag = 0L,
                                lagset = NULL) {

  # Convert either interface to an explicit lag vector.
  lagset <- normalize_lagset(
    lag = lag,
    lagset = lagset
  )

  # No augmentation lags.
  if (length(lagset) == 0L) {
    x_embed <- embed(x, 2)

    yxmat <- cbind(
      x_lev = x_embed[, 1],
      x_lag = x_embed[, 2]
    )

    return(yxmat)
  }

  maxlag <- max(lagset)

  x_embed <- embed(x, maxlag + 2L)
  dx_all <- embed(diff(x), maxlag + 1L)

  dx_selected <- dx_all[
    ,
    lagset + 1L,
    drop = FALSE
  ]

  yxmat <- cbind(
    x_lev = x_embed[, 1],
    ct = 1,
    x_lag = x_embed[, 2],
    dx_selected
  )

  colnames(yxmat) <- c(
    "x_lev",
    "ct",
    "x_lag",
    paste0("dx_embed", lagset)
  )

  yxmat
}






