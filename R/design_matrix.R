build_design_matrix <- function(x,
                                lag = 0L,
                                lagset = NULL) {

  # Current behaviour: contiguous lags
  if (is.null(lagset)) {

    if (lag == 0L) {

      x_embed <- embed(x, 2)

      yxmat <- cbind(
        x_lev = x_embed[, 1],
        x_lag = x_embed[, 2]
      )

      return(yxmat)
    }

    x_embed <- embed(x, lag + 2)
    dx_embed <- embed(diff(x), lag + 1)[, -1, drop = FALSE]

    yxmat <- cbind(
      x_lev = x_embed[, 1],
      ct = 1,
      x_lag = x_embed[, 2],
      dx_embed
    )

    colnames(yxmat) <-
      c("x_lev",
        "ct",
        "x_lag",
        paste0("dx_embed", seq_len(lag)))

    return(yxmat)
  }

  stop("lagset support not implemented yet.")
}
