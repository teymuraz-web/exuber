radf_wb_lag_select <- function(
    data,
    max_lag = 10L,
    nboot = 500L,
    alpha = 0.05,
    threshold = 0.60,
    seed = NULL
) {
  y <- parse_data(data)
  assert_na(y)

  if (ncol(y) != 1L) {
    stop(
      "`radf_wb_lag_select()` currently supports one series.",
      call. = FALSE
    )
  }

  assert_positive_int(max_lag, FALSE)
  assert_positive_int(nboot, greater_than = 2)

  if (length(alpha) != 1L ||
      !is.numeric(alpha) ||
      is.na(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop("`alpha` must be between 0 and 1.", call. = FALSE)
  }

  if (length(threshold) != 1L ||
      !is.numeric(threshold) ||
      is.na(threshold) ||
      threshold < 0 ||
      threshold > 1) {
    stop("`threshold` must be between 0 and 1.", call. = FALSE)
  }

  x <- y[, 1L, drop = TRUE]
  candidate_lags <- seq_len(max_lag)

  selected <- matrix(
    FALSE,
    nrow = nboot,
    ncol = max_lag,
    dimnames = list(
      paste0("boot_", seq_len(nboot)),
      paste0("lag_", candidate_lags)
    )
  )

  set_rng(seed)

  for (b in seq_len(nboot)) {
    ystar <- radf_wb_dgp_ps(
      y = x,
      adflag = max_lag,
      type = "fixed"
    )

    retained <- backward_lag_select(
      y = ystar,
      max_lag = max_lag,
      alpha = alpha
    )

    if (length(retained) > 0L) {
      selected[b, retained] <- TRUE
    }
  }

  inclusion_frequency <- colMeans(selected)

  selected_lags <- candidate_lags[
    inclusion_frequency >= threshold
  ]

  frequencies <- data.frame(
    lag = candidate_lags,
    inclusion_frequency = unname(inclusion_frequency),
    selected = candidate_lags %in% selected_lags
  )

  ## ------------------------------------------------------------
  ## Joint bootstrap lag states
  ## ------------------------------------------------------------

  state_labels <- apply(
    selected,
    1L,
    function(x) {

      lags <- which(x)

      if (length(lags) == 0L) {
        "none"
      } else {
        paste(
          lags,
          collapse = ","
        )
      }
    }
  )

  bootstrap_states <- data.frame(
    bootstrap_id = seq_len(nboot),
    state = state_labels,
    model_size = rowSums(selected),
    stringsAsFactors = FALSE
  )

  state_counts <- sort(
    table(state_labels),
    decreasing = TRUE
  )

  state_frequencies <- data.frame(
    state = names(state_counts),
    count = as.integer(state_counts),
    probability = as.numeric(state_counts) / nboot,
    stringsAsFactors = FALSE
  )

  state_frequencies$cumulative_probability <-
    cumsum(state_frequencies$probability)

  structure(
    list(
      frequencies = frequencies,
      selected_lags = selected_lags,

      ## Existing bootstrap selection matrix
      selection_matrix = selected,

      ## New joint-state outputs
      bootstrap_states = bootstrap_states,
      state_frequencies = state_frequencies,

      max_lag = max_lag,
      nboot = nboot,
      alpha = alpha,
      threshold = threshold,
      seed = seed
    ),
    class = "radf_wb_lag_select"
  )
}

