# Internal bootstrap-stability selector for sparse augmentation lags.
#
# This is deliberately not exported and is not a stable user API. It accepts
# one series, generates `nboot` Phillips-Shi wild-bootstrap paths after
# `set_rng(seed)`, and applies backward F-test elimination over candidate lags
# 1:`max_lag`. Marginal inclusion frequencies are the column means of the
# logical selection matrix; `selected_lags` contains candidates whose frequency
# is greater than or equal to `threshold`.
#
# Joint bootstrap states are retained separately from the marginal selection:
# each draw is labelled "none" or by comma-separated lag numbers, and
# `state_frequencies` reports their counts, probabilities, and cumulative
# probabilities. An empty selected set is returned as `integer(0)`. Supplying
# the same explicit seed supports reproducible selection results under the same
# execution configuration.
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

