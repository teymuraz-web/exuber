# Internal backward-elimination step used by the bootstrap lag selector.
# It starts from the contiguous candidate set 1:`max_lag`, constructs the
# unit-root-null design, removes the explicit constant because lm() supplies an
# intercept, and repeatedly drops the term with the largest F-test p-value
# above `alpha`. Non-estimable terms are candidates for removal. The return is
# the sorted, unique integer vector of retained differenced lags; this function
# neither computes RADF/BSADF statistics nor applies the bootstrap-frequency
# threshold.
backward_lag_select <- function(
    y,
    max_lag,
    alpha = 0.05
) {
  y <- as.numeric(y)

  assert_positive_int(max_lag, FALSE)

  if (length(alpha) != 1L ||
      !is.numeric(alpha) ||
      is.na(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {
    stop(
      "`alpha` must be one number between 0 and 1.",
      call. = FALSE
    )
  }

  if (length(y) <= max_lag + 2L) {
    stop(
      "The series is too short for the requested maximum lag.",
      call. = FALSE
    )
  }

  design <- as.data.frame(
    unroot_adf_null(
      y,
      lag = max_lag
    )
  )

  # lm() supplies its own intercept, so remove the explicit constant.
  if ("ct" %in% names(design)) {
    design$ct <- NULL
  }

  fit <- stats::lm(
    dy ~ .,
    data = design
  )



  repeat {
    current_terms <- attr(
      stats::terms(fit),
      "term.labels"
    )

    # The model is already intercept-only.
    if (length(current_terms) == 0L) {
      break
    }

    drop_table <- tryCatch(
      stats::drop1(fit, test = "F"),
      error = function(e) NULL
    )

    if (is.null(drop_table) ||
        !"Pr(>F)" %in% colnames(drop_table)) {
      break
    }

    available_terms <- intersect(
      current_terms,
      rownames(drop_table)
    )

    if (length(available_terms) == 0L) {
      break
    }

    p_values <- as.numeric(
      drop_table[
        available_terms,
        "Pr(>F)",
        drop = TRUE
      ]
    )

    # Treat non-estimable terms as candidates for removal.
    p_values[is.na(p_values)] <- 1

    largest_p <- max(p_values)

    if (!is.finite(largest_p) || largest_p <= alpha) {
      break
    }

    term_to_remove <- available_terms[
      which.max(p_values)
    ]

    remaining_terms <- setdiff(
      current_terms,
      term_to_remove
    )

    new_formula <- if (length(remaining_terms) == 0L) {
      dy ~ 1
    } else {
      stats::reformulate(
        termlabels = remaining_terms,
        response = "dy"
      )
    }

    fit <- tryCatch(
      stats::lm(
        formula = new_formula,
        data = design
      ),
      error = function(e) {
        stop(
          "Backward elimination failed while removing `",
          term_to_remove,
          "`: ",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }
  retained_terms <- attr(
    stats::terms(fit),
    "term.labels"
  )

  retained_lags <- as.integer(
    sub(
      "^dy_lags",
      "",
      retained_terms[
        grepl("^dy_lags[0-9]+$", retained_terms)
      ]
    )
  )

  sort(unique(retained_lags))
}
