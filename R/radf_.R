#' Recursive Augmented Dickey-Fuller Test
#'
#' \code{radf} returns the recursive univariate and panel Augmented Dickey-Fuller test statistics.
#'
#' @param data A univariate or multivariate numeric time series object, a numeric
#' vector or matrix, or a data.frame. The object should not have any NA values.
#' @param minw A positive integer. The minimum window size (default =
#' \eqn{(0.01 + 1.8/\sqrt(T))T}{(0.01 + 1.8 / \sqrtT)T}, where T denotes the sample size).
#' @param lag A non-negative integer. The conventional contiguous lag order of
#'   the Augmented Dickey-Fuller regression (default = 0L). For example,
#'   `lag = 3L` includes differenced lags 1, 2, and 3.
#' @param lagset An optional numeric vector of positive integer-valued lags to
#'   include explicitly. For example, `lagset = 3L` includes only differenced
#'   lag 3, `lagset = 1:3` includes lags 1, 2, and 3, and
#'   `lagset = c(1L, 4L)` includes only lags 1 and 4. Values are sorted and
#'   deduplicated. An empty vector requests no augmentation lags. Supply either
#'   a nonzero `lag` or `lagset`, not both.
#'
#' @details The \code{radf()} function is vectorized, i.e., it can handle multiple series
#' at once, to improve efficiency. This property also enables the computation of panel
#' statistics internally as a by-product of the univariate estimations with minimal
#' additional cost incurred.
#'
#' `lag` and `lagset` are two interfaces to the same regression design. A
#' contiguous specification such as `lag = 3L` is equivalent to
#' `lagset = 1:3`; a sparse specification such as `lagset = c(1L, 4L)` is not
#' a maximum lag order and does not include lags 2 or 3. `lagset` must be
#' numeric, integer-valued, positive, and free of missing values.
#'
#' When `minw` is omitted, the general [psy_minw()] rule is used. A nonempty
#' sparse specification additionally loses leading observations according to
#' `max(lagset)` when the regression matrix is embedded. Consequently, a short
#' sample or a high maximum sparse lag may leave too few observations for a
#' feasible recursive regression even when the general minimum-window rule has
#' been applied.
#'
#' @return A list that contains the unit root test statistics (sequence):
#'   \item{adf}{Augmented Dickey-Fuller}
#'   \item{badf}{Backward Augmented Dickey-Fuller}
#'   \item{sadf}{Supremum Augmented Dickey-Fuller}
#'   \item{bsadf}{Backward Supremum Augmented Dickey-Fuller}
#'   \item{gsadf}{Generalized Supremum Augmented Dickey-Fuller}
#'   \item{bsadf_panel}{Panel Backward Supremum Augmented Dickey-Fuller}
#'   \item{gsadf_panel}{Panel Generalized Supremum Augmented Dickey-Fuller}
#'
#' And attributes:
#'   \item{mat}{The matrix used in the estimation.}
#'   \item{index}{The index parsed from the dataset.}
#'   \item{lag}{Zero for an unaugmented fit or the maximum included lag.}
#'   \item{lagset}{The exact sorted, unique integer lags included in the
#'     estimation. This is an empty integer vector for an unaugmented fit.}
#'   \item{n}{The number of rows.}
#'   \item{minw}{The minimum window used in the estimation.}
#'   \item{series_names}{The series names.}
#'
#' @references Phillips, P. C. B., Wu, Y., & Yu, J. (2011). Explosive Behavior
#' in The 1990s Nasdaq: When Did Exuberance Escalate Asset Values? International
#' Economic Review, 52(1), 201-226.
#'
#' @references Phillips, P. C. B., Shi, S., & Yu, J. (2015). Testing for
#' Multiple Bubbles: Historical Episodes of Exuberance and Collapse in the
#' S&P 500. International Economic Review, 56(4), 1043-1078.
#'
#' @references Pavlidis, E., Yusupova, A., Paya, I., Peel, D., Martínez-García,
#' E., Mack, A., & Grossman, V. (2016). Episodes of exuberance in housing markets:
#' in search of the smoking gun. The Journal of Real Estate Finance and Economics,
#' 53(4), 419-449.
#'
#' @export
#'
#' @examples
#' \donttest{
#' # We will use simulated data that are stored as data
#' sim_data
#'
#' rsim <- radf(sim_data)
#'
#' str(rsim)
#'
#' # We would also use data that contain a Date column
#' sim_data_wdate
#'
#' rsim_wdate <- radf(sim_data_wdate)
#'
#' tidy(rsim_wdate)
#'
#' augment(rsim_wdate)
#'
#' tidy(rsim_wdate, panel = TRUE)
#'
#' head(index(rsim_wdate))
#'
#' # For lag = 1 and minimum window = 20
#' rsim_20 <- radf(sim_data, minw = 20, lag = 1)
#'
#' # Include only differenced lags 1 and 4
#' rsim_sparse <- radf(sim_data, lagset = c(1L, 4L))
#' attr(rsim_sparse, "lagset")
#'
#' # A contiguous order can also be written as an explicit lag set
#' rsim_lag2 <- radf(sim_data, lag = 2L)
#' rsim_set2 <- radf(sim_data, lagset = 1:2)
#' all.equal(rsim_lag2$bsadf, rsim_set2$bsadf)
#' }
#######################################################
radf <- function(data,
                 minw = NULL,
                 lag = 0L,
                 lagset = NULL) {
  x <- parse_data(data)
  minw <- minw %||% psy_minw(data)
  nc <- ncol(x)

  assert_na(x)
  assert_positive_int(minw, greater_than = 2)

  # Convert both APIs to one internal explicit lag vector:
  # lag = 2          -> c(1L, 2L)
  # lagset = c(1, 4) -> c(1L, 4L)
  effective_lagset <- normalize_lagset(
    lag = lag,
    lagset = lagset
  )

  maxlag <- if (length(effective_lagset) == 0L) {
    0L
  } else {
    max(effective_lagset)
  }

  # rls_gsadf only uses this argument to choose between its
  # unaugmented and augmented regression implementations.
  augmented <- as.integer(length(effective_lagset) > 0L)

  pointer <- nrow(x) - minw - maxlag
  snames <- colnames(x)

  adf <- sadf <- gsadf <-
    drop(matrix(0, 1, nc, dimnames = list(NULL, snames)))

  badf <- bsadf <-
    matrix(0, pointer, nc, dimnames = list(NULL, snames))

  for (i in seq_len(nc)) {
    yxmat <- build_design_matrix(
      x[, i],
      lagset = effective_lagset
    )

    results <- rls_gsadf(
      yxmat,
      min_win = minw,
      lag = augmented
    )

    badf[, i] <- results[seq_len(pointer)]
    adf[i] <- results[pointer + 1L]
    sadf[i] <- results[pointer + 2L]
    gsadf[i] <- results[pointer + 3L]
    bsadf[, i] <- results[
      seq.int(pointer + 4L, length(results))
    ]
  }

  bsadf_panel <- apply(bsadf, 1, mean)
  gsadf_panel <- max(bsadf_panel)

  list(
    adf = adf,
    badf = badf,
    sadf = sadf,
    bsadf = bsadf,
    gsadf = gsadf,
    bsadf_panel = bsadf_panel,
    gsadf_panel = gsadf_panel
  ) %>%
    add_attr(
      mat = x,
      index = index(x),
      series_names = snames,
      minw = minw,
      lag = maxlag,
      lagset = effective_lagset,
      n = nrow(x)
    ) %>%
    add_class("radf_obj")
}



###############################################################


#' @export
print.radf_obj <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat_line()
  cat_rule(
    left = glue("radf (minw = {get_minw(x)}, lag = {get_lag(x)})")
  )
  cat_line()

  print(format(as.data.frame(tidy(x)),
    digits = digits
  ), print.gap = 2L, row.names = FALSE)
  cat_line()

  print(format(as.data.frame(tidy(x, panel = TRUE)),
    digits = digits
  ), print.gap = 2L, row.names = FALSE)
  cat_line()
}

#' @export
print.radf_cv <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  iter_char <- if (is_mc(x)) "nrep" else "nboot"
  lag_str <- if (is_sb(x)) paste0(", lag = ", get_lag(x)) else ""
  cat_line()
  cat_rule(
    left = glue("{get_method(x)} (minw = {get_minw(x)}, {iter_char} = {get_iter(x)}{lag_str})")
  )
  cat_line()

  print(format(as.data.frame(tidy(x)),
    digits = digits
  ), print.gap = 2L, row.names = FALSE)
  cat_line()
}
