
#' @importFrom stats coefficients residuals

adf_res <- function(x,
                    adflag = 0L,
                    adflagset = NULL,
                    type = c("fixed", "aic", "bic")) {

  x <- as.matrix(x)
  type <- match.arg(type)

  if (!is.null(adflagset) && type != "fixed") {
    stop(
      "`adflagset` is only supported when `type = \"fixed\"`.",
      call. = FALSE
    )
  }

  if (is.null(adflagset)) {
    assert_positive_int(adflag, strictly = FALSE)

    if (type != "fixed") {
      adflag <- lag_select(
        x,
        criterion = type,
        max_lag = adflag
      )
    }

    effective_adflagset <- normalize_lagset(
      lag = adflag,
      lagset = NULL
    )
  } else {
    effective_adflagset <- normalize_lagset(
      lag = 0L,
      lagset = adflagset
    )
  }

  yxmat <- as.data.frame(
    unroot_adf_null(
      x,
      lagset = effective_adflagset
    )
  )

  # Remove the explicit constant column because lm() supplies
  # an intercept automatically.
  reg <- lm(
    dy ~ .,
    data = yxmat[, -2, drop = FALSE]
  )

  list(
    beta = coefficients(reg),
    res = residuals(reg),
    adflag = if (length(effective_adflagset) == 0L) {
      0L
    } else {
      max(effective_adflagset)
    },
    adflagset = effective_adflagset
  )
}
##########################################################

radf_wb_dgp_ps <- function(y,
                           adflag = 0L,
                           adflagset = NULL,
                           type = "fixed",
                           tb = NULL) {

  result <- adf_res(
    y,
    adflag = adflag,
    adflagset = adflagset,
    type = type
  )

  beta <- result$beta
  eps <- result$res
  lagset <- result$adflagset
  maxlag <- result$adflag

  lagset <- result$lagset %||% result$adflagset

  if (is.null(lagset)) {
    lagset <- normalize_lagset(
      lag = adflag,
      lagset = adflagset
    )
  }

  maxlag <- result$maxlag %||%
    result$adflag %||%
    if (length(lagset) == 0L) 0L else max(lagset)

  maxlag <- as.integer(maxlag)

  dy <- diff(y)
  nr <- length(dy)

  if (!is.null(tb)) {
    nr <- tb - 1L
  }

  if (nr <= maxlag + 1L) {
    stop(
      "Sample is too short for the requested lag structure.",
      call. = FALSE
    )
  }

  rN <- sample(
    seq_len(nr - maxlag),
    replace = TRUE
  )

  wn <- rnorm(nr)
  dyb <- numeric(nr)

  if (maxlag > 0L) {
    dyb[seq_len(maxlag)] <- dy[seq_len(maxlag)]
  }

  start_i <- maxlag + 1L
  end_i <- nr - 1L

  if (start_i <= end_i) {
    for (i in seq.int(start_i, end_i)) {
      innovation <-
        wn[i - maxlag] * eps[rN[i - maxlag]]

      if (length(lagset) == 0L) {
        dyb[i] <- innovation
      } else {
        lag_values <- dyb[i - lagset]

        dyb[i] <-
          sum(lag_values * beta[-1L]) +
          innovation
      }
    }
  }

  cumsum(c(y[1], dyb))
}



#################################################################################################


lag_select <- function(data, criterion = c("aic", "bic"), max_lag = 8) {
  criterion <- match.arg(criterion)
  if (max_lag == 0) {
    message_glue("Please increase `max_lag` to a number higher than 0 when using criterion selection.")
    return (0)
  }

  tbl <- lag_select_table(data, max_lag)
  criterion_vec <- unname(tbl[, criterion])
  if (length(criterion_vec) == 1) {
    return(0)
  }
  min_idx <- which.min(criterion_vec)
  # as.integer(criterion_vec[min_idx])
  return(min_idx - 1)
}

#' @importFrom stats AIC BIC
lag_select_table <- function(data, max_lag) {
  x <- parse_data(data)
  nc <- ncol(x)
  snames <- series_names(x)
  # min_criterion <- matrix(NA, nrow = nc, ncol = 2)
  aic <- bic <- vector("numeric", max_lag + 1)
  for (i in 1:nc) {
    for (l in 0:max_lag) {
      yxmat <- unroot_adf(x, lag = l)
      reg <- lm(dy ~ ., data = as.data.frame(yxmat[,-2]))
      aic[l + 1] <- AIC(reg)
      bic[l + 1] <- BIC(reg)
    }
    # min_criterion[i, 1] <- aic #which.min(aic) - 1
    # min_criterion[i, 2] <- bic #which.min(bic) - 1
  }
  criterion <- cbind(aic, bic)
  # dimnames(criterion) <- list(snames, c("aic", "bic"))
  criterion
}


# data = sim_data
# minw = 19
# nboot = 120
# adflag = 0
# tb = NULL
# type = "fixed"
# seed = NULL
# radf_wb_cv2(sim_data, minw, nboot, lag, tb = NULL)


.compute_wb_radf_statistic <- function(ystar, minw, lagset = integer(0)) {
  effective_lagset <- normalize_lagset(
    lag = 0L,
    lagset = lagset
  )

  yxmat <- build_design_matrix(
    ystar,
    lagset = effective_lagset
  )

  rls_gsadf(
    yxmat,
    min_win = minw,
    lag = as.integer(length(effective_lagset) > 0L)
  )
}


radf_wb_ps <- function(data,
                         minw,
                         nboot,
                         adflag,
                         adflagset = NULL,
                         type,
                         tb = NULL,
                         seed = NULL){
  y <- parse_data(data)
  assert_na(y)
  minw <- minw %||% psy_minw(data)
  assert_positive_int(minw, greater_than = 2)
  assert_positive_int(nboot, greater_than = 2)
  assert_positive_int(adflag, FALSE)
  if (!is.null(adflagset)) {
    adflagset <- normalize_lagset(
      lag = 0L,
      lagset = adflagset
    )
  }

  # Fixed bootstrap specifications have one canonical lag set for both the
  # null DGP and the statistic computed from every generated path. Criterion-
  # selected specifications retain their existing lag-zero statistic path.
  effective_lagset <- if (type == "fixed") {
    normalize_lagset(
      lag = if (is.null(adflagset)) adflag else 0L,
      lagset = adflagset
    )
  } else {
    integer(0)
  }
  statistic_maxlag <- if (length(effective_lagset) == 0L) {
    0L
  } else {
    max(effective_lagset)
  }

  nc <- ncol(y)
  nr <- nrow(y)
  if(!is.null(tb)) {
    assert_positive_int(tb, greater_than = minw)
    if (statistic_maxlag > 0L) {
      stop(
        "`tb` with a nonzero fixed bootstrap lag specification is not supported.",
        call. = FALSE
      )
    }
    nr <- tb
  }

  pointer <- nr - minw - statistic_maxlag
  snames <- colnames(y)
  adf_crit <- sadf_crit <- gsadf_crit <-
    array(NA, dim = c(nboot, nc), dimnames = list(NULL, snames))
  badf_crit <- bsadf_crit <-
    array(NA, dim = c(pointer, nboot, nc), dimnames = list(NULL, NULL, snames))

  show_pb <- getOption("exuber.show_progress")
  pb <- set_pb(nboot*nc)
  pb_opts <- set_pb_opts(pb)

  do_par <- getOption("exuber.parallel")
  if (do_par) {
    cl <- parallel::makeCluster(getOption("exuber.ncores"), type = "PSOCK")
    registerDoSNOW(cl)
    on.exit(parallel::stopCluster(cl))
  }

  `%fun%` <- if (do_par) `%dorng%` else `%do%`

  set_rng(seed)
  for (j in 1:nc) {
    results <- foreach(
      i = 1:nboot,
      .export = c("rls_gsadf", "radf_wb_dgp_ps", ".compute_wb_radf_statistic"),
      .combine = "cbind",
      .options.snow = pb_opts,
      .inorder = FALSE
    ) %fun% {
      if (show_pb && !do_par) pb$tick()
      ystar <- radf_wb_dgp_ps(
        y[, j, drop = TRUE],
        adflag = adflag,
        adflagset = adflagset,
        tb = tb,
        type = type
      )
      .compute_wb_radf_statistic(
        ystar,
        minw = minw,
        lagset = effective_lagset
      )
    }
    adf_crit[, j] <- results[pointer + 1, ]
    sadf_crit[, j] <- results[pointer + 2, ]
    gsadf_crit[, j] <- results[pointer + 3, ]

    badf_crit[, , j] <- results[1:pointer, ]
    bsadf_crit[, , j] <- results[-c(1:(pointer + 3)), ]
  }

  list(
    adf = adf_crit,
    sadf = sadf_crit,
    gsadf = gsadf_crit,
    badf = badf_crit,
    bsadf = bsadf_crit) %>%
    add_attr(
      index = attr(y, "index"),
      series_names = snames,
      method = "Wild Bootstrap",
      n = nrow(y),
      minw = minw,
      iter = nboot,
      seed = get_rng_state(seed),
      parallel = do_par
    )
}

#' Wild Bootstrap Critical Values
#'
#' \code{radf_wb_cv2} performs the Phillips & Shi (2020) wild bootstrap re-sampling
#' scheme, which is asymptotically robust to non-stationary volatility, to
#' generate critical values for the recursive unit root tests. \code{radf_wb_distr2}
#' computes the distribution.
#'
#' @inheritParams radf
#' @inheritParams radf_mc_cv
#' @param nboot A positive integer. Number of bootstraps (default = 500L).
#' @param adflag A positive integer. Number of lags when type is "fixed" or number
#' of max lags when type is either "aic" or "bic".
#' @param adflagset An optional numeric vector of positive integer-valued
#' differenced lags used consistently in the bootstrap null data-generating
#' process and in the statistic computed from every generated path. The values
#' are sorted and deduplicated. This explicit sparse specification is supported
#' only when `type = "fixed"`; using it with `type = "aic"` or `"bic"`
#' raises an error. To match a sparse [radf()] fit, use the same explicit lag
#' set for `lagset` and `adflagset`, and use the same minimum window.
#' @param type Character. "fixed" for fixed lag, "aic" or "bic" for automatic lag
#' selection according to the criterion.
#' @param tb A positive integer. The simulated sample size.
#'
#'
#' @return  For \code{radf_wb_cv2} a list that contains the critical values for the ADF,
#' BADF, SADF, BSADF and GSADF tests. For \code{radf_wb_distr2} a list that
#' contains the ADF, SADF and GSADF distributions.
#'
#' @details For a fixed sparse specification, the observed statistic, bootstrap
#' null data-generating process, and bootstrap statistic must use the same lag
#' set. For example, an observed fit with `lagset = c(1L, 4L)` is matched by
#' `adflagset = c(1L, 4L)` and `type = "fixed"`. This function supports a single
#' fixed lag specification for the full call; it does not select or vary sparse
#' lag sets over time.
#'
#' `radf_wb_cv2()` and `radf_wb_distr2()` implement the Phillips--Shi family.
#' The separately supported `radf_wb_cv()` and `radf_wb_distr()` functions
#' implement the Harvey--Leybourne--Sollis--Taylor family.
#'
#' @references Phillips, P. C., & Shi, S. (2020). Real time monitoring of
#' asset markets: Bubbles and crises. In Handbook of Statistics (Vol. 42, pp. 61-80). Elsevier.
#'
#' @references Phillips, P. C. B., Shi, S., & Yu, J. (2015). Testing for
#' Multiple Bubbles: Historical Episodes of Exuberance and Collapse in the
#' S&P 500. International Economic Review, 56(4), 1043-1078.
#'
#' @seealso \code{\link{radf_mc_cv}} for Monte Carlo critical values and
#' \code{\link{radf_sb_cv}} for sieve bootstrap critical values.
#'
#' @importFrom parallel detectCores makeCluster stopCluster
#' @importFrom foreach foreach %dopar% %do%
#' @importFrom stats quantile rnorm
#' @export
#'
#' @examples
#' \donttest{
#' # Default minimum window
#' wb <- radf_wb_cv2(sim_data)
#'
#' tidy(wb)
#'
#' # Change the minimum window and the number of bootstraps
#' wb2 <- radf_wb_cv2(sim_data, nboot = 600, minw = 20)
#'
#'tidy(wb2)
#'
#' # Use the same sparse lag set for the observed fit and both bootstrap stages
#' sparse_fit <- radf(sim_data, lagset = c(1L, 4L))
#' sparse_cv <- radf_wb_cv2(
#'   sim_data,
#'   minw = attr(sparse_fit, "minw"),
#'   nboot = 29L,
#'   adflagset = c(1L, 4L),
#'   type = "fixed",
#'   seed = 756L
#' )
#'
#' # Simulate distribution
#' wdist <- radf_wb_distr(sim_data)
#'
#' autoplot(wdist)
#' }
radf_wb_cv2 <- function(data, minw = NULL, nboot = 500L, adflag = 0,adflagset = NULL,
                        type = c("fixed", "aic", "bic"), tb = NULL, seed = NULL) {

  type <- match.arg(type)
  results <- radf_wb_ps(
    data,
    minw = minw,
    nboot = nboot,
    adflag = adflag,
    adflagset = adflagset,
    type = type,
    tb = tb,
    seed = seed
  )

  pcnt <- c(0.9, 0.95, 0.99)
  adf_crit   <- apply(results$adf, 2, quantile, probs = pcnt) %>% t()
  sadf_crit  <- apply(results$sadf, 2, quantile, probs = pcnt) %>% t()
  gsadf_crit <- apply(results$gsadf, 2, quantile, probs = pcnt) %>% t()

  badf_crit  <- apply(results$badf, c(1,3), quantile, probs = pcnt) %>%
    apply(c(1,3), t)
  bsadf_crit <- apply(results$bsadf, c(1,3), quantile, probs = pcnt) %>%
    apply(c(1,3), t)

  if(!is.null(tb)) {
    y <- parse_data(data)
    minw <- minw %||% psy_minw(data)
    nc <- ncol(y)
    nr <- nrow(y)
    pointer <- nr - minw
    snames <- colnames(y)
    badf_crit <- bsadf_crit <- array(NA, dim = c(pointer, 3, nc),
                        dimnames = list(NULL, c("90%", "95%", "99%"), snames))
    for(i in 1:nc) {
      for(j in 1:3) {
        badf_crit[,j,i] <- rep(sadf_crit[i,j], pointer)
        bsadf_crit[,j,i] <- rep(gsadf_crit[i,j], pointer)
      }
    }
  }

  list(
    adf_cv = adf_crit,
    sadf_cv = sadf_crit,
    gsadf_cv = gsadf_crit,
    badf_cv = badf_crit,
    bsadf_cv = bsadf_crit
  ) %>%
    inherit_attrs(results) %>%
    add_class("radf_cv", "wb_cv")

}


#' @rdname radf_wb_cv2
#' @inheritParams radf_wb_cv
#' @export
radf_wb_distr2 <- function(data, minw = NULL, nboot = 500L, adflag = 0,
                           type = c("fixed", "aic", "bic"), tb = NULL, seed = NULL) {

  results <- radf_wb_ps(data, minw = minw, nboot = nboot,
                        adflag = adflag, type = type, tb = tb, seed = seed)

  list(
    adf_distr = results$adf,
    sadf_distr = results$sadf,
    gsadf_distr = results$gsadf
  ) %>%
    inherit_attrs(results) %>%
    add_class("radf_distr", "wb_distr")
}

# DGP_HLST ----------------------------------------------------------------

radf_wb_dgp_hlst <- function(y, dist_rad) {
  dy <- diff(y)
  nr <- length(dy)
  if (dist_rad) {
    w <- sample(c(-1, 1), nr, replace = TRUE)
  } else {
    w <- rnorm(nr, 0, 1)
  }
  estar <- cumsum(w*dy)
  ystar <- c(0, estar)
  ystar
}


radf_wb_hlst <- function(data, minw, nboot, dist_rad = FALSE, seed = NULL) {

  y <- parse_data(data)
  assert_na(y)
  minw <- minw %||% psy_minw(data)
  assert_positive_int(minw, greater_than = 2)
  assert_positive_int(nboot, greater_than = 2)
  stopifnot(is.logical(dist_rad))

  nc <- ncol(y)
  nr <- nrow(y)

  pointer <- nr - minw
  snames <- colnames(y)
  adf_crit <- sadf_crit <- gsadf_crit <-
    array(NA, dim = c(nboot, nc), dimnames = list(NULL, snames))
  badf_crit <- bsadf_crit <-
    array(NA, dim = c(pointer, nboot, nc), dimnames = list(NULL, NULL, snames))

  show_pb <- getOption("exuber.show_progress")
  pb <- set_pb(nboot*nc)
  pb_opts <- set_pb_opts(pb)

  do_par <- getOption("exuber.parallel")
  if (do_par) {
    cl <- parallel::makeCluster(getOption("exuber.ncores"), type = "PSOCK")
    registerDoSNOW(cl)
    on.exit(parallel::stopCluster(cl))
  }

  `%fun%` <- if (do_par) `%dorng%` else `%do%`

  set_rng(seed)
  for (j in 1:nc) {
    results <- foreach(
      i = 1:nboot,
      .export = c("rls_gsadf", "unroot", "radf_wb_dgp_hlst"),
      .combine = "cbind",
      .options.snow = pb_opts,
      .inorder = FALSE
    ) %fun% {
      if (show_pb && !do_par) pb$tick()
      ystar <- radf_wb_dgp_hlst(y[, j], dist_rad)
      yxmat <- unroot(ystar)
      rls_gsadf(yxmat, min_win = minw)
    }

    adf_crit[, j] <- results[pointer + 1, ]
    sadf_crit[, j] <- results[pointer + 2, ]
    gsadf_crit[, j] <- results[pointer + 3, ]

    badf_crit[, , j] <- results[1:pointer, ]
    bsadf_crit[, , j] <- results[-c(1:(pointer + 3)), ]
  }

  list(
    adf = adf_crit,
    sadf = sadf_crit,
    gsadf = gsadf_crit,
    badf = badf_crit,
    bsadf = bsadf_crit) %>%
    add_attr(
      index = attr(y, "index"),
      series_names = snames,
      method = "Wild Bootstrap",
      n = nrow(y),
      minw = minw,
      iter = nboot,
      seed = get_rng_state(seed),
      parallel = do_par
    )
}


#' Wild Bootstrap Critical Values
#'
#' \code{radf_wb_cv} performs the Harvey et al. (2016) wild bootstrap re-sampling
#' scheme, which is asymptotically robust to non-stationary volatility, to
#' generate critical values for the recursive unit root tests. \code{radf_wb_distr}
#' computes the distribution.
#'
#' @inheritParams radf
#' @inheritParams radf_mc_cv
#' @param nboot A positive integer. Number of bootstraps (default = 500L).
#' @param dist_rad Logical. If TRUE then the Rademacher distribution will be used.
#'
#' @return  For \code{radf_wb_cv} a list that contains the critical values for the ADF,
#' BADF, BSADF and GSADF tests. For \code{radf_wb_distr} a list that
#' contains the ADF, SADF and GSADF distributions.
#'
#' @details
#'
#' This approach involves applying a wild bootstrap re-sampling scheme
#' to construct the bootstrap analogue of the Phillips et al. (2015) test which
#' is asymptotically robust to non-stationary volatility.
#'
#' @references Harvey, D. I., Leybourne, S. J., Sollis, R., & Taylor, A. M. R.
#' (2016). Tests for explosive financial bubbles in the presence of
#' non-stationary volatility. Journal of Empirical Finance, 38(Part B), 548-574.
#'
#' @references Phillips, P. C. B., Shi, S., & Yu, J. (2015). Testing for
#' Multiple Bubbles: Historical Episodes of Exuberance and Collapse in the
#' S&P 500. International Economic Review, 56(4), 1043-1078.
#'
#' @seealso \code{\link{radf_mc_cv}} for Monte Carlo critical values and
#' \code{\link{radf_sb_cv}} for sieve bootstrap critical values.
#'
#' @importFrom parallel detectCores makeCluster stopCluster
#' @importFrom foreach foreach %dopar% %do%
#' @importFrom stats quantile rnorm
#' @export
#'
#' @examples
#' \donttest{
#' # Default minimum window
#' wb <- radf_wb_cv(sim_data)
#'
#' tidy(wb)
#'
#' # Change the minimum window and the number of bootstraps
#' wb2 <- radf_wb_cv(sim_data, nboot = 600, minw = 20)
#'
#'tidy(wb2)
#'
#' # Simulate distribution
#' wdist <- radf_wb_distr(sim_data)
#'
#' autoplot(wdist)
#' }
radf_wb_cv <- function(data, minw = NULL, nboot = 500L, dist_rad = FALSE, seed = NULL) {

  results <- radf_wb_hlst(data, minw = minw, nboot = nboot,
                          dist_rad = dist_rad, seed = seed)

  pcnt <- c(0.9, 0.95, 0.99)

  adf_crit   <- apply(results$adf, 2, quantile, probs = pcnt) %>% t()
  sadf_crit  <- apply(results$sadf, 2, quantile, probs = pcnt) %>% t()
  gsadf_crit <- apply(results$gsadf, 2, quantile, probs = pcnt) %>% t()

  badf_crit  <- apply(results$badf, c(1,3), quantile, probs = pcnt) %>%
    apply(c(1,3), t)
  bsadf_crit <- apply(results$bsadf, c(1,3), quantile, probs = pcnt) %>%
    apply(c(1,3), t)

  list(
    adf_cv = adf_crit,
    sadf_cv = sadf_crit,
    gsadf_cv = gsadf_crit,
    badf_cv = badf_crit,
    bsadf_cv = bsadf_crit
  ) %>%
    inherit_attrs(results) %>%
    add_class("radf_cv", "wb_cv")

}

#' @rdname radf_wb_cv
#' @inheritParams radf_wb_cv
#' @export
radf_wb_distr <- function(data, minw = NULL, nboot = 500L, dist_rad = FALSE, seed = NULL) {

  results <- radf_wb_hlst(data, minw = minw, nboot = nboot,
                          dist_rad = dist_rad, seed = seed)

  list(
    adf_distr = results$adf,
    sadf_distr = results$sadf,
    gsadf_distr = results$gsadf
  ) %>%
    inherit_attrs(results) %>%
    add_class("radf_distr", "wb_distr")
}
