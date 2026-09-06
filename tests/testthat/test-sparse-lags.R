test_that("lag and lagset are equivalent for contiguous lags", {

  set.seed(123)

  x <- cumsum(rnorm(200))

  r1 <- radf(x, lag = 2)
  r2 <- radf(x, lagset = c(1, 2))

  expect_equal(r1$gsadf, r2$gsadf)
  expect_equal(r1$badf, r2$badf)
  expect_equal(r1$bsadf, r2$bsadf)

})

test_that("lagset metadata is stored", {

  x <- cumsum(rnorm(200))

  r <- radf(x, lagset = c(1, 4))

  expect_equal(attr(r, "lag"), 4L)
  expect_equal(attr(r, "lagset"), c(1L, 4L))

})

test_that("design matrix keeps only requested lags", {

  x <- cumsum(rnorm(200))

  M <- build_design_matrix(
    x,
    lagset = c(1, 4)
  )

  expect_equal(
    colnames(M),
    c(
      "x_lev",
      "ct",
      "x_lag",
      "dx_embed1",
      "dx_embed4"
    )
  )

})

test_that("radf_wb_lag_select is reproducible", {
  set.seed(123)

  y <- cumsum(rnorm(150))

  sel1 <- radf_wb_lag_select(
    data = y,
    max_lag = 6L,
    nboot = 49L,
    alpha = 0.05,
    threshold = 0.50,
    seed = 756L
  )

  sel2 <- radf_wb_lag_select(
    data = y,
    max_lag = 6L,
    nboot = 49L,
    alpha = 0.05,
    threshold = 0.50,
    seed = 756L
  )

  expect_identical(
    sel1$selection_matrix,
    sel2$selection_matrix
  )

  expect_identical(
    sel1$selected_lags,
    sel2$selected_lags
  )

  expect_identical(
    sel1$frequencies,
    sel2$frequencies
  )
})


test_that("lag inclusion frequencies match selection matrix", {
  set.seed(123)

  y <- cumsum(rnorm(150))

  sel <- radf_wb_lag_select(
    data = y,
    max_lag = 6L,
    nboot = 49L,
    alpha = 0.05,
    threshold = 0.50,
    seed = 756L
  )

  matrix_freq <- colMeans(
    sel$selection_matrix
  )

  expect_equal(
    unname(matrix_freq),
    sel$frequencies$inclusion_frequency,
    tolerance = 1e-12
  )
})


test_that("selected lags respect threshold", {
  set.seed(123)

  y <- cumsum(rnorm(150))

  sel <- radf_wb_lag_select(
    data = y,
    max_lag = 6L,
    nboot = 49L,
    alpha = 0.05,
    threshold = 0.50,
    seed = 756L
  )

  expected <- sel$frequencies$lag[
    sel$frequencies$inclusion_frequency >= sel$threshold
  ]

  expect_identical(
    as.integer(sel$selected_lags),
    as.integer(expected)
  )
})


test_that("selected lags are valid sparse lag numbers", {
  set.seed(123)

  y <- cumsum(rnorm(150))

  sel <- radf_wb_lag_select(
    data = y,
    max_lag = 6L,
    nboot = 49L,
    seed = 756L
  )

  expect_type(
    sel$selected_lags,
    "integer"
  )

  expect_true(
    all(sel$selected_lags >= 1L)
  )

  expect_true(
    all(sel$selected_lags <= 6L)
  )

  expect_identical(
    sel$selected_lags,
    sort(unique(sel$selected_lags))
  )
})

test_that("lagset and lag have different semantics", {
  set.seed(123)

  y <- cumsum(rnorm(120))

  fit_sparse <- radf(
    y,
    lagset = 3L
  )

  fit_order <- radf(
    y,
    lag = 3L
  )

  expect_identical(
    attr(fit_sparse, "lagset"),
    3L
  )

  expect_identical(
    attr(fit_order, "lag"),
    3L
  )

  expect_false(
    isTRUE(
      all.equal(
        fit_sparse$adf,
        fit_order$adf
      )
    )
  )
})

test_that("radf_wb_cv2 supports sparse adflagset", {
  set.seed(123)

  y <- cumsum(rnorm(120))

  fit <- radf(
    y,
    lagset = c(1L, 4L)
  )

  cv <- radf_wb_cv2(
    y,
    minw = attr(fit, "minw"),
    nboot = 29L,
    adflagset = c(1L, 4L),
    type = "fixed",
    seed = 756L
  )

  expect_false(is.null(cv$adf_cv))
  expect_false(is.null(cv$gsadf_cv))
  expect_false(is.null(cv$bsadf_cv))
})

test_that("empty sparse lag selection is handled", {
  set.seed(123)

  y <- cumsum(rnorm(100))

  sel <- radf_wb_lag_select(
    data = y,
    max_lag = 4L,
    nboot = 29L,
    threshold = 1,
    seed = 756L
  )

  expect_identical(
    sel$selected_lags,
    integer(0)
  )
})

test_that("lag and lagset cannot specify two models at once", {
  y <- seq_len(80)

  expect_error(
    radf(y, lag = 1L, lagset = c(1L, 4L)),
    "Supply either `lag` or `lagset`, not both.",
    fixed = TRUE
  )
})

test_that("sparse lagset is normalized in returned metadata", {
  set.seed(123)
  y <- cumsum(rnorm(120))

  fit <- radf(y, lagset = c(4, 1, 4))

  expect_identical(attr(fit, "lagset"), c(1L, 4L))
  expect_identical(attr(fit, "lag"), 4L)
})

test_that("maximum sparse lag determines recursive output length", {
  set.seed(123)
  y <- cumsum(rnorm(120))
  minw <- 20L

  fit <- radf(y, minw = minw, lagset = c(1L, 4L))

  expect_equal(nrow(fit$bsadf), length(y) - minw - 4L)
})

test_that("sparse adflagset requires fixed bootstrap type", {
  set.seed(123)
  y <- cumsum(rnorm(120))

  expect_error(
    radf_wb_cv2(
      y,
      nboot = 3L,
      adflagset = c(1L, 4L),
      type = "aic",
      seed = 756L
    ),
    "`adflagset` is only supported when `type = \"fixed\"`.",
    fixed = TRUE
  )
})


