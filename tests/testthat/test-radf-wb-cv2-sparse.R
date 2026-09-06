test_that("bootstrap statistic helper exactly matches radf", {
  set.seed(901L)
  y <- cumsum(rnorm(120))
  minw <- 20L

  for (lagset in list(c(1L, 4L), 1L, 1:3)) {
    packed <- exubersparse:::.compute_wb_radf_statistic(
      y,
      minw = minw,
      lagset = lagset
    )
    fit <- radf(y, minw = minw, lagset = lagset)
    pointer <- length(y) - minw - max(lagset)

    expect_identical(unname(packed[seq_len(pointer)]), unname(fit$badf[, 1L]))
    expect_identical(unname(packed[pointer + 1L]), unname(fit$adf[[1L]]))
    expect_identical(unname(packed[pointer + 2L]), unname(fit$sadf[[1L]]))
    expect_identical(unname(packed[pointer + 3L]), unname(fit$gsadf[[1L]]))
    expect_identical(
      unname(packed[seq.int(pointer + 4L, length(packed))]),
      unname(fit$bsadf[, 1L])
    )
  }
})


test_that("bootstrap statistic helper preserves lag-zero behavior", {
  y <- seq_len(80) + sin(seq_len(80))
  minw <- 15L

  old <- rls_gsadf(unroot(y), min_win = minw)
  new <- exubersparse:::.compute_wb_radf_statistic(
    y,
    minw = minw,
    lagset = integer(0)
  )

  expect_identical(new, old)
})


test_that("fixed contiguous bootstrap interfaces are identical", {
  set.seed(902L)
  y <- cumsum(rnorm(100))

  order_cv <- radf_wb_cv2(
    y,
    minw = 20L,
    nboot = 29L,
    adflag = 3L,
    type = "fixed",
    seed = 756L
  )
  set_cv <- radf_wb_cv2(
    y,
    minw = 20L,
    nboot = 29L,
    adflagset = 1:3,
    type = "fixed",
    seed = 756L
  )

  expect_identical(order_cv, set_cv)
})


test_that("fixed sparse bootstrap CVs are aligned ordered and reproducible", {
  set.seed(903L)
  y <- cumsum(rnorm(100))
  args <- list(
    data = y,
    minw = 20L,
    nboot = 29L,
    adflagset = c(1L, 4L),
    type = "fixed",
    seed = 756L
  )

  cv1 <- do.call(radf_wb_cv2, args)
  cv2 <- do.call(radf_wb_cv2, args)

  expect_identical(cv1, cv2)
  expect_named(
    cv1,
    c("adf_cv", "sadf_cv", "gsadf_cv", "badf_cv", "bsadf_cv")
  )
  expect_identical(dim(cv1$badf_cv), c(76L, 3L, 1L))
  expect_identical(dim(cv1$bsadf_cv), c(76L, 3L, 1L))
  expect_true(all(vapply(cv1, function(x) all(is.finite(x)), logical(1))))
  expect_true(all(cv1$adf_cv[, 1L] <= cv1$adf_cv[, 2L]))
  expect_true(all(cv1$adf_cv[, 2L] <= cv1$adf_cv[, 3L]))
  expect_true(all(cv1$sadf_cv[, 1L] <= cv1$sadf_cv[, 2L]))
  expect_true(all(cv1$sadf_cv[, 2L] <= cv1$sadf_cv[, 3L]))
  expect_true(all(cv1$gsadf_cv[, 1L] <= cv1$gsadf_cv[, 2L]))
  expect_true(all(cv1$gsadf_cv[, 2L] <= cv1$gsadf_cv[, 3L]))
  expect_true(all(cv1$badf_cv[, 1L, ] <= cv1$badf_cv[, 2L, ]))
  expect_true(all(cv1$badf_cv[, 2L, ] <= cv1$badf_cv[, 3L, ]))
  expect_true(all(cv1$bsadf_cv[, 1L, ] <= cv1$bsadf_cv[, 2L, ]))
  expect_true(all(cv1$bsadf_cv[, 2L, ] <= cv1$bsadf_cv[, 3L, ]))
})


test_that("non-contiguous bootstrap statistic differs from lag zero", {
  set.seed(904L)
  y <- cumsum(rnorm(120))
  ystar <- exubersparse:::radf_wb_dgp_ps(
    y,
    adflagset = c(1L, 4L),
    type = "fixed"
  )

  sparse <- exubersparse:::.compute_wb_radf_statistic(
    ystar,
    minw = 20L,
    lagset = c(1L, 4L)
  )
  lag_zero <- exubersparse:::.compute_wb_radf_statistic(
    ystar,
    minw = 20L,
    lagset = integer(0)
  )

  sparse_pointer <- length(ystar) - 20L - 4L
  zero_pointer <- length(ystar) - 20L
  sparse_bsadf <- sparse[seq.int(sparse_pointer + 4L, length(sparse))]
  zero_bsadf <- lag_zero[seq.int(zero_pointer + 4L, length(lag_zero))]

  expect_false(isTRUE(all.equal(sparse_bsadf, tail(zero_bsadf, sparse_pointer))))
})


test_that("tb rejects nonzero fixed statistic lag explicitly", {
  y <- seq_len(80)

  expect_error(
    radf_wb_cv2(
      y,
      minw = 15L,
      nboot = 3L,
      adflagset = c(1L, 4L),
      type = "fixed",
      tb = 90L,
      seed = 756L
    ),
    "`tb` with a nonzero fixed bootstrap lag specification is not supported.",
    fixed = TRUE
  )
})
