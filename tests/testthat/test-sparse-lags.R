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
