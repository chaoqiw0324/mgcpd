test_that("end-to-end scaled A1-like fixture matches frozen L3 output", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  fixture <- readRDS(testthat::test_path(
    "fixtures", "a1_mean_shift_small.rds"
  ))

  fit <- mgcpd(
    fixture$Z,
    s = seq_len(fixture$metadata$S),
    lambda = fixture$metadata$lambda,
    calibration = "ws"
  )

  expect_s3_class(fit, "mgcpd_result")
  expect_equal(fit$scan, fixture$expected$scan, tolerance = 1e-12)
  expect_equal(fit$tau, fixture$expected$tau)
  expect_equal(fit$pval, fixture$expected$pval, tolerance = 1e-12)
  expect_equal(fit$T_all, fixture$expected$T_all, tolerance = 1e-12)
  expect_equal(fit$K, fixture$metadata$K)
})
