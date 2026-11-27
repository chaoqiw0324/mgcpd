test_that("mgcpd returns a stable result class and metadata", {
  set.seed(20261001)
  Z <- matrix(rnorm(40 * 8), nrow = 40)
  fit <- mgcpd(Z)

  expect_s3_class(fit, "mgcpd_result")
  expect_named(
    fit,
    c(
      "scan", "tau", "pval", "T_all",
      "K", "n0", "n1", "lambda", "S",
      "s", "distance", "rho", "p",
      "scan_range", "k_source", "ties_method",
      "n", "dimension", "call", "calibration", "package_version",
      "method_used", "threshold", "lambda_max_K", "n_retained",
      "permutation", "spectral", "scan_solver", "input"
    ),
    ignore.order = FALSE
  )
  # Default: the adaptive p-value; n = 40 < 200 gives the permutation p-value.
  expect_identical(fit$calibration, "adaptive")
  expect_identical(fit$method_used, "permutation")
  expect_equal(fit$threshold, log(40) / round(40^0.7))
  expect_true(is.na(fit$lambda_max_K))
  expect_true(is.na(fit$n_retained))
  expect_identical(fit$permutation$nperm, 1000L)
  expect_identical(fit$pval, (1 + fit$permutation$exceedances) / 1001)
  expect_null(fit$spectral)
  expect_identical(fit$scan_solver, "whitened")
  expect_identical(fit$s, 1:4)
  expect_identical(fit$S, 4L)
  expect_identical(fit$distance, "manhattan")
  expect_equal(fit$rho, 0.3)
  expect_identical(fit$k_source, "lambda")
  expect_length(fit$T_all, fit$n1 - fit$n0 + 1)
  expect_identical(fit$n, 40L)
  expect_identical(fit$dimension, 8L)
  expect_identical(fit$package_version, as.character(packageVersion("mgcpd")))
  expect_identical(fit$call, quote(mgcpd(data = Z)))

  set.seed(20261001)
  ws <- mgcpd(Z, calibration = "ws")
  expect_identical(ws$method_used, "ws")
  expect_true(is.na(ws$threshold))
  expect_null(ws$permutation)
  expect_identical(ws$T_all, fit$T_all)
})

test_that("summary and print methods expose stable headline fields", {
  set.seed(20261001)
  fit <- mgcpd(matrix(rnorm(40 * 8), nrow = 40))
  sm <- summary(fit)

  expect_s3_class(sm, "summary.mgcpd_result")
  expect_equal(sm$statistic, fit$scan)
  expect_equal(sm$tau, fit$tau)
  expect_equal(sm$p_value, fit$pval)
  expect_identical(sm$s, fit$s)
  expect_identical(sm$distance, fit$distance)

  expect_output(print(fit), "MGCPD change-point scan")
  expect_output(print(sm), "MGCPD summary")
})
