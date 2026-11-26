test_that("random tie handling is reproducible after resetting the seed", {
  Z <- cbind(
    rep(c(-2, -1, 0, 1, 2, 3), 4),
    rep(c(0, 1, 0, 2), each = 6)
  )
  set.seed(20261027)
  first <- mgcpd(Z, k = 4L)
  set.seed(20261027)
  second <- mgcpd(as.data.frame(Z), k = 4L)

  # The recorded call intentionally distinguishes the two input expressions.
  fields <- setdiff(names(first), "call")
  expect_equal(first[fields], second[fields], tolerance = 0)
  expect_true(all(is.finite(first$T_all)))
  expect_true(is.finite(first$pval))
  expect_true(first$pval >= 0 && first$pval <= 1)
})

test_that("tied observations preserve frozen L3 graphs and scan under a fixed seed", {
  legacy <- reference_l3()
  Z <- cbind(
    rep(c(-2, -1, 0, 1, 2, 3), 4),
    rep(c(0, 1, 0, 2), each = 6)
  )
  n <- nrow(Z)
  K <- round(n^0.7)
  n0 <- ceiling(0.1 * n)
  n1 <- floor(0.9 * n)

  set.seed(1027)
  reference_graphs <- legacy$build_view_graphs(Z, 4L, K)
  set.seed(1027)
  package_graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:4, K)
  expect_equal(package_graphs, reference_graphs, tolerance = 0)

  reference_u <- legacy$compute_U_arrays(reference_graphs, n0, n1, n)
  reference_w <- legacy$compute_W_quantities(reference_graphs, n, 4L)
  expected <- legacy$scan_variant(reference_u, reference_w, 1:4, n0, n1, n)
  set.seed(1027)
  actual <- mgcpd(Z, calibration = "ws")

  expect_equal(actual$T_all, expected$T_all, tolerance = 1e-12)
  expect_equal(actual$scan, expected$scan, tolerance = 1e-12)
  expect_equal(actual$tau, expected$tau)
  expect_equal(actual$pval, expected$pval, tolerance = 1e-12)
})

test_that("a single view with a custom scan range matches the L3 reference", {
  legacy <- reference_l3()
  set.seed(20261028)
  Z <- matrix(rnorm(24 * 3), 24, 3)
  K <- 4L
  n0 <- 5L
  n1 <- 19L

  reference_graphs <- legacy$build_view_graphs(Z, 1L, K)
  reference_u <- legacy$compute_U_arrays(reference_graphs, n0, n1, 24L)
  reference_w <- legacy$compute_W_quantities(reference_graphs, 24L, 1L)
  expected <- legacy$scan_variant(reference_u, reference_w, 1L, n0, n1, 24L)
  actual <- mgcpd(Z, s = 1L, k = K, scan_range = c(0.2, 0.8),
                  calibration = "ws")

  expect_identical(actual$s, 1L)
  expect_identical(actual$S, 1L)
  expect_equal(c(actual$n0, actual$n1), c(n0, n1))
  expect_equal(actual$T_all, expected$T_all, tolerance = 1e-12)
  expect_equal(actual$scan, expected$scan, tolerance = 1e-12)
  expect_equal(actual$tau, expected$tau)
  expect_equal(actual$pval, expected$pval, tolerance = 1e-12)
  expect_length(actual$T_all, n1 - n0 + 1L)
})

test_that("two scan positions retain their observation indices", {
  set.seed(20261029)
  Z <- matrix(rnorm(24 * 3), 24, 3)
  actual <- mgcpd(Z, s = 1L, k = 4L, scan_range = c(0.49, 0.55))

  expect_equal(c(actual$n0, actual$n1), c(12, 13))
  expect_length(actual$T_all, 2)
  expect_equal(actual$scan, max(actual$T_all))
  expect_equal(actual$tau, c(12, 13)[which.max(actual$T_all)])
})

test_that("an explicit graph degree overrides lambda without losing result fields", {
  set.seed(20261030)
  Z <- matrix(rnorm(24 * 3), 24, 3)
  reference <- mgcpd(Z, s = 1L, k = 4L, calibration = "ws")
  ignored <- mgcpd(Z, s = 1L, k = 4L, lambda = NULL, calibration = "ws")

  expect_identical(ignored$K, 4L)
  expect_identical(ignored$k_source, "explicit")
  expect_true("lambda" %in% names(ignored))
  expect_null(ignored$lambda)
  expect_equal(ignored$T_all, reference$T_all, tolerance = 0)
  expect_equal(ignored$pval, reference$pval, tolerance = 0)
})
