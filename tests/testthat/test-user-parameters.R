test_that("data.frame input matches matrix input", {
  set.seed(17)
  Z <- matrix(rnorm(30 * 5), 30, 5)
  set.seed(18)
  a <- mgcpd(Z)
  set.seed(18)
  b <- mgcpd(as.data.frame(Z))

  expect_equal(a$scan, b$scan, tolerance = 0)
  expect_equal(a$tau, b$tau)
  expect_equal(a$pval, b$pval, tolerance = 0)
})

test_that("users can choose s, distance, k, rho, and scan range", {
  set.seed(29)
  Z <- matrix(rnorm(36 * 6), 36, 6)

  fit <- mgcpd(
    Z,
    s = c(1, 3),
    distance = "eucl",
    k = 6L,
    rho = 0.2,
    scan_range = c(0.2, 0.8)
  )

  expect_s3_class(fit, "mgcpd_result")
  expect_identical(fit$s, c(1L, 3L))
  expect_identical(fit$distance, "euclidean")
  expect_error(mgcpd(Z, distance = "unknown"), "manhattan")
  expect_identical(fit$K, 6L)
  expect_identical(fit$k_source, "explicit")
  expect_equal(fit$rho, 0.2)
  expect_equal(c(fit$n0, fit$n1), c(8, 28))
})

test_that("minkowski p is accepted and invalid inputs are rejected", {
  set.seed(31)
  Z <- matrix(rnorm(30 * 4), 30, 4)
  fit <- mgcpd(Z, s = c(1, 2), distance = "minkowski", p = 3)
  expect_identical(fit$distance, "minkowski")
  expect_equal(fit$p, 3)

  expect_error(mgcpd(Z, s = c(1, 1.5)), "positive integers")
  expect_error(mgcpd(Z, rho = 1.5), "rho")
  expect_error(mgcpd(Z, scan_range = c(0.9, 0.1)), "scan_range")
})
