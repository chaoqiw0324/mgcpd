test_that("default mgcpd matches frozen L3 reference exactly", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  legacy <- reference_l3()
  set.seed(20261001)
  Z <- matrix(rnorm(40 * 8), nrow = 40, ncol = 8)
  lambda <- 0.7
  K <- round(nrow(Z)^lambda)
  bounds <- mgcpd:::.mgcpd_scan_window(nrow(Z))

  ref_graphs <- legacy$build_view_graphs(Z, 4L, K)
  new_graphs <- mgcpd:::.mgcpd_build_view_graphs(
    Z,
    powers = 1:4,
    K = K,
    distance = "manhattan",
    rho = 0.3
  )
  expect_equal(new_graphs, ref_graphs, tolerance = 0)

  ref_W <- legacy$compute_W_quantities(ref_graphs, 40L, 4L)
  new_W <- mgcpd:::.mgcpd_compute_w_quantities(new_graphs, 40L, 4L)
  expect_equal(new_W, ref_W, tolerance = 0)

  ref_U <- legacy$compute_U_arrays(
    ref_graphs, bounds[[1]], bounds[[2]], 40L
  )
  new_U <- mgcpd:::.mgcpd_compute_u_arrays(
    new_graphs, bounds[[1]], bounds[[2]], 40L
  )
  expect_equal(new_U, ref_U, tolerance = 0)

  ref_fit <- legacy$scan_variant(
    ref_U, ref_W, 1:4,
    bounds[[1]], bounds[[2]], 40L
  )
  new_fit <- mgcpd(Z, calibration = "ws")

  expect_equal(new_fit$scan, ref_fit$scan, tolerance = 1e-12)
  expect_equal(new_fit$tau, ref_fit$tau)
  expect_equal(new_fit$pval, ref_fit$pval, tolerance = 1e-12)
  expect_equal(new_fit$T_all, ref_fit$T_all, tolerance = 1e-12)
  expect_equal(new_fit$K, K)
  expect_equal(c(new_fit$n0, new_fit$n1), unname(bounds))
})
