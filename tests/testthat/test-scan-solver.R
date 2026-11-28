test_that("the whitened scan equals the legacy ginv scan on default graphs", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  fixture <- readRDS(testthat::test_path("fixtures", "a1_mean_shift_small.rds"))
  legacy <- mgcpd(fixture$Z, s = seq_len(fixture$metadata$S),
                  lambda = fixture$metadata$lambda, scan_solver = "legacy",
                  calibration = "ws")
  whitened <- mgcpd(fixture$Z, s = seq_len(fixture$metadata$S),
                    lambda = fixture$metadata$lambda, calibration = "ws")

  expect_identical(legacy$scan_solver, "legacy")
  expect_identical(whitened$scan_solver, "whitened")
  expect_fixture_close(legacy$T_all, fixture$expected$T_all, "a1_mean_shift_small",
                       rtol = 1e-12)
  expect_equal(whitened$T_all, legacy$T_all, tolerance = 1e-9)
  expect_equal(whitened$scan, legacy$scan, tolerance = 1e-9)
  expect_identical(whitened$tau, legacy$tau)
  expect_equal(whitened$pval, legacy$pval, tolerance = 1e-9)
  expect_lt(max(abs(whitened$T_all - legacy$T_all) / abs(legacy$T_all)), 1e-9)

  example_env <- new.env(parent = emptyenv())
  data("mgcpd_example", package = "mgcpd", envir = example_env)
  set.seed(27)
  a <- mgcpd(example_env$mgcpd_example$data, scan_solver = "legacy",
             calibration = "ws")
  set.seed(27)
  b <- mgcpd(example_env$mgcpd_example$data, calibration = "ws")
  expect_lt(max(abs(b$T_all - a$T_all) / abs(a$T_all)), 1e-9)
  expect_identical(b$tau, a$tau)

  set.seed(31)
  Z <- matrix(rnorm(36 * 6), 36, 6)
  set.seed(5)
  c1 <- mgcpd(Z, s = c(1, 3), k = 6L, scan_range = c(0.2, 0.8),
              scan_solver = "legacy", calibration = "ws")
  set.seed(5)
  c2 <- mgcpd(Z, s = c(1, 3), k = 6L, scan_range = c(0.2, 0.8),
              calibration = "ws")
  expect_lt(max(abs(c2$T_all - c1$T_all) / abs(c1$T_all)), 1e-9)
  expect_error(mgcpd(Z, scan_solver = "other"), "arg")
})

test_that("the whitened scan path equals the edge-accumulation identity ordering", {
  set.seed(8)
  Z <- matrix(rnorm(50 * 4), 50, 4)
  set.seed(9)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:3, 10L)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, 50L, 3L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, 50L)
  U <- mgcpd:::.mgcpd_compute_u_arrays(graphs, 5L, 45L, 50L)
  whitened <- mgcpd:::.mgcpd_scan_whitened(U, func, 5L, 45L, 50L)
  identity <- mgcpd:::.mgcpd_permutation_scan(func, 5L, 45L,
                                               matrix(1:50, 50, 1), paths = TRUE)
  expect_equal(whitened$T_all, identity$paths[, 1], tolerance = 1e-10)
  expect_equal(whitened$scan, identity$maxima[[1]], tolerance = 1e-10)
  legacy <- mgcpd:::.mgcpd_scan_variant(U, W, 1:3, 5L, 45L, 50L)
  expect_lt(max(abs(whitened$T_all - legacy$T_all) / abs(legacy$T_all)), 1e-9)
})

test_that("on nearly collinear views legacy drops a direction and whitened does not", {
  # Complete Gaussian-kernel graphs of the four power views of Gamma(2, 2)
  # data with d much larger than n: the views are nearly collinear, the
  # raw-scale 2S x 2S covariance exceeds the MASS::ginv() tolerance near the
  # ends of the scan and the legacy evaluation loses a direction.
  set.seed(1)
  n <- 200L
  d <- 3200L
  Z <- matrix(stats::rgamma(n * d, shape = 2, rate = 2), n, d)
  graphs <- lapply(1:4, function(s) {
    D <- as.matrix(stats::dist(Z^s, method = "manhattan"))
    h <- stats::median(D[upper.tri(D)])
    G <- exp(-(D / h)^2)
    diag(G) <- 0
    G
  })
  bounds <- mgcpd:::.mgcpd_scan_window(n)
  n0 <- bounds[[1]]
  n1 <- bounds[[2]]
  U <- mgcpd:::.mgcpd_compute_u_arrays(graphs, n0, n1, n)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, n, 4L)
  legacy <- mgcpd:::.mgcpd_scan_variant(U, W, 1:4, n0, n1, n)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, n)
  whitened <- mgcpd:::.mgcpd_scan_whitened(U, func, n0, n1, n)

  # T_w(t) + T_diff(t) with solve() on the two S x S blocks of Sigma_S(t).
  tt <- seq.int(n0, n1)
  T_split <- vapply(seq_along(tt), function(i) {
    mu <- mgcpd:::.mgcpd_compute_means(tt[[i]], n, W$W_1)
    cv <- mgcpd:::.mgcpd_compute_covariances(tt[[i]], n, W$tW_2, W$tW_3, 4L)
    vw <- U$U_w[i, ] - mu$mu_w
    vd <- U$U_diff[i, ] - mu$mu_diff
    sum(vw * solve(cv$Sigma_w, vw)) + sum(vd * solve(cv$Sigma_diff, vd))
  }, numeric(1))

  gap <- (whitened$T_all - legacy$T_all) / whitened$T_all
  expect_lt(max(abs(whitened$T_all - T_split) / T_split), 1e-9)
  expect_true(all(gap > -1e-9))
  expect_gt(max(gap), 0.05)
  expect_gt(sum(gap > 1e-6), 0L)
  expect_lt(median(abs(gap)), 1e-9)
})
