test_that("permutation calibration retains the observed scan and records its draws", {
  set.seed(20261027)
  Z <- matrix(rnorm(12 * 3), 12, 3)
  set.seed(39)
  ws <- mgcpd(Z, s = 1:2, k = 3L, calibration = "ws")
  set.seed(39)
  perm <- mgcpd(Z, s = 1:2, k = 3L, calibration = "permutation",
                nperm = 19L, permutation_seed = 1027L)

  expect_equal(perm[c("scan", "tau", "T_all")],
               ws[c("scan", "tau", "T_all")], tolerance = 0)
  expect_identical(perm$calibration, "permutation")
  expect_named(perm$permutation,
               c("nperm", "exceedances", "maxima", "seed", "rng_kind"))
  expect_identical(perm$permutation$nperm, 19L)
  expect_identical(perm$permutation$seed, 1027L)
  expect_identical(perm$permutation$rng_kind, RNGkind())
  expect_length(perm$permutation$maxima, 19L)
  expect_true(all(is.finite(perm$permutation$maxima)))
  expect_equal(perm$permutation$exceedances,
               sum(perm$permutation$maxima >= perm$scan))
  expect_equal(perm$pval, (1 + perm$permutation$exceedances) / 20,
               tolerance = 0)
  expect_true(perm$pval >= 1 / 20 && perm$pval <= 1)
})

test_that("cached paths equal independent within-group graph sums", {
  legacy <- reference_l3()
  set.seed(384)
  Z <- matrix(rnorm(8 * 3), 8, 3)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:2, 2L)
  W <- legacy$compute_W_quantities(graphs, 8L, 2L)
  cache <- mgcpd:::.mgcpd_permutation_cache(graphs, W, 2L, 6L, 8L)
  permutations <- list(seq_len(8), 8:1, c(4, 7, 1, 8, 2, 6, 3, 5))

  for (permutation in permutations) {
    expected <- vapply(2:6, function(t) {
      before <- permutation[seq_len(t)]
      after <- permutation[seq.int(t + 1L, 8L)]
      ux <- vapply(graphs, function(g) sum(g[before, before]), numeric(1))
      uy <- vapply(graphs, function(g) sum(g[after, after]), numeric(1))
      means <- legacy$compute_means_closedform(t, 8L, W$W_1)
      centered <- c(ux - means$mu_x, uy - means$mu_y)
      Sigma <- legacy$compute_covariances_closedform(
        t, 8L, W$tW_2, W$tW_3, 2L
      )$Sigma_S
      as.numeric(t(centered) %*% MASS::ginv(Sigma) %*% centered)
    }, numeric(1))
    actual <- mgcpd:::.mgcpd_permutation_path(cache, permutation)
    expect_equal(actual, expected, tolerance = 1e-12)
  }

  U <- legacy$compute_U_arrays(graphs, 2L, 6L, 8L)
  expected_identity <- legacy$scan_variant(U, W, 1:2, 2L, 6L, 8L)$T_all
  expect_equal(mgcpd:::.mgcpd_permutation_path(cache, seq_len(8)),
               expected_identity, tolerance = 0)
})

test_that("Monte Carlo maxima match the frozen L3 scan under the same draws", {
  legacy <- reference_l3()
  set.seed(385)
  Z <- matrix(rnorm(8 * 3), 8, 3)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:2, 2L)
  W <- legacy$compute_W_quantities(graphs, 8L, 2L)
  U <- legacy$compute_U_arrays(graphs, 2L, 6L, 8L)
  observed <- legacy$scan_variant(U, W, 1:2, 2L, 6L, 8L)$scan
  set.seed(309)
  expected <- vapply(seq_len(9), function(b) {
    permutation <- sample.int(8L)
    reordered <- lapply(graphs, function(g) g[permutation, permutation])
    perm_u <- legacy$compute_U_arrays(reordered, 2L, 6L, 8L)
    legacy$scan_variant(perm_u, W, 1:2, 2L, 6L, 8L)$scan
  }, numeric(1))
  actual <- mgcpd:::.mgcpd_permutation_calibration(
    graphs, W, 2L, 6L, 8L, observed, 9L, 309L
  )
  # Same draws; the edge-accumulation evaluation agrees with the dense L3
  # scan to rounding error and gives the same exceedance count.
  expect_equal(actual$maxima, expected, tolerance = 1e-9)
  expect_identical(actual$exceedances, sum(expected >= observed))
})

test_that("edge-accumulation paths equal the dense 0.0.0.9004 paths for the same orders", {
  set.seed(386)
  Z <- matrix(rnorm(60 * 5), 60, 5)
  set.seed(387)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:4, 18L)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, 60L, 4L)
  cache <- mgcpd:::.mgcpd_permutation_cache(graphs, W, 6L, 54L, 60L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, 60L)
  orders <- mgcpd:::.mgcpd_permutation_orders(60L, 25L, 388L)
  set.seed(388)
  expected_orders <- vapply(seq_len(25L), function(b) sample.int(60L), integer(60L))
  expect_identical(orders, expected_orders)

  fast <- mgcpd:::.mgcpd_permutation_scan(func, 6L, 54L, orders, paths = TRUE)
  dense <- vapply(seq_len(25L), function(b) {
    mgcpd:::.mgcpd_permutation_path(cache, orders[, b])
  }, numeric(49L))
  expect_lt(max(abs(fast$paths - dense) / abs(dense)), 1e-9)
  expect_equal(fast$maxima, apply(dense, 2, max), tolerance = 1e-9)
  expect_true(all(fast$maxima >= -1e-8))
})

test_that("equal permutation statistics count as exceedances", {
  graphs <- list(matrix(0, 6, 6))
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, 6L, 1L)
  actual <- mgcpd:::.mgcpd_permutation_calibration(
    graphs, W, 2L, 4L, 6L, 0, 3L, 38L
  )
  expect_identical(actual$maxima, rep(0, 3))
  expect_identical(actual$exceedances, 3L)
  expect_error(mgcpd:::.mgcpd_permutation_calibration(
    graphs, W, 2L, 4L, 6L, NA_real_, 3L, 38L
  ), "finite observed")
})

test_that("an explicit permutation seed restores the caller RNG after graph construction", {
  Z <- cbind(rep(c(-2, -1, 0, 1, 2, 3), 2), rep(c(0, 1), each = 6))
  set.seed(921)
  ws <- mgcpd(Z, s = 1:2, k = 3L, calibration = "ws")
  after_graphs <- .Random.seed
  set.seed(921)
  first <- mgcpd(Z, s = 1:2, k = 3L, calibration = "permutation",
                 nperm = 7L, permutation_seed = 392L)
  expect_identical(.Random.seed, after_graphs)
  set.seed(921)
  second <- mgcpd(Z, s = 1:2, k = 3L, calibration = "permutation",
                  nperm = 7L, permutation_seed = 392L)
  expect_equal(first$permutation, second$permutation, tolerance = 0)
  expect_equal(first$T_all, ws$T_all, tolerance = 0)
  expect_equal(first$scan, ws$scan, tolerance = 0)

  set.seed(921)
  advancing <- mgcpd(Z, s = 1:2, k = 3L, calibration = "permutation", nperm = 7L)
  expect_false(identical(.Random.seed, after_graphs))
  expect_null(advancing$permutation$seed)
})

test_that("only permutation draws validate their replication count and seed", {
  Z <- matrix(seq_len(24), 8, 3)
  for (value in list(NULL, numeric(), "19", TRUE, NA_real_, Inf,
                     c(2, 3), 0, -1, 2.5, 2^31)) {
    expect_error(mgcpd(Z, calibration = "permutation", nperm = value), "nperm")
  }
  for (value in list(numeric(), "19", TRUE, NA_real_, Inf,
                     c(2, 3), -1, 2.5, 2^31)) {
    expect_error(mgcpd(Z, calibration = "permutation", nperm = 3L,
                       permutation_seed = value), "permutation_seed")
  }
  ws <- mgcpd(Z, calibration = "ws", nperm = NA_real_,
              permutation_seed = "unused")
  expect_identical(ws$calibration, "ws")
  expect_null(ws$permutation)
  expect_error(mgcpd(Z, calibration = "gp"), "arg")
  # The adaptive p-value can use permutation draws and validates them.
  expect_error(mgcpd(Z, nperm = 0), "nperm")
  expect_error(mgcpd(Z, permutation_seed = -1), "permutation_seed")
})

brute_vwvd <- function(graphs, t, func) {
  n <- func$n
  Ux <- vapply(graphs, function(w) sum(w[1:t, 1:t]), numeric(1))
  Uy <- vapply(graphs, function(w) sum(w[(t + 1):n, (t + 1):n]), numeric(1))
  mux <- t * (t - 1) / (n * (n - 1)) * func$W1
  muy <- (n - t) * (n - t - 1) / (n * (n - 1)) * func$W1
  list(vw = (n - t - 1) / (n - 2) * (Ux - mux) + (t - 1) / (n - 2) * (Uy - muy),
       vd = (Ux - Uy) - (mux - muy))
}

test_that("the edge-accumulation scan equals the block-diagonal definition for every ordering", {
  set.seed(4)
  Z7 <- matrix(rnorm(7 * 5), 7, 5)
  set.seed(5)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z7, 1:2, 2L)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, 7L, 2L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, 7L)
  perms <- as.matrix(expand.grid(rep(list(1:7), 7)))
  perms <- perms[apply(perms, 1, function(p) length(unique(p)) == 7L), , drop = FALSE]
  expect_identical(nrow(perms), 5040L)
  t <- 3L
  V <- t(apply(perms, 1, function(p) {
    gp <- lapply(graphs, function(w) w[p, p])
    v <- brute_vwvd(gp, t, func)
    c(v$vw, v$vd)
  }))
  C <- crossprod(V) / nrow(V)
  gw <- 2 * t * (t - 1) * (7 - t) * (7 - t - 1) / (7 * 6 * 5 * 4)
  gd <- 4 * t * (7 - t) / (7 * 6)
  expect_lt(max(abs(colMeans(V))), 1e-10)
  expect_equal(C[1:2, 1:2], gw * func$Bw, tolerance = 1e-10)
  expect_equal(C[3:4, 3:4], gd * func$tW3, tolerance = 1e-10)
  expect_lt(max(abs(C[1:2, 3:4])), 1e-10)

  scan <- mgcpd:::.mgcpd_permutation_scan(func, 2L, 5L, t(perms), paths = TRUE)
  T_bf <- rowSums((V[, 1:2] %*% func$Bi) * V[, 1:2]) / gw +
    rowSums((V[, 3:4] %*% func$Di) * V[, 3:4]) / gd
  expect_equal(scan$paths[t - 2L + 1L, ], T_bf, tolerance = 1e-10)
})

