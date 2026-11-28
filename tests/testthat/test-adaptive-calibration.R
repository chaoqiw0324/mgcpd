kernel_functionals <- function(Z, graph_seed, k) {
  n <- nrow(Z)
  set.seed(graph_seed)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:4, k)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, n, 4L)
  mgcpd:::.mgcpd_graph_functionals(graphs, W, n)
}

dense_K <- function(func) {
  Z <- lapply(seq_len(func$S), function(s) {
    mgcpd:::.mgcpd_zeta_dense(func$graphs[[s]], func$deg[, s], func$W1[[s]])
  })
  K <- matrix(0, func$n, func$n)
  for (s in seq_len(func$S)) {
    for (u in seq_len(func$S)) K <- K + func$Bi[s, u] * (Z[[s]] %*% Z[[u]])
  }
  eigen((K + t(K)) / 2, symmetric = TRUE)
}

test_that("graph functionals and the centered kernel satisfy their identities", {
  set.seed(1)
  Z <- matrix(rnorm(60 * 8), 60, 8)
  func <- kernel_functionals(Z, 11L, 8L)
  for (s in 1:4) {
    zeta <- mgcpd:::.mgcpd_zeta_dense(func$graphs[[s]], func$deg[, s], func$W1[[s]])
    expect_equal(max(abs(diag(zeta))), 0)
    expect_lt(max(abs(rowSums(zeta))), 1e-10)
    expect_lt(max(abs(zeta - t(zeta))), 1e-12)
    expect_equal(sum(zeta^2), func$Bw[s, s], tolerance = 1e-12)
    x <- rnorm(60)
    expect_equal(mgcpd:::.mgcpd_zeta_mult(func, s, x), drop(zeta %*% x),
                 tolerance = 1e-12)
  }
  expect_equal(func$Bi %*% func$Bw, diag(4), tolerance = 1e-9)
  expect_equal(func$Di %*% func$tW3, diag(4), tolerance = 1e-9)
  # tr(K) = S.
  expect_equal(sum(dense_K(func)$values), 4, tolerance = 1e-8)
})

test_that("the cutoff is log(n) / round(n^0.7)", {
  thr <- mgcpd:::.mgcpd_adaptive_threshold
  expect_identical(mgcpd:::.MGCPD_N_STAR, 200L)
  expect_equal(thr(200), log(200) / 41)
  expect_equal(thr(500), log(500) / 77)
  expect_equal(thr(1000), log(1000) / 126)
  expect_equal(thr(2000), log(2000) / 205)
  # Values used in the paper runs.
  expect_equal(thr(500), 0.0807091960834051, tolerance = 1e-14)
})

test_that("the Lanczos eigenpairs of K retain the dense set for several cutoffs", {
  set.seed(4)
  f_cauchy <- kernel_functionals(matrix(rcauchy(120 * 10), 120, 10), 14L, 29L)
  set.seed(9)
  f_t5 <- kernel_functionals(sqrt(3 / 5) * matrix(rt(120 * 10, 5), 120, 10), 19L, 29L)
  set.seed(1)
  f_normal <- kernel_functionals(matrix(rnorm(120 * 10), 120, 10), 11L, 29L)
  set.seed(3)
  cluster <- rep(1:6, each = 20L)
  f_cluster <- kernel_functionals(
    matrix(rnorm(120 * 10), 120, 10) + 4 * diag(10)[cluster, ], 13L, 29L
  )
  cases <- list(
    list(func = f_normal, threshold = 0.36, m = 0L),
    list(func = f_cauchy, threshold = 0.25, m = 2L),
    # m = k0: all four eigenvalues of the first call reach the threshold.
    list(func = f_cluster, threshold = 0.2304, m = 4L),
    list(func = f_cauchy, threshold = 0.09, m = 11L),
    list(func = f_t5, threshold = 0.0225, m = 49L)
  )
  for (case in cases) {
    dense <- dense_K(case$func)
    rng <- .Random.seed
    expect_no_warning(
      eig <- mgcpd:::.mgcpd_k_eigs(case$func, case$threshold)
    )
    expect_identical(.Random.seed, rng)
    expect_identical(eig$n_retained, case$m)
    expect_identical(sum(dense$values >= case$threshold), case$m)
    expect_identical(ncol(eig$vectors), case$m)
    expect_identical(eig$threshold, case$threshold)
    m1 <- case$m + 1L
    expect_gt(length(eig$values), case$m)
    expect_lt(max(abs(eig$values[seq_len(m1)] - dense$values[seq_len(m1)])),
              1e-12)
    expect_equal(eig$lambda_max, dense$values[[1L]], tolerance = 1e-12)
    if (case$m > 0L) {
      V <- dense$vectors[, seq_len(case$m), drop = FALSE]
      expect_lt(max(abs(tcrossprod(eig$vectors) - tcrossprod(V))), 1e-10)
      # Each retained direction is orthogonal to the constant vector.
      expect_lt(max(abs(colSums(eig$vectors))), 1e-8)
    }
  }

  # A first call with fewer than k converged pairs is discarded and k doubled;
  # persistent non-convergence at the largest k is an error.
  real_eigs <- RSpectra::eigs_sym
  calls <- integer(0)
  local_mocked_bindings(
    eigs_sym = function(A, k, ...) {
      calls <<- c(calls, k)
      e <- real_eigs(A, k, ...)
      if (length(calls) == 1L) {
        warning("only 1 eigenvalue(s) converged, less than k = ", k)
        e$values <- e$values[1L]
        e$vectors <- e$vectors[, 1L, drop = FALSE]
        e$nconv <- 1L
      }
      e
    },
    .package = "RSpectra"
  )
  expect_no_warning(retry <- mgcpd:::.mgcpd_k_eigs(f_cauchy, 0.25))
  expect_identical(calls[1:2], c(4L, 8L))
  expect_identical(retry$n_retained, 2L)

  local_mocked_bindings(
    eigs_sym = function(A, k, ...) {
      e <- real_eigs(A, k, ...)
      e$values <- e$values[1L]
      e$vectors <- e$vectors[, 1L, drop = FALSE]
      e
    },
    .package = "RSpectra"
  )
  expect_error(mgcpd:::.mgcpd_k_eigs(f_cauchy, 0.25), "did not converge")
})

test_that("below n = 200 the adaptive p-value is the permutation p-value", {
  set.seed(20)
  Z <- matrix(rnorm(60 * 5), 60, 5)
  set.seed(21)
  adaptive <- mgcpd(Z, nperm = 99L, permutation_seed = 5L,
                    ndraws = 0L, spectral_seed = -1L)
  set.seed(21)
  perm <- mgcpd(Z, calibration = "permutation", nperm = 99L,
                permutation_seed = 5L)
  expect_identical(adaptive$calibration, "adaptive")
  expect_identical(adaptive$method_used, "permutation")
  expect_identical(adaptive$pval, perm$pval)
  expect_identical(adaptive$permutation, perm$permutation)
  expect_identical(adaptive$T_all, perm$T_all)
  expect_equal(adaptive$threshold, log(60) / round(60^0.7))
  expect_true(is.na(adaptive$lambda_max_K))
  expect_true(is.na(adaptive$n_retained))
  expect_null(adaptive$spectral)
  expect_true(is.na(perm$threshold))

  # n = 199 is permutation; n = 200 computes the spectrum.
  set.seed(22)
  Z <- matrix(rnorm(200 * 5), 200, 5)
  set.seed(23)
  f199 <- mgcpd(Z[1:199, ], nperm = 19L, permutation_seed = 1L)
  expect_identical(f199$method_used, "permutation")
  set.seed(23)
  f200 <- mgcpd(Z, nperm = 19L, permutation_seed = 1L, ndraws = 49L,
                spectral_seed = 1L)
  expect_false(identical(f200$method_used, "permutation"))
  expect_true(is.finite(f200$lambda_max_K))
  expect_null(f200$permutation)
})

test_that("at n >= 200 lambda_max(K) and the cutoff select the tail or spectral p-value", {
  set.seed(30)
  Z <- matrix(rnorm(200 * 50), 200, 50)
  set.seed(31)
  tail_fit <- mgcpd(Z, nperm = 0L, permutation_seed = -1L,
                    ndraws = 0L, spectral_seed = -1L)
  set.seed(31)
  ws <- mgcpd(Z, calibration = "ws")
  thr <- log(200) / 41
  expect_identical(tail_fit$method_used, "ws")
  expect_equal(tail_fit$threshold, thr)
  expect_lte(tail_fit$lambda_max_K, thr)
  expect_identical(tail_fit$n_retained, 0L)
  expect_identical(tail_fit$pval, ws$pval)
  expect_identical(tail_fit$T_all, ws$T_all)
  expect_null(tail_fit$spectral)
  expect_true(is.na(ws$lambda_max_K))

  set.seed(32)
  X <- matrix(rt(200 * 20, df = 5), 200, 20) / sqrt(5 / 3)
  set.seed(33)
  spec <- mgcpd(X, nperm = 0L, permutation_seed = -1L,
                ndraws = 199L, spectral_seed = 4L)
  expect_identical(spec$method_used, "spectral")
  expect_gt(spec$lambda_max_K, thr)
  expect_gte(spec$n_retained, 1L)
  expect_identical(spec$spectral$ndraws, 199L)
  expect_length(spec$spectral$maxima, 199L)
  expect_identical(spec$spectral$exceedances,
                   sum(spec$spectral$maxima >= spec$scan))
  expect_identical(spec$pval, (1 + spec$spectral$exceedances) / 200)
  expect_identical(spec$spectral$seed, 4L)
  expect_true(spec$spectral$triangular_factor)

  # The retained count is the number of eigenvalues of K at least the cutoff.
  W <- mgcpd:::.mgcpd_compute_w_quantities
  set.seed(33)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(X, 1:4, 41L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W(graphs, 200L, 4L), 200L)
  dense <- dense_K(func)
  expect_identical(spec$n_retained, sum(dense$values >= thr))
  expect_equal(spec$lambda_max_K, dense$values[[1L]], tolerance = 1e-10)

  # Same seed, same draws; the caller's RNG state is restored.
  set.seed(33)
  again <- mgcpd(X, ndraws = 199L, spectral_seed = 4L)
  expect_identical(again$spectral$maxima, spec$spectral$maxima)
  set.seed(33)
  rng_before <- {
    invisible(mgcpd:::.mgcpd_build_view_graphs(X, 1:4, 41L))
    .Random.seed
  }
  set.seed(33)
  invisible(mgcpd(X, ndraws = 19L, spectral_seed = 4L))
  expect_identical(.Random.seed, rng_before)
  # Without a seed the draws advance the caller's RNG.
  set.seed(33)
  free1 <- mgcpd(X, ndraws = 19L)
  expect_false(identical(.Random.seed, rng_before))
  set.seed(33)
  free2 <- mgcpd(X, ndraws = 19L)
  expect_identical(free1$spectral$maxima, free2$spectral$maxima)
  expect_null(free1$spectral$seed)

  # The statistic does not depend on the calibration.
  set.seed(33)
  ws_t5 <- mgcpd(X, calibration = "ws")
  expect_identical(spec$T_all, ws_t5$T_all)
  expect_identical(spec$tau, ws_t5$tau)
})

test_that("the gate compares lambda_max(K) with the cutoff", {
  set.seed(32)
  X <- matrix(rt(200 * 20, df = 5), 200, 20) / sqrt(5 / 3)
  set.seed(33)
  spec <- mgcpd(X, ndraws = 19L, spectral_seed = 4L)
  lam <- spec$lambda_max_K
  # A cutoff just above lambda_max(K) gives the tail approximation; just
  # below, the spectral approximation with one retained eigenvector.
  local_mocked_bindings(.mgcpd_adaptive_threshold = function(n) lam * (1 + 1e-6))
  set.seed(33)
  above <- mgcpd(X, ndraws = 19L, spectral_seed = 4L)
  expect_identical(above$method_used, "ws")
  expect_identical(above$n_retained, 0L)
  local_mocked_bindings(.mgcpd_adaptive_threshold = function(n) lam * (1 - 1e-6))
  set.seed(33)
  below <- mgcpd(X, ndraws = 19L, spectral_seed = 4L)
  expect_identical(below$method_used, "spectral")
  expect_identical(below$n_retained, 1L)
})

test_that("spectral arguments are validated on the spectral branch", {
  set.seed(32)
  X <- matrix(rt(200 * 20, df = 5), 200, 20) / sqrt(5 / 3)
  for (value in list(0, -1, 1.5, NA, "10", c(10, 20), Inf)) {
    expect_error(mgcpd(X, ndraws = value), "ndraws")
  }
  for (value in list(-1, 1.5, NA, "1", c(1, 2), Inf)) {
    expect_error(mgcpd(X, spectral_seed = value), "spectral_seed")
  }
})

test_that("explicit calibrations ignore spectral settings and reject unknown modes", {
  set.seed(1)
  Z <- matrix(rnorm(30 * 3), 30, 3)
  expect_no_error(mgcpd(Z, calibration = "ws", ndraws = 0, spectral_seed = -1))
  set.seed(1)
  expect_no_error(mgcpd(Z, calibration = "permutation", nperm = 9L,
                        ndraws = 0, spectral_seed = -1))
  expect_error(mgcpd(Z, calibration = "rule"), "arg")
  expect_error(mgcpd(Z, calibration = "spectral"), "arg")
  expect_error(mgcpd(Z, n_star = 10L), "unused argument")
  expect_error(mgcpd(Z, cutoff = 0.3), "unused argument")
})

test_that("adaptive p-values agree with the stored reference-implementation results", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  # fixtures/spectral_v4_reference.rds, element 'adaptive'
  # (generated by the reference implementation): M_S (legacy scan), lambda_max(K), the
  # number of retained eigenvectors, the branch and the p-value of the
  # reference implementation (v4lib.R: K4, spec4_draws, D = 1000) on n = 200
  # data sets with the same graph and draw seeds. p_signed and maxima_signed
  # are the reference set-up and loop with the factor's column signs fixed as
  # in the package; p_ref uses the reference factor unchanged.
  fixture <- readRDS(testthat::test_path("fixtures", "spectral_v4_reference.rds"))
  gen <- function(dist, n, d) switch(dist,
    normal = matrix(rnorm(n * d), n, d),
    t5 = matrix(rt(n * d, 5), n, d) / sqrt(5 / 3))
  for (case in fixture$adaptive) {
    set.seed(case$data_seed)
    Z <- gen(case$dist, case$n, case$d)
    set.seed(case$graph_seed)
    fit <- mgcpd(Z, spectral_seed = case$spectral_seed, scan_solver = "legacy")
    expect_identical(fit$method_used, case$method, info = case$name)
    expect_equal(fit$scan, case$M_S, tolerance = 1e-12, info = case$name)
    expect_equal(fit$tau, case$tau, info = case$name)
    expect_equal(fit$lambda_max_K, case$lambda_max, tolerance = 1e-10,
                 info = case$name)
    expect_identical(fit$n_retained, case$n_retained, info = case$name)
    expect_equal(fit$threshold, case$threshold, info = case$name)
    if (identical(case$method, "spectral")) {
      expect_identical(fit$pval, case$p_signed, info = case$name)
      expect_equal(fit$spectral$maxima, case$maxima_signed, tolerance = 1e-8,
                   info = case$name)
      # Monte Carlo agreement with the unchanged reference factor.
      se <- sqrt(2 * case$p_ref * (1 - case$p_ref) / 1000)
      expect_lt(abs(fit$pval - case$p_ref), 4 * se + 2 / 1001)
    } else {
      expect_fixture_close(fit$pval, case$p_signed, case$name, rtol = 1e-12)
    }
    set.seed(case$graph_seed)
    white <- mgcpd(Z, spectral_seed = case$spectral_seed)
    expect_identical(white$method_used, case$method, info = case$name)
    expect_equal(white$tau, case$tau, info = case$name)
    if (identical(case$method, "spectral")) {
      expect_identical(white$pval, case$p_signed, info = case$name)
    } else {
      expect_equal(white$pval, case$p_signed, tolerance = 1e-9, info = case$name)
    }
  }
})
