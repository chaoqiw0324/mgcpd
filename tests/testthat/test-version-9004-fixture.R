test_that("legacy WS and permutation outputs equal the stored 0.0.0.9004 results", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  fixture <- readRDS(testthat::test_path("fixtures", "v9004_calibration.rds"))
  expect_identical(fixture$metadata$package_version, "0.0.0.9004")

  for (name in names(fixture$cases)) {
    case <- fixture$cases[[name]]
    set.seed(case$graph_seed)
    ws <- do.call(mgcpd, c(list(case$Z, calibration = "ws",
                                scan_solver = "legacy"), case$args))
    set.seed(case$graph_seed)
    perm <- do.call(mgcpd, c(
      list(case$Z, calibration = "permutation", nperm = case$nperm,
           permutation_seed = case$permutation_seed, scan_solver = "legacy"),
      case$args
    ))

    # Same maximizer and bounds; path and WS p-value within rounding error.
    expect_identical(ws$scan_solver, "legacy")
    expect_fixture_close(ws$T_all, case$ws$T_all, name)
    expect_fixture_close(ws$scan, case$ws$scan, name)
    expect_identical(ws$tau, case$ws$tau, info = name)
    expect_fixture_close(ws$pval, case$ws$pval, name, rtol = 1e-12)
    expect_identical(c(ws$K, ws$n0, ws$n1),
                     c(case$ws$K, case$ws$n0, case$ws$n1), info = name)
    expect_identical(ws$method_used, "ws")

    # Same permutation p-value and exceedance count (same orders); the
    # permuted maxima are evaluated by edge accumulation and agree with the
    # dense 0.0.0.9004 evaluation to rounding error.
    expect_fixture_close(perm$T_all, case$permutation$T_all, name)
    expect_fixture_close(perm$scan, case$permutation$scan, name)
    expect_identical(perm$tau, case$permutation$tau, info = name)
    expect_identical(perm$pval, case$permutation$pval, info = name)
    expect_identical(perm$permutation$exceedances,
                     case$permutation$permutation$exceedances, info = name)
    expect_identical(perm$permutation$nperm,
                     case$permutation$permutation$nperm, info = name)
    expect_identical(perm$permutation$seed,
                     case$permutation$permutation$seed, info = name)
    expect_equal(perm$permutation$maxima,
                 case$permutation$permutation$maxima,
                 tolerance = 1e-9, info = name)
    expect_identical(perm$method_used, "permutation")
  }
})

test_that("the default whitened solver reproduces the 0.0.0.9004 results", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  fixture <- readRDS(testthat::test_path("fixtures", "v9004_calibration.rds"))
  levels <- c(0.01, 0.05, 0.10)
  rel <- function(a, b) max(abs(a - b) / abs(b))

  for (name in names(fixture$cases)) {
    case <- fixture$cases[[name]]
    set.seed(case$graph_seed)
    ws <- do.call(mgcpd, c(list(case$Z, calibration = "ws"), case$args))
    set.seed(case$graph_seed)
    perm <- do.call(mgcpd, c(
      list(case$Z, calibration = "permutation", nperm = case$nperm,
           permutation_seed = case$permutation_seed),
      case$args
    ))

    # T_S path to 1e-9 relative; same maximizer, bounds and decisions.
    expect_identical(ws$scan_solver, "whitened")
    expect_lt(rel(ws$T_all, case$ws$T_all), 1e-9)
    expect_lt(rel(ws$scan, case$ws$scan), 1e-9)
    expect_identical(ws$tau, case$ws$tau, info = name)
    expect_identical(c(ws$K, ws$n0, ws$n1),
                     c(case$ws$K, case$ws$n0, case$ws$n1), info = name)
    expect_equal(ws$pval, case$ws$pval, tolerance = 1e-9, info = name)
    expect_identical(ws$pval <= levels, case$ws$pval <= levels, info = name)

    expect_lt(rel(perm$T_all, case$permutation$T_all), 1e-9)
    expect_identical(perm$tau, case$permutation$tau, info = name)
    expect_identical(perm$pval <= levels, case$permutation$pval <= levels,
                     info = name)
    expect_identical(perm$permutation$exceedances,
                     case$permutation$permutation$exceedances, info = name)
  }
})
