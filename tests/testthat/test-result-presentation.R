test_that("print and summary identify calibration and run settings", {
  set.seed(113)
  fit <- mgcpd(matrix(rnorm(24 * 3), nrow = 24), s = 1L, k = 4L,
               calibration = "ws")
  sm <- summary(fit)

  expect_output(print(fit), "WS tail approximation")
  expect_output(print(sm), "WS tail approximation")
  expect_output(print(fit), "24 observations x 3 variables", fixed = TRUE)
  expect_identical(sm$calibration, "ws")
  expect_identical(sm$n, fit$n)
  expect_identical(sm$dimension, fit$dimension)
  expect_identical(sm$package_version, fit$package_version)
  expect_identical(sm$call, fit$call)
  expect_null(sm$permutation)
})

test_that("permutation summaries give B without retaining complete draws", {
  set.seed(114)
  fit <- mgcpd(matrix(rnorm(18 * 2), nrow = 18), s = 1L, k = 3L,
               calibration = "permutation", nperm = 9L,
               permutation_seed = 115)
  sm <- summary(fit)

  expect_output(print(fit), "Monte Carlo permutation (B = 9)", fixed = TRUE)
  expect_output(print(sm), "Monte Carlo permutation (B = 9)", fixed = TRUE)
  expect_identical(sm$p_value, fit$pval)
  expect_identical(sm$permutation$nperm, fit$permutation$nperm)
  expect_identical(sm$permutation$exceedances, fit$permutation$exceedances)
  expect_identical(sm$permutation$seed, fit$permutation$seed)
  expect_false("maxima" %in% names(sm$permutation))
  expect_length(fit$permutation$maxima, 9L)
})

test_that("adaptive results print the selected p-value and the rule quantities", {
  set.seed(118)
  small <- mgcpd(matrix(rnorm(30 * 3), nrow = 30), nperm = 19L,
                 permutation_seed = 1L)
  expect_output(print(small), "adaptive -> Monte Carlo permutation (B = 19)",
                fixed = TRUE)
  expect_output(print(small), "n = 30 < 200", fixed = TRUE)
  sm <- summary(small)
  expect_identical(sm$method_used, "permutation")
  expect_identical(sm$threshold, small$threshold)
  expect_output(print(sm), "adaptive -> Monte Carlo permutation", fixed = TRUE)

  set.seed(119)
  X <- matrix(rt(200 * 20, df = 5), 200, 20) / sqrt(5 / 3)
  set.seed(120)
  spec <- mgcpd(X, ndraws = 49L, spectral_seed = 2L)
  sm <- summary(spec)
  expect_identical(spec$method_used, "spectral")
  expect_output(print(spec), "adaptive -> spectral approximation (D = 49)",
                fixed = TRUE)
  expect_output(print(spec), "> eps_n^2 =", fixed = TRUE)
  expect_output(print(sm), "retained eigenvectors = ", fixed = TRUE)
  expect_false("maxima" %in% names(sm$spectral))
  expect_identical(sm$spectral$exceedances, spec$spectral$exceedances)
  expect_identical(sm$n_retained, spec$n_retained)
  expect_identical(sm$lambda_max_K, spec$lambda_max_K)

  set.seed(121)
  Z <- matrix(rnorm(200 * 50), 200, 50)
  set.seed(122)
  tail_fit <- mgcpd(Z, ndraws = 49L)
  expect_identical(tail_fit$method_used, "ws")
  expect_output(print(tail_fit), "adaptive -> WS tail approximation", fixed = TRUE)
  expect_output(print(tail_fit), "<= eps_n^2 =", fixed = TRUE)
})

test_that("plot returns actual observation positions and leaves the fit unchanged", {
  set.seed(116)
  fit <- mgcpd(matrix(rnorm(24 * 3), nrow = 24),
               s = 1L, k = 4L, scan_range = c(0.2, 0.8))
  original <- fit
  rng <- .Random.seed
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)

  plotted <- plot(fit, col = "navy", main = "Custom title", mark = FALSE)

  expect_equal(range(plotted$position), c(5, 19))
  expect_identical(plotted$statistic, fit$T_all)
  expect_equal(plotted$position[which.max(plotted$statistic)], fit$tau)
  expect_identical(fit, original)
  expect_identical(.Random.seed, rng)
  expect_true(file.exists(path))
})

test_that("plot rejects unavailable or inconsistent scan information", {
  set.seed(117)
  fit <- mgcpd(matrix(rnorm(24 * 2), nrow = 24), s = 1L, k = 4L)
  expect_error(plot(fit, y = 1), "y is not used")
  expect_error(plot(fit, mark = NA), "mark")

  fit$T_all <- fit$T_all[-1]
  expect_error(plot(fit), "one numeric value per candidate")
  fit$T_all <- rep(NA_real_, fit$n1 - fit$n0 + 1)
  expect_error(plot(fit), "No finite scan statistics")
})
