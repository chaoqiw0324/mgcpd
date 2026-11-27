fit_fields <- c("scan", "tau", "pval", "T_all", "method_used",
                "threshold", "lambda_max_K", "n_retained", "S", "n0", "n1")

expect_same_fit <- function(a, b) {
  for (field in fit_fields) {
    expect_identical(a[[field]], b[[field]], info = field)
  }
  expect_identical(a$permutation$maxima, b$permutation$maxima)
  expect_identical(a$spectral$maxima, b$spectral$maxima)
}

power_distances <- function(z, powers = 1:4, as_dist = FALSE) {
  lapply(powers, function(s) {
    d <- stats::dist(z^s, method = "manhattan")
    if (as_dist) d else as.matrix(d)
  })
}

small_data <- function() {
  set.seed(20261027)
  z <- matrix(rnorm(40 * 4), nrow = 40)
  z[21:40, ] <- z[21:40, ] + 1
  z
}

test_that("distances of the power views reproduce the default call", {
  z <- small_data()
  set.seed(27)
  ref <- mgcpd(z, nperm = 199L, permutation_seed = 42L)
  for (as_dist in c(FALSE, TRUE)) {
    set.seed(27)
    fit <- mgcpd(distances = power_distances(z, as_dist = as_dist),
                 nperm = 199L, permutation_seed = 42L)
    expect_same_fit(fit, ref)
    expect_identical(fit$K, ref$K)
    expect_identical(fit$input, "distances")
  }
  expect_identical(ref$input, "data")

  for (calibration in c("ws", "permutation")) {
    set.seed(5)
    ref_c <- mgcpd(z, s = c(1, 3), k = 7, rho = 0.5,
                   calibration = calibration, nperm = 99L,
                   scan_solver = "legacy")
    set.seed(5)
    fit_c <- mgcpd(distances = power_distances(z, c(1, 3)), k = 7, rho = 0.5,
                   calibration = calibration, nperm = 99L,
                   scan_solver = "legacy")
    expect_same_fit(fit_c, ref_c)
  }
})

test_that("graphs built from the power views reproduce the default call", {
  z <- small_data()
  set.seed(27)
  ref <- mgcpd(z, nperm = 199L, permutation_seed = 42L)
  set.seed(27)
  g <- mgcpd:::.mgcpd_build_view_graphs(z, 1:4, K = ref$K)
  fit <- mgcpd(graphs = g, nperm = 199L, permutation_seed = 42L)
  expect_same_fit(fit, ref)
  expect_null(fit$K)
  expect_null(fit$rho)
  expect_null(fit$s)
  expect_identical(fit$input, "graphs")
})

test_that("supplied distances reproduce the adaptive p-value for n >= 200", {
  set.seed(1)
  x <- matrix(rt(220 * 8, df = 5), nrow = 220)
  set.seed(2)
  ref <- mgcpd(x, ndraws = 99L, spectral_seed = 3L)
  set.seed(2)
  fit <- mgcpd(distances = power_distances(x), ndraws = 99L, spectral_seed = 3L)
  expect_same_fit(fit, ref)
  expect_false(is.na(fit$lambda_max_K))
})

test_that("a single distance matrix or graph gives one view", {
  z <- small_data()
  d <- stats::dist(z, method = "euclidean")
  set.seed(3)
  ref <- mgcpd(z, s = 1, distance = "euclidean", calibration = "ws")
  set.seed(3)
  fit <- mgcpd(distances = d, calibration = "ws")
  expect_same_fit(fit, ref)
  expect_identical(fit$S, 1L)

  set.seed(3)
  g <- mgcpd:::.mgcpd_build_distance_graphs(list(as.matrix(d)), K = ref$K)
  fit_g <- mgcpd(graphs = g[[1]], calibration = "ws")
  expect_same_fit(fit_g, ref)
})

test_that("exactly one input is required and unused settings are refused", {
  z <- small_data()
  d <- power_distances(z)
  g <- mgcpd:::.mgcpd_build_distance_graphs(d, K = 13L)
  expect_error(mgcpd(), "exactly one")
  expect_error(mgcpd(z, distances = d), "exactly one")
  expect_error(mgcpd(distances = d, graphs = g), "exactly one")
  expect_error(mgcpd(distances = d, s = 1:2), "not used")
  expect_error(mgcpd(distances = d, distance = "euclidean"), "not used")
  expect_error(mgcpd(distances = d, p = 3), "not used")
  for (argument in c("k", "lambda", "rho", "ties.method")) {
    value <- switch(argument, k = 5, lambda = 0.5, rho = 0.1,
                    ties.method = "first")
    arguments <- list(graphs = g, value)
    names(arguments)[2] <- argument
    expect_error(do.call(mgcpd, arguments), argument)
  }
  expect_no_error(mgcpd(distances = d, k = 5, rho = 0.1,
                        ties.method = "first", calibration = "ws"))
})

test_that("supplied matrices are validated", {
  z <- small_data()
  d <- as.matrix(stats::dist(z))
  g <- mgcpd:::.mgcpd_build_distance_graphs(list(d), K = 13L)[[1]]
  expect_error(mgcpd(distances = "a"), "matrix, a dist object")
  expect_error(mgcpd(distances = list()), "non-empty")
  expect_error(mgcpd(distances = list(d[, -1])), "square")
  expect_error(mgcpd(distances = list(d[1:5, 1:5])), "at least 6")
  expect_error(mgcpd(distances = list(d, d[-1, -1])), "same number of rows")
  bad <- d
  bad[1, 2] <- NA
  expect_error(mgcpd(distances = bad), "finite")
  expect_error(mgcpd(distances = d + upper.tri(d)), "symmetric")
  expect_error(mgcpd(distances = -d), "nonnegative")
  expect_error(mgcpd(distances = matrix(0, 40, 40)), "bandwidth")
  expect_error(mgcpd(graphs = g + diag(40)), "zero diagonal")
  expect_error(mgcpd(graphs = matrix(0, 40, 40)), "at least one edge")
  expect_error(mgcpd(graphs = -g), "nonnegative")
})

test_that("results from supplied matrices print and summarise", {
  z <- small_data()
  set.seed(4)
  fit_d <- mgcpd(distances = power_distances(z), calibration = "ws")
  fit_g <- mgcpd(graphs = mgcpd:::.mgcpd_build_distance_graphs(
    power_distances(z), K = 13L), calibration = "ws")
  expect_output(print(fit_d), "4 supplied distance matrices")
  expect_output(print(fit_d), "K:")
  expect_output(print(fit_g), "4 supplied graphs")
  out_g <- capture.output(print(summary(fit_g)))
  expect_false(any(grepl("K:|rho:|distance:", out_g)))
  expect_true(any(grepl("40 observations$", out_g)))
  expect_identical(summary(fit_g)$input, "graphs")
  expect_silent(plot(fit_g))
})
