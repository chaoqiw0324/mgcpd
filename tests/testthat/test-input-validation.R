test_that("data requires a real numeric matrix or numeric data.frame", {
  bad_data <- list(
    seq_len(24),
    as.list(seq_len(24)),
    matrix("1", 8, 3),
    matrix(TRUE, 8, 3),
    matrix(1 + 1i, 8, 3),
    array(seq_len(24), dim = c(6, 2, 2)),
    data.frame(value = seq_len(8), group = letters[seq_len(8)]),
    data.frame(value = factor(seq_len(8)))
  )
  for (data in bad_data) {
    expect_error(mgcpd(data), "data|numeric|matrix")
  }

  expect_error(mgcpd(matrix(1, 5, 2)), "rows")
  expect_error(mgcpd(matrix(numeric(), 8, 0)), "column")
})

test_that("missing and non-finite observations are rejected before graph construction", {
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    Z <- matrix(seq_len(24), 8, 3)
    Z[1, 1] <- value
    expect_error(mgcpd(Z), "finite")
  }
  expect_error(mgcpd(matrix(0, 8, 2)), "bandwidth")
})

test_that("power views are finite distinct positive integers within integer range", {
  Z <- matrix(seq_len(24), 8, 3)
  bad_powers <- list(
    NULL, numeric(), "1", TRUE, NA_real_, NaN, Inf,
    0, -1, 1.5, 2^31, 1e100, 1 + 1i, c(1, 1)
  )
  for (powers in bad_powers) {
    expect_error(mgcpd(Z, s = powers), "s |integers|powers|distinct|duplicate")
  }
})

test_that("scalar numeric parameters reject malformed types and lengths", {
  Z <- matrix(seq_len(24), 8, 3)
  bad_scalars <- list(
    "1", TRUE, NULL, numeric(), NA_real_, NaN, Inf,
    c(0.2, 0.3), 1 + 1i, list(1)
  )
  for (parameter in c("lambda", "rho", "p")) {
    for (value in bad_scalars) {
      arguments <- list(data = Z)
      arguments[parameter] <- list(value)
      expect_error(do.call(mgcpd, arguments), parameter)
    }
  }
})

test_that("graph degree has integer and sample-size bounds", {
  Z <- matrix(seq_len(24), 8, 3)
  bad_degrees <- list(
    "2", TRUE, numeric(), NA_real_, NaN, Inf,
    c(2, 3), 1 + 1i, list(2), 0, -1, 1.5, 8, 2^31
  )
  for (degree in bad_degrees) {
    expect_error(mgcpd(Z, k = degree), "k")
  }
  expect_error(mgcpd(Z, lambda = 0), "lambda")
  expect_error(mgcpd(Z, rho = -0.1), "rho")
  expect_error(mgcpd(Z, rho = 1.1), "rho")
  expect_error(mgcpd(Z, p = 0), "p")
})

test_that("rank tie handling requires one supported method", {
  Z <- matrix(seq_len(24), 8, 3)
  for (method in list(NULL, character(), NA_character_, TRUE, 1,
                      c("random", "first"), "unsupported")) {
    expect_error(mgcpd(Z, ties.method = method), "ties.method")
  }
})

test_that("scan proportions must define at least two admissible split positions", {
  Z <- matrix(seq_len(48), 24, 2)
  bad_ranges <- list(
    NULL, numeric(), "0.1", c(NA_real_, 0.9), c(0.1, Inf),
    c(0, 0.9), c(0.1, 1), c(0.9, 0.1), c(0.1, 0.1),
    c(0.1, 0.5, 0.9), c(0.501, 0.502), c(0.01, 0.02),
    c(0.98, 0.99), c(0.49, 0.51), c(0.1 + 1i, 0.9)
  )
  for (scan_range in bad_ranges) {
    expect_error(mgcpd(Z, scan_range = scan_range), "scan_range")
  }
})

test_that("overflow in a power view or distance produces an actionable error", {
  expect_error(
    mgcpd(matrix(1e100, 8, 1), s = 4L),
    "finite|overflow|power"
  )

  Z <- matrix(seq(-1, 1, length.out = 24) * 1e308, ncol = 1)
  expect_error(mgcpd(Z, s = 1L), "finite|overflow|distance")
})

test_that("finite distances with overflowing kernel arithmetic are rejected", {
  Z <- matrix(seq_len(24) * 1e160, ncol = 1)
  expect_error(mgcpd(Z, s = 1L), "kernel|finite|overflow")
})
