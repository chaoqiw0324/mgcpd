test_that("finite-n WS boundary contract matches approved L3 semantics", {
  joint <- mgcpd:::.mgcpd_ws_pvalue_ts
  tmax <- mgcpd:::.mgcpd_ws_pvalue_tmax

  expect_true(is.na(joint(0, 20, 180, 200, 4)))
  expect_true(is.na(tmax(0, 20, 180, 200, 4)))

  expect_equal(joint(2, 20, 180, 200, 4), 0.3380588, tolerance = 1e-6)
  expect_equal(joint(5, 20, 180, 200, 4), 1, tolerance = 1e-12)
  expect_equal(joint(10, 20, 180, 200, 4), 1, tolerance = 1e-12)
  expect_equal(tmax(2, 20, 180, 200, 4), 1, tolerance = 1e-12)
  expect_equal(tmax(5, 20, 180, 200, 4), 1, tolerance = 1e-12)
  expect_equal(tmax(10, 20, 180, 200, 4), 0.9718158, tolerance = 1e-6)
})

test_that("default scan window is current-paper 10%-90%", {
  expect_identical(
    mgcpd:::.mgcpd_scan_window(200L),
    c(n0 = 20, n1 = 180)
  )
  expect_identical(
    mgcpd:::.mgcpd_scan_window(40L),
    c(n0 = 4, n1 = 36)
  )
})
