test_that("graph construction has explicit parameters and no dtype global", {
  ns <- asNamespace("mgcpd")
  expect_false(exists("dtype", envir = ns, inherits = FALSE))

  f <- get(".mgcpd_build_view_graphs", envir = ns)
  expect_true(all(
    c("powers", "distance", "rho", "p", "ties.method") %in%
      names(formals(f))
  ))
  expect_identical(formals(f)$distance, "manhattan")
  expect_equal(eval(formals(f)$rho), 0.3)
})

test_that("public export surface is only mgcpd", {
  expect_identical(getNamespaceExports("mgcpd"), "mgcpd")
})
