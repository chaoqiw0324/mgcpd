test_that("the documented teaching data load and run through the public API", {
  example_env <- new.env(parent = emptyenv())
  data("mgcpd_example", package = "mgcpd", envir = example_env)
  example <- example_env$mgcpd_example

  expect_named(example, c("data", "true_tau", "description"))
  expect_true(is.matrix(example$data))
  expect_type(example$data, "double")
  expect_identical(dim(example$data), c(60L, 4L))
  expect_identical(colnames(example$data), paste0("x", 1:4))
  expect_true(all(is.finite(example$data)))
  expect_identical(example$true_tau, 30L)
  expect_match(example$description, "teaching data")
  expect_match(example$description, "not a result reported")

  set.seed(27)
  fit <- mgcpd(example$data)
  expect_s3_class(fit, "mgcpd_result")
  expect_identical(fit$n, 60L)
  expect_identical(fit$dimension, 4L)
  expect_true(is.finite(fit$scan))
  expect_true(fit$tau >= fit$n0 && fit$tau <= fit$n1)
  expect_true(is.finite(fit$pval) && fit$pval >= 0 && fit$pval <= 1)
})
