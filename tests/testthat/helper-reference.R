load_functions_only <- function(path, envir) {
  for (ex in parse(path)) {
    if (is.call(ex) &&
        as.character(ex[[1]]) %in% c("<-", "=") &&
        is.symbol(ex[[2]]) &&
        is.call(ex[[3]]) &&
        identical(ex[[3]][[1]], as.name("function"))) {
      eval(ex, envir)
    }
  }
  invisible(envir)
}

# Compare each finite reference value on its own scale, including tiny p-values.
expect_fixture_close <- function(actual, expected, case, rtol = 1e-13) {
  expect_length(actual, length(expected))
  close <- is.finite(actual) & abs(actual - expected) <= rtol * abs(expected)
  i <- match(FALSE, close)
  expect_true(all(close), info = sprintf(
    "%s[%d]: actual %.17g, reference %.17g, relative tolerance %g",
    case, i, actual[i], expected[i], rtol
  ))
}

reference_l3 <- function() {
  path <- system.file(
    "provenance", "cluster_ablation_L3.R",
    package = "mgcpd"
  )
  stopifnot(nzchar(path))
  e <- new.env(parent = globalenv())
  load_functions_only(path, e)
  e$dtype <- "manhattan"
  e
}
