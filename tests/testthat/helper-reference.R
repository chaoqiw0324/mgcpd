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
