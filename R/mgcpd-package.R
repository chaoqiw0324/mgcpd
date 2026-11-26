#' mgcpd: Multi-Graph Change-Point Detection
#'
#' The package exports one function, \code{\link{mgcpd}}, with print, summary
#' and plot methods for its result. See \code{vignette("mgcpd")} for a worked
#' example.
#'
#' @useDynLib mgcpd, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom RSpectra eigs_sym
#' @importFrom MASS ginv
#' @importFrom graphics plot
#' @importFrom stats dist dnorm integrate median pchisq pnorm rnorm
#' @keywords internal
"_PACKAGE"
