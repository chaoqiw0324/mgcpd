#' Plot an MGCPD scan
#'
#' Draw the joint scan statistic at the candidate split positions and optionally
#' mark the estimated split. The plot uses the fitted scan values and does not
#' calculate a critical value or confidence interval.
#'
#' @param x An object of class \code{mgcpd_result} returned by \code{mgcpd()}.
#' @param y Unused; must be \code{NULL}.
#' @param ... Further graphical arguments passed to \code{graphics::plot()}.
#' @param type Plot type passed to \code{graphics::plot()}; default is \code{"l"}.
#' @param xlab,ylab Axis labels.
#' @param main Plot title.
#' @param mark Whether to draw a vertical line at the fitted \code{tau}.
#' @param change.col,change.lty Colour and line type for the estimated split.
#' @return Invisibly, a data.frame with \code{position} and \code{statistic}
#'   columns containing the plotted candidate positions and scan values.
#' @details
#' A split at position \code{t} separates rows \code{1:t} and
#' \code{(t+1):n}. The horizontal positions are \code{seq.int(x$n0, x$n1)};
#' they are observation indices, not offsets within \code{x$T_all}.
#' A marked maximizer does not by itself determine statistical significance.
#' @examples
#' data("mgcpd_example")
#' set.seed(27)
#' fit <- mgcpd(mgcpd_example$data)
#' plot(fit)
#' @export
plot.mgcpd_result <- function(
    x, y = NULL, ...,
    type = "l",
    xlab = "Candidate split position",
    ylab = "Joint scan statistic",
    main = "MGCPD change-point scan",
    mark = TRUE,
    change.col = "firebrick",
    change.lty = 2
) {
  if (!inherits(x, "mgcpd_result")) {
    stop("x must be an mgcpd_result object.")
  }
  if (!is.null(y)) {
    stop("y is not used when plotting an mgcpd_result.")
  }
  if (!is.logical(mark) || length(mark) != 1L || is.na(mark)) {
    stop("mark must be TRUE or FALSE.")
  }
  bounds <- c(x$n0, x$n1)
  if (!is.numeric(bounds) || length(bounds) != 2L ||
      any(!is.finite(bounds)) || any(bounds != floor(bounds)) ||
      bounds[[1L]] < 1 || bounds[[1L]] > bounds[[2L]]) {
    stop("x must contain valid integer scan bounds n0 and n1.")
  }
  positions <- seq.int(bounds[[1L]], bounds[[2L]])
  values <- x$T_all
  if (!is.numeric(values) || length(values) != length(positions)) {
    stop("T_all must have one numeric value per candidate split position.")
  }
  if (any(!is.finite(values) & !is.na(values))) {
    stop("T_all must contain finite values or NA.")
  }
  if (!any(is.finite(values))) {
    stop("No finite scan statistics to plot.")
  }
  if (mark && (!is.numeric(x$tau) || length(x$tau) != 1L ||
               (!is.na(x$tau) &&
                (!is.finite(x$tau) || !x$tau %in% positions)))) {
    stop("tau must be an admissible candidate split position or NA.")
  }
  graphics::plot(positions, values, type = type, xlab = xlab,
                 ylab = ylab, main = main, ...)
  if (mark && !is.na(x$tau)) {
    graphics::abline(v = x$tau, col = change.col, lty = change.lty)
  }
  invisible(data.frame(position = positions, statistic = values))
}
