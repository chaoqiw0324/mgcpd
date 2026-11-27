# S3 methods for MGCPD results.

.mgcpd_calibration_text <- function(calibration, permutation = NULL,
                                    method_used = NULL, spectral = NULL) {
  method <- if (is.null(method_used)) calibration else method_used
  text <- if (identical(method, "ws")) {
    "WS tail approximation"
  } else if (identical(method, "permutation")) {
    if (!is.null(permutation$nperm)) {
      paste0("Monte Carlo permutation (B = ", permutation$nperm, ")")
    } else {
      "Monte Carlo permutation"
    }
  } else if (identical(method, "spectral")) {
    if (!is.null(spectral$ndraws)) {
      paste0("spectral approximation (D = ", spectral$ndraws, ")")
    } else {
      "spectral approximation"
    }
  } else {
    "not recorded"
  }
  if (identical(calibration, "adaptive")) {
    text <- paste0("adaptive -> ", text)
  }
  text
}

.mgcpd_print_run_info <- function(x) {
  cat("  calibration:",
      .mgcpd_calibration_text(x$calibration, x$permutation,
                              x$method_used, x$spectral), "\n")
  if (identical(x$calibration, "adaptive")) {
    thr <- x$threshold
    lam <- x$lambda_max_K
    thr_text <- if (is.null(thr) || is.na(thr)) "NA" else format(thr, digits = 4)
    if (is.null(lam) || is.na(lam)) {
      cat("  rule:        n = ", x$n, " < 200; lambda_max(K) not computed\n",
          sep = "")
    } else {
      cat("  rule:        lambda_max(K) = ", format(lam, digits = 4),
          if (lam <= thr) " <= " else " > ",
          "eps_n^2 = ", thr_text,
          "; retained eigenvectors = ", x$n_retained, "\n", sep = "")
    }
  }
  if (!is.null(x$n) && !is.null(x$dimension)) {
    cat("  data:       ", x$n, " observations x ", x$dimension, " variables\n",
        sep = "")
  } else if (!is.null(x$n)) {
    cat("  data:       ", x$n, " observations\n", sep = "")
  }
  if (!is.null(x$package_version)) {
    cat("  package:   ", x$package_version, "\n")
  }
  invisible(NULL)
}

.mgcpd_print_view_info <- function(x) {
  input <- if (is.null(x$input)) "data" else x$input
  if (identical(input, "data")) {
    cat("  s:        ", paste(x$s, collapse = ", "), "\n")
    cat("  distance: ", x$distance, "\n")
  } else {
    cat("  views:    ", x$S, " supplied ",
        if (identical(input, "graphs")) "graphs" else "distance matrices",
        "\n", sep = "")
  }
  if (!identical(input, "graphs")) {
    cat("  K:        ", x$K, " (", x$k_source, ")\n", sep = "")
    cat("  rho:      ", x$rho, "\n")
  }
  cat("  window:   [", x$n0, ", ", x$n1, "]\n", sep = "")
  invisible(NULL)
}

#' @export
#' @noRd
print.mgcpd_result <- function(x, ...) {
  cat("MGCPD change-point scan\n")
  cat("  statistic:", format(x$scan, digits = 7), "\n")
  cat("  tau_hat:  ", x$tau, "\n")
  cat("  p-value:  ", format(x$pval, digits = 7), "\n")
  .mgcpd_print_run_info(x)
  .mgcpd_print_view_info(x)
  invisible(x)
}

#' @export
#' @noRd
summary.mgcpd_result <- function(object, ...) {
  permutation <- object$permutation
  if (!is.null(permutation)) {
    permutation <- permutation[c("nperm", "exceedances", "seed", "rng_kind")]
  }
  spectral <- object$spectral
  if (!is.null(spectral)) {
    spectral <- spectral[setdiff(names(spectral), "maxima")]
  }
  out <- list(
    statistic = object$scan,
    tau = object$tau,
    p_value = object$pval,
    s = object$s,
    distance = object$distance,
    K = object$K,
    k_source = object$k_source,
    rho = object$rho,
    n0 = object$n0,
    n1 = object$n1,
    lambda = object$lambda,
    n = object$n,
    dimension = object$dimension,
    input = object$input,
    S = object$S,
    calibration = object$calibration,
    package_version = object$package_version,
    permutation = permutation,
    method_used = object$method_used,
    threshold = object$threshold,
    lambda_max_K = object$lambda_max_K,
    n_retained = object$n_retained,
    spectral = spectral,
    scan_solver = object$scan_solver,
    call = object$call
  )
  class(out) <- "summary.mgcpd_result"
  out
}

#' @export
#' @method print summary.mgcpd_result
#' @noRd
print.summary.mgcpd_result <- function(x, ...) {
  cat("MGCPD summary\n")
  cat("  statistic:", format(x$statistic, digits = 7), "\n")
  cat("  tau_hat:  ", x$tau, "\n")
  cat("  p-value:  ", format(x$p_value, digits = 7), "\n")
  .mgcpd_print_run_info(x)
  .mgcpd_print_view_info(x)
  invisible(x)
}
