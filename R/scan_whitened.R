# Whitened evaluation of the joint scan statistic (scan_solver = "whitened";
# added in 0.0.0.9005, the default from 0.0.0.9006).
#
# The L3 scan (.mgcpd_scan_variant, R/scan.R) evaluates
#   T_S(t) = v_S' ginv(Sigma_S(t)) v_S
# with the 2S x 2S covariance at every candidate split.  The whitened form
# evaluates the same quantity in its block-diagonalised form
#   T_S(t) = v_w' Bw^{-1} v_w / g_w(t) + v_d' tW3^{-1} v_d / g_d(t),
# using one Cholesky-based inverse of the S x S matrices Bw and tW3 (with the
# generalized inverse as fallback for singular graphs).  On the default graphs
# the two forms agree to about 1e-12 relative; they differ when ginv truncates
# small singular values on nearly collinear views (the raw-scale 2S x 2S
# covariance then has a condition number above the ginv tolerance, while the
# whitened S x S blocks stay well conditioned).  The L3 form is kept as
# scan_solver = "legacy".

.mgcpd_scan_whitened <- function(U, func, n0, n1, n) {
  tt <- seq.int(n0, n1)
  W1 <- func$W1
  mux <- outer(tt * (tt - 1) / (n * (n - 1)), W1)
  muy <- outer((n - tt) * (n - tt - 1) / (n * (n - 1)), W1)
  vw <- ((n - tt - 1) / (n - 2)) * (U$U_x - mux) +
    ((tt - 1) / (n - 2)) * (U$U_y - muy)
  vd <- (U$U_x - U$U_y) - (mux - muy)
  g <- .mgcpd_gfac(n, tt)
  Tw <- rowSums((vw %*% func$Bi) * vw) / g$gw
  Td <- rowSums((vd %*% func$Di) * vd) / g$gd
  T_all <- Tw + Td
  T_all[!is.finite(T_all)] <- NA_real_
  scan <- suppressWarnings(max(T_all, na.rm = TRUE))
  if (!is.finite(scan)) scan <- NA_real_
  tau <- if (all(is.na(T_all))) NA_integer_ else which.max(T_all) + n0 - 1L
  list(scan = scan, tau = tau, T_all = T_all)
}
