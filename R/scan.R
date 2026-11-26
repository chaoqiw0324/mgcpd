# Extracted from the current approved L3 MGCPD implementation.
# Source: inst/provenance/cluster_ablation_L3.R
# Statistical semantics intentionally preserved; formatting normalized by deparse().

.mgcpd_scan_variant <- 
function (U, Wq, view_idx, n0, n1, N0, covariance = c("full", "diagonal", "identity")) 
{
    covariance <- match.arg(covariance)
    S_use <- length(view_idx)
    n_scan <- n1 - n0 + 1L
    W_1 <- Wq$W_1[view_idx]
    tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
    tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]
    T_all <- rep(NA_real_, n_scan)
    for (idx in seq_len(n_scan)) {
        t <- n0 + idx - 1L
        means <- .mgcpd_compute_means(t, N0, W_1)
        v_S <- c(U$U_x[idx, view_idx] - means$mu_x, U$U_y[idx, view_idx] - means$mu_y)
        covs <- .mgcpd_compute_covariances(t, N0, tW_2, tW_3, S_use)
        Sigma <- covs$Sigma_S
        T_all[idx] <- tryCatch({
            if (covariance == "full") {
                as.numeric(t(v_S) %*% MASS::ginv(Sigma) %*% v_S)
            }
            else if (covariance == "diagonal") {
                d0 <- diag(Sigma)
                inv_diag <- ifelse(abs(d0) > 1e-12, 1/d0, 0)
                sum(v_S^2 * inv_diag)
            }
            else {
                sum(v_S^2)
            }
        }, error = function(e) NA_real_)
    }
    scan <- suppressWarnings(max(T_all, na.rm = TRUE))
    if (!is.finite(scan)) 
        scan <- NA_real_
    tau_hat <- if (all(is.na(T_all))) 
        NA_integer_
    else which.max(T_all) + n0 - 1L
    pval <- .mgcpd_ws_pvalue_ts(scan, n0, n1, N0, S_use)
    list(scan = scan, tau = tau_hat, pval = pval, T_all = T_all)
}

.mgcpd_scan_wdiff_max <- 
function (U, Wq, view_idx, n0, n1, N0) 
{
    S_use <- length(view_idx)
    n_scan <- n1 - n0 + 1L
    W_1 <- Wq$W_1[view_idx]
    tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
    tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]
    T_w_all <- T_diff_all <- rep(NA_real_, n_scan)
    for (idx in seq_len(n_scan)) {
        t <- n0 + idx - 1L
        means <- .mgcpd_compute_means(t, N0, W_1)
        v_w <- U$U_w[idx, view_idx] - means$mu_w
        v_d <- U$U_diff[idx, view_idx] - means$mu_diff
        covs <- .mgcpd_compute_covariances(t, N0, tW_2, tW_3, S_use)
        T_w_all[idx] <- tryCatch(as.numeric(t(v_w) %*% MASS::ginv(covs$Sigma_w) %*% v_w), error = function(e) NA_real_)
        T_diff_all[idx] <- tryCatch(as.numeric(t(v_d) %*% MASS::ginv(covs$Sigma_diff) %*% v_d), error = function(e) NA_real_)
    }
    scan_w <- suppressWarnings(max(T_w_all, na.rm = TRUE))
    scan_diff <- suppressWarnings(max(T_diff_all, na.rm = TRUE))
    if (!is.finite(scan_w)) 
        scan_w <- NA_real_
    if (!is.finite(scan_diff)) 
        scan_diff <- NA_real_
    tau_w <- if (all(is.na(T_w_all))) 
        NA_integer_
    else which.max(T_w_all) + n0 - 1L
    tau_diff <- if (all(is.na(T_diff_all))) 
        NA_integer_
    else which.max(T_diff_all) + n0 - 1L
    T_max_all <- pmax(T_w_all, T_diff_all, na.rm = FALSE)
    scan_max <- suppressWarnings(max(T_max_all, na.rm = TRUE))
    if (!is.finite(scan_max)) 
        scan_max <- NA_real_
    tau_max <- if (all(is.na(T_max_all))) 
        NA_integer_
    else which.max(T_max_all) + n0 - 1L
    pval_w <- .mgcpd_ws_pvalue_tw(scan_w, n0, n1, N0, S_use)
    pval_diff <- .mgcpd_ws_pvalue_tdiff(scan_diff, n0, n1, N0, S_use)
    pval_max <- .mgcpd_ws_pvalue_tmax(scan_max, n0, n1, N0, S_use)
    list(scan_w = scan_w, tau_w = tau_w, pval_w = pval_w, scan_diff = scan_diff, tau_diff = tau_diff, 
        pval_diff = pval_diff, scan_max = scan_max, tau_max = tau_max, pval_max = pval_max)
}

.mgcpd_fixed_split <- 
function (U, Wq, view_idx, tau0, n0, N0) 
{
    S_use <- length(view_idx)
    W_1 <- Wq$W_1[view_idx]
    tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
    tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]
    idx_tau <- tau0 - n0 + 1L
    if (idx_tau < 1L || idx_tau > nrow(U$U_x)) {
        stop("tau0 is outside the computed scan grid.")
    }
    means <- .mgcpd_compute_means(tau0, N0, W_1)
    v_S <- c(U$U_x[idx_tau, view_idx] - means$mu_x, U$U_y[idx_tau, view_idx] - means$mu_y)
    covs <- .mgcpd_compute_covariances(tau0, N0, tW_2, tW_3, S_use)
    stat <- tryCatch(as.numeric(t(v_S) %*% MASS::ginv(covs$Sigma_S) %*% v_S), error = function(e) NA_real_)
    pval <- if (is.na(stat)) 
        NA_real_
    else pchisq(stat, df = 2 * S_use, lower.tail = FALSE)
    list(scan = stat, tau = tau0, pval = min(max(pval, 0), 1))
}

