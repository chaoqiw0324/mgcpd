# Extracted from the current approved L3 MGCPD implementation.
# Source: inst/provenance/cluster_ablation_L3.R
# Statistical semantics intentionally preserved; formatting normalized by deparse().

.mgcpd_compute_w_quantities <- 
function (R_list, N0, S_use) 
{
    W_1 <- numeric(S_use)
    W_2 <- W_3 <- tW_2 <- tW_3 <- matrix(0, S_use, S_use)
    for (s in seq_len(S_use)) W_1[s] <- sum(R_list[[s]])
    for (s in seq_len(S_use)) {
        rs <- rowSums(R_list[[s]])
        for (sp in seq_len(S_use)) {
            rsp <- rowSums(R_list[[sp]])
            W_2[s, sp] <- sum(R_list[[s]] * R_list[[sp]])
            W_3[s, sp] <- sum(rs * rsp)
            tW_2[s, sp] <- W_2[s, sp] - W_1[s] * W_1[sp]/(N0 * (N0 - 1))
            tW_3[s, sp] <- W_3[s, sp] - W_1[s] * W_1[sp]/N0
        }
    }
    list(W_1 = W_1, tW_2 = tW_2, tW_3 = tW_3)
}

.mgcpd_compute_means <- 
function (t, N0, W_1) 
{
    list(mu_x = t * (t - 1)/(N0 * (N0 - 1)) * W_1, mu_y = (N0 - t) * (N0 - t - 1)/(N0 * (N0 - 1)) * W_1, 
        mu_w = (t - 1) * (N0 - t - 1)/((N0 - 1) * (N0 - 2)) * W_1, mu_diff = (2 * t - N0)/N0 * W_1)
}

.mgcpd_compute_covariances <- 
function (t, N0, tW_2, tW_3, S_use) 
{
    C_t <- (2 * t * (N0 - t))/(N0 * (N0 - 1) * (N0 - 2) * (N0 - 3))
    Sigma_S <- matrix(0, 2 * S_use, 2 * S_use)
    for (s in seq_len(S_use)) {
        for (sp in seq_len(S_use)) {
            Sigma_S[s, sp] <- C_t * (t - 1) * ((N0 - t - 1) * tW_2[s, sp] + 2 * (t - 2) * tW_3[s, sp])
            Sigma_S[S_use + s, S_use + sp] <- C_t * (N0 - t - 1) * ((t - 1) * tW_2[s, sp] + 2 * (N0 - 
                t - 2) * tW_3[s, sp])
            cov_xy <- C_t * (t - 1) * (N0 - t - 1) * (tW_2[s, sp] - 2 * tW_3[s, sp])
            Sigma_S[s, S_use + sp] <- cov_xy
            Sigma_S[S_use + s, sp] <- cov_xy
        }
    }
    Sigma_w <- matrix(0, S_use, S_use)
    Sigma_diff <- matrix(0, S_use, S_use)
    for (s in seq_len(S_use)) {
        for (sp in seq_len(S_use)) {
            Sigma_w[s, sp] <- (2 * t * (N0 - t) * (t - 1) * (N0 - t - 1))/(N0 * (N0 - 1) * (N0 - 2) * 
                (N0 - 3)) * (tW_2[s, sp] - 2/(N0 - 2) * tW_3[s, sp])
            Sigma_diff[s, sp] <- (4 * t * (N0 - t))/(N0 * (N0 - 1)) * tW_3[s, sp]
        }
    }
    list(Sigma_S = Sigma_S, Sigma_w = Sigma_w, Sigma_diff = Sigma_diff)
}

.mgcpd_compute_u_arrays <- 
function (R_list, n0, n1, N0) 
{
    S_use <- length(R_list)
    n_scan <- n1 - n0 + 1L
    U_x <- U_y <- U_w <- U_diff <- matrix(0, n_scan, S_use)
    for (s in seq_len(S_use)) {
        R_s <- R_list[[s]]
        ux <- sum(R_s[1:n0, 1:n0])
        uy <- sum(R_s[(n0 + 1):N0, (n0 + 1):N0])
        U_x[1, s] <- ux
        U_y[1, s] <- uy
        U_w[1, s] <- ((N0 - n0 - 1)/(N0 - 2)) * ux + ((n0 - 1)/(N0 - 2)) * uy
        U_diff[1, s] <- ux - uy
        if (n1 > n0) {
            idx <- 2L
            for (t in (n0 + 1):n1) {
                ux <- ux + 2 * sum(R_s[1:(t - 1), t]) + R_s[t, t]
                if (t < N0) {
                  uy <- uy - 2 * sum(R_s[t, (t + 1):N0]) + R_s[t, t]
                }
                else {
                  uy <- 0
                }
                U_x[idx, s] <- ux
                U_y[idx, s] <- uy
                U_w[idx, s] <- ((N0 - t - 1)/(N0 - 2)) * ux + ((t - 1)/(N0 - 2)) * uy
                U_diff[idx, s] <- ux - uy
                idx <- idx + 1L
            }
        }
    }
    list(U_x = U_x, U_y = U_y, U_w = U_w, U_diff = U_diff)
}

