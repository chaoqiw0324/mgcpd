# Extracted from the current approved L3 MGCPD implementation.
# Source: inst/provenance/cluster_ablation_L3.R
# Statistical semantics intentionally preserved; formatting normalized by deparse().

.mgcpd_ws_nu <- 
function (x) 
{
    if (is.na(x) || x <= 0) 
        return(0)
    if (x < 1e-06) 
        return(1)
    phi <- dnorm(x/2)
    Phi <- pnorm(x/2)
    denom <- (x/2) * Phi + phi
    if (denom < 1e-15) 
        return(0)
    ((2/x) * (Phi - 0.5))/denom
}

.mgcpd_h_w_finite <- 
function (x, N0) 
{
    (N0 - 1) * (2 * N0 * x^2 - 2 * N0 * x + 1)/(2 * x * (1 - x) * (N0^2 * x^2 - N0^2 * x + N0 - 1))
}

.mgcpd_h_diff_finite <- 
function (x, N0) 
1/(2 * x * (1 - x))

.mgcpd_ws_pvalue_ts <- 
function (b, n0, n1, N0, S_use) 
{
    if (is.na(b) || b <= 0) 
        return(NA_real_)
    x0 <- n0/N0
    x1 <- n1/N0
    b1 <- b/N0
    h_w_star <- function(x) .mgcpd_h_w_finite(x, N0)
    h_diff_star <- function(x) .mgcpd_h_diff_finite(x, N0)
    u_star <- function(x, theta) sin(theta)^2 * h_w_star(x) + cos(theta)^2 * h_diff_star(x)
    integrand <- function(theta, x) {
        if (x <= 0 || x >= 1) 
            return(0)
        u_val <- u_star(x, theta)
        val <- u_val * .mgcpd_ws_nu(sqrt(2 * b1 * u_val))
        if (S_use > 1) 
            val <- val * sin(theta)^(S_use - 1) * cos(theta)^(S_use - 1)
        val
    }
    integral_result <- tryCatch({
        integrate(function(x) {
            sapply(x, function(xi) {
                integrate(function(theta) {
                  sapply(theta, function(th) integrand(th, xi))
                }, lower = 0, upper = pi/2, rel.tol = 1e-06)$value
            })
        }, lower = x0, upper = x1, rel.tol = 1e-06)$value
    }, error = function(e) NA_real_)
    if (is.na(integral_result)) 
        return(NA_real_)
    pval <- b^S_use * exp(-b/2)/(2^(S_use - 2) * gamma(S_use/2)^2) * integral_result
    min(max(pval, 0), 1)
}

.mgcpd_ws_pvalue_component <- 
function (b, n0, n1, N0, S_use, h_fun) 
{
    if (is.na(b) || b <= 0) 
        return(NA_real_)
    x0 <- n0/N0
    x1 <- n1/N0
    b1 <- b/N0
    integrand <- function(x) {
        if (x <= 0 || x >= 1) 
            return(0)
        h_val <- h_fun(x)
        h_val * .mgcpd_ws_nu(sqrt(2 * b1 * h_val))
    }
    integral_result <- tryCatch({
        integrate(function(x) sapply(x, integrand), lower = x0, upper = x1, rel.tol = 1e-06)$value
    }, error = function(e) NA_real_)
    if (is.na(integral_result)) 
        return(NA_real_)
    pval <- b^(S_use/2) * exp(-b/2)/(2^(S_use/2 - 1) * gamma(S_use/2)) * integral_result
    min(max(pval, 0), 1)
}

.mgcpd_ws_pvalue_tw <- 
function (b, n0, n1, N0, S_use) 
{
    .mgcpd_ws_pvalue_component(b, n0, n1, N0, S_use, function(x) .mgcpd_h_w_finite(x, N0))
}

.mgcpd_ws_pvalue_tdiff <- 
function (b, n0, n1, N0, S_use) 
{
    .mgcpd_ws_pvalue_component(b, n0, n1, N0, S_use, function(x) .mgcpd_h_diff_finite(x, N0))
}

.mgcpd_ws_pvalue_tmax <- 
function (b, n0, n1, N0, S_use) 
{
    p_w <- .mgcpd_ws_pvalue_tw(b, n0, n1, N0, S_use)
    p_diff <- .mgcpd_ws_pvalue_tdiff(b, n0, n1, N0, S_use)
    if (is.na(p_w) || is.na(p_diff)) 
        return(NA_real_)
    pval <- 1 - (1 - p_w) * (1 - p_diff)
    min(max(pval, 0), 1)
}

