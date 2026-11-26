suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(MASS)
  library(mvtnorm)
  library(sn)
  library(evd)
  library(ExtDist)
  library(gnorm)
  library(KScorrect)
})

get_script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)))
  }
  getwd()
}

setwd(get_script_dir())
cat("Working directory:", getwd(), "\n")

parse_env_char_list <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  strsplit(value, ",", fixed = TRUE)[[1]]
}

parse_env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  as.numeric(value)
}

parse_env_int <- function(name, default) {
  as.integer(parse_env_num(name, default))
}

args <- commandArgs(trailingOnly = TRUE)
taskid <- as.integer(args[1])
if (is.na(taskid)) taskid <- 1L
sim_id <- taskid

d <- parse_env_int("D", 200L)
N <- parse_env_int("N", 200L)
S_max <- parse_env_int("S_MAX", 4L)
lambda <- parse_env_num("LAMBDA", 0.70)
KK <- min(max(round(N^lambda), 1L), N - 1L)
gtype <- "rNNG"
dtype <- "manhattan"
alpha <- parse_env_num("ALPHA", 0.05)
mode <- Sys.getenv("MODE", unset = "run")

distributions <- parse_env_char_list(
  "DISTRIBUTIONS",
  c("centered-t", "mixed-t-norm", "mixed-gnorm-norm",
    "mixed-lognorm-gamma", "mixed-norm-2modal", "gaussian")
)
ttypes <- parse_env_char_list(
  "TTYPES",
  c("null", "full", "partial", "corr", "direction")
)

out_dir <- Sys.getenv("OUT_DIR", unset = "MATES/Res_Ablation")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cat("========================================\n")
cat("Running ablation sim_id =", sim_id, "\n")
cat("N =", N, "d =", d, "S =", S_max, "lambda =", lambda, "K =", KK, "\n")
cat("mode =", mode, "\n")
cat("distributions:", paste(distributions, collapse = ", "), "\n")
cat("ttypes:", paste(ttypes, collapse = ", "), "\n")
cat("========================================\n")

P_Knear_rank <- function(Dmat, K, lambda = 0.3, ties.method = "random") {
  Dmat <- as.matrix(Dmat)
  N0 <- nrow(Dmat)
  if (K < 1 || K >= N0) stop("K must be in {1,...,N-1}.")
  diag(Dmat) <- Inf

  rank_mat <- t(apply(Dmat, 1, function(x) {
    rank(x, ties.method = ties.method, na.last = "keep")
  }))
  diag(rank_mat) <- Inf

  score_mat <- (1 - lambda) * rank_mat + lambda * t(rank_mat)
  diag(score_mat) <- Inf

  edge_list <- vector("list", N0)
  for (i in seq_len(N0)) {
    candidates <- which(is.finite(score_mat[i, ]))
    ord <- candidates[
      order(score_mat[i, candidates],
            rank_mat[i, candidates],
            rank_mat[candidates, i],
            candidates)
    ]
    nn_i <- ord[seq_len(K)]
    edge_list[[i]] <- cbind(from = i, to = nn_i)
  }
  do.call(rbind, edge_list)
}

rank_mats_rnng <- function(Dmat, K) {
  edges <- P_Knear_rank(Dmat, K = K, lambda = 0.3)
  R <- matrix(0, nrow(Dmat), nrow(Dmat))
  R[cbind(edges[, 1], edges[, 2])] <- 1
  R[cbind(edges[, 2], edges[, 1])] <- 1
  R
}

find_gamma_ab <- function(sig) {
  k <- exp(sig^2 / 2)
  b <- k / (exp(sig^2) - 1) / exp(sig^2)
  c(b * k, b)
}

compute_W_quantities <- function(R_list, N0, S_use) {
  W_1 <- numeric(S_use)
  W_2 <- W_3 <- tW_2 <- tW_3 <- matrix(0, S_use, S_use)
  for (s in seq_len(S_use)) W_1[s] <- sum(R_list[[s]])

  for (s in seq_len(S_use)) {
    rs <- rowSums(R_list[[s]])
    for (sp in seq_len(S_use)) {
      rsp <- rowSums(R_list[[sp]])
      W_2[s, sp] <- sum(R_list[[s]] * R_list[[sp]])
      W_3[s, sp] <- sum(rs * rsp)
      tW_2[s, sp] <- W_2[s, sp] - W_1[s] * W_1[sp] / (N0 * (N0 - 1))
      tW_3[s, sp] <- W_3[s, sp] - W_1[s] * W_1[sp] / N0
    }
  }
  list(W_1 = W_1, tW_2 = tW_2, tW_3 = tW_3)
}

compute_means_closedform <- function(t, N0, W_1) {
  list(
    mu_x = t * (t - 1) / (N0 * (N0 - 1)) * W_1,
    mu_y = (N0 - t) * (N0 - t - 1) / (N0 * (N0 - 1)) * W_1,
    mu_w = (t - 1) * (N0 - t - 1) / ((N0 - 1) * (N0 - 2)) * W_1,
    mu_diff = (2 * t - N0) / N0 * W_1
  )
}

compute_covariances_closedform <- function(t, N0, tW_2, tW_3, S_use) {
  C_t <- (2 * t * (N0 - t)) / (N0 * (N0 - 1) * (N0 - 2) * (N0 - 3))
  Sigma_S <- matrix(0, 2 * S_use, 2 * S_use)

  for (s in seq_len(S_use)) {
    for (sp in seq_len(S_use)) {
      Sigma_S[s, sp] <- C_t * (t - 1) *
        ((N0 - t - 1) * tW_2[s, sp] + 2 * (t - 2) * tW_3[s, sp])
      Sigma_S[S_use + s, S_use + sp] <- C_t * (N0 - t - 1) *
        ((t - 1) * tW_2[s, sp] + 2 * (N0 - t - 2) * tW_3[s, sp])
      cov_xy <- C_t * (t - 1) * (N0 - t - 1) *
        (tW_2[s, sp] - 2 * tW_3[s, sp])
      Sigma_S[s, S_use + sp] <- cov_xy
      Sigma_S[S_use + s, sp] <- cov_xy
    }
  }

  Sigma_w <- matrix(0, S_use, S_use)
  Sigma_diff <- matrix(0, S_use, S_use)
  for (s in seq_len(S_use)) {
    for (sp in seq_len(S_use)) {
      Sigma_w[s, sp] <- (2 * t * (N0 - t) * (t - 1) * (N0 - t - 1)) /
        (N0 * (N0 - 1) * (N0 - 2) * (N0 - 3)) *
        (tW_2[s, sp] - 2 / (N0 - 2) * tW_3[s, sp])
      Sigma_diff[s, sp] <- (4 * t * (N0 - t)) / (N0 * (N0 - 1)) * tW_3[s, sp]
    }
  }
  list(Sigma_S = Sigma_S, Sigma_w = Sigma_w, Sigma_diff = Sigma_diff)
}

siegmund_nu <- function(x) {
  if (is.na(x) || x <= 0) return(0)
  if (x < 1e-6) return(1)
  phi <- dnorm(x / 2)
  Phi <- pnorm(x / 2)
  denom <- (x / 2) * Phi + phi
  if (denom < 1e-15) return(0)
  ((2 / x) * (Phi - 0.5)) / denom
}

h_w_finite <- function(x, N0) {
  (N0 - 1) * (2 * N0 * x^2 - 2 * N0 * x + 1) /
    (2 * x * (1 - x) * (N0^2 * x^2 - N0^2 * x + N0 - 1))
}
h_diff_finite <- function(x, N0) 1 / (2 * x * (1 - x))

siegmund_pvalue_T_S <- function(b, n0, n1, N0, S_use) {
  if (is.na(b) || b <= 0) return(NA_real_)
  x0 <- n0 / N0
  x1 <- n1 / N0
  b1 <- b / N0
  h_w_star <- function(x) h_w_finite(x, N0)
  h_diff_star <- function(x) h_diff_finite(x, N0)
  u_star <- function(x, theta) sin(theta)^2 * h_w_star(x) + cos(theta)^2 * h_diff_star(x)

  integrand <- function(theta, x) {
    if (x <= 0 || x >= 1) return(0)
    u_val <- u_star(x, theta)
    val <- u_val * siegmund_nu(sqrt(2 * b1 * u_val))
    if (S_use > 1) val <- val * sin(theta)^(S_use - 1) * cos(theta)^(S_use - 1)
    val
  }

  integral_result <- tryCatch({
    integrate(function(x) {
      sapply(x, function(xi) {
        integrate(function(theta) {
          sapply(theta, function(th) integrand(th, xi))
        }, lower = 0, upper = pi / 2, rel.tol = 1e-6)$value
      })
    }, lower = x0, upper = x1, rel.tol = 1e-6)$value
  }, error = function(e) NA_real_)

  if (is.na(integral_result)) return(NA_real_)
  pval <- b^S_use * exp(-b / 2) / (2^(S_use - 2) * gamma(S_use / 2)^2) *
    integral_result
  min(max(pval, 0), 1)
}

siegmund_pvalue_component <- function(b, n0, n1, N0, S_use, h_fun) {
  if (is.na(b) || b <= 0) return(NA_real_)
  x0 <- n0 / N0
  x1 <- n1 / N0
  b1 <- b / N0

  integrand <- function(x) {
    if (x <= 0 || x >= 1) return(0)
    h_val <- h_fun(x)
    h_val * siegmund_nu(sqrt(2 * b1 * h_val))
  }

  integral_result <- tryCatch({
    integrate(function(x) sapply(x, integrand),
              lower = x0, upper = x1, rel.tol = 1e-6)$value
  }, error = function(e) NA_real_)

  if (is.na(integral_result)) return(NA_real_)
  pval <- b^(S_use / 2) * exp(-b / 2) /
    (2^(S_use / 2 - 1) * gamma(S_use / 2)) *
    integral_result
  min(max(pval, 0), 1)
}

siegmund_pvalue_T_w <- function(b, n0, n1, N0, S_use) {
  siegmund_pvalue_component(b, n0, n1, N0, S_use, function(x) h_w_finite(x, N0))
}

siegmund_pvalue_T_diff <- function(b, n0, n1, N0, S_use) {
  siegmund_pvalue_component(b, n0, n1, N0, S_use, function(x) h_diff_finite(x, N0))
}

siegmund_pvalue_T_max <- function(b, n0, n1, N0, S_use) {
  p_w <- siegmund_pvalue_T_w(b, n0, n1, N0, S_use)
  p_diff <- siegmund_pvalue_T_diff(b, n0, n1, N0, S_use)
  if (is.na(p_w) || is.na(p_diff)) return(NA_real_)
  pval <- 1 - (1 - p_w) * (1 - p_diff)
  min(max(pval, 0), 1)
}

build_view_graphs <- function(Z, S_use, K) {
  N0 <- nrow(Z)
  R_list <- vector("list", S_use)
  for (s in seq_len(S_use)) {
    if (dtype == "manhattan") {
      D_s <- as.matrix(dist(Z^s, method = "manhattan"))
    } else {
      D_s <- as.matrix(dist(Z, method = "minkowski", p = s))
    }
    sigma_s <- median(D_s[upper.tri(D_s)])
    Ker_s <- exp(-D_s^2 / sigma_s^2)
    A_s <- rank_mats_rnng(D_s, K = K)
    R_s <- matrix(0, N0, N0)
    R_s[A_s > 0] <- Ker_s[A_s > 0]
    R_list[[s]] <- R_s
  }
  R_list
}

compute_U_arrays <- function(R_list, n0, n1, N0) {
  S_use <- length(R_list)
  n_scan <- n1 - n0 + 1L
  U_x <- U_y <- U_w <- U_diff <- matrix(0, n_scan, S_use)

  for (s in seq_len(S_use)) {
    R_s <- R_list[[s]]
    ux <- sum(R_s[1:n0, 1:n0])
    uy <- sum(R_s[(n0 + 1):N0, (n0 + 1):N0])
    U_x[1, s] <- ux
    U_y[1, s] <- uy
    U_w[1, s] <- ((N0 - n0 - 1) / (N0 - 2)) * ux + ((n0 - 1) / (N0 - 2)) * uy
    U_diff[1, s] <- ux - uy

    if (n1 > n0) {
      idx <- 2L
      for (t in (n0 + 1):n1) {
        ux <- ux + 2 * sum(R_s[1:(t - 1), t]) + R_s[t, t]
        if (t < N0) {
          uy <- uy - 2 * sum(R_s[t, (t + 1):N0]) + R_s[t, t]
        } else {
          uy <- 0
        }
        U_x[idx, s] <- ux
        U_y[idx, s] <- uy
        U_w[idx, s] <- ((N0 - t - 1) / (N0 - 2)) * ux + ((t - 1) / (N0 - 2)) * uy
        U_diff[idx, s] <- ux - uy
        idx <- idx + 1L
      }
    }
  }
  list(U_x = U_x, U_y = U_y, U_w = U_w, U_diff = U_diff)
}

scan_variant <- function(U, Wq, view_idx, n0, n1, N0,
                         covariance = c("full", "diagonal", "identity")) {
  covariance <- match.arg(covariance)
  S_use <- length(view_idx)
  n_scan <- n1 - n0 + 1L
  W_1 <- Wq$W_1[view_idx]
  tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
  tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]
  T_all <- rep(NA_real_, n_scan)

  for (idx in seq_len(n_scan)) {
    t <- n0 + idx - 1L
    means <- compute_means_closedform(t, N0, W_1)
    v_S <- c(U$U_x[idx, view_idx] - means$mu_x,
             U$U_y[idx, view_idx] - means$mu_y)
    covs <- compute_covariances_closedform(t, N0, tW_2, tW_3, S_use)
    Sigma <- covs$Sigma_S

    T_all[idx] <- tryCatch({
      if (covariance == "full") {
        as.numeric(t(v_S) %*% MASS::ginv(Sigma) %*% v_S)
      } else if (covariance == "diagonal") {
        d0 <- diag(Sigma)
        inv_diag <- ifelse(abs(d0) > 1e-12, 1 / d0, 0)
        sum(v_S^2 * inv_diag)
      } else {
        sum(v_S^2)
      }
    }, error = function(e) NA_real_)
  }

  scan <- suppressWarnings(max(T_all, na.rm = TRUE))
  if (!is.finite(scan)) scan <- NA_real_
  tau_hat <- if (all(is.na(T_all))) NA_integer_ else which.max(T_all) + n0 - 1L
  pval <- siegmund_pvalue_T_S(scan, n0, n1, N0, S_use)
  list(scan = scan, tau = tau_hat, pval = pval, T_all = T_all)
}

scan_wdiff_max <- function(U, Wq, view_idx, n0, n1, N0) {
  S_use <- length(view_idx)
  n_scan <- n1 - n0 + 1L
  W_1 <- Wq$W_1[view_idx]
  tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
  tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]
  T_w_all <- T_diff_all <- rep(NA_real_, n_scan)

  for (idx in seq_len(n_scan)) {
    t <- n0 + idx - 1L
    means <- compute_means_closedform(t, N0, W_1)
    v_w <- U$U_w[idx, view_idx] - means$mu_w
    v_d <- U$U_diff[idx, view_idx] - means$mu_diff
    covs <- compute_covariances_closedform(t, N0, tW_2, tW_3, S_use)

    T_w_all[idx] <- tryCatch(
      as.numeric(t(v_w) %*% MASS::ginv(covs$Sigma_w) %*% v_w),
      error = function(e) NA_real_
    )
    T_diff_all[idx] <- tryCatch(
      as.numeric(t(v_d) %*% MASS::ginv(covs$Sigma_diff) %*% v_d),
      error = function(e) NA_real_
    )
  }

  scan_w <- suppressWarnings(max(T_w_all, na.rm = TRUE))
  scan_diff <- suppressWarnings(max(T_diff_all, na.rm = TRUE))
  if (!is.finite(scan_w)) scan_w <- NA_real_
  if (!is.finite(scan_diff)) scan_diff <- NA_real_
  tau_w <- if (all(is.na(T_w_all))) NA_integer_ else which.max(T_w_all) + n0 - 1L
  tau_diff <- if (all(is.na(T_diff_all))) NA_integer_ else which.max(T_diff_all) + n0 - 1L

  # T_max(t) = max(T_w(t), T_diff(t)); the scan max is max(scan_w, scan_diff).
  T_max_all <- pmax(T_w_all, T_diff_all, na.rm = FALSE)
  scan_max <- suppressWarnings(max(T_max_all, na.rm = TRUE))
  if (!is.finite(scan_max)) scan_max <- NA_real_
  tau_max <- if (all(is.na(T_max_all))) NA_integer_ else which.max(T_max_all) + n0 - 1L

  pval_w <- siegmund_pvalue_T_w(scan_w, n0, n1, N0, S_use)
  pval_diff <- siegmund_pvalue_T_diff(scan_diff, n0, n1, N0, S_use)
  pval_max <- siegmund_pvalue_T_max(scan_max, n0, n1, N0, S_use)

  list(
    scan_w = scan_w, tau_w = tau_w, pval_w = pval_w,
    scan_diff = scan_diff, tau_diff = tau_diff, pval_diff = pval_diff,
    scan_max = scan_max, tau_max = tau_max, pval_max = pval_max
  )
}

fixed_split_mates <- function(U, Wq, view_idx, tau0, n0, N0) {
  S_use <- length(view_idx)
  W_1 <- Wq$W_1[view_idx]
  tW_2 <- Wq$tW_2[view_idx, view_idx, drop = FALSE]
  tW_3 <- Wq$tW_3[view_idx, view_idx, drop = FALSE]

  idx_tau <- tau0 - n0 + 1L
  if (idx_tau < 1L || idx_tau > nrow(U$U_x)) {
    stop("tau0 is outside the computed scan grid.")
  }

  means <- compute_means_closedform(tau0, N0, W_1)
  v_S <- c(U$U_x[idx_tau, view_idx] - means$mu_x,
           U$U_y[idx_tau, view_idx] - means$mu_y)
  covs <- compute_covariances_closedform(tau0, N0, tW_2, tW_3, S_use)
  stat <- tryCatch(as.numeric(t(v_S) %*% MASS::ginv(covs$Sigma_S) %*% v_S),
                   error = function(e) NA_real_)
  pval <- if (is.na(stat)) NA_real_ else pchisq(stat, df = 2 * S_use, lower.tail = FALSE)
  list(scan = stat, tau = tau0, pval = min(max(pval, 0), 1))
}

empty_row <- function(sim, distribution, ttype, status = "ok", error_msg = NA_character_) {
  list(
    sim = sim,
    distribution = distribution,
    ttype = ttype,
    d = d,
    N = N,
    lambda = lambda,
    KK = KK,
    S = S_max,
    tau_true = N / 2,
    status = status,
    error_msg = error_msg
  )
}

add_method <- function(row, prefix, res, p_name = "pval") {
  row[[paste0("scan_", prefix)]] <- res$scan
  row[[paste0("tau_", prefix)]] <- res$tau
  row[[paste0(p_name, "_", prefix)]] <- res$pval
  row[[paste0("reject_", prefix)]] <- as.numeric(!is.na(res$pval) && res$pval < alpha)
  row
}

summarize_ablation_results <- function(out_dir, alpha = 0.05) {
  files <- list.files(
    out_dir,
    pattern = "^ablation_d=.*_N=.*_sim=.*\\.RData$",
    full.names = TRUE
  )
  if (length(files) == 0L) stop("No ablation RData files found in ", out_dir)

  result_df <- bind_rows(lapply(files, function(file) {
    env <- new.env(parent = emptyenv())
    load(file, envir = env)
    if (!exists("result_one_setting", envir = env, inherits = FALSE)) {
      stop("Missing result_one_setting in ", file)
    }
    as_tibble(get("result_one_setting", envir = env, inherits = FALSE))
  }))

  method_specs <- tibble(
    method = c(
      "ADEPT-S4",
      "ADEPT-Tw",
      "ADEPT-Tdiff",
      "ADEPT-Tmax",
      paste0("single-view-s", seq_len(S_max)),
      "best single view",
      "view-wise Bonferroni",
      "oracle fixed-split MATES",
      "diagonal ADEPT",
      "identity/no-cov ADEPT"
    ),
    p_col = c(
      "pval_adept_s4",
      "pval_tw",
      "pval_tdiff",
      "pval_tmax",
      paste0("pval_single_s", seq_len(S_max)),
      "pval_best_single_oracle",
      "pval_bonferroni",
      "pval_oracle_mates",
      "pval_naive_diag_s4",
      "pval_naive_identity_s4"
    ),
    tau_col = c(
      "tau_adept_s4",
      "tau_tw",
      "tau_tdiff",
      "tau_tmax",
      paste0("tau_single_s", seq_len(S_max)),
      "tau_best_single",
      "tau_bonferroni",
      "tau_oracle_mates",
      "tau_diag_s4",
      "tau_identity_s4"
    )
  )
  method_specs <- method_specs[method_specs$p_col %in% names(result_df), , drop = FALSE]

  summary_rows <- list()
  for (i in seq_len(nrow(method_specs))) {
    spec <- method_specs[i, ]
    p <- result_df[[spec$p_col]]
    tau_hat <- result_df[[spec$tau_col]]
    rejected <- !is.na(p) & p < alpha
    localized <- rejected & !is.na(tau_hat) &
      abs(tau_hat - result_df$tau_true) <= 0.05 * result_df$N

    tmp <- result_df %>%
      dplyr::mutate(
        .p = p,
        .rejected = rejected,
        .localized = localized
      ) %>%
      dplyr::group_by(distribution, ttype, d, N, S, lambda, KK) %>%
      dplyr::summarise(
        method = spec$method,
        nsim = n(),
        n_ok = sum(status == "ok", na.rm = TRUE),
        n_error = sum(status != "ok", na.rm = TRUE),
        n_eval = sum(!is.na(.p)),
        rejection_rate = ifelse(n_eval > 0, sum(.rejected, na.rm = TRUE) / n_eval, NA_real_),
        localization_rate = ifelse(n_eval > 0, sum(.localized, na.rm = TRUE) / n_eval, NA_real_),
        mean_pvalue = mean(.p, na.rm = TRUE),
        mc_se_rejection = sqrt(rejection_rate * (1 - rejection_rate) / n_eval),
        .groups = "drop"
      )
    summary_rows[[i]] <- tmp
  }

  summary_long <- bind_rows(summary_rows) %>%
    dplyr::select(distribution, ttype, method, d, N, S, lambda, KK,
                  nsim, n_ok, n_error, n_eval, rejection_rate, localization_rate,
                  mean_pvalue, mc_se_rejection)

  file_out <- file.path(out_dir, paste0("ablation_summary_d=", d, "_N=", N, ".RData"))
  csv_out <- file.path(out_dir, paste0("ablation_summary_d=", d, "_N=", N, ".csv"))
  save(result_df, summary_long, file = file_out)
  write.csv(summary_long, csv_out, row.names = FALSE)

  cat("\nSummary saved to:\n", file_out, "\n", csv_out, "\n")
  print(summary_long, n = Inf, width = Inf)
  invisible(summary_long)
}

if (identical(mode, "summary")) {
  summarize_ablation_results(out_dir, alpha = alpha)
  quit(save = "no")
}

results_list <- list()
row_id <- 1L

for (distribution in distributions) {
  for (ttype in ttypes) {
    row <- empty_row(sim_id, distribution, ttype)

    one <- tryCatch({
      tau <- N / 2
      m <- tau
      n <- N - tau
      n0 <- ceiling(0.1 * N)
      n1 <- floor(0.9 * N)

      dist_id <- match(distribution, distributions)
      ttype_id <- match(ttype, ttypes)
      set.seed(1000000L * sim_id + 10000L * dist_id + 100L * ttype_id + N)

      source("FinalChoice_240906_Gdata.R", local = FALSE)
      Z <- rbind(X, Y)
      row.names(Z) <- seq_len(N)

      R_list <- build_view_graphs(Z, S_use = S_max, K = KK)
      Wq <- compute_W_quantities(R_list, N, S_max)

      # U arrays are computed on the broad scan grid. Fixed-split MATES uses
      # tau=N/2, which lies inside this grid under the default settings.
      U <- compute_U_arrays(R_list, n0 = n0, n1 = n1, N0 = N)

      adept <- scan_variant(U, Wq, seq_len(S_max), n0, n1, N, covariance = "full")
      row <- add_method(row, "adept_s4", adept)

      # ADEPT decomposition diagnostics (T_w, T_diff, T_max), reported in the
      # Supplement. Same underlying dataset; separate Siegmund tail
      # approximations from Theorem thm:tail_wdiffmax.
      wdm <- scan_wdiff_max(U, Wq, seq_len(S_max), n0, n1, N)
      row <- add_method(row, "tw", list(scan = wdm$scan_w, tau = wdm$tau_w, pval = wdm$pval_w))
      row <- add_method(row, "tdiff", list(scan = wdm$scan_diff, tau = wdm$tau_diff, pval = wdm$pval_diff))
      row <- add_method(row, "tmax", list(scan = wdm$scan_max, tau = wdm$tau_max, pval = wdm$pval_max))

      diag_res <- scan_variant(U, Wq, seq_len(S_max), n0, n1, N, covariance = "diagonal")
      row <- add_method(row, "diag_s4", diag_res, p_name = "pval_naive")

      id_res <- scan_variant(U, Wq, seq_len(S_max), n0, n1, N, covariance = "identity")
      row <- add_method(row, "identity_s4", id_res, p_name = "pval_naive")

      single_p <- single_tau <- single_scan <- rep(NA_real_, S_max)
      for (s in seq_len(S_max)) {
        res_s <- scan_variant(U, Wq, s, n0, n1, N, covariance = "full")
        single_p[s] <- res_s$pval
        single_tau[s] <- res_s$tau
        single_scan[s] <- res_s$scan
        row <- add_method(row, paste0("single_s", s), res_s)
      }

      best_s <- if (all(is.na(single_p))) NA_integer_ else which.min(single_p)
      row$best_single_view <- best_s
      row$scan_best_single <- if (is.na(best_s)) NA_real_ else single_scan[best_s]
      row$tau_best_single <- if (is.na(best_s)) NA_real_ else single_tau[best_s]
      row$pval_best_single_oracle <- if (is.na(best_s)) NA_real_ else single_p[best_s]
      row$reject_best_single_oracle <- as.numeric(
        !is.na(row$pval_best_single_oracle) && row$pval_best_single_oracle < alpha
      )

      row$bonferroni_view <- best_s
      row$tau_bonferroni <- row$tau_best_single
      row$pval_bonferroni <- if (all(is.na(single_p))) NA_real_ else min(1, S_max * min(single_p, na.rm = TRUE))
      row$reject_bonferroni <- as.numeric(!is.na(row$pval_bonferroni) && row$pval_bonferroni < alpha)

      # Oracle fixed-split MATES: evaluated at the true change point, with no
      # scan over candidate splits. This is a diagnostic benchmark, not a
      # deployable unknown-change-point method.
      mates <- fixed_split_mates(U, Wq, seq_len(S_max), tau0 = tau, n0 = n0, N0 = N)
      row <- add_method(row, "oracle_mates", mates)

      as_tibble(row)
    }, error = function(e) {
      row$status <- "error"
      row$error_msg <- conditionMessage(e)
      as_tibble(row)
    })

    results_list[[row_id]] <- one
    row_id <- row_id + 1L
  }
}

result_one_setting <- bind_rows(results_list)

file_out <- file.path(
  out_dir,
  paste0("ablation_d=", d, "_N=", N, "_sim=", sim_id, ".RData")
)
save(result_one_setting, file = file_out)

cat("\nSaved to:\n", file_out, "\n")
cat("Done ablation sim_id =", sim_id, "\n")
