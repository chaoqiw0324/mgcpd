# Internal graph construction for MGCPD.
# Current-paper defaults: powers 1:4, Manhattan distance, rho = 0.3.

.mgcpd_p_knear_rank <- function(
    Dmat, K, rho = 0.3, ties.method = "random"
) {
  Dmat <- as.matrix(Dmat)
  N0 <- nrow(Dmat)
  if (K < 1 || K >= N0) {
    stop("K must be in {1,...,N-1}.")
  }
  diag(Dmat) <- Inf

  rank_mat <- t(apply(Dmat, 1, function(x) {
    rank(x, ties.method = ties.method, na.last = "keep")
  }))
  diag(rank_mat) <- Inf

  score_mat <- (1 - rho) * rank_mat + rho * t(rank_mat)
  diag(score_mat) <- Inf

  edge_list <- vector("list", N0)
  for (i in seq_len(N0)) {
    candidates <- which(is.finite(score_mat[i, ]))
    ord <- candidates[order(
      score_mat[i, candidates],
      rank_mat[i, candidates],
      rank_mat[candidates, i],
      candidates
    )]
    nn_i <- ord[seq_len(K)]
    edge_list[[i]] <- cbind(from = i, to = nn_i)
  }

  do.call(rbind, edge_list)
}

.mgcpd_rank_mats_rnng <- function(
    Dmat, K, rho = 0.3, ties.method = "random"
) {
  edges <- .mgcpd_p_knear_rank(
    Dmat, K = K, rho = rho,
    ties.method = ties.method
  )
  R <- matrix(0, nrow(Dmat), nrow(Dmat))
  R[cbind(edges[, 1], edges[, 2])] <- 1
  R[cbind(edges[, 2], edges[, 1])] <- 1
  R
}

.mgcpd_build_view_graphs <- function(
    Z, powers, K,
    distance = "manhattan",
    rho = 0.3,
    p = 2,
    ties.method = "random"
) {
  distance <- match.arg(
    distance,
    c(
      "manhattan", "euclidean", "maximum",
      "canberra", "binary", "minkowski"
    )
  )
  N0 <- nrow(Z)
  R_list <- vector("list", length(powers))

  for (j in seq_along(powers)) {
    s <- powers[[j]]
    Z_s <- Z^s
    if (any(!is.finite(Z_s))) {
      stop("Power view s = ", s,
           " contains non-finite values; rescale data or use smaller powers.")
    }
    D_s <- as.matrix(
      stats::dist(Z_s, method = distance, p = p)
    )
    if (any(!is.finite(D_s))) {
      stop("Distances for power view s = ", s,
           " must be finite; rescale data or use smaller powers.")
    }
    sigma_s <- stats::median(D_s[upper.tri(D_s)])
    if (!is.finite(sigma_s) || sigma_s <= 0) {
      stop("Degenerate view bandwidth.")
    }

    Ker_s <- exp(-D_s^2 / sigma_s^2)
    if (any(!is.finite(Ker_s))) {
      stop("Kernel weights for power view s = ", s,
           " must be finite; rescale data or use smaller powers.")
    }
    A_s <- .mgcpd_rank_mats_rnng(
      D_s, K = K, rho = rho,
      ties.method = ties.method
    )
    R_s <- matrix(0, N0, N0)
    R_s[A_s > 0] <- Ker_s[A_s > 0]
    R_list[[j]] <- R_s
  }

  R_list
}
