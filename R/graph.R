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
    R_list[[j]] <- .mgcpd_graph_from_distance(
      D_s, K = K, rho = rho, ties.method = ties.method,
      label = paste0("power view s = ", s),
      hint = "; rescale data or use smaller powers."
    )
  }

  R_list
}

# Weighted rank-blended nearest-neighbour graph of one distance matrix:
# Gaussian kernel weights with the median off-diagonal distance as bandwidth.
.mgcpd_graph_from_distance <- function(
    D_s, K, rho = 0.3, ties.method = "random",
    label = "distance matrix", hint = "."
) {
  N0 <- nrow(D_s)
  sigma_s <- stats::median(D_s[upper.tri(D_s)])
  if (!is.finite(sigma_s) || sigma_s <= 0) {
    stop("Degenerate view bandwidth.")
  }

  Ker_s <- exp(-D_s^2 / sigma_s^2)
  if (any(!is.finite(Ker_s))) {
    stop("Kernel weights for ", label, " must be finite", hint)
  }
  A_s <- .mgcpd_rank_mats_rnng(
    D_s, K = K, rho = rho,
    ties.method = ties.method
  )
  R_s <- matrix(0, N0, N0)
  R_s[A_s > 0] <- Ker_s[A_s > 0]
  R_s
}

.mgcpd_build_distance_graphs <- function(
    D_list, K, rho = 0.3, ties.method = "random"
) {
  lapply(seq_along(D_list), function(j) {
    .mgcpd_graph_from_distance(
      D_list[[j]], K = K, rho = rho, ties.method = ties.method,
      label = paste0("distance matrix ", j), hint = "."
    )
  })
}

# Validation of user-supplied distance matrices or graphs. Returns a list of
# plain numeric n x n matrices without dimnames.
.mgcpd_as_matrix_list <- function(x, arg, what) {
  if (inherits(x, "dist") || is.matrix(x)) x <- list(x)
  if (!is.list(x) || length(x) < 1L) {
    stop(arg, " must be a matrix, a dist object, or a non-empty list of them.")
  }
  out <- lapply(seq_along(x), function(j) {
    m <- x[[j]]
    if (inherits(m, "dist")) m <- as.matrix(m)
    if (!is.matrix(m) || !is.numeric(m) || nrow(m) != ncol(m)) {
      stop(what, " ", j, " must be a square numeric matrix or a dist object.")
    }
    m <- unname(m)
    storage.mode(m) <- "double"
    if (any(!is.finite(m))) {
      stop(what, " ", j, " must contain only finite values.")
    }
    if (!isSymmetric(m)) {
      stop(what, " ", j, " must be symmetric.")
    }
    if (any(m < 0)) {
      stop(what, " ", j, " must be nonnegative.")
    }
    m
  })
  sizes <- vapply(out, nrow, integer(1))
  if (any(sizes != sizes[[1]])) {
    stop("All matrices in ", arg, " must have the same number of rows.")
  }
  if (sizes[[1]] < 6L) {
    stop("The matrices in ", arg, " must have at least 6 rows (observations).")
  }
  out
}

.mgcpd_validate_graphs <- function(graphs) {
  for (j in seq_along(graphs)) {
    if (any(diag(graphs[[j]]) != 0)) {
      stop("graph ", j, " must have a zero diagonal (no self-loops).")
    }
    if (!any(graphs[[j]] > 0)) {
      stop("graph ", j, " must have at least one edge.")
    }
  }
  graphs
}
