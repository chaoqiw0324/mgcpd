# Monte Carlo calibration with the pooled-sample graphs held fixed.
# The statistic and moment formulas are the approved L3 construction. Since
# 0.0.0.9005 the permuted scans are evaluated by edge accumulation in C++
# (src/perm_fast.cpp) in the block-diagonalised form of the joint statistic,
#   T_S(t) = v_w' Bw^{-1} v_w / g_w(t) + v_d' tW3^{-1} v_d / g_d(t),
# which equals the L3 quadratic form v_S' Sigma_S^{-1} v_S. The permutation
# orders are drawn exactly as in 0.0.0.9004 (one sample.int(n) per draw), so a
# given permutation_seed reproduces the earlier exceedance counts.
# The dense R implementation of 0.0.0.9004 (.mgcpd_permutation_cache and
# .mgcpd_permutation_path) is retained as the reference for the tests.

.mgcpd_validate_permutation <- function(nperm, seed) {
  if (!is.numeric(nperm) || length(nperm) != 1L ||
      !is.finite(nperm) || nperm < 1 ||
      nperm > .Machine$integer.max || nperm != floor(nperm)) {
    stop("nperm must be a positive integer no greater than .Machine$integer.max.")
  }
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
       seed < 0 || seed > .Machine$integer.max || seed != floor(seed))) {
    stop("permutation_seed must be NULL or a nonnegative R integer.")
  }
  list(nperm = as.integer(nperm),
       seed = if (is.null(seed)) NULL else as.integer(seed))
}

# Evaluate expr with set.seed(seed) and restore the caller's RNG state
# afterwards; with seed = NULL the expression advances the caller's RNG.
.mgcpd_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  expr
}

# Inverse of a symmetric positive definite S x S matrix by Cholesky; falls
# back to the generalized inverse when the matrix is singular (for example a
# graph without edges), which is the L3 behavior for the joint statistic.
.mgcpd_spd_inverse <- function(M) {
  M <- (M + t(M)) / 2
  tryCatch(chol2inv(chol(M)), error = function(e) MASS::ginv(M))
}

# Graph functionals shared by the permutation, spectral and whitened-scan code:
# degrees, W_1, the S x S matrices Bw = tW_2 - 2 tW_3/(n-2) and tW_3 with
# their inverses, centered degrees and upper-triangle edge lists.
.mgcpd_graph_functionals <- function(graphs, W, n) {
  S <- length(graphs)
  deg <- vapply(graphs, rowSums, numeric(n))
  dim(deg) <- c(n, S)
  W1 <- W$W_1
  Bw <- W$tW_2 - 2 / (n - 2) * W$tW_3
  tW3 <- W$tW_3
  upper <- upper.tri(graphs[[1L]])
  edges <- lapply(graphs, function(graph) {
    idx <- which(upper & graph != 0, arr.ind = TRUE)
    list(i = as.integer(idx[, 1L]), j = as.integer(idx[, 2L]),
         w = as.numeric(graph[idx]))
  })
  list(graphs = graphs, n = n, S = S, deg = deg, W1 = W1, Bw = Bw, tW3 = tW3,
       dtil = sweep(deg, 2L, W1 / n),
       Bi = .mgcpd_spd_inverse(Bw), Di = .mgcpd_spd_inverse(tW3),
       edges = edges)
}

# W_s %*% X for graph s from its edge list.
.mgcpd_graph_mult <- function(func, s, X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  e <- func$edges[[s]]
  mgcpd_edge_matvec_cpp(e$i, e$j, e$w, func$n, X)
}

# Permutation orders, drawn exactly as in 0.0.0.9004: sample.int(n) once per
# draw, in order, under the caller's RNG or the supplied seed.
.mgcpd_permutation_orders <- function(n, nperm, seed = NULL) {
  orders <- .mgcpd_with_seed(seed, vapply(seq_len(nperm), function(b) {
    sample.int(n)
  }, integer(n)))
  dim(orders) <- c(n, nperm)
  orders
}

# Scan maxima (and optionally complete paths) for given orders by edge
# accumulation in C++.
.mgcpd_permutation_scan <- function(func, n0, n1, orders, paths = FALSE) {
  orders <- as.matrix(orders)
  storage.mode(orders) <- "integer"
  if (nrow(orders) != func$n) stop("orders must have n rows.")
  mgcpd_perm_scan_cpp(
    lapply(func$edges, `[[`, "i"), lapply(func$edges, `[[`, "j"),
    lapply(func$edges, `[[`, "w"), func$deg, func$W1, func$Bi, func$Di,
    as.integer(n0), as.integer(n1), orders, paths
  )
}

.mgcpd_permutation_calibration <- function(
    graphs, W, n0, n1, n, observed, nperm, seed = NULL, func = NULL
) {
  if (length(observed) != 1L || !is.finite(observed)) {
    stop("Permutation calibration requires a finite observed scan statistic.")
  }
  if (is.null(func)) func <- .mgcpd_graph_functionals(graphs, W, n)
  rng_kind <- RNGkind()
  orders <- .mgcpd_permutation_orders(n, nperm, seed)
  maxima <- .mgcpd_permutation_scan(func, n0, n1, orders)$maxima
  if (any(!is.finite(maxima))) {
    stop("A permuted scan contains non-finite statistics; calibration stopped.")
  }
  list(nperm = nperm, exceedances = sum(maxima >= observed), maxima = maxima,
       seed = seed, rng_kind = rng_kind)
}

# ---- 0.0.0.9004 dense reference implementation (tests only) -----------------

.mgcpd_permutation_cache <- function(graphs, W, n0, n1, n) {
  positions <- seq.int(n0, n1)
  S <- length(graphs)
  means <- matrix(0, length(positions), 2L * S)
  inverse <- array(0, c(2L * S, 2L * S, length(positions)))
  for (idx in seq_along(positions)) {
    mu <- .mgcpd_compute_means(positions[[idx]], n, W$W_1)
    means[idx, ] <- c(mu$mu_x, mu$mu_y)
    Sigma <- .mgcpd_compute_covariances(
      positions[[idx]], n, W$tW_2, W$tW_3, S
    )$Sigma_S
    inverse[, , idx] <- MASS::ginv(Sigma)
  }
  list(graphs = graphs, means = means, inverse = inverse,
       n0 = n0, n1 = n1, n = n, S = S)
}

.mgcpd_permutation_path <- function(cache, permutation) {
  graphs <- lapply(cache$graphs, function(graph) {
    graph[permutation, permutation, drop = FALSE]
  })
  U <- .mgcpd_compute_u_arrays(graphs, cache$n0, cache$n1, cache$n)
  out <- numeric(nrow(cache$means))
  for (idx in seq_along(out)) {
    centered <- c(U$U_x[idx, ], U$U_y[idx, ]) - cache$means[idx, ]
    out[[idx]] <- as.numeric(
      t(centered) %*% cache$inverse[, , idx] %*% centered
    )
  }
  out
}
