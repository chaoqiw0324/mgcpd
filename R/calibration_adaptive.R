# The adaptive p-value of the paper (Section 3.2) and the spectral
# approximation.
#
# Rule: n < 200 -> permutation p-value (graphs fixed, nperm draws);
#       n >= 200 and lambda_max(K) <= eps_n^2 -> Woodroofe-Siegmund tail
#         approximation (the retained L3 formula, calibration = "ws");
#       otherwise -> spectral approximation with the eigenvectors of K whose
#         eigenvalue is at least eps_n^2 (ndraws draws),
# with eps_n^2 = log(n) / round(n^0.7).
# K = sum_{s,s'} (Bw^{-1})_{ss'} zeta_s zeta_{s'}, where zeta_s is the doubly
# centered graph kernel. The statistic T_S itself is never changed.
#
# Port (2026-11-11) of the reference implementation used for the paper's
# numerical results, v4lib.R: K by the Lanczos
# iteration of K_eigs_mf with dense_max = 0 and k0 = 4 (K4), the set-up of
# spectral_setup, the lower-triangular factor of Y'Y from qr(t(LG)) with the
# full factor as fallback when the QR step pivots, and the draw loop of
# spectral_fast4.cpp / spectral_fast3.cpp (src/spectral_fast.cpp).

.MGCPD_N_STAR <- 200L

# eps_n^2 = log(n) / round(n^0.7), the cutoff of the adaptive p-value.
.mgcpd_adaptive_threshold <- function(n) log(n) / round(n^0.7)

.mgcpd_validate_spectral <- function(ndraws, seed) {
  if (!is.numeric(ndraws) || length(ndraws) != 1L ||
      !is.finite(ndraws) || ndraws < 1 ||
      ndraws > .Machine$integer.max || ndraws != floor(ndraws)) {
    stop("ndraws must be a positive integer no greater than .Machine$integer.max.")
  }
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
       seed < 0 || seed > .Machine$integer.max || seed != floor(seed))) {
    stop("spectral_seed must be NULL or a nonnegative R integer.")
  }
  list(ndraws = as.integer(ndraws),
       seed = if (is.null(seed)) NULL else as.integer(seed))
}

# Number of threads for the spectral draw loop (only used when the package
# was compiled with OpenMP); the draws do not depend on it.
.mgcpd_threads <- function() {
  x <- getOption("mgcpd.threads", 1L)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1) 1L
  else as.integer(x)
}

# Dense doubly centered kernel zeta_s (zero diagonal, zero row sums).
.mgcpd_zeta_dense <- function(graph, deg, W1) {
  n <- nrow(graph)
  Z <- graph - outer(deg, deg, function(a, b) (a + b) / (n - 2)) +
    W1 / ((n - 1) * (n - 2))
  diag(Z) <- 0
  Z
}

# zeta_s %*% X without forming zeta_s, from the edge list of graph s.
.mgcpd_zeta_mult <- function(func, s, X) {
  vec <- is.null(dim(X))
  X <- as.matrix(X)
  n <- func$n
  deg <- func$deg[, s]
  W1 <- func$W1[[s]]
  one_x <- colSums(X)
  d_x <- drop(crossprod(deg, X))
  out <- .mgcpd_graph_mult(func, s, X) -
    (outer(deg, one_x) + matrix(d_x, n, ncol(X), byrow = TRUE)) / (n - 2) +
    W1 * matrix(one_x, n, ncol(X), byrow = TRUE) / ((n - 1) * (n - 2))
  dg <- -2 * deg / (n - 2) + W1 / ((n - 1) * (n - 2))
  out <- out - dg * X
  if (vec) drop(out) else out
}

# Leading eigenpairs of K by a matrix-free Lanczos iteration
# (RSpectra::eigs_sym, which = "LA", ncv = max(2k + 1, 40), tol = 1e-10,
# RSpectra's fixed default start vector), as in the reference K_eigs_mf with
# dense_max = 0 and k0 = 4: k starts at 4 and is doubled until the smallest of
# the k returned eigenvalues is below 'threshold' or k reaches
# kmax = min(ceiling(S / threshold) + 1, n - 2). A call that returns fewer than
# k converged eigenpairs is not used (k is doubled); at kmax it is an error.
# The calculation does not use R's RNG.
.mgcpd_k_eigs <- function(func, threshold, k0 = 4L) {
  n <- func$n
  S <- func$S
  Bi <- func$Bi
  if (n < 4L) stop("The kernel spectrum needs at least 4 observations.")
  kmax <- as.integer(min(ceiling(S / threshold) + 1, n - 2L))
  matvec <- function(x, args) {
    Y <- lapply(seq_len(S), function(u) .mgcpd_zeta_mult(func, u, x))
    out <- numeric(n)
    for (s in seq_len(S)) {
      v <- numeric(n)
      for (u in seq_len(S)) v <- v + Bi[s, u] * Y[[u]]
      out <- out + .mgcpd_zeta_mult(func, s, v)
    }
    out
  }
  k <- min(k0, kmax)
  repeat {
    # Non-convergence is handled below through the number of returned pairs.
    e <- withCallingHandlers(
      RSpectra::eigs_sym(
        matvec, k = k, which = "LA", n = n,
        opts = list(ncv = min(n, max(2L * k + 1L, 40L)), maxitr = 5000L,
                    tol = 1e-10)
      ),
      warning = function(w) {
        if (grepl("converged", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
    nconv <- length(e$values)
    if (nconv >= k) {
      ord <- order(-e$values)
      values <- e$values[ord]
      vectors <- e$vectors[, ord, drop = FALSE]
      if (values[[length(values)]] < threshold || k >= kmax) break
    } else if (k >= kmax) {
      stop("The Lanczos iteration for K did not converge (",
           nconv, " of ", k, " eigenpairs).")
    }
    k <- min(2L * k, kmax)
  }
  keep <- values >= threshold
  # Eigenvector signs are arbitrary; fix them as for the factors below.
  list(values = values,
       vectors = .mgcpd_fix_column_signs(vectors[, keep, drop = FALSE]),
       lambda_max = values[[1L]], n_retained = sum(keep), threshold = threshold)
}

# Exact PSD square root L (C = L L') after scaling to unit diagonal; no ridge.
# Zero rows/columns are allowed.
.mgcpd_psd_sqrt <- function(C) {
  dsc <- sqrt(pmax(diag(C), 0))
  inv <- ifelse(dsc > 0, 1 / ifelse(dsc > 0, dsc, 1), 0)
  e <- eigen(inv * C * rep(inv, each = nrow(C)), symmetric = TRUE)
  dsc * (e$vectors * rep(sqrt(pmax(e$values, 0)), each = nrow(C)))
}

.mgcpd_gfac <- function(n, tt) {
  list(gw = 2 * tt * (tt - 1) * (n - tt) * (n - tt - 1) /
         (n * (n - 1) * (n - 2) * (n - 3)),
       gd = 4 * tt * (n - tt) / (n * (n - 1)))
}

# Column signs (not in the reference). The retained eigenvectors Q of K and
# the factors LB and LG (PSD square roots computed from eigenvectors) have
# arbitrary signs, which can flip under rounding perturbations of order 1e-16;
# the triangular factor from qr() inherits such flips. Flipping a column of Q
# or of a factor negates the corresponding normal increments in the draw loop:
# the reference distribution is unchanged, but the seeded draws change. The
# package therefore fixes the signs: each column of Q and of a PSD square root
# has a positive entry of largest absolute value, and the triangular factor
# has a positive diagonal (it is then the Cholesky factor of Y'Y).
.mgcpd_fix_column_signs <- function(L, sg = NULL) {
  if (is.null(sg)) {
    sg <- vapply(seq_len(ncol(L)), function(j) {
      sign(L[which.max(abs(L[, j])), j])
    }, numeric(1))
  }
  sg[sg == 0] <- 1
  L * rep(sg, each = nrow(L))
}

# Factor F of the Gram matrix Y'Y (F F' = Y'Y) for the draw loop. As in the
# reference spec4_draws: F = t(qr.R(qr(t(LG)))), lower triangular, unless the
# QR step pivots, in which case F = LG; with column signs fixed (see above).
.mgcpd_gram_factor <- function(LG, YY) {
  q <- ncol(LG)
  qrx <- qr(t(LG))
  triangular <- all(qrx$pivot == seq_len(q))
  if (triangular) {
    factor <- t(qr.R(qrx))
    factor <- .mgcpd_fix_column_signs(factor, sign(diag(factor)))
  } else {
    factor <- .mgcpd_fix_column_signs(LG)
  }
  if (max(abs(tcrossprod(factor) - YY)) > 1e-8 * max(1, max(abs(YY)))) {
    stop("The factor of the spectral Gram matrix is inaccurate.")
  }
  attr(factor, "triangular") <- triangular
  factor
}

# One-time set-up of the spectral approximation with retained eigenvectors Q
# (n x M, M >= 0): A_s = Q' zeta_s Q, CB and its PSD square root LB, the Gram
# matrix Y'Y of the q = M + S (+ S M) linear functionals and its factor, and
# the grid vectors. As the reference spectral_setup (and spectral_setup_m0 for
# M = 0); the factor passed to the draw loop is the lower-triangular
# t(qr.R(qr(t(LG)))) unless the QR step pivots, in which case the PSD square
# root LG itself is used. The column signs of LB and of that factor are fixed
# (.mgcpd_fix_column_signs).
.mgcpd_spectral_setup <- function(func, Q, n0, n1, cross = TRUE) {
  n <- func$n
  S <- func$S
  Q <- as.matrix(Q)
  M <- ncol(Q)
  if (nrow(Q) != n) stop("Q must have n rows.")
  ZQ <- lapply(seq_len(S), function(s) .mgcpd_zeta_mult(func, s, Q))
  A <- lapply(seq_len(S), function(s) crossprod(Q, ZQ[[s]]))
  trA <- vapply(A, function(a) sum(diag(a)), numeric(1))
  CB <- matrix(0, S, S)
  for (s in seq_len(S)) {
    for (r in seq_len(S)) {
      CB[s, r] <- func$Bw[s, r] - 2 * sum(ZQ[[s]] * ZQ[[r]]) +
        sum(A[[s]] * t(A[[r]]))
    }
  }
  CB <- (CB + t(CB)) / 2
  LB <- .mgcpd_fix_column_signs(.mgcpd_psd_sqrt(CB))
  Y <- cbind(Q, 2 * func$dtil)
  if (cross && M > 0L) {
    Y <- cbind(Y, do.call(cbind, lapply(seq_len(S), function(s) {
      ZQ[[s]] - Q %*% crossprod(Q, ZQ[[s]])
    })))
  }
  YY <- crossprod(Y)
  YY <- (YY + t(YY)) / 2
  LG <- .mgcpd_psd_sqrt(YY)
  factor <- .mgcpd_gram_factor(LG, YY)
  triangular <- attr(factor, "triangular")
  attr(factor, "triangular") <- NULL
  tt <- seq.int(n0, n1)
  Tn <- length(tt)
  ff <- tt^2 / (n * (n - 1))
  gg <- (n - tt)^2 / (n * (n - 1))
  g <- .mgcpd_gfac(n, tt)
  list(n = n, S = S, M = M, q = ncol(Y), cross = cross,
       A = array(as.numeric(unlist(A)), c(M, M, S)), trA = trA, CB = CB,
       LB = LB, YY = YY, LG = LG, factor = factor, triangular = triangular,
       tt = tt, Tn = Tn, ct = tt * (n - tt) / (n * (n - 1)), gg = gg,
       sd_b = sqrt(diff(c(0, ff / gg))), gw = g$gw, gd = g$gd,
       sd_inc = sqrt(c(tt[[1L]], diff(tt), n - tt[[Tn]]) / n),
       sc_br = sqrt(n / (n - 1)), Bi = func$Bi, Di = func$Di)
}

# ndraws draws of the spectral reference maximum max_t T_S(t). The draws run
# in compiled code with one generator per draw, seeded from two values of R's
# uniform stream, so set.seed() (or 'seed') fixes them.
.mgcpd_spectral_maxima <- function(func, Q, n0, n1, ndraws, cross = TRUE,
                                   seed = NULL) {
  su <- .mgcpd_spectral_setup(func, Q, n0, n1, cross = cross)
  maxima <- .mgcpd_with_seed(seed, {
    mgcpd_spectral_draws_cpp(
      as.integer(ndraws), su$factor, su$LB, su$A, su$trA, su$Bi, su$Di,
      as.integer(su$M), su$cross, su$sd_inc, su$tt / su$n, su$sc_br, su$ct,
      su$sd_b, su$gg, su$gw, su$gd, su$triangular, .mgcpd_threads()
    )
  })
  attr(maxima, "triangular") <- su$triangular
  maxima
}

.mgcpd_spectral_calibration <- function(
    func, eig, n0, n1, observed, ndraws, seed = NULL
) {
  if (length(observed) != 1L || !is.finite(observed)) {
    stop("Spectral calibration requires a finite observed scan statistic.")
  }
  rng_kind <- RNGkind()
  maxima <- .mgcpd_spectral_maxima(func, eig$vectors, n0, n1, ndraws,
                                   cross = TRUE, seed = seed)
  triangular <- attr(maxima, "triangular")
  attr(maxima, "triangular") <- NULL
  if (any(!is.finite(maxima))) {
    stop("A spectral reference draw is non-finite; calibration stopped.")
  }
  list(ndraws = ndraws, exceedances = sum(maxima >= observed),
       maxima = maxima, seed = seed, rng_kind = rng_kind,
       triangular_factor = triangular)
}
