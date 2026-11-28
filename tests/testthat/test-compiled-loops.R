# The compiled edge loops (raw-pointer versions) against pure-R references that
# perform the same floating-point operations in the same order, so the results
# must be identical, not merely close.

ref_edge_matvec <- function(ei, ej, ew, n, X) {
  out <- matrix(0, n, ncol(X))
  for (e in seq_along(ei)) {
    a <- ei[[e]]
    b <- ej[[e]]
    w <- ew[[e]]
    for (c in seq_len(ncol(X))) {
      out[a, c] <- out[a, c] + w * X[b, c]
      out[b, c] <- out[b, c] + w * X[a, c]
    }
  }
  out
}

ref_perm_scan <- function(edges, deg, W1, Bi, Di, n0, n1, orders) {
  n <- nrow(deg)
  S <- ncol(deg)
  B <- ncol(orders)
  tt <- seq.int(n0, n1)
  Tn <- length(tt)
  nn <- n
  paths <- matrix(0, Tn, B)
  maxima <- numeric(B)
  for (b in seq_len(B)) {
    ord <- orders[, b]
    pos <- integer(n)
    pos[ord] <- seq_len(n)
    Ux <- Uy <- matrix(0, Tn, S)
    for (s in seq_len(S)) {
      e <- edges[[s]]
      r <- numeric(n)
      for (k in seq_along(e$i)) {
        at <- max(pos[[e$i[[k]]]], pos[[e$j[[k]]]])
        r[[at]] <- r[[at]] + e$w[[k]]
      }
      cr <- 0
      cd <- 0
      ux <- uy <- numeric(n)
      for (k in seq_len(n)) {
        cr <- cr + r[[k]]
        cd <- cd + deg[ord[[k]], s]
        ux[[k]] <- 2 * cr
        uy[[k]] <- W1[[s]] - 2 * cd + ux[[k]]
      }
      Ux[, s] <- ux[tt]
      Uy[, s] <- uy[tt]
    }
    best <- -Inf
    for (k in seq_len(Tn)) {
      t <- tt[[k]]
      gw <- 2 * t * (t - 1) * (nn - t) * (nn - t - 1) /
        (nn * (nn - 1) * (nn - 2) * (nn - 3))
      gd <- 4 * t * (nn - t) / (nn * (nn - 1))
      cw <- (nn - t - 1) / (nn - 2)
      cy <- (t - 1) / (nn - 2)
      mx <- t * (t - 1) / (nn * (nn - 1))
      my <- (nn - t) * (nn - t - 1) / (nn * (nn - 1))
      vw <- vd <- numeric(S)
      for (s in seq_len(S)) {
        ax <- Ux[k, s] - mx * W1[[s]]
        ay <- Uy[k, s] - my * W1[[s]]
        vw[[s]] <- cw * ax + cy * ay
        vd[[s]] <- ax - ay
      }
      tw <- 0
      td <- 0
      for (s in seq_len(S)) {
        for (u in seq_len(S)) {
          tw <- tw + vw[[s]] * Bi[s, u] * vw[[u]]
          td <- td + vd[[s]] * Di[s, u] * vd[[u]]
        }
      }
      T <- tw / gw + td / gd
      paths[k, b] <- T
      if (T > best) best <- T
    }
    maxima[[b]] <- best
  }
  list(maxima = maxima, paths = paths)
}

test_that("compiled edge matvec is identical to the pure-R reference", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  set.seed(20261030)
  for (case in 1:3) {
    n <- c(7L, 23L, 40L)[[case]]
    pairs <- which(upper.tri(diag(n)), arr.ind = TRUE)
    keep <- sample.int(nrow(pairs), floor(0.4 * nrow(pairs)))
    ei <- as.integer(pairs[keep, 1L])
    ej <- as.integer(pairs[keep, 2L])
    ew <- runif(length(ei), 0.1, 3)
    for (m in c(1L, 3L)) {
      X <- matrix(rnorm(n * m), n, m)
      expect_identical(mgcpd:::mgcpd_edge_matvec_cpp(ei, ej, ew, n, X),
                       ref_edge_matvec(ei, ej, ew, n, X))
    }
  }
  expect_error(mgcpd:::mgcpd_edge_matvec_cpp(1L, 9L, 1, 5L, matrix(0, 5, 1)),
               "Edge indices")
})

test_that("compiled permutation scan is identical to the pure-R reference", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  set.seed(20261031)
  n <- 30L
  Z <- matrix(rnorm(n * 4), n, 4)
  Z[16:30, ] <- Z[16:30, ] + 0.6
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:3, 5L)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, n, 3L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, n)
  orders <- cbind(seq_len(n),
                  mgcpd:::.mgcpd_permutation_orders(n, 6L, seed = 11L))
  out <- mgcpd:::.mgcpd_permutation_scan(func, 3L, 27L, orders, paths = TRUE)
  ref <- ref_perm_scan(func$edges, func$deg, func$W1, func$Bi, func$Di,
                       3L, 27L, orders)
  expect_identical(out$maxima, ref$maxima)
  expect_identical(out$paths, ref$paths)
  expect_identical(
    mgcpd:::.mgcpd_permutation_scan(func, 3L, 27L, orders)$maxima, ref$maxima
  )
  bad <- orders
  bad[1L, 2L] <- n + 1L
  expect_error(mgcpd:::.mgcpd_permutation_scan(func, 3L, 27L, bad), "orders")
  expect_error(mgcpd:::.mgcpd_permutation_scan(func, 3L, 27L, orders[-1L, , drop = FALSE]),
               "orders must be an n x B")
})

# The spectral draw loop (src/spectral_fast.cpp) against an R loop that performs
# the same floating-point operations in the same order on the same deviates.
# 'normals' is a list with one vector of deviates per draw; with
# triangular = TRUE only the lower triangle of LG enters the mixing step.
ref_spectral_loop <- function(D, LG, LB, A, trA, Bi, Di, M, cross, sd_inc, tn,
                              sc_br, ct, sd_b, gg, gw, gd, triangular, normals) {
  q <- nrow(LG)
  S <- nrow(LB)
  Tn <- length(tn)
  sqrt2 <- sqrt(2)
  out <- numeric(D)
  for (d in seq_len(D)) {
    z <- normals[[d]]
    w <- numeric(q)
    Wm <- matrix(0, q, Tn)
    for (j in seq_len(Tn + 1L)) {
      for (k in seq_len(q)) {
        w[[k]] <- w[[k]] + z[[(j - 1L) * q + k]] * sd_inc[[j]]
        if (j <= Tn) Wm[k, j] <- w[[k]]
      }
    }
    Zm <- matrix(z[q * (Tn + 1L) + seq_len(S * Tn)], S, Tn)
    r <- numeric(S)
    mx <- NA_real_
    for (j in seq_len(Tn)) {
      bt <- numeric(q)
      for (k in seq_len(q)) bt[[k]] <- sc_br * (Wm[k, j] - w[[k]] * tn[[j]])
      lin <- numeric(q)
      for (p in seq_len(q)) {
        acc <- 0
        for (k in seq_len(if (triangular) p else q)) acc <- acc + bt[[k]] * LG[p, k]
        lin[[p]] <- acc
      }
      Rb <- numeric(S)
      for (s in seq_len(S)) {
        r[[s]] <- r[[s]] + Zm[s, j] * sd_b[[j]]
        Rb[[s]] <- r[[s]] * gg[[j]]
      }
      a <- lin[seq_len(M)]
      vd <- lin[M + seq_len(S)]
      vw <- numeric(S)
      for (s in seq_len(S)) {
        acc <- 0
        for (u in seq_len(S)) acc <- acc + Rb[[u]] * LB[s, u]
        v <- sqrt2 * acc - ct[[j]] * trA[[s]]
        quad <- 0
        for (nn in seq_len(M)) {
          tq <- 0
          for (mm in seq_len(M)) tq <- tq + a[[mm]] * A[mm, nn, s]
          quad <- quad + tq * a[[nn]]
        }
        v <- v + quad
        if (cross) {
          cc <- 0
          for (jj in seq_len(M)) cc <- cc + a[[jj]] * lin[[M + S + (s - 1L) * M + jj]]
          v <- v + 2 * cc
        }
        vw[[s]] <- v
      }
      tw <- 0
      td <- 0
      for (nn in seq_len(S)) {
        t1 <- 0
        t2 <- 0
        for (s in seq_len(S)) {
          t1 <- t1 + vw[[s]] * Bi[s, nn]
          t2 <- t2 + vd[[s]] * Di[s, nn]
        }
        tw <- tw + t1 * vw[[nn]]
        td <- td + t2 * vd[[nn]]
      }
      Tj <- tw / gw[[j]] + td / gd[[j]]
      if (j == 1L) mx <- Tj
      else if (!is.nan(mx) && (is.nan(Tj) || Tj > mx)) mx <- Tj
    }
    out[[d]] <- mx
  }
  out
}

spectral_args <- function() {
  set.seed(41)
  q <- 14L
  S <- 4L
  M <- 2L
  Tn <- 12L
  tt <- seq.int(5L, 16L)
  n <- 21L
  list(LG = matrix(rnorm(q * q), q, q), LB = matrix(rnorm(S * S), S, S),
       A = array(rnorm(M * M * S), c(M, M, S)), trA = rnorm(S),
       Bi = crossprod(matrix(rnorm(S * S), S, S)),
       Di = crossprod(matrix(rnorm(S * S), S, S)), M = M, cross = TRUE,
       sd_inc = sqrt(c(tt[[1L]], diff(tt), n - tt[[Tn]]) / n),
       tn = tt / n, sc_br = sqrt(n / (n - 1)), ct = tt * (n - tt) / (n * (n - 1)),
       sd_b = runif(Tn), gg = (n - tt)^2 / (n * (n - 1)), gw = runif(Tn) + 0.5,
       gd = runif(Tn) + 0.5)
}

test_that("compiled spectral draws are identical to an R loop on the same deviates", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  args <- spectral_args()
  S <- 4L
  Tn <- length(args$tn)
  for (triangular in c(FALSE, TRUE)) {
    for (cross in c(TRUE, FALSE)) {
      for (MM in c(0L, 2L)) {
        a <- args
        a$M <- MM
        a$cross <- cross
        qq <- MM + S + if (cross) S * MM else 0L
        a$LG <- args$LG[seq_len(qq), seq_len(qq), drop = FALSE]
        if (triangular) a$LG[upper.tri(a$LG)] <- 0
        a$A <- args$A[seq_len(MM), seq_len(MM), , drop = FALSE]
        a$triangular <- triangular
        D <- 11L                                       # one full block of 8 and a partial block
        per <- qq * (Tn + 1L) + S * Tn
        normals <- lapply(seq_len(D), function(d) {
          set.seed(7)
          mgcpd:::mgcpd_spectral_normals_cpp(per, d - 1L)
        })
        set.seed(7)
        compiled <- do.call(mgcpd:::mgcpd_spectral_draws_cpp,
                            c(list(D = D), a, list(nthreads = 1L)))
        reference <- do.call(ref_spectral_loop,
                             c(list(D = D), a, list(normals = normals)))
        # Compilers may contract a * b + c into one fused operation on some
        # platforms (e.g. arm64); identity is required where they do not.
        if (identical(R.version$arch, "x86_64")) {
          expect_identical(compiled, reference)
        } else {
          expect_equal(compiled, reference, tolerance = 1e-12)
        }
      }
    }
  }
})

test_that("seeded spectral draws are fixed by the seed, nested in D and thread-free", {
  args <- spectral_args()
  args$triangular <- FALSE
  draw <- function(D, seed, nthreads = 1L) {
    set.seed(seed)
    do.call(mgcpd:::mgcpd_spectral_draws_cpp,
            c(list(D = D), args, list(nthreads = nthreads)))
  }
  a <- draw(37L, 3L)
  expect_length(a, 37L)
  expect_true(all(is.finite(a)))
  expect_identical(draw(37L, 3L), a)
  expect_identical(draw(9L, 3L), a[1:9])
  expect_identical(draw(37L, 3L, nthreads = 3L), a)
  expect_false(identical(draw(37L, 4L), a))
  expect_length(draw(0L, 3L), 0L)
  # The draw loop consumes exactly two uniforms of R's generator.
  set.seed(3)
  invisible(draw(5L, 3L))
  set.seed(3)
  invisible(stats::runif(2L))
  after_two <- stats::runif(1L)
  set.seed(3)
  invisible(do.call(mgcpd:::mgcpd_spectral_draws_cpp,
                    c(list(D = 5L), args, list(nthreads = 1L))))
  expect_identical(stats::runif(1L), after_two)
})

test_that("the generator gives standard normal deviates", {
  set.seed(5)
  z <- mgcpd:::mgcpd_spectral_normals_cpp(20000L, 0L)
  expect_lt(abs(mean(z)), 0.03)
  expect_lt(abs(stats::var(z) - 1), 0.04)
  expect_gt(stats::ks.test(z, "pnorm")$p.value, 1e-4)
})

test_that("the spectral set-up and seeded draws equal the reference implementation", {
  skip_on_cran()  # exact comparison; floating point differs across CRAN platforms
  # fixtures/spectral_v4_reference.rds (generated by the reference implementation):
  # set-up of the reference spectral_setup() and draws of the reference loops
  # spectral_fast4.cpp (triangular factor) and spectral_fast3.cpp (full PSD
  # square root) of the reference implementation, for retained
  # eigenvectors Q stored in the fixture (M = 0, 1, 2).
  fixture <- readRDS(testthat::test_path("fixtures", "spectral_v4_reference.rds"))
  set.seed(fixture$data_seed)
  Z <- sqrt(3 / 5) * matrix(rt(50 * 6, 5), 50, 6)
  set.seed(fixture$graph_seed)
  graphs <- mgcpd:::.mgcpd_build_view_graphs(Z, 1:4, 15L)
  W <- mgcpd:::.mgcpd_compute_w_quantities(graphs, 50L, 4L)
  func <- mgcpd:::.mgcpd_graph_functionals(graphs, W, 50L)
  for (name in names(fixture$cases)) {
    ref <- fixture$cases[[name]]
    su <- mgcpd:::.mgcpd_spectral_setup(func, ref$Q, ref$n0, ref$n1)
    expect_true(su$triangular, info = name)
    expect_equal(su$YY, ref$YY, tolerance = 1e-10, info = name)
    expect_equal(su$LB, ref$LB_signed, tolerance = 1e-10, info = name)
    # The package fixes the column signs of the triangular factor.
    expect_equal(su$factor, ref$factor_signed, tolerance = 1e-10, info = name)
    expect_true(all(diag(su$factor) >= 0), info = name)
    expect_equal(tcrossprod(su$LG), tcrossprod(ref$LG), tolerance = 1e-10,
                 info = name)
    expect_equal(su$trA, ref$trA, tolerance = 1e-10, info = name)
    expect_equal(su$Bi, ref$Bi, tolerance = 1e-10, info = name)
    set.seed(ref$seed)
    got <- mgcpd:::mgcpd_spectral_draws_cpp(
      ref$D, if (ref$triangular) ref$factor else ref$LG, ref$LB, ref$A,
      ref$trA, ref$Bi, ref$Di, ref$M, TRUE, su$sd_inc, su$tt / su$n,
      su$sc_br, su$ct, su$sd_b, su$gg, su$gw, su$gd, ref$triangular, 1L
    )
    if (identical(R.version$arch, fixture$arch)) {
      expect_identical(got, ref$maxima, info = name)
    } else {
      expect_equal(got, ref$maxima, tolerance = 1e-10, info = name)
    }
    # The full calculation from the package set-up agrees to rounding when
    # the reference factors already follow the package's sign convention.
    if (ref$triangular && all(diag(ref$factor) >= 0) &&
        isTRUE(all.equal(ref$LB, ref$LB_signed))) {
      full <- mgcpd:::.mgcpd_spectral_maxima(func, ref$Q, ref$n0, ref$n1,
                                             ref$D, seed = ref$seed)
      expect_equal(as.numeric(full), ref$maxima, tolerance = 1e-8, info = name)
    }
  }
})
