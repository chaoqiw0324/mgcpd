# Public MGCPD interface.

.mgcpd_as_matrix <- function(data) {
  if (is.data.frame(data)) {
    if (!all(vapply(data, is.numeric, logical(1)))) {
      stop("All data.frame columns must be numeric.")
    }
    data <- as.matrix(data)
  } else if (!is.matrix(data)) {
    stop("data must be a numeric matrix or numeric data.frame.")
  }

  if (!is.numeric(data) || length(dim(data)) != 2L) {
    stop("data must be a numeric matrix or numeric data.frame.")
  }
  if (nrow(data) < 6L || ncol(data) < 1L) {
    stop("data must have at least 6 rows and 1 column.")
  }
  if (any(!is.finite(data))) {
    stop("data must contain only finite values.")
  }
  data
}

.mgcpd_validate_powers <- function(s) {
  if (!is.numeric(s) || !is.null(dim(s)) ||
      length(s) < 1L || any(!is.finite(s))) {
    stop("s must be a non-empty numeric vector.")
  }
  if (any(s < 1) || any(s > .Machine$integer.max) ||
      any(s != floor(s))) {
    stop("s must contain positive integers no greater than .Machine$integer.max.")
  }
  if (anyDuplicated(s)) {
    stop("s must contain distinct positive integers (no duplicates).")
  }
  as.integer(s)
}
.mgcpd_scan_window <- function(n, scan_range = c(0.1, 0.9)) {
  if (!is.numeric(scan_range) || length(scan_range) != 2L ||
      any(!is.finite(scan_range)) ||
      scan_range[[1]] <= 0 || scan_range[[2]] >= 1 ||
      scan_range[[1]] >= scan_range[[2]]) {
    stop("scan_range must satisfy 0 < lower < upper < 1.")
  }

  bounds <- c(
    n0 = max(2, ceiling(scan_range[[1]] * n)),
    n1 = min(n - 2, floor(scan_range[[2]] * n))
  )
  if (bounds[[1]] >= bounds[[2]]) {
    stop("scan_range must contain at least two candidate split points.")
  }
  bounds
}

.mgcpd_resolve_k <- function(n, k, lambda) {
  if (is.null(k)) {
    if (!is.numeric(lambda) || length(lambda) != 1L ||
        !is.finite(lambda) || lambda <= 0) {
      stop("lambda must be a positive finite scalar when k is NULL.")
    }
    K <- round(n^lambda)
    K <- min(n - 1L, max(1L, K))
    return(list(K = as.integer(K), source = "lambda"))
  }

  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
      k < 1L || k >= n || k != floor(k)) {
    stop("k must be an integer in {1,...,n-1}.")
  }
  list(K = as.integer(k), source = "explicit")
}
#' Multi-graph change-point detection
#'
#' Runs MGCPD on a numeric matrix or numeric data.frame. The defaults reproduce
#' the current paper construction: s = 1:4, Manhattan power views,
#' k = round(n^0.7), rho = 0.3, a 10%-90% scan window and the adaptive
#' p-value.
#'
#' @param data Finite numeric matrix or numeric data.frame with observations in
#'   ordered rows, at least six rows and one column. For a univariate series,
#'   supply a one-column matrix or data.frame.
#' @param s Nonempty vector of distinct positive integer powers, no greater than
#'   \code{.Machine$integer.max}. Each view uses elementwise \code{data^s[j]}.
#'   Default is \code{1:4}.
#' @param distance Distance method passed to stats::dist. Supported values are
#'   "manhattan", "euclidean", "maximum", "canberra", "binary", and
#'   "minkowski".
#' @param k Optional integer graph degree in \code{1:(n-1)}. If supplied,
#'   \code{k} overrides \code{lambda}.
#' @param lambda Positive finite graph-density exponent used when \code{k} is
#'   \code{NULL}. The selected degree is \code{round(n^lambda)}, clamped to
#'   \code{[1, n-1]}. Otherwise \code{lambda} is recorded without validation.
#'   Default is 0.7.
#' @param rho Rank-blending parameter in [0,1]. Default is 0.3.
#' @param scan_range Two finite proportions satisfying
#'   \code{0 < lower < upper < 1}. Candidate split positions run from
#'   \code{max(2, ceiling(lower*n))} to \code{min(n-2, floor(upper*n))},
#'   inclusive. At least two candidates must remain after rounding and clamping.
#'   Default is \code{c(0.1, 0.9)}.
#' @param p Positive finite Minkowski exponent used only when
#'   \code{distance = "minkowski"}.
#' @param ties.method A single ranking tie method passed to \code{base::rank}:
#'   \code{"average"}, \code{"first"}, \code{"last"}, \code{"random"},
#'   \code{"max"}, or \code{"min"}. Default is \code{"random"}.
#' @param calibration P-value calculation: \code{"adaptive"} (default) for the
#'   adaptive p-value of the paper described in Details, which selects
#'   the permutation p-value, the Woodroofe--Siegmund tail approximation or the
#'   spectral approximation; \code{"ws"} for the Woodroofe--Siegmund tail
#'   approximation; or \code{"permutation"} for uniform reorderings with the
#'   pooled-sample graphs held fixed.
#' @param nperm Positive integer number of reorderings for permutation
#'   calibration, at most \code{.Machine$integer.max}. Default is 1000.
#'   Used by \code{"permutation"} and by the permutation branch of
#'   \code{"adaptive"}; ignored otherwise.
#' @param permutation_seed Optional nonnegative R integer seed for the
#'   permutation draws. Graph construction still uses the caller's RNG.
#'   When supplied, the RNG state at entry to permutation sampling is restored
#'   afterwards. With \code{NULL}, draws advance the caller's RNG. Ignored
#'   unless permutation draws are made.
#' @param ndraws Positive integer number \eqn{D} of Monte Carlo draws of the
#'   reference maximum in the spectral approximation, at most
#'   \code{.Machine$integer.max}. Default is 1000, the paper setting.
#'   Used only by the spectral branch of \code{"adaptive"}.
#' @param spectral_seed Optional nonnegative R integer seed for the spectral
#'   draws, with the same RNG semantics as \code{permutation_seed}. Ignored
#'   unless spectral draws are made.
#' @param scan_solver Numerical evaluation of the joint scan statistic:
#'   \code{"whitened"} (default) evaluates it in block-diagonalised form,
#'   \code{T_w(t) + T_diff(t)}, with Cholesky-based inverses of the
#'   \code{S x S} matrices (generalized inverse only if a Cholesky factorization
#'   fails); \code{"legacy"} is the L3 evaluation of 0.0.0.9004, with
#'   \code{MASS::ginv()} of the raw-scale \code{2S x 2S} covariance at each
#'   candidate. The two agree to rounding error on the default graphs. On
#'   nearly collinear views the raw-scale covariance can be so ill-conditioned
#'   that \code{MASS::ginv()} drops a direction, and the legacy value is then
#'   smaller.
#' @return An object of class \code{mgcpd_result}, a list with:
#'   \describe{
#'     \item{scan}{Maximum joint quadratic scan statistic; \code{NA} if a finite
#'       maximum is unavailable.}
#'     \item{tau}{First maximizing split position. Rows \code{1:tau} precede
#'       the split and rows \code{(tau+1):n} follow it. \code{NA} if all scan
#'       entries are missing.}
#'     \item{pval}{P-value from the selected calibration; see Details for its
#'       interpretation and missing values.}
#'     \item{T_all}{Joint scan statistics in the order \code{seq.int(n0, n1)}.}
#'     \item{K, k_source}{Selected graph degree and \code{"lambda"} or
#'       \code{"explicit"} indicating how it was chosen.}
#'     \item{n0, n1, scan_range}{Inclusive candidate bounds and requested
#'       proportions.}
#'     \item{S, s}{Number of views and integer vector of their powers.}
#'     \item{lambda, distance, rho, p, ties_method}{Recorded input settings.
#'       \code{lambda} can be \code{NULL} when explicit \code{k} is used.}
#'     \item{n, dimension, call}{Sample size, input column count and supplied call.}
#'     \item{calibration, package_version}{Requested calibration and version
#'       of the loaded package namespace.}
#'     \item{method_used}{The p-value actually reported in \code{pval}:
#'       \code{"ws"}, \code{"permutation"} or \code{"spectral"}.}
#'     \item{threshold}{With \code{calibration = "adaptive"}, the cutoff
#'       \eqn{\epsilon_n^2 = \log n / \mathrm{round}(n^{0.7})}; \code{NA}
#'       otherwise.}
#'     \item{lambda_max_K}{Largest eigenvalue of the kernel matrix \code{K};
#'       \code{NA} when it was not computed (other calibrations, or
#'       \code{n < 200}).}
#'     \item{n_retained}{Number of eigenvectors of \code{K} retained by the
#'       spectral approximation (eigenvalue at least \code{threshold}); 0 when
#'       the adaptive p-value uses the tail approximation, \code{NA} when the
#'       spectrum was not computed.}
#'     \item{permutation}{\code{NULL} unless permutation draws were made.
#'       Otherwise a list containing \code{nperm}, \code{exceedances}, the
#'       vector \code{maxima}, \code{seed} and \code{rng_kind}.}
#'     \item{spectral}{\code{NULL} unless spectral draws were made. Otherwise
#'       a list containing \code{ndraws}, \code{exceedances}, the vector
#'       \code{maxima}, \code{seed}, \code{rng_kind} and
#'       \code{triangular_factor} (whether the draws used the triangular
#'       factor of the Gram matrix; see Details).}
#'     \item{scan_solver}{The scan evaluation used.}
#'   }
#' @details
#' \strong{Adaptive p-value.} With \code{calibration = "adaptive"}, the
#' p-value follows Section 3.2 of the paper, with the sample-size
#' threshold \eqn{n_* = 200} and the cutoff
#' \eqn{\epsilon_n^2 = \log n / \mathrm{round}(n^{0.7})}. Both are fixed by the
#' paper and are not arguments; the cutoff uses \eqn{\mathrm{round}(n^{0.7})}
#' even when \code{k} or \code{lambda} changes the graph degree. If
#' \eqn{n < 200}, the permutation p-value with \code{nperm} reorderings is
#' reported. If \eqn{n \ge 200}, the largest eigenvalue
#' \eqn{\lambda_{\max}(K)} of the kernel matrix
#' \eqn{K = \sum_{s,s'} (B_w^{-1})_{ss'} \zeta_s \zeta_{s'}} (with
#' \eqn{\zeta_s} the doubly centered graph kernel of view \eqn{s}) is computed
#' by a matrix-free Lanczos iteration. If
#' \eqn{\lambda_{\max}(K) \le \epsilon_n^2}, the Woodroofe--Siegmund tail
#' approximation (as with \code{calibration = "ws"}) is reported; otherwise
#' the spectral approximation retains the eigenvectors of \eqn{K} with
#' eigenvalue at least \eqn{\epsilon_n^2}, draws \code{ndraws} independent
#' maxima of the reference scan process built from them and the remaining
#' bulk, and reports \code{(1 + exceedances)/(ndraws + 1)}, where
#' \code{exceedances} counts reference maxima greater than or equal to the
#' observed maximum. The p-value used is recorded in \code{method_used}, and
#' \code{threshold}, \code{lambda_max_K} and \code{n_retained} record the
#' quantities that selected it.
#'
#' The spectral draws are computed in compiled code. Each draw has its own
#' xoshiro256++ generator, with standard normal deviates from Boost.Random's
#' ziggurat method, seeded from two uniform values of R's generator, so
#' \code{spectral_seed} or \code{set.seed()} fixes the draws. The Gram matrix
#' of the linear functionals is factorized by a QR decomposition into a
#' triangular factor; if that decomposition pivots, its positive
#' semidefinite square root is used instead (\code{triangular_factor} is
#' then \code{FALSE}). Both factorizations give the same reference
#' distribution. The signs of the retained eigenvectors and the column signs
#' of the factors are fixed (a positive entry of largest absolute value in
#' each column, and a positive diagonal for the triangular factor), so that the
#' seeded draws do not depend on the arbitrary signs of numerically computed
#' eigenvectors. When the package is compiled with OpenMP, the draws are
#' shared among \code{getOption("mgcpd.threads", 1)} threads; the draws do not
#' depend on the number of threads.
#'
#' \strong{Tail approximation.} With \code{calibration = "ws"}, \code{pval}
#' is evaluated by numerical integration using the retained finite-n boundary
#' functions and clipped to \code{[0,1]}. It is a Woodroofe--Siegmund working
#' approximation, not a finite-sample exact permutation p-value or a simulated
#' Gaussian-process calibration. Reference behavior is preserved: a missing or
#' nonpositive scan statistic, or a caught integration error, produces
#' \code{NA}. An \code{NA} value does not determine a significance decision.
#' The presence of a maximizing \code{tau} alone does not establish a change.
#'
#' \strong{Permutation p-value.} With \code{calibration = "permutation"}, the
#' graphs and their moment quantities are held fixed while their vertices are
#' uniformly reordered. The joint statistic is maximized over the same
#' candidate positions for each ordering. The reported Monte Carlo p-value is
#' \code{(1 + exceedances)/(nperm + 1)}, where \code{exceedances} counts
#' permuted maxima greater than or equal to the observed maximum. This is
#' distinct from exhaustive permutation enumeration. The permuted scans are
#' evaluated by edge accumulation in compiled code; the orders are drawn as in
#' 0.0.0.9004, so a given \code{permutation_seed} reproduces them.
#'
#' The statistic, its maximizer and the scan path do not depend on the
#' calibration.
#'
#' Permutation inference requires exchangeability under the null and graph
#' construction that does not use time labels. Independent, identically
#' distributed observations are a sufficient setting. Order-sensitive tie
#' rules can violate the graph requirement when distances tie; the default
#' uses randomized ranks. Serial dependence needs a separate justification.
#'
#' The default joint quadratic form inverts the two \code{S x S} blocks by
#' Cholesky factorization. Computing these inverses does not verify the graph
#' or covariance assumptions needed for the tail or spectral approximations
#' under an arbitrary custom view configuration.
#'
#' Random rank tie handling uses the caller's R random-number generator. Set a
#' seed immediately before each call for reproducibility under the same R/RNG
#' implementation. Graphs and temporary distance/rank matrices are dense;
#' storing the view graphs uses memory of order \code{length(s)*n^2}.
#' Nonfinite transformed observations, distances or kernel weights, and
#' nonpositive view bandwidths, are errors.
#' @examples
#' set.seed(20261027)
#' z <- matrix(rnorm(40 * 4), nrow = 40)
#' z[21:40, ] <- z[21:40, ] + 1
#' # n = 40 < 200: the adaptive p-value is the permutation p-value.
#' set.seed(27)
#' fit <- mgcpd(z, nperm = 199L, permutation_seed = 42L)
#' print(fit)
#' summary(fit)
#' positions <- seq.int(fit$n0, fit$n1)
#' stopifnot(fit$tau == positions[which.max(fit$T_all)])
#' set.seed(27)
#' ws <- mgcpd(z, calibration = "ws")
#' c(ws$pval, fit$pval)
#'
#' # n = 200: the spectrum of K selects the tail or the spectral approximation.
#' set.seed(1)
#' x <- matrix(rt(200 * 20, df = 5), nrow = 200) / sqrt(5 / 3)
#' set.seed(2)
#' big <- mgcpd(x, ndraws = 200L, spectral_seed = 3L)
#' c(big$method_used, big$lambda_max_K, big$threshold, big$n_retained)
#' @export
mgcpd <- function(
    data,
    s = 1:4,
    distance = "manhattan",
    k = NULL,
    lambda = 0.7,
    rho = 0.3,
    scan_range = c(0.1, 0.9),
    p = 2,
    ties.method = "random",
    calibration = c("adaptive", "ws", "permutation"),
    nperm = 1000L,
    permutation_seed = NULL,
    ndraws = 1000L,
    spectral_seed = NULL,
    scan_solver = c("whitened", "legacy")
) {
  Z <- .mgcpd_as_matrix(data)
  powers <- .mgcpd_validate_powers(s)
  calibration <- match.arg(calibration)
  scan_solver <- match.arg(scan_solver)
  if (calibration %in% c("permutation", "adaptive")) {
    permutation_settings <- .mgcpd_validate_permutation(nperm, permutation_seed)
  }
  if (calibration == "adaptive") {
    spectral_settings <- .mgcpd_validate_spectral(ndraws, spectral_seed)
  }
  distance <- match.arg(
    distance,
    c(
      "manhattan", "euclidean", "maximum",
      "canberra", "binary", "minkowski"
    )
  )

  if (!is.numeric(rho) || length(rho) != 1L ||
      !is.finite(rho) || rho < 0 || rho > 1) {
    stop("rho must be a finite scalar in [0,1].")
  }
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0) {
    stop("p must be a positive finite scalar.")
  }
  if (!is.character(ties.method) || length(ties.method) != 1L ||
      is.na(ties.method) ||
      !ties.method %in% c("average", "first", "last", "random", "max", "min")) {
    stop("ties.method must be one supported ranking tie method.")
  }

  n <- nrow(Z)
  k_info <- .mgcpd_resolve_k(n, k = k, lambda = lambda)
  bounds <- .mgcpd_scan_window(n, scan_range)
  graphs <- .mgcpd_build_view_graphs(
    Z,
    powers = powers,
    K = k_info$K,
    distance = distance,
    rho = rho,
    p = p,
    ties.method = ties.method
  )

  S_use <- length(powers)
  U <- .mgcpd_compute_u_arrays(
    graphs, bounds[[1]], bounds[[2]], n
  )
  W <- .mgcpd_compute_w_quantities(
    graphs, n, S_use
  )
  func <- NULL
  if (scan_solver == "legacy") {
    fit <- .mgcpd_scan_variant(
      U, W, seq_len(S_use),
      bounds[[1]], bounds[[2]], n
    )
  } else {
    func <- .mgcpd_graph_functionals(graphs, W, n)
    fit <- .mgcpd_scan_whitened(U, func, bounds[[1]], bounds[[2]], n)
    fit$pval <- .mgcpd_ws_pvalue_ts(fit$scan, bounds[[1]], bounds[[2]], n, S_use)
    fit <- fit[c("scan", "tau", "pval", "T_all")]
  }

  fit$K <- k_info$K
  fit$n0 <- unname(bounds[[1]])
  fit$n1 <- unname(bounds[[2]])
  fit["lambda"] <- list(lambda)
  fit$S <- S_use
  fit$s <- powers
  fit$distance <- distance
  fit$rho <- rho
  fit$p <- p
  fit$scan_range <- scan_range
  fit$k_source <- k_info$source
  fit$ties_method <- ties.method
  fit$n <- n
  fit$dimension <- ncol(Z)
  fit$call <- match.call()
  fit$calibration <- calibration
  fit$package_version <- as.character(getNamespaceVersion("mgcpd"))
  fit$method_used <- "ws"
  fit$threshold <- NA_real_
  fit$lambda_max_K <- NA_real_
  fit$n_retained <- NA_integer_
  fit["permutation"] <- list(NULL)
  fit["spectral"] <- list(NULL)
  fit$scan_solver <- scan_solver

  run_permutation <- function() {
    if (is.null(func)) func <<- .mgcpd_graph_functionals(graphs, W, n)
    perm <- .mgcpd_permutation_calibration(
      graphs, W, bounds[[1]], bounds[[2]], n, fit$scan,
      permutation_settings$nperm, permutation_settings$seed, func = func
    )
    fit$pval <<- (1 + perm$exceedances) / (perm$nperm + 1)
    fit$permutation <<- perm
    fit$method_used <<- "permutation"
  }

  if (calibration == "permutation") {
    run_permutation()
  } else if (calibration == "adaptive") {
    fit$threshold <- .mgcpd_adaptive_threshold(n)
    if (n < .MGCPD_N_STAR) {
      run_permutation()
    } else {
      if (length(fit$scan) != 1L || !is.finite(fit$scan)) {
        stop("The adaptive p-value requires a finite observed scan statistic.")
      }
      if (is.null(func)) func <- .mgcpd_graph_functionals(graphs, W, n)
      eig <- .mgcpd_k_eigs(func, fit$threshold)
      fit$lambda_max_K <- eig$lambda_max
      if (eig$lambda_max <= fit$threshold) {
        fit$n_retained <- 0L
      } else {
        spectral <- .mgcpd_spectral_calibration(
          func, eig, bounds[[1]], bounds[[2]], fit$scan,
          spectral_settings$ndraws, spectral_settings$seed
        )
        fit$n_retained <- eig$n_retained
        fit$pval <- (1 + spectral$exceedances) / (spectral$ndraws + 1)
        fit$spectral <- spectral
        fit$method_used <- "spectral"
      }
    }
  }

  class(fit) <- c("mgcpd_result", "list")
  fit
}
