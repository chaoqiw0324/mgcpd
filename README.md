# mgcpd

`mgcpd` is an R package for multi-graph change-point detection (MGCPD). It
scans a multivariate or high-dimensional sequence for a single change-point
using several dependent similarity graphs at once. By default it builds four
views of the data, `z, z^2, z^3, z^4` (elementwise powers) with Manhattan
distance, constructs a rank-blended nearest-neighbor graph for each view, and
combines the weighted and difference components of the edge-weight sums of all
graphs in one joint scan statistic. Distance matrices or graphs computed by
the user can be supplied in place of the data.

The public function is `mgcpd()`; `print()`, `summary()` and `plot()` methods
describe its result. The method is described in

> Wu, C., Cai, Z., Chen, H. and Zhou, D. (2026). Change-point detection with
> multiple similarity graphs. Manuscript.

## Installation

```r
# install.packages("remotes")
remotes::install_github("chaoqiw0324/mgcpd", build_vignettes = TRUE)
library(mgcpd)
```

While the repository is private, `install_github()` needs a GitHub personal
access token with read access to it, for example in the environment variable
`GITHUB_PAT`.

The package contains C++ code (Rcpp, with Boost.Random headers from the BH
package), so a C++ compiler toolchain is needed to install from source. OpenMP
is used for the spectral draws when R was built with it (typically Linux); the
draws do not depend on the number of threads (option `mgcpd.threads`, default
1). `MASS`, `Rcpp` and `RSpectra` are the runtime dependencies; `BH` is needed
at compile time only.

## A small example

```r
library(mgcpd)

set.seed(20261027)
z <- matrix(rnorm(40 * 4), nrow = 40)
z[21:40, ] <- z[21:40, ] + 1

set.seed(27)
fit <- mgcpd(z)
print(fit)
summary(fit)
plot(fit)

fit$tau    # estimated change-point: rows 1:tau versus (tau + 1):40
fit$pval
```

Observations must be in time order in the rows. A split at `tau` divides rows
`1:tau` from rows `(tau + 1):nrow(z)`; it is the maximizing candidate within the
scan interval. The function always reports a maximizing split, so `tau` alone
is not a significance decision; use `pval`.

The package also contains synthetic teaching data and a tutorial:

```r
data("mgcpd_example", package = "mgcpd")
set.seed(27)
example_fit <- mgcpd(mgcpd_example$data)
plot(example_fit)
vignette("mgcpd", package = "mgcpd")
citation("mgcpd")
```

## Interface

```r
mgcpd(data = NULL, s = 1:4, distance = "manhattan", k = NULL,
      lambda = 0.7, rho = 0.3, scan_range = c(0.1, 0.9),
      p = 2, ties.method = "random",
      calibration = c("adaptive", "ws", "permutation"),
      nperm = 1000L, permutation_seed = NULL,
      ndraws = 1000L, spectral_seed = NULL,
      scan_solver = c("whitened", "legacy"),
      distances = NULL, graphs = NULL)
```

- `data`: finite numeric matrix or numeric data frame, at least six rows and
  one column. Supply a one-column matrix for a univariate series. Instead of
  `data`, `distances` or `graphs` can be supplied; see below.
- `s`: distinct positive integer powers. Each view uses elementwise `data^s`.
- `distance`: a `stats::dist()` method: `"manhattan"`, `"euclidean"`,
  `"maximum"`, `"canberra"`, `"binary"`, or `"minkowski"`.
- `k`: graph degree, an integer in `1:(n - 1)`. With `k = NULL`, the package
  uses `round(n^lambda)`, clamped to `[1, n - 1]`.
- `rho`: rank-blending weight in `[0, 1]`.
- `scan_range`: two proportions with `0 < lower < upper < 1`. Candidate splits
  run from `max(2, ceiling(lower * n))` through `min(n - 2, floor(upper * n))`.
- `p`: exponent for Minkowski distance.
- `ties.method`: passed to `rank()` for distance ranks.
- `calibration`: `"adaptive"` (default), `"ws"` or `"permutation"`.
- `nperm`, `permutation_seed`: number of permutations and an optional seed.
- `ndraws`, `spectral_seed`: number of spectral reference draws and an
  optional seed.
- `scan_solver`: `"whitened"` (default) inverts the two `S x S` covariance
  blocks by Cholesky factorization; `"legacy"` uses `MASS::ginv()` on the
  `2S x 2S` covariance. They agree to rounding error on the default graphs.

Full argument and return-field details are in `?mgcpd`.

## Supplying distance matrices or graphs

Instead of `data`, `mgcpd()` accepts one distance matrix per view, or the
weighted graphs themselves. Exactly one of `data`, `distances` and `graphs` is
supplied; the default call with `data` is unchanged.

- `distances`: a list of `n x n` distance matrices or `dist` objects, rows in
  time order. Each view gets the default graph: a rank-blended
  nearest-neighbor graph of degree `k` (default `round(n^0.7)`) with blending
  weight `rho`, and Gaussian kernel weights with the median distance as
  bandwidth. `s`, `distance` and `p` do not apply.
- `graphs`: a list of `n x n` symmetric, nonnegative weight matrices with a
  zero diagonal, vertices in time order. They are used as given; `s`,
  `distance`, `p`, `k`, `lambda`, `rho` and `ties.method` do not apply.

Setting an argument that does not apply is an error. A single matrix gives
one view, that is, a single-graph scan. Passing the Manhattan distances of the
power views reproduces the default call:

```r
d <- lapply(1:4, function(s) dist(z^s, method = "manhattan"))
set.seed(27)
fit_d <- mgcpd(distances = d)   # same statistic, tau and p-value as mgcpd(z)
```

This allows views other than elementwise powers, and data that are not
vectors (networks, curves, text), for which the user computes the distances.
The permutation p-value needs distances or graphs computed without the time
order. The tail and spectral approximations rest on the graph conditions of
the paper, which supplied graphs need not satisfy.

## P-values

- `"adaptive"` (default): for `n < 200`, the permutation p-value. Otherwise
  the largest eigenvalue of the kernel matrix
  `K = sum_{s,s'} (Bw^{-1})_{ss'} zeta_s zeta_{s'}` of the doubly centered
  graphs is computed by a matrix-free Lanczos iteration. If it is at most
  `log(n) / round(n^0.7)`, the Woodroofe-Siegmund tail approximation is used;
  otherwise the spectral approximation retains the eigenvectors of `K` with
  eigenvalue at least that cutoff and reports
  `(1 + exceedances) / (ndraws + 1)`. The p-value used is recorded in
  `method_used`.
- `"permutation"`: the pooled-sample graphs are held fixed and the
  observations are reordered uniformly at random; the p-value is
  `(1 + exceedances) / (nperm + 1)`.
- `"ws"`: the Woodroofe-Siegmund tail approximation with finite-n boundary
  functions.

Permutation inference requires observations that are exchangeable under the
null hypothesis, for example independent and identically distributed
observations. Serial dependence requires a separate justification.

## Reproducibility and memory

The default `ties.method = "random"` uses R's random-number generator, so call
`set.seed()` immediately before each call when comparing results. When
`permutation_seed` or `spectral_seed` is supplied, only the corresponding draws
use that seed, and the caller's RNG state is restored afterwards.

The implementation stores dense `n` by `n` matrices, one weighted graph per view
and temporary distance and rank matrices, so memory grows quadratically with
`n`. The eigenproblem of `K` is solved without forming `K`.

## Tests

The test suite compares the graph, moment and scan functions with a frozen
reference implementation (`inst/provenance/`), checks stored end-to-end and
calibration fixtures, the adaptive p-value, the spectral approximation, the
result methods, and input validation. Run it with
`devtools::test()` or `R CMD check`.

## License

GPL-3.
