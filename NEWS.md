# mgcpd 0.1.0

- First CRAN release. Functions and results are unchanged from 0.0.0.9008.
- Tests that compare exactly with stored reference results, or compiled code
  with R code, are skipped on CRAN, where floating-point results can differ
  across platforms. They run under `devtools::test()` or with the environment
  variable `NOT_CRAN=true`.

# mgcpd 0.0.0.9008

- Hao Chen is added as an author, with ORCID identifiers for Zexi Cai and
  Doudou Zhou; the maintainer's address in `?mgcpd-package` is corrected.
- Arguments are checked only where they are used: `nperm` and
  `permutation_seed` when the permutation p-value is computed, `ndraws` and
  `spectral_seed` when the spectral approximation is computed, and `distance`
  when `data` is supplied. Results are unchanged.
- The tests compare with the stored reference results to a relative
  tolerance of 1e-12 or 1e-13 instead of exactly, so that they pass on other
  platforms.
- `mgcpd()` accepts, in place of `data`, one distance matrix per view
  (`distances`), from which the default graphs are built, or the weighted
  graphs themselves (`graphs`). Exactly one of the three is supplied, and
  arguments that do not apply to the input are refused. The default call is
  unchanged; passing the Manhattan distances of the power views, or the graphs
  built from them, reproduces it exactly. The result has a new field `input`.

# mgcpd 0.0.0.9007

First version in this repository.

- `mgcpd()` scans a multivariate sequence for one change-point with
  several similarity graphs: by default the power views `s = 1:4` with
  Manhattan distance, rank-blended nearest-neighbor graphs with
  `k = round(n^0.7)` and blending weight `rho = 0.3`, and candidate splits
  between 10% and 90% of the sample.
- The default p-value is the adaptive p-value of the paper:
  permutation for `n < 200`; otherwise the Woodroofe-Siegmund tail
  approximation when `lambda_max(K) <= log(n) / round(n^0.7)`, and the
  spectral approximation with `ndraws = 1000` draws otherwise.
  `calibration = "ws"` and `"permutation"` request the other p-values
  directly.
- `print()`, `summary()` and `plot()` methods, the teaching data
  `mgcpd_example`, and the tutorial `vignette("mgcpd")`.
