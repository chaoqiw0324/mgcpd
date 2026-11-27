# mgcpd 0.0.0.9008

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
