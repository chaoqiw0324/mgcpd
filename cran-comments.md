## Submission

This is a new submission.

## Test environments

* local macOS (x86_64), R 4.3.3
* win-builder, R-devel
* (add further environments here before submitting)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission.

## Notes for the reviewers

* The OpenMP draw loop in the spectral approximation uses
  `getOption("mgcpd.threads", 1L)` threads, so a single thread by default.
* Tests that compare exactly with stored reference results are skipped on
  CRAN with `skip_on_cran()`; the remaining tests take about one minute.
