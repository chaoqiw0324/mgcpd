## Submission

This is a new submission.

## Test environments

* local macOS 14 (x86_64), R 4.3.3
* win-builder: R-devel (2026-11-17 r90926 ucrt), R 4.6.2, R 4.5.3

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission.
  Possibly misspelled words in DESCRIPTION: Siegmund, Woodroofe.
  These are the surnames of the authors of the Woodroofe-Siegmund tail
  approximation and are spelled correctly.

## Notes for the reviewers

* The OpenMP draw loop in the spectral approximation uses
  `getOption("mgcpd.threads", 1L)` threads, so a single thread by default.
* Tests that compare exactly with stored reference results are skipped on
  CRAN with `skip_on_cran()`; the remaining tests take under a minute.
