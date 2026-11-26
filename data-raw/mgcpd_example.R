#!/usr/bin/env Rscript
# Rebuild the teaching dataset. Optional argument: destination .rda file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this producer with Rscript.")
script <- normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
args <- commandArgs(TRUE)
if (length(args) > 1L) stop("Usage: Rscript mgcpd_example.R [output.rda]")
destination <- if (length(args)) args[[1L]] else
  file.path(dirname(dirname(script)), "data", "mgcpd_example.rda")
dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261027)
observations <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
colnames(observations) <- paste0("x", seq_len(4))
observations[31:60, 1:2] <- observations[31:60, 1:2] + 1.5
mgcpd_example <- list(
  data = observations,
  true_tau = 30L,
  description = paste(
    "Synthetic independent Gaussian teaching data: 60 observations,",
    "four variables, unit noise variances, and a mean increase of 1.5",
    "in the first two variables after observation 30.",
    "This example is not a result reported in the MGCPD paper."
  )
)
save(mgcpd_example, file = destination, version = 2, compress = "xz")
cat("Wrote teaching dataset:", normalizePath(destination), "\n")
