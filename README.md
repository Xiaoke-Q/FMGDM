# FMGDM — performance branch

An experimental performance version of the finite mixture of generalized
Dirichlet-multinomial R package. The original research prototype remains on `main`.

## Install

```r
# Requires R and a C++ toolchain (Rtools on Windows).
remotes::install_github("Xiaoke-Q/FMGDM", ref = "performance")
library(FMGDM)
```

## Fit and search category orders

Rows are samples and columns are integer count categories. The final category is
included in the input; with six columns there are five beta sticks per component.

```r
set.seed(123)
fit <- MixGDM(counts, G = 6, printinfo = FALSE)
fit[c("loglikelihood", "converged", "status", "iterations", "mm_updates")]

set.seed(123)
search <- gdm.order(counts, G = 6, ord_times = 3, cores = 4, track = FALSE)
search$order
search[c("fit_count", "cache_hits")]
search$model$converged
```

## Changes

- Weighted histograms replace sample-by-count-threshold indicator matrices.
- Cached cumulative counts and multinomial constants feed a compiled log-density
  routine. One log-sum-exp normalization produces both responsibilities and the
  observed log likelihood.
- MM updates retain fractional weighted counts, respect finite iteration bounds,
  and avoid mutating the input matrices. The default inner minimum is 1 instead
  of 1000, with a default maximum of 1000 and relative tolerance of `1e-6`.
- Order candidates share initial labels. Already evaluated permutations are
  cached within a search; candidate fits optionally run in worker processes.
- Fit results include mixing weights and convergence diagnostics. Information
  criteria include the `G - 1` mixture-weight parameters and use the actual
  observed likelihood, not an Aitken extrapolation.
- Package and native-library names are consistent, undeclared MGLM/mclust/
  foreach dependencies are removed, and platform-specific build outputs are
  excluded from version control.

## Reproducibility and accuracy

`set.seed()` controls initialization on the master process, so the same call
with `cores = 1` and `cores > 1` uses the same candidate starting labels. Use
multiple seeds explicitly when comparing different local optima. Sorting by
mixture weight only happens when organizing the final fit.

The finite MM budget and common initialization can change the optimization path
relative to `main`. For final model selection, inspect `status`, tighten
`threshold` and `eps`, increase iteration limits as needed, and compare several
starts. A status of `max_iters` is not a convergence certificate. No candidate
shortlisting or approximate likelihood calculation is used in this version.

## Validation and benchmarks

Tests compare native kernels against direct weighted sums and an independent
beta-binomial density factorization, check reported likelihoods and boundary
inputs, and compare serial/parallel order search.

```r
# From a checkout with testthat available:
# R CMD build .
# R CMD check FMGDM_0.1.0.tar.gz
```

See `PERFORMANCE.md` and `benchmarks/benchmark.R` for the measured workload,
comparison baseline, timings, and limitations.

The existing licensing files are carried over from the prototype unchanged:
`DESCRIPTION` specifies GPL (>= 2), while `LICENSE` contains BSD-3-Clause text.
The repository owner should resolve this pre-existing inconsistency before a
formal release.
