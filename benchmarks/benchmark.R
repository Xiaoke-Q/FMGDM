## Small reproducible comparison for the performance branch.
## Run from the package checkout after installing FMGDM.

library(FMGDM)

set.seed(2026)
counts <- data_generator(
  seed = 2026,
  read_size_range = c(200L, 240L),
  sample_size = 500L,
  mu = rbind(c(.10, .20, .20, .30, .30), c(.45, .25, .40, .40, .70)),
  nu = matrix(.05, 2L, 5L),
  pis = c(.6, .4)
)$Y

timed <- function(expr) {
  value <- system.time(result <- force(expr))
  c(elapsed = unname(value[["elapsed"]]), result = list(result))
}

print(system.time(
  search <- gdm.order(
    counts, G = 2L, ord_times = 1L, cores = 1L,
    gdmfit.max_iters = 100L, gdmfit.MM_times_max = 100L,
    track = FALSE, printEM = FALSE
  )
))
print(search[c("order", "fit_count", "cache_hits")])

## Increase cores to 4 when the machine has enough memory for four R workers.
