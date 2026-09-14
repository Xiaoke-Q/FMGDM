# Performance notes

The performance branch targets the repeated work in the greedy category-order
search. The largest changes are compiled weighted histogram statistics,
cached cumulative counts for the log density, log-sum-exp responsibility
normalization, shared initialization labels, per-search fit caching, and
parallel candidate fits within each search stage.

On an Apple Silicon laptop, a representative synthetic workload with 500
samples, 6 count columns, and 6 mixture components gave the following local
kernel timings. The columns are not a promise for every dataset; total counts,
zero patterns, and convergence behavior affect the result.

| Workload | Existing calculation | Performance calculation |
| --- | ---: | ---: |
| `R/S` statistics, row totals around 200 | 9.8 ms | 0.11 ms |
| `R/S` statistics, row totals around 2000 | 103 ms | 0.32 ms |
| One density evaluation, row totals around 200 | 13.0 ms | 0.50 ms |
| One density evaluation, row totals around 2000 | 12.8 ms | 0.50 ms |
| One MM step, inner minimum 1000 | 54 ms | — |
| One MM step, inner minimum 1 | — | 41 ms |
| One MM step, row totals around 2000, inner minimum 1000 | 947 ms | — |
| One MM step, row totals around 2000, inner minimum 1 | — | 743 ms |

The direct and histogram calculations agreed to roughly floating-point
rounding error in these checks. End-to-end speed depends mainly on how many MM
updates are needed and how many candidate orders are evaluated. With six count
columns, one greedy pass evaluates 15 candidate fits; with seven columns it
evaluates 21. Candidate fits within a stage can run concurrently with
`gdm.order(..., cores = 4)`.

For a final analysis, compare several seeds and inspect `status`,
`converged`, `iterations`, and `mm_updates`. Increase `MM_times_max`, tighten
`threshold` and `eps`, or use a more accurate final fit when two candidate
orders have close likelihoods.
