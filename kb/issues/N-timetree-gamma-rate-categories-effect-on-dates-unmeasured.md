# Effect of gamma rate categories on dates and clock rates is unmeasured

`--gamma-categories` makes optimize take 7 to 25 times as long ([kb/decisions/discrete-gamma-rate-variation.md](../decisions/discrete-gamma-rate-variation.md#cost)). The checks of the decision show that the mixture is computed correctly (per-site log-likelihoods equal to IQ-TREE) and that real data favor it (on `data/zika/86`, the log-likelihood rises from -20729.69 to -20634.54). No check shows that it makes the outputs of `timetree` more accurate: the clock rate and the node dates.

- **Tree length only**: the one check with a known truth is the simulation in the decision (section "Partitions from site change counts"). It fits JC69 data with continuous gamma site rates (α = 0.5) with optimize and measures the error of the tree length; it measures no dates. On the tree of `data/zika/86` (0.066 substitutions per site), the log ratio of estimate to truth is -0.0005 ± 0.0096 without and +0.0012 ± 0.0095 with four categories. With branch lengths times 10, it is -0.0144 ± 0.0050 without and +0.0306 ± 0.0047 with them
- **Many datasets are shallow**: rate variation changes branch lengths mostly where sites change more than once. Five of the nine dataset families in `data/` pass the low-divergence test of CMAPLE ([kb/reports/feat-tree-infer.md](../reports/feat-tree-infer.md)), and on the shallow Zika tree above, the tree lengths with and without gamma rate categories agree within their errors
- **The time-tree example**: on `data/flu/h3n2/500/timetree-srd06.yaml`, every dating round keeps the clock rate of the regression on the ML branch lengths, 3.308e-3 with gamma rate categories and 3.204e-3 without them (6 rounds each)

> [!IMPORTANT]
> **Investigation required.** Simulate dated trees (`fn simulate_coalescent()`, `packages/treetime-simulation/src/coalescent.rs`) and evolve sequences with continuous gamma site rates at α of 0.2, 0.5 and 1 (`fn evolve_sequences_at_site_rates()`, `packages/treetime-simulation/src/evolve.rs`), at outbreak depth (0.01 to 0.07 substitutions per site from root to tips) and at 10 times that depth. Run `timetree` with and without `--gamma-categories 4`, and compare the errors of the clock rate and the root date over replicates, with their standard errors.

## Validation

The decision records the errors of the clock rate and the root date with and without gamma rate categories for each depth and shape, and states for which data the setting improves the dates.
