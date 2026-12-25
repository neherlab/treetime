# The distance budget of the regraft search is undecided

`RegraftSettings::max_radius` limits the likelihood regraft walk by the number of edges crossed. `fn descend()` and `fn ascend()` stop when `radius > max_radius` ([packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)). A chain of short branches can therefore exhaust the budget at a small evolutionary distance.

[kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md#a-measure-the-neighbourhood-in-divergence-not-in-edges) proposes a substitution budget shared with the native builder's rebuild neighbourhood. The ladder evidence concerns rebuilds ([M-build-rebuild-radius-in-branches-misses-ladder-errors.md](M-build-rebuild-radius-in-branches-misses-ladder-errors.md)); it does not measure the gain of a replacement regraft metric.

> [!IMPORTANT]
> **Decision required.** Keep an edge-count radius, use a substitution budget, or combine them. For a substitution budget, define how to combine partitions and whether to use a fixed threshold or a dataset-dependent threshold. Changing the search can change the inferred topology and needs approval before implementation.

## Validation

- Compare reachable candidates on ladder and balanced trees, including zero-length branches
- Measure time, scored candidates and final likelihood on low- and high-divergence datasets with the same seeds and branch-length fitting protocol
- Keep this metric choice separate from the radius default and iteration cap in [M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md)
