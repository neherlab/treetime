# Regraft walk gains are measured under the test model and unoptimised baseline lengths

The rounds of the regraft walk ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)) were run from the input tree at its input branch lengths and under the non-uniform test GTR model, which has no transition bias and wrong base frequencies. Rescored with fitted models and all branch lengths optimised, by `treetime optimize` and by IQ-TREE, the topology the walk finds from `T` is about 7 log units better than `T` on ebola/362, and 1 to 7 worse on rsv/a/1000, where the walk's own scores claimed +250 ([kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md), section "Rounds and external validation"). Whether optimising only the three lengths of an insertion lets slightly negative moves through is open.

## Location

`fn regraft_scores()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs)

> [!IMPORTANT]
> **Investigation required.** Run the rounds from `T` with optimised branch lengths and the model inferred for the data, rescore the end trees in both programs, and check that the losses on rsv go away. If they do not, measure a move acceptance that reoptimises the neighbouring branch lengths before accepting.
