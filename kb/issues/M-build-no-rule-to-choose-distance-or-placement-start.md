# Tree builder has no rule to choose between a distance start and placement

The native tree builder starts from batch placement (`--tree-builder native-parsimony`) or from neighbor joining (`--tree-builder native-nj`), in [`packages/treetime/src/build/pipeline.rs`](../../packages/treetime/src/build/pipeline.rs). The user picks the start. No rule chooses it from the data.

## Evidence

Fitch score relative to the reference tree, after rebuilds of radius 3 ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)):

| Dataset | Mean p-distance to consensus | Placement, random order | Neighbor joining |
| --- | --- | --- | --- |
| `rsv/a/2000` | 0.014 | −0.01% | +0.14% |
| `flu/h3n2/500` | 0.022 | −0.07% | −0.07% |
| `dengue/2000` | 0.049 | +0.05% | +0.12% |
| `lassa/L/500` | 0.121 | +3.09% | +0.96% |

The preferred start differs at 0.049 and 0.121. The prototype also favored neighbor joining on low-divergence `sc2/4500` (+0.16% versus +0.29%), so the data do not establish a threshold.

## Impact

Placement left `lassa/L/500` about 3% above the reference score. Neighbor joining requires a quadratic distance matrix ([M-build-neighbor-joining-quadratic-memory.md](M-build-neighbor-joining-quadratic-memory.md)).

## Fix

Simulate datasets with $\mu$ = 0.02 to 0.03 and gamma-distributed site rates (`fn evolve_sequences_at_site_rates()` in `packages/treetime-simulation/src/evolve.rs`), add further divergent real datasets, and test whether mean p-distance predicts the better start.

> [!IMPORTANT]
> **Decision required.** Keep manual selection, choose by a threshold, run both starts, or restrict divergent inputs. See [kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), axis B2. The choice changes the inferred topology, so it needs a decision file.
