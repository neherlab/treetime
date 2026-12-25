# Global parsimony generation for likelihood regrafting has not been measured

With `--regraft-slack`, `fn parsimony_targets()` constructs candidates inside the regraft radius ([packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs](../../packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs)). The likelihood walk then scores those targets. The native builder separately uses global branch-and-bound in `fn place_exhaustive()` ([packages/treetime/src/build/placement.rs](../../packages/treetime/src/build/placement.rs)).

[kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md#c-generate-with-parsimony-judge-with-likelihood) proposes parsimony branch-and-bound over a larger search region, followed by likelihood scoring of the survivors. Its throughput-based cost table estimates this design; it is not a measured implementation.

> [!IMPORTANT]
> **Decision required.** Keep radius-limited target generation, or evaluate broader parsimony generation with likelihood selection. Define the candidate bound and pruning rule before implementation. A parsimony bound does not by itself bound likelihood loss.

> [!IMPORTANT]
> **Investigation required.** Measure candidate recall against an unfiltered likelihood search on small trees and measure cost on larger trees. Include diverse alignments, gaps, unknowns, multiple partitions and root-state ambiguity. The known limits of the builder's bound and state representation also need review.

## Related

- [N-build-placement-bound-ignores-which-sites-differ.md](N-build-placement-bound-ignores-which-sites-differ.md)
- [N-build-moves-miss-root-states-absent-from-children.md](N-build-moves-miss-root-states-absent-from-children.md)
- [M-build-search-stuck-above-reference-on-divergent-data.md](M-build-search-stuck-above-reference-on-divergent-data.md)
- [M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md](M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md)
