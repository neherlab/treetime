# Integrate sparse SPR sweeps into optimize

**Before integration**, resolve the [gap model proposal](../proposals/substitution-likelihood-through-gaps.md). The [paired SPR measurements](../reports/2026-12-28-spr-search.md#column-homology-experiment) show why filter thresholds and predicted gains depend on that choice.

After the [walk experiments](M-optimize-spr-pruned-walk.md), integrate [acceptance and repair](../proposals/likelihood-spr-refinement.md#accept-repair-and-verify) at a fresh evaluation boundary. Exercise acceptance, rejection, cancellation, rollback and final length fitting. Protect convergence and best-iteration state across topology changes.

Use a full rebuild after each accepted move as the reference. Compare local repair and lazy recomputation on sequential edits. Check realized gain before refitting, including when the next search visits changed edges. Measure scaling, peak memory and rebuild frequency against ordinary optimization, including the two large-tree seeds in the proposal. Keep the default path unchanged while the feature is experimental.
