# Sparse cache consistency and scaling

Implemented 2026-12-27. The [scaling report](../reports/2026-12-27-sparse-cache-scaling.md) records the verification and measurements. The plan below describes the starting point and the work undertaken.

## Keep each derived count where it is used

[Fitch model inference](../../packages/treetime/src/partition/fitch/gtr_inference.rs) reads the full character composition of a node. After [conversion to sparse likelihood](../../packages/treetime/src/partition/fitch/partition.rs), topology edits still maintain that composition, but the likelihood reads [FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs). These have different meanings. Composition includes gaps, unknowns and ambiguity codes. FitchCounts counts canonical residues on covered sites and supports interval queries.

Keep full compositions in the Fitch phase only. Preserve exact invalidation of FitchCounts. A small constant cost for checking inputs is acceptable. The main risks are repeated full sequence replay, repeated scans of overlapping paths and memory growing with the product of nodes and sites.

## 1. Establish the invariants before changing storage

Extend the [replay tests](../../packages/treetime/src/test_utils/sparse_expansion.rs) on small, consistent alignments. Check both Fitch construction paths, then check immediately after collapse, reversion hoisting, sibling merging, node insertion and rerooting, before another likelihood update can obscure a failure. Include edits in succession, split alignments, ambiguous calls, unknown runs and independent insertions. Build indels from real gapped inputs.

- Replay the root and edge edits, apply the node's unknown mask and compare every composition slot. Check indel letters and gap ranges against replay and derive missing evidence from the tips independently of stored internal masks.
- Separately count covered canonical residues by direct enumeration for whole nodes and intervals. Compare with FitchCounts. Query unions of complete intervals between coverage boundaries, including ranges spanning several masks. Check that queries splitting a base interval are rejected.
- Report the operation, partition, node or edge, residue and expected and actual counts. Add a deliberate corruption test. Investigate any mismatch before removing fields. Keep a regression for any defect in surviving state.

Keep exhaustive replay in small tests. In Fitch construction, check signed count adjustments for underflow in debug builds and exercise both builders before changing saturation behavior.

## 2. End the full composition cache at conversion

Move composition from the shared node observation to the Fitch node containing it. Keep the inference inputs unchanged. Drop the composition at conversion and remove marginal composition writes, including those in reversion hoisting and new-node creation. Retain tests of full composition at the Fitch boundary and of history, masks and canonical counts after topology edits.

In [rerooting](../../packages/treetime/src/partition/marginal/sparse/reroot.rs), update unknown ranges directly after the existing postorder coverage traversal. This removes a root sequence copy and path replay per changed mask. Preserve the actual new root sequence. In [new-node construction](../../packages/treetime/src/optimize/topology/new_node_obs.rs), the sequence also supplies gap ranges. Replace that replay only once parent gap ranges plus edge insertions and deletions reproduce the same gaps, including across split partitions. Keep unknowns separate from gaps.

## 3. Prove exact count reuse

Extend the [cache tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs). Branch-length changes should reuse the index. Independently vary root letters, substitutions, indel payloads with unchanged spans, gaps versus unknowns with identical missing ranges, coverage endpoints, canonical slots and inherited parent or edge identity. Reject length mismatches before reuse. Exercise rerooting and consecutive topology edits with a populated cache.

Check reuse or invalidation directly and compare with a fresh index on the same edited history. Compare observed and interval counts, log likelihood, edge pairs, posteriors and reconstructed sequences. Use exact integer comparisons and existing numerical tolerances. Keep the current exact snapshot comparison unless scaling measurements justify a change. If needed, evaluate sharing immutable observations and path metadata with explicit replacement on edits. Pointer identity alone cannot validate mutable inputs.

## 4. Measure growth before adding machinery

Compare the baseline and proposed implementation in release builds. Double one dimension at a time over at least three sizes. Record nodes, alignment length, edit counts, indel payload letters, missing runs and distinct interval endpoints. Separate construction, repeated length-only updates, rerooting and the first update after an edit.

| Experiment | What to check |
| --- | --- |
| Balanced and ladder trees with fixed edits per edge | Compare equal node counts. Count replayed path edges and full sequence copies to expose repeated ancestor walks. |
| Longer alignments with fixed sparse history | Root storage and scans may grow with length. Check that adding nodes does not multiply that length cost. |
| More missing runs and longer indel payloads | Separate interval tree growth from work proportional to the supplied letters. Include shared and distinct breakpoints. |
| Wide polytomies with increasing degree | Check for repeated sibling scans per child. Separate cache preparation from message arithmetic. |

Report time, allocations, peak memory and doubling ratios, including time in PathStates construction and FitchCounts preparation on hits and misses. Cross-check on Ebola, mpox and Lassa. The [range benchmark](../reports/2026-12-27-sparse-range-attribution-benchmark.md) bundles several changes and cannot attribute a slowdown to cache validation alone.

Finish when the invariants pass, fixed-model results agree and the measurements account for growth. Investigate superlinear work relative to sparse input size, distinguishing expected interval-tree costs from repeated scans. Keep full likelihood recomputation after rerooting. Changes to SPR message representation are [separate](likelihood-spr-refinement.md).
