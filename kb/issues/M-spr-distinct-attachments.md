# Measure the alternatives lost when the SPR shortlist merges edges

In `packages/treetime/src/partition/marginal/sparse/placement.rs::Placements::fitted_with`, `take(shortlist)` precedes the node deduplication. If the first three edges all attach at the same node, only one reaches fitting. The fourth edge never enters the shortlist even if it represents a different placement. Further, the derivative for sliding into the representative edge says nothing about sliding into the other incident edges. The [earlier audit](../reports/2026-12-29-spr-rounds.md) established that duplicates are common. The zero-arm audit runs after the merge.

> [!IMPORTANT]
> **Investigation required.** Measure how often this changes the winning move or leaves a profitable subtree with no candidate. The shared starting placement is intentional. A lost improving move has not been demonstrated on the new inputs.

Keep a test-only comparison with three policies. Use the current shortlist, fill three distinct placements by scanning past duplicates, and fit every incident direction of the selected nodes in the audit. Share the pendant fit at a node where the objective is identical. Check zero-length targets separately where both arms start at zero. Include permutations of incident edge order, wide nodes, mixed rates and tied parsimony costs.

Record added fits, winners and their realised gains after rebuilding, end-of-cycle likelihood and time. Decide whether to change the production heuristic from those results.
